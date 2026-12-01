"""HRPT 原始框的接收錯誤修復 (只糾錯的部分)：位元錯誤、被丟掉的框重新對齊、時間碼序位、尖點與凸點。
AVHRR-L0 讀取器 ([hrpt] repair) 與 tools/repair_hrpt.py 共用；GAC 驗證與補洞只在 tools/repair_hrpt.py。

驗證 (以 CLASS GAC 為真值，2006-10-29 NOAA-15 超強颱風西馬隆)：正確的值被改錯的比例 CH1/2/4/5 < 0.01%、CH3B 約 0.05%；
風眼附近的雜訊帶 (每位元錯誤率最高約 1.4%) 與 GAC 完全吻合由 93.4% 升到 98.8%，差 >= 4 計數由 4.75% 降到 0.05%。
"""
import itertools
import warnings

import numpy as np
from scipy.ndimage import median_filter
from scipy.special import gammaln

import avhrr_hrpt as H

FW = H.FRAME_WORDS
IMG = slice(750, 10990)
NPIX = 2048
P = 1000. / 6                       # 掃描週期 (毫秒)
DAY_MS = 86_400_000
SYNC = H.SYNC.astype(np.int64)


# =============================================================================================
# 1. 位元錯誤 (最大後驗)
# =============================================================================================
GROUPS = {0: [1], 1: [0], 2: [3, 4], 3: [2, 4], 4: [2, 3]}       # 同組頻道 (0 起算)
OFFS = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
S0 = 0.8            # 預測誤差尺度的下限 (計數)
S0_CH = [0.8, 0.8, 3.0, 0.8, 1.5]   # 各頻道的尺度下限 (CH3B、CH5 雜訊較大)
NLL_POOL = 1.5      # 多個預測器的證據合併：負對數概似總和 × n^(1 − NLL_POOL)。預測器彼此相關 (CH4、CH5 幾乎相同)，
                    # 直接相加 (1) 會重複計算證據；以 CLASS GAC 為真值：直接相加時 CH3B 的誤修 (正確值被改錯) 與真修一樣多，
                    # 1.5 時各頻道誤修率 < 0.05%，真修約少 13% (多為小錯誤)
EPS = 0.03          # 預測本身失效 (參照或鄰居也錯) 的機率
NU = 3.0            # Student-t 自由度
P_DEFAULT = 0.001   # 第一輪的每位元錯誤率先驗
P_MIN, P_MAX = 5e-5, 0.05
SUSPECT_Z = 2.5     # 只對可疑的字算候選：任一預測的 |z| > 此值
MASKS = np.array([0] + [1 << b for b in range(10)] +
                 [(1 << a) | (1 << b) for a, b in itertools.combinations(range(10), 2)], dtype=np.int64)
NFLIP = np.array([0] + [1] * 10 + [2] * 45)


def _neighbors(a):
    p = np.pad(a, 1, mode='reflect')
    h, w = a.shape
    return np.stack([p[1 + dy:1 + dy + h, 1 + dx:1 + dx + w] for dy, dx in OFFS])


def _med_scale(nb):
    m = np.median(nb, axis=0)
    mad = np.median(np.abs(nb - m), axis=0)
    return m, np.maximum(S0, 1.4826 * mad)


def _lut(ref, tgt):
    r = ref.ravel().astype(np.int64)
    t = tgt.ravel().astype(np.float64)
    order = np.argsort(r, kind='stable')
    r, t = r[order], t[order]
    vals, start = np.unique(r, return_index=True)
    stop = np.r_[start[1:], r.size]
    ok = (stop - start) >= 5
    if ok.sum() < 2:
        return None
    meds = np.array([np.median(t[s:e]) for s, e in zip(start[ok], stop[ok])])
    return np.interp(np.arange(1024), vals[ok], meds)


def make_luts(img, step=2):
    sub = img[::step, ::step]
    return {(k, j): _lut(sub[:, :, j], sub[:, :, k]) for k, refs in GROUPS.items() for j in refs}


def _predictors(x, k, luts):
    a = x[:, :, k].astype(np.float32)
    preds, scales = [], []
    floor = S0 if S0_CH is None else S0_CH[k]
    m, s = _med_scale(_neighbors(a))
    s = np.maximum(s, floor)
    preds.append(m)
    scales.append(s)
    for j in GROUPS[k]:
        g = luts.get((k, j))
        if g is None:
            continue
        gj = g[x[:, :, j]].astype(np.float32)
        md, sd = _med_scale(_neighbors(a - gj))
        preds.append(gj + md)
        scales.append(np.maximum(sd, floor))
    return np.stack(preds), np.stack(scales)


def _nll(c, pred, scale):
    """c (K, m)、pred/scale (n, m) -> (K, m)：Student-t 負對數概似 (加上預測失效的均勻分布)。"""
    z = (c[:, None, :] - pred[None]) / scale[None]
    lt = (gammaln((NU + 1) / 2) - gammaln(NU / 2) - 0.5 * np.log(NU * np.pi) - np.log(scale[None])
          - (NU + 1) / 2 * np.log1p(z * z / NU))
    v = -np.log((1 - EPS) * np.exp(lt) + EPS / 1024.)
    n = v.shape[1]
    return v.sum(axis=1) * n ** (1 - NLL_POOL)


def _prior_cost(p):
    lp, lq = np.log(p), np.log1p(-p)
    return -(NFLIP[:, None] * lp[None] + (10 - NFLIP[:, None]) * lq[None])


def bitfix(img, luts, passes=3, interp_conf=0.5, log=None):
    """(列, 像元, 5) 計數 -> (修正後, 旗標)；旗標 0 未動、1 翻回位元、2 改用預測值。"""
    x = img.astype(np.int64).copy()
    h, w = x.shape[:2]
    flag = np.zeros(img.shape, np.uint8)
    p_row = np.full(h, P_DEFAULT)
    for it in range(passes):
        last = it == passes - 1
        for k in range(5):
            pred, scale = _predictors(x, k, luts)
            y = x[:, :, k]
            sus = np.flatnonzero((np.abs(y[None] - pred) / scale > SUSPECT_Z).any(axis=0).ravel())
            if sus.size == 0:
                continue
            xk = y.ravel().copy()
            fk = flag[:, :, k].ravel().copy()
            pf = pred.reshape(pred.shape[0], -1)
            sf = scale.reshape(scale.shape[0], -1)
            rows_all = sus // w
            for c0 in range(0, sus.size, 200000):
                idx = sus[c0:c0 + 200000]
                yv = xk[idx]
                cands = yv[None, :] ^ MASKS[:, None]
                cost = _nll(cands, pf[:, idx], sf[:, idx]) + _prior_cost(p_row[rows_all[c0:c0 + 200000]])
                best = np.argmin(cost, axis=0)
                cb = cost[best, np.arange(idx.size)]
                post = np.exp(-(cost - cb[None])).sum(axis=0)
                change = best != 0
                sure = change & (1. / post >= interp_conf)
                xk[idx[sure]] = cands[best[sure], np.flatnonzero(sure)]
                fk[idx[sure]] = 1
                if last:
                    # 最佳不是原值但信心不足：原值本身的後驗也很低時，改用預測的加權平均
                    py = np.exp(-(cost[0] - cb)) / post
                    unsure = change & ~sure & (py < 0.2)
                    wt = 1. / sf[:, idx[unsure]] ** 2
                    est = (pf[:, idx[unsure]] * wt).sum(0) / wt.sum(0)
                    xk[idx[unsure]] = np.clip(np.rint(est), 0, 1023)
                    fk[idx[unsure]] = 2
            x[:, :, k] = xk.reshape(y.shape)
            flag[:, :, k] = fk.reshape(y.shape)
        # 每列每位元錯誤率：累計 (相對於輸入) ±64 以上的修正數，前後 2 列平滑
        d = (x ^ img.astype(np.int64)) >> 6
        hi = np.zeros(h)
        for b in range(4):
            hi += ((d >> b) & 1).sum(axis=(1, 2))
        est = np.convolve(hi / (5 * w * 4), np.ones(5) / 5, mode='same')
        p_row = np.clip(np.maximum(est * 1.5, P_MIN), P_MIN, P_MAX)
        if log:
            log(it + 1, int(np.count_nonzero(flag == 1)), int(np.count_nonzero(flag == 2)))
    return x, flag


# =============================================================================================
# 2. 被丟掉的框：整段反相 / 位元平移
# =============================================================================================
BLK, NB = 32, NPIX // 32
SHIFTS = np.arange(-200, 201)
IR = [2, 3, 4]


def _bits(row):
    return ((row.astype(np.int64)[:, None] >> np.arange(9, -1, -1)) & 1).ravel()


def _words_from_bits(b, s):
    bb = b[s:] if s >= 0 else np.r_[np.zeros(-s, np.int64), b]
    n = min(bb.size // 10, FW)
    return (bb[:n * 10].reshape(n, 10) << np.arange(9, -1, -1)).sum(1)


def realign(words_r, ref):
    """一個框的位元串，逐段找 (反相, 平移) 使影像與參考線 (上下好線內插) 最接近 -> (2048, 5)。"""
    b0 = _bits(words_r)
    ims, scores, pens = [], [], []
    for inv in (0, 1):
        b = 1 - b0 if inv else b0
        for s in SHIFTS:
            ww = _words_from_bits(b, s)
            if ww.size < IMG.stop:
                continue
            im = ww[IMG].reshape(NPIX, 5)
            ims.append(im)
            scores.append((np.abs(im[:, 3:5] - ref[:, 3:5]) < 16).mean(axis=1).reshape(NB, BLK).mean(axis=1))
            pens.append(abs(s) + 5 * inv)
    scores, pens = np.array(scores), np.array(pens)
    top = scores.max(axis=0)
    win = []
    for j in range(NB):
        near = np.flatnonzero(scores[:, j] >= top[j] - 0.05)       # 同分取平移最小 (不反相優先)
        win.append(near[np.argmin(pens[near])])
    # 逐像元：本段與左右兩段的候選，選與參考線最接近者，再以 9 像元中位數平滑選擇 (轉折點連續)
    opts = np.stack([np.stack([ims[win[max(0, min(NB - 1, j + o))]][j * BLK:(j + 1) * BLK] for j in range(NB)])
                     .reshape(NPIX, 5) for o in (0, -1, 1)])
    cost = np.minimum(np.abs(opts[:, :, IR] - ref[None, :, IR]), 200).sum(axis=2)
    choice = median_filter(np.argmin(cost, axis=0), size=9, mode='nearest')
    return opts[choice, np.arange(NPIX)]


def _bracket(good_rows, r):
    up = good_rows[good_rows < r]
    dn = good_rows[good_rows > r]
    return (up[-1] if up.size else None), (dn[0] if dn.size else None)


def _ref_line(a, up, dn, r):
    if up is None:
        return a[dn].astype(float)
    if dn is None:
        return a[up].astype(float)
    w = (r - up) / (dn - up)
    return a[up] * (1 - w) + a[dn] * w


def accept_realigned(fixed, flag, bad, good_rows):
    """重新對齊的框：每 16 像元檢查修復後 CH4、CH5 與上下好線內插的吻合度，對照上下線彼此的自然差異。
    回傳 (不可用的像元 (列, 像元), 整框不可用的列)。"""
    lost = np.zeros(fixed.shape[:2], bool)
    drop = []
    sb = 16
    for r in bad:
        up, dn = _bracket(good_rows, r)
        if up is None and dn is None:
            lost[r] = True
            drop.append(r)
            continue
        ref = _ref_line(fixed, up, dn, r)
        span = (dn - up) if (up is not None and dn is not None) else 2
        far = fixed[up if up is not None else dn]
        near = fixed[dn if dn is not None else up]
        close = (np.abs(fixed[r, :, 3:5] - ref[:, 3:5]) < 16).all(axis=1)
        ok1 = close & (flag[r, :, 3:5] != 2).all(axis=1)
        nat1 = (np.abs(far[:, 3:5] - near[:, 3:5]) < 32).all(axis=1)
        acc1 = ok1.reshape(-1, sb).mean(1) >= np.minimum(0.7, nat1.reshape(-1, sb).mean(1) - 0.15)
        ok2 = close & np.repeat(acc1, sb)
        nat2 = (np.abs(far[:, 3:5] - near[:, 3:5]) < 16 * max(1, span / 2)).all(axis=1)
        f_ok, f_nat = ok2.reshape(-1, sb).mean(1), nat2.reshape(-1, sb).mean(1)
        acc = f_ok >= np.maximum(0.5, np.minimum(0.85, f_nat - 0.15))
        lost[r] = ~np.repeat(acc, sb)
        if (~lost[r]).mean() < 0.1:
            drop.append(r)
    return lost, drop


# =============================================================================================
# 3. 時間碼 (掃描序位)
# =============================================================================================
def _code(m):
    """30 位元的當日毫秒碼。"""
    m = int(m) % DAY_MS
    return ((m >> 20) & 0x7F) << 20 | ((m >> 10) & 0x3FF) << 10 | (m & 0x3FF)


def _hamming(a, b):
    return bin(int(a) ^ int(b)).count('1')


def header_codes(words_r):
    """框的時間碼的各種讀法：原樣、反相、位元平移 -3~+3 (含反相)。"""
    b0 = _bits(words_r[:20])
    out = []
    for inv in (0, 1):
        b = 1 - b0 if inv else b0
        for s in range(-3, 4):
            bb = b[s:] if s >= 0 else np.r_[np.zeros(-s, np.int64), b]
            w = (bb[:190].reshape(19, 10) << np.arange(9, -1, -1)).sum(1)
            out.append(((w[9] & 0x7F) << 20) | ((w[10] & 0x3FF) << 10) | (w[11] & 0x3FF))
    return out


class Timing:
    """各框的掃描序位。t (毫秒，相對於主要年中日的 0 時) = base + 序號 × 週期；slot = 序號 − 框序 (之前漏了幾框)。"""

    def __init__(self, w, sc):
        self.w, self.sc = w, sc
        n = w.shape[0]
        day, ms = H.time_code(w)
        good6 = sc == 6
        vals, counts = np.unique(day[good6 & (day >= 1) & (day <= 366)], return_counts=True)
        if not vals.size:
            raise ValueError('找不到同步完好的框，無法判斷時間')
        self.doy = int(vals[np.argmax(counts)])
        dd = day - self.doy
        self.code = ms.copy()                                      # 原始 30 位元碼 (位元差距用；可能超過一天)
        ms = np.where(ms < DAY_MS, ms, -10 ** 12)
        cand = np.flatnonzero(good6 & (np.abs(dd) <= 1) & (ms >= 0))
        if not cand.size:
            raise ValueError('找不到時間碼完好的框')
        self.base = float(np.median(dd[cand] * DAY_MS + ms[cand] - cand * P))
        # 日期字可能受損：毫秒碼取 −1、0、+1 天中與預期時間 (不計漏框) 最接近者
        expect = self.base + np.arange(n) * P
        k = np.round((expect - ms) / DAY_MS).clip(-1, 1)
        self.t = (ms + k * DAY_MS).astype(np.int64)
        self.ms = ms
        slot = (self.t - self.base) / P - np.arange(n)
        self.near_int = (np.abs(slot - np.round(slot)) < 0.05) & (ms >= 0)
        self.s_int = np.round(np.clip(slot, -1e9, 1e9)).astype(np.int64)
        # 好的時間碼：同步完整、日期字一致、接近整數格、且與前後各 3 條好框的序位中位數一致
        tgood = good6 & self.near_int & (dd == k)
        idx = np.flatnonzero(tgood)
        med = np.array([np.median(self.s_int[idx[max(0, i - 3):i + 4]]) for i in range(idx.size)])
        tgood[idx[self.s_int[idx] != med]] = False
        self.tgood = tgood

    def assign(self, rows, anchors=None, edge_span=50):
        """rows：要放的框；anchors：{框: 確定的 slot} (GAC 錨點，優先於時間碼)。回傳 (slot (nan = 不放), 位置不明的框)。"""
        n = self.w.shape[0]
        known = np.full(n, np.nan)
        known[self.tgood] = self.s_int[self.tgood]
        if anchors:
            for r, s in anchors.items():
                known[r] = s
        kidx = np.flatnonzero(np.isfinite(known))
        slot = np.full(n, np.nan)
        amb = []
        if not kidx.size:
            return slot, list(rows)
        rows = list(rows)
        # 檔頭 (由第一個已知框往前) 與檔尾 (由最後一個往後)：接近整數格、且與前一個採用的序位相差 <= edge_span 的時間碼
        # 也當作已知；其餘的框之後與中間的框一樣判斷。已知範圍之外的框與最近的已知框連續。
        for seq, sign in ((range(kidx[0] - 1, -1, -1), -1), (range(kidx[-1] + 1, n), 1)):
            cur = int(known[kidx[0] if sign < 0 else kidx[-1]])
            for r in seq:
                if self.near_int[r]:
                    s_own = int(self.s_int[r])
                    if (cur - edge_span <= s_own <= cur) if sign < 0 else (cur <= s_own <= cur + edge_span):
                        known[r] = cur = s_own
        kidx = np.flatnonzero(np.isfinite(known))
        for r in rows:
            if np.isfinite(known[r]):
                slot[r] = known[r]
                continue
            if r < kidx[0] or r > kidx[-1]:
                slot[r] = known[kidx[0]] if r < kidx[0] else known[kidx[-1]]
                continue
            i = np.searchsorted(kidx, r)
            s_l, s_r = int(known[kidx[i - 1]]), int(known[kidx[i]])
            s_own = int(self.s_int[r]) if self.near_int[r] else None
            if s_l == s_r:
                slot[r] = s_l
                continue
            if s_own is not None and s_l <= s_own <= s_r:   # 30 位元的碼碰巧落在這麼窄的範圍內的機率極低
                slot[r] = s_own
                continue
            codes = header_codes(self.w[r]) if self.sc[r] < H.SYNC_MIN else [int(self.code[r])]
            ks = np.arange(s_l, s_r + 1)
            cost = np.array([min(_hamming(v, _code(round(self.base + (r + k) * P))) for v in codes)
                             + (0 if k in (s_l, s_r) else 1.5) for k in ks])
            order = np.argsort(cost)
            if cost[order[0]] <= 4 and (ks.size == 1 or cost[order[1]] >= cost[order[0]] + 2):
                slot[r] = ks[order[0]]
            else:
                amb.append(r)
        # 序位須遞增 (slot 不可減少)
        last = -np.inf
        for r in range(n):
            if np.isfinite(slot[r]):
                if slot[r] < last:
                    amb.append(r)
                    slot[r] = np.nan
                else:
                    last = slot[r]
        return slot, sorted(set(amb))


# =============================================================================================
# 4. 尖點與凸點 (在掃描格點上：漏收的掃描為 NaN 列)
# =============================================================================================
SPIKE_T0, SPIKE_K = np.array([40, 40, 80, 40, 40]), 8      # 尖點：|值 − 8 鄰居中位數| > max(T0, 8 × 1.4826 × MAD)；CH3B 雜訊大，門檻加倍
BUMP_T0, BUMP_K = np.array([60, 60, 120, 60, 60]), 10     # 1~2 像元凸點：超出 {左 2 格, 右 2 格, 上, 下} 範圍 > max(T0, 10 × 局部水平差)


def _nb8(z):
    p = np.pad(z, ((1, 1), (1, 1), (0, 0)), constant_values=np.nan)
    return np.stack([p[1 + dy:1 + dy + z.shape[0], 1 + dx:1 + dx + z.shape[1]]
                     for dy in (-1, 0, 1) for dx in (-1, 0, 1) if (dy, dx) != (0, 0)])


def _partner_real(dev, thr, trust):
    """同組頻道 (1-2、3-4-5) 在同一像元也同向離群 (超過其門檻的一半) -> 真實的細小特徵 (位元錯誤只在單一頻道)；
    只對可信的列 (同步完好、沒有重新對齊) 豁免，受損列的錯誤常跨頻道。dev、thr：(…, 5)。"""
    real = np.zeros(dev.shape, bool)
    for c, qs in GROUPS.items():
        for q in qs:
            real[..., c] |= (np.sign(dev[..., q]) == np.sign(dev[..., c])) & (np.abs(dev[..., q]) > 0.5 * thr[..., q])
    return real & trust


def spike_mask(grid, trust, chunk=150):
    """單一像元尖點 (逐頻道) 與該處的 8 鄰居中位數。trust：(列,) 可信的列。"""
    s = grid.shape[0]
    out = np.zeros(grid.shape, bool)
    med = np.full(grid.shape, np.nan, np.float32)
    for a in range(0, s, chunk):
        lo, hi = max(0, a - 1), min(s, a + chunk + 1)
        z = grid[lo:hi]
        nb = _nb8(z)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            m = np.nanmedian(nb, 0)
            mad = np.nanmedian(np.abs(nb - m), 0)
        dev = np.nan_to_num(z - m)
        thr = np.maximum(SPIKE_T0, SPIKE_K * 1.4826 * np.nan_to_num(mad, nan=1e3))
        sp = (np.abs(dev) > thr) & ~_partner_real(dev, thr, trust[lo:hi, None, None])
        b = min(chunk, s - a)
        out[a:a + b] = sp[a - lo:a - lo + b]
        med[a:a + b] = m[a - lo:a - lo + b]
    return out, med


def bump_mask(grid, trust, chunk=300):
    """1~2 像元寬的凸點 (逐頻道)。"""
    s = grid.shape[0]
    out = np.zeros(grid.shape, bool)
    for a in range(0, s, chunk):
        lo, hi = max(0, a - 1), min(s, a + chunk + 1)
        z = grid[lo:hi]
        up = np.full_like(z, np.nan)
        up[1:] = z[:-1]
        dn = np.full_like(z, np.nan)
        dn[:-1] = z[1:]
        l2 = np.full_like(z, np.nan)
        l2[:, 2:] = z[:, :-2]
        r2 = np.full_like(z, np.nan)
        r2[:, :-2] = z[:, 2:]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            top = np.fmax(np.fmax(l2, r2), np.fmax(up, dn))
            bot = np.fmin(np.fmin(l2, r2), np.fmin(up, dn))
        pos = np.nan_to_num(z - top, nan=-1)
        neg = np.nan_to_num(bot - z, nan=-1)
        dev = np.where(pos >= neg, np.maximum(pos, 0), -np.maximum(neg, 0))      # 超出範圍的量 (帶正負號)
        dx = np.zeros_like(z)
        dx[:, 1:] = np.abs(np.diff(z, axis=1))
        thr = np.maximum(BUMP_T0, BUMP_K * np.maximum(median_filter(np.nan_to_num(dx), size=(1, 21, 1), mode='nearest'), 1.0))
        bm = (np.abs(dev) > thr) & ~_partner_real(dev, thr, trust[lo:hi, None, None])
        b = min(chunk, s - a)
        out[a:a + b] = bm[a - lo:a - lo + b]
    return out


# =============================================================================================
# 5. AVHRR-L0 讀取器用 ([hrpt] repair = true)：只糾錯，不產生估計值
# =============================================================================================
def klm_test_ok(w, sc, window=11):
    """KLM 的 ID 字 bit 1 (0 = 測試用的偽隨機碼)：單一框的位元錯誤不算，前後 window 框 (同步可用的) 多數為 1 時視為正常；
    同步不良的框 (表頭可能整段反相、錯位) 只看前後框。"""
    bit = ((w[:, 6].astype(np.int64) >> 1) & 1).astype(float)
    ok = (sc >= H.SYNC_MIN).astype(float)
    k = np.ones(window)
    ones = np.convolve(bit * ok, k, mode='same')
    cnt = np.convolve(ok, k, mode='same')
    major = ones > cnt / 2
    return np.where(sc >= H.SYNC_MIN, (bit == 1) | major, major)


def repair_segment(w, sc, scan, a, b, luts, margin=12, log=None):
    """框 a~b-1 的影像，只糾錯：被丟掉的框重新對齊、位元翻回；判定錯誤但無法還原的值 (位元修復信心不足、重新對齊後
    仍對不上、尖點與凸點) 設為 0 (缺值)，不用預測值或內插取代。
    w：全部框 (框, 11090)；sc：同步字數；scan：各框的掃描序號 (NaN = 位置不明)；luts：make_luts (全檔)。
    回傳 ((b-a, 2048, 5) uint16, 統計 dict)。"""
    n = w.shape[0]
    lo, hi = max(0, a - margin), min(n, b + margin)
    img = np.asarray(w[lo:hi, IMG], dtype=np.int64).reshape(-1, NPIX, 5)
    good_rows = np.flatnonzero(sc >= 5)
    bad = np.flatnonzero(sc[lo:hi] < H.SYNC_MIN) + lo
    work = img.copy()
    for r in bad:
        up, dn = _bracket(good_rows, r)
        if up is None and dn is None:
            continue
        a_up = None if up is None else np.asarray(w[up, IMG], dtype=np.int64).reshape(NPIX, 5)
        a_dn = None if dn is None else np.asarray(w[dn, IMG], dtype=np.int64).reshape(NPIX, 5)
        if a_up is None:
            ref = a_dn.astype(float)
        elif a_dn is None:
            ref = a_up.astype(float)
        else:
            f = (r - up) / (dn - up)
            ref = a_up * (1 - f) + a_dn * f
        work[r - lo] = realign(w[r], ref)
    fixed, flag = bitfix(work, luts, log=log)
    unsure = flag == 2
    fixed[unsure] = 0
    lost, drop = accept_realigned(fixed, flag, bad - lo, np.flatnonzero(sc[lo:hi] >= 5))
    fixed[lost] = 0
    for r in drop:
        fixed[r] = 0
    nspike = 0
    sl = scan[lo:hi]
    okr = np.isfinite(sl)
    if okr.any():
        s0 = int(np.nanmin(sl))
        idx = (sl[okr] - s0).astype(np.int64)
        grid = np.full((int(idx.max()) + 1, NPIX, 5), np.nan, np.float32)
        v = fixed[okr].astype(np.float32)
        v[v == 0] = np.nan
        grid[idx] = v
        trust = np.zeros(grid.shape[0], bool)
        trust[idx] = sc[lo:hi][okr] == 6
        sp, _ = spike_mask(grid, trust)
        grid[sp] = np.nan
        nspike = int(sp.sum())
        for _ in range(2):
            bm = bump_mask(grid, trust)
            grid[bm] = np.nan
            nspike += int(bm.sum())
        fixed[okr] = np.nan_to_num(grid[idx], nan=0).astype(np.int64)
    seg = slice(a - lo, b - lo)
    out = np.clip(fixed[seg], 0, 1023).astype(np.uint16)
    stats = dict(flipped=int(np.count_nonzero(flag[seg] == 1)), unsure=int(np.count_nonzero(unsure[seg])),
                 realigned=int(((bad >= a) & (bad < b)).sum()), lost=int(np.count_nonzero(lost[seg])) * 5,
                 spikes=nspike, missing=int(np.count_nonzero(out == 0) - np.count_nonzero(img[seg] == 0)))
    return out, stats
