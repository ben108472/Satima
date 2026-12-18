"""修復 NOAA AVHRR HRPT 原始框 (Satima 的 AVHRR-L0) 的接收錯誤，輸出 Satima 可讀的 raw；可加上同一軌的 CLASS GAC 驗證與補洞。

步驟
  1. 位元錯誤：每個 10-bit 字以空間 (8 鄰居中位數) 與同組頻道 (1-2、3-4-5 的全場對照表) 預測，候選為原值、
     單一位元翻轉、兩個位元翻轉，取最大後驗 (Student-t 誤差 + 均勻分布 + 每列錯誤率先驗)；信心不足才改用預測值。
     參數以 CLASS GAC 為真值調整 (2006-10-29 NOAA-15)：正確的值被改錯的比例 CH1/2/4/5 < 0.01%、CH3B 約 0.05%。
     另以 2013-11-07 的三次過境驗證 (參數未調整；NOAA-19 另有全解析度 LAC 逐像元比對)：乾淨的過境誤修率 CH3 約 0.01%、
     其他 < 0.002%；低仰角錯誤多的 NOAA-15 (約 10% 的群組有錯) 修對 55~85%，誤修率 0.01~0.07%。
  2. 被丟掉的框 (同步字對不到 4 個)：逐段 (32 像元) 找整段反相與位元平移 (±200 位元)，對齊後一併修位元；
     與上下線差太多的段落視為缺值。
  3. 時間碼：好的保留；受損的依前後好框的序位與位元差距 (含反相、±3 位元平移的讀法) 重新推定，判斷不了的框不放。
  4. 單一像元尖點、1~2 像元凸點 (位元修復處理不了的 3 個以上位元錯誤、重新對齊的殘留) 改用鄰近值；
     同組頻道也同向離群的視為真實的細小特徵 (例如白天可見光的小積雲)，不處理。
  尖點與凸點異常多時 (> 0.5%) 印出警告：通常不是接收錯誤 (例如 2003 年 NOAA-14 的掃描錯位約 3.6%，一般過境 < 0.1%)。
  2003 年 NOAA-14 的 MIRP 頁錯位 (星上的損壞) 這裡處理不了，先用 tools/fix_mirp_hrpt.py 還原。
  5. 有 --gac 時 (CLASS 的 KLM GAC，NOAA-15 以後)：GAC 是星上每 3 條掃描取 1 條、每 5 像元前 4 個的平均，
     與 HRPT 可逐位元對應 (時間差、像元起點、取整方式自動比對)：
       - 以 GAC 當時間錨點修正掃描序位；
       - GAC 線上與 GAC 不符的段落改補，群組加總不符時以位元翻轉或補差額校正；
       - 受損的非 GAC 線，4 像元平均與前後 GAC 線內插明顯不符者改補；
       - 漏收的掃描：GAC 線 = GAC 沿掃描內插 + 上下 HRPT 的細節 (隨距離遞減)，強制群組加總精確符合；
         其餘以上下線內插 (預設只補與觀測相鄰的掃描，見 --gap)。
  6. 寫出：補正同步字、KLM 測試位元、時間碼；被重新對齊的框與補上的框，表頭 (遙測、定標字) 取同一 PRT 週期的鄰近好框。
     檔案放在 <輸出資料夾>/<觀測日期>/，修改時間設為觀測時間 (Satima 在路徑沒有日期時以修改時間推年份)。

用法
  python tools/repair_hrpt.py 輸入 -o 輸出資料夾
  python tools/repair_hrpt.py 輸入 -o 輸出資料夾 --gac NSS.GHRR.NK.D06302.S0753.E0945.B4398283.WI
  輸入可以是 Satima 能讀的任何 HRPT 原始框 (含 .xz/.gz/.bz2、tar 成員「封存檔::成員」、千葉的磁帶標籤)。
選項
  --gac 檔案 ...      同一軌的 CLASS GAC (KLM，10-bit)；可給多個 (跨兩個 GAC 檔時)
  --gap {gac,interp,none}
                      漏收掃描與無法修復的像元：gac (預設) = 有 GAC 時補，每個補上的值都與觀測 (HRPT 或 GAC 線) 相鄰；
                      interp = 另外以上下線內插補 (最多跨 20 條，沒有 GAC 時也補)；none = 不插入漏收的掃描、無法修復的像元留空
  --utc               時間碼加上時鐘偏差 (由 GAC 比對得到；或 --clock-offset 毫秒) 改為 UTC。預設保留衛星時鐘 (與原檔相同)
  --date YYYY-MM-DD   觀測日期 (路徑沒有日期、又沒有 GAC 時用來決定年份)
  --strict            只糾錯：只做能還原原值的修正 (位元翻回、重新對齊、時間碼、GAC 位元校正)；判定錯誤但無法還原的值
                      設為缺值 (計數 0，Satima 不畫)，不用預測值、不內插、不插入漏收的掃描
  --diag              另存 <檔名>.repair.npz (每個像元的來源、各框的掃描序號)
來源代碼 (--diag)：0 HRPT、1 HRPT 經 GAC 校正、2 GAC、3 上下內插、4 鄰近預測、255 無資料。
"""
import argparse
import datetime
import os
import sys
import time
import warnings

import numpy as np
from scipy.ndimage import median_filter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'sensors', 'po'))
import avhrr_hrpt as H              # noqa: E402
import avhrr_l1b_noaa as L1B        # noqa: E402
from hrpt_repair import (DAY_MS, GROUPS, IMG, MASKS, NFLIP, NPIX, P, SYNC, Timing, _bracket, _nb8,  # noqa: E402
                         _ref_line, accept_realigned, bitfix, bump_mask, make_luts, realign, spike_mask)

NG = 409                            # GAC 每條掃描的像元數

SRC_HRPT, SRC_GACFIX, SRC_GAC, SRC_INTERP, SRC_PRED, SRC_NONE = 0, 1, 2, 3, 4, 255


def log(msg):
    print(msg, flush=True)


# =============================================================================================
# 4. GAC
# =============================================================================================
class Gac:
    """GAC 掃描線：時間 (毫秒，相對於 HRPT 主要年中日的 0 時)、計數 (n, 409, 5)。"""

    def __init__(self, paths, satellite, doy):
        recs = {}
        info = []
        years = []
        for p in paths:
            buf = H.read_bytes(p)
            s = L1B.sniff(p, head=buf[:L1B.HEADER_BYTES], size=len(buf))
            if s is not None and s.layout == L1B.KLM and s.kind == 'GAC':
                r = np.frombuffer(buf, dtype=L1B.klm_record('GAC'), count=(len(buf) - s.first) // s.record, offset=s.first)
                hit = np.abs(r['day'].astype(int) - doy) <= 1
                years += list(r['year'][hit].astype(int))
        if not years:
            raise SystemExit('GAC 不包含 HRPT 的日期 (年中第 %d 天)' % doy)
        vals, counts = np.unique(years, return_counts=True)
        year = int(vals[np.argmax(counts)])
        for p in paths:
            buf = H.read_bytes(p)
            s = L1B.sniff(p, head=buf[:L1B.HEADER_BYTES], size=len(buf))
            if s is None or s.layout != L1B.KLM or s.kind != 'GAC':
                raise SystemExit('%s：不是 KLM 格式的 GAC (目前只支援 NOAA-15 以後、10-bit 的 CLASS GAC)' % p)
            if s.satellite != satellite:
                raise SystemExit('%s：衛星是 %s，HRPT 是 %s' % (p, s.satellite, satellite))
            n = (len(buf) - s.first) // s.record
            r = np.frombuffer(buf, dtype=L1B.klm_record('GAC'), count=n, offset=s.first)
            ok = (r['quality'] & 0x80000000) == 0                    # bit 31：不可使用
            yr = r['year'].astype(int)
            base = np.array([(datetime.date(y, 1, 1) - datetime.date(year, 1, 1)).days if 1970 < y < 2100 else -10 ** 6
                             for y in yr])
            t = ((base + r['day'].astype(np.int64) - doy) * DAY_MS + r['ms'].astype(np.int64))
            ok &= np.abs(t) < 2 * DAY_MS
            video = L1B.unpack10(r['video'][ok], NG * 5).reshape(-1, NG, 5).astype(np.int64)
            for tt, v in zip(t[ok], video):
                recs[int(tt)] = v
            info.append('%s (%s~%s，clock drift %s ms)' % (os.path.basename(p), s.time, s.end,
                                                           ', '.join(str(d) for d in np.unique(r['drift'][ok])[:3])))
        if not recs:
            raise SystemExit('GAC 檔中沒有可用的掃描線')
        self.t = np.array(sorted(recs))
        self.v = np.stack([recs[k] for k in self.t])
        self.info = info
        self.year = year

    def op(self, x, start, rnd):
        """HRPT (…, 2048, 5) -> 星上 GAC 平均 (…, 409, 5)；x 可含 NaN (該群組也 NaN)。"""
        blk = x[..., start:start + NG * 5, :].reshape(x.shape[:-2] + (NG, 5, 5))[..., :4, :]
        s = blk.sum(-2)
        return np.floor((s + rnd) / 4)


def gac_calibrate(gac, img, rows, t_rows):
    """以乾淨的框找出 GAC 與 HRPT 的時間差 (GAC − HRPT，毫秒)、像元起點與取整方式。"""
    votes = {}
    pick = rows[np.linspace(0, rows.size - 1, min(150, rows.size)).astype(int)] if rows.size else rows
    for r in pick:
        near = np.flatnonzero(np.abs(gac.t - t_rows[r]) <= 3000)
        if not near.size:
            continue
        x = img[r].astype(float)
        for start in range(4):
            g = gac.op(x, start, 1)
            frac = (np.abs(g[None] - gac.v[near]) <= 1).mean(axis=(1, 2))
            for j in np.flatnonzero(frac >= 0.9):
                key = (int(gac.t[near[j]] - t_rows[r]), start)
                votes.setdefault(key, []).append(r)
    if not votes:
        return None
    (dt, start), vr = max(votes.items(), key=lambda kv: len(kv[1]))
    total = sum(len(v) for v in votes.values())
    if len(vr) < 10 or len(vr) < 0.6 * total:
        return None
    best = None
    for rnd in (0, 1, 2, 3):
        ex = []
        for r in vr:
            j = np.searchsorted(gac.t, t_rows[r] + dt)
            ex.append((gac.op(img[r].astype(float), start, rnd) == gac.v[j]).mean())
        if best is None or np.mean(ex) > best[1]:
            best = (rnd, float(np.mean(ex)))
    return dict(dt=dt, start=start, rnd=best[0], exact=best[1], votes=len(vr), total=total)


def gac_anchors(gac, cal, img, valid, rows, scan0, base, span=60):
    """每個框與附近 (±span 條掃描) 的 GAC 線比對，>= 90% 吻合 (差 <= 1) 且明顯勝過次佳者 -> {框: 掃描序號}。"""
    gscan = np.round((gac.t - cal['dt'] - base) / P).astype(np.int64)
    out = {}
    for r in rows:
        s = scan0[r]
        near = np.flatnonzero(np.abs(gscan - s) <= span)
        if not near.size:
            continue
        x = np.where(valid[r][:, None], img[r], np.nan).astype(float)
        g = gac.op(x, cal['start'], cal['rnd'])
        ok = np.isfinite(g)
        if ok.mean() < 0.5:
            continue
        frac = np.array([(np.abs(g - gac.v[j]) <= 1)[ok].mean() for j in near])
        o = np.argsort(-frac)
        if frac[o[0]] >= 0.9 and (o.size == 1 or frac[o[1]] <= 0.75):
            out[r] = int(gscan[near[o[0]]])
    return out


# ---- 掃描格點上的檢查與補洞 -------------------------------------------------------------
LAMBDA = 2.0                        # 每翻一個位元的代價 (以預測尺度為單位)
BLK_T0, BLK_K = 24, 3               # 受損的非 GAC 線：4 像元平均 vs 前後 GAC 線內插 > max(24, 3 × 局部變化)
HF_L = 3.0                          # GAC 補洞時 HRPT 細節的權重 exp(−距離 / HF_L)
HF_GAP = 20                         # 取細節用的上下內插最多跨幾條


def _blocks(x, start):
    return x[start:start + NG * 5].reshape(NG, 5, 5)


def vinterp(grid, maxgap):
    """每個 (像元, 頻道) 沿掃描方向線性內插 NaN (兩側都有值、缺口 <= maxgap 條)。"""
    s = grid.shape[0]
    flat = grid.reshape(s, -1)
    out = flat.copy()
    for c in range(flat.shape[1]):
        col = flat[:, c]
        ok = np.isfinite(col)
        if ok.all() or ok.sum() < 2:
            continue
        k = np.flatnonzero(ok)
        miss = np.flatnonzero(~ok)
        pos = np.searchsorted(k, miss)
        inside = (pos > 0) & (pos < k.size)
        miss, pos = miss[inside], pos[inside]
        a, b = k[pos - 1], k[pos]
        g = (b - a - 1) <= maxgap
        miss, a, b = miss[g], a[g], b[g]
        w = (miss - a) / (b - a)
        out[miss, c] = col[a] * (1 - w) + col[b] * w
    return out.reshape(grid.shape)


def dist_to_valid(grid):
    """每個 (列, 像元, 頻道) 到同一像元最近有值列的距離 (列數)。"""
    s = grid.shape[0]
    ok = np.isfinite(grid)
    up = np.empty(grid.shape, np.float32)
    dn = np.empty(grid.shape, np.float32)
    last = np.full(grid.shape[1:], -np.inf)
    for i in range(s):
        last = np.where(ok[i], i, last)
        up[i] = i - last
    last = np.full(grid.shape[1:], np.inf)
    for i in range(s - 1, -1, -1):
        last = np.where(ok[i], i, last)
        dn[i] = last - i
    return np.minimum(up, dn)


def _local_pred(grid, i):
    blk = grid[max(0, i - 1):i + 2]
    nb = _nb8(blk)
    k = i - max(0, i - 1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        m = np.nanmedian(nb[:, k], 0)
        mad = np.nanmedian(np.abs(nb[:, k] - m), 0)
    return m, np.maximum(2.0, 1.4826 * np.nan_to_num(mad, nan=8.0))


def gac_correct(grid, prov, i, G, cal, strict=False):
    """GAC 線上 4 像元都有值但與 GAC 不符 (差 >= 2) 的群組：單一像元的位元翻轉，或把差額放到最可疑的像元
    (strict：最可疑的像元設為缺值)。"""
    x = grid[i]
    st, rnd = cal['start'], cal['rnd']
    blk = _blocks(x, st)[:, :4, :]
    valid = np.isfinite(blk).all(1)
    tot = np.where(valid, np.nan_to_num(blk).sum(1), 0).astype(np.int64)
    d = (tot + rnd) // 4 - G
    todo = np.argwhere(valid & (np.abs(d) >= 2))
    if not todo.size:
        return 0, 0
    pm, ps = _local_pred(grid, i)
    nflip = nadd = 0
    lo_off, hi_off = -rnd, 3 - rnd                 # (s + rnd) // 4 == G  <=>  4G − rnd <= s <= 4G + 3 − rnd
    for j, c in todo:
        cols = st + j * 5 + np.arange(4)
        v = x[cols, c].astype(np.int64)
        p, sc = pm[cols, c], ps[cols, c]
        if not np.isfinite(p).all():
            continue
        t = v.sum()
        best = None
        for k in range(4):
            cand = v[k] ^ MASKS
            feas = ((t - v[k] + cand + rnd) // 4) == G[j, c]
            if not feas.any():
                continue
            cost = np.where(feas, np.abs(cand - p[k]) / sc[k] + LAMBDA * NFLIP - np.abs(v[k] - p[k]) / sc[k], np.inf)
            m = int(np.argmin(cost))
            if best is None or cost[m] < best[0]:
                best = (cost[m], k, cand[m])
        if best is not None and best[0] < 0:
            x[cols[best[1]], c] = best[2]
            prov[i, cols[best[1]], c] = SRC_GACFIX
            nflip += 1
            continue
        k = int(np.argmax(np.abs(v - p) / sc))
        rest = t - v[k]
        new = int(np.clip(np.rint(p[k]), 4 * G[j, c] + lo_off - rest, 4 * G[j, c] + hi_off - rest))
        if 0 <= new <= 1023 and abs(new - p[k]) < abs(v[k] - p[k]):
            x[cols[k], c] = np.nan if strict else new
            prov[i, cols[k], c] = SRC_NONE if strict else SRC_GACFIX
            nadd += 1
    return nflip, nadd


def fifth_fix(grid, prov, i, start, strict=False):
    """GAC 線上每群第 5 個像元不在 GAC 平均裡：超出左右 (已被 GAC 約束的) 像元範圍的尖點，翻位元或內插。
    同組頻道也同向離群視為真實的細小特徵 (位元錯誤只在單一頻道)，除非離群量超過局部尺度 20 倍。"""
    x = grid[i]
    j5 = start + np.arange(NG - 1) * 5 + 4
    j5 = j5[j5 + 1 < NPIX]
    left, mid, right = x[j5 - 1], x[j5], x[j5 + 1]
    ref = (left + right) / 2
    r = mid - ref
    scales = np.full(r.shape, 3.0)
    for c in range(5):
        scales[:, c] = np.maximum(3.0, 1.4826 * median_filter(np.abs(np.nan_to_num(r[:, c])), size=41, mode='nearest'))
    zs = r / scales
    n = 0
    for c in range(5):
        rc = r[:, c]
        ok = np.isfinite(rc)
        partner = np.zeros(rc.size, bool)
        for q in GROUPS[c]:
            partner |= np.nan_to_num(zs[:, q] * np.sign(rc)) > 3
        out_rng = np.nan_to_num(np.fmax(mid[:, c] - np.fmax(left[:, c], right[:, c]),
                                        np.fmin(left[:, c], right[:, c]) - mid[:, c]), nan=-1)
        sc = scales[:, c]
        bad = ok & (out_rng > np.maximum(16, 4 * sc)) & (~partner | (out_rng > 20 * sc))
        for j in np.flatnonzero(bad):
            v = int(x[j5[j], c])
            cand = v ^ MASKS
            cost = np.abs(cand - ref[j, c]) / sc[j] + LAMBDA * NFLIP
            k = int(np.argmin(cost))
            flip = k > 0 and abs(cand[k] - ref[j, c]) < 3 * sc[j]
            x[j5[j], c] = cand[k] if flip else (np.nan if strict else np.rint(ref[j, c]))
            prov[i, j5[j], c] = SRC_GACFIX if (flip or not strict) else SRC_NONE
            n += 1
    return n


def block_check(grid, gac_rows, scans, cal):
    """受損的非 GAC 線：4 像元平均與前後 GAC 線內插不符的群組 (逐頻道) -> 遮罩。"""
    out = np.zeros(grid.shape, bool)
    st, rnd = cal['start'], cal['rnd']
    if not gac_rows:
        return out
    ph = next(iter(gac_rows)) % 3                      # GAC 線在格點上的相位
    for i in scans:
        if (i - ph) % 3 == 0:
            continue
        ia = i - (i - ph) % 3
        ib = ia + 3
        if ia not in gac_rows or ib not in gac_rows:
            continue
        ga, gb = gac_rows[ia].astype(float), gac_rows[ib].astype(float)
        w = (i - ia) / 3
        e = (1 - w) * ga + w * gb
        blk = _blocks(grid[i], st)[:, :4, :]
        ok = np.isfinite(blk).all(1)
        o = (np.nan_to_num(blk).sum(1) + rnd) // 4
        hz = np.zeros_like(ga)
        hz[1:-1] = np.abs(ga[2:] - ga[:-2]) / 2
        sig = np.maximum.reduce([np.abs(gb - ga), hz, np.ones_like(ga)])
        bad = ok & (np.abs(o - e) > np.maximum(BLK_T0, BLK_K * sig))
        out[i, st:st + NG * 5] = np.repeat(bad, 5, axis=0)
    return out


def _upsample(G, start):
    centers = start + np.arange(NG) * 5 + 1.5
    return np.stack([np.interp(np.arange(NPIX), centers, G[:, c]) for c in range(5)], -1)


def gac_fill(grid, prov, i, G, V, D, cal):
    """GAC 線上缺值的像元：GAC 沿掃描內插 + 上下內插的細節 (隨距離遞減)，再讓每群組的加總精確符合 GAC。"""
    st, rnd = cal['start'], cal['rnd']
    x = grid[i]
    miss = ~np.isfinite(x)
    if not miss.any():
        return 0
    v = V[i]
    vv = np.nan_to_num(v)
    low = _upsample(np.nan_to_num((_blocks(vv, st)[:, :4, :].sum(1) + rnd) // 4), st)
    hf = np.where(np.isfinite(v), vv - low, 0) * np.exp(-D[i] / HF_L)
    new = np.where(miss, _upsample(G.astype(float), st) + hf, x)
    blk = _blocks(new, st)
    mb = _blocks(miss, st)
    lo_t, hi_t = 4 * G - rnd, 4 * G + 3 - rnd
    tot = blk[:, :4, :].sum(1)
    nm = mb[:, :4, :].sum(1)
    target = np.clip(np.rint(tot), lo_t, hi_t)
    adj = np.where(nm > 0, (target - tot) / np.maximum(nm, 1), 0)
    blk[:, :4, :] += np.where(mb[:, :4, :], adj[:, None, :], 0)
    new = np.clip(np.rint(new), 0, 1023)
    blk = _blocks(new, st)
    tot = blk[:, :4, :].sum(1).astype(np.int64)
    for j, c in np.argwhere(((tot + rnd) // 4) != G):              # 取整後的殘差放到第一個缺值像元
        kk = np.flatnonzero(mb[j, :4, c])
        if kk.size:
            want = int(np.clip(tot[j, c], lo_t[j, c], hi_t[j, c]))
            blk[j, kk[0], c] = np.clip(blk[j, kk[0], c] + want - tot[j, c], 0, 1023)
    grid[i] = new
    prov[i][miss] = SRC_GAC
    return int(miss.sum())


def gac_agreement(grid, prov, gac_rows, cal, only_src=SRC_HRPT):
    """GAC 線上 (4 像元都是 HRPT 的群組) 與 GAC 的吻合度：(完全相同, 差 >= 4)。"""
    st, rnd = cal['start'], cal['rnd']
    ex, big = [], []
    for i, G in gac_rows.items():
        blk = _blocks(grid[i], st)[:, :4, :]
        ok = np.isfinite(blk).all(1) & (_blocks(prov[i], st)[:, :4, :] <= max(only_src, SRC_GACFIX)).all(1)
        if not ok.any():
            continue
        d = np.abs((np.nan_to_num(blk).sum(1).astype(np.int64) + rnd) // 4 - G)[ok]
        ex.append(d == 0)
        big.append(d >= 4)
    if not ex:
        return None
    return float(np.concatenate(ex).mean()), float(np.concatenate(big).mean())


# =============================================================================================
# 主流程
# =============================================================================================
def read_hrpt(path):
    s = H.sniff(path)
    if s is None:
        raise SystemExit('%s：不是 Satima 能讀的 HRPT 原始框' % path)
    buf = H.read_bytes(path)
    w = np.array(H.frame_words(buf, s.order, s.offset)).astype(np.int64)
    return s, w


def out_name(path):
    archive, member = H.split_member(path)
    name = os.path.basename(member if member else archive)
    root, ext = os.path.splitext(name)
    return root if ext.lower() in H.COMPRESSED else name


def main():
    ap = argparse.ArgumentParser(description='修復 AVHRR HRPT 原始框的接收錯誤 (可加上 CLASS GAC)。說明見檔頭。')
    ap.add_argument('input', help='HRPT 原始框 (Satima 能讀的格式皆可，含壓縮檔與 tar 成員「封存檔::成員」)')
    ap.add_argument('-o', '--out', required=True, help='輸出資料夾 (檔案放在其下的觀測日期子資料夾)')
    ap.add_argument('--gac', nargs='+', default=[], help='同一軌的 CLASS GAC (KLM 10-bit)')
    ap.add_argument('--gap', choices=('gac', 'interp', 'none'), default='gac',
                    help='漏收掃描與無法修復的像元：gac = 有 GAC 時補 (只補與觀測相鄰的)；interp = 另以上下內插補；none = 不補')
    ap.add_argument('--utc', action='store_true', help='時間碼加上時鐘偏差，改為 UTC')
    ap.add_argument('--clock-offset', type=float, default=None, help='時鐘偏差 (毫秒，UTC − 衛星時鐘)；預設由 GAC 比對')
    ap.add_argument('--date', help='觀測日期 YYYY-MM-DD (決定年份)')
    ap.add_argument('--strict', action='store_true',
                    help='只糾錯：只做能還原原值的修正 (位元翻回、重新對齊、時間)；判定錯誤但無法還原的值設為缺值，不內插、不插入漏收的掃描')
    ap.add_argument('--diag', action='store_true', help='另存每個像元的來源 (.repair.npz)')
    a = ap.parse_args()
    if a.strict:
        a.gap = 'none'
    t_start = time.time()

    s, w = read_hrpt(a.input)
    n = w.shape[0]
    sc = H.sync_count(w)
    klm = s.generation == 3
    log('%s：%s，%d 框，同步完好 %d、可用 (>= %d 個同步字) %d、被丟掉 %d' % (
        a.input, s.satellite, n, (sc == 6).sum(), H.SYNC_MIN, (sc >= H.SYNC_MIN).sum(), (sc < H.SYNC_MIN).sum()))
    try:
        timing = Timing(w, sc)
    except ValueError as e:
        raise SystemExit(str(e))
    year, year_from = s.year, s.year_from
    if a.date:
        d = datetime.date.fromisoformat(a.date)
        year, year_from = d.year, '--date'

    # ---- 1~2. 重新對齊被丟掉的框 + 位元修復 ----
    img_raw = w[:, IMG].reshape(n, NPIX, 5)
    good_rows = np.flatnonzero(sc >= 5)
    bad = np.flatnonzero(sc < H.SYNC_MIN)
    work = img_raw.copy()
    t0 = time.time()
    for r in bad:
        up, dn = _bracket(good_rows, r)
        if up is None and dn is None:
            continue
        work[r] = realign(w[r], _ref_line(img_raw, up, dn, r))
    if bad.size:
        log('重新對齊被丟掉的框：%d 框 (%.0f 秒)' % (bad.size, time.time() - t0))
    t0 = time.time()
    log('位元修復：')
    fixed, flag = bitfix(work, make_luts(img_raw),
                         log=lambda it, f1, f2: log('    第 %d 輪：翻回位元 %d、改用預測 %d' % (it, f1, f2)))
    log('  (%.0f 秒)' % (time.time() - t0))
    lost, drop_rows = accept_realigned(fixed, flag, bad, good_rows)
    if bad.size:
        kept = [r for r in bad if r not in set(drop_rows)]
        log('  被丟掉的框：放回 %d (其中 %.0f%% 的像元無法修復)、資料不可用 %d' % (
            len(kept), 100 * lost[kept].mean() if kept else 0, len(drop_rows)))
    valid = ~lost

    # ---- 3. 時間 (先不看 GAC) ----
    rows = [r for r in range(n) if r not in set(drop_rows)]
    slot, amb = timing.assign(rows)
    log('時間碼：受損 %d 框重新推定，位置不明 %d 框' % ((~timing.tgood[rows]).sum(), len(amb)))

    # ---- GAC：比對、時間錨點 ----
    gac = cal = None
    gac_rows = {}
    if a.gac:
        gac = Gac(a.gac, s.satellite, timing.doy)
        if year_from == '--date' and gac.year != year:
            raise SystemExit('--date 的年份 %d 與 GAC 的 %d 不同' % (year, gac.year))
        if gac.year != year:
            log('年份：由 GAC 決定為 %d (由%s推的是 %s)' % (gac.year, {'path': '路徑', 'mtime': '檔案修改時間'}.get(year_from, year_from), year))
        year, year_from = gac.year, 'GAC'
        for line in gac.info:
            log('GAC：' + line)
        kept_rows = np.array([r for r in rows if np.isfinite(slot[r])])
        t_rows = np.full(n, -10 ** 12)
        t_rows[kept_rows] = np.round(timing.base + (kept_rows + slot[kept_rows]) * P).astype(np.int64)
        chg = (fixed != img_raw).mean(axis=(1, 2))
        clean = kept_rows[(sc[kept_rows] == 6) & (chg[kept_rows] < 2e-3)]
        cal = gac_calibrate(gac, fixed, clean, t_rows)
        if cal is None:
            log('GAC：與 HRPT 對不上 (不是同一軌，或格式不同)，不使用 GAC')
            gac = None
        else:
            log('GAC：時間差 %+d 毫秒 (GAC − HRPT 時間碼)，像元起點 %d，取整 (加總 + %d) // 4；乾淨的框完全吻合 %.2f%% (%d/%d 票)' % (
                cal['dt'], cal['start'], cal['rnd'], 100 * cal['exact'], cal['votes'], cal['total']))
            scan0 = {r: int(r + slot[r]) for r in kept_rows}
            anchors = gac_anchors(gac, cal, fixed, valid, kept_rows, scan0, timing.base)
            moved = {r: sc_ for r, sc_ in anchors.items() if sc_ != scan0[r]}
            log('GAC 時間錨點：%d 框，其中 %d 框原本的序位錯了 (%s)' % (
                len(anchors), len(moved), ', '.join('第 %d 框 %+d' % (r, moved[r] - scan0[r]) for r in sorted(moved)[:8])))
            slot, amb = timing.assign(rows, {r: v - r for r, v in anchors.items()})

    kept_rows = np.array([r for r in rows if np.isfinite(slot[r])])
    scan = {r: int(r + slot[r]) for r in kept_rows}
    smin, smax = min(scan.values()), max(scan.values())
    S = smax - smin + 1
    log('掃描序號 %d~%d：收到 %d 條、漏收 %d 條、位置不明而不放 %d 框' % (smin, smax, len(kept_rows), S - len(kept_rows), len(amb)))

    # ---- 掃描格點 ----
    grid = np.full((S, NPIX, 5), np.nan, np.float32)
    prov = np.full((S, NPIX, 5), SRC_NONE, np.uint8)
    row_of = np.full(S, -1)
    for r in kept_rows:
        i = scan[r] - smin
        v = fixed[r].astype(np.float32)
        v[~valid[r]] = np.nan
        if a.strict:
            v[flag[r] == 2] = np.nan                  # 位元修復信心不足而改用預測的值
        grid[i] = v
        prov[i][np.isfinite(v)] = SRC_HRPT
        prov[i][(flag[r] == 2) & np.isfinite(v)] = SRC_PRED
        row_of[i] = r
    if gac is not None:
        gscan = np.round((gac.t - cal['dt'] - timing.base) / P).astype(np.int64)
        for j, gs in enumerate(gscan):
            if smin <= gs <= smax:
                gac_rows[int(gs - smin)] = gac.v[j]
        before = gac_agreement(grid, prov, gac_rows, cal)
        if before:
            log('GAC 驗證 (修復後的 HRPT)：GAC 線上完全吻合 %.2f%%、差 >= 4 %.3f%%' % (100 * before[0], 100 * before[1]))

    # ---- 4~5. 檢查與補洞 ----
    if gac is not None:
        nbad = 0
        for i, G in gac_rows.items():                 # GAC 線上與 GAC 大量不符的段落 (每 8 群 = 40 像元，> 25% 差 >= 4)
            st = cal['start']
            blk = _blocks(grid[i], st)[:, :4, :]
            ok = np.isfinite(blk).all(1)
            dd = np.abs((np.nan_to_num(blk).sum(1).astype(np.int64) + cal['rnd']) // 4 - G) >= 4
            frac = (dd & ok).any(1)[:408].reshape(51, 8).mean(1)
            seg = np.repeat(frac > 0.25, 40)
            if seg.any():
                cols = st + np.flatnonzero(seg)
                grid[i, cols] = np.nan
                prov[i, cols] = SRC_NONE
                nbad += seg.sum()
        nf = na = 0
        for i, G in gac_rows.items():
            f1, f2 = gac_correct(grid, prov, i, G, cal, a.strict)
            nf += f1
            na += f2
        n5 = sum(fifth_fix(grid, prov, i, cal['start'], a.strict) for i in gac_rows)
        log('GAC 校正：與 GAC 不符而%s %d 像元；群組加總以位元翻轉校正 %d、%s %d；第 5 像元尖點 %d' % (
            '設為缺值' if a.strict else '改補', nbad, nf, '無法還原而設為缺值' if a.strict else '補差額', na, n5))
    trust = np.zeros(S, bool)
    for i in range(S):
        trust[i] = row_of[i] >= 0 and sc[row_of[i]] == 6
    sp, med = spike_mask(grid, trust)
    grid[sp] = np.nan
    nbump = 0
    for _ in range(2):
        bm = bump_mask(grid, trust)
        grid[bm] = np.nan
        nbump += bm.sum()
    log('尖點 %d、1~2 像元凸點 %d (%s)' % (sp.sum(), nbump, '設為缺值' if a.strict else '改用鄰近值'))
    if gac is not None:
        damaged = [i for i in range(S) if row_of[i] >= 0 and sc[row_of[i]] < 6]
        bk = block_check(grid, gac_rows, damaged, cal)
        grid[bk] = np.nan
        log('受損的非 GAC 線與 GAC 內插不符 (%s)：%d 值 (%d 條)' % ('設為缺值' if a.strict else '改補', bk.sum(), bk.any(axis=(1, 2)).sum()))
    # 補：GAC 線 -> 上下內插；單一像元的尖點至少用鄰近值 (strict 不補)
    received = row_of >= 0
    if a.strict:
        pass
    elif gac is not None and a.gap != 'none':
        v_hf = vinterp(grid, HF_GAP)
        dist = dist_to_valid(grid)
        nfill = sum(gac_fill(grid, prov, i, G, v_hf, dist, cal) for i, G in gac_rows.items()
                    if a.gap != 'none' or received[i])
        log('GAC 補：%d 值' % nfill)
    elif gac is not None:
        v_hf = vinterp(grid, HF_GAP)
        dist = dist_to_valid(grid)
        nfill = sum(gac_fill(grid, prov, i, G, v_hf, dist, cal) for i, G in gac_rows.items() if received[i])
        log('GAC 補 (只補收到的掃描)：%d 值' % nfill)
    maxgap = 0 if a.strict else {'gac': 2 if gac is not None else 0, 'interp': 20, 'none': 2 if gac is not None else 0}[a.gap]
    if maxgap:
        v2 = vinterp(grid, maxgap)
        rest = ~np.isfinite(grid) & np.isfinite(v2)
        if a.gap == 'none':
            rest &= received[:, None, None]
        grid[rest] = v2[rest]
        prov[rest] = SRC_INTERP
        log('上下內插：%d 值' % rest.sum())
    if not a.strict:
        single = ~np.isfinite(grid) & np.isfinite(med) & received[:, None, None]
        grid[single] = med[single]
        prov[single] = SRC_PRED
    prov[~np.isfinite(grid)] = SRC_NONE
    if gac is not None:
        after = gac_agreement(grid, prov, gac_rows, cal)
        if after:
            log('GAC 驗證 (校正後)：GAC 線上完全吻合 %.2f%%、差 >= 4 %.3f%%' % (100 * after[0], 100 * after[1]))

    # ---- 6. 寫出 ----
    offset = 0.
    if a.utc:
        if a.clock_offset is not None:
            offset = a.clock_offset
        elif cal is not None:
            offset = cal['dt']
        else:
            raise SystemExit('--utc 需要 --gac 或 --clock-offset')
    elif a.clock_offset is not None:
        log('沒有 --utc：--clock-offset 不使用')
    clean_scans = np.array([scan[r] - smin for r in kept_rows if sc[r] == 6])
    word9_hi = int(np.median(w[sc == 6, 9] >> 7)) << 7
    word8_lo = int(np.median(w[sc == 6, 8] & 1))
    frames = []
    for i in range(S):
        r = row_of[i]
        if r < 0 and (a.gap == 'none' or not np.isfinite(grid[i]).any()):
            continue
        if r >= 0 and sc[r] >= H.SYNC_MIN:
            f = w[r].copy()
        else:                                          # 重新對齊 / 補上的框：表頭取同一 PRT 週期 (5 條) 與小框編號 (3 條) 的好框
            same = clean_scans[(clean_scans - i) % 15 == 0]
            if not same.size:
                same = clean_scans[(clean_scans - i) % 3 == 0]
            if not same.size:
                same = clean_scans
            f = w[row_of[same[np.argmin(np.abs(same - i))]]].copy()
        t = int(round(timing.base + (i + smin) * P + offset))
        f[8] = ((timing.doy + t // DAY_MS) << 1) | word8_lo
        ms = t % DAY_MS
        f[9] = word9_hi | ((ms >> 20) & 0x7F)
        f[10] = (ms >> 10) & 0x3FF
        f[11] = ms & 0x3FF
        f[:6] = SYNC
        if klm:
            f[6] |= 2
        f[IMG] = np.nan_to_num(grid[i], nan=0).astype(np.int64).reshape(-1)
        frames.append(f)
    frames = np.array(frames)
    t_first = timing.base + smin * P + offset
    t_last = timing.base + smax * P + offset
    if year is None:
        log('警告：不知道年份 (請用 --date)；檔案不放日期資料夾')
        folder = a.out
        when = None
    else:
        d0 = datetime.datetime(year, 1, 1) + datetime.timedelta(days=timing.doy - 1)
        folder = os.path.join(a.out, (d0 + datetime.timedelta(milliseconds=t_first)).strftime('%Y-%m-%d'))
        when = d0 + datetime.timedelta(milliseconds=t_last)
        if year_from == 'mtime':
            log('警告：年份 %d 是由檔案修改時間推的；不對時請用 --date 或 --gac' % year)
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, out_name(a.input))
    frames.astype('<u2').tofile(path)
    if when is not None:
        stamp = (when - datetime.datetime(1970, 1, 1)).total_seconds()
        os.utime(path, (stamp, stamp))
    log('寫出 %s：%d 框 (收到 %d、補上 %d)%s' % (path, len(frames), len(kept_rows), len(frames) - len(kept_rows),
                                          '，時間碼 %+.0f 毫秒 (UTC)' % offset if offset else ''))
    tot = prov.size
    log('來源：' + '、'.join('%s %.2f%%' % (lab, 100. * np.count_nonzero(prov == k) / tot) for k, lab in (
        (SRC_HRPT, 'HRPT'), (SRC_GACFIX, 'HRPT 經 GAC 校正'), (SRC_GAC, 'GAC'), (SRC_INTERP, '內插'),
        (SRC_PRED, '鄰近預測'), (SRC_NONE, '無資料')) if (prov == k).any()))
    # 尖點與凸點的比例：接收錯誤多的過境 (低仰角) 也只有約 0.1%；儀器本身的掃描錯位 (2003 年的 NOAA-14) 約 3.6%。
    # 位元翻回多不代表有問題 (2013-11-07 NOAA-15 約 10% 的群組有錯，翻回的以 GAC 驗證絕大多數正確)。
    spike_share = (sp.sum() + nbump) / max(1, np.count_nonzero(received) * NPIX * 5)
    if spike_share > 0.005:
        log('警告：尖點與凸點異常多 (%.2f%%)。通常不是接收錯誤 (例如儀器本身的掃描錯位；2003 年的 NOAA-14 先用 '
            'tools/fix_mirp_hrpt.py)，修復可能不恰當；請檢查結果' %
            (100 * spike_share))
    if a.diag:
        np.savez_compressed(path + '.repair.npz', prov=prov, scan_min=smin, base=timing.base, doy=timing.doy, year=year or 0,
                            offset=offset, rows=kept_rows, scans=np.array([scan[r] for r in kept_rows]),
                            flag=flag[kept_rows])
        log('來源標記：%s.repair.npz' % path)
    log('完成 (%.0f 秒)' % (time.time() - t_start))


if __name__ == '__main__':
    main()
