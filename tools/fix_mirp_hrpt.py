"""還原 NOAA AVHRR HRPT 原始框中星上的「MIRP 頁錯位」(2003 年的 NOAA-14)，輸出 Satima 可讀的 raw。

這不是接收錯誤 (同步字、時間碼都正常；同一個接收站同一天的 NOAA-15/16/17 完全正常)，tools/repair_hrpt.py 與
[hrpt] repair 處理不了。只做能還原的修正 (把錯位的字移回)，還原不了的字設為缺值 (計數 0，Satima 不畫)，
不產生估計值；沒有這種損壞的過境不輸出。

損壞的型態
  HRPT 小框的影像 (框中的字 751~10990，共 10240 字；以下的字號為影像中的位置，0 起算) 依損壞的型態看是分成 4096 字的頁：
  第 0 頁 = 字 0~4095 (第 0~818 像元與第 819 像元的 CH1)、第 1 頁 = 4096~8191、第 2 頁 = 8192~10239。
  每一頁都可能有一段「亂碼帶」：五個頻道的排列錯亂 (例如 CH1 CH4 CH2 CH5 CH3)，但保有每 5 字的週期。
  - 亂碼帶從頁首開始 (寬 G 字，逐條不同)：其後是本條這一頁從頁首起的真資料，整段延遲 G 字，頁尾 G 字遺失。
    錯位段的第一個字就是頁首的字 (第 0 頁是第 0 像元的 CH1，第 1 頁是第 819 像元的 CH2)；移回 G 字，亂碼帶與
    遺失的頁尾設為缺值。錯位段中偶有 1 字的增減 (五個頻道的旋轉改變)，各段分別移回，交界的像元設為缺值。
  - 亂碼帶在頁中：其後的錯位段 (第 0 頁是下一條掃描線開頭的逐字複本，錯開 0~4 字) 已覆蓋本條的資料，
    由損壞起點到頁尾設為缺值。無法確認其後是錯位時 (旋轉仍正常、又不是複本)，只把亂碼帶設為缺值。
  樣本：2003/09/09 23:03Z (n14_044820，第 0 頁頁中 + 第 1 頁頁首，G 約 850 字 = 170 像元)、10:32Z (n14_044813，
  第 0 頁頁首，G 約 410 字)、2003/02/04 的四次過境 (三頁都有，亂碼帶逐條移動而成斜紋)。第 2 頁只見到頁中的。

驗證
  - 2003/09/09 23:03Z 的第 1 頁移回後，菲律賓中部的海岸線與陸海遮罩吻合 (海岸線量到的位移 169 像元，
    模型 170 像元，差異在 NOAA-14 的定位誤差 2~3 像元內)；颱風鳴蟬的眼由 128.9°E 移到 127.3°E。
  - 10:32Z 的第 0 頁移回後，夜間陸地 (較冷) 的邊界沿著海岸線。
  - 第 0 頁頁中之後的錯位段與下一條的開頭逐字相同；頁首亂碼帶之後的錯位段與相鄰各條都不同 (是本條的資料)。
  - 錯位段第一個像元的頻道與頁首的字相符：第 1 頁從 CH2 開始 (CH2、CH3 與下一個像元連續的約 95%)、
    第 0 頁從 CH1 開始 (CH1~CH3 連續的約 85~95%)。
  - 位置的不確定約 ±1 像元：錯位段的起點以「其後的像元 CH4、CH5 相近」判斷，起點附近若是平坦的場景可能早或晚一個像元。
  - 正常的過境 (2003/09/09 的 NOAA-15/16/17、2013/11/07 的 NOAA-15/18/19、2006 年的 NOAA-15 等 9 次) 都判定為
    沒有損壞，不輸出。
偵測
  每個像元以 5 種旋轉 (第 p 像元的頻道 j 在字 5p − r + j) 的 |CH4 − CH5| + 0.5 |CH1 − CH2| (5 像元中位數) 判斷；
  亂碼帶 = 沒有一種旋轉合理、且相鄰的任兩個字都差 > max(PAIR_MAX, PAIR_REL × 同一條線 |CH4 − CH5| 的中位數)
  (正常資料的 CH4、CH5 相近) 的像元至少 BAND_MIN 個，並保有五字的週期 (接收的位元錯誤造成的亂碼沒有)。
  先每 PRESCREEN 條抽一條檢查；整軌確認的錯位頁 (移回的頁、或第 0 頁確認是下一條開頭的複本) 少於
  max(PASS_MIN, PASS_FRAC × 掃描線數) 時視為沒有這種損壞 (零星的接收雜訊也可能被當成亂碼帶)。

用法
  python tools/fix_mirp_hrpt.py 輸入 [輸入 ...] -o 輸出資料夾
  輸入可以是 Satima 能讀的任何 HRPT 原始框 (含 .xz/.gz/.bz2、tar 成員「封存檔::成員」、千葉的磁帶標籤)。
  輸出放在 <輸出資料夾>/<觀測日期>/<檔名> (去掉壓縮的副檔名)，每個字 16 bits 小端，只有框 (不含磁帶標籤)；
  框的表頭不變，只改影像字。修改時間設為觀測結束時間 (Satima 在路徑沒有日期時以修改時間推年份)。
選項
  --date YYYY-MM-DD   觀測日期 (路徑沒有日期時用來決定年份與輸出的資料夾)
  --check             只檢查並報告，不寫出
注意
  - 缺值 (計數 0) 在 Satima 中不畫；被移回的像元位置可信到約 ±1 像元。
  - 修復後的檔可以再開 [hrpt] repair 修接收錯誤 (2003/09/09 23:03Z 的 400 條：CH4 改了 0.02% 的值，缺值只填回 1 個)；
    tools/repair_hrpt.py 未驗證。順序是先用本工具 (接收錯誤的修復會把亂碼帶當成尖點而改掉，之後就認不出來)。
"""
import argparse
import datetime
import os
import sys
import time

import numpy as np
from scipy.ndimage import median_filter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'sensors', 'po'))
import avhrr_hrpt as H              # noqa: E402

IMG = slice(750, 10990)             # 框中的影像字

NWORDS = 10240
NPIX = 2048
PAGE = 4096
SMOOTH = 5              # 判斷用的中位數視窗 (像元)
SCORE_MAX = 150.        # 最合理的旋轉的分數超過此值 = 亂碼
PAIR_MAX = 40.          # CH4、CH5 相近的上限 (計數)
PAIR_REL = 3.           # 亂碼帶的門檻也至少是同一條線 |CH4 − CH5| 中位數的幾倍 (有些衛星、場景的 CH4、CH5 計數本來就差 40 以上)
BAND_MIN = 12           # 亂碼帶至少幾個像元 (正常資料中「相鄰字都不相近」的段最長約 14 像元，但不會連續又有前後的結構)
BAND_STRONG = 0.4       # 亂碼帶中「任兩個相鄰的字都不相近」的像元比例下限
BAND_STRONG_START = 0.25    # 從頁首開始的亂碼帶的比例下限 (夜間晴空的暖場景 CH3、CH5 相近，亂碼帶也不「強」)
BAND_GAP = 5            # 亂碼帶中容許的間斷 (像元)
PERIOD_MAX = 60.        # 亂碼帶保有五字的週期 (|x[m] − x[m+5]| 的中位數上限)；接收的位元錯誤造成的亂碼約 256
COPY_MIN = 0.9          # 第 0 頁的錯位段與下一條開頭逐字相同的比例下限
START_RUN = 8           # 錯位段起點：之後連續幾個像元的 CH4、CH5 要相近 (容許一個例外)
PASS_MIN = 10           # 整軌至少幾頁確認是錯位 (移回或複本) 才處理
PASS_FRAC = 0.005       # 或掃描線數的這個比例 (取大者)
PRESCREEN = 8           # 預檢每幾條抽一條
# 各頁完整的像元範圍 (第 819、1638 像元跨頁)
PAGE_PIX = ((0, 819), (820, 1638), (1639, NPIX))


def classify(x):
    """x：(列, 10240) 影像字 -> cls (列, 2048) int8：最合理的旋轉 r (0 = 正常)，-1 = 亂碼；
    strong (列, 2048) bool：相鄰的任兩個字都不相近 (亂碼帶的強判據)；thr (列,)：各列「相近」的門檻。"""
    x = np.asarray(x, dtype=np.int32)
    base = np.arange(NPIX) * 5
    score = np.empty((5,) + x.shape[:1] + (NPIX,), np.float32)
    e45 = np.empty_like(score)
    for r in range(5):
        def ch(j):
            return x[:, np.clip(base - r + j, 0, NWORDS - 1)]
        a = median_filter(np.abs(ch(3) - ch(4)), size=(1, SMOOTH), mode='nearest')
        b = median_filter(np.abs(ch(0) - ch(1)), size=(1, SMOOTH), mode='nearest')
        e45[r] = a
        score[r] = a + 0.5 * b
    best = score.argmin(axis=0)
    sb = np.take_along_axis(score, best[None], axis=0)[0]
    cls = np.where(sb < SCORE_MAX, best, -1).astype(np.int8)
    normal = np.where(cls == 0, e45[0], np.nan)
    with np.errstate(all='ignore'):
        typical = np.nan_to_num(np.nanmedian(normal, axis=1), nan=0.)
    thr = np.maximum(PAIR_MAX, PAIR_REL * typical)
    return cls, e45.min(axis=0) > thr[:, None], thr


def _bands(x, c, strong, plo, phi):
    """頁中的亂碼帶 [(起點, 終點 (不含))] 像元 (依位置排序)：-1 的連續段 (間隔 <= BAND_GAP 像元的合併)，至少 BAND_MIN
    像元、強判據的比例 >= BAND_STRONG (從頁首開始的 >= BAND_STRONG_START)、保有五字週期。"""
    bad = (c[plo:phi] < 0).astype(np.int8)
    d = np.diff(np.r_[0, bad, 0])
    segs = []
    for u, v in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
        if segs and u - segs[-1][1] <= BAND_GAP:
            segs[-1][1] = v
        else:
            segs.append([u, v])
    out = []
    for u, v in segs:
        u, v = int(u) + plo, int(v) + plo
        if v - u < BAND_MIN or strong[u:v].mean() < (BAND_STRONG_START if u <= plo + 1 else BAND_STRONG):
            continue
        w = x[5 * u:5 * v]
        if np.median(np.abs(w[5:] - w[:-5])) >= PERIOD_MAX:
            continue
        out.append((u, v))
    return out


def _damage_start(c, g, plo):
    """亂碼帶 (起點 g) 之前緊接著的不正常 (旋轉 ≠ 0) 像元也算損壞：往回到正常的資料為止。"""
    k = g
    miss = 0
    for q in range(g - 1, plo - 1, -1):
        if c[q] != 0:
            k, miss = q, 0
        else:
            miss += 1
            if miss > 2:
                break
    return k


def _is_copy(x, nxt, a, b):
    """x[a:b] 是否為下一條 nxt 開頭 (200 字內) 的逐字複本。"""
    if nxt is None or b - a < 50:
        return False
    key = x[a:a + 8]
    for t in range(0, 200):
        if (nxt[t:t + 8] == key).all():
            n = min(b - a, nxt.size - t)
            return bool((x[a:a + n] == nxt[t:t + n]).mean() >= COPY_MIN)
    return False


def _rotated(c, j, phi):
    """c[j:phi] (錯位段) 多數有效、且多數的旋轉 ≠ 0。"""
    blk = c[j:phi]
    v = blk[blk >= 0]
    return v.size >= 0.5 * blk.size and (v != 0).mean() > 0.5


def _grid_score(x, base, n):
    """由字 base 起 n 個像元 (每像元 5 字，CH1 在前) 的分數 |CH4 − CH5| + 0.5 |CH1 − CH2| 與 |CH4 − CH5|。"""
    q = base + 5 * np.arange(n)
    e45 = np.abs(x[q + 3] - x[q + 4])
    return e45 + 0.5 * np.abs(x[q] - x[q + 1]), e45


def _block_start(x, P, j, thr):
    """頁首為 P 字的頁中，錯位段的第一個字 s (= 頁首的字，頻道 P mod 5)：從亂碼帶的終點 j (像元) 前 4 像元到後 16 像元，
    第一個使「之後 START_RUN 個完整像元的 CH4、CH5 相近 (容許一個例外)，不完整的第一個像元的 CH4、CH5 也相近，且分數
    |CH4 − CH5| + 0.5 |CH1 − CH2| 的和比往後錯開 1~4 字的格線 (其他四種旋轉) 都小」的位置。只看 CH4、CH5 不夠：夜間
    CH1、CH2 都是太空計數而相近，會被誤當成 CH4、CH5。回傳 (s, 旋轉) 或 None。"""
    end = min(NWORDS, P + PAGE)
    ch = P % 5
    for s in range(max(P, 5 * j - 20), 5 * j + 80):
        base = s - ch + (5 if ch else 0)                    # 第一個完整像元的 CH1
        if base + 5 * START_RUN + 7 > end:
            return None
        sc, e45 = _grid_score(x, base, START_RUN)
        if (e45 < thr).sum() < START_RUN - 1:
            continue
        if 0 < ch <= 3 and abs(x[base - 2] - x[base - 1]) >= thr:      # 不完整的第一個像元的 CH4、CH5
            continue
        total = sc.sum()
        if all(_grid_score(x, base + d, START_RUN)[0].sum() >= total for d in (1, 2, 3, 4)):
            return s, (ch - s) % 5
    return None


def _runs(c, j, phi, minlen=4):
    """錯位段 c[j:phi] 依旋轉分段：[(起點像元, 終點像元 (不含), r)]；短於 minlen 像元的段併入前一段，段之間的空隙歸後一段。"""
    runs = []
    for k in range(j, phi):
        q = int(c[k])
        if q < 0:
            continue
        if runs and runs[-1][2] == q:
            runs[-1][1] = k + 1
        else:
            runs.append([k, k + 1, q])
    merged = []
    for r in runs:
        if merged and r[1] - r[0] < minlen:
            merged[-1][1] = r[1]
        elif merged and merged[-1][2] == r[2]:
            merged[-1][1] = r[1]
        else:
            merged.append(r)
    for a, b in zip(merged, merged[1:]):
        b[0] = a[1]
    if merged:
        merged[0][0] = j
        merged[-1][1] = phi
    return [tuple(v) for v in merged]


def _intervals(mask, offset):
    """bool 陣列中 True 的連續區間 [(a, b)] (加上 offset)。"""
    d = np.diff(np.r_[0, mask.astype(np.int8), 0])
    return [(int(a) + offset, int(b) + offset) for a, b in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1))]


def _shift_page(x, out, miss, c, P, phi_pix, j, stop, thr, st):
    """頁首起的亂碼帶 (終點 j 像元) 之後是延遲的本頁資料：移回頁首 (Δ = 錯位段起點 − P)；成功時 True。
    stop：錯位段的終點像元 (之後還有亂碼帶時到那裡為止)。"""
    end = min(NWORDS, P + PAGE)
    plo = PAGE_PIX[P // PAGE][0]
    start = _block_start(x, P, j, thr) if stop - j >= 20 else None
    page = np.zeros(end - P, dtype=out.dtype)
    filled = np.zeros(end - P, dtype=bool)
    if start is not None and start[0] - P <= 5 * (j - plo) + 80:
        s = start[0]
        runs = _runs(c, j, stop)
        delta = s - P                                       # ≡ −r (mod 5)
        for k, (p0, p1, r) in enumerate(runs):
            d0 = delta - ((delta + r) % 5)                  # Δ ≡ −r (mod 5)，最接近前一段的 Δ
            delta = min((d0, d0 + 5), key=lambda d: abs(d - delta))
            u = s if k == 0 else 5 * p0 - r + 5             # 段交界的像元不用
            v = (end if stop == phi_pix else 5 * stop) if k == len(runs) - 1 else 5 * p1 - r - 5
            m = np.arange(max(u, s), min(v, end))
            t = m - delta - P
            ok = (t >= 0) & (t < end - P)
            page[t[ok]] = x[m[ok]]
            filled[t[ok]] = True
        st['moved'] += int(filled.sum())
    out[P:end] = page
    miss[P:end] = ~filled
    return start is not None


def realign_row(x, c, strong, thr, nxt=None):
    """一條掃描線的還原。x：10240 個影像字 (int)；c、strong：classify 的結果；thr：「相近」的門檻；nxt：下一條的影像字
    (第 0 頁的複本確認用；沒有時 None)。回傳 (新的字, 缺值區間 [(a, b)] 字, 統計 dict) 或 None (沒有損壞)。
    每一頁：
      - 亂碼帶從頁首開始：其後是延遲的本頁資料 (由頁首起)，移回；亂碼帶與遺失的頁尾設為缺值。
      - 亂碼帶在頁中：其後確認是錯位 (錯位段很短、旋轉 ≠ 0、或第 0 頁與下一條的開頭逐字相同) 時，由損壞起點到頁尾
        設為缺值 (第 0 頁的錯位段是下一條開頭的複本，本條的資料已被覆蓋)；無法確認時只把亂碼帶設為缺值。"""
    out = x.copy()
    miss = np.zeros(NWORDS, dtype=bool)
    st = dict(moved=0, page0=0, page1=0, page2=0, copy=0, shifted=0)
    for pg, (plo, phi) in enumerate(PAGE_PIX):
        bands = _bands(x, c, strong, plo, phi)
        if not bands:
            continue
        P = pg * PAGE
        end = min(NWORDS, P + PAGE)
        st['page%d' % pg] = 1
        if bands[0][0] <= plo + 1 and phi - bands[0][1] >= 20:
            stop = bands[1][0] if len(bands) > 1 else phi   # 錯位段中還有亂碼帶：之後不知道屬於哪裡
            st['shifted'] += int(_shift_page(x, out, miss, c, P, phi, bands[0][1], stop, thr, st))
            continue
        g, j = bands[-1]
        copied = pg == 0 and phi - j >= 20 and _is_copy(x, nxt, 5 * j + 10, end)
        if phi - j < 20 or _rotated(c, j, phi) or copied:
            miss[5 * max(plo, _damage_start(c, g, plo) - 1):end] = True
            st['copy'] += int(copied)
        for u, v in bands:
            miss[5 * max(plo, u - 1):5 * min(phi, v + 1)] = True
    if not miss.any() and not st['moved']:
        return None
    out[miss] = 0
    return out, _intervals(miss, 0), st


def _scan(img, sel, todo, chunk):
    """逐列還原 sel 中的列 (不寫回)：回傳 ([(列, 新的字, 缺值區間)], 統計 dict)。"""
    n = img.shape[0]
    out = []
    st = dict(lines=0, page0=0, page1=0, page2=0, copy=0, shifted=0, moved=0, missing=0)
    for a in range(0, sel.size, chunk):
        rows = sel[a:a + chunk]
        c, strong, thr = classify(img[rows])
        cand = strong.sum(axis=1) >= BAND_MIN * BAND_STRONG_START          # 快速排除
        for k in np.flatnonzero(cand):
            i = int(rows[k])
            nxt = img[i + 1].astype(np.int32) if i + 1 < n and todo[i + 1] else None
            res = realign_row(img[i].astype(np.int32), c[k], strong[k], thr[k], nxt)
            if res is None:
                continue
            row, miss, s = res
            out.append((i, row.astype(img.dtype), miss))
            st['lines'] += 1
            for key in ('page0', 'page1', 'page2', 'copy', 'shifted', 'moved'):
                st[key] += s[key]
            st['missing'] += sum(v - u for u, v in miss)
    return out, st


def realign(img, rows=None, chunk=512):
    """img：(列, 10240) 影像字 (可寫入；就地修改)。rows：要處理的列 (bool，例如同步字正常的框；None = 全部)。
    先每 PRESCREEN 條抽一條檢查；整軌 (或抽樣中) 確認的錯位頁 (移回的頁、或第 0 頁確認是下一條開頭的複本) 少於
    max(PASS_MIN, PASS_FRAC × 列數) 時視為沒有這種損壞，不做任何修改 (零星的接收雜訊也可能被當成亂碼帶)。
    回傳 (缺值區間 [(列, a, b)] 字、統計 dict：applied、lines、page0、page1、page2 (有亂碼帶的頁數)、copy (第 0 頁確認是
    下一條開頭的複本)、shifted (移回的頁數)、moved (移回的字數)、missing (設為缺值的字數))。"""
    n = img.shape[0]
    todo = np.ones(n, dtype=bool) if rows is None else np.asarray(rows, dtype=bool)
    sel = np.flatnonzero(todo)
    sub = sel[::PRESCREEN]
    _, st = _scan(img, sub, todo, chunk)
    if st['copy'] + st['shifted'] < max(PASS_MIN / PRESCREEN, PASS_FRAC * sub.size):
        st = dict(st, applied=False, prescreen=True)
        return [], st
    fixed, st = _scan(img, sel, todo, chunk)
    st['applied'] = st['copy'] + st['shifted'] >= max(PASS_MIN, PASS_FRAC * sel.size)
    if not st['applied']:
        return [], st
    missing = []
    for i, row, miss in fixed:      # 第 0 頁的複本確認用到下一條的原始字，所以最後才寫回
        img[i] = row
        missing.extend((i, u, v) for u, v in miss)
    return missing, st


# =============================================================================================
# 主流程
# =============================================================================================
def log(msg):
    print(msg, flush=True)


def out_name(path):
    archive, member = H.split_member(path)
    name = os.path.basename(member if member else archive)
    root, ext = os.path.splitext(name)
    return root if ext.lower() in H.COMPRESSED else name


def process(path, out, date=None, check=False):
    t0 = time.time()
    s = H.sniff(path)
    if s is None:
        log('%s：不是 Satima 能讀的 HRPT 原始框' % path)
        return False
    buf = H.read_bytes(path)
    w = np.array(H.frame_words(buf, s.order, s.offset))
    sc = H.sync_count(w)
    good = sc >= H.SYNC_MIN
    log('%s：%s，%s 起 %d 框 (可用 %d)' % (path, s.satellite, s.time.strftime('%Y-%m-%d %H:%M:%SZ'), w.shape[0], int(good.sum())))
    img = np.array(w[:, IMG])
    missing, st = realign(img, rows=good)
    n = int(good.sum())
    if not st['applied']:
        log('  沒有 MIRP 頁錯位%s (確認的錯位頁 %d)；不輸出 (%.0f 秒)' % (
            ' (抽樣檢查)' if st.get('prescreen') else '', st['copy'] + st['shifted'], time.time() - t0))
        return False
    log('  有錯位的掃描線 %d 條 (%.1f%%)：亂碼帶 第 0 頁 %d、第 1 頁 %d、第 2 頁 %d 條；移回 %d 頁、第 0 頁是下一條的複本 %d 條' % (
        st['lines'], 100. * st['lines'] / n, st['page0'], st['page1'], st['page2'], st['shifted'], st['copy']))
    log('  影像字：移回 %.1f%%、設為缺值 %.1f%% (可用的框)' % (100. * st['moved'] / (n * 10240), 100. * st['missing'] / (n * 10240)))
    if check:
        log('  (--check：不寫出；%.0f 秒)' % (time.time() - t0))
        return True
    w[:, IMG] = img
    day = s.time
    if date:
        d = datetime.date.fromisoformat(date)
        day = datetime.datetime(d.year, d.month, d.day, s.time.hour, s.time.minute, s.time.second, s.time.microsecond)
    elif s.year_from == 'mtime':
        log('  警告：年份 %d 是由檔案修改時間推的；不對時請用 --date' % s.time.year)
    folder = os.path.join(out, day.strftime('%Y-%m-%d'))
    os.makedirs(folder, exist_ok=True)
    dst = os.path.join(folder, out_name(path))
    if os.path.abspath(dst) == os.path.abspath(H.split_member(path)[0]):
        log('  輸出會蓋掉輸入 (%s)；請換一個輸出資料夾' % dst)
        return False
    w.astype('<u2').tofile(dst)
    when = day + datetime.timedelta(seconds=w.shape[0] * H.LINE_SECONDS)       # 觀測結束 (UTC)
    stamp = (when - datetime.datetime(1970, 1, 1)).total_seconds()
    os.utime(dst, (stamp, stamp))
    log('  寫出 %s (%.0f 秒)' % (dst, time.time() - t0))
    return True


def main():
    ap = argparse.ArgumentParser(description='還原 AVHRR HRPT 原始框中星上的 MIRP 頁錯位 (2003 年的 NOAA-14)。說明見檔頭。')
    ap.add_argument('input', nargs='+', help='HRPT 原始框 (Satima 能讀的格式皆可，含壓縮檔與 tar 成員「封存檔::成員」)')
    ap.add_argument('-o', '--out', help='輸出資料夾 (檔案放在其下的觀測日期子資料夾)')
    ap.add_argument('--date', help='觀測日期 YYYY-MM-DD (決定年份)')
    ap.add_argument('--check', action='store_true', help='只檢查並報告，不寫出')
    a = ap.parse_args()
    if not a.check and not a.out:
        ap.error('需要 -o 輸出資料夾 (或用 --check 只檢查)')
    for p in a.input:
        process(p, a.out, a.date, a.check)


if __name__ == '__main__':
    main()
