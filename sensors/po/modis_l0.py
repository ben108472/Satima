"""MODIS (Aqua) Level 0 PDS：解封包、遙測、熱紅外 (TEB) 與反射 (RSB) 定標、以 TLE 定位 — MODIS-L0 讀取器的核心

封包格式與演算法依 NASA OCSSW (MODIS L1A：src/l1agen_modis；L1B：src/l1bgen_modisa；V2026.6)：
  - 封包：CCSDS 主標頭 6 bytes + 時間碼 8 bytes (CDS：1958-01-01 起的日數、毫秒、微秒；UTC，不含閏秒)
    + MODIS 標頭；整個封包以 3 bytes -> 2 個 12-bit 字解開 (前 12 字為標頭)。
    白天群組、定標扇區、工程封包 642 bytes (12 + 415 + checksum 字)；夜間群組 276 bytes (12 + 171 + checksum)。
  - 每次掃描的順序：太陽漫射板 SD、SRCA、黑體 BB、太空 SV (各 50/10/50/50 frame，白天格式、每 frame 兩包)、
    地球 EV 1354 frame (白天兩包、夜間一包)、工程 4 包；同一次掃描的封包 scan count 相同。
  - 白天格式每包 5 個 IFOV，每 IFOV 83 字 = 250 m (2 波段 x 4 樣本 x 4 偵測器) + 500 m (5 x 2 x 2)
    + 1 km 日 (14) + 1 km 夜 (17)；第二包為 IFOV 6~10。偵測器順序與產品相反 (line = 末條 - 偵測器)。
  - 遙測：E2P1 的 HK (主週期 6 bits；目前/先前兩組)、E1P2 的科學工程資料 (黑體 12 顆熱敏電阻、掃描鏡、焦平面)。
    Aqua 的 S/C 輔助資料欄位 (位置、速度、姿態) 全為 0，所以定位用 TLE。
定標 (C6.1；MCST 的查找表 MYD02_*_LUTs 放在 conversion_table/MODIS，tools/fetch_modis_luts.py 下載；
  用 MCST 版時 B1~B7 與熱紅外都和 LAADS 官方 L1B 一致到整數化間距)：
  - TEB：L = (a0 + b1·dn + a2·dn² − (RVS_sv − RVS_ev)·L_sm) / RVS_ev，b1 由黑體每次掃描求得並對同鏡面 ±40 次掃描平均；
    a0、a2 為儀器溫度的二次式；L(T) 為 RSR 加權的普朗克積分；黑體溫度為 12 顆熱敏電阻 (3σ 去離群) 的平均。
  - RSB：ρ·cosθs = m0 + dn*·m1·d²，dn* = (DN − <DN_SV>)·(1 + K_inst·ΔT_inst + K_FPA·ΔT_FPA) / RVS；
    SWIR (B5~B7) 先扣 band 25 的漏光；m1、RVS 為時間相依 (分段線性)。
  - 月亮進入太空視窗時 (QA LUT 的 Moon Offset Limits) 太空平均改用最低 N 個 frame (同 L1B)。
定位：TLE (SGP4) + 由官方 MYD03 反推的視線表 (軌道座標系；tools/build_modis_view_table.py)，與 WGS84 橢球求交點，
  不做地形修正。TLE 相對官方星曆沿軌落後約 0.1~0.2 秒 (2009、2026 年各驗一次)，預設加 TLE_TIME_BIAS。
"""
import bz2
import datetime
import gzip
import lzma
import os
import re

import numpy as np

from satima.core.i18n import tr

# ---- 常數 ----------------------------------------------------------------------------------------
EPOCH_1958 = datetime.datetime(1958, 1, 1)
NAIVE_1993 = (datetime.datetime(1993, 1, 1) - EPOCH_1958).total_seconds()
LONG, SHORT = 642, 276
TYPE_DAY, TYPE_NIGHT, TYPE_ENG1, TYPE_ENG2 = 0, 1, 2, 4
CAL_SD, CAL_SRCA, CAL_BB, CAL_SV = 0, 1, 2, 3
NFRAME = 1354
SCAN_PERIOD = 1.4771
T_FRAME = 0.000333340               # MYD03LUT t_frame
T_CENTER = 0.2305096                # EV center - EV start (MYD03；frame 677)
APID_MODIS = 64
NORAD = {'AQUA': 27424, 'TERRA': 25994}
TLE_TIME_BIAS = 0.15                # 秒；TLE 推算位置的時間要加的偏移 (Aqua：2009-11-25 為 0.198、2026-02-12 為 0.100)
TLE_TIME_BIAS_SAT = {'AQUA': 0.15, 'TERRA': 0.085}  # 衛星別的預設 (Terra：2009-11-25 兩軌為 0.035、0.135)
SAT_PREFIX = {'AQUA': 'MYD', 'TERRA': 'MOD'}

# 波段群組：名稱 -> (每掃描的偵測器數, 每 1km frame 的樣本數, 群組內波段)
GROUPS = {
    '250m': (40, 4, [1, 2]),
    '500m': (20, 2, [3, 4, 5, 6, 7]),
    '1kmday': (10, 1, ['8', '9', '10', '11', '12', '13lo', '13hi', '14lo', '14hi', '15', '16', '17', '18', '19']),
    '1kmnight': (10, 1, [20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36]),
}
EMISS_BANDS = [20, 21, 22, 23, 24, 25, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36]
RSB_BANDS = [1, 2, 3, 4, 5, 6, 7, '8', '9', '10', '11', '12', '13lo', '13hi', '14lo', '14hi', '15', '16', '17', '18',
             '19', 26]                                 # 反射波段 (L1B 的順序)


def parse_band(text):
    """使用者輸入的波段 -> 本模組的識別 (1~7、20~36 為整數；8~19 與 13lo/13hi/14lo/14hi 為字串)；不認得時回傳 None。
    13、14 單獨輸入時用 lo (高增益，與 L1B 一樣是 13lo/14lo 先)。"""
    t = str(text).strip().lower().replace(' ', '')
    t = {'13': '13lo', '14': '14lo', '13l': '13lo', '13h': '13hi', '14l': '14lo', '14h': '14hi'}.get(t, t)
    if t in ('13lo', '13hi', '14lo', '14hi'):
        return t
    if not t.isdigit():
        return None
    n = int(t)
    if 8 <= n <= 19:
        return str(n)
    return n if 1 <= n <= 36 else None


WAVELENGTH = {1: 0.645, 2: 0.858, 3: 0.469, 4: 0.555, 5: 1.24, 6: 1.64, 7: 2.13, '8': 0.412, '9': 0.443, '10': 0.488,
              '11': 0.531, '12': 0.551, '13lo': 0.667, '13hi': 0.667, '14lo': 0.678, '14hi': 0.678, '15': 0.748,
              '16': 0.869, '17': 0.905, '18': 0.936, '19': 0.940, 26: 1.375, 20: 3.75, 21: 3.96, 22: 3.96, 23: 4.05,
              24: 4.47, 25: 4.52, 27: 6.72, 28: 7.33, 29: 8.55, 30: 9.73, 31: 11.03, 32: 12.02, 33: 13.34, 34: 13.64,
              35: 13.94, 36: 14.24}


ALIAS = {1: 'Red', 2: 'Veggie', 3: 'Blue', 4: 'Green', 5: 'Land/Cloud', 6: 'Snow/Ice', 7: 'Cloud Particle Size',
         '8': 'Ocean Color', '9': 'Ocean Color', '10': 'Ocean Color', '11': 'Ocean Color', '12': 'Ocean Color',
         '13lo': 'Ocean Color', '13hi': 'Ocean Color', '14lo': 'Chl Fluorescence', '14hi': 'Chl Fluorescence',
         '15': 'Aerosol', '16': 'Ocean/Aerosol', '17': 'NIR Water Vapor', '18': 'NIR Water Vapor', '19': 'NIR Water Vapor',
         26: 'Cirrus', 20: 'Shortwave Window', 21: 'Fire (low gain)', 22: 'Shortwave Window', 23: 'Shortwave Window',
         24: 'CO2 (Temperature)', 25: 'CO2 (Temperature)', 27: 'Upper-Level WV', 28: 'Mid-Level WV',
         29: 'Cloud-Top Phase', 30: 'Ozone', 31: 'IR Longwave Window', 32: 'Dirty Longwave Window', 33: 'CO2 Longwave',
         34: 'CO2 Longwave', 35: 'CO2 Longwave', 36: 'CO2 Longwave'}


def band_menu(bands, extra=(), res=None):
    """波段選單 (版面同靜止衛星的 Products 選單)：依類型分組、多欄對齊，每項為 編號.名稱 波長 解析度 用途；
    編號就是 MODIS 的波段號 (13、14 有 lo / hi)。extra：[(編號, 說明)] 額外的選項 (例如真實色)，列在 RGB 組。
    res：{波段: 解析度文字} 覆寫預設的 250m / 500m / 1km (例如 1 km 檔中聚合的 B1~B7)。回傳 parse_band 的識別或 0。"""
    from satima.core import ui
    def res_of(b):
        if res and b in res:
            return res[b]
        return {'250m': '250m', '500m': '500m'}.get(band_group(b)[0], '1km')
    refl = [b for b in RSB_BANDS if b in bands]
    therm = [b for b in EMISS_BANDS if b in bands]
    rows = [('%s.' % b, 'B' + band_label(b)[5:], ('%.3f' if WAVELENGTH[b] < 3 else '%.2f') % WAVELENGTH[b] + 'µm',
             res_of(b), ALIAS[b]) for b in refl + therm]
    w = [max((len(r[k]) for r in rows), default=0) for k in range(4)]
    fmt = lambda r: ('%*s%-*s %-*s %-*s %s' % (w[0], r[0], w[1], r[1], w[2], r[2], w[3], r[3], r[4])).rstrip()
    text = {b: fmt(r) for b, r in zip(refl + therm, rows)}
    sections = [('Visible / Near-IR (day only)', [text[b] for b in refl]),
                ('Infrared / Water Vapor', [text[b] for b in therm]),
                ('RGB', ['%*s%s' % (w[0], '%s.' % k, d) for k, d in extra])]
    print('Products:')
    ui.print_columns([(t, items) for t, items in sections if items])
    keys = [k for k, _ in extra]

    def conv(t):
        t = t.strip()
        if t.isdigit() and int(t) in keys:
            return int(t)
        b = parse_band(t)
        return b if b in bands else None
    if '13lo' in bands:
        prompt = tr('輸入頻道編號 (13、14 可加 lo / hi，例如 13hi)：', 'Input the band (13 and 14 take lo / hi, e.g. 13hi): ')
    else:
        prompt = tr('輸入頻道編號：', 'Input the band: ')
    return ui.ask_convert(prompt, conv, tr('上面列出的編號', 'a number listed above'))


def band_label(band):
    """檔名、標題用：BAND-01、BAND-13lo。"""
    return 'BAND-%02d' % band if isinstance(band, int) else 'BAND-%s' % (band if not band.isdigit() else '%02d' % int(band))


def band_group(band):
    """MODIS 波段 -> (群組, 群組內索引)。"""
    for g, (_, _, bands) in GROUPS.items():
        if band in bands:
            return g, bands.index(band)
    raise ValueError('band %s' % band)


# ---- 讀檔 ----------------------------------------------------------------------------------------
def read_bytes(path):
    """.PDS (未壓縮) 或 .bz2 / .gz / .xz。"""
    low = path.lower()
    opener = bz2.open if low.endswith('.bz2') else gzip.open if low.endswith('.gz') else \
        lzma.open if low.endswith('.xz') else open
    with opener(path, 'rb') as f:
        return f.read()


def first_packet(path):
    """讀檔頭判斷是否為 MODIS 封包；回傳 (APID, 時間 datetime, 封包長度) 或 None。"""
    low = path.lower()
    opener = bz2.open if low.endswith('.bz2') else gzip.open if low.endswith('.gz') else \
        lzma.open if low.endswith('.xz') else open
    try:
        with opener(path, 'rb') as f:
            h = f.read(16)
    except (OSError, EOFError, lzma.LZMAError, ValueError):
        return None
    if len(h) < 16:
        return None
    apid = ((h[0] & 0x07) << 8) | h[1]
    ln = ((h[4] << 8) | h[5]) + 7
    if (h[0] >> 5) != 0 or apid != APID_MODIS or ln not in (LONG, SHORT):
        return None
    day = (h[6] << 8) | h[7]
    ms = int.from_bytes(h[8:12], 'big')
    return apid, EPOCH_1958 + datetime.timedelta(days=day, milliseconds=ms), ln


def split_packets(data):
    """依主標頭長度切封包 (長度不合理時往後找下一個 APID 64 的標頭)。回傳 offsets、lengths。"""
    offs, lens = [], []
    p, n = 0, len(data)
    while p + 6 <= n:
        ln = ((data[p + 4] << 8) | data[p + 5]) + 7
        if ln not in (LONG, SHORT) or (((data[p] & 0x07) << 8) | data[p + 1]) != APID_MODIS:
            q = p + 1
            while q + 6 <= n:
                if (((data[q] & 0x07) << 8) | data[q + 1]) == APID_MODIS and \
                        ((data[q + 4] << 8) | data[q + 5]) + 7 in (LONG, SHORT):
                    break
                q += 1
            p = q
            continue
        if p + ln > n:
            break
        offs.append(p)
        lens.append(ln)
        p += ln
    return np.array(offs, np.int64), np.array(lens, np.int32)


def words(b, offs, widx):
    """多個封包的指定 12-bit 字：b (uint8)、offs (P,)、widx (K,) -> (P, K) uint16。"""
    widx = np.asarray(widx)
    base = offs[:, None] + 3 * (widx // 2)[None, :]
    even = (widx % 2 == 0)[None, :]
    b0 = b[base].astype(np.uint16)
    b1 = b[base + 1].astype(np.uint16)
    b2 = b[base + 2].astype(np.uint16)
    return np.where(even, (b0 << 4) | (b1 >> 4), ((b1 & 0x0F) << 8) | b2).astype(np.uint16)


def checksum_ok(b, offs, ndata, chunk=20000):
    """OCSSW check_checksum：資料字 (12..12+ndata) 加總 (16-bit，溢位忽略) 右移 4 bits = 第 12+ndata 字。"""
    ok = np.zeros(len(offs), bool)
    widx = np.arange(12, 13 + ndata)
    for i in range(0, len(offs), chunk):
        w = words(b, offs[i:i + chunk], widx).astype(np.uint32)
        s = (w[:, :ndata].sum(axis=1) & 0xFFFF) >> 4
        ok[i:i + chunk] = s == w[:, ndata]
    return ok


def _bits(pkt, start_byte, start_bit, nbits):
    end_byte = start_byte + (start_bit + nbits - 1) // 8
    v = int.from_bytes(bytes(pkt[start_byte:end_byte + 1]), 'big')
    total = (end_byte - start_byte + 1) * 8
    return (v >> (total - start_bit - nbits)) & ((1 << nbits) - 1)


# 遙測欄位 (OCSSW ENG_DATA_LIST_AQUA V6.1.9)：名稱 -> (vdata 索引, 位元數, 位元位置)
#   vdata 0~47：E2P1 的 HK (位置自資料區起算 = byte 18)；3~14 依主週期 mod 8、15~47 為主週期 0~32
#   vdata 51 以後：E1P2 的科學工程資料 (位置 - 144 bits 自 byte 18 起算 = 封包內絕對位元)
TELEMETRY = {
    **{'TP_BB_TEMP%02d' % (k + 1): (51, 12, 2432 + 12 * k) for k in range(12)},
    'TP_SA_RCT1_MIRE': (67, 12, 4084), 'TP_SA_RCT2_MIRE': (67, 12, 4096),
    'TA_RC_LWIR_CFPAE': (67, 12, 4042), 'TA_RC_SMIR_CFPAE': (67, 12, 4054),
    'TA_AO_VIS_FPAE': (67, 12, 4030), 'TA_AO_NIR_FPAE': (67, 12, 4018),
    'CR_CP_A_ON_M': (4, 1, 372), 'CR_CP_B_ON_M': (4, 1, 373),
    'TP_AO_SMIR_OBJ': (15, 12, 496), 'TP_AO_LWIR_OBJ': (15, 12, 460),
    'TP_AO_SMIR_LENS': (15, 12, 484), 'TP_AO_LWIR_LENS': (15, 12, 448),
    'TP_MF_CALBKHD_SR': (18, 9, 448), 'TP_MF_CVR_OP_SR': (18, 9, 457),
    'TP_SR_SNOUT': (38, 9, 466), 'TP_MF_Z_BKHD_BB': (19, 9, 466),
    'CR_RC_CFPA_T1SET': (11, 1, 344), 'CR_RC_CFPA_T3SET': (11, 1, 345),
    'CR_RC_LWHTR_ON': (11, 1, 350), 'CR_RC_SMHTR_ON': (11, 1, 354),
    'CR_DR_NAD_OPEN': (6, 1, 343), 'CR_DR_NAD_CLSD': (6, 1, 341),
    'CR_PVLWA_ECAL_ON': (9, 1, 381), 'CR_PVLWB_ECAL_ON': (9, 1, 383),
    'CR_PVSMA_ECAL_ON': (10, 1, 407), 'CR_PVSMB_ECAL_ON': (10, 1, 409),
    'CR_PVNIRA_ECALON': (10, 1, 394), 'CR_PVNIRB_ECALON': (10, 1, 395),
    'CR_PVVISA_ECALON': (10, 1, 420), 'CR_PVVISB_ECALON': (10, 1, 421),
}
_X_OF_7 = {0: (3,), 1: (4,), 2: (5,), 3: (6, 7, 8), 4: (9, 10), 5: (11, 12), 6: (13,), 7: (14,)}


def _hk_vdatas(mc):
    out = {0, 1, 2}
    if mc <= 32:
        out.add(mc + 15)
    out.update(_X_OF_7[mc % 8])
    return out


# ---- 一個 PDS 檔 ---------------------------------------------------------------------------------
class Pds:
    """一個 MODIS L0 PDS 檔 (例如 LAADS 的 MYD00F.*.001.PDS.bz2)：封包索引、掃描分段、波段資料與遙測。"""

    def __init__(self, path):
        self.path = path
        data = read_bytes(path)
        self.b = np.frombuffer(data, np.uint8)
        offs, lens = split_packets(data)
        b = self.b
        o = offs
        self.offs, self.lens = offs, lens
        self.apid = ((b[o] & 0x07).astype(np.int32) << 8) | b[o + 1]
        self.seqflag = b[o + 2] >> 6
        day = (b[o + 6].astype(np.int64) << 8) | b[o + 7]
        ms = (b[o + 8].astype(np.int64) << 24) | (b[o + 9].astype(np.int64) << 16) | \
             (b[o + 10].astype(np.int64) << 8) | b[o + 11]
        us = (b[o + 12].astype(np.int64) << 8) | b[o + 13]
        self.t = day * 86400.0 + ms / 1e3 + us / 1e6          # 1958-01-01 起的秒 (UTC 曆秒)
        b14 = b[o + 14]
        self.type = (b14 >> 4) & 0x07
        self.scancnt = (b14 >> 1) & 0x07
        self.mirror = b14 & 0x01
        b15 = b[o + 15].astype(np.int32)
        b16 = b[o + 16].astype(np.int32)
        self.srcflag = b15 >> 7
        self.earth_frame = ((b15 & 0x7F) << 4) | (b16 >> 4)
        self.cal_type = (b15 >> 5) & 0x03
        self.cal_frame = ((b15 & 0x03) << 4) | (b16 >> 4)
        sci = self.type <= 1
        self.ok = np.ones(len(o), bool)
        for ln, nd in ((LONG, 415), (SHORT, 171)):
            sel = np.where(sci & (lens == ln))[0]
            if len(sel):
                self.ok[sel] = checksum_ok(b, o[sel], nd)
        self.nbad = int((~self.ok).sum())
        # 掃描：scan count 連續相同的一段
        cut = np.r_[0, np.where(np.diff(self.scancnt) != 0)[0] + 1, len(o)]
        self.scan_of = np.repeat(np.arange(len(cut) - 1), np.diff(cut))
        ns = self.nscan = len(cut) - 1
        ev = (self.srcflag == 0) & sci & self.ok
        self.t_ev = np.full(ns, np.nan)
        self.mirror_side = np.full(ns, -1, np.int8)
        self.day = np.zeros(ns, bool)
        for s in range(ns):
            i = np.arange(cut[s], cut[s + 1])
            e = i[ev[i]]
            if len(e):
                self.t_ev[s] = self.t[e].min()
                self.mirror_side[s] = self.mirror[e[0]]
                self.day[s] = (self.type[e] == TYPE_DAY).mean() > 0.5
        self._tel = None

    # ---- 時間 ------------------------------------------------------------------------------
    @property
    def start(self):
        return EPOCH_1958 + datetime.timedelta(seconds=float(np.nanmin(self.t_ev)))

    def tai93(self):
        """每次掃描的 EV 起始時間 (TAI93 秒，同 MYD03 'EV start time')。"""
        naive = self.t_ev - NAIVE_1993
        return naive + tai_utc(self.t_ev) - 27.0

    # ---- 波段資料 --------------------------------------------------------------------------
    def _layout(self, group, bi, night_pkt=False):
        """一個封包中某波段的 (字索引, 第一包的 line, 第二包的 line, 樣本)。"""
        ndet, nsub, _ = GROUPS[group]
        if night_pkt:                                            # 夜間封包：10 偵測器 x 17 波段
            det = np.arange(10)
            return 12 + det * 17 + bi, 9 - det, 9 - det, np.zeros(10, int)
        widx, l1, l2, smp = [], [], [], []
        for j in range(5):
            if group == '250m':
                for s in range(4):
                    for d in range(4):
                        widx.append(12 + j * 83 + bi * 16 + s * 4 + d)
                        l1.append(39 - (j * 4 + d))
                        l2.append(39 - ((j + 5) * 4 + d))
                        smp.append(s)
            elif group == '500m':
                for s in range(2):
                    for d in range(2):
                        widx.append(12 + j * 83 + 32 + bi * 4 + s * 2 + d)
                        l1.append(19 - (j * 2 + d))
                        l2.append(19 - ((j + 5) * 2 + d))
                        smp.append(s)
            else:
                widx.append(12 + j * 83 + (52 if group == '1kmday' else 66) + bi)
                l1.append(9 - j)
                l2.append(9 - (j + 5))
                smp.append(0)
        return np.array(widx), np.array(l1), np.array(l2), np.array(smp)

    def _scatter(self, out, sel, group, bi, frame_of, night_pkt=False):
        ndet, nsub, _ = GROUPS[group]
        if not len(sel):
            return
        widx, l1, l2, smp = self._layout(group, bi, night_pkt)
        w = words(self.b, self.offs[sel], widx)                  # (P, K)
        s = self.scan_of[sel][:, None]
        line = np.where((self.seqflag[sel] == 2)[:, None], l2[None, :], l1[None, :])
        fr = frame_of[:, None] * nsub + smp[None, :]
        good = (frame_of >= 0)[:, None] & (fr < out.shape[2])
        s, line, fr, w = np.broadcast_arrays(s, line, fr, w)
        g = np.broadcast_to(good, w.shape)
        out[s[g], line[g], fr[g]] = w[g]

    def ev(self, band):
        """地球影像計數 (nscan, ndet, 1354·nsub) uint16；缺值 65535。"""
        group, bi = band_group(band)
        ndet, nsub, _ = GROUPS[group]
        out = np.full((self.nscan, ndet, NFRAME * nsub), 0xFFFF, np.uint16)
        evp = (self.srcflag == 0) & self.ok
        sel = np.where(evp & (self.type == TYPE_DAY) & (self.lens == LONG))[0]
        self._scatter(out, sel, group, bi, self.earth_frame[sel] - 1)
        if group == '1kmnight':
            sel = np.where(evp & (self.type == TYPE_NIGHT) & (self.lens == SHORT))[0]
            self._scatter(out, sel, group, bi, self.earth_frame[sel] - 1, night_pkt=True)
        return out

    def obc(self, band, target):
        """定標扇區計數 (nscan, ndet, 50·nsub)；target = CAL_BB / CAL_SV / CAL_SD。"""
        group, bi = band_group(band)
        ndet, nsub, _ = GROUPS[group]
        out = np.full((self.nscan, ndet, 50 * nsub), 0xFFFF, np.uint16)
        sel = np.where((self.srcflag == 1) & (self.cal_type == target) & (self.lens == LONG) &
                       (self.type <= 1) & self.ok)[0]
        self._scatter(out, sel, group, bi, self.cal_frame[sel] - 1)
        return out

    # ---- 遙測 ------------------------------------------------------------------------------
    def telemetry(self):
        """每次掃描的遙測 {名稱: (nscan,) float}；沒有更新的掃描沿用前一次的值 (開頭以後面的值補)。"""
        if self._tel is not None:
            return self._tel
        ns = self.nscan
        tel = {k: np.full(ns, np.nan) for k in TELEMETRY}
        e2 = np.where((self.type == TYPE_ENG2) & (self.seqflag == 1))[0]
        e1 = np.where((self.type == TYPE_ENG1) & (self.seqflag == 2))[0]
        for k in e2:
            pkt = self.b[self.offs[k]:self.offs[k] + self.lens[k]]
            s = self.scan_of[k]
            for prior in (True, False):                          # 目前值覆蓋先前值
                base = 82 if prior else 18
                mc = _bits(pkt, base, 0, 6)
                vds = _hk_vdatas(mc)
                for name, (vd, nb, pos) in TELEMETRY.items():
                    if vd < 48 and vd in vds:
                        p = pos + (512 if prior else 0)
                        tel[name][s] = _bits(pkt, p // 8 + 18, p % 8, nb)
        for k in e1:
            pkt = self.b[self.offs[k]:self.offs[k] + self.lens[k]]
            s = self.scan_of[k]
            for name, (vd, nb, pos) in TELEMETRY.items():
                if vd >= 51:
                    tel[name][s] = _bits(pkt, pos // 8, pos % 8, nb)
        for v in tel.values():
            fill_forward(v)
        self._tel = tel
        return tel


def fill_forward(v):
    """NaN 以前一個有效值補，開頭以後面第一個有效值補 (就地)。"""
    ok = np.isfinite(v)
    if not ok.any():
        return v
    idx = np.where(ok, np.arange(len(v)), 0)
    np.maximum.accumulate(idx, out=idx)
    first = np.argmax(ok)
    idx[:first] = first
    v[:] = v[idx]
    return v


def tai_utc(t1958):
    """1958 起 UTC 曆秒 -> 當時的 TAI-UTC。"""
    from satima.po import obstime
    t = np.datetime64(EPOCH_1958, 'us') + (np.nan_to_num(np.asarray(t1958, float)) * 1e6).astype('timedelta64[us]')
    return obstime.tai_minus_utc(t)


# ---- 查找表 --------------------------------------------------------------------------------------
LUT_NAMES = {'emiss': 'MYD02_Emissive_LUTs', 'refl': 'MYD02_Reflective_LUTs', 'qa': 'MYD02_QA_LUTs'}   # Aqua；Terra 為 MOD02_


def lut_name(kind, satellite='AQUA'):
    return SAT_PREFIX[satellite] + LUT_NAMES[kind][3:]
LUT_FAMILIES = {'C6.1': 'MCST Collection 6.1 (LAADS 061)', 'C7': 'MCST Collection 7 (LAADS 007)',
                'OC': 'OB.DAAC / OCSSW ocean color'}
_LUT_CACHE = {}
_LUT_RE = re.compile(r'^M[OY]D02_(?:Emissive|Reflective|QA)_LUTs\.V(?P<ver>[0-9][0-9A-Za-z._]*?)\.(?P<ext>hdf|nc)$')


def lut_version(name):
    """檔名 -> (家族 'C6.1' / 'C7' / 'OC'，版本字串，排序鍵)；不是 LUT 檔時回傳 None。
    MYD02_Reflective_LUTs.V6.2.3.57.hdf (MCST C6.1)、.V7.0.19.20.nc (MCST C7)、.V6.2.1.119_OC_v5.hdf (OB.DAAC)。"""
    m = _LUT_RE.match(name)
    if not m:
        return None
    ver = m.group('ver')
    fam = 'OC' if '_OC' in ver.upper() else ('C7' if ver.startswith('7.') else 'C6.1')
    return fam, ver, tuple(int(x) for x in re.findall(r'\d+', ver))


def normalize_lut_choice(choice):
    """設定檔 [modis] lut 的值 -> 家族名稱 ('C6.1' / 'C7' / 'OC') 或版本字串 (例如 '6.2.3.57')。"""
    c = str(choice).strip()
    u = c.upper().replace(' ', '')
    if u in ('C6.1', 'C61', '6.1', 'COLLECTION6.1', '061'):
        return 'C6.1'
    if u in ('C7', '7', 'COLLECTION7', '007', 'C7.0'):
        return 'C7'
    if u in ('OC', 'OBPG', 'OCSSW'):
        return 'OC'
    return c[1:] if c[:1] in 'Vv' else c


def lut_path(lut_dir, kind, choice='C6.1', satellite='AQUA'):
    """conversion_table/MODIS 中符合 choice 的 MYD02_*_LUTs (家族中版本號最大的，或指定版本)。"""
    want = normalize_lut_choice(choice)
    found = []
    for n in (os.listdir(lut_dir) if os.path.isdir(lut_dir) else ()):
        if not n.startswith(lut_name(kind, satellite)):
            continue
        v = lut_version(n)
        if v and (v[0] == want or v[1] == want):
            found.append((v[2], n))
    if not found:
        have = sorted({lut_version(n)[1] for n in (os.listdir(lut_dir) if os.path.isdir(lut_dir) else ())
                       if n.startswith(lut_name(kind, satellite)) and lut_version(n)})
        raise FileNotFoundError(tr('找不到 MODIS 定標查找表 %s ([modis] lut = "%s"；資料夾 %s；現有版本：%s)；'
                                   '請執行 python tools/fetch_modis_luts.py',
                                   'MODIS calibration LUT %s not found ([modis] lut = "%s"; folder %s; available: %s); '
                                   'run python tools/fetch_modis_luts.py')
                                % (lut_name(kind, satellite), choice, lut_dir, ', '.join(have) or '-'))
    return os.path.join(lut_dir, max(found)[1])


def _read_lut_vars(path):
    """(名稱, 陣列, 屬性 dict) 逐一產生；HDF4 (.hdf) 與 netCDF4 (.nc，C7) 兩種格式。"""
    if path.endswith('.nc'):
        import netCDF4
        with netCDF4.Dataset(path) as f:
            f.set_auto_mask(False)
            for name, v in f.variables.items():
                yield name, v[:], {k: v.getncattr(k) for k in v.ncattrs()}
        return
    from pyhdf.SD import SD
    f = SD(path)
    try:
        for name in f.datasets():
            d = f.select(name)
            yield name, d[:], d.attributes()
            d.endaccess()
    finally:
        f.end()


def load_lut(path, tai93):
    """讀 LUT 的全部變數；時間相依的 (屬性 algorithm = 1 階梯 / 2 分段線性、times) 取 tai93 當時的值。"""
    key = (path, round(float(tai93) / 600.))
    if key in _LUT_CACHE:
        return _LUT_CACHE[key]
    out = {}
    for name, a, at in _read_lut_vars(path):
        alg = int(np.ravel(at.get('algorithm', 0))[0])
        if alg in (1, 2):
            times = np.atleast_1d(np.array(at.get('times', [0.]), float))
            if len(times) > 1:
                k = int(np.clip(np.searchsorted(times, tai93, side='right') - 1, 0, len(times) - 1))
                if alg == 2 and k + 1 < len(times) and tai93 >= times[0]:
                    w = (tai93 - times[k]) / (times[k + 1] - times[k])
                    a = a[k] * (1 - w) + a[k + 1] * w
                else:
                    a = a[k]
            else:
                a = a[0]
        out[name] = np.asarray(a)
    v = lut_version(os.path.basename(path))
    out['_family'] = v[0] if v else ''
    out['_satellite'] = 'TERRA' if os.path.basename(path).upper().startswith('MOD') else 'AQUA'
    _LUT_CACHE[key] = out
    return out


# ---- 溫度 (Preprocess.c Read_Convert_Temperatures、Compute_BB_Temperature；Aqua FM1 係數) -----------------
RP = 2.0e7
V0 = {0: -3.225313, 1: -3.228853}
I_BB = {0: 0.000333193, 1: 0.000334205}
C_FP1 = [-5.8639e+01, 3.6188e-02, 2.6495e-06, -1.3749e-09, 1.7933e-13, 0.]
C_FP2 = [-5.8907e+01, 3.5310e-02, 2.8666e-06, -1.3021e-09, 1.5744e-13, 0.]
C_FP3 = [[4.9904e+01, 1.8157e-02, -6.8273e-07, 1.0882e-10, -7.0948e-15, 0.],
         [4.9832e+01, 1.8200e-02, -7.0521e-07, 1.1395e-10, -7.5264e-15, 0.],
         [4.9762e+01, 1.8208e-02, -7.0835e-07, 1.1460e-10, -7.5779e-15, 0.]]
C_FP4 = [[8.0049e+01, 1.4429e-03, -2.0639e-09, 2.0749e-14, 0., 0.],
         [8.2079e+01, 1.4374e-03, -2.0972e-09, 3.9308e-14, 0., 0.],
         [8.5062e+01, 1.4287e-03, -1.8224e-09, 9.6394e-14, 0., 0.]]
C_MIR = {0: [8.6330e+01, -6.9256e-02, 4.0275e-05, -1.6550e-08, 3.5331e-12, -3.1087e-16],
         1: [8.7354E+01, -7.0526E-02, 4.1313E-05, -1.6883E-08, 3.5664E-12, -3.0902E-16]}
C_CAV = {0: [8.6334e+01, -5.5420e-01, 2.5791e-03, -8.4794e-06, 1.4482e-08, -1.0193e-11],
         1: [8.7352e+01, -5.6419e-01, 2.6441e-03, -8.6454e-06, 1.4614e-08, -1.0132e-11]}
C_INS = C_MIR
BB_A = np.array([
    [1.056236E-03, 2.599020E-04, -5.425454E-08, 1.415182E-07], [1.044243E-03, 2.644832E-04, -5.928912E-07, 1.628909E-07],
    [1.047991E-03, 2.626818E-04, -3.507229E-07, 1.533612E-07], [1.023606E-03, 2.710050E-04, -1.348365E-06, 1.935789E-07],
    [9.557013E-04, 2.970908E-04, -4.471715E-06, 3.073990E-07], [9.921567E-04, 2.816634E-04, -2.570464E-06, 2.376100E-07],
    [9.778825E-04, 2.874839E-04, -3.200168E-06, 2.605131E-07], [9.724649E-04, 2.883692E-04, -3.300496E-06, 2.659593E-07],
    [1.061567E-03, 2.579380E-04, 1.435982E-07, 1.358619E-07], [1.048034E-03, 2.628100E-04, -3.993544E-07, 1.539620E-07],
    [1.103644E-03, 2.444421E-04, 1.686106E-06, 7.536176E-08], [1.083254E-03, 2.507835E-04, 9.546836E-07, 1.038510E-07]])


# Terra (PFM)：OCSSW l1bgen_modist PreprocessP.h Engineering_Coefficients_PFM (SBRS Doc. 151840 REV C, T20-5A / T20-6A)；
# 鏡面、腔體、儀器溫度的 A / B 兩側共用同一組
_PFM_MIR = [8.6953e+01, -7.0286e-02, 4.1191e-05, -1.6989e-08, 3.6372e-12, -3.2037e-16]
_PFM_CAV = [8.6954e+01, -5.6241e-01, 2.6375e-03, -8.7030e-06, 1.4904e-08, -1.0501e-11]
ENG = {
    'AQUA': dict(V0=V0, I_BB=I_BB, C_FP1=C_FP1, C_FP2=C_FP2, C_FP3=C_FP3, C_FP4=C_FP4, C_MIR=C_MIR, C_CAV=C_CAV,
                 C_INS=C_INS, BB_A=BB_A),
    'TERRA': dict(
        V0={0: -3.216341, 1: -3.215385}, I_BB={0: 0.000332142, 1: 0.000332376},
        C_FP1=[-5.8957e+01, 3.5611e-02, 2.7192e-06, -1.2548e-09, 1.4924e-13, 0.],
        C_FP2=[-5.7755e+01, 3.5526e-02, 2.8295e-06, -1.2865e-09, 1.5373e-13, 0.],
        C_FP3=[[4.9970e+01, 1.8360e-02, -9.1174e-07, 1.7673e-10, -1.3356e-14, 0.],
               [4.9912e+01, 1.8426e-02, -9.6036e-07, 1.9249e-10, -1.5208e-14, 0.],
               [4.9846e+01, 1.8413e-02, -9.4652e-07, 1.8741e-10, -1.4575e-14, 0.]],
        C_FP4=[[8.0062e+01, 1.4493e-03, -6.8684e-09, 1.9367e-12, -2.5410e-16, 0.],
               [8.2050e+01, 1.4442e-03, -5.6085e-09, 1.0498e-12, -1.0151e-16, 0.],
               [8.5048e+01, 1.4388e-03, -8.8412e-09, 2.5727e-12, -2.9433e-16, 0.]],
        C_MIR={0: _PFM_MIR, 1: _PFM_MIR}, C_CAV={0: _PFM_CAV, 1: _PFM_CAV}, C_INS={0: _PFM_MIR, 1: _PFM_MIR},
        BB_A=np.array([
            [9.298819E-04, 3.028024E-04, -4.973001E-06, 3.284554E-07], [9.521969E-04, 2.972846E-04, -4.348669E-06, 3.039369E-07],
            [9.614388E-04, 2.905839E-04, -3.482982E-06, 2.769668E-07], [9.533260E-04, 2.949576E-04, -4.035258E-06, 2.947707E-07],
            [9.946773E-04, 2.814390E-04, -2.494828E-06, 2.345659E-07], [9.808668E-04, 2.872997E-04, -3.192201E-06, 2.592090E-07],
            [9.699586E-04, 2.888108E-04, -3.350490E-06, 2.674701E-07], [9.550755E-04, 2.944409E-04, -3.996653E-06, 2.917877E-07],
            [9.491089E-04, 2.977076E-04, -4.445135E-06, 3.096761E-07], [1.011649E-03, 2.766499E-04, -1.983597E-06, 2.138617E-07],
            [1.028646E-03, 2.700306E-04, -1.171597E-06, 1.830096E-07], [1.001408E-03, 2.788388E-04, -2.210990E-06, 2.223562E-07]])),
}


def _poly(c, x):
    x = np.asarray(x, float)
    return c[0] + x * (c[1] + x * (c[2] + x * (c[3] + x * (c[4] + x * c[5]))))


def temperatures(tel, emiss, satellite='AQUA'):
    """每次掃描的 T_bb、T_mir、T_cav、T_ins、T_fp[4] (K)。emiss = 熱紅外 LUT；工程係數依衛星 (Aqua FM1 / Terra PFM)。"""
    e = ENG[satellite]
    V0, I_BB, BB_A = e['V0'], e['I_BB'], e['BB_A']
    C_MIR, C_CAV, C_INS = e['C_MIR'], e['C_CAV'], e['C_INS']
    C_FP1, C_FP2, C_FP3, C_FP4 = e['C_FP1'], e['C_FP2'], e['C_FP3'], e['C_FP4']
    ns = len(tel['TP_BB_TEMP01'])
    cp = np.where((tel['CR_CP_A_ON_M'] == 1) & (tel['CR_CP_B_ON_M'] == 0), 0, 1)
    T = {k: np.zeros(ns) for k in ('T_bb', 'T_mir', 'T_cav', 'T_ins')}
    T['T_fp'] = np.zeros((4, ns))
    flags_mir, flags_cav, flags_ins = emiss['T_mir_function_flag'], emiss['T_cav_function_flag'], emiss['T_ins_function_flag']
    for s in range(ns):
        c = int(cp[s])
        tb = []
        w = []
        for k in range(12):
            dn = tel['TP_BB_TEMP%02d' % (k + 1)][s]
            if 0 < dn < 4095:
                Rc = (5.0 * dn / 4096.0 - (V0[c] + 2.5)) / I_BB[c]
                lnR = np.log(Rc * RP / (RP - Rc))
                tb.append(1.0 / (BB_A[k, 0] + lnR * (BB_A[k, 1] + lnR * (BB_A[k, 2] + lnR * BB_A[k, 3]))))
                w.append(emiss['BB_Weight'][k])
        tb, w = np.array(tb), np.array(w, float)
        if w.sum() > 1:
            x = w * tb
            m = x.sum() / w.sum()
            sd = np.sqrt(abs((x * x).sum() - x.sum() ** 2 / w.sum()) / (w.sum() - 1))
            keep = np.abs(tb - m) <= 3 * sd if sd >= 1e-6 else np.ones(len(tb), bool)
            T['T_bb'][s] = (w[keep] * tb[keep]).sum() / w[keep].sum() if w[keep].sum() > 1e-20 else m
        elif len(tb):
            T['T_bb'][s] = tb.mean()
        mir = [_poly(C_MIR[c], tel[n][s]) + 273.15 for j, n in enumerate(('TP_SA_RCT1_MIRE', 'TP_SA_RCT2_MIRE'))
               if flags_mir[j] and 0 < tel[n][s] < 4095]
        T['T_mir'][s] = np.mean(mir) if mir else float(emiss['T_mir_default'][0])
        cav = [_poly(C_CAV[c], tel[n][s]) + 273.15
               for j, n in enumerate(('TP_MF_CALBKHD_SR', 'TP_SR_SNOUT', 'TP_MF_Z_BKHD_BB', 'TP_MF_CVR_OP_SR'))
               if flags_cav[j] and 0 < tel[n][s] < 511]
        T['T_cav'][s] = np.mean(cav) if cav else float(emiss['T_cav_default'][0])
        ti = -1.
        for j, n in enumerate(('TP_AO_SMIR_OBJ', 'TP_AO_LWIR_OBJ', 'TP_AO_SMIR_LENS', 'TP_AO_LWIR_LENS')):
            v = tel[n][s]
            if 0 < v < 4095 and flags_ins[j] and ti <= 0:
                ti = _poly(C_INS[c], v) + 273.15 + emiss['T_ins_offset'][j]
        T['T_ins'][s] = ti if ti > 0 else float(emiss['T_ins_default'][0])
        t1, t3 = tel['CR_RC_CFPA_T1SET'][s], tel['CR_RC_CFPA_T3SET'][s]
        lw, sm = tel['CR_RC_LWHTR_ON'][s], tel['CR_RC_SMHTR_ON'][s]
        sps = 0 if (lw == 0 and sm == 0) or (t1 == 1 and t3 == 0) else (1 if (t1 == 0 and t3 == 0) else 2)
        T['T_fp'][0, s] = _poly(C_FP1, tel['TA_AO_VIS_FPAE'][s]) + 273.15 if 0 < tel['TA_AO_VIS_FPAE'][s] < 4095 else 0
        T['T_fp'][1, s] = _poly(C_FP2, tel['TA_AO_NIR_FPAE'][s]) + 273.15 if 0 < tel['TA_AO_NIR_FPAE'][s] < 4095 else 0
        T['T_fp'][2, s] = _poly(C_FP3[sps], tel['TA_RC_SMIR_CFPAE'][s]) if 0 < tel['TA_RC_SMIR_CFPAE'][s] < 4095 else 0
        T['T_fp'][3, s] = _poly(C_FP4[sps], tel['TA_RC_LWIR_CFPAE'][s]) if 0 < tel['TA_RC_LWIR_CFPAE'][s] < 4095 else 0
    return T


# ---- 太空/黑體平均 (Get_DN_Avg_SDev_Rejects 與 _LowN) ---------------------------------------------
def dn_average(x, first, n, step=1, sub=0, moon=None, n_moon=0):
    """x: (nscan, ndet, frames)。每次掃描每個偵測器：取 first.. 的 n 個 frame (間隔 step，起點加 sub)，
    有效 (0~4094) 的平均 3σ 剔除一次後再平均；moon[s] 為 True 的掃描改用全部 50 個中最低的 n_moon 個。"""
    idx = first * step + sub + step * np.arange(n)
    v = x[..., idx].astype(float)
    v[(v < 0) | (v > 4094)] = np.nan
    out = _avg_reject(v)
    if moon is not None and moon.any():
        allf = x[moon][..., sub + step * np.arange(50)].astype(float)
        allf[(allf < 0) | (allf > 4094)] = np.inf
        low = np.sort(allf, axis=-1)[..., :n_moon]
        low[~np.isfinite(low)] = np.nan
        out[moon] = _avg_reject(low)
    return out


def _avg_reject(v):
    with np.errstate(invalid='ignore'):
        cnt = np.isfinite(v).sum(-1)
        m = np.nanmean(v, -1, keepdims=True)
        sd = np.nanstd(v, -1, ddof=1, keepdims=True)
        v = np.where(np.abs(v - m) > 3 * sd, np.nan, v)
        out = np.nanmean(v, -1)
    out[cnt < 2] = np.nan
    return out


# ---- 普朗克 (RSR 加權) ---------------------------------------------------------------------------
C1, C2 = 1.19106e+8, 1.43879e+4


class Planck:
    """每個熱紅外偵測器 (160) 的 L(T) 表 (Calculate_Planck 的梯形權重)。"""

    def __init__(self, emiss):
        self.T = np.arange(150.0, 360.0, 0.05)
        self.L = np.zeros((160, len(self.T)))
        for d in range(160):
            n = int(emiss['NWL'][d])
            wl = emiss['WAVELENGTH'][d, :n].astype(float)
            rsr = emiss['RSR'][d, :n].astype(float)
            dw = np.empty(n)
            dw[0], dw[-1] = 0.5 * (wl[1] - wl[0]), 0.5 * (wl[-1] - wl[-2])
            dw[1:-1] = 0.5 * (wl[2:] - wl[:-2])
            L = C1 / wl[None, :] ** 5 / (np.exp(C2 / (wl[None, :] * self.T[:, None])) - 1)
            self.L[d] = (L * (rsr * dw)).sum(1) / (rsr * dw).sum()

    def __call__(self, d, T):
        return np.interp(T, self.T, self.L[d])


# ---- 熱紅外定標 ----------------------------------------------------------------------------------
BB_SAT_BANDS = {33: 0, 35: 1, 36: 2}


# ---- 熱紅外電子串音修正 (MCST L1B 6.2.3+ / C7；演算法同 OCSSW l1bgen_modist 的 PVLW 修正) ----------------------
# 接收波段 D 的 dn 減去 Σ_發送波段 Σ_發送偵測器 (c0 + c1·x + c2·x²)；EV 的 x 取發送波段在 frame F + (pos_接收 - pos_發送) 的 dn
# (無效為 0)，黑體的 x 取發送波段該次掃描的 dn_bb (> 0 才算)。係數表 PVLW_XT_coeff / MWIR_XT_coeff (接收, 偵測器, 發送, 偵測器, 3)。
XT_GROUPS = {
    'PVLW': ('PVLW_XT_coeff', [27, 28, 29, 30], [-5, -8, -11, -14]),         # Terra Preprocess.c 的 frame 相對位置
    # C7；由官方 C7 產品擬合 (B21 不發送也不接收，當基準)：Terra 2009-11-25 00:50 (B22/7、B23/0、B23/9 收 B20~26 全部偵測器)
    # 與 Aqua 1625 共用 (兩台同型)；舊值 [0, 0, 5, 7, -10, -14, -7] 是逐一調整卡在局部最小，Aqua B25 差 1.2 個間距
    'MWIR': ('MWIR_XT_coeff', [20, 21, 22, 23, 24, 25, 26], [2, 0, 7, 9, -10, -12, -7]),
}


def xt_group(band, emiss):
    """band 需要做的串音修正群組名稱 ('PVLW' / 'MWIR')，係數全為 0 或 LUT 沒有此表時回傳 None。
    Aqua 的 OC 查找表對應 OCSSW l1bgen_modisa (6.2.1)，該版沒有這兩項修正，所以也不做。"""
    if emiss.get('_satellite') == 'AQUA' and emiss.get('_family') == 'OC':
        return None
    for name, (tab, bands, _) in XT_GROUPS.items():
        if band in bands and tab in emiss and np.any(np.asarray(emiss[tab])[bands.index(band)] != 0):
            return name
    return None


XT_EDGE = 'mean3'          # 錯位後超出掃描範圍的 frame：'mean3' = 最邊 XT_EDGE_N 個 frame 的平均，'clamp' = 最邊的 frame，
XT_EDGE_N = 3              # 'skip' = 不修正 (見 xt_edge_mode)


def _edge_fill(x, xs, src, mode):
    """錯位後超出範圍 (src < 0 或 >= NFRAME) 的發送值：mean3 = 該側最邊 XT_EDGE_N 個 frame 的平均 (以 Terra C7 的 B24/0、
    B22/7、B23/0、B23/9 由官方輻射反推：頭尾的發送值為同一值，等於最邊 3 個 frame 的平均，與錯位幾個 frame 無關)。"""
    if mode != 'mean3':
        return xs
    lo, hi = src < 0, src >= NFRAME
    if lo.any():
        xs[..., lo] = x[..., :XT_EDGE_N].mean(axis=-1, keepdims=True)
    if hi.any():
        xs[..., hi] = x[..., NFRAME - XT_EDGE_N:].mean(axis=-1, keepdims=True)
    return xs


def xt_edge_mode(emiss):
    """錯位後超出 1354 frame 時的作法：Terra 的 C6.1 / OC (L1B 6.2.2，同 OCSSW l1bgen_modist) 不修正；Aqua 的 C6.1
    (6.2.3) 與兩顆衛星的 C7 用最邊 3 個 frame 的平均 (以官方產品驗證，見 _edge_fill；Aqua 用 skip 會差上百個間距)。"""
    if emiss.get('_satellite') == 'TERRA' and emiss.get('_family') in ('C6.1', 'OC'):
        return 'skip'
    return XT_EDGE


def pc_crosstalk(band, emiss, get_ev, get_obc, moon_of=None):
    """PC 波段串音 (Emissive_Cal.c / Preprocess.c 的 PCX，Terra 開啟、Aqua 關閉)：B32~B36 的 dn 減去
    PC_XT[0]·0.01·PC_XT[2]·dn31 - PC_XT[3]，dn31 = 同一偵測器 B31 的 dn (EV 取 frame F + PC_XT[1]，> 0 且在範圍內才修正；
    黑體取該次掃描的 dn_bb)。回傳 (黑體 (nscan, 10), EV (nscan, 10, 1354)) 或 (None, None)。"""
    if band not in (32, 33, 34, 35, 36) or 'PC_XT' not in emiss or int(np.ravel(emiss.get('PCX_correction_switch', [0]))[0]) != 1:
        return None, None
    c = np.asarray(emiss['PC_XT'], float)[band - 32]                 # (10, 4)
    sv, bb = get_obc(31, CAL_SV), get_obc(31, CAL_BB)
    DN_sv = dn_average(sv, int(emiss['SV_DN_first_frame_to_use'][0]), int(emiss['SV_DN_number_of_frames_to_use'][0]),
                       moon=moon_of(31) if moon_of else None, n_moon=int(emiss['SV_DN_moon_include_frames'][0]))
    DN_bb = dn_average(bb, int(emiss['BB_DN_first_frame_to_use'][0]), int(emiss['BB_DN_number_of_frames_to_use'][0]))
    k = c[:, 0] * 0.01 * c[:, 2]
    bb_corr = np.nan_to_num(k[None, :] * (DN_bb - DN_sv) - c[None, :, 3])
    DN = get_ev(31).astype(float)
    x = DN - DN_sv[:, :, None]
    x[(DN >= 4095) | ~np.isfinite(x)] = 0.
    ev_corr = np.zeros_like(x)
    f = np.arange(NFRAME)
    mode = xt_edge_mode(emiss)                              # 錯位後超出範圍：Terra C6.1 不修正、C7 用最邊 3 個 frame 的平均
    for D in range(10):
        src = f + int(round(c[D, 1]))
        ok = (src >= 0) & (src < NFRAME)
        xs = np.zeros((x.shape[0], NFRAME))
        if mode in ('clamp', 'mean3'):
            xs[:] = _edge_fill(x[:, D], x[:, D, np.clip(src, 0, NFRAME - 1)], src, mode)
        else:
            xs[:, ok] = x[:, D, src[ok]]
        ev_corr[:, D] = np.where(xs > 0, k[D] * xs - c[D, 3], 0.)
    return bb_corr, ev_corr


def teb_crosstalk(band, emiss, get_ev, get_obc, moon_of=None, pos=None, edge=None):
    """band 的串音修正量：(黑體 dn (nscan, 10), EV dn (nscan, 10, 1354))；不需修正時 (None, None)。
    get_ev(b) -> EV 計數 (nscan, 10, 1354)；get_obc(b, CAL_BB / CAL_SV) -> (nscan, 10, 50)；moon_of(b) -> 月亮在太空視窗的掃描。"""
    if band in (32, 33, 34, 35, 36):
        return pc_crosstalk(band, emiss, get_ev, get_obc, moon_of)
    name = xt_group(band, emiss)
    if name is None:
        return None, None
    tab, bands, pos0 = XT_GROUPS[name]
    pos = pos0 if pos is None else pos
    C = np.asarray(emiss[tab], float)[bands.index(band)]         # (10, 發送波段, 10, 3)
    bb_corr = ev_corr = None
    for j, b2 in enumerate(bands):
        c = C[:, j]                                              # (接收偵測器, 發送偵測器, 3)
        if not np.any(c):
            continue
        sv, bb = get_obc(b2, CAL_SV), get_obc(b2, CAL_BB)
        DN_sv = dn_average(sv, int(emiss['SV_DN_first_frame_to_use'][0]), int(emiss['SV_DN_number_of_frames_to_use'][0]),
                           moon=moon_of(b2) if moon_of else None, n_moon=int(emiss['SV_DN_moon_include_frames'][0]))
        DN_bb = dn_average(bb, int(emiss['BB_DN_first_frame_to_use'][0]), int(emiss['BB_DN_number_of_frames_to_use'][0]))
        xb = DN_bb - DN_sv
        okb = np.isfinite(xb) & (xb > 0)
        xb = np.where(okb, xb, 0.)
        t = np.einsum('dk,sk->sd', c[..., 0], okb) + np.einsum('dk,sk->sd', c[..., 1], xb) + \
            np.einsum('dk,sk->sd', c[..., 2], xb * xb)
        bb_corr = t if bb_corr is None else bb_corr + t
        DN = get_ev(b2).astype(float)
        x = DN - DN_sv[:, :, None]
        x[(DN >= 4095) | ~np.isfinite(x)] = 0.
        sh = pos[bands.index(band)] - pos[j]                     # 發送 frame = F + sh
        src = np.arange(NFRAME) + sh
        inr = (src >= 0) & (src < NFRAME)
        mode = edge or xt_edge_mode(emiss)
        if mode == 'reflect':
            src = np.where(src < 0, -src, np.where(src >= NFRAME, 2 * (NFRAME - 1) - src, src))
        elif mode == 'noshift':
            src = np.where(inr, src, np.arange(NFRAME))
        xs = _edge_fill(x, x[..., np.clip(src, 0, NFRAME - 1)], src, mode)
        t = c[..., 0].sum(1)[None, :, None] + np.einsum('dk,skf->sdf', c[..., 1], xs) + \
            np.einsum('dk,skf->sdf', c[..., 2], xs * xs)
        if mode == 'skip':
            t[..., ~inr] = 0.
        ev_corr = t if ev_corr is None else ev_corr + t
    return bb_corr, ev_corr


def teb_b1(band, ev_obc, mirror, T, emiss, planck, moon=None, t_ev=None, dn_bb_xt=None):
    """一個熱紅外波段每次掃描、每個偵測器的 (a0, b1, a2, DN_sv, L_sm, RVS)；b1 已做同鏡面滑動平均。
    ev_obc = (bb, sv) 計數 (nscan, 10, 50)。t_ev (每次掃描的時間，秒)：滑動視窗依時間取 ±num_overlap 次掃描的長度，
    中間缺檔時不會混到相隔很遠的掃描；沒給時依掃描順序。dn_bb_xt：黑體 dn 的串音修正量 (teb_crosstalk)。"""
    be = EMISS_BANDS.index(band)
    bb, sv = ev_obc
    ns = len(mirror)
    frames = np.arange(NFRAME)
    bbf, svf = [int(x) for x in emiss['RVS_BB_SV_Frame_No']]
    DN_sv = dn_average(sv, int(emiss['SV_DN_first_frame_to_use'][0]), int(emiss['SV_DN_number_of_frames_to_use'][0]),
                       moon=moon, n_moon=int(emiss['SV_DN_moon_include_frames'][0]))
    DN_bb = dn_average(bb, int(emiss['BB_DN_first_frame_to_use'][0]), int(emiss['BB_DN_number_of_frames_to_use'][0]))
    dn_bb = DN_bb - DN_sv
    if dn_bb_xt is not None:
        dn_bb = dn_bb - dn_bb_xt
    a0 = np.zeros((ns, 10))
    a2 = np.zeros((ns, 10))
    b1 = np.full((ns, 10), -1.0)
    rvs = np.zeros((10, 2, NFRAME))
    Lsm = np.zeros((ns, 10))
    nov = int(emiss['num_overlap_scans_b1'][0])
    for D in range(10):
        d = be * 10 + D
        c = emiss['RVS_TEB'][be, D]                              # (2 鏡面, 3 係數)
        rvs[D] = c[:, 0][:, None] + c[:, 1][:, None] * frames + c[:, 2][:, None] * frames ** 2
        Lsm[:, D] = planck(d, T['T_mir'])
        for s in range(ns):
            m = int(mirror[s])
            if m not in (0, 1):
                continue
            ti = T['T_ins'][s]
            a0[s, D] = emiss['A0'][0, m, d] + ti * (emiss['A0'][1, m, d] + ti * emiss['A0'][2, m, d])
            a2[s, D] = emiss['A2'][0, m, d] + ti * (emiss['A2'][1, m, d] + ti * emiss['A2'][2, m, d])
            if band == 21:
                b1[s, D] = emiss['Band_21_b1'][D, m]
                continue
            if band in BB_SAT_BANDS and 'BB_T_sat_switch_aqua' in emiss and int(emiss['BB_T_sat_switch_aqua'][0]) == 1 and \
                    T['T_bb'][s] > emiss['BB_T_sat_aqua'][BB_SAT_BANDS[band]]:
                i = BB_SAT_BANDS[band]
                b1[s, D] = emiss['BB_T_sat_default_b1_baseline_aqua'][i, D, m] * (
                    1 + emiss['BB_T_sat_default_b1_c1_aqua'][i, D, m] *
                    (T['T_fp'][3, s] - float(np.ravel(emiss['BB_T_sat_default_b1_Tlwir_baseline_aqua'])[0])))
                continue
            if not np.isfinite(dn_bb[s, D]) or dn_bb[s, D] < 1e-20:
                continue
            dT = emiss['delta_T_bb_beta'][d] * (T['T_cav'][s] - T['T_bb'][s]) + emiss['delta_T_bb_delta'][d]
            Lbb = planck(d, T['T_bb'][s] + dT)
            Lcav = planck(d, T['T_cav'][s])
            rbb, rsv = rvs[D, m, bbf], rvs[D, m, svf]
            eps = emiss['epsilon_bb'][d]
            dLbb = rbb * eps * Lbb + (rsv - rbb) * Lsm[s, D] + (1 - eps) * emiss['epsilon_cav'][d] * rbb * Lcav
            b1[s, D] = (dLbb - a0[s, D] - a2[s, D] * dn_bb[s, D] ** 2) / dn_bb[s, D]
        if band != 21:                                           # Cross_Granule_Sliding_Average
            raw = b1[:, D].copy()
            for s in range(ns):
                lo, hi = max(0, s - nov), min(ns, s + nov + 1)
                sel = (mirror[lo:hi] == mirror[s]) & (raw[lo:hi] >= 0)
                if t_ev is not None:
                    sel &= np.abs(t_ev[lo:hi] - t_ev[s]) <= (nov + 0.5) * SCAN_PERIOD
                b1[s, D] = raw[lo:hi][sel].mean() if sel.any() and mirror[s] in (0, 1) else -1.
    return dict(a0=a0, a2=a2, b1=b1, DN_sv=DN_sv, Lsm=Lsm, rvs=rvs, svf=svf)


def teb_radiance(band, ev, mirror, coef, dead=None, dn_xt=None):
    """熱紅外輻射 (W/m²/µm/sr)：ev (nscan, 10, 1354) -> (nscan·10, 1354) float32，無效 NaN。dn_xt：EV dn 的串音修正量。"""
    ns = ev.shape[0]
    out = np.full((ns, 10, NFRAME), np.nan, np.float32)
    for D in range(10):
        if dead is not None and dead[D]:
            continue
        for m in (0, 1):
            ss = np.where((mirror == m) & (coef['b1'][:, D] >= 0) & np.isfinite(coef['DN_sv'][:, D]))[0]
            if not len(ss):
                continue
            DN = ev[ss, D].astype(float)
            dn = DN - coef['DN_sv'][ss, D][:, None]
            if dn_xt is not None:
                dn = dn - dn_xt[ss, D]
            Fn = coef['a0'][ss, D][:, None] + coef['b1'][ss, D][:, None] * dn + coef['a2'][ss, D][:, None] * dn * dn
            r = coef['rvs'][D, m]
            L = (Fn - (r[coef['svf']] - r)[None, :] * coef['Lsm'][ss, D][:, None]) / r[None, :]
            L[DN >= 4095] = np.nan
            out[ss, D] = L
    return out.reshape(ns * 10, NFRAME)


# ---- 反射定標 ------------------------------------------------------------------------------------
RSB_ORDER = [1, 2, 3, 4, 5, 6, 7, '8', '9', '10', '11', '12', '13lo', '13hi', '14lo', '14hi', '15', '16', '17', '18', '19', 26]
FPA_OF = {1: 1, 2: 1, 3: 0, 4: 0, 5: 2, 6: 2, 7: 2, '8': 0, '9': 0, '10': 0, '11': 0, '12': 0,
          '13lo': 1, '13hi': 1, '14lo': 1, '14hi': 1, '15': 1, '16': 1, '17': 1, '18': 1, '19': 1, 26: 2}   # VIS 0 / NIR 1 / SWIR 2
SWIR_INDEX = {5: 0, 6: 1, 7: 2, 26: 3}
SWIR_RATIO = {5: 2, 6: 2, 7: 2, 26: 1}                       # 本波段偵測器 / band 25 偵測器
UNSAT_BANDS = ('10', '12', '13lo', '16')                     # dn ≥ dn_sat_ev 不算飽和的波段 (L1B 的 B_refl 9、11、12、17)
# L1B 的填值代碼 (Granule.h)
SI_MISSING_SCAN, SI_DN_MISSING, SI_SATURATED, SI_ZERO_POINT, SI_DEAD = 65535, 65534, 65533, 65532, 65531
SI_BELOW_MIN, SI_ABOVE_MAX, SI_AGGR_FAIL, SI_DEAD_SUBFRAME, SI_UNRESCALED_HIGH = 65530, 65529, 65528, 65525, 65521
BRIGHT_CODES = (SI_SATURATED, SI_ABOVE_MAX, SI_UNRESCALED_HIGH)    # 畫圖時當成最亮
DN15_SAT = 32767


def _rsb_start():
    start, k = {}, 0
    for b in RSB_ORDER:
        g, _ = band_group(b)
        ndet, nsub, _ = GROUPS[g]
        start[b] = k
        k += ndet * nsub * 2
    return start


RSB_START = _rsb_start()


def _rsb_det_start():
    start, k = {}, 0
    for b in RSB_ORDER:
        start[b] = k
        k += GROUPS[band_group(b)[0]][0]
    return start


RSB_DET_START = _rsb_det_start()                              # E_sun_over_pi (330) 的位置


def earth_sun_distance(tai93):
    """L1B_Setup.c Calculate_Earth_Sun_Distance (AU)。"""
    ema = -2.15802 + 0.0000114074107 * tai93 - 1.56645046e-23 * tai93 * tai93
    return 1.0001396 - 0.0167068 * np.cos(np.radians(ema)) - 0.0001396 * np.cos(np.radians(2 * ema))


def rsb_scaling(band, refl, tai93, dead=None):
    """L1B 的反射縮放：m1·d² 的最大值 (死偵測器除外)、dn** 範圍、counts 與 reflectance 的 scale / offset (L1B_Setup.c)。
    C7 (refl['_family'] == 'C7')：dn** 上限改為 dn_star_Max / (RVS 的最小值；非死偵測器、兩鏡面、1354 frame)，下限不變
    (由官方 C7 檔的 reflectance_scales / offsets 反推，22 個波段誤差 < 3e-7)。"""
    ndet, nsub, _ = GROUPS[band_group(band)[0]]
    bref = RSB_ORDER.index(band)
    st = RSB_START[band]
    m1 = refl['m1'][st:st + ndet * nsub * 2].reshape(ndet, nsub, 2) * earth_sun_distance(tai93) ** 2
    ok = dead is None or not (~dead).any()
    if not ok:
        m1 = m1[~dead]
    dmin, dmax = float(refl['dn_star_Min'][bref]), float(refl['dn_star_Max'][bref])
    if refl.get('_family') == 'C7':
        f = np.arange(NFRAME)
        c = refl['RVS_RefSB'][bref][:ndet]
        if not ok:
            c = c[~dead]
        rvs = c[..., 0, None] + f * (c[..., 1, None] + f * (c[..., 2, None] + f * (c[..., 3, None] + f * c[..., 4, None])))
        dmax = dmax / float(rvs.min())
    cs = (dmax - dmin) / DN15_SAT
    co = -DN15_SAT * dmin / (dmax - dmin)
    m1max = float(m1.max())
    esun = float(np.mean(refl['E_sun_over_pi'][RSB_DET_START[band]:RSB_DET_START[band] + ndet]))
    return dict(m1max=m1max, dmin=dmin, dmax=dmax, counts_scale=cs, counts_offset=co, refl_scale=m1max * cs,
                refl_offset=co, rad_scale=esun / earth_sun_distance(tai93) ** 2 * m1max * cs,
                refl_max=m1max * dmax)


def rsb_reflectance(band, ev, sv, mirror, T, refl, tai93, dn_x=None, moon=None, dead=None, dead_sub=None):
    """反射率 ρ·cosθs (同 L1B 的 reflectance) 與 L1B 的填值代碼 (0 = 有效)：
    ev (nscan, ndet, 1354·nsub) -> (nscan·ndet, 1354·nsub) 兩個陣列。dn_x：band 25 的 dn (nscan, 10, 1354)，SWIR 漏光修正用。
    dead (ndet,)、dead_sub (ndet, nsub)：QA LUT 的死偵測器 / 死子取樣。"""
    group, _ = band_group(band)
    ndet, nsub, _ = GROUPS[group]
    ns = ev.shape[0]
    bref = RSB_ORDER.index(band)
    st = RSB_START[band]
    fpa = FPA_OF[band]
    sc = rsb_scaling(band, refl, tai93, dead)
    dES2 = earth_sun_distance(tai93) ** 2
    first, nfr = int(refl['DN_obc_avg_first_frame_to_use'][0]), int(refl['DN_obc_avg_number_of_frames_to_use'][0])
    nmoon = int(refl['RSB_SV_DN_moon_include_frames'][0])
    out = np.full((ns, ndet, NFRAME * nsub), np.nan, np.float32)
    code = np.full((ns, ndet, NFRAME * nsub), SI_MISSING_SCAN, np.uint16)
    frames1k = np.arange(NFRAME)
    swir_on = int(refl['SWIR_OOB_correction_switch'][0]) == 1 and band in SWIR_INDEX and dn_x is not None
    send = np.ravel(refl['SWIR_OOB_corr_sending_detector']).astype(int)
    for sub in range(nsub):
        DN_obc = dn_average(sv, first, nfr, step=nsub, sub=sub, moon=moon, n_moon=nmoon)     # (ns, ndet)
        for D in range(ndet):
            for m in (0, 1):
                ss = np.where(mirror == m)[0]
                if not len(ss):
                    continue
                DN = ev[ss, D, sub::nsub].astype(float)          # (len(ss), 1354)
                c = np.zeros(DN.shape, np.uint16)
                c[DN == 0xFFFF] = SI_DN_MISSING
                if dead is not None and dead[D]:
                    c[c == 0] = SI_DEAD
                elif dead_sub is not None and dead_sub[D, sub]:
                    c[c == 0] = SI_DEAD_SUBFRAME
                c[(c == 0) & (DN >= 4095)] = SI_SATURATED
                bg = DN_obc[ss, D][:, None]
                c[(c == 0) & ~np.isfinite(np.broadcast_to(bg, DN.shape))] = SI_ZERO_POINT
                k = st + (D * nsub + sub) * 2 + m
                dn = DN - bg
                # 同 L1B 的單精度運算：DN_obc_avg 為 float32、dn_ev = DN - DN_obc_avg (float32)；飽和偵測器的 DN 停在
                # 固定值，C7 查找表的 dn_sat_ev 正好是「停住的 DN - 背景」，相等時的判定取決於 float32 的捨入
                dn32 = DN.astype(np.float32) - np.broadcast_to(bg, DN.shape).astype(np.float32)
                high = (c == 0) & (dn32 >= np.float32(refl['dn_sat_ev'][k]))
                c[high] = SI_UNRESCALED_HIGH if band in UNSAT_BANDS else SI_SATURATED
                if swir_on:
                    sd = send[D // SWIR_RATIO[band]]
                    x = dn_x[ss, sd, :].astype(float)            # 500 m frame 2f+sub 用 1 km frame f 的 band 25
                    i = SWIR_INDEX[band]
                    corr = refl['X_OOB_0'][i, D, sub, m] + refl['X_OOB_1'][i, D, sub, m] * x +                         refl['X_OOB_2'][i, D, sub, m] * x * x
                    corr[~np.isfinite(x) | (x < 0)] = 0.
                    dn = dn - corr
                c_ = refl['RVS_RefSB'][bref][D, m]
                rvs = c_[0] + frames1k * (c_[1] + frames1k * (c_[2] + frames1k * (c_[3] + frames1k * c_[4])))
                tins, tfp = T['T_ins'][ss], T['T_fp'][fpa, ss]
                tc = 1.0 + refl['K_inst'][k] * np.where(tins > 0, tins - float(refl['T_inst_ref'][0]), 0) +                     refl['K_FPA'][k] * np.where(tfp > 0, tfp - float(refl['T_FPA_ref'][fpa]), 0)
                dn_star = dn * tc[:, None] / rvs[None, :]
                r = refl['m0'][k] + dn_star * refl['m1'][k] * dES2
                dss = r / sc['m1max']
                c[(c == 0) & (dss < sc['dmin'])] = SI_BELOW_MIN
                c[(c == 0) & (dss > sc['dmax'])] = SI_ABOVE_MAX
                r = np.where((c == 0) | (c == SI_UNRESCALED_HIGH), r, np.nan)
                out[ss, D, sub::nsub] = r
                code[ss, D, sub::nsub] = c
    return out.reshape(ns * ndet, NFRAME * nsub), code.reshape(ns * ndet, NFRAME * nsub)


def aggregate_si(si, scale):
    """Compute_Aggregates (Granule.c)：高解析度的 scaled integer (nscan, ndet·scale, 1354·scale；無效為 NaN) 聚合到 1 km：
    沿軌 scale 條等權、沿掃描三角權重 (scale 2：1 2 1；4：1 2 3 4 3 2 1)，四捨五入；全無效時 NaN。"""
    ns, nl, nf = si.shape
    w = np.array({2: [1, 2, 1], 4: [1, 2, 3, 4, 3, 2, 1]}[scale], float)
    pad = np.full((ns, nl, nf + 2 * scale), np.nan)
    pad[:, :, scale - 1:scale - 1 + nf] = si
    v = pad.reshape(ns, nl // scale, scale, -1)
    sw = np.zeros((ns, nl // scale, NFRAME))
    swi = np.zeros_like(sw)
    for j, wj in enumerate(w):
        x = v[..., j:j + scale * NFRAME:scale][..., :NFRAME]     # 1 km frame F 用高解析度 frame scale·F - (scale-1) + j
        ok = np.isfinite(x)
        sw += (wj * ok).sum(2)
        swi += (wj * np.where(ok, x, 0)).sum(2)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(sw > 0, np.floor(swi / sw + 0.5), np.nan)


def to_si(r, code, sc):
    """反射率 -> L1B scaled integer (浮點，未四捨五入)；無效為 NaN。"""
    return np.where(code == 0, r / sc['m1max'] / sc['counts_scale'] + sc['counts_offset'], np.nan)


def band26_crosstalk(r26, code26, r5, code5, refl, tai93, dead26=None, dead5=None):
    """Band_26_Crosstalk_Correction (Reflective_Cal.c)：B26 的 SI 減去 B5 聚合到 1 km 的 SI × 係數 (乘上兩波段的
    radiance scale 比)；結果小於 0 時填 65530。r26/code26 (nscan·10, 1354)、r5/code5 (nscan·20, 2708)，就地修改並回傳。"""
    if int(np.ravel(refl['B26_B5_Corr_Switch'])[0]) != 1:
        return r26, code26
    s26 = rsb_scaling(26, refl, tai93, dead26)
    s5 = rsb_scaling(5, refl, tai93, dead5)
    ns = r26.shape[0] // 10
    si5 = np.floor(to_si(r5, code5, s5) + 0.5).reshape(ns, 20, 2 * NFRAME)
    agg = aggregate_si(si5, 2)                                    # (ns, 10, 1354)
    corr = np.ravel(refl['B26_B5_Corr']) * s5['rad_scale'] / s26['rad_scale']
    off = np.ravel(refl['B26_B5_Frame_Offset']).astype(int)
    si26 = to_si(r26, code26, s26).reshape(ns, 10, NFRAME)
    r = r26.reshape(ns, 10, NFRAME)
    c = code26.reshape(ns, 10, NFRAME)
    for D in range(10):
        f = np.arange(NFRAME) + off[D]
        okf = (f >= 0) & (f < NFRAME)
        a = np.full((ns, NFRAME), np.nan)
        a[:, okf] = agg[:, D, f[okf]]
        calc = np.floor(a * corr[D] + 0.5)
        use = np.isfinite(calc) & np.isfinite(si26[:, D]) & (c[:, D] == 0)
        neg = use & (calc > np.floor(si26[:, D] + 0.5))
        c[:, D][neg] = SI_BELOW_MIN
        r[:, D] = np.where(neg, np.nan, r[:, D])
        ok = use & ~neg
        r[:, D] = np.where(ok, r[:, D] - calc * s26['refl_scale'], r[:, D])
    return r.reshape(r26.shape), c.reshape(code26.shape)


def dead_subframes(qa, band):
    """QA LUT 'Detector Quality Flag2 Values' (180 = 250 m 2x40 + 500 m 5x20 偵測器，欄 4~7 = 子取樣)：(ndet, nsub) 或 None。"""
    g, _ = band_group(band)
    if g not in ('250m', '500m') or 'Detector Quality Flag2 Values' not in qa:
        return None
    f = qa['Detector Quality Flag2 Values']
    k = 0
    for b in RSB_ORDER[:7]:
        ndet, nsub, _ = GROUPS[band_group(b)[0]]
        if b == band:
            return f[k:k + ndet, 4:4 + nsub] == 1
        k += ndet
    return None


def rsb_values(r, code, sc):
    """同 MODIS-L1B 的 read_refsb：有效值照用，飽和 / 超過縮放上限填最大反射率，其他無效值為 NaN。"""
    out = np.where(code == 0, r, np.nan).astype(np.float32)
    out[np.isin(code, BRIGHT_CODES)] = sc['refl_max']
    return out


def rsb_display(r, code, sc):
    """畫單波段用：rsb_values 的 NaN 改為 0。"""
    return np.nan_to_num(rsb_values(r, code, sc), nan=0.)


# ---- 月亮 (低精度星曆，Astronomical Almanac；誤差約 0.3°，太空視窗判斷範圍 ±1.2° x ±4.5°) ----------------
def moon_eci(jd):
    """地心月球位置 (km，當日赤道座標)。"""
    T = (jd - 2451545.0) / 36525.0
    d = np.radians
    lam = 218.32 + 481267.881 * T + 6.29 * np.sin(d(135.0 + 477198.87 * T)) - 1.27 * np.sin(d(259.3 - 413335.36 * T)) \
        + 0.66 * np.sin(d(235.7 + 890534.22 * T)) + 0.21 * np.sin(d(269.9 + 954397.74 * T)) \
        - 0.19 * np.sin(d(357.5 + 35999.05 * T)) - 0.11 * np.sin(d(186.5 + 966404.03 * T))
    bet = 5.13 * np.sin(d(93.3 + 483202.02 * T)) + 0.28 * np.sin(d(228.2 + 960400.89 * T)) \
        - 0.28 * np.sin(d(318.3 + 6003.15 * T)) - 0.17 * np.sin(d(217.6 - 407332.21 * T))
    pi_ = 0.9508 + 0.0518 * np.cos(d(135.0 + 477198.87 * T)) + 0.0095 * np.cos(d(259.3 - 413335.36 * T)) \
        + 0.0078 * np.cos(d(235.7 + 890534.22 * T)) + 0.0028 * np.cos(d(269.9 + 954397.74 * T))
    r = 6378.14 / np.sin(d(pi_))
    eps = d(23.439 - 0.0130 * T)
    l, b = d(lam), d(bet)
    x = r * np.cos(b) * np.cos(l)
    y = r * (np.cos(eps) * np.cos(b) * np.sin(l) - np.sin(eps) * np.sin(b))
    z = r * (np.sin(eps) * np.cos(b) * np.sin(l) + np.cos(eps) * np.sin(b))
    return np.stack([x, y, z], -1)


def moon_in_sv(qa, moon_inst):
    """每次掃描、每個波段 (38) 月亮是否在太空視窗內 (Check_For_Moon_in_SV_KOB)。moon_inst：(nscan, 3) 儀器座標單位向量。"""
    x, y, z = moon_inst[:, 0], moon_inst[:, 1], moon_inst[:, 2]
    pix = 1.0 / 705.0                                          # NOMINAL_PIXEL_WIDTH / PLATFORM_HEIGHT
    trk = -np.arcsin(np.clip(x, -1, 1)) / pix
    scn = (np.arctan2(z, y) - np.radians(-8.425)) / pix
    lim = qa['Moon Offset Limits']                             # (38, 4)：trk 上、下、scn 上、下
    return (trk[:, None] <= lim[None, :, 0]) & (trk[:, None] >= lim[None, :, 1]) & \
        (scn[:, None] <= lim[None, :, 2]) & (scn[:, None] >= lim[None, :, 3])


BAND38 = [1, 2, 3, 4, 5, 6, 7, '8', '9', '10', '11', '12', '13lo', '13hi', '14lo', '14hi', '15', '16', '17', '18', '19',
          20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36]


def dead_detectors(qa, band):
    """QA LUT 的 Detector Quality Flag (bit 1 = 死偵測器)：回傳該波段各偵測器 (產品順序) 是否為死偵測器。"""
    flags = qa['Detector Quality Flag Values']                 # (490, 8)
    k = 0
    for b in BAND38:
        g, _ = band_group(b)
        ndet = GROUPS[g][0]
        if b == band:
            return flags[k:k + ndet, 1] == 1
        k += ndet
    return None


# ---- 定位 ----------------------------------------------------------------------------------------
A_WGS, B_WGS = 6378137.0, 6356752.314245
E2 = 1 - (B_WGS / A_WGS) ** 2
OMEGA = 7.2921158553e-5


class Orbit:
    """SGP4 (TEME) -> ECEF 位置與慣性速度 (以 ECEF 軸表示)；每 0.5 秒推算一次後線性內插。"""

    def __init__(self, line1, line2, t0, t1, bias=TLE_TIME_BIAS, step=0.5):
        import avhrr_hrpt as hrpt
        self.tg = np.arange(t0 - 2.0, t1 + 2.0, step)          # 1958 起 UTC 曆秒
        when = np.datetime64(EPOCH_1958, 'us') + ((self.tg + bias) * 1e6).astype('timedelta64[us]')
        r, v = hrpt.propagate(line1, line2, when)                # km、km/s (TEME)
        g = hrpt.gmst(when)
        c, s = np.cos(g), np.sin(g)
        def rot(a):
            return np.stack([c * a[:, 0] + s * a[:, 1], -s * a[:, 0] + c * a[:, 1], a[:, 2]], -1)
        self.p = rot(r) * 1e3
        self.vi = rot(v) * 1e3                                   # 慣性速度 (ECEF 軸)

    def __call__(self, t):
        shp = np.shape(t)
        t = np.ravel(t)
        p = np.stack([np.interp(t, self.tg, self.p[:, k]) for k in range(3)], -1)
        v = np.stack([np.interp(t, self.tg, self.vi[:, k]) for k in range(3)], -1)
        return p.reshape(shp + (3,)), v.reshape(shp + (3,))


def orb_frame(p, vi):
    """SDP Toolkit 軌道座標系 (欄 = x, y, z，ECEF 座標)：z 指向地心、y = -(r × v)、x = y × z。"""
    z = -p / np.linalg.norm(p, axis=-1, keepdims=True)
    y = -np.cross(p, vi)
    y /= np.linalg.norm(y, axis=-1, keepdims=True)
    return np.stack([np.cross(y, z), y, z], -1)


def intersect(P, u, h=0.):
    """視線 P + λu 與「橢球外擴 h 公尺」(半軸 a+h、b+h；h 可為陣列) 的第一個交點 (ECEF)。"""
    h = np.asarray(h, float)[..., None]
    s = 1.0 / np.concatenate([A_WGS + h, A_WGS + h, B_WGS + h], -1)
    Ps, us = P * s, u * s
    a = (us * us).sum(-1)
    b = 2 * (Ps * us).sum(-1)
    c = (Ps * Ps).sum(-1) - 1
    disc = b * b - 4 * a * c
    with np.errstate(invalid='ignore'):
        lam = (-b - np.sqrt(np.where(disc >= 0, disc, np.nan))) / (2 * a)
    return P + lam[..., None] * u


def ecef_to_geodetic(P):
    x, y, z = P[..., 0], P[..., 1], P[..., 2]
    lon = np.degrees(np.arctan2(y, x))
    r = np.hypot(x, y)
    lat = np.arctan2(z, r * (1 - E2))
    for _ in range(4):
        N = A_WGS / np.sqrt(1 - E2 * np.sin(lat) ** 2)
        h = r / np.cos(lat) - N
        lat = np.arctan2(z, r * (1 - E2 * N / (N + h)))
    return np.degrees(lat), lon


def _latlon_on(P, h):
    """intersect(…, h) 得到的點 (在外擴 h 的橢球上) 的大地經緯度 (h << a 時與 ecef_to_geodetic 相差 < 1 m)。"""
    x, y, z = P[..., 0], P[..., 1], P[..., 2]
    k = ((A_WGS + h) / (B_WGS + h)) ** 2
    return np.degrees(np.arctan2(z * k, np.hypot(x, y))), np.degrees(np.arctan2(y, x))


def geodetic_to_ecef(lat, lon, h):
    la, lo = np.radians(lat), np.radians(lon)
    N = A_WGS / np.sqrt(1 - E2 * np.sin(la) ** 2)
    return np.stack([(N + h) * np.cos(la) * np.cos(lo), (N + h) * np.cos(la) * np.sin(lo),
                     (N * (1 - E2) + h) * np.sin(la)], -1)


def geoid_height(grid, lat, lon):
    """大地水準面高 (m)：官方 MODIS 地形檔的 1° 網格 (180 x 360，格心 89.5-i、-179.5+j)，雙線性內插 (同 GEO_get_geoid.c)。"""
    lat = np.asarray(lat, float)
    x = (np.asarray(lon, float) + 180.) % 360. - 0.5          # = 經度 (-180~180) + 179.5
    j0 = np.floor(x).astype(int)
    dj = x - j0
    j1 = (j0 + 1) % 360
    j0 %= 360
    y = 89.5 - lat
    i0 = np.floor(np.nan_to_num(y)).astype(int)
    di = y - i0
    top, bot = i0 < 0, i0 + 1 > 179
    di = np.where(top, 0., di)
    dj = np.where(bot, 0., dj)
    i0 = np.clip(i0, 0, 179)
    i1 = np.where(bot, 179, np.clip(i0 + 1, 0, 179))
    i1 = np.where(top, 0, i1)
    g = grid.astype(float)
    return (1 - di) * ((1 - dj) * g[i0, j0] + dj * g[i0, j1]) + di * ((1 - dj) * g[i1, j0] + dj * g[i1, j1])


# ---- 地形 (官方 MODIS 地形檔 dem30ARC_*.hdf：SDP Toolkit DEM_1KM，30″ 高程 (相對大地水準面) + 1° geoid) ----------
DEM_TILES = {'W180N90': (-180., 0.), 'W60N90': (-60., 0.), 'E60N90': (60., 0.),
             'W180N0': (-180., -90.), 'W60N0': (-60., -90.), 'E60N0': (60., -90.)}   # 西南角；每塊 120° x 90°
DEM_CELL = 1.0 / 120.0
DEM_MARGIN = 0.25                                            # 讀取視窗外加的度數


def dem_tiles(dem_dir):
    return {k: os.path.join(dem_dir, 'dem30ARC_%s.hdf' % k) for k in DEM_TILES
            if os.path.isfile(os.path.join(dem_dir, 'dem30ARC_%s.hdf' % k))}


def dem_geoid(dem_dir):
    """任一塊地形檔中的全球 1° geoid (180 x 360，int16 m)；沒有地形檔時回傳 None。"""
    from pyhdf.SD import SD
    for path in dem_tiles(dem_dir).values():
        f = SD(path)
        try:
            return f.select('Geoid')[:]
        finally:
            f.end()
    return None


class Terrain:
    """一個 granule 範圍的高程視窗 (30″，相對大地水準面) 與地形交點。沒有對應的地形檔的地方視為海平面。"""

    def __init__(self, dem_dir, geoid, lat, lon):
        from pyhdf.SD import SD
        from scipy.ndimage import maximum_filter
        self.geoid = geoid
        lat = np.asarray(lat)[np.isfinite(lat)]
        lon = np.asarray(lon)[np.isfinite(lon)]
        self.shift = 0.
        if lon.size and lon.max() - lon.min() > 180:            # 跨換日線：改用 0~360
            lon = lon % 360.
            self.shift = 360.
        la0 = max(float(lat.min()) - DEM_MARGIN, -90.) if lat.size else 0.
        la1 = min(float(lat.max()) + DEM_MARGIN, 90.) if lat.size else 0.
        lo0 = float(lon.min()) - DEM_MARGIN if lon.size else 0.
        lo1 = float(lon.max()) + DEM_MARGIN if lon.size else 0.
        self.top = np.ceil(la1 / DEM_CELL) * DEM_CELL                # 視窗上緣 (格線)
        self.west = np.floor(lo0 / DEM_CELL) * DEM_CELL
        nr = int(round((self.top - np.floor(la0 / DEM_CELL) * DEM_CELL) / DEM_CELL))
        nc = int(round((np.ceil(lo1 / DEM_CELL) * DEM_CELL - self.west) / DEM_CELL))
        self.elev = np.zeros((max(nr, 1), max(nc, 1)), np.float32)
        self.missing = []
        tiles = dem_tiles(dem_dir)
        for name, (tlo, tla) in DEM_TILES.items():
            for off in (0., 360., -360.):                        # 視窗經度可能在 0~360
                a0, a1 = tlo + off, tlo + off + 120.
                b0, b1 = tla, tla + 90.
                c0 = max(int(round((a0 - self.west) / DEM_CELL)), 0)
                c1 = min(int(round((a1 - self.west) / DEM_CELL)), nc)
                r0 = max(int(round((self.top - b1) / DEM_CELL)), 0)
                r1 = min(int(round((self.top - b0) / DEM_CELL)), nr)
                if c0 >= c1 or r0 >= r1:
                    continue
                if name not in tiles:
                    self.missing.append(name)
                    continue
                tr0 = int(round((b1 - self.top) / DEM_CELL)) + r0     # 在地形檔中的列
                tc0 = int(round((self.west - a0) / DEM_CELL)) + c0
                f = SD(tiles[name])
                try:
                    e = f.select('Elevation')[tr0:tr0 + (r1 - r0), tc0:tc0 + (c1 - c0)].astype(np.float32)
                finally:
                    f.end()
                e[e < -1000] = 0.                                # _FillValue -9999
                self.elev[r0:r1, c0:c1] = e
        self.missing = sorted(set(self.missing))
        self.emax = maximum_filter(self.elev, size=25)           # 約 ±11 km 內的最高點 (視線在地形中的水平跨距上限)
        self.has_land = bool((self.elev > 0).any())

    def _ij(self, lat, lon):
        lon = np.asarray(lon, float)
        if self.shift:
            lon = lon % 360.
        return (self.top - np.asarray(lat, float)) / DEM_CELL - 0.5, (lon - self.west) / DEM_CELL - 0.5

    def elevation(self, lat, lon):
        """雙線性內插的高程 (m，相對大地水準面)。"""
        y, x = self._ij(lat, lon)
        ny, nx = self.elev.shape
        y = np.clip(np.nan_to_num(y), 0, ny - 1.001)
        x = np.clip(np.nan_to_num(x), 0, nx - 1.001)
        i, j = y.astype(int), x.astype(int)
        di, dj = y - i, x - j
        e = self.elev
        return (1 - di) * ((1 - dj) * e[i, j] + dj * e[i, j + 1]) + di * ((1 - dj) * e[i + 1, j] + dj * e[i + 1, j + 1])

    def local_max(self, lat, lon):
        y, x = self._ij(lat, lon)
        ny, nx = self.elev.shape
        i = np.clip(np.round(np.nan_to_num(y)).astype(int), 0, ny - 1)
        j = np.clip(np.round(np.nan_to_num(x)).astype(int), 0, nx - 1)
        return self.emax[i, j]

    def intersect(self, P, u, lat, lon, steps=40):
        """視線與地形的第一個交點 (同 GEO_terrain_correct.c：沿視線由高往低找，再線性內插)。
        P (…,3)、u (…,3)；lat/lon 為大地水準面上的交點。回傳 (lat, lon, h 橢球高)。"""
        N0 = geoid_height(self.geoid, lat, lon)
        top = self.local_max(lat, lon)
        need = np.isfinite(lat) & (top > 0)
        lat, lon, h = lat.copy(), lon.copy(), N0.copy()
        if not need.any():
            return lat, lon, h
        Pn = np.broadcast_to(P, u.shape)[need]
        un, Nn, tn = u[need], N0[need], top[need].astype(float)
        hit = np.full(len(un), np.nan)
        prev_h = prev_f = None
        for k in range(steps + 1):
            hk = Nn + tn * (1.0 - k / steps)
            Q = intersect(Pn, un, hk)
            qa, qo = _latlon_on(Q, hk)
            f = hk - (self.elevation(qa, qo) + geoid_height(self.geoid, qa, qo))
            new = np.isnan(hit) & (f <= 0)
            if k == 0:
                hit[new] = hk[new]
            elif new.any():
                w = prev_f[new] / (prev_f[new] - f[new])
                hit[new] = prev_h[new] + w * (hk[new] - prev_h[new])
            prev_h, prev_f = hk, f
        hit = np.where(np.isnan(hit), Nn, hit)
        Q = intersect(Pn, un, hit)
        la, lo = ecef_to_geodetic(Q)
        lat[need], lon[need], h[need] = la, lo, hit
        return lat, lon, h


def swath_terrain(dem_dir, t_ev, mirror, orbit, view):
    """依掃描帶範圍 (每 10 次掃描取樣定位) 讀地形視窗；沒有地形檔時回傳 None。"""
    if not dem_tiles(dem_dir):
        return None
    ok = np.where(np.isfinite(t_ev) & np.isin(mirror, (0, 1)))[0]
    if not len(ok):
        return None
    idx = np.unique(np.r_[ok[::10], ok[-1]])
    la, lo, _ = locate(t_ev[idx], mirror[idx], orbit, {k: v for k, v in view.items()})
    return Terrain(dem_dir, view.get('geoid') if view.get('geoid') is not None else dem_geoid(dem_dir),
                   la[np.isfinite(la)], lo[np.isfinite(lo)])


def view_table_path(table_dir, satellite):
    return os.path.join(table_dir, '%s_view_table.npz' % satellite.lower())


def locate(t_ev, mirror, orbit, view, terrain=None, angles=False):
    """1 km 經緯度與衛星天頂角：t_ev 每次掃描的 EV 起始 (1958 起 UTC 曆秒)。回傳 lat, lon, satz (nscan·10, 1354)。
    視線表為衛星本體座標 (名目姿態)；交點在大地水準面 (view['geoid'])，有 terrain (Terrain) 時在地形上。
    angles=True 時另回傳衛星方位角 (度，由北順時針，-180~180，同 MYD03 SensorAzimuth) 與地形高度 (m，相對大地水準面)。"""
    tab = view['u']                                            # (2, 10, 1354, 3)
    geoid = view.get('geoid')
    ns = len(t_ev)
    lat = np.full((ns * 10, NFRAME), np.nan)
    lon = np.full_like(lat, np.nan)
    satz = np.full_like(lat, np.nan)
    vaz = np.full_like(lat, np.nan) if angles else None
    hgt = np.zeros_like(lat) if angles else None
    tf = t_ev[:, None] + T_CENTER + (np.arange(NFRAME) - 677) * T_FRAME
    for s in range(ns):
        m = int(mirror[s])
        if m not in (0, 1) or not np.isfinite(t_ev[s]):
            continue
        p, v = orbit(tf[s])
        R = orb_frame(p, v)
        u = np.einsum('fij,dfj->dfi', R, tab[m])
        P = p[None]
        G = intersect(P, u)
        la, lo = ecef_to_geodetic(G)
        if geoid is not None:
            for _ in range(2):
                N = geoid_height(geoid, la, lo)
                G = intersect(P, u, N)
                la, lo = _latlon_on(G, N)
        if terrain is not None and terrain.has_land:
            la, lo, h = terrain.intersect(P, u, la, lo)
            if angles:
                hgt[s * 10:(s + 1) * 10] = np.maximum(h - geoid_height(terrain.geoid, la, lo), 0.)
        rla, rlo = np.radians(la), np.radians(lo)
        n = np.stack([np.cos(rla) * np.cos(rlo), np.cos(rla) * np.sin(rlo), np.sin(rla)], -1)
        with np.errstate(invalid='ignore'):
            satz[s * 10:(s + 1) * 10] = np.degrees(np.arccos(np.clip((-u * n).sum(-1), -1, 1)))
            if angles:                                         # 地面往衛星的方向 (-u) 在當地東、北的分量
                e = np.stack([-np.sin(rlo), np.cos(rlo), np.zeros_like(rlo)], -1)
                nn = np.stack([-np.sin(rla) * np.cos(rlo), -np.sin(rla) * np.sin(rlo), np.cos(rla)], -1)
                vaz[s * 10:(s + 1) * 10] = np.degrees(np.arctan2((-u * e).sum(-1), (-u * nn).sum(-1)))
        lat[s * 10:(s + 1) * 10], lon[s * 10:(s + 1) * 10] = la, lo
    if angles:
        return lat, lon, satz, vaz, hgt
    return lat, lon, satz


def moon_vectors(t_ev, orbit, view):
    """每次掃描 (EV center) 月亮在儀器座標的單位向量 (同 MYD03 'Moon Vector')。"""
    import avhrr_hrpt as hrpt
    tc = t_ev + T_CENTER
    p, v = orbit(tc)
    R = orb_frame(p, v)
    when = np.datetime64(EPOCH_1958, 'us') + (tc * 1e6).astype('timedelta64[us]')
    jd = 2436204.5 + tc / 86400.0                                # 1958-01-01 = JD 2436204.5
    m = moon_eci(jd) * 1e3
    g = hrpt.gmst(when)
    c, s = np.cos(g), np.sin(g)
    me = np.stack([c * m[:, 0] + s * m[:, 1], -s * m[:, 0] + c * m[:, 1], m[:, 2]], -1)
    d = me - p
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    u_orb = np.einsum('sji,sj->si', R, d)                         # R^T d
    return np.einsum('ij,sj->si', view['orb2inst'], u_orb)
