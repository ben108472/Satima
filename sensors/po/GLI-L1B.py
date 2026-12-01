"""
GLI-L1B — ADEOS-II (Midori-II) GLI (Global Imager) Level 1B (JAXA，HDF4)

所需檔案 (一個場景約 4 分鐘 = 1 km 138 條掃描 × 12 列、250 m 131 條掃描 × 48 列；相鄰場景自動接成一段)
  A2GL1<YYMMDD><路徑 2 位><場景 2 位><OD/ON…><傾斜>_PV1B0000000.00   1 km 可見光近紅外 (VNIR，ch1~19)
  A2GL1…_PS1B0000000.00                                            1 km 短波紅外 (SWIR，ch24~27；ch28、29 為 2 km)
  A2GL1…_PM1B0000000.00                                            1 km 中 / 熱紅外 (MTIR，ch30~36)
  A2GL2…_P01B0000000.00                                            250 m (ch20~23、28、29)
  同一場景的 PV / PS / PM 放在同一資料夾即可，列表依解析度分成 1km、250m 兩種。

頻道 (中心波長取自 WMO OSCAR；頻道編號依檔內的 Processing Channels)
  1 km  反射率：1 (0.38)、4 (0.443)、5 (0.46)、7 (0.52)、8 (0.545)、13 (0.678)、15 (0.71)、17 (0.763)、19 (0.865)、
                24 (1.05)、25 (1.135)、26 (1.24)、27 (1.38)、28 (1.64，2 km)、29 (2.21，2 km)
        亮溫：30 (3.715)、31 (6.7)、32 (7.3)、33 (7.5)、34 (8.6)、35 (10.8)、36 (12.0)
        真實色：13 / 8 / 5 (同 JAXA 的 glismap)
  250 m 反射率：20 (0.46)、21 (0.545)、22 (0.66)、23 (0.825)、28 (1.64)、29 (2.21)；真實色 22 / 21 / 20
  1 km 的其他可見光 (2、3、6、9~12、14、16、18) 是只有高增益的海色頻道，雲上幾乎全部飽和 (2003-09-13 的場景中
  60~98% 的像元飽和)，不列出。

資料值 (JAXA 的 glismap_v24.f / disp_gli_hdf.m 的解碼方式)
  uint16，低 13 位元為 DN；0xC000 (49152) 為缺值，最高位元 = 1 為飽和：反射率頻道畫成最亮 (SAT_REFL)，亮溫為缺值。
  250 m 的 ch22 (0.66 µm) 在 DN 約 2450~2600 (反射率約 0.3) 就飽和，颱風的雲幾乎全部飽和 (2003-09-13 的場景 20%)；
  真實色的紅色因此在雲上以飽和值代替。
  雙增益頻道 (4、5、7、8)：DN >= 4096 為高增益，L = (DN − 4096) × gsys[高]；否則 L = DN × gsys[一般]。
  2003-09-13 的場景：約 60% 的像元 (海面) 為高增益，雲為一般增益；雲頂反射率 0.95~0.98。
定標  輻亮度 (W m-2 sr-1 µm-1)：
        VNIR / SWIR / 250 m：L = DN × gsys × gcal (VNIR 的 23 組依序為 ch1、2、3、4 高、4 一般、5 高、5 一般、6、
        7 高、7 一般、8 高、8 一般、9~19；SWIR 的 2 km 頻道用 gsys_2km)
        MTIR：L = DN × c1 (gcal 不用於 MTIR)
      反射率 (× cos 太陽天頂角，未除 cos，同 AVHRR 等讀取器) = π L d² / F0；F0 為 GLI 校正小組以頻譜響應加權
        Thuillier 2002 太陽光譜的值 (gli_f0.html 的表 1 *1)。
      亮溫：JAXA GLI 校正網頁的亮溫 / 輻亮度對照表 (gli_t2rfl_ABmean.dat：150~350 K、每 0.02 K，掃描鏡 A、B 面平均)，
        擬合成 T = A + B·T*，T* = c2 / (λ ln(1 + c1 / (λ⁵ L))) (TIR_FIT)：與對照表相差 200 K 以上 < 0.01 K
        (ch30 在 200 K 以下最多 0.15 K)。以矩形頻帶近似則會差 0.2~0.7 K。
      JAXA EORC 網站目前在維護，以上檔案取自 Internet Archive (suzaku.eorc.jaxa.jp/GLI/cal/res/，2004~2005 年的存檔)。
定位  每 12 個像元 / 12 列 (250 m 為 48) 一個區塊點的緯度經度 (l1b_blk_lat / lon)；檔內每個區塊的仿射係數
      l1b_blk_affin (lat = a0·x·y + a1·x + a2·y + a3，x、y 為像元、列) 就是區塊四角的雙線性內插，所以直接以地心直角座標
      雙線性內插。掃描邊緣的蝴蝶結效應 (bow-tie) 沒有另外處理。
時間  msec (每條掃描的毫秒) + 檔頭 Start Time 的日期。
"""
import datetime
import os
import re

import numpy as np
from pyhdf.SD import SD, SDC

import fy3_common as fc
from satima.core import segments as seg
from satima.core.colormaps import ask_colormaps
from satima.core.i18n import tr
from satima.po import SatReader, Segment, ui, swath

_NAME = re.compile(r'^A2GL([12])(\d{6})(\d{2})(\d{2})([A-Z]{2})(\d)_(PV|PS|PM|P0)1B', re.I)
MISSING = 0xC000
SAT_REFL = 1.2              # 飽和像元的反射率 (畫成最亮)
# 頻道：(編號, 波長 µm, 種類, 檔案, 資料集, (係數資料集, 索引), 取樣倍數)
#   索引為 (高增益, 一般增益) 時是雙增益頻道；取樣倍數 2 = 2 km
CH_1KM = ((1, 0.38, 'ref', 'PV', 'l1b_ch1_data', ('gsys', 0), 1),
          (4, 0.443, 'ref', 'PV', 'l1b_ch4_data', ('gsys', (3, 4)), 1),
          (5, 0.46, 'ref', 'PV', 'l1b_ch5_data', ('gsys', (5, 6)), 1),
          (7, 0.52, 'ref', 'PV', 'l1b_ch7_data', ('gsys', (8, 9)), 1),
          (8, 0.545, 'ref', 'PV', 'l1b_ch8_data', ('gsys', (10, 11)), 1),
          (13, 0.678, 'ref', 'PV', 'l1b_ch13_data', ('gsys', 16), 1),
          (15, 0.71, 'ref', 'PV', 'l1b_ch15_data', ('gsys', 18), 1),
          (17, 0.763, 'ref', 'PV', 'l1b_ch17_data', ('gsys', 20), 1),
          (19, 0.865, 'ref', 'PV', 'l1b_ch19_data', ('gsys', 22), 1),
          (24, 1.05, 'ref', 'PS', 'l1b_ch24_data', ('gsys', 0), 1),
          (25, 1.135, 'ref', 'PS', 'l1b_ch25_data', ('gsys', 1), 1),
          (26, 1.24, 'ref', 'PS', 'l1b_ch26_data', ('gsys', 2), 1),
          (27, 1.38, 'ref', 'PS', 'l1b_ch27_data', ('gsys', 3), 1),
          (28, 1.64, 'ref', 'PS', 'l1b_ch28_data_2km', ('gsys_2km', 0), 2),
          (29, 2.21, 'ref', 'PS', 'l1b_ch29_data_2km', ('gsys_2km', 1), 2),
          (30, 3.715, 'bt', 'PM', 'l1b_ch30_data', ('c1', 0), 1),
          (31, 6.7, 'bt', 'PM', 'l1b_ch31_data', ('c1', 1), 1),
          (32, 7.3, 'bt', 'PM', 'l1b_ch32_data', ('c1', 2), 1),
          (33, 7.5, 'bt', 'PM', 'l1b_ch33_data', ('c1', 3), 1),
          (34, 8.6, 'bt', 'PM', 'l1b_ch34_data', ('c1', 4), 1),
          (35, 10.8, 'bt', 'PM', 'l1b_ch35_data', ('c1', 5), 1),
          (36, 12.0, 'bt', 'PM', 'l1b_ch36_data', ('c1', 6), 1))
CH_250M = ((20, 0.46, 'ref', 'P0', 'l1b_ch20_data', ('gsys', 0), 1),
           (21, 0.545, 'ref', 'P0', 'l1b_ch21_data', ('gsys', 1), 1),
           (22, 0.66, 'ref', 'P0', 'l1b_ch22_data', ('gsys', 2), 1),
           (23, 0.825, 'ref', 'P0', 'l1b_ch23_data', ('gsys', 3), 1),
           (28, 1.64, 'ref', 'P0', 'l1b_ch28_data', ('gsys', 4), 1),
           (29, 2.21, 'ref', 'P0', 'l1b_ch29_data', ('gsys', 5), 1))
TC = {'1km': {'R': 13, 'G': 8, 'B': 5}, '250m': {'R': 22, 'G': 21, 'B': 20}}
# GLI 頻譜響應加權的 Thuillier 2002 太陽輻照度 F0 (W m-2 µm-1；GLI 校正小組，gli_f0.html 表 1 *1)
F0 = {1: 1095.696, 2: 1540.339, 3: 1714.570, 4: 1885.797, 5: 2082.035, 6: 1939.790, 7: 1792.522, 8: 1858.035,
      9: 1788.986, 10: 1651.198, 11: 1522.468, 12: 1474.721, 13: 1479.008, 14: 1394.024, 15: 1396.239, 16: 1274.120,
      17: 1248.869, 18: 956.023, 19: 956.757, 20: 1965.331, 21: 1838.794, 22: 1532.625, 23: 1061.675, 24: 654.572,
      25: 547.602, 26: 454.842, 27: 363.501, 28: 233.004, 29: 86.684}
# JAXA 亮溫對照表 (gli_t2rfl_ABmean.dat) 擬合的 (等效波長 µm, A, B)：T = A + B·T*(L, λ)
TIR_FIT = {30: (3.708992, -1.930086, 1.002819), 31: (6.720505, -0.826901, 1.002252),
           32: (7.319451, -0.562062, 1.001690), 33: (7.498175, -0.540318, 1.001665),
           34: (8.615343, -0.350942, 1.001251), 35: (10.740150, -0.555454, 1.002443),
           36: (11.964970, -0.589482, 1.002882)}
PLANCK_C1 = 1.191042e8      # W µm⁴ m-2 sr-1
PLANCK_C2 = 1.4387752e4     # µm K


def tir_bt(ch, rad):
    """輻亮度 (W m-2 sr-1 µm-1) -> 亮溫 (K)。"""
    lam, a, b = TIR_FIT[ch]
    rad = np.asarray(rad, dtype=np.float64)
    with np.errstate(invalid='ignore', divide='ignore'):
        t = a + b * PLANCK_C2 / (lam * np.log(1. + PLANCK_C1 / (lam ** 5 * rad)))
    t[~(rad > 0)] = np.nan
    return t


def earth_sun_distance(t):
    """日地距離 (AU)，近似式：1 − 0.01672 cos(0.9856° (年中日 − 4))。"""
    doy = t.timetuple().tm_yday
    return 1. - 0.01672 * np.cos(np.deg2rad(0.9856 * (doy - 4)))


def _attr(attrs, key):
    return str(attrs.get(key, '')).strip().rstrip('\x00').strip()


def _gli_time(text):
    """'20030913 14:47:45.598' -> datetime。"""
    return datetime.datetime.strptime(text[:21], '%Y%m%d %H:%M:%S.%f' if '.' in text[:21] else '%Y%m%d %H:%M:%S')


def _weights(pos_in, pos_out):
    pos_in = np.asarray(pos_in, dtype=np.float64)
    pos_out = np.asarray(pos_out, dtype=np.float64)
    k = np.clip(np.searchsorted(pos_in, pos_out, side='right') - 1, 0, pos_in.size - 2)
    return k, (pos_out - pos_in[k]) / (pos_in[k + 1] - pos_in[k])


def grid_interp(src, rows_in, cols_in, rows_out, cols_out):
    """區塊點 (len(rows_in), len(cols_in)) 雙線性內插到 rows_out × cols_out (絕對位置；範圍外線性外插)。"""
    kr, wr = _weights(rows_in, rows_out)
    kc, wc = _weights(cols_in, cols_out)
    s = np.asarray(src, dtype=np.float64)
    a = s[:, kc] * (1. - wc) + s[:, kc + 1] * wc
    return a[kr] * (1. - wr)[:, None] + a[kr + 1] * wr[:, None]


def radiance(raw, gain, gcal=1.):
    """l1b_chNN_data -> (輻亮度 (缺值 NaN), 飽和遮罩)。gain 為 (高增益, 一般增益) 時依 DN >= 4096 判斷 (雙增益頻道)。
    最高位元 = 1 為飽和：雙增益頻道在高增益 (DN >= 4096) 時照用 (同 JAXA 的 glismap)，其他視為飽和。"""
    raw = np.asarray(raw).astype(np.int64)
    dn = (raw & 0x1FFF).astype(np.float64)
    missing = (raw & MISSING) == MISSING
    sat = ((raw >> 15) & 1).astype(bool) & ~missing
    if isinstance(gain, tuple):
        hi = dn >= 4096
        rad = np.where(hi, (dn - 4096.) * gain[0], dn * gain[1])
        sat &= ~hi
    else:
        rad = dn * gain
    rad = rad * gcal
    rad[missing] = np.nan
    return rad, sat


def _text(c):
    return 'CH%02d(%s)' % (c[0], ('%.3f' % c[1]).rstrip('0').rstrip('.'))


class GliPart:
    def __init__(self, name):
        m = _NAME.match(os.path.basename(name))
        if not m:
            raise ValueError(tr('不認得的 GLI 檔名：%s', 'Unexpected GLI file name: %s') % name)
        self.fullname = name
        self.satellite = 'ADEOS-II'
        self.res = '1km' if m.group(1) == '1' else '250m'
        self.kind = m.group(7).upper()
        self.scene = (m.group(2), m.group(3), m.group(4), m.group(5).upper(), m.group(6))
        sd = SD(name, SDC.READ)
        try:
            a = sd.attributes()
            self.time = _gli_time(_attr(a, 'Start Time'))
            self.end = _gli_time(_attr(a, 'End Time'))
        finally:
            sd.end()


class GliScene:
    def __init__(self, satellite, res, time, end):
        self.satellite = satellite
        self.res = res
        self.time = time
        self.end = end
        self.files = {}

    def __lt__(self, other):
        return self.time < other.time


class GliReader(SatReader):
    NAME = 'GLI-L1B'
    SENSOR = 'GLI'
    SOURCE = 'JAXA'
    DESCRIPTION = 'ADEOS-II GLI Level 1B (JAXA，HDF4；1 km VNIR / SWIR / MTIR 與 250 m)'
    DESCRIPTION_EN = 'ADEOS-II GLI Level 1B (JAXA, HDF4; 1 km VNIR / SWIR / MTIR and 250 m)'
    PATTERNS = ('A2GL1*_P[VSM]1B*', 'A2GL2*_P01B*')
    MULTI_FILE = True

    def make_file(self, name):
        return GliPart(name)

    def segments(self, parts):
        scenes = {}
        for p in parts:
            key = (p.res, p.scene)
            s = scenes.setdefault(key, GliScene(p.satellite, p.res, p.time, p.end))
            s.files[p.kind] = p.fullname
            s.time, s.end = min(s.time, p.time), max(s.end, p.end)
        by = {}
        for s in scenes.values():
            by.setdefault((s.satellite, s.res), []).append(s)
        out = []
        for (sat, res), items in by.items():
            for members, missing in seg.chain(items, lambda s: s.time, lambda s: s.end):
                out.append(Segment(sat, members[0].time, max(m.end for m in members), files=members,
                                   slots=len(members), missing=missing, product=res, short=True))
        return out

    def merge_key(self, segment):
        return (segment.satellite, segment.product)

    def begin(self, segment):
        self.scenes = sorted(segment.files)
        self.files = self.scenes

    # ---- 選單 --------------------------------------------------------------
    def _table(self, res):
        return {c[0]: c for c in (CH_250M if res == '250m' else CH_1KM)}

    def select_band(self):
        res = self.scenes[0].res
        kinds = set().union(*(s.files for s in self.scenes))
        table = [c for c in (CH_250M if res == '250m' else CH_1KM) if c[3] in kinds]
        if not table:
            raise ValueError(tr('GLI 場景中沒有可用的頻道', 'no usable channel in the GLI scenes'))
        refs = [c for c in table if c[2] == 'ref']
        bts = [c for c in table if c[2] == 'bt']
        byn = self._table(res)
        has_tc = all(n in byn and byn[n][3] in kinds for n in TC[res].values())
        options = refs + bts + ([None] if has_tc else [])
        groups = [('Reflectance', list(range(1, len(refs) + 1)))]
        if bts:
            groups.append(('Brightness temperature', list(range(len(refs) + 1, len(refs) + len(bts) + 1))))
        if has_tc:
            groups.append(('RGB', [len(options)]))
        print('Products:')
        ui.print_columns([(t, ['%2d.%s' % (k, _text(options[k - 1]) if options[k - 1] else 'TrueColor (%s)' % res)
                               for k in ks]) for t, ks in groups])
        k = ui.ask_int(tr('輸入產品編號：', 'Input the product: '), range(1, len(options) + 1))
        self.channel = options[k - 1]
        self.res = res

    def select_variants(self):
        c = self.channel
        if c is None:
            return ui.ask_menu('Style:', fc.TC_STYLE_DESC, tr('選擇樣式 (可複選，0 = 全部)：', 'Select style: '))
        if c[2] == 'bt':
            return ask_colormaps(self.cfg, 'ir')
        return [None]

    # ---- 讀檔 --------------------------------------------------------------
    @staticmethod
    def _geo_file(s, kind=None):
        if kind and kind in s.files:
            return s.files[kind]
        return next(iter(s.files.values()))

    def _window(self, s, kind):
        """這個場景在地圖範圍內的 (r0, r1, c0, c1)；不在範圍內 None。"""
        sd = SD(self._geo_file(s, kind), SDC.READ)
        try:
            lat = sd.select('l1b_blk_lat')[:]
            lon = sd.select('l1b_blk_lon')[:]
            nrow = sd.select('nav_row')[:]
            npx = sd.select('nav_pxl')[:]
            a = sd.attributes()
            nlines = int(_attr(a, 'Number of Scan Lines') or 0) * int(_attr(a, 'Lines per Scan') or 0)
            npix = int(_attr(a, 'Pixels per Scan Line') or 0)
        finally:
            sd.end()
        latmin, latmax, lonmin, lonmax = self.georange
        m = 0.3
        lonw = swath.wrap_lon(lon, self.center[1])
        with np.errstate(invalid='ignore'):
            inside = (lat > latmin - m) & (lat < latmax + m) & (lonw > lonmin - m) & (lonw < lonmax + m)
        rows = np.flatnonzero(inside.any(axis=1))
        if rows.size == 0:
            return None
        cols = np.flatnonzero(inside.any(axis=0))
        nlines = nlines or int(nrow[-1]) + 1
        npix = npix or int(npx[-1])
        r0 = int(nrow[max(rows[0] - 1, 0)])
        r1 = min(nlines, int(nrow[min(rows[-1] + 1, len(nrow) - 1)]) + 1)
        c0 = int(npx[max(cols[0] - 1, 0)])
        c1 = min(npix, int(npx[min(cols[-1] + 1, len(npx) - 1)]) + 1)
        return r0, r1, c0, c1

    def _geo(self, s, kind, r0, r1, c0, c1, angles=False):
        sd = SD(self._geo_file(s, kind), SDC.READ)
        try:
            grid = {k: sd.select(k)[:] for k in ('l1b_blk_lat', 'l1b_blk_lon')}
            if angles:
                for k in ('solar_zenith', 'solar_azimuth', 'sc_zenith', 'sc_azimuth'):
                    grid[k] = sd.select(k)[:]
            rin, cin = sd.select('nav_row')[:], sd.select('nav_pxl')[:]
            msec = sd.select('msec')[:].astype(np.int64)
            lps = int(_attr(sd.attributes(), 'Lines per Scan') or 12)
            date = _attr(sd.attributes(), 'Start Time')[:8]
        finally:
            sd.end()
        rows, cols = np.arange(r0, r1), np.arange(c0, c1)
        la, lo = np.deg2rad(grid['l1b_blk_lat']), np.deg2rad(grid['l1b_blk_lon'])
        xyz = [grid_interp(v, rin, cin, rows, cols) for v in
               (np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la))]
        lat = np.rad2deg(np.arctan2(xyz[2], np.hypot(xyz[0], xyz[1]))).astype(np.float32)
        lon = np.rad2deg(np.arctan2(xyz[1], xyz[0])).astype(np.float32)
        day = np.datetime64(datetime.datetime.strptime(date, '%Y%m%d'), 'us')
        ms = msec[np.clip(rows // lps, 0, msec.size - 1)]
        wrap = np.concatenate([[0], (np.diff(ms) < -43_200_000).astype(np.int64)]).cumsum()     # 跨日
        t = day + ((ms + wrap * 86_400_000) * 1000).astype('timedelta64[us]')
        t[(ms < 0) | (ms > 86_400_000)] = np.datetime64('NaT')
        ang = None
        if angles:
            ang = {}
            for key, name in (('sza', 'solar_zenith'), ('vza', 'sc_zenith')):
                ang[key] = grid_interp(grid[name], rin, cin, rows, cols)
            for key, name in (('saz', 'solar_azimuth'), ('vaz', 'sc_azimuth')):
                r = np.deg2rad(grid[name].astype(np.float64))
                ang[key] = np.rad2deg(np.arctan2(grid_interp(np.sin(r), rin, cin, rows, cols),
                                                 grid_interp(np.cos(r), rin, cin, rows, cols))) % 360.
        return lat, lon, t, ang

    def _read(self, s, c, r0, r1, c0, c1, as_tc=False):
        """頻道 c 的反射率 (× cos 太陽天頂角) 或亮溫 (°C)；as_tc = True 時回傳 π L / F0 (真實色用，日地距離另計)。"""
        n, wl, kind, ftype, name, (cal, idx), f = c
        sd = SD(s.files[ftype], SDC.READ)
        try:
            if f == 1:
                raw = sd.select(name)[r0:r1, c0:c1]
            else:
                q0, q1 = r0 // f, -(-r1 // f)
                p0, p1 = c0 // f, -(-c1 // f)
                raw = sd.select(name)[q0:q1, p0:p1]
                raw = np.repeat(np.repeat(raw, f, axis=0), f, axis=1)
                raw = raw[r0 - q0 * f:r0 - q0 * f + (r1 - r0), c0 - p0 * f:c0 - p0 * f + (c1 - c0)]
            coef = sd.select(cal)[:]
            gain = tuple(float(coef[i]) for i in idx) if isinstance(idx, tuple) else float(coef[idx])
            gcal = 1.
            if cal != 'c1':
                gname = 'gcal' if cal == 'gsys' else 'gcal_2km'
                try:
                    g = sd.select(gname)[:]
                    gcal = float(g[idx[1] if isinstance(idx, tuple) else idx])
                except Exception:
                    gcal = 1.
                if not (0.5 < gcal < 2.):
                    gcal = 1.
        finally:
            sd.end()
        rad, sat = radiance(raw, gain, gcal)
        if kind == 'bt':
            out = tir_bt(n, rad) - 273.15
            out[sat] = np.nan
            return out
        refl = np.pi * rad / F0[n]
        if as_tc:
            return refl, sat
        refl = refl * earth_sun_distance(s.time) ** 2
        refl[sat] = SAT_REFL
        return refl

    # ---- 資料 --------------------------------------------------------------
    def prepare(self):
        c = self.channel
        byn = self._table(self.res)
        need = c[3] if c is not None else byn[TC[self.res]['R']][3]
        picks = []
        for s in self.scenes:
            if need not in s.files:
                continue
            w = self._window(s, need)
            if w is not None:
                picks.append((s, w))
        if not picks:
            return False
        c0 = min(w[2] for _, w in picks)
        c1 = max(w[3] for _, w in picks)
        parts, last = [], None
        for s, (r0, r1, _, _) in picks:
            lat, lon, t, ang = self._geo(s, need, r0, r1, c0, c1, angles=c is None)
            keep = np.ones(t.size, bool) if last is None else ~(t <= last)     # 相鄰場景重疊的掃描只留前一個
            if not keep.any():
                continue
            tv = t[keep & ~np.isnat(t)]
            if tv.size:
                last = tv.max()
            parts.append((s, r0, r1, keep, lat[keep], lon[keep], t[keep],
                          {k: v[keep] for k, v in ang.items()} if ang else None))
        if not parts:
            return False
        lats = np.concatenate([p[4] for p in parts])
        lons = np.concatenate([p[5] for p in parts])
        times = np.concatenate([p[6] for p in parts])
        if self.slice_swath(lats, lons) is None:
            return False
        self.time = self.center_time(times)
        if c is None:
            refl, sat = {}, {}
            for col, num in TC[self.res].items():
                got = [self._read(s, byn[num], r0, r1, c0, c1, as_tc=True) for s, r0, r1, keep, *_ in parts]
                refl[col] = self.crop(np.concatenate([g[0][p[3]] for g, p in zip(got, parts)]))
                sat[col] = self.crop(np.concatenate([g[1][p[3]] for g, p in zip(got, parts)]))
            # 飽和的頻道以同一像元未飽和頻道的最大值代替 (雲保持白色；250 m 的紅色在雲上幾乎全部飽和)
            for col in 'RGB':
                others = [np.where(sat[o], np.nan, refl[o]) for o in 'RGB' if o != col]
                with np.errstate(invalid='ignore'):
                    fill = np.fmax(*others)
                refl[col] = np.where(sat[col], np.where(np.isfinite(fill), np.fmax(fill, refl[col]), SAT_REFL),
                                     refl[col])
            ang = {k: self.crop(np.concatenate([p[7][k] for p in parts])) for k in ('sza', 'saz', 'vza', 'vaz')}
            wls = {col: byn[num][1] for col, num in TC[self.res].items()}
            des = earth_sun_distance(parts[0][0].time)
            self._tc = fc.TrueColor(refl, wls, des, (ang['sza'], ang['saz'], ang['vza'], ang['vaz']), None)
        else:
            self.data = self.crop(np.concatenate([self._read(s, c, r0, r1, c0, c1)[keep]
                                                  for s, r0, r1, keep, *_ in parts]))
            if c[2] == 'bt':
                self.report_eyetemp(self.data)
        return True

    def plot(self, canvas, variant):
        if self.channel is None:
            canvas.rgb(self.lons, self.lats, self._tc.rgb(variant))
            return dict(band='TrueColor', colorbar=fc.TC_STYLES[variant], label='TrueColor')
        name = 'CH%02d' % self.channel[0]
        if self.channel[2] == 'ref':
            canvas.mesh(self.lons, self.lats, np.ma.masked_greater(np.ma.masked_invalid(self.data), 1.5),
                        cmap='gray', vmin=0., vmax=1.)
            return dict(band=name, colorbar='', label=name)
        cm = canvas.bt_mesh(self.lons, self.lats, self.data, variant)
        return dict(band=name, colorbar=cm, label=name)


READER = GliReader
