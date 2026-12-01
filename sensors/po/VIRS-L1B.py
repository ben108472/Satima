"""
VIRS-L1B — TRMM VIRS (Visible and Infrared Scanner) Level 1B (NASA PPS / GES DISC)

所需檔案 (一個檔一圈，約 18200 條掃描，每條 261 點；2001/08 軌道抬升後天底約 2.4 km)
  1B.TRMM.VIRS.<定標版本>.<YYYYMMDD>-S<HHMMSS>-E<HHMMSS>.<軌道>.V07A.HDF5   (GPM 格式的 V07，HDF5)
  1B.TRMM.VIRS.<定標版本>.<YYYYMMDD>-S<HHMMSS>-E<HHMMSS>.<軌道>.V08A.nc     (V08，netCDF-4；結構同 V07)
  1B01.<YYYYMMDD>.<軌道>.7.HDF                                              (TRMM 時代的 V7，HDF4)

頻道
  1.CH1 0.63  2.CH2 1.61   反射率 (TOA 反射率 × cos(太陽天頂角)，未除 cos，同 AVHRR 等讀取器)
  3.CH3 3.75  4.CH4 10.8  5.CH5 12.0   亮溫

定標
  - V07 / V08：Swath/Tb (CH3~5，K) 與 Swath/reflectance (CH1~2) 直接取用；reflectance 已除 cos(太陽天頂角)，
    乘回 cos(Swath/solarZenAngle)。
  - V7 (HDF4)：只有輻亮度 channels (mW cm-2 µm-1 sr-1)。2006/10/29 第 51018 軌比對：V7 與 V07A 的輻亮度完全相同
    (五個頻道比值 1.00000)，所以用 V07A 檔內輻亮度與 Tb、reflectance 的關係換算 (TB_FIT、REF_K)：
      亮溫 T = A + B·T*，T* = c2 / (λ ln(1 + c1 / (λ⁵ · 10 L)))   (c1 = 1.191042e8 W µm⁴ m-2 sr-1、c2 = 14387.752 µm K)
      與 V07A 的 Tb 相差 RMS：CH3 0.003 K (最大 0.06)、CH4 0.0002 K、CH5 0.0001 K
      反射率 × cos(太陽天頂角) = REF_K · d² · L   (d = 日地距離，AU；與 V07A 相差約 1e-5)
定位  每個點都有經緯度 (Latitude / Longitude)。V7 與 V07A 相差約 0.4 km (V07 更新了定位)。
時間  ScanTime 的 Year、DayOfYear、Hour、Minute、Second、MilliSecond (V7 在根目錄)。
"""
import datetime
import os
import re

import numpy as np

from satima.core.colormaps import ask_colormaps
from satima.core.i18n import tr
from satima.po import SatReader, ui, swath

_GPM = re.compile(r'^1B\.TRMM\.VIRS\.[^.]+\.(\d{8})-S(\d{6})-E(\d{6})\.(\d+)\.(V\w+)\.(HDF5|nc)$', re.I)
_V7 = re.compile(r'^1B01\.(\d{6}|\d{8})\.(\d+)\.(\d+)\.HDF$', re.I)
# 頻道：(編號, 波長 µm, 種類)
CHANNELS = ((1, 0.63, 'ref'), (2, 1.61, 'ref'), (3, 3.75, 'bt'), (4, 10.8, 'bt'), (5, 12.0, 'bt'))
C1 = 1.191042e8         # W µm⁴ m-2 sr-1
C2 = 1.4387752e4        # µm K
# V7 輻亮度 -> 亮溫 (以 V07A 的 Tb 擬合)：(等效波長 µm, A, B)
TB_FIT = {3: (3.792863, -0.882795, 1.004251), 4: (10.721774, -0.586776, 1.002589), 5: (11.912273, -0.525648, 1.002567)}
# V7 輻亮度 -> 反射率 × cos(太陽天頂角) 在日地距離 1 AU 時的係數 (= π / E0；以 V07A 的 reflectance 換算)
REF_K = {1: 0.018684, 2: 0.127935}
FILL = -999.


def _header(text):
    """PPS 的 FileHeader ('Key=value;\\n…') -> dict。"""
    if isinstance(text, bytes):
        text = text.decode('latin1')
    out = {}
    for item in str(text).split(';'):
        k, _, v = item.strip().partition('=')
        if k:
            out[k.strip()] = v.strip()
    return out


def _iso(text):
    return datetime.datetime.strptime(text[:19], '%Y-%m-%dT%H:%M:%S')


def earth_sun_distance(t):
    """日地距離 (AU)，近似式：1 − 0.01672 cos(0.9856° (年中日 − 4))。"""
    doy = t.timetuple().tm_yday
    return 1. - 0.01672 * np.cos(np.deg2rad(0.9856 * (doy - 4)))


def _text(c):
    n, wl, kind = c
    return 'CH%d(%s)' % (n, ('%.2f' % wl).rstrip('0').rstrip('.'))


class VirsFile:
    def __init__(self, fullname):
        self.fullname = fullname
        base = os.path.basename(fullname)
        self.satellite = 'TRMM'
        m = _GPM.match(base)
        if m:
            self.kind = 'gpm'
            self.version = m.group(5).upper()
            self.orbit = int(m.group(4))
            self.time = datetime.datetime.strptime(m.group(1) + m.group(2), '%Y%m%d%H%M%S')
            self.end = datetime.datetime.strptime(m.group(1) + m.group(3), '%Y%m%d%H%M%S')
            if self.end < self.time:
                self.end += datetime.timedelta(days=1)
            return
        m = _V7.match(base)
        if not m:
            raise ValueError(tr('不認得的 VIRS 檔名：%s', 'Unexpected VIRS file name: %s') % fullname)
        self.kind = 'v7'
        self.version = 'V%s' % m.group(3)
        self.orbit = int(m.group(2))
        from pyhdf.SD import SD, SDC
        sd = SD(fullname, SDC.READ)
        try:
            h = _header(sd.attributes().get('FileHeader', ''))
        finally:
            sd.end()
        self.time = _iso(h['StartGranuleDateTime'])
        self.end = _iso(h['StopGranuleDateTime'])

    def __lt__(self, other):
        return self.time < other.time

    # ---- 讀取 (V07/V08：h5py；V7：pyhdf) -----------------------------------------
    def _read(self, name, rows=None):
        """變數 name (V07/V08 為 Swath/ 之下的路徑) 的第 rows (slice) 列。"""
        rows = rows if rows is not None else slice(None)
        if self.kind == 'gpm':
            import h5py
            with h5py.File(self.fullname, 'r') as f:
                return f['Swath/' + name][rows]
        from pyhdf.SD import SD, SDC
        sd = SD(self.fullname, SDC.READ)
        try:
            d = sd.select(name.split('/')[-1])
            n = d.info()[2]
            n0 = n[0] if isinstance(n, list) else n
            r = range(n0)[rows]
            return d[r.start:r.stop:r.step] if len(r) else d[0:0]
        finally:
            sd.end()

    def latlon(self, rows=None):
        lat = np.asarray(self._read('Latitude', rows), dtype=np.float32)
        lon = np.asarray(self._read('Longitude', rows), dtype=np.float32)
        bad = ~((np.abs(lat) <= 90.) & (np.abs(lon) <= 180.))
        lat[bad] = np.nan
        lon[bad] = np.nan
        return lat, lon

    def row_times(self, rows=None):
        pre = 'ScanTime/' if self.kind == 'gpm' else ''
        v = {k: np.asarray(self._read(pre + k, rows), dtype=np.int64)
             for k in ('Year', 'DayOfYear', 'Hour', 'Minute', 'Second', 'MilliSecond')}
        ok = (v['Year'] > 1990) & (v['DayOfYear'] >= 1) & (v['Hour'] >= 0) & (v['Minute'] >= 0) & (v['Second'] >= 0) \
            & (v['MilliSecond'] >= 0)
        year = np.where(ok, v['Year'], 2000)
        t = ((year - 1970).astype('datetime64[Y]').astype('datetime64[us]')
             + ((v['DayOfYear'] - 1) * 86_400_000_000 + v['Hour'] * 3_600_000_000 + v['Minute'] * 60_000_000
                + v['Second'] * 1_000_000 + v['MilliSecond'] * 1000).astype('timedelta64[us]'))
        t[~ok] = np.datetime64('NaT')
        return t

    def channel(self, c, rows=None):
        """頻道 c 的反射率 (× cos 太陽天頂角，0~1) 或亮溫 (°C)；無效為 NaN。"""
        n, wl, kind = c
        if self.kind == 'gpm':
            if kind == 'bt':
                out = np.asarray(self._read('Tb', rows)[..., n - 3], dtype=np.float64)
                out[out < 100.] = np.nan
                return out - 273.15
            refl = np.asarray(self._read('reflectance', rows)[..., n - 1], dtype=np.float64)
            sza = np.asarray(self._read('solarZenAngle', rows), dtype=np.float64)
            refl[(refl < -1.) | ~(np.abs(sza) <= 180.)] = np.nan
            return refl * np.clip(np.cos(np.deg2rad(sza)), 0., 1.)
        rad = np.asarray(self._read('channels', rows)[..., n - 1], dtype=np.float64)
        rad[rad <= FILL] = np.nan
        if kind == 'ref':
            return REF_K[n] * earth_sun_distance(self.time) ** 2 * rad
        lam, a, b = TB_FIT[n]
        with np.errstate(invalid='ignore', divide='ignore'):
            ts = C2 / (lam * np.log(1. + C1 / (lam ** 5 * 10. * rad)))
        ts[~(rad > 0)] = np.nan
        return a + b * ts - 273.15


class VirsReader(SatReader):
    NAME = 'VIRS-L1B'
    SENSOR = 'VIRS'
    SOURCE = 'PPS'
    DESCRIPTION = 'TRMM VIRS Level 1B (NASA PPS：V07 HDF5、V08 netCDF-4、V7 HDF4)'
    DESCRIPTION_EN = 'TRMM VIRS Level 1B (NASA PPS: V07 HDF5, V08 netCDF-4, V7 HDF4)'
    PATTERNS = ('1B.TRMM.VIRS.*.HDF5', '1B.TRMM.VIRS.*.nc', '1B01.*.HDF', '1B01.*.hdf')
    MULTI_FILE = False

    def make_file(self, name):
        return VirsFile(name)

    def listing(self, f):
        return (f.satellite, f.version, f.time)

    def select_band(self):
        refs = [c for c in CHANNELS if c[2] == 'ref']
        bts = [c for c in CHANNELS if c[2] == 'bt']
        print('Products:')
        ui.print_columns([('Reflectance', ['%2d.%s' % (c[0], _text(c)) for c in refs]),
                          ('Brightness temperature', ['%2d.%s' % (c[0], _text(c)) for c in bts])])
        k = ui.ask_int(tr('輸入產品編號：', 'Input the product: '), range(1, len(CHANNELS) + 1))
        self.channel = CHANNELS[k - 1]
        self.res = '2km'

    def select_variants(self):
        if self.channel[2] == 'bt':
            return ask_colormaps(self.cfg, 'ir')
        return [None]

    def _rows(self, f):
        """地圖範圍內的列 (r0, r1)；不在範圍內 None。"""
        lat, lon = f.latlon(slice(None, None, 10))
        latmin, latmax, lonmin, lonmax = self.georange
        m = 0.3
        lonw = swath.wrap_lon(lon, self.center[1])
        with np.errstate(invalid='ignore'):
            inside = (lat > latmin - m) & (lat < latmax + m) & (lonw > lonmin - m) & (lonw < lonmax + m)
        rows = np.flatnonzero(inside.any(axis=1))
        if rows.size == 0:
            return None
        return max(0, (rows[0] - 1) * 10), (rows[-1] + 2) * 10

    def prepare(self):
        f = self.files[0]
        rr = self._rows(f)
        if rr is None:
            return False
        rows = slice(*rr)
        lats, lons = f.latlon(rows)
        if self.slice_swath(lats, lons) is None:
            return False
        self.time = self.center_time(f.row_times(rows))
        self.data = self.crop(f.channel(self.channel, rows))
        if self.channel[2] == 'bt':
            self.report_eyetemp(self.data)
        return True

    def plot(self, canvas, variant):
        name = 'CH%d' % self.channel[0]
        if self.channel[2] == 'ref':
            canvas.mesh(self.lons, self.lats, np.ma.masked_greater(np.ma.masked_invalid(self.data), 1.5),
                        cmap='gray', vmin=0., vmax=1.)
            return dict(band=name, colorbar='', label=name)
        cm = canvas.bt_mesh(self.lons, self.lats, self.data, variant)
        return dict(band=name, colorbar=cm, label=name)


READER = VirsReader
