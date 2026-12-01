"""ADEOS-II (Midori-II) AMSR Level 1B 亮溫 (JAXA，HDF4)

檔名  A2AMS<YYMMDD><路徑 2 位><M><A/D>_P01B0000000.00   (例如 A2AMS03091337MD_P01B0000000.00：2003-09-13 第 37 路徑、降軌；
      一個檔約半圈，2037 條掃描)
頻道  6.925、10.65、18.7、23.8、36.5 GHz 的 V / H，50.3、52.8 GHz 的 V，89.0 GHz A / B 兩組掃描的 V / H
      (每條掃描低頻 196 點，89 GHz 各 392 點)
亮溫  '<頻率>GHz-<極化>_Brightness_Temperature' (89 GHz 為 '89.0GHz-<極化>-<A/B>_…')，int16 × SCALE FACTOR (0.1 K)
經緯度  'Lat_of_Observation_Point_Except_89B' / 'Long_…' (89A 的位置，392 點) 與 '…_for_89B'，int16 × 0.01 度。
      低頻沒有自己的經緯度，JAXA 的說明是低頻在 89A 的奇數點 (0 起算第 2i 點)。
時間  檔內沒有逐條掃描的時間：由全域屬性 RangeBeginning / RangeEnding 的時間依掃描數均分 (每條約 1.5 秒)。
89 GHz  [swath] merge_ab = true 時 A、B 合併成一個頻道 (89V、89H)，false 時分列為 89V-A、89V-B…

定位修正 (POSITION)：檔內的經緯度沿掃描方向偏了約一個 89A 取樣點 (約 5 km)。以 2003-09-13 第 352 軌 (降軌，85°N~86°S)
  的亮溫與 GSHHS 海岸線 (海陸遮罩) 的相關檢驗，相關最高的位置 (89A 取樣點，可為小數)：
    6.925 GHz 在 89A 第 2i−0.75 點、10.65 GHz 2i−1.25、18.7 / 23.8 / 36.5 GHz 2i−1.5、50.3 / 52.8 GHz 2i−1.25
    (52.8 GHz 看不到地面，與 50.3 GHz 相同)；89A 在第 i−1.125 點、89B 在 i−1.25 點。
  相關係數由 0.40~0.63 提高到 0.51~0.74；沿軌方向不需移動。同一方法用在 AMSR2 (JAXA 的 co-registration) 時偏差在
  ±0.25 點內，方法本身沒有偏差。依緯度分五段時 89A 的最佳位移在 −0.5~−1.25 點，所以修正後仍可能有 1~2 km 的誤差。
  只檢驗過一軌。
"""
import datetime
import os
import re

import numpy as np
from pyhdf.SD import SD, SDC

from satima.mw.reader import Channel, Geo, Scene, SwathReader, band_name, clean_latlon, to_seconds
from satima.mw.swath import unit

FILENAME = re.compile(r'^A2AMS(\d{6})(\d{2})(\w)([AD])_P01B', re.I)
# (資料集中的頻率字樣, 中心頻率 GHz, 極化, 地理定位組)
_LOW = (('6GHz', 6.925, 'VH', '6G'), ('10.65GHz', 10.65, 'VH', '10G'), ('18.7GHz', 18.7, 'VH', '18G'),
        ('23.8GHz', 23.8, 'VH', '23G'), ('36.5GHz', 36.5, 'VH', '36G'), ('50.3GHz', 50.3, 'V', '50G'),
        ('52.8GHz', 52.8, 'V', '50G'))
# 各地理定位組在檔內 89A (或 89B) 經緯度上的位置：低頻為 2i + 位移，89A / 89B 為 i + 位移 (見模組說明)
POSITION = {'6G': -0.75, '10G': -1.25, '18G': -1.5, '23G': -1.5, '36G': -1.5, '50G': -1.25, '89A': -1.125, '89B': -1.25}
_LAT = {'89A': 'Lat_of_Observation_Point_Except_89B', '89B': 'Lat_of_Observation_Point_for_89B'}
_LON = {'89A': 'Long_of_Observation_Point_Except_89B', '89B': 'Long_of_Observation_Point_for_89B'}


def _text(v):
    return str(v).strip().rstrip('\x00').strip()


def _range_time(attrs, which):
    """RangeBeginningDate + RangeBeginningTime ('2003-09-13'、'14:29:36.78Z') -> datetime。"""
    d, t = _text(attrs['Range%sDate' % which]), _text(attrs['Range%sTime' % which]).rstrip('Z')
    return datetime.datetime.strptime(d + ' ' + t, '%Y-%m-%d %H:%M:%S.%f' if '.' in t else '%Y-%m-%d %H:%M:%S')


def resample_scan(lat, lon, start, step, n, shift):
    """沿掃描方向取第 start + step·i + shift 點的位置 (i = 0..n-1；小數位置以相鄰兩點的單位向量線性內插，
    超出兩端時以最外側兩點外插)。回傳 (lat, lon) float32。"""
    p = unit(lat, lon)
    m = p.shape[1]
    x = start + step * np.arange(n, dtype=np.float64) + shift
    i0 = np.clip(np.floor(x).astype(int), 0, m - 2)
    f = (x - i0)[None, :, None]
    q = (1. - f) * p[:, i0] + f * p[:, i0 + 1]
    with np.errstate(invalid='ignore'):
        q /= np.linalg.norm(q, axis=-1, keepdims=True)
        la = np.rad2deg(np.arcsin(np.clip(q[..., 2], -1., 1.)))
        lo = np.rad2deg(np.arctan2(q[..., 1], q[..., 0]))
    return la.astype(np.float32), lo.astype(np.float32)


class AMSRADEOS2Reader(SwathReader):
    NAME = 'AMSR-L1B'
    SENSOR = 'AMSR'
    SATELLITE = 'ADEOS-II'
    SOURCE = 'JAXA'
    DESCRIPTION = 'ADEOS-II AMSR Level 1B 亮溫 (JAXA，HDF4)'
    DESCRIPTION_EN = 'ADEOS-II AMSR Level 1B brightness temperature (JAXA, HDF4)'
    PATTERNS = ('A2AMS*_P01B*',)

    def scenes(self, folder='.'):
        out = []
        for name in self.find(folder):
            m = FILENAME.match(os.path.basename(name))
            if not m:
                continue
            path = os.path.join(folder, name)
            sd = SD(path, SDC.READ)
            try:
                attrs = sd.attributes()
                start, end = _range_time(attrs, 'Beginning'), _range_time(attrs, 'Ending')
                if end < start:
                    end += datetime.timedelta(days=1)
                nscan = int(_text(attrs.get('NumberofScans', '0')) or 0)
                orbit = _text(attrs.get('StartOrbitNumber', '')) or m.group(2)
            finally:
                sd.end()
            out.append(Scene(self.SATELLITE, self.SENSOR, start, end, file=path, orbit=orbit + m.group(4).upper(),
                             format='L1B', extra={'nscan': nscan}))
        return out

    def channels(self, scene):
        out = []
        for tag, freq, pols, grp in _LOW:
            for pol in pols:
                out.append(Channel(band_name(freq, pol), freq, pol, grp,
                                   key=('%s-%s_Brightness_Temperature' % (tag, pol),)))
        for pol in 'VH':
            a = '89.0GHz-%s-A_Brightness_Temperature' % pol
            b = '89.0GHz-%s-B_Brightness_Temperature' % pol
            if self.cfg.swath.merge_ab:
                out.append(Channel(band_name(89.0, pol), 89.0, pol, '89A+89B', key=(a, b)))
            else:
                out.append(Channel(band_name(89.0, pol, suffix='-A'), 89.0, pol, '89A', key=(a,)))
                out.append(Channel(band_name(89.0, pol, suffix='-B'), 89.0, pol, '89B', key=(b,)))
        return out

    @staticmethod
    def _latlon(sd, src):
        la, lo = sd.select(_LAT[src]), sd.select(_LON[src])
        sla = float(la.attributes().get('SCALE FACTOR', 0.01))
        slo = float(lo.attributes().get('SCALE FACTOR', 0.01))
        lat = la[:].astype(np.float64) * sla
        lon = lo[:].astype(np.float64) * slo
        return clean_latlon(lat, lon)

    def geo(self, scene, group):
        out = []
        sd = SD(scene.file, SDC.READ)
        try:
            n = sd.select(_LAT['89A']).info()[2][0]
            t0, t1 = to_seconds(scene.time), to_seconds(scene.end)
            time = t0 + (t1 - t0) * np.arange(n) / max(n - 1, 1)
            for g in group.split('+'):
                src = g if g in ('89A', '89B') else '89A'
                lat, lon = self._latlon(sd, src)
                if g in ('89A', '89B'):
                    lat, lon = resample_scan(lat, lon, 0., 1., lat.shape[1], POSITION[g])
                else:
                    lat, lon = resample_scan(lat, lon, 0., 2., lat.shape[1] // 2, POSITION[g])
                out.append(Geo(lat, lon, time, (scene.file, g)))
        finally:
            sd.end()
        return out

    def tb(self, scene, channel):
        out = []
        sd = SD(scene.file, SDC.READ)
        try:
            for name in channel.key:
                d = sd.select(name)
                raw = d[:]
                scale = float(d.attributes().get('SCALE FACTOR', 0.1))
                data = raw.astype(np.float32) * np.float32(scale)
                data[(raw <= 0) | (raw >= 32767)] = np.nan
                out.append(data)
        finally:
            sd.end()
        return out


READER = AMSRADEOS2Reader
