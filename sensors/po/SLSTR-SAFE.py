"""
SLSTR-SAFE — Sentinel-3A/B SLSTR L1B RBT，SAFE 格式
原始腳本：SatimaV3-S3-loop.py

所需檔案
  SAFE 產品 S3A_SL_1_RBT____<開始>_<結束>_..._.SEN3 (資料夾內為 xfdumanifest.xml + 各頻道 NetCDF)
  可為 .SEN3.tar、.SEN3.zip 或已解壓的 .SEN3 資料夾

頻道
  1.S1 0.555  2.S2 0.659  3.S3 0.865  4.S4 1.375  5.S5 1.61  6.S6 2.25   (a 視角 500 m，天底，反射率)
  7.S7 3.74   8.S8 10.85  9.S9 12.0                                       (i 視角 1 km，天底，亮溫)

可見光 / 短波紅外反射率 (參考 satpy slstr_l1b 與 ESA SLSTR L1 產品說明)
  ρ = π · L · adj / (F0 · cos θs)
  L    Sn_radiance_an (mW m-2 sr-1 nm-1)
  F0   Sn_quality_an.nc 的 Sn_solar_irradiance_an，依 indices_an.nc 的 detector_an 逐像元選偵測器
       (已含當日的日地距離修正：同一年 9/22 與 10/29 的 F0 差 2.1%，與日地距離的理論值 2.0% 相符)
  θs   geometry_tn.nc 的 solar_zenith_tn (16 km × 1 km tie-point 網格)，
       依 cartesian_tx / cartesian_an 的影像平面座標 (x, y) 雙線性內插到 500 m 網格 (同 satpy 作法)；
       1/cos θs 使用 satima.truecolor.sunz_corr (88° 起漸減，晨昏線附近不會爆亮)
  adj  ESA 建議的替代校正係數 (S3.PN-SLSTR-L1.08；satpy CHANCALIB_FACTORS 天底值)。
       新版產品 (quality 檔有 Sn_vic_cal_factor_an) 已在輻射值中套用，不再重複乘；
       舊版產品 (例如 processing baseline 003) 沒有此變數時才乘上

S8 (10.85 µm) 冷端無訊號 ([slstr] s8_cold；2016/09/13 的兩個 Sentinel-3A 夜間檔驗證)
  S8 的計數在冷雲頂歸零，ESA 處理器把這些像元設為缺值、S8_exception_in 標記 no_signal (bit 3)；
  下限依偵測器而不同 (detector_in 0：201.7 K ≈ −71.4 °C，1：204.1 K ≈ −69.1 °C；兩個偵測器沿軌交錯，
  兩個下限之間會一列有值一列缺值)，更冷的原始量測不在產品裡 (斜視 S8_BT_io 也一樣)，無法還原。
  兩個檔的 S8 缺值 10.7% / 5.0%，全部是 no_signal (S9 < 204 K 處) 加上掃描帶外緣的 unfilled_pixel；
  S9 (12.0 µm) 沒有這個問題 (最低 184 K)。
  "s9" (預設)：以同一像元的 S9 推估 S8 = S9 + d (資料為各檔接起來後的整段，檔與檔之間不會有接縫)：
        d = S8 − S9 對 S9 的線性擬合，用 S9 在較高的下限 +2 ~ +18 K 的像元 (這個範圍的 S8 不會被截掉；
        點數不足時用最冷的像元的中位數)；比擬合範圍冷的部分斜率減半 (S8_COLD_SLOPE)；d 不小於 0；
        推估值不高於該偵測器的下限。
        - 斜率減半：S8 − S9 越冷越平 (擬合範圍 222–240 / 214–230 / 206–222 K 的斜率 0.085 / 0.061 / 0.040)，
          直線外推偏冷、外推段用常數則偏暖，兩者誤差大小相近、方向相反 (下限抬高 10 / 18 K 的模擬：
          直線 −0.10 ~ −0.79 K，常數 +0.25 ~ +0.82 K)，取中間。0.5 由這兩個檔選出，需要更多樣本確認。
        - 兩個偵測器共用同一條線：實測的 S8 兩個偵測器之間沒有偏差 (−69 ~ −66 °C 相鄰列平均差 +0.01 K)，
          各自擬合 (範圍差 2.3 K) 外推到深冷處會差 0.2 K，形成奇偶列交替的條紋。
        驗證：(1) 把兩個偵測器的下限人為抬高 10 / 18 K，以相同作法推估被截掉的像元 (有真值)：
            各深度 (下限以下 0–18 K) 的偏差 −0.07 ~ +0.19 K、RMSE 0.33–0.67 K；直接拿 S9 當 S8 則偏冷約 1 K。
        (2) F2 (同為 10.8 µm 的火點頻道，動態範圍較寬) 在 S8 下限以下仍有部分量測 (F2 本身在 200.00 K 截斷，
            冷端比 S8 暖 1.5–1.7 K，以兩者都有值的像元線性修正)：S8 無訊號而 F2 有值的 4.3 萬 / 1.2 萬個像元
            (198–205 K)，推估值比修正後的 F2 低 0.10 / 0.35 K、標準差 0.33 / 0.39 K。
        (3) 深冷處推估值的奇偶列差 (偵測器 0 比 1 低約 0.2 K) 與 S9 本身相同，不是補值造成的。
        F2 只涵蓋 S8 無訊號像元的 1/3 而且需要修正偏差，所以不用來補值。
  "floor"：畫成該偵測器的下限 (實際更冷；冷雲頂是一片平的顏色，兩個下限不同所以有細條紋)
  "nan"  ：當成缺值 (官方產品原樣)
  裁切範圍內有 S8 無訊號的像元時印出比例；S7 在冷雲頂另有 invalid_radiance (輻亮度 ≤ 0) 的缺值，未處理。

與原腳本的差異
  - 反射率由 πL/1500 的近似改為上式 (原本三個頻道都除 1500 且未除 cos θs；
    例如 θs = 40° 時 S1 約為正確值的 0.97 倍、S2 0.79 倍、S3 只有 0.49 倍)
  - 移除可見光繪圖前「反射率 < 0.01 改成最大值」的處理 (正確反射率下會把暗的海面畫成白色；
    填充值本來就已由 NetCDF 自動遮蔽)
  - 選單加入 S4–S6 (短波紅外反射率) 與 S7 (亮溫)
  - 兩種 dpi 的檔名頻道格式不一致 (B8 / B08)，統一為 B08
  - 不再解壓縮：直接從 zip / tar 讀取 NetCDF (原本每次整包解壓到目前目錄)，也接受已解壓的 .SEN3 資料夾
  - 中心時間：取最接近輸入中心點的像元，用該像元的實際觀測時間 (由掃描編號換算，GPS 時間已換成 UTC)
    (原本以檔名起訖時間依裁切範圍的中間列線性推算；錐狀掃描使掃描邊緣比列時間晚可達 1 分鐘)
"""
from datetime import datetime

import numpy as np
from scipy.interpolate import RectBivariateSpline

from satima.po import SatReader, ui, archive, swath, obstime, truecolor as tc
from satima.core.colormaps import ask_colormaps
from satima.core.i18n import tr

CHANNEL_MENU = ('1.VIS(0.555) 2.VIS(0.659) 3.VIS(0.865) 4.SWIR(1.375) 5.SWIR(1.61) 6.SWIR(2.25) '
                '7.IR(3.74) 8.IR(10.85) 9.IR(12.0)')
REFL_CHANNELS = (1, 2, 3, 4, 5, 6)
BT_CHANNELS = (7, 8, 9)
# ESA S3.PN-SLSTR-L1.08 建議的天底視角輻射值調整 (僅用於沒有 vic_cal_factor 的舊版產品)
RAD_ADJUST_NADIR = {1: 0.97, 2: 0.98, 3: 0.98, 4: 1.0, 5: 1.11, 6: 1.13}
NO_SIGNAL = 8               # S*_exception_in 的 no_signal 位元 (計數為 0)
S8_COLD_FIT = (2., 18.)     # 擬合 S8 − S9 的 S9 範圍 (高於兩個偵測器中較高的 S8 下限幾 K)：這個範圍的 S8 不會被截掉
S8_COLD_MIN_FIT = 1000      # 擬合所需的最少像元數；不足時改用最冷的這麼多個像元的 S8 − S9 中位數
S8_COLD_SLOPE = 0.5         # 擬合範圍以下 (外推段) 的斜率 = 擬合斜率 × 此值 (S8 − S9 越冷越平；見檔頭)


def s8_cold_fill(s8, s9, no_signal, det, mode):
    """S8 冷端無訊號像元的處理 ([slstr] s8_cold，見檔頭)。s8 / s9：亮溫 (°C，缺值 NaN；"floor" 時 s9 可為 None)；
    no_signal：S8_exception_in 的 no_signal 遮罩；det：indices_in 的 detector_in。回傳處理後的 S8 (新陣列)。"""
    out = s8.copy()
    if mode == 'nan':
        return out
    floors = {}                                     # 各偵測器量到的最低值 (計數 1 附近)
    for d in np.unique(det[no_signal]):
        good = (det == d) & np.isfinite(s8)
        if good.any():
            floors[d] = float(s8[good].min())
    if not floors:
        return out
    coef = None
    if mode == 's9':
        # 兩個偵測器共用同一條線：實測的 S8 兩個偵測器之間沒有偏差，S8 − S9 對 S9 又是彎的，
        # 各用自己的下限擬合 (範圍差 2.3 K) 外推後會在深冷處差 0.2 K，成為奇偶列交替的條紋
        good = np.isin(det, list(floors)) & np.isfinite(s8) & np.isfinite(s9)
        x0 = max(floors.values()) + S8_COLD_FIT[0]     # 擬合範圍的冷端；更冷的是外推
        coef, n = _s8_minus_s9(s8[good], s9[good], max(floors.values()))
        coldest = float(np.nanmin(np.where(no_signal, s9, np.nan)))
        print(tr('S8 冷端無訊號以 S9 推估：S9 = %.1f °C 處 S8 - S9 = %+.2f K (%d 點擬合，斜率 %.4f)，'
                 '更冷處斜率減半，最冷的 S9 = %.1f °C 處 %+.2f K',
                 'S8 no-signal pixels estimated from S9: at S9 = %.1f °C, S8 - S9 = %+.2f K (fitted on %d pixels, slope %.4f); '
                 'half the slope below that, at the coldest S9 = %.1f °C: %+.2f K')
              % (x0, np.polyval(coef, x0), n, coef[0], coldest, _s8_offset(coef, coldest, x0)))
    for d, floor in floors.items():
        sel = (det == d) & no_signal
        if coef is None:
            out[sel] = floor
            print(tr('S8 偵測器 %d：下限 %.2f °C，%d 個無訊號像元畫成下限 (實際更冷)',
                     'S8 detector %d: lower limit %.2f °C; %d no-signal pixels drawn at the limit (the true value is colder)')
                  % (d, floor, np.count_nonzero(sel)))
            continue
        sel &= np.isfinite(s9)
        out[sel] = np.minimum(s9[sel] + _s8_offset(coef, s9[sel], x0), floor)
        print(tr('S8 偵測器 %d：下限 %.2f °C，推估 %d 個無訊號像元 (不高於下限)',
                 'S8 detector %d: lower limit %.2f °C; %d no-signal pixels estimated (no warmer than the limit)')
              % (d, floor, np.count_nonzero(sel)))
    return out


def _s8_offset(coef, s9, x0):
    """S8 − S9 (K)：S9 ≥ x0 (擬合範圍內) 照擬合的直線；更冷處斜率乘上 S8_COLD_SLOPE；不小於 0。"""
    s9 = np.asarray(s9, dtype=np.float64)
    d = np.polyval(coef, np.maximum(s9, x0)) + S8_COLD_SLOPE * coef[0] * np.minimum(s9 - x0, 0.)
    return np.maximum(d, 0.)


def _s8_minus_s9(s8, s9, floor):
    """S8 − S9 對 S9 (°C) 的一次式係數與擬合點數：S9 在 floor + S8_COLD_FIT 範圍內；點數不足時改用最冷的
    S8_COLD_MIN_FIT 個像元 (S9 ≥ floor + S8_COLD_FIT[0]) 的中位數 (常數)。"""
    ok = np.isfinite(s9) & (s9 >= floor + S8_COLD_FIT[0])
    fit = ok & (s9 < floor + S8_COLD_FIT[1])
    n = np.count_nonzero(fit)
    if n >= S8_COLD_MIN_FIT:
        return np.polyfit(s9[fit], s8[fit] - s9[fit], 1), n
    if ok.any():
        idx = np.argsort(s9[ok])[:S8_COLD_MIN_FIT]
        return np.array([0., float(np.median((s8[ok] - s9[ok])[idx]))]), len(idx)
    return np.array([0., 0.]), 0


# ===== 單一檔案 =====
class SlstrFile:

    def __init__(self, fullname, channel=None, time=None):
        self.fullname = fullname
        self.channel = channel
        self.satellite = 'Sentinel-%s' % (self.fullname[1:3])
        if time:
            self.time = datetime.strptime(time, '%Y%m%dT%H%M%S')
        else:
            self.time = datetime.strptime(self.fullname[16:31], '%Y%m%dT%H%M%S')
        try:                    # 檔名第 2 個時間是結束時間：S3A_xx_1_xxx____<起>_<訖>_…
            self.end = datetime.strptime(self.fullname[32:47], '%Y%m%dT%H%M%S')
        except ValueError:
            self.end = None

    def __lt__(self, other):
        return self.time < other.time

    def _dataset(self, key):
        '''開啟 SAFE 產品中名稱包含 key 的 NetCDF (zip / tar 直接讀進記憶體，不解壓縮)。'''
        if getattr(self, 'safe', None) is None:
            self.safe = archive.SafeProduct(self.fullname)
        return self.safe.dataset(key)

    def extract(self):
        print(self.fullname)
        if self.channel in REFL_CHANNELS:
            name = 'S%s_radiance_an' % (int(self.channel))
            nc_obj = self._dataset(name)
            radiance = nc_obj.variables[name][:]
            nc_obj.close()
            data = self.rad_to_refl(radiance, int(self.channel))
        else:
            name = 'S%s_BT_in' % (int(self.channel))
            nc_obj = self._dataset(name)
            data = nc_obj.variables[name][:] - 273.15
            exc = np.ma.filled(nc_obj.variables['S%d_exception_in' % int(self.channel)][:], 0)
            nc_obj.close()
            self.no_signal = (exc & NO_SIGNAL) > 0      # S8 冷端無訊號 (見檔頭)
        print(name, 'max', np.nanmax(data))
        return data

    def detectors(self):
        """i 網格各像元的偵測器編號 (indices_in 的 detector_in；255 = 無)。"""
        ind = self._dataset('indices_in')
        det = np.ma.filled(ind.variables['detector_in'][:], 255).astype(np.int16)
        ind.close()
        return det

    def bt(self, channel):
        """i 網格天底的亮溫 (°C，缺值 NaN)。"""
        name = 'S%d_BT_in' % channel
        nc_obj = self._dataset(name)
        data = swath.as_float(nc_obj.variables[name][:]) - 273.15
        nc_obj.close()
        return data

    def rad_to_refl(self, radiance, channel):
        """輻射 (a 視角天底) -> 反射率 πL·adj / (F0·cosθs)。"""
        q = self._dataset('S%d_quality_an' % channel)
        f0 = np.ma.filled(q.variables['S%d_solar_irradiance_an' % channel][:].astype(np.float64), np.nan)
        has_vic = ('S%d_vic_cal_factor_an' % channel) in q.variables
        vic = float(q.variables['S%d_vic_cal_factor_an' % channel][0]) if has_vic else None
        q.close()
        ind = self._dataset('indices_an')
        det = np.ma.filled(ind.variables['detector_an'][:], -1).astype(np.int32)
        ind.close()

        adj = 1.0 if has_vic else RAD_ADJUST_NADIR[channel]
        print('S%d F0 %s mW m-2 nm-1, %s' % (channel, np.round(f0, 2),
              tr('已套用替代校正係數 %.4f', 'vicarious factor %.4f already applied') % vic if has_vic
              else tr('套用 ESA 建議的調整係數 %.2f', 'apply ESA adjustment %.2f') % adj))
        f0_px = np.where(det >= 0, f0[np.clip(det, 0, f0.size - 1)], np.nan)
        sza = self.solar_zenith(radiance.shape)
        rad = swath.as_float(radiance)
        with np.errstate(invalid='ignore', divide='ignore'):
            refl = np.pi * rad * adj / f0_px * tc.sunz_corr(sza)
        return np.ma.masked_invalid(refl)

    def solar_zenith(self, shape):
        """太陽天頂角：tie-point 網格 (tx) 依影像平面座標雙線性內插到 a 視角 500 m 網格。"""
        geom = self._dataset('geometry_tn')
        sza = swath.fill_invalid(swath.as_float(geom.variables['solar_zenith_tn'][:]))
        geom.close()
        tx = self._dataset('cartesian_tx')
        x_tx = swath.as_float(tx.variables['x_tx'][0, :])
        y_tx = swath.as_float(tx.variables['y_tx'][:, 0])
        tx.close()
        an = self._dataset('cartesian_an')
        x_an = swath.as_float(an.variables['x_an'][:])
        y_an = swath.as_float(an.variables['y_an'][:])
        an.close()
        if x_tx[0] > x_tx[-1]:          # x 沿行遞減 -> 反轉成遞增
            x_tx, sza = x_tx[::-1], sza[:, ::-1]
        spline = RectBivariateSpline(y_tx, x_tx, sza, kx=1, ky=1)
        out = np.full(shape, np.nan)
        ok = np.isfinite(x_an) & np.isfinite(y_an)
        out[ok] = spline.ev(y_an[ok], x_an[ok])
        return out

    def geocoord(self):
        if self.channel in REFL_CHANNELS:
            nc_obj = self._dataset('geodetic_an.nc')
            lats = nc_obj.variables['latitude_an'][:]
            lons = nc_obj.variables['longitude_an'][:]
        else:
            nc_obj = self._dataset('geodetic_in.nc')
            lats = nc_obj.variables['latitude_in'][:]
            lons = nc_obj.variables['longitude_in'][:]
        nc_obj.close()
        print(np.amax(lats), np.amin(lats), np.amax(lons), np.amin(lons))
        return lats, lons

    def plot(self, canvas, lats, lons, data, variant):
        if data.size == 0:
            return ''
        if self.channel in REFL_CHANNELS:
            canvas.mesh(lons, lats, data, cmap='gray', vmin=0.0, vmax=1.0)
            return ''
        return canvas.bt_mesh(lons, lats, data, variant)

    def row_times(self):
        """每個像元的觀測時間 (UTC，與 geocoord 同大小的 2-D 陣列)，依 indices 檔的掃描編號換算：
            t = Nadir_Minimal_ts + (scan − Nadir_First_scan) × SCANSYNC + (NADIR_FIRST_PIXEL + pixel) × PIXSYNC
        SLSTR 為錐狀掃描，同一列的觀測時間並不相同：與 time_stamp (星下點通過該列的時間) 相差
        約 −12 s (軌道中線) 到 +60 s (掃描邊緣)。Sentinel-3 的時間欄位為 GPS 時間 (比 UTC 快 18 s)。
        產品沒有掃描編號時退回逐列的 time_stamp。"""
        g = 'a' if self.channel in REFL_CHANNELS else 'i'
        grid = g + 'n'
        tm = self._dataset('time_%s' % grid)
        try:
            ind = self._dataset('indices_%s' % grid)
            scan = np.ma.filled(ind.variables['scan_%s' % grid][:].astype(np.float64), np.nan)
            pix = np.ma.filled(ind.variables['pixel_%s' % grid][:].astype(np.float64), np.nan)
            ind.close()
            first = np.ma.filled(tm.variables['Nadir_First_scan_%s' % g][:].astype(np.float64), np.nan)
            ts0 = np.ma.filled(tm.variables['Nadir_Minimal_ts_%s' % g][:].astype(np.float64), np.nan)
            scansync = float(tm.variables['SCANSYNC'][0])
            pixsync = float(tm.variables['PIXSYNC_%s' % g][0])
            first_pix = float(tm.variables['NADIR_FIRST_PIXEL_%s' % g][0])
        except (KeyError, FileNotFoundError):
            t = obstime.gps2000(tm.variables['time_stamp_%s' % g][:])
            tm.close()
            return t
        tm.close()
        ref = np.nanmedian(ts0 - first * scansync)          # 掃描編號 0 的時間 (掃描週期固定)
        return obstime.gps2000(ref + scan * scansync + (first_pix + pix) * pixsync)


# ===== 讀取器 =====
class SlstrReader(SatReader):
    NAME = 'SLSTR-SAFE'
    SENSOR = 'SLSTR'
    DESCRIPTION = 'Sentinel-3 SLSTR L1B RBT (SAFE .SEN3 tar/zip/資料夾)'
    DESCRIPTION_EN = 'Sentinel-3 SLSTR L1B RBT (SAFE .SEN3 tar/zip/folder)'
    SOURCE = 'Copernicus'
    PATTERNS = ('S*_SL*tar', 'S*_SL*zip', 'S*_SL*.SEN3')
    MULTI_FILE = True

    @classmethod
    def find(cls, folder=None):
        return archive.prefer_archives(super().find(folder))

    def make_file(self, name):
        # S3A_SL_1_RBT____20181001T211249_20181001T211549_20181003T063018_0179_036_214_2700_MAR_O_NT_003.SEN3.tar
        return SlstrFile(name, channel=None, time=name[16:31])

    def listing(self, f):
        return (f.satellite, 'SLSTR', f.time)

    def select_band(self):
        self.channel = ui.ask_int(tr('輸入頻道編號 (%s)：', '%s : ') % CHANNEL_MENU, REFL_CHANNELS + BT_CHANNELS)
        for f in self.files:
            f.channel = self.channel

    def select_variants(self):
        if self.channel in BT_CHANNELS:
            return ask_colormaps(self.cfg, 'ir')
        return [None]

    def prepare(self):
        datas, lats, lons = [], [], []
        for f in self.files:
            datas.append(f.extract())
            la, lo = f.geocoord()
            lats.append(la)
            lons.append(lo)
        data = self.concat(datas)
        lats = self.concat(lats)
        lons = self.concat(lons)
        rowtime = np.concatenate([f.row_times() for f in self.files], axis=0)
        if len(self.files) > 1:
            print(tr('已合併 %d 個片段：', 'Merged %d granules:') % len(self.files), np.shape(lats))
        no_signal = None
        if self.channel == 8:
            data, no_signal = self.s8_cold(data)
        timeindex = self.slice(self.georange, lats, lons)
        if timeindex is None:
            return False
        self.data = self.crop(data)
        self.time = self.center_time(rowtime)
        if no_signal is not None:
            self.report_s8_cold(self.crop(no_signal))
        if self.channel in BT_CHANNELS:
            self.report_eyetemp(self.data)
        return True

    def s8_cold(self, data):
        """S8 冷端無訊號像元依 [slstr] s8_cold 處理 (見檔頭)；各檔接起來後一起擬合，檔與檔之間不會有接縫。
        回傳 (處理後的 S8 (°C), no_signal 遮罩)；沒有無訊號像元時遮罩為 None。"""
        no_signal = np.concatenate([f.no_signal for f in self.files], axis=0)
        if not no_signal.any():
            return data, None
        mode = str(self.cfg.slstr.s8_cold).strip().lower()
        det = np.concatenate([f.detectors() for f in self.files], axis=0)
        s9 = np.concatenate([f.bt(9) for f in self.files], axis=0) if mode == 's9' else None
        out = s8_cold_fill(swath.as_float(data), s9, no_signal, det, mode)
        return np.ma.masked_invalid(out), no_signal

    def report_s8_cold(self, no_signal):
        """裁切範圍內 S8 無訊號像元的比例 (分母為有值或無訊號的像元)。"""
        k = np.count_nonzero(no_signal)
        if k == 0:
            return
        mode = str(self.cfg.slstr.s8_cold).strip().lower()
        data = swath.as_float(self.data)
        pct = 100. * k / np.count_nonzero(np.isfinite(data) | no_signal)
        how = {'s9': tr('以 S9 推估 (誤差約 0.5 K)', 'estimated from S9 (error about 0.5 K)'),
               'floor': tr('畫成下限 (實際更冷)', 'drawn at the lower limit (the true value is colder)'),
               'nan': tr('為缺值', 'left missing')}[mode]
        print(tr('裁切範圍內 S8 冷端無訊號 %.1f%%，%s ([slstr] s8_cold = "%s")',
                 'S8 has no signal (too cold) in %.1f%% of the crop, %s ([slstr] s8_cold = "%s")') % (pct, how, mode))
        measured = np.where(no_signal, np.nan, data)
        if mode == 's9' and np.isfinite(data[no_signal]).any() and np.isfinite(measured).any():
            print(tr('  推估的最低亮溫 %.1f °C (S8 量到的最低 %.1f °C)', '  coldest estimate %.1f °C (coldest measured S8 %.1f °C)')
                  % (np.nanmin(data[no_signal]), np.nanmin(measured)))

    def slice(self, georange, lats, lons):
        return self.slice_swath(lats, lons)

    def plot(self, canvas, variant):
        cm = self.files[0].plot(canvas, self.lats, self.lons, self.data, variant)
        return dict(band='BAND-%02d' % self.channel, colorbar=cm, label='BAND-%02d' % self.channel)


READER = SlstrReader
