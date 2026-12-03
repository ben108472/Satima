"""
CAI-L1B — GOSAT (いぶき) TANSO-CAI / GOSAT-2 (いぶき 2 号) TANSO-CAI-2 Level 1B (NIES，HDF5)

所需檔案 (一景一檔；同一次通過的相鄰景自動接成一段)
  GOSAT-2  GOSAT2TCAI2<YYYYMMDDhhmm><路徑 3 位><景號 3 位>_1BCCL1BV<版本 4 位><修訂 2 位><輸入版本 4 位>.h5
           例：GOSAT2TCAI2201909011813062016_1BCCL1BV0320000009.h5 (約 470 MB；NIES GOSAT-2 Product Archive)
  GOSAT    GOSATTCAI<YYYYMMDDhhmm><路徑 3 位><景號 3 位>0_1BTRB0V<版本 4 位>0.h5 (NIES GDAS)
  放在資料目錄或其下一層的子資料夾。檔名時間為該景第一條 (不含重疊列) 的觀測時間。
  相鄰景前後各重疊 100 列 (CAI-2 的 frameLineMargin)，重疊列的時間與數值完全相同，接景時依觀測時間只留一份。

頻道 (選單編號 = 波段編號；中心波長為 NIES 光譜響應函數的加權平均)
  TANSO-CAI-2  前視 FWD (沿軌向前看)：1 (0.340 紫外)、2 (0.441 藍)、3 (0.672 紅)、4 (0.864 近紅外)、5 (1.626 短波紅外)
               後視 BWD (沿軌向後看)：6 (0.378 紫外)、7 (0.546 綠)、8 (0.672 紅)、9 (0.864 近紅外)、10 (1.626 短波紅外)
               前視與後視是兩組影像，各有自己的經緯度與觀測時間 (同一地點前視早約 65 秒)；
               間距星下 0.46 km、邊緣 0.58 km，全幅約 1020 km；5、10 為 1 km 波段 (產品中以最近鄰存成同一網格)，
               兩側各約 59 欄無效 (幅寬較窄)。
  TANSO-CAI    1 (0.380 紫外)、2 (0.674 紅)、3 (0.870 近紅外) 0.5 km；4 (1.60 短波紅外) 1.5 km
               (產品已以最近鄰對齊到 band 3 網格；GOSAT 沒有藍、綠光，不提供真實色)
  反射率 = π L d² / F0 (未除 cos 太陽天頂角，同 GLI、AVHRR 等讀取器)；d 為日地距離 (CAI-2 用檔內逐列的 solarDistance)。
  F0：CAI-2 以 NIES 光譜響應函數 (CAI-2_Response_function.xlsx) 加權 ASTM E-490 太陽光譜，與既有 GOSAT-2 腳本的值
      相差 < 0.3%；CAI 沿用既有 GOSAT 腳本的值 (沒有光譜響應可驗證)。

定標 (CAI-2)
  L1B 的輻亮度還要乘上 NIES 公布的感度衰退校正係數 (Railroad Valley 替代定標、衛星交叉定標、月球定標；
  每年 4 月、10 月更新：CAI-2_Sensitivity_degradation_factors.xlsx)：
    CalCoef(t) = 1 / (β + Σ αᵢ (tᵢ − tᵢ₋₁) + α_N (t − t_N−1))，t 為 2018-10-29 起算的天數，t_N−1 ≤ t < t_N
  表中的 scaling_factor 就是 β (約 0.88–1.11)。表內公式寫成 1 / (1 + β + …)，照字面係數約 0.5：
  Dorian 2019 的深對流雲 869 nm 反射率 (除 cos) 原值 0.90，照字面會變成 0.46，不合理；以 β 為整個常數項時
  B4 0.96、B9 0.96 (前後視一致)，紫外 B1 原值 2019 年 0.93、2024 年 0.79 (衰退) 校正後 0.91、0.95，所以採用後者。
  觀測日晚於係數表最後的日期時以最後一段的斜率外推 (會印出提醒)；新的係數表發布後更新 CAI2_DEGRADATION。
  GOSAT 的 CAI 沒有套用衰退校正。

飽和 (CAI-2 的可見光在雲上大量飽和)
  saturationFlag_FWD / _BWD：Bit7 = 該視角的第 1 個波段 (B1 / B6) … Bit3 = 第 5 個 (B5 / B10)，以 NIES 格式文件為準
  (檔內屬性寫 Bit0 = Band 1 是錯的：Bit0~2 全為 0)。Dorian 2019 的一景：B1 14%、B2 24%、B3 25%、B6 23%、B7 19%、B8 26%
  飽和，B4、B9 (0.864) 與 B5、B10 幾乎不飽和 → 畫颱風請用 B4 / B9。飽和像元的值隨偵測器不同 (B3 輻亮度 232~412，
  比未飽和的最大值 263 還高)，不是真值、也不能當下限 (會有條紋)。
  單波段：飽和處畫成最亮 (SAT_REFL)。GOSAT 的 CAI：saturationFlag 的 bit 0~3 = band 1~4，格式文件寫「0 = 飽和」，
  沒有樣本可驗證，依飽和與未飽和像元的反射率中位數自動判斷哪個值是飽和。

真實色 (CAI-2 前視 = 選單 0、後視 = 選單 11，輸出檔名 TrueColor-FWD / -BWD；三種樣式同其他極軌讀取器：General / CIRA / Worldview)
  前視：R = B3 (0.672)、B = B2 (0.441)、G = 合成綠光：前視沒有綠光，後視的 B7 (0.546) 與前視相差 ±20° 的視角、65 秒，
  雲頂高度造成的位移在前後視之間約為雲高的 0.8 倍 (15 km 高的雲頂差約 12 km)，混用時雲邊會有色邊，所以不用。
  合成綠光同 Satima GEO 給 ABI 的作法 (satima/geo/truecolor/composite.py 的 synthetic_green 與 hybrid green，以 AHI 擬合)：
    G = 0.91 × 0.976 B^0.668 R^0.347 + 0.09 × NIR (B4)，在 Rayleigh 校正後計算 (General 樣式則在只做 sunz 的反射率上計算)。
  以後視 B7 檢驗 (檔內 ForwardBackwardCollocation 的 1 起算索引對到同一地點；兩視角閃耀角 > 35°、前視 B3 與後視 B8
  相差 < 3%、未飽和；Dorian 2019、Milton 2024 四景約 2.4 萬點)：合成 / B7 中位數 雲 1.02、植被 0.97、霾 1.10、深海 1.21。
  以 B7 重新擬合 (k 0.947、B^0.284 R^0.716) 各類都在 ±2% 內，但 B7 在雲上本身就比 B2、B3 低約 5% (相對定標)，
  海面與雲的灰階會偏紫，與同一天 MODIS / VIIRS 的真實色比較反而是 AHI 係數最接近 (淺灘青藍、海面藍)，所以沿用 AHI 係數。
  淺灘 / 閃耀區的實測 B7 為紅光的 1.4~1.6 倍，任何只用藍、紅的合成綠光都做不到 (土耳其藍會偏藍)；
  試過在前後視一致處 (B3 ≈ B8) 改用 B3 × B7 / B8，但閃耀區前後視的亮度不同，可用的像元只有 5%，沒有採用。
  B2、B3 飽和處 (厚雲) 以同一像元的 B4 (0.864，雲上不飽和) 代替，兩者都飽和時綠光也用 B4 (中性的白 / 灰；
  合成綠光對中性目標只有 0.977 倍，會偏粉紅)，所以厚雲是 B4 的灰階紋理 (不是可見光的量測值)。
  後視：R = B8 (0.672)、G = B7 (0.546) × 1.077、B = 合成藍光。綠光是實測的，植被比前視綠 (與 MODIS 一致)。
    B7 在雲上比 B8 低 7% (Rayleigh 校正後 0.926~0.929，兩個個案、各亮度級一致；前視 B2 / B3 為 0.96~0.99)，
    不調整時雲偏粉紅，所以乘 1 / 0.928 (BWD_GREEN_WB，只用於真實色，不是定標修正)。
    合成藍光在 Rayleigh 校正後計算：B = 0.949 × B6^0.699 × B8^0.531 × B7^−0.230 (B6 為 0.378 紫外)。指數以前視 B2 擬合
    (同上的同位點，海洋、霾、植被、雲等權；兩個個案互相交叉驗證 ±7%)；k 由擬合的 0.914 改為讓雲的藍 / 紅與前視 B2 / B3
    相同 (否則雲偏黃)。對前視 B2 的比值：海洋 1.01、霾 1.05、植被 1.14 (植被略偏青)、雲 1.00。
    淺灘 (水把紅光吸光、B7 很亮) 的紅光項讓藍光少 1/3、顯示成綠色，所以在 B7/B8 1.3→1.7 且 B9/B8 1.2→0.9 (水體；
    植被 B9/B8 > 2) 之間漸變為不含紅光的 0.944 × B6^0.591 × B7^0.409 (淺灘 0.98~1.01；巴哈馬淺灘由綠色變為青綠)。
    General 樣式再以 CREFL 反算加回 0.441 µm 的 Rayleigh 與臭氧 (直接用 TOA 的 B6 合成會太藍：0.378 µm 的 Rayleigh 約為
    0.441 µm 的 1.9 倍)。
    任一可見光波段 (B6、B7、B8) 飽和的像元畫成白色，亮度取 B9 與未飽和的 B8、B7 × 1.077 中最大者：合成藍光要三個
    波段都有，只換掉飽和的那一個會在雲核外圍留下一圈黃綠色 (B8 飽和而 B7 未飽和處 B9 比 B7 × 1.077 暗約 4%)。
  亮度：校正後的線性反射率乘上 [cai] brightness (預設 0.9) 再套用樣式。0.46 km 的厚雲迎光面常超過 1 (Dorian 眼牆 ±0.4° 內
  約 4 成、Milton 約 2 成)，不調整時 General 樣式的眼牆截成一片白、Worldview 幾乎全白；×0.9 後 General 截斷的像元由 50% 降到 1%。
  CREFL 的氣體吸收借用 MODIS 相近波段 (同 fy3_common；0.378、0.864 只算臭氧)，Rayleigh 光學厚度隨地形高度
  (height_FWD / _BWD) 減少。前後視的雲頂視差不同 (見定位)，兩張真實色的颱風眼位置會差約雲高 × 0.8。

定位
  檔內逐像元的經緯度 (以 DEM 正射校正的地表位置；CAI-2 以 B4 / B9 為基準，絕對精度 120 m)。
  注意視差：前後視的衛星天頂角約 22° (沿軌方向)，雲頂被定位在地表上離衛星較遠的一側，位移約為雲高 × 0.4
  (15 km 高的雲頂約 6 km)：降軌時前視往南南西、後視往北北東偏，颱風眼的位置也會偏移這麼多。
時間  逐列的觀測時間 (CAI-2 observationTime_FWD / _BWD；CAI frameAttribute/time)。
"""
import datetime
import os
import re

import h5py
import numpy as np

import fy3_common as fc
from satima.core.i18n import tr
from satima.po import SatReader, ui, swath, obstime, truecolor as tc

_NAME2 = re.compile(r'^GOSAT2TCAI2(\d{12})(\d{3})(\d{3})_1BCCL1B', re.I)
_NAME1 = re.compile(r'^GOSATTCAI(\d{12})(\d{3})(\d{3})\d?_1BTRB0', re.I)
TRUE_COLOR = 0              # 選單：前視真實色
TRUE_COLOR_BWD = 11         # 選單：後視真實色
SAT_REFL = 1.2              # 飽和像元的反射率 (畫成最亮)
INVALID = -9000.            # 輻亮度 / 經緯度低於此值為無效 (-9999)
WINDOW_MARGIN = 0.1         # 讀檔視窗比地圖範圍多留的度數
SATURATION_WARNING = 30.    # 裁切範圍內飽和超過此百分比時提醒

# 波段：{編號: (中心波長 µm, 視角, 中文, English, 太陽輻照度 F0 W m-2 µm-1)}
CAI2_BANDS = {1: (0.340, 'FWD', '紫外', 'UV', 922.213), 2: (0.441, 'FWD', '藍', 'blue', 1837.52),
              3: (0.672, 'FWD', '紅', 'red', 1524.91), 4: (0.864, 'FWD', '近紅外', 'NIR', 966.535),
              5: (1.626, 'FWD', '短波紅外', 'SWIR', 237.898), 6: (0.378, 'BWD', '紫外', 'UV', 1061.31),
              7: (0.546, 'BWD', '綠', 'green', 1862.60), 8: (0.672, 'BWD', '紅', 'red', 1524.91),
              9: (0.864, 'BWD', '近紅外', 'NIR', 966.535), 10: (1.626, 'BWD', '短波紅外', 'SWIR', 237.898)}
CAI1_BANDS = {1: (0.380, None, '紫外', 'UV', 1093.76), 2: (0.674, None, '紅', 'red', 1497.66),
              3: (0.870, None, '近紅外', 'NIR', 952.575), 4: (1.60, None, '短波紅外', 'SWIR', 252.311)}
CLOUD_BANDS = {2: (4, 9), 1: (3,)}          # 雲上不飽和、畫颱風建議用的波段
RES = {2: {5: '920M', 10: '920M'}, 1: {4: '1500M'}}
RES_DEFAULT = {2: '460M', 1: '500M'}

# CAI-2 感度衰退校正係數 (NIES CAI-2_Sensitivity_degradation_factors.xlsx，2025-10-01 版)
CAI2_DEG_REF = datetime.datetime(2018, 10, 29)                  # t0
CAI2_DEG_DAYS = (0, 1068, 1250, 1433, 1615, 1981, 2164, 2346, 2529)     # t0~t8 (2021/10/01 … 2025/10/01)
CAI2_DEGRADATION = {        # band: (β = scaling_factor, (α1 … α8) 每天)
    1: (1.055734098, (-0.00011038, -0.00016127, -0.00017053, -0.00012524, -8.0984e-05, 4.1304e-05, 4.7211e-05, 6.8936e-05)),
    2: (1.1099663377, (-2.131e-05, -2.9148e-05, -2.9146e-05, -2.9582e-05, -6.2077e-06, -4.5067e-05, 6.3279e-05, 2.0686e-06)),
    3: (1.000617817, (-7.2478e-06,) * 8),
    4: (0.939440906, (-7.7879e-06,) * 8),
    5: (0.8777760845, (-7.6858e-06,) * 8),
    6: (0.9658308625, (-3.9091e-05, -7.1934e-05, -8.2914e-05, -5.7456e-05, -3.439e-05, -2.3839e-05, 0.00010888, 6.7662e-05)),
    7: (0.9985086769, (-1.8684e-05, -1.2673e-05, -2.6333e-05, -1.3407e-05, -2.1615e-06, -3.1824e-05, 5.2043e-05, 5.1653e-07)),
    8: (0.9788706303, (-9.049e-06,) * 8),
    9: (0.9451344535, (-3.2671e-06,) * 8),
    10: (0.9810146689, (-2.9227e-06,) * 8)}

# 合成綠光 (同 satima/geo/truecolor/composite.py 的 synthetic_green 與 hybrid green；那個模組載入要數秒，這裡只抄常數)
AHI_GREEN = (0.976, 0.668, 0.347)   # k × 藍^a × 紅^b (Rayleigh 校正後；以 Himawari-9 擬合的 0.51 µm)
GREEN_FLOOR = 0.003                 # 反射率下限
GREEN_MIN_BR = 0.3                  # 藍 ≥ 0.3 × 紅
HYBRID_GREEN = 0.09                 # 混入近紅外的比例
TC_BANDS = {'FWD': {'R': 3, 'B': 2, 'N': 4},             # 前視：紅、藍、近紅外 (綠光合成)
            'BWD': {'R': 8, 'G': 7, 'U': 6, 'N': 9}}     # 後視：紅、綠、紫外、近紅外 (藍光合成)
TC_GAS = {'R': 'R', 'G': 'G', 'B': 'B', 'U': 'B', 'N': 'B'}     # fy3_common.TC_GAS 的鍵：0.378、0.864 µm 只算臭氧 (係數很小)
# 後視的合成藍光 (Rayleigh 校正後)：B = k × B6^a × B8^c × B7^(1−a−c)，a、c 以前視 B2 (0.441) 擬合；k 讓雲的藍 / 紅與前視
# B2 / B3 相同 (擬合的 k 0.914 使雲的藍光少 9%)。見檔頭說明
BWD_BLUE = (0.949, 0.699, 0.531)
# 淺灘 (水把紅光吸光、B7 很亮)：上式的紅光項讓藍光少 1/3，顯示成綠色。改用不含紅光的 k2 × B6^a2 × B7^(1−a2)
# (以海洋、淺灘、雲擬合)，在 B7/B8 1.3→1.7 且 B9/B8 1.2→0.9 (水體；植被 B9/B8 > 2) 之間漸變過去
BWD_BLUE_WATER = (0.944, 0.591)
BWD_WATER_BLEND = ((1.3, 1.7), (1.2, 0.9))
# 後視綠光的白平衡：Rayleigh 校正後雲上的 B7 / B8 = 0.928 (Dorian 2019、Milton 2024，反射率 0.3~0.9 各級都在 0.926~0.929)，
# 前視 B2 / B3 為 0.96~0.99。不平衡時雲偏粉紅 (綠最低)，所以 B7 乘 1 / 0.928 讓雲為白色 (不是定標修正，只用於真實色)
BWD_GREEN_WB = 1.077
BLUE_WL = 0.441                     # 合成藍光的波長 (General 樣式反算 Rayleigh 用；前視 B2 的中心波長)


def cai2_calcoef(band, when):
    """CAI-2 的感度衰退校正係數 (乘在 L1B 輻亮度上) 與是否超出係數表的日期 (以最後一段斜率外推)。"""
    beta, slopes = CAI2_DEGRADATION[band]
    t = (when - CAI2_DEG_REF).total_seconds() / 86400.
    den, prev = beta, 0.
    for i, ti in enumerate(CAI2_DEG_DAYS[1:]):
        if t < ti or i == len(slopes) - 1:
            den += slopes[i] * (t - prev)
            break
        den += slopes[i] * (ti - prev)
        prev = ti
    return 1. / den, t > CAI2_DEG_DAYS[-1]


def earth_sun_distance(t):
    """日地距離 (AU)，近似式 (同 GLI-L1B)。"""
    doy = t.timetuple().tm_yday
    return 1. - 0.01672 * np.cos(np.deg2rad(0.9856 * (doy - 4)))


def synthetic_green(blue, red, nir):
    """合成綠光 (AHI 擬合) 再混入 HYBRID_GREEN 的近紅外。"""
    k, a, b = AHI_GREEN
    red_ = np.maximum(red, GREEN_FLOOR)
    blue_ = np.maximum(np.maximum(blue, GREEN_FLOOR), GREEN_MIN_BR * red_)
    with np.errstate(invalid='ignore'):
        g = k * blue_ ** a * red_ ** b
    return (1. - HYBRID_GREEN) * g + HYBRID_GREEN * nir


def synthetic_blue(uv, green, red, nir=None):
    """後視的 0.441 µm 合成藍光 (Rayleigh 校正後的 B6、B7、B8；給 B9 時淺灘改用不含紅光的公式)。"""
    k, a, c = BWD_BLUE
    u, g, r = (np.maximum(x, GREEN_FLOOR) for x in (uv, green, red))
    with np.errstate(invalid='ignore', divide='ignore'):
        blue = k * u ** a * r ** c * g ** (1. - a - c)
        if nir is None:
            return blue
        k2, a2 = BWD_BLUE_WATER
        (g0, g1), (n0, n1) = BWD_WATER_BLEND
        t = np.clip((g / r - g0) / (g1 - g0), 0., 1.) * np.clip((nir / r - n0) / (n1 - n0), 0., 1.)
        t = np.nan_to_num(t)
        return blue ** (1. - t) * (k2 * u ** a2 * g ** (1. - a2)) ** t


def crefl_toa(corr, color, wl_um, sza, vza, phi, height=None):
    """fy3_common.crefl 的反函數：Rayleigh / 氣體校正後的反射率 -> 太陽天頂角校正後的 TOA 反射率。"""
    ah2o, bh2o, ao3 = fc.TC_GAS[color]
    taur = tc.rayleigh_tau(wl_um)
    if height is not None:
        taur = taur * np.exp(-np.clip(height, 0., None) / tc.SCALE_HEIGHT)
    with np.errstate(invalid='ignore', divide='ignore'):
        mus = np.cos(np.deg2rad(sza))
        mus = np.where(mus > 0, mus, np.nan)
        muv = np.cos(np.deg2rad(vza))
        air_mass = np.minimum(1. / mus + 1. / muv, tc.MAXAIRMASS)
        t_o3 = tc.o3_transmittance(air_mass, fc.TC_UO3, ao3)
        t_h2o = tc.h2o_transmittance_modis(air_mass, fc.TC_UH2O, ah2o, bh2o)
        return tc.crefl_inverse(corr, mus, muv, phi, taur, t_o3, t_h2o)


def _text(v):
    return v.decode('utf-8', 'replace') if isinstance(v, bytes) else str(v)


def line_times(raw):
    """觀測時間字串 ('2019-09-01T18:13:23.420492Z' 或 '2013-11-07 04:02:01.123') -> datetime64[us] (無效為 NaT)。"""
    out = np.full(len(raw), np.datetime64('NaT'), dtype='datetime64[us]')
    for i, v in enumerate(raw):
        s = _text(v).strip().rstrip('Z').replace(' ', 'T')[:26]
        try:
            out[i] = np.datetime64(s, 'us')
        except ValueError:
            pass
    return out


def _first_last(ds):
    """一維資料集的頭尾兩筆 (h5py 舊版的串列取值不接受負索引)。"""
    return [ds[0], ds[ds.shape[0] - 1]]


class CaiFile:
    """一景 (一個 L1B 檔)。"""

    def __init__(self, name):
        base = os.path.basename(name)
        m2, m1 = _NAME2.match(base), _NAME1.match(base)
        if not (m2 or m1):
            raise ValueError(tr('不認得的 GOSAT CAI 檔名：%s', 'Unexpected GOSAT CAI file name: %s') % name)
        m = m2 or m1
        self.fullname = name
        self.gen = 2 if m2 else 1
        self.satellite = 'GOSAT-2' if m2 else 'GOSAT'
        self.sensor = 'TANSO-CAI-2' if m2 else 'TANSO-CAI'
        self.path, self.frame = int(m.group(2)), int(m.group(3))
        self.version = ''
        with h5py.File(name, 'r') as h:
            if self.gen == 2:
                self.views = [v for v in ('FWD', 'BWD') if 'ImageData_%s' % v in h]
                md = h['Metadata']
                self.version = _text(md['productVersion'][0]) if 'productVersion' in md else ''
                times = []
                for v in self.views:
                    s, e = (_text(md[k][0]).strip() for k in ('startDate_' + v, 'endDate_' + v))
                    if s not in ('', '-') and e not in ('', '-'):
                        times.append((s, e))
                if times:
                    s, e = times[0]
                    t = line_times([s, e])
                else:
                    t = line_times(_first_last(h['LineAttribute/observationTime_' + self.views[0]]))
            else:
                self.views = [None]
                t = line_times(_first_last(h['frameAttribute/time']))
                if 'metadata' in h and 'productVersion' in h['metadata']:
                    self.version = _text(h['metadata/productVersion'][()])
        if np.isnat(t[0]):
            t[0] = np.datetime64(datetime.datetime.strptime(m.group(1), '%Y%m%d%H%M'), 'us')
        self.time = obstime.to_datetime(t[0])
        self.end = obstime.to_datetime(t[1]) if not np.isnat(t[1]) else self.time

    def __lt__(self, other):
        return self.time < other.time


class CaiTrueColor(fc.TrueColor):
    """CAI-2 前視的真實色：R = B3、B = B2、G = 合成綠光 (B2、B3、B4)；B2 / B3 飽和處以 B4 代替。
    refl：{'R', 'B', 'N'} 反射率 (π L d² / F0，未除 cos)；sat：{'R', 'B'} 飽和遮罩。"""

    def __init__(self, refl, sat, wls, angles, height=None, gain=1.):
        """gain：亮度係數 ([cai] brightness)，乘在校正後的線性反射率上 (CREFL 之後，不影響 Rayleigh 校正)。"""
        sza, saz, vza, vaz = angles
        self.sza = sza
        corr = tc.sunz_corr(sza, 88., 95.)
        self.raw = {c: refl[c] * corr for c in 'RBN'}
        self.sat = sat
        self.wls = wls
        self.gain = gain
        self.args = (wls, sza, vza, saz - vaz, height)
        self.sunz = self._compose(self.raw)
        self._crefl = None
        # B2 在掃描帶兩側各有十幾欄無效 (B3、B4 有值)：缺任一通道就透明 (否則只剩紅色)
        self.missing = ~(np.isfinite(refl['R']) & np.isfinite(refl['B']) & np.isfinite(refl['N']))

    def rgb(self, style):
        out = super().rgb(style)
        out[self.missing] = np.nan
        return out

    def _compose(self, src):
        out = {}
        nir_ok = np.isfinite(src['N'])
        for c in 'RB':
            out[c] = np.where(self.sat[c] & nir_ok, src['N'], src[c])
        both = self.sat['R'] & self.sat['B'] & nir_ok
        out['G'] = np.where(both, src['N'], synthetic_green(out['B'], out['R'], src['N']))
        return {c: v * self.gain for c, v in out.items()}

    def corrected(self):
        if self._crefl is None:
            wls, sza, vza, phi, height = self.args
            c = {k: fc.crefl(self.raw[k], TC_GAS[k], wls[k], sza, vza, phi, height) for k in 'RBN'}
            self._crefl = self._compose(c)
        return self._crefl


class CaiBwdTrueColor(CaiTrueColor):
    """CAI-2 後視的真實色：R = B8、G = B7 × BWD_GREEN_WB、B = 合成藍光 (B6、B7、B8)；飽和處為白色。
    refl：{'R', 'G', 'U', 'N'} 反射率 (π L d² / F0，未除 cos)；sat：{'R', 'G', 'U'} 飽和遮罩。
    藍光在 Rayleigh 校正後的空間合成；General 樣式再以 CREFL 反算加回 0.441 µm 的 Rayleigh 與臭氧
    (B6 在 0.378 µm 的 Rayleigh 比藍光強很多，直接用 TOA 值合成會太藍)。
    任一可見光波段飽和的像素三色一樣 (白)，亮度取 B9 與未飽和的 B8、B7 × WB 中最大者：
    合成藍光要三個波段都有，只換掉飽和的那個 (像前視那樣) 會在雲核外圍留下一圈黃綠色
    (B8 飽和而 B7 未飽和時，B9 比 B7 × WB 暗約 4%)。"""

    def __init__(self, refl, sat, wls, angles, height=None, gain=1.):
        sza, saz, vza, vaz = angles
        self.sza = sza
        corr = tc.sunz_corr(sza, 88., 95.)
        self.raw = {c: refl[c] * corr for c in 'RGUN'}
        self.sat = sat
        self.wls = wls
        self.gain = gain
        self.args = (wls, sza, vza, saz - vaz, height)
        self.missing = ~np.all([np.isfinite(refl[c]) for c in 'RGUN'], axis=0)
        self.anysat = (sat['R'] | sat['G'] | sat['U']) & np.isfinite(refl['N'])
        c = {k: fc.crefl(self.raw[k], TC_GAS[k], wls[k], sza, vza, saz - vaz, height) for k in 'RGUN'}
        blue = synthetic_blue(c['U'], c['G'], c['R'], c['N'])          # 藍光以原始 B7 擬合
        self._crefl = self._white({'R': c['R'], 'G': c['G'] * BWD_GREEN_WB, 'B': blue}, c['N'])
        with np.errstate(invalid='ignore'):
            toa_blue = crefl_toa(blue, 'B', BLUE_WL, sza, vza, saz - vaz, height)
        self.sunz = self._white({'R': self.raw['R'], 'G': self.raw['G'] * BWD_GREEN_WB, 'B': toa_blue}, self.raw['N'])

    def _white(self, rgb, nir):
        """飽和像素改為白色：亮度 = max(B9, 未飽和的 B8, 未飽和的 B7 × WB)；再乘上亮度係數。"""
        v = nir
        for ch in 'RG':
            v = np.fmax(v, np.where(self.sat[ch], np.nan, rgb[ch]))
        return {ch: np.where(self.anysat, v, rgb[ch]) * self.gain for ch in 'RGB'}

    def corrected(self):
        return self._crefl


class CaiReader(SatReader):
    NAME = 'CAI-L1B'
    SENSOR = 'TANSO-CAI'
    SOURCE = 'NIES'
    DESCRIPTION = 'GOSAT TANSO-CAI / GOSAT-2 TANSO-CAI-2 Level 1B (NIES，HDF5)'
    DESCRIPTION_EN = 'GOSAT TANSO-CAI / GOSAT-2 TANSO-CAI-2 Level 1B (NIES, HDF5)'
    PATTERNS = ('GOSAT2TCAI2*_1BCCL1B*.h5', '*/GOSAT2TCAI2*_1BCCL1B*.h5',
                'GOSATTCAI*_1BTRB0*.h5', '*/GOSATTCAI*_1BTRB0*.h5')
    MULTI_FILE = True

    def make_file(self, name):
        return CaiFile(name)

    def listing(self, f):
        return (f.satellite, f.sensor, f.time)

    def segments(self, files):
        out = super().segments(files)
        for s in out:
            s.extra['sensor'] = s.files[0].sensor
        return out

    # ---- 選單 --------------------------------------------------------------
    def _bands(self):
        return CAI2_BANDS if self.files[0].gen == 2 else CAI1_BANDS

    def _band_text(self, b):
        wl, view, zh, en, _ = self._bands()[b]
        side = (' ' + tr('前視' if view == 'FWD' else '後視', view)) if view else ''
        return 'B%02d(%s %s%s)' % (b, ('%.3f' % wl).rstrip('0').rstrip('.'), tr(zh, en), side)

    def select_band(self):
        s0 = self.files[0]
        bands = self._bands()
        views = set().union(*(f.views for f in self.files))
        avail = [b for b, v in bands.items() if v[1] in views]
        if not avail:
            raise ValueError(tr('檔案中沒有可用的波段', 'no usable band in the files'))
        groups = []
        if s0.gen == 2:
            for view, title in (('FWD', tr('前視 (向前 20°)', 'Forward (+20°)')), ('BWD', tr('後視 (向後 20°)', 'Backward (-20°)'))):
                ks = [b for b in avail if bands[b][1] == view]
                if ks:
                    groups.append((title, ['%2d.%s' % (b, self._band_text(b)) for b in ks]))
        else:
            groups.append(('Reflectance', ['%2d.%s' % (b, self._band_text(b)) for b in avail]))
        choices = list(avail)
        if s0.gen == 2:
            tcs = []
            if 'FWD' in views:
                tcs.append('%2d.TRUE COLOR %s (B3/G*/B2)' % (TRUE_COLOR, tr('前視', 'forward')))
                choices.insert(0, TRUE_COLOR)
            if 'BWD' in views:
                tcs.append('%2d.TRUE COLOR %s (B8/B7/B*)' % (TRUE_COLOR_BWD, tr('後視', 'backward')))
                choices.append(TRUE_COLOR_BWD)
            if tcs:
                groups.append(('RGB', tcs))
        print('%s %s' % (s0.satellite, s0.sensor))
        ui.print_columns(groups)
        k = ui.ask_int(tr('輸入頻道編號：', 'Channel: '), choices)
        self.is_tc = k in (TRUE_COLOR, TRUE_COLOR_BWD)
        self.band = None if self.is_tc else k
        self.view = {TRUE_COLOR: 'FWD', TRUE_COLOR_BWD: 'BWD'}.get(k) or bands[k][1]

    def select_variants(self):
        if self.is_tc:
            return ui.ask_menu('Style:', fc.TC_STYLE_DESC, tr('選擇樣式 (可複選，0 = 全部)：', 'Select style: '))
        return [None]

    # ---- 讀檔 --------------------------------------------------------------
    def _names(self, gen):
        """資料集名稱：(緯度, 經度, 逐列時間, 角度 dict, 高度)。"""
        if gen == 2:
            v = self.view
            g = 'ImageGeometry/'
            return (g + 'latitude_' + v, g + 'longitude_' + v, 'LineAttribute/observationTime_' + v,
                    {'sza': g + 'solarZenith_' + v, 'saz': g + 'solarAzimuth_' + v,
                     'vza': g + 'satelliteZenith_' + v, 'vaz': g + 'satelliteAzimuth_' + v}, g + 'height_' + v)
        g = 'Data/geolocation/'
        return (g + 'latitude', g + 'longitude', 'frameAttribute/time',
                {'sza': g + 'solarZenith', 'saz': g + 'solarAzimuth', 'vza': g + 'satelliteZenith',
                 'vaz': g + 'satelliteAzimuth'}, g + 'height')

    def _window(self, h, f):
        """這一景在地圖範圍內的 (r0, r1, c0, c1, 經緯度 (r0:r1 全寬), 逐列時間)；不在範圍內 None。"""
        lat_n, lon_n, time_n = self._names(f.gen)[:3]
        lat = h[lat_n][:].astype(np.float32)
        lon = h[lon_n][:].astype(np.float32)
        bad = ~(lat > INVALID) | ~(lon > INVALID)
        lat[bad] = np.nan
        lon[bad] = np.nan
        latmin, latmax, lonmin, lonmax = self.georange
        m = WINDOW_MARGIN
        lonw = swath.wrap_lon(lon, self.center[1])
        with np.errstate(invalid='ignore'):
            inside = (lat > latmin - m) & (lat < latmax + m) & (lonw > lonmin - m) & (lonw < lonmax + m)
        rows = np.flatnonzero(inside.any(axis=1))
        if rows.size == 0:
            return None
        cols = np.flatnonzero(inside.any(axis=0))
        r0, r1 = int(rows[0]), int(rows[-1]) + 1
        return r0, r1, int(cols[0]), int(cols[-1]) + 1, lat[r0:r1], lon[r0:r1], line_times(h[time_n][r0:r1])

    def _band(self, h, f, band, r0, r1, c0, c1):
        """波段的反射率 (π L d² / F0，未除 cos；無效為 NaN) 與飽和遮罩。"""
        wl, view, _, _, f0 = self._bands()[band]
        if f.gen == 2:
            rad = h['ImageData_%s/band%02d' % (view, band)][r0:r1, c0:c1].astype(np.float64)
            flag = h['ImageData_%s/saturationFlag_%s' % (view, view)][r0:r1, c0:c1]
            sat = ((flag >> (7 - (band - 1) % 5)) & 1).astype(bool)
            d = h['ImageGeometry/solarDistance_' + view][r0:r1].astype(np.float64)
            d = np.where(d > 0.5, d, earth_sun_distance(f.time))[:, None]
            cal, _ = cai2_calcoef(band, f.time)
        else:
            rad = h['Data/radiance/band%dRadiance' % band][r0:r1, c0:c1].astype(np.float64)
            sat = np.zeros(rad.shape, dtype=bool)
            if 'Data/radiance/saturationFlag' in h:
                flag = h['Data/radiance/saturationFlag'][r0:r1, c0:c1].astype(np.int16)
                sat = self._cai1_saturation(flag, band, rad)
            d, cal = earth_sun_distance(f.time), 1.
        valid = np.isfinite(rad) & (rad > INVALID)
        refl = np.where(valid, np.pi * np.maximum(rad, 0.) * cal * d ** 2 / f0, np.nan)
        return refl, sat & valid

    @staticmethod
    def _cai1_saturation(flag, band, rad):
        """GOSAT CAI 的飽和旗標 (bit band−1)：格式文件寫 0 = 飽和，未以實際檔案驗證，所以取反射率中位數較高的值為飽和。"""
        ok = flag >= 0
        bit = (flag >> (band - 1)) & 1
        v0, v1 = rad[ok & (bit == 0)], rad[ok & (bit == 1)]
        if not v0.size or not v1.size:
            return np.zeros(flag.shape, dtype=bool)
        satval = 1 if np.median(v1) > np.median(v0) else 0
        return ok & (bit == satval)

    def prepare(self):
        need = self.view
        picks = []
        for f in self.files:
            if need not in f.views:
                continue
            with h5py.File(f.fullname, 'r') as h:
                w = self._window(h, f)
            if w is not None:
                picks.append((f, w))
        if not picks:
            return False
        c0 = min(w[2] for _, w in picks)
        c1 = max(w[3] for _, w in picks)
        parts, last = [], None
        for f, (r0, r1, _, _, lat, lon, t) in picks:
            keep = np.ones(t.size, bool) if last is None else ~(t <= last)     # 相鄰景重疊的列只留前一景的
            if not keep.any():
                continue
            tv = t[keep & ~np.isnat(t)]
            if tv.size:
                last = tv.max()
            parts.append((f, r0, r1, keep, lat[keep][:, c0:c1], lon[keep][:, c0:c1], t[keep]))
        lats = np.concatenate([p[4] for p in parts])
        lons = np.concatenate([p[5] for p in parts])
        times = np.concatenate([p[6] for p in parts])
        if self.slice_swath(lats, lons) is None:
            return False
        self.time = self.center_time(times)
        f0 = parts[0][0]
        self.res = RES[f0.gen].get(self.band, RES_DEFAULT[f0.gen])
        if f0.gen == 2:
            used = (self.band,) if self.band else tuple(TC_BANDS[self.view].values())
            cals = [cai2_calcoef(b, f0.time) for b in used]
            print(tr('感度衰退校正 (NIES 係數表 %s 版)：%s；發射後 %d 天',
                     'Degradation correction (NIES factors as of %s): %s; %d days after launch')
                  % ('2025-10-01', ', '.join('B%02d x %.4f' % (b, c[0]) for b, c in zip(used, cals)),
                     (f0.time - CAI2_DEG_REF).days))
            if any(c[1] for c in cals):
                print(tr('注意：觀測日晚於係數表的最後日期，以最後一段斜率外推；請到 NIES 下載新的係數表並更新 CAI2_DEGRADATION',
                         'NOTE: the observation is later than the last date of the factor table; the last slope is '
                         'extrapolated. Download the new table from NIES and update CAI2_DEGRADATION'))
        if self.is_tc:
            self._prepare_tc(parts, c0, c1)
        else:
            self._prepare_band(parts, c0, c1)
        return True

    def _read_parts(self, parts, c0, c1, fn):
        """對每一景呼叫 fn(h, f, r0, r1) -> 陣列或陣列 tuple，依 keep 去掉重疊列後串接、裁切。"""
        got = []
        for f, r0, r1, keep, *_ in parts:
            with h5py.File(f.fullname, 'r') as h:
                v = fn(h, f, r0, r1)
            got.append(tuple(a[keep] for a in v) if isinstance(v, tuple) else v[keep])
        if isinstance(got[0], tuple):
            return tuple(self.crop(np.concatenate([g[k] for g in got])) for k in range(len(got[0])))
        return self.crop(np.concatenate(got))

    def _prepare_band(self, parts, c0, c1):
        band = self.band
        refl, sat = self._read_parts(parts, c0, c1, lambda h, f, r0, r1: self._band(h, f, band, r0, r1, c0, c1))
        n = max(1, np.count_nonzero(np.isfinite(refl)))
        if sat.any():
            pct = 100. * np.count_nonzero(sat) / n
            print(tr('裁切範圍內飽和 %s%% (畫成最亮)', 'Saturated within the crop: %s%% (drawn as brightest)')
                  % ('%.1f' % pct if pct >= 0.1 else '%.3f' % pct))
            good = [b for b in CLOUD_BANDS[parts[0][0].gen] if b != band]
            if pct > SATURATION_WARNING and good:
                print(tr('注意：%s 在雲上大多飽和；畫雲請改用 %s (0.86 µm，雲上幾乎不飽和)',
                         'WARNING: %s is mostly saturated over cloud; use %s (0.86 µm, hardly saturates over cloud)')
                      % ('B%02d' % band, ' / '.join('B%02d' % b for b in good)))
            refl[sat] = SAT_REFL
        self.data = refl

    def _prepare_tc(self, parts, c0, c1):
        names = self._names(2)[3]
        bands = TC_BANDS[self.view]
        refl, sat = {}, {}
        for c, b in bands.items():
            refl[c], sat[c] = self._read_parts(parts, c0, c1, lambda h, f, r0, r1, b=b: self._band(h, f, b, r0, r1, c0, c1))
        ang = {}
        for k, name in names.items():
            a = self._read_parts(parts, c0, c1, lambda h, f, r0, r1, name=name: h[name][r0:r1, c0:c1].astype(np.float64))
            a[~(a > INVALID)] = np.nan
            ang[k] = a
        height = self._read_parts(parts, c0, c1, lambda h, f, r0, r1: h[self._names(2)[4]][r0:r1, c0:c1].astype(np.float64))
        height[~(height > INVALID)] = 0.
        n = max(1, np.count_nonzero(np.isfinite(refl['R'])))
        fill = (tr('以 B%02d 代替', 'replaced by B%02d') if self.view == 'FWD' else
                tr('改為白色，亮度取 B%02d 與未飽和波段的最大值', 'shown white, brightness = max of B%02d and unsaturated bands'))
        print(tr('真實色：飽和 %s (%s)', 'True color: saturated %s (%s)')
              % ('、'.join('B%02d %.1f%%' % (b, 100. * np.count_nonzero(sat[c]) / n) for c, b in bands.items() if c != 'N'),
                 fill % bands['N']))
        wls = {c: CAI2_BANDS[b][0] for c, b in bands.items()}
        gain = float(self.cfg.cai.brightness)
        if gain != 1.:
            print(tr('真實色亮度 x%.2f ([cai] brightness)', 'True color brightness x%.2f ([cai] brightness)') % gain)
        cls = CaiTrueColor if self.view == 'FWD' else CaiBwdTrueColor
        self._tc = cls(refl, sat, wls, (ang['sza'], ang['saz'], ang['vza'], ang['vaz']), height, gain)

    def plot(self, canvas, variant):
        if self.is_tc:
            canvas.rgb(self.lons, self.lats, self._tc.rgb(variant))
            name = 'TrueColor-' + self.view
            return dict(band=name, colorbar=fc.TC_STYLES[variant], label=name)
        name = 'BAND-%02d' % self.band
        view = self._bands()[self.band][1]
        canvas.mesh(self.lons, self.lats, np.ma.masked_greater(np.ma.masked_invalid(self.data), 1.5),
                    cmap='gray', vmin=0., vmax=1.)
        return dict(band=name, colorbar='', label='%s %s' % (name, view) if view else name)


READER = CaiReader
