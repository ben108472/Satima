"""
LANDSAT-L1 — Landsat 1–9 MSS / TM / ETM+ / OLI-TIRS Level-1 (USGS Collection 1 / 2，GeoTIFF)

所需檔案
  一景一組：<產品 ID>_MTL.txt 與各波段 <產品 ID>_B<n>.TIF，例如
    LT05_L1GS_112049_19981013_20200908_02_T2_MTL.txt、..._B1.TIF ~ _B7.TIF   (Collection 2：USGS EarthExplorer)
    LT05_L1GS_112049_19981013_20161221_01_T2_MTL.txt、...                     (Collection 1：Google Cloud 公開資料集)
  放在資料目錄或其下一層的子資料夾 (每景一個資料夾亦可)；EarthExplorer 下載的 .tar (Collection 2) 不用解開也能讀，
  舊的 Collection 1 .tar.gz / .tgz 也能直接讀，但每讀一個波段都要從頭解壓 (一景約 10 秒)，常用的話建議先解開。
  產品 ID = L<感測器><衛星>_<處理等級>_<path><row>_<觀測日>_<產製日>_<collection>_<tier>；
  感測器 C = OLI/TIRS、O = 只有 OLI、T = TM (Landsat 8/9 則為只有 TIRS)、E = ETM+、M = MSS。
  同一景同時有 Collection 1 與 2 時只用產製日較新的一份。
  C1 與 C2 的檔案結構相同 (每個波段一個 GeoTIFF + MTL.txt)，定標係數也相同 (以 1998/10/13 LT05 112/049 驗證)；
  差別在 MTL 的節名 (C2 多了 LEVEL1_ 字首；這裡只讀鍵名)、品質旗標檔 (C1 BQA、C2 QA_PIXEL / QA_RADSAT)，
  C2 另有逐像元角度檔，且以 Sentinel-2 全球參考影像重新定位。

頻道 (選單編號 = 波段編號)
  TM (Landsat 4/5)    1 藍 0.49、2 綠 0.56、3 紅 0.66、4 近紅外 0.83、5 短波紅外 1.65、7 短波紅外 2.22 µm (30 m)、
                      6 熱紅外 11.45 µm (120 m，產品重新取樣為 30 m)
  ETM+ (Landsat 7)    同 TM，另有 8 全色 0.71 µm (15 m)；熱紅外 6 = 低增益 (VCID_1，約 −130 ~ 74 °C，畫雲頂用這個)、
                      62 = 高增益 (VCID_2，約 −33 ~ 49 °C，冷雲頂都碰到下限) (60 m，產品為 30 m)；
                      可見光 / 近紅外的增益依地區排程 (MTL 的 GAIN_BAND_n)，高增益在雲上幾乎全部飽和
  OLI/TIRS (8/9)      1 海岸 0.44、2 藍 0.48、3 綠 0.56、4 紅 0.65、5 近紅外 0.86、6 短波紅外 1.61、7 短波紅外 2.20、
                      9 卷雲 1.37 µm (30 m)、8 全色 0.59 µm (15 m)、10 熱紅外 10.9、11 熱紅外 12.0 µm (100 m，產品為 30 m)
  MSS (Landsat 1–5)   綠、紅、兩個近紅外 (60 m；Landsat 1–3 為 4–7、Landsat 4/5 為 1–4)
  反射率：MTL 的 REFLECTANCE_MULT / ADD 換算的 TOA 反射率 (已含日地距離、未除 cos(太陽天頂角)，同 SGLI、MODIS)
  亮溫：輻亮度 L = RADIANCE_MULT × Q + RADIANCE_ADD，BT = K2 / ln(K1 / L + 1)
  Q = 0 為填充 (影像範圍外)；Q = QUANTIZE_CAL_MAX (TM 255、OLI 65535) 為飽和，畫法見 Satima-PO.toml 的 [landsat] saturation；
  MSS 各偵測器的飽和值不同 (Q 可能是 211、241…)，以整景直方圖最低的飽和尖峰為門檻 (見 mss_saturation_q)
  注意：TM 是為地表設計的，可見光與近紅外在雲上幾乎全部飽和 (反射率 B1 0.31、B2 0.65、B3 0.55、B4 0.67、B5 0.45、
        B7 0.63；1998/10/13 Zeb 的 112/049 景 B1–B4 有 93–100% 飽和)，畫颱風請用 B5、B7 或 B6；
        TM B6 的 Q = 1 約為 −70 °C，更冷的雲頂都是這個值 (會印出比例)。OLI 的反射率可到 1.21，很少飽和。

定位
  L1 產品已投影到 UTM (南半球為負的 northing；南極為極地立體投影)：由 TIFF 的 tie point、像元大小與 EPSG 碼，
  以 pyproj 換成經緯度 (C1、C2 的 GeoTIFF 都標示為像元中心 PixelIsPoint，兩者算出的網格相同；PixelIsArea 的檔也能讀)。全雲的景 (L1GS / L1GT) 沒有地面控制點，
  只有系統定位 (誤差可達數百公尺)。
  同一次通過的相鄰景 (同 path、相鄰 row，相隔約 24 秒) 自動接成一段：在第一景的 UTM 網格上取格點
  (地圖越大取越稀：格點間距約為「地圖長邊 / [image] max_size」，最細為原始解析度)，各景以最近鄰取值，
  相鄰景重疊處用時間較早的一景；不同 UTM 區的景以 pyproj 換算位置。

時間
  各景的 SCENE_CENTER_TIME，依緯度差推算 (下降軌：緯度每減少 1 度約晚 16.5 秒)

真實色 (選 0；TM、ETM+、OLI)
  TM / ETM+ R = 3、G = 2、B = 1；OLI R = 4、G = 3、B = 2
  RGB   TOA 反射率線性 0–1 (同 SGLI、MODIS、OLCI 的 RGB)
  CORR  太陽天頂角校正 + Rayleigh / 臭氧校正 (CREFL 公式) + CIRA 增強
  WV    校正同 CORR，增強改為 NASA Worldview
  CLOUD 校正同 CORR，反射率 0 ~ [landsat] cloud_white (預設 1.3) 線性對應到黑 ~ 白：看颱風內核 / 眼牆的雲頂紋理用。
        CIRA 是對數增強，把 0.8–1.2 的厚雲壓在 0.78–0.87 (一片亮灰)；Worldview 在 0.8 已是 0.93、1.1 以上全白；
        30 m 的厚雲迎光面除以 cos 後常超過 1 (Noul 眼牆 P99.9 為 1.30)，1 km 的影像則會平均掉。
        TM / ETM+ 的可見光在雲上大多飽和 (沒有量到)，飽和處預設在任何模式都是白色；USGS 只標記飽和 (C1 BQA、C2 QA_RADSAT)，
        沒有官方修正。用 TM 還有的 SWIR1 / SWIR2 / 熱紅外推亮度不可行 (Noul OLI 模擬 TM 飽和：二次迴歸的驗證 R² < 0)。
  CLOUD-SWIR  給 TM / ETM+ 可見光飽和的颱風用：厚雲不用可見光，改以 SWIR 的灰階 (0 ~ cloud_white 線性) 畫雲頂紋理，
        海面、薄雲、雲影仍用 RGB 模式 (海面調色見下)，所以雲是灰白、海是藍的；雲的亮度不是可見光的量測值。
        厚雲權重 = SWIR1 / cos 在 0.06–0.20 漸升 × 校正後可見光最大值在 0.4·hi ~ hi 漸升 (hi = min(可見光飽和值的校正值, 0.7)，
        ETM+ 高增益只有約 0.40；三個通道都飽和、SWIR1 飽和處視為很亮)：風眼底部的薄雲 SWIR1 低，留給 RGB，海面才不會混到灰。
        雲的亮度依熱紅外亮溫分相態：−10 °C 以下用 SWIR1 (B5 / OLI B6；冰雲約 0.28，在 −16 °C 以下幾乎不隨溫度變)、
        2 °C 以上用 SWIR2 (B7；水雲的 SWIR1 0.41–0.55 遠比冰亮，用 SWIR1 時暖的雲一片全白，TM B5 還會在 0.45 飽和)，
        中間平滑混合；各自除以厚雲的中位數 (冰：亮溫 < −20 °C 且未飽和；水：> 2 °C；不足 2000 點時冰用 0.28、水用冰 × 1.12)
        再乘 0.99，超過 1.0 後以 tanh 漸近 cloud_white。SWIR1 飽和處用 SWIR2。熱紅外：TM B6、ETM+ B6 低增益、OLI B10；
        只有 OLI (沒有 TIRS) 時都用 SWIR1。
        海面 (RGB 模式的 TOA 0–1)：亮度 l < 0.35 處提亮 f(l) = l + l·(0.35 − l)²/0.35² (單調，雲邊不會比海暗)、
        飽和度在 l < 0.12 處 ×1.8、到 0.35 漸回 ×1。標題與檔名為 CLOUD-SWIR (不加 -SAT…，[landsat] tc_saturated 不影響)。
        SWIR 缺值處不畫 (TM 各波段的景邊相差數公里)。冰雲的 SWIR 也隨冰晶大小變 (Jelawat −65 °C 的冷雲頂 B5 0.23、
        周圍 −43 °C 0.37)，大範圍的明暗不全是照光。
  三個通道都飽和處的畫法 ([landsat] tc_saturated；"gray" / "swir" 不是量測值，標題與檔名的模式加上 -SATGRAY / -SATSWIR；
  三個通道都飽和的比例未達 0.1% 時 (例如 OLI 眼牆的零星像元) 不填補、不加標記)：
    "white"  畫成最亮 (預設)
    "gray"   由飽和值 (三個通道飽和值校正後的最大者) 往內以 150 m 的 e-folding 距離漸升到 0.99 的灰色
             (0.99 = Noul 模擬 TM 飽和區、離邊緣 3 km 以上的中位數；以 Noul 驗證誤差 0.045，眼牆 0.09)
    "swir"   灰底依 SWIR2 相對於它在飽和區內 30 km 平均的明暗調整，雲頂的明暗細節取自 SWIR2 (TM / ETM+ / OLI 的 B7，30 m，
             雲上不飽和)。較亮處乘上 (比值)^0.48，指數使紋理標準差與可見光相同 (Noul OLI 模擬 TM 飽和)；迴歸擬合的增益
             只有 0.06 (相關約 0.5，迴歸把紋理壓扁)，看不出細節，所以改以標準差匹配。較暗處只縮放超出飽和值的部分、
             斜率 ×0.75：可見光的陰影有多次散射補光，比 SWIR2 淺；兩側同樣乘上 (比值)^0.48 時暗處被壓到飽和值、
             切成一片平的灰色 (Zeb 眼區 2.7% → 0.5%；Noul 暗處中位數 0.80 → 0.864，真值 0.860)。驗證 相關 0.41、誤差 0.048 (灰色 0.045)。
             30 km 以上的 SWIR2 明暗多半是冰晶粒徑 (大冰晶吸收多)，不是照光，所以不用 (用中位數時 Noul 相關 0.33、
             Zeb 眼牆外坡大片低於飽和值)；SWIR1 (B5) 的眼牆過亮 (相關 0.15)、熱紅外 (B6) 紋理不像 (TM 量化也粗)、
             只取 < 9 km 則眼牆外緣出現暗環、以 B6 亮溫扣掉 SWIR2 隨雲頂溫度 (相態、粒徑) 的變化反而變差 (相關 0.30)。
             所以 30 km 內 SWIR2 因粒徑偏暗處仍畫成較暗的平滑灰帶 (例如 Zeb 西側的眼牆內壁 −30 ~ −5 °C，面向上午的太陽，
             實際應該很亮)。亮度不低於飽和值 (飽和像元真正的值一定更高)。
  Rayleigh 光學厚度以中心波長計算 (Hansen & Travis 1974)；臭氧係數借用 MODIS CREFL 相近波段 (B1 / B4 / B3)，
  臭氧氣候值 0.319 cm-atm；太陽天頂角逐點計算 (NOAA 簡化公式)，感測器天頂角視為 0 (Landsat 視角只有 ±7.5°)。
  飽和：某通道飽和時，在校正後的空間以未飽和通道的最大值補 (不低於該通道飽和值的校正值) 再反推回 TOA，
        校正後為中性 (直接以 TOA 補時藍光經 Rayleigh 校正偏低，Zeb 雲影 B/G 0.935 呈橄欖色)；三個都飽和時畫成最亮
  全色銳化 (ETM+、OLI；[landsat] pansharpen = true)：地圖小到 15 m 網格點數在上限 (2500 萬點，約 75 km 見方) 以內、
        且輸出比 30 m 細時，改在 B8 (15 m) 網格上取樣：R/G/B 先補飽和、由 30 m 雙線性升到 15 m，
        再乘上 B8 / B8 低通 (B8 以 [1/4, 1/2, 1/4] 加權降到 30 m (= 30 m 像元範圍的平均)，再以同樣方式升回 15 m)；
        比值限制在 0–1.5 (同 MODIS 真實色的比值銳化)，B8 為填充或飽和處 (及其 30 m 鄰近) 不銳化。
        全色的波長範圍與 R/G/B 不同 (OLI 0.50–0.68 µm 不含藍光；ETM+ 0.52–0.90 µm 含近紅外，植被在全色較亮)，
        比值只取局部紋理 (除以本身的低通)，對雲與海面影響很小，陸地的植被邊緣可能略有亮暗邊。
"""
import datetime
import io
import math
import os
import re
import tarfile
import warnings
from dataclasses import dataclass

import numpy as np
from PIL import Image
from pyproj import Transformer
from scipy.ndimage import distance_transform_edt, uniform_filter

from satima.po import SatReader, ui, truecolor as tc
from satima.core.colormaps import ask_colormaps
from satima.core.i18n import tr

SCENE_HALF = 12.            # 一景的半長 (秒)：WRS 相鄰 row 的中心相隔約 24 秒
LAT_RATE = 0.0607           # 星下點緯度的變化率 (度/秒)：LT05 112/049 -> 050 的中心差 1.454°、23.95 s
MAX_POINTS = 25e6           # 取樣格點數上限 (超過時再加大間距)
SAT_REFL = 1.2              # [landsat] saturation = "max"：飽和像元的反射率 (畫成最亮；飽和值更高時用飽和值)
SATURATION_WARNING = 30.    # 裁切範圍內飽和超過此百分比時提醒
PAN = '8'                   # 全色波段 (ETM+、OLI；15 m)
PAN_SENSORS = ('ETM+', 'OLI-TIRS', 'OLI')
SHARPEN_MAX = 1.5           # 全色銳化比值的上限 (同 MODIS 真實色)
MSS_SPIKE_RANGE = 60        # MSS：在 QUANTIZE_CAL_MAX 以下多少範圍內找偵測器的飽和尖峰
MSS_SAT_TOL = 8             # MSS：最低飽和尖峰往下多少 Q 以內也視為飽和 (飽和值隨偵測器與沿軌位置漂移數個 Q)

SENSORS = {'TM': 'TM', 'ETM': 'ETM+', 'OLI_TIRS': 'OLI-TIRS', 'OLI': 'OLI', 'TIRS': 'TIRS', 'MSS': 'MSS'}

# 各感測器的波段：{波段代號: (中心波長 µm, 中文, English)}
_TM = {'1': (0.485, '藍', 'blue'), '2': (0.56, '綠', 'green'), '3': (0.66, '紅', 'red'),
       '4': (0.83, '近紅外', 'NIR'), '5': (1.65, '短波紅外', 'SWIR'), '6': (11.45, '熱紅外', 'TIR'),
       '7': (2.215, '短波紅外', 'SWIR')}
_ETM = dict(_TM, **{'6_VCID_1': (11.45, '熱紅外 低增益', 'TIR low gain'),
                    '6_VCID_2': (11.45, '熱紅外 高增益', 'TIR high gain'), '8': (0.71, '全色', 'pan')})
_OLI = {'1': (0.443, '海岸', 'coastal'), '2': (0.482, '藍', 'blue'), '3': (0.561, '綠', 'green'),
        '4': (0.655, '紅', 'red'), '5': (0.865, '近紅外', 'NIR'), '6': (1.609, '短波紅外', 'SWIR'),
        '7': (2.201, '短波紅外', 'SWIR'), '8': (0.59, '全色', 'pan'), '9': (1.373, '卷雲', 'cirrus'),
        '10': (10.9, '熱紅外', 'TIR'), '11': (12.0, '熱紅外', 'TIR')}
_MSS_1 = {'4': (0.55, '綠', 'green'), '5': (0.65, '紅', 'red'), '6': (0.75, '近紅外', 'NIR'),
          '7': (0.95, '近紅外', 'NIR'), '8': (11.4, '熱紅外', 'TIR')}             # Landsat 1–3
_MSS_4 = {'1': (0.55, '綠', 'green'), '2': (0.65, '紅', 'red'), '3': (0.75, '近紅外', 'NIR'),
          '4': (0.95, '近紅外', 'NIR')}                                          # Landsat 4/5
BAND_INFO = {'TM': _TM, 'ETM+': _ETM, 'OLI-TIRS': _OLI, 'OLI': _OLI, 'TIRS': _OLI}

# ===== True Color =====
TRUE_COLOR = 0
TC_BANDS = {'TM': ('3', '2', '1'), 'ETM+': ('3', '2', '1'), 'OLI-TIRS': ('4', '3', '2'), 'OLI': ('4', '3', '2')}
TC_AO3 = (0.0715289, 0.089691, 0.00743232)      # 臭氧吸收係數 (cm-atm)^-1：MODIS CREFL B1 / B4 / B3
TC_UO3 = 0.319                                  # 臭氧氣候值 (cm-atm)
TC_MODES = {1: 'RGB', 2: 'CORR', 3: 'WV', 4: 'CLOUD', 5: 'CLOUDSWIR'}
TC_MODE_DESC = {1: 'RGB (raw composite)', 2: 'CORR (sunz + Rayleigh/O3 + CIRA stretch)',
                3: 'WV (NASA Worldview style)', 4: 'CLOUD (sunz + Rayleigh/O3, linear 0-cloud_white: cloud-top texture)',
                5: 'CLOUD-SWIR (thick cloud from SWIR1/SWIR2 by phase, sea from RGB: saturated TM/ETM+ clouds)'}
TC_DESC = {'RGB': 'RGB', 'CORR': 'CORR', 'WV': 'WORLDVIEW', 'CLOUD': 'CLOUD', 'CLOUDSWIR': 'CLOUD-SWIR'}
SAT_CLOUD = 0.99            # [landsat] tc_saturated = "gray" / "swir"：飽和區內部的厚雲反射率 (校正後；Noul OLI 模擬 TM 飽和)
SAT_FILL_MIN = 0.001        # 三個通道都飽和的比例未達此值時不填補 (照常畫成最亮、標題不加 -SAT…)；Noul OLI 眼牆只有 0.013%
SAT_RAMP = 150.             # 飽和區邊緣由飽和值漸升到 SAT_CLOUD 的 e-folding 距離 (m；Noul 擬合)
SWIR_BANDS = {'TM': '7', 'ETM+': '7', 'OLI-TIRS': '7', 'OLI': '7'}   # "swir"：SWIR2 (2.1–2.3 µm)
SWIR_GAMMA = 0.48           # "swir"：(SWIR2 / 30 km 平均) 的指數 (Noul OLI 模擬 TM 飽和：紋理標準差與可見光相同)
SWIR_SCALE = 30000.         # "swir"：SWIR2 的參考亮度 = 飽和區內此寬度 (m) 的盒狀平均 (去掉粒徑造成的大尺度明暗)
SWIR_DARK = 0.75            # "swir"：SWIR2 比平均暗的一側只縮放超出飽和值的部分，x = 0 處斜率為亮側的此倍數
                            #  (可見光的陰影有多次散射補光，比 SWIR2 淺；Noul OLI 模擬 TM 飽和：暗處中位數 0.864，真值 0.860)
SWIR_CLIP = 0.5             # "swir"：亮側 log 比值 × SWIR_GAMMA 的上限 (亮度最多 ×1.65)
# CLOUD-SWIR 模式 (真實色模式 5)：厚雲的亮度改由 SWIR1 / SWIR2 依相態決定，海面與薄雲用 RGB 模式
SWC_BANDS = {'TM': ('5', '7', '6'), 'ETM+': ('5', '7', '6_VCID_1'),       # (SWIR1, SWIR2, 熱紅外)
             'OLI-TIRS': ('6', '7', '10'), 'OLI': ('6', '7', None)}
SWC_SWIR1 = (0.06, 0.20)    # 厚雲權重：SWIR1 / cos 由此漸升 (風眼底部的薄雲可見光亮但 SWIR1 低，留給 RGB 畫，海面才藍)
SWC_VIS_HI = 0.7            # 厚雲權重：校正後可見光最大值漸升的上端 (不超過可見光飽和值的校正值)
SWC_VIS_LO = 0.4            #  下端 = 上端 × 此值 (ETM+ 高增益飽和值只有 0.4，門檻要跟著降，否則飽和區邊緣變硬邊)
SWC_PHASE = (-10., 2.)      # 熱紅外亮溫 (°C) 由此漸變：冰相用 SWIR1、水相用 SWIR2
                            #  (水雲的 SWIR1 0.41–0.55 比冰 0.28 亮很多 → 用 SWIR1 時暖的雲全白；SWIR2 冰 0.24、水 0.26–0.40)
SWC_ICE_BT = -20.           # 冰雲 SWIR1 中位數 (正規化用) 的取樣：亮溫低於此值的厚雲
SWC_WATER_BT = 2.           # 水雲 SWIR2 中位數的取樣：亮溫高於此值的厚雲
SWC_ICE_SWIR1 = 0.28        # 冰雲厚雲不足 SWC_MIN_PIXELS 時的 SWIR1 / cos (Zeb TM 眼牆 −16 °C 以下約 0.28)
SWC_WATER_RATIO = 1.12      # 水雲厚雲不足 SWC_MIN_PIXELS 時，SWIR2 中位數 = 冰雲 SWIR1 中位數 × 此值
SWC_MIN_PIXELS = 2000
SWC_LEVEL = 0.99            # 中位數對應的校正後反射率 (同 SAT_CLOUD)
SWC_KNEE = 1.0              # 超過此值後以 tanh 漸近 cloud_white (不會硬切成一片白)
SEA_LIFT = 1.0              # 海面：亮度 l < SEA_LIFT_TOP 處 f(l) = l + SEA_LIFT·l·(x1−l)²/x1² (SEA_LIFT < 3 時單調)
SEA_LIFT_TOP = 0.35
SEA_DARK_FULL = 0.12        # 海面：亮度低於此值時飽和度 ×SEA_CHROMA，到 SEA_LIFT_TOP 漸回 ×1
SEA_CHROMA = 1.8
LUMA = np.array([0.2126, 0.7152, 0.0722])       # Rec.709


def menu_key(band):
    """波段代號 -> 選單編號：一般波段 = 波段編號；ETM+ 熱紅外 6_VCID_1 = 6、6_VCID_2 = 62。"""
    if band.isdigit():
        return int(band)
    m = re.fullmatch(r'(\d+)_VCID_(\d)', band)
    if m:
        return int(m.group(1)) if m.group(2) == '1' else int(m.group(1) + m.group(2))
    return None


def band_label(band):
    """圖片標註與檔名用的波段名稱：BAND-06、BAND-10；ETM+ 熱紅外 BAND-06L (低增益) / BAND-06H (高增益)。"""
    if band.isdigit():
        return 'BAND-%02d' % int(band)
    m = re.fullmatch(r'(\d+)_VCID_(\d)', band)
    if m:
        return 'BAND-%02d%s' % (int(m.group(1)), 'L' if m.group(2) == '1' else 'H')
    return 'BAND-' + band


def parse_mtl(text):
    """MTL.txt (ODL：KEY = VALUE，GROUP 巢狀) -> 扁平的 {鍵: 字串}；C1 與 C2 的節名不同，但鍵名相同。"""
    meta = {}
    for line in text.splitlines():
        key, sep, value = line.partition('=')
        key = key.strip()
        if sep and key not in ('GROUP', 'END_GROUP'):
            meta.setdefault(key, value.strip().strip('"'))
    return meta


def solar_zenith(when, lats, lons):
    """太陽天頂角 (度)：NOAA 簡化公式 (Spencer 1971 的赤緯與均時差)，誤差約 0.1°。when 為 UTC datetime。"""
    doy = when.timetuple().tm_yday
    hour = when.hour + when.minute / 60. + when.second / 3600.
    g = 2. * math.pi / 365. * (doy - 1 + (hour - 12.) / 24.)
    eqtime = 229.18 * (0.000075 + 0.001868 * math.cos(g) - 0.032077 * math.sin(g)
                       - 0.014615 * math.cos(2 * g) - 0.040849 * math.sin(2 * g))
    decl = (0.006918 - 0.399912 * math.cos(g) + 0.070257 * math.sin(g) - 0.006758 * math.cos(2 * g)
            + 0.000907 * math.sin(2 * g) - 0.002697 * math.cos(3 * g) + 0.00148 * math.sin(3 * g))
    ha = np.deg2rad((hour * 60. + eqtime + 4. * np.asarray(lons, dtype=np.float64)) / 4. - 180.)
    la = np.deg2rad(np.asarray(lats, dtype=np.float64))
    cosz = np.sin(la) * math.sin(decl) + np.cos(la) * math.cos(decl) * np.cos(ha)
    return np.rad2deg(np.arccos(np.clip(cosz, -1., 1.)))


@dataclass
class Grid:
    """一個波段檔的網格：第 (0, 0) 像元中心的投影座標 (x0, y0)、像元大小、大小與 EPSG 碼。"""
    x0: float
    y0: float
    dx: float
    dy: float
    nx: int
    ny: int
    epsg: int

    def bbox(self, epsg):
        """影像範圍 (像元中心) 換到 epsg 座標的 (xmin, xmax, ymin, ymax)；沿四邊取點以涵蓋投影的彎曲。"""
        t = np.linspace(0., 1., 32)
        x1, y1 = self.x0 + (self.nx - 1) * self.dx, self.y0 - (self.ny - 1) * self.dy
        xs = np.concatenate([self.x0 + t * (x1 - self.x0), self.x0 + t * (x1 - self.x0), np.full(32, self.x0), np.full(32, x1)])
        ys = np.concatenate([np.full(32, self.y0), np.full(32, y1), self.y0 + t * (y1 - self.y0), self.y0 + t * (y1 - self.y0)])
        if epsg != self.epsg:
            xs, ys = Transformer.from_crs(self.epsg, epsg, always_xy=True).transform(xs, ys)
        return float(np.min(xs)), float(np.max(xs)), float(np.min(ys)), float(np.max(ys))


def _georef(im, fallback_epsg):
    """GeoTIFF 標籤 -> Grid。ModelTiepoint (33922)、ModelPixelScale (33550)、GeoKeyDirectory (34735)：
    GTRasterType (1025) = 2 (PixelIsPoint；USGS 的 C1、C2 都是) 時 tie point 為像元中心，1 (PixelIsArea) 時為像元角點；
    ProjectedCSType (3072) 為 EPSG 碼，沒有時用 MTL 的 UTM 區。"""
    tags = im.tag_v2
    tie, scale, keys = tags.get(33922), tags.get(33550), tags.get(34735)
    if not tie or not scale:
        raise ValueError(tr('GeoTIFF 沒有定位標籤', 'GeoTIFF has no georeferencing tags'))
    i, j, _, x, y = (float(v) for v in tie[:5])
    dx, dy = float(scale[0]), float(scale[1])
    raster_type, epsg = 1, None
    if keys:
        keys = [int(v) for v in keys]
        for k in range(keys[3]):
            kid, loc, _, val = keys[4 + 4 * k: 8 + 4 * k]
            if loc == 0 and kid == 1025:
                raster_type = val
            elif loc == 0 and kid == 3072:
                epsg = val
    x0, y0 = x - i * dx, y + j * dy
    if raster_type != 2:
        x0, y0 = x0 + 0.5 * dx, y0 - 0.5 * dy
    return Grid(x0, y0, dx, dy, im.size[0], im.size[1], epsg or fallback_epsg)


def _tar_member(t, match):
    """tar 內第一個檔名符合 match(名稱) 的成員。依序讀標頭、找到就停 (不用 getmembers()：
    .tar.gz 要整個解壓才列得出全部成員；找到後馬上讀取，解壓位置剛好在該成員，不必倒回)。"""
    for m in t:
        if m.isfile() and match(m.name):
            return m
    return None


class _LargeImages:
    """全色波段 (15201 x 15501) 超過 Pillow 的 decompression bomb 上限：讀取時暫時取消。"""

    def __enter__(self):
        self.old = Image.MAX_IMAGE_PIXELS
        Image.MAX_IMAGE_PIXELS = None

    def __exit__(self, *exc):
        Image.MAX_IMAGE_PIXELS = self.old


def _window(q, r0, r1, c0, c1):
    """q[r0:r1, c0:c1]；超出影像的部分補 0 (= 填充值，定標後為 NaN)。"""
    out = np.zeros((r1 - r0, c1 - c0), dtype=q.dtype)
    a0, a1, b0, b1 = max(r0, 0), min(r1, q.shape[0]), max(c0, 0), min(c1, q.shape[1])
    if a0 < a1 and b0 < b1:
        out[a0 - r0:a1 - r0, b0 - c0:b1 - c0] = q[a0:a1, b0:b1]
    return out


def _up2(v):
    """30 m -> 15 m 雙線性 (前兩維)：輸出第 2k 點 = v[k] (30 m 像元中心與全色第 2k 像元中心重合)，第 2k+1 點 = 相鄰兩點平均。"""
    rows = np.empty((2 * v.shape[0] - 1,) + v.shape[1:], dtype=np.float32)
    rows[0::2] = v
    rows[1::2] = 0.5 * (v[:-1] + v[1:])
    out = np.empty((rows.shape[0], 2 * v.shape[1] - 1) + v.shape[2:], dtype=np.float32)
    out[:, 0::2] = rows
    out[:, 1::2] = 0.5 * (rows[:, :-1] + rows[:, 1:])
    return out


def _down2(p):
    """15 m -> 30 m：30 m 像元 k = 全色 2k-1、2k、2k+1 以 [1/4, 1/2, 1/4] 加權 (= 30 m 像元範圍內的平均)。
    p 的第 0 列 / 行為全色 2k-1 (k 為第一個 30 m 像元)，長度 2m+1 -> m。"""
    r = 0.25 * p[0:-2:2] + 0.5 * p[1:-1:2] + 0.25 * p[2::2]
    return 0.25 * r[:, 0:-2:2] + 0.5 * r[:, 1:-1:2] + 0.25 * r[:, 2::2]


def mss_saturation_q(q, qmax):
    """MSS 的飽和門檻 (Q, 最低的飽和尖峰；沒有時為 (qmax, None))。
    MSS 每次掃 6 條線，各偵測器的增益不同，原始值飽和時定標後的 Q 不一定是 QUANTIZE_CAL_MAX，還會沿軌漂移數個 Q：
    例如 1985/08/07 Landsat-4 B3 有 241 與 255 兩種飽和值 (中間為重新取樣的混合)，景的後段同一偵測器變成 240；
    1973/10/08 Landsat-1 B7 集中在 211–212 (沒有 255)，景的南段降到 203–210。只看 Q = 255 會漏掉，畫成最亮時還會變成
    沿掃描線的條紋。取整景直方圖在 qmax - 60 ~ qmax - 1 之間最低的尖峰 (超過有效像元 0.2%，且超過前 6 個值平均的 4 倍)，
    往下 MSS_SAT_TOL 以內都算飽和 (順帶算進去的是反射率只差幾 % 的亮雲)。
    TM / ETM+ 的飽和都在 255 (Zeb、Jelawat 驗證直方圖沒有尖峰)，不用這個判斷。"""
    v = q[q > 0]
    if not v.size:
        return qmax, None
    cnt = np.bincount(v.ravel(), minlength=qmax + 1).astype(np.float64)
    for k in range(qmax - MSS_SPIKE_RANGE, qmax):
        if cnt[k] > 0.002 * v.size and cnt[k] > 4. * max(cnt[k - 6:k].mean(), 1.):
            return k - MSS_SAT_TOL, k
    return qmax, None


def _tc_params(sza, k, wl):
    """make_truecolor 第 k 通道 (波長 wl µm) 的校正參數：(1/cos 係數, mus, muv, phi, Rayleigh 光學厚度, 臭氧穿透率)。"""
    sza = np.asarray(sza, dtype=np.float64)
    with np.errstate(invalid='ignore', divide='ignore'):
        mus = np.cos(np.deg2rad(sza))
        mus = np.where(mus > 0, mus, np.nan)
        air_mass = np.minimum(1. / mus + 1., tc.MAXAIRMASS)
    muv = np.ones_like(mus)                         # 感測器天頂角視為 0
    return (tc.sunz_corr(sza), mus, muv, np.zeros_like(mus), tc.rayleigh_tau(wl),
            tc.o3_transmittance(air_mass, TC_UO3, TC_AO3[k]))


def tc_correct(toa, sza, k, wl):
    """TOA 反射率 (未除 cos) -> 校正後反射率 (太陽天頂角 + Rayleigh / 臭氧；make_truecolor 的 CORR / WV / CLOUD)。"""
    sunz, mus, muv, phi, taur, t_o3 = _tc_params(sza, k, wl)
    with np.errstate(invalid='ignore', divide='ignore'):
        return tc.crefl_core(np.asarray(toa, dtype=np.float64) * sunz, mus, muv, phi, taur, t_o3)


def tc_uncorrect(corr, sza, k, wl):
    """tc_correct 的反函數：校正後反射率 -> TOA 反射率 (未除 cos)。"""
    sunz, mus, muv, phi, taur, t_o3 = _tc_params(sza, k, wl)
    with np.errstate(invalid='ignore', divide='ignore'):
        return tc.crefl_inverse(np.asarray(corr, dtype=np.float64), mus, muv, phi, taur, t_o3) / np.where(sunz > 0, sunz, np.nan)


def fill_saturated(refl, sat, floors, sza, wavelengths):
    """真實色：飽和的通道補值，三個通道都飽和時為 SAT_REFL。refl / sat 的最後一維為通道 (R, G, B)；就地修改 refl 並回傳。
    在校正後 (Rayleigh / 臭氧) 的空間補：飽和通道的校正值 = 未飽和通道校正值的最大值 (不低於該通道飽和值的校正值)，
    再反推回 TOA，所以 CORR / WV / CLOUD 中為中性灰白 (雲)，RGB 則保留 Rayleigh 的偏藍。
    直接以 TOA 補的話，藍光的 Rayleigh 路徑反射率最大，校正後藍光偏低、雲影變成橄欖色
    (Zeb TM 只有 B1 飽和的雲 校正後 B/G = 0.935；未飽和的雲 1.05–1.17，Noul OLI 中等亮度的雲 1.00–1.05)。
    sza：太陽天頂角 (度，與 refl 前兩維同形或純量)；校正參數算不出來 (例如 sza ≥ 90°) 時退回以 TOA 補。"""
    sza = np.broadcast_to(np.asarray(sza, dtype=np.float64), refl.shape[:-1])
    corr = np.stack([tc_correct(refl[..., k], sza, k, wl) for k, wl in enumerate(wavelengths)], axis=-1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)         # 三個通道都飽和 (全是 NaN)
        best = np.nanmax(np.where(sat, np.nan, corr), axis=-1)
        best_toa = np.nanmax(np.where(sat, np.nan, refl), axis=-1)
    for k, (floor, wl) in enumerate(zip(floors, wavelengths)):
        s = sat[..., k]
        if not s.any():
            continue
        z = sza[s]
        v = tc_uncorrect(np.fmax(best[s], tc_correct(np.full(z.shape, floor), z, k, wl)), z, k, wl)
        v = np.where(np.isfinite(v), v, np.fmax(best_toa[s], floor))
        refl[..., k][s] = np.where(np.isfinite(best[s]) | np.isfinite(best_toa[s]), v, SAT_REFL)
    return refl


def saturated_fill(S, valid, vsat, spacing, mode, swir=None):
    """真實色三個通道都飽和處 (S) 的反射率 (校正後，三通道相同；非 S 處為 NaN)。
    由飽和值 vsat 往內以 SAT_RAMP 漸升到 SAT_CLOUD (距離只以有資料的未飽和像元為邊緣，無資料處不算)；
    "swir" 再依 x = log(SWIR2 / SWIR2 在 S 內的 SWIR_SCALE 盒狀平均) 調整 (swir = SWIR2 反射率除 cos；缺值處只有灰底)：
    x ≥ 0 乘上 exp(SWIR_GAMMA·x)；x < 0 只縮放超出飽和值的部分 e = 灰底 − vsat，vsat + e·exp(SWIR_DARK·SWIR_GAMMA·灰底·x / e)
    (x = 0 處連續；越暗越接近飽和值但保留紋理，不會切成一片平)。飽和像元真正的值一定高於飽和值，所以不低於 vsat。"""
    edge = valid & ~S
    if edge.any():
        d = distance_transform_edt(~edge).astype(np.float32) * spacing
    else:
        d = np.full(S.shape, np.inf, np.float32)
    top = np.maximum(SAT_CLOUD, vsat)
    out = np.where(S, vsat + (top - vsat) * (1. - np.exp(-d / SAT_RAMP)), np.nan).astype(np.float32)
    if mode != 'swir':
        return np.where(S, np.fmax(out, vsat), np.nan).astype(np.float32)
    if swir is not None:
        m = S & np.isfinite(swir) & (swir > 0)
        if m.any():
            n = max(1, int(round(SWIR_SCALE / spacing)))
            with np.errstate(invalid='ignore', divide='ignore'):
                ref = (uniform_filter(np.where(m, swir, 0.).astype(np.float32), n)
                       / uniform_filter(m.astype(np.float32), n))
            x = np.log(swir[m] / ref[m])
            b, v = out[m], np.broadcast_to(vsat, S.shape)[m]
            e = np.maximum(b - v, 1e-6)
            dark = v + e * np.exp(np.minimum(SWIR_DARK * SWIR_GAMMA * b * x / e, 0.))
            out[m] = np.where(x < 0, dark, b * np.exp(np.minimum(SWIR_GAMMA * x, SWIR_CLIP)))
    return np.where(S, np.fmax(out, vsat), np.nan).astype(np.float32)


# ===== 一景 =====
class LandsatScene:

    saturation = 'max'      # 單波段飽和像元的畫法 (由讀取器依 [landsat] saturation 設定)

    def __init__(self, fullname):
        self.fullname = fullname
        self.is_tar = fullname.lower().endswith(('.tar', '.tar.gz', '.tgz'))
        self.folder = os.path.dirname(fullname)
        if self.is_tar:
            with tarfile.open(fullname) as t:
                member = _tar_member(t, lambda name: name.endswith('_MTL.txt'))
                if member is None:
                    raise ValueError(tr('tar 內沒有 MTL.txt', 'no MTL.txt in the tar file'))
                text = t.extractfile(member).read().decode('utf-8', 'replace')
        else:
            with open(fullname, encoding='utf-8', errors='replace') as f:
                text = f.read()
        m = self.meta = parse_mtl(text)
        if 'WRS_PATH' not in m or 'SCENE_CENTER_TIME' not in m:
            raise ValueError(tr('不是 Landsat L1 的 MTL 檔', 'not a Landsat L1 MTL file'))
        self.number = int(re.sub(r'\D', '', m.get('SPACECRAFT_ID', '')) or 0)
        self.satellite = 'Landsat-%d' % self.number
        sensor = m.get('SENSOR_ID', '')
        self.sensor = SENSORS.get(sensor, sensor)
        self.path, self.row = int(m['WRS_PATH']), int(m['WRS_ROW'])
        self.level = m.get('PROCESSING_LEVEL') or m.get('DATA_TYPE', '')
        self.collection = int(m.get('COLLECTION_NUMBER', '0') or 0)
        self.generated = m.get('DATE_PRODUCT_GENERATED') or m.get('FILE_DATE', '')
        hms = m['SCENE_CENTER_TIME'].rstrip('Z')
        hms = hms if '.' not in hms else hms[:hms.index('.') + 7]
        fmt = '%Y-%m-%d %H:%M:%S.%f' if '.' in hms else '%Y-%m-%d %H:%M:%S'
        self.center = datetime.datetime.strptime('%s %s' % (m['DATE_ACQUIRED'], hms), fmt)
        self.time = self.center - datetime.timedelta(seconds=SCENE_HALF)
        self.end = self.center + datetime.timedelta(seconds=SCENE_HALF)
        corners = [(float(m['CORNER_%s_LAT_PRODUCT' % c]), float(m['CORNER_%s_LON_PRODUCT' % c]))
                   for c in ('UL', 'UR', 'LL', 'LR') if 'CORNER_%s_LAT_PRODUCT' % c in m]
        self.corners = corners
        self.clat = float(np.mean([c[0] for c in corners])) if corners else 0.
        self.descending = self.row <= 122           # WRS row 1~122 為白天的下降軌 (北 -> 南)
        self.bands = {k[len('FILE_NAME_BAND_'):]: v for k, v in m.items()
                      if k.startswith('FILE_NAME_BAND_') and 'QUALITY' not in k and not k.endswith('_ST_B6')}
        if self.sensor == 'MSS':
            self.info = _MSS_1 if self.number <= 3 else _MSS_4
        else:
            self.info = BAND_INFO.get(self.sensor, {})
        self.sat_q = {}             # MSS：各波段的飽和門檻 (由整景直方圖決定，見 mss_saturation_q)
        self.sat_spike = {}         # MSS：各波段最低的飽和尖峰 (沒有時 None)
        zone = m.get('UTM_ZONE')
        self.fallback_epsg = 3031 if m.get('MAP_PROJECTION') == 'PS' else (32600 + int(zone) if zone else None)

    # ---- 檔案 ----------------------------------------------------------------
    def _with_image(self, band, func):
        """開啟某波段的 GeoTIFF 並呼叫 func(PIL 影像)。"""
        name = self.bands[band]
        with _LargeImages():
            if self.is_tar:
                with tarfile.open(self.fullname) as t:
                    member = _tar_member(t, lambda n: os.path.basename(n) == name)
                    if member is None:
                        raise FileNotFoundError(name)
                    data = io.BytesIO(t.extractfile(member).read())      # PIL 的 libtiff 需要 fileno，tar 成員沒有
                with Image.open(data) as im:
                    return func(im)
            with Image.open(os.path.join(self.folder, name)) as im:
                return func(im)

    def has(self, band):
        if band not in self.bands:
            return False
        if self.is_tar:
            return True
        return os.path.exists(os.path.join(self.folder, self.bands[band]))

    def grid(self, band):
        return self._with_image(band, lambda im: _georef(im, self.fallback_epsg))

    def read(self, band):
        """(Q 陣列, Grid)；MSS 的反射率波段同時決定飽和門檻。"""
        q, g = self._with_image(band, lambda im: (np.asarray(im), _georef(im, self.fallback_epsg)))
        if self.sensor == 'MSS' and band not in self.sat_q and not self.is_thermal(band):
            self.sat_q[band], self.sat_spike[band] = mss_saturation_q(q, self.qmax(band, q.dtype))
        return q, g

    # ---- 定標 ----------------------------------------------------------------
    def is_thermal(self, band):
        return 'K1_CONSTANT_BAND_%s' % band in self.meta

    def qmax(self, band, dtype):
        v = self.meta.get('QUANTIZE_CAL_MAX_BAND_%s' % band)
        return int(float(v)) if v else int(np.iinfo(dtype).max)

    def calibrate(self, band, q):
        """Q -> 反射率 (未除 cos) 或亮溫 (°C)；Q = 0 (填充) 為 NaN。回傳 (值, 飽和遮罩, 低於下限遮罩)。"""
        m = self.meta
        q = np.asarray(q)
        fill = q == 0
        sat = (q >= self.sat_q.get(band, self.qmax(band, q.dtype))) & ~fill
        if self.is_thermal(band):
            mult, add = float(m['RADIANCE_MULT_BAND_%s' % band]), float(m['RADIANCE_ADD_BAND_%s' % band])
            k1, k2 = float(m['K1_CONSTANT_BAND_%s' % band]), float(m['K2_CONSTANT_BAND_%s' % band])
            rad = q.astype(np.float32) * mult + add
            with np.errstate(invalid='ignore', divide='ignore'):
                out = (k2 / np.log(k1 / rad + 1.) - 273.15).astype(np.float32)
            qmin = int(float(m.get('QUANTIZE_CAL_MIN_BAND_%s' % band, 1)))
            low = (q == qmin) & ~fill
        else:
            key = 'REFLECTANCE_MULT_BAND_%s' % band
            if key not in m:
                raise ValueError(tr('MTL 沒有 %s 的反射率係數', 'MTL has no reflectance coefficients for band %s') % band)
            out = q.astype(np.float32) * float(m[key]) + float(m['REFLECTANCE_ADD_BAND_%s' % band])
            low = np.zeros(q.shape, dtype=bool)
        out[fill] = np.nan
        return out, sat, low

    def sat_q_of(self, band):
        """飽和門檻 Q (QUANTIZE_CAL_MAX；MSS 為讀檔時由直方圖決定的值)。"""
        return self.sat_q.get(band) or self.qmax(band, np.uint16 if self.sensor in ('OLI-TIRS', 'OLI') else np.uint8)

    def sat_value(self, band):
        """反射率波段的飽和值 (飽和門檻 Q 對應的反射率)。"""
        m = self.meta
        q = self.sat_q_of(band)
        return q * float(m['REFLECTANCE_MULT_BAND_%s' % band]) + float(m['REFLECTANCE_ADD_BAND_%s' % band])

    def sharpened_rgb(self, q, bands, r0, r1, c0, c1):
        """全色網格第 r0:r1 列、c0:c1 行的全色銳化 R/G/B 反射率 (未除 cos) 與飽和遮罩 (列, 行, 3)。
        q = {波段: 整景 Q 陣列} (含 PAN 與 bands)；需全色 (0, 0) 與 30 m (0, 0) 的像元中心重合 (見 LandsatReader._pan_ok)。
        30 m 的 R/G/B 先補飽和，雙線性升到 15 m，再乘上 全色 / 全色低通 (降到 30 m 再以同樣方式升回)；
        比值限制在 0–SHARPEN_MAX，全色為填充或飽和處 (及其 30 m 鄰近) 比值為 1 (不銳化)。"""
        a0, a1 = r0 // 2, r1 // 2 + 1                   # 需要的 30 m 列 a0:a1 (升採樣後涵蓋全色 2a0 ~ 2a1-2)
        b0, b1 = c0 // 2, c1 // 2 + 1
        chans, sats = [], []
        for b in bands:
            val, sat, _ = self.calibrate(b, _window(q[b], a0, a1, b0, b1))
            chans.append(val)
            sats.append(sat)
        sat30 = np.stack(sats, axis=-1)
        rgb = fill_saturated(np.stack(chans, axis=-1), sat30, [self.sat_value(b) for b in bands],
                             90. - float(self.meta.get('SUN_ELEVATION', 45.)),         # 銳化範圍 ≤ 75 km，用景的太陽仰角
                             [self.info[b][0] for b in bands])
        pan, psat, _ = self.calibrate(PAN, _window(q[PAN], 2 * a0 - 1, 2 * a1, 2 * b0 - 1, 2 * b1))
        pan[psat] = np.nan
        rs, cs = slice(r0 - 2 * a0, r1 - 2 * a0), slice(c0 - 2 * b0, c1 - 2 * b0)
        with np.errstate(invalid='ignore', divide='ignore'):
            ratio = pan[rs.start + 1:rs.stop + 1, cs.start + 1:cs.stop + 1] / _up2(_down2(pan))[rs, cs]
        ratio[~np.isfinite(ratio) | (ratio < 0)] = 1.
        np.clip(ratio, 0., SHARPEN_MAX, out=ratio)
        refl = _up2(rgb)[rs, cs] * ratio[..., None]
        sat = _up2(sat30.astype(np.float32))[rs, cs] > 0
        return refl, sat

    def overlaps(self, georange):
        """影像四角 (MTL) 的經緯度範圍與地圖範圍是否相交 (粗判，跳過明顯無關的景)。"""
        if not self.corners:
            return True
        latmin, latmax, lonmin, lonmax = georange
        lats = [c[0] for c in self.corners]
        clon = 0.5 * (lonmin + lonmax)
        lons = [(c[1] - clon + 180.) % 360. - 180. + clon for c in self.corners]
        return not (max(lats) < latmin or min(lats) > latmax or max(lons) < lonmin or min(lons) > lonmax)

    def band_text(self, band):
        info = self.info.get(band)
        if not info:
            return band
        wl, zh, en = info
        return 'B%s(%s %s)' % (band_label(band)[5:].lstrip('0'), ('%.2f' % wl).rstrip('0').rstrip('.'), tr(zh, en))


# ===== 真實色 =====
def make_truecolor(stack, mode, wavelengths, cloud_white=1.3):
    """stack (列, 行, 4 或 5) = R, G, B 的 TOA 反射率 (未除 cos)、太陽天頂角 [、飽和填補值] -> 0–1 RGB。
    飽和填補值 (校正後的反射率，見 saturated_fill；NaN = 不填) 直接取代校正後的 R/G/B (RGB 模式則乘回 cos)。
    cloud_white：CLOUD 模式畫成全白的反射率 (校正後)。"""
    toa = stack[..., :3].astype(np.float64)
    sza = stack[..., 3].astype(np.float64)
    fill = stack[..., 4].astype(np.float64) if stack.shape[-1] > 4 else None
    filled = np.isfinite(fill) if fill is not None else None
    if mode == 'RGB':
        rgb = np.clip(toa, 0., 1.)
        if filled is not None:
            rgb[filled] = np.clip(fill[filled] * np.cos(np.deg2rad(sza[filled])), 0., 1.)[:, None]
    else:
        corr = np.stack([tc_correct(toa[..., k], sza, k, wavelengths[k]) for k in range(3)], axis=-1)
        corr = np.clip(corr, tc.REFLMIN, tc.REFLMAX)
        if filled is not None:
            corr[filled] = fill[filled][:, None]
        if mode == 'CLOUD':
            rgb = np.clip(corr / cloud_white, 0., 1.)
        else:
            rgb = tc.cira_stretch(corr) if mode == 'CORR' else tc.worldview_stretch(corr)
    rgb = np.array(rgb, dtype=np.float64)
    rgb[~(sza < 90.)] = np.nan
    return rgb


def _smooth(x, a, b):
    """0 (x ≤ a) 到 1 (x ≥ b) 的平滑階梯 t²(3 − 2t)。"""
    t = np.clip((x - a) / (b - a), 0., 1.)
    return t * t * (3. - 2. * t)


def sea_color(toa):
    """CLOUD-SWIR 的海面：RGB 模式 (TOA 0–1) 的暗部提亮並加飽和度 (亮處不變)。
    亮度 l (Rec.709) 經 f(l) = l + A·l·(x1 − l)²/x1² (l < x1 = SEA_LIFT_TOP，A = SEA_LIFT；A < 3 時單調，
    不會讓雲邊比海面暗) 等比例縮放 RGB；飽和度 × (1 + (SEA_CHROMA − 1)·d)，d = 1 − smooth(l, SEA_DARK_FULL, x1)。"""
    rgb = np.clip(toa, 0., 1.)
    lum = (rgb @ LUMA)[..., None]
    x1 = SEA_LIFT_TOP
    with np.errstate(invalid='ignore', divide='ignore'):
        lift = np.where(lum < x1, 1. + SEA_LIFT * (x1 - lum) ** 2 / x1 ** 2, 1.)
    out = rgb * lift
    dark = 1. - _smooth(lum, SEA_DARK_FULL, x1)
    l2 = (out @ LUMA)[..., None]
    return np.clip(l2 + (1. + (SEA_CHROMA - 1.) * dark) * (out - l2), 0., 1.)


def make_swircloud(stack, swir, vsat, wavelengths, cloud_white=1.3):
    """CLOUD-SWIR 模式 -> (0–1 RGB, 統計)。厚雲的亮度由 SWIR 決定 (TM / ETM+ 的可見光在雲上飽和，SWIR 不飽和)，
    其餘 (海面、薄雲、雲影) 用 RGB 模式 (sea_color)，兩者以厚雲權重 w 混合：
      w = smooth(SWIR1 / cos, SWC_SWIR1) × smooth(V, SWC_VIS_LO·hi, hi)，V = 校正後可見光的最大值 (三通道都飽和處視為無限大)，
      hi = min(可見光飽和值的校正值 vsat, SWC_VIS_HI)；SWIR1 飽和處視為無限大。
    雲的亮度 L：冰相用 SWIR1、水相用 SWIR2 (相態權重 p = smooth(亮溫, SWC_PHASE)，沒有熱紅外時 p = 0)，
      各自除以厚雲中的中位數 (冰：亮溫 < SWC_ICE_BT 且 SWIR1 未飽和；水：亮溫 > SWC_WATER_BT) 再乘 SWC_LEVEL；
      SWIR1 飽和處改用 SWIR2；L 超過 SWC_KNEE 後以 tanh 漸近 cloud_white，灰階 = L / cloud_white。
    stack 同 make_truecolor (R, G, B 的 TOA、太陽天頂角 [、飽和填補值：不用])；
    swir = (SWIR1 TOA, SWIR2 TOA, 亮溫或 None, SWIR1 飽和遮罩, SWIR2 飽和遮罩, 三通道都飽和遮罩)；vsat 為純量。"""
    toa = stack[..., :3].astype(np.float64)
    sza = stack[..., 3].astype(np.float64)
    s1, s2, bt, sat1, sat2, S = swir
    with np.errstate(invalid='ignore', divide='ignore'):
        mu = np.cos(np.deg2rad(sza))
        mu = np.where(mu > 0.01, mu, np.nan)
        r1 = s1.astype(np.float64) / mu
        r2 = s2.astype(np.float64) / mu
    corr = np.stack([tc_correct(toa[..., k], sza, k, wavelengths[k]) for k in range(3)], axis=-1)
    hi = min(float(vsat), SWC_VIS_HI) if np.isfinite(vsat) else SWC_VIS_HI
    V = np.where(S, np.inf, np.nan_to_num(np.max(corr, axis=-1), nan=0.))
    w = _smooth(np.where(sat1, np.inf, np.nan_to_num(r1, nan=0.)), *SWC_SWIR1) * _smooth(V, SWC_VIS_LO * hi, hi)
    if bt is None:                                  # 只有 OLI (沒有 TIRS)：都當冰相 (SWIR1)，中位數取全部厚雲
        p = np.zeros(w.shape)
        cold, warm = np.ones(w.shape, dtype=bool), np.zeros(w.shape, dtype=bool)
    else:
        bt = np.asarray(bt, dtype=np.float64)
        ok = np.isfinite(bt)                        # ETM+ 低增益 Q = 1 (輻亮度 0) 為 NaN：極冷，當冰相
        p = np.where(ok, _smooth(bt, *SWC_PHASE), 0.)
        cold, warm = ~ok | (bt < SWC_ICE_BT), ok & (bt > SWC_WATER_BT)
    thick = w > 0.5
    ice = thick & cold & ~sat1 & np.isfinite(r1)
    water = thick & warm & ~sat2 & np.isfinite(r2)
    n_ice, n_water = int(np.count_nonzero(ice)), int(np.count_nonzero(water))
    m1 = float(np.median(r1[ice])) if n_ice >= SWC_MIN_PIXELS else SWC_ICE_SWIR1
    m2 = float(np.median(r2[water])) if n_water >= SWC_MIN_PIXELS else SWC_WATER_RATIO * m1
    with np.errstate(invalid='ignore'):
        L1 = np.where(sat1, SWC_LEVEL * r2 / m2, SWC_LEVEL * r1 / m1)
        L = (1. - p) * L1 + p * SWC_LEVEL * r2 / m2
        cw = float(cloud_white)
        k = min(SWC_KNEE, 0.8 * cw)
        L = np.where(L > k, k + (cw - k) * np.tanh((L - k) / (cw - k)), L)
        cloud = np.clip(L / cw, 0., 1.)
    # SWIR 缺值處不畫：TM 各波段的景邊相差數公里，退回 RGB 的話飽和的雲是一條白帶 (Zeb 西緣)
    lost = ~np.isfinite(cloud) | ~(sza < 90.)
    sea = sea_color(toa)
    rgb = sea + w[..., None] * (np.where(lost, 0., cloud)[..., None] - sea)
    rgb[lost] = np.nan
    valid = np.isfinite(rgb).all(axis=-1)
    nv = max(1, int(np.count_nonzero(valid)))
    stats = dict(thick=100. * np.count_nonzero(thick & valid) / nv, m1=m1, m2=m2, n_ice=n_ice, n_water=n_water,
                 sat1=100. * np.count_nonzero(sat1 & valid) / nv, phase=bt is not None,
                 white=100. * np.count_nonzero(thick & valid & (cloud >= 0.95)) / max(1, np.count_nonzero(thick & valid)))
    return rgb, stats


# ===== 讀取器 =====
class LandsatReader(SatReader):
    NAME = 'LANDSAT-L1'
    SENSOR = 'Landsat'
    SOURCE = 'USGS'
    DESCRIPTION = 'Landsat 1–9 MSS / TM / ETM+ / OLI-TIRS L1 (USGS Collection 1 / 2，GeoTIFF)'
    DESCRIPTION_EN = 'Landsat 1–9 MSS / TM / ETM+ / OLI-TIRS L1 (USGS Collection 1 / 2, GeoTIFF)'
    PATTERNS = ('L[COTEM]0[1-9]_L1*_MTL.txt', '*/L[COTEM]0[1-9]_L1*_MTL.txt',
                'L[COTEM]0[1-9]_L1*.tar', '*/L[COTEM]0[1-9]_L1*.tar',
                'L[COTEM]0[1-9]_L1*.tar.gz', '*/L[COTEM]0[1-9]_L1*.tar.gz',
                'L[COTEM]0[1-9]_L1*.tgz', '*/L[COTEM]0[1-9]_L1*.tgz')
    MULTI_FILE = True

    def make_file(self, name):
        return LandsatScene(name)

    def listing(self, f):
        # 產品欄 = 儀器：同一顆衛星的 TM 與 MSS 同時觀測，不能接成同一段；處理等級 (L1TP / L1GS) 不影響接續
        return (f.satellite, f.sensor, f.time)

    def segments(self, files):
        best = {}
        for f in files:             # 同一景的 C1 / C2 (或重複下載) 只留產製日較新的
            key = (f.satellite, f.sensor, f.path, f.row, f.center.replace(microsecond=0))
            if key not in best or (f.collection, f.generated) > (best[key].collection, best[key].generated):
                best[key] = f
        out = super().segments(list(best.values()))
        for s in out:
            s.extra['sensor'] = s.files[0].sensor
            s.extra['source'] = 'USGS C%d' % s.files[0].collection if s.files[0].collection else 'USGS'
        return out

    def merge_key(self, segment):
        return (segment.satellite, segment.product)

    # ---- 選單 --------------------------------------------------------------
    def select_band(self):
        LandsatScene.saturation = str(self.cfg.landsat.saturation).strip().lower()
        s0 = self.files[0]
        bands = sorted((b for b in s0.bands if menu_key(b) is not None), key=menu_key)
        menu = {menu_key(b): b for b in bands}
        tc_bands = TC_BANDS.get(s0.sensor)
        items = ['%d.%s' % (menu_key(b), s0.band_text(b)) for b in bands]
        choices = list(menu)
        if tc_bands and all(b in s0.bands for b in tc_bands):
            items.insert(0, '%d.TRUE COLOR (%s)' % (TRUE_COLOR, '/'.join('B%s' % b for b in tc_bands)))
            choices.insert(0, TRUE_COLOR)
        print('%s %s  %s' % (s0.satellite, s0.sensor, ' '.join(items)))
        key = ui.ask_int(tr('輸入頻道編號：', 'Channel: '), choices)
        self.is_tc = key == TRUE_COLOR
        self.bands = list(tc_bands) if self.is_tc else [menu[key]]
        self.is_tir = not self.is_tc and s0.is_thermal(self.bands[0])
        self.channel_name = 'TrueColor' if self.is_tc else band_label(self.bands[0])

    def select_variants(self):
        if self.is_tc:
            self.tc_variants = [TC_MODES[k] for k in ui.ask_menu('', TC_MODE_DESC, tr('選擇真實色模式 (可複選，0 = 全部)：',
                                                                                      'Select true color mode: '))]
            return self.tc_variants
        if self.is_tir:
            return ask_colormaps(self.cfg, 'ir')
        return [None]

    # ---- 取樣網格 ----------------------------------------------------------
    def _plan(self, band):
        """在第一景的投影網格上決定取樣格點：(使用的景, EPSG, X, Y, 間距倍數, 原始像元大小)；範圍內沒有資料時 None。"""
        scenes = [s for s in self.files if s.has(band) and s.overlaps(self.georange)]
        if not scenes:
            return None
        grids = [s.grid(band) for s in scenes]
        g0 = grids[0]
        epsg = g0.epsg
        latmin, latmax, lonmin, lonmax = (float(v) for v in self.georange)
        t = np.linspace(0., 1., 64)
        blat = np.concatenate([np.full(64, latmin), np.full(64, latmax), latmin + t * (latmax - latmin),
                               latmin + t * (latmax - latmin)])
        blon = np.concatenate([lonmin + t * (lonmax - lonmin), lonmin + t * (lonmax - lonmin), np.full(64, lonmin),
                               np.full(64, lonmax)])
        bx, by = Transformer.from_crs(4326, epsg, always_xy=True).transform(blon, blat)
        boxes = [g.bbox(epsg) for g in grids]
        x_lo, x_hi = max(np.min(bx), min(b[0] for b in boxes)), min(np.max(bx), max(b[1] for b in boxes))
        y_lo, y_hi = max(np.min(by), min(b[2] for b in boxes)), min(np.max(by), max(b[3] for b in boxes))
        if not (x_lo < x_hi and y_lo < y_hi):
            return None
        # 間距：地圖長邊 / max_size (輸出最細也不會比這更細)，最細為原始解析度
        width_km = (lonmax - lonmin) * 111.32 * math.cos(math.radians(0.5 * (latmin + latmax)))
        height_km = (latmax - latmin) * 111.32
        out_m = 1000. * max(width_km, height_km) / float(self.cfg.image.max_size)
        step = max(1, int(out_m // g0.dx))
        while ((x_hi - x_lo) / (step * g0.dx) + 1) * ((y_hi - y_lo) / (step * g0.dy) + 1) > MAX_POINTS:
            step += 1
        sx, sy = step * g0.dx, step * g0.dy
        X = g0.x0 + sx * np.arange(math.ceil((x_lo - g0.x0) / sx), math.floor((x_hi - g0.x0) / sx) + 1)
        Y = g0.y0 - sy * np.arange(math.ceil((g0.y0 - y_hi) / sy), math.floor((g0.y0 - y_lo) / sy) + 1)
        if X.size < 2 or Y.size < 2:
            return None
        return scenes, epsg, X, Y, step, g0.dx

    def _pan_ok(self, scenes):
        """全色銳化的前提：每景都有 R/G/B 與全色，且全色 (0, 0) 與 30 m (0, 0) 的像元中心重合、像元大小剛好一半
        (USGS 的產品都是如此：全色 15201 x 15501 = 30 m 7601 x 7751 的 2n-1)。"""
        for s in scenes:
            if not all(s.has(b) for b in self.bands):
                return False
            g8, g = s.grid(PAN), s.grid(self.bands[0])
            if not (g8.epsg == g.epsg and abs(g.dx - 2 * g8.dx) < 1e-6 and abs(g.dy - 2 * g8.dy) < 1e-6
                    and abs(g8.x0 - g.x0) < 1e-3 and abs(g8.y0 - g.y0) < 1e-3):
                print(tr('注意：%s 的全色與 30 m 網格沒有對齊，不做全色銳化',
                         'NOTE: the pan and 30 m grids of %s are not aligned; no pan sharpening')
                      % os.path.basename(s.fullname))
                return False
        return True

    @staticmethod
    def _latlon(epsg, X, Y):
        """網格點的經緯度 (分塊換算以免記憶體暴增)。"""
        to_ll = Transformer.from_crs(epsg, 4326, always_xy=True)
        lats = np.empty((Y.size, X.size))
        lons = np.empty((Y.size, X.size))
        block = max(1, int(2e6 // X.size))
        for i in range(0, Y.size, block):
            yy = np.repeat(Y[i:i + block, None], X.size, axis=1)
            xx = np.broadcast_to(X, yy.shape)
            lons[i:i + block], lats[i:i + block] = to_ll.transform(xx, yy)
        return lats, lons

    def _sample(self, band, scenes, epsg, X, Y):
        """各景以最近鄰取到網格上 -> (值, 飽和遮罩, 低於下限遮罩)；先取到的景優先 (重疊處用較早的一景)。"""
        out = np.full((Y.size, X.size), np.nan, dtype=np.float32)
        sat = np.zeros(out.shape, dtype=bool)
        low = np.zeros(out.shape, dtype=bool)
        for s in scenes:
            q, g = s.read(band)
            if g.epsg == epsg:
                cols = np.rint((X - g.x0) / g.dx).astype(np.int64)
                rows = np.rint((g.y0 - Y) / g.dy).astype(np.int64)
                ci = np.nonzero((cols >= 0) & (cols < g.nx))[0]
                ri = np.nonzero((rows >= 0) & (rows < g.ny))[0]
                if not ci.size or not ri.size:
                    continue
                r0, r1, c0, c1 = ri[0], ri[-1] + 1, ci[0], ci[-1] + 1        # 網格與影像同向，範圍連續
                val, s_sat, s_low = s.calibrate(band, q[np.ix_(rows[r0:r1], cols[c0:c1])])
                view = out[r0:r1, c0:c1]
                take = np.isnan(view) & np.isfinite(val)
                view[take] = val[take]
                sat[r0:r1, c0:c1][take] = s_sat[take]
                low[r0:r1, c0:c1][take] = s_low[take]
            else:                                           # 不同 UTM 區：逐點換算位置
                tf = Transformer.from_crs(epsg, g.epsg, always_xy=True)
                block = max(1, int(2e6 // X.size))
                for i in range(0, Y.size, block):
                    yy = np.repeat(Y[i:i + block, None], X.size, axis=1)
                    xs, ys = tf.transform(np.broadcast_to(X, yy.shape), yy)
                    cols = np.rint((xs - g.x0) / g.dx).astype(np.int64)
                    rows = np.rint((g.y0 - ys) / g.dy).astype(np.int64)
                    inside = (cols >= 0) & (cols < g.nx) & (rows >= 0) & (rows < g.ny)
                    view = out[i:i + block]
                    take = inside & np.isnan(view)
                    if not take.any():
                        continue
                    val, s_sat, s_low = s.calibrate(band, q[rows[take], cols[take]])
                    ok = np.isfinite(val)
                    idx = tuple(a[ok] for a in np.nonzero(take))
                    view[idx] = val[ok]
                    sat[i:i + block][idx] = s_sat[ok]
                    low[i:i + block][idx] = s_low[ok]
            del q
        return out, sat, low

    def _row_times(self, scenes, lats):
        """每一列的觀測時間：第一景的中心時間依緯度差推算 (網格的列約為等緯度線)。"""
        s0 = scenes[0]
        lat_row = np.nanmedian(lats, axis=1)
        sign = 1. if s0.descending else -1.
        sec = sign * (s0.clat - lat_row) / LAT_RATE
        base = np.datetime64(s0.center, 'us')
        return base + np.rint(sec * 1e6).astype('timedelta64[us]')

    # ---- 讀檔 --------------------------------------------------------------
    def prepare(self):
        plan, self.sharpen = None, False
        if self.is_tc and self.cfg.landsat.pansharpen and self.files[0].sensor in PAN_SENSORS:
            plan = self._plan(PAN)                      # 全色網格的間距倍數為 1 (輸出比 30 m 細) 時才銳化
            self.sharpen = bool(plan) and plan[4] == 1 and self._pan_ok(plan[0])
            if not self.sharpen:
                plan = None
        if plan is None:
            plan = self._plan(self.bands[0])
        if plan is None:
            print(tr('範圍內沒有 Landsat 資料。', 'No Landsat data within the selected range.'))
            return False
        scenes, epsg, X, Y, step, dx = plan
        print(tr('取樣網格：%d x %d 點，間距 %g m (原始 %g m 的 %d 倍)，EPSG:%d，使用 %d 景',
                 'Sampling grid: %d x %d points, spacing %g m (native %g m x %d), EPSG:%d, %d scene(s)')
              % (Y.size, X.size, step * dx, dx, step, epsg, len(scenes)))
        if self.sharpen:
            print(tr('全色銳化：R/G/B 以 B8 (15 m) 的比值銳化 (比值 0–%g)',
                     'Pan sharpening: R/G/B sharpened by the B8 (15 m) ratio (0–%g)') % SHARPEN_MAX)
        for s in scenes:
            print('  %s  path %d row %d  %s  %s' % (os.path.basename(s.fullname), s.path, s.row, s.level,
                                                    s.center.strftime('%H:%M:%S')))
        lats, lons = self._latlon(epsg, X, Y)
        rowtime = self._row_times(scenes, lats)
        self.res = '%dM' % int(round(dx * step))
        self.spacing = dx * step
        if self.slice_swath(lats, lons) is None:
            print(tr('範圍內沒有 Landsat 資料。', 'No Landsat data within the selected range.'))
            return False
        self.time = self.center_time(rowtime)
        if self.is_tc:
            self.data = self._truecolor(scenes, epsg, X, Y)
            return True
        band = self.bands[0]
        data, sat, low = (self.crop(a) for a in self._sample(band, scenes, epsg, X, Y))
        valid = np.isfinite(data)
        if not valid.any():
            print(tr('範圍內沒有 Landsat 資料。', 'No Landsat data within the selected range.'))
            return False
        n = np.count_nonzero(valid)
        if self.is_tir:
            low &= valid                    # ETM+ 低增益的 Q = 1 為輻亮度 0 (NaN)，不算
            if low.any():
                k = np.count_nonzero(low)
                print(tr('注意：%s 有 %d 個像元 (%.3f%%) 為可測下限 (%.1f °C)，實際更冷',
                         'NOTE: %s has %d pixels (%.3f%%) at the lower limit (%.1f °C); the true value is colder')
                      % (self.channel_name, k, 100. * k / n, np.min(data[low])))
                if band == '6_VCID_2':
                    print(tr('      ETM+ 畫雲請用 6 (B6L 低增益，可測到約 −130 °C)',
                             '      For clouds use ETM+ band 6 (B6L, low gain, down to about −130 °C)'))
            self.data = data
            self.report_eyetemp(self.data)
            return True
        self.data = self._draw_saturated(band, data, sat, scenes[0], n)
        return True

    def _draw_saturated(self, band, data, sat, s0, n):
        """單波段飽和像元的畫法 ([landsat] saturation) 與比例提醒。"""
        if not sat.any():
            return data
        pct = 100. * np.count_nonzero(sat) / n
        mode = LandsatScene.saturation
        value = s0.sat_value(band)
        print(tr('裁切範圍內飽和 %.1f%% (Q ≥ %d，反射率 %.2f 以上；[landsat] saturation = "%s")',
                 'Saturated within the crop: %.1f%% (Q ≥ %d, reflectance %.2f and above; [landsat] saturation = "%s")')
              % (pct, s0.sat_q_of(band), value, mode))
        if s0.sat_spike.get(band) is not None:
            print(tr('      MSS 各偵測器的飽和值不同且沿軌漂移 (最低的飽和尖峰 Q = %d)，往下 %d 以內都算飽和',
                     '      MSS detectors saturate at different, drifting values (lowest saturation spike Q = %d); '
                     'values up to %d below it count as saturated') % (s0.sat_spike[band], MSS_SAT_TOL))
        if pct > SATURATION_WARNING and s0.sensor in ('TM', 'ETM+', 'MSS'):
            if s0.sensor == 'MSS':          # MSS 只有可見光與近紅外 (Landsat-3 的熱紅外 B8 很早就故障)：近紅外飽和較少
                nir = [b for b, v in sorted(s0.info.items(), key=lambda kv: int(kv[0])) if v[2] == 'NIR']
                if band in nir:
                    print(tr('注意：%s 在雲上大多飽和 (MSS 沒有短波紅外與熱紅外，近紅外已是最不易飽和的波段)',
                             'WARNING: %s is mostly saturated over cloud (MSS has no SWIR or thermal bands; the near-infrared '
                             'bands saturate least)') % self.channel_name)
                    nir = []
                hint = (tr('近紅外 (%s)', 'the near-infrared bands (%s)') % tr('、', ', ').join('B' + b for b in nir)) if nir else None
            else:
                hint = tr('短波紅外 (B5、B7) 或熱紅外 (B6)', 'the SWIR (B5, B7) or thermal (B6) bands')
            if hint:
                print(tr('注意：%s 在雲上大多飽和；畫雲請改用%s', 'WARNING: %s is mostly saturated over cloud; use %s for clouds')
                      % (self.channel_name, hint))
        if mode == 'nan':
            data[sat] = np.nan
        elif mode == 'max':
            data[sat] = max(SAT_REFL, value)
        return data

    def _sample_sharpened(self, scenes, epsg, X, Y):
        """全色網格 (間距倍數 1) 上的全色銳化 R/G/B -> (反射率 (列, 行, 3), 飽和遮罩)；先取到的景優先。
        逐塊 (數十萬點) 找出所需的全色範圍再計算，不同 UTM 區的景以 pyproj 換算位置。"""
        out = np.full((Y.size, X.size, 3), np.nan, dtype=np.float32)
        sat = np.zeros(out.shape, dtype=bool)
        block = max(1, int(5e5 // X.size))
        for s in scenes:
            q = {b: s.read(b)[0] for b in (PAN,) + tuple(self.bands)}
            g = s.grid(PAN)
            tf = None if g.epsg == epsg else Transformer.from_crs(epsg, g.epsg, always_xy=True)
            for i in range(0, Y.size, block):
                view = out[i:i + block]
                yy = np.repeat(Y[i:i + block, None], X.size, axis=1)
                xx = np.broadcast_to(X, yy.shape)
                if tf is not None:
                    xx, yy = tf.transform(xx, yy)
                cols = np.rint((xx - g.x0) / g.dx).astype(np.int64)
                rows = np.rint((g.y0 - yy) / g.dy).astype(np.int64)
                need = (cols >= 0) & (cols < g.nx) & (rows >= 0) & (rows < g.ny) & np.isnan(view).any(axis=-1)
                if not need.any():
                    continue
                r0, c0 = rows[need].min(), cols[need].min()
                refl, s_sat = s.sharpened_rgb(q, self.bands, r0, rows[need].max() + 1, c0, cols[need].max() + 1)
                idx = np.nonzero(need)
                rr, cc = rows[idx] - r0, cols[idx] - c0
                val = refl[rr, cc]
                ok = np.isfinite(val).all(axis=-1)
                sel = tuple(a[ok] for a in idx)
                view[sel] = val[ok]
                sat[i:i + block][sel] = s_sat[rr[ok], cc[ok]]
            del q
        return out, sat

    def _truecolor(self, scenes, epsg, X, Y):
        """R/G/B 的 TOA 反射率 (飽和以未飽和通道的最大值補；可全色銳化) 與太陽天頂角 -> (列, 行, 4)。"""
        sza = solar_zenith(self.time or scenes[0].center, self.lats, self.lons)
        if self.sharpen:
            refl, sat = (self.crop(a) for a in self._sample_sharpened(scenes, epsg, X, Y))
        else:
            chans, sats = [], []
            for band in self.bands:
                val, s_sat, _ = self._sample(band, scenes, epsg, X, Y)
                chans.append(self.crop(val))
                sats.append(self.crop(s_sat))
            refl, sat = np.stack(chans, axis=-1), np.stack(sats, axis=-1)
            fill_saturated(refl, sat, [scenes[0].sat_value(b) for b in self.bands], sza,
                           [scenes[0].info[b][0] for b in self.bands])
        n = max(1, np.count_nonzero(np.isfinite(refl).any(axis=-1)))
        for k, band in enumerate(self.bands):
            print(tr('%s 飽和 %.1f%%', '%s saturated %.1f%%') % (band_label(band), 100. * np.count_nonzero(sat[..., k]) / n))
        data = [refl, sza[..., None]]
        self.tc_fill = str(self.cfg.landsat.tc_saturated).strip().lower()
        valid = np.isfinite(refl).all(axis=-1)
        S = sat.all(axis=-1) & valid
        frac = np.count_nonzero(S) / max(1, np.count_nonzero(valid))
        self.tc_swir = None
        if 'CLOUDSWIR' in getattr(self, 'tc_variants', ()):
            self.tc_swir = self._swircloud_input(scenes, epsg, X, Y, S, sza)
        if not (set(getattr(self, 'tc_variants', ('RGB',))) - {'CLOUDSWIR'}):
            self.tc_fill = 'white'                  # 只畫 CLOUD-SWIR：不用飽和填補
            return np.dstack(data).astype(np.float32)
        if self.tc_fill != 'white' and frac >= SAT_FILL_MIN:
            data.append(self._saturated_fill(scenes, epsg, X, Y, S, valid, sza)[..., None])
        else:
            if self.tc_fill != 'white' and S.any():
                print(tr('真實色：三個通道都飽和只有 %.3f%% (未達 %g%%)，照常畫成最亮，不填補',
                         'True color: only %.3f%% saturated in all three channels (below %g%%); drawn as brightest, not filled')
                      % (100. * frac, 100. * SAT_FILL_MIN))
            self.tc_fill = 'white'
        return np.dstack(data).astype(np.float32)

    def _swircloud_input(self, scenes, epsg, X, Y, S, sza):
        """CLOUD-SWIR 模式的輸入 (見 make_swircloud)：(SWIR1, SWIR2, 亮溫或 None, SWIR1 飽和, SWIR2 飽和, S) 與
        可見光飽和值 (校正後，取中位數太陽天頂角) 的最大者；沒有 SWIR 波段時 None。"""
        s0 = scenes[0]
        b1, b2, bt_band = SWC_BANDS.get(s0.sensor, (None, None, None))
        if not (b1 and b2 and all(s.has(b1) and s.has(b2) for s in scenes)):
            print(tr('注意：%s 沒有 SWIR1 / SWIR2，不畫 CLOUD-SWIR', 'NOTE: %s has no SWIR1 / SWIR2; CLOUD-SWIR skipped')
                  % s0.sensor)
            return None
        s1, sat1, _ = (self.crop(a) for a in self._sample(b1, scenes, epsg, X, Y))
        s2, sat2, _ = (self.crop(a) for a in self._sample(b2, scenes, epsg, X, Y))
        bt = None
        if bt_band and all(s.has(bt_band) for s in scenes):
            bt = self.crop(self._sample(bt_band, scenes, epsg, X, Y)[0])
        else:
            print(tr('注意：沒有熱紅外，CLOUD-SWIR 不分冰 / 水相 (都用 SWIR1，暖的水雲會偏亮)',
                     'NOTE: no thermal band; CLOUD-SWIR cannot separate ice / water (SWIR1 only; warm water clouds look too bright)'))
        wl = [s0.info[b][0] for b in self.bands]
        z = np.full(1, np.nanmedian(sza))
        vsat = max(float(tc_correct(np.full(1, s0.sat_value(b)), z, k, wl[k])[0]) for k, b in enumerate(self.bands))
        self.tc_swir_bands = (b1, b2, bt_band if bt is not None else None)
        return (s1, s2, bt, sat1, sat2, S), vsat

    def _saturated_fill(self, scenes, epsg, X, Y, S, valid, sza):
        """三個通道都飽和處的填補值 ([landsat] tc_saturated = "gray" / "swir"；見 saturated_fill)。"""
        s0 = scenes[0]
        wl = [s0.info[b][0] for b in self.bands]
        vsat = np.fmax.reduce([tc_correct(np.full(sza.shape, s0.sat_value(b)), sza, k, wl[k])    # 飽和值 (校正後) 的最大者
                               for k, b in enumerate(self.bands)])
        swir = None
        mode = self.tc_fill
        if mode == 'swir':
            band = SWIR_BANDS.get(s0.sensor)
            if band and all(s.has(band) for s in scenes):
                with np.errstate(invalid='ignore', divide='ignore'):
                    mu = np.cos(np.deg2rad(sza))
                    swir = self.crop(self._sample(band, scenes, epsg, X, Y)[0]) / np.where(mu > 0.01, mu, np.nan)
            else:
                print(tr('注意：沒有 SWIR2 波段，只填灰色', 'NOTE: no SWIR2 band; filled with gray only'))
        fill = saturated_fill(S, valid, np.nan_to_num(vsat, nan=SAT_CLOUD), self.spacing, mode, swir)
        n = max(1, np.count_nonzero(valid))
        print(tr('真實色：三個通道都飽和 %.1f%%，以%s填補 (不是量測值；[landsat] tc_saturated = "%s")',
                 'True color: all three channels saturated in %.1f%%, filled with %s (not measured; [landsat] tc_saturated = "%s")')
              % (100. * np.count_nonzero(S) / n,
                 tr('飽和值漸升到 %.2f 的灰色' % SAT_CLOUD, 'gray (saturation value ramping to %.2f)' % SAT_CLOUD) if mode == 'gray'
                 else tr('灰底 × SWIR2 (B%s) 的明暗' % SWIR_BANDS.get(s0.sensor, '7'),
                         'gray x SWIR2 (B%s) brightness pattern' % SWIR_BANDS.get(s0.sensor, '7')), mode))
        return fill

    def plot(self, canvas, variant):
        if self.is_tc:
            wl = [self.files[0].info[b][0] for b in self.bands]
            if variant == 'CLOUDSWIR':
                return self._plot_swircloud(canvas, wl)
            canvas.rgb(self.lons, self.lats, make_truecolor(self.data, variant, wl, float(self.cfg.landsat.cloud_white)))
            fill = getattr(self, 'tc_fill', 'white')
            if fill == 'white':
                return dict(band='TrueColor', colorbar=variant, label='TRUE COLOR %s' % TC_DESC[variant])
            return dict(band='TrueColor', colorbar='%s-SAT%s' % (variant, fill.upper()),         # 標題 / 檔名註明飽和區是填補的
                        label='TRUE COLOR %s (SAT %s)' % (TC_DESC[variant], fill.upper()))
        if variant is None:
            canvas.mesh(self.lons, self.lats, self.data, cmap='gray', vmin=0.0, vmax=1.0)
            return dict(band=self.channel_name, colorbar='', label=self.channel_name)
        cm = canvas.bt_mesh(self.lons, self.lats, self.data, variant)
        return dict(band=self.channel_name, colorbar=cm, label=self.channel_name)

    def _plot_swircloud(self, canvas, wl):
        if getattr(self, 'tc_swir', None) is None:
            return None
        swir, vsat = self.tc_swir
        rgb, st = make_swircloud(self.data, swir, vsat, wl, float(self.cfg.landsat.cloud_white))
        b1, b2, bt_band = self.tc_swir_bands
        print(tr('CLOUD-SWIR：厚雲 %.1f%% (亮度來自 B%s / B%s，不是可見光的量測值)；B%s 飽和 %.1f%%；'
                 '可見光飽和值 (校正後) %.2f',
                 'CLOUD-SWIR: thick cloud %.1f%% (brightness from B%s / B%s, not measured visible light); B%s saturated %.1f%%; '
                 'visible saturation (corrected) %.2f') % (st['thick'], b1, b2, b1, st['sat1'], vsat))
        src1 = tr('%d 點的中位數', 'median of %d px') % st['n_ice'] if st['n_ice'] >= SWC_MIN_PIXELS else tr('預設值', 'default')
        src2 = (tr('%d 點的中位數', 'median of %d px') % st['n_water'] if st['n_water'] >= SWC_MIN_PIXELS
                else tr('冰雲 × %g', 'ice x %g') % SWC_WATER_RATIO)
        print(tr('            冰雲 B%s/cos %.3f (%s)、水雲 B%s/cos %.3f (%s) → %.2f；厚雲中 ≥ 95%% 白的 %.1f%%',
                 '            ice B%s/cos %.3f (%s), water B%s/cos %.3f (%s) -> %.2f; thick cloud >= 95%% white: %.1f%%')
              % (b1, st['m1'], src1, b2, st['m2'], src2, SWC_LEVEL, st['white']))
        canvas.rgb(self.lons, self.lats, rgb)
        return dict(band='TrueColor', colorbar='CLOUD-SWIR', label='TRUE COLOR CLOUD-SWIR')


READER = LandsatReader
