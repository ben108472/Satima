# Satima：極軌成像儀 (PO)

> 這份是 **PO (極軌成像儀)** 的詳細說明，改寫自原本的 Satima-PO。整合版的執行方式、資料列表、設定檔分層
> (`Satima.toml` + `Satima-PO.toml`)、介面語言、圖片模式 (native / dpi) 與極軌的接續判定請看 [README.md](../README.md)。
> PO 是三類之中改動最大的：與原本 Satima-PO 的差異列在 README 的「與原本三個程式的差異」。

VIIRS、MODIS、AVHRR、METimage、OLCI、SLSTR、SGLI、FY-1C/1D MVISR 的單頻道 (反射率、亮溫配色表、DNB) 與真實色。
8 支原本各自獨立的腳本先整合成 Satima-PO，再併入 Satima；各格式的校正與演算法都留在自己的腳本裡。
FY-1C/1D MVISR (`MVISR-L1B`) 由 `SatimaV3-FY1D-NSMC.py`、NSMC 格式的 NOAA AVHRR (`AVHRR-NSMC`) 由 `SatimaV3-NOAA-NSMC_accnumpy.py` 改寫，
2026/11 加入 (見「FY-1C/1D MVISR」、「NOAA AVHRR/3 (NSMC 格式)」)。

## 使用方式

```
python Satima.py -t po               只列極軌成像儀的資料
python Satima.py -f VIIRS-HDF5       只搜尋某個格式
```

```
1   S-NPP     VIIRS    HDF5   2023/05/26 04:03-04:10Z   NOAA       22 bands   5 檔
2   METOP-B   AVHRR3   NAT    2026/04/12 09:31-11:13Z   EUMETSAT   IR/VIS
輸入資料編號 (多筆可用 (3,5) 或 [1,3,5])：1
Projection: 1.MERC  2.CYL  3.LCC
輸入投影編號 (Enter = MERC)：
地圖中心 (緯度 經度)：18 121
範圍 (中心往外的緯度、經度各幾度；只輸入一個 = 兩者相同)：5 8
(各格式的頻道 / 產品選單)
選擇色表 (可複選，0 = 全部)：0
圖片寬度 (…；Enter = 原始取樣間距 …)：
圖片標題：Haikui
```

* 列表的一列是**一段連續的觀測**：VIIRS (約 85 秒一檔)、METimage (約 1 分鐘)、MODIS (5 分鐘) 這類短片段，同衛星、
  時間相接的自動接成一筆，備註欄顯示檔數與缺檔數。AVHRR 這類整圈的檔各自一列。判定的規則見 README「極軌的接續判定」。
* VIIRS 不再是一個波段一列：選了資料之後，選單列出這一段每個片段都有的頻道，以及 M3 / M4 / M5 (加 I1) 都齊全時的真實色。
* 地圖範圍：`Satima-PO.toml` 預設 `[map] range_input = "center"` (先問中心、再問範圍，同原本的 Satima-PO)；
  輸入 4 個數字則當成 南 北 西 東。中心經度可用 -180\~180 或 0\~360，跨換日線的範圍也能直接畫。
* **中心時間**：圖上與檔名的時間是最接近中心點的像元的實際觀測時間。中心點 = 你輸入的中心；輸入四邊時為範圍中點。
* 紅外線頻道會印出中心點附近的最高亮溫 (`[eyetemp]`)，所以畫颱風時把中心設在颱風眼。
* 色表、真實色樣式、DNB 縮放都可以複選，`0` = 全部。
* 圖片標註與檔名的頻道名稱同 GEO：`BAND-04`、`BAND-03A` (2026/11 以前是 `B04`、`B03A`)；VIIRS (`I05`)、SGLI (`VN11`)、METimage 的頻道本名不變。
* 標題 (原本的 Picname) 預設會詢問 (`Satima-PO.toml` 的 `[title] ask = true`)，可留空；會填入檔名的 `{title}`。PO 預設 `[title] draw = false`，只用於檔名、不畫在圖上；設成 `true` 則也畫在圖片左下角 (共同預設，GEO、MW 同)。

## 設定檔重點

| 項目 | 設定 | 檔案 |
|---|---|---|
| 資料 / 輸出目錄 | `[general] data_dir`、`output_dir`；相對路徑以 `Satima.py` 所在的資料夾為準；輸出目錄可帶欄位，如 `plot/{sensor}/{time:%Y%m%d}` | 共同 |
| 海岸線 | `[coastline] draw / color / linewidth`；解析度在 `[map] resolution` | 共同 (PO 覆寫成綠色 0.5) |
| 標註 | `[annotation] draw = false` 關閉；或個別 `[[output.image]] annotation = false`；文字樣板 `[annotation] text` | 共同 |
| 檔名 | `[output] filename`，空欄位自動省略；PO 另有 `{res}` (MODIS、SGLI) | 共同 |
| 圖片模式 | `[image] mode = "native"` (原始解析度) 或 `"dpi"` | 共同 |
| dpi | 每個 `[[output.image]]` 一張圖：`dpi`、`suffix` (只用於 `mode = "dpi"`) | 共同 |
| 底色 | `[image] background` (掃描帶以外)；OLCI、SGLI 在 `[readers.<格式>.image]` 設成白色 | 共同 / PO |
| 範圍提醒 | `[general] range_warning`：半寬超過此值時提醒記憶體用量 | PO |
| 長檔的合併 | `[swath] merge`、`merge_gap` | PO |
| 颱風眼溫度 | `[eyetemp] enable / radius_deg / legacy_counts` | PO |
| AVHRR 以 TLE 重新定位 | `[tle] station_l1b` (接收站的 1b)、`[tle] gac` (NOAA-15 以後的 GAC)；都預設開啟，false = 用檔內的定位 | PO |
| HRPT 接收錯誤的修復 | `[hrpt] repair = true`：AVHRR-L0 讀取時只糾錯 (位元翻回、重新對齊、時間碼)，不產生估計值；預設關閉 | PO |
| 色表選單 | `[colormap] ir / wv`，可增減或調整順序 | PO |
| 各格式個別設定 | `[readers.<格式>.<節>]`，例如 `[readers.MODIS-L1B.general] data_dir = "D:/modis"` | 任一 |

預設檔名範例：`Haikui.JPSS-1.VIIRS.I5.BD.202608190028Z.png`、dpi 模式的第二張 `S-NPP.VIIRS.I1.202305260403Z.500DPI.png`

## 取樣與圖片大小

掃描帶的每個取樣點自帶經緯度。兩種圖片模式的畫法相同 (`satima/po/canvas.py`)，只有圖片大小的決定方式不同：

| | `mode = "native"` | `mode = "dpi"` |
|---|---|---|
| 圖片大小 | 地圖中央一個像素 = 原始取樣間距 (可用 `[image] size` 放大整數倍或指定寬度) | `[[output.image]]` 的 dpi x matplotlib 預設的英吋數 (方形範圍 1000 dpi 約 3700 像素高) |
| 輸出張數 | 一張 (`[image] suffix` 填入檔名的 `{suffix}`) | 每個 `[[output.image]]` 一張 |
| 取值 | 最近鄰：每個像素取最近的有效取樣點，數值不內插 | 同左 (不再使用 pcolormesh) |

- **原始取樣間距**由這次所畫資料的經緯度量出 (範圍內沿掃描、沿軌間距較細者)，不需各格式另外設定；真實色銳化後的
  250 m / 375 m 也自動適用。地圖範圍不含星下點時，取到的是範圍內最細的間距 (掃描帶邊緣的像元本來就比較大)。
- `[image] size`：`"native"`、`"x2"`\~`"x8"` (整數倍) 或固定寬度 (像素)。寬度不足 `min_size` (預設 2000) 時自動放大成
  整數倍且至少 `min_scale` 倍 (預設 4)，長邊超過 `max_size` 時改用放得下的最大整數倍；`min_size = 1` 可關閉自動放大。
- 輸出格點是共用地圖 (MERC / CYL / LCC，WGS84) 的規則格點。於地圖平面上以 KD-tree 找最近的取樣點：麥卡托與 LCC 是
  正形投影，平面上最近即實際上最近；等距圓柱先把東西向乘上中央緯度的 cos，近似等向 (緯度範圍很大時邊緣會略有偏差)。
- 離最近取樣點超過該處約半個取樣格的像素視為掃描帶外，顯示 `[image] background`。資料無效的取樣點不參與取樣，所以
  bow-tie 重疊、VIIRS bow-tie deletion 處由相鄰掃描的有效像元補上；星下點附近掃描與掃描之間的空隙
  (軌道降低後的 Aqua MODIS) 也會補上。缺檔的缺口超過距離上限，留空不補。
- 輸出像素比取樣粗時 (dpi 模式畫大範圍、或指定較小的寬度) 等於抽樣。
- 選「0 = 全部色表」時取樣只算一次；dpi 模式輸出多張時每張各取樣一次，讀取器的讀檔與校正只做一次。
- LCC 的圖框是涵蓋整個經緯度範圍的最小矩形，四角會超出輸入的範圍；讀取器裁切資料時用的是圖框實際涵蓋的經緯度範圍。

## 格式一覽

| 腳本 | 衛星 / 感測器 | 檔案 | 產品 |
|---|---|---|---|
| VIIRS-HDF5 | S-NPP、NOAA-20/21 VIIRS | `SV*_ops.h5` + GMTCO / GITCO / GDNBO (或 GMODO / GIMGO)；CLASS 的合併檔也可讀 | 單頻道、DNB (4 種縮放)、TrueColor-M / TrueColor-I |
| MODIS-L1B | Terra、Aqua MODIS | `MOD02*/MYD02*` + MOD03/MYD03：C6.1 (`.061.*.hdf`) 與 C7 (`.007.*.nc`，列表標 C7) | 熱紅外、反射全部波段 (1 km 檔含 B8–B19、B26 與 B1–B7 聚合值)、真實色 (RGB / CORR / WV) |
| AVHRR-NAT | Metop-A/B/C AVHRR/3 | `AVHR_*_1B_*.zip` (EPS native) | CH1–CH5 |
| AVHRR-NC | Metop-A/B/C AVHRR/3 | `W_XX-EUMETSAT-...METOP*.nc` | CH1–CH5 |
| METimage-NC | Metop-SG METimage (VII) | `*VII-1B*.zip / .nc` | 20 頻道、真實色 (General / CIRA / Worldview) |
| OLCI-SAFE | Sentinel-3 OLCI | `S3*_OL_1_*.SEN3` (zip / tar / 資料夾) | Oa01–Oa21、真實色 (RGB / CORR / WV) |
| SLSTR-SAFE | Sentinel-3 SLSTR | `S3*_SL_1_RBT*.SEN3` (zip / tar / 資料夾) | S1–S6 反射率、S7–S9 亮溫 |
| SGLI-HDF5 | GCOM-C SGLI | `GC1SG1_*_1BSG_*.h5` | VN01–VN11、SW01–SW04 反射率、TI01–TI02 亮溫、真實色 (RGB / CORR / WV) |
| MVISR-L1B | FY-1C/1D MVISR | `FY1?_AVHRR_HRPT_L1_*.L1B` (NSMC HRPT 1B) | CH1–CH10：CH3–CH5 亮溫，其餘反射率；真實色 (RGB / CORR / WV) |
| AVHRR-NSMC | NOAA-15~19 AVHRR/3 | `NA??_AVHRR_HRPT_L1_*.L1B` (NSMC HRPT 1B) | CH1–CH5 (CH3A / CH3B 依掃描線切換) |
| AVHRR-L1B | TIROS-N~NOAA-19、MetOp AVHRR/1、/2、/3 | NOAA Level 1b (POD / KLM)：CLASS 的 `NSS.GHRR/LHRR/HRPT/FRAC.*`、千葉大學 HRPT (含 `.l1b.bz2`)，也可以是 `.gz` / `.bz2` / `.xz`；**依內容辨識，不看檔名** | CH1–CH5 (AVHRR/3 的 CH3A / CH3B 依掃描線切換；AVHRR/1 沒有 CH5) |
| MERSI-HDF5 | FY-3A/B/C MERSI-1、FY-3D MERSI-II、FY-3E MERSI-LL、FY-3F/H MERSI-III、FY-3G MERSI-RM | `FY3?_MERSI_*_L1_*_{1000M,0250M,0500M}_*.HDF` + GEO1K / GEOQK / GEOHK (NSMC) | 單頻道 (250 m / 500 m / 1 km)、微光 LL (3 種縮放)、真實色 (General / CIRA / Worldview) |
| VIRR-HDF5 | FY-3A/B/C VIRR | `FY3?_VIRRX_GBAL_L1_*_1000M_MS.HDF` (+ FY-3C 的 GEOXX) | CH1–CH10：CH3–CH5 亮溫，其餘反射率；真實色 (General / CIRA / Worldview) |
| AVHRR-L0 | TIROS-N~NOAA-19 AVHRR/1、/2、/3 | HRPT 原始框 (Level 0)：接收站收錄的 `.raw` / `.raw.xz` 等、千葉大學的 `.l0.bz2` / `.gi.bz2`，可直接放 `.tar`；**依內容辨識**；定位需要 TLE | 同 AVHRR-L1B |
| GLI-L1B | ADEOS-II GLI | JAXA 的 HDF4：1 km `A2GL1*_PV1B*` (VNIR)、`_PS1B*` (SWIR)、`_PM1B*` (MTIR) 與 250 m `A2GL2*_P01B*`；相鄰場景自動接成一段 | 1 km：可見光 9 個、SWIR 6 個、亮溫 ch30–36、真實色 (13/8/5)；250 m：ch20–23、28、29、真實色 (22/21/20) |
| VIRS-L1B | TRMM VIRS | NASA PPS：`1B.TRMM.VIRS.*.V07A.HDF5`、`.V08A.nc` 與舊的 `1B01.*.7.HDF` (HDF4) | CH1、CH2 反射率，CH3–CH5 亮溫 |
| MODIS-L0 | Aqua、Terra MODIS | Level 0 封包 (PDS)：LAADS 的 `MYD00F` / `MOD00F.*.001.PDS(.bz2/.xz)`、接收站的 `P1540064*` / `P0420064*.PDS`；**依內容辨識**；定位需要 TLE；定標查找表以 `tools/fetch_modis_luts.py` 下載 (`[modis] lut` 選 C6.1 / C7 / OC) | 熱紅外 (日夜)、反射 B1–B19、B26 與真實色 (白天) |

SGLI 的 VN07 / VN10 是高增益 (海色) 頻道，雲上約在反射率 0.16 / 0.13 就飽和，VN08 約 0.49 飽和；畫雲請用 VN11 (868.5 nm)。
SGLI 的 TI02 原本誤用 TI01 的亮溫換算欄位 (300 K 偏低 4.8 K、200 K 偏高 4.2 K)，2026/12/01 修正；修正後暖洋面的分裂窗差
TI01 − TI02 約 2.8 K (原本 6.6 K)。2024/10/07 Milton 的檔以海岸線檢驗定位：VN11 與 SW03 的偏差 0.03\~0.23 km (小於一個 250 m 像元)；
1 km 的 SW01 與 250 m 網格的對位正確 (第 i 列 = 250 m 的第 4i\~4i+3 列)。

各格式的起訖時間：VIIRS、METimage、AVHRR-NAT、OLCI、SLSTR 取自檔名；MODIS、MERSI、VIRR 檔名只有起始時間，以標稱的 5 分鐘計；
AVHRR-NC、SGLI 的檔名沒有結束時間，列表只顯示起始時間 (間隔 10 分鐘內的檔仍會接成一段)。AVHRR-NAT、AVHRR-NC 一次只讀一個檔。
MVISR、AVHRR-NSMC、AVHRR-L1B 的起訖時間取自檔案的表頭 (精確到毫秒)；GLI、VIRS 也取自檔頭。AVHRR-L0 的起訖時間取自框的時間碼與框數。

### VIIRS 的檔案

* 檔名 `<產品[-產品…]>_<衛星>_d<日期>_t<起>_e<訖>_b<軌道>_c<產製時間>_<來源>_ops.h5`。一般的檔只有一個產品 (`SVM15`、`GMTCO`…)；
  NOAA CLASS 的合併檔在檔名前段列出所含的產品 (`GMTCO-SVM03-SVM04-SVM05_…`、`GDNBO-SVDNB_…`)。兩種可以混用：
  程式登記每個檔含有哪些頻道與定位，各頻道與定位各自指向含有它的檔。HDF5 內部的群組名稱兩種檔相同。
* 定位：M 頻道 `GMTCO` → `GMODO`，I 頻道 `GITCO` → `GIMGO`，DNB `GDNBO`。箭頭左邊是地形校正版，找不到才用右邊，
  並在畫面上註明。真實色的 Rayleigh 校正在定位檔沒有高度資料時用海平面。
* DNB：`GDNBO` 有 `Latitude_TC` / `Longitude_TC` (地形校正) 時優先使用。
* 同一個片段的同一個產品有多個檔時用產製時間 (`c…`) 最新的。
* 範圍確定後只讀與地圖相交的片段 (每隔 64 個像元取一點判斷，範圍外加 2 度)，前後各多帶一個。
* 一段裡只有部分片段有的頻道也會列在選單 (會提示)；選了之後沒有該頻道的片段略過。真實色需要的頻道缺任何一個片段時會停下來並指出是哪一個。
* 有資料但找不到定位檔的頻道不列入選單；資料列表的頻道欄會標出缺哪一種 (例如 `0 bands，缺 GITCO`)。
* 只有一個產品可選時不詢問。
* DNB 的 ERF + 飽和修正 (縮放 3) 會統計載入範圍內的飽和比例，所以結果與載入了哪些片段有關 (現在是與地圖相交的片段加前後各一個)。
* **驗證狀況** (2026/11，S-NPP、NOAA-20、NOAA-21 的真實檔案)：I5 色表、I1、M5、DNB (ERF)、TrueColor-M、TrueColor-I 的中心時間與颱風眼溫度
  和原本的 Satima-PO 相同，圖目視一致；片段接續、只讀相交片段、一次選多段、缺定位檔的提示、`Latitude_TC` 都以真實檔案跑過。
  合併檔以真實資料組出來的檔 (`tests/pack_viirs.py`) 測試，輸出與分開的檔逐像素相同。
  **還沒有真實檔案可測**：CLASS 下載的原始合併檔與聚合檔、`GMODO` / `GIMGO`、M 頻道亮溫 (M12\~M16)、重複檔去除與缺檔標示
  (後幾項只用 `tests/fake_viirs.py` 的合成檔確認流程走得通)。

### 風雲三號 MERSI (MERSI-HDF5)

* 一支讀取器讀五種 MERSI：FY-3A/B/C MERSI-1、FY-3D MERSI-II、FY-3E MERSI-LL、FY-3F/H MERSI-III、FY-3G MERSI-RM，列表的儀器欄依衛星標出。
  格式與定標取自 NSMC 文件頁 (<https://satellite.nsmc.org.cn/DataPortal/cn/support/document.html>) 各衛星的「一級產品使用說明」。
* 檔案：`FY3X_MERSI_{GBAL|GRAN}_L1_YYYYMMDD_HHmm_<種類>_{MS|Vn}.HDF`，一個片段 5 分鐘。資料 `1000M` / `0250M` / `0500M` (FY-3G)，
  定位 `GEO1K` / `GEOQK` / `GEOHK` (FY-3G) / `GEOXX` (FY-3A/B 250 m)，放在同一個資料夾。時間相接的片段自動接成一筆；
  同一片段同一種檔有多個版本 (`V0`、`V1`) 時用版本號大的。
* 選單依解析度 (250m / 500m / 1km) 分成反射率、亮溫、微光；同一頻道兩種解析度都有時兩種都列。真實色 (MERSI-1/II/III 的 3、2、1 頻道)
  有 250 m 與 1 km 兩種。一次選到不同 MERSI 的資料時，第 2 段起依種類與波長對應 (例如 MERSI-II 的 CH24 對 MERSI-LL 的 CH06)。
* 經緯度：同解析度的定位檔 → (250 m) GEO1K 逐掃描帶內插 → 資料檔內的 tie point (每 5 / 20 點一個)，用到後兩者時畫面會註明。
  以 FY-3H (同時有 GEOQK 與 GEO1K) 比較：GEO1K 內插與 GEOQK 差 33 m (中位數)；tie point 在海面只差 3 m，但**沒有做地形校正**，
  高度 1500 m 以上的山區差 0.4 km (中位數)、2.3 km (99%)。
* 真實色與微光縮放需要的角度取自 GEO1K / GEOHK (250 m 由 1 km 內插)；沒有時 (例如只有 0250M + GEOQK) 太陽角由時間與經緯度計算，
  衛星角由星下點 (tie point 沿掃描方向間距最小處) 與衛星高度推算。FY-3D 1 km 真實色以計算的角度代替 GEO1K 的角度，CREFL 後最多差 1/255。
* 只讀需要的部分：範圍確定後先以 tie point 找出地圖內的掃描帶與行 (範圍外加 0.3 度)，只讀那一塊 (250 m 的整個片段是 8000 x 8192)。
* 反射率：NSMC 的定標反射率 Ref = (k0 + k1 dn + k2 dn²) / 100 (MERSI-RM：k0 + k1 dn)，等於 π L / E0，未除 cos 太陽天頂角；
  單頻道照這個值畫 (灰階 0\~1)。真實色先乘日地距離比平方並做太陽天頂角校正，再做 CREFL (沒有 FY-3 的官方係數：O3 / H2O 借用 MODIS
  相近波段，Rayleigh 光學厚度由等效中心波長計算)。
* 亮溫：輻亮度 → 等效中心波數的 Planck 反演 Te → Tbb = A Te + B (NSMC 文件的公式)。等效中心波長取自檔案 (`Effect_Center_WaveLength`)，
  A、B 取自 `TBB_Trans_Coefficient(_A / _B)`，缺少或不合理時用文件的表格。satpy 用標稱波長與 (Te − B) / A，與這裡差 0.1\~1.4 K
  (FY-3D CH24 差 1.4 K：等效中心波數 933.364 cm⁻¹，標稱 10.8 µm 為 925.9 cm⁻¹)。MERSI-1 的第 5 頻道 (11.25 µm) 照 satpy：
  Slope 誤植為 1 (應為 0.01)，A、B = 1.0047、−0.8549。
* 微光 (MERSI-LL 的 LL，0.5\~0.9 µm，與 VIIRS DNB 相近)：1.ERF Dynamic 2.ERF + 飽和修正 (同 VIIRS DNB；輻亮度 W m⁻² sr⁻¹ 換成
  W cm⁻² sr⁻¹) 3.Linear (π L / E0，白天與晨昏用)。月相以 Meeus 的低精度公式計算 (`satima/po/dnb.py`，不需要 ephem)，
  月亮天頂角取自 GEO1K (沒有時以 90 度計算)。FY-3E 是晨昏軌道，夜間的片段常常跨過晨昏線，ERF 會依太陽天頂角逐點調整。
* MERSI-II 的 250 m 紅外在冷雲區有橫向條紋，是資料本身的條紋 (這裡沒有做去條紋處理)。
* **驗證狀況** (2026/11)：FY-3D (2020 天鵝颱風)、FY-3E (Milton、Melissa、康芮)、FY-3F、FY-3G (Melissa)、FY-3H 的樣本都畫過
  (250 m / 500 m / 1 km 單頻道、真實色三種樣式、微光三種縮放)，海岸線與雲系吻合；反射率與 satpy 逐像素相同。
  **MERSI-1 (FY-3A/B/C) 沒有樣本**：照格式說明與 satpy 寫，只以 FY-3D 資料組出的合成檔 (`tests/fake_fy3.py`) 確認流程走得通。

### 風雲三號 VIRR (VIRR-HDF5)

* FY-3A/B/C 的可見光紅外掃描輻射計，10 個頻道、1.1 km，一個片段 5 分鐘 (1800 條掃描 x 2048 點)。**沒有樣本**：照 NSMC 的
  FY-3A/B L1 Product Format、FY-3C 扫描辐射计 L1 数据格式说明與 satpy `virr_l1b` 寫，只以合成檔 (`tests/fake_fy3.py`) 確認流程走得通。
* 檔案：`FY3X_VIRRX_GBAL_L1_YYYYMMDD_HHmm_1000M_MS.HDF`；FY-3C 另有 `…_GEOXX_MS.HDF` 定位檔，FY-3A/B 的經緯度、角度、時間在資料檔內。
* 反射率 % = DN x k + b (`RefSB_Cal_Coefficients`；FY-3B 檔內的係數有誤，用 satpy 的係數)。紅外：逐掃描線的 `Emissive_Radiance_Scales` /
  `Offsets` 換成輻亮度，再以 `Emissive_Centroid_Wave_Number` (FY-3A/B 拼成 `Emmisive_…`) 做 Planck 反演；`Emissive_BT_Coefficients`
  能判斷出 A、B 的排列時以 Tbb = A Te + B 修正 (排列看不出來就不修正)。
* 產品：單頻道 (CH3–CH5 亮溫，其餘反射率)、真實色 (CH1、CH9、CH7；樣式同 MERSI)。

### FY-1C/1D MVISR

* 檔案：NSMC 的 HRPT 1B，每筆 28400 bytes 的定長紀錄 (big-endian)，格式見國家衛星氣象中心《風雲一號 (02) 批極軌氣象衛星數據格式》§3.1。
  檔名寫的是 AVHRR，儀器其實是 10 頻道的 MVISR。一個檔是一次接收的過境 (約 9\~20 分鐘)，選到時間相接的多個檔時依 `[swath] merge` 合併。
* 範圍確定後先以定位點挑出與地圖相交的掃描線 (範圍外多帶 3 度)，只解碼、內插這些掃描線。
* **定標**：每條掃描線都有 10 個頻道的定標係數。格式說明寫「(2,10)，(1,10) 存放斜率、(2,10) 存放截距」，這是 Fortran 的下標，
  實際存放順序是 斜率1、截距1、斜率2、截距2…。原腳本把前 10 個當斜率、後 10 個當截距，配對全錯，這是原本「沒有好的定標方法」的主因。
  正確配對後的意義與 NOAA pre-KLM 1b 相同：
  - 可見光 / 近紅外 (CH1、CH2、CH6\~CH10)：反照率 (%) = 斜率 / 2^30 × 計數 + 截距 / 2^22；反射率 = 反照率 / 100，未除 cos(太陽天頂角) (同 AVHRR-NAT)。
    零點落在太空計數 (12\~29)。
  - 紅外 (CH3\~CH5)：輻射 (mW/(m² sr cm⁻¹)) = 斜率 / 2^30 × 計數 + 截距 / 2^22，斜率為負，每條掃描線依星上黑體更新。
    亮溫 T\* = c2·ν / ln(1 + c1·ν³ / L)，T = (T\* − A) / B；中心波數 ν 與頻帶修正 A、B 取自 RTTOV 係數檔的 FILTER_FUNCTIONS
    (濾波函數由 NSMC 提供；`rtcoef_fy1_4_mvisr.dat`、`rtcoef_fy1_3_mvisr.dat`)：

    | 頻道 | FY-1D ν (cm⁻¹) | A | B | FY-1C ν (cm⁻¹) | A | B |
    |---|---|---|---|---|---|---|
    | CH3 | 2699.586 | 3.3894 | 0.995275 | 2691.460 | 3.6385 | 0.994675 |
    | CH4 | 925.553 | 0.7552 | 0.997388 | 912.074 | 0.8458 | 0.996996 |
    | CH5 | 850.420 | 0.7725 | 0.997133 | 829.868 | 0.7262 | 0.997266 |

  - 檢驗 (FY-1D 2003\~2006 年 5 個檔)：亮溫約 190\~302 K；分裂窗差 CH4 − CH5 在暖洋面 (CH4 > 290 K) 中位數 1.5\~2.3 K、
    冷雲頂 (CH4 < 215 K) 中位數約 1 K，都在正常範圍。中心波數改用 1/波長 (12.0 µm = 833 cm⁻¹) 時冷雲頂的差約 3.5 K，不合理。
  - 限制：沒有做非線性修正 (格式說明與檔案內都沒有相關係數)。可見光的係數在 2003\~2006 年的檔案中完全相同 (應為發射前係數)，
    沒有反映感測器衰減，反射率的絕對值僅供參考 (畫圖不受影響)。
* **定位**：51 個定位點位於第 25、65、…、2025 像元 (1 起算，同 NOAA LAC 1b)。以衛星天頂角反推的掃描角驗證
  (第 1 點約 −54.0°、間隔 2.16° = 40 像元 × 0.0541°)。原腳本把 51 點平均分布在整條掃描線上，掃描帶邊緣約偏 24 個像元。
  沿掃描以地心角為座標、在地心直角座標線性內插，兩端各 24 個像元外插；留一法估計內部約 0.4 km、邊緣約 1\~4 km
  (定位點本身以 1/128° 量化，約 0.9 km)。日本關東位於掃描帶東緣的夜間紅外影像，海岸線與陸海溫差的交界吻合。
* 經緯度是有號整數；原腳本讀成無號整數，南半球、西半球的掃描線會被略過。
* 各頻道邊緣有幾個像元是配準時補上的 0 或固定值 (CH5/9/10 第 1\~2、CH7 第 1\~4、CH3/CH8 最後 2 個像元)，設為無效。
* 每條掃描線最後一個 4-byte 字依序是 CH9、CH10、0 (實際資料；格式說明寫成 0、CH9、CH10)。資料頭的掃描線數與實際筆數不符，以檔案大小計算。
* **真實色** (頻道選單的 0)：R = CH1 (0.58–0.68 µm)、G = CH9 (0.53–0.58)、B = CH7 (0.43–0.48)，模式同 SGLI：1.RGB、2.CORR、3.WV。
  - 感測器衰減：2003\~2006 年檔案的可見光係數完全相同，2011 年的檔案已更新 (CH1 斜率 0.0893 → 0.1292)。厚冰雲的 TOA 反射率在可見光應接近中性
    (以 CREFL 的正向模式估算，雲頂上方有 200\~400 hPa 的 Rayleigh 時 CH7/CH1 仍在 1.00 ± 1%)，實測 CH7/CH1 卻逐年下降：

    | 日期 | 2003/09 | 2004/10 | 2005/07 | 2005/09\~10 (3 軌) | 2006/04 | 2006/10 | 2011/05 (新係數) |
    |---|---|---|---|---|---|---|---|
    | CH9/CH1 | 1.00 | 0.99 | 0.97 | 0.95 | 0.92 | 0.94 | 0.93 |
    | CH7/CH1 | 0.95 | 0.94 | 0.84 | 0.82\~0.83 | 0.77 | 0.72 | 0.85 |

    直接合成會偏黃，年份越晚越嚴重。因此真實色先乘上**頻道間增益**：以整軌的厚冰雲 (CH4 < −30°C、CH1/cos(θs) > 0.5、θs < 75°、
    衛星天頂角 < 50°) 的 TOA 比值中位數，令 CH9、CH7 與 CH1 一致；同期的三軌彼此相差 < 2%。厚冰雲不足 100 點時 (晨昏)，
    改用同一組定標係數的實測值依日期內插。執行時會印出增益與依據。單頻道輸出不受影響；CH1 本身的絕對衰減無法由此得知。
  - Rayleigh / 臭氧：沒有可見光頻道的光譜響應函數，以格式說明的波段範圍 (方波) 並以太陽光譜加權平均：
    τR = 0.0577 / 0.0945 / 0.2133、aO3 = 0.0912 / 0.0911 / 0.0054 (CH1 / CH9 / CH7)。同樣方法重算 MODIS B1/B3/B4、VIIRS M3/M4/M5/I1 的
    CREFL 係數，τR 誤差 < 4%、臭氧多在 6% 以內。臭氧 0.319 cm-atm，海平面，不做水氣修正。
  - 幾何：檔案內 51 個定位點的太陽天頂角、衛星天頂角、相對方位角，與定位相同以地心角內插。與 pyorbital 的天文計算比對，太陽天頂角相差 < 0.02°；
    相對方位角 = 太陽方位角 − 衛星方位角 (0° 為背向散射，同 CREFL 的約定)。
  - 已知的限制：厚雲校正後略帶米黃 (B/R 約 0.9，CREFL 以整層大氣校正高雲，MODIS 也一樣)；太陽天頂角大時太陽反光偏卡其色
    (CREFL 假設朗伯地表)；2003\~2006 年的晴空海面藍光偏低、海面偏橄欖色 (對 CH7 的定標與 τR 很敏感；
    τR 改為 0.18 時這三個場景的海面正常，但 2011 年的新係數用目前的 τR 已經偏藍，所以不以調整 τR 處理)。
* **驗證狀況** (2026/11)：FY-1D 13 個檔 (2003\~2011)、10 個頻道都可讀，CH4 色表、CH2、真實色 (2003/09 杜鵑、2005/09 龍王颱風、2011/05 黃海) 出圖目視正常。
  FY-1C 沒有樣本 (係數已放入，未實測)。

### NOAA AVHRR/3 (NSMC 格式)

* 檔案：國家衛星氣象中心的 NOAA-15\~19 HRPT 1B (`NA16_AVHRR_HRPT_L1_ORB_MLT_NUL_…L1B`)，每筆 22016 bytes，格式見 NSMC
  《NOAA 系列極軌氣象衛星數據格式》§3.2。與 NOAA KLM 1b 的 16-bit 格式相近，但幾個地方不同：可見光係數的縮放 (斜率 ×10¹⁰、截距 ×10⁷)、
  紅外係數的順序 (二次項、一次項、常數項)、衛星代碼 (NOAA-16/17/18 = 3/11/13)；表頭的輻射換算常數填錯 (NOAA-18 的檔是 NOAA-16 / 17 的值)，不使用。
* 定標：可見光為雙增益的反照率 (交點欄位在 2008 年以前是 0，由兩條直線計算；NOAA-17 CH3A 的斜率2 溢位 int32，由連續條件反推)，
  反射率 = 反照率 / 100。紅外的線性輻射已含太空輻射 Ns (以太空計數約 990 驗證)，CH4 / CH5 再做 NOAA KLM 的非線性修正；
  亮溫 T = (T\* − A) / B，ν、A、B 取自 NOAA KLM User's Guide (與 RTTOV 的 NOAA-18 係數相同)。
* 通道 3A / 3B：掃描線 bit 域的通道 3 旗標在 2008 年以前與 2010 年以後的意義相反，同一檔內也有不一致，改由 3B 定標係數的線性項正負判斷
  (負 = 3B；3A 時該欄位存的是 3A 的反照率係數)，已以計數分布驗證。
* 定標係數的品質：個別掃描線的紅外係數會跳動 (約 1\~4 K)，與 51 條掃描線的移動中位數相差超過門檻時改用中位數。
  NOAA-17 2010/10/28 的紅外係數整檔無效 (AVHRR 故障期間)。
* 資料受損：品質旗標沒有標出來。整條錯位 (CH4 − CH5 不合理的像元 > 10%，或與上下掃描線不連續) 時整條遮蔽，
  連續不超過 2 條的以上下內插補上；單點位元錯誤只遮蔽 CH4 / CH5 中分裂窗差不合理的像元 (避免被當成颱風眼的最高亮溫)；
  可見光的單條線段雜訊以上下平均取代。NOAA-16 2005/09/28 整軌、2005/07/16 北緯 32 度以北是錯位的亂碼，會遮蔽 (範圍內沒有資料)。
* 定位：51 個定位點在第 25\~2025 像元 (NSMC 格式說明)，以地心角內插 (同 MVISR-L1B)。台灣 (掃描角約 34°) 與海南島 (接近掃描帶邊緣) 的
  CH2 影像海岸線吻合。
* **驗證狀況** (2026/11)：NOAA-16 / 17 / 18 共 23 個檔 (2004\~2016) 可讀；暖洋面 CH4 − CH5 約 0.8\~3.5 K。莫蘭蒂 (2016/09/13) CH4、
  尤特 (2013/08/11) CH1、NOAA-17 CH3A 出圖目視正常。NOAA-15、NOAA-19 沒有樣本。

### NOAA AVHRR Level 1b (CLASS、千葉大學)

* 檔案：NOAA Level 1b 的兩種格式，格式說明是 NCEI 的 POD Guide (TIROS-N\~NOAA-14) 與 NOAA KLM User's Guide (NOAA-15 以後)，
  `D:\github\HRPT\doc` 有下載的 PDF。
  - POD：GAC 每筆 3220 bytes (409 像元，資料從第 3 筆起)，LAC/HRPT 14800 bytes (2048 像元)。
  - KLM：GAC 4608、LAC/HRPT/FRAC 15872 bytes (10-bit)。
  - 資料夾中的每個檔依內容判斷：檔案大小與記錄長度、表頭欄位、前置檔頭 (0 / 122 bytes TBM / 512 bytes)；改過檔名也能讀。
  - 衛星以檔內的資料集名稱 (`NSS.HRPT.NN.…`) 為準，其次是表頭的衛星 ID (POD 與 KLM 的編號不同)。
  - 千葉大學的檔 (處理區塊 `B0000000`) 在列表的資料來源顯示為 Chiba。它把 NOAA-18 存成 POD 格式，表頭 ID 7 在 POD 裡是 NOAA-9。
  - 壓縮檔 `.gz` / `.bz2` / `.xz` (例如千葉的 `n1297121720.l1b.bz2`) 不必先解開：列表時只解壓開頭判斷，畫圖時整個解壓進記憶體
    (不在磁碟留下解壓檔；.bz2 解壓 70 MB 約 2\~3 秒)。.bz2 事先不知道解壓後的大小，掃描線數先取表頭的記錄數，讀檔時以實際長度為準。
    內層副檔名在略過清單的不檢查 (例如 HSD 的 `.DAT.bz2`)；同一個檔的壓縮與未壓縮版本都在時只列未壓縮的。
* 頻道：AVHRR/3 同 AVHRR-NSMC (CH3A / CH3B 依掃描線 bit 域切換；KLM 衛星存成 POD 格式時依頻道 3 定標斜率的正負)。
  AVHRR/2 (NOAA-7、9、11、12、13、14) 為 CH1\~CH5；AVHRR/1 (TIROS-N、NOAA-6、8、10) 為 CH1\~CH4。
* 可見光定標：反射率 = 反照率 / 100，未除 cos(太陽天頂角)。
  - KLM：記錄中的業務係數 (雙增益，NOAA 逐次更新)。
  - POD：記錄中的單一斜率 (多半是發射前值；NOAA-14 1996/11 起逐月更新)。
  - KLM 衛星存成 POD 格式 (或 KLM 檔沒有可用的係數)：改用 NOAA STAR 的在軌係數 (見下面 AVHRR-L0 的可見光)，
    沒有時用附錄 D 的發射前雙增益係數。
* 紅外定標：亮溫 T = (T\* − A) / B。
  - KLM：N = a0 + a1·C + a2·C²。記錄的係數已含太空輻射與非線性修正；a2 的縮放在格式版本 <= 2 為 10⁶，>= 3 的 CH4 / CH5 為 10⁷。
  - POD：1b 只是太空與黑體兩點的線性定標，太空點的輻射依衛星與年代不同 (0 或負值；NOAA-9 在 1986\~87 年改過幾次)。
    所以改用 KLM 的模型重算：由遙測的太空、黑體計數求線性位置，黑體點輻射取 1b 係數，再套 Walton 的非線性修正。
    NOAA-14 與指南的二次式完全相同；其他衛星與指南的 Ns = 0 修正表相差約 0.1\~0.4 K。
  - 接收站產品 (KLM 與 POD 格式都是；千葉 NOAA-12 的 1b 係數比 PRT 低 0.3\~0.7 K)、紅外係數整軌固定 (千葉 NOAA-17)、
    以及 KLM 衛星存成 POD 格式 (千葉 NOAA-18 的紅外斜率錯了約 3.5 倍)：依 KLM Guide §7.1.2.4 由 PRT、黑體與太空計數自行定標。以 CLASS 的 NOAA-15/18/19 驗證，與業務係數相差 ±0.05 K 以內。
    PRT 每 5 條掃描線有一條參考讀數，指南寫 0，實際常是 1\~5 (POD 衛星都不是 0)：三個讀數的中位數 < 20 即為參考。
    接收站的資料常有個別讀數的位元錯誤，所以每條取三個讀數的中位數，四顆 PRT 各自去掉離群值、平滑後再平均
    (千葉 NOAA-17 / 18 的黑體溫度原本會跳動數 K，現在整軌平順)。
* 定位：51 個定位點 (LAC/HRPT 第 25\~2025 像元、GAC 第 5\~405 像元)，以地心角內插。定位無效或與前後掃描線不連續的掃描線遮蔽。
  接收站產品 (千葉等) 的 LAC/HRPT 有 TLE 時改以 TLE 重新定位 (同 AVHRR-L0；檔內的定位與海岸線差 4\~11 km)，
  `Satima-PO.toml` 的 `[tle] station_l1b = false` 則用檔內的定位。
  - GAC 像元 n (0 起算) 實際上是 LAC 第 5n\~5n+3 個樣本的平均 (中心 5n+1.5)：與同一軌的 LAC / HRPT 逐位元比對確認
    (NOAA-11、15、19 都一樣)，不是 POD Guide 寫的 5n−2\~5n+1 (1 起算，中心 5n+3.5)。
  - NOAA-15 以後 (KLM 格式) 的 GAC 預設也以 TLE 重新定位 (`[tle] gac`)：CLASS GAC 檔內的定位依指南的位置計算，以海岸線檢驗
    (NOAA-15/18/19 的 2006 與 2013 年 4 軌) 往掃描方向偏約 2 個 LAC 像元，天底 1.5\~2 km、掃描邊緣 4\~9 km。
    以 TLE 定位 (1b 的時間已含 NOAA 的時鐘修正) 時與海岸線的總位移中位數由 1.6\~4.8 km 降到 0.8\~1.3 km，四軌都較準。
  - CLASS LAC 的檔內定位與海岸線差約 0.5\~1 km，不比 TLE 差，照用。
  - NOAA-14 以前 (POD 格式) 的 GAC 用檔內的定位：NOAA-9/10/11 的 5 軌以 TLE 定位時 3 軌較好、1 軌差不多、
    NOAA-11 1994 較差 (3.5 vs 1.6 km)。舊衛星沒有擬合過姿態參數，時間碼也含約 0.5 秒的時鐘誤差。
* 時間：時間碼受損的掃描線 (千葉的檔開頭常見；CLASS 也有個別錯誤，例如日數錯成 19) 改用推算值。
  資料缺口的前後不會被誤判；掃描線序號在缺口處不可靠，不使用。
* 不同來源的合併：同衛星的 LAC、HRPT、FRAC 解析度相同，在列表中一次選取 (例如 `[10,11]`) 就合併成一張
  (GAC 另成一組)。同一次過境的不同來源 (CLASS 的 LAC 與接收站的 HRPT、CLASS 與千葉) 依下列規則合併：
  - 掃描線依時間對齊，再以頻道 4 計數驗證：同一筆資料應幾乎逐位元相同，時間差了整數條掃描線時依計數校正。
  - 每條掃描線選用「無資料與尖峰比例」最低的來源。以重疊段整體最好的來源為主，其他來源明顯較好時才換。
  - 選中的掃描線裡無資料或尖峰的像元，以其他來源同一位置的好值補上。
  - 例：米契 (1998/10/26 NOAA-14) 的 LAC (20:28–20:34) 與 HRPT (20:31–20:45) 重疊 903 條，計數 99.94% 相同；
    合併後涵蓋 1\~58N，HRPT 開頭的條紋由 LAC 取代。人造測試：時間偏移 1 秒可自動對齊，
    主要來源的 300 個尖峰有 287 個由另一來源補回。
* **驗證狀況** (2026/11)：30 個檔全部可讀 (NOAA-9\~19，GAC / LAC / HRPT，CLASS 與千葉)。
  - 暖洋面 CH4 − CH5 為 1.3\~3.4 K，冷雲 0\~1.9 K。
  - 定位與颱風眼位置：海燕 (2013/11/07 GAC)、米契 (1998/10/26 NOAA-14)、尤特 (2013/08/11 千葉 NOAA-18) 的眼與最佳路徑相符，
    海岸線吻合。
  - 接收站資料的位元錯誤雜點 (千葉 NOAA-17 約 10%、NOAA-18 約 2% 的像元分裂窗差不合理；CLASS < 0.1%)
    與過境頭尾的條紋，目前照原值畫出。
  - 沒有樣本：TIROS-N、NOAA-6/7/8/13、MetOp (NOAA 1b)、FRAC。
  - 千葉的 `.l1b.bz2` (1997/12/17 NOAA-12 兩次過境、2014/10/07 NOAA-19)：與解壓後的檔逐項相同 (定位、時間、定標)；
    超級颱風 Paka (1997/12/17 21Z，14.1N 140.7E) 的眼清楚。2014 年的 NOAA-19 約 30% 掃描線無資料、部分區段雜點很多，
    與同一次過境的 L0 逐位元相同，是接收的問題。
  - USGS EarthExplorer 的 AVHRR Orbital Segment (M2M 資料集 `avhrr_orbseg`，1992/04\~1999/09，不只北美)：
    `ao14101797050456_012257.l1b` (NOAA-14 1997/10/17 05:04\~05:37，33 分鐘連續) 為 POD + 122 bytes TBM，可直接讀；
    超級颱風 Ivan (05:21Z，14.5N 130.6E) 完整 (同一軌的日本接收站資料在颱風附近仰角太低而殘缺)。
    列表的資料來源顯示 USGS：檔名為 EarthExplorer 的 Entity ID (`AO` + 14 位數字)，或有 122 bytes TBM 且資料集名稱的站碼為
    `SF` (Sioux Falls；改過檔名也認得)。千葉 = 處理區塊 `B0000000` 等接收站產品 (122 bytes TBM 只在沒有資料集名稱時才算)，其他為 CLASS。

### NOAA AVHRR HRPT 原始框 (Level 0)

* 檔案：接收站直接收錄的 HRPT 小框，每條掃描線一框 (11090 個 10-bit 字，每字存成 16 bits，小端或大端自動判斷)。
  - 未壓縮或 `.xz` / `.gz` / `.bz2`，也可以直接放未壓縮的 `.tar` (列表讀出其中的每個檔，不必先解開)；資料目錄往下兩層的子資料夾也會搜尋。
    同一個檔同時在 `.tar` 與資料夾中時只列一次。
  - 依框同步字辨識，不看檔名。衛星由 ID 字的衛星位址判斷 (AAPP 的對照表，TIROS-N\~NOAA-19；同一位址依年份區分)，
    路徑中的 `noaa18`、`n14` 等字樣優先。
  - 原始框沒有年份：取路徑 (含資料目錄本身的名稱) 中的日期 (`2003-02-04/`、`20130811.063140.noaa18.raw.xz`)，
    沒有時取檔案 (或 tar 成員) 的修改時間，並在畫圖時提醒 (複製或下載的檔，修改時間常是當天)。
  - 千葉大學 CEReS 的 L0 (`20141007163202.n19.l0.bz2`、`n1297121720.gi.bz2`)：每字 16 bits 大端，前面有 240 bytes 的 ANSI 磁帶標籤
    (`vol1` + `hdr1` + `hdr2`，各 80 bytes)，辨識時跳過。年份取自檔名：日期緊接時刻 (`yyyymmddhhmmss`) 與 `n` + 衛星編號 +
    `yymmddhh` 兩種寫法 (只在原本的寫法都對不上時才用，原本能解析的路徑結果不變)；`n12…` 也用來判斷衛星。
    vol1 的第 13\~16 byte 是整個檔的大小，用來推算 .bz2 的框數與結束時間 (與框長對不上時不用)。
  - 樣本：`D:\github\L0` 的三個 tar (2003/02/04 NOAA-14\~17、2013/08/11 與 2013/11/07 NOAA-15/16/18/19，共 42 次過境)。
* TLE：原始框沒有軌道資料，以 TLE (SGP4，需要 `sgp4` 或 `pyorbital` 套件) 推算衛星位置。
  - 讀 `Satima-PO.toml` 的 `[tle] dir` (預設 `tle/`，含子資料夾與 .zip) 與資料目錄中的 `.tle` / `.txt`，取 epoch 最接近觀測的一組；
    相差超過 `[tle] max_age` 天 (預設 5) 時警告。最接近的三組推算的位置相差超過 20 km 時也會警告 (歷史檔偶有互相矛盾的根數)。
  - CelesTrak 歷史檔在 1986/10\~1990/01 夾雜一批第一行二次導數欄寫成非標準 `0+0` 的根數 (TIROS-N、NOAA-6\~11)，
    epoch 晚了 TAI−UTC (23\~25 秒)，推算的位置落後約 150 km。比對同時期前後 3 天內標準格式的根數約 2200 組：
    1986/10\~1989/06 全部如此，1989/07 以後多數已正常、只有少數幾天仍偏。讀取時自動修正 epoch
    (1989/07 以前一律修正；之後與標準格式的根數比對確認偏了才修正)，用到時會提醒。NOAA-9 / NOAA-10 的 CLASS GAC 以海岸線確認：
    修正後與 1b 的定位相差 0.3 秒以內。
  - TLE 不隨程式附：用 `python tools/fetch_spacetrack_tle.py` 從 Space-Track 下載 (免費帳號；帳號密碼放在家目錄的 `.spacetrack`
    (`identity = …`、`password = …` 兩行，或只寫帳號、密碼兩行)，或環境變數 `SPACETRACK_IDENTITY` / `SPACETRACK_PASSWORD`)，
    存到 `tle/spacetrack/` (依 Space-Track 的使用條款不進版控)。預設下載 TIROS-N\~NOAA-19 從發射到停止運作的全部年份
    (約 195 次查詢、10 分鐘)；`--from` / `--to` 或衛星名稱可以只下載一部分，已下載的年份會略過。
    1980\~2004 年也可以用 CelesTrak 的歷史檔 (免帳號，https://celestrak.org/NORAD/archives/ 的 zip 直接放進 `tle/`)。
* 定位：與 AAPP 相同的幾何 (大地天底、掃描面垂直於慣性速度、每像元 25 µs、與 WGS84 橢球求交點)，在 51 個定位點計算後同
  AVHRR-L1B 內插；加上各衛星的 roll、yaw 與步進角 (`avhrr_hrpt.NAV_PARAMS`)。
  - 參數以海岸線擬合：紅外影像 (冬夜陸地比海冷、夏日相反) 與 Satima 的 30 角秒陸海遮罩，分 128×128 的區塊求最吻合的位移，
    再以最小平方解出各衛星的 roll、yaw、步進角 (每次過境另有一個時間差，吸收時鐘與 TLE 的誤差)。
    資料：2003/02/04 與 2013/11/07 日本附近 14 次升降軌過境；殘差 RMS 由 0.9\~3.3 km 降到 0.3\~0.5 km。
  - 結果 (本程式的符號：roll > 0 往第 2048 像元那側)：NOAA-18 roll −0.18°、NOAA-19 yaw +0.33°、NOAA-15 yaw +0.18°、
    NOAA-16 yaw −0.13° 且步進角 0.05396° (AAPP 為 0.053955°)，其他衛星 0.05406\~0.05409° (AAPP 由取樣頻率算出 0.0540865°)；
    各衛星共有約 −0.03° 的 roll。不修正時掃描邊緣差到 5\~10 km。與 NOAA 1b 表頭的固定姿態修正 (NOAA-18 roll 0.15°、
    NOAA-19 yaw 0.25°) 與 AAPP 的預設偏差同量級。NOAA-14 只有 2 次受損的降軌可用 (roll −0.076°、yaw −0.056°)。
    NOAA-12 以千葉 1997/12/17 的 2 次降軌擬合：roll +0.295°、yaw +0.12° (AAPP 記為 roll −4.9 mrad，符號相反)，殘差由 5.8 km
    降到 0.6 km；仍有約 −3\~−3.8 km 的固定沿軌差 (兩次都是降軌，分不出是時鐘還是南北的偏差)。
    沒有擬合的衛星用 AAPP 的步進角與 roll −0.03°。
  - 天底：KLM Guide 與 AAPP 都是橢球法線 (大地天底)。海岸線比對的南北誤差：大地天底約 −1 km，地心天底約 −3.5 km
    (升降軌反號，與時鐘誤差分得開)。另外，2013 年以後的 NOAA 業務定位也吻合大地天底，1998 年的 CLASS 1b 則較接近地心天底。
  - 獨立驗證 (擬合沒有用到的 2013/08/11 過境)：多數區塊的誤差由 1\~5 km 降到 1 km 內。
  - 不做時鐘修正：原始時間碼沒有 NOAA 的時鐘修正，會留下固定的沿軌差。以 2013/11/07 的 CLASS GAC 比對，NOAA-18 快 0.225 秒，
    約沿軌 1.5 km (2013/08/11 的海岸線也顯示約 −1.8 km)；NOAA-19 0.05 秒、NOAA-15 0.003 秒。
  - 千葉 L1B 檔內的定位 (同一次過境) 對海岸線：NOAA-12 沿掃描方向偏 4.5\~6 km，NOAA-19 掃描邊緣偏 8\~11 km (沒有修正 yaw)；
    以 TLE 定位 (含上述參數) 則沿掃描方向在 0.2 km 內。所以 AVHRR-L1B 對接收站的 1b 預設也以 TLE 重新定位 (`[tle] station_l1b`)。
* 時間：同 AVHRR-L1B 修復受損的時間碼。以下的框為無資料：框同步字對不到 4 個、KLM 的 ID 字顯示為測試訊號、
  與前一框重複 (時間碼與小框編號相同；同 AAPP)。
  接收中斷的時段 (例如 2003/02/04 NOAA-17 在 00:59:59\~01:00:14 少了約 90 框) 在圖上是一條無資料帶。
* 讀取時修復 (`Satima-PO.toml` 的 `[hrpt] repair = true`，預設關閉)：只糾錯、不產生估計值 (不用預測值、不內插、不補漏收的掃描)。
  - 時間碼：好的保留；受損的依前後好框的序位與位元差距 (含反相、±3 位元平移的讀法) 推定 (`hrpt_repair.Timing`)，
    跨過漏收的缺口也不錯置 (一般的方法以殘差的中位數內插，缺口附近受損的框會被拉開，缺口看起來比實際窄)；
    判斷不了的框不用。KLM 的測試訊號位元只錯一框時不丟 (看前後 11 框的多數)。
  - 影像 (只處理畫圖用到的掃描線)：被丟掉的框重新對齊、位元錯誤翻回原值；判定錯誤但無法還原的值 (位元修復信心不足、
    重新對齊後仍對不上、尖點與凸點) 設為缺值。方法與驗證同下面的 `tools/repair_hrpt.py --strict`。
  - 費時：2006/10/29 NOAA-15 約 0.06 秒 / 條 (風眼附近 1° 範圍約 50 秒、7°×12° 約 2 分鐘)。
* 接收錯誤的修復 (另外寫出檔案)：`python tools/repair_hrpt.py <原始框> -o <資料夾> [--gac <同一軌的 CLASS GAC>]` 另外寫出修復後的原始框
  (放在 `<資料夾>/<觀測日期>/`，修改時間設為觀測時間)，Satima 照常讀取；原檔不變。
  - 位元錯誤 (單一、兩個位元翻轉，取最大後驗)、被丟掉的框 (整段反相、位元平移後重新對齊)、受損時間碼的序位、
    單一像元尖點與 1\~2 像元凸點 (同組頻道也同向離群的視為真實特徵)。
  - 有 GAC (KLM 10-bit) 時：GAC 是每 3 條掃描取 1 條、每 5 像元前 4 個的平均，與 HRPT 可逐位元對應 (時間差、像元起點、
    取整方式自動比對)；用來當時間錨點、校正群組加總、找出受損的段落，並補漏收的掃描 (GAC 線 + 上下 HRPT 的細節，
    其餘以上下線內插，預設只補與觀測相鄰的掃描)。
  - `--strict`：只糾錯，判定錯誤但無法還原的值設為缺值，不內插、不插入漏收的掃描；`--utc`：時間碼加上 GAC 比對出的時鐘偏差。
  - 驗證 (2006/10/29 NOAA-15，超強颱風西馬隆，CLASS GAC 為真值)：正確的值被改錯的比例 CH1/2/4/5 < 0.01%、CH3B 約 0.05%；
    風眼附近的雜訊帶 (每位元錯誤率最高約 1.4%) 與 GAC 完全吻合由 93.4% 升到 98.8%，差 >= 4 計數由 4.75% 降到 0.05%；
    以真實資料挖 13 條缺口模擬，風眼 CH4 的 RMS 只用上下內插 54、加 GAC 11 計數。一次過境約 5\~8 分鐘。
  - 獨立驗證 (2013/11/07 三次過境，參數未調整；不給 GAC 修復後再與 GAC 比對，NOAA-19 另與全解析度的 CLASS LAC 逐像元比對)：
    乾淨的 NOAA-18/19 誤修率 CH3 約 0.01%、其他 < 0.002% (LAC 逐像元：CH3 0.002\~0.004%、其他 < 0.001%)；
    低仰角錯誤多的 NOAA-15 (約 10% 的 GAC 群組有錯) 修對 55\~85%，誤修率 0.01\~0.07%。
    自動比對出的時鐘偏差 (NOAA-19 −50、NOAA-18 −225、NOAA-15 −3 毫秒) 與上面海岸線、GAC 的結果一致。
  - 尖點與凸點異常多 (> 0.5%) 時印出警告：通常不是接收錯誤 (例如 2003/02/04 NOAA-14 的掃描錯位約 3.6%，一般過境 < 0.1%)，
    修復可能不恰當。
* 定標：
  - 紅外一律由 PRT 黑體溫度、黑體與太空計數自行定標 (同上)。PRT 係數：NOAA-15 以後為 KLM 附錄 D；更早的衛星為 pygac 的值，
    與 AAPP 的 avhcal.txt 相同，以 CLASS 1b 驗證 (NOAA-9/10/11/14)，換算的黑體溫度與 1b 係數在黑體計數處的溫度相差中位數 ±0.012 K 以內。
    NOAA-14 的頻帶修正 (ν、A、B) pygac 與 AAPP 的值不同，換算的亮溫只差 0.01 K 以內。
  - 端對端驗證：2013/11/07 的原始框平均成 GAC 像元 (GAC 像元 n = LAC 樣本 5n\~5n+3，計數相差 0.25) 後與 CLASS GAC 的業務定標比較，
    CH4 亮溫差中位數 NOAA-18 −0.020 K、NOAA-19 −0.033 K、NOAA-15 −0.022 K (第 5\~95 百分位約 ±0.15 K)。
  - 千葉的 L0 與 L1B (同一次過境) 的計數 100% 相同。NOAA-12 的 PRT 係數與 AAPP 的 avhcal.txt 相同 (也與以 CLASS 驗證過的 NOAA-11/14
    同一組)；千葉 1b 係數隱含的黑體溫度比它低 0.3\~0.7 K (亮溫也低約這麼多，例如 Paka 的眼溫 21.9°C，PRT 定標為 23.5°C)，
    所以 AVHRR-L1B 對 POD 格式的接收站產品也改由 PRT 定標，現在 L0 與 L1B 的定位、紅外、可見光都完全相同。
  - 可見光：NOAA-16\~19 用 NOAA STAR 的在軌係數 (F. Wu 以利比亞沙漠做的替代定標，每月一組；AAPP 附的檔，放在
    `conversion_table/AVHRR/`)，取 Center 日期最接近觀測者。涵蓋期間：NOAA-16 2003/05\~2014、NOAA-17 2004/02\~2010、
    NOAA-18 2005/10\~2017、NOAA-19 2009\~2017。早於第一組 120 天以上時，在發射日 (發射前係數) 與第一組之間內插；
    相差超過 400 天時改用發射前係數。差異很大：2013 年 NOAA-18 的 CH2 比發射前高 24.5%、NOAA-16 CH2 高 32%。
    NOAA-15 與更早的衛星沒有 STAR 的係數，用發射前係數 (NOAA-15 以後為附錄 D 的雙增益，更早為 POD Guide 表 3.3.2-1)，反射率會偏低。
  - 3A / 3B：同 AAPP，頻道 3 的太空計數 (10 個樣本中至少 5 個 < 100 為 3A、> 900 為 3B) 且與 ID 字的 bit 0 (1 = 3A) 一致，
    不一致或無法判斷的掃描線以前後內插，再取 11 條的中位數。
* AAPP 8.15 的對照 (程式碼在 `D:\github\L0\AAPP_8.15.tgz`)：上述的大地天底、步進角、位址表、重複框、3A/3B、STAR 係數都取自 AAPP。
  AAPP 沒有處理 AVHRR 掃描馬達抖動造成的錯位與重複片段 (下一點)，也只用 TLE 的時間與標稱的 1/6 秒推算各條掃描線。
* **資料本身的損壞** (2026/11 樣本)：2003/02/04 的 NOAA-14 約 22% 像元、NOAA-15/16 約 2\~4% 是錯位或重複的片段
  (同一段數值原封不動地出現在相鄰幾框且位置逐框漂移，呈階梯狀條帶)；NOAA-17 與 2013 年的檔 < 0.5% (2013 年的 NOAA-15 約 3%)。
  型態符合 AVHRR 掃描馬達抖動時 MIRP 重送舊的掃描線，不是解碼的問題；目前照原值畫出，颱風眼溫度也可能被這些值拉高。

### Aqua / Terra MODIS Level 0 (MODIS-L0)

* 用途：官方 L1 有缺漏、但 L0 還在的時段 (例如 2009/11/25 14:25\~16:20Z 沒有 MYD01/02/03，C6.1 與 C7 都缺；Nida 巔峰時的夜間軌道正好在內)。
* 檔案：LAADS `allData/61/MYD00F/` (Aqua，2002 起)、`MOD00F/` (Terra，2000 起) 的 `M?D00F.AYYYYDDD.HHMM.*.001.PDS.bz2`
  (近年為 `.xz`；需 Earthdata 帳號)；同名的 `.000` 是構造記錄，不需要。依封包內容辨識 (APID 64)，衛星依檔名 (`MOD` / `P042` 開頭為
  Terra，其他為 Aqua)，接收站的 PDS 也可以。
  時間相近的 granule 會接成一段 (中間缺的標示「缺 N」)。
* 產品：熱紅外 B20\~B36 (B26 除外，日夜)；反射 B1\~B19 (含 13lo/13hi、14lo/14hi) 與 B26 (白天)，ρ·cosθs，飽和與超過縮放上限的像元畫成最亮
  (MODIS-L1B 讀官方檔也一樣)。選單版面同靜止衛星 (依類型分組、名稱 / 波長 / 解析度 / 用途對齊)，編號就是 MODIS 波段號，
  13、14 輸入 `13lo`、`14hi` 等 (只打 13、14 = lo)。
  真實色 (選單 0，250 m，模式同 MODIS-L1B：RGB / CORR / WV)：B1 (250 m)、B4、B3 (500 m) + 太陽天頂角校正 + CREFL + B1 比值銳化；
  所需的太陽角度 (pyorbital)、衛星天頂角與方位角 (由衛星位置與地面點)、地形高度 (地形檔) 都自己算，與 MYD03 差 < 0.02°、地形 9 m。
  換上官方經緯度與角度時與 MODIS-L1B 讀官方檔的真實色 98% 像素相同 (最大差 1 灰階)；用 L0 自己的定位時 2026 年呂宋 81% 相同、92% 差 ≤ 2。
  只定標地圖範圍內的掃描 (先算 1 km 定位再決定範圍)，三個 granule 接成一段時也只處理需要的部分。
* 下載：`python tools/fetch_laads.py -o <資料夾> <檔名或萬用字元> ...` 從 LAADS 下載 L0 / L1B / MYD03 (C6.1 與 C7)；需要 Earthdata token
  (https://urs.earthdata.nasa.gov -> Generate Token，存在家目錄的 `.earthdata_token` 或環境變數 `EARTHDATA_TOKEN`，不會印出)；
  `--list` 只列出檔案與大小 (不需要 token)。
* 需要的表 (`conversion_table/MODIS/`，`*.hdf`、`*.nc`、`dem/` 不進版控)：
  - 定標查找表 `MYD02_*` (Aqua)、`MOD02_*` (Terra) `_LUTs.V*`：`python tools/fetch_modis_luts.py` 一次下載兩顆衛星的三種 (免帳號；
    `--sat terra` 只抓 Terra)，舊版本保留；OB.DAAC 的 Terra 查找表檔名沒有 `_OC`，存檔時會補上。`Satima-PO.toml` 的 `[modis] lut`
    選用哪一種 (兩顆衛星共用這個設定)：
    | `lut` | 來源 | 對應 | 大小 |
    |---|---|---|---|
    | `"C6.1"` (預設) | MCST `V6.2.*.hdf` | LAADS 的 061 L1B | 18 MB |
    | `"C7"` | MCST `V7.*.nc` | LAADS 的 007 L1B (2025 年起的正式版本) | 55 MB |
    | `"OC"` | OB.DAAC `V6.2.1.*_OC*.hdf` | OCSSW `l1bgen_modisa` (海洋水色用) | 16 MB |
    也可寫完整版本號 (例如 `"6.2.3.57"`)。MCST 網站只保留最新版，官方檔當初用的版本 (例如 2018 年的 R436) 已下載不到，
    但 2009 年的係數在新版中沒有改動 (逐像元一致)。`OC` 的 B1\~B4 RVS 與偵測器係數、各波段 m1 和官方 L1B 差 0.2\~4%。
  - `aqua_view_table.npz`、`terra_view_table.npz`：定位用的視線表 (衛星本體座標、名目姿態) 與全球 1° 大地水準面，隨程式附；
    以 `tools/build_modis_view_table.py` 由官方 MYD03 (Aqua：2006、2009 x2、2026 x2) / MOD03 (Terra：2009 x2) 建立。
  - 地形檔 (選用) `dem/dem30ARC_*.hdf`：官方 MODIS 定位用的 SDP Toolkit 30″ 地形 (高程相對大地水準面)。
    `python tools/fetch_modis_dem.py` 預設下載 `E60N90` (60°E\~180°、0\~90°N：東亞與西北太平洋，194 MB)；`--list` 列出 6 塊 (共 654 MB)。
    `[modis] terrain = false` 可關閉地形修正。
  - TLE：同 AVHRR-L0，Aqua / Terra 要指定名稱：`python tools/fetch_spacetrack_tle.py AQUA TERRA --from 2009 --to 2009`。
* 解封包與定標：移植 NASA OCSSW (V2026.6) 的 MODIS L1A (`l1agen_modis`) 與 L1B (Aqua `l1bgen_modisa`、Terra `l1bgen_modist`，C6.1)。
  兩顆衛星的封包與遙測格式相同；Terra 的差別：工程係數 (PFM：黑體熱敏電阻、焦平面、鏡面 / 腔體 / 儀器溫度)、B32\~B36 的 PC 串音
  (減去同一偵測器 B31 的 dn × 係數，B31 錯開 PC_XT 指定的 frame)、SWIR 漏光修正用 B28 (Aqua 用 B25，依查找表)。
  - 熱紅外：黑體 12 顆熱敏電阻、掃描鏡、腔體、儀器溫度由 L0 的工程封包解出；b1 每次掃描由黑體求得，對同鏡面前後 40 次掃描平均
    (資料目錄中有前後相鄰的 granule 時也會用，同官方)；a0、a2、RVS、ε、RSR 與死偵測器取自 LUT；月亮進入太空視窗時改用最低 N 個
    frame 的平均 (月亮位置用低精度星曆，與 MYD03 的 Moon Vector 差 0.03\~0.04°)。亮溫換算與 MODIS-L1B 相同 (OCSSW 的 tcs/tci)。
  - 熱紅外電子串音 (MCST L1B 6.2.3 起)：B27\~B30 (PV LWIR) 的 EV 與黑體 dn 扣掉其他波段各偵測器 dn 的二次式
    (演算法同 OCSSW 的 Terra L1B；C6.1 查找表從 2022 年起才有非 0 係數，C7 全期都有)；C7 另有 MWIR 串音，接收的偵測器依查找表：
    Aqua 為 B20、B22\~B25 的第 1 個偵測器各收一個波段的一個偵測器；Terra 為 B22 第 8、B23 第 1 與第 10 個偵測器收 B20、B23\~B26 的
    全部偵測器，B24 第 1 個收 B26 第 10 個。EV 的發送 frame 有波段間的錯位：PV LWIR (B27\~B30) -5、-8、-11、-14 (同 Terra)，
    MWIR (B20\~B26) 2、0、7、9、-10、-12、-7 (以官方 C7 擬合：Terra 2009/11/25 00:50 的 4 個接收偵測器，Aqua 2009 與 2026 同樣成立；
    舊值 0、0、5、7、-10、-14、-7 是逐一調整時卡在局部最小，Aqua 的 B25 差 1.2 個間距)。錯位後超出 1354 frame 的發送值：Aqua 的 C6.1
    (6.2.3 版) 與兩顆衛星的 C7 用該側最邊 3 個 frame 的平均 (由 Terra C7 的官方輻射反推：頭尾的發送值為同一值，與錯位幾個 frame
    無關；PV LWIR、MWIR、PC 串音都適用)，Terra 的 C6.1 (6.2.2 版，同 OCSSW `l1bgen_modist`) 不修正。Aqua 搭配 `OC` 查找表時不做
    這兩項串音 (OCSSW `l1bgen_modisa` 沒有)。
  - 反射：ρ·cosθs = m0 + dn*·m1·d²，含儀器與焦平面溫度修正、時間相依的 m1 與 RVS、B5\~B7 與 B26 的 band 25 漏光修正、
    B26 的 B5 串音修正 (在 L1B 的 scaled integer 上扣 B5 聚合到 1 km 的值)；L1B 的填值規則 (飽和、超過/低於縮放範圍、
    死偵測器、死子取樣) 全部照做。只有白天的掃描有值。
* 定位：TLE (SGP4) + 視線表，與「WGS84 橢球 + 大地水準面」求交點；有地形檔時沿視線由高往低找與地形的第一個交點
  (同官方 `GEO_terrain_correct`)。Aqua 的 L0 沒有星曆與姿態 (S/C 輔助資料欄位全是 0)，姿態假設為名目值。
  TLE 相對官方星曆沿軌落後：Aqua 約 0.07\~0.2 秒 (預設補 0.15 秒)、Terra 2009/11/25 兩軌為 0.035、0.135 秒 (預設 0.085 秒)；
  資料目錄中有同一軌 (前後 60 分鐘) 的官方 M?D03 (C6.1 或 C7) 時，改用它的星曆求偏移。
  沿軌之外，TLE 還有徑向、跨軌約 0.1\~0.2 km 的誤差，同一個 5 分鐘 granule 內就會變動 0.1 km，借鄰近 granule 的 MYD03 修正並不可靠，
  所以只校正沿軌時間。
  - 視線表留一交叉驗證 (4 個 granule 建表、第 5 個驗證)：用官方星曆與姿態時海面平均 14\~49 m、地形修正後高山 (>1500 m) 19\~63 m；
    用 TLE 時 2009 年海面約 0.15\~0.19 km、2026 年 0.04 km；2006 年高山區 1.17 km → 0.14 km (地形修正)。
    Terra (兩個 granule 互相驗證)：官方星曆時海面 0.03 km；TLE 時 0.15\~0.23 km。
* 驗證 (`python tests/validate_modis_l0.py <MYD00F> <官方檔資料夾> [--bands ...] [--lut C6.1|C7|OC]`；`--lut C7` 時對照 C7 的 `.007.nc`；
  L0 與官方 granule 的掃描依時間對齊)：
  - C6.1 (2009/11/25 16:25 夜間、03:55 白天)：封包 checksum 全對、EV 時間與鏡面與 MYD03 相同；熱紅外 16 個波段亮溫差 RMS ≤ 0.005 K
    (B21 為官方整數化的間距)；反射 22 個波段與官方的差 RMS 0.29 個整數化間距 (= 只有四捨五入)，**填值代碼 100% 相同**；
    以 Satima 出圖並換上官方經緯度時，與 MODIS-L1B 讀官方檔的圖 99.7\~100% 像素相同。
  - C7 (同上兩個 granule)：反射 22 個波段同樣只差四捨五入。C7 的 dn** 上限改為 dn_star_Max / (RVS 最小值) (由官方檔的 scale / offset
    反推，誤差 < 3e-7)，所以縮放範圍、飽和 / 超上限的判定與 C6.1 不同；剛好卡在飽和門檻的像元 (每波段 0\~100 個，< 0.0005%) 判定與官方
    不完全相同。熱紅外 RMS ≤ 0.006 K (加入 MWIR 串音後 B20 由 0.041 降到 0.0035 K；修正 MWIR 錯位後 B25 由 1.2 降到 0.29 個間距)。
  - 2026/02/12 06:45 (C6.1 與 C7)：熱紅外 ≤ 0.007 K (B27、B30 原本 0.02\~0.03 K，改為頭尾用最邊 3 個 frame 的平均後
    C7 0.004、0.005 K，C6.1 0.004、0.007 K)。
    反射差 0.4\~3 個整數化間距：官方檔是當時用 2 月初的查找表即時處理的，MCST 之後又更新了那段時間的 m1 / RVS，舊版查找表已無法下載。
    定位用 MYD03 校正 TLE 後海面 0.042 km、陸地 (含台灣山區、地形修正) 0.036 km。
  - Terra C6.1 (2009/11/25 13:15 夜間、00:50 白天；查找表 V6.2.2.135)：反射 22 個波段 RMS 0.289 個間距、填值代碼 100% 相同
    (B28 的 SWIR 漏光修正、B26 串音都對)；熱紅外 B20\~B36 的中間掃描都只差四捨五入 (PC 串音後 B33 由 37 降到 0.29 個間距、
    B34 由 100 降到 0.29)。Nida 13:19Z 的眼溫 L0 22.580 °C、官方 22.581 °C，band 31 圖 99% 像素相同。
  - Terra C7 (同上兩個 granule；查找表 V7.0.20.20)：反射 22 個波段只差四捨五入、填值代碼 100% 相同；熱紅外 B20\~B36 中間 50 次
    掃描全部 0.289 個間距 (只差四捨五入，含 MWIR、PC 串音與掃描頭尾的 frame)，L0 與官方的有效像元完全一致。以 K 計時夜間
    B20\~B23 為 0.14\~0.25 K (C6.1 也一樣)：颱風冷雲頂的 3.7\~4.5 µm 輻射很小，一個整數化間距換成溫度就很大，不是定標差異。

### ADEOS-II GLI (GLI-L1B)

* 2003/09/13 第 352 軌的 Isabel 颶風 (1 km 兩個場景、250 m 一個場景) 驗證；樣本在 `D:\github\ADEOS-2`。
* 資料值：低 13 位元為 DN，0xC000 為缺值，最高位元為飽和。雙增益頻道 (ch4、5、7、8) 依 DN >= 4096 判斷高增益
  (L = (DN − 4096) × gsys[高])，否則為一般增益 (L = DN × gsys[一般])；解碼方式取自 JAXA 的範例程式 glismap_v24.f。
  這個場景約 60% 的像元 (海面) 為高增益，雲為一般增益，雲頂反射率 0.95\~0.98。
* 只有高增益的海色頻道 (2、3、6、9\~12、14、16、18) 雲上幾乎全部飽和 (60\~98%)，不列出。
  250 m 的 ch22 (0.66 µm) 在反射率約 0.3 就飽和 (這個場景 20% 的像元)，單頻道畫成最亮，
  真實色以同一像元未飽和頻道的最大值代替 (雲保持白色；雲的右緣仍有細的青色拖影，是偵測器飽和後恢復較慢)。
* 反射率 = π L d² / F0，F0 為 GLI 校正小組以頻譜響應加權 Thuillier 2002 的值 (gli_f0.html)。
* 亮溫：JAXA 的對照表 gli_t2rfl_ABmean.dat 擬合成 T = A + B·T*(λ)，200 K 以上誤差 < 0.01 K。
  JAXA EORC 網站維護中，這些檔案取自 Internet Archive (suzaku.eorc.jaxa.jp/GLI/cal/res/ 的 2004\~2005 年存檔)；
  若改用矩形頻帶近似會差 0.2\~0.7 K。Isabel 眼溫 (10.8 µm) 19.0 °C。
* 定位：區塊點 (每 12 個像元 / 列) 的雙線性內插 (檔內的仿射係數即區塊四角的雙線性)。與同時觀測的 AMSR 比對，
  眼心在東西方向相差 0.7\~2 km (AMSR 修正後)。

### TRMM VIRS (VIRS-L1B)

* 2006/10/29 第 51018 軌 (Cimaron) 的 V7 (HDF4)、V07A (HDF5)、V08A (netCDF-4) 三種檔驗證；樣本在 `D:\github\TRMM`。
* V07 / V08 直接取用 Tb 與 reflectance (reflectance 已除 cos(太陽天頂角)，乘回成與 AVHRR 等相同的定義)。
* V7 只有輻亮度：與 V07A 的輻亮度完全相同 (比值 1.00000)，所以用 V07A 檔內輻亮度與 Tb 的關係擬合
  T = A + B·T*(λ) (CH3 0.003 K、CH4 / CH5 0.0002 K)，反射率用 π / E0 係數 (與 V07A 相差約 1e-5)。
  兩種格式的 Cimaron 眼溫都是 24.52 °C；定位相差約 0.4 km (V07 更新了定位)。

## 真實色校正檢查

| | 太陽天頂角校正 | Rayleigh (CREFL) | O3 | H2O | 地形高度 | 銳化 | 增強 |
|---|---|---|---|---|---|---|---|
| VIIRS | SDR 已內含 | ✔ | 氣候值 | ✔ | ✔ GMTCO Height | I1 比值銳化 | Simple(sRGB) / WorldView / CIRA |
| MODIS | ✔ (88° 起漸減) | ✔ | 氣候值 | ✔ | ✔ MOD03 Height | B1 比值銳化 | CIRA / WorldView |
| METimage | ✔ | ✔ (ISRF 加權 τ) | 氣候值 | ✔ | — 海平面 | — | CIRA / WorldView |
| OLCI | ✔ | ✔ (含海平面氣壓) | ECMWF | — | ✔ altitude | unsharp mask | CIRA (白點正規化) / WorldView |
| SGLI | ✔ | ✔ (JAXA ATBD 的 τR) | 氣候值 300 DU (JAXA Koz) | — | — 海平面 | — (皆 250 m) | CIRA / WorldView |
| MVISR | ✔ | ✔ (波段範圍估算的 τR) | 氣候值 0.319 cm-atm | — | — 海平面 | — | CIRA / WorldView；另有厚冰雲的頻道間增益 |

SGLI 真實色採 JAXA 的 L1B RGB 組合 R = VN08、G = VN05、B = VN03。VN08 / VN05 在亮雲上會飽和 (約 0.49 / 0.67)，飽和像元以
VN11 (868.5 nm 低增益) 補值，避免雲偏青色；此補值為 Satima 的處理，非 JAXA 官方作法。

CREFL 的 `chand`、`csalbr`、合成公式、太陽天頂角校正與增強曲線四支腳本原本各自複製一份，數學上完全相同，已集中到
`satima/po/truecolor.py`。已用相同輸入比對原腳本與新版，結果一致 (差異在 1e-6 以內)。各衛星特有的係數、水氣公式、
地形修正、銳化方式與增強微調仍留在各自的腳本。

## 修正的原腳本錯誤 (Satima-PO 時期)

- VIIRS：頻道名稱 `M10` 會被讀成 `M1`；M8–M11、I3 被當成亮溫而讀不到資料；I4、M12–M14、M16 沒有色表選單 (會當掉)；單頻道的資料列與經緯度列分別去除填充列，兩者列數可能不一致
- AVHRR-NAT：可見光頻道會發生 NameError；CH3A/3B 的輻射值縮放應為 1e4；CH3B 中心波數的縮放應為 1e2 (原本 CH3B 亮溫約為 -212°C，整張圖空白)；未依掃描線區分 3A/3B；VEADR 筆數、dummy MDR 寫死；每條掃描線都 print 一次輻射值
- AVHRR-NAT / AVHRR-NC：亮溫的頻帶修正公式反了。官方 (AVHRR L1B Product Guide §6.3.4) 為 T = A + B·T\*，原本寫成 (T\* − A)/B，亮溫偏高：CH3B 約 1.5–2.5 K、CH4 約 0.1–0.5 K、CH5 約 0–0.35 K，雲頂愈冷差愈多。已用 AVHRR/3 光譜響應函數積分驗證 (以 SRF 擬合出的 A、B 與檔案中的係數一致，官方公式誤差 < 0.003 K)
- METimage：頻道 11 (2.25 µm 反射率) 會出現色表選單並輸出 13 張相同的圖；選單最後一個頻道誤印為 18；tar 分支缺少 import
- SLSTR：可見光由 πL/1500 的近似改為 πL/(F0·cosθs) (F0 依偵測器取自產品，θs 由 tie-point 網格內插，已用天文計算驗證)；舊版產品才補乘 ESA 替代校正係數 (新版已內含)；移除會把暗海面畫成白色的處理；兩種 dpi 的檔名頻道格式不一致 (B8 / B08)
- SGLI：缺值 (Error_DN) 被當成最大值 (掃描範圍外約 14% 畫成亮灰色)；SW01–SW04 誤用熱紅外亮溫轉換表；1 km 頻道 (SW01/02/04) 定位錯誤；經緯度改為直角座標樣條內插 (誤差約原本的 1/14、快約 10 倍)
- 中心時間 (MODIS 以外的 7 支)：原本以檔案起訖時間依裁切範圍的中間列線性推算，改為取最接近中心點的像元的實際觀測時間 (MODIS 原本的作法)，各格式的時間尺度 (TAI / GPS / UTC) 統一換成 UTC (`satima/po/obstime.py`)。實測舊作法：裁切範圍被檔案邊界截斷時差 24 s (VIIRS)；整軌 NAT 檔在高緯度頭尾重疊時差 50 分鐘；SLSTR 錐狀掃描邊緣差 50 s
- 共用：色表選單 `10.NHC` 應為 `10.AVN`；選檔範圍檢查用的是檔名長度 `len(h5f)`；裁切範圍少一列一行；範圍內沒有資料時會當掉；`eval(input())` 改為安全的 `ast.literal_eval`
- MVISR (`SatimaV3-FY1D-NSMC.py`，2026/11 加入時)：定標係數的斜率 / 截距配對錯誤；可見光把反照率當成輻射再除以假設的太陽輻照度；
  亮溫的中心波數用 1/波長、沒有頻帶修正；定位點的像元位置錯誤 (邊緣偏約 24 像元)；經緯度讀成無號整數 (南半球、西半球的掃描線被略過)；
  資料頭的結束時間欄位型態錯誤；以資料頭的掃描線數決定讀幾筆 (與實際筆數不符)；每次都印出整個資料陣列
- AVHRR-NSMC (`SatimaV3-NOAA-NSMC_accnumpy.py`，2026/11 加入時)：亮溫的頻帶修正寫成 T = A + B·T\* (NOAA KLM 為 (T\* − A) / B；NOAA-18 CH4
  在 200 K 偏高約 0.3 K、CH3B 在 300 K 偏高約 1.6 K)；可見光把反照率乘 100π / F 再除 100，反射率放大約 2.4 倍 (反照率 41% 以上就飽和)；
  選單有通道 3 但選了會中斷；定位點平均分布在 0\~2047 像元 (應為 25\~2025)，且使用 scipy 1.14 已移除的 interp2d；QC 以第 2 / 98 百分位剔除係數
  (只套用在 CH1、CH4，每個檔固定改掉 4% 的掃描線)；掃描線時間都用第一條的日期；範圍內沒有資料時會中斷。
  可見光係數多除的 1000 / 10、紅外係數的順序、非線性修正都是對的 (NSMC 格式與 NOAA KLM 不同)

## 新增衛星

在 `sensors/po/` 放一支 `<感測器>-<格式>.py`，結構照其他腳本：單一檔案類別命名為 `<感測器>File`、讀取器命名為
`<感測器>Reader` (例如 `AvhrrFile` / `AvhrrReader`)。

```python
from satima.core.colormaps import ask_colormaps
from satima.core.i18n import tr
from satima.po import SatReader, ui

class XxxFile:                    # 單一檔案
    def __init__(self, fullname):
        self.fullname, self.satellite = fullname, 'XXX'
        self.time = ...           # 起始時間 (UTC datetime)
        self.end = ...            # 結束時間；檔名沒有的話不設 (或在讀取器設 GRANULE_SECONDS = 標稱長度)
    def extract(self, band): ...  # 反射率 0–1 / 亮溫 °C
    def geocoord(self): ...       # lats, lons (與資料同大小)
    def row_times(self, nrows):   # 每一列的觀測時間 (UTC datetime64，換算見 satima/po/obstime.py)；
        ...                       # 檔案沒有逐列時間時可用 obstime.linear(start, end, nrows)

class XxxReader(SatReader):       # 讀取器
    NAME = 'XXX-FMT'
    SENSOR = 'XXX'
    DESCRIPTION = '中文說明'
    DESCRIPTION_EN = 'English description'
    PATTERNS = ('XXX_*.h5',)
    SOURCE = 'XXX'                # 資料列表的來源欄

    def make_file(self, name):
        return XxxFile(name)
    def select_band(self):
        self.band = ui.ask_int(tr('輸入頻道：', 'Input the band: '), (1, 2))
    def select_variants(self):    # 紅外線回傳色表列表，其餘 [None]
        return ask_colormaps(self.cfg, 'ir') if self.band == 2 else [None]
    def prepare(self):            # self.files = 這一段的檔案 (依時間排序)；多個時沿軌串接 (self.concat)
        f = self.files[0]
        data = f.extract(self.band)
        lats, lons = f.geocoord()
        if self.slice_swath(lats, lons) is None:    # 設定 self.lats / self.lons / self.box
            return False
        self.data = self.crop(data)
        self.time = self.center_time(f.row_times(lats.shape[0]))   # 最接近中心點的像元的觀測時間
        return True
    def plot(self, canvas, variant):
        if variant is None:
            canvas.mesh(self.lons, self.lats, self.data, cmap='gray', vmin=0., vmax=1.)
            cm = ''
        else:
            cm = canvas.bt_mesh(self.lons, self.lats, self.data, variant)
        return dict(band='B%02d' % self.band, colorbar=cm)

READER = XxxReader
```

* 資料列表、接續判定、選資料、投影與範圍、色表選單、海岸線、標註、檔名、存檔都由主流程處理，不需要另外寫。
* `canvas.mesh()` / `bt_mesh()` / `rgb()` 只是把這次要畫的資料交給畫布；取樣在主流程決定圖片大小之後才做，
  所以 `plot()` 每個色表 / 樣式只會被呼叫一次。
* `plot()` 回傳的 `band`、`colorbar` 會填入檔名與圖下方的標註。
* 一個波段一個檔的格式 (像 VIIRS) 要覆寫 `segments()` 把檔案整理成片段、覆寫 `begin()` 依所選的頻道挑檔，寫法見 `sensors/po/VIIRS-HDF5.py`。
* 只能一次讀一個檔的格式設 `MULTI_FILE = False`。
* 一支讀取器讀多種儀器時 (像 MERSI-HDF5 的 MERSI-II / MERSI-LL / …)，在 `Segment.extra['sensor']` 放儀器名稱 (或覆寫 `sensor_label()`)，列表的儀器欄、圖說與檔名的 `{sensor}` 就會用它。
