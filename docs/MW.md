# Satima：微波 (MW)

> 這份是 **MW (微波輻射計)** 的詳細說明，內容來自原本的 Satima-MW。整合版的執行方式、資料列表、設定檔分層
> (`Satima.toml` + `Satima-MW.toml`)、介面語言、圖片模式 (native / dpi) 與極軌的接續判定請看 [README.md](../README.md)。
> 以下提到的設定，共同的幾節 (`[general]`、`[map]`、`[coastline]`、`[image]`、`[title]`、`[annotation]`、`[output]`…)
> 寫在 `Satima.toml`，MW 才有的寫在 `Satima-MW.toml`；任何一節都可以在 `Satima-MW.toml` 覆寫。
> 文中「原始解析度」的行為指 `[image] mode = "native"`；`mode = "dpi"` 時圖片大小改由 dpi 決定，取樣方式不變。


被動微波輻射計的亮溫影像：各頻道亮溫、PCT (極化修正亮溫)、37 與 85\~91 GHz 的 RGB 合成，NRL 與 RAMMB 兩種風格 (RAMMB 的 85\~92 GHz 是單頻道配色階)。
架構比照 Satima-GEO (設定檔、選單、地圖、存檔都相同)，差別在資料是極軌的「掃描帶」，取樣 (內插) 的核心重寫。

支援的資料：

| 層級 | 來源 | 儀器 |
|---|---|---|
| L1C | NASA PPS | GPM 星座所有輻射計：GMI、AMSR2、AMSR3、SSMIS、WSF-M MWI、MHS、ATMS… (同一種格式) |
| L1B | JAXA G-Portal | AMSR2 (GCOM-W1)、AMSR3 (GOSAT-GW)、GMI (GPM) |
| L1B | NOAA CLASS | SSMIS SDR / TDR (F16\~F19)、SSM/I SDR / TDR (F10\~F15) |
| L1 | NSMC | MWRI (FY-3A\~D)、MWRI-II (FY-3F/H)、MWRI-RM (FY-3G) |
| L1c | NSMC | MWRI 軌道 L1c (FY-3D 數據同化支撐產品，二進位) |

## 執行

```
python Satima.py                   # 搜尋設定檔中 data_dir 的資料 
python Satima.py -d D:\data\mw     # 指定資料目錄
python Satima.py -f PPS-L1C        # 只找某個格式
python Satima.py -o D:\png         # 指定輸出目錄
python Satima.py --list            # 列出可用格式
```

流程：選資料 (可多筆) → 地圖投影 (Enter = MERC) → 地圖範圍 (南 北 西 東) → 產品 (可複選) → 色表 →
圖片寬度 (Enter = 原始取樣間距；`x3` = 3 倍；或直接輸入像素數)。

```
 1   GCOM-W1    AMSR2   L1C   2025/09/22 04:36-06:15Z   PPS   10 ch
 2   GOSAT-GW   AMSR3   L1C   2026/10/20 03:35-05:13Z   PPS   15 ch
輸入資料編號 (多筆可用 (3,5) 或 [1,3,5])：1
輸入投影編號 (Enter = MERC)：
地圖範圍 (南 北 西 東)：14 26 116 128
Products:
  Brightness temperature
     1.10.65V   2.10.65H   3.18.7V   4.18.7H   5.23.8V   6.23.8H   7.36.5V   8.36.5H   9.89V   10.89H
  PCT (polarization-corrected)
    11.PCT10.65   12.PCT18.7   13.PCT36.5   14.PCT89
  RGB
    15.NRL-37     16.RAMMB-37   17.NRL-89
輸入產品編號 (可複選，例如 13 17)：10 14 15 17
89H colormaps: 0.ALL 1.GRAY 2.NRL 3.NRL2 4.RAMMB 5.MWNRL
```

* 列表各欄：衛星、儀器、格式 (L1C / L1B / SDR / TDR…)、時間、**資料來源** (PPS、JAXA、CLASS、NSMC、EUMETSAT)、頻道數、
  備註 (多個檔自動接成一筆時的檔數，例如 ATMS 的 `21 檔`；中間有缺檔時 `19 檔 (缺 2)`)。
* **地圖範圍的輸入方式** (`[map] range_input`)：`"bounds"` (預設) 輸入「南 北 西 東」；`"center"` 同 Satima-PO，先輸入中心
  「緯度 經度」，再輸入範圍 (中心往外的緯度、經度各幾度；只輸入一個數字 = 兩者相同)，例如中心 `20 122`、範圍 `6` 就是 14\~26N、116\~128E。
  不論設哪一種，輸入 4 個數字都當成 南 北 西 東、輸入 2 個數字都當成中心，所以兩種可以隨時混用。
* 一個檔案是一段軌道 (整圈或半圈)，要自己知道哪一筆通過想看的地方；沒通過時會印 `[略過] 掃描帶沒有通過這個地圖範圍`。
* 圖片下方標註與檔名的時間是**掃描帶通過地圖範圍的時間** (範圍內各像素掃描時間的中位數)，不是檔案的起始時間。
* 選多筆時每筆各畫一張；產品依第一筆的選單選擇，其他筆依名稱 (89V、PCT89、NRL-37…) 對應，沒有的略過。
* 全球或整個洋區的大圖，`[map] resolution` 建議改 `"l"` (basemap 讀 `i` 以上的全球海岸線要數十秒)。

設定在 `Satima.toml` (共同) 與 `Satima-MW.toml` (MW 才有的與要覆寫的；UTF-8，可寫中文)；沒寫的項目用 `satima/core/config.py` 與 `satima/mw/config.py` 的預設值。
目錄 (`data_dir`、`output_dir`、`colormap_dir`) 可寫絕對或相對路徑；相對路徑以 Satima.py 所在目錄為準。
地圖投影 MERC / CYL / LCC、底圖 basemap / cartopy 的用法同 Satima-GEO (沒有全圓盤 FD)。

需要的套件：numpy、scipy、h5py、matplotlib、basemap 或 cartopy、mpkit (讀 .cmap 色表)；
numba 可省略 (有的話內插與存檔快數倍)。

## 目錄

```
Satima.py                     入口 (三類共用)
Satima.toml、Satima-MW.toml    共同設定檔、MW 的設定檔
satima/core/        三類共用的核心：config、session、ui、maps、canvas、colormaps、naming、segments (接續判定)、pngio、parallel
satima/mw/          MW 的程式
  config.py           MW 自己的預設值與檢查
  family.py           MW 的流程：列表的各列、多檔合併、範圍、產品選單、逐張繪製存檔
  reader.py           讀取器基底 SwathReader、Channel / Scene / Geo、多檔合併
  swath.py            掃描帶取樣：小數座標、高斯距離加權、索引空間內插、A/B 掃描合併   (_swath_nb.py 為 numba 版核心)
  products.py         產品：亮溫、PCT、RGB
  grid.py             輸出格點
sensors/mw/         讀取器 (檔名有 '-' 的才會被載入)
  PPS-L1C.py  GMI-L1B.py  TMI-L1B.py  pps_common.py
  AMSR-L1B.py  AMSR2-L1B.py  AMSR3-L1B.py  AMSRE-L1B.py  amsr_common.py  MWRI-L1.py  MWRI-L1C.py
  SSMIS-SDR.py  SSMIS-TDR.py  SSMI-SDR.py  ATMS-SDR.py  AMSUA-L1B.py
colormap/           色表 (.cmap，單位 K；三類共用同一個資料夾)
data/  plot/        預設的資料與輸出目錄
```

## 產品

### 單頻道亮溫

每個頻道都可以畫；頻道名稱 = 頻率 + 極化，例如 `89V`、`36.5H`、`183.31±7V` (檔名中 `±` 寫成 `+-`)。
橫向掃描儀器 (MHS、ATMS) 的極化隨掃描角變化，標成 `QV` / `QH`。色表選單第 1 個固定是 GRAY
(`[gray]`：150\~300 K，冷為白)，其餘依頻率分組，定義在 `[colormap]`：

| 分組 | 頻率 | 預設色表 |
|---|---|---|
| `tb89` | 80\~95 GHz | NRL (`nrl89`，165\~280 K)、NRL2 (`89h`，105\~305 K)、RAMMB (`rammb89`，72\~323 K)、MWNRL (150\~320 K) |
| `tb37` | 30\~40 GHz | NRL (`37h`，125\~300 K)、MWNRL |
| `tb150` | 140\~200 GHz | NRL (`150h`，110\~310 K)、MWNRL |
| `tb` | 其他 | MWNRL、NRL37 |
| `pct89` / `pct37` / `pct` | PCT | NRL (`nrlpct` 160\~260 K / `37pct` 230\~280 K)、NRL2 (`89pct` 105\~280 K) |

`nrl89`、`nrlpct` 是原本 mpkit 裡的 NRL89、NRLPCT；`mwnrl` 是舊版 Satima-SSMIS 程式裡的色表；
`89h`、`37h`、`150h`、`89pct`、`37pct` 依 NRL GeoIPS (開源) 的色階定義製作。

`rammb89` 是 RAMMB/CIRA TC Realtime「85 – 92 GHz Brightness Temperature」產品的色階。RAMMB 的這個產品不是 RGB，
而是單頻道亮溫 (優先用水平極化，沒有水平極化的儀器才用垂直極化) 配色階，所以用法是選 `89H`
(SSM/I 為 `85.5H`、SSMIS 為 `91.665H`) 再選色表 RAMMB。RAMMB 沒有公開色階的數值，這裡是從成品圖的色條讀出來的
(2025/09/22 0505Z 樺加沙的 AMSR2 圖；色條標示 72\~323 K)：

| 亮溫 (K) | 70 | 160 | 225 | 265 | 280 | 300 | 325 |
|---|---|---|---|---|---|---|---|
| 顏色 | 白 | 紅 (255, 0, 0) | 深藍 (0, 50, 100) | 灰 (195, 195, 195) | 淺綠 (200, 255, 200) | 黃 (255, 255, 0) | 白 |

各點之間線性漸變，與色條逐像素相比平均差不到 1 階 (0\~255)，最大 13 階 (280\~290 K 一帶)。
RAMMB 另有 37 GHz、PCT 等產品 (見其說明頁)，但颱風頁面上看不到成品圖，無從取得色階，所以沒有做。

### PCT (極化修正亮溫)

`PCT = (1 + θ) × V − θ × H`：海面放射率低、V 與 H 差很多，PCT 把這個差異修掉，剩下的低值就是降水 / 冰晶散射。
同頻率同時有 V、H 的頻道才有 (PCT10.65、PCT18.7、PCT36.5、PCT89…)。θ 在 `[pct]`：

| 頻率 | 預設 θ | 出處 |
|---|---|---|
| 10 GHz | 1.5 | Cecil and Chronis (2018) |
| 19 GHz | 1.4 | 同上 |
| 37 GHz | 1.15 | 同上 (NRL 用 1.181，Lee et al. 2002) |
| 85\~91 GHz | 0.7 | 同上 (Spencer et al. 1989 為 0.818) |

### RGB 合成

配方全部寫在設定檔 `[rgb.<名稱>]`，可以自己改範圍或增加配方：`band` 指定頻率 (`tb37` / `tb89` …)，
三個色槍各取 `pct` / `v` / `h`，線性拉伸到 `range`，可 `inverse` (反相) 與 `gamma`。

| 名稱 | R | G | B | 出處 |
|---|---|---|---|---|
| NRL-37 | PCT37 (θ = 1.181) 260\~280 K 反相 | 37V 180\~300 | 37H 160\~300 | NRL GeoIPS `pmw_color37` (Lee et al. 2002) |
| NRL-89 | PCT89 (θ = 0.818) 220\~310 K 反相 | 89H 240\~300 | 89V 270\~290 | NRL GeoIPS `pmw_color89` |
| RAMMB-37 | PCT37 260\~280 K 反相 | 37V 160\~300 | 37H 180\~310 | RAMMB/CIRA TC Realtime 網頁說明 |

* 37 GHz：海面深綠、低層雲雨青色、深對流粉紅。89 GHz (NRL)：深對流紅色。
* RAMMB 的 85\~92 GHz 沒有 RGB 產品 (是單頻道配色階，見上面的色表 `rammb89`)；RAMMB-37 的數值出自其說明頁
  「Synthetic 37 GHz」一節對 color composite 的描述。
#### 任意頻道的配方 (探空儀用；試作)

上面的配方都要同一個頻率的 V、H。橫向掃描的探空儀 (ATMS、MHS、AMSU-A / B、SAPHIR) 沒有雙極化，所以另有一種
不寫 `band` 的配方：各色槍用 `channel` 直接指定頻率，可再用 `minus` 減掉另一個頻道。

```toml
[rgb.RGB-150]
red = { channel = "89", range = [220.0, 280.0], inverse = true }
green = { channel = "150", range = [180.0, 380.0] }
blue = { channel = "183±7", range = [200.0, 340.0] }
```

`channel` 取同一類頻率中最接近的頻道 (相差 12% 以內)：`"150"` 會對到 150 / 157 / 165.5 / 166 GHz，
`"183±7"` 對到 ±7 / ±6.6 / ±6.8 (MHS 的 190.31 GHz 也算 ±7)，`"89"` 對到 85.5 / 88.2 / 89 / 91.665；可加極化 (`"89H"`)，
沒寫時 H 優先。三個色槍的頻道都找得到才會出現在選單，所以有這些頻道的成像儀 (SSMIS、GMI、AMSR3) 也會列出。

預設附一個**試作**配方 `RGB-150` —— **不是 NRL / RAMMB 的官方配方**。NRL 在 2004 年有 AMSU-B 的「89 / 150 GHz 假色合成」
(Hawkins 等，AMS 26th Hurricanes 3D.2；2010 年的 AMSU-B 產品仍有 color)，但配方沒有公開；現行的 GeoIPS 對這些儀器只有單頻道產品。

| 名稱 | R | G | B | 觀感 | 適用 |
|---|---|---|---|---|---|
| RGB-150 | 89 GHz 220\~280 K 反相 | 150 GHz 180\~380 | 183±7 200\~340 | 比照 NRL-89：海面青綠、深對流紅 | ATMS、MHS、AMSU-B、SSMIS、GMI、AMSR3 |

* 紅色直接用 89 GHz：沒有極化修正，乾冷的海面 (中高緯度、乾空氣帶) 也偏冷，會泛紅 / 粉紅，和對流不易分辨。
  (改用兩個頻道的差可以避開，例如 `red = { channel = "89", minus = "150", range = [-20.0, 50.0] }`：只有冰晶散射才是正值。)
* 範圍是依樣本個案 (Humberto、辛樂克、Irma 等) 的亮溫分布訂的，可在設定檔調整。
* 配方用到故障的頻道時會顯示略過。

* 同一類頻率有多組 V/H 時 (WSF-M MWI 的 36.75 與 37.3 GHz) 取最接近標稱頻率 (37.0 / 89.0) 的一組。
* 85 GHz (SSM/I)、91.655 GHz (SSMIS) 都屬於 `tb89`。

## 內插 (`[swath] interpolation`)

微波的取樣很粗 (5\~25 km)，而且兩個方向的間距常常不同：

| 儀器 | 沿掃描 | 掃描線間距 | 比值 |
|---|---|---|---|
| WSF-M MWI | 4.3 km | 15.1 km | 3.5 |
| AMSR2 / AMSR3 89 GHz (只用 A 或 B) | 4.5 km | 10 km | 2.2 |
| GMI | 6.4 km | 13 km | 2.0 |
| AMSR2 / AMSR3 89 GHz (A/B 合併)、SSM/I 85 GHz、SSMIS 91 GHz | — | — | 約 1 |
| SSMIS 19 / 22 / 37 GHz | 25 km | 12.5 km | 0.5 (較粗的是沿掃描方向) |

每個輸出像素先換算成掃描帶中的小數座標 (第幾條掃描, 第幾個像素)：掃描帶的經緯度轉成單位球上的 3-D 座標
(不受換日線、極區影響)，用 KD-tree 找最近的取樣點，再以該點沿軌 / 沿掃描兩個方向的局部向量解出小數座標，
並以所在格子的雙線性曲面做牛頓修正。之後依設定取值：

| 設定 | 說明 |
|---|---|
| `"gauss"` (預設) | **高斯距離加權** (NRL 的做法)：像素值 = 周圍取樣點依實際距離的加權平均。各方向同樣平滑，取樣不對稱的儀器也不會有鋸齒 |
| `"cubic"` | 掃描帶索引空間的三次 Hermite (斜率加上限制，不會過衝)：保留沿掃描方向的細節，但取樣不對稱時斜向的結構呈鋸齒狀 |
| `"bilinear"` | 索引空間的雙線性內插 |
| `"nearest"` | **關閉內插**：每個取樣點畫成一塊，看到的是原始取樣 |

* 掃描帶以外、缺掃描處 (相鄰掃描的間距超過正常值 2.5 倍) 為無資料 (底色)，不會跨越缺口。
* 小數座標是輸出位置的平滑函數，所以只在每隔幾個像素的格子點上實際反算，其餘由格子點內插
  (間隔取到輸出像素不超過半個取樣間距為止；分條、多核心處理的結果與整張單核心逐像素相同)。
* 色表產品印出的「範圍內最低」是原始取樣值的極值，不是內插後的值。
* 內插只能讓畫面平順，不會增加解析度。

### 高斯距離加權 (`"gauss"`、`[swath] gauss_sigma`)

索引空間的內插 (cubic、bilinear) 兩個方向各自以相鄰的取樣點內插，取樣間距相近時效果很好；但間距相差很多時
(上表比值 2 以上)，眼牆、雨帶這類與掃描線斜交的結構在相鄰兩條掃描線上的位置差了好幾個像素，
內插卻是拿「同一個像素位置」的上下兩條掃描線來算，斜的邊界於是被畫成沿掃描線一段一段的鋸齒
(WSF-M MWI 的風眼最明顯)。這是沿掃描方向的細節比掃描線間距細、另一個方向取樣不足造成的，換更高階的內插也沒用。

NRL 的做法 (開源的 [GeoIPS](https://github.com/NRLMMD-GEOIPS/geoips)，NRL 熱帶氣旋網頁的微波產品即由它產生) 是
不在掃描帶上內插，而是在地理空間做高斯距離加權：

```
像素值 = Σ w·TB / Σ w        w = exp(−d² / σ²)，d = 取樣點到像素的距離
```

GeoIPS 的設定 (2026/11 查原始碼)：內插器 `interp_gauss` 呼叫 pyresample 的 `kd_tree.resample_gauss`
(每個像素取最近的 8 個取樣點)；`sigmaval` 在 89 GHz 單頻道、89pct、color89、37pct、color37 為 10000 m，
19 / 37 GHz 的 H、V 單頻道為 25000 m；影響半徑由各讀取器給 (AMSR2 89 GHz 10 km、GMI 12.5 km、SSMIS 影像頻道 15 km)；
熱帶氣旋圖的輸出格點為 1 km。各方向同樣平滑 (解析度統一到較粗的方向)，鋸齒自然消失。

Satima-MW 的 `"gauss"` 是同一個公式，有三點不同：

* **σ 可隨取樣間距調整**。`gauss_sigma = "x0.7"` (預設) = 該處較粗方向取樣間距的 0.7 倍：

  | 儀器 / 頻道 | 較粗方向的間距 | σ |
  |---|---|---|
  | WSF-M MWI | 15.1 km | 10.6 km |
  | GMI | 13 km | 9 km |
  | SSMIS 91 GHz | 12.5 km | 9 km |
  | SSMIS 19 / 22 / 37 GHz | 25 km | 17.5 km |
  | AMSR2 / AMSR3 89 GHz (A/B 合併) | 5 km | 3.5 km |
  | MHS、ATMS (橫向掃描) | 星下點 16 km，往邊緣變大 | 隨掃描位置變大 |

  NRL 固定用 10 km，對 MWI、GMI、SSMIS 91 GHz 大致就是 0.7 倍；但 AMSR 的 89 GHz 取樣 5 km，用 10 km 會糊掉很多，
  SSMIS 的 37 GHz 取樣 25 km，用 10 km 則會一顆一顆的。要與 NRL 相同可寫固定的公里數 `gauss_sigma = 10`。
  倍數越小越銳利：`"x0.5"` 時與掃描線斜交的窄雨帶會開始變成一串珠子。
* **σ 的 2.5 倍以內的取樣點全部計入** (不是只取最近的 8 個)。MWI 沿掃描 4.3 km 一點，最近的 8 個幾乎都在同一條
  掃描線上，鄰點的組合一變就有細微的不連續；全部計入才是完整的高斯平滑。取樣點由小數座標直接定位，
  不必對每個像素再查一次 KD-tree。
* **A / B 兩組掃描的取樣點一起加權** (AMSR 的 89 GHz)。

要知道的代價：

* 解析度降到較粗的方向，單點的極值會被拉平。例：MWI 89H 在樣本個案中原始取樣最低 109.3 K，`"x0.7"` 的影像最低
  146.7 K (固定 10 km 為 142.8 K)；AMSR2 89H (A/B 合併，σ 3.5 km) 110.1 → 121.7 K。
  「範圍內最低」仍以原始取樣值為準。要看沿掃描方向的細節用 `"cubic"`，要看原始取樣用 `"nearest"`。
* 只缺一個取樣點或一條掃描線時由周圍補上；離最近的有效取樣點超過較粗間距 1.05 倍的像素為無資料。
* CIRA / RAMMB 沒有公開他們微波影像的重取樣方式 (2024 年 AMS 的摘要只提到改為自行處理原始資料)，
  所以這裡只比照 NRL。

### 索引空間內插 (`"cubic"`、`"bilinear"`、`"nearest"`)

在小數座標所在的規則索引空間內插，兩個方向各自以真正相鄰的取樣點計算。

* `"cubic"` 是三次 Hermite，斜率加上限制 (單調)：內插值不會超出相鄰取樣值的範圍，眼牆、海岸這類銳利邊界
  不會出現過衝的假冷 / 暖環。
* 在取樣點的位置完全還原原值 (gauss 不會)。
* 周圍有無效值而算不出來的像素，自動退到較低階的方法 (cubic → bilinear → nearest)。
* SSMIS 的 19 / 22 / 37 GHz 沿掃描方向每 25 km 才一點，比雨帶窄的結構會呈現一顆一顆的樣子，這是取樣本身造成的。

### A / B 掃描合併 (`[swath] merge_ab`)

AMSR2、AMSR3 的 89 GHz 有 A、B 兩組饋源，各自沿軌 10 km 一條掃描；兩組在掃描帶中央相間 (合起來約 5 km)，
到邊緣則幾乎重疊 (兩者離軸角不同、掃描弧的半徑不同：樣本中 A 的掃描帶寬 1625 km、B 為 1599 km)，並不是固定的等間隔交錯。
`merge_ab = true` (預設) 時合併成一個頻道 `89V` / `89H`：A、B 各自算小數座標，沿掃描方向先在各條掃描線上內插，
沿軌方向再取 A、B 掃描線的**聯集**中離像素最近的上下各兩條內插，中央與邊緣都能正確處理。
(以上是索引空間內插的做法；`"gauss"` 時 A、B 的取樣點直接一起加權，不需要另外處理。)
`false` 時分列為 `89V-A`、`89V-B`、`89H-A`、`89H-B`。

SSM/I 的 85 GHz 也有 A、B 掃描，但兩者幾何相同 (同一個饋源)，讀取器直接依序交錯成 (2 × 掃描數, 128)。

## 多檔合併 (`[swath] merge`)

一次選到同衛星、同儀器、時間相接 (間隔不超過 `merge_gap` 秒) 的多個檔時，會詢問是否接起來畫成一張
(NASA 即時 L1C 每 10 分鐘一檔、JAXA L1B 半圈一檔、颱風剛好被切在兩個檔)。合併是沿掃描方向串接，
以掃描時間去掉重疊的掃描 (JAXA L1B 每個檔前後各多 30 條)，所以接縫處內插是連續的。
`merge = true` 直接合併、`false` 各畫各的。

ATMS 一個檔只有 32 秒，不走這個詢問：讀取器直接把同衛星、間隔 10 分鐘以內的檔接成一筆，列表的備註欄顯示檔數，
中間缺檔照樣接並標出缺幾個 (相鄰與否的門檻是檔案長度的一半，見 README「極軌的接續判定」)。
缺口處相鄰掃描的間距超過正常值，取樣時會留空，不會被內插抹平。

## 各格式

| 讀取器 | 檔名樣式 | 說明 |
|---|---|---|
| `PPS-L1C` | `1C.<衛星>.<儀器>.*.nc` / `.HDF5` / `.RT-NC` / `.RT-H5` | XCAL 交互校正亮溫 Tc。頻道表由各 swath 的 `Tc` long_name 解析，所以 GPM 星座任何儀器都能讀。涵蓋的儀器與品質旗標見下方「PPS L1C」 |
| `GMI-L1B` | `GPMCOR_GMI_*_1B*`、`1B.GPM.GMI.*` | JAXA G-Portal 的檔就是 NASA 的 1B 檔；亮溫 Tb，S1 9 個頻道、S2 4 個 |
| `TMI-L1B` | `1B.TRMM.TMI.*.nc` / `.HDF5` | NASA PPS (`.../gpmdata/年/月/日/1B/`) 或 GES DISC 的 TRMM TMI 1B；結構同 GMI 1B：S1 10.65 GHz、S2 19.35 / 21.3 / 37.0 GHz、S3 85.5 GHz |
| `AMSR2-L1B` | `GW1AM2_*_L1SGBTBR_*.h5` | 6.925\~89 GHz。檔案只有 89A / 89B 的經緯度，低頻各頻段的經緯度用檔頭的 co-registration 參數 A1、A2 由 89A 推算 (公式見讀取器說明) |
| `AMSRE-L1B` | `PM1AME_*_L1SGBTBR_*.h5` | Aqua AMSR-E 的 L1B，JAXA 重新處理成 **AMSR2 格式** 的版本 (G-Portal)。結構與低頻經緯度的推算同 AMSR2；沒有 7.3 GHz；89 GHz 的 A 掃描 2004/11 起故障，自動只用 B 掃描。舊的 HDF4 格式不支援 |
| `AMSR-L1B` | `A2AMS*_P01B*` | ADEOS-II AMSR 的 L1B (JAXA，HDF4)：6.925\~36.5 GHz V/H、50.3 / 52.8 GHz V、89 GHz A / B。檔內經緯度沿掃描方向偏了約一個 89A 取樣點，讀取時修正 (見下方「ADEOS-II AMSR」) |
| `AMSR3-L1B` | `GGWAM3_*1BTBB*.nc` | 6.925\~183 GHz (多了 10.25、165.5、183.31±3 / ±7 GHz)；每個頻段自帶經緯度 |
| `MWRI-L1` | `FY3?_MWRI?_*_L1_*.HDF` | FY-3A\~D MWRI：10.65\~89 GHz V/H 共 10 個頻道，一組經緯度。FY-3F/H MWRI-II：另有 50.3\~53.75 GHz V/H 與 118.75 GHz 4 個頻道 (共 22 個)；FY-3G MWRI-RM：再加 165.5、183.31 GHz (共 26 個)；窗區與探測頻道各有一組經緯度 (見下方「風雲三號 MWRI」) |
| `MWRI-L1C` | `FY3?_MWRI?_ORBT_L2_MIP_*.L1c` | FY-3D MWRI 軌道 L1c (NSMC 數據同化支撐產品)：二進位，每個觀測點一筆 152 bytes、每條掃描 266 點；10 個頻道同 MWRI-L1 |
| `SSMIS-SDR` | `NPR.SDRN.S[A-D].*` | 大端二進位。影像場景 (91、150、183 GHz，180 點)、環境場景 (19、22、37 GHz，90 點)、LAS (50\~60 GHz 探空，60 點、每 3 條掃描一條) |
| `SSMI-SDR` | `NPR.SDRR.S[4-9].*`、`NPR.TDRR.S[4-9].*` | SDR 亮溫與 TDR 天線溫度同一支讀取器。19 / 22 / 37 GHz 64 點；85 GHz 的 A、B 掃描交錯成 128 點 |
| `SSMIS-TDR` | `NPR.TDRN.S[A-D].*` | 天線溫度。頻道、掃描結構同 SDR，但 19 / 22 GHz 與 37 GHz 各有一組經緯度 (SDR 共用 37 GHz 的位置) |
| `ATMS-SDR` | `SATMS_*.h5`、`TATMS_*.h5` | JPSS ATMS (S-NPP、NOAA-20、NOAA-21) 的 SDR 亮溫與 TDR 天線溫度，22 個頻道 (含 50\~57 GHz 溫度探空)。一個檔只有 32 秒，同衛星、時間相接的檔自動接成一筆。**經緯度在另外的 `GATMO_*.h5`，須放在同一個資料夾** (見下) |
| `AMSUA-L1B` | `AMSA_xxx_1B_M0x_*` (`.nat` 或 `.zip`) | MetOp-A/B/C AMSU-A 的 EUMETSAT EPS 原生格式；Data Store 下載的 zip 可直接讀。15 個頻道 (23.8、31.4、50.3\~57.29 GHz 探空、89 GHz)，30 個視場、星下點 48 km。輻射量以 Planck 函數換成亮溫 |

各格式的檔案結構細節寫在各讀取器開頭的說明。TDR 是天線溫度 (未做天線場型修正，與亮溫差數 K)，
選單中頻道會附註 `TA`；仍可做 PCT 與 RGB，但數值略有偏差。

### ADEOS-II AMSR

* 檔內沒有低頻自己的經緯度，JAXA 的說明是低頻在 89A 的奇數點 (0 起算第 2i 點)；也沒有逐條掃描的時間
  (由檔頭起訖時間均分，每條約 1.5 秒)。
* 定位修正：以 2003/09/13 第 352 軌 (降軌，85°N\~86°S) 的亮溫與 GSHHS 海陸遮罩的相關，找相關最高的位置 (89A 取樣點)：
  6.925 GHz 在 89A 第 2i−0.75 點、10.65 GHz 2i−1.25、18.7 / 23.8 / 36.5 GHz 2i−1.5、50.3 / 52.8 GHz 2i−1.25，
  89A 在第 i−1.125 點、89B 在 i−1.25 點 (約 5\~7 km)；相關係數由 0.40\~0.63 提高到 0.51\~0.74。
  同一方法用在 AMSR2 (JAXA 的 co-registration) 時偏差在 ±0.25 點內。依緯度分五段時 89A 的最佳位移在 −0.5\~−1.25 點，
  修正後仍可能有 1\~2 km 的誤差。只檢驗過一軌。
* 獨立檢驗：同時觀測的 GLI (10.8 µm) 的 Isabel 眼心，東西方向與 AMSR 89 GHz 相差 5.5\~7.7 km (修正前) → 0.7\~2 km (修正後)；
  南北約差 0.19°，應是兩者觀測角度不同的視差 (89 GHz 的散射在約 8 km 高的冰晶層)。

### 風雲三號 MWRI

格式說明取自 NSMC 文件頁 (<https://satellite.nsmc.org.cn/DataPortal/cn/support/document.html>) 各衛星的 MWRI「一級產品使用說明」、
FY-3A/B L1 Product Format 與「FY-3D MWRI 轨道 L1C 格式说明」。

| 衛星 | 儀器 | 亮溫資料集 | 經緯度 | 時間 |
|---|---|---|---|---|
| FY-3A/B | MWRI | 最上層 `EARTH_OBSERVE_BT_10_to_89GHz` (10, 掃描, 點) | 最上層 | `Scan_Time_and_Period` 第 1、2 欄 (日數、毫秒) |
| FY-3C | MWRI | `Data/EARTH_OBSERVE_BT_10_to_89GHz` | `Geolocation/` | `Data/Scan_daycnt`、`Scan_mscnt` (小寫) |
| FY-3D | MWRI | `Calibration/EARTH_OBSERVE_BT_10_to_89GHz` | `Geolocation/` | `Calibration/Scan_Daycnt`、`Scan_Mscnt` |
| FY-3F/H | MWRI-II | `Window Channel/` 與 `Sounding Channel/` 的 `Calibration/EARTH_OBSERVE_BT` (掃描, 520, 頻道) | 各組的 `Geolocation/` | 各組的 `Scan_Daycnt`、`Scan_Mscnt` (x 0.1 ms) |
| FY-3G | MWRI-RM | `S1/Data/EARTH_OBSERVE_BT_10_to_89GHz`、`S2/Data/EARTH_OBSERVE_BT_50_to_183GHz` (掃描, 492, 頻道) | `S1/`、`S2/Geolocation/` | 各組的 `Scan_Daycnt`、`Scan_Mscnt` (x 0.1 ms) |

* 時間一律是 2000-01-01 12:00 UTC 起的日數 + 當日 12:00 起的毫秒；以各樣本與檔頭的觀測起訖時間核對過。
* 亮溫 = 值 x 0.01 + 327.68 K (取自資料集的 Slope / Intercept)。各組的 V / H 順序以樣本的海面中位數確認 (每一對都是 V 較高)。
* 探測頻道 (50\~183 GHz) 只有單頻道亮溫 (沒有 PCT / RGB)；50\~54 GHz 用「其他」色表分組，165.5 / 183.31 GHz 用 150 GHz 的色表。
* 舊版的 `MWRI-L1` 只認得 FY-3D 的 `Scan_Daycnt`，FY-3B (`Scan_Time_and_Period`)、FY-3C (`Scan_daycnt`) 的檔會出現 `KeyError`；這次一併修正。
* 定標失敗的檔不列出 (印出略過的檔數)：FY-3A\~D 的 10.65H 亮溫 5\~95 百分位相差不到 15 K 即視為失敗 (正常的檔相差 150 K 以上)。
  例如 FY-3A 2009/11/25 的 16 個檔：冷空 / 熱源取樣 (`SP_IT_CAL_OBS_COUNT`) 與海面的地表計數相同，亮溫整軌卡在熱源溫度附近
  (10.65H 約 275\~279 K、89V 約 293 K)，檔頭 `Data Quality` = 2。天線計數仍有陸海對比，但沒有可用的冷熱兩點，無法自行定標。
* **驗證狀況** (2026/11)：FY-3B、FY-3C、FY-3D L1c、FY-3F、FY-3G、FY-3H 的樣本都畫過；FY-3D L1c 的天鵝颱風眼與同時間 MERSI-II 的位置相同。
  FY-3D 的 GBAL HDF 與同一軌的 L1c 逐點比對：10 個頻道的亮溫完全相同，經緯度差 ≤ 0.005° (L1c 只存到 0.01°)，時間差約 0.6\~0.75 秒 (L1c 只到整秒)。
  FY-3A 的樣本 (每條掃描 240 點，檔名寫 0750M) 時間、經緯度、頻道都讀得對，但都是上述定標失敗的檔，還沒畫過有效的 FY-3A 亮溫。

### ATMS 的定位檔

NOAA CLASS 的 `SATMS_*` (SDR)、`TATMS_*` (TDR) 只有亮溫，經緯度在對應的 `GATMO_*` (ATMS-SDR-GEO)。
讀取器以檔名中的「衛星_d日期_t起_e訖_b軌道」配對 (產製時間 `c…` 不必相同)，找不到定位檔的檔會略過並提示。取得方式：

* 在 CLASS 訂 ATMS SDR / TDR 時一併勾選 Geolocation (GATMO)；
* 或從 NOAA 的開放資料 (AWS S3，不需帳號) 下載，例如 NOAA-20：
  `https://noaa-nesdis-n20-pds.s3.amazonaws.com/ATMS-SDR-GEO/年/月/日/GATMO_j01_d…_t…_e…_b…_c…_oeac_ops.h5`
  (S-NPP 為 `noaa-nesdis-snpp-pds`、NOAA-21 為 `noaa-nesdis-n21-pds`；同一個 bucket 的 `ATMS-SDR/`、`ATMS-TDR/` 就是 SATMS、TATMS)。

CLASS 把定位與資料包成一個檔的 `GATMO-SATMS_*`、`GATMO-TATMS_*` 也列入支援 (資料集相同)，但沒有樣本、未實測。
SDR 與 TDR 的輸出檔名相同 (只差在資料列表的格式欄)，同一次執行兩種都畫時後者會蓋掉前者。

### AMSU-A

* 取樣很粗 (30 個視場，星下點 48 km、邊緣 130 km 以上)，颱風只看得出大致的結構；主要用途是 23.8 / 31.4 / 89 GHz 的大範圍分布
  與 50\~57 GHz 的溫度探空頻道 (暖心)。沒有雙極化，只有單頻道亮溫。
* 故障的頻道：有效取樣不到一半的頻道整個視為無資料 (樣本中 MetOp-B 的 89 GHz)；雜訊很大但仍有值的頻道照原樣顯示
  (樣本中 MetOp-B 的 54.4 GHz)。
* 一個檔是完整的一圈，高緯度的頭尾會重疊，重疊處取最近的取樣點，交界會有一條接縫。

### PPS L1C 涵蓋的儀器

NASA PPS 封存 (`arthurhouhttps.pps.eosdis.nasa.gov/gpmdata/年/月/日/1C/`，帳號密碼都是註冊的 email) 上的 1C 產品
都是同一種格式，`PPS-L1C` 一支讀取器全部涵蓋 (2026/11 盤點 1987\~2026 年的目錄)：

| 儀器 | 衛星 | 年代 | 頻道 | 實測 |
|---|---|---|---|---|
| SSM/I | F08、F10、F11、F13、F14、F15 | 1987\~ | 19V/H、22V、37V/H、85V/H | F14 1998/10/13 |
| TMI | TRMM | 1997\~2015 | 10V/H、19V/H、21V、37V/H、85V/H | 1998/10/13 |
| AMSR | ADEOS-II | 2003 | 6.9\~89 GHz V/H、50.3 / 52.8 GHz V | 2003/09/13 |
| AMSR-E | Aqua | 2002\~2011 | 10\~89 GHz V/H | 2008/09/12 |
| SSMIS | F16、F17、F18、F19 | 2005\~ | 19\~183 GHz | F16 2017/09/06、F18 2026/10/20 |
| AMSR2 | GCOM-W1 | 2012\~ | 10\~89 GHz V/H | 2025/09/22 |
| GMI | GPM | 2014\~ | 10\~183 GHz (另有 1C-R) | 2026/10/29 (1C 與 1C-R) |
| MWI | WSF-M1 | 2024\~ | 10\~89 GHz V/H | 2026/11/17 |
| AMSR3 | GOSAT-GW | 2025\~ | 10\~183 GHz | 2026/10/20 |
| AMSU-B | NOAA-15、16、17 | 2000\~2010 | 89、150、183±1/3/7 | NOAA-15 2008/09/12 |
| MHS | NOAA-18、19、MetOp-A、B、C | 2005\~ | 89、157、183±1/3、190 | NOAA-18 2008/09/12、MetOp-B/C 2026/10/20 |
| ATMS | S-NPP、NOAA-20、NOAA-21 | 2011\~ | 23.8、31.4、88.2、165.5、183±1\~7 | S-NPP、NOAA-20 2026/10/20 |
| SAPHIR | Megha-Tropiques | 2011\~2021 | 183.31±0.2\~11 共 6 個 | 2017/09/06 |

* 橫向掃描的 AMSU-B、MHS、ATMS、SAPHIR 沒有雙極化，只有單頻道亮溫 (沒有 PCT 與 RGB)。
* AMSU-B 的頻道在檔案中寫成「89.0 +/- 0.9 GHz」「150.0 +/- 0.9 GHz」(窗區頻道的雙邊帶)，選單只取中心頻率 `89`、`150`；
  吸收線附近的頻道 (183.31±7…) 才保留 ±。
* **AMSR-E 的 89 GHz A 掃描在 2004/11 故障**，之後只有 B 掃描有資料：合併的 `89V` / `89H` 自動只用 B 掃描
  (沿軌取樣 10 km，不是 5 km)。
* **GMI 1C-R**：高頻 (S2：166、183 GHz) 重新對位到低頻 (S1) 取樣位置的版本，S1 與 1C 完全相同；列表的格式欄顯示 `L1C-R`。
  同一軌道的 1C 與 1C-R 輸出檔名相同，一起畫時後者會蓋掉前者。
* 故障的頻道 (F18 SSMIS 的 150 GHz、NOAA-15 AMSU-B 2008 年的 183±3…) 仍會出現在選單，選了會顯示
  「[略過] 這個頻道在地圖範圍內沒有有效的資料」。
* **品質旗標** (`[swath] mask_bad_quality`，預設 `false`)：依 L1C ATBD，`Quality` 為負 (嚴重錯誤) 時出錯頻道的亮溫已經設成
  無資料，讀取時去掉無資料的值即可。`Quality` 是同一組頻道共用的，很多負值其實只指其中一個頻道
  (`-4` 一個頻道缺資料、SSMIS `-125` 150H 故障、AMSU-B `-100`\~`-104` 某一頻道不可用)，其餘頻道仍然有效；
  設成 `true` 會把這些取樣點整點丟掉 (F18 SSMIS 的 183 GHz、NOAA-15 AMSU-B 的 89 / 150 GHz 會整個不見)。
* 沒有實測的衛星 (F08\~F13、F15、F17、F19、NOAA-16/17/19/21、MetOp-A) 與已實測的同型儀器格式相同。

## 新增格式

在 `sensors/mw/` 新增 `<儀器>-<格式>.py` (檔名要有 `-`)，寫一個繼承 `satima.mw.reader.SwathReader` 的類別，
最後一行 `READER = 類別名稱`：

| 項目 | 內容 |
|---|---|
| `NAME` `SENSOR` `DESCRIPTION` `PATTERNS` | 格式名稱 (= 檔名)、儀器、`--list` 的說明、檔案搜尋樣式 (glob) |
| `scenes(folder)` | 回傳 `Scene(衛星, 儀器, 起始時間, 結束時間, file=, orbit=, format=)` 列表，一個檔案一個 |
| `channels(scene)` | 回傳 `Channel(名稱, 頻率 GHz, 極化, 地理定位組, key=讀取器自用)` 列表 (選單順序)；名稱可用 `band_name(頻率, 極化, 偏移)` |
| `geo(scene, group)` | 回傳 `[Geo(lat, lon, 各掃描時間, 辨識用的 key)]`；A / B 掃描合併的頻道回傳兩個 |
| `tb(scene, channel)` | 回傳 `[亮溫陣列]` (K，float32，無效為 NaN)，個數與形狀對應 `geo()` |

其餘 (列表、選單、內插、PCT / RGB、繪圖、存檔、多檔合併) 都由主流程處理。

## 驗證 (2026/11)

樣本：`L1C-sample` 9 個檔、`L1B-sample` 26 個檔。

**讀取**
* 8 支讀取器中 7 支以實際檔案出圖檢查：AMSR2 2025-09-22 (樺加沙)、SSMIS F16 2017-09-06 (Irma)、
  SSMIS F17 2019-12-24 (巴逢，與舊版 `PHANFONE.png` 同一軌道，結構與時間 1026Z 一致)、
  SSM/I F14 1998-10-13 (瑞伯) 與 F15 2013-11-06 (海燕)、AMSR3 / SSMIS / ATMS / MHS 2026-10-20 的颱風、
  FY-3D MWRI、GMI、WSF-M MWI 的全球圖。
* 二進位格式：15 個 SSMIS SDR 檔逐筆解析到檔尾，位置與檔案大小完全吻合；6 個 SSM/I 檔的大小 = 檔頭 + 整數筆記錄。
* 同一軌道 L1B 對 L1C：

  | 儀器 | 經緯度差 (最大) | 亮溫 L1B − L1C (平均) |
  |---|---|---|
  | AMSR2 | 低頻 (由 89A 推算) ≤ 2 m；89A / 89B 0 | +0.3 \~ +2.7 K (XCAL 校正量) |
  | AMSR3 | ≤ 4 m | −0.6 \~ +3.3 K |
  | GMI | 0 | 0.000 K (GMI 是 XCAL 的基準) |

**內插**
* 在取樣點位置取值：索引空間的三種方法都完全還原原值。
* 小數座標：取樣點來回誤差 0，格子中心來回誤差 < 1e-8；格子點內插與逐像素反算相比，中位數差 2e-6、最大 0.04 個取樣間距。
* numba 與 numpy 兩個版本的結果逐像素相同；分條 + 多核心與整張單核心的 8 位元影像逐像素相同。
* cubic 的內插值不超出原始取樣值的範圍 (89H：內插 110.32\~293.98 K，原始 110.12\~294.19 K)。
* gauss：WSF-M MWI (比值 3.5)、GMI、AMSR2 (A/B 合併與 37 GHz)、SSMIS、MHS 的樣本個案都沒有鋸齒與條紋；
  numba 與 numpy 兩個版本逐像素相同，分條與整張相同，值不超出原始取樣值的範圍，有值的像素與其他方法相同。
* 多檔合併：把一個檔切成重疊 80 條掃描的兩半再合併，與原檔完全相同；兩個相同的檔合併後等於一個檔。
  (樣本中沒有真正時間相接的兩個檔，未以實際的相鄰檔測試。)

**2026/11/19 新增的 L1B 讀取器** (對同一軌道的 PPS L1C，逐點取最近點比較)
* `AMSRE-L1B` (2009/10/17，Rick 颶風)：10.65\~36.5 GHz 與 89B 的位置與 L1C 相差 0.000 km (低頻經緯度的推算正確)；
  亮溫差平均 −1.8\~+1.0 K、標準差 0.01\~1.0 K (XCAL 校正)。
* `TMI-L1B` (1998/10/13)：9 個頻道位置相同，亮溫差平均 −0.8\~+0.7 K、標準差 0.02\~0.5 K。
* `ATMS-SDR` (NOAA-20 2025/09/28，Humberto 颶風)：SDR 的 7 個共同頻道位置相同，亮溫差是固定值 (−1.5\~+1.1 K，標準差 0.00 K)；
  TDR 與 L1C 相差 −1.7\~+0.5 K、標準差 0.1\~0.8 K (天線場型修正)。50\~57 GHz 探空頻道 L1C 沒有，無從比對。
* `AMSUA-L1B` (MetOp-B、MetOp-C 2026/04/12)：沒有可對照的產品。定位以海岸線確認 (伊比利半島、法國、英國、西北非都對得上)；
  亮溫只做合理性檢查 (海面 23.8 GHz 約 180\~220 K、陸地約 280 K，探空頻道 213\~254 K)，**沒有與其他產品的數值比對**。
  沒有 MetOp-A (M02) 的樣本。
* `SSMIS-TDR` (F16 2009/10/18 02:27Z，Rick 颶風；對同一軌道的 `NPR.SDRN`，以掃描時間逐條對應)：
  掃描時間與 SDR 完全相同 (原本照舊程式把掃描序號當成時間，已修正；檔尾補 0 到 512 的倍數也已處理)；
  19 個頻道 TA 與 TB 的相關係數都在 0.996 以上，TA − TB 平均 −0.9\~−6.9 K (19V 最大)、91 / 150 / 183 GHz 標準差 0.4\~2.2 K、
  探空頻道 0.3\~0.7 K。37 / 91 / 150 / 183 GHz 與探空頻道的位置與 SDR 相差 1.1 km (0.01 度，即捨入)；
  19 / 22 GHz 的位置與 SDR 相差約 16 km：TDR 有自己的 19 / 22 GHz 經緯度，以它內插到 SDR 的位置時標準差較小
  (19H 4.5 → 3.1 K、19V 2.8 → 1.9 K、22V 2.0 → 1.4 K)，可見 **NOAA SDR 把 19 / 22 GHz 重取樣到 37 GHz 的位置**
  (也就是下面 SDR 對 L1C 的 19 / 22 GHz 標準差降不下來的原因)。只有這一個樣本 (F16)，F17\~F19 未實測。

**PPS L1C 對 NOAA SDR** (同一軌道；兩種產品的定位與校正流程不同，只能確認量級)
* SSM/I F14 1998/10/13：各頻道 Tc − Tb 的標準差 0.5\~0.9 K (平均 −1.8\~+0.7 K，即 XCAL 校正量)；
  兩者的定位相差中位數 3.7 km (L1C 用的是重新定位過的資料)。85 GHz 的 A/B 掃描交錯順序兩邊一致。
* SSMIS F16 2017/09/06：37 GHz 標準差 0.4\~0.7 K、91 / 150 / 183 GHz 1.4\~2.3 K，定位相差 4\~11 km (L1C 各組頻道各有一組
  經緯度，NOAA SDR 的環境頻道共用一組)。19 / 22 GHz 的標準差有 2\~4 K，怎麼對齊都降不下來，
  推測是 NOAA SDR 對這幾個頻道另做了重取樣；未進一步確認。

**無法驗證的部分**
* 色表 `rammb89`：數值是從 RAMMB 成品圖的色條反推的，不是官方公布的定義。
* TDR 天線溫度沒有轉成亮溫。

## 速度 (參考)

2200 × 2333 像素、AMSR2 89 GHz (A/B 合併、cubic)：取樣與上色約 2.4 秒 (多核心、numba)；
第一次執行時 numba 要編譯約 5 秒 (之後有快取)。全球圖 2000 × 778 約 1 秒 (不含讀海岸線)。
gauss 與 cubic 的時間相近 (2048 × 2057 的 WSF-M MWI 89H：取樣、上色、存檔共 1.3 秒)；
沒有 numba 時 gauss 的取樣單核心約 19 秒 (有 numba 單核心 3.6 秒)。
