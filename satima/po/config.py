"""極軌成像儀 (PO) 自己的設定：預設值與檢查

共同設定 (目錄、地圖、海岸線、圖片大小、標題、標註、檔名 …) 的預設值與讀取方式見 satima/core/config.py；
這裡的 DEFAULTS 只列 PO 才有的幾節，以及與共同預設值不同的項目。設定檔為 Satima.toml + Satima-PO.toml。
"""
from ..core.config import (HOME, MAX_SCALE, _is_num, check_colormaps, effective, fail, image_size,  # noqa: F401
                           unwrap)

KIND = 'po'
PROJECTIONS = ('merc', 'cyl', 'lcc')

_BW = {'name': 'BW', 'mpl': 'gray_r', 'vmin': -80.0, 'vmax': 50.0}

DEFAULTS = {
    # ---- 與共同預設值不同的項目 ----
    'general': {
        'range_warning': 20.0,               # 緯度 / 經度範圍 (中心往外的半寬) 超過此值時提醒記憶體用量；0 = 不提醒
    },
    'coastline': {'color': '#00BB00', 'linewidth': 0.5},
    'image': {'max_size': 10000},
    'title': {'ask': True},                  # 原本的 Picname：預設會詢問
    # ---- PO 才有的設定 ----
    'swath': {
        'merge': 'ask',                      # 一次選到時間相接的多個長檔 (整圈、半圈) 時合併成一張："ask" / true / false
                                             # (幾分鐘以內的短片段一律自動接成一筆，不受這裡影響)
        'merge_gap': 600.0,                  # 兩個檔的間隔在幾秒內視為同一段
    },
    'tle': {
        'dir': 'tle',                        # AVHRR-L0 (HRPT 原始框) 定位用的 TLE 目錄；相對路徑以 Satima.py 所在目錄為準
        'max_age': 5.0,                      # TLE epoch 與觀測時間相差超過幾天時警告
        'station_l1b': True,                 # 接收站 (千葉等) 的 AVHRR 1b 也以 TLE 重新定位；false = 用檔內的定位
        'gac': True,                         # KLM 格式 (NOAA-15 以後) 的 GAC 也以 TLE 重新定位；false = 用檔內的定位
    },
    'hrpt': {
        'repair': False,                     # AVHRR-L0：讀取時修復接收錯誤，只糾錯 (位元翻回、重新對齊、時間碼)，不產生估計值
    },
    'modis': {
        'lut': 'C6.1',                       # MODIS-L0 的定標查找表："C6.1" / "C7" / "OC" 或完整版本號
        'terrain': True,                     # 有官方 MODIS 地形檔 (conversion_table/MODIS/dem) 時做地形修正
    },
    'sgli': {
        'saturation': 'max',                 # SGLI 單頻道 (VN / SW / PI) 飽和像元的畫法："max" / "value" / "nan" / "lowgain"
        'saturation_warning': 30.0,          # 裁切範圍內飽和像元超過此百分比時建議改用不飽和的頻道；0 = 不提醒
    },
    'landsat': {
        'saturation': 'max',                 # Landsat 單波段飽和像元的畫法："max" / "value" / "nan"
        'pansharpen': True,                  # ETM+ / OLI 真實色在小範圍 (輸出比 30 m 細) 時以 B8 (15 m) 全色銳化
        'cloud_white': 1.3,                  # 真實色 CLOUD 模式畫成全白的反射率 (太陽天頂角與 Rayleigh 校正後)
        'tc_saturated': 'white',             # 真實色三個通道都飽和處："white" / "gray" / "swir" (後兩者非量測值)
    },
    'slstr': {
        's8_cold': 's9',                     # SLSTR S8 冷端無訊號 (約 −70 °C 以下) 的像元："s9" 以 S9 推估 / "floor" / "nan"
    },
    'cai': {
        'brightness': 0.9,                   # GOSAT-2 CAI-2 真實色的亮度係數 (乘在校正後的線性反射率上；1 = 不調整)
    },
    'eyetemp': {
        'enable': True,                      # 紅外線頻道：印出中心點附近的最高亮溫
        'radius_deg': 0.5,
        'legacy_counts': False,
    },
    'colormap': {
        'ir': [dict(_BW),
               {'name': 'BD', 'file': 'bd'},
               {'name': 'CycloneCenter', 'file': 'cc'},
               {'name': 'RBTOP', 'file': 'rbtop'},
               {'name': 'CWB NPP_VIIRS', 'file': 'cwbm'},
               {'name': 'NRLCOLOR', 'file': 'color'},
               {'name': 'NHC', 'file': 'nhc'},
               {'name': 'RAMMB', 'file': 'rammb'},
               {'name': 'OTT', 'file': 'ott'},
               {'name': 'AVN', 'file': 'avn'},
               {'name': 'RB', 'file': 'rb'},
               {'name': 'MB', 'file': 'mb'},
               {'name': 'CA', 'file': 'ca'}],
        'wv': [dict(_BW),
               {'name': 'NRL', 'file': 'nrl'},
               {'name': 'SSD', 'file': 'ssd'},
               {'name': 'NOAA', 'file': 'noaa'}],
    },
}

SGLI_SATURATION = ('max', 'value', 'nan', 'lowgain')     # [sgli] saturation 可用的值
LANDSAT_SATURATION = ('max', 'value', 'nan')            # [landsat] saturation 可用的值
LANDSAT_TC_SATURATED = ('white', 'gray', 'swir')        # [landsat] tc_saturated 可用的值
SLSTR_S8_COLD = ('s9', 'floor', 'nan')                  # [slstr] s8_cold 可用的值

# Satima-PO 舊設定檔的鍵 -> 整合版的寫法
_MOVED = (('output', 'facecolor', '[image] background'), ('output', 'ask_title', '[title] ask'),
          ('output', 'title', '[title] default'), ('coastline', 'resolution', '[map] resolution'))


def validate(cfg):
    """PO 各節的檢查 (共同的部分已由 core.config.validate 檢查)。"""
    for section, key, new in _MOVED:
        if key in cfg.get(section, {}):
            fail('[%s] %s 已改為 %s (Satima-PO 舊設定檔的寫法)', '[%s] %s is now %s (old Satima-PO config key)',
                 section, key, new)
    w = cfg.general.range_warning
    if not (_is_num(w) and w >= 0):
        fail('[general] range_warning 須為 0 以上的數值 (目前為 %r)', '[general] range_warning must be a number >= 0 (got %r)', w)
    sw = cfg.swath
    if not (isinstance(sw.merge, bool) or str(sw.merge).strip().lower() == 'ask'):
        fail('[swath] merge 須為 "ask"、true 或 false (目前為 %r)', '[swath] merge must be "ask", true or false (got %r)',
             sw.merge)
    if not (_is_num(sw.merge_gap) and sw.merge_gap >= 0):
        fail('[swath] merge_gap 須為 0 以上的秒數 (目前為 %r)', '[swath] merge_gap must be seconds >= 0 (got %r)',
             sw.merge_gap)
    t = cfg.tle
    if not isinstance(t.dir, str):
        fail('[tle] dir 須為字串 (目前為 %r)', '[tle] dir must be a string (got %r)', t.dir)
    if not isinstance(t.station_l1b, bool):
        fail('[tle] station_l1b 須為 true 或 false (目前為 %r)', '[tle] station_l1b must be true or false (got %r)',
             t.station_l1b)
    if not isinstance(t.gac, bool):
        fail('[tle] gac 須為 true 或 false (目前為 %r)', '[tle] gac must be true or false (got %r)', t.gac)
    if not (_is_num(t.max_age) and t.max_age > 0):
        fail('[tle] max_age 須為正數 (天；目前為 %r)', '[tle] max_age must be a positive number of days (got %r)',
             t.max_age)
    if not isinstance(cfg.hrpt.repair, bool):
        fail('[hrpt] repair 須為 true 或 false (目前為 %r)', '[hrpt] repair must be true or false (got %r)', cfg.hrpt.repair)
    m = cfg.modis
    if not (isinstance(m.lut, str) and m.lut.strip()):
        fail('[modis] lut 須為字串，例如 "C6.1"、"C7"、"OC" 或版本號 (目前為 %r)',
             '[modis] lut must be a string such as "C6.1", "C7", "OC" or a version number (got %r)', m.lut)
    if not isinstance(m.terrain, bool):
        fail('[modis] terrain 須為 true 或 false (目前為 %r)', '[modis] terrain must be true or false (got %r)', m.terrain)
    g = cfg.sgli
    if str(g.saturation).strip().lower() not in SGLI_SATURATION:
        fail('[sgli] saturation 須為 %s 之一 (目前為 %r)', '[sgli] saturation must be one of %s (got %r)',
             ' / '.join('"%s"' % k for k in SGLI_SATURATION), g.saturation)
    if not (_is_num(g.saturation_warning) and 0 <= g.saturation_warning <= 100):
        fail('[sgli] saturation_warning 須為 0～100 的百分比 (目前為 %r)',
             '[sgli] saturation_warning must be a percentage from 0 to 100 (got %r)', g.saturation_warning)
    if str(cfg.landsat.saturation).strip().lower() not in LANDSAT_SATURATION:
        fail('[landsat] saturation 須為 %s 之一 (目前為 %r)', '[landsat] saturation must be one of %s (got %r)',
             ' / '.join('"%s"' % k for k in LANDSAT_SATURATION), cfg.landsat.saturation)
    if not (_is_num(cfg.landsat.cloud_white) and 0.5 <= cfg.landsat.cloud_white <= 3.0):
        fail('[landsat] cloud_white 須為 0.5～3.0 的反射率 (目前為 %r)',
             '[landsat] cloud_white must be a reflectance from 0.5 to 3.0 (got %r)', cfg.landsat.cloud_white)
    if str(cfg.landsat.tc_saturated).strip().lower() not in LANDSAT_TC_SATURATED:
        fail('[landsat] tc_saturated 須為 %s 之一 (目前為 %r)', '[landsat] tc_saturated must be one of %s (got %r)',
             ' / '.join('"%s"' % k for k in LANDSAT_TC_SATURATED), cfg.landsat.tc_saturated)
    if not isinstance(cfg.landsat.pansharpen, bool):
        fail('[landsat] pansharpen 須為 true 或 false (目前為 %r)', '[landsat] pansharpen must be true or false (got %r)',
             cfg.landsat.pansharpen)
    if str(cfg.slstr.s8_cold).strip().lower() not in SLSTR_S8_COLD:
        fail('[slstr] s8_cold 須為 %s 之一 (目前為 %r)', '[slstr] s8_cold must be one of %s (got %r)',
             ' / '.join('"%s"' % k for k in SLSTR_S8_COLD), cfg.slstr.s8_cold)
    if not (_is_num(cfg.cai.brightness) and 0.3 <= cfg.cai.brightness <= 2.0):
        fail('[cai] brightness 須為 0.3～2.0 的係數 (目前為 %r)',
             '[cai] brightness must be a factor from 0.3 to 2.0 (got %r)', cfg.cai.brightness)
    e = cfg.eyetemp
    if not (_is_num(e.radius_deg) and e.radius_deg > 0):
        fail('[eyetemp] radius_deg 須為正數 (目前為 %r)', '[eyetemp] radius_deg must be a positive number (got %r)',
             e.radius_deg)
    check_colormaps(cfg, ('ir', 'wv'))
