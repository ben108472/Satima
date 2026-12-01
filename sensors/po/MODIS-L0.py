"""
MODIS-L0 — Aqua / Terra MODIS Level 0 封包 (PDS；LAADS 的 MYD00F / MOD00F.*.PDS、接收站的 P1540064 / P0420064*.PDS，
可為 .bz2 / .gz / .xz)
解封包、定標、定位見 modis_l0.py；畫圖、色表、亮溫換算、500 m / 250 m 經緯度內插沿用 MODIS-L1B。

所需檔案
  - L0：M?D00F.AYYYYDDD.HHMM.*.001.PDS(.bz2 / .xz) (LAADS allData/61/MYD00F、MOD00F，需 Earthdata 帳號；tools/fetch_laads.py)。
    同時間的 .000 (構造記錄) 不需要；依封包內容辨識 (APID 64)，衛星依檔名 (MOD / P042 = Terra，其他 = Aqua)。
  - 定標查找表：conversion_table/MODIS/M?D02_*_LUTs.V*.hdf / .nc ([modis] lut；python tools/fetch_modis_luts.py 下載，免帳號)。
  - 視線表：conversion_table/MODIS/aqua_view_table.npz、terra_view_table.npz (隨程式附；由官方 M?D03 建立，見
    tools/build_modis_view_table.py)。
  - TLE：同 AVHRR-L0 ([tle] dir；python tools/fetch_spacetrack_tle.py AQUA TERRA --from 年 --to 年)。
  - 地形檔 (選用)：conversion_table/MODIS/dem/dem30ARC_*.hdf (官方 MODIS 定位用的 30″ 地形；python tools/fetch_modis_dem.py)。
產品
  紅外線：熱紅外 B20~B36 (B26 除外)，日夜皆可；B27/B28 用水氣色表。
  真實色 (選單 0，250 m；RGB / CORR / WV 同 MODIS-L1B，角度與地形高度自算)。
  反射 (只有白天的掃描有資料，ρ·cosθs，同 MODIS-L1B 的單波段)：B1、B2 (250 m)、B3~B7 (500 m)、
    B8~B19 (含 13lo/13hi、14lo/14hi) 與 B26 (1 km)。飽和、超過縮放上限的像元畫成最亮 (同 MODIS-L1B)。
與官方 L1B 的差異 (2009-11-25 Aqua 16:25 / 03:55、Terra 13:15 / 00:50 的官方 L1B / M?D03 驗證，tests/validate_modis_l0.py；查找表 [modis] lut = "C6.1"；C7 另見 docs/PO.md)
  - 熱紅外：演算法同 OCSSW L1B (C6.1)，亮溫差 RMS ≤ 0.005 K (B21 為 0.23 K，官方整數化的間距)；
    b1 的滑動平均會用資料目錄中前後相鄰的 granule (官方也是)，沒有相鄰檔時邊緣 40 次掃描只用單邊。
  - 反射：22 個波段的差都在整數化間距內 (RMS 0.29 間距)，填值代碼 (飽和、超過縮放範圍、死偵測器…) 100% 相同；
    含 B5~B7、B26 的 SWIR 漏光修正與 B26 的 B5 串音修正。
  - 定位：TLE + 視線表 (由 5 個官方 MYD03 建立，衛星本體座標) + 大地水準面 + 地形 (有地形檔時)。TLE 的沿軌誤差
    約 0.1~0.2 秒，預設加 0.15 秒；資料目錄中有同一軌 (前後 60 分鐘內) 的官方 MYD03 時改用它的星曆求偏移。
    剩下 TLE 的徑向/跨軌誤差：2009 年約 0.15~0.2 km、2026 年約 0.04 km；山區有地形檔時與海面相當。
"""
import datetime
import importlib.util
import os
import sys
from glob import glob

import numpy as np

import avhrr_hrpt as hrpt
import modis_l0 as M
from satima.po import SatReader, obstime, swath, ui
from satima.geo.truecolor.astronomy import sun_angles
from satima.core.i18n import tr


def _load_l1b():
    name = 'satima_sensor_MODIS_L1B'
    mod = sys.modules.get(name)
    if mod is None:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'MODIS-L1B.py')
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
    return mod


l1b = _load_l1b()
_SNIFF = {}
GEO_WINDOW = 60             # 分鐘：資料目錄中這個時間內的官方 MYD03 用來校正 TLE 的沿軌偏移


def sniff(path):
    """(時間, 衛星) 或 None；依檔名推衛星 (MYD / P154 = Aqua，MOD / P042 = Terra)。"""
    try:
        st = os.stat(path)
    except OSError:
        return None
    key = (os.path.abspath(path), st.st_size, st.st_mtime)
    if key not in _SNIFF:
        fp = M.first_packet(path)
        base = os.path.basename(path).upper()
        sat = 'TERRA' if base.startswith(('MOD', 'P042')) else 'AQUA'
        _SNIFF[key] = (fp[1], sat) if fp else None
    return _SNIFF[key]


# ===== 單一檔案 =====
class ModisL0File:

    def __init__(self, fullname):
        s = sniff(fullname)
        if s is None:
            raise ValueError(tr('不是 MODIS L0 封包檔', 'not a MODIS L0 packet file'))
        self.fullname = fullname
        self.time, self.satellite = s
        self.channel = 'L0'
        self.label = os.path.basename(fullname)
        self._pds = None

    def __lt__(self, other):
        return self.time < other.time

    def pds(self):
        if self._pds is None:
            print(tr('解封包 %s ...', 'Decoding %s ...') % self.label)
            self._pds = M.Pds(self.fullname)
            p = self._pds
            if p.nbad:
                print(tr('%s：%d 個封包 checksum 錯誤 (不使用)', '%s: %d packets with checksum errors (dropped)')
                      % (self.label, p.nbad))
        return self._pds

    def release(self):
        self._pds = None


# ===== 讀取器 =====
class ModisL0Reader(SatReader):
    NAME = 'MODIS-L0'
    SENSOR = 'MODIS'
    DESCRIPTION = 'Aqua / Terra MODIS Level 0 (PDS，MYD00F / MOD00F / 接收站；定位需要 TLE)'
    DESCRIPTION_EN = 'Aqua / Terra MODIS Level 0 (PDS, MYD00F / MOD00F / direct broadcast; navigation needs TLEs)'
    SOURCE = 'LAADS'
    GRANULE_SECONDS = 300
    PATTERNS = ('M?D00F.A*.PDS*', 'P*.PDS', 'P*.PDS.*', '*.PDS', '*.PDS.bz2', '*.PDS.gz')
    MULTI_FILE = True

    @classmethod
    def find(cls, folder=None):
        names = set()
        for pattern in cls.PATTERNS:
            names.update(glob(pattern, root_dir=folder))
        out = [n for n in names if sniff(os.path.join(folder, n) if folder else n)]
        return sorted(out, key=cls.sort_key)

    def make_file(self, name):
        return ModisL0File(name)

    def listing(self, f):
        return (f.satellite, f.channel, f.time)

    def source_label(self, segment):
        return 'LAADS' if os.path.basename(segment.files[0].fullname).upper().startswith(('MYD00F', 'MOD00F')) else 'Station'

    # ---- 選單 ----------------------------------------------------------------------------
    def select_band(self):
        self.band = M.band_menu(M.EMISS_BANDS + M.RSB_BANDS, [(0, 'True Color (250m)')])
        self.res = '250m' if self.band == 0 else {'250m': '250m', '500m': '500m'}.get(M.band_group(self.band)[0], '1km')
        self.multifilesflag = len(self.files) >= 2

    def select_variants(self):
        from satima.core.colormaps import ask_colormaps
        if self.band == 0:
            return ui.ask_menu('', l1b.ModisTrueColor.MODE_DESC, tr('選擇真實色模式 (可複選，0 = 全部)：',
                                                                    'Select true color mode: '))
        if self.band in l1b.WV_BANDS:
            return ask_colormaps(self.cfg, 'wv')
        if self.band in M.EMISS_BANDS:
            return ask_colormaps(self.cfg, 'ir')
        return [None]

    # ---- 資料 ----------------------------------------------------------------------------
    def _neighbors(self):
        """資料目錄中緊接在這一段前後的 granule (b1 滑動平均用；官方 L1B 也用前後 granule)。"""
        first, last = self.files[0], self.files[-1]
        before = [f for f in self.all_files if f.satellite == first.satellite and
                  0 < (first.time - f.time).total_seconds() <= self.GRANULE_SECONDS + 60]
        after = [f for f in self.all_files if f.satellite == last.satellite and
                 0 < (f.time - last.time).total_seconds() <= self.GRANULE_SECONDS + 60]
        return before[-1:], after[:1]

    def _tle(self, when):
        tles = hrpt.tle_table(self.cfg)
        items = sorted((x for x in tles.get(M.NORAD[self.files[0].satellite], ()) if hrpt._plausible(x[2])),
                       key=lambda x: abs((x[0] - when).total_seconds()))
        if not items:
            sat = self.files[0].satellite
            raise ValueError(tr('找不到 %s (NORAD %d) 的 TLE，無法定位。請執行 python tools/fetch_spacetrack_tle.py %s '
                                '--from %d --to %d，或把 TLE 檔放到 %s 或資料目錄',
                                'no TLE for %s (NORAD %d); cannot navigate. Run python tools/fetch_spacetrack_tle.py '
                                '%s --from %d --to %d, or put TLE files in %s or the data folder')
                             % (sat, M.NORAD[sat], sat, when.year, when.year, self.cfg.tle.dir))
        epoch, l1, l2 = items[0]
        self.tle_bias = self._bias_from_geo(l1, l2, when)
        age = (when - epoch).total_seconds() / 86400.
        side = tr('觀測前', 'before the observation') if age >= 0 else tr('觀測後', 'after the observation')
        print(tr('TLE epoch %s (%s %.1f 天)；沿軌時間偏移 %+.3f 秒', 'TLE epoch %s (%s by %.1f days); along-track time '
                 'bias %+.3f s') % (epoch.strftime('%Y-%m-%d %H:%M'), side, abs(age), self.tle_bias))
        if abs(age) > float(self.cfg.tle.max_age):
            print(tr('注意：TLE 與觀測相差 %.1f 天 (超過 [tle] max_age = %g)，定位誤差可能達數公里以上',
                     'NOTE: the TLE is %.1f days from the observation (over [tle] max_age = %g); navigation errors may '
                     'reach several km or more') % (abs(age), float(self.cfg.tle.max_age)))
        return l1, l2

    def _bias_from_geo(self, l1, l2, when):
        """資料目錄中有同一軌 (前後 GEO_WINDOW 分鐘內) 的官方 M?D03 (C6.1 或 C7) 時，以其星曆 (orb_pos，EV center 時)
        求 TLE 的沿軌時間偏移；沒有時用該衛星預設的偏移。"""
        sat = self.files[0].satellite
        default = M.TLE_TIME_BIAS_SAT[sat]
        best = None
        for name in glob('%s03.A*.hdf' % M.SAT_PREFIX[sat]) + glob('%s03.A*.nc' % M.SAT_PREFIX[sat]):
            try:
                t = datetime.datetime.strptime(name[7:19], '%Y%j.%H%M')
            except ValueError:
                continue
            gap = abs((t - when).total_seconds())
            if gap <= GEO_WINDOW * 60 and (best is None or gap < best[0]):
                best = (gap, name)
        if best is None:
            return default
        try:
            with l1b.L1BSource(best[1]) as src:
                evc = src.read('EV center time')[0].astype(np.float64)
                pos = src.read('orb_pos')[0].astype(np.float64)
        except Exception as err:
            print(tr('讀 %s 失敗 (%s)，用預設的 TLE 偏移', 'Could not read %s (%s); using the default TLE bias') % (best[1], err))
            return default
        r = np.linalg.norm(pos, axis=1)
        ok = (evc > 0) & (r > 6.5e6) & (r < 7.5e6)
        if ok.sum() < 10:
            return default
        t = evc[ok] + M.NAIVE_1993 - (M.tai_utc(evc[ok][:1] + M.NAIVE_1993)[0] - 27.0)
        o = M.Orbit(l1, l2, t.min(), t.max() + 2.0, bias=0.0)
        p, v = o(t)
        sp = np.linalg.norm(v, axis=1)
        bias = float(((pos[ok] - p) * (v / sp[:, None])).sum(1).mean() / sp.mean())
        if not abs(bias) < 3.0:
            return default
        print(tr('以 %s 的官方星曆校正 TLE：沿軌時間偏移 %+.3f 秒 (預設 %+.2f)',
                 'TLE corrected with the ephemeris in %s: along-track time bias %+.3f s (default %+.2f)')
              % (best[1], bias, default))
        return bias

    def _terrain(self, table_dir, t_ev, mirror, orbit, view):
        """設定 [modis] terrain = true 且有地形檔時的地形視窗 (Terrain)；沒有陸地或不做時 None。"""
        if not self.cfg.modis.terrain:
            return None
        dem_dir = os.path.join(table_dir, 'dem')
        terrain = M.swath_terrain(dem_dir, t_ev, mirror, orbit, view)
        if terrain is None:
            print(tr('沒有官方 MODIS 地形檔 (%s)：定位只算到海平面，山區在掃描邊緣可差數公里 '
                     '(python tools/fetch_modis_dem.py 下載；[modis] terrain = false 可不顯示此訊息)',
                     'No official MODIS DEM (%s): pixels are placed at sea level, which can be off by several km at '
                     'the scan edges over mountains (download with python tools/fetch_modis_dem.py; [modis] terrain = '
                     'false hides this message)') % dem_dir)
            return None
        if terrain.missing and terrain.has_land:
            print(tr('此範圍缺地形檔 %s，那部分視為海平面 (python tools/fetch_modis_dem.py %s)',
                     'DEM tiles %s are missing for this area; treated as sea level there (python '
                     'tools/fetch_modis_dem.py %s)') % (', '.join(terrain.missing), ' '.join(terrain.missing)))
        if not terrain.has_land:
            return None
        print(tr('地形修正：最高 %.0f m', 'Terrain correction: highest point %.0f m') % float(terrain.elev.max()))
        return terrain

    def _scan_window(self, lat, lon):
        """地圖範圍內 (前後各多一次掃描) 的掃描 slice (相對於傳入的掃描)；範圍內沒有資料時 None。"""
        box = swath.swath_box(self.georange, lat, swath.wrap_lon(lon, self.center[1]))
        if box is None:
            return None
        ns = lat.shape[0] // 10
        return slice(max(box[0] // 10 - 1, 0), min((box[1] + 9) // 10 + 1, ns))

    def prepare(self):
        band = self.band
        teb = band in M.EMISS_BANDS
        truecolor = band == 0
        before, after = self._neighbors() if teb else ([], [])
        files = before + list(self.files) + after
        pds = [f.pds() for f in files]
        nseg = [p.nscan for p in pds]
        own = np.zeros(sum(nseg), bool)
        k = 0
        for f, n in zip(files, nseg):
            own[k:k + n] = f in self.files
            k += n
        t_ev = np.concatenate([p.t_ev for p in pds])
        mirror = np.concatenate([p.mirror_side for p in pds]).astype(int)
        day = np.concatenate([p.day for p in pds])
        tels = [p.telemetry() for p in pds]
        tel = {k: np.concatenate([t[k] for t in tels]) for k in tels[0]}
        tai = float(np.nanmedian(np.concatenate([p.tai93() for p in pds])))
        table_dir = os.path.join(self.cfg.general.conversion_table_dir, 'MODIS')
        choice = self.cfg.modis.lut
        sat = self.files[0].satellite
        path = M.lut_path(table_dir, 'emiss', choice, sat)
        fam, ver, _ = M.lut_version(os.path.basename(path))
        print(tr('定標查找表：%s V%s ([modis] lut = "%s")', 'Calibration LUTs: %s V%s ([modis] lut = "%s")')
              % (M.LUT_FAMILIES[fam], ver, choice))
        emiss = M.load_lut(path, tai)
        qa = M.load_lut(M.lut_path(table_dir, 'qa', choice, sat), tai)
        T = M.temperatures(tel, emiss, sat)
        view = dict(np.load(M.view_table_path(table_dir, sat)))
        l1, l2 = self._tle(self.files[0].time)
        orbit = M.Orbit(l1, l2, np.nanmin(t_ev), np.nanmax(t_ev) + 2.0, bias=self.tle_bias)
        moon = M.moon_in_sv(qa, M.moon_vectors(np.nan_to_num(t_ev, nan=np.nanmin(t_ev)), orbit, view))
        if moon.any():
            print(tr('月亮在太空視窗內的掃描 %d 次：太空平均改用最低 N 個 frame (同 L1B)',
                     '%d scans with the Moon in the space-view port: lowest-N space-view average (as in L1B)')
                  % int(moon.any(1).sum()))
        dead = None if truecolor else M.dead_detectors(qa, band)
        if dead is not None and dead.any():
            print(tr('B%s 的死偵測器 (QA LUT)：%s，設為無資料', 'B%s dead detectors (QA LUT): %s; set to no data')
                  % (band, list(np.where(dead)[0] + 1)))

        # ---- 1 km 定位：先做，之後只定標地圖範圍內的掃描 (省記憶體與時間) ----
        idx = np.where(own)[0]
        terrain = self._terrain(table_dir, t_ev[idx], mirror[idx], orbit, view)
        lat, lon, satz, vaz, hgt = M.locate(t_ev[idx], mirror[idx], orbit, view, terrain=terrain, angles=True)
        win = self._scan_window(lat, lon)
        if win is None:
            print(tr('地圖範圍內沒有這一段的資料', 'No data of this segment inside the map area'))
            for f in files:
                f.release()
            return False
        rows = slice(win.start * 10, win.stop * 10)
        idx = idx[win]
        lat, lon, satz, vaz, hgt = (a[rows] for a in (lat, lon, satz, vaz, hgt))
        if not teb and not day[idx].any():
            print(tr('地圖範圍內全是夜間掃描，沒有可見光資料', 'Only night scans inside the map area; no visible data'))
            return False

        if teb:
            planck = M.Planck(emiss)
            ev = np.concatenate([p.ev(band) for p in pds])
            obc = (np.concatenate([p.obc(band, M.CAL_BB) for p in pds]), np.concatenate([p.obc(band, M.CAL_SV) for p in pds]))
            xt_bb, xt_ev = M.teb_crosstalk(band, emiss, lambda b: np.concatenate([p.ev(b) for p in pds]),
                                           lambda b, t: np.concatenate([p.obc(b, t) for p in pds]),
                                           lambda b: moon[:, M.BAND38.index(b)])
            if xt_ev is not None:
                print(tr('B%d 的電子串音修正 (%s)', 'B%d electronic crosstalk correction (%s)') % (band, M.xt_group(band, emiss)))
            coef = M.teb_b1(band, obc, mirror, T, emiss, planck, moon=moon[:, M.BAND38.index(band)], t_ev=t_ev,
                            dn_bb_xt=xt_bb)
            L = M.teb_radiance(band, ev, mirror, coef, dead=dead, dn_xt=xt_ev)
            L = L.reshape(-1, 10, M.NFRAME)[idx].reshape(-1, M.NFRAME)
            f = l1b.ModisFile.__new__(l1b.ModisFile)
            f.satellite = sat
            with np.errstate(invalid='ignore', divide='ignore'):
                data = f.brightness_temperature(band, L.astype(np.float64)) - 273.15
        else:
            refl = M.load_lut(M.lut_path(table_dir, 'refl', choice, sat), tai)
            Tw = {k: (v[..., idx] if k == 'T_fp' else v[idx]) for k, v in T.items()}
            dn_x = None
            if band in M.SWIR_INDEX:                              # SWIR 漏光修正：Aqua 用 B25、Terra 用 B28 的 dn (LUT)
                xb = int(np.ravel(refl['SWIR_OOB_corr_sending_band'])[0])
                cx = M.teb_b1(xb, (np.concatenate([p.obc(xb, M.CAL_BB) for p in pds])[idx],
                                   np.concatenate([p.obc(xb, M.CAL_SV) for p in pds])[idx]), mirror[idx], Tw, emiss,
                              M.Planck(emiss))
                ex = np.concatenate([p.ev(xb) for p in pds])[idx]
                dn_x = ex.astype(np.float64) - cx['DN_sv'][:, :, None]
                dn_x[ex >= 4095] = np.nan

            def calibrate(b):
                return M.rsb_reflectance(b, np.concatenate([p.ev(b) for p in pds])[idx],
                                         np.concatenate([p.obc(b, M.CAL_SV) for p in pds])[idx], mirror[idx], Tw, refl,
                                         tai, dn_x=dn_x, moon=moon[idx, M.BAND38.index(b)], dead=M.dead_detectors(qa, b),
                                         dead_sub=M.dead_subframes(qa, b))

            def values(b, r, code, fill):
                v = (M.rsb_values if fill is None else M.rsb_display)(r, code, M.rsb_scaling(b, refl, tai,
                                                                                           M.dead_detectors(qa, b)))
                ndet = M.GROUPS[M.band_group(b)[0]][0]
                v = v.reshape(-1, ndet, v.shape[-1])
                v[~day[idx]] = np.nan if fill is None else fill
                return v.reshape(-1, v.shape[-1])
            if truecolor:                                         # R/G/B = B1 (250 m)、B4、B3 (500 m)
                rgb = {b: values(b, *calibrate(b), None) for b in (1, 4, 3)}
                geo = l1b.ModisGeo(lat.astype(np.float32), lon.astype(np.float32), satz.astype(np.float32))
                tc = t_ev[idx] + M.T_CENTER
                tt = np.repeat(np.datetime64(M.EPOCH_1958, 'us') + (np.nan_to_num(tc) * 1e6).astype('timedelta64[us]'),
                               10)[:, None] + np.zeros((1, M.NFRAME), 'timedelta64[us]')
                sza, saz = sun_angles(tt, lon, lat)
                self.tc = L0TrueColor(rgb[1], rgb[4], rgb[3], geo,
                                      dict(sza=sza, saz=saz, vza=satz, vaz=vaz, height=hgt))
                data = None
            else:
                r, code = calibrate(band)
                if band == 26:                                    # B5 -> B26 串音修正
                    r5, c5 = calibrate(5)
                    r, code = M.band26_crosstalk(r, code, r5, c5, refl, tai, dead, M.dead_detectors(qa, 5))
                data = values(band, r, code, 0.)
        factor = {'250m': 4, '500m': 2}.get(self.res, 1)
        if factor > 1:
            lat, lon = l1b.ModisGeo(lat, lon, satz).to_fine(factor)
        sel = np.isfinite(t_ev[idx])
        rows_per_scan = lat.shape[0] // len(idx)
        tc = t_ev[idx] + M.T_CENTER
        rowtime = obstime.per_scan(np.datetime64(M.EPOCH_1958, 'us') + (np.nan_to_num(tc) * 1e6).astype('timedelta64[us]'),
                                   lat.shape[0])
        rowtime[np.repeat(~sel, rows_per_scan)] = obstime.NAT
        for f in files:
            f.release()
        if self.multifilesflag:
            print(tr('已合併 %d 個片段 (地圖範圍內 %d 次掃描)：', 'Merged %d granules (%d scans inside the map area):')
                  % (len(self.files), len(idx)), lat.shape)
        if self.slice_swath(lat, lon) is None:
            return False
        self.data = None if truecolor else self.crop(data)
        self.time = self.center_time(rowtime)
        if teb:
            self.report_eyetemp(self.data)
        return True

    def plot(self, canvas, variant):
        if self.band == 0:
            mode = l1b.ModisTrueColor.MODES[variant]
            l1b.ModisFile.plot_rgb(canvas, self.lats, self.lons, self.crop(self.tc.compute(variant)))
            return dict(band='TrueColor', colorbar=mode, label='TRUE COLOR %s' % mode)
        if self.band in M.EMISS_BANDS:
            cm = canvas.bt_mesh(self.lons, self.lats, self.data, variant)
        else:
            canvas.mesh(self.lons, self.lats, self.data, cmap='gray', vmin=0., vmax=1.)
            cm = ''
        return dict(band=M.band_label(self.band), colorbar=cm, label=M.band_label(self.band))


class L0TrueColor(l1b.ModisTrueColor):
    """MODIS-L0 的真實色：輸入改為 L0 定標的 B1 (250 m)、B4 / B3 (500 m) 與自算的 1 km 定位、太陽與衛星角度、地形高度；
    太陽天頂角校正、CREFL、B1 比值銳化與增強同 MODIS-L1B。"""

    def __init__(self, red, green, blue, geo, ang):
        self.factor = 4
        self._rgb = (red, green, blue)
        self._geo = (geo, ang)
        self._linear = {}

    def bands(self):
        return self._rgb

    def geo_angles(self):
        return self._geo


READER = ModisL0Reader
