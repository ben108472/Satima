"""MODIS-L0 對官方產品的驗證：同一個 granule 的 L0 (MYD00F) 與官方 L1B (MYD021KM / 02HKM / 02QKM) + MYD03 逐像素比對。

  python tests/validate_modis_l0.py <MYD00F ...001.PDS(.bz2)> <資料夾 (官方 MYD02*/MYD03 同時間的檔)> [--bands 31,1,...] [--lut C6.1|C7|OC|版本號] [--lut-dir 資料夾]
報告：
  - 熱紅外各波段亮溫差 (Satima 的 tcs/tci 換算) 的平均、RMS、99 百分位
  - 反射波段 ρ·cosθs 的相對差
  - 定位：(a) TLE 預設偏移 (實際使用的情況)；(b) 以官方星曆擬合的偏移 (只看儀器模型) 與官方經緯度的距離
  - 月亮向量與 MYD03 'Moon Vector' 的角度差
"""
import argparse
import glob
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'sensors', 'po'))
import avhrr_hrpt as hrpt          # noqa: E402
import modis_l0 as M              # noqa: E402

LUT_DIR = os.path.join(ROOT, 'conversion_table', 'MODIS')


_L1B = None


def l1b_module():
    """sensors/po/MODIS-L1B.py (讀官方 L1B 的讀取器；亮溫換算與 C6.1 / C7 兩種格式的讀檔共用它)。"""
    global _L1B
    if _L1B is None:
        import importlib.util
        spec = importlib.util.spec_from_file_location('mh4', os.path.join(ROOT, 'sensors', 'po', 'MODIS-L1B.py'))
        _L1B = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_L1B)
    return _L1B


class SD:
    """pyhdf.SD 介面的替身：C6.1 (HDF4) 與 C7 (netCDF) 的官方檔都可讀 (MODIS-L1B 的 L1BSource)。"""

    def __init__(self, path):
        self.src = l1b_module().L1BSource(path).__enter__()

    def select(self, name):
        v, at = self.src.var(name)

        class Var:
            def __getitem__(self, k):
                return np.asarray(v[k])

            def attributes(self):
                return dict(at)
        return Var()


SAT = 'AQUA'


def bt_aqua(band, L):
    """Satima MODIS-L1B 的亮溫換算 (OCSSW modis_bright 的 cwn / tcs / tci)。"""
    mod = l1b_module()
    f = mod.ModisFile.__new__(mod.ModisFile)
    f.satellite = SAT
    with np.errstate(invalid='ignore', divide='ignore'):
        return f.brightness_temperature(band, L)


def gdist(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('l0')
    ap.add_argument('folder')
    ap.add_argument('--bands', default='')
    ap.add_argument('--lut', default='C6.1', help='查找表種類或版本號 (同設定檔 [modis] lut)')
    ap.add_argument('--lut-dir', default=LUT_DIR, help='MYD02_*_LUTs*.hdf 所在資料夾 (預設 conversion_table/MODIS)')
    a = ap.parse_args()
    tag = os.path.basename(a.l0).split('.')[1] + '.' + os.path.basename(a.l0).split('.')[2]
    coll = '007' if M.normalize_lut_choice(a.lut) == 'C7' or str(a.lut).startswith('7.') else '061'
    P = 'MOD' if os.path.basename(a.l0).upper().startswith('MOD') else 'MYD'
    global SAT
    SAT = 'TERRA' if P == 'MOD' else 'AQUA'

    def find(prod):
        hits = sorted(f for f in glob.glob(os.path.join(a.folder, '%s%s.%s.%s.*' % (P, prod, tag, coll)))
                      if f.endswith(('.hdf', '.nc')))
        return hits[-1] if hits else None
    geo = find('03')
    print('官方檔：collection %s (%s)' % (coll, os.path.basename(geo) if geo else '沒有定位檔'))
    pds = M.Pds(a.l0)
    print('L0：%d 次掃描、%d 個封包 checksum 錯誤、白天掃描 %d' % (pds.nscan, pds.nbad, pds.day.sum()))
    g = SD(geo)
    evs = g.select('EV start time')[:]
    t93 = pds.tai93()
    # L0 與官方 granule 的掃描不一定同一次開始 (例如 L0 多一次前一個 granule 的掃描)：依 EV 起始時間對齊
    o = int(np.nanargmin(np.abs(t93 - evs[evs > 0][0]))) - int(np.argmax(evs > 0))
    o = max(o, 0)
    n = min(len(evs), pds.nscan - o)
    if o:
        print('L0 的第 %d 次掃描對應官方的第 1 次' % (o + 1))
    print('EV 起始時間與 MYD03 差：最大 %.4f 秒；鏡面一致：%s' % (
        np.nanmax(np.abs(t93[o:o + n] - evs[:n])), np.array_equal(pds.mirror_side[o:o + n], g.select('Mirror side')[:][:n])))
    tai = float(np.nanmedian(t93))
    print('查找表：%s' % os.path.basename(M.lut_path(a.lut_dir, 'refl', a.lut, SAT)))
    emiss = M.load_lut(M.lut_path(a.lut_dir, 'emiss', a.lut, SAT), tai)
    refl = M.load_lut(M.lut_path(a.lut_dir, 'refl', a.lut, SAT), tai)
    qa = M.load_lut(M.lut_path(a.lut_dir, 'qa', a.lut, SAT), tai)
    tel = pds.telemetry()
    T = M.temperatures(tel, emiss, SAT)
    print('T_bb %.3f  T_mir %.2f  T_cav %.2f  T_ins %.2f  T_fp %s' % (
        T['T_bb'].mean(), T['T_mir'].mean(), T['T_cav'].mean(), T['T_ins'].mean(), np.round(T['T_fp'].mean(1), 2)))
    # 定位
    view = dict(np.load(M.view_table_path(LUT_DIR, SAT)))
    when = pds.start
    tles = hrpt.load_tles([os.path.join(ROOT, 'tle')])
    items = [x for x in tles.get(M.NORAD[SAT], ()) if hrpt._plausible(x[2])]
    _, l1, l2 = min(items, key=lambda x: abs((x[0] - when).total_seconds()))
    lat0 = g.select('Latitude')[:].astype(float)
    lon0 = g.select('Longitude')[:].astype(float)
    hgt = g.select('Height')[:].astype(float)
    pos = g.select('orb_pos')[:]
    evc = g.select('EV center time')[:]
    t_c = evc + M.NAIVE_1993 - (float(M.tai_utc(pds.t_ev[:1])[0]) - 27)
    orb0 = M.Orbit(l1, l2, np.nanmin(pds.t_ev), np.nanmax(pds.t_ev) + 2, bias=0)
    p, v = orb0(t_c[:n])
    sp = np.linalg.norm(v, axis=1)
    fit = float(((pos[:n] - p) * (v / sp[:, None])).sum(1).mean() / sp.mean())
    sea = hgt[:n * 10] <= 0
    for name, bias in (('預設偏移 %.2f s' % M.TLE_TIME_BIAS, M.TLE_TIME_BIAS), ('官方星曆擬合 %.3f s' % fit, fit)):
        orb = M.Orbit(l1, l2, np.nanmin(pds.t_ev), np.nanmax(pds.t_ev) + 2, bias=bias)
        ter = M.swath_terrain(os.path.join(a.lut_dir, 'dem'), pds.t_ev[o:o + n], pds.mirror_side[o:o + n], orb, view)
        lat, lon, satz = M.locate(pds.t_ev[o:o + n], pds.mirror_side[o:o + n], orb, view,
                                  terrain=ter if ter is not None and ter.has_land else None)
        d = gdist(lat, lon, lat0[:n * 10], lon0[:n * 10])
        land = hgt[:n * 10] > 200
        print('定位 (%s，%s)：海面平均 %.3f km、95%% %.3f、最大 %.3f；陸地 (>200 m) 平均 %.3f km' % (
            name, '地形修正' if ter is not None and ter.has_land else '無地形', np.nanmean(d[sea]),
            np.nanpercentile(d[sea], 95), np.nanmax(d[sea]), np.nanmean(d[land]) if land.any() else np.nan))
    sz0 = g.select('SensorZenith')[:][:n * 10] * 0.01
    print('衛星天頂角差：平均 %.3f°、最大 %.3f°' % (np.nanmean(np.abs(satz - sz0)), np.nanmax(np.abs(satz - sz0))))
    mv = M.moon_vectors(pds.t_ev[o:o + n], orb, view)
    mv0 = g.select('Moon Vector')[:][:n]
    ang = np.degrees(np.arccos(np.clip((mv * mv0).sum(1) / np.linalg.norm(mv0, axis=1), -1, 1)))
    print('月亮向量與 MYD03 的角度差：平均 %.3f°、最大 %.3f°' % (ang.mean(), ang.max()))
    moon = M.moon_in_sv(qa, mv)
    print('月亮在太空視窗內的掃描：%d (官方向量算 %d)' % (moon.any(1).sum(), M.moon_in_sv(qa, mv0).any(1).sum()))
    # 熱紅外
    bands = [M.parse_band(b) for b in a.bands.split(',') if b] if a.bands else M.EMISS_BANDS
    f1 = find('021KM')
    if f1 and any(b in M.EMISS_BANDS for b in bands):
        h = SD(f1)
        sds = h.select('EV_1KM_Emissive')
        at = sds.attributes()
        names = [int(x) for x in at['band_names'].split(',')]
        planck = M.Planck(emiss)
        print('%4s %9s %9s %9s %8s' % ('band', 'dBT mean', 'dBT rms', 'dBT p99', 'valid%'))
        for b in [b for b in bands if b in M.EMISS_BANDS]:
            i = names.index(b)
            si = sds[i].astype(float)[:n * 10]
            L0 = np.where(si <= 32767, (si - at['radiance_offsets'][i]) * at['radiance_scales'][i], np.nan)
            ev = pds.ev(b)[o:o + n]
            obc = (pds.obc(b, M.CAL_BB)[o:o + n], pds.obc(b, M.CAL_SV)[o:o + n])
            xt_bb, xt_ev = M.teb_crosstalk(b, emiss, lambda x: pds.ev(x)[o:o + n], lambda x, t: pds.obc(x, t)[o:o + n],
                                           lambda x: moon[:, M.BAND38.index(x)])
            coef = M.teb_b1(b, obc, pds.mirror_side[o:o + n], {k: (v[..., o:o + n] if k == 'T_fp' else v[o:o + n]) for k, v in T.items()},
                            emiss, planck, moon=moon[:, 21 + M.GROUPS['1kmnight'][2].index(b)], dn_bb_xt=xt_bb)
            L = M.teb_radiance(b, ev, pds.mirror_side[o:o + n], coef, dead=M.dead_detectors(qa, b), dn_xt=xt_ev)
            bt1, bt0 = bt_aqua(b, L.astype(float)), bt_aqua(b, L0)
            m = np.isfinite(bt1) & np.isfinite(bt0)
            dd = (bt1 - bt0)[m]
            print('%4d %9.4f %9.4f %9.4f %8.2f' % (b, dd.mean(), np.sqrt((dd ** 2).mean()), np.percentile(np.abs(dd), 99),
                                                  100 * m.mean()))
    # 反射
    rb = [b for b in bands if b in M.RSB_BANDS]
    if rb and pds.day.any():
        Tn = {k: (v[..., o:o + n] if k == 'T_fp' else v[o:o + n]) for k, v in T.items()}
        xb = int(np.ravel(refl['SWIR_OOB_corr_sending_band'])[0])          # SWIR 漏光修正的發送波段 (Aqua 25、Terra 28)
        c25 = M.teb_b1(xb, (pds.obc(xb, M.CAL_BB)[o:o + n], pds.obc(xb, M.CAL_SV)[o:o + n]), pds.mirror_side[o:o + n], Tn, emiss,
                       M.Planck(emiss))
        e25 = pds.ev(xb)[o:o + n]
        dn25 = e25.astype(float) - c25['DN_sv'][:, :, None]
        dn25[e25 >= 4095] = np.nan

        def l0_refl(b):
            return M.rsb_reflectance(b, pds.ev(b)[o:o + n], pds.obc(b, M.CAL_SV)[o:o + n], pds.mirror_side[o:o + n], Tn, refl, tai,
                                     dn_x=dn25, moon=moon[:, M.BAND38.index(b)], dead=M.dead_detectors(qa, b),
                                     dead_sub=M.dead_subframes(qa, b))
        for b in rb:
            g = M.band_group(b)[0]
            prod, sds_name = {'250m': ('02QKM', 'EV_250_RefSB'), '500m': ('02HKM', 'EV_500_RefSB')}.get(
                g, ('021KM', 'EV_1KM_RefSB'))
            fn = find(prod)
            if not fn:
                print('沒有 %s，略過 B%s' % (prod, b))
                continue
            h = SD(fn)
            sds = h.select(sds_name)
            at = sds.attributes()
            names = [x.strip() for x in at['band_names'].split(',')]
            i = names.index(str(b))
            ndet = M.GROUPS[g][0]
            si = sds[i].astype(float)[:n * ndet]
            r0 = np.where(si <= 32767, (si - at['reflectance_offsets'][i]) * at['reflectance_scales'][i], np.nan)
            r1, c1 = l0_refl(b)
            if b == 26:
                r5, c5 = l0_refl(5)
                r1, c1 = M.band26_crosstalk(r1, c1, r5, c5, refl, tai, M.dead_detectors(qa, 26), M.dead_detectors(qa, 5))
            sc = M.rsb_scaling(b, refl, tai, M.dead_detectors(qa, b))
            m = np.isfinite(r1) & np.isfinite(r0) & (c1 == 0) & (r0 > 0.01)
            rel = ((r1 - r0) / r0)[m]
            dq = (r1 - r0)[m] / at['reflectance_scales'][i]
            print('B%-4s ρcosθ 相對差 平均 %.5f、RMS %.5f；差 (以整數化間距計) RMS %.3f、最大 %.3f；官方 scale 與 L0 比 %.6f' % (
                b, rel.mean(), np.sqrt((rel ** 2).mean()), np.sqrt((dq ** 2).mean()), np.abs(dq).max(),
                at['reflectance_scales'][i] / sc['refl_scale']))
            code0 = np.where(si <= 32767, 0, si).astype(int)
            same = (code0 == c1)
            print('      填值代碼一致 %.4f%%' % (100 * same.mean()), end='')
            bad = ~same
            if bad.any():
                pairs, cnt = np.unique(np.stack([code0[bad], c1[bad]], 1), axis=0, return_counts=True)
                print('；不一致 (官方→L0)：' + '、'.join('%d→%d ×%d' % (p[0], p[1], k) for p, k in
                                                   sorted(zip(pairs.tolist(), cnt), key=lambda x: -x[1])[:6]))
            else:
                print()

if __name__ == '__main__':
    main()
