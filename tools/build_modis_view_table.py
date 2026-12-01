"""由官方 MYD03 / MOD03 建立 MODIS-L0 定位用的視線表 conversion_table/MODIS/aqua_view_table.npz、terra_view_table.npz。

做法：每個像元的視線 (地面點 - 衛星) 轉到衛星本體座標後，依鏡面、偵測器、frame 對所有掃描 (可多個 granule) 平均。
  - 衛星位置與速度用 MYD03 的星曆 (orb_pos / orb_vel，EV center 時)，在 frame 時間上外推 (±0.23 秒，誤差 < 1 m)；
  - 軌道座標系同 sensors/po/modis_l0.orb_frame，再以 MYD03 的 attitude_angles (roll, pitch, yaw) 去掉當時的姿態，
    所以視線表代表名目姿態 (L0 沒有姿態資料，執行時假設為 0)；
  - 地面點的橢球高 = MYD03 的 Height (相對大地水準面) + geoid (官方地形檔的 1° 網格，雙線性內插)。
另存：軌道座標 -> 儀器座標的旋轉 (由 T_inst2ECR 平均，月亮進入太空視窗的判斷用) 與全球 1° geoid 網格 (定位時用)。

用法：python tools/build_modis_view_table.py [--dem-dir 資料夾] MYD03.*.hdf ...   (Aqua；MOD03 = Terra，不可混用)
      geoid 取自地形檔 (python tools/fetch_modis_dem.py；預設 conversion_table/MODIS/dem)。
"""
import argparse
import os
import sys

import numpy as np
from pyhdf.SD import SD

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'sensors', 'po'))
import modis_l0 as M              # noqa: E402

ATTITUDE_SIGN = 1.0               # u_本體 = u_軌道 - s·(θ × u_軌道)，θ = (roll, pitch, yaw)；以多個 granule 交叉驗證決定


def read_geo(path):
    g = SD(path)
    try:
        d = {k: g.select(n)[:] for k, n in (('lat', 'Latitude'), ('lon', 'Longitude'), ('hgt', 'Height'),
                                             ('evs', 'EV start time'), ('evc', 'EV center time'), ('mir', 'Mirror side'),
                                             ('pos', 'orb_pos'), ('vel', 'orb_vel'), ('att', 'attitude_angles'),
                                             ('t2e', 'T_inst2ECR'))}
    finally:
        g.end()
    return d


def frame_state(d, s):
    """第 s 次掃描各 frame 的衛星位置與慣性速度 (ECEF 軸)。"""
    tf = (np.arange(M.NFRAME) - 677) * M.T_FRAME + M.T_CENTER + (d['evs'][s] - d['evc'][s])
    p = d['pos'][s][None] + d['vel'][s][None] * tf[:, None]
    vi = d['vel'][s][None] + np.cross([0., 0., M.OMEGA], p)
    return p, vi


def granule_sums(path, geoid, sign=ATTITUDE_SIGN):
    """一個 MYD03 的視線總和 (2, 10, 1354, 3)、各鏡面的有效數 (2, 10, 1354)、軌道 -> 儀器旋轉的總和與掃描數。"""
    d = read_geo(path)
    nscan = len(d['evs'])
    acc = np.zeros((2, 10, M.NFRAME, 3))
    cnt = np.zeros((2, 10, M.NFRAME))
    rot = np.zeros((3, 3))
    nrot = 0
    for s in range(nscan):
        m = int(d['mir'][s])
        r = np.linalg.norm(d['pos'][s])
        if m not in (0, 1) or d['evs'][s] <= 0 or not 6.5e6 < r < 7.5e6 or d['att'][s][0] < -1:
            continue
        la = d['lat'][s * 10:(s + 1) * 10].astype(float)
        lo = d['lon'][s * 10:(s + 1) * 10].astype(float)
        ok = (np.abs(la) <= 90) & (np.abs(lo) <= 180)
        h = d['hgt'][s * 10:(s + 1) * 10].astype(float) + M.geoid_height(geoid, la, lo)
        G = M.geodetic_to_ecef(la, lo, h)
        p, vi = frame_state(d, s)
        R = M.orb_frame(p, vi)                                   # (1354, 3, 3)，欄 = 軌道座標軸
        dv = G - p[None]
        dv /= np.linalg.norm(dv, axis=-1, keepdims=True)
        u = np.einsum('fji,dfj->dfi', R, dv)                     # 軌道座標
        th = d['att'][s].astype(float)
        u = u - sign * np.cross(th, u)                           # 去掉姿態 (小角度)
        u[~ok] = 0.
        acc[m] += u
        cnt[m] += ok
        pc, vc = d['pos'][s][None], d['vel'][s][None] + np.cross([0., 0., M.OMEGA], d['pos'][s][None])
        rot += d['t2e'][s].T @ M.orb_frame(pc, vc)[0]
        nrot += 1
    return acc, cnt, rot, nrot


def build(paths, geoid, sign=ATTITUDE_SIGN):
    acc = np.zeros((2, 10, M.NFRAME, 3))
    cnt = np.zeros((2, 10, M.NFRAME))
    rot = np.zeros((3, 3))
    for p in paths:
        a, c, r, _ = granule_sums(p, geoid, sign)
        acc += a
        cnt += c
        rot += r
    u = acc / np.maximum(cnt, 1)[..., None]
    u /= np.linalg.norm(u, axis=-1, keepdims=True)
    U, _, Vt = np.linalg.svd(rot)
    return u, U @ Vt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('geo', nargs='+', help='官方 MYD03 / MOD03 (HDF4)')
    ap.add_argument('--dem-dir', default=os.path.join(ROOT, 'conversion_table', 'MODIS', 'dem'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    geoid = M.dem_geoid(a.dem_dir)
    if geoid is None:
        sys.exit('在 %s 找不到官方 MODIS 地形檔 (geoid 用)；請執行 python tools/fetch_modis_dem.py' % a.dem_dir)
    u, orb2inst = build(a.geo, geoid)
    sats = {'TERRA' if os.path.basename(p).upper().startswith('MOD') else 'AQUA' for p in a.geo}
    if len(sats) != 1:
        sys.exit('Aqua (MYD03) 與 Terra (MOD03) 不可混在同一個視線表')
    out = a.out or M.view_table_path(os.path.join(ROOT, 'conversion_table', 'MODIS'), sats.pop())
    np.savez_compressed(out, u=u.astype(np.float32), orb2inst=orb2inst, geoid=geoid.astype(np.int16),
                        source=np.array([os.path.basename(p) for p in a.geo]), attitude_sign=ATTITUDE_SIGN,
                        frame='body (nominal attitude)')
    print('寫入 %s (%d 個 granule)' % (out, len(a.geo)))


if __name__ == '__main__':
    main()
