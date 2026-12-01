"""下載官方 MODIS 地形檔 (MODIS 定位用的 SDP Toolkit DEM_1KM，30″) 到 conversion_table/MODIS/dem/，供 MODIS-L0 地形修正。

  python tools/fetch_modis_dem.py               預設 E60N90 (60°E~180°、0~90°N：東亞、西北太平洋，194 MB)
  python tools/fetch_modis_dem.py E60N0 W180N90 指定區塊；--all 全部 6 塊 (共約 654 MB)；--list 列出各塊範圍與大小

每塊 120° (經) x 90° (緯)：W180 / W60 / E60 = 西緣 180°W / 60°W / 60°E，N90 / N0 = 北半球 / 南半球。
內容：Elevation (30″，相對大地水準面)、LandWater、全球 1° Geoid。來源為 NASA OB.DAAC 的 OCSSW 資料 (免帳號)，
LAADS 官方 MYD03 用的是同系列的 15″ 版。設定檔 [modis] terrain = false 可關閉地形修正。
"""
import hashlib
import json
import os
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'conversion_table', 'MODIS', 'dem')
TAGS = 'https://oceandata.sci.gsfc.nasa.gov/manifest/tags/'
UA = {'User-Agent': 'Mozilla/5.0 (Satima-DEM-fetch)'}
TILES = {'W180N90': '180°W~60°W, 0~90°N', 'W60N90': '60°W~60°E, 0~90°N', 'E60N90': '60°E~180°, 0~90°N',
         'W180N0': '180°W~60°W, 90°S~0', 'W60N0': '60°W~60°E, 90°S~0', 'E60N0': '60°E~180°, 90°S~0'}


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r:
        return r.read()


def manifest():
    """最新 OCSSW 版本 (V年.月) 的 modis 資料清單 (files, checksum_bytes)。"""
    html = get(TAGS).decode('utf-8', 'replace')
    import re
    tags = sorted(set(re.findall(r'V(\d{4})\.(\d+)', html)), key=lambda x: (int(x[0]), int(x[1])))
    for y, m in reversed(tags):
        try:
            d = json.loads(get('%sV%s.%s/modis/manifest.json' % (TAGS, y, m)))
            return d['files'], int(d.get('checksum_bytes', 1000000))
        except Exception:
            continue
    sys.exit('取不到 OCSSW 的 modis 資料清單 (%s)' % TAGS)


def download(url, path, size, sha, nbytes):
    """OCSSW 清單的 checksum = 檔案開頭 nbytes 位元組的 SHA-256 (manifest.py _get_checksum)。"""
    tmp = path + '.part'
    h = hashlib.sha256()
    got = 0
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r, open(tmp, 'wb') as f:
        while True:
            b = r.read(1 << 22)
            if not b:
                break
            f.write(b)
            if got < nbytes:
                h.update(b[:nbytes - got])
            got += len(b)
            print('\r  %.0f / %.0f MB' % (got / 1e6, size / 1e6), end='', flush=True)
    print()
    if got != size or (sha and h.hexdigest() != sha):
        os.remove(tmp)
        sys.exit('%s 下載不完整或檢查碼不符' % os.path.basename(path))
    os.replace(tmp, path)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('-')]
    files, nbytes = manifest()
    if '--list' in sys.argv:
        for k, area in TILES.items():
            info = files.get('static/dem30ARC_%s.hdf' % k, {})
            have = '已下載' if os.path.isfile(os.path.join(OUT, 'dem30ARC_%s.hdf' % k)) else ''
            print('%-8s %-22s %6.0f MB %s' % (k, area, info.get('size', 0) / 1e6, have))
        return
    want = list(TILES) if '--all' in sys.argv else [a.upper() for a in args] or ['E60N90']
    bad = [w for w in want if w not in TILES]
    if bad:
        sys.exit('不認得的區塊 %s (可用 %s)' % (', '.join(bad), ', '.join(TILES)))
    os.makedirs(OUT, exist_ok=True)
    for k in want:
        name = 'dem30ARC_%s.hdf' % k
        info = files.get('static/' + name)
        if not info:
            sys.exit('清單中沒有 %s' % name)
        path = os.path.join(OUT, name)
        if os.path.isfile(path) and os.path.getsize(path) == info['size']:
            print('已有 %s (%s)' % (name, TILES[k]))
            continue
        print('下載 %s (%s，%.0f MB)' % (name, TILES[k], info['size'] / 1e6))
        download('%s%s/modis/static/%s' % (TAGS, info['tag'], name), path, info['size'], info.get('checksum'), nbytes)


if __name__ == '__main__':
    main()
