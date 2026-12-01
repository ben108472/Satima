"""下載 MODIS-L0 定標用的查找表到 conversion_table/MODIS/ (免帳號；已下載的其他版本保留，供設定檔 [modis] lut 選用)。

  python tools/fetch_modis_luts.py                     Aqua 與 Terra 三種都抓最新版
  python tools/fetch_modis_luts.py c61 c7 --sat terra  只抓指定的種類 (c61 / c7 / oc) 與衛星 (aqua / terra)；--force 重新下載

種類 (Satima-PO.toml 的 [modis] lut 用同樣的名稱選擇；也可寫完整版本號)：
  C6.1  MCST Collection 6.1：M?D02_*_LUTs.V6.2.*.hdf，LAADS 的 061 L1B 用的同一系列 (預設)
  C7    MCST Collection 7  ：M?D02_*_LUTs.V7.*.nc，LAADS 的 007 L1B (2025 年起的正式版本)
  OC    OB.DAAC / OCSSW    ：海洋水色用 (存檔時檔名加上 _OC，例如 MOD02_Reflective_LUTs.V6.2.2.123_OC.hdf)；
        Aqua 的 B1~B4 RVS 與偵測器係數、各波段 m1 與官方 L1B 差 0.2~4%
來源：MCST https://mcst.gsfc.nasa.gov/l1b-lut-history (只留最新版，舊版會下架)；
      OB.DAAC https://oceandata.sci.gsfc.nasa.gov/Ancillary/LUTs/<modisa|modist>/cal/OPER/
"""
import io
import json
import os
import re
import sys
import tarfile
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'conversion_table', 'MODIS')
MCST_PAGE = 'https://mcst.gsfc.nasa.gov/l1b-lut-history'
OBDAAC = 'https://oceandata.sci.gsfc.nasa.gov/Ancillary/LUTs/%s/cal/OPER/'
UA = {'User-Agent': 'Mozilla/5.0 (Satima-LUT-fetch)'}
SATS = {'aqua': ('MYD', 'modisa'), 'terra': ('MOD', 'modist')}
NAME = re.compile(r'^M[OY]D02_(Emissive|Reflective|QA)_LUTs\.V[0-9A-Za-z._]+\.(hdf|nc)$')
KINDS = {'c61': r'6\.2\.[0-9]+\.[0-9]+', 'c7': r'7\.[0-9.]+?[0-9]'}


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r:
        return r.read()


def have_all(names):
    return all(os.path.isfile(os.path.join(OUT, n)) for n in names)


def fetch_mcst(kind, sat, html, force):
    prefix = SATS[sat][0]
    links = set(re.findall(r'href="(https://[^"]+/%s_PR02_V(%s)_LUTS\.tar\.gz)"' % (prefix, KINDS[kind]), html))
    if not links:
        print('%s %s：在 %s 找不到查找表包' % (sat, kind, MCST_PAGE))
        return False
    url, ver = max(links, key=lambda x: tuple(int(p) for p in x[1].split('.')))
    ext = 'nc' if kind == 'c7' else 'hdf'
    want = ['%s02_%s_LUTs.V%s.%s' % (prefix, k, ver, ext) for k in ('Emissive', 'Reflective', 'QA')]
    if not force and have_all(want):
        print('%s %s：已是最新版 V%s' % (sat, kind, ver))
        return True
    print('%s %s：下載 %s' % (sat, kind, url))
    got = []
    with tarfile.open(fileobj=io.BytesIO(get(url)), mode='r:gz') as tar:
        for m in tar.getmembers():
            name = os.path.basename(m.name)
            if m.isfile() and name in want:
                with open(os.path.join(OUT, name), 'wb') as f:
                    f.write(tar.extractfile(m).read())
                got.append(name)
                print('  %s (%.1f MB)' % (name, m.size / 1e6))
    missing = sorted(set(want) - set(got))
    if missing:
        print('  壓縮檔缺少 %s' % ', '.join(missing))
    return not missing


def oc_name(name):
    """OB.DAAC 的檔名加上 _OC (Aqua 的已有 _OC_v5 之類的標記；Terra 的沒有)。"""
    stem, ext = name.rsplit('.', 1)
    return name if '_OC' in stem.upper() else '%s_OC.%s' % (stem, ext)


def fetch_oc(sat, force):
    site = OBDAAC % SATS[sat][1]
    rows = json.loads(get(site + '?format=json'))['rows']
    ok = True
    for name, _, size, _ in rows:
        if not (name.startswith(SATS[sat][0] + '02_') and NAME.match(name)):
            continue
        path = os.path.join(OUT, oc_name(name))
        if os.path.isfile(path) and os.path.getsize(path) == size and not force:
            print('%s oc：已有 %s' % (sat, os.path.basename(path)))
            continue
        data = get(site + name)
        if len(data) != size:
            print('%s oc：%s 大小不符 (%d != %d)' % (sat, name, len(data), size))
            ok = False
            continue
        with open(path, 'wb') as f:
            f.write(data)
        print('%s oc：下載 %s -> %s (%.1f MB)' % (sat, name, os.path.basename(path), size / 1e6))
    return ok


def main():
    argv = sys.argv[1:]
    sats = ['aqua', 'terra']
    if '--sat' in argv:
        i = argv.index('--sat')
        sats = [s.strip().lower() for s in argv[i + 1].split(',')]
        argv = argv[:i] + argv[i + 2:]
    args = [a.lower().replace('.', '') for a in argv if not a.startswith('-')]
    force = '--force' in argv
    bad = [a for a in args if a not in ('c61', 'c7', 'oc')] + [s for s in sats if s not in SATS]
    if bad:
        sys.exit('不認得的參數 %s (種類 c61、c7、oc；--sat aqua,terra)' % ', '.join(bad))
    kinds = args or ['c61', 'c7', 'oc']
    os.makedirs(OUT, exist_ok=True)
    ok = True
    html = get(MCST_PAGE).decode('utf-8', 'replace') if any(k in kinds for k in ('c61', 'c7')) else ''
    for sat in sats:
        for k in kinds:
            ok &= fetch_oc(sat, force) if k == 'oc' else fetch_mcst(k, sat, html, force)
    for sat in sats:
        p = SATS[sat][0]
        print('%s 現有：%s' % (sat, ', '.join(sorted({n.split('.V', 1)[1].rsplit('.', 1)[0] for n in os.listdir(OUT)
                                                     if NAME.match(n) and n.startswith(p)}))))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
