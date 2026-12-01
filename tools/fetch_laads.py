"""從 NASA LAADS 下載 MODIS 檔 (L0 的 MYD00F/MOD00F、L1B 的 M?D021KM/02HKM/02QKM、定位 M?D03；C6.1 與 C7 都可)。

憑證 (LAADS 下載需要 Earthdata 帳號；目錄清單不需要)：
  到 https://urs.earthdata.nasa.gov 登入 -> Generate Token，把 token 存起來 (有效期 60 天)：
  方法一：環境變數 EARTHDATA_TOKEN
  方法二：使用者家目錄的 .earthdata_token 檔 (例如 C:\\Users\\<名稱>\\.earthdata_token)，內容只有 token 一行
  token 不會印出，也不會寫進 Satima 的資料夾。

用法
  python tools/fetch_laads.py -o <資料夾> 檔名或萬用字元 ...
    例：python tools/fetch_laads.py -o D:\\MODIS-L0 MYD00F.A2026043.0645.*.001.PDS.xz MYD021KM.A2026043.0645.061.*.hdf
        python tools/fetch_laads.py -o D:\\MODIS-L0 "MYD0[23]*.A2009329.0355.007.*.nc"
  檔名格式：<產品>.A<年><日數>.<時分>.<版本>...；L0 (M?D00F) 在 LAADS 的 61 目錄，L1B / 定位依檔名的 061 / 007 選目錄。
  已存在且大小相同的檔會略過；下載先寫 .part，大小核對後才改名。--list 只列出符合的檔與大小 (不需要 token)。
"""
import argparse
import fnmatch
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

ARCHIVE = 'https://ladsweb.modaps.eosdis.nasa.gov/archive/allData/'
UA = 'Mozilla/5.0 (Satima-LAADS-fetch)'
NAME = re.compile(r'^(?P<prod>M[OY]D[0-9A-Z]+)\.A(?P<year>\d{4})(?P<doy>\d{3})\.(?P<hhmm>[\d*?\[\]]+)\.(?P<rest>.+)$')


def token():
    t = os.environ.get('EARTHDATA_TOKEN', '').strip()
    if t:
        return t
    path = os.path.join(os.path.expanduser('~'), '.earthdata_token')
    if os.path.isfile(path):
        with open(path, encoding='utf-8') as f:
            words = f.read().split()
        if words:
            return words[0]
    sys.exit('找不到 Earthdata token：請設定環境變數 EARTHDATA_TOKEN，或建立 %s (內容只有 token 一行；'
             'https://urs.earthdata.nasa.gov -> Generate Token)' % path)


def collection(prod, rest):
    if prod.endswith('00F'):
        return '61'
    ver = rest.split('.')[0]
    return {'061': '61', '007': '7'}.get(ver, ver.lstrip('0') or '61')


def listing(path):
    req = urllib.request.Request(ARCHIVE + path + '.json', headers={'User-Agent': UA})
    with urllib.request.urlopen(req, timeout=120) as r:
        d = json.load(r)
    rows = d.get('content', d) if isinstance(d, dict) else d
    return {x['name']: int(x.get('size', 0)) for x in rows}


def download(url, path, size, tok):
    req = urllib.request.Request(url, headers={'User-Agent': UA, 'Authorization': 'Bearer ' + tok})
    tmp = path + '.part'
    got = 0
    with urllib.request.urlopen(req, timeout=600) as r:
        ctype = r.headers.get('Content-Type', '')
        if 'html' in ctype.lower():
            sys.exit('LAADS 回傳網頁而不是檔案：token 可能無效或過期，或帳號尚未同意 LAADS 的使用條款 '
                     '(用瀏覽器登入 https://ladsweb.modaps.eosdis.nasa.gov 下載一次即可)')
        with open(tmp, 'wb') as f:
            while True:
                b = r.read(1 << 22)
                if not b:
                    break
                f.write(b)
                got += len(b)
                print('\r  %.0f / %.0f MB' % (got / 1e6, size / 1e6), end='', flush=True)
    print()
    if size and got != size:
        os.remove(tmp)
        sys.exit('%s 大小不符 (%d != %d)' % (os.path.basename(path), got, size))
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description='從 LAADS 下載 MODIS 檔')
    ap.add_argument('-o', '--out', required=True, help='存放的資料夾')
    ap.add_argument('--list', action='store_true', help='只列出符合的檔與大小，不下載 (不需要 token)')
    ap.add_argument('names', nargs='+', help='檔名 (可用 * ? 萬用字元)')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    todo = []
    cache = {}
    for pat in a.names:
        m = NAME.match(pat)
        if not m:
            sys.exit('看不懂的檔名 %s (格式：產品.A年日數.時分.…)' % pat)
        path = '%s/%s/%s/%s' % (collection(m['prod'], m['rest']), m['prod'], m['year'], m['doy'])
        if path not in cache:
            try:
                cache[path] = listing(path)
            except Exception as err:
                sys.exit('讀不到 LAADS 目錄 %s (%s)' % (path, err))
        hits = sorted(n for n in cache[path] if fnmatch.fnmatch(n, pat))
        if not hits:
            print('LAADS 上找不到 %s (目錄 %s)' % (pat, path))
        todo += [(path, n, cache[path][n]) for n in hits]
    if not todo:
        sys.exit(1)
    total = sum(s for _, _, s in todo)
    print('共 %d 個檔、%.0f MB -> %s' % (len(todo), total / 1e6, a.out))
    if a.list:
        for _, name, size in todo:
            print('  %-60s %7.1f MB' % (name, size / 1e6))
        return
    tok = None
    for path, name, size in todo:
        dst = os.path.join(a.out, name)
        if os.path.isfile(dst) and os.path.getsize(dst) == size:
            print('已有 %s' % name)
            continue
        tok = tok or token()
        print('下載 %s' % name)
        for attempt in range(1, 4):                       # LAADS 偶爾回 404 / 5xx：等一下再試
            try:
                download(ARCHIVE + path + '/' + name, dst, size, tok)
                break
            except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, ConnectionError) as err:
                if attempt == 3:
                    sys.exit('%s 下載失敗 (%s)' % (name, err))
                print('  %s，%d 秒後重試' % (err, 10 * attempt))
                time.sleep(10 * attempt)


if __name__ == '__main__':
    main()
