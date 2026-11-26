"""Sum download sizes of pinned wheels (cp311, manylinux x86_64) without downloading them."""
import json, re, sys, urllib.request, html
from html.parser import HTMLParser

lock = sys.argv[1]
pins = []
for line in open(lock):
    line = line.strip()
    if not line or line.startswith('#'):
        continue
    m = re.match(r'^([A-Za-z0-9_.\-]+)==([^\s;]+)', line)
    if m:
        pins.append((m.group(1), m.group(2)))

def ok_tag(fn):
    fn = fn.lower()
    if not fn.endswith('.whl'):
        return 0
    parts = fn[:-4].split('-')
    py, abi, plat = parts[-3], parts[-2], parts[-1]
    pyok = any(t in py.split('.') for t in ('cp311', 'py3', 'py2.py3', 'cp37', 'cp38', 'cp39', 'cp310')) or py in ('py3', 'py2.py3')
    if not (pyok or 'py3' in py):
        return 0
    if abi not in ('none', 'cp311', 'abi3'):
        return 0
    if plat == 'any':
        return 1
    if 'x86_64' in plat and ('manylinux' in plat):
        return 3 if py.startswith('cp311') or abi == 'abi3' else 2
    return 0

total = 0
rows = []
for name, ver in pins:
    size, fn = None, None
    if '+cpu' in ver:
        base = ver
        idx = f'https://download.pytorch.org/whl/cpu/{name.lower()}/'
        page = urllib.request.urlopen(idx, timeout=60).read().decode()
        cands = re.findall(r'href="([^"]+)"[^>]*>([^<]+)</a>', page)
        best = None
        for href, text in cands:
            t = html.unescape(text)
            if t.startswith(f'{name}-{ver}-'.replace('-', '_', 0)) or t.startswith(f'{name.replace("-","_")}-{ver}-'):
                if 'cp311-cp311' in t and 'x86_64' in t and 'linux' in t:
                    best = (html.unescape(href), t)
        if best:
            url = best[0] if best[0].startswith('http') else 'https://download.pytorch.org' + best[0]
            url = url.split('#')[0]
            req = urllib.request.Request(url, method='HEAD')
            size = int(urllib.request.urlopen(req, timeout=60).headers['Content-Length']); fn = best[1]
    else:
        d = json.load(urllib.request.urlopen(f'https://pypi.org/pypi/{name}/{ver}/json', timeout=60))
        best = None
        for f in d['urls']:
            s = ok_tag(f['filename'])
            if s and (best is None or s > best[0]):
                best = (s, f['filename'], f['size'])
        if best is None:
            sd = [f for f in d['urls'] if f['packagetype'] == 'sdist']
            if sd:
                best = (0, sd[0]['filename'] + ' (sdist!)', sd[0]['size'])
        if best:
            fn, size = best[1], best[2]
    rows.append((name, ver, fn, size))
    total += size or 0

rows.sort(key=lambda r: -(r[3] or 0))
for r in rows[:25]:
    print(f'{(r[3] or 0)/1e6:9.1f} MB  {r[0]}=={r[1]}  {r[2]}')
missing = [r for r in rows if r[3] is None]
print('n_packages', len(rows), 'missing', [m[0] for m in missing])
print(f'TOTAL_DOWNLOAD_MB {total/1e6:.1f}')
json.dump({'n_packages': len(rows), 'total_bytes': total, 'rows': rows}, open(sys.argv[2], 'w'), indent=1)
