"""MST Blitz solver v6.0 (ungguli-5): packed-int sort+scan, cached-p halving
finds, cheaper two-giants gate (cut 0.24), bucket gated by dup rate,
Filter-Kruskal dense, star certificate with C-map verify."""
import gc
import os
from collections import Counter
from heapq import nlargest
from itertools import compress
from operator import lt

import _json

gc.disable()

_TBL = bytes.maketrans(b' \n\r\t', b',,,,')


class _Ctx:
    object_hook = None
    object_pairs_hook = None
    parse_int = int
    parse_float = float
    strict = True

    def parse_constant(self, x):
        raise ValueError(x)

    def __init__(self):
        self.memo = {}


_CTX = _Ctx()
_SCAN = _json.make_scanner(_CTX)


def _parse(data):
    if b'-' in data or b'.' in data:
        return list(map(int, data.split()))
    try:
        if not data.endswith(b'\n'):
            data = data + b'\n'
        _CTX.memo = {}
        nums = _SCAN('[' + data.translate(_TBL).decode() + '0]', 0)[0]
        if len(nums) == 3 + 3 * nums[1]:
            nums.pop()
        elif len(nums) != 2 + 3 * nums[1]:
            nums = list(map(int, data.split()))
    except Exception:
        nums = list(map(int, data.split()))
    return nums


def _scan_packed(packed, us, vs, parent, need, total, taken, eb, mask):
    for x in packed:
        i = x & mask
        u = us[i]
        v = vs[i]
        if u == v:
            continue
        pu = parent[u]
        if pu >= 0 and pu == parent[v]:
            continue
        ru = u
        p = pu
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[ru] = gp
            ru = p
            p = gp
        rv = v
        p = parent[v]
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[rv] = gp
            rv = p
            p = gp
        if ru != rv:
            if parent[ru] > parent[rv]:
                parent[rv] += parent[ru]
                parent[ru] = rv
            else:
                parent[ru] += parent[rv]
                parent[rv] = ru
            total += x >> eb
            taken += 1
            if taken == need:
                break
    return total, taken


def _scan_fast(idxs, us, vs, ws, parent, need, total, taken):
    for i in idxs:
        u = us[i]
        v = vs[i]
        if u == v:
            continue
        pu = parent[u]
        if pu >= 0 and pu == parent[v]:
            continue
        ru = u
        p = pu
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[ru] = gp
            ru = p
            p = gp
        rv = v
        p = parent[v]
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[rv] = gp
            rv = p
            p = gp
        if ru != rv:
            if parent[ru] > parent[rv]:
                parent[rv] += parent[ru]
                parent[ru] = rv
            else:
                parent[ru] += parent[rv]
                parent[rv] = ru
            total += ws[i]
            taken += 1
            if taken == need:
                break
    return total, taken


def _filter(idxs, us, vs, parent):
    out = []
    ap = out.append
    for i in idxs:
        u = us[i]
        v = vs[i]
        pu = parent[u]
        if pu >= 0 and pu == parent[v]:
            continue
        ru = u
        p = pu
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[ru] = gp
            ru = p
            p = gp
        rv = v
        p = parent[v]
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[rv] = gp
            rv = p
            p = gp
        if ru != rv:
            ap(i)
    return out


def _fk(idxs, us, vs, ws, parent, need, total, taken, depth=0):
    if taken == need or not idxs:
        return total, taken
    if len(idxs) < 1500 or depth > 10:
        idxs.sort(key=ws.__getitem__)
        return _scan_fast(idxs, us, vs, ws, parent, need, total, taken)
    step = max(1, len(idxs) // 256)
    sample = sorted(map(ws.__getitem__, idxs[::step][:256]))
    q = ((need - taken) * 200) // len(idxs)
    q = 10 if q < 10 else (90 if q > 90 else q)
    pivot = sample[(q * len(sample)) // 100]
    light = [i for i in idxs if ws[i] <= pivot]
    heavy = [i for i in idxs if ws[i] > pivot]
    if not light or not heavy:
        idxs.sort(key=ws.__getitem__)
        return _scan_fast(idxs, us, vs, ws, parent, need, total, taken)
    total, taken = _fk(light, us, vs, ws, parent, need, total, taken, depth + 1)
    if taken == need:
        return total, taken
    heavy = _filter(heavy, us, vs, parent)
    return _fk(heavy, us, vs, ws, parent, need, total, taken, depth + 1)


def _dedup_solve(n, us, vs, ws, need):
    best = {}
    get = best.get
    for u, v, w in zip(us, vs, ws):
        if u == v:
            continue
        key = (u << 16) | v if u < v else (v << 16) | u
        cur = get(key)
        if cur is None or w < cur:
            best[key] = w
    if len(best) < need:
        return -1
    pk = sorted((w << 32) | k for k, w in best.items())
    parent = [-1] * n
    total = 0
    taken = 0
    for x in pk:
        u = (x >> 16) & 65535
        v = x & 65535
        pu = parent[u]
        if pu >= 0 and pu == parent[v]:
            continue
        ru = u
        p = pu
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[ru] = gp
            ru = p
            p = gp
        rv = v
        p = parent[v]
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[rv] = gp
            rv = p
            p = gp
        if ru != rv:
            if parent[ru] > parent[rv]:
                parent[rv] += parent[ru]
                parent[ru] = rv
            else:
                parent[ru] += parent[rv]
                parent[rv] = ru
            total += x >> 32
            taken += 1
            if taken == need:
                break
    return total if taken == need else -1


def _dup_rate(us, vs, m):
    step = max(1, m // 8192)
    sample = [(us[i] << 16) | vs[i] if us[i] < vs[i] else (vs[i] << 16) | us[i]
              for i in range(0, m, step)]
    return 1.0 - len(set(sample)) / len(sample)


def _star_cert(n, us, vs, ws):
    smp = Counter(us[:2048])
    smp.update(vs[:2048])
    h, cnt = smp.most_common(1)[0]
    if cnt < 512:
        return None
    INF = 1 << 62
    sw = [INF] * n
    sw[h] = 0
    cu = []
    cv = []
    cw = []
    cau = cu.append
    cav = cv.append
    caw = cw.append
    for u, v, w in zip(us, vs, ws):
        if u == h:
            if w < sw[v]:
                sw[v] = w
        elif v == h:
            if w < sw[u]:
                sw[u] = w
        elif u != v:
            cau(u)
            cav(v)
            caw(w)
    if max(sw) >= INF:
        return None
    swmax = [sw[u] if sw[u] >= sw[v] else sw[v] for u, v in zip(cu, cv)]
    if any(map(lt, cw, swmax)):
        return None
    return sum(sw)


def _uf_pass(parent, us, vs, lo, hi):
    merges = 0
    for i in range(lo, hi):
        u = us[i]
        v = vs[i]
        if u == v:
            continue
        pu = parent[u]
        if pu >= 0 and pu == parent[v]:
            continue
        ru = u
        p = pu
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[ru] = gp
            ru = p
            p = gp
        rv = v
        p = parent[v]
        while p >= 0:
            gp = parent[p]
            if gp >= 0:
                parent[rv] = gp
            rv = p
            p = gp
        if ru != rv:
            if parent[ru] > parent[rv]:
                parent[rv] += parent[ru]
                parent[ru] = rv
            else:
                parent[ru] += parent[rv]
                parent[rv] = ru
            merges += 1
    return merges


def _top2(parent):
    return nlargest(2, [-x for x in parent if x < 0])


def _two_giants(n, us, vs, m, need):
    parent = [-1] * n
    cut1 = (m * 24) // 100
    merges = _uf_pass(parent, us, vs, 0, cut1)
    top = _top2(parent)
    if len(top) < 2 or top[0] < 24 or top[1] < 20:
        return None
    cut = m // 2
    merges += _uf_pass(parent, us, vs, cut1, cut)
    top = _top2(parent)
    if len(top) < 2 or top[1] < max(100, n // 200):
        return None
    merges += _uf_pass(parent, us, vs, cut, m)
    if merges < need:
        return -1
    return None


def _bucket(n, us, vs, ws, need, wb, distinct):
    parent = [-1] * n
    total = 0
    taken = 0
    rng = range(len(us))
    for wv in distinct:
        if taken == need:
            break
        tbl = bytes(1 if b == wv else 0 for b in range(256))
        bkt = list(compress(rng, wb.translate(tbl)))
        total, taken = _scan_fast(bkt, us, vs, ws, parent, need, total, taken)
    return total if taken == need else -1


def solve(data):
    nums = _parse(data)
    n = nums[0]
    if n == 1:
        return 0
    us = nums[2::3]
    vs = nums[3::3]
    ws = nums[4::3]
    if len(us) < n - 1:
        return -1
    need = n - 1
    m = len(us)
    seen = [0] * n
    for x in us:
        seen[x] = 1
    for x in vs:
        seen[x] = 1
    if sum(seen) < n:
        return -1
    ans = _star_cert(n, us, vs, ws)
    if ans is not None:
        return ans
    if m * 10 < 13 * n:
        ans = _two_giants(n, us, vs, m, need)
        if ans is not None:
            return ans
    sample = ws[::64]
    dup = None
    if max(sample) < 256:
        dup = _dup_rate(us, vs, m)
        if dup <= 0.10 and max(ws) < 256 and min(ws) >= 0:
            wb = bytes(ws)
            distinct = sorted(set(wb))
            if len(distinct) <= 8:
                return _bucket(n, us, vs, ws, need, wb, distinct)
    if m > 20 * n:
        parent = [-1] * n
        idx = [i for i in range(m) if us[i] != vs[i]]
        if len(idx) < need:
            return -1
        total, taken = _fk(idx, us, vs, ws, parent, need, 0, 0)
        return total if taken == need else -1
    if n < 65536 and m > 2 * need:
        if dup is None:
            dup = _dup_rate(us, vs, m)
        if dup > 0.10:
            return _dedup_solve(n, us, vs, ws, need)
    parent = [-1] * n
    eb = (m - 1).bit_length()
    mask = (1 << eb) - 1
    if sample.count(0) > len(sample) // 3 and min(ws) >= 0:
        zeros = [i for i, w in enumerate(ws) if w == 0]
        total, taken = _scan_fast(zeros, us, vs, ws, parent, need, 0, 0)
        if taken == need:
            return total
        rest = [i for i, w in enumerate(ws) if w != 0]
        rest.sort(key=ws.__getitem__)
        total, taken = _scan_fast(rest, us, vs, ws, parent, need, total, taken)
        return total if taken == need else -1
    packed = [(w << eb) | i for i, w in enumerate(ws)]
    packed.sort()
    total, taken = _scan_packed(packed, us, vs, parent, need, 0, 0, eb, mask)
    return total if taken == need else -1


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = None
    for f in os.listdir(in_dir):
        if f.endswith('.in'):
            name = f
            break
    with open(os.path.join(in_dir, name), 'rb') as fh:
        data = fh.read()
    ans = solve(data)
    with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as fh:
        fh.write(str(ans))


main()
