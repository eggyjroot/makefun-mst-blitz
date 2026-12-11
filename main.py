"""Ungguli-4 final assembly candidates: star cert + two-giants gate + compress zeros + bucket maps."""
import gc
import os
from collections import Counter
from heapq import nlargest
from itertools import compress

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


def _scan_zip(triples, parent, need, total, taken):
    for u, v, w in triples:
        if u == v:
            continue
        pu = parent[u]
        if pu >= 0 and pu == parent[v]:
            continue
        if pu < 0:
            ru = u
        elif parent[pu] < 0:
            ru = pu
        else:
            ru = u
            while parent[ru] >= 0:
                p = parent[ru]
                gp = parent[p]
                if gp >= 0:
                    parent[ru] = gp
                ru = p
        pv = parent[v]
        if pv < 0:
            rv = v
        elif parent[pv] < 0:
            rv = pv
        else:
            rv = v
            while parent[rv] >= 0:
                p = parent[rv]
                gp = parent[p]
                if gp >= 0:
                    parent[rv] = gp
                rv = p
        if ru != rv:
            pru = parent[ru]
            prv = parent[rv]
            if pru > prv:
                parent[rv] = prv + pru
                parent[ru] = rv
            else:
                parent[ru] = pru + prv
                parent[rv] = ru
            total += w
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
        if pu < 0:
            ru = u
        elif parent[pu] < 0:
            ru = pu
        else:
            ru = u
            while parent[ru] >= 0:
                p = parent[ru]
                gp = parent[p]
                if gp >= 0:
                    parent[ru] = gp
                ru = p
        pv = parent[v]
        if pv < 0:
            rv = v
        elif parent[pv] < 0:
            rv = pv
        else:
            rv = v
            while parent[rv] >= 0:
                p = parent[rv]
                gp = parent[p]
                if gp >= 0:
                    parent[rv] = gp
                rv = p
        if ru != rv:
            pru = parent[ru]
            prv = parent[rv]
            if pru > prv:
                parent[rv] = prv + pru
                parent[ru] = rv
            else:
                parent[ru] = pru + prv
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
        if pu < 0:
            ru = u
        elif parent[pu] < 0:
            ru = pu
        else:
            ru = u
            while parent[ru] >= 0:
                p = parent[ru]
                gp = parent[p]
                if gp >= 0:
                    parent[ru] = gp
                ru = p
        pv = parent[v]
        if pv < 0:
            rv = v
        elif parent[pv] < 0:
            rv = pv
        else:
            rv = v
            while parent[rv] >= 0:
                p = parent[rv]
                gp = parent[p]
                if gp >= 0:
                    parent[rv] = gp
                rv = p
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
    if q < 10:
        q = 10
    if q > 90:
        q = 90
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
        if pu < 0:
            ru = u
        elif parent[pu] < 0:
            ru = pu
        else:
            ru = u
            while parent[ru] >= 0:
                p = parent[ru]
                gp = parent[p]
                if gp >= 0:
                    parent[ru] = gp
                ru = p
        pv = parent[v]
        if pv < 0:
            rv = v
        elif parent[pv] < 0:
            rv = pv
        else:
            rv = v
            while parent[rv] >= 0:
                p = parent[rv]
                gp = parent[p]
                if gp >= 0:
                    parent[rv] = gp
                rv = p
        if ru != rv:
            pru = parent[ru]
            prv = parent[rv]
            if pru > prv:
                parent[rv] = prv + pru
                parent[ru] = rv
            else:
                parent[ru] = pru + prv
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
    for u, v, w in zip(cu, cv, cw):
        a = sw[u]
        b = sw[v]
        if w < (a if a > b else b):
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
        if pu < 0:
            ru = u
        elif parent[pu] < 0:
            ru = pu
        else:
            ru = u
            while parent[ru] >= 0:
                p = parent[ru]
                gp = parent[p]
                if gp >= 0:
                    parent[ru] = gp
                ru = p
        pv = parent[v]
        if pv < 0:
            rv = v
        elif parent[pv] < 0:
            rv = pv
        else:
            rv = v
            while parent[rv] >= 0:
                p = parent[rv]
                gp = parent[p]
                if gp >= 0:
                    parent[rv] = gp
                rv = p
        if ru != rv:
            pru = parent[ru]
            prv = parent[rv]
            if pru > prv:
                parent[rv] = prv + pru
                parent[ru] = rv
            else:
                parent[ru] = pru + prv
                parent[rv] = ru
            merges += 1
    return merges


def _two_giants(n, us, vs, m, need):
    """Return -1 if two-giant gate proves disconnected; None to fall through."""
    parent = [-1] * n
    cut1 = (m * 30) // 100
    merges = _uf_pass(parent, us, vs, 0, cut1)
    top = nlargest(2, (-x for x in parent if x < 0))
    if len(top) < 2 or top[1] < 40:
        return None
    cut = m // 2
    merges += _uf_pass(parent, us, vs, cut1, cut)
    top = nlargest(2, (-x for x in parent if x < 0))
    if len(top) < 2 or top[1] < max(100, n // 200):
        return None
    merges += _uf_pass(parent, us, vs, cut, m)
    if merges < need:
        return -1
    return None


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
    if m > 2 * need and _dup_rate(us, vs, m) > 0.10:
        return _dedup_solve(n, us, vs, ws, need)
    parent = [-1] * n
    if m > 20 * n:
        idx = [i for i in range(m) if us[i] != vs[i]]
        if len(idx) < need:
            return -1
        total, taken = _fk(idx, us, vs, ws, parent, need, 0, 0)
        return total if taken == need else -1
    sample = ws[::64]
    if max(sample) < 256 and max(ws) < 256:
        wb = bytes(ws)
        distinct = sorted(set(wb))
        if len(distinct) <= 8:
            return _bucket_v4(n, us, vs, ws, need, wb, distinct)
    if sample.count(0) > len(sample) // 3:
        zeros = [i for i, w in enumerate(ws) if w == 0]
        total, taken = _scan_fast(zeros, us, vs, ws, parent, need, 0, 0)
        if taken == need:
            return total
        rest = [i for i, w in enumerate(ws) if w != 0]
        rest.sort(key=ws.__getitem__)
        total, taken = _scan_fast(rest, us, vs, ws, parent, need, total, taken)
        return total if taken == need else -1
    idx = list(range(m))
    idx.sort(key=ws.__getitem__)
    if m <= 2 * need:
        eu = list(map(us.__getitem__, idx))
        ev = list(map(vs.__getitem__, idx))
        ew = list(map(ws.__getitem__, idx))
        total, taken = _scan_zip(zip(eu, ev, ew), parent, need, 0, 0)
        return total if taken == need else -1
    total, taken = _scan_fast(idx, us, vs, ws, parent, need, 0, 0)
    return total if taken == need else -1



def _bucket_v4(n, us, vs, ws, need, wb, distinct):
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
