import json
import os

_TBL = bytes.maketrans(b' \n', b',,')


def _find(parent, x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


def _kruskal(idxs, us, vs, ws, parent, size, need, total, taken):
    idxs.sort(key=ws.__getitem__)
    for i in idxs:
        u = us[i]
        v = vs[i]
        ru = u
        while parent[ru] != ru:
            parent[ru] = parent[parent[ru]]
            ru = parent[ru]
        rv = v
        while parent[rv] != rv:
            parent[rv] = parent[parent[rv]]
            rv = parent[rv]
        if ru != rv:
            if size[ru] < size[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            size[ru] += size[rv]
            total += ws[i]
            taken += 1
            if taken == need:
                break
    return total, taken


def _fk(idxs, us, vs, ws, parent, size, need, total, taken, depth=0):
    """Filter-Kruskal with sample-quantile pivot: light side sized to ~2x
    the edges still needed, heavy side filtered by component before recursing."""
    if taken == need or not idxs:
        return total, taken
    if len(idxs) < 3000 or depth > 8:
        return _kruskal(idxs, us, vs, ws, parent, size, need, total, taken)
    step = max(1, len(idxs) // 128)
    sample = sorted(ws[i] for i in idxs[::step][:128])
    q = ((need - taken) * 200) // len(idxs)
    if q < 10:
        q = 10
    if q > 90:
        q = 90
    pivot = sample[(q * len(sample)) // 100]
    light = [i for i in idxs if ws[i] <= pivot]
    heavy = [i for i in idxs if ws[i] > pivot]
    if not light or not heavy:
        return _kruskal(idxs, us, vs, ws, parent, size, need, total, taken)
    total, taken = _fk(light, us, vs, ws, parent, size, need, total, taken, depth + 1)
    if taken == need:
        return total, taken
    heavy = [i for i in heavy if _find(parent, us[i]) != _find(parent, vs[i])]
    return _fk(heavy, us, vs, ws, parent, size, need, total, taken, depth + 1)


def solve(data):
    try:
        nums = json.loads(b'[' + data.translate(_TBL).rstrip(b',') + b']')
        if len(nums) != 2 + 3 * nums[1]:
            nums = list(map(int, data.split()))
    except Exception:
        nums = list(map(int, data.split()))
    n = nums[0]
    if n == 1:
        return 0
    us = nums[2::3]
    vs = nums[3::3]
    ws = nums[4::3]
    if len(us) < n - 1:
        return -1
    try:
        seen = bytearray(n)
        for x in us:
            seen[x] = 1
        for x in vs:
            seen[x] = 1
        if seen.count(1) < n:
            return -1
    except IndexError:
        s = set(us)
        s.update(vs)
        if len(s) < n:
            return -1
    parent = list(range(n))
    size = [1] * n
    need = n - 1
    m = len(us)
    if m > 20 * n:
        idx = [i for i in range(m) if us[i] != vs[i]]
        if len(idx) < need:
            return -1
        total, taken = _fk(idx, us, vs, ws, parent, size, need, 0, 0)
        return total if taken == need else -1
    idx = list(range(m))
    idx.sort(key=ws.__getitem__)
    if m > 2 * need:
        total, taken = _kruskal(idx, us, vs, ws, parent, size, need, 0, 0)
        return total if taken == need else -1
    eu = [us[i] for i in idx]
    ev = [vs[i] for i in idx]
    ew = [ws[i] for i in idx]
    total = 0
    taken = 0
    for u, v, w in zip(eu, ev, ew):
        ru = u
        while parent[ru] != ru:
            parent[ru] = parent[parent[ru]]
            ru = parent[ru]
        rv = v
        while parent[rv] != rv:
            parent[rv] = parent[parent[rv]]
            rv = parent[rv]
        if ru != rv:
            if size[ru] < size[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            size[ru] += size[rv]
            total += w
            taken += 1
            if taken == need:
                break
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
