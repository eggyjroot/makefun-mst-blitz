import os


def solve(data):
    nums = list(map(int, data.split()))
    n = nums[0]
    if n == 1:
        return 0
    us = nums[2::3]
    vs = nums[3::3]
    ws = nums[4::3]
    seen = set(us)
    seen.update(vs)
    if len(seen) < n or len(us) < n - 1:
        return -1
    idx = list(range(len(us)))
    idx.sort(key=ws.__getitem__)
    parent = list(range(n))
    size = [1] * n
    total = 0
    taken = 0
    need = n - 1
    for i in idx:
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
