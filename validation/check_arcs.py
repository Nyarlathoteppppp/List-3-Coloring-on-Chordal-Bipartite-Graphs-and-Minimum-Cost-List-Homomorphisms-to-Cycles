"""Compare upper predecessor arcs and reflected lower successor arcs for C3."""
from itertools import product

lists = [tuple(i for i in range(3) if mask & (1 << i)) for mask in range(1, 8)]


def residues(p, colors):
    return [r for r in range(3) if (p + 2 * r) % 3 in colors]


def reflect(colors):
    return {(-i) % 3 for i in colors}


def successor(a, p, colors):
    # An allowed height always occurs in one period for a nonempty list.
    return next(h for h in range(a - 1, a + 5) if h % 2 == p and h % 3 in colors)


checked = target_mismatches = arc_mismatches = 0
for pu, lu, lv in product((0, 1), lists, lists):
    pv = 1 - pu
    c = (1 - pv + pu) // 2
    for r in residues(pu, lu):
        a = pu + 2 * r
        z = r + c
        prev = max(t + 3 * ((z - t) // 3) for t in residues(pv, lv))
        q, rp = divmod(prev, 3)
        b = pv + 2 * rp + 6 * q
        weight = b - a
        assert (-a) % 2 == pu and (-a) % 3 in reflect(lu)
        lower = successor(-a, pv, reflect(lv))
        assert lower == -b and lower - (-a) == -weight
        assert lower % 6 == (-(pv + 2 * rp)) % 6
        for xu, xv in product(range(-2, 3), repeat=2):
            hu, hv = a + 6 * xu, pv + 2 * rp + 6 * xv
            assert (xv - xu <= q) == (hv <= hu + weight) == (-hv >= -hu + lower + a)
        direct = successor(a, pv, lv)
        checked += 1
        target_mismatches += direct % 6 != b % 6
        arc_mismatches += direct != b
        if (pu, lu, lv, a) == (0, (0,), (1, 2), 0):
            assert (b, direct) == (1, -1)
            print(f'pu={pu} pv={pv} Lu={lu} Lv={lv} a={a} upper={b}, direct lower={direct}, reflected lower={lower}')
print(f'{checked} reflected arcs OK, direct: {target_mismatches} target mismatches, {arc_mismatches} arc mismatches')
