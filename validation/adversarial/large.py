"""Force large period coordinates with sheared bases on bouquets of triangles."""

import sys
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from falsify import counts, network

if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")


def bouquet(d, step):
    edges = []
    for a in range(1, 2 * d, 2):
        edges.extend([(0, a), (0, a + 1), (a, a + 1)])
    p = [0] + [1] * (2 * d)
    periods = [0, 0, 1] * d
    # Upper triangular shear M with -step above the diagonal; z_0 has d-1 large factors.
    M = [
        [
            int(r % 3 == 2) * (int(r // 3 == j) - step * int(r // 3 == j - 1))
            for r in range(3 * d)
        ]
        for j in range(d)
    ]
    w0 = [0, 0, -1] * d
    z = [1] * d
    for j in range(d - 2, -1, -1):
        z[j] += step * z[j + 1]
    assert all(
        w0[e] + 2 * sum(z[j] * M[j][e] for j in range(d)) == a
        for e, a in enumerate(periods)
    )
    # Cartesian product in this test has a single listed assignment.
    costs_by_vertex = [{0: Q(-1, 3)}] + [{1: Q(2, 5)}, {2: Q(-1, 7)}] * d
    assert network(3, edges, costs_by_vertex, p, w0, M, z) == Q(-1, 3) + d * (
        Q(2, 5) - Q(1, 7)
    )
    for j in range(d):
        bad = z.copy()
        bad[j] += 1
        assert network(3, edges, costs_by_vertex, p, w0, M, bad) is None
    return z[0].bit_length()


if __name__ == "__main__":
    for d in (2, 5, 8, 16, 24):
        for b in (12, 64, 256):
            print(
                "triangles",
                d,
                "coefficient_bits",
                b + 1,
                "max_z_bits",
                bouquet(d, 2**b),
            )
    print(sorted(counts.items()))
