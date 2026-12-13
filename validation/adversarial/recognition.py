"""Compare fixed-shore recognition with maximum-weight spanning trees."""

import sys
from collections import Counter
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from sparse_cycle import _forest, _incidence

if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")


def has_join_tree(bags):
    # Maximize sum of |Bi intersect Bj| over all trees on X using Prim.
    # Each vertex y contributes at most freq(y)-1, meeting the bound iff connected.
    seen, size, weight = 0, 0, 0
    for b in bags:
        seen |= b
        size += b.bit_count()
    score = [0] * len(bags)
    for _ in bags:
        m = max(score)
        u = score.index(m)
        weight += m
        score[u] = -1
        for i, a in enumerate(bags):
            if score[i] >= 0:
                val = (a & bags[u]).bit_count()
                score[i] = max(score[i], val)
    assert weight <= size - seen.bit_count()
    return weight == size - seen.bit_count()


def run(X, Y):
    rows = [tuple(i for i in range(Y) if b >> i & 1) for b in range(2**Y)]
    stats = Counter()
    for row_masks in product(range(2**Y), repeat=X):
        bags = [rows[b] for b in row_masks]
        supported = has_join_tree(row_masks)
        forest = _forest(bags, _incidence(bags, Y))
        assert supported == (forest is not None), (row_masks, bags, forest)
        if forest:
            order, roots, children, separators = forest
            assert len(order) == len(set(order)) == X
            assert len(roots) + sum(len(c) for c in children) == X
            assert sum(map(len, separators)) == sum(map(len, bags)) - len(
                set().union(*bags)
            )
        stats[supported] += 1
    print(
        f"X={X} Y={Y} total={sum(stats.values())} join_tree={stats[True]} unsupported={stats[False]} mismatches=0",
        flush=True,
    )


if __name__ == "__main__":
    run(5, 4)
    run(4, 5)
