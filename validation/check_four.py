"""Check both graph recognition and a list instance per labelled 4+4 graph."""
from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
import sys

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base))
from oracle import LIST, connect, edges_bitset, lists_bitset, shape
from sparse_cycle import solve_graph


def main():
    rng = Random(914213)
    edges = list(product(range(4), range(4, 8)))
    orientations = Counter()
    yes = no = rejected = 0
    for bits in range(1 << len(edges)):
        adj = connect(8, [edge for i, edge in enumerate(edges) if bits >> i & 1])
        support = shape(adj, 4)  # Enumerates all trees on each shore.
        orientations[support] += 1
        masks = tuple(rng.randrange(1, 8) for _ in adj)
        lists = [LIST[m] for m in masks]
        try:
            colors = solve_graph(3, adj, lists)
        except ValueError as error:
            assert support == 'neither' and 'no join tree' in str(error), bits
            rejected += 1
            continue
        assert support != 'neither', bits
        # One bit per assignment of the eight vertices to three colors.
        feasible = bool(edges_bitset(adj) & lists_bitset(masks))
        assert (colors is not None) == feasible, bits
        if feasible:
            assert len(colors) == len(adj) and all(
                colors[u] in lists[u] and all(colors[v] != colors[u] for v in row)
                for u, row in enumerate(adj)), bits
            yes += 1
        else:
            no += 1
    assert orientations == Counter(both=57928, x=912, y=912, neither=5784)
    print('4+4 host orientations', sorted(orientations.items()))
    print(f'PASS feasible={yes} infeasible={no} rejected={rejected} total={yes+no+rejected}')


if __name__ == '__main__':
    main()
