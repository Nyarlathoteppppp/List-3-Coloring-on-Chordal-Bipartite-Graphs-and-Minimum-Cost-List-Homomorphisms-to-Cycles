"""Check shore selection, decisions and original-order C_k certificates."""

import sys
from itertools import product
from pathlib import Path
from random import Random

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sparse_cycle import solve_graph


def cases():
    yield 3, [], [], True
    yield 5, [], [[4], [3, 1], [0]], True
    yield 5, [], [[4], [], [0]], True

    rng = Random(271828)
    cycle = [(i, (i + 1) % 6) for i in range(6)]
    # Only the shore containing the new vertex supports a tree (a star).
    # On the other shore the three pairs would force a triangle.
    first = cycle + [(6, i) for i in (1, 3, 5)]
    second = cycle + [(6, i) for i in (0, 2, 4)]
    mixed = first + [(u + 7, v + 7) for u, v in second]
    for k in (3, 4, 5, 6, 2**127 - 1, 2**256):
        yield k, cycle, [[0, 1]] * 6, False
        yield k, cycle, [[0]] * 6, False
        yield k, first + [(u + 7, v + 7) for u, v in cycle], [[0, 1]] * 13, False
        # Starting at 0 and 7 requires opposite choices. Vertex 14 is isolated.
        rows = [[0], [k - 1]] * 3 + [[0]] + [[0], [1]] * 3 + [[1], [k // 2]]
        yield k, mixed, rows, True
        yield k, mixed, rows[:13] + [[0], rows[14]], True
        for _ in range(32):
            order = list(range(15))
            rng.shuffle(order)
            edges = [(order[u], order[v]) for u, v in mixed]
            rng.shuffle(edges)
            lists = [None] * len(order)
            for i, j in enumerate(order):
                lists[j] = rows[i][:]
                if rng.randrange(2):
                    lists[j].append((rows[i][0] + 2) % k)
                    rng.shuffle(lists[j])
            yield k, edges, lists, True

    # Every labelled 3+3 graph. A tree on three nodes can realize any two
    # prescribed pairs. All three are prescribed exactly for a six-cycle.
    possible = list(product(range(3), range(3, 6)))
    for mask in range(1 << len(possible)):
        edges = [e for i, e in enumerate(possible) if mask & (1 << i)]
        supported = any(sum(v in e for e in edges) != 2 for v in range(6))
        for k in (3, 4, 7):
            lists = [rng.sample(range(k), rng.randint(1, 3)) for _ in range(6)]
            yield k, edges, lists, supported


def main():
    yes = no = rejected = 0
    for i, (k, edges, lists, supported) in enumerate(cases()):
        adj = [[] for _ in lists]
        for u, v in edges:
            adj[u].append(v)
            adj[v].append(u)
        try:
            answer = solve_graph(k, adj, [row[:] for row in lists])
        except ValueError:
            if supported:
                raise
            rejected += 1
            continue
        if not supported:
            raise AssertionError(f"case {i}: expected ValueError for {edges=}")
        feasible = any(all(abs(c[u] - c[v]) in (1, k - 1) for u, v in edges)
                       for c in product(*lists))
        valid = (answer is not None and len(answer) == len(lists)
                 and all(type(c) is int and c in row for c, row in zip(answer, lists))
                 and all((answer[u] - answer[v]) % k in (1, k - 1) for u, v in edges))
        if (answer is not None) != feasible or valid != feasible:
            raise AssertionError(f"case {i}: {k=} {edges=} {lists=} {feasible=} {answer=}")
        yes += feasible
        no += not feasible
    print(f"PASS feasible={yes} infeasible={no} rejected={rejected} total={yes+no+rejected}")


if __name__ == "__main__":
    main()
