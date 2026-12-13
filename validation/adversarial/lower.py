"""Check the input lower bound construction after every single-record change."""

from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")


def check(n, edges, precolored, shore, expected):
    neighbors = [set() for v in range(n)]
    for u, v in edges:
        assert u != v and shore[u] ^ shore[v] and v not in neighbors[u]
        assert u not in precolored or v not in precolored
        neighbors[u].add(v)
        neighbors[v].add(u)
    # A chordless cycle of length at least six through r yields a path
    # between two of its neighbors. It avoids all other neighbors of r
    # and every common neighbor of the pair.
    for r in range(n):
        for u, v in combinations(neighbors[r], 2):
            if min(len(neighbors[u]), len(neighbors[v])) < 2:
                continue
            avoid = (neighbors[r] - {u, v}) | (neighbors[u] & neighbors[v])
            queue = [u]
            seen = avoid | {u}
            for a in queue:
                for b in neighbors[a] - seen:
                    assert b != v
                    queue.append(b)
                    seen.add(b)
    order = sorted(
        (i for i in range(n) if i not in precolored), key=lambda v: -len(neighbors[v])
    )
    assignment = dict(precolored)

    def search(i):
        if i == len(order):
            return True
        v = order[i]
        for c in range(3):
            if all(assignment.get(u) != c for u in neighbors[v]):
                assignment[v] = c
                if search(i + 1):
                    return True
                del assignment[v]
        return False

    assert search(0) == expected


if __name__ == "__main__":
    count = 0
    for a in range(1, 10):
        for b in range(1, 10):
            n = 3 * (a + b) + 1
            core = [(u, v) for u in range(a) for v in range(a, a + b)]
            edges = core[:]
            precolored = {n - 1: 0}
            shore = [0] * a + [1] * b
            for v in range(a + b):
                for c in (1 - shore[v], 2):
                    j = len(shore)
                    shore.append(1 - shore[v])
                    precolored[j] = c
                    edges.append((v, j))
            shore.append(1)
            check(n, edges, precolored, shore, True)
            for i, (u, v) in enumerate(core):
                check(
                    n,
                    edges[:i] + [(u, n - 1)] + edges[i + 1 :],
                    precolored,
                    shore,
                    False,
                )
                count += 1
            for v in range(a + b):
                replacement = dict(precolored)
                replacement[a + b + 2 * v] = shore[v]
                check(n, edges, replacement, shore, False)
                count += 1
    print(
        "81 feasible seed graphs,",
        count,
        "one-record flips all infeasible, all simple chordal bipartite and independently precolored",
    )
