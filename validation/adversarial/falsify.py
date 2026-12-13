"""Check period coordinates, cost duality and recovery by exact enumeration.

All counters are cumulative. A case is one input graph with a fixed target,
lists and rational costs. One case can have several parity and period models.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, lcm
from random import Random

from ortools.graph.python.min_cost_flow import SimpleMinCostFlow

if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")

rng = Random(0xB17FE)
counts = Counter()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def minus(a, b, c=1):
    return tuple(x - c * y for x, y in zip(a, b))


def basis(A, eps, eta):
    """Column gcd elimination of Aw=0 with w=eps+eta*y. Keep the inverse transforms too."""
    d = len(eps)
    columns = [tuple(int(i == j) for i in range(d)) for j in range(d)]
    inverse = list(columns)
    w = eps
    for a in A:
        b = -dot(a, w)
        coeff = [dot(a, u) for u in columns]
        assert b % eta == 0
        b //= eta
        if not any(coeff):
            if b:
                return None
            continue
        for j in range(1, len(columns)):
            while coeff[j]:
                m = coeff[0] // coeff[j]
                columns[0], columns[j] = columns[j], minus(columns[0], columns[j], m)
                inverse[0], inverse[j] = minus(inverse[j], inverse[0], -m), inverse[0]
                coeff[0], coeff[j] = coeff[j], coeff[0] % coeff[j]
        if b % coeff[0]:
            return None
        w = minus(w, columns.pop(0), -eta * (b // coeff[0]))
        inverse.pop(0)
    # Stress-test nonunique representatives and ill-conditioned unimodular bases
    for j in range(1, len(columns)):
        f = rng.choice([0, 3, -13, 127])
        columns[j] = minus(columns[j], columns[j - 1], f)
        inverse[j - 1] = minus(inverse[j - 1], inverse[j], -f)
    for col in columns:
        w = minus(w, col, eta * rng.choice([0, -2, 31]))
    assert all(dot(a, w) == 0 and all(dot(a, col) == 0 for col in columns) for a in A)
    assert all(
        dot(u, v) == (i == j)
        for i, u in enumerate(inverse)
        for j, v in enumerate(columns)
    )
    return w, columns, inverse


def sssp(n, edges):
    """Bellman-Ford from a virtual zero source. Return None on a negative cycle."""
    x = [0] * n
    for _ in range(n):
        done = True
        for i, j, c in edges:
            if x[i] + c < x[j]:
                x[j] = x[i] + c
                done = False
        if done:
            return x
    return None


def network(k, edges, costs_by_vertex, p, w0, M, z):
    """Solve a fixed-period model and verify the recovered rational objective.

    M is stored by columns. Each edge has two oriented inequalities for
    vertex heights. The quotient of the largest allowed predecessor determines
    the arc length, adjusted by the period coordinates z.
    """
    R = lcm(2, k) // 2
    eta = 2 * R // k
    flow_solver = SimpleMinCostFlow()
    residues = []
    node_index = []
    nodes = []
    arcs = []
    sigma = []
    constant = 0
    s = len(M)
    H = max([0] + [abs(i) for col in M for i in col])
    for v, costs in enumerate(costs_by_vertex):
        tab = {}
        for label, cost in costs.items():
            # Each label determines a parity-compatible height mod 2R.
            b = label if label % 2 == p[v] else label + k
            if b % 2 != p[v]:
                continue
            r = (b - p[v]) // 2
            assert 0 <= r < R and (2 * r + p[v]) % k == label
            tab[r] = cost
        if not tab:
            return None
        a = sorted(tab)
        j = len(nodes)
        node_index.append({r: j + i for i, r in enumerate(a)})
        residues.append(a)
        constant += tab[a[0]]
        for i, r in enumerate(a):
            nodes.append((v, r))
            t = (i + 1) % len(a)
            arcs.append((j + i, j + t, int(t == 0)))
            sigma.append(tab[a[t]] - tab[r])
    max_quotient = 0
    for e, (a, b) in enumerate(edges):
        for h in (1, -1):
            u, v = (a, b) if h == 1 else (b, a)
            c = 1 - p[v] + p[u] - h * k * w0[e]
            assert c % 2 == 0
            for r in residues[u]:
                prev = max(a + R * ((r + c // 2 - a) // R) for a in residues[v])
                q, rp = divmod(prev, R)
                max_quotient = max(max_quotient, abs(q))
                arcs.append(
                    (
                        node_index[u][r],
                        node_index[v][rp],
                        q - h * sum(M[i][e] * z[i] for i in range(s)),
                    )
                )
    x = sssp(len(nodes), arcs)
    if x is None:
        counts["infeasible_sssp"] += 1
        return None
    if s:
        assert max(map(abs, z)) <= factorial(s) * H ** (s - 1) * (
            max_quotient + len(costs_by_vertex) - 1
        )
    counts["max_z_bits"] = max(
        [counts["max_z_bits"]] + [abs(i).bit_length() for i in z]
    )
    scale = lcm(*(a.denominator for a in sigma))
    total_supply = sum(max(0, int(a * scale)) for a in sigma)
    for i, h in enumerate(sigma):
        assert (h * scale).denominator == 1
        flow_solver.set_node_supply(i, int(h * scale))
    # Keep the cost on the first arc of each private three-arc path.
    next_node = len(nodes)
    for a, b, c in arcs:
        flow_solver.add_arc_with_capacity_and_unit_cost(
            a, next_node, total_supply + 1, c
        )
        flow_solver.add_arc_with_capacity_and_unit_cost(
            next_node, next_node + 1, total_supply + 1, 0
        )
        flow_solver.add_arc_with_capacity_and_unit_cost(
            next_node + 1, b, total_supply + 1, 0
        )
        next_node += 2
    assert flow_solver.solve() == flow_solver.OPTIMAL
    flow = [flow_solver.flow(3 * i) for i in range(len(arcs))]
    assert all(
        flow_solver.flow(3 * i + j) == v for i, v in enumerate(flow) for j in (1, 2)
    )
    counts["solved_flows"] += 1
    counts["nonzero_period_flows"] += any(
        w0[e] + eta * sum(z[j] * M[j][e] for j in range(s)) for e in range(len(edges))
    )
    counts["negative_supply_flows"] += any(v < 0 for v in sigma)
    counts["negative_optimal_flows"] += flow_solver.optimal_cost() < 0
    counts["zero_supply_flows"] += not total_supply
    counts["saturated"] += max(flow) == total_supply + 1
    y = sssp(
        len(nodes), arcs + [(b, a, -c) for j, (a, b, c) in enumerate(arcs) if flow[j]]
    )
    assert y is not None
    y = [j - min(y[i] for i in node_index[0].values()) for j in y]
    assert max(map(abs, y)) <= len(costs_by_vertex)

    # Shared shifts round the 3:4 mixture of a feasible point and an optimum.
    def labels(t):
        h = [
            p[v] + 2 * min(r + R * t[node] for r, node in node_index[v].items())
            for v in range(len(costs_by_vertex))
        ]
        for e, (u, v) in enumerate(edges):
            assert (
                abs(
                    h[v]
                    - h[u]
                    + k * (w0[e] + eta * sum(z[j] * M[j][e] for j in range(s)))
                )
                == 1
            )
        return [i % k for i in h]

    b = labels(y)
    val = sum(costs_by_vertex[v][a] for v, a in enumerate(b))
    assert (
        val
        == constant - Q(flow_solver.optimal_cost(), scale)
        == constant + dot(sigma, y)
    )
    a = labels(x)
    mix = [(u * 3 + v * 4) for u, v in zip(x, y)]
    out = [labels([(u + h) // 7 for u in mix]) for h in range(7)]
    for v in range(len(costs_by_vertex)):
        assert Counter(i[v] for i in out) == Counter([a[v]] * 3 + [b[v]] * 4)
    counts["fractional_nonconstant"] += a != b
    return val


def check(k, edges, costs_by_vertex):
    """Build short-walk equations and compare network optima with listed maps."""
    n = len(costs_by_vertex)
    L = lcm(k, 2)
    eta = L // k
    g = [[] for i in range(n)]
    for i, (u, v) in enumerate(edges):
        g[u].append((v, i, 1))
        g[v].append((u, i, -1))
    parent = [None] * n
    parent[0] = 0
    order = [0]
    depth_parity = [0] * n
    tree = set()
    for u in order:
        rng.shuffle(g[u])
        for v, e, h in g[u]:
            if parent[v] is None:
                order.append(v)
                parent[v] = u
                depth_parity[v] = 1 - depth_parity[u]
                tree.add(e)
    assert len(order) == n
    chords = [e for e in range(len(edges)) if e not in tree]
    pos = {e: i for i, e in enumerate(chords)}
    bipartite = all(depth_parity[u] != depth_parity[v] for u, v in edges)
    counts["cases"] += 1
    if k % 2 == 0 and not bipartite:
        return
    # BFS in the parity cover, keeping only coordinates on chords of the tree.
    equations = set()
    for root in range(n):
        dist = {(root, 0): 0}
        path_vector = {(root, 0): (0,) * len(chords)}
        q = [(root, 0)]
        for u, i in q:
            for v, e, sign in g[u]:
                j = (v, 1 - i)
                b = list(path_vector[u, i])
                if e in pos:
                    b[pos[e]] += sign
                if j not in dist:
                    q.append(j)
                    dist[j] = dist[u, i] + 1
                    path_vector[j] = tuple(b)
                elif dist[j] + 1 + dist[u, i] < L:
                    delta = minus(b, path_vector[j])
                    if any(delta):
                        equations.add(delta)
    eps = tuple(
        (1 - depth_parity[edges[e][1]] + depth_parity[edges[e][0]]) % 2 if k % 2 else 0
        for e in chords
    )
    basis_data = basis(sorted(equations), eps, eta)

    def extend(row):
        return tuple(0 if e in tree else row[pos[e]] for e in range(len(edges)))

    if basis_data is not None:
        w0, cols, inverse = basis_data
        counts["positive_dimension"] += bool(cols)
        counts["max_dim"] = max(counts["max_dim"], len(cols))
    else:
        counts["parity_failure"] += 1

    def enumerate_periods(parity):
        answers = {}
        # Enumerate labels directly. Derive the periods only after the map is complete.
        assignment = [None] * n

        def search(i, c):
            if i == n:
                assert basis_data is not None
                w = tuple(
                    (1 if (assignment[v] - assignment[u]) % k == 1 else -1)
                    for u, v in edges
                )
                heights = [0] * n
                for a in order[1:]:
                    heights[a] = heights[parent[a]] + (
                        1 if (assignment[a] - assignment[parent[a]]) % k == 1 else -1
                    )
                period = tuple(
                    (w[e] + heights[edges[e][0]] - heights[edges[e][1]]) // k
                    for e in chords
                )
                z = tuple(dot(r, minus(period, w0)) // eta for r in inverse)
                assert all(
                    period[i]
                    == w0[i] + eta * sum(col[i] * x for x, col in zip(z, cols))
                    for i in range(len(w0))
                )
                answers[z] = min(answers.get(z, c), c)
                counts["listed_maps"] += 1
                return
            v = order[i]
            for a, val in costs_by_vertex[v].items():
                if k % 2 == 0 and a % 2 != parity[v]:
                    continue
                if all(
                    assignment[u] is None or (assignment[u] - a) % k in (1, k - 1)
                    for u, e, h in g[v]
                ):
                    assignment[v] = a
                    search(i + 1, c + val)
                    assignment[v] = None

        search(0, Q())
        return answers

    for t in range(1 if k % 2 else 2):
        parity = [i ^ t for i in depth_parity]
        answers = enumerate_periods(parity)
        if basis_data is None:
            continue
        # Include the periods of every legal map and probe other values, too.
        test_periods = set(answers)
        test_periods.add((0,) * len(cols))
        if cols:
            test_periods.add(tuple(rng.randint(-3, 3) for i in cols))
            a = list(next(iter(answers), (0,) * len(cols)))
            a[rng.randrange(len(cols))] += 1
            test_periods.add(tuple(a))
        for z in test_periods:
            cost = network(
                k,
                edges,
                costs_by_vertex,
                parity,
                extend(w0),
                [extend(c) for c in cols],
                z,
            )
            assert cost == answers.get(z), (
                k,
                edges,
                costs_by_vertex,
                parity,
                z,
                cost,
                answers,
            )
            counts["checked_models"] += 1
    counts["reached"] += 1


def instance(k, edges, n, mode):
    """Create full, sampled, two-candidate or singleton lists in random edge order."""
    rng.shuffle(edges)
    edges = [(u, v) if rng.randrange(2) else (v, u) for u, v in edges]
    base = rng.choice([0, k - 1, k // 2])
    costs_by_vertex = []
    for v in range(n):
        labels = (
            list(range(k)) if k <= 15 else list({(base + h) % k for h in range(-2, 4)})
        )
        if mode == 1:
            labels = rng.sample(labels, rng.randrange(1, len(labels) + 1))
        if mode == 2:
            labels = list(dict.fromkeys([(v + base) % k, rng.choice(labels)]))
        if mode == 3:
            labels = [(base + v) % k]
        costs_by_vertex.append(
            {a: Q(rng.randint(-11, 11), rng.randrange(1, 12)) for a in labels}
        )
    check(k, edges, costs_by_vertex)


if __name__ == "__main__":
    # Start from a labeled spanning path and enumerate every set of extra edges.
    for n in range(1, 6):
        prior = [(v, v - 1) for v in range(1, n)]
        extras = [(v, u) for v in range(n) for u in range(v - 1)]
        for bits in product([0, 1], repeat=len(extras)):
            for k in (3, 4, 5, 6, 7, 8, 9, 2**127 - 1, 2**256):
                for j in range(4):
                    instance(k, prior + [e for e, b in zip(extras, bits) if b], n, j)
    print("small", sorted(counts.items()), flush=True)
    for n in range(3, 13):
        ring = [(v, (v + 1) % n) for v in range(n)]
        for k in [3, 4, 5, 6, 7, 8, n]:
            for mode in range(4):
                instance(k, ring[:], n, mode)
    print("rings", sorted(counts.items()), flush=True)
    for trial in range(4200):
        k = rng.choice(
            [3, 3, 3, 4, 5, 5, 6, 7, 8, 9, 10, 2**127 - 1, 2**256, 2**1024 + 1]
        )
        n = rng.randrange(2, 10)
        edges = {(rng.randrange(i), i) for i in range(1, n)}
        edges |= {e for e in combinations(range(n), 2) if rng.random() < 0.14}
        instance(k, sorted(edges), n, rng.randrange(3))
    print("all", sorted(counts.items()), flush=True)
