"""Reproducible differential tests for ../sparse_cycle.py (Python standard library).

python3 check_sparse.py --self-test  # no solver imported
python3 check_sparse.py              # JSON report on stdout, first failure on stderr
python3 check_sparse.py --case 103   # replay by 0-based index, same --seed

No join-tree or cycle-specific propagation routines are shared with the solver.
"""
import argparse
import json
import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from random import Random

LENGTHS = {str(k): k for k in range(3, 11)}
LENGTHS.update({"2^127-1": 2**127 - 1, "2^256": 2**256, "2^1024+1": 2**1024 + 1})
SHAPES = ("path", "star", "branch", "dense", "shared", "split")
TRIALS = 200  # per (length, shape)


def graph(bags, n_right):
    n = len(bags)
    adj = [[] for _ in range(n + n_right)]
    for x, row in enumerate(bags):
        for y in row:
            adj[x].append(n + y)
            adj[n + y].append(x)
    return adj


def components(adj):
    seen = set()
    for u in range(len(adj)):
        if u not in seen:
            seen.add(u)
            part = [u]
            for v in part:
                for w in adj[v]:
                    if w not in seen:
                        seen.add(w)
                        part.append(w)
            yield part


def oracle(k, bags, left, right):
    """Assign individual vertices, trying all remaining colours with forward checking."""
    adj = graph(bags, len(right))
    domains = list(left + right)
    values = [None] * len(adj)

    def search(todo):
        if not todo:
            return True
        u = min(todo, key=lambda i: (len(domains[i]), -len(adj[i])))
        rest = [v for v in todo if v != u]
        for c in domains[u]:
            values[u] = c
            changes = []
            for v in adj[u]:
                if values[v] is None:
                    changes.append((v, domains[v]))
                    domains[v] = [d for d in domains[v] if abs(c - d) in (1, k - 1)]
                    if not domains[v]:
                        break
            else:
                if search(rest):
                    return True
            for v, old in changes:
                domains[v] = old
        values[u] = None
        return False

    if all(search(part) for part in components(adj)):
        return values[:len(left)], values[len(left):]
    return None


def valid(k, bags, left, right, answer):
    if not isinstance(answer, tuple) or len(answer) != 2:
        return False
    for names, domains in zip(answer, (left, right)):
        if not isinstance(names, list) or len(names) != len(domains):
            return False
        if any(type(c) is not int or c not in row for c, row in zip(names, domains)):
            return False
    a, b = answer
    return all((a[x] - b[y]) % k in (1, k - 1)
               for x, row in enumerate(bags) for y in row)


def check_oracle():
    """Compare with Cartesian-product enumeration on every labelled 2+2 graph."""
    rng = Random(147)
    count = 0
    for k in LENGTHS.values():
        for mask in range(16):
            bags = [[j for j in range(2) if (mask >> (2*i + j)) & 1] for i in range(2)]
            if k == 3:
                domains = [[c for c in range(3) if (m >> c) & 1] for m in range(8)]
                samples = product(domains, repeat=4)
            else:
                palette = [k-1, 0, 1, 2]
                samples = ([rng.sample(palette, rng.randrange(5)) for _ in range(4)]
                           for _ in range(32))
            for rows in samples:
                args = k, bags, rows[:2], rows[2:]
                result = oracle(*args)
                brute = any(all(abs(t[i] - t[2+j]) in (1, k-1)
                                for i, row in enumerate(bags) for j in row)
                            for t in product(*rows))
                if brute != (result is not None) or (brute and not valid(*args, result)):
                    raise AssertionError((args, result, brute))
                count += 1
    return count


def fixtures(k):
    yield [], [], [], True
    yield [[], []], [[0], [1]], [], True
    yield [], [], [[k-1], [1]], True
    yield [[]], [[]], [[1]], False
    yield [[]], [[0]], [[]], False
    yield [[0]], [[0]], [[k-1]], True
    yield [[0]], [[k-1]], [[0]], True
    yield [[0]], [[k-1]], [[k-1]], False
    # Separate components must be able to choose opposite parity orientations.
    yield [[1], [0]], [[0], [1]], [[0], [1]], True
    # A long alternating path whose only pins are at its two endpoints.
    for end in (0, k-1):
        bags = [[0]] + [[i, i-1] for i in range(1, 12)] + [[11]]
        left = [[0]] + [[0, k-1] for _ in range(11)] + [[end]]
        yield bags, left, [[k-1, 0] for _ in range(12)], end == 0
    if k != 4:
        # Star host. All Y touch the centre. Each leaf forces its two Y equal.
        for last in (1, k-1):
            bags = [list(range(9))] + [[j+1, j] for j in range(8)]
            left = [[0]] + [[2, k-2] for _ in range(8)]
            right = [[1]] + [[1, k-1] for _ in range(7)] + [[last]]
            yield bags, left, right, last == 1


def incidence(rng, shape):
    """Construct the supports on a randomly relabelled host and check their connectivity."""
    n, m = rng.randint(5, 9), rng.randint(5, 10)
    order = rng.sample(range(n), n)
    tree = [[] for _ in order]
    for j in range(1, n):
        i = 0 if shape in ("star", "shared") else j-1
        if shape in ("branch", "dense"):
            i = rng.randrange(j)
        u, v = order[i], order[j]
        tree[u].append(v)
        tree[v].append(u)

    def grow(size):
        chosen = [rng.choice(order)]
        while len(chosen) < size:
            chosen.append(rng.choice([v for u in chosen for v in tree[u] if v not in chosen]))
        return chosen

    if shape == "split":
        # Two complete components, plus an isolate on each shore.
        mid = n // 2
        supports = [order[:mid]] * (m//2) + [order[mid:-1]] * (m-1-m//2) + [[]]
    elif shape == "shared":
        # Repeated separators: several universal Y plus a private Y at every bag.
        supports = [order] * rng.randint(2, 5) + [[u] for u in order]
    elif shape == "dense":
        supports = [order] + [grow(rng.randint(n-2, n)) for _ in range(m-1)]
    else:
        supports = [grow(rng.randint(1, n)) for _ in range(m)]
        if rng.randrange(4) == 0:
            supports[-1] = []
    rng.shuffle(supports)
    bags = [[] for _ in order]
    for y, support in enumerate(supports):
        if support and sum(v in support for u in support for v in tree[u]) != 2*(len(support)-1):
            raise AssertionError("disconnected support on generated X tree")
        for x in support:
            bags[x].append(y)
    for row in bags:
        rng.shuffle(row)
    return bags, supports


def random_case(rng, k, shape, i):
    bags, supports = incidence(rng, shape)
    a = rng.choice([0, k-1, rng.randrange(k)])
    palette = [(a + d) % k for d in range(-3, min(k, 10)-3)]
    if k > 10:
        palette += [rng.randrange(k) for _ in range(3)]
        palette = list(dict.fromkeys(palette))
    mode = i % 10

    def subset(pool, cap):
        return rng.sample(pool, rng.randint(1, min(cap, len(pool))))

    def containing(colour):
        row = subset(palette, 6)
        if colour not in row:
            row.append(colour)
        rng.shuffle(row)
        return row

    known = None
    if mode < 3:
        # Planted legal assignment, possibly with wraparound and both X images.
        xs = [rng.choice([a, (a+2) % k]) for _ in bags]
        ys = []
        for s in supports:
            used = {xs[x] for x in s}
            if len(used) == 1:
                ys.append((xs[s[0]] + rng.choice([-1, 1])) % k)
            else:
                ys.append((a+1) % k)
        left, right = list(map(containing, xs)), list(map(containing, ys))
        known = True
    elif mode in (3, 4):
        left = [subset(list(dict.fromkeys([a, (a-2) % k, (a+2) % k])), 3) for _ in bags]
        right = [subset([(a-1) % k, (a+1) % k], 2) for _ in supports]
    else:
        cap = 2 if mode == 5 else len(palette)
        left = [subset(palette, cap) for _ in bags]
        right = [subset(palette, cap) for _ in supports]
        if i % 40 == 9:
            rng.choice(left + right).clear()
            known = False
    return bags, left, right, known


def cases(seed):
    for label, k in LENGTHS.items():
        for fixture in fixtures(k):
            yield label, "fixture", fixture
        for shape in SHAPES:
            for i in range(TRIALS):
                rng = Random(f"{seed}/{label}/{shape}/{i}")
                yield label, shape, random_case(rng, k, shape, i)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=20261213)
    parser.add_argument("--case", type=int)
    parser.add_argument("--self-test", action="store_true")
    opts = parser.parse_args()
    if opts.self_test:
        self_checks = check_oracle()
    else:
        sys.dont_write_bytecode = True
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
        from sparse_cycle import solve

    total, coverage = Counter(), Counter()
    length, shape = defaultdict(Counter), defaultdict(Counter)
    unique = set()
    for index, (label, family, (bags, left, right, known)) in enumerate(cases(opts.seed)):
        if opts.case is not None and opts.case != index:
            continue
        k = LENGTHS[label]
        args = k, bags, left, right
        expected = result = None
        try:
            expected = oracle(*args)
            yes = expected is not None
            if known is not None and known != yes:
                raise AssertionError("oracle disagrees with fixture or planted answer")
            if yes and not valid(*args, expected):
                raise AssertionError("oracle returned invalid assignment")
            if not opts.self_test:
                # Keep the original input independent of any in-place solver changes.
                result = solve(k, *[[row[:] for row in shore] for shore in args[1:]])
                if (result is not None) != yes:
                    raise AssertionError("feasibility mismatch")
                if yes and not valid(*args, result):
                    raise AssertionError("invalid solver assignment")
        except Exception:
            print(json.dumps(dict(seed=opts.seed, case=index, family=family, k=k, bags=bags,
                                  left=left, right=right, oracle=expected, solver=result),
                             default=repr), file=sys.stderr)
            raise
        outcome = "YES" if yes else "NO"
        for group in total, length[label], shape[family]:
            group[outcome] += 1
        if family != "fixture":
            unique.add((k, *(tuple(tuple(sorted(row)) for row in shore) for shore in args[1:])))
        adj = graph(bags, len(right))
        coverage["multiple_components_with_edges"] += sum(
            bool(adj[part[0]]) for part in components(adj)) > 1
        coverage["isolates"] += any(not row for row in adj)
        coverage["empty_list"] += any(not row for row in left + right)
        coverage["unsorted_bag"] += any(row != sorted(row) for row in bags)
        coverage["unsorted_domain"] += any(row != sorted(row) for row in left+right)
        if not yes and all(left+right) and all(
                any((c-d) % k in (1, k-1) for c in left[x] for d in right[y])
                for x, row in enumerate(bags) for y in row):
            coverage["NO_despite_each_edge_feasible"] += 1
        if yes:
            a, b = expected if opts.self_test else result
            if any(abs(a[x]-b[y]) == k-1 for x,row in enumerate(bags) for y in row):
                coverage["witness_uses_wraparound"] += 1
        if opts.case is not None:
            break
    if not total:
        parser.error("no matching test index")
    report = dict(mode="self-test" if opts.self_test else "differential", seed=opts.seed,
                  cases=sum(total.values()), distinct_random_cases=len(unique), outcomes=total,
                  by_length=length, by_family=shape, coverage=coverage)
    if opts.self_test:
        report["oracle_vs_cartesian_product"] = self_checks
    if opts.case is not None:
        report["case"] = opts.case
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
