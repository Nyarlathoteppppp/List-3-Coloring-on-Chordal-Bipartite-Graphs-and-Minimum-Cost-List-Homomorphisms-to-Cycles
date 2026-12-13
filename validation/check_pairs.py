"""Independently check decisions and certificates by enumerating right-side colors."""

import sys
from itertools import combinations, product
from pathlib import Path
from random import Random

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sparse_cycle import solve_pairs


def brute(bags, options, right):
    # Given a complete coloring of Y, the bags choose options independently.
    choices = [[set(a) for a in row] for row in options]
    for assignment in product(*right):
        for bag, row in zip(bags, choices):
            used = {assignment[y] for y in bag}
            if not any(used <= a for a in row):
                break
        else:
            return assignment
    return None


def valid(bags, options, right, answer):
    chosen, colors = answer
    return (
        len(chosen) == len(bags)
        and len(colors) == len(right)
        and all(c in row for c, row in zip(colors, right))
        and all(0 <= i < len(row) and all(colors[y] in row[i] for y in bag)
                for i, row, bag in zip(chosen, options, bags))
    )


def special():
    yield [[], []], [[(0,)], [(3, 4)]], [[1, 2]]
    yield [[], [0], []], [[(3,)], [(3, 0)], [(3,)]], [[0], [3, 4]]
    yield [[0], []], [[(1,)], []], [[1]]
    yield [[0]], [[(1,)]], [[]]
    yield [[0]], [[(1,)]], [[1], []]
    yield [[0], [0]], [[(1,)], [(1,)]], [[0, 1]]
    yield [[0], [0]], [[(1,)], [(0,)]], [[0, 1]]
    yield [[0, 1]], [[(0,), (1,)]], [[0], [1]]
    yield [[0, 1], [0, 1]], [[(0, 1)], [(1, 0)]], [[0], [1]]
    yield [[0], [0, 1]], [[(1000003,)], [(0, 1000003)]], [[1000003], [0]]
    # Adjacent separators alternate between monochromatic and mixed.
    for flipped in (0, 1):
        bags = [[2*x, 2*x+1, 2*x+2, 2*x+3] for x in range(8)]
        options = [[(x % 2, 1 - x % 2)] for x in range(8)]
        right = [[c ^ flipped] for c in (0, 0, 1, 1, 0, 1) * 3]
        yield bags, options, right
    # Induced six-cycle with a central bag, and two disconnected components.
    yield [[0, 1], [1, 2], [2, 0], [0, 1, 2]], [[(0, 1), (2,)]] * 4, [[0], [1], [0, 2]]
    yield [[0, 1], [1], [2], [2, 3]], [[(0, 2)], [(2,)], [(7,)], [(7, 6)]], [[0], [2], [7], [6]]


def two_bags():
    # All combinations of these option profiles and all nonempty 3-color lists.
    profiles = [[(0,)], [(1,)], [(2,)], [(0, 1)], [(1, 0), (0, 1), (1, 0)],
                [(0,), (1,), (1, 0)], [(0, 2), (1, 0)],
                [(1, 2), (0, 2), (0, 1)], [(1, 0), (1, 2)]]
    lists = [list(a) for r in (1, 2, 3) for a in combinations(range(3), r)]
    for left, right in product(profiles, repeat=2):
        for rows in product(lists, repeat=3):
            yield [[0, 1, 2], [2, 1]], [left, right], list(rows)


def random_cases():
    rng = Random(314159)
    for t in range(12000):
        n, m = rng.randint(2, 9), rng.randint(2, 7)
        palette = rng.sample(range(128), rng.randint(5, 12))
        a, b = palette[:2]
        # Random recursive tree, path or star. Each y starts a connected
        # subtree and grows only via children of nodes already present.
        parent = [None] + [rng.randrange(x) if t % 3 == 0 else
                           (x-1 if t % 3 == 1 else 0) for x in range(1, n)]
        bags = [[] for _ in range(n)]
        for y in range(m):
            start = 0 if y == 0 else rng.randrange(n+1)  # n leaves y isolated
            for x in range(start, n):
                if x == start or (y in bags[parent[x]] and rng.random() < 0.75):
                    bags[x].append(y)
        right = []
        for y in range(m):
            row = rng.sample(palette, rng.randint(1, 3))
            if t % 4 != 0:
                row = list(dict.fromkeys([rng.choice([a, b])] + row))[:3]
            rng.shuffle(row)
            right.append(row)
        options = []
        rng.shuffle(bags)
        for bag in bags:
            rng.shuffle(bag)
            row = [tuple(rng.sample(palette, rng.choice([1, 2, 2])))
                   for _ in range(rng.randint(1, 4))]
            if t % 4 == 1 or rng.random() < 0.55:
                row.append(rng.choice([(a, b), (b, a)]))
            if rng.random() < 0.3:
                row.append(rng.choice(row)[::-1])
            rng.shuffle(row)
            options.append(row)
        yield bags, options, right


def main():
    total = feasible = 0
    for family in (special, two_bags, random_cases):
        yes = no = 0
        for i, (bags, options, right) in enumerate(family()):
            expected = brute(bags, options, right)
            try:
                result = solve_pairs([b[:] for b in bags], [a[:] for a in options],
                                     [r[:] for r in right])
                if (expected is None) != (result is None) or (
                        result is not None and not valid(bags, options, right, result)):
                    raise AssertionError(f"oracle={expected!r} solver={result!r}")
            except Exception:
                print(f"{family.__name__}[{i}] {bags=} {options=} {right=}", flush=True)
                raise
            yes += expected is not None
            no += expected is None
        total += yes + no
        feasible += yes
        print(f"{family.__name__}: feasible={yes} infeasible={no} total={yes+no}", flush=True)
    print(f"PASS feasible={feasible} infeasible={total-feasible} total={total}")


if __name__ == "__main__":
    main()
