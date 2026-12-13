"""Check the restricted two-choice problem via Huang, Johnson and Paulusma.

Source: https://arxiv.org/pdf/1407.1480#page=5, pp. 5-7, J'_I, Lemmas 3-4,
Theorem 3.  Run with python3 check_hardness.py.

General argument.  On X = B union C each list {s,t} gives two options
[4] minus {s} and [4] minus {t}. On Y = variables union A keep the lists.
A right colour belongs to the chosen triple of every neighbour exactly
when it is different from each of their left colours.  This preserves
solutions bijectively.  The two options are per vertex, with four distinct
triples in the whole construction.  Each right list has size at most three.

Join tree.  Concatenate all ordered b pairs into a spine.  Hang each c from
a b incident with its a.  For an a the support is one b or two consecutive
b's plus that c, and for a variable it is the spine plus its incident c's.
Thus all right supports are connected, regardless of clause overlap.
After fixing variable colours the two paths per clause are independent,
as are different clauses.  Each pair of paths implements positive NAE.
The polynomial reduction and efficient verification give NP-completeness.

Finite checks below exhaust one clause and all nonempty subsets of the
ten distinct positive triples of five labelled variables, in sorted order.
The latter check uses the local relation and witnesses, not exhaustive
colouring of whole graphs. The general argument does not assume this bound.
"""

from itertools import combinations, product
from math import prod

PALETTE = frozenset((1, 2, 3, 4))


def construct(n, clauses):
    """Build the two shores, supports and a caterpillar on B union C."""
    variables = [('x', i) for i in range(n)]
    left, right = {}, {v: (1, 2) for v in variables}
    support = {v: set() for v in variables}
    spine, leaves = [], []
    for j, clause in enumerate(clauses):
        for q in (2, 1):  # unprimed, primed
            b = [('b', j, q, i) for i in range(2)]
            spine.extend(b)
            for v in b:
                left[v] = (3, 4)
                for x in variables:
                    support[x].add(v)
            for i, row in enumerate(((q, 4), (q, 3, 4), (q, 3))):
                a, c = ('a', j, q, i), ('c', j, q, i)
                left[c] = (1, 2)
                right[a] = row
                support[a] = {c, *b[max(0, i-1):i+1]}
                support[variables[clause[i]]].add(c)
                leaves.append((c, b[i//2]))
    return left, right, support, spine, leaves


def verify_structure(instance, n, m):
    left, right, support, spine, leaves = instance
    assert len(left) == 10*m and len(right) == n + 6*m
    assert sum(map(len, support.values())) == 4*n*m + 20*m
    options = {v: [PALETTE - {s} for s in row] for v, row in left.items()}
    assert all(len(set(pair)) == 2 and all(len(t) == 3 for t in pair)
               for pair in options.values())
    assert len(set().union(*options.values())) == 4
    assert all(2 <= len(row) <= 3 for row in right.values())
    assert len(set(spine)) == len(spine) == 4*m
    assert len({c for c, _ in leaves}) == len(leaves) == 6*m
    assert all(b in spine and c not in spine for c, b in leaves)
    assert set(spine) | {c for c, _ in leaves} == set(left)
    tree = {v: set() for v in left}
    for u, v in list(zip(spine, spine[1:])) + leaves:
        tree[u].add(v)
        tree[v].add(u)
    for neighbours in support.values():
        todo = [next(iter(neighbours))]
        seen = set(todo)
        for u in todo:
            for v in tree[u] & neighbours - seen:
                seen.add(v)
                todo.append(v)
        assert seen == neighbours
    return options


def path_count(q, pins):
    """Direct colourings of a-b-a-b-a and its three subdivision vertices."""
    ways = 0
    for path in product((q, 4), (3, 4), (q, 3, 4), (3, 4), (q, 3)):
        if any(u == v for u, v in zip(path, path[1:])):
            continue
        for cs in product((1, 2), repeat=3):
            if all(x != c != a for x, c, a in zip(pins, cs, path[::2])):
                ways += 1  # b and every variable have disjoint lists
    return ways


def local_table():
    instance = construct(3, [(0, 1, 2)])
    left, right, support, _, _ = instance
    options = verify_structure(instance, 3, 1)
    witnesses = {}
    print("pins  D  D'  product  triple-model")
    for pins in product((1, 2), repeat=3):
        counts = [path_count(q, pins) for q in (2, 1)]
        total = 0
        for selected in product(*options.values()):
            choices = dict(zip(options, selected))
            residual = {}
            for y, row in right.items():
                domain = (pins[y[1]],) if y[0] == 'x' else row
                residual[y] = set(domain).intersection(*(choices[v] for v in support[y]))
            ways = prod(map(len, residual.values()))
            total += ways
            if ways and pins not in witnesses:
                witnesses[pins] = {v: next(iter(PALETTE - t)) for v, t in choices.items()}
                witnesses[pins].update({v: min(d) for v, d in residual.items() if v[0] == 'a'})
        assert total == prod(counts)
        assert (total > 0) == (len(set(pins)) > 1)
        print(''.join(map(str, pins)), *counts, prod(counts), total, sep='  ')
    return witnesses


def formula_checks(witnesses):
    all_clauses = list(combinations(range(5), 3))
    checked = sat = pin_checks = extensions = 0
    for m in range(1, len(all_clauses)+1):
        for clauses in combinations(all_clauses, m):
            instance = construct(5, clauses)
            verify_structure(instance, 5, m)
            left, right, support, _, _ = instance
            checked += 1
            any_solution = False
            for values in product((1, 2), repeat=5):
                pin_checks += 1
                triples = [tuple(values[i] for i in c) for c in clauses]
                possible = all(t in witnesses for t in triples)
                assert possible == all(not (values[i] == values[j] == values[k])
                                       for i, j, k in clauses)
                if possible:
                    any_solution = True
                    extensions += 1
                    colour = {('x', i): x for i, x in enumerate(values)}
                    for j, pins in enumerate(triples):
                        for (kind, _, q, pos), s in witnesses[pins].items():
                            colour[kind, j, q, pos] = s
                    assert all(colour[v] in row for v, row in left.items())
                    assert all(colour[y] in right[y] and all(colour[v] != colour[y] for v in adj)
                               for y, adj in support.items())
            sat += any_solution
    print(f"formulas and caterpillars checked: {checked}, SAT: {sat}, UNSAT: {checked-sat}")
    print(f"formula/assignment pairs: {pin_checks}, full witnesses verified: {extensions}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    formula_checks(local_table())
