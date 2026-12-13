"""Enumerate possible host trees and ternary assignments for the 4+4 check."""
from functools import lru_cache
from itertools import combinations

COLORS = (0, 1, 2)
LIST = tuple(tuple(i for i in COLORS if m >> i & 1) for m in range(8))


def connect(n, edges):
    g = [[] for _ in range(n)]
    for a, b in edges:
        g[a].append(b)
        g[b].append(a)
    return g


@lru_cache(None)
def all_trees(n):
    """Each candidate tree is encoded by the collection of its connected subsets."""
    if n == 0:
        return (frozenset([0]),)
    out = []
    for edges in combinations(combinations(range(n), 2), n-1):
        g = connect(n, edges)
        ok = {0}
        for s in range(1, 1 << n):
            seen = 0
            stack = [(s & -s).bit_length()-1]
            while stack:
                i = stack.pop()
                if (s >> i & 1) and not (seen >> i & 1):
                    seen |= 1 << i
                    stack.extend(g[i])
            if seen == s:
                ok.add(s)
        if (1 << n)-1 in ok:
            out.append(frozenset(ok))
    assert len(out) == (1 if n == 1 else n**(n-2))
    return out


def admits_host(g, a, b):
    index = {u:i for i, u in enumerate(a)}
    required = {sum(1 << index[v] for v in g[u]) for u in b}
    return any(required <= t for t in all_trees(len(a)))


def shape(g, p):
    # A disconnected graph can use opposite host orientations per component.
    unseen = set(range(len(g)))
    orientations = {1, 2}
    while unseen:
        component = set()
        q = [next(iter(unseen))]
        while q:
            u = q.pop()
            if u not in unseen:
                continue
            unseen.remove(u)
            component.add(u)
            q.extend(g[u])
        a = sorted(i for i in component if i < p)
        b = sorted(i for i in component if i >= p)
        allowed = set()
        if admits_host(g, a, b):
            allowed.add(1)
        if admits_host(g, b, a):
            allowed.add(2)
        if not allowed:
            return 'neither'
        orientations &= allowed
    return {0:'mixed', 1:'x', 2:'y', 3:'both'}[sum(orientations)]


@lru_cache(None)
def truth_table(n):
    # Bit j represents the literal tuple of ternary digits of the integer j.
    all_bits = (1 << (3**n))-1
    eq = []
    for i in range(n):
        block = 3**i
        zero = ((1 << block)-1)*(all_bits // ((1 << (3*block))-1))
        eq.append([zero << (block*c) for c in COLORS])
    allowed = [[sum(eq[i][c] for c in LIST[m]) for m in range(8)] for i in range(n)]
    proper = {(u,v):all_bits ^ sum(eq[u][c] & eq[v][c] for c in COLORS)
              for u,v in combinations(range(n), 2)}
    return all_bits, allowed, proper


def edges_bitset(g):
    result, _, valid = truth_table(len(g))
    for v, row in enumerate(g):
        for w in row:
            if v < w:
                result &= valid[v,w]
    return result


def lists_bitset(masks):
    result, allowed, _ = truth_table(len(masks))
    for v, m in enumerate(masks):
        result &= allowed[v][m]
    return result
