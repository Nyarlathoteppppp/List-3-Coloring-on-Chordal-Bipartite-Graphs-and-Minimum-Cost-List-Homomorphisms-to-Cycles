"""Audit stored pairs and reconstruct every feasible subtree with both defaults.

For each bag and option, an integer bitset indexes the complete assignments of
the Y shore that satisfy that option. Intersecting the sets for child subtrees
gives an exhaustive oracle for both feasibility and the two constant messages.
"""

import itertools
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from sparse_cycle import solve_pairs

if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")

SEED = 75128011
rng = random.Random(SEED)
counts = Counter()


def generate(i):
    """Generate overlapping paths, stars, and random families of bags."""
    X = rng.randint(2, 11)
    Y = rng.randint(2, 6)
    C = range(rng.randrange(3, 6))
    if i % 6 == 4:  # Force nested prefix overlaps and deep paths
        X = Y + 1
        bags = [list(range(max(0, x - 2), min(Y, x + 1))) for x in range(X)]
    elif i % 6 == 5:  # Star
        bags = [rng.sample(range(Y), rng.randint(1, Y)) for x in range(X - 1)] + [
            list(range(Y))
        ]
    else:
        bags = [[] for _ in range(X)]
        for j in range(Y):
            bags[rng.randrange(X)].append(j)
        for j in range(1, X):
            par = rng.randrange(j) if i % 6 else j - 1
            bags[j].extend(y for y in bags[par] if rng.random() < 0.76)
    rng.shuffle(bags)
    for b in bags:
        rng.shuffle(b)
    # Mostly planted but allow subtrees with locally impossible options.
    planted = rng.sample(C, 2)
    assignment = rng.choices(planted, k=Y)
    right = []
    for j in range(Y):
        row = [c for c in C if rng.random() < 0.45 or c == assignment[j]]
        rng.shuffle(row)
        if i % 113 == 0:
            row += row[:1]
        right.append(row)
    options = []
    for b in bags:
        opts = []
        for _ in range(rng.randint(1, 5)):
            size = rng.choices([0, 1, 2], weights=[1, 3, 10])[0]
            opt = tuple(rng.sample(C, size))
            if len(opt) == 1 and rng.randrange(2):
                opt = opt * 2
            opts.append(opt)
        if i % 3:
            p = {assignment[j] for j in b}
            if len(p) == 1 and rng.randint(0, 1):
                p.add(rng.choice(C))
            opts.append(tuple(p))
        if rng.randrange(4) == 0:
            opts.append(opts[0][::-1])
        rng.shuffle(opts)
        options.append(opts)
    return bags, options, right


def run(bags, options, right):
    X, Y = len(bags), len(right)
    # Every Y assignment's feasible choices at each x are independent.
    assignments = list(itertools.product(*(sorted(set(row)) for row in right)))
    counts["full_Y_assignments"] += len(assignments)
    all_assignments = (1 << len(assignments)) - 1
    has = []
    for y in range(Y):
        d = Counter()
        for i, a in enumerate(assignments):
            d[a[y]] |= 1 << i
        has.append(d)
    compatible = []
    bag_masks = []
    overall = all_assignments
    for bag, row in zip(bags, options):
        choices = []
        union = 0
        for option in row:
            m = all_assignments
            for y in bag:
                u = 0
                for c in option:
                    u |= has[y][c]
                m &= u
            choices.append(m)
            union |= m
        compatible.append(choices)
        bag_masks.append(union)
        overall &= union
    # Capture only the solver's return frame and ticks of rejected propagations.
    # A tick can contain several options, so a matching tick is a possible cause.
    state = {}
    failed_ticks = set()

    def trace(f, event, result):
        if event == "return":
            if f.f_code is solve_pairs.__code__:
                state.update(f.f_locals)
            elif f.f_code.co_name == "propagate" and result is False:
                failed_ticks.add(f.f_locals["tick"])

    previous = sys.getprofile()
    sys.setprofile(trace)
    try:
        ans = solve_pairs(bags, options, right)
    finally:
        sys.setprofile(previous)
    assert bool(overall) == (ans is not None)
    if ans is not None:
        choices, labels = ans
        assert all(labels[y] in right[y] for y in range(Y))
        for x, j in enumerate(choices):
            assert 0 <= j < len(options[x])
            assert all(labels[y] in options[x][j] for y in bags[x])
        counts["valid_recovery"] += 1
    else:
        counts["infeasible"] += 1
    # Early rejection can occur before any state is constructed.
    if "done" not in state:
        return
    done, children, sep, states, palette, pin, when, order = (
        state[k]
        for k in (
            "done",
            "children",
            "sep",
            "states",
            "palette",
            "pin",
            "when",
            "order",
        )
    )
    subtree_masks = [0] * X

    # Compare every processed bag's feasible pairs and both uniform projections to oracle.
    def colors_of(s):
        return tuple(palette.names[e] for e in s.pair)

    def key(opt):
        return frozenset(v for v in opt if v is not None)

    for x in reversed(order):
        if not done[x]:
            continue
        valid = all_assignments
        for z in children[x]:
            assert done[z] < done[x] and done[z] > 0
            valid &= subtree_masks[z]
        subtree_masks[x] = valid & bag_masks[x]
        possible = {
            key(a) for j, a in enumerate(options[x]) if valid & compatible[x][j]
        }
        stored = {key(colors_of(s)) for s in states[x]}
        assert len(stored) == len(states[x]) and possible == stored
        counts["checked_bags"] += 1
        for s in states[x]:
            counts["checked_states"] += 1
            for bit, c in enumerate(colors_of(s)):
                m = valid & compatible[x][s.choice]
                for _, j in sep[x]:
                    m &= has[bags[x][j]][c]
                assert bool(m) == bool(s.uniform & (1 << bit))
                counts["constant_tests"] += 1

    # Try both defaults on every state. Take the first or last constant
    # witness, according to the initial default. Either may keep the pair.
    for start in range(X):
        if not done[start]:
            continue
        for initial_state in states[start]:
            for initial_default in (0, 1):
                counts["subtree_recoveries"] += 1
                stack = [(start, initial_state, initial_default, done[start])]
                labels = {}
                while stack:
                    x, node_state, default, cutoff = stack.pop()
                    bit_colors = colors_of(node_state)
                    for y, v in zip(bags[x], node_state.row):
                        bit = pin[v] if 0 < when[v] <= cutoff else default
                        if when[v] > cutoff and pin[v] != default:
                            counts["wrong_if_no_cutoff"] += 1
                            if when[v] in failed_ticks:
                                counts["possibly_failed_tick"] += 1
                            if cutoff > done[x]:
                                counts["stale_after_nonconstant"] += 1
                            if y in labels:
                                counts["stale_interface_conflicts"] += 1
                        color = bit_colors[bit]
                        assert (
                            color in right[y] and color in options[x][node_state.choice]
                        )
                        if y in labels:
                            assert labels[y] == color
                        labels[y] = color
                    for z in children[x]:
                        boundary = {labels[bags[x][i]] for i, j in sep[z]}
                        assert len(boundary) in (1, 2)
                        if len(boundary) == 1:
                            constant = next(iter(boundary))
                            witnesses = [
                                (witness, bit)
                                for witness in states[z]
                                for bit, e in enumerate(colors_of(witness))
                                if e == constant and witness.uniform & (1 << bit)
                            ]
                            assert witnesses
                            witness, bit = witnesses[-1 if initial_default else 0]
                            stack.append((z, witness, bit, done[z]))
                            counts["resets"] += 1
                            if witness.pid == node_state.pid:
                                counts["reset_same_pair"] += 1
                            if len(witnesses) > 1:
                                counts["multi_witness"] += 1
                        else:
                            (witness,) = [
                                witness
                                for witness in states[z]
                                if witness.pid == node_state.pid
                            ]
                            stack.append((z, witness, default, cutoff))
                            counts["carry"] += 1


if __name__ == "__main__":
    print("seed", SEED, flush=True)
    for i in range(40000):
        data = generate(i)
        try:
            run(*data)
        except Exception:
            print("mismatch", i, data, flush=True)
            raise
        if i + 1 in (2000, 10000, 40000):
            print(
                "inputs",
                i + 1,
                "mismatches=0",
                dict(sorted(counts.items())),
                flush=True,
            )
