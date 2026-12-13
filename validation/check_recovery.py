"""A failed root choice writes a bit of the last leaf visited in recovery.

Both orderings describe the same C3 instance.  The leaf x1 permits only
color 2, and its separator contains a fixed 0 and a free {0,1} entry.
Trying root color 2 forces the free entry to 1 via x0 before conflicting
with the private singleton {2}.  Root color 1 needs the all-zero separator.
"""
import sys
from itertools import product
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from sparse_cycle import solve, solve_pairs


def check(bags, left, right, expected_default):
    # Independent enumeration: C3 adjacency is just disequality.
    candidates = list(product(*left, *right))
    solutions = [a for a in candidates if all(
        a[x] != a[len(left) + y] for x, row in enumerate(bags) for y in row)]
    assert len(candidates) == 16 and len(solutions) == 1

    failures, visits, stale = [], [], []
    before = None

    def observe(frame, event, result):
        # Read the live implementation, without editing its code or locals.
        nonlocal before
        if frame.f_code.co_name == 'propagate' and frame.f_back.f_code is solve_pairs.__code__:
            if event == 'call':
                before = tuple(frame.f_locals['pin'])
            elif event == 'return' and result is False:
                parent = frame.f_back.f_locals
                x = parent['x']
                failures.append((x, left[x][parent['s'].choice], parent['tick'],
                                 before, tuple(parent['pin'])))
            return observe
        if frame.f_code is not solve_pairs.__code__:
            return None
        if event == 'line' and 'cutoff' in frame.f_locals:
            data = frame.f_locals
            x = data['x']
            if not visits or visits[-1] != x:
                visits.append(x)
                s, cutoff, default = data['s'], data['cutoff'], data['default']
                for y, v in zip(bags[x], s.row):
                    tick = data['when'][v]
                    if tick > cutoff:
                        pin = data['pin'][v]
                        # Undo the cycle adapter's +1 renaming.
                        colors = tuple((data['palette'].names[e] - 1) % 3 for e in s.pair)
                        assert cutoff == data['done'][x]
                        stale.append((x, y, v, tick, pin, cutoff, default, colors))
        return observe

    previous = sys.gettrace()
    try:
        sys.settrace(observe)
        xs, ys = solve(3, bags, left, right)
    finally:
        sys.settrace(previous)
    assert tuple(xs + ys) == solutions[0]
    (root, choice, failed_tick, before, after), = failures
    (leaf, y, v, tick, pin, cutoff, default, colors), = stale
    assert (root, choice, leaf) == (2, 2, 1) and xs[root] == 1
    assert visits == [root, 0, leaf] and y in bags[root]
    assert before[v] == -1 and after[v] == pin and tick == failed_tick > cutoff
    assert default == expected_default and ys[y] == colors[default] == 0

    # Only this bit differs if all final pins are read. It is written by
    # the last leaf, so no later witness choice or overwrite can mask it.
    wrong = ys.copy()
    wrong[y] = colors[pin]
    assert wrong[y] == xs[root] == 1 and tuple(xs + wrong) not in solutions
    print(f'default={default} candidates={len(candidates)} solutions={len(solutions)} '
          f'failed_root_tick={tick} x{leaf}/y{y}_pin=unset->{pin} cutoff={cutoff} '
          f'recovered={xs + ys} final_pins_conflict=x{root}=y{y}={wrong[y]}')


if __name__ == '__main__':
    check([[2, 3], [0, 3], [0, 1, 2, 3]], [[0, 1], [2], [1, 2]],
          [[0], [2], [1, 2], [0, 1]], 0)
    check([[0, 3], [0, 1], [0, 3, 1, 2]], [[0, 1], [2], [2, 1]],
          [[1, 0], [0], [2], [1, 2]], 1)
