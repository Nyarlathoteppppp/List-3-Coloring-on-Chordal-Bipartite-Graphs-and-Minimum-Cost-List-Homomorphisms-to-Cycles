"""Join-tree algorithm for lists of pairs, including binary target cycles.

solve_graph selects a supporting shore per component. In solve and solve_pairs,
bags are the neighbourhoods of the given host X, using Y indices. All lists and
neighbourhoods are explicit. Only the cycle adapter uses numerical colors.
No external dependencies, recursion or table of length k.
"""


class _Palette:
    """Intern nonnegative binary names by radix trie; ID 0 is an absent dummy."""
    def __init__(self):
        self.links = [[0] * 16]
        self.index = [0]
        self.names = [None]

    def intern(self, name):
        u = 0
        for digit in format(name, 'x'):
            i = int(digit, 16)
            if not self.links[u][i]:
                self.links[u][i] = len(self.links)
                self.links.append([0] * 16)
                self.index.append(0)
            u = self.links[u][i]
        if not self.index[u]:
            self.index[u] = len(self.names)
            self.names.append(name)
        return self.index[u]


def _incidence(bags, size):
    inc = [[] for _ in range(size)]
    for x, bag in enumerate(bags):
        for i, y in enumerate(bag):
            inc[y].append((x, i))
    return inc


def _forest(bags, inc):
    """Maximum cardinality search followed by an explicit running-intersection test."""
    score = [0] * len(bags)
    first = [-1] * len(inc)
    time = [-1] * len(bags)
    buckets = [[] for _ in range(len(inc) + 1)]
    buckets[0].extend(range(len(bags)))
    top = 0
    order, roots = [], []
    children = [[] for _ in bags]
    sep = [[] for _ in bags]
    for _ in bags:
        while True:
            while not buckets[top]:
                top -= 1
            x = buckets[top].pop()
            if score[x] == top:
                break
        score[x] = -1
        time[x] = len(order)
        order.append(x)
        parent = -1
        for y in bags[x]:
            u = first[y]
            if u < 0:
                first[y] = x
                for z, _ in inc[y]:
                    if score[z] >= 0:
                        score[z] += 1
                        top = max(top, score[z])
                        buckets[score[z]].append(z)
            elif parent < 0 or time[u] > time[parent]:
                parent = u
        if parent < 0:
            roots.append(x)
        else:
            children[parent].append(x)
    stamp = [-1] * len(inc)
    pos = [-1] * len(inc)
    for x in order:
        for i, y in enumerate(bags[x]):
            stamp[y], pos[y] = x, i
        for z in children[x]:
            for j, y in enumerate(bags[z]):
                if first[y] != z:
                    if stamp[y] != x:
                        return None
                    sep[z].append((pos[y], j))
            assert sep[z]
    return order, roots, children, sep


class _State:
    __slots__ = ('pid', 'pair', 'choice', 'row', 'seeds', 'uniform')

    def __init__(self, pid, pair, choice):
        self.pid, self.pair, self.choice = pid, pair, choice
        self.seeds = []
        self.uniform = 3  # bits 0 and 1 name the available constant tuples


def solve_pairs(bags, options, right, *, counts=None):
    """Choose an option index per bag and a color per Y, or return None.

    options[x] is a list of empty, singleton or two-element tuples of nonnegative
    integer labels. Duplicates and reversed pairs are fine. right[y] is a
    nonnegative integer list. For every y in bags[x], its chosen color must
    belong both to right[y] and to the chosen option of x.
    """
    assert len(bags) == len(options)
    if not all(options) or not all(right):
        return None
    palette = _Palette()
    lists = [[palette.intern(v) for v in row] for row in right]
    pairs = []
    for x, row in enumerate(options):
        for j, option in enumerate(row):
            if not option:
                if not bags[x]:
                    pairs.append((0, 0, x, j))
                continue
            if len(option) > 2:
                raise ValueError('expected at most two symbols')
            a = palette.intern(option[0])
            b = palette.intern(option[-1])
            pairs.append((min(a, b) if a != b else 0, max(a, b), x, j))

    # Name each unordered pair by grouping on its two endpoints. At most
    # one state per pair per bag can consume a child's live system.
    by_a = [[] for _ in palette.names]
    for a, b, x, j in pairs:
        by_a[a].append((b, x, j))
    group = [-1] * len(by_a)
    pid = [-1] * len(by_a)
    last = []
    states = [[] for _ in bags]
    for a, bucket in enumerate(by_a):
        for b, x, j in bucket:
            if group[b] != a:
                group[b] = a
                pid[b] = len(last)
                last.append(-1)
            t = pid[b]
            if last[t] != x:
                last[t] = x
                states[x].append(_State(t, (a, b), j))

    inc = _incidence(bags, len(right))
    shortest = [[] for _ in right]
    for x, bag in enumerate(bags):
        if bag:
            shortest[min(bag, key=lambda y: len(lists[y]))].append(x)
    forest = _forest(bags, inc)
    if forest is None:
        raise ValueError('the supplied shore has no join tree')
    order, roots, children, sep = forest
    mark = [-1] * len(by_a)
    for y, row in enumerate(lists):
        for e in row:
            mark[e] = y
        for x in shortest[y]:
            states[x] = [s for s in states[x]
                         if mark[s.pair[0]] == y or mark[s.pair[1]] == y]
            if not states[x]:
                return None

    out, back, pin, when = [], [], [], []
    arcs = attempts = successful = probes = 0

    def bit():
        out.append([])
        back.append([])
        pin.append(-1)
        when.append(0)
        return len(pin) - 1

    def imply(u, v):
        nonlocal arcs
        arcs += 1
        out[u].append(v)
        back[v].append(u)

    def equate(u, v):
        imply(u, v)
        imply(v, u)

    def propagate(stack, tick):
        nonlocal attempts
        while stack:
            v, b = stack.pop()
            attempts += 1
            if pin[v] < 0:
                pin[v], when[v] = b, tick
                stack.extend((w, b) for w in (out[v] if b else back[v]))
            elif pin[v] != b:
                return False
        return True

    for x, row in enumerate(states):
        for s in row:
            s.row = [bit() for _ in bags[x]]
    for y, row in enumerate(lists):
        # A distinct range of stamps separates this pass from prefiltering.
        tag = y + len(lists)
        for e in row:
            mark[e] = tag
        for x, i in inc[y]:
            for s in states[x]:
                for b, e in enumerate(s.pair):
                    if mark[e] != tag:
                        s.seeds.append((s.row[i], 1-b))

    same = [None] * len(last)
    witness = [None] * len(by_a)

    def index_child(z):
        # Including the same pair in the constant table is intentional.
        for t in states[z]:
            same[t.pid] = (z, t)
            for b, e in enumerate(t.pair):
                if t.uniform & (1 << b):
                    witness[e] = (z, t, b)

    def gate(s, z):
        nonlocal probes, successful
        probes += 1
        entry = same[s.pid]
        t = entry[1] if entry and entry[0] == z else None
        u, v = (witness[e] for e in s.pair)
        lo = u is not None and u[0] == z
        hi = v is not None and v[0] == z
        if t is None and not (lo or hi):
            return False
        successful += 1
        p = bit()
        q = bit() if t else p
        if not lo:
            s.seeds.append((q, 1))
        if not hi:
            s.seeds.append((p, 0))
        for i, j in sep[z]:
            r = s.row[i]
            if t is None:
                equate(r, p)
            else:
                imply(p, r)
                imply(r, q)
                w = t.row[j]
                equate(r, w if pin[w] < 0 else (p if pin[w] == 0 else q))
        return True

    def finish(value):
        if counts is not None:
            counts.update(bits=len(pin), arrows=arcs, probes=probes,
                          successes=successful, pops=attempts, pairs=len(last))
        return value

    done = [0] * len(bags)
    for tick, x in enumerate(reversed(order), 1):
        done[x] = tick
        live = states[x]
        for z in children[x]:
            index_child(z)
            live = [s for s in live if gate(s, z)]
        states[x] = []
        for s in live:
            if not propagate(s.seeds, tick):
                continue
            for _, j in sep[x]:
                b = pin[s.row[j]]
                if b >= 0:
                    s.uniform &= 1 << b
            states[x].append(s)
        if not states[x]:
            return finish(None)

    chosen, colors = [-1] * len(bags), [row[0] for row in lists]
    pending = [(x, states[x][0], done[x], 0) for x in roots]
    while pending:
        x, s, cutoff, default = pending.pop()
        chosen[x] = s.choice
        for y, v in zip(bags[x], s.row):
            b = pin[v] if 0 < when[v] <= cutoff else default
            colors[y] = s.pair[b]
        for z in children[x]:
            index_child(z)
            e = colors[bags[x][sep[z][0][0]]]
            if all(colors[bags[x][i]] == e for i, _ in sep[z]):
                owner, t, b = witness[e]
                assert owner == z
                pending.append((z, t, done[z], b))
            else:
                owner, t = same[s.pid]
                assert owner == z
                pending.append((z, t, cutoff, default))
    return finish((chosen, [palette.names[e] for e in colors]))


def solve(k, bags, left, right, *, counts=None):
    """List homomorphism to C_k with k >= 3. The given X shore supports a
    join tree. Returns X and Y colors, or None. No allocation proportional
    to the numerical value of k. Lists consist of integers in [0,k)."""
    if k < 3:
        raise ValueError('cycle length must be at least three')
    last = k - 1
    # Rename e to (e+1) mod k. In particular the predecessor of 0
    # now has the short name 0 even for enormous k and many copies of 0.
    def shifted(e):
        return 0 if e == last else e+1
    options = [[(c, shifted(shifted(c))) for c in row] for row in left]
    renamed = [[shifted(e) for e in row] for row in right]
    result = solve_pairs(bags, options, renamed, counts=counts)
    if result is None:
        return None
    chosen, colors = result
    return ([row[j] for row, j in zip(left, chosen)],
            [e-1 if e else last for e in colors])


def solve_graph(k, adj, lists):
    """Solve on a simple undirected graph given by zero-based adjacency lists.

    Return colors in vertex order, or None for an infeasible list instance.
    Raise ValueError if a component is not tree-convex bipartite.
    """
    side = [-1] * len(adj)
    index = [0] * len(adj)
    hosts, elements, bags = [], [], []
    for root, neighbors in enumerate(adj):
        if side[root] >= 0:
            continue
        if not neighbors:
            elements.append(root)
            continue
        side[root] = 0
        queue = [root]
        shores = ([root], [])
        for u in queue:
            for v in adj[u]:
                if side[v] < 0:
                    side[v] = 1 - side[u]
                    shores[side[v]].append(v)
                    queue.append(v)
                elif side[v] == side[u]:
                    raise ValueError('graph is not bipartite')
        for xs, ys in (shores, shores[::-1]):
            for i, y in enumerate(ys):
                index[y] = i
            local = [[index[y] for y in adj[x]] for x in xs]
            if _forest(local, _incidence(local, len(ys))) is not None:
                offset = len(elements)
                bags.extend([[offset + y for y in bag] for bag in local])
                hosts.extend(xs)
                elements.extend(ys)
                break
        else:
            raise ValueError('component has no join tree on either shore')

    # Run the cycle adapter once, so even a long binary k is processed only once.
    result = solve(k, bags, [lists[x] for x in hosts], [lists[y] for y in elements])
    if result is None:
        return None
    answer = [None] * len(adj)
    for vertices, colors in zip((hosts, elements), result):
        for u, color in zip(vertices, colors):
            answer[u] = color
    return answer
