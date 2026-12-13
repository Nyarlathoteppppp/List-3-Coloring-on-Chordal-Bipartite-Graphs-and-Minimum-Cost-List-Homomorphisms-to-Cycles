# Reproducing the checks

[Paper](../preprint.pdf) · [Section 10](../preprint.tex#L361-L387) · [Appendix E](../preprint.tex#L631) · [Solver](../sparse_cycle.py)

Run all commands from the repository root with assertions enabled. The reference environment is CPython 3.12.13. The two runners execute each check in a fresh interpreter and compare its output with the saved results in [expected](expected/) and [adversarial/expected](adversarial/expected/). They normalize line endings and leave the saved results untouched.

## Standard library

```sh
python3 -B validation/run.py
```

Each row below names a separate comparison. Some inputs occur in several checks.

| Check | Input and independent comparison |
| --- | --- |
| [Choosing the host side](check_shores.py) | 1,761 calls, including every labeled $3+3$ graph, disconnected inputs and isolated vertices. Check feasible maps against the input and decisions against enumeration. |
| [Recognition and coloring](check_four.py) | All 65,536 labeled $4+4$ edge sets. Enumerate host trees on each side and sample one nonempty three-color list per vertex with seed 914213. Among the 59,752 members, a bitset over all $3^8$ assignments gives 30,906 feasible and 28,846 infeasible cases. The other 5,784 graphs lie outside the class. |
| [Choosing pairs](check_pairs.py) | Enumerate assignments on the opposite side for 14 special cases, 27,783 two-bag cases and 12,000 random cases. |
| [Backtracking self-test](check_sparse.py) | Run with `--self-test` to compare the independent search with Cartesian-product enumeration on 70,656 cases. |
| [Cycle lists](check_sparse.py) | Compare with backtracking on 13,341 inputs for $k=3,\ldots,10$ and $2^{127}-1$, $2^{256}$, $2^{1024}+1$. Use `--case 103` to replay a single input. |
| [Triples](check_hardness.py) | Check the clause construction in Proposition 8 on all eight truth assignments and all 1,023 nonempty sets of positive three-variable clauses on five variables. |
| [Recovery](check_recovery.py) | Two orderings of a seven-vertex graph have a unique solution among 16 assignments. Reading the final bits after a failed parent choice gives a conflict. Using the child's timestamp recovers the solution. |
| [Height arcs](check_arcs.py) | Compare 168 local arcs with their reflected forms. The unreflected comparison serves as a negative control. |
| [Operation counts](check_work.py) | Measure 38 instances with high fan-out, short and dense lists, and modular wraparound. [The CSV](expected/work.csv) records counts of bits, arcs and probes. |

The pair and cycle comparisons reproduce the last two rows of Table 3. The $4+4$ check uses its own list sample. The preprint gives the protocols for the earlier solver comparisons.

## Six additional checks

For the full suite, install the pinned OR-Tools dependency in an isolated environment. The first four checks listed below can also run individually with the standard library.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r validation/adversarial/requirements.txt
.venv/bin/python -B validation/adversarial/run.py
```

| Check | Input and comparison |
| --- | --- |
| [Recognition](adversarial/recognition.py) | For each side of every labeled $5\times4$ graph, compare the constructed forest with the maximum spanning tree criterion. There are 2,097,152 graph and side combinations. |
| [Subtree recovery](adversarial/challenge.py) | For 40,000 instances with seed 75128011, enumerate 3,026,994 assignments and reconstruct each of 480,061 feasible states with both defaults. |
| [Branching](adversarial/fanout.py) | Count option probes on stars with up to 32,768 root options and 32,767 children. |
| [Input lower bound](adversarial/lower.py) | For $1\leq a,b\leq9$, check all 2,835 single-record changes to 81 feasible inputs from Proposition 9. |
| [Periods and costs](adversarial/falsify.py) | Enumerate 157,112 listed maps on 5,288 small instances. Compare 6,606 fixed parity and period models with OR-Tools minimum-cost flow. |
| [Large coordinates](adversarial/large.py) | Reconstruct 15 solutions after integer changes of basis and reject 165 single-coordinate perturbations. |

These tests exercise the fixed-period flow reduction and recovery. The running times of the general parameterized algorithm and the fast transshipment algorithm follow from [Theorem 13 and Corollary 15](../preprint.tex#L316-L347).

## Solver interfaces

Import the functions from [`sparse_cycle.py`](../sparse_cycle.py). The [four-cycle example](../README.md#try-a-four-cycle) uses `solve_graph(k, adj, lists)`, which selects a host side independently in each connected component. For every cycle call, use $k\geq3$ and list elements in $0,\ldots,k-1$. Images of adjacent vertices must differ by $\pm1$ modulo $k$.

If the host side $X$ is known, `bags[x]` lists the zero-based indices of its neighbors on side $Y$. The specialized calls construct a host forest on the supplied side.

```python
from sparse_cycle import solve, solve_pairs

# Each of the two X vertices is adjacent to both Y vertices.
bags = [[0, 1], [0, 1]]
left = [[0], [1]]
right = [[0, 1, 2], [0, 1, 2]]
assert solve(3, bags, left, right) == ([0, 1], [2, 2])

# Each bag chooses one option. Both bags contain the same Y vertex.
options = [[(1, 2)], [(2, 3)]]
chosen, colors = solve_pairs([[0], [0]], options, [[1, 2, 3]])
assert chosen == [0, 0] and colors == [2]
```

`solve` returns the colors on $X$ and $Y$. `solve_pairs` returns the indices of the chosen options and the colors on $Y$. Options contain at most two nonnegative integer labels. Both calls return `None` on infeasible instances with a supported host side.

For a cycle length supplied in binary, [Corollary 22](../preprint.tex#L603-L631) gives the time and space bound

$$
O\left(n+m+D_{\mathrm{bit}}+\sum_{xy\in E}\min(\ell_x,\ell_y)\right).
$$

Here $\ell_v$ is the length of the list at $v$ and $D_{\mathrm{bit}}$ counts the bits in $k$ and the explicit lists. For fixed $k$, this reduces to $O(n+m)$.
