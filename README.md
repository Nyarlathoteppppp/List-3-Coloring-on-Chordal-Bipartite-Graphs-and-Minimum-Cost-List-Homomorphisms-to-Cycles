# Linear-Time List 3-Coloring of Tree-Convex Bipartite Graphs

**Bowen Xu, Xiaoang Ge, Weiyi Han** · Equal contributions and shared first authorship

[Paper (PDF)](preprint.pdf) · [Full proofs (LaTeX)](preprint.tex) · [Python solver](sparse_cycle.py) · [Reproduce the checks](validation/) · [Zenodo v3](https://doi.org/10.5281/zenodo.25158147)

Huang, Johnson, and Paulusma asked how hard **List 3-Coloring** and **3-Precoloring Extension** are on chordal bipartite graphs. We solve both in deterministic **linear time and space** on the larger class of tree-convex bipartite graphs. The $O(n+m)$ bound includes recognizing the class, constructing a host tree and recovering a coloring.

## Try a four-cycle

Save [`sparse_cycle.py`](sparse_cycle.py) next to your script or run this example from the repository root. The solver uses only the Python standard library.

```python
from sparse_cycle import solve_graph

# Vertices 0 and 1 share both neighbors, 2 and 3.
adj = [[2, 3], [2, 3], [0, 1], [0, 1]]
lists = [[0], [1], [0, 1, 2], [0, 1, 2]]

print(solve_graph(3, adj, lists))  # [0, 1, 2, 2]

lists[2] = [0, 1]                 # Remove the only possible color for vertex 2.
print(solve_graph(3, adj, lists))  # None
```

Use zero-based adjacency lists for a simple undirected graph. For three colors, use a singleton list to fix a vertex and `[0, 1, 2]` to leave it free. The result gives colors in vertex order. `None` means the lists are infeasible. A graph outside the class raises `ValueError`.

## Why the algorithm runs in linear time

Precoloring vertex 0 with color 0 leaves its neighbors the pair `{1, 2}`. Vertex 1 allows `{0, 2}`. Their intersection forces both shared neighbors to use color 2.

In general, each vertex on one side of the graph defines a **bag** containing its neighbors. In a host tree on that side, the bags containing any given neighbor form a connected subtree. Cutting a tree edge therefore leaves just the overlap of its two bags to coordinate.

- **Different pairs** share at most one color. A nonempty overlap must use that color throughout, or the two choices are incompatible.
- **Matching pairs** can support both colors on the overlap. We encode the remaining constraints as Boolean implications. After merging duplicate pairs, each child system passes to at most one parent state without copying.

For three colors there are at most three pairs per bag. The bag sizes sum to $m$, and each overlap counts at most the size of its child bag. The [propagation step](sparse_cycle.py#L186-L197) fixes each bit at most once and scans each implication at most twice. A [downward pass](sparse_cycle.py#L276-L295) uses timestamps to ignore assignments made by a failed parent choice. See [Lemmas 4–7](preprint.tex#L131-L220) and the [seven-vertex recovery example](validation/check_recovery.py).

## Main results and proofs

| Question | Result | Proof |
| --- | --- | --- |
| How far does the algorithm extend? | List homomorphisms to every fixed cycle $C_k$, $k\geq 3$, take $O(n+m)$ time and space. | [Theorems 1–2](preprint.tex#L58-L120) and [host tree recognition](preprint.tex#L398-L404) |
| What if a bag can choose a triple? | Choosing between two triples per bag is NP-complete, even with four colors and a caterpillar host tree. | [Proposition 8](preprint.tex#L222-L227) |
| Can we beat linear time? | Even on chordal bipartite graphs, 3-Precoloring Extension needs $\Omega(n+m)$ probes in the deterministic worst case with an unordered edge array, per-vertex lists and no auxiliary index. | [Proposition 9](preprint.tex#L230-L240) |
| What if colors have costs? | On tree-convex bipartite graphs, the list three-coloring polytope has a linear-size extended formulation. On arbitrary graphs, minimum-cost list homomorphism to a cycle is fixed-parameter tractable in the codimension of the span of short even closed walks. | [Theorems 12–13](preprint.tex#L263-L322) and [Appendix B](preprint.tex#L405-L526) |

The [solver](sparse_cycle.py) constructs feasible maps. The [cost experiments](validation/adversarial/falsify.py) check fixed parity and period choices against enumeration. The complete optimization algorithms are described in the paper.

## Run the checks

```sh
python3 -B validation/run.py
```

The nine checks include all 65,536 labeled $4+4$ edge sets with one sampled list assignment each, 39,797 pair instances and 13,341 cycle instances. See the [validation guide](validation/) for the independent comparisons, six additional checks and the optional OR-Tools dependency.

<details>
<summary>Build the paper and cite v3</summary>

With a full TeX Live installation, run these commands from the repository root. The build goes into a separate directory to preserve the archived PDF.

```sh
mkdir -p build
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build preprint.tex
done
```

```bibtex
@misc{xu2026linear,
  author    = {Xu, Bowen and Ge, Xiaoang and Han, Weiyi},
  title     = {Linear-Time List 3-Coloring of Tree-Convex Bipartite Graphs},
  year      = {2026},
  publisher = {Zenodo},
  version   = {v3},
  doi       = {10.5281/zenodo.25158147}
}
```

</details>
