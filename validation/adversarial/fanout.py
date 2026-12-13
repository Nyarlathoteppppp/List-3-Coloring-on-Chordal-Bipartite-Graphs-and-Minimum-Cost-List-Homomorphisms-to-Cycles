"""Count fan-out work on stars and hexadecimal digits on dense labels."""

import sys
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import sparse_cycle as sc

if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")


def check_stars():
    for h in (16, 128, 1024, 8192, 32768):
        k = 2**32768 + 7
        # Last X bag is root under MCS; every other bag is a child.
        # Shared list length h+1; h parent options and h-1 single-choice children.
        bags = [[0] for _ in range(h)]
        left = [[0] for _ in range(h - 1)] + [list(range(h))]
        right = [list(range(1, h + 1)) + [k - 1]]
        counts = {}
        solution = sc.solve(k, bags, left, right, counts=counts)
        xs, ys = solution
        assert len(xs) == h and len(ys) == 1
        assert ys[0] in (1, k - 1)
        assert all(
            (ys[0] - x) % k in {1, k - 1} and x in row for x, row in zip(xs, left)
        )
        assert counts["probes"] <= 4 * h and counts["arrows"] <= 8 * h
        print(
            "fanout",
            h - 1,
            "root_options",
            h,
            "naive_pairs",
            h * (h - 1),
            "sum_min",
            2 * h - 1,
            counts,
            flush=True,
        )


def check_dense_labels():
    """Count hexadecimal digits without changing how the palette assigns IDs."""
    original = sc._Palette.intern
    digits = 0

    def observe(self, value):
        nonlocal digits
        digits += len(format(value, "x"))
        return original(self, value)

    with patch.object(sc._Palette, "intern", observe):
        for h in (16, 256, 4096, 65536):
            digits = 0
            bags = [[i] for i in range(h)]
            options = [[(i,)] for i in range(h)]
            right = [[i] for i in range(h)]
            assert sc.solve_pairs(bags, options, right) == ([0] * h, list(range(h)))
            print(
                "dense", h, "digits", digits, "digits_per_edge", digits / h, flush=True
            )

    assert sc._Palette.intern is original


if __name__ == "__main__":
    check_stars()
    check_dense_labels()
