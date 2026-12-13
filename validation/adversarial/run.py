"""Reproduce six adversarial checks, each in a fresh interpreter.

Use standard CPython with OR-Tools installed. Both the solver probes and the
reference checks rely on assertions, so optimized execution is not supported.
"""

import subprocess
import sys
from difflib import unified_diff
from pathlib import Path


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")
    root = Path(__file__).resolve().parent
    for name in ("challenge", "recognition", "fanout", "falsify", "large", "lower"):
        expected = (root / "expected" / f"{name}.txt").read_bytes().replace(b"\r\n", b"\n")
        actual = subprocess.check_output(
            [sys.executable, "-B", str(root / f"{name}.py")]
        )
        actual = actual.replace(b"\r\n", b"\n")
        if actual != expected:
            difference = unified_diff(
                expected.decode().splitlines(keepends=True),
                actual.decode().splitlines(keepends=True),
                fromfile=f"{name}.txt",
                tofile=f"{name}.py output",
            )
            sys.stderr.writelines(difference)
            raise AssertionError(f"Mismatch in {name}.txt")
        print(f"PASS {name}.txt", flush=True)


if __name__ == "__main__":
    main()
