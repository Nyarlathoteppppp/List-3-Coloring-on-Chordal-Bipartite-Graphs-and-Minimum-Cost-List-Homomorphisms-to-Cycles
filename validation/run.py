"""Reproduce the recorded outputs in memory and compare them byte for byte."""
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("use a standard Python interpreter without -O")
root = Path(__file__).resolve().parent
for name, args, output in (
        ('check_shores.py', [], 'check_shores.txt'),
        ('check_four.py', [], 'check_four.txt'),
        ('check_pairs.py', [], 'check_pairs.txt'),
        ('check_sparse.py', ['--self-test'], 'self-test.json'),
        ('check_sparse.py', [], 'differential.json'),
        ('check_hardness.py', [], 'check_hardness.txt'),
        ('check_recovery.py', [], 'check_recovery.txt'),
        ('check_arcs.py', [], 'check_arcs.txt'),
        ('check_work.py', [], 'work.csv')):
    result = subprocess.check_output([sys.executable, '-B', name, *args], cwd=root)
    if result.replace(b'\r\n', b'\n') != (root / 'expected' / output).read_bytes().replace(b'\r\n', b'\n'):
        raise AssertionError(f'{name} differs from {output}')
    print(f'PASS {output}', flush=True)
