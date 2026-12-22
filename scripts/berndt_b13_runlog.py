#!/usr/bin/env python3
"""berndt_b13_runlog.py — сохраняет полный вывод сборки berndt_pilot13.lean
в ath/research/berndt_b13_run.txt (журнал кирпича №13)."""
import os
import subprocess
import sys

ROOT = '/home/cc/src/wmw'
LEAN_DIR = os.path.join(ROOT, 'ath/lean')
OUT = os.path.join(ROOT, 'ath/research/berndt_b13_run.txt')

r = subprocess.run([sys.executable, os.path.join(LEAN_DIR, 'eb8_run.py'), 'berndt_pilot13.lean'],
                   capture_output=True, text=True, cwd=LEAN_DIR)
out = (r.stdout or '') + (r.stderr or '')
with open(OUT, 'w') as fh:
    fh.write(out)
print('saved %d bytes to %s; rc(eb8_run)=%d; errors=%d'
      % (len(out), OUT, r.returncode, out.count(': error:')))
