#!/usr/bin/env python3
"""berndt_b13_checkout.py — сохраняет вывод численной сверки кирпича №13
в ath/research/tables_out/berndt_b13_check.txt."""
import os
import subprocess
import sys

ROOT = '/home/cc/src/wmw'
OUT = os.path.join(ROOT, 'ath/research/tables_out/berndt_b13_check.txt')

r = subprocess.run([sys.executable, os.path.join(ROOT, 'ath/research/berndt_b13_num.py')],
                   capture_output=True, text=True, cwd=ROOT)
out = (r.stdout or '') + (r.stderr or '')
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, 'w') as fh:
    fh.write(out)
print('saved %d bytes to %s; rc=%d' % (len(out), OUT, r.returncode))
