#!/usr/bin/env python3
"""audit_wave7_k3pfull.py — capture FULL lean output for k3p_final (AUDIT-7 in-flight).

Runs the raw lean binary (via compile_one.get_env) on ath/lean/k3p_final.lean and
saves complete stdout+stderr to ath/research/audit_wave7_k3p_final_raw.txt.
"""
import hashlib
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ATH = os.path.join(ROOT, 'ath', 'lean')

os.environ['LEAN_TEST'] = ATH
sys.path.insert(0, ATH)
import m2_compile  # noqa
import compile_one

env = compile_one.get_env()
lean_bin = os.environ['LEAN_BIN']
t0 = time.time()
r = subprocess.run([lean_bin, '-o', 'k3p_final.olean', 'k3p_final.lean'], cwd=ATH, env=env,
                   capture_output=True, text=True, timeout=1200)
dt = round(time.time() - t0, 1)
txt = (r.stdout or '') + (r.stderr or '')
out = os.path.join(HERE, 'audit_wave7_k3p_final_raw.txt')
open(out, 'w').write(txt)
h = hashlib.sha256(open(os.path.join(ATH, 'k3p_final.lean'), 'rb').read()).hexdigest()[:16]
mt = time.strftime('%H:%M:%S', time.localtime(os.path.getmtime(os.path.join(ATH, 'k3p_final.lean'))))
print('rc=%s sec=%s out_bytes=%d src_sha16=%s src_mtime=%s' % (r.returncode, dt, len(txt), h, mt))
print('saved:', out)
print('--- head of output ---')
print('\n'.join(txt.splitlines()[:15]))
