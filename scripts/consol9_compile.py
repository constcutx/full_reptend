#!/usr/bin/env python3.10
"""consol9_compile.py — контрольные компиляции волны 15.09 (LEANSTATUS-9).

13 файлов: ночная партия AUDIT-10 (6 файлов, не внесённых в §1) + партия ~02:1x–02:3x
(7 файлов). check-only: python3 m2_compile.py <file>; результат — consol9_compile.json.
"""
import json
import os
import subprocess
import sys
import time

ROOT = '/home/cc/src/wmw'
FILES = [
    # ночная партия (AUDIT-10, ещё не в §1)
    'eb8_attack.lean',
    'eb10_attack.lean',
    'berndt_pilot11.lean',
    'lps3.lean',
    'zsigmondy_bang9.lean',
    'eb8_crt.lean',
    # партия 02:1x–02:3x
    'b24_close.lean',
    'lps4.lean',
    'gamma_sets.lean',
    'berndt_pilot12.lean',
    'zsigmondy_bang10.lean',
    'eb10_7m8.lean',
    'rn_gap_step4.lean',
]

res = []
for f in FILES:
    t0 = time.time()
    try:
        p = subprocess.run([sys.executable, os.path.join(ROOT, 'ath/lean/m2_compile.py'), f],
                           capture_output=True, text=True, timeout=1200, cwd=ROOT)
        rc = p.returncode
        tail = ((p.stdout or '') + (p.stderr or ''))[-800:]
    except subprocess.TimeoutExpired:
        rc = 2
        tail = 'TIMEOUT 1200 c'
    dt = round(time.time() - t0, 1)
    res.append({'file': f, 'rc': rc, 'sec': dt})
    print('%-24s rc=%d  %.1f c' % (f, rc, dt), flush=True)
    if rc != 0:
        print(tail, flush=True)

with open(os.path.join(ROOT, 'ath/research/consol9_compile.json'), 'w') as fh:
    json.dump(res, fh, indent=1, ensure_ascii=False)
print('DONE rc_total=%d/%d' % (sum(1 for r in res if r['rc'] == 0), len(res)))
