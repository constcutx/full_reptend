#!/usr/bin/env python3.10
"""consol9_compile_night.py — контрольные компиляции ночной партии (LEANSTATUS-9).

6 файлов, не покрытых AUDIT-11 core: eb8_attack, eb10_attack, berndt_pilot11,
lps3, zsigmondy_bang9, eb8_crt. check-only (m2_compile.py). Результат — consol9_night.json.
"""
import json
import os
import subprocess
import sys
import time

ROOT = '/home/cc/src/wmw'
FILES = ['eb8_attack.lean', 'eb10_attack.lean', 'berndt_pilot11.lean',
         'lps3.lean', 'zsigmondy_bang9.lean', 'eb8_crt.lean']

res = []
for f in FILES:
    t0 = time.time()
    try:
        p = subprocess.run([sys.executable, os.path.join(ROOT, 'ath/lean/m2_compile.py'), f],
                           capture_output=True, text=True, timeout=1800, cwd=ROOT)
        rc = p.returncode
        tail = ((p.stdout or '') + (p.stderr or ''))[-800:]
    except subprocess.TimeoutExpired:
        rc = 2
        tail = 'TIMEOUT 1800 c'
    dt = round(time.time() - t0, 1)
    res.append({'file': f, 'rc': rc, 'sec': dt})
    print('%-24s rc=%d  %.1f c' % (f, rc, dt), flush=True)
    if rc != 0:
        print(tail, flush=True)

with open(os.path.join(ROOT, 'ath/research/consol9_night.json'), 'w') as fh:
    json.dump(res, fh, indent=1, ensure_ascii=False)
print('DONE rc_total=%d/%d' % (sum(1 for r in res if r['rc'] == 0), len(res)))
