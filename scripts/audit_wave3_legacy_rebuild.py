#!/usr/bin/env python3
"""audit_wave3_legacy_rebuild.py — refresh 6 drifted legacy oleans (AUDIT-3).

Effective-olean analysis (audit_wave3_deps2.py) found 6 transitive legacy
modules in the wave-3 probe closure whose olean (per LEAN_PATH resolution
ath/lean first, then .lake/build/lib/lean) is older than its source:

    witness_more, midy_general, coeff_identity7, h2e_final,
    analytic_special, analytic_special7

Rebuild them in topological order with ath/lean/m2_compile.py --olean so the
kernel probe attests current sources.  Failures are reported (not fatal for
other files).

Usage: python3 ath/research/audit_wave3_legacy_rebuild.py
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
MC = os.path.join(ROOT, 'ath', 'lean', 'm2_compile.py')
OUT = os.path.join(HERE, 'audit_wave3_legacy_rebuild.json')

ORDER = ['witness_more', 'midy_general', 'coeff_identity7', 'h2e_final',
         'analytic_special', 'analytic_special7']


def main():
    res = {}
    bad = 0
    for stem in ORDER:
        t0 = time.time()
        r = subprocess.run([sys.executable, MC, stem + '.lean', '--olean', '--timeout', '600'],
                           capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        res[stem] = {'rc': r.returncode, 'sec': dt, 'tail': key[-6:]}
        if r.returncode != 0:
            bad += 1
        print('%-20s rc=%s wall=%6.1fs | %s' % (
            stem, r.returncode, dt, ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: files=%d ok=%d bad=%d' % (len(res), len(res) - bad, bad), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
