#!/usr/bin/env python3
"""audit_wave6_compile_extra.py — rebuild (+olean) of in-flight wave-6 files (AUDIT-6).

Same m2_compile.py driver as audit_wave6_compile.py, but for the files that
appeared on disk during the audit (late in-flight): zsigmondy_bang5,
berndt_pilot8, k3p_identity, b24_bridges.

Usage:  python3 ath/research/audit_wave6_compile_extra.py
Exit:   0 if all rc==0, 1 otherwise.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ATH = os.path.join(ROOT, 'ath', 'lean')
MC = os.path.join(ATH, 'm2_compile.py')
OUT = os.path.join(HERE, 'audit_wave6_compile_extra.json')

FILES = ['zsigmondy_bang5', 'berndt_pilot8', 'k3p_identity', 'b24_bridges']


def main():
    res = {'runs': {}}
    bad = 0
    for stem in FILES:
        if not os.path.exists(os.path.join(ATH, stem + '.lean')):
            print('%-20s MISSING' % stem, flush=True)
            continue
        t0 = time.time()
        r = subprocess.run([sys.executable, MC, stem + '.lean', '--olean', '--timeout', '900'],
                           capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        res['runs'][stem] = {'rc': r.returncode, 'sec': dt, 'tail': key[-4:]}
        if r.returncode != 0:
            bad += 1
        print('%-20s rc=%s wall=%6.1fs | %s' % (
            stem, r.returncode, dt, ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: files=%d ok=%d bad=%d' % (
        len(res['runs']), len(res['runs']) - bad, bad), flush=True)
    print('json: %s' % OUT, flush=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
