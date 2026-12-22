#!/usr/bin/env python3
"""audit_wave3_compile.py — check-only rebuild (+olean) of 12 wave-3 Lean files.

Runs ath/lean/m2_compile.py (lake env lean, check-only) sequentially for the
AUDIT-3 sample: 9 fresh wave-3 files (+olean refresh, so the kernel probe
attests exactly the audited sources) and 3 regression files from the parent's
list (k6p_power / k6p_identity / k6p_basis_close, check-only).

Usage:  python3 ath/research/audit_wave3_compile.py
Exit:   0 if all rc==0 (lean ok), 1 otherwise.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))          # ath/research
ROOT = os.path.dirname(os.path.dirname(HERE))              # repo root
MC = os.path.join(ROOT, 'ath', 'lean', 'm2_compile.py')
OUT = os.path.join(HERE, 'audit_wave3_compile.json')

FRESH = ['zsigmondy_ab_pilot', 'berndt_pilot2', 'freq_pilot', 'lps_pilot',
         'k6p_final', 'realq_l', 'k3p_ground', 'berndt_pilot3',
         'zsigmondy_bang_pilot']
REGRESSION = ['k6p_power', 'k6p_identity', 'k6p_basis_close']
FILES = FRESH + REGRESSION


def main():
    res = {}
    bad = 0
    for stem in FILES:
        t0 = time.time()
        args = [sys.executable, MC, stem + '.lean', '--timeout', '600']
        if stem in FRESH:
            args = [sys.executable, MC, stem + '.lean', '--olean', '--timeout', '600']
        r = subprocess.run(args, capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        res[stem] = {'rc': r.returncode, 'sec': dt, 'tail': key[-4:]}
        if r.returncode != 0:
            bad += 1
        print('%-20s rc=%s wall=%6.1fs | %s' % (
            stem, r.returncode, dt, ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: files=%d ok=%d bad=%d' % (len(res), len(res) - bad, bad), flush=True)
    print('json: %s' % OUT, flush=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
