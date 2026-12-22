#!/usr/bin/env python3
"""audit_wave4_compile.py — check-only rebuild (+olean) of wave-4 Lean files (AUDIT-4).

Runs ath/lean/m2_compile.py (lake env lean, check-only) sequentially for the
AUDIT-4 sample: 5 fresh wave-4 files (+olean refresh, so the kernel probe
attests exactly the audited sources) and 3 direct-import regression files
(k6p_qr / variance_th2 / k5p_final, check-only).

Fresh:      k3p_qr, berndt_pilot4, zsigmondy_bang2, k2p_th3, sumpsi_x
Regression: k6p_qr (import of k3p_qr), variance_th2 + k5p_final (imports of
            berndt_pilot4).

Usage:  python3 ath/research/audit_wave4_compile.py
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
OUT = os.path.join(HERE, 'audit_wave4_compile.json')

FRESH = ['k3p_qr', 'berndt_pilot4', 'zsigmondy_bang2', 'k2p_th3', 'sumpsi_x']
REGRESSION = ['k6p_qr', 'variance_th2', 'k5p_final']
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
