#!/usr/bin/env python3
"""audit_wave2_compile.py — check-only rebuild of 14 wave-2 Lean files.

Runs ath/lean/m2_compile.py (lake env lean, check-only) sequentially for the
AUDIT-2 sample, prints a progress line per file and saves JSON evidence to
ath/research/audit_wave2_compile.json.

Usage:  python3 ath/research/audit_wave2_compile.py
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
OUT = os.path.join(HERE, 'audit_wave2_compile.json')

FILES = ['nine_sym_class', 'rotate_neg', 'rudnick_fq2', 'r2_eight', 'k6p_power',
         'nest', 'misc_verify', 'gp_dlog', 'padic_recip', 'midy3', 'x_invariants',
         'weiferich_more', 'orbit_sums', 'k6p_kd']


def main():
    res = {}
    bad = 0
    for stem in FILES:
        t0 = time.time()
        r = subprocess.run(
            [sys.executable, MC, stem + '.lean', '--timeout', '600'],
            capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        res[stem] = {'rc': r.returncode, 'sec': dt, 'tail': key[-4:]}
        if r.returncode != 0:
            bad += 1
        print('%-18s rc=%s wall=%6.1fs | %s' % (
            stem, r.returncode, dt, ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: files=%d ok=%d bad=%d' % (len(FILES), len(FILES) - bad, bad), flush=True)
    print('json: %s' % OUT, flush=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
