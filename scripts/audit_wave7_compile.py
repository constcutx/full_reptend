#!/usr/bin/env python3
"""audit_wave7_compile.py — check-only rebuild (+olean) of wave-7 Lean files (AUDIT-7).

Runs ath/lean/m2_compile.py (lake env lean, check-only) sequentially:
  fresh wave-7 / fresh-cleanup files (--olean refresh, so the kernel probe attests
  exactly the audited sources):
      k3p_identity, berndt_pilot8, zsigmondy_bang5, b24_bridges,
      kaprekar_wieferich_bridge, dedekind_start, kaprekar_lean
  + 1 regression (check-only): wieferich_kaprekar (Wieferich-Kaprekar line, unchanged).

NOTE: berndt_pilot9 / zsigmondy_bang6 do not exist yet at audit start (in-flight);
if they appear, they are compiled by audit_wave7_compile_extra.py.

Usage:  python3 ath/research/audit_wave7_compile.py
Exit:   0 if all rc==0 (lean ok), 1 otherwise.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))          # ath/research
ROOT = os.path.dirname(os.path.dirname(HERE))              # repo root
ATH = os.path.join(ROOT, 'ath', 'lean')
MC = os.path.join(ATH, 'm2_compile.py')
OUT = os.path.join(HERE, 'audit_wave7_compile.json')

FRESH_CANDIDATES = ['k3p_identity', 'berndt_pilot8', 'zsigmondy_bang5', 'b24_bridges',
                    'kaprekar_wieferich_bridge', 'dedekind_start', 'kaprekar_lean']
REGRESSION_POOL = ['wieferich_kaprekar']
TARGET = 8


def main():
    fresh = [s for s in FRESH_CANDIDATES if os.path.exists(os.path.join(ATH, s + '.lean'))]
    missing = [s for s in FRESH_CANDIDATES if s not in fresh]
    regression = REGRESSION_POOL[:max(0, TARGET - len(fresh))]
    files = fresh + regression
    res = {'fresh': fresh, 'missing_fresh': missing, 'regression': regression, 'runs': {}}
    bad = 0
    for stem in files:
        fresh_file = stem in fresh
        t0 = time.time()
        args = [sys.executable, MC, stem + '.lean', '--timeout', '900']
        if fresh_file:
            args = [sys.executable, MC, stem + '.lean', '--olean', '--timeout', '900']
        r = subprocess.run(args, capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        olean = os.path.join(ATH, stem + '.olean')
        res['runs'][stem] = {'fresh': fresh_file, 'rc': r.returncode, 'sec': dt,
                             'olean_size': os.path.getsize(olean) if os.path.exists(olean) else None,
                             'tail': key[-4:]}
        if r.returncode != 0:
            bad += 1
        print('%-24s %-6s rc=%s wall=%6.1fs | %s' % (
            stem, 'FRESH' if fresh_file else 'REG', r.returncode, dt,
            ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: files=%d fresh=%d regression=%d missing_fresh=%s ok=%d bad=%d' % (
        len(files), len(fresh), len(regression), missing, len(files) - bad, bad), flush=True)
    print('json: %s' % OUT, flush=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
