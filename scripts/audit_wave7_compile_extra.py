#!/usr/bin/env python3
"""audit_wave7_compile_extra.py — AUDIT-7 extra run: in-flight files + fresh legacy-cleanup.

- berndt_pilot9 / zsigmondy_bang6: if present, compiled WITH --olean (kernel probe basis).
- Freshly cleaned legacy files (native_decide -> decide +kernel, edited 18:23):
  maillet_small, rank_complement, variance_final, x_alt_half_full, x_alt_half_n2,
  x_alt_kn_final  -> check-only (do not stomp the cleanup agent's olean artifacts).

Records rc / wall / olean size / source sha16+mtime at run time.
Usage:  python3 ath/research/audit_wave7_compile_extra.py
Exit:   0 if all rc==0, 1 otherwise.
"""
import hashlib
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ATH = os.path.join(ROOT, 'ath', 'lean')
MC = os.path.join(ATH, 'm2_compile.py')
OUT = os.path.join(HERE, 'audit_wave7_compile_extra.json')

INFLIGHT = ['berndt_pilot9', 'zsigmondy_bang6']
LEGACY_CLEAN = ['maillet_small', 'rank_complement', 'variance_final', 'x_alt_half_full',
                'x_alt_half_n2', 'x_alt_kn_final']


def sha16(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]


def main():
    res = {'stems': {}, 'missing': []}
    bad = 0
    for stem in INFLIGHT + LEGACY_CLEAN:
        sp = os.path.join(ATH, stem + '.lean')
        if not os.path.exists(sp):
            res['missing'].append(stem)
            print('%-20s MISSING' % stem, flush=True)
            continue
        olean_flag = stem in INFLIGHT
        t0 = time.time()
        args = [sys.executable, MC, stem + '.lean', '--timeout', '900']
        if olean_flag:
            args = [sys.executable, MC, stem + '.lean', '--olean', '--timeout', '900']
        r = subprocess.run(args, capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        olean = os.path.join(ATH, stem + '.olean')
        res['stems'][stem] = {
            'inflight': olean_flag, 'rc': r.returncode, 'sec': dt,
            'sha16': sha16(sp), 'mtime': time.strftime('%H:%M:%S', time.localtime(os.path.getmtime(sp))),
            'olean_size': os.path.getsize(olean) if os.path.exists(olean) else None,
            'tail': key[-3:]}
        if r.returncode != 0:
            bad += 1
        print('%-20s %-9s rc=%s wall=%6.1fs sha16=%s | %s' % (
            stem, 'INFLIGHT' if olean_flag else 'LEGACY', r.returncode, dt,
            res['stems'][stem]['sha16'], ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: checked=%d missing=%s ok=%d bad=%d' % (
        len(res['stems']), res['missing'], len(res['stems']) - bad, bad), flush=True)
    print('json: %s' % OUT, flush=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
