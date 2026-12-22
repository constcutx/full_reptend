#!/usr/bin/env python3
"""audit_wave9_compile.py — AUDIT-9 certifiable batch: compile the current revisions of
b24_final, berndt_pilot10, zsigmondy_bang7, cyclo_bridge2, lps2, realq_l4,
k2p_th3_close2, delta_adv3 (--olean), recording sha16+mtime at run time.
Usage: python3 ath/research/audit_wave9_compile.py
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
OUT = os.path.join(HERE, 'audit_wave9_compile.json')
STEMS = ['b24_final', 'berndt_pilot10', 'zsigmondy_bang7', 'cyclo_bridge2',
         'lps2', 'realq_l4', 'k2p_th3_close2', 'delta_adv3']


def main():
    res = {'runs': {}}
    bad = 0
    for stem in STEMS:
        sp = os.path.join(ATH, stem + '.lean')
        if not os.path.exists(sp):
            res['runs'][stem] = {'missing': True}
            print('%-20s MISSING' % stem, flush=True)
            continue
        h = hashlib.sha256(open(sp, 'rb').read()).hexdigest()[:16]
        mt = time.strftime('%H:%M:%S', time.localtime(os.path.getmtime(sp)))
        t0 = time.time()
        r = subprocess.run([sys.executable, MC, stem + '.lean', '--olean', '--timeout', '900'],
                           capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        olean = os.path.join(ATH, stem + '.olean')
        res['runs'][stem] = {'rc': r.returncode, 'sec': dt, 'sha16': h, 'mtime': mt,
                             'olean_size': os.path.getsize(olean) if os.path.exists(olean) else None,
                             'tail': key[-10:]}
        if r.returncode != 0:
            bad += 1
        print('%-20s rc=%s wall=%6.1fs sha16=%s mtime=%s | %s' % (
            stem, r.returncode, dt, h, mt, ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: ok=%d bad=%d ; json: %s' % (len(res['runs']) - bad, bad, OUT), flush=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
