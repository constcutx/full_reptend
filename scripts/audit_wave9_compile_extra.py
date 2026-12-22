#!/usr/bin/env python3
"""audit_wave9_compile_extra.py — AUDIT-9 in-flight scratch batch (check-only):
lps2_probe, tmp_b10_probe2, probe_ax_cyclo2, tmp_bang7_audit, tmp_b10_probe.
Usage: python3 ath/research/audit_wave9_compile_extra.py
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
OUT = os.environ.get('AUDIT9_EXTRA_OUT') or os.path.join(HERE, 'audit_wave9_compile_extra.json')
STEMS = sys.argv[1:] or ['lps2_probe', 'tmp_b10_probe2', 'probe_ax_cyclo2',
                         'tmp_bang7_audit', 'tmp_b10_probe']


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
        r = subprocess.run([sys.executable, MC, stem + '.lean', '--timeout', '900'],
                           capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        res['runs'][stem] = {'rc': r.returncode, 'sec': dt, 'sha16': h, 'mtime': mt,
                             'tail': key[-10:]}
        if r.returncode != 0:
            bad += 1
        print('%-20s rc=%s wall=%6.1fs sha16=%s mtime=%s | %s' % (
            stem, r.returncode, dt, h, mt, ' ; '.join(key[-2:])), flush=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: ok=%d bad=%d ; json: %s' % (len(res['runs']) - bad, bad, OUT), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
