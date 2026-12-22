#!/usr/bin/env python3
"""audit_wave10_compile.py — AUDIT-10 batches (night wave 10, 15.09.2026).

Usage:
    python3 ath/research/audit_wave10_compile.py                       # core batch (--olean)
    python3 ath/research/audit_wave10_compile.py --check extra ...     # check-only, custom stems

Core batch: eb8_attack, eb10_attack, berndt_pilot11, rn_gap_step3, lps3,
zsigmondy_bang9, b24_final.
Env: AUDIT10_OUT — json output path (default audit_wave10_compile[_check].json).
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
CORE = ['eb8_attack', 'eb10_attack', 'berndt_pilot11', 'rn_gap_step3',
        'lps3', 'zsigmondy_bang9', 'b24_final']


def main():
    argv = sys.argv[1:]
    check_only = '--check' in argv
    argv = [a for a in argv if a != '--check']
    stems = argv or CORE
    out = os.environ.get('AUDIT10_OUT') or os.path.join(
        HERE, 'audit_wave10_compile_check.json' if check_only else 'audit_wave10_compile.json')
    res = {'runs': {}}
    bad = 0
    for stem in stems:
        sp = os.path.join(ATH, stem + '.lean')
        if not os.path.exists(sp):
            res['runs'][stem] = {'missing': True}
            print('%-20s MISSING' % stem, flush=True)
            continue
        h = hashlib.sha256(open(sp, 'rb').read()).hexdigest()[:16]
        mt = time.strftime('%m-%d %H:%M:%S', time.localtime(os.path.getmtime(sp)))
        t0 = time.time()
        cmd = [sys.executable, MC, stem + '.lean', '--timeout', '1800']
        if not check_only:
            cmd.insert(-2, '--olean')
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
        dt = round(time.time() - t0, 1)
        txt = (r.stdout or '') + (r.stderr or '')
        key = [ln for ln in txt.split('\n') if 'compile_one:' in ln or 'ERR|' in ln]
        entry = {'rc': r.returncode, 'sec': dt, 'sha16': h, 'mtime': mt, 'tail': key[-12:]}
        if not check_only:
            olean = os.path.join(ATH, stem + '.olean')
            entry['olean_size'] = os.path.getsize(olean) if os.path.exists(olean) else None
            if os.path.exists(olean):
                entry['olean_sha16'] = hashlib.sha256(open(olean, 'rb').read()).hexdigest()[:16]
        res['runs'][stem] = entry
        if r.returncode != 0:
            bad += 1
        print('%-20s rc=%s wall=%7.1fs sha16=%s mtime=%s | %s' % (
            stem, r.returncode, dt, h, mt, ' ; '.join(key[-1:])), flush=True)
    with open(out, 'w') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print('SUMMARY: ok=%d bad=%d ; json: %s' % (len(res['runs']) - bad, bad, out), flush=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
