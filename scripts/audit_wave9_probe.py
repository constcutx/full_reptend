#!/usr/bin/env python3
"""audit_wave9_probe.py — run kernel-certificate probe for AUDIT-9.

Usage:  python3 ath/research/audit_wave9_probe.py [probe.lean] [output.txt]
Defaults: probe_ax_audit9.lean -> audit_wave9_probe_output.txt.

Compiles the probe (check-only) with the ath/lean toolchain environment, saves
the FULL lean output, then parses '#print axioms' results (handling wrapped
dependency lists) and reports every theorem whose dependency set leaves
[propext, Classical.choice, Quot.sound].

Exit: 0 if lean rc==0 and no out-of-set dependencies, else 1.
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))          # ath/research
ROOT = os.path.dirname(os.path.dirname(HERE))
LEAN_DIR = os.path.join(ROOT, 'ath', 'lean')
PROBE = sys.argv[1] if len(sys.argv) > 1 else 'probe_ax_audit9.lean'
OUT = os.path.join(HERE, sys.argv[2] if len(sys.argv) > 2 else 'audit_wave9_probe_output.txt')
ALLOWED = {'propext', 'Classical.choice', 'Quot.sound'}

os.environ['LEAN_TEST'] = LEAN_DIR
sys.path.insert(0, LEAN_DIR)
import m2_compile  # noqa: E402,F401  (sets LEAN_BIN/LAKE_BIN for this box)
import compile_one  # noqa: E402

env = compile_one.get_env()
lean_bin = os.environ['LEAN_BIN']
r = subprocess.run([lean_bin, PROBE], cwd=LEAN_DIR, env=env,
                   capture_output=True, text=True, timeout=1800)
txt = (r.stdout or '') + (r.stderr or '')
with open(OUT, 'w') as fh:
    fh.write(txt)

# join wrapped lines: an entry starts with 'NAME'
entries, cur = [], None
for ln in txt.split('\n'):
    if ln.startswith("'"):
        if cur:
            entries.append(cur)
        cur = ln
    elif cur is not None:
        cur += ' ' + ln.strip()
if cur:
    entries.append(cur)

ent_re = re.compile(
    r"^'(?P<name>[^']+)' (?:depends on axioms: \[(?P<deps>[^\]]*)\]"
    r"|does not depend on any axioms)")
n_dec, n_free, bad, errs = 0, 0, [], []
for ln in txt.split('\n'):
    if re.search(r'\berror\b', ln, re.I):
        errs.append(ln)
for e in entries:
    m = ent_re.match(e)
    if not m:
        errs.append('UNPARSED: ' + e[:200])
        continue
    if 'does not depend' in e:
        n_free += 1
        continue
    n_dec += 1
    deps = [d.strip() for d in (m.group('deps') or '').split(',') if d.strip()]
    extra = [d for d in deps if d not in ALLOWED]
    if extra:
        bad.append((m.group('name'), deps))
print('probe=%s  rc=%s  prints=%d  no_axioms=%d  out_of_set=%d  errors=%d' % (
    PROBE, r.returncode, n_dec, n_free, len(bad), len(errs)))
for name, deps in bad[:80]:
    print('  OUT-OF-SET: %s' % name)
    for d in deps:
        mark = '' if d in ALLOWED else '   <-- EXTRA'
        print('        %s%s' % (d, mark))
for e in errs[:20]:
    print('  ERR|', e[:250])
print('full output: %s' % OUT)
ok = (r.returncode == 0 and not bad and not errs)
print('VERDICT:', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
