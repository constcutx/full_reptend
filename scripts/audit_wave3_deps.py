#!/usr/bin/env python3
"""audit_wave3_deps.py — freshness audit of local import closure for AUDIT-3 probe.

For roots (wave-3 probe imports) walks `import` graph inside ath/lean
(Mathlib.* ignored), then for every reachable local module compares
   mtime(.lean)  vs  mtime(.olean)
Flags NO_OLEAN / STALE (olean older than source) / OK.  A stale transitive
dependency means a kernel probe would attest an outdated .olean.

Usage: python3 ath/research/audit_wave3_deps.py [root ...]
"""
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ATH = os.path.join(os.path.dirname(HERE), 'lean')
ROOTS = sys.argv[1:] or ['zsigmondy_ab_pilot', 'berndt_pilot2', 'freq_pilot',
                         'lps_pilot', 'k6p_final', 'realq_l', 'k3p_ground',
                         'berndt_pilot3', 'zsigmondy_bang_pilot']
IMP = re.compile(r'^import\s+(\S+)')


def local_imports(stem):
    p = os.path.join(ATH, stem + '.lean')
    if not os.path.exists(p):
        return []
    out = []
    for ln in open(p, encoding='utf-8'):
        m = IMP.match(ln)
        if m:
            mod = m.group(1)
            if not mod.startswith('Mathlib') and os.path.exists(os.path.join(ATH, mod + '.lean')):
                out.append(mod)
    return out


def status(stem):
    lp = os.path.join(ATH, stem + '.lean')
    op = os.path.join(ATH, stem + '.olean')
    if not os.path.exists(op):
        return 'NO_OLEAN', os.path.getmtime(lp), None
    ml, mo = os.path.getmtime(lp), os.path.getmtime(op)
    return ('OK' if mo >= ml else 'STALE'), ml, mo


def main():
    seen = set()
    stack = list(ROOTS)
    bad = []
    while stack:
        stem = stack.pop()
        if stem in seen:
            continue
        seen.add(stem)
        st, ml, mo = status(stem)
        if st != 'OK':
            bad.append((stem, st))
            print('%-12s %s' % (st, stem), flush=True)
        stack.extend(local_imports(stem))
    print('closure: %d local modules; not fresh: %d' % (len(seen), len(bad)))
    for stem, st in bad:
        stt, ml, mo = status(stem)
        print('  %-10s %s  lean=%s olean=%s' % (
            stem, st,
            time.strftime('%m-%d %H:%M:%S', time.localtime(ml)),
            'missing' if mo is None else time.strftime('%m-%d %H:%M:%S', time.localtime(mo))))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
