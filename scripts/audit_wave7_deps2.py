#!/usr/bin/env python3
"""audit_wave7_deps2.py — effective-olean freshness over import closure (AUDIT-7).

Resolution order mirrors LEAN_PATH used by m2_compile/compile_one on this box:
   1) ath/lean/<M>.olean           (LEAN_TEST prepended to LEAN_PATH)
   2) ath/lean/.lake/build/lib/lean/<M>.olean
For every local module reachable from roots (Mathlib.* ignored) reports the
effective olean location and whether it is older than the source (STALE) or
missing entirely (NO_OLEAN).

Roots (AUDIT-7): k3p_identity, berndt_pilot8, zsigmondy_bang5, b24_bridges,
kaprekar_wieferich_bridge, dedekind_start, kaprekar_lean, wieferich_kaprekar.

Usage: python3 ath/research/audit_wave7_deps2.py [root ...]
"""
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ATH = os.path.join(os.path.dirname(HERE), 'lean')
LAKE = os.path.join(ATH, '.lake', 'build', 'lib', 'lean')
ROOTS = sys.argv[1:] or ['k3p_identity', 'berndt_pilot8', 'zsigmondy_bang5',
                         'b24_bridges', 'kaprekar_wieferich_bridge',
                         'dedekind_start', 'kaprekar_lean', 'wieferich_kaprekar']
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


def effective(stem):
    """(location, mtime, source_mtime) of the olean Lean would pick."""
    sp = os.path.join(ATH, stem + '.lean')
    sm = os.path.getmtime(sp)
    for loc in (os.path.join(ATH, stem + '.olean'),
                os.path.join(LAKE, stem + '.olean')):
        if os.path.exists(loc):
            return loc, os.path.getmtime(loc), sm
    return None, None, sm


def main():
    seen = set()
    stack = list(ROOTS)
    bad = []
    locs = {}
    while stack:
        stem = stack.pop()
        if stem in seen:
            continue
        seen.add(stem)
        stack.extend(local_imports(stem))
    for stem in sorted(seen):
        loc, om, sm = effective(stem)
        if loc is None:
            bad.append((stem, 'NO_OLEAN'))
        elif om < sm:
            bad.append((stem, 'STALE'))
        else:
            locs[stem] = os.path.relpath(loc, ATH)
    print('roots: %s' % ', '.join(ROOTS))
    print('closure: %d local modules; not fresh: %d' % (len(seen), len(bad)))
    for stem, st in bad:
        loc, om, sm = effective(stem)
        print('  %-10s %-24s lean=%s olean=%s (%s)' % (
            stem, st, time.strftime('%m-%d %H:%M:%S', time.localtime(sm)),
            'missing' if om is None else time.strftime('%m-%d %H:%M:%S', time.localtime(om)),
            'lake' if loc and '.lake' in loc else 'src'))
    from collections import Counter
    c = Counter(v.split(os.sep)[0] for v in locs.values())
    print('fresh oleans by location: %s' % dict(c))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
