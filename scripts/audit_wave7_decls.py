#!/usr/bin/env python3
"""audit_wave7_decls.py — list namespaces/theorems/theorem-like decls of wave-7 files."""
import re
import sys

FILES = ['k3p_identity', 'berndt_pilot8', 'zsigmondy_bang5', 'b24_bridges',
         'kaprekar_wieferich_bridge', 'dedekind_start', 'kaprekar_lean',
         'berndt_pilot9', 'zsigmondy_bang6']

for f in FILES:
    p = '../lean/%s.lean' % f
    try:
        t = open(p, encoding='utf-8', errors='replace').read()
    except IOError:
        print('== %s  MISSING' % f)
        continue
    names = re.findall(r"^(?:theorem|lemma|def|abbrev|instance|structure)\s+([A-Za-z0-9_'.\u00ab\u00bb]+)", t, re.M)
    ns = re.findall(r'^namespace\s+([A-Za-z0-9_.]+)', t, re.M)
    prints = re.findall(r'#print\s+axioms\s+(\S+)', t)
    print('== %s | namespaces: %s | decls: %d' % (f, ns, len(names)))
    print('   all:', names)
    if prints:
        print('   #print axioms in file:', prints)
