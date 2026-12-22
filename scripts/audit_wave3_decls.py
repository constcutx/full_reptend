#!/usr/bin/env python3
"""audit_wave3_decls.py — list declarations (namespace/theorem/lemma/def) of wave-3 files.

Usage: python3 ath/research/audit_wave3_decls.py [file.lean ...]
Defaults to the wave-3 candidate set in ath/lean.
"""
import os
import re
import sys

ATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'lean')
DEFAULT = ['zsigmondy_ab_pilot', 'berndt_pilot2', 'freq_pilot', 'lps_pilot',
           'k6p_final', 'realq_l', 'k3p_ground', 'berndt_pilot3',
           'zsigmondy_bang_pilot', 'k2p_th3', 'realq_l']
DECL = re.compile(r'^\s*(namespace\s+\S+|end\s+\S*|theorem\s+\S+|lemma\s+\S+|def\s+\S+|abbrev\s+\S+|structure\s+\S+)')


def decls(path):
    names = []
    ns = []
    for ln in open(path, encoding='utf-8', errors='replace'):
        m = DECL.match(ln)
        if not m:
            continue
        s = m.group(1).strip()
        if s.startswith('namespace'):
            ns.append(s.split()[1])
        elif s.startswith('end'):
            if ns:
                ns.pop()
        elif s.startswith(('theorem', 'lemma')):
            names.append('.'.join(ns + [s.split()[1]]) if ns else s.split()[1])
    return names


def main():
    files = sys.argv[1:] or [f for f in DEFAULT]
    for f in files:
        name = f if f.endswith('.lean') else f + '.lean'
        p = name if os.path.isabs(name) else os.path.join(ATH, name)
        if not os.path.exists(p):
            print('== %s : MISSING' % f)
            continue
        ds = decls(p)
        print('== %s (%d theorems/lemmas)' % (os.path.basename(f), len(ds)))
        for d in ds:
            print('   %s' % d)


if __name__ == '__main__':
    main()
