#!/usr/bin/env python3
"""audit_wave10_scan_outside.py — scan every *.lean in the project EXCEPT ath/lean
(reuses audit_wave8_scan lexer/scan). Output: audit_wave10_scan_outside.json
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import audit_wave8_scan as S  # noqa: E402

OUT = os.path.join(HERE, 'audit_wave10_scan_outside.json')
EXCL = os.path.join(ROOT, 'ath', 'lean')
SKIP_DIRS = {'.git', '__pycache__', 'node_modules', 'venv', '.venv', 'build',
             '.agent_cache', 'archive'}

files = []
for dirpath, dirnames, filenames in os.walk(ROOT):
    dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
    if dirpath == EXCL or dirpath.startswith(EXCL + os.sep):
        continue
    for f in filenames:
        if f.endswith('.lean'):
            files.append(os.path.join(dirpath, f))

results = []
for p in sorted(files):
    results.append(S.scan(p))
    r = results[-1]
    verdict = 'CLEAN' if r['clean'] else 'HIT!'
    extra = ' code_hits=%s' % r['code_hits'] if r['code_hits'] else ''
    extra += ' string_hits=%s' % r['string_hits'] if r['string_hits'] else ''
    print('%-60s %8s %s%s' % (os.path.relpath(p, ROOT), r['mtime'][5:], verdict, extra))
n_hit = sum(1 for r in results if not r['clean'])
print('-' * 72)
print('files=%d  code_violations=%d' % (len(results), n_hit))
with open(OUT, 'w') as fh:
    json.dump(results, fh, indent=1, ensure_ascii=False)
print('json:', OUT)
sys.exit(1 if n_hit else 0)
