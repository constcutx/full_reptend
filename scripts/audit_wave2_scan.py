#!/usr/bin/env python3
"""audit_wave2_scan.py — token hygiene scanner for AUDIT-2 (wave 2, 13-14.09.2026).

Lexes Lean 4 sources: strips nested block comments /- ... -/, line comments --,
and (mode B) string literals "..." with backslash escapes.  Scans the remaining
CODE for forbidden / trust-relevant tokens:
    sorry | admit | axiom | native_decide | unsafe
plus extended set: trustCompiler | implemented_by | partial | skipKernelTC.
`#print axioms` is NOT a hit (plural, word boundary).

Usage:
    python3 ath/research/audit_wave2_scan.py [--since YYYY-MM-DD_HH:MM] [--all] [files...]
Output: summary table to stdout; JSON evidence to ath/research/audit_wave2_scan.json
"""
import json
import os
import re
import sys
import time

ATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'lean')
OUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'audit_wave2_scan.json')

TOKENS = ('sorry', 'admit', 'axiom', 'native_decide', 'unsafe',
          'trustCompiler', 'implemented_by', 'partial', 'skipKernelTC')
TOKEN_RE = re.compile(
    r"(?<![A-Za-z0-9_'\u00ab])(" + '|'.join(TOKENS) + r")(?![A-Za-z0-9_'\u00bb])")


def strip_lean(text):
    """Return (code_no_comments, code_no_comments_no_strings, comment_text).

    Strings are KEPT in result 1 (a token inside a string would still be visible
    as a potential hazard); result 2 has string bodies blanked, so
    hits1 - hits2 = tokens sitting inside string literals.
    """
    n = len(text)
    out1 = []           # comments removed, strings kept
    out2 = []           # comments and strings removed
    comment = []        # comment bodies (for statistics)
    i = 0

    def blank(s, keep_newlines=True):
        return ''.join('\n' if c == '\n' else ' ' for c in s)

    while i < n:
        c = text[i]
        # line comment
        if c == '-' and i + 1 < n and text[i + 1] == '-':
            j = text.find('\n', i)
            j = n if j < 0 else j
            comment.append(text[i:j])
            out1.append(blank(text[i:j]))
            out2.append(blank(text[i:j]))
            i = j
            continue
        # block comment (nested)
        if c == '/' and i + 1 < n and text[i + 1] == '-':
            depth, j = 1, i + 2
            while j < n and depth > 0:
                if text[j] == '/' and j + 1 < n and text[j + 1] == '-':
                    depth += 1
                    j += 2
                elif text[j] == '-' and j + 1 < n and text[j + 1] == '/':
                    depth -= 1
                    j += 2
                else:
                    j += 1
            comment.append(text[i:j])
            out1.append(blank(text[i:j]))
            out2.append(blank(text[i:j]))
            i = j
            continue
        # string literal
        if c == '"':
            j = i + 1
            while j < n:
                if text[j] == '\\':
                    j += 2
                    continue
                if text[j] == '"':
                    j += 1
                    break
                j += 1
            out1.append(text[i:j])          # keep as-is in mode 1
            out2.append(blank(text[i:j]))
            i = j
            continue
        out1.append(c)
        out2.append(c)
        i += 1
    return ''.join(out1), ''.join(out2), '\n'.join(comment)


def hits(code, t0):
    res = []
    for ln, line in enumerate(code.split('\n'), 1):
        for m in TOKEN_RE.finditer(line):
            res.append((ln, m.group(1)))
    return res


def scan(path):
    text = open(path, encoding='utf-8', errors='replace').read()
    code1, code2, comment = strip_lean(text)
    h1 = hits(code1, 1)
    h2 = hits(code2, 2)
    set2 = set(h2)
    in_string = [h for h in h1 if h not in set2]
    comment_hits = [t for t in TOKENS if re.search(
        r'(?<![A-Za-z0-9_\u00ab])' + t + r'(?![A-Za-z0-9_\u00bb])', comment)]
    return {
        'file': os.path.basename(path),
        'path': os.path.relpath(path),
        'size': os.path.getsize(path),
        'mtime': time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(os.path.getmtime(path))),
        'lines': text.count('\n') + 1,
        'code_hits': h1,
        'string_hits': in_string,
        'comment_token_kinds': comment_hits,
        'n_print_axioms': len(re.findall(r'#print\s+axioms', code2)),
        'clean': len(h1) == 0,
    }


def main():
    argv = sys.argv[1:]
    since = None
    do_all = '--all' in argv
    argv = [a for a in argv if a != '--all']
    if '--since' in argv:
        k = argv.index('--since')
        since = time.mktime(time.strptime(argv[k + 1], '%Y-%m-%d_%H:%M'))
        del argv[k:k + 2]
    if argv:
        files = [p if os.path.isabs(p) else os.path.join(ATH, p) for p in argv]
    else:
        files = sorted(p for p in
                       (os.path.join(ATH, f) for f in os.listdir(ATH) if f.endswith('.lean')))
    if since is not None and not do_all:
        files = [p for p in files if os.path.getmtime(p) >= since]
    results = []
    for p in files:
        r = scan(p)
        results.append(r)
        verdict = 'CLEAN' if r['clean'] else 'HIT!'
        extra = ''
        if r['code_hits']:
            extra = ' code_hits=%s' % r['code_hits']
        if r['string_hits']:
            extra += ' string_hits=%s' % r['string_hits']
        print('%-34s %6d %8s %s%s' % (r['file'], r['lines'], r['mtime'][5:], verdict, extra))
    n = len(results)
    n_hit = sum(1 for r in results if not r['clean'])
    n_km = sum(1 for r in results if r['comment_token_kinds'])
    print('-' * 72)
    print('files=%d  code_violations=%d  files_with_tokens_in_comments=%d' % (n, n_hit, n_km))
    with open(OUT_JSON, 'w') as fh:
        json.dump(results, fh, indent=1, ensure_ascii=False)
    print('json:', OUT_JSON)
    return 1 if n_hit else 0


if __name__ == '__main__':
    sys.exit(main())
