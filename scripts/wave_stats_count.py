#!/usr/bin/env python3.10
"""wave_stats_count.py — WAVE-STATS: актуальный подсчёт дерева ath/lean.

Считает по ВСЕМ top-level ath/lean/*.lean (метод lean_stats.py: комментарии и
строковые литералы вырезаются до подсчёта):
  * файлов, строк, байт;
  * декларации: theorem / lemma / def / abbrev / instance / structure / example;
  * sorry / admit / axiom (в коде после вырезания комментариев);
  * probe_ax_* (файлы) и число #print axioms;
  * отдельно — подмножество файлов, перечисленных в §1 LEAN_STATUS.md (таблица).

Запуск: python3.10 ath/research/wave_stats_count.py
Выход: human-readable stdout + wave_stats.json рядом с LEAN_STATUS.md.
"""
import os
import re
import json
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LEANDIR = os.path.join(ROOT, 'ath', 'lean')
STATUS = os.path.join(LEANDIR, 'LEAN_STATUS.md')
OUT = os.path.join(LEANDIR, 'wave_stats.json')


def strip_comments(src):
    """Вырезает -- и /- -/ комментарии (вложенные /- учитываются)."""
    out = []
    i, n = 0, len(src)
    depth = 0
    while i < n:
        if depth == 0 and src.startswith('--', i):
            j = src.find('\n', i)
            if j < 0:
                break
            i = j
        elif src.startswith('/-', i):
            depth += 1
            i += 2
        elif depth > 0 and src.startswith('-/', i):
            depth -= 1
            i += 2
        else:
            if depth == 0:
                out.append(src[i])
            i += 1
    return ''.join(out)


PREF = r'(?:(?:private|protected|noncomputable|unsafe)\s+)*'
DECL_RE = {
    'theorem': re.compile(r'^\s*' + PREF + r'theorem\s+([A-Za-z0-9_\u00c0-\u02af\']+)', re.M),
    'lemma': re.compile(r'^\s*' + PREF + r'lemma\s+([A-Za-z0-9_\u00c0-\u02af\']+)', re.M),
    'def': re.compile(r'^\s*' + PREF + r'def\s+([A-Za-z0-9_\u00c0-\u02af\']+)', re.M),
    'abbrev': re.compile(r'^\s*' + PREF + r'abbrev\s+([A-Za-z0-9_\u00c0-\u02af\']+)', re.M),
    'instance': re.compile(r'^\s*' + PREF + r'instance\s+([A-Za-z0-9_\u00c0-\u02af\']*)', re.M),
    'structure': re.compile(r'^\s*' + PREF + r'structure\s+([A-Za-z0-9_\u00c0-\u02af\']+)', re.M),
    'example': re.compile(r'^\s*' + PREF + r'example\s*[:({]', re.M),
    'sorry': re.compile(r'\bsorry\b'),
    'admit': re.compile(r'\badmit\b'),
    'axiom': re.compile(r'^\s*axiom\s', re.M),
}


def file_stats(path):
    src = open(path, encoding='utf-8').read()
    clean = strip_comments(src)
    st = {'lines': src.count('\n') + (0 if src.endswith('\n') else 1), 'bytes': len(src.encode('utf-8'))}
    for k, rx in DECL_RE.items():
        st[k] = len(rx.findall(clean))
    st['print_axioms'] = len(re.findall(r'^\s*#print\s+axioms\s', clean, re.M))
    return st


def main():
    files = sorted(f for f in os.listdir(LEANDIR) if f.endswith('.lean'))
    per = {}
    tot = {k: 0 for k in list(DECL_RE) + ['lines', 'bytes', 'print_axioms']}
    for f in files:
        s = file_stats(os.path.join(LEANDIR, f))
        per[f] = s
        for k in tot:
            tot[k] += s[k]

    # --- §1 список файлов из LEAN_STATUS.md (только секция «## 1.») ---
    sec1 = []
    in_sec1 = False
    for line in open(STATUS, encoding='utf-8').read().splitlines():
        if line.startswith('## 1.'):
            in_sec1 = True
            continue
        if line.startswith('## 2.'):
            break
        if not in_sec1:
            continue
        m = re.match(r'^\|\s*([A-Za-z0-9_]+\.lean)\s*\|', line)
        if m:
            sec1.append(m.group(1))
    sec1 = sorted(set(sec1))
    sec1_missing = [f for f in sec1 if f not in per]
    sec1_sub = {k: 0 for k in list(DECL_RE) + ['lines', 'bytes']}
    for f in sec1:
        if f in per:
            for k in sec1_sub:
                sec1_sub[k] += per[f][k]

    probes = [f for f in files if f.startswith('probe_ax_')]
    probes_pa = sum(per[f]['print_axioms'] for f in probes)

    res = {
        'tree': {'files': len(files), 'totals': tot},
        'sec1': {'files': len(sec1), 'missing_on_disk': sec1_missing, 'subtotals': sec1_sub},
        'probe_ax': {'files': probes, 'count': len(probes), 'print_axioms': probes_pa},
        'per_file': per,
    }
    with open(OUT, 'w') as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False)

    print('=== ALL ath/lean/*.lean ===')
    print('files=%d lines=%d bytes=%d' % (len(files), tot['lines'], tot['bytes']))
    print('theorem=%d lemma=%d th+lem=%d' % (tot['theorem'], tot['lemma'], tot['theorem'] + tot['lemma']))
    print('def=%d abbrev=%d instance=%d structure=%d example=%d' % (
        tot['def'], tot['abbrev'], tot['instance'], tot['structure'], tot['example']))
    print('ALL DECLARATIONS (th+lem+def+abbr+inst+struct+example) = %d' % (
        tot['theorem'] + tot['lemma'] + tot['def'] + tot['abbrev'] + tot['instance']
        + tot['structure'] + tot['example']))
    print('sorry=%d admit=%d axiom=%d' % (tot['sorry'], tot['admit'], tot['axiom']))
    print()
    print('=== §1 LEAN_STATUS.md: %d files (missing: %s) ===' % (len(sec1), sec1_missing or 'none'))
    print('lines=%d bytes=%d' % (sec1_sub['lines'], sec1_sub['bytes']))
    print('theorem=%d lemma=%d th+lem=%d' % (
        sec1_sub['theorem'], sec1_sub['lemma'], sec1_sub['theorem'] + sec1_sub['lemma']))
    print('def=%d abbrev=%d instance=%d structure=%d example=%d' % (
        sec1_sub['def'], sec1_sub['abbrev'], sec1_sub['instance'], sec1_sub['structure'], sec1_sub['example']))
    print('§1 DECLARATIONS sum = %d' % (
        sec1_sub['theorem'] + sec1_sub['lemma'] + sec1_sub['def'] + sec1_sub['abbrev']
        + sec1_sub['instance'] + sec1_sub['structure'] + sec1_sub['example']))
    print('sorry=%d admit=%d axiom=%d' % (sec1_sub['sorry'], sec1_sub['admit'], sec1_sub['axiom']))
    print()
    print('=== probe_ax ===')
    print('files=%d print_axioms=%d' % (len(probes), probes_pa))
    print('-> written', OUT)


if __name__ == '__main__':
    sys.exit(main())
