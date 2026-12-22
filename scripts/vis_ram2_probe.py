#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS-RAM2: проверка, что классы P mod 40 = {7,19,21} держатся и до 10⁸."""
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = []
with open(HERE / "orbit_pairs_deep_pairs.tsv", encoding="utf-8") as f:
    header = f.readline()
    for line in f:
        if line.strip():
            rows.append(line.rstrip("\n").split("\t"))
print("пар до 10⁸:", len(rows))
c40 = Counter(int(r[0]) % 40 for r in rows)
c810 = Counter((int(r[0]) % 8, int(r[0]) % 10) for r in rows)
print("P mod 40:", dict(sorted(c40.items())))
print("(P%8, P%10):", dict(sorted(c810.items())))
bad = [r[:2] for r in rows if int(r[0]) % 40 not in (7, 19, 21)]
print("нарушителей класса:", len(bad), bad[:5])
