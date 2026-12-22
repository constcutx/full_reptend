#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-LPS / probe 2 — структура спектра X^{5,13} для дизайна гистограммы:
все кластеры с кратностями, ±6, гистограммы в грубом/тонком масштабе.
"""
from __future__ import annotations

import numpy as np

import vis_lps_probe as P

B513 = P.lps_build(5, 13)
ev = np.linalg.eigvalsh(B513["A"])
assert ev.size == 2184

print("count(+6) =", int(np.sum(np.abs(ev - 6.0) < 1e-9)),
      "count(-6) =", int(np.sum(np.abs(ev + 6.0) < 1e-9)))

vals, cnts = np.unique(np.round(ev, 8), return_counts=True)
order = np.argsort(-np.abs(vals))
print(f"\nвсе {len(vals)} кластеров (|lambda| вниз):")
for i in order:
    print(f"  {vals[i]:+12.6f} x{cnts[i]}")

print("\nгистограмма [-6,6], 48 bins:")
h, edges = np.histogram(ev, bins=48, range=(-6.0, 6.0))
for k in range(48):
    c = int(h[k])
    if c:
        print(f"  [{edges[k]:+.3f},{edges[k+1]:+.3f}) {'#' * int(round(60*c/h.max()))} {c}")

print("\n|lambda| кластеры >= 3.0:")
aa, cc = np.unique(np.round(np.abs(ev), 8), return_counts=True)
for a, c in sorted(zip(aa, cc), reverse=True):
    if a >= 3.0:
        print(f"  {a:10.6f} x{c}")

print("\n|lambda| в [4.18, 4.50], bin 0.002:")
m = np.abs(ev)
h2, e2 = np.histogram(m[(m >= 4.18) & (m <= 4.50)], bins=160, range=(4.18, 4.50))
for k in range(160):
    if h2[k]:
        print(f"  [{e2[k]:.3f},{e2[k+1]:.3f}) x{int(h2[k])}")

print("\nсумма по кластерам:", int(cnts.sum()))
