#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-LPS / аудит вёрстки — программная проверка bbox всех текстов листа:
вырезы за пределы фигуры и попарные наложения (заметные, > 3 px).
Запуск: /usr/local/bin/python3.14 ath/research/vis_lps_audit.py
"""
from __future__ import annotations

import itertools

import matplotlib
matplotlib.use("Agg")

import vis_lps as V

R = V.run_checks()
fig = V.build_figure(R)
fig.canvas.draw()
ren = fig.canvas.get_renderer()
W, H = (fig.get_size_inches() * fig.dpi).tolist()

items = []
for ax in fig.axes:
    cand = [ax.title, ax.xaxis.label, ax.yaxis.label]
    cand += list(ax.texts)
    leg = ax.get_legend()
    if leg is not None:
        cand += list(leg.get_texts())
    cand += [t for t in ax.get_xticklabels() + ax.get_yticklabels() if t.get_text()]
    for t in cand:
        if not t.get_text().strip():
            continue
        bb = t.get_window_extent(renderer=ren)
        items.append((ax, t, bb, t.get_text()))

out = []
for ax, t, bb, s in items:
    if bb.x0 < -2 or bb.y0 < -2 or bb.x1 > W + 2 or bb.y1 > H + 2:
        out.append(("OUT", s[:70].replace("\n", " | "),
                    round(bb.x0, 1), round(bb.y0, 1), round(bb.x1, 1), round(bb.y1, 1)))

ovl = []
for (a1, t1, b1, s1), (a2, t2, b2, s2) in itertools.combinations(items, 2):
    ox = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
    oy = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
    if ox > 3 and oy > 3:
        ovl.append((s1[:45].replace("\n", " | "), s2[:45].replace("\n", " | "),
                    round(ox, 1), round(oy, 1)))

print(f"figure: {W:.0f} x {H:.0f} px; текстовых объектов: {len(items)}")
print(f"\n=== вырезы за фигуру ({len(out)}):")
for o in out:
    print("  ", o)
print(f"\n=== наложения >3px ({len(ovl)}):")
for o in ovl:
    print("  ", o)
