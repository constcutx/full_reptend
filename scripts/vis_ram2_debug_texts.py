#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""debug: лимиты/тики осей листа vis_ram_graphs + поиск текста '6.0'."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vis_ram_graphs as m

R = m.run_checks()
fig = m.build_figure(R)
fig.canvas.draw()
rend = fig.canvas.get_renderer()

all_ax = list(fig.axes)
for a in list(fig.axes):
    for ch in a.get_children():
        if isinstance(ch, matplotlib.axes.Axes):
            all_ax.append(ch)
for i, a in enumerate(all_ax):
    print(f"A{i}: xlim={a.get_xlim()} ylim={a.get_ylim()}")

for t in fig.findobj(matplotlib.text.Text):
    s = t.get_text().strip()
    if s in ("6.0", "6.5", "5.0", "3.8"):
        b = t.get_window_extent(rend)
        ax = getattr(t, "axes", None)
        idx = "?"
        if ax is not None:
            for j, a in enumerate(all_ax):
                if a is ax:
                    idx = f"A{j}"
        print(f"text {s!r}: bbox=({b.x0:.0f},{b.y0:.0f},{b.x1:.0f},{b.y1:.0f}) ax={idx}")
