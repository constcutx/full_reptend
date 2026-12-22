#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS2: дамп bbox проблемных подписей (отладка вёрстки)."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.text as mtext
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis2_gen as G  # noqa: E402

FIGS = {}


def cap_save(fig, name):
    FIGS[name] = fig
    G.SAVED.append(G.OUTDIR / name)
    return G.OUTDIR / name


G.save = cap_save
G.fig2_gp_family()
G.fig4_window_vs_random()
G.fig5_flat_hist_N8()
G.fig6_spectra_gallery()

for name, fig in FIGS.items():
    if name not in ("vis2_flat_hist_N8.png", "vis2_spectra_gallery.png",
                    "vis2_window_vs_random.png", "vis2_gp_family.png"):
        continue
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    W, H = fig.canvas.get_width_height()
    print("=" * 70)
    print(name, f"canvas {W}x{H}")
    items = []
    for ax in fig.axes:
        items += list(ax.texts)
        items.append(ax.title); items.append(ax.xaxis.label); items.append(ax.yaxis.label)
    items += list(fig.texts)
    for t in items:
        if not isinstance(t, mtext.Text) or not t.get_text().strip():
            continue
        try:
            bb = t.get_window_extent(ren)
        except Exception as e:
            print("  ERR", e); continue
        s = t.get_text().replace("\n", " / ")[:44]
        print(f"  ({bb.x0:6.0f},{bb.y0:6.0f})-({bb.x1:6.0f},{bb.y1:6.0f}) {t.get_fontsize():4.1f}pt «{s}»")
