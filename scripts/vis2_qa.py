#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS2 QA: программная проверка вёрстки листов (без сохранения PNG).

Перерисовывает каждую фигуру и ищет:
  (a) пересечения bbox «своих» подписей (ax.texts, fig.texts, заголовки, axis-подписи),
  (b) выход подписей за границы холста,
  (c) подписи мельче 11 pt.
Запуск: python3.14 ath/research/vis2_qa.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.text as mtext
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis2_gen as G  # noqa: E402

FIGS: dict[str, object] = {}


def cap_save(fig, name):
    FIGS[name] = fig
    G.SAVED.append(G.OUTDIR / name)
    return G.OUTDIR / name


G.save = cap_save


def collect(fig):
    """Собирает подписи: ax.texts, fig.texts, заголовки, xlabel/ylabel (без тиков)."""
    items = []
    for ax in fig.axes:
        items += list(ax.texts)
        items.append(ax.title)
        items.append(ax.xaxis.label)
        items.append(ax.yaxis.label)
    items += list(fig.texts)
    out = []
    for t in items:
        if not isinstance(t, mtext.Text):
            continue
        s = t.get_text()
        if not s.strip():
            continue
        out.append((s.replace("\n", " / ")[:60], t))
    return out


def bb_of(t, ren):
    try:
        # именно текст (без стрелки/бокса Annotation, иначе ложные пересечения)
        return mtext.Text.get_window_extent(t, ren)
    except Exception:
        return None


def main():
    fns = [G.fig1_10adic, G.fig2_gp_family, G.fig3_dft_matrix, G.fig4_window_vs_random,
           G.fig5_flat_hist_N8, G.fig6_spectra_gallery, G.fig7_phase_spirals,
           G.fig8_repunit_triangle, G.fig9_ulam_kind, G.fig10_sfm_bars]
    for fn in fns:
        fn()
    print("=" * 78)
    n_issues = 0
    for name, fig in FIGS.items():
        fig.canvas.draw()
        ren = fig.canvas.get_renderer()
        W, H = fig.canvas.get_width_height()
        texts = collect(fig)
        bbs = [(s, bb_of(t, ren), t) for s, t in texts]
        bbs = [(s, bb, t) for s, bb, t in bbs if bb is not None]
        # (a) попарные пересечения
        for i in range(len(bbs)):
            for j in range(i + 1, len(bbs)):
                s1, b1, t1 = bbs[i]
                s2, b2, t2 = bbs[j]
                if (b1.x1 <= b2.x0) or (b2.x1 <= b1.x0) or (b1.y1 <= b2.y0) or (b2.y1 <= b1.y0):
                    continue
                ix = max(0.0, min(b1.x1, b2.x1) - max(b1.x0, b2.x0))
                iy = max(0.0, min(b1.y1, b2.y1) - max(b1.y0, b2.y0))
                inter = ix * iy
                amin = min((b1.x1 - b1.x0) * (b1.y1 - b1.y0),
                           (b2.x1 - b2.x0) * (b2.y1 - b2.y0))
                if amin > 0 and inter > 0.18 * amin:
                    n_issues += 1
                    print(f"[OVERLAP] {name}: «{s1}» x «{s2}»  ({inter / amin:.0%})")
        # (b) выход за холст
        for s, bb, t in bbs:
            if bb.x0 < -3 or bb.y0 < -3 or bb.x1 > W + 3 or bb.y1 > H + 3:
                n_issues += 1
                print(f"[OUT] {name}: «{s}» bbox=({bb.x0:.0f},{bb.y0:.0f})-({bb.x1:.0f},{bb.y1:.0f}) "
                      f"canvas={W}x{H}")
        # (c) мелкий шрифт
        for s, bb, t in bbs:
            if t.get_fontsize() < 11:
                n_issues += 1
                print(f"[FONT] {name}: «{s}» = {t.get_fontsize()}pt")
    print("=" * 78)
    print(f"итого проблем: {n_issues}")


if __name__ == "__main__":
    main()
