#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS-RAM2: программный bbox-аудит листов (наложения текстов, врезки, выход за фигуру).

Запуск: /usr/local/bin/python3.14 ath/research/vis_ram2_audit.py pairs|graphs

Фантомные тик-подписи (вне лимитов оси) matplotlib создаёт, но не рисует —
OUT-события подтверждаются пиксель-тестом (чернила в bbox) и только они
репортятся как реальные.
"""
import importlib
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def rect_of(t, rend):
    try:
        bb = t.get_window_extent(rend)
        return (bb.x0, bb.y0, bb.x1, bb.y1)
    except Exception:
        return None


def inter(a, b):
    x0 = max(a[0], b[0])
    y0 = max(a[1], b[1])
    x1 = min(a[2], b[2])
    y1 = min(a[3], b[3])
    if x1 <= x0 or y1 <= y0:
        return 0.0
    return (x1 - x0) * (y1 - y0)


def collect_axes(fig):
    all_ax = list(fig.axes)
    for a in list(fig.axes):
        for ch in a.get_children():
            if isinstance(ch, matplotlib.axes.Axes):
                all_ax.append(ch)
    return all_ax


def audit_fig(fig, tag=""):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    W, H = fig.canvas.get_width_height()
    buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
    all_ax = collect_axes(fig)

    def where(t):
        ax = getattr(t, "axes", None)
        for i, a in enumerate(all_ax):
            if a is ax:
                return f"A{i}"
        return "fig" if ax is None else "?"

    def ink_in(r):
        x0, y0, x1, y1 = [int(round(v)) for v in r]
        x0, x1 = max(0, x0), min(W, x1)
        y0, y1 = max(0, y0), min(H, y1)
        if x1 <= x0 or y1 <= y0:
            return 0
        # окно отрисовки Agg: ось Y сверху
        reg = buf[y0:y1, x0:x1]
        return int((reg.mean(axis=2) < 0.75).sum())

    texts = [t for t in fig.findobj(matplotlib.text.Text)
             if t.get_text().strip() and t.get_visible()]
    boxes = []
    for t in texts:
        r = rect_of(t, rend)
        if r is None:
            continue
        boxes.append((t, r))

    print(f"=== {tag}: текстов {len(boxes)}; фигура {W}x{H} px ===")
    for i, a in enumerate(all_ax):
        b = a.get_window_extent(rend)
        print(f"   A{i}: bbox=({b.x0:.0f},{b.y0:.0f},{b.x1:.0f},{b.y1:.0f})")

    n_out, n_out_real = 0, 0
    for t, r in boxes:
        if r[0] < -1 or r[1] < -1 or r[2] > W + 1 or r[3] > H + 1:
            n_out += 1
            if ink_in(r) > 0:
                n_out_real += 1
                print(f"[OUT*] РЕАЛЬНЫЙ выход за фигуру: {t.get_text()[:60]!r} ({where(t)}) "
                      f"bbox=({r[0]:.0f},{r[1]:.0f},{r[2]:.0f},{r[3]:.0f}) ink={ink_in(r)}")
    print(f"   bbox-выходов за фигуру: {n_out}; из них с чернилами (реальных): {n_out_real}")

    n_over = 0
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            t1, r1 = boxes[i]
            t2, r2 = boxes[j]
            s = inter(r1, r2)
            if s > 6.0:
                n_over += 1
                if n_over <= 45:
                    print(f"[OVL ] {s:8.1f}px²  {t1.get_text()[:36]!r} ({where(t1)}) "
                          f"({r1[0]:.0f},{r1[1]:.0f},{r1[2]:.0f},{r1[3]:.0f})  <->  "
                          f"{t2.get_text()[:36]!r} ({where(t2)}) "
                          f"({r2[0]:.0f},{r2[1]:.0f},{r2[2]:.0f},{r2[3]:.0f})")
    print(f"   всего пар с наложением (S>6px²): {n_over}")

    insets = []
    for a in all_ax:
        ab = a.get_position()
        for b in all_ax:
            if a is b:
                continue
            bb = b.get_position()
            if (ab.x0 >= bb.x0 - 0.01 and ab.x1 <= bb.x1 + 0.01 and
                    ab.y0 >= bb.y0 - 0.01 and ab.y1 <= bb.y1 + 0.01 and
                    ab.width * ab.height < 0.5 * bb.width * bb.height):
                insets.append((a, b))
                break
    print(f"   врезок найдено: {len(insets)}")
    for a, host in insets:
        rb = a.get_window_extent(rend)
        for t, r in boxes:
            if getattr(t, "axes", None) is a:
                continue
            s = inter(r, (rb.x0, rb.y0, rb.x1, rb.y1))
            if s > 6.0:
                print(f"[INS ] {t.get_text()[:44]!r} ({where(t)}) лежит на врезке "
                      f"A{all_ax.index(a)}: {s:.0f}px²")

    for a in all_ax:
        lg = a.get_legend()
        if lg is None:
            continue
        lb = lg.get_window_extent(rend)
        leg_texts = set(lg.get_texts()) | {lg.get_title()}
        for t, r in boxes:
            if t in leg_texts:
                continue
            s = inter(r, (lb.x0, lb.y0, lb.x1, lb.y1))
            if s > 6.0 and ink_in(r) > 0:
                print(f"[LEG ] {t.get_text()[:40]!r} ({where(t)}) на legend "
                      f"A{all_ax.index(a)}: {s:.0f}px²")
    print("=== конец аудита ===")


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "pairs"
    if which == "pairs":
        m = importlib.import_module("vis_pairs_map")
        R = m.run_checks()
        fig = m.build_figure(R)
        audit_fig(fig, "vis_pairs_map")
    elif which == "graphs":
        m = importlib.import_module("vis_ram_graphs")
        R = m.run_checks()
        fig = m.build_figure(R)
        audit_fig(fig, "vis_ram_graphs")
    else:
        raise SystemExit("arg: pairs|graphs")


if __name__ == "__main__":
    main()
