#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Мини-тест v2: рисуется ли ТИК за пределами лимитов, но внутри канваса."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig = plt.figure(figsize=(10, 3), dpi=100)          # 1000 x 300 px
ax = fig.add_axes([0.05, 0.25, 0.30, 0.60])         # left=50, width=300
ax.set_xscale("log")
ax.set_xlim(5, 800)          # 10^3 = 1000 > 800 — вне лимитов
ax.set_ylim(0, 1)
fig.canvas.draw()
buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
H = buf.shape[0]
rend = fig.canvas.get_renderer()

print("ось: x0=%.0f x1=%.0f" % (ax.get_window_extent(rend).x0, ax.get_window_extent(rend).x1))
for t in fig.findobj(matplotlib.text.Text):
    s = t.get_text().strip()
    if not s:
        continue
    b = t.get_window_extent(rend)
    if "10^{3}" in s or "10^{2}" in s or "10^{1}" in s:
        # display y -> row index
        r0, r1 = H - b.y1, H - b.y0
        x0, x1 = b.x0, b.x1
        x0i, x1i = max(0, int(x0)), min(buf.shape[1], int(x1))
        reg = buf[max(0, int(r0)):min(H, int(r1)), x0i:x1i]
        ink = int((reg.mean(axis=2) < 0.75).sum()) if reg.size else -1
        print(f"{s!r:26} bbox=({b.x0:.0f},{b.y0:.0f},{b.x1:.0f},{b.y1:.0f}) "
              f"visible={t.get_visible()} ink={ink}")
