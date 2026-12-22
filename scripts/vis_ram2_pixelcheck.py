#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS-RAM2: кроп-вырезки ключевых зон PNG для финального контроля (в /tmp/vis_ram2_audit)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt

TMP = Path("/tmp/vis_ram2_audit")
TMP.mkdir(exist_ok=True)
VIS = Path("ath/docs/final/wnw/visuals")


def crop(png, name, x0, x1, y0t, y1t, k=2):
    """x, y в display-координатах (ось Y снизу), как в аудите."""
    img = mpimg.imread(VIS / png)
    H = img.shape[0]
    r0, r1 = H - y1t, H - y0t
    reg = img[r0:r1, x0:x1, :3]
    if k > 1:
        reg = reg.repeat(k, axis=0).repeat(k, axis=1)
    out = TMP / name
    plt.imsave(out, reg)
    print(out, reg.shape)


crop("vis_pairs_map.png", "s1_v2zone.png", 700, 1250, 40, 180)         # подписи (в2)
crop("vis_pairs_map.png", "s1_card.png", 1840, 2600, 340, 660)         # карточка «Выводы»
crop("vis_pairs_map.png", "s1_insetA.png", 140, 700, 1280, 1660)       # врезка зум + первые пары
crop("vis_ram_graphs.png", "s2_a_inset.png", 1950, 2600, 1090, 1380)   # врезка |λ| листа 2
crop("vis_ram_graphs.png", "s2_b_strip.png", 450, 1280, 630, 800)      # полоса врезки (б)
crop("vis_ram_graphs.png", "s2_c_card.png", 1500, 2600, 480, 760)      # текст в (в)
