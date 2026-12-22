#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS-RAM2: уменьшенные копии PNG для визуального аудита (в /tmp)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from pathlib import Path

TMP = Path("/tmp/vis_ram2_audit")
TMP.mkdir(exist_ok=True)

targets = {
    "vis_pairs_map": Path("ath/docs/final/wnw/visuals/vis_pairs_map.png"),
}
for name, p in targets.items():
    img = mpimg.imread(p)
    h, w = img.shape[:2]
    k = 2                      # бининг 2×2
    img2 = img[: (h // k) * k, : (w // k) * k].reshape(h // k, k, w // k, k, -1).mean(axis=(1, 3))
    out = TMP / f"{name}_half.png"
    plt.imsave(out, img2)
    print(out, img2.shape)
    # верх/низ
    hh = img2.shape[0]
    plt.imsave(TMP / f"{name}_top.png", img2[: hh // 2])
    plt.imsave(TMP / f"{name}_bottom.png", img2[hh // 2:])
    print("saved top/bottom")
for f in sorted(TMP.iterdir()):
    print(f, f.stat().st_size)
