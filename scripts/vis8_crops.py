#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Временный кроп-инспектор vis8 (VIS8): 3 фрагмента для визуальной проверки."""
from PIL import Image
from pathlib import Path

HERE = Path(__file__).resolve().parent
src = HERE.parent / "docs" / "final" / "wnw" / "visuals" / "vis8_timeline.png"
img = Image.open(src)
W, H = img.size
print("size:", W, H)

crops = {
    "vis8_crop_left.png":   (1150, 0, 2600, 1250),
    "vis8_crop_right.png":  (2600, 0, W, 1350),
    "vis8_crop_bottom.png": (0, 1150, W, H),
}
for name, box in crops.items():
    out = HERE.parent / "docs" / "final" / "wnw" / "visuals" / name
    img.crop(box).save(out)
    print("saved", out.name, out.stat().st_size, "B")
