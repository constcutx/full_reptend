#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-LPS / probe 3 — контрольные проверки спектра X^{5,13} у нуля + кэш спектров.
Сохраняет vis_lps_ev.npz (ev513, ev135) для быстрых итераций вёрстки.
"""
from __future__ import annotations

import numpy as np

import vis_lps_probe as P

B513 = P.lps_build(5, 13)
ev513 = np.linalg.eigvalsh(B513["A"])
B135 = P.lps_build(13, 5)
ev135 = np.linalg.eigvalsh(B135["A"])
np.savez("/home/cc/src/wmw/ath/research/vis_lps_ev.npz", ev513=ev513, ev135=ev135)

print("sign-symmetry X513:", float(np.abs(np.sort(ev513) + np.sort(ev513)[::-1]).max()))
print("sign-symmetry X135:", float(np.abs(np.sort(ev135) + np.sort(ev135)[::-1]).max()))

h, e = np.histogram(ev513, bins=48, range=(-6.0, 6.0))
print("bin edges near 0:", [f"{x:+.2f}" for x in e[22:27]])
for k in range(20, 28):
    print(f"  [{e[k]:+.3f},{e[k+1]:+.3f}) x{int(h[k])}")

m = ev513[(ev513 > -0.3) & (ev513 < 0.3)]
print("значения в (-0.3, 0.3):", len(m))
for v in np.unique(np.round(m, 10)):
    print(f"   {v:+.10f} x{int(np.sum(np.abs(m - v) < 1e-9))}")

# точные кратности у ±0.246980 и ±0.130796
for t in (0.246980, 0.130796, 0.0, 1.0, 2.0, 3.0, 4.249720849061, 4.246980, 3.561553, 3.694763):
    print(f"count(around {t:+.9f}) = {int(np.sum(np.abs(ev513 - t) < 1e-6))}")
