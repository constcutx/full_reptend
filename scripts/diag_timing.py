#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
diag_timing.py — диагностика REALQ-L (14.09.2026): где узкие места численных методов.

Установлено (см. ath/research/realq_l_pilot.md, §2 «побочные находки»):
  * блочные суммы (метод B) быстры: ~0.3 c на 800k блоков;
  * mpmath.dirichlet(1, chi) при dps=60 для p >= 13 ПРАКТИЧЕСКИ ВИСНЕТ
    (реализация через Hurwitz-ζ со сдвигом s = 1+eps: для p=5 ~0.05 c,
    для p=13 — минуты и больше). Поэтому в verify_L1_realq.py он не
    используется: формула та же, что метод A (дигамма), потеря нулевая.

Ниже — быстрая проверка блочных сумм; тяжёлая ветка dirichlet оставлена
закомментированной (если раскомментировать — прерывать Ctrl-C).
"""
import time


def chi_of(p):
    chi = [0] * p
    for a in range(1, p):
        chi[a] = 1 if pow(a, (p - 1) // 2, p) == 1 else -1
    return chi


def blocks(p, chi, n_total):
    K = max(1, n_total // p)
    s = 0.0
    for b in range(K):
        base = b * p
        for a in range(1, p):
            s += chi[a] / (base + a)
    return s, K


for p in [5, 13, 61]:
    chi = chi_of(p)
    t = time.time()
    s, K = blocks(p, chi, 4_000_000)
    print(f"blocks p={p} K={K} time={time.time()-t:.2f}s s={s:.6f}", flush=True)

# import mpmath as mp
# mp.mp.dps = 60
# for p in [5, 13]:
#     chi = chi_of(p)
#     t = time.time()
#     v = mp.dirichlet(1, chi)      # p=13: виснет (>60 c) — не ждать
#     print(f"dirichlet p={p} time={time.time()-t:.2f}s v={mp.nstr(v, 12)}", flush=True)
print("diag: done (dirichlet-ветка закомментирована — она виснет при p>=13)", flush=True)
