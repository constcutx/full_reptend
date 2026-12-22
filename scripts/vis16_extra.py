#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS16 — три дополнительных визуальных листа направления WnW.

Листы:
  1) vis16_cycles_17_19.png — круги-циклы p = 17 и p = 19: T узлов (цифра периода + позиция),
     стрелки шага ×10 (r → 10·r mod p), хорды ×n из позиции 0 с подписями dlog₁₀(n), n = 2..5,
     и «полоса цифр» — развёрнутый круг цифр (позиция j, цифра d(j), остаток r(j) = 10^j mod p).
  2) vis16_dlog_big.png — большая тепловая карта dlog₁₀(n)/(p−1): строки — все простые p = 7…97,
     столбцы — n = 1..p−1, сжатые в [0, 1] (ранг n/(p−1)); серое — n вне орбиты шага ×10
     (dlog не определён). Полные строки = full reptend (10 — первообразный корень, T = p−1).
  3) vis16_music_interval.png — музыкальный мост: (а) равномерная темперация f = f₀·2^{n/12}
     и чистая квинта 3:2 (log₂(3/2) ≈ 0.585), (б) два круга — круг квинт (12 тонов, шаг ×3/2,
     замыкание с точностью до коммы) и круг (Z/7)* (шаг ×10, точное замыкание); подпись-параллель
     «умножение ↔ сдвиг» через логарифм в обоих мирах.

Числа: ath/docs/final/wnw/visuals/vis16_meta.txt. Отчёт: vis16_report.md.
Запуск (окружение проекта): /usr/local/bin/python3.14 ath/research/vis16_extra.py

Ключевые ассерты прогона:
  ord₁₇(10) = 16 = 17−1, ord₁₉(10) = 18 = 19−1 (полные рептенды);
  dlog₁₀(n) для n = 2..5: p = 17 → 10, 11, 4, 7; p = 19 → 17, 5, 16, 2;
  (1/p)·n — циклический сдвиг цифр периода на dlog₁₀(n) для всех n = 1..p−1;
  full reptend в 7..97: 9 простых (7, 17, 19, 23, 29, 47, 59, 61, 97) из 22;
  в каждой полной строке dlog(p−n) = dlog(n) + (p−1)/2 (mod p−1): 10^{(p−1)/2} ≡ −1;
  12·log₂(3/2) − 7 = комма ≈ 0.01955 окт = 23.46 центов; квинта 12-TET (700¢) ниже чистой на 1.955 ¢.
"""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.patches import Circle as MplCircle
from matplotlib.patches import FancyArrowPatch, Rectangle

import mpmath as mp

HERE = Path(__file__).resolve().parent                        # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 13,
    "mathtext.fontset": "dejavusans",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})

SUPD = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
SUBD = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")

# цвета цифр 0..9 (цифры периода должны читаться на всех листах)
DIGCOL = {0: "#7f7f7f", 1: "#3b6fb6", 2: "#218c5a", 3: "#c0392b", 4: "#6a4c93",
          5: "#0e7c86", 6: "#b9770e", 7: "#b5179e", 8: "#1a5276", 9: "#8a4b08"}
# цвета хорд ×n (пан. кругов)
CHCOL = {2: "#d62728", 3: "#1f77b4", 4: "#2ca02c", 5: "#9467bd"}
GREY_UNDEF = "#e4e4e4"


def sup(k) -> str:
    return str(k).translate(SUPD)


def sub(k) -> str:
    return str(k).translate(SUBD)


def tint(hexc: str, f: float = 0.82):
    """Светлый фон: смесь цвета с белым (f — доля цвета)."""
    r, g, b = mcolors.to_rgb(hexc)
    return (1 - (1 - r) * f, 1 - (1 - g) * f, 1 - (1 - b) * f)


def cyc_left(s: str, k: int) -> str:
    k %= len(s)
    return s[k:] + s[:k]


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def factorize(n: int) -> list[int]:
    fs, d = [], 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        fs.append(n)
    return fs


def mult_order(a: int, p: int) -> int:
    d = p - 1
    for f in factorize(p - 1):
        while d % f == 0 and pow(a, d // f, p) == 1:
            d //= f
    return d


def period_digits(p: int) -> str:
    ds, seen, r = [], {}, 1 % p
    while r not in seen:
        seen[r] = len(ds)
        r *= 10
        ds.append(str(r // p))
        r %= p
    return "".join(ds[seen[r]:])


def dlog_struct(p: int):
    """T = ord_p(10) и таблица dlog: r → k (10^k ≡ r mod p)."""
    T = mult_order(10, p)
    d, x = {}, 1
    for k in range(T):
        d.setdefault(x, k)
        x = x * 10 % p
    assert x == 1 and len(d) == T, (p, T, len(d))
    for n in d:                      # d определён только на орбите ⟨10⟩
        assert pow(10, d[n], p) == n, (p, n, d[n])
    return T, d


# ------------------------------------------------------------------ данные
def build_cycles_data(p: int, exp_period: str, exp_dlog: dict) -> dict:
    T, d = dlog_struct(p)
    assert T == p - 1, (p, T)          # полный рептенд
    per = period_digits(p)
    assert per == exp_period, (p, per)
    res = [pow(10, j, p) for j in range(T)]
    assert res[0] == 1 and res[-1] * 10 % p == 1
    digits = "".join(str((10 * r) // p) for r in res)
    assert digits == per, (p, digits)
    L = int(per)
    checked = 0
    for n in range(1, p):
        k = d[n]
        assert pow(10, k, p) == n
        assert str(L * n).zfill(T) == cyc_left(per, k), (p, n, k)
        checked += 1
    small = {n: d[n] for n in range(1, 6)}
    assert small == exp_dlog, (p, small)
    return dict(p=p, T=T, per=per, res=res, L=L, dlog=small, checked=checked)


def build_prime_rows(plo: int = 7, phi: int = 97) -> list[dict]:
    primes = [p for p in range(plo, phi + 1) if is_prime(p)]
    rows = []
    for p in primes:
        T, d = dlog_struct(p)
        full = (T == p - 1)
        if full:
            half = (p - 1) // 2
            for n in range(1, p):      # 10^{(p-1)/2} ≡ −1 ⇒ dlog(p−n) = dlog(n) + half
                assert (d[p - n] - d[n]) % (p - 1) == half, (p, n)
        rows.append(dict(p=p, T=T, d=d, full=full))
    return rows


def build_music() -> dict:
    mp.mp.dps = 50
    x = mp.log(mp.mpf(3) / 2) / mp.log(2)
    xf = float(x)
    et5 = 7.0 / 12.0
    delta_cents = 1200.0 * (xf - et5)              # чистая квинта выше 12-TET
    comma_oct = float(12 * x - 7)
    comma_cents = 1200.0 * comma_oct
    cents2 = 1200.0 * math.log2(3 ** 12 / 2 ** 19)  # та же комма через 3^12 / 2^19
    assert abs(delta_cents - 1.955) < 0.01, delta_cents
    assert abs(comma_cents - 23.46) < 0.02, comma_cents
    assert abs(comma_cents - cents2) < 1e-6, (comma_cents, cents2)
    assert abs(12 * xf - 7 - comma_oct) < 1e-12
    # цепочка квинт «по кругу» (в октавах, mod 1) и её 12-TET-эталон 7k/12 mod 1
    chain = [float(k * x - mp.floor(k * x)) for k in range(12)]
    et_pos = [(7 * k % 12) / 12 for k in range(12)]
    dev = [abs(chain[k] - et_pos[k]) for k in range(12)]
    assert max(dev) < 0.02 and max(dev) > 0.015, dev
    notes = ["C", "G", "D", "A", "E", "B", "F♯", "C♯", "G♯", "D♯", "A♯", "F"]
    # контроль ×2 = ровно одна октава в 12-TET
    assert abs(220.0 * 2 ** (12 / 12) - 440.0) < 1e-9
    assert abs(2 ** (1 / 12) - 1.0594630943592953) < 1e-15
    return dict(x=xf, et5=et5, delta_cents=delta_cents, comma_oct=comma_oct,
                comma_cents=comma_cents, chain=chain, et_pos=et_pos, dev=dev,
                notes=notes, semitone=2 ** (1 / 12))


# ------------------------------------------------------------------ лист 1: циклы p = 17, 19
def polar(deg: float, r: float):
    a = np.radians(deg)
    return r * math.cos(a), r * math.sin(a)


def arc_mid(s, e, rad):
    """Середина дуги arc3 (квадратичная кривая Безье) — для подписей на стрелках."""
    x12, y12 = (s[0] + e[0]) / 2, (s[1] + e[1]) / 2
    dx, dy = e[0] - s[0], e[1] - s[1]
    cx, cy = x12 + rad * dy, y12 - rad * dx
    return 0.25 * s[0] + 0.5 * cx + 0.25 * e[0], 0.25 * s[1] + 0.5 * cy + 0.25 * e[1]


def draw_strip(ax, dd) -> None:
    """Полоса цифр периода: позиция j, цифра d(j), остаток r(j) = 10^j mod p."""
    T, per, res = dd["T"], dd["per"], dd["res"]
    W, y0 = 0.17, -1.52
    x0 = -T * W / 2
    for j in range(T):
        x = x0 + W * (j + 0.5)
        c = DIGCOL[int(per[j])]
        ax.add_patch(Rectangle((x - W / 2 + 0.005, y0 - 0.085), W - 0.010, 0.17,
                               facecolor=tint(c), lw=2.4 if j == 0 else 1.0,
                               edgecolor="#111111" if j == 0 else "white", zorder=3))
        ax.text(x, y0, per[j], ha="center", va="center", fontsize=12.5,
                weight="bold", color=c, zorder=4)
        ax.text(x, y0 - 0.235, str(res[j]), ha="center", va="center",
                fontsize=8.6, color="0.42", zorder=4)
        ax.text(x, y0 - 0.450, str(j), ha="center", va="center",
                fontsize=8.6, weight="bold", color="#333333", zorder=4)
    for dy, lab in ((0.0, "цифра d(j)"), (-0.235, "r(j) = 10^j mod p"), (-0.450, "позиция j")):
        ax.text(x0 - 0.07, y0 + dy, lab, ha="right", va="center", fontsize=10.5, color="0.35")


def draw_cycle_panel(ax, dd, chord_nudge: dict) -> None:
    p, T, per = dd["p"], dd["T"], dd["per"]
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.95, 1.95)
    ax.set_ylim(-2.60, 1.62)
    ax.set_title(f"p = {p}:  1/{p} = 0.({per})   —   T = {T} цифр;   "
                 f"ord{sub(p)}(10) = {T} = p − 1 (полный рептенд)",
                 fontsize=16.5, pad=12)
    ang = [90.0 - 360.0 * j / T for j in range(T)]
    ax.add_patch(MplCircle((0, 0), 1.0, fill=False, ec="0.88", lw=2.2, zorder=1))

    # стрелки шага ×10 по кольцу (r → 10·r mod p, +1 к позиции)
    for j in range(T):
        s, e = polar(ang[j], 0.845), polar(ang[(j + 1) % T], 0.845)
        ax.add_patch(FancyArrowPatch(s, e, connectionstyle="arc3,rad=0.22",
                                     arrowstyle="-|>", mutation_scale=13, lw=1.7,
                                     color="#9aa5b1", zorder=2))
    mx, my = arc_mid(polar(ang[0], 0.845), polar(ang[1], 0.845), 0.22)
    ax.text(mx, my, "×10", fontsize=10.5, style="italic", color="#5a6672",
            ha="center", va="center", zorder=6,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))

    # узлы: цифра периода на позиции j
    for j in range(T):
        x, y = polar(ang[j], 1.0)
        c = DIGCOL[int(per[j])]
        ax.add_patch(MplCircle((x, y), 0.135, facecolor=tint(c), edgecolor="white",
                               lw=1.4, zorder=4))
        ax.text(x, y, per[j], ha="center", va="center", fontsize=15,
                weight="bold", color=c, zorder=5)
        lx, ly = polar(ang[j], 1.235)
        ax.text(lx, ly, str(j), ha="center", va="center", fontsize=9.4,
                color="0.38", zorder=5)

    # хорды ×n (n = 2..5): из позиции 0 в позицию k = dlog₁₀(n)
    for n in (2, 3, 4, 5):
        k = dd["dlog"][n]
        col = CHCOL[n]
        rad = chord_nudge[n]["rad"]
        s, e = polar(ang[0], 0.66), polar(ang[k], 0.66)
        ax.add_patch(FancyArrowPatch(s, e, connectionstyle=f"arc3,rad={rad}",
                                     arrowstyle="-|>", mutation_scale=19, lw=2.7,
                                     color=col, alpha=0.95, zorder=3))
        tx, ty = polar(ang[k], 0.66)
        ax.add_patch(MplCircle((tx, ty), 0.030, facecolor=col, edgecolor="white",
                               lw=1.0, zorder=7))
        lr = chord_nudge[n]["lr"]             # плашка в середине сектора, на своём радиусе
        lx, ly = polar((ang[0] + ang[k]) / 2, lr)
        ax.text(lx, ly, f"×{n}: {k}", fontsize=10.0, weight="bold",
                color=col, ha="center", va="center", zorder=8,
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=col, lw=0.9, alpha=0.93))

    # старт чтения
    sx, sy = polar(ang[0], 1.0)
    ax.annotate("старт (1/" + str(p) + ")",
                xy=(sx + 0.02, sy + 0.155), xytext=(0.62, 1.30),
                fontsize=10.5, color="#a03028", ha="center", va="center", zorder=8,
                arrowprops=dict(arrowstyle="-", color="#a03028", lw=1.2,
                                connectionstyle="arc3,rad=-0.25"))

    # легенда хорд
    xs_leg = (-1.55, -0.52, 0.52, 1.55)
    for x_leg, n in zip(xs_leg, (2, 3, 4, 5)):
        k = dd["dlog"][n]
        ax.text(x_leg, -1.22, f"×{n} → dlog = {k}", fontsize=11.5, weight="bold",
                color=CHCOL[n], ha="center", va="center", zorder=8,
                bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=CHCOL[n], lw=0.8))

    draw_strip(ax, dd)

    # подписи-пояснения
    d2 = dd["dlog"][2]
    prod2 = str(dd["L"] * 2).zfill(T)
    lines = [
        f"кольцо: r(j+1) ≡ 10·r(j) (mod {p});  цифра d(j) = ⌊10·r(j)/p⌋ — круг цифр обходит все {T} остатков;",
        f"хорда ×n из позиции 0 (чёрная рамка): (1/{p})·n = сдвиг влево на k = dlog₁₀(n);  "
        f"пример ×2: {prod2} — та же строка с позиции {d2}.",
    ]
    for i, s in enumerate(lines):
        ax.text(-1.90, -2.22 - 0.24 * i, s, ha="left", va="center", fontsize=11.0, color="0.22")


def build_figure_cycles(data) -> plt.Figure:
    fig = plt.figure(figsize=(21.0, 12.0))
    gs = fig.add_gridspec(1, 2, left=0.020, right=0.980, top=0.905, bottom=0.020,
                          wspace=0.045)
    fig.suptitle("ЦИКЛЫ p = 17 И p = 19: КРУГ ЦИФР, ШАГ ×10 И СТРЕЛКИ dlog₁₀(n)",
                 fontsize=23, weight="bold", y=0.975)
    fig.text(0.5, 0.938,
             "1/17 и 1/19 — полные рептенды (ord_p(10) = p − 1): период обходит все ненулевые "
             "остатки по кругу; шаг ×10 — соседняя цифра, ×n — сдвиг цифр на dlog₁₀(n)",
             ha="center", va="center", fontsize=14, color="0.25")
    nudge17 = {2: dict(rad=0.24, lr=0.46), 3: dict(rad=-0.18, lr=0.66),
               4: dict(rad=0.26, lr=0.44), 5: dict(rad=-0.26, lr=0.62)}
    nudge19 = {2: dict(rad=0.28, lr=0.44), 3: dict(rad=-0.20, lr=0.42),
               4: dict(rad=0.22, lr=0.66), 5: dict(rad=-0.28, lr=0.56)}
    draw_cycle_panel(fig.add_subplot(gs[0, 0]), data["p17"], nudge17)
    draw_cycle_panel(fig.add_subplot(gs[0, 1]), data["p19"], nudge19)
    return fig


# ------------------------------------------------------------------ лист 2: большая карта dlog
def build_figure_dlog_map(rows) -> plt.Figure:
    np_ = len(rows)
    fig = plt.figure(figsize=(22.0, 12.2))
    fig.suptitle("БОЛЬШАЯ КАРТА dlog₁₀(n) / (p−1): ПРОСТЫЕ p = 7…97", fontsize=23,
                 weight="bold", y=0.975)
    fig.text(0.5, 0.938,
             "строки — p; столбцы — n = 1..p−1, сжатые в [0, 1] (ранг n/(p−1)); цвет = dlog₁₀(n)/(p−1); "
             "серое — n вне орбиты ×10 (dlog не определён)",
             ha="center", va="center", fontsize=14, color="0.25")

    ax_tab = fig.add_axes([0.030, 0.075, 0.250, 0.815])
    ax_map = fig.add_axes([0.292, 0.075, 0.615, 0.815])
    ax_cb = fig.add_axes([0.925, 0.075, 0.011, 0.815])

    for a in (ax_tab, ax_map):
        a.set_ylim(np_, -0.9)
        a.set_xlim(0, 1) if a is ax_tab else a.set_xlim(0, 1)
    ax_map.set_xlim(0, 1)
    ax_tab.axis("off")
    ax_map.set_facecolor(GREY_UNDEF)
    for sp in ("top", "right", "left"):
        ax_map.spines[sp].set_visible(False)
    ax_map.spines["bottom"].set_color("0.7")

    cmap = plt.get_cmap("viridis")
    cmap.set_bad(GREY_UNDEF)
    cmap.set_over("#f7f7f7")

    ax_tab.text(0.045, -0.55, "p", fontsize=13, weight="bold", color="0.35", va="center")
    ax_tab.text(0.360, -0.55, "T = ordₚ(10)", fontsize=12.5, weight="bold", color="0.35", va="center")
    ax_tab.text(0.560, -0.55, "заполненность T/(p−1)", fontsize=12.5, weight="bold",
                color="0.35", va="center")

    for i, r in enumerate(rows):
        p, T, full = r["p"], r["T"], r["full"]
        yc = i + 0.5
        if full:
            ax_tab.add_patch(Rectangle((0.005, i + 0.06), 0.996, 0.88, facecolor="#e8f5e9",
                                       edgecolor="none", zorder=0))
        ax_tab.text(0.045, yc, ("✓ " if full else "   ") + f"p = {p}",
                    fontsize=14.5 if full else 13.5, weight="bold" if full else "normal",
                    color="#14512b" if full else "0.20", va="center")
        ax_tab.text(0.360, yc, f"T = {T}", fontsize=13.0, va="center",
                    color="#14512b" if full else "0.35")
        fr = T / (p - 1)
        ax_tab.add_patch(Rectangle((0.560, yc - 0.075), 0.400, 0.15,
                                   facecolor="0.90", edgecolor="0.80", lw=0.7, zorder=1))
        ax_tab.add_patch(Rectangle((0.560, yc - 0.075), 0.400 * fr, 0.15,
                                   facecolor="#2e7d32" if full else "#e08a1e",
                                   edgecolor="none", zorder=2))
        ax_tab.text(0.565 + 0.400 * fr + (0.012 if fr < 0.98 else -0.012), yc,
                    f"{T}/{p - 1}", fontsize=9.6, va="center",
                    ha="left" if fr < 0.98 else "right", color="0.30", zorder=3)

        # строка карты: клетка n — цвет dlog(n)/(p−1)
        edges = np.linspace(0.0, 1.0, p)          # p рёбер, p−1 столбцов
        vals = np.full((1, p - 1), np.nan)
        for n in range(1, p):
            if n in r["d"]:
                vals[0, n - 1] = r["d"][n] / (p - 1)
        ax_map.pcolormesh(edges, [i, i + 1], vals, cmap=cmap, vmin=0.0, vmax=1.0,
                          shading="flat", zorder=2)
        if full:
            ax_map.plot([0, 0], [i + 0.07, i + 0.93], color="#2e7d32", lw=4.0,
                        solid_capstyle="butt", zorder=4, clip_on=False)
    for i in range(np_ + 1):
        ax_map.plot([0, 1], [i, i], color="white", lw=2.0, zorder=3)

    ax_map.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax_map.set_xticklabels(["n=1", "¼", "½", "¾", "n=p−1"], fontsize=12)
    ax_map.set_yticks([])
    ax_map.set_xlabel("нормированный номер n/(p−1) →  (каждая строка сжата в [0, 1])",
                      fontsize=13.5, labelpad=8)

    cb = fig.colorbar(ScalarMappable(norm=Normalize(0, 1), cmap=cmap), cax=ax_cb)
    cb.set_label("цвет = dlog₁₀(n) / (p−1)", fontsize=14)
    cb.ax.tick_params(labelsize=12)

    # легенда серого и главный вывод
    fig.add_artist(Rectangle((0.925, 0.030), 0.011, 0.017, transform=fig.transFigure,
                             facecolor=GREY_UNDEF, edgecolor="0.6", lw=0.8))
    fig.text(0.941, 0.0385, "серое — n вне орбиты ×10 (dlog не определён)", fontsize=12,
             va="center", color="0.25")

    full_list = [r["p"] for r in rows if r["full"]]
    fig.text(0.030, 0.0385,
             f"полная строка = full reptend (10 — первообразный корень, T = p − 1): "
             f"{len(full_list)} из {np_} простых — {', '.join(map(str, full_list))}",
             fontsize=12.5, va="center", color="#14512b")
    fig.text(0.030, 0.014,
             "в каждой полной строке правый столбец (n = p−1) имеет цвет ровно ½: 10^{(p−1)/2} ≡ −1, "
             "поэтому карта зеркальна: цвет(p−n) = цвет(n) + ½ (mod 1)",
             fontsize=12.5, va="center", color="0.25")
    return fig


# ------------------------------------------------------------------ лист 3: музыкальный мост
def draw_music_a(ax, mus) -> None:
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_title("(а)  Равномерная темперация (12-TET) и чистая квинта 3:2", fontsize=17, pad=10)
    ux0, uw = 0.055, 0.885          # рабочая полоса по x

    ax.text(0.5, 0.975, "f(n) = f₀ · 2^{n/12}     ⇔     n = 12 · log₂(f/f₀)     "
                        "(равные интервалы ⇔ равные приросты log₂)",
            ha="center", va="center", fontsize=15.5, weight="bold", color="#111111")
    ax.text(0.5, 0.925, "октава: f ×2 = +1.000 окт = +12 полутонов = +1200 ¢;  "
                        "чистая квинта 3:2: log₂(3/2) = 0.584963 (701.955 ¢)",
            ha="center", va="center", fontsize=12.5, color="0.30")
    ax.text(0.5, 0.875, "полутон: 2^{1/12} = 1.059463;  пример: A3 = 220 Гц → A4 = 220·2^{12/12} = 440 Гц",
            ha="center", va="center", fontsize=12.5, color="0.30")

    # линейка полутонов (одна октава)
    y_r = 0.66
    ax.plot([ux0, ux0 + uw], [y_r, y_r], color="0.35", lw=2.2, zorder=2)
    for k in range(13):
        x = ux0 + uw * k / 12
        big = k in (0, 12)
        ax.plot([x, x], [y_r - (0.035 if big else 0.022), y_r + (0.035 if big else 0.022)],
                color="0.35", lw=2.2 if big else 1.2, zorder=2)
        name = "C" if k in (0, 12) else mus["notes12"][k - 1]
        ax.text(x, y_r + 0.055, name, ha="center", va="bottom",
                fontsize=13 if big else 11.5, weight="bold" if big else "normal",
                color="#111111" if big else "0.30")
        ax.text(x, y_r - 0.060, f"{100 * k}" if k % 3 == 0 else "", ha="center", va="top",
                fontsize=9.0, color="0.45")
    ax.text(ux0 + uw + 0.012, y_r, "¢", fontsize=11, color="0.45", va="center")
    ax.text(ux0 - 0.012, y_r, "C", fontsize=13, weight="bold", color="#111111",
            ha="right", va="center")

    # маркеры квинт на линейке
    x_et = ux0 + uw * mus["et5"]
    x_pure = ux0 + uw * mus["x"]
    ax.plot([x_et], [y_r], marker="v", ms=11, color="#1f77b4", zorder=5, clip_on=False)
    ax.plot([x_pure], [y_r], marker="^", ms=11, color="#d62728", zorder=5, clip_on=False)
    ax.text(x_pure, y_r + 0.155, "чистая квинта 3:2 — 701.955 ¢", ha="center", va="center",
            fontsize=11.5, color="#a52a22",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#d62728", lw=0.8))
    ax.text(x_et, y_r - 0.165, "квинта 12-TET — 700 ¢ (7 полутонов)", ha="center", va="center",
            fontsize=11.5, color="#1a5276",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#1f77b4", lw=0.8))

    # лупа: расхождение квинт 1.955 ¢
    axz = ax.inset_axes([0.635, 0.335, 0.335, 0.30])
    axz.set_xlim(-1.0, 3.2)
    axz.set_ylim(0, 1)
    axz.axvline(0, color="#1f77b4", lw=3)
    axz.axvline(mus["delta_cents"], color="#d62728", lw=3)
    axz.annotate("", xy=(0, 0.5), xytext=(mus["delta_cents"], 0.5),
                 arrowprops=dict(arrowstyle="<->", color="0.25", lw=1.6))
    axz.text(mus["delta_cents"] / 2, 0.63, "Δ = 1.955 ¢", ha="center", va="bottom",
             fontsize=11, color="0.15")
    axz.text(0, 0.12, "12-TET", ha="center", va="center", fontsize=10, color="#1a5276")
    axz.text(mus["delta_cents"], 0.12, "3:2", ha="center", va="center", fontsize=10, color="#a52a22")
    axz.set_xticks([-1, 0, 1, 2, 3])
    axz.tick_params(labelsize=9)
    axz.set_xlabel("¢ от 700 ¢", fontsize=9.5, labelpad=1)
    for sp in ("top", "right", "left"):
        axz.spines[sp].set_visible(False)
    axz.set_yticks([])

    # цепочка из 12 квинт: лог-позиции по кругу октавы
    y_c = 0.255
    ax.plot([ux0, ux0 + uw], [y_c, y_c], color="0.75", lw=1.4, zorder=1)
    for k in range(12):
        x = ux0 + uw * mus["chain"][k]
        ax.plot([x], [y_c], marker="o", ms=7, color="#6a4c93", zorder=4)
        ax.text(x, y_c - 0.052, str(k), ha="center", va="top", fontsize=8.6, color="#4a3570")
    for k in range(12):
        x = ux0 + uw * mus["et_pos"][k]
        ax.plot([x], [y_c - 0.075], marker="|", ms=9, color="#2e7d32", zorder=3)
    ax.text(0.5, y_c + 0.062,
            "позиции 12 квинт по кругу октавы: • frac(k·log₂(3/2))      12-TET-эталон: | k·7/12",
            ha="center", va="bottom", fontsize=11.5, color="0.25")
    ax.text(0.5, 0.075,
            f"12 квинт = 7 октав + комма: 12·log₂(3/2) − 7 = {mus['comma_oct']:.5f} окт "
            f"= {mus['comma_cents']:.2f} ¢ — круг квинт замыкается не точно",
            ha="center", va="center", fontsize=12.5, color="#6a1b9a")


def draw_fifth_circle(ax, mus) -> None:
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.72, 1.42)
    ax.set_title("(б)  Круг квинт: 12 тонов, шаг ×3/2", fontsize=16.5, pad=10)
    ax.add_patch(MplCircle((0, 0), 1.0, fill=False, ec="0.88", lw=2.2, zorder=1))
    T = 12
    ang = [90.0 - 360.0 * k / T for k in range(T)]
    for k in range(T):
        s, e = polar(ang[k], 0.845), polar(ang[(k + 1) % T], 0.845)
        if k == T - 1:
            ax.add_patch(FancyArrowPatch(s, e, connectionstyle="arc3,rad=-0.42",
                                         arrowstyle="-|>", mutation_scale=15, lw=2.4,
                                         color="#d62728", zorder=2))
        else:
            ax.add_patch(FancyArrowPatch(s, e, connectionstyle="arc3,rad=0.20",
                                         arrowstyle="-|>", mutation_scale=13, lw=1.8,
                                         color="#8e7cc3", zorder=2))
    ax.text(*polar(ang[0], 0.55), "шаг: f → f·(3/2)", fontsize=12.5, weight="bold",
            color="#6a4c93", ha="center", va="center", zorder=7,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#8e7cc3", lw=1.0))
    ax.text(*polar(ang[0], 1.0) and (0, -0.10), "⇔  log₂ f → log₂ f + 0.58496  (mod 1)",
            fontsize=12.0, color="0.25", ha="center", va="center", zorder=7)
    ax.text(0, -0.30, "≈ +702 ¢ за шаг", fontsize=11.5, color="0.35", ha="center", va="center")
    for k in range(T):
        x, y = polar(ang[k], 1.0)
        ax.add_patch(MplCircle((x, y), 0.155, facecolor=tint("#b9770e"), edgecolor="white",
                               lw=1.4, zorder=4))
        ax.text(x, y, mus["notes"][k], ha="center", va="center", fontsize=13.5,
                weight="bold", color="#7a4a08", zorder=5)
        lx, ly = polar(ang[k], 1.26)
        ax.text(lx, ly, f"{1200 * (k * mus['x'] % 1):.0f} ¢", ha="center", va="center",
                fontsize=9.2, color="0.42", zorder=5)
    # метка замыкания
    mx, my = arc_mid(polar(ang[T - 1], 0.845), polar(ang[0], 0.845), -0.42)
    ax.text(mx, my - 0.16, "≈, не точно:\n+0.0196 окт (23.46 ¢)",
            ha="center", va="center", fontsize=10.5, color="#a52a22", zorder=8,
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#d62728", lw=0.9))
    ax.text(0, -1.44,
            "12 шагов возвращают к C лишь приближённо (комма),\n"
            "зато позиция каждого тона = k·log₂(3/2) mod 1 — «сдвиг» по кругу октавы",
            ha="center", va="center", fontsize=11.0, color="0.22", linespacing=1.35)


def draw_z7_circle(ax, dd) -> None:
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.72, 1.42)
    ax.set_title("(б)  Круг (Z/7)* = {1, 3, 2, 6, 4, 5}: шаг ×10", fontsize=16.5, pad=10)
    ax.add_patch(MplCircle((0, 0), 1.0, fill=False, ec="0.88", lw=2.2, zorder=1))
    orbit = [1, 3, 2, 6, 4, 5]
    T = 6
    ang = [90.0 - 360.0 * k / T for k in range(T)]
    for k in range(T):
        s, e = polar(ang[k], 0.80), polar(ang[(k + 1) % T], 0.80)
        ax.add_patch(FancyArrowPatch(s, e, connectionstyle="arc3,rad=0.20",
                                     arrowstyle="-|>", mutation_scale=14, lw=2.0,
                                     color="#2e7d32", zorder=2))
    ax.text(*polar(ang[0], 0.50), "шаг: n → n·10 mod 7", fontsize=12.5, weight="bold",
            color="#14512b", ha="center", va="center", zorder=7,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#2e7d32", lw=1.0))
    ax.text(0, -0.12, "⇔  dlog n → dlog n + 1  (mod 6)", fontsize=12.0, color="0.25",
            ha="center", va="center", zorder=7)
    ax.text(0, -0.34, "точно: 10⁶ ≡ 1 (mod 7)", fontsize=11.5, color="#14512b",
            ha="center", va="center", zorder=7)
    for k, val in enumerate(orbit):
        x, y = polar(ang[k], 1.0)
        ax.add_patch(MplCircle((x, y), 0.215, facecolor=tint("#3b6fb6"), edgecolor="white",
                               lw=1.4, zorder=4))
        ax.text(x, y, str(val), ha="center", va="center", fontsize=19,
                weight="bold", color="#1a5276", zorder=5)
        lx, ly = polar(ang[k], 1.30)
        ax.text(lx, ly, f"k={k}", ha="center", va="center", fontsize=9.6,
                color="0.42", zorder=5)
    # хорда ×2 (dlog₁₀(2) = 2) — параллель «×2 = +2»
    s, e = polar(ang[0], 0.60), polar(ang[2], 0.60)
    ax.add_patch(FancyArrowPatch(s, e, connectionstyle="arc3,rad=0.30", arrowstyle="-|>",
                                 mutation_scale=17, lw=2.6, color="#d62728", zorder=3))
    ax.text(0.20, 0.62, "×2 = +dlog₁₀(2) = +2", fontsize=11.0, weight="bold", color="#d62728",
            ha="center", va="center", zorder=8,
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#d62728", lw=0.9))
    ax.text(0, -1.44,
            "6 шагов возвращают точно (10⁶ ≡ 1 mod 7);\n"
            "позиция элемента = dlog₁₀ — «сдвиг» по кругу из 6 шагов",
            ha="center", va="center", fontsize=11.0, color="0.22", linespacing=1.35)


def build_figure_music(mus, dd7) -> plt.Figure:
    fig = plt.figure(figsize=(22.0, 13.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.86, 1.04], width_ratios=[1, 1],
                          left=0.025, right=0.985, top=0.905, bottom=0.095,
                          hspace=0.17, wspace=0.05)
    fig.suptitle("МУЗЫКАЛЬНЫЙ МОСТ: «УМНОЖЕНИЕ ↔ СДВИГ» ЧЕРЕЗ ЛОГАРИФМ", fontsize=23,
                 weight="bold", y=0.975)
    fig.text(0.5, 0.940,
             "12-TET: n = 12·log₂(f/f₀) — полутоны складываются;  dlog₁₀: (Z/p)* → Z/(p−1) — "
             "показатели складываются; ×(3/2) и ×10 — оба суть сдвиг в лог-координате",
             ha="center", va="center", fontsize=14, color="0.25")
    mus12 = dict(mus)
    mus12["notes12"] = ["C♯", "D", "D♯", "E", "F", "F♯", "G", "G♯", "A", "A♯", "B"]
    draw_music_a(fig.add_subplot(gs[0, :]), mus12)
    draw_fifth_circle(fig.add_subplot(gs[1, 0]), mus)
    draw_z7_circle(fig.add_subplot(gs[1, 1]), dd7)
    fig.text(0.5, 0.052,
             "В обоих мирах геометрическая прогрессия шага — это арифметическая прогрессия логарифмов: "
             "f ×(3/2) = +log₂(3/2) ≈ +0.585 (mod 1 октава);  n ×10 = +1 (mod 6).",
             ha="center", va="center", fontsize=13.5, color="0.20")
    fig.text(0.5, 0.022,
             "Разница: конечный мир замыкается точно (10⁶ ≡ 1 mod 7), музыкальный — с точностью до "
             "коммы (12·log₂(3/2) − 7 = 23.46 ¢ ≈ 0.0196 окт).",
             ha="center", va="center", fontsize=13.5, color="0.20")
    return fig


# ------------------------------------------------------------------ meta
def write_meta(cycles, rows, mus, pngs, sizes) -> Path:
    L: list[str] = []
    A = L.append
    A("VIS16_META — числа к трём листам VIS16 (циклы p=17/19; большая карта dlog; музыкальный мост)")
    A(f"генератор: ath/research/vis16_extra.py | python {sys.version.split()[0]} | "
      f"numpy {np.__version__} | matplotlib {matplotlib.__version__} | mpmath {mp.__version__}")
    A(f"прогон: {time.strftime('%Y-%m-%d %H:%M:%S')} | dpi = 150")
    for name, (px, sz) in sizes.items():
        A(f"PNG: ath/docs/final/wnw/visuals/{name} — {px[0]}×{px[1]} px, {sz} bytes")
    A("все числа — из прогона скрипта (ассерты по ходу); отчёт: vis16_report.md")
    A("")
    A("=" * 78)
    A("[1] ЦИКЛЫ p = 17 И p = 19 (vis16_cycles_17_19.png)")
    A("=" * 78)
    for dd in (cycles["p17"], cycles["p19"]):
        p, T = dd["p"], dd["T"]
        A(f"простые p = {p}: 1/{p} = 0.({dd['per']}) — период T = {T} цифр")
        A(f"  ord_{p}(10) = {T} = p − 1 ⇒ 10 — первообразный корень, полный рептенд")
        A(f"  dlog_10(n), n = 2..5: " + ", ".join(f"{n}→{dd['dlog'][n]}" for n in (2, 3, 4, 5)))
        A(f"  полный перебор n = 1..{p - 1}: все {dd['checked']} произведений (1/{p})·n — "
          f"циклические сдвиги на dlog_10(n)")
        A("  позиция j | цифра d(j) | r(j) = 10^j mod p")
        A("  " + " | ".join(f"{j}: {dd['per'][j]}, r={dd['res'][j]}" for j in range(T)))
        A("")
    A("=" * 78)
    A("[2] БОЛЬШАЯ КАРТА dlog (vis16_dlog_big.png): простые p = 7..97")
    A("=" * 78)
    A("  строки отсортированы по p; столбцы n = 1..p−1 сжаты в [0,1] (ранг n/(p−1));")
    A("  цвет клетки = dlog_10(n)/(p−1) ∈ [0,1]; серое — n вне орбиты шага ×10.")
    A("  p | T = ord_p(10) | T/(p−1) | full reptend | максимальный цвет T/(p−1)")
    full = []
    for r in rows:
        p, T = r["p"], r["T"]
        if r["full"]:
            full.append(p)
        A(f"  {p:2d} | {T:2d} | {T}/{p - 1} = {T / (p - 1):.3f} | "
          f"{'ДА' if r['full'] else 'нет'} | {T / (p - 1):.3f}")
    A(f"  full reptend в 7..97: {len(full)} из {len(rows)} — {', '.join(map(str, full))}")
    A("  наблюдение: у каждой полной строки цвет(n=p−1) = ½ (10^{(p−1)/2} ≡ −1), и вся строка")
    A("  зеркальна: цвет(p−n) = цвет(n) + ½ (mod 1) — проверено полным перебором для всех 9 строк.")
    A("  у частичных строк с чётным T отражение работает внутри подгруппы: dlog(−n) = dlog(n)+T/2;")
    A("  у строк с нечётным T элемент −1 вообще не лежит в орбите.")
    A("")
    A("=" * 78)
    A("[3] МУЗЫКАЛЬНЫЙ МОСТ (vis16_music_interval.png)")
    A("=" * 78)
    A(f"  log2(3/2) = {mus['x']:.9f} окт = {1200 * mus['x']:.3f} ¢ (чистая квинта)")
    A(f"  квинта 12-TET = 7/12 = {mus['et5']:.9f} окт = 700.000 ¢")
    A(f"  Δ (чистая − 12-TET) = {mus['delta_cents']:.3f} ¢ = {mus['delta_cents'] / 1200:.6f} окт")
    A(f"  комма (12 квинт − 7 октав) = 12·log2(3/2) − 7 = {mus['comma_oct']:.6f} окт "
      f"= {mus['comma_cents']:.3f} ¢; проверка через 3^12/2^19 = 531441/524288 — ок")
    A(f"  полутон 12-TET: 2^(1/12) = {mus['semitone']:.9f}; 220·2^(12/12) = 440.0 Гц — ок")
    A("  k | нота | позиция 12-TET (7k/12 mod 1) | позиция квинт (k·log2(3/2) mod 1) | Δ, ¢")
    for k in range(12):
        A(f"  {k:2d} | {mus['notes'][k]:2s} | {mus['et_pos'][k]:.5f} | {mus['chain'][k]:.5f} | "
          f"{1200 * mus['dev'][k]:.2f}")
    A("  круг (Z/7)*: 10^k mod 7 = 1, 3, 2, 6, 4, 5; ×10 = +1 к dlog (mod 6), замыкание точное;")
    A("  круг квинт: ×(3/2) = +0.58496 к log2 (mod 1), замыкание с точностью до коммы.")
    A("  параллель: и там и там «умножение = сдвиг» в логарифмической координате.")
    path = OUTDIR / "vis16_meta.txt"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[meta] {path} ({path.stat().st_size} bytes)")
    return path


# ------------------------------------------------------------------ main
def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS16 ->", OUTDIR)
    print("python", sys.version.split()[0], "| numpy", np.__version__,
          "| matplotlib", matplotlib.__version__, "| mpmath", mp.__version__)
    print("=" * 78)

    p17 = build_cycles_data(17, "0588235294117647", {1: 0, 2: 10, 3: 11, 4: 4, 5: 7})
    p19 = build_cycles_data(19, "052631578947368421", {1: 0, 2: 17, 3: 5, 4: 16, 5: 2})
    cycles = dict(p17=p17, p19=p19)
    print("[cyc] p=17 dlog(2..5):", {n: p17['dlog'][n] for n in (2, 3, 4, 5)})
    print("[cyc] p=19 dlog(2..5):", {n: p19['dlog'][n] for n in (2, 3, 4, 5)})

    rows = build_prime_rows(7, 97)
    full = [r["p"] for r in rows if r["full"]]
    print("[map] простых 7..97:", len(rows), "| full reptend:", len(full), full)

    mus = build_music()
    print(f"[mus] log2(3/2) = {mus['x']:.9f} | Δ = {mus['delta_cents']:.3f} ¢ | "
          f"комма = {mus['comma_cents']:.3f} ¢")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    sizes = {}

    fig = build_figure_cycles(cycles)
    png1 = OUTDIR / "vis16_cycles_17_19.png"
    fig.savefig(png1, dpi=150)
    sizes[png1.name] = (tuple(int(round(v)) for v in fig.get_size_inches() * 150),
                        png1.stat().st_size)
    plt.close(fig)
    print("[save]", png1.name, png1.stat().st_size, "bytes")

    fig = build_figure_dlog_map(rows)
    png2 = OUTDIR / "vis16_dlog_big.png"
    fig.savefig(png2, dpi=150)
    sizes[png2.name] = (tuple(int(round(v)) for v in fig.get_size_inches() * 150),
                        png2.stat().st_size)
    plt.close(fig)
    print("[save]", png2.name, png2.stat().st_size, "bytes")

    fig = build_figure_music(mus, p17)
    png3 = OUTDIR / "vis16_music_interval.png"
    fig.savefig(png3, dpi=150)
    sizes[png3.name] = (tuple(int(round(v)) for v in fig.get_size_inches() * 150),
                        png3.stat().st_size)
    plt.close(fig)
    print("[save]", png3.name, png3.stat().st_size, "bytes")

    write_meta(cycles, rows, mus, [png1, png2, png3], sizes)
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
