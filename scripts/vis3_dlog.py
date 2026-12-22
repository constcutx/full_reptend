#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS3 — визуальный лист «ДИСКРЕТНЫЕ ЛОГАРИФМЫ 142857» (одна фигура, 5 панелей, dpi 150).

Панели:
  (а) степени 10^j mod 7 (j = 0..5) — столбики 1, 3, 2, 6, 4, 5;
  (б) таблица dlog_10(n) mod 6 для n = 1..6: 0, 2, 1, 4, 5, 3 —
      сдвиг влево строки 142857 при ×n + позиция «бегущей единицы»;
  (в) круг 6 позиций цифр 142857, цветные стрелки 0 → dlog(n), n = 2..6;
  (г) строки 142857·n (n = 1..6), подсветка клетки цифры «1», подпись k = dlog(n);
  (д) мини-таблицы p = 17 и p = 19: dlog_10(n) mod (p−1) для n = 1..6,
      полный перебор сдвигов, первообразность 10 (оба — полные рептенды).

Выход: ath/docs/final/wnw/visuals/vis3_dlog7.png
Числа: ath/docs/final/wnw/visuals/vis3_meta.txt
Запуск: python3.14 ath/research/vis3_dlog.py

Ключевые ассерты прогона:
  10^{dlog(n)} ≡ n (mod 7) для n = 1..6;
  dlog(n) = сдвиг влево: 142857·n == cyc_left("142857", dlog(n));
  позиция цифры «1» в 142857·n == (−dlog(n)) mod 6;
  ord_17(10) = 16 = 17−1 и ord_19(10) = 18 = 19−1 (оба — полные рептенды);
  для p = 17, 19: полный перебор n = 1..p−1 — все произведения суть циклические сдвиги.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.patches import Circle as MplCircle
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent                     # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"  # ath/docs/final/wnw/visuals

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 13,
    "mathtext.fontset": "dejavusans",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})

# палитра цифр 142857 (одна и та же на всех панелях)
DIG = {"1": "#3b6fb6", "4": "#c0392b", "2": "#218c5a",
       "8": "#6a4c93", "5": "#0e7c86", "7": "#b5179e"}
# цвета стрелок ×n (панель в)
ARR_N = {2: "#1f77b4", 3: "#ff7f0e", 4: "#2ca02c", 5: "#d62728", 6: "#9467bd"}

SUPD = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
SUBD = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def sup(k) -> str:
    return str(k).translate(SUPD)


def sub(k) -> str:
    return str(k).translate(SUBD)


def tint(hexc: str, f: float = 0.80):
    """Светлый фон клетки: смесь цвета с белым (f — доля цвета)."""
    r, g, b = mcolors.to_rgb(hexc)
    return (1 - (1 - r) * f, 1 - (1 - g) * f, 1 - (1 - b) * f)


def cyc_left(s: str, k: int) -> str:
    """Циклический сдвиг строки влево на k."""
    k %= len(s)
    return s[k:] + s[:k]


def period_digits(p: int) -> str:
    """Цифры периода десятичной записи 1/p (деление в столбик)."""
    ds, seen, r = [], {}, 1 % p
    while r not in seen:
        seen[r] = len(ds)
        r *= 10
        ds.append(str(r // p))
        r %= p
    return "".join(ds[seen[r]:])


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
    """Порядок a по модулю p."""
    d = p - 1
    for f in factorize(p - 1):
        while d % f == 0 and pow(a, d // f, p) == 1:
            d //= f
    return d


def dlog_table(p: int) -> tuple[int, dict[int, int]]:
    """T = ord_p(10) и таблица дискретных логарифмов r → k (10^k ≡ r mod p)."""
    T = mult_order(10, p)
    d, x = {}, 1
    for k in range(T):
        d.setdefault(x, k)
        x = x * 10 % p
    assert x == 1 and len(d) == T, (p, T, len(d))
    for n in range(1, p):
        assert pow(10, d[n], p) == n, (p, n, d[n])
    return T, d


# ------------------------------------------------------------------ данные прогона
def build_data() -> dict:
    # --- p = 7 -------------------------------------------------------------
    T7, d7 = dlog_table(7)
    assert T7 == 6
    pw7 = [pow(10, j, 7) for j in range(6)]
    assert pw7 == [1, 3, 2, 6, 4, 5], pw7
    P7 = period_digits(7)
    assert P7 == "142857", P7
    assert (10 ** 6 - 1) % 7 == 0 and 10 ** 6 - 1 == 7 * 142857
    rows7 = []
    for n in range(1, 7):
        k = d7[n]
        prod = str(int(P7) * n)
        assert prod == cyc_left(P7, k), (n, k, prod)
        assert pow(10, k, 7) == n
        pos1 = prod.index("1")
        assert pos1 == (-k) % 6, (n, k, pos1)
        rows7.append(dict(n=n, k=k, prod=prod, pos1=pos1))
    assert [r["k"] for r in rows7] == [0, 2, 1, 4, 5, 3]
    assert [r["pos1"] for r in rows7] == [0, 4, 5, 2, 1, 3]
    d7full = {n: d7[n] for n in range(1, 7)}

    # --- p = 17, 19 (полные рептенды?) -------------------------------------
    def build_p(p: int, t_digits: int, expected_period: str) -> dict:
        T, d = dlog_table(p)
        per = period_digits(p)
        assert per == expected_period, (p, per)
        assert T == p - 1, (p, T)              # 10 — первообразный корень
        L = int(per)
        ok = 0
        for n in range(1, p):
            k = d[n]
            prod = str(L * n).zfill(len(per))
            assert prod == cyc_left(per, k), (p, n, k, prod)
            assert pow(10, k, p) == n
            ok += 1
        assert ok == p - 1
        return dict(p=p, T=T, period=per, L=L,
                    dlog={n: d[n] for n in range(1, 7)},
                    rows=[dict(n=n, k=d[n], prod=str(L * n).zfill(len(per)))
                          for n in range(1, 7)],
                    cycle_ok=ok,
                    ones=per.count("1"),
                    ones_pos=[i for i, ch in enumerate(per) if ch == "1"])

    p17 = build_p(17, 16, "0588235294117647")
    p19 = build_p(19, 18, "052631578947368421")
    assert p17["dlog"] == {1: 0, 2: 10, 3: 11, 4: 4, 5: 7, 6: 5}, p17["dlog"]
    assert p19["dlog"] == {1: 0, 2: 17, 3: 5, 4: 16, 5: 2, 6: 4}, p19["dlog"]
    assert p17["ones"] == 2 and p19["ones"] == 2

    return dict(p7=dict(T=T7, period=P7, L=int(P7), pw=pw7, dlog=d7full, rows=rows7),
                p17=p17, p19=p19)


# ------------------------------------------------------------------ примитивы рисования
def cell(ax, x, y, ch, fc, tc, w=0.62, h=0.62, fs=16.0, lw=1.2,
         ec="white", z=3, weight="bold", family=None):
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, facecolor=fc,
                           edgecolor=ec, lw=lw, zorder=z))
    ax.text(x, y, ch, ha="center", va="center", fontsize=fs, weight=weight,
            color=tc, zorder=z + 1, family=family)


def mono_start(ax, xs, y, s, fs=15.0):
    """Моноширинная строка с подсветкой первого символа («старт чтения»)."""
    ax.annotate(s[0], xy=(xs, y), xytext=(0, 0), textcoords="offset points",
                ha="left", va="center", fontsize=fs, family="DejaVu Sans Mono",
                color="#c0392b", weight="bold", zorder=6,
                bbox=dict(boxstyle="round,pad=0.08", fc="#fdecea", ec="#c0392b", lw=1.0))
    ax.annotate(s[1:], xy=(xs, y), xytext=(fs * 0.602 + 1.4, 0), textcoords="offset points",
                ha="left", va="center", fontsize=fs, family="DejaVu Sans Mono",
                color="#222222", zorder=5)


# ------------------------------------------------------------------ панель (а)
def panel_a(ax, dd) -> None:
    ax.axis("off")
    ax.set_xlim(0, 7.6)
    ax.set_ylim(0, 5.4)
    ax.set_title("(а) Степени 10^j по модулю 7", fontsize=17, pad=10)
    xs = [1.62 + 1.03 * j for j in range(6)]
    for j, x in enumerate(xs):
        ax.text(x, 4.95, f"j = {j}", ha="center", va="center",
                fontsize=13.5, weight="bold", color="0.35")
    for s, x in zip([1, 10, 100, 1000, 10000, 100000], xs):
        cell(ax, x, 3.95, str(s), "#f4f4f4", "0.30", w=0.94, h=0.70, fs=13,
             weight="normal", ec="0.85", family="DejaVu Sans Mono")
    ax.text(1.06, 3.95, "10^j", ha="right", va="center", fontsize=14, color="0.3")
    for s, x in zip(dd["pw"], xs):
        cell(ax, x, 2.72, str(s), "#dbe7f5", "#123a63", w=0.94, h=0.95, fs=26)
    ax.text(1.06, 2.72, "10^j mod 7", ha="right", va="center", fontsize=14, color="0.3")
    notes = [
        "10⁶ = 7 · 142857 + 1 ⇒ 10⁶ ≡ 1 (mod 7);",
        "ord₇(10) = 6 — степени замыкаются в цикл.",
        "цифра периода на позиции j: d(j) = ⌊10·r(j)/7⌋,",
        "где r(j) = 10^j mod 7 ⇒ получается 1, 4, 2, 8, 5, 7",
        "(строка 142857; панели в, г).",
        "остатки 1…6 — по одному разу; (б) — обращение (а).",
    ]
    for i, s in enumerate(notes):
        ax.text(0.06, 1.62 - 0.30 * i, s, ha="left", va="center",
                fontsize=12.5, color="0.2")


# ------------------------------------------------------------------ панель (б)
def panel_b(ax, dd) -> None:
    ax.axis("off")
    ax.set_xlim(0, 7.6)
    ax.set_ylim(0, 5.4)
    ax.set_title("(б) Дискретные логарифмы dlog₁₀(n) mod 6", fontsize=17, pad=10)
    xs = [1.62 + 1.03 * j for j in range(6)]
    for n, x in enumerate(xs, start=1):
        ax.text(x, 4.95, f"n = {n}", ha="center", va="center",
                fontsize=13.5, weight="bold", color="0.35")
    for n, x in zip(range(1, 7), xs):
        cell(ax, x, 3.95, str(dd["dlog"][n]), "#efdcf5", "#5b2c6f", w=0.94, h=0.95, fs=26)
    ax.text(1.06, 3.95, "dlog₁₀(n)", ha="right", va="center", fontsize=14, color="0.3")
    for n, x in zip(range(1, 7), xs):
        cell(ax, x, 2.88, str((-dd["dlog"][n]) % 6), "#fdebd0", "#8a4b08",
             w=0.94, h=0.85, fs=21)
    ax.text(1.06, 2.88, "поз. «1»", ha="right", va="center", fontsize=13.5, color="0.3")
    ax.text(1.06, 2.50, "= 6 − dlog", ha="right", va="center", fontsize=11.5, color="0.45")
    notes = [
        "dlog₁₀(n) = сдвиг влево: 142857·n — та же строка,",
        "прочитанная с позиции dlog(n) (панель в).",
        "цифра «1» уезжает на позицию (−dlog(n)) mod 6:",
        "0, 4, 5, 2, 1, 3 для n = 1…6.",
        "проверка: 10^dlog(n) ≡ n (mod 7) — все шесть ок.",
    ]
    for i, s in enumerate(notes):
        ax.text(0.06, 1.72 - 0.30 * i, s, ha="left", va="center",
                fontsize=12.5, color="0.2")


# ------------------------------------------------------------------ панель (в)
def panel_c(ax, dd) -> None:
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.95, 1.95)
    ax.set_ylim(-2.68, 1.85)
    ax.set_title("(в) Круг 142857 и стрелки 0 → dlog₁₀(n)", fontsize=17, pad=10)

    def pon(ang_deg: float, r: float):
        a = np.radians(ang_deg)
        return r * np.cos(a), r * np.sin(a)

    ang = [90 - 60 * j for j in range(6)]
    ax.add_patch(MplCircle((0, 0), 1.0, fill=False, ec="0.85", lw=2.0, zorder=1))
    digits = "142857"
    for j, a in enumerate(ang):
        x, y = pon(a, 1.0)
        ch = digits[j]
        ax.add_patch(MplCircle((x, y), 0.235, facecolor=tint(DIG[ch]),
                               edgecolor="white", lw=1.6, zorder=4))
        ax.text(x, y, ch, ha="center", va="center", fontsize=22,
                weight="bold", color=DIG[ch], zorder=5)
        lx, ly = pon(a, 1.30)
        ax.text(lx, ly, f"поз. {j}", ha="center", va="center",
                fontsize=12.5, color="0.35", zorder=5)

    rads = {2: 0.22, 3: 0.30, 4: -0.22, 5: -0.30, 6: 0.0}
    for n in (2, 3, 4, 5, 6):
        k = dd["dlog"][n]
        s, e = pon(ang[0], 0.70), pon(ang[k], 0.70)
        ax.add_patch(FancyArrowPatch(s, e, connectionstyle=f"arc3,rad={rads[n]}",
                                     arrowstyle="-|>", mutation_scale=26, lw=3.0,
                                     color=ARR_N[n], alpha=0.92, zorder=3))
    lab = {2: (0.56, 0.26), 3: (0.34, 0.54), 4: (-0.56, 0.26),
           5: (-0.34, 0.54), 6: (0.15, -0.08)}
    for n, (lx, ly) in lab.items():
        ax.text(lx, ly, f"×{n}", fontsize=16, weight="bold",
                color=ARR_N[n], ha="center", va="center", zorder=7,
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.78))

    mapping = ", ".join(f"×{n}→{dd['dlog'][n]}" for n in (2, 3, 4, 5, 6))
    caps = [
        "стрелка из поз. 0 (цифра «1») в позицию k:",
        "×n — сдвиг влево на k = dlog₁₀(n) (см. б).",
        "первая цифра 142857·n — цифра в позиции k;",
        "обход по часовой: 1 4 2 8 5 7 = 142857.",
        f"цвет: {mapping}.",
    ]
    for i, s in enumerate(caps):
        ax.text(0.0, -1.55 - 0.25 * i, s, ha="center", va="center",
                fontsize=12.5, color="0.2")


# ------------------------------------------------------------------ панель (г)
def panel_d(ax, dd) -> None:
    rows = dd["rows"]
    ax.axis("off")
    ax.set_xlim(0, 14.5)
    ax.set_ylim(0, 8.9)
    ax.set_title("(г) Строки 142857 · n: подсвечена клетка цифры «1», сдвиг k = dlog₁₀(n)",
                 fontsize=17, pad=10)
    xs = [1.6 + 1.25 * j for j in range(6)]
    ys = [7.1 - 0.97 * i for i in range(6)]
    ax.text(0.45, 8.15, "n", ha="center", va="center", fontsize=14,
            weight="bold", color="0.35")
    ax.text(0.97, 8.15, "поз.", ha="right", va="center", fontsize=13, color="0.35")
    for j, x in enumerate(xs):
        ax.text(x, 8.15, str(j), ha="center", va="center", fontsize=13.5,
                weight="bold", color="0.35")
    ax.text(9.15, 8.15, "k = dlog₁₀(n)", ha="center", va="center",
            fontsize=14, weight="bold", color="0.35")
    ax.text(10.75, 8.15, "поз. «1»", ha="center", va="center",
            fontsize=14, weight="bold", color="0.35")
    ax.text(11.55, 8.15, "проверка", ha="left", va="center",
            fontsize=14, weight="bold", color="0.35")
    ax.text(13.80, 7.90, "цвет = цифра", ha="center", va="center",
            fontsize=12, color="0.35")
    for i, r in enumerate(rows):
        y = ys[i]
        ax.text(0.45, y, f"×{r['n']}", ha="center", va="center",
                fontsize=21, weight="bold", color="0.15")
        for j, ch in enumerate(r["prod"]):
            is_one = (ch == "1")
            cell(ax, xs[j], y, ch, tint(DIG[ch]), DIG[ch], w=1.15, h=0.82, fs=30,
                 ec="#111111" if is_one else "white", lw=3.4 if is_one else 1.4, z=3)
        ax.text(9.15, y, str(r["k"]), ha="center", va="center",
                fontsize=22, weight="bold", color="#1a5276")
        ax.text(10.75, y, str(r["pos1"]), ha="center", va="center",
                fontsize=20, weight="bold", color="#b9770e")
        ax.text(11.55, y, f"10{sup(r['k'])} ≡ {r['n']} (mod 7)", ha="left", va="center",
                fontsize=13, family="DejaVu Sans Mono", color="0.25")
    for i, ch in enumerate("142857"):
        cell(ax, 13.80, 7.10 - 0.72 * i, ch, tint(DIG[ch]), DIG[ch],
             w=0.52, h=0.52, fs=16, z=3)
    ax.text(13.80, 2.60, "палитра\nодинакова\nво всех строках", ha="center", va="center",
            fontsize=11.5, color="0.4", linespacing=1.3)
    notes = [
        "каждая строка — те же цифры 1 4 2 8 5 7, прочитанные по кругу с позиции k (сдвиг влево на k);",
        "цифра «1» при ×n съезжает на позицию 6 − k (mod 6): 0 → 4 → 5 → 2 → 1 → 3 для n = 1…6;",
        "проверка 10^k ≡ n (mod 7) — справа; равенство 142857·n — точное (не по модулю); k и поз. «1» — из прогона.",
    ]
    for i, s in enumerate(notes):
        ax.text(0.35, 1.55 - 0.50 * i, s, ha="left", va="center",
                fontsize=13.2, color="0.2")


# ------------------------------------------------------------------ панель (д)
def draw_p_block(ax, x0: float, dd) -> None:
    p, T, per = dd["p"], dd["T"], dd["period"]
    ax.text(x0 + 0.02, 11.00, f"p = {p}:  1/{p} = 0.({per}) — период T = {T} цифр",
            ha="left", va="center", fontsize=15.5, weight="bold", color="#111111")
    ax.text(x0 + 0.02, 10.35,
            f"ord{sub(p)}(10) = {T} = p − 1 ⇒ 10 — первообразный корень, полный рептенд ✓",
            ha="left", va="center", fontsize=12.5, color="#14512b")
    hy = 9.70
    ax.text(x0 + 0.045, hy, "n", ha="center", va="center", fontsize=13,
            weight="bold", color="0.35")
    ax.text(x0 + 0.115, hy, f"dlog₁₀(n) mod {T}", ha="center", va="center",
            fontsize=12.5, weight="bold", color="0.35")
    ax.text(x0 + 0.30, hy, "проверка", ha="center", va="center",
            fontsize=12.5, weight="bold", color="0.35")
    ax.text(x0 + 0.44, hy, f"строка (1/{p}) · n — сдвиг влево на k", ha="left",
            va="center", fontsize=12.5, weight="bold", color="0.35")
    for i, r in enumerate(dd["rows"]):
        y = 8.90 - 0.78 * i
        if i % 2 == 1:
            ax.add_patch(Rectangle((x0 + 0.005, y - 0.31), 0.99, 0.62,
                                   facecolor="#f7f7f7", edgecolor="none", zorder=0))
        ax.text(x0 + 0.045, y, str(r["n"]), ha="center", va="center",
                fontsize=15, weight="bold", color="#111111")
        ax.text(x0 + 0.115, y, str(r["k"]), ha="center", va="center",
                fontsize=17, weight="bold", color="#1a5276")
        ax.text(x0 + 0.30, y, f"10{sup(r['k'])} ≡ {r['n']} (mod {p})", ha="center",
                va="center", fontsize=11.5, family="DejaVu Sans Mono", color="0.25")
        mono_start(ax, x0 + 0.44, y, r["prod"], fs=15)


def panel_e(ax, data) -> None:
    ax.axis("off")
    ax.set_xlim(0, 2)
    ax.set_ylim(0, 11.4)
    ax.set_title("(д) Мини-таблицы p = 17 и p = 19: период длиннее (16 и 18 цифр), сдвиг тот же",
                 fontsize=17, pad=10)
    draw_p_block(ax, 0.0, data["p17"])
    draw_p_block(ax, 1.0, data["p19"])
    ax.plot([1.0, 1.0], [1.6, 11.2], color="0.88", lw=1.2, zorder=0)
    p17, p19 = data["p17"], data["p19"]
    foot = [
        "у p = 17 и p = 19 период 1/p длиннее (16 и 18 цифр против 6 у p = 7), но оба — тоже",
        "полные рептенды: 10 — первообразный корень, и ×n снова даёт чистый циклический сдвиг",
        "на k = dlog₁₀(n) mod (p−1). Сплошной перебор: p = 17 — сошлись все 16 сдвигов (n = 1…16),",
        f"p = 19 — все 18 сдвигов (n = 1…18). Отличие: «бегущая» цифра «1» одна только в периоде 1/7 —",
        f"в периодах 1/17 и 1/19 единиц по две (поз. {p17['ones_pos']} и {p19['ones_pos']}).",
    ]
    for i, s in enumerate(foot):
        ax.text(1.0, 3.30 - 0.52 * i, s, ha="center", va="center",
                fontsize=12.5, color="0.2")


# ------------------------------------------------------------------ сборка фигуры
def build_figure(data) -> plt.Figure:
    fig = plt.figure(figsize=(19.2, 22.5))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.06, 0.92, 0.99],
                          width_ratios=[1.0, 1.0, 1.04],
                          left=0.025, right=0.975, top=0.925, bottom=0.03,
                          hspace=0.20, wspace=0.10)
    fig.suptitle("ДИСКРЕТНЫЕ ЛОГАРИФМЫ 142857", fontsize=25, weight="bold", y=0.982)
    fig.text(0.5, 0.958,
             "142857 = (10⁶ − 1)/7 — циклическое число: умножение на n переставляет его цифры по кругу; "
             "величина сдвига = dlog₁₀(n) mod 6",
             ha="center", va="center", fontsize=15, color="0.25")
    panel_a(fig.add_subplot(gs[0, 0]), data["p7"])
    panel_b(fig.add_subplot(gs[0, 1]), data["p7"])
    panel_c(fig.add_subplot(gs[0, 2]), data["p7"])
    panel_d(fig.add_subplot(gs[1, :]), data["p7"])
    panel_e(fig.add_subplot(gs[2, :]), data)
    return fig


# ------------------------------------------------------------------ meta
def write_meta(data, png: Path, px: tuple[int, int]) -> Path:
    p7, p17, p19 = data["p7"], data["p17"], data["p19"]
    L: list[str] = []
    A = L.append
    A("VIS3_META — числа к листу «ДИСКРЕТНЫЕ ЛОГАРИФМЫ 142857» (VIS3)")
    A(f"генератор: ath/research/vis3_dlog.py | python {sys.version.split()[0]} | "
      f"numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    A(f"прогон: {time.strftime('%Y-%m-%d %H:%M:%S')} | dpi = 150")
    try:
        rel = png.relative_to(HERE.parent.parent)
    except ValueError:
        rel = png
    A(f"PNG: {rel} — {px[0]}×{px[1]} px, {png.stat().st_size} bytes")
    A("все числа — из прогона скрипта (ассерты ниже по ходу); отчёт: vis3_report.md")
    A("")
    A("=" * 78)
    A("[А] СТЕПЕНИ 10^j mod 7 (j = 0…5)")
    A("=" * 78)
    A("  j:           0      1      2      3       4       5")
    A("  10^j:        1      10     100    1000    10000   100000")
    A("  10^j mod 7:  " + "      ".join(str(v) for v in p7["pw"]))
    A("  10^6 = 1000000 = 7·142857 + 1 ⇒ 10^6 ≡ 1 (mod 7); ord_7(10) = 6")
    A("  цифра периода 1/7 на позиции j: d(j) = floor(10·r(j)/7), r(j) = 10^j mod 7 ⇒ 1,4,2,8,5,7")
    A("")
    A("=" * 78)
    A("[Б] ДИСКРЕТНЫЕ ЛОГАРИФМЫ ПО ОСНОВАНИЮ 10 (mod 7)")
    A("=" * 78)
    A("  n:           1  2  3  4  5  6")
    A("  dlog_10(n):  " + "  ".join(str(p7["dlog"][n]) for n in range(1, 7)))
    A("  позиция «1» в 142857·n:  " + "  ".join(str((-p7["dlog"][n]) % 6) for n in range(1, 7)) +
      "   (= (−dlog) mod 6)")
    A("  проверка 10^{dlog(n)} ≡ n (mod 7): выполняется для всех n = 1…6")
    A("")
    A("=" * 78)
    A("[В,Г] СДВИГИ ПРИ УМНОЖЕНИИ 142857 · n — ПОДТВЕРЖДЕНИЕ")
    A("=" * 78)
    A("  n | 142857·n | сдвиг влево k = dlog(n) | поз. «1» | 10^k mod 7")
    for r in p7["rows"]:
        A(f"  {r['n']} | {r['prod']} | {r['k']} | {r['pos1']} | {pow(10, r['k'], 7)}")
    A("  итог: сдвиги {1: 0, 2: 2, 3: 1, 4: 4, 5: 5, 6: 3} — подтверждено полным равенством строк")
    A("")
    for dd in (p17, p19):
        p, T = dd["p"], dd["T"]
        A("=" * 78)
        A(f"[Д] p = {p}: 1/{p} = 0.({dd['period']}) — период T = {T} цифр")
        A("=" * 78)
        A(f"  ord_{p}(10) = {T} = p − 1 ⇒ 10 — первообразный корень, полный рептенд (full reptend) ✓")
        A(f"  цифра «1» в периоде: {dd['ones']} шт., позиции {dd['ones_pos']} "
          f"(у p = 7 единица одна — «бегущая») ")
        A("  n | dlog_10(n) mod %d | 10^k mod %d | строка (1/%d)·n" % (T, p, p))
        for r in dd["rows"]:
            A(f"  {r['n']} | {r['k']:2d} | {pow(10, r['k'], p)} | {r['prod']}")
        A(f"  сплошной перебор n = 1…{p - 1}: все {dd['cycle_ok']} произведений — циклические сдвиги; "
          f"10^{{dlog(n)}} ≡ n (mod {p})")
        A("")
    A("=" * 78)
    A("[ПРОВЕРКИ]")
    A("=" * 78)
    A("  10^{dlog(n)} ≡ n (mod 7) для n = 1…6 — ок (ассерты прогона)")
    A("  142857·n == cyc_left('142857', dlog(n)) для n = 1…6 — ок")
    A("  позиция «1» == (−dlog(n)) mod 6 — ок")
    A("  p = 17: 16/16 сдвигов, ord = 16; p = 19: 18/18 сдвигов, ord = 18 — ок")
    path = OUTDIR / "vis3_meta.txt"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[meta] {path} ({path.stat().st_size} bytes)")
    return path


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS3 ->", OUTDIR)
    print("python", sys.version.split()[0], "| numpy", np.__version__,
          "| matplotlib", matplotlib.__version__)
    print("=" * 78)
    data = build_data()
    print("[data] p=7  :", " ".join(f"{r['n']}->{r['k']}" for r in data["p7"]["rows"]),
          "| pos1:", [r["pos1"] for r in data["p7"]["rows"]])
    print("[data] p=17 :", data["p17"]["dlog"], "| T =", data["p17"]["T"],
          "| период", data["p17"]["period"])
    print("[data] p=19 :", data["p19"]["dlog"], "| T =", data["p19"]["T"],
          "| период", data["p19"]["period"])
    fig = build_figure(data)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    png = OUTDIR / "vis3_dlog7.png"
    fig.savefig(png, dpi=150)
    px = tuple(int(round(v)) for v in fig.get_size_inches() * 150)
    plt.close(fig)
    print(f"[save] {png.name}: {png.stat().st_size} bytes, {px[0]}×{px[1]} px")
    write_meta(data, png, px)
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
