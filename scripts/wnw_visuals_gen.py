#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VN-VIS — визуальные листы для совместного (человек + агент) визуального анализа.

Пять PNG-листов (крупные подписи, шрифты DejaVu, dpi = 150) + vis_meta.txt с числами.
Выход: ath/docs/final/wnw/visuals/

  1. vis_142857_doubling.png  — «пирамида удвоений» 142857 × 1…6 (все строки — циклические
                                сдвиги одних цифр; подцветка «бегущих» позиций) + врезка
                                14 → 28 → 56 → … → 57344 (числа удвоения).
  2. vis_gp_1p7.png           — сходящаяся геом. прогрессия S_k = Σ_{j≤k} 14·2^j/10^{2j+2},
                                k = 0…12; S_∞ = 14/98 = 1/7; q = 2/100 = 1/50; ошибка S_12.
  3. vis_spectra.png          — |X_k|, N = 64: пила / случайная перестановка / Chu / Лежандр χ (p = 61).
  4. vis_digits_heatmap.png   — цифры периодов 1/7, 1/13, 1/17, 1/19 (цвет = цифра; Миди).
  5. vis_circle_142857.png    — круг цифр 142857: поворот при ×2 (фактический сдвиг: 2 влево).

Запуск (интерпретатор проекта):   python3.10 ath/research/wnw_visuals_gen.py
Зависимости: numpy, matplotlib (>= 3.5). Скрипт печатает контрольные числа и пишет vis_meta.txt.
"""
from __future__ import annotations

import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.patches import Circle as MplCircle
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent                       # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals
SEED_RAND = 20260913 + 64                                     # фиксированный seed (как в wnw_figures.py)

# цвета цифр 142857 (устойчивые к ч/б печати, контрастные)
DIGIT_COLORS = {
    "1": "#4477AA",   # синий
    "4": "#EE6677",   # красный
    "2": "#228833",   # зелёный
    "8": "#CCBB44",   # жёлто-оливковый
    "5": "#66CCEE",   # голубой
    "7": "#AA3377",   # фиолетово-малиновый
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.5,
    "axes.titlesize": 15,
    "axes.labelsize": 13,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 11.5,
    "mathtext.fontset": "dejavusans",
    "axes.grid": True,
    "grid.alpha": 0.30,
    "grid.linestyle": ":",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})

SAVED: list[Path] = []


# ------------------------------------------------------------------ утилиты
def save(fig, name: str) -> Path:
    """Сохраняет фигуру в PNG (150 dpi) и возвращает путь."""
    OUTDIR.mkdir(parents=True, exist_ok=True)
    path = OUTDIR / name
    fig.savefig(path, dpi=150)
    plt.close(fig)
    SAVED.append(path)
    print(f"[save] {name}: {path.stat().st_size} bytes")
    return path


def _lum(hex_color: str) -> float:
    """Относительная яркость цвета (для выбора цвета текста)."""
    r = int(hex_color[1:3], 16) / 255.0
    g = int(hex_color[3:5], 16) / 255.0
    b = int(hex_color[5:7], 16) / 255.0
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def ink(hex_color: str) -> str:
    """Цвет текста поверх плашки заданного цвета."""
    return "black" if _lum(hex_color) > 0.55 else "white"


def period_digits(p: int) -> str:
    """Цифры периода десятичной записи 1/p (делением в столбик)."""
    ds: list[str] = []
    seen: dict[int, int] = {}
    r = 1 % p
    while r not in seen:
        seen[r] = len(ds)
        r *= 10
        ds.append(str(r // p))
        r %= p
    return "".join(ds[seen[r]:])


def legendre_chi(p: int) -> np.ndarray:
    """Символ Лежандра chi(n), n = 0..p-1 (chi(0) = 0, значения ±1)."""
    ch = np.zeros(p)
    for n in range(1, p):
        ch[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return ch


def sfm(A: np.ndarray) -> float:
    """Спектральная плоскостность (канон WN): GM/AM мощностей по k ≠ 0; нулевой бин ⇒ 0."""
    P = np.asarray(A, float) ** 2
    P = P[1:]
    if P.min() <= 0:
        return 0.0
    return float(np.exp(np.mean(np.log(P))) / np.mean(P))


def frac_dec(fr: Fraction, ndigits: int) -> str:
    """Точная десятичная запись дроби с ndigits знаками после точки (без округления)."""
    scaled = fr * 10 ** ndigits
    assert scaled.denominator == 1, fr
    s = str(scaled.numerator).zfill(ndigits + 1)
    return s[:-ndigits] + "." + s[-ndigits:]


# ==================================================================
# 1. «Пирамида удвоений» 142857
# ==================================================================
def vis_doubling() -> dict:
    base = "142857"
    rows = []
    for m in range(1, 7):
        s = str(int(base) * m)
        assert s in base + base, (m, s)
        rows.append({"m": m, "prod": s, "shift": (base + base).find(s)})

    # дискретные логарифмы: 10^j ≡ m (mod 7) — позиция, с которой стартует m/7
    dlog = {pow(10, j, 7): j for j in range(6)}
    assert all(dlog[r["m"]] == r["shift"] for r in rows)

    dbl = [14 * 2 ** k for k in range(13)]
    assert dbl[-1] == 57344
    assert Fraction(14, 100) / (1 - Fraction(2, 100)) == Fraction(1, 7)

    fig = plt.figure(figsize=(12.4, 9.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[6.2, 1.9], hspace=0.10,
                          left=0.035, right=0.975, top=0.925, bottom=0.02)
    ax = fig.add_subplot(gs[0])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.1, 9.2)
    ax.set_ylim(-0.45, 7.35)
    ax.set_title("«Пирамида удвоений» 142857: ×1 … ×6 — тот же круг цифр, сдвинутый по позициям",
                 fontsize=16.5, pad=12)

    # легенда цветов
    ax.text(-1.05, 6.80, "цвет = цифра\nэталона", fontsize=12.5, va="center", ha="left", color="0.25")
    for j, ch in enumerate(base):
        col = DIGIT_COLORS[ch]
        ax.add_patch(Rectangle((j + 0.03, 6.61), 0.94, 0.38, facecolor=col,
                               edgecolor="white", lw=1.0, zorder=2))
        ax.text(j + 0.5, 6.80, ch, ha="center", va="center", fontsize=15,
                weight="bold", color=ink(col), zorder=3)

    y0, dy = 6.00, 1.02
    for i, r in enumerate(rows):
        yc = y0 - i * dy
        for j, ch in enumerate(r["prod"]):
            col = DIGIT_COLORS[ch]
            ax.add_patch(Rectangle((j + 0.03, yc - 0.43), 0.94, 0.86, facecolor=col,
                                   edgecolor="white", lw=1.2, zorder=2))
            ax.text(j + 0.5, yc, ch, ha="center", va="center", fontsize=23,
                    weight="bold", color=ink(col), zorder=3)
            if ch == "1":                     # «бегущая единица» — чёрная рамка
                ax.add_patch(Rectangle((j + 0.03, yc - 0.43), 0.94, 0.86, fill=False,
                                       edgecolor="black", lw=3.2, zorder=4))
        ax.text(-0.30, yc, f"×{r['m']}", ha="right", va="center", fontsize=18, weight="bold")
        lab = ("= 142857 — эталон (сдвиг 0)" if r["shift"] == 0
               else f"= {r['prod']} — сдвиг влево на {r['shift']}")
        ax.text(6.30, yc, lab, ha="left", va="center", fontsize=14, color="0.15")

    positions_1 = [r["prod"].index("1") for r in rows]
    ax.text(-1.05, -0.08,
            "чёрная рамка — «бегущая» цифра 1 (её позиции: " +
            " → ".join(str(v) for v in positions_1) + ")",
            fontsize=13, va="center", color="0.1")
    ax.text(-1.05, -0.32,
            "×2: 142857 → 285714 = сдвиг строки влево на 2 (вправо на 4);   "
            "вправо на 1 = ×5 (714285)",
            fontsize=13, va="center", color="0.1")

    # ---- врезка: удвоение чисел
    axi = fig.add_subplot(gs[1])
    axi.axis("off")
    axi.set_xlim(0, 1)
    axi.set_ylim(0, 1)
    axi.text(0.0, 0.97, "врезка — пирамида удвоений (числа):", fontsize=14,
             weight="bold", va="top")
    axi.text(0.0, 0.72, "14 → 28 → 56 → 112 → 224 → 448 → 896 → 1792",
             fontsize=13.5, family="DejaVu Sans Mono", va="top")
    axi.text(0.0, 0.49, "→ 3584 → 7168 → 14336 → 28672 → 57344    (14·2^k, k = 0…12)",
             fontsize=13.5, family="DejaVu Sans Mono", va="top")
    axi.text(0.0, 0.24,
             "0.14 + 0.0028 + 0.000056 + 0.00000112 + … = 14/10² + 28/10⁴ + 56/10⁶ + … = 14/98 = 1/7",
             fontsize=13, va="center")
    axi.text(0.0, 0.02,
             "проверка ×2: 142857 × 2 = 285714 (сдвиг влево на 2);   вправо на 1 = ×5 (714285)",
             fontsize=13, va="bottom", color="0.15")

    save(fig, "vis_142857_doubling.png")
    print("[1] 142857:", [(r["m"], r["prod"], r["shift"]) for r in rows],
          "| dlog:", dlog, "| dbl[-1]:", dbl[-1])
    return {"rows": rows, "dlog": dlog, "dbl": dbl}


# ==================================================================
# 2. Сходящаяся GP: S_k → 1/7
# ==================================================================
def vis_gp() -> dict:
    t0 = Fraction(14, 100)
    q = Fraction(2, 100)
    terms, S = [], []
    acc = Fraction(0)
    for k in range(13):
        tk = t0 * q ** k
        terms.append(tk)
        acc += tk
        S.append(acc)
    S_inf = Fraction(1, 7)
    errs = [S_inf - s for s in S]
    assert errs[-1] == S_inf * q ** 13
    assert S[2] == Fraction(142856, 10 ** 6)

    ks = np.arange(13)
    ys = np.array([float(s) for s in S])
    ye = np.array([float(e) for e in errs])

    fig = plt.figure(figsize=(13.6, 6.8))
    gs = fig.add_gridspec(1, 2, wspace=0.24, left=0.07, right=0.975, top=0.845, bottom=0.13)
    fig.suptitle("Сходящаяся геометрическая прогрессия:  1/7 = Σ 14·2^k / 10^(2k+2),  q = 2/100 = 1/50",
                 fontsize=16, y=0.965)

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(ks, ys, "-o", color="tab:blue", ms=9, lw=2.2, label="S_k — частичная сумма")
    ax1.axhline(float(S_inf), color="tab:red", ls="--", lw=2.8,
                label="1/7 = 0.142857142857…")
    ax1.set_xlim(-0.6, 12.6)
    ax1.set_ylim(0.1393, 0.1437)
    ax1.set_xticks(range(13))
    ax1.set_xlabel("k — номер последнего слагаемого")
    ax1.set_ylabel("S_k")
    ax1.set_title("(а) Частичные суммы стремятся к 1/7", fontsize=15)
    ax1.legend(loc="lower right")
    ax1.text(0.035, 0.965,
             "слагаемые (выравнивание по разрядам):\n"
             "0.14000000\n0.00280000\n0.00005600\n0.00000112\n+ …\n= 0.14285712…",
             transform=ax1.transAxes, ha="left", va="top",
             family="DejaVu Sans Mono", fontsize=12, linespacing=1.28,
             bbox=dict(boxstyle="round,pad=0.42", fc="#f7f7f7", ec="0.75"))
    ax1.text(0.97, 0.62,
             "S_0 = 0.14\nS_1 = 0.1428\nS_2 = 0.142856\nS_3 = 0.14285712\nS_12 ≈ 1/7 (разница 1.17e-23)",
             transform=ax1.transAxes, ha="right", va="center", fontsize=12.5,
             bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))

    ax2 = fig.add_subplot(gs[0, 1])
    ax2.semilogy(ks, ye, "-s", color="tab:purple", ms=8, lw=2.2)
    ax2.set_xticks(range(13))
    ax2.set_xlabel("k")
    ax2.set_ylabel("|1/7 − S_k|   (лог-шкала)")
    ax2.set_title("(б) Ошибка: каждый шаг — деление на 50", fontsize=15)
    ax2.grid(True, which="both", alpha=0.25, ls=":")
    ax2.annotate(f"k = 12:  |1/7 − S_12| = 1/(7·50¹³) ≈ {float(errs[-1]):.3e}",
                 xy=(12, ye[-1]), xytext=(3.2, ye[-1] * 3e2),
                 fontsize=12.5, arrowprops=dict(arrowstyle="->", lw=1.3),
                 bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))
    ax2.text(0.035, 0.965,
             "q = 2/100 = 1/50;  S∞ = 14/10² · 1/(1−q) = 14/98 = 1/7\n"
             "ошибка за шаг ×1/50 (≈ −1.699 декады)",
             transform=ax2.transAxes, ha="left", va="top", fontsize=12.5,
             bbox=dict(boxstyle="round,pad=0.38", fc="#f7f7f7", ec="0.75"))

    save(fig, "vis_gp_1p7.png")
    print(f"[2] S: S_0={float(S[0]):.6f}, S_2={float(S[2]):.6f}, S_12={float(S[12]):.17f}, "
          f"err_12={float(errs[-1]):.6e}")
    return {"S": S, "terms": terms, "errs": errs, "S_inf": S_inf, "q": q}


# ==================================================================
# 3. Спектры: пила / random / Chu / Лежандр
# ==================================================================
def vis_spectra() -> dict:
    N = 64
    n = np.arange(N)
    w_saw = 2.0 * n / (N - 1) - 1.0
    rng = np.random.default_rng(SEED_RAND)
    w_rand = 2.0 * rng.permutation(N) / (N - 1) - 1.0
    w_chu = np.exp(1j * np.pi * n * n / N)
    p = 61                                   # простое, длина сопоставима с N
    w_leg = legendre_chi(p)

    A_saw = np.abs(np.fft.fft(w_saw))
    A_rand = np.abs(np.fft.fft(w_rand))
    A_chu = np.abs(np.fft.fft(w_chu))
    A_leg = np.abs(np.fft.fft(w_leg))

    kf = np.arange(1, N)
    f_saw = N / ((N - 1) * np.sin(np.pi * kf / N))
    dev_saw = float(np.max(np.abs(A_saw[1:] - f_saw)))
    dev_chu = float(np.max(np.abs(A_chu - math.sqrt(N))))
    dev_leg = float(np.max(np.abs(A_leg[1:] - math.sqrt(p))))
    assert dev_saw < 1e-9 and dev_chu < 1e-9 and dev_leg < 1e-9

    res = {
        "N": N, "p": p, "seed": SEED_RAND,
        "saw": dict(max=float(A_saw[1:].max()), min=float(A_saw[1:].min()),
                    mean=float(A_saw[1:].mean()), sfm=sfm(A_saw), dev=dev_saw,
                    X0=float(A_saw[0]), X1=float(A_saw[1]), X32=float(A_saw[32])),
        "rand": dict(max=float(A_rand[1:].max()), min=float(A_rand[1:].min()),
                     mean=float(A_rand[1:].mean()), sfm=sfm(A_rand), X0=float(A_rand[0])),
        "chu": dict(dev=dev_chu, sfm=sfm(A_chu), X0=float(A_chu[0])),
        "leg": dict(dev=dev_leg, sfm=sfm(A_leg), X0=float(A_leg[0])),
    }

    fig = plt.figure(figsize=(13.2, 9.6))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.20,
                          left=0.075, right=0.985, top=0.895, bottom=0.10)
    fig.suptitle("Спектры |X_k| (N = 64): пила, случайная перестановка, Chu, Лежандр χ (p = 61)",
                 fontsize=16.5, y=0.965)

    ytop = 1.12 * max(res["saw"]["max"], res["rand"]["max"], math.sqrt(N))
    ytop = math.ceil(ytop)

    kk = np.arange(1, N // 2 + 1)            # 1…32
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(kk, A_saw[kk], "-o", color="tab:orange", ms=5.5, lw=1.8, label="|X_k|")
    ax1.plot(kk, f_saw[:N // 2], ls="--", lw=1.4, color="0.35",
             label="формула  N/((N−1)·sin(πk/N))")
    ax1.set_title("(а) Пила: спад ~1/k", fontsize=14.5)
    ax1.set_ylabel("|X_k|")
    ax1.set_ylim(0.0, ytop)
    ax1.set_xlim(0.5, 32.5)
    ax1.legend(loc="upper right")
    ax1.text(0.97, 0.62,
             f"|X_1| = {res['saw']['X1']:.2f},  |X_32| = {res['saw']['X32']:.2f}\n"
             f"X_0 = 0 (среднее перестановки)\nSFM = {res['saw']['sfm']:.4f}\n"
             f"макс. откл. от формулы = {dev_saw:.1e}",
             transform=ax1.transAxes, ha="right", va="top", fontsize=11.5,
             bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))

    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(kk, A_rand[kk], "-o", color="tab:blue", ms=5.5, lw=1.8)
    ax2.set_title("(б) Случайная перестановка: хаос Рэлея", fontsize=14.5)
    ax2.set_ylabel("|X_k|")
    ax2.set_ylim(0.0, ytop)
    ax2.set_xlim(0.5, 32.5)
    ax2.text(0.97, 0.62,
             f"max = {res['rand']['max']:.2f},  mean = {res['rand']['mean']:.2f}\n"
             f"SFM = {res['rand']['sfm']:.4f} ≈ e^(−γ) = 0.5615\nseed = {SEED_RAND}",
             transform=ax2.transAxes, ha="right", va="top", fontsize=11.5,
             bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))

    ax3 = fig.add_subplot(gs[1, 0])
    ax3.plot(kk, A_chu[kk], "-o", color="tab:green", ms=5.5, lw=1.8)
    ax3.set_title("(в) Chu (Zadoff–Chu, N = 64): CAZAC", fontsize=14.5)
    ax3.set_xlabel("номер частоты k (односторонний спектр)")
    ax3.set_ylabel("|X_k|")
    ax3.set_ylim(0.0, ytop)
    ax3.set_xlim(0.5, 32.5)
    ax3.text(0.97, 0.60,
             f"|X_k| = √64 = 8.00000 для всех k\n"
             f"|X_0| = {res['chu']['X0']:.2f};  макс. откл. = {dev_chu:.1e}\n"
             f"SFM = {res['chu']['sfm']:.6f}",
             transform=ax3.transAxes, ha="right", va="top", fontsize=11.5,
             bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))

    kl = np.arange(1, (p + 1) // 2)          # 1…30
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.plot(kl, A_leg[kl], "-o", color="tab:red", ms=5.5, lw=1.8)
    ax4.axhline(math.sqrt(p), color="0.45", ls=":", lw=1.3)
    ax4.set_title("(г) Лежандр χ (p = 61): плоский эталон", fontsize=14.5)
    ax4.set_xlabel("номер частоты k (односторонний спектр; длина p = 61)")
    ax4.set_ylabel("|X_k|")
    ax4.set_ylim(0.0, ytop)
    ax4.set_xlim(0.5, 32.5)
    ax4.text(0.97, 0.60,
             f"|X_k| = √61 ≈ {math.sqrt(p):.4f}  (k ≠ 0)\n"
             f"X_0 = Σχ = {res['leg']['X0']:.0f};  макс. откл. = {dev_leg:.1e}\n"
             f"SFM = {res['leg']['sfm']:.6f}",
             transform=ax4.transAxes, ha="right", va="top", fontsize=11.5,
             bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))

    save(fig, "vis_spectra.png")
    print(f"[3] dev(пила/формула) = {dev_saw:.2e}; dev(Chu−√N) = {dev_chu:.2e}; "
          f"dev(Leg−√p) = {dev_leg:.2e}; |X_0| Chu = {res['chu']['X0']:.3f}; "
          f"SFM: пила {res['saw']['sfm']:.4f}, random {res['rand']['sfm']:.4f}")
    return res


# ==================================================================
# 4. Heatmap цифр периодов 1/p
# ==================================================================
def vis_digits_heatmap() -> dict:
    ps = [7, 13, 17, 19]
    periods = {p: period_digits(p) for p in ps}
    assert periods[7] == "142857"
    assert periods[13] == "076923"
    assert periods[17] == "0588235294117647"
    assert periods[19] == "052631578947368421"

    L = max(len(v) for v in periods.values())
    data = np.full((len(ps), L), np.nan)
    for i, p in enumerate(ps):
        for j, ch in enumerate(periods[p]):
            data[i, j] = int(ch)
    masked = np.ma.masked_invalid(data)
    cmap = matplotlib.colormaps["turbo"].copy()
    cmap.set_bad("#eceff1")
    norm = mcolors.Normalize(vmin=0, vmax=9)

    midy = {}
    for p in ps:
        s = periods[p]
        h = len(s) // 2
        if h * 2 == len(s):
            a, b = int(s[:h]), int(s[h:])
            midy[p] = (s[:h], s[h:], a + b, 10 ** h - 1)
            assert a + b == 10 ** h - 1

    fig = plt.figure(figsize=(13.8, 7.4))
    gs = fig.add_gridspec(1, 1, left=0.115, right=0.915, top=0.86, bottom=0.27)
    ax = fig.add_subplot(gs[0, 0])
    im = ax.imshow(masked, cmap=cmap, vmin=0, vmax=9, aspect="auto")
    for i, p in enumerate(ps):
        for j, ch in enumerate(periods[p]):
            col = mcolors.to_hex(cmap(norm(int(ch))))
            ax.text(j, i, ch, ha="center", va="center", fontsize=14,
                    weight="bold", color=ink(col))
        h = len(periods[p]) // 2
        if h * 2 == len(periods[p]):
            ax.plot([h - 0.5, h - 0.5], [i - 0.46, i + 0.46], color="white", lw=3.0, zorder=5)

    ax.set_xticks(range(L))
    ax.set_xticklabels([str(v + 1) for v in range(L)], fontsize=12)
    ax.set_yticks(range(len(ps)))
    ax.set_yticklabels([f"1/{p}  (T = {len(periods[p])})" for p in ps], fontsize=13)
    ax.set_xlabel("позиция цифры в периоде (белая метка — середина периода)", fontsize=13)
    ax.set_title("Цифры периодов 1/p: строки — p, столбцы — позиции, цвет — цифра", fontsize=16)
    ax.set_xticks(np.arange(-0.5, L, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(ps), 1), minor=True)
    ax.grid(which="minor", color="white", lw=1.4)
    ax.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=ax, ticks=range(10), pad=0.012)
    cb.set_label("цифра", fontsize=12.5)
    cb.ax.tick_params(labelsize=11.5)

    m7, m13, m17, m19 = midy[7], midy[13], midy[17], midy[19]
    fig.text(0.115, 0.195,
             f"Миди (половины периода в сумме дают 9…9):   {m7[0]}+{m7[1]} = {m7[2]}   ·   "
             f"{m13[0]}+{m13[1]} = {m13[2]}",
             fontsize=12.5, va="center")
    fig.text(0.115, 0.15,
             f"   {m17[0]} + {m17[1]} = {m17[3]:,}".replace(",", " ")
             + f"   ·   {m19[0]} + {m19[1]} = {m19[3]:,}".replace(",", " "),
             fontsize=12.5, va="center")
    fig.text(0.115, 0.10,
             "периоды: 1/7 → 6 цифр · 1/13 → 6 · 1/17 → 16 · 1/19 → 18;  "
             "белая метка — середина периода",
             fontsize=12.5, va="center")
    fig.text(0.115, 0.05,
             "1/7 и 1/13 — два одинаковых триплета (142|857, 076|923); у 1/17 и 1/19 "
             "вторая половина — 9-дополнение первой",
             fontsize=12.5, va="center", color="0.15")

    save(fig, "vis_digits_heatmap.png")
    print(f"[4] периоды: " + "; ".join(f"1/{p} → {periods[p]} (T={len(periods[p])})" for p in ps))
    return {"periods": periods, "midy": midy}


# ==================================================================
# 5. Круг 142857 и поворот при ×2
# ==================================================================
def vis_circle_142857() -> dict:
    base = "142857"
    N = 6

    def xy(i: int, cx: float = 0.0, r: float = 1.0):
        th = math.pi / 2 - 2 * math.pi * i / N
        return cx + r * math.cos(th), r * math.sin(th)

    shifts = {m: (base + base).find(str(int(base) * m)) for m in range(1, 7)}
    dlog = {pow(10, j, 7): j for j in range(6)}
    assert all(dlog[m] == shifts[m] for m in range(1, 7))

    fig = plt.figure(figsize=(13.6, 8.4))
    ax = fig.add_axes([0.03, 0.145, 0.94, 0.775])
    ax.axis("off")
    ax.set_aspect("equal")
    ax.set_xlim(-1.85, 6.15)
    ax.set_ylim(-1.65, 1.95)
    fig.suptitle("Круг цифр 142857: умножение на 2 — поворот (фактический сдвиг строки: 2 влево)",
                 fontsize=16.5, y=0.975)

    for cx, cap in ((0.0, "×1 = 142857 (чтение с позиции 0)"),
                    (3.7, "×2 = 285714")):
        ax.add_patch(MplCircle((cx, 0.0), 1.03, fill=False, ec="0.55", lw=1.6, zorder=1))
        ax.text(cx, 1.52, cap, ha="center", va="center", fontsize=15, weight="bold")

    # --- левый круг: позиции + стрелки поворота
    for i, ch in enumerate(base):
        x, y = xy(i)
        col = DIGIT_COLORS[ch]
        ax.add_patch(MplCircle((x, y), 0.15, facecolor=col, ec="white", lw=1.3, zorder=6))
        ax.text(x, y, ch, ha="center", va="center", fontsize=15.5, weight="bold",
                color=ink(col), zorder=7)
        px, py = xy(i, r=1.30)
        ax.text(px, py, f"поз. {i}", ha="center", va="center", fontsize=11, color="0.35")

    for i, ch in enumerate(base):
        arr = FancyArrowPatch(xy(i), xy((i - 2) % 6),
                              connectionstyle="arc3,rad=0.32", arrowstyle="-|>",
                              mutation_scale=17, lw=2.0, color=DIGIT_COLORS[ch],
                              alpha=0.9, shrinkA=13, shrinkB=13, zorder=4)
        ax.add_patch(arr)

    big = FancyArrowPatch(xy(0), xy(2), connectionstyle="arc3,rad=-0.45",
                          arrowstyle="-|>", mutation_scale=24, lw=3.6,
                          color="black", shrinkA=17, shrinkB=17, zorder=8)
    ax.add_patch(big)
    ax.text(1.62, 1.12, "старт ×2:\nчитаем с цифры «2»\n(+2 позиции по кругу)",
            ha="left", va="center", fontsize=12.5, color="black",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.6"))

    # --- правый круг: тот же круг, порядок чтения ×2
    for i, ch in enumerate(base):
        x, y = xy(i, cx=3.7)
        col = DIGIT_COLORS[ch]
        ax.add_patch(MplCircle((x, y), 0.15, facecolor=col, ec="white", lw=1.3, zorder=6))
        ax.text(x, y, ch, ha="center", va="center", fontsize=15.5, weight="bold",
                color=ink(col), zorder=7)
        order = (i - 2) % 6 + 1
        qx, qy = xy(i, cx=3.7, r=1.30)
        ax.text(qx, qy, f"№{order}", ha="center", va="center", fontsize=11, color="0.35")

    st = FancyArrowPatch((3.7 + 1.45, 0.95), xy(2, cx=3.7, r=1.18),
                         connectionstyle="arc3,rad=0.25", arrowstyle="-|>",
                         mutation_scale=20, lw=2.6, color="black", zorder=8)
    ax.add_patch(st)
    ax.text(5.95, 1.05, "старт\nчтения", ha="right", va="center", fontsize=12.5, color="black")

    fig.text(0.06, 0.115,
             "×1: 142857 — старт с цифры «1» (позиция 0).   ×2: 285714 — старт с цифры «2» (позиция 2).",
             fontsize=13, va="bottom")
    fig.text(0.06, 0.082,
             "Цифры смещаются на 2 позиции против часовой стрелки (тонкие стрелки); "
             "чёрная стрелка — перенос старта чтения (+2 по кругу).",
             fontsize=13, va="bottom")
    fig.text(0.06, 0.049,
             "Гипотеза «сдвиг 5» НЕВЕРНА. 142857 × 2 = 285714 = сдвиг влево на 2 (вправо на 4); "
             "сдвиг вправо на 1 дал бы 714285 = 142857 × 5.",
             fontsize=13, va="bottom")
    fig.text(0.06, 0.008,
             "таблица поворотов: " +
             "   ".join(f"×{m} → {shifts[m]}" for m in range(1, 7)) +
             "   (j: 10^j ≡ m mod 7)",
             fontsize=13, family="DejaVu Sans Mono", va="bottom")

    save(fig, "vis_circle_142857.png")
    print("[5] сдвиги (влево):", shifts, "| dlog:", dlog)
    return {"shifts": shifts, "dlog": dlog}


# ==================================================================
# vis_meta.txt
# ==================================================================
def write_meta(r1: dict, r2: dict, r3: dict, r4: dict, r5: dict) -> Path:
    L: list[str] = []
    A = L.append
    A("VIS_META — числа к визуальным листам VN-VIS (совместный человек+агент визуальный анализ)")
    A(f"генератор: ath/research/wnw_visuals_gen.py | python3.10 | matplotlib {matplotlib.__version__}")
    A(f"прогон: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    A("числа воспроизводимы; в спорных случаях сверять с этим файлом, а не с подписями на картинках")
    A("")
    A("=" * 78)
    A("[1] «ПИРАМИДА УДВОЕНИЙ» 142857 × 1…6 — циклические сдвиги одних цифр")
    A("=" * 78)
    for r in r1["rows"]:
        A(f"  142857 × {r['m']} = {r['prod']}    сдвиг влево: {r['shift']}   "
          f"(вправо: {(6 - r['shift']) % 6})")
    A("  ×2: 142857 → 285714 — сдвиг влево на 2 (вправо на 4); гипотеза «сдвиг на 5» неверна")
    A("  контроль: 142857 × 5 = 714285 — это сдвиг вправо на 1")
    A("  дискретные логарифмы (10^j ≡ m mod 7): " +
      ", ".join(f"j({m}) = {r1['dlog'][m]}" for m in range(1, 7)))
    A("  позиции «бегущей единицы» (какая клетка цифры 1 в строке ×m): " +
      ", ".join(f"×{r['m']}: поз.{r['prod'].index('1')}" for r in r1["rows"]))
    A("  удвоение чисел: " + " → ".join(str(v) for v in r1["dbl"]))
    A("  сумма: 14/10² + 28/10⁴ + 56/10⁶ + … = 14/98 = 1/7")
    A("")
    A("=" * 78)
    A("[2] ЧАСТИЧНЫЕ СУММЫ S_k = Σ_{j≤k} 14·2^j / 10^(2j+2),  q = 2/100 = 1/50,  k = 0…12")
    A("=" * 78)
    A("      k | слагаемое t_k (точно)          | S_k (точно)                    | 1/7 − S_k")
    for k in range(13):
        nd = 2 * k + 2
        tk = frac_dec(r2["terms"][k], nd)
        sk = frac_dec(r2["S"][k], nd)
        e = r2["errs"][k]
        A(f"      {k:2d} | {tk:<30s} | {sk:<30s} | {float(e):.6e}")
    A(f"  S_∞ = 14/98 = 1/7 = {float(r2['S_inf']):.17f}  (десятичная запись — период 142857)")
    A(f"  ошибка при k = 12:  1/7 − S_12 = 1/(7·50^13) ≈ {float(r2['errs'][-1]):.4e}")
    A(f"  ошибка за шаг: ×1/50 (ровно), в декадах: −log10(50) = {math.log10(50):.4f} "
      "(≈ +1.7 верного десятичного знака за шаг)")
    A(f"  верных знаков у S_k ≈ 1.70·(k+1) + 0.85; при k = 12 это ≈ 22–23 знака "
      "(для сравнения: S_2 = 0.142856 — 5 верных знаков)")
    A("")
    A("=" * 78)
    A("[3] СПЕКТРЫ |X_k| (N = 64; Лежандр — длина p = 61; seed случайной перестановки = "
      f"{r3['seed']})")
    A("=" * 78)
    A(f"  пила (w_n = 2n/(N−1)−1):  |X_1| = {r3['saw']['X1']:.3f}, |X_32| = {r3['saw']['X32']:.3f}, "
      f"max = {r3['saw']['max']:.3f}, min = {r3['saw']['min']:.3f}, mean = {r3['saw']['mean']:.3f}")
    A(f"      SFM = {r3['saw']['sfm']:.5f}; X_0 = {r3['saw']['X0']:.1f}; "
      f"откл. от формулы N/((N−1)sin(πk/N)) ≤ {r3['saw']['dev']:.1e}")
    A(f"  случайная перестановка:  max = {r3['rand']['max']:.3f}, min = {r3['rand']['min']:.3f}, "
      f"mean = {r3['rand']['mean']:.3f}, SFM = {r3['rand']['sfm']:.5f} (≈ e^−γ = 0.56146)")
    A(f"  Chu (N = 64):  |X_k| = √N = 8 для всех k (|X_0| = {r3['chu']['X0']:.3f}); "
      f"макс. откл. = {r3['chu']['dev']:.1e}; SFM = {r3['chu']['sfm']:.6f}")
    A(f"  Лежандр χ (p = 61):  |X_k| = √61 = {math.sqrt(61):.5f} при k ≠ 0; "
      f"X_0 = Σχ = {r3['leg']['X0']:.0f}; макс. откл. = {r3['leg']['dev']:.1e}; SFM = {r3['leg']['sfm']:.6f}")
    A("  вывод: пила ≠ плоская (спад ~1/k), Chu и Лежандр — эталоны ровного спектра, "
      "случайная перестановка — промежуточный хаос (SFM ≈ e^−γ)")
    A("")
    A("=" * 78)
    A("[4] ЦИФРЫ ПЕРИОДОВ 1/p (heatmap)")
    A("=" * 78)
    for p, s in r4["periods"].items():
        A(f"  1/{p}: период {s}   (цифр: {len(s)})")
    for p in (7, 13, 17, 19):
        a, b, sm, tgt = r4["midy"][p]
        A(f"  Миди 1/{p}: {a} + {b} = {sm} = 10^{len(a)} − 1")
    A("  паттерны: у 1/7 и 1/13 период из двух одинаковых триплетов (142|857, 076|923);")
    A("  у 1/17 и 1/19 вторая половина — точное 9-дополнение первой (зеркальный узор цветов)")
    A("")
    A("=" * 78)
    A("[5] КРУГ 142857: повороты при умножении")
    A("=" * 78)
    for m in range(1, 7):
        A(f"  142857 × {m} = {int('142857') * m}    старт чтения: поз. {r5['shifts'][m]} "
          f"({r5['dlog'][m]}-я степень 10: 10^{r5['dlog'][m]} ≡ {m} mod 7)")
    A("  фактический сдвиг при ×2: 2 позиции влево по строке (4 вправо по кругу цифр)")
    A("")
    path = OUTDIR / "vis_meta.txt"
    OUTDIR.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[meta] {path} ({path.stat().st_size} bytes)")
    return path


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VN-VIS: визуальные листы ->", OUTDIR)
    print("numpy", np.__version__, "| matplotlib", matplotlib.__version__)
    from matplotlib import font_manager
    print("font:", font_manager.findfont("DejaVu Sans"))
    print("=" * 78)

    r1 = vis_doubling()
    r2 = vis_gp()
    r3 = vis_spectra()
    r4 = vis_digits_heatmap()
    r5 = vis_circle_142857()
    write_meta(r1, r2, r3, r4, r5)

    print("-" * 78)
    for p in SAVED:
        print(f"  {p.name}: {p.stat().st_size} bytes")
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
