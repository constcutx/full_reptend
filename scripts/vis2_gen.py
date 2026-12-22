#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS2 — вторая партия визуализаций WNW (10 листов) + vis2_meta.txt.

Выход: ath/docs/final/wnw/visuals/vis2_*.png, ath/docs/final/wnw/visuals/vis2_meta.txt
Запуск: python3.14 ath/research/vis2_gen.py   (matplotlib >= 3.5, numpy)

Листы:
  1. vis2_10adic_1p7.png       — 10-адическая пирамида 1/7: удвоение ...142857 справа налево
                                 (таблица «цифра → ×2 + carry → цифра, carry» со стрелками переносов)
  2. vis2_gp_family.png        — три геом. разложения 1/p = A/(10^t − r): 1/7, 1/13, 1/17
  3. vis2_dft_matrix.png       — ядро ДПФ cos(2πkn/N): N = 64 (ковёр) + N = 12 (таблица)
  4. vis2_window_vs_random.png — полосы окон 256×32 и их |X_k| (log): random / пила / |sin|-Chu
  5. vis2_flat_hist_N8.png     — спред max|X|−min|X| по всем 40320 перестановкам N = 8
  6. vis2_spectra_gallery.png  — |X_k| цифр периодов 1/p, p = 7, 11, 13, 17, 19, 23
  7. vis2_phase_spirals.png    — полярные «спирали» arg(X_k): random / Chu / пила (N = 64)
  8. vis2_repunit_triangle.png — треугольники остатков R_n = (10^n−1)/9 mod p, p = 7 и 13
  9. vis2_ulam_kind.png        — сетка Улама 60×60 (n ≤ 3600): простые по индексу рептенда k
 10. vis2_sfm_bars.png         — SFM: random / Chu / Лежандр / пила / дельта + линия e^−γ
"""
from __future__ import annotations

import math
import sys
import time
from fractions import Fraction
from itertools import permutations
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.patches import Circle as MplCircle
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle

HERE = Path(__file__).resolve().parent                       # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals

SEED_RAND = 20260913 + 64                                     # 20260977 — как в wnw_visuals_gen.py
E_GAMMA = math.exp(-0.5772156649015329)                       # e^−γ = 0.56145948…

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.5,
    "axes.titlesize": 15,
    "axes.labelsize": 13,
    "xtick.labelsize": 11.5,
    "ytick.labelsize": 11.5,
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
    OUTDIR.mkdir(parents=True, exist_ok=True)
    path = OUTDIR / name
    fig.savefig(path, dpi=150)
    plt.close(fig)
    SAVED.append(path)
    print(f"[save] {name}: {path.stat().st_size} bytes")
    return path


def period_digits(p: int) -> str:
    """Цифры периода десятичной записи 1/p (деление в столбик)."""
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
    ch = np.zeros(p)
    for n in range(1, p):
        ch[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return ch


def sfm(A: np.ndarray) -> float:
    """Спектральная плоскостность: GM/AM мощностей по k ≠ 0; ноль ⇒ 0."""
    P = np.asarray(A, float) ** 2
    P = P[1:]
    if P.min() <= 0:
        return 0.0
    return float(np.exp(np.mean(np.log(P))) / np.mean(P))


def dec_exact(fr: Fraction) -> str:
    """Минимальная точная десятичная запись дроби (знаменатель — степень 10)."""
    nd = 0
    while (fr * 10 ** nd).denominator != 1:
        nd += 1
    scaled = fr * 10 ** nd
    s = str(scaled.numerator).zfill(nd + 1)
    out = (s[:-nd] + "." + s[-nd:]) if nd else s
    if "." in out:
        out = out.rstrip("0").rstrip(".")
    return out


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
    """Порядок a по модулю p (gcd(a,p)=1)."""
    q = p - 1
    d = q
    for f in factorize(q):
        while d % f == 0 and pow(a, d // f, p) == 1:
            d //= f
    return d


def sieve(n: int) -> np.ndarray:
    isp = np.ones(n + 1, bool)
    isp[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = False
    return isp


def cell(ax, x, y, ch, fc, tc, w=0.62, h=0.62, fs=16.0, lw=1.2, z=3):
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, facecolor=fc,
                           edgecolor="white", lw=lw, zorder=z))
    ax.text(x, y, ch, ha="center", va="center", fontsize=fs, weight="bold",
            color=tc, zorder=z + 1)


# ==================================================================
# 1. 10-адическая пирамида 1/7
# ==================================================================
def fig1_10adic() -> dict:
    base = "142857"
    dlr = [int(c) for c in base]          # слева направо: 1 4 2 8 5 7
    steps, carry = [], 0
    for i in range(6):
        d = dlr[5 - i]                    # справа налево
        v = 2 * d + carry
        steps.append(dict(i=i + 1, d=d, c_in=carry, v=v, res=v % 10, c_out=v // 10))
        carry = v // 10
    assert carry == 0
    prod = "".join(str(s["res"]) for s in reversed(steps))
    assert prod == str(int(base) * 2) == "285714"
    carries = [s["c_out"] for s in steps]
    assert carries == [1, 1, 1, 0, 0, 0]

    fig = plt.figure(figsize=(14.2, 9.6))
    ax = fig.add_axes([0.03, 0.03, 0.94, 0.90])
    ax.axis("off")
    ax.set_xlim(-0.45, 7.65)
    ax.set_ylim(-1.75, 7.15)
    ax.set_title("10-адическая пирамида 1/7: удвоение …142857 справа налево — цифра → ×2 + перенос → цифра, перенос",
                 fontsize=16.5, pad=12)

    # легенда
    yL = 6.60
    ax.add_patch(Rectangle((0.0, yL - 0.17), 0.34, 0.34, facecolor="#dbe7f5", edgecolor="white"))
    ax.text(0.42, yL, "исходная цифра периода", fontsize=12.5, va="center")
    ax.add_patch(Rectangle((2.65, yL - 0.17), 0.34, 0.34, facecolor="#dff2e0", edgecolor="white"))
    ax.text(3.07, yL, "цифра результата", fontsize=12.5, va="center")
    ax.add_patch(MplCircle((5.10, yL), 0.19, facecolor="#f0a030", edgecolor="white"))
    ax.text(5.38, yL, "перенос (carry)", fontsize=12.5, va="center")
    ax.add_patch(FancyArrowPatch((6.30, yL), (6.56, yL), arrowstyle="-|>", mutation_scale=16,
                                 lw=2.4, color="#f0a030"))
    ax.text(6.64, yL, "стрелка переноса", fontsize=11.5, va="center")

    # шапка таблицы
    yH = 5.78
    for x, s, ha in ((0.05, "шаг", "left"), (1.0, "цифра", "center"),
                     (1.5, "операция (v = 2·d + carry_in)", "left"),
                     (4.75, "цифра", "center"), (5.85, "carry", "center")):
        ax.text(x, yH, s, fontsize=12.5, weight="bold", ha=ha, va="center", color="0.25")
    ax.plot([-0.05, 7.35], [yH - 0.26, yH - 0.26], color="0.75", lw=1.0)

    ys = [4.95 - 0.83 * i for i in range(6)]
    for s, y in zip(steps, ys):
        ax.text(0.05, y, f"шаг {s['i']}", fontsize=12.5, ha="left", va="center", color="0.3")
        cell(ax, 1.0, y, str(s["d"]), "#dbe7f5", "#123a63", fs=16)
        ax.text(1.5, y, f"{s['d']} × 2 + {s['c_in']} = {s['v']}",
                fontsize=13.5, ha="left", va="center", family="DejaVu Sans Mono")
        cell(ax, 4.75, y, str(s["res"]), "#dff2e0", "#14512b", fs=16)
        col = "#f0a030" if s["c_out"] == 1 else "#cfcfcf"
        tcol = "white" if s["c_out"] == 1 else "black"
        ax.add_patch(MplCircle((5.85, y), 0.19, facecolor=col, edgecolor="white", zorder=3))
        ax.text(5.85, y, str(s["c_out"]), ha="center", va="center", fontsize=13,
                weight="bold", color=tcol, zorder=4)
        ax.text(6.10, y, "перенос" if s["c_out"] else "нет переноса",
                fontsize=11.5, ha="left", va="center", color="0.35")
        if y > ys[0] - 1e-9:
            pass
    for i in range(5):
        ax.plot([-0.05, 7.35], [ys[i] - 0.415, ys[i] - 0.415], color="0.9", lw=0.9)

    # стрелки переносов (там, где carry_out = 1)
    for i in (0, 1, 2):
        arr = FancyArrowPatch((5.62, ys[i] - 0.12), (1.62, ys[i + 1] + 0.28),
                              connectionstyle="arc3,rad=0.25", arrowstyle="-|>",
                              mutation_scale=17, lw=2.4, color="#f0a030", alpha=0.95, zorder=5)
        ax.add_patch(arr)

    # правило и итоги
    ax.text(7.35, 5.78, "правило шага:\nv = 2·d + carry_in\nцифра = v mod 10\nперенос = v div 10",
            fontsize=11.5, ha="right", va="center", color="0.25")
    ax.text(0.05, -0.30,
            "читать результат справа налево:  4, 1, 7, 5, 8, 2  →  285714;   проверка: 142857 × 2 = 285714",
            fontsize=13, va="center")
    ax.text(0.05, -0.78,
            "переносы по шагам: 1, 1, 1, 0, 0, 0 — после третьего шага перенос исчез; цикл замкнулся "
            "(первый шаг начинался с carry_in = 0)",
            fontsize=12.5, va="center", color="0.25")
    ax.text(0.05, -1.26,
            "10-адически: −1/7 = …142857 (бесконечное повторение периода); тот же алгоритм даёт 2·(−1/7) = −2/7 = …285714",
            fontsize=12.5, va="center", color="0.25")
    ax.text(0.05, -1.62,
            "перенос из правого разряда — «мостик» между блоками: ...142857|142857|142857... зацикливает удвоение",
            fontsize=11.5, va="center", color="0.45")

    save(fig, "vis2_10adic_1p7.png")
    print("[1]", [(s["d"], s["c_in"], s["v"], s["res"], s["c_out"]) for s in steps], "→", prod)
    return {"steps": steps, "prod": prod, "carries": carries}


# ==================================================================
# 2. Семейство 1/p = A/(10^t − r)
# ==================================================================
def fig2_gp_family() -> dict:
    cfg = [dict(p=7, A=14, r=2, t=2, K=12),
           dict(p=13, A=7, r=9, t=2, K=20),
           dict(p=17, A=588, r=4, t=4, K=8)]
    out = []
    for c in cfg:
        p, A, r, t, K = c["p"], c["A"], c["r"], c["t"], c["K"]
        assert 10 ** t - r == p * A, (p, A, r, t)
        assert Fraction(A, 10 ** t - r) == Fraction(1, p)
        q = Fraction(r, 10 ** t)
        terms, S, acc = [], [], Fraction(0)
        for k in range(K + 1):
            tk = Fraction(A, 10 ** t) * q ** k
            terms.append(tk)
            acc += tk
            S.append(acc)
        target = Fraction(1, p)
        errs = [target - s for s in S]
        for k in range(K + 1):
            assert errs[k] == target * q ** (k + 1)
        out.append(dict(cfg=c, q=q, S=S, terms=terms, errs=errs, target=target))

    fig = plt.figure(figsize=(16.4, 6.8))
    gs = fig.add_gridspec(1, 3, wspace=0.24, left=0.065, right=0.985, top=0.855, bottom=0.115)
    fig.suptitle("Семейство 1/p = A/(10ᵗ − r): три геометрических разложения (таблица r ≤ 9, gp_142857_research.md §2.8)",
                 fontsize=16.5, y=0.965)
    letters = "абв"
    for j, d in enumerate(out):
        c, q = d["cfg"], d["q"]
        p, A, r, t, K = c["p"], c["A"], c["r"], c["t"], c["K"]
        target = float(d["target"])
        ks = np.arange(K + 1)
        ys = np.array([float(s) for s in d["S"]])
        ye = np.array([float(e) for e in d["errs"]])
        ax = fig.add_subplot(gs[0, j])
        ax.plot(ks, ys, "-o", color="tab:blue", ms=8, lw=2.2, label="S_k — частичная сумма", zorder=3)
        ax.axhline(target, color="tab:red", ls="--", lw=2.8, zorder=2,
                   label=f"1/{p} = {target:.9f}…")
        if p == 7:
            ax.set_ylim(0.1395, 0.1437)
        elif p == 13:
            ax.set_ylim(0.0695, 0.0778)
        else:
            ax.set_ylim(target - 6.2e-5, target + 1.6e-5)
        ax.set_xlim(-0.6, K + 0.6)
        ax.set_xticks(range(0, K + 1, 1 if K <= 12 else 2))
        ax.set_xlabel("k — номер последнего слагаемого")
        ax.set_ylabel("S_k" if j == 0 else "")
        ax.set_title(f"({letters[j]}) 1/{p}:  A = {A},  r = {r},  t = {t}", fontsize=14.5)
        ax.text(0.03, 0.965,
                f"синяя — S_k;  красная штриховая — 1/{p}\n"
                f"q = r/10ᵗ = {r}/{10 ** t} = {float(q):.4g}\n"
                f"10ᵗ − r = {10 ** t - r} = {p}·{A}\n"
                f"1/{p} = Σ A·rᵏ/10^(t(k+1))\n"
                + " + ".join(dec_exact(x) for x in d["terms"][:2]) + " + …",
                transform=ax.transAxes, ha="left", va="top", fontsize=11.5,
                family="DejaVu Sans Mono", linespacing=1.35,
                bbox=dict(boxstyle="round,pad=0.40", fc="#f7f7f7", ec="0.75"))
        ylo, yhi = ax.get_ylim()
        yfrac = (target - ylo) / (yhi - ylo)
        ax.plot([K - 0.4], [target], marker="^", ms=9, color="tab:red", zorder=5)
        ax.text(0.985, yfrac - 0.035, f"1/{p}", color="tab:red", fontsize=12.5, ha="right",
                va="top", transform=ax.transAxes, fontweight="bold")
        digits = -math.log10(float(d["errs"][-1]))
        ax.text(0.97, 0.30,
                f"K = {K}:  ошибка {float(d['errs'][-1]):.2e}\n≈ {digits:.1f} верных знаков",
                transform=ax.transAxes, ha="right", va="top", fontsize=11.5,
                bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))
        axins = ax.inset_axes([0.42, 0.08, 0.55, 0.34])
        axins.semilogy(ks, ye, "-s", color="tab:purple", ms=5, lw=1.8)
        axins.set_title("|1/p − S_k| (лог)", fontsize=11, pad=3)
        axins.tick_params(labelsize=11)
        axins.grid(True, which="both", alpha=0.25, ls=":")
        axins.set_xlim(-0.6, K + 0.6)

    save(fig, "vis2_gp_family.png")
    for d in out:
        c = d["cfg"]
        print(f"[2] 1/{c['p']}: A={c['A']} r={c['r']} t={c['t']} q={float(d['q']):.4g} "
              f"S_K={float(d['S'][c['K']]):.17g} err={float(d['errs'][-1]):.3e}")
    return {"panels": out}


# ==================================================================
# 3. Матрица ДПФ cos(2πkn/N)
# ==================================================================
def fig3_dft_matrix() -> dict:
    N1, N2 = 64, 12
    k1, n1 = np.arange(N1), np.arange(N1)
    M1 = np.cos(2.0 * np.pi * np.outer(k1, n1) / N1)
    k2, n2 = np.arange(N2), np.arange(N2)
    M2 = np.cos(2.0 * np.pi * np.outer(k2, n2) / N2)
    assert abs(M1[0].max() - 1.0) < 1e-12 and abs(M1[N1 // 2, 1] + 1.0) < 1e-12

    fig = plt.figure(figsize=(15.4, 8.0))
    gs = fig.add_gridspec(1, 2, wspace=0.16, left=0.055, right=0.975, top=0.87, bottom=0.09,
                          width_ratios=[1.0, 1.02])
    fig.suptitle("Ядро ДПФ cos(2πkn/N): большая интерференционная решётка N = 64 и читаемый масштаб N = 12",
                 fontsize=16.5, y=0.965)

    ax1 = fig.add_subplot(gs[0, 0])
    im1 = ax1.imshow(M1, cmap="RdBu_r", vmin=-1, vmax=1, aspect="equal", interpolation="nearest")
    ax1.set_xticks(range(0, N1 + 1, 8)); ax1.set_yticks(range(0, N1 + 1, 8))
    ax1.set_xlabel("n — позиция отсчёта (0…63)")
    ax1.set_ylabel("k — номер частоты (0…63)")
    ax1.set_title("(а) N = 64: интерференционный ковёр", fontsize=14.5)
    ax1.grid(False)
    cb1 = fig.colorbar(im1, ax=ax1, ticks=[-1, 0, 1], pad=0.015)
    cb1.set_label("cos(2πkn/64)", fontsize=12)
    cb1.ax.tick_params(labelsize=11.5)
    ax1.text(0.02, 0.02,
             "каждая строка k — косинус частоты k,\nналоженный на все позиции n;\n"
             "муар = биения частот k и k′",
             transform=ax1.transAxes, fontsize=11.5, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8", alpha=0.92))

    ax2 = fig.add_subplot(gs[0, 1])
    im2 = ax2.imshow(M2, cmap="RdBu_r", vmin=-1, vmax=1, aspect="equal", interpolation="nearest")
    ax2.set_xticks(range(N2)); ax2.set_yticks(range(N2))
    ax2.set_xticklabels([str(v) for v in range(N2)]); ax2.set_yticklabels([str(v) for v in range(N2)])
    ax2.set_xlabel("n — позиция отсчёта (0…11)")
    ax2.set_ylabel("k — номер частоты (0…11)")
    ax2.set_title("(б) N = 12: те же косинусы, читаемый масштаб", fontsize=14.5)
    ax2.set_xticks(np.arange(-0.5, N2, 1), minor=True); ax2.set_yticks(np.arange(-0.5, N2, 1), minor=True)
    ax2.grid(which="minor", color="white", lw=1.6)
    ax2.grid(False)
    ax2.tick_params(which="minor", length=0)
    for kk in range(N2):
        for nn in range(N2):
            v = M2[kk, nn]
            s = "0.00" if abs(v) < 5e-3 else f"{v:.2f}"
            ax2.text(nn, kk, s, ha="center", va="center", fontsize=11,
                     color="white" if abs(v) > 0.55 else "black")
    cb2 = fig.colorbar(im2, ax=ax2, ticks=[-1, 0, 1], pad=0.015)
    cb2.set_label("cos(2πkn/12)", fontsize=12)
    cb2.ax.tick_params(labelsize=11.5)

    save(fig, "vis2_dft_matrix.png")
    print(f"[3] N=64: M[0,0]={M1[0,0]}, M[32,1]={M1[32,1]}, |M1|max={np.abs(M1).max()}; "
          f"N=12: |M2|max={np.abs(M2).max()}")
    return {"N1": N1, "N2": N2}


# ==================================================================
# 4. Окна против случайной: полосы + спектры
# ==================================================================
def fig4_window_vs_random() -> dict:
    N = 256
    rng = np.random.default_rng(SEED_RAND)
    w_rand = rng.permutation(N).astype(float)                 # 0..255
    w_saw = np.arange(N, dtype=float)                         # 0..255
    n = np.arange(N, dtype=float)
    w_chu = 255.0 * np.abs(np.sin(np.pi * n ** 2 / N))        # |sin| Chu-подобное
    fams = [("(а) случайная перестановка 0…255", w_rand, "tab:blue", "синяя"),
            ("(б) пила: wₙ = n (0…255)", w_saw, "tab:orange", "оранжевая"),
            ("(в) |sin(πn²/256)| — Chu-подобное", w_chu, "tab:green", "зелёная")]

    fig = plt.figure(figsize=(15.0, 9.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.75], hspace=0.55, wspace=0.13,
                          left=0.055, right=0.985, top=0.885, bottom=0.075)
    fig.suptitle("Окна 256×32 (grayscale по значению) и их спектры |X_k| (N = 256, лог. шкала)",
                 fontsize=16.5, y=0.965)
    stats = []
    for j, (title, w, col, runame) in enumerate(fams):
        ax = fig.add_subplot(gs[0, j])
        ax.imshow(np.tile(w, (32, 1)), cmap="gray", vmin=0, vmax=255, aspect="auto",
                  interpolation="nearest")
        ax.set_title(title, fontsize=13.5)
        ax.set_yticks([])
        ax.grid(False)
        X = np.fft.fft(w - w.mean())
        A = np.abs(X)
        kk = np.arange(1, N // 2 + 1)
        sf = sfm(A)
        stats.append(dict(name=title, col=col, A=A, sf=sf,
                          mx=float(A[1:].max()), mn=float(A[1:].min())))
        ax.text(0.5, -0.50, f"спектр — {runame} · SFM = {sf:.4f}",
                transform=ax.transAxes, ha="center", va="center", fontsize=11.5,
                bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="0.8"))
        ax.text(0.985, 0.95, "серое = значение\n(0 — чёрный, 255 — белый)", transform=ax.transAxes,
                ha="right", va="top", fontsize=11, color="black",
                bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="0.8", alpha=0.9))

    axs = fig.add_subplot(gs[1, :])
    clip = 1e-2
    kk = np.arange(1, N // 2 + 1)
    for st in stats:
        y = np.maximum(st["A"][kk], clip)
        axs.semilogy(kk, y, lw=1.7, color=st["col"], label=st["name"])
    axs.set_xlabel("k — номер частоты (1…128)")
    axs.set_ylabel("|X_k|  (лог. шкала)")
    axs.set_title("Спектры трёх окон: случайная перестановка / пила / |sin|-Chu", fontsize=14.5)
    axs.legend(loc="upper right", fontsize=11.5)
    axs.set_xlim(1, 128)
    mn = min(st["mn"] for st in stats); mx = max(st["mx"] for st in stats)
    axs.set_ylim(max(clip / 2, mn / 2.5), mx * 2.2)
    txt = "\n".join(f"{st['name'][:2]}  SFM = {st['sf']:.4f}  ({st['mn']:.2f} … {st['mx']:.2f})"
                    for st in stats)
    axs.text(0.015, 0.06,
             txt + f"\n(zero-бины обрезаны на {clip:g}; ни одно окно не плоское: SFM далёк от 1)",
             transform=axs.transAxes, ha="left", va="bottom", fontsize=11.5,
             family="DejaVu Sans Mono", linespacing=1.3,
             bbox=dict(boxstyle="round,pad=0.40", fc="#f7f7f7", ec="0.8", alpha=0.95))
    axs.text(0.985, 0.06,
             "пила: спад ≈ 1/k (низкие частоты доминируют)\n"
             "случайная: рэлеевский шум ≈ одинаковый уровень\n"
             "|sin|-Chu: «гребёнка» Чирпа — энергия в узких полосах",
             transform=axs.transAxes, ha="right", va="bottom", fontsize=11.5,
             bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="0.8"))

    save(fig, "vis2_window_vs_random.png")
    for st in stats:
        print(f"[4] {st['name']}: SFM={st['sf']:.5f}, min={st['mn']:.4f}, max={st['mx']:.4f}, "
              f"X0={st['A'][0]:.1f}")
    return {"stats": stats, "N": N, "seed": SEED_RAND}


# ==================================================================
# 5. Гистограмма спреда N = 8 (40320 перестановок)
# ==================================================================
def fig5_flat_hist_N8() -> dict:
    N = 8
    perms = np.array(list(permutations(range(N))), dtype=float)
    W = 2.0 * perms / (N - 1) - 1.0
    W -= W.mean(axis=1, keepdims=True)
    A = np.abs(np.fft.fft(W, axis=1))[:, 1:]
    spread = A.max(axis=1) - A.min(axis=1)
    imin = int(np.argmin(spread))
    smin = float(spread[imin])
    best = perms[imin].astype(int).tolist()
    sel = np.isclose(spread, smin, atol=1e-12)
    n_min = int(sel.sum())
    expected = math.sqrt((200.0 + 4.0 * math.sqrt(2.0)) / 49.0) - 12.0 / 7.0
    assert abs(smin - expected) < 1e-12, (smin, expected)

    def idx_of(x):
        return int(np.where((perms == np.array(x, float)).all(axis=1))[0][0])

    ex1, ex2 = [7, 2, 4, 6, 5, 3, 1, 0], [4, 3, 7, 2, 5, 6, 1, 0]
    for x in (ex1, ex2):
        assert np.isclose(spread[idx_of(x)], smin, atol=1e-12)
    level2 = 0.389988666192
    n2 = int(np.isclose(spread, level2, atol=1e-9).sum())
    med = float(np.median(spread)); mean = float(spread.mean())
    p1 = float(np.percentile(spread, 1)); p99 = float(np.percentile(spread, 99))
    n_lt_05 = int((spread < 0.5).sum())

    fig = plt.figure(figsize=(13.4, 8.4))
    gs = fig.add_gridspec(1, 1, left=0.085, right=0.985, top=0.875, bottom=0.335)
    fig.suptitle("Спред неоднородности спектра по всем 40320 перестановкам N = 8",
                 fontsize=16.5, y=0.965)
    ax = fig.add_subplot(gs[0, 0])
    bins = np.arange(0.28, 2.78, 0.025)
    ax.hist(spread, bins=bins, color="#8ab4d8", edgecolor="white", lw=0.5)
    ax.set_yscale("log")
    ax.axvline(smin, color="tab:red", lw=2.6)
    ax.axvline(level2, color="tab:green", lw=1.8, ls="--")
    ax.set_xlabel("спред = max|X_k| − min|X_k|  (k = 1…7; окно wₙ = 2xₙ/7 − 1)")
    ax.set_ylabel("число перестановок (лог. шкала)")
    ax.set_title("гистограмма спреда (40320 = 8! окон)", fontsize=14.5)
    ax.annotate(f"минимум = {smin:.6f}\n{n_min} окон, 2 класса\nпримеры: {ex1}\n"
                f"и {ex2}\n(целевой 0 недостижим:\nτ = T_d = 92 не реализуется)",
                xy=(smin, 30), xycoords="data", xytext=(0.035, 0.44), textcoords="axes fraction",
                fontsize=11.5, arrowprops=dict(arrowstyle="->", lw=1.6, color="tab:red"),
                bbox=dict(boxstyle="round,pad=0.40", fc="white", ec="tab:red"), zorder=6)
    ax.annotate(f"2-й уровень = {level2:.6f}\n({n2} окон)",
                xy=(level2, 30), xycoords="data", xytext=(0.47, 0.60), textcoords="axes fraction",
                fontsize=11.5, arrowprops=dict(arrowstyle="->", lw=1.4, color="tab:green"),
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="tab:green"), zorder=6)
    ax.annotate(f"медиана = {med:.4f}\nсреднее = {mean:.4f}",
                xy=(med, 30), xycoords="data", xytext=(0.35, 0.28), textcoords="axes fraction",
                fontsize=11.5, arrowprops=dict(arrowstyle="->", lw=1.4, color="0.35"),
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.7"), zorder=6)
    ax.set_xlim(0.28, 2.78)
    ax.set_ylim(0.7, 3e4)

    axins = ax.inset_axes([0.60, 0.53, 0.38, 0.44])
    wb = W[idx_of(ex1)]
    Ab = np.abs(np.fft.fft(wb))
    kk = np.arange(8)
    axins.bar(kk[1:], Ab[1:], color="tab:blue", width=0.62)
    c_flat = 8 * math.sqrt(3) / 7
    axins.axhline(c_flat, color="tab:red", ls="--", lw=1.8,
                  label=f"идеал плоскости: c = 8√3/7 = {c_flat:.4f}")
    axins.set_xticks(range(1, 8)); axins.tick_params(labelsize=11)
    axins.set_title(f"спектр лучшего окна {ex1}", fontsize=11)
    axins.set_ylabel("|X_k|", fontsize=11)
    axins.legend(fontsize=11, loc="lower center")
    axins.text(0.03, 0.97, f"разброс = {float(spread[idx_of(ex1)]):.4f}",
               transform=axins.transAxes, va="top", fontsize=11)

    fig.text(0.085, 0.245,
             f"ПЛОСКИХ НЕТ: 0 из 40320 (спред < 1e-9 не достигается).  ЛУЧШИЙ СПРЕД = {smin:.6f} "
             f"({n_min} окон в 2 классах).",
             fontsize=13.5, weight="bold")
    fig.text(0.085, 0.195,
             f"статистика: минимум {smin:.6f} · медиана {med:.4f} · среднее {mean:.4f} · "
             f"1 % квантиль {p1:.4f} · 99 % {p99:.4f} · окон < 0.5: {n_lt_05}",
             fontsize=11.5, color="0.25")
    fig.text(0.085, 0.145,
             "точный критерий (лемма W2-F1): плоскость ⟺ T_d = Σ xₙxₙ₊d ≡ 92 для d = 1…4; "
             "минимум max_d|T_d − 92| = 2.",
             fontsize=11.5, color="0.25")
    fig.text(0.085, 0.095,
             "окна перестановочные x = (0…7), wₙ = 2xₙ/7 − 1 (центрированные).",
             fontsize=11.5, color="0.25")
    fig.text(0.085, 0.050,
             "сравнение: лучшее окно N = 9 даёт спред 0.143 (в 2.3 раза ближе к плоскости, чем N = 8).",
             fontsize=11.5, color="0.25")
    fig.text(0.085, 0.012,
             "источник: wnw_flat_smallN_report.md, wnw_fclass_n8_report.md; "
             "аргмин по всем 40320 пересчитан заново (без кэша).",
             fontsize=11.5, color="0.45")

    save(fig, "vis2_flat_hist_N8.png")
    print(f"[5] min спред = {smin:.6f} ({n_min} окон), пример {best}; 2-й уровень {level2} ({n2} окон); "
          f"медиана {med:.4f}; среднее {mean:.4f}; p1 {p1:.4f}; p99 {p99:.4f}; <0.5: {n_lt_05}")
    return dict(smin=smin, n_min=n_min, best=best, level2=level2, n2=n2, med=med, mean=mean,
                p1=p1, p99=p99, n_lt_05=n_lt_05, ex1=ex1, ex2=ex2, expected=expected)


# ==================================================================
# 6. Галерея спектров цифр периодов 1/p
# ==================================================================
def fig6_spectra_gallery() -> dict:
    ps = [7, 11, 13, 17, 19, 23]
    data = []
    for p in ps:
        s = period_digits(p)
        d = np.array([int(c) for c in s], float)
        dc = d - d.mean()
        A = np.abs(np.fft.fft(dc))
        kk = np.arange(1, len(s))
        data.append(dict(p=p, s=s, T=len(s), d=d, A=A, k=kk, mean=float(d.mean()),
                         mx=float(A[kk].max()), kx=int(kk[int(np.argmax(A[kk]))]),
                         mn=float(A[kk].min())))

    fig = plt.figure(figsize=(16.2, 9.2))
    gs = fig.add_gridspec(2, 3, hspace=0.47, wspace=0.20, left=0.05, right=0.985,
                          top=0.875, bottom=0.165)
    fig.suptitle("Спектры |X_k| цифр периодов 1/p (цифры центрированы): p = 7, 11, 13, 17, 19, 23",
                 fontsize=16.5, y=0.96)
    for i, dd in enumerate(data):
        ax = fig.add_subplot(gs[i // 3, i % 3])
        ax.bar(dd["k"], dd["A"][dd["k"]], color="#7aa6c2", width=0.62, zorder=3)
        ax.plot(dd["k"], dd["A"][dd["k"]], "-o", color="tab:red", ms=5.5, lw=1.2, zorder=4)
        ax.axhline(dd["mx"], color="0.45", ls=":", lw=1.1)
        ax.set_xlabel("k — номер частоты")
        ax.set_ylabel("|X_k|" if i % 3 == 0 else "")
        ax.set_title(f"1/{dd['p']}: период {dd['s']}  (T = {dd['T']})", fontsize=13)
        ax.set_xticks(dd["k"])
        ax.set_xticklabels([str(v) for v in dd["k"]], fontsize=11)
        ax.set_ylim(0, dd["mx"] * 1.32)
        ax.text(0.97, 0.95,
                f"T = {dd['T']}, средняя цифра = {dd['mean']:.2f}\n"
                f"max |X_k| = {dd['mx']:.3f} (k = {dd['kx']})\nmin |X_k| = {dd['mn']:.3f}",
                transform=ax.transAxes, ha="right", va="top", fontsize=11,
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="0.8"))

    fig.text(0.05, 0.085,
             "цифры периода центрированы (вычтено среднее) ⇒ X_0 = 0; вещественность ⇒ |X_k| = |X_(T−k)| "
             "(видно по симметрии «гребёнки»).",
             fontsize=11.5, color="0.25")
    fig.text(0.05, 0.034,
             "T = ord_p(10): 6 · 2 · 6 · 16 · 18 · 22;  1/7 и 1/13 — период 6 цифр, у 1/11 период «09» всего "
             "из 2 цифр (одна пара частот).",
             fontsize=11.5, color="0.25")

    save(fig, "vis2_spectra_gallery.png")
    print("[6]", [(dd["p"], dd["T"], round(dd["mx"], 3), dd["kx"]) for dd in data])
    return {"data": data}


# ==================================================================
# 7. Фазовые спирали arg(X_k)
# ==================================================================
def fig7_phase_spirals() -> dict:
    N = 64
    n = np.arange(N)
    rng = np.random.default_rng(SEED_RAND)
    w_rand = 2.0 * rng.permutation(N) / (N - 1) - 1.0
    w_chu = np.exp(1j * np.pi * n * n / N)
    w_saw = 2.0 * n / (N - 1) - 1.0
    fams = [("(а) случайная перестановка", w_rand, "0.5615·(noise)"),
            ("(б) Chu (Zadoff–Chu)", w_chu, None),
            ("(в) пила", w_saw, None)]
    data = []
    kk = np.arange(1, N)
    for title, w, _ in fams:
        X = np.fft.fft(w)
        th = np.angle(X)[1:]
        rr = kk / (N - 1.0)
        data.append(dict(title=title, th=th, rr=rr))

    # точные законы
    Xc = np.fft.fft(w_chu); th_c = np.angle(Xc)[1:]
    resid_c = np.angle(Xc[1:] * np.exp(1j * np.pi * kk ** 2 / N))
    dev_c = float(np.abs(np.angle(np.exp(1j * (resid_c - np.angle(np.exp(1j * resid_c).mean()))))).max())
    Xs = np.fft.fft(w_saw); law_s = np.pi / 2 + np.pi * kk / N
    resid_s = np.angle(Xs[1:]) - law_s
    dev_s = float(np.abs(np.angle(np.exp(1j * resid_s))).max())
    th_r = data[0]["th"]
    Rmean = float(np.abs(np.exp(1j * th_r).mean()))
    assert dev_c < 1e-9 and dev_s < 1e-9

    fig = plt.figure(figsize=(16.6, 6.8))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 0.045], wspace=0.30,
                          left=0.035, right=0.93, top=0.845, bottom=0.14)
    fig.suptitle("Фазовые «спирали»: arg(X_k) в полярных координатах, радиус = k/(N−1) (N = 64)",
                 fontsize=16.5, y=0.965)
    ks = np.arange(1, N)
    norm = mcolors.Normalize(vmin=1, vmax=N - 1)
    cmap = plt.get_cmap("plasma")
    axes = []
    for i, d in enumerate(data):
        ax = fig.add_subplot(gs[0, i], projection="polar")
        axes.append(ax)
        ax.plot(d["th"], d["rr"], "-", color="0.85", lw=1.0, zorder=1)
        ax.scatter(d["th"], d["rr"], c=ks, cmap=cmap, norm=norm, s=30, zorder=3,
                   edgecolors="none")
        ax.set_title(d["title"], fontsize=14, pad=16)
        ax.set_ylim(0, 1.02)
        ax.set_yticks([0.25, 0.5, 0.75, 1.0])
        ax.set_yticklabels(["16", "32", "48", "64"], fontsize=11)
        ax.tick_params(labelsize=11)
    axes[0].annotate("k = 1", xy=(data[0]["th"][0], 1 / 63), xytext=(data[0]["th"][0] + 0.2, 0.22),
                     fontsize=11.5, arrowprops=dict(arrowstyle="->", lw=1.2))
    axes[1].annotate("k = 1", xy=(data[1]["th"][0], 1 / 63), xytext=(data[1]["th"][0] - 0.3, 0.2),
                     fontsize=11.5, arrowprops=dict(arrowstyle="->", lw=1.2))
    axes[2].annotate("k = 1", xy=(data[2]["th"][0], 1 / 63), xytext=(data[2]["th"][0], 0.3),
                     fontsize=11.5, arrowprops=dict(arrowstyle="->", lw=1.2))
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=fig.add_subplot(gs[0, 3]),
                 label="k — номер частоты (радиус = k/63)")

    fig.text(0.035, 0.088,
             f"случайное окно: углы ≈ равномерны, |средняя результирующая| = {Rmean:.3f} "
             f"(ожидание 1/√63 = 0.126); симметрия θ₆₄₋ₖ = −θₖ (вещественное окно).",
             fontsize=11.5, color="0.2")
    fig.text(0.035, 0.050,
             f"Chu: точный квадратичный закон arg X_k = φ₀ − πk²/64 (макс. откл. {dev_c:.1e} рад) — "
             "плотная «раковина».",
             fontsize=11.5, color="0.2")
    fig.text(0.035, 0.012,
             f"Пила: точный линейный закон arg X_k = π/2 + πk/64 (откл. {dev_s:.1e} рад) — "
             "архимедова спираль.",
             fontsize=11.5, color="0.2")

    save(fig, "vis2_phase_spirals.png")
    print(f"[7] Rmean(random)={Rmean:.4f}; dev_chu={dev_c:.2e}; dev_saw={dev_s:.2e}")
    return dict(Rmean=Rmean, dev_c=dev_c, dev_s=dev_s)


# ==================================================================
# 8. Треугольники остатков R_n = (10^n−1)/9 mod p
# ==================================================================
def fig8_repunit_triangle() -> dict:
    NT, NROWS = 30, 30
    inv9 = {p: pow(9, -1, p) for p in (7, 13)}
    res = {p: [ (pow(10, nn, p) - 1) * inv9[p] % p for nn in range(1, NROWS + 1)] for p in (7, 13)}
    for p in (7, 13):
        for nn in range(1, NROWS + 1):
            assert res[p][nn - 1] == ((10 ** nn - 1) // 9) % p
        for nn in range(1, NROWS - 5):
            assert res[p][nn + 5] == res[p][nn - 1]
        assert res[p][5] == 0 and ((10 ** 6 - 1) // 9) % p == 0

    fig = plt.figure(figsize=(15.6, 9.0))
    gs = fig.add_gridspec(1, 2, wspace=0.22, left=0.05, right=0.90, top=0.86, bottom=0.15)
    fig.suptitle("Треугольник остатков Rₙ = (10ⁿ−1)/9 mod p: период 6 строк, повтор выделен рамками",
                 fontsize=16.5, y=0.955)
    cmap = plt.get_cmap("viridis")
    titles = {7: "(а) p = 7:  цикл 1 → 4 → 6 → 5 → 2 → 0",
              13: "(б) p = 13:  цикл 1 → 11 → 7 → 6 → 9 → 0"}
    notes = {7: "R₆ = 111111 = 7·15873  ⇒  R₆ ≡ 0 (mod 7)",
             13: "R₆ = 111111 = 13·8547  ⇒  R₆ ≡ 0 (mod 13)"}
    for j, p in enumerate((7, 13)):
        ax = fig.add_subplot(gs[0, j])
        ax.set_aspect("equal")
        ax.set_xlim(-0.7, NROWS + 0.7)
        ax.set_ylim(-NROWS - 0.7, 0.7)
        norm = mcolors.Normalize(0, p - 1)
        for nn in range(1, NROWS + 1):
            rr = res[p][nn - 1]
            x0, x1 = 0.5, nn + 0.5
            ax.add_patch(Rectangle((x0, -nn - 0.5), x1 - x0, 1.0,
                                   facecolor=cmap(rr / (p - 1)), edgecolor="white", lw=0.7))
        # рамки периодов (шестёрки строк)
        for g0 in range(1, NROWS + 1, 6):
            g1 = min(g0 + 5, NROWS)
            first = (g0 == 1)
            ax.add_patch(Rectangle((0.5, -g1 - 0.5), g1, g1 - g0 + 1, fill=False,
                                   edgecolor="black" if first else "0.45",
                                   lw=2.6 if first else 1.2, zorder=5))
        ax.annotate("", xy=(-0.35, -6.8), xytext=(-0.35, -1.2),
                    arrowprops=dict(arrowstyle="-|>", color="0.3", lw=1.8))
        ax.text(-0.42, -4.0, "n → n+6", rotation=90, fontsize=11, va="center", ha="right", color="0.3")
        ax.set_xticks([0.5, 6.5, 12.5, 18.5, 24.5, 30.5])
        ax.set_xticklabels(["0", "6", "12", "18", "24", "30"], fontsize=11)
        ax.set_yticks([-5, -10, -15, -20, -25, -30])
        ax.set_yticklabels(["5", "10", "15", "20", "25", "30"], fontsize=11)
        ax.set_xlabel("j — сколько единиц от начала блока")
        ax.set_ylabel("n — число единиц в Rₙ (номер строки)")
        ax.set_title(titles[p], fontsize=14)
        ax.grid(False)
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, pad=0.02, shrink=0.72)
        cb.set_label(f"Rₙ mod {p}", fontsize=11.5)
        cb.ax.tick_params(labelsize=11)
        cb.set_ticks(list(range(0, p, 1 if p == 7 else 3)))
        ax.text(0.02, 0.02, notes[p], transform=ax.transAxes, fontsize=11.5,
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.8"))

    fig.text(0.05, 0.10,
             "Rₙ₊₆ = Rₙ (mod p): 10⁶ ≡ 1 и R₆ ≡ 0 (mod p) ⇒ остатки повторяются блоками по 6 строк "
             "(на 30 строках — ровно 5 периодов).",
             fontsize=12, color="0.2")
    fig.text(0.05, 0.06,
             "цвет = Rₙ (нормировано на p−1); чёрная рамка — первый период n = 1…6, серые — его повторения "
             "n = 7…12, 13…18, 19…24, 25…30.",
             fontsize=12, color="0.2")
    fig.text(0.05, 0.02,
             "через каждые 6 единиц число 111111 делится и на 7, и на 13 (111111 = 3·7·11·13·37) — "
             "обе цепочки обнуляются одновременно.",
             fontsize=12, color="0.45")

    save(fig, "vis2_repunit_triangle.png")
    print("[8] p=7 цикл:", res[7][:6], "| p=13 цикл:", res[13][:6])
    return {"res7": res[7], "res13": res[13]}


# ==================================================================
# 9. Сетка Улама: простые по индексу рептенда k
# ==================================================================
def fig9_ulam_kind() -> dict:
    N = 60
    pts = [(0, 0)]
    x = y = 0
    d = 0
    dirs = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    seg = 1
    while len(pts) < N * N:
        for _ in range(2):
            dx, dy = dirs[d % 4]
            for _ in range(seg):
                if len(pts) >= N * N:
                    break
                x += dx; y += dy
                pts.append((x, y))
            d += 1
            if len(pts) >= N * N:
                break
        seg += 1
    assert len(pts) == N * N == len(set(pts))
    xs = [q[0] for q in pts]; ys = [q[1] for q in pts]
    x0, y0 = min(xs), min(ys)
    grid = np.zeros((N, N), dtype=int)
    for i, (px, py) in enumerate(pts):
        grid[N - 1 - (py - y0), px - x0] = i + 1

    isp = sieve(N * N)
    npr = int(isp[1:].sum())
    CAT = 9  # 0 составные/1; 1 особые 2,5; 2..8 → k=1..6, 7+
    colmap = np.zeros((N, N), dtype=int)
    kinds = {}
    for r in range(N):
        for c in range(N):
            val = int(grid[r, c])
            if val < 2 or not isp[val]:
                colmap[r, c] = 0
            elif val in (2, 5):
                colmap[r, c] = 1
            else:
                k = (val - 1) // mult_order(10 % val, val)
                colmap[r, c] = min(2 + (k - 1), 8)
                kinds[k] = kinds.get(k, 0) + 1
    colors = ["#f2f2f2", "#8c8c8c", "#d62728", "#ff7f0e", "#bcbd22",
              "#2ca02c", "#17becf", "#1f77b4", "#9467bd"]
    labels = ["составные и 1", "2 и 5 (10 ≡ 0, конечная дробь)",
              "k = 1 — полный рептенд", "k = 2", "k = 3", "k = 4", "k = 5", "k = 6", "k ≥ 7"]
    cmap = mcolors.ListedColormap(colors)
    norm = mcolors.BoundaryNorm(np.arange(-0.5, CAT + 0.5), CAT)
    c1 = kinds.get(1, 0)

    fig = plt.figure(figsize=(14.6, 10.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.30], wspace=0.03,
                          left=0.045, right=0.975, top=0.885, bottom=0.10)
    fig.suptitle("Сетка Улама 60×60 (n ≤ 3600): простые окрашены по индексу рептенда "
                 "k = (p−1)/ord_p(10)", fontsize=16.5, y=0.965)
    ax = fig.add_subplot(gs[0, 0])
    ax.imshow(colmap, cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    ax.set_title("спираль Улама: 1 в центре, обход по квадратам", fontsize=13)
    axl = fig.add_subplot(gs[0, 1])
    axl.axis("off")
    handles = [Patch(facecolor=colors[i], edgecolor="0.6", label=labels[i]) for i in range(CAT)]
    axl.legend(handles=handles, loc="center left", fontsize=12, frameon=True,
               title="индекс рептенда k", title_fontsize=13)
    cnt = "\n".join(f"k = {k}:  {v}" for k, v in sorted(kinds.items()) if k <= 5)
    axl.text(0.02, 0.10,
             f"всего простых p ≤ 3600: {npr}\n"
             f"k = 1 (полный рептенд): {c1}\n({c1 / npr:.0%} простых)\n"
             f"{cnt}\n"
             f"...\n"
             "k = (p−1)/ord_p(10) —\nчисло независимых циклов\nразложения 1/p",
             fontsize=11.5, va="bottom", ha="left", family="DejaVu Sans",
             bbox=dict(boxstyle="round,pad=0.42", fc="#f7f7f7", ec="0.75"))

    save(fig, "vis2_ulam_kind.png")
    print(f"[9] простых ≤ 3600: {npr}; к=1: {c1}; категории: {sorted(kinds.items())}")
    return dict(npr=npr, c1=c1, kinds=kinds)


# ==================================================================
# 10. SFM: бары
# ==================================================================
def fig10_sfm_bars() -> dict:
    N = 64
    n = np.arange(N)
    rng = np.random.default_rng(SEED_RAND)
    w_rand = 2.0 * rng.permutation(N) / (N - 1) - 1.0
    w_chu = np.exp(1j * np.pi * n * n / N)
    w_leg = legendre_chi(61)
    w_saw = 2.0 * n / (N - 1) - 1.0
    w_delta = np.zeros(N); w_delta[0] = 1.0
    w_delta = w_delta - w_delta.mean()
    names = ["случайная\nперестановка (N = 64)", "Chu\n(N = 64)", "Лежандр χ\n(p = 61)",
             "пила\n(N = 64)", "δ-окно\n(N = 64)"]
    vals = [sfm(np.abs(np.fft.fft(w))) for w in (w_rand, w_chu, w_leg, w_saw, w_delta)]
    cols = ["tab:blue", "tab:green", "tab:red", "tab:orange", "tab:purple"]
    assert abs(vals[3] - 0.161776) < 1e-4 and abs(vals[0] - 0.54732) < 1e-3
    assert abs(vals[1] - 1.0) < 1e-12 and abs(vals[2] - 1.0) < 1e-9 and abs(vals[4] - 1.0) < 1e-12

    fig = plt.figure(figsize=(11.8, 7.2))
    ax = fig.add_axes([0.095, 0.20, 0.885, 0.68])
    xs = np.arange(5)
    ax.bar(xs, vals, color=cols, width=0.62, zorder=3)
    ax.axhline(E_GAMMA, color="black", ls="--", lw=2.2, zorder=4)
    ax.text(4.52, E_GAMMA + 0.012, f"e^(−γ) = {E_GAMMA:.4f}", fontsize=12.5, ha="right", va="bottom")
    for x0, v in zip(xs, vals):
        ax.text(x0, v + 0.025, f"{v:.4f}", ha="center", va="bottom", fontsize=12.5, weight="bold")
    ax.annotate("случайная перестановка ≈ e^(−γ)\n(0.5473 против 0.5615: −2.5 %)",
                xy=(0, vals[0]), xytext=(0.25, 0.30), fontsize=11.5,
                arrowprops=dict(arrowstyle="->", lw=1.5), bbox=dict(boxstyle="round,pad=0.35",
                                                                    fc="white", ec="0.7"))
    ax.set_xticks(xs); ax.set_xticklabels(names, fontsize=11.5)
    ax.set_ylabel("SFM = GM/AM мощностей |X_k|², k ≠ 0")
    ax.set_ylim(0, 1.16)
    ax.set_title("Спектральная плоскостность SFM: случайный шум скользит по e^(−γ); Chu, Лежандр, δ — ровно 1",
                 fontsize=14.5)
    fig.text(0.095, 0.10,
             "Chu |X_k| = √N и χ Лежандра |X_k| = √p дают все бины одинаковыми ⇒ GM = AM ⇒ SFM = 1; "
             "δ-окно даёт |X_k| = 1 — тоже",
             fontsize=11.5, color="0.2")
    fig.text(0.095, 0.062,
             "пила: |X_k| ~ 1/((N−1)·sin(πk/N)) — сильный спад, SFM = 0.1618 (в 3.4 раза ниже случайной).",
             fontsize=11.5, color="0.2")
    fig.text(0.095, 0.022,
             f"seed случайной перестановки = {SEED_RAND}; SFM = 0.54732 совпадает с vis_meta.txt первой партии.",
             fontsize=11.5, color="0.45")

    save(fig, "vis2_sfm_bars.png")
    print(f"[10] SFM: random={vals[0]:.5f}, chu={vals[1]:.7f}, leg={vals[2]:.7f}, "
          f"saw={vals[3]:.5f}, delta={vals[4]:.7f}; e^-γ={E_GAMMA:.5f}")
    return dict(names=names, vals=vals, egam=E_GAMMA)


# ==================================================================
# vis2_meta.txt
# ==================================================================
def write_meta(r: dict) -> Path:
    L: list[str] = []
    A = L.append
    A("VIS2_META — числа ко второй партии визуальных листов (VIS2)")
    A(f"генератор: ath/research/vis2_gen.py | {sys.version.split()[0]} | "
      f"numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    A(f"прогон: {time.strftime('%Y-%m-%d %H:%M:%S')} | dpi = 150 | подписи ≥ 11 pt")
    A("числа воспроизводимы; в спорных случаях сверять с этим файлом, а не с подписями на картинках")
    A("")
    A("=" * 78)
    A("[1] 10-АДИЧЕСКАЯ ПИРАМИДА 1/7: удвоение …142857 справа налево")
    A("=" * 78)
    for s in r["f1"]["steps"]:
        A(f"  шаг {s['i']}: {s['d']} × 2 + {s['c_in']} = {s['v']}  →  цифра {s['res']}, "
          f"перенос {s['c_out']}")
    A("  переносы по шагам: " + ", ".join(str(c) for c in r["f1"]["carries"]))
    A(f"  результат справа налево: 4,1,7,5,8,2 → {r['f1']['prod']};  проверка: 142857 × 2 = 285714")
    A("  10-адически: −1/7 = …142857; 2·(−1/7) = −2/7 = …285714 (тот же алгоритм по бесконечному периоду)")
    A("")
    A("=" * 78)
    A("[2] СЕМЕЙСТВО 1/p = A/(10^t − r): частичные суммы (точные дроби)")
    A("=" * 78)
    for d in r["f2"]["panels"]:
        c = d["cfg"]
        A(f"  1/{c['p']}:  A = {c['A']}, r = {c['r']}, t = {c['t']}, q = r/10^t = {c['r']}/{10 ** c['t']}"
          f" = {float(d['q']):.6g}")
        A(f"        10^t − r = {10 ** c['t'] - c['r']} = {c['p']}·{c['A']};  "
          f"первое слагаемое = {dec_exact(d['terms'][0])};  K = {c['K']}")
        A(f"        S_K = {float(d['S'][c['K']]):.17g};  1/{c['p']} − S_K = {float(d['errs'][-1]):.4e} "
          f"(≈ {-math.log10(float(d['errs'][-1])):.1f} верных знаков)")
        A(f"        что было бы у максимума: q^(K+1) = {float(d['q'] ** (c['K'] + 1)):.3e}")
    A("  все три решения — из таблицы «r ≤ 9» gp_142857_research.md §2.8; q управляет скоростью:")
    A("  q = 0.02 (13 членов → 22.9 знака) · q = 0.09 (21 член → 23.1 знака) · q = 4e−4 (9 членов → 31.8 знака)")
    A("")
    A("=" * 78)
    A("[3] МАТРИЦА ДПФ cos(2πkn/N)")
    A("=" * 78)
    A("  N = 64: интерференционный ковёр 64×64 (строки — частоты k, столбцы — позиции n)")
    A("  N = 12: та же матрица с числовыми значениями в клетках (144 клетки)")
    A("  контроль: M[0,n] ≡ 1; при k = N/2 строка знакопеременна (+1, −1, +1, −1, …); |cos| ≤ 1")
    A("")
    A("=" * 78)
    A("[4] ОКНА 256×32 И ИХ СПЕКТРЫ (N = 256)")
    A("=" * 78)
    for st in r["f4"]["stats"]:
        nm = st["name"].replace("\n", " ")
        A(f"  {nm}:  SFM = {st['sf']:.4f};  |X_k| = {st['mn']:.2f} … {st['mx']:.2f};  "
          f"X_0 = {st['A'][0]:.1f}")
    A(f"  seed случайной перестановки 0…255: {r['f4']['seed']}")
    A("  ни одно окно не плоское; пила падает ~1/k, случайная — рэлеевский шум, |sin|-Chu — гребёнка чирпа")
    A("")
    A("=" * 78)
    A("[5] N = 8: СПРЕД max|X| − min|X| ПО ВСЕМ 40320 ПЕРЕСТАНОВКАМ")
    A("=" * 78)
    f5 = r["f5"]
    A(f"  ПЛОСКИХ НЕТ (0 из 40320).  лучший спред = {f5['smin']:.6f}  в {f5['n_min']} окнах (2 класса)")
    A(f"  примеры лучших окон: {f5['ex1']} и {f5['ex2']}")
    A(f"  теоретическая проверка: sqrt((200+4·√2)/49) − 12/7 = {f5['expected']:.6f} (совпало)")
    A(f"  2-й уровень спреда = {f5['level2']:.6f} ({f5['n2']} окон)")
    A(f"  статистика: медиана {f5['med']:.4f}; среднее {f5['mean']:.4f}; p1 {f5['p1']:.4f}; "
      f"p99 {f5['p99']:.4f}; окон со спредом < 0.5: {f5['n_lt_05']}")
    A("  точный критерий: плоскость ⟺ T_d = Σ x_n x_{n+d} ≡ 92 (d = 1…4); min max|T_d − 92| = 2")
    A("")
    A("=" * 78)
    A("[6] СПЕКТРЫ ЦИФР ПЕРИОДОВ 1/p")
    A("=" * 78)
    for dd in r["f6"]["data"]:
        A(f"  1/{dd['p']}: период {dd['s']} (T = {dd['T']}, средняя цифра {dd['mean']:.2f}); "
          f"max |X_k| = {dd['mx']:.3f} (k = {dd['kx']}); min |X_k| = {dd['mn']:.3f}")
    A("  цифры центрированы (X_0 = 0); вещественность ⇒ |X_k| = |X_{T−k}|")
    A("")
    A("=" * 78)
    A("[7] ФАЗОВЫЕ СПИРАЛИ arg(X_k) (N = 64, радиус = k/63)")
    A("=" * 78)
    f7 = r["f7"]
    A(f"  случайное окно: |средняя результирующая| = {f7['Rmean']:.4f} (ожидание 1/√63 = 0.1260)")
    A(f"  Chu:  arg X_k = φ₀ − πk²/64 (квадратичный закон, макс. откл. {f7['dev_c']:.1e} рад)")
    A(f"  пила: arg X_k = π/2 + πk/64 (линейный закон, макс. откл. {f7['dev_s']:.1e} рад)")
    A("")
    A("=" * 78)
    A("[8] ТРЕУГОЛЬНИКИ ОСТАТКОВ R_n = (10^n−1)/9 mod p (n = 1…30)")
    A("=" * 78)
    A("  p = 7:  цикл  1 → 4 → 6 → 5 → 2 → 0 (длина 6);  R_6 = 111111 = 7·15873")
    A("  p = 13: цикл  1 → 11 → 7 → 6 → 9 → 0 (длина 6);  R_6 = 111111 = 13·8547")
    A("  R_{n+6} = R_n (mod p): 10^6 ≡ 1 и R_6 ≡ 0; на 30 строках — ровно 5 периодов")
    A("")
    A("=" * 78)
    A("[9] СЕТКА УЛАМА 60×60 (n ≤ 3600): ИНДЕКС РЕПТЕНДА k")
    A("=" * 78)
    f9 = r["f9"]
    A(f"  всего простых p ≤ 3600: {f9['npr']};  k = 1 (полный рептенд): {f9['c1']} "
      f"({f9['c1'] / f9['npr']:.1%})")
    for k, v in sorted(f9["kinds"].items()):
        if k <= 6:
            A(f"  k = {k}: {v}")
    A("  k = (p−1)/ord_p(10) — число независимых циклов разложения 1/p; 2 и 5 — особые (10 ≡ 0)")
    A("")
    A("=" * 78)
    A("[10] SFM: БАРЫ (GM/AM мощностей по k ≠ 0)")
    A("=" * 78)
    for nm, v in zip(r["f10"]["names"], r["f10"]["vals"]):
        A(f"  {nm.replace(chr(10), ' ')}:  SFM = {v:.6f}")
    A(f"  линия e^(−γ) = {r['f10']['egam']:.6f}; случайная перестановка: {r['f10']['vals'][0]:.4f} "
      f"(−{100 * (1 - r['f10']['vals'][0] / r['f10']['egam']):.1f} % от e^(−γ))")
    A("")
    path = OUTDIR / "vis2_meta.txt"
    OUTDIR.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[meta] {path} ({path.stat().st_size} bytes)")
    return path


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS2 ->", OUTDIR)
    print("python", sys.version.split()[0], "| numpy", np.__version__, "| matplotlib", matplotlib.__version__)
    from matplotlib import font_manager
    print("font:", font_manager.findfont("DejaVu Sans"))
    print("=" * 78)
    res = {}
    res["f1"] = fig1_10adic()
    res["f2"] = fig2_gp_family()
    res["f3"] = fig3_dft_matrix()
    res["f4"] = fig4_window_vs_random()
    res["f5"] = fig5_flat_hist_N8()
    res["f6"] = fig6_spectra_gallery()
    res["f7"] = fig7_phase_spirals()
    res["f8"] = fig8_repunit_triangle()
    res["f9"] = fig9_ulam_kind()
    res["f10"] = fig10_sfm_bars()
    write_meta(res)
    print("-" * 78)
    for p in SAVED:
        print(f"  {p.name}: {p.stat().st_size} bytes")
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
