#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS9 — «акварель спектров»: ансамблевый вид (N = 64).

Верхняя панель: 100 случайных перестановочных окон — |X_k| (k = 1..32) полупрозрачными
тонкими линиями (alpha = 0.12, единый «watercolor blue»). ПОВЕРХ жирно — четыре эталона:
    Chu (N = 64):            |X_k| = √64 = 8            (const);
    Лежандр χ (p = 61):      |X_k| = √61 ≈ 7.8102       (const; показан k = 1..30);
    пила w_n = 2n/(N−1)−1:   |X_k| = N/((N−1)·sin(πk/N)) — спад 20.70 → 1.02;
    δ-импульс (центрир.):    |X_k| = 1                 (const).

Нижняя панель: гистограмма max_{k≠0}|X_k| по 1000 окнам + вертикальные маркеры:
    Chu = 8.00 · «типичный max» (медиана) · «пиковый max» (максимум из 1000 окон).

Ансамбль СОГЛАСОВАН с E4 (ath/research/wnw_ensemble_stats.py):
seed = default_rng(20260913 + N) = default_rng(20260977), окна — первые 1000 из той же
последовательности (в E4 было M = 2000). Верхняя панель — первые 100 из этих 1000.
Поэтому числа сравнимы с ath/research/wnw_ensemble_stats_report.md без пересчёта.

Запуск:  python3.10 ath/research/vis9_watercolor.py
Выходы:  ath/docs/final/wnw/visuals/vis9_watercolor.png
         ath/research/vis9_report.md  (пишет агент по числам этого прогона)
Зависимости: numpy, matplotlib.
"""
from __future__ import annotations

import math
import time
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent                        # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals

N = 64
M_HIST = 1000            # окон для гистограммы (нижняя панель)
M_WATER = 100            # окон для «акварели» (верхняя панель; первые из 1000)
SEED_ENS = 20260913 + N  # = 20260977 — тот же seed, что в E4 (wnw_ensemble_stats.py)

WATER = "#4a7fb5"        # «watercolor blue» — единый цвет облака
WATER_EDGE = "#2f5f8f"
CHU_COL = "tab:green"
LEG_COL = "tab:red"
SAW_COL = "tab:orange"
DELTA_COL = "tab:purple"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.5,
    "axes.titlesize": 14.5,
    "axes.labelsize": 13,
    "xtick.labelsize": 11.5,
    "ytick.labelsize": 11.5,
    "legend.fontsize": 10.8,
    "mathtext.fontset": "dejavusans",
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": ":",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})


# ------------------------------------------------------------------ утилиты
def make_windows(n: int, m: int, seed: int) -> np.ndarray:
    """m равномерных случайных перестановок 0..n−1 -> окна w = 2p/(n−1)−1, центрированные.

    Процедура ИДЕНТИЧНА ath/research/wnw_ensemble_stats.py::make_windows
    (тот же порядок вызовов rng.permutation при том же seed ⇒ первые окна совпадают).
    """
    rng = np.random.default_rng(seed)
    W = np.empty((m, n), float)
    for i in range(m):
        p = rng.permutation(n)
        W[i] = 2.0 * p / (n - 1.0) - 1.0
    W -= W.mean(axis=1)[:, None]      # для перестановки mean(w) = 0 точно (контроль)
    return W


def legendre_chi(p: int) -> np.ndarray:
    """Символ Лежандра chi(n), n = 0..p−1 (chi(0) = 0, значения ±1)."""
    ch = np.zeros(p)
    for n in range(1, p):
        ch[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return ch


def hist_line(vals: np.ndarray, nbins: int, width: int = 72, nd: int = 4) -> list[str]:
    """Текстовая гистограмма (строки для отчёта)."""
    vals = np.asarray(vals, float)
    cnt, edges = np.histogram(vals, bins=nbins)
    cmax = max(int(cnt.max()), 1)
    out = [f"  гистограмма по [{edges[0]:.{nd}g}, {edges[-1]:.{nd}g}], {nbins} бинов:"]
    for c, l, r in zip(cnt, edges[:-1], edges[1:]):
        bar = "#" * int(round(width * c / cmax))
        out.append(f"    [{l:8.3f},{r:8.3f}) {c:4d} {bar}")
    return out


# ==================================================================
# основная фигура
# ==================================================================
def build() -> dict:
    t0 = time.time()
    n = np.arange(N)

    # ---------- ансамбль 1000 окон (совместим с E4) ----------
    W = make_windows(N, M_HIST, SEED_ENS)
    X = np.fft.fft(W, axis=1)
    A = np.abs(X)                       # (1000, 64)
    Afull = A[:, 1:]                    # k = 1..63
    Ah = A[:, 1:33]                     # k = 1..32 (односторонний, для «акварели»)
    ks_full = n[1:33].astype(float)

    # тождество Parseval для перестановочных окон: E|X_k|² = sigma²·N²/(N−1)
    sigma2 = (N + 1) / (3.0 * (N - 1))
    mu_ex = sigma2 * N * N / (N - 1)
    mu_emp = float((Afull ** 2).mean())
    assert abs(mu_emp / mu_ex - 1.0) < 1e-9, (mu_emp, mu_ex)

    # ---------- эталоны ----------
    w_saw = 2.0 * n / (N - 1) - 1.0
    A_saw = np.abs(np.fft.fft(w_saw))
    f_saw = N / ((N - 1) * np.sin(np.pi * ks_full / N))          # k = 1..32
    dev_saw = float(np.max(np.abs(A_saw[1:33] - f_saw)))
    assert dev_saw < 1e-9, dev_saw

    w_chu = np.exp(1j * np.pi * n * n / N)                        # Zadoff–Chu, N = 64
    A_chu = np.abs(np.fft.fft(w_chu))
    dev_chu = float(np.max(np.abs(A_chu - math.sqrt(N))))
    assert dev_chu < 1e-9, dev_chu

    p = 61
    w_leg = legendre_chi(p)
    A_leg = np.abs(np.fft.fft(w_leg))
    dev_leg = float(np.max(np.abs(A_leg[1:31] - math.sqrt(p))))   # k = 1..30
    assert dev_leg < 1e-9, dev_leg

    w_del = np.zeros(N)
    w_del[0] = 1.0
    w_del -= w_del.mean()
    A_del = np.abs(np.fft.fft(w_del))
    dev_del = float(np.max(np.abs(A_del[1:] - 1.0)))
    assert dev_del < 1e-12, dev_del

    # ---------- статистика нижней панели ----------
    mx = Afull.max(axis=1)                      # max_{k≠0}|X_k| по 1000 окнам
    meanM = float(mx.mean())
    medM = float(np.median(mx))
    stdM = float(mx.std(ddof=1))
    seM = stdM / math.sqrt(M_HIST)
    q = {f"q{k}": float(np.percentile(mx, k)) for k in (1, 5, 25, 50, 75, 95, 99)}
    mxmin, mxmax = float(mx.min()), float(mx.max())          # mxmax = «пиковый»
    skewM = float(np.mean((mx - meanM) ** 3) / stdM ** 3)

    # положения эталонов в распределении max
    frac_max_ge_chu = float(np.mean(mx >= math.sqrt(N)))     # доля окон, задевших уровень Chu=8
    frac_max_ge_leg = float(np.mean(mx >= math.sqrt(p)))     # уровень χ(61)=7.8102
    # …и по отдельным бинам (по всем 1000×63)
    frac_bins_ge_chu = float(np.mean(Afull >= math.sqrt(N)))
    frac_bins_ge_leg = float(np.mean(Afull >= math.sqrt(p)))
    bins_per_win_chu = 63.0 * frac_bins_ge_chu
    bins_per_win_leg = 63.0 * frac_bins_ge_leg

    # пила: поточечное сравнение кривой со случайными спектрами (k = 1..32 достаточно:
    # |X_{N−k}| = |X_k| и saw_{N−k} = saw_k)
    D = Ah - f_saw[None, :]
    frac_saw_any = float(np.mean(D.max(axis=1) >= 0.0))      # окно где-то перекрыло пилу
    dmax_over = float(D.max(axis=1).max())                   # макс. превышение над пилой
    dmax_med = float(np.median(D.max(axis=1)))
    frac_chu_under_saw1 = float(np.mean(Afull[:, 0] >= f_saw[0]))   # |X_1| >= 20.70
    saw_probe_ks = (2, 3, 4, 5, 8, 16)                               # где пила пересекает облако
    saw_probe = {k: (float(f_saw[k - 1]), float(np.mean(Afull[:, k - 1] >= f_saw[k - 1])))
                 for k in saw_probe_ks}

    # δ = 1: нижний хвост облака
    frac_bins_lt1 = float(np.mean(Afull < 1.0))
    frac_win_any_lt1 = float(np.mean((Afull < 1.0).any(axis=1)))
    frac_win_min_ge1 = float(np.mean(Afull.min(axis=1) >= 1.0))

    # биновые сводки облака
    bin_med = float(np.median(Afull))
    bin_q95 = float(np.percentile(Afull, 95))
    bin_q99 = float(np.percentile(Afull, 99))
    s = math.sqrt(mu_ex / 2)                                 # Rayleigh-масштаб бина (теория)
    bin_med_th = s * math.sqrt(2.0 * math.log(2.0))          # теория медианы бина
    bin_q95_th = s * math.sqrt(-2.0 * math.log(0.05))        # теория 95-го перцентиля бина

    # Gumbel-сверка с E4 (q-fit N=64: u=9.022, beta=0.972 при M=2000)
    u_fit, b_fit = 9.022, 0.972
    gum_max_1000 = u_fit + b_fit * math.log(M_HIST)          # ожидаемый максимум из 1000
    gum_med = u_fit + b_fit * math.log(math.log(2.0))        # медиана Gumbel(u, b)

    # исключение для отчёта: сколько окон имеют ВСЕ бины ниже 8 (Chu мажорирует окно)
    frac_all_below_chu = float(np.mean(mx < math.sqrt(N)))
    frac_all_below_leg = float(np.mean(mx < math.sqrt(p)))

    # ---------- рисунок ----------
    fig = plt.figure(figsize=(13.6, 10.8))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.52, 1.0], hspace=0.30,
                          left=0.072, right=0.976, top=0.905, bottom=0.165)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    # ---- (а) акварель ----
    for i in range(M_WATER):
        ax1.plot(ks_full, Ah[i], color=WATER, alpha=0.12, lw=0.85, zorder=2)
    ax1.plot(ks_full, np.full_like(ks_full, math.sqrt(N)), color=CHU_COL, lw=2.9,
             zorder=6, solid_capstyle="round")
    ax1.plot(ks_full[:30], np.full(30, math.sqrt(p)), color=LEG_COL, lw=2.9,
             zorder=6, solid_capstyle="round")
    ax1.plot(ks_full, f_saw, color=SAW_COL, lw=2.9, zorder=6)
    ax1.plot(ks_full, np.ones_like(ks_full), color=DELTA_COL, lw=2.6, zorder=6)

    ax1.set_xlim(0.5, 32.5)
    ax1.set_ylim(0.0, 22.4)
    ax1.set_xticks(np.arange(2, 33, 2))
    ax1.set_yticks(np.arange(0, 21, 4))
    ax1.set_xlabel("номер частоты k (односторонний спектр, k = 1…32)")
    ax1.set_ylabel("|X_k|")
    ax1.set_title("(а) «Акварель»: 100 случайных перестановочных окон (полупрозрачные линии, alpha = 0.12); "
                  "поверх — эталоны", fontsize=14, pad=9)

    handles = [
        Line2D([], [], color=WATER, alpha=0.55, lw=2.4,
               label="100 случайных перестановок · |X_k|, k = 1…32 (N = 64)"),
        Line2D([], [], color=CHU_COL, lw=2.9, label="Chu (N = 64): |X_k| = √64 = 8.00 = const"),
        Line2D([], [], color=LEG_COL, lw=2.9, label="Лежандр χ (p = 61): |X_k| = √61 = 7.81 = const (k = 1…30)"),
        Line2D([], [], color=SAW_COL, lw=2.9, label="пила: N/((N−1)·sin(πk/N)) — спад 20.70 → 1.02"),
        Line2D([], [], color=DELTA_COL, lw=2.6, label="δ-импульс (центрированный): |X_k| = 1.00 = const"),
    ]
    ax1.legend(handles=handles, loc="upper right", framealpha=0.94, borderpad=0.6)

    ax1.text(29.75, 8.38, "Chu: 8.00", color=CHU_COL, fontsize=10.8,
             ha="right", va="bottom", weight="bold")
    ax1.text(23.6, 7.14, "χ(61): 7.81", color=LEG_COL, fontsize=10.8,
             ha="right", va="top", weight="bold")
    ax1.text(2.35, 17.1, "пила: 20.70 → 1.02\n(гладкая ⇒ спад ~1/k)", color=SAW_COL,
             fontsize=10.8, ha="left", va="top")
    ax1.text(31.8, 1.46, "δ: 1.00", color=DELTA_COL, fontsize=10.8,
             ha="right", va="bottom", weight="bold",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.60))

    # ---- (б) гистограмма max ----
    lo = math.floor(mxmin * 10.0) / 10.0 - 0.05
    hi = math.ceil(mxmax * 10.0) / 10.0 + 0.05
    nbins = 30
    counts, edges = np.histogram(mx, bins=np.linspace(lo, hi, nbins + 1))
    width = edges[1] - edges[0]
    ax2.bar(edges[:-1], counts, width=width * 0.93, align="edge",
            color=WATER, alpha=0.78, edgecolor=WATER_EDGE, lw=0.6, zorder=3)

    ax2.axvline(math.sqrt(N), color=CHU_COL, ls="--", lw=2.6, zorder=5,
                label=f"Chu = {math.sqrt(N):.2f}")
    ax2.axvline(medM, color="#1f3b57", ls="-.", lw=2.6, zorder=5,
                label=f"типичный max (медиана) = {medM:.2f}")
    ax2.axvline(mxmax, color="#c0392b", ls=":", lw=3.0, zorder=5,
                label=f"пиковый max (за 1000 окон) = {mxmax:.2f}")

    ymax = float(counts.max())
    ax2.set_ylim(0, ymax * 1.22)
    ax2.set_xlim(edges[0], mxmax + 0.15)   # запас справа: «пиковый» не стоит на рамке
    ax2.set_xlabel("max$_{k\\neq0}$ |X$_k$|   (63 бина, N = 64; 1000 случайных перестановок)")
    ax2.set_ylabel("число окон")
    ax2.set_title("(б) Где эталоны внутри облака: распределение максимума спектра", fontsize=14, pad=9)
    ax2.legend(loc="upper right", framealpha=0.94, borderpad=0.55)

    ax2.annotate("", xy=(math.sqrt(N), ymax * 1.075), xytext=(medM, ymax * 1.075),
                 arrowprops=dict(arrowstyle="<->", lw=1.6, color="0.25"))
    ax2.text(0.5 * (math.sqrt(N) + medM), ymax * 1.095,
             f"медиана − Chu = {medM - math.sqrt(N):+.2f}",
             ha="center", va="bottom", fontsize=10.6, color="0.2",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.92))

    fig.suptitle("VIS9 · «Акварель спектров»: ансамбль случайных перестановочных окон против эталонов (N = 64)",
                 fontsize=16.5, y=0.975)

    l1 = (f"1000 окон (seed {SEED_ENS}, как в E4):  средний max = {meanM:.2f} ± {seM:.2f} · "
          f"медиана = {medM:.2f} · std = {stdM:.2f} · 5–95% = [{q['q5']:.2f}, {q['q95']:.2f}] · "
          f"пиковый = {mxmax:.2f} · мин = {mxmin:.2f}")
    l2 = (f"Эталоны внутри облака:  Chu = 8.00 — ниже типичного max: {100 * frac_max_ge_chu:.1f}% "
          f"окон задевают 8, и лишь {100 * frac_all_below_chu:.1f}% окон целиком ниже Chu;  "
          f"χ(61) = 7.81: {100 * frac_max_ge_leg:.1f}% окон.")
    l3 = (f"Медиана бина облака ≈ {bin_med:.2f} (теория Rayleigh {bin_med_th:.2f}), 95% бинов ≤ "
          f"{bin_q95:.2f};  δ = 1.00 — вне облака снизу: {100 * frac_win_any_lt1:.1f}% окон имеют бин < 1.")
    l4 = (f"Пила = 20.70 недостижима при k = 1 (0% окон); её хвост тонет в облаке — доля бинов выше "
          f"пилы: k = 3: {100 * saw_probe[3][1]:.1f}%, k = 4: {100 * saw_probe[4][1]:.1f}%, "
          f"k = 8: {100 * saw_probe[8][1]:.1f}%.")
    t1 = fig.text(0.072, 0.105, l1, fontsize=10.4, va="center")
    t2 = fig.text(0.072, 0.075, l2, fontsize=10.4, va="center")
    t3 = fig.text(0.072, 0.045, l3, fontsize=10.4, va="center")
    t4 = fig.text(0.072, 0.016, l4, fontsize=10.4, va="center")

    # контроль: строки не должны вылезать за правый край фигуры
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    for name, tt in (("l1", t1), ("l2", t2), ("l3", t3), ("l4", t4)):
        bb = tt.get_window_extent(renderer=rend)
        ok = bb.x1 <= fig.bbox.width - 2.0
        print(f"  [figtext] {name}: ширина {bb.width:.0f}px, правый край {bb.x1:.0f}/"
              f"{fig.bbox.width:.0f}px — {'OK' if ok else 'ПЕРЕПОЛНЕНИЕ (обрезано!)'}")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    path = OUTDIR / "vis9_watercolor.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)

    # ---------- печать чисел для отчёта ----------
    print("=" * 100)
    print("VIS9 «акварель спектров» — числа прогона")
    print(f"numpy {np.__version__}, matplotlib {matplotlib.__version__}; N = {N}; "
          f"seed = {SEED_ENS}; окон: акварель {M_WATER}, гистограмма {M_HIST}")
    print(f"[save] {path} ({path.stat().st_size} bytes), {time.time() - t0:.1f} с")
    print("=" * 100)
    print("\n[0] Контроль ансамбля и эталонов")
    print(f"  sigma^2 = {sigma2:.8f};  E|X_k|^2 (теория) = {mu_ex:.6f};  эмпирика = {mu_emp:.6f}; "
          f"отношение = {mu_emp / mu_ex:.12f}")
    print(f"  откл.: пила/формула ≤ {dev_saw:.1e}; Chu−√N ≤ {dev_chu:.1e}; "
          f"χ−√p ≤ {dev_leg:.1e}; δ−1 ≤ {dev_del:.1e}")
    print(f"  |X_0| max по окнам = {float(A[:, 0].max()):.2e} (DC-бин нулевой)")
    print("\n[1] max_{k≠0}|X_k| по 1000 окнам (нижняя панель)")
    print(f"  средний = {meanM:.5f} ± {seM:.5f} (SE) · медиана = {medM:.5f} · std = {stdM:.5f} · "
          f"асимметрия = {skewM:+.3f}")
    print(f"  квантили: 1% {q['q1']:.4f} | 5% {q['q5']:.4f} | 25% {q['q25']:.4f} | 50% {q['q50']:.4f} | "
          f"75% {q['q75']:.4f} | 95% {q['q95']:.4f} | 99% {q['q99']:.4f}")
    print(f"  минимум = {mxmin:.5f};  ПИКОВЫЙ (максимум) = {mxmax:.5f}")
    print(f"  сверка с E4 (M=2000): E[max] = 9.5832, std = 1.2470, [5,50,95]% = [7.92, 9.38, 11.84]")
    print(f"  Gumbel-подсказка (E4: u=9.022, β=0.972): медиана ≈ {gum_med:.2f}, "
          f"максимум из 1000 ≈ {gum_max_1000:.2f} (наблюдали {mxmax:.2f})")
    print("\n[2] Эталоны «внутри облака»")
    print(f"  Chu = 8.00:  окон с max ≥ 8: {100 * frac_max_ge_chu:.2f}%  (max < 8: {100 * frac_all_below_chu:.2f}%);")
    print(f"               бинов ≥ 8: {100 * frac_bins_ge_chu:.2f}%  (~{bins_per_win_chu:.2f} бина на окно)")
    print(f"  χ(61) = {math.sqrt(p):.4f}: окон с max ≥ √61: {100 * frac_max_ge_leg:.2f}%  (max < √61: {100 * frac_all_below_leg:.2f}%);")
    print(f"               бинов ≥ √61: {100 * frac_bins_ge_leg:.2f}%  (~{bins_per_win_leg:.2f} бина на окно)")
    print(f"  δ = 1.00:    бинов < 1: {100 * frac_bins_lt1:.3f}%;  окон с хотя бы одним бином < 1: "
          f"{100 * frac_win_any_lt1:.2f}%;  окон со всеми бинами ≥ 1: {100 * frac_win_min_ge1:.2f}%")
    print(f"  пила:        |X_1| ≥ saw_1 = {f_saw[0]:.3f}: {100 * frac_chu_under_saw1:.2f}% окон; "
          f"окон, перекрывших пилу хоть где-то (k=1..32): {100 * frac_saw_any:.2f}%;")
    print(f"               медиана превышения (max_k |X_k| − saw_k) = {dmax_med:+.3f}; "
          f"макс. превышение за 1000 окон = {dmax_over:+.3f}")
    print("               где пила тонет в облаке (доля бинов с |X_k| ≥ saw_k):")
    for k in saw_probe_ks:
        print(f"                 k = {k:2d}: saw_k = {saw_probe[k][0]:6.3f}, "
              f"бинов ≥ пилы = {100 * saw_probe[k][1]:5.2f}%")
    print(f"  облако по бинам: медиана = {bin_med:.4f} (Rayleigh-теория {bin_med_th:.4f}); "
          f"95% = {bin_q95:.4f} (теория {bin_q95_th:.4f}); 99% = {bin_q99:.4f}")
    print("\n[3] Распределение max|X_k| (для отчёта)")
    for line in hist_line(mx, nbins=nbins):
        print(line)
    print(f"  edges: [{', '.join(f'{e:.3f}' for e in edges)}]")
    print(f"  counts: {list(map(int, counts))}")
    print("=" * 100)

    return dict(path=path, mean=meanM, se=seM, med=medM, std=stdM, q=q, mn=mxmin, mxp=mxmax,
                skew=skewM, frac_chu=frac_max_ge_chu, frac_leg=frac_max_ge_leg,
                frac_bins_chu=frac_bins_ge_chu, frac_bins_leg=frac_bins_ge_leg,
                bins_win_chu=bins_per_win_chu, bins_win_leg=bins_per_win_leg,
                frac_delta=frac_win_any_lt1, frac_saw=frac_saw_any, dmax_med=dmax_med, saw_probe=saw_probe,
                dmax_over=dmax_over, bin_med=bin_med, bin_q95=bin_q95,
                counts=counts, edges=edges)


if __name__ == "__main__":
    build()
