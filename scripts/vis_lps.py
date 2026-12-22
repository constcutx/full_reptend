#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-LPS — визуальный лист спектров LPS-графов (крупно; дополнение к vis_ram_graphs).

Панели листа:
  (а) LPS X^{13,5} (p=13, q=5 → PGL(2,5), N = 120, d = 14): полный спектр
      120 точек (сортированный, ±14 ×1; ±4 ×34; ±2 ×25), линии ±2√13 = ±7.2111
      (граница Рамануджана), ±4 (max нетрив.), ±14 (тривиальные); врезка —
      кратности. Числа: max|λ| = 4.0000000000; отн. = 0.5547; Σλ² = 1680.
  (б) LPS X^{5,13} (p=5, q=13 → PGL(2,13), N = 2184, d = 6): гистограмма
      спектра (полные 2184 точки не рисуем), линии ±2√5 = ±4.4721360,
      max нетрив. ±4.2497208491 (кластер ×36), тривиальные ±6; врезка —
      хвост |λ| ∈ [4.23; 4.50]. Числа: отн. = 0.9503; запас 0.2224 = 4.97%.
  (в) Сравнение с границей 2√(d−1): LPS vs Пэли (q = 17, 29) vs циркулянты
      {10, 10⁻¹} (направленные — вырожденные; симметризованные — нарушения
      при p = 31, 61); масс-сканы (степенные множества p<5000; Пэли q<10⁴);
      врезка «выводы».

Источники чисел: ath/research/ramanujan_graphs.py (RAM-GRAPHS, 2026-09-13),
ramanujan_graphs_results.txt, vis_ram_graphs_metrics.json. Спектры LPS
пересчитаны независимо этим скриптом (тот же рецепт LPS); все ключевые числа
сверены ассертами.

Выход:
  ath/docs/final/wnw/visuals/vis_lps.png
  ath/research/vis_lps_metrics.json

Запуск: /usr/local/bin/python3.14 ath/research/vis_lps.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"
PNG_PATH = OUTDIR / "vis_lps.png"
METRICS = HERE / "vis_lps_metrics.json"

C_LPS = "#3b6ea5"
C_BOUND = "#d62728"
C_TRIV = "0.55"
C_MAX = "#e08214"
C_PALEY = "#2ca02c"
C_SYM = "#7a3b8f"
C_DIR = "#ff7f0e"
C_BAD = "#c1272d"
C_OK = "#4f9d4f"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.titlesize": 12.4,
    "axes.labelsize": 12.4,
    "xtick.labelsize": 11.0,
    "ytick.labelsize": 11.0,
    "legend.fontsize": 10.0,
    "mathtext.fontset": "dejavusans",
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": ":",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})


# ============================================================= LPS (копия из
# ath/research/ramanujan_graphs.py — тот же рецепт, независимый пересчёт)
def sqrt_m1(q):
    for i in range(1, q):
        if i * i % q == q - 1:
            return i
    raise ValueError("no sqrt(-1) mod %d" % q)


def reps_four_squares(p):
    reps = []
    r = math.isqrt(p)
    evens = [v for v in range(-r, r + 1) if v % 2 == 0]
    for a1 in evens:
        for a2 in evens:
            for a3 in evens:
                s = p - a1 * a1 - a2 * a2 - a3 * a3
                if s <= 0:
                    continue
                a0 = math.isqrt(s)
                if a0 * a0 == s and a0 % 2 == 1:
                    reps.append((a0, a1, a2, a3))
    return reps


def mat_mul(M, N, q):
    a, b, c, d = M
    e, f, g, h = N
    return ((a * e + b * g) % q, (a * f + b * h) % q,
            (c * e + d * g) % q, (c * f + d * h) % q)


def mat_norm(M, q):
    a, b, c, d = (x % q for x in M)
    for v in (a, b, c, d):
        if v:
            inv = pow(v, q - 2, q)
            return ((a * inv) % q, (b * inv) % q, (c * inv) % q, (d * inv) % q)
    raise ValueError("zero matrix")


def lps_generators(p, q):
    i = sqrt_m1(q)
    gens = set()
    for (a0, a1, a2, a3) in reps_four_squares(p):
        M = ((a0 + i * a1) % q, (a2 + i * a3) % q,
             (-a2 + i * a3) % q, (a0 - i * a1) % q)
        gens.add(mat_norm(M, q))
    return sorted(gens)


def build_group(gens, q):
    idm = (1, 0, 0, 1)
    idx = {idm: 0}
    order = [idm]
    head = 0
    while head < len(order):
        g = order[head]
        head += 1
        for s in gens:
            h = mat_norm(mat_mul(g, s, q), q)
            if h not in idx:
                idx[h] = len(order)
                order.append(h)
    return order, idx


def lps_build(p, q):
    reps = reps_four_squares(p)
    gens = lps_generators(p, q)
    order, idx = build_group(gens, q)
    N = len(order)
    d = len(gens)
    A = np.zeros((N, N))
    for s in gens:
        for x in range(N):
            A[x, idx[mat_norm(mat_mul(order[x], s, q), q)]] += 1.0
    return dict(reps=reps, gens=gens, N=N, d=d, A=A)


def lps_spectrum(A, d, label):
    ev = np.linalg.eigvalsh(A)
    N = A.shape[0]
    mask = np.abs(np.abs(ev) - d) < 1e-7
    nontr = ev[~mask]
    lam = float(np.max(np.abs(nontr)))
    bound = 2.0 * math.sqrt(d - 1)
    sym = float(np.max(np.abs(np.sort(ev) + np.sort(ev)[::-1])))
    assert abs(float((ev ** 2).sum()) - N * d) < 1e-5 * N * d
    assert abs(float(ev.sum())) < 1e-5 * N
    assert sym < 1e-9
    print(f"[{label}] N = {N}, d = {d}: max нетрив. |λ| = {lam:.10f}; "
          f"2√(d−1) = {bound:.10f}; отн. = {lam/bound:.6f}; "
          f"Σλ² = {float((ev**2).sum()):.3f} (ожид. {N*d}); "
          f"знако-симм. <= {sym:.1e}")
    return ev, lam, bound


# ============================================================ циркулянты/Пэли
def circ_row(p, S):
    row = np.zeros(p)
    for s in S:
        row[s % p] += 1.0
    return row


def symmetrize(p, S):
    T = set()
    for s in S:
        T.add(s % p)
        T.add((-s) % p)
    T.discard(0)
    return sorted(T)


def circ_dir_max(p):
    row = circ_row(p, [10 % p, pow(10, -1, p)])
    lam = np.abs(np.fft.fft(row))
    return float(lam[1:].max())


def circ_sym_max(p):
    T = symmetrize(p, [10 % p, pow(10, -1, p)])
    lam = np.real(np.fft.fft(circ_row(p, T)))
    return float(np.max(np.abs(lam[1:]))), len(T)


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def circulant_max_fft(p, S):
    return float(np.abs(np.fft.fft(circ_row(p, S)))[1:].max())


def paley_spectrum(q):
    row = np.zeros(q)
    for x in range(1, q):
        if pow(x, (q - 1) // 2, q) == 1:
            row[x] += 1.0
    return row, np.real(np.fft.fft(row))


# ================================================================= проверки
def run_checks():
    t0 = time.time()
    R: dict = {}

    # --- p = q = 5 невозможно (контроль из RAM-GRAPHS 1a)
    reps5 = reps_four_squares(5)
    i5 = sqrt_m1(5)
    dets = set()
    for (a0, a1, a2, a3) in reps5:
        M = ((a0 + i5 * a1) % 5, (a2 + i5 * a3) % 5,
             (-a2 + i5 * a3) % 5, (a0 - i5 * a1) % 5)
        dets.add((M[0] * M[3] - M[1] * M[2]) % 5)
    assert len(reps5) == 6 and dets == {0}, (len(reps5), dets)
    R["p_eq_q_5"] = dict(reps=len(reps5), dets=sorted(dets))

    # --- (а) X^{13,5}
    B135 = lps_build(13, 5)
    assert B135["N"] == 120 and B135["d"] == 14
    assert np.abs(B135["A"] - B135["A"].T).max() < 0.5
    ev135, lam135, bound135 = lps_spectrum(B135["A"], 14, "X^{13,5}")
    model135 = np.array([14.0, -14.0] + [4.0] * 34 + [-4.0] * 34 +
                        [2.0] * 25 + [-2.0] * 25)
    assert float(np.max(np.abs(np.sort(ev135) - np.sort(model135)))) < 1e-9
    assert abs(lam135 - 4.0) < 1e-9
    assert abs(lam135 / bound135 - 0.5547001962252316) < 1e-9
    R["lps135"] = dict(N=120, d=14, lam_max=lam135, bound=bound135,
                       ratio=lam135 / bound135,
                       spectrum={"+14": 1, "+4": 34, "+2": 25,
                                 "-2": 25, "-4": 34, "-14": 1})

    # --- (б) X^{5,13}
    B513 = lps_build(5, 13)
    assert B513["N"] == 2184 and B513["d"] == 6
    assert np.abs(B513["A"] - B513["A"].T).max() < 0.5
    ev513, lam513, bound513 = lps_spectrum(B513["A"], 6, "X^{5,13}")
    assert abs(lam513 - 4.249720849060794) < 1e-9
    assert abs(lam513 / bound513 - 0.9502664703898058) < 1e-9
    gap513 = bound513 - lam513
    assert abs(gap513 - 0.222415105939) < 1e-9

    def cnt(ev, val, tol=1e-6):
        return int(np.sum(np.abs(ev - val) < tol))

    c_top = cnt(ev513, 4.249720849060794)
    c_neg = cnt(ev513, -4.249720849060794)
    assert c_top == 36 and c_neg == 36, (c_top, c_neg)
    assert cnt(ev513, 4.246980) == 24 and cnt(ev513, -4.246980) == 24
    assert cnt(ev513, 3.694763) == 36 and cnt(ev513, -3.694763) == 36
    assert cnt(ev513, 3.561553) == 81 and cnt(ev513, -3.561553) == 81
    assert cnt(ev513, 6.0) == 1 and cnt(ev513, -6.0) == 1
    assert cnt(ev513, 2.0) == 96 and cnt(ev513, 1.0) == 66
    n_zero = int(np.sum(np.abs(ev513) < 1e-9))
    assert n_zero == 56
    assert abs(float(np.abs(ev513[np.abs(ev513) < 1e-9]).max()) - 4.92e-14) < 5e-14
    nontr513 = ev513[np.abs(np.abs(ev513) - 6.0) > 1e-7]
    n_ge = int(np.sum(np.abs(nontr513) > 4.24))
    assert n_ge == 120
    n_gt = int(np.sum(np.abs(nontr513) > 4.2497))
    assert n_gt == 72
    clusters = np.unique(np.round(ev513, 8), return_counts=True)
    assert len(clusters[0]) == 55
    cl_sorted = sorted(zip(clusters[0].tolist(), clusters[1].tolist()),
                       key=lambda t: -abs(t[0]))
    R["lps513"] = dict(N=2184, d=6, lam_max=lam513, bound=bound513,
                       ratio=lam513 / bound513, gap=gap513,
                       gap_frac=gap513 / bound513,
                       n_clusters=55, n_zero=n_zero,
                       zero_noise_max=float(np.abs(ev513[np.abs(ev513) < 1e-9]).max()),
                       n_ge_4p24=n_ge, n_gt_4p2497=n_gt,
                       top_clusters=[[v, c] for v, c in cl_sorted[:16]])

    # --- циркулянты {10, 10^-1}
    exp_dir = {17: 1.9659461993678036, 19: 1.9727226068054444,
               31: 1.9897386467837905, 61: 1.997348179769661}
    exp_sym = {17: 3.3429622932500296, 19: 3.3272857500569266,
               31: 3.507254892169372, 61: 3.9102312417647953}
    R["circ_dir"], R["circ_sym"] = {}, {}
    for p in (17, 19, 31, 61):
        dm = circ_dir_max(p)
        assert abs(dm - exp_dir[p]) < 1e-9
        assert abs(dm - 2 * math.cos(math.pi / p)) < 1e-12
        sm, dT = circ_sym_max(p)
        assert abs(sm - exp_sym[p]) < 1e-9 and dT == 4
        b3 = 2 * math.sqrt(3)
        R["circ_dir"][p] = dict(val=dm, bound=2.0, ratio=dm / 2.0)
        R["circ_sym"][p] = dict(val=sm, bound=b3, ratio=sm / b3,
                                violation=bool(sm > b3 + 1e-12))
    assert R["circ_sym"][17]["violation"] is False
    assert R["circ_sym"][19]["violation"] is False
    assert R["circ_sym"][31]["violation"] is True
    assert R["circ_sym"][61]["violation"] is True

    # масс-скан «степенных» множеств p < 5000 (как RAM-GRAPHS §2b)
    bad_lit = bad_sym = cnt_p = 0
    worst_lit = (0.0, None)
    worst_sym = (0.0, None)
    for p in primes_upto(5000):
        if p < 17:
            continue
        cnt_p += 1
        S = sorted({pow(10, k, p) for k in (1, 2, 3)} |
                   {pow(10, -k, p) for k in (1, 2, 3)})
        r = circulant_max_fft(p, S) / (2 * math.sqrt(5))
        if r > 1.0 + 1e-12:
            bad_lit += 1
        if r > worst_lit[0]:
            worst_lit = (r, p)
        T = symmetrize(p, S)
        rs = circulant_max_fft(p, T) / (2 * math.sqrt(len(T) - 1))
        if rs > 1.0 + 1e-12:
            bad_sym += 1
        if rs > worst_sym[0]:
            worst_sym = (rs, p)
    assert (cnt_p, bad_lit, bad_sym) == (663, 646, 652), (cnt_p, bad_lit, bad_sym)
    R["scan_powers"] = dict(primes=cnt_p, bad_lit=bad_lit, bad_sym=bad_sym,
                            worst_lit=[worst_lit[0], worst_lit[1]],
                            worst_sym=[worst_sym[0], worst_sym[1]])

    # --- Пэли q = 17, 29 + мост + скан q < 10^4
    for q in (17, 29):
        row, lam = paley_spectrum(q)
        d = (q - 1) // 2
        assert abs(lam[0] - d) < 1e-12
        nt = lam[1:]
        lam_plus = (-1 + math.sqrt(q)) / 2
        lam_minus = (-1 - math.sqrt(q)) / 2
        assert abs(nt.max() - lam_plus) < 1e-9
        assert abs(nt.min() - lam_minus) < 1e-9
        bound = 2 * math.sqrt(d - 1)
        if q == 17:
            dev = 0.0
            for j in range(1, q):
                chi = 1 if pow(j, (q - 1) // 2, q) == 1 else -1
                dev = max(dev, abs(lam[j] - (chi * math.sqrt(q) - 1) / 2))
            assert dev < 1e-12
            R["paley17"] = dict(q=17, d=d, lam_plus=lam_plus,
                                lam_minus=lam_minus,
                                max_nontr=float(np.max(np.abs(nt))),
                                bound=bound,
                                ratio=float(np.max(np.abs(nt)) / bound),
                                dev_bridge=dev)
        else:
            R["paley29"] = dict(q=29, d=d, lam_plus=lam_plus,
                                lam_minus=lam_minus,
                                max_nontr=float(np.max(np.abs(nt))),
                                bound=bound,
                                ratio=float(np.max(np.abs(nt)) / bound))
    cnt_q = bad_q = 0
    worst_q = (0.0, None)
    for q in primes_upto(10000):
        if q % 4 != 1:
            continue
        cnt_q += 1
        r = ((math.sqrt(q) + 1) / 2) / (2 * math.sqrt((q - 1) // 2 - 1))
        if r > worst_q[0]:
            worst_q = (r, q)
        if (math.sqrt(q) + 1) / 2 > math.sqrt(q - 5) + 1e-12:
            bad_q += 1
    assert cnt_q == 609 and bad_q == 1
    assert abs(worst_q[0] - 0.8090169943749475) < 1e-12 and worst_q[1] == 5
    R["scan_paley"] = dict(primes_q1mod4=cnt_q, worst=[worst_q[0], worst_q[1]],
                           bad_task_bound=bad_q,
                           asymptote=1 / (2 * math.sqrt(2)))

    R["elapsed_checks"] = time.time() - t0
    R["_ev135"] = ev135
    R["_ev513"] = ev513
    return R


# ================================================================ рисование
def build_figure(R: dict) -> "plt.Figure":
    ev135 = R["_ev135"]
    ev513 = R["_ev513"]
    lam135, bound135 = R["lps135"]["lam_max"], R["lps135"]["bound"]
    lam513, bound513 = R["lps513"]["lam_max"], R["lps513"]["bound"]

    fig = plt.figure(figsize=(17.6, 12.9))
    gs_top = fig.add_gridspec(1, 2, left=0.052, right=0.988, top=0.885,
                              bottom=0.537, wspace=0.135, width_ratios=[1.0, 1.04])
    gs_bot = fig.add_gridspec(1, 2, left=0.116, right=0.988, top=0.443,
                              bottom=0.100, wspace=0.10, width_ratios=[1.62, 1.0])

    fig.suptitle("VIS-LPS: СПЕКТРЫ LPS-ГРАФОВ И ГРАНИЦА РАМАНУДЖАНА — "
                 "X^{5,13} (N = 2184, d = 6) · X^{13,5} (N = 120, d = 14)",
                 fontsize=15.4, y=0.973)

    # ------------------------------------------------------------------ (а)
    axA = fig.add_subplot(gs_top[0, 0])
    xr = np.arange(1, ev135.size + 1)
    triv = np.abs(np.abs(ev135) - 14.0) < 1e-7
    axA.scatter(xr[~triv], ev135[~triv], s=14, color=C_LPS, zorder=5,
                label="нетривиальные λ (118 шт.)")
    axA.scatter(xr[triv], ev135[triv], s=32, marker="D", color="#8b1a1a",
                zorder=6, label="тривиальные ±14 (×1 каждый)")
    axA.axhline(14, color=C_TRIV, ls=":", lw=1.3, zorder=2)
    axA.axhline(-14, color=C_TRIV, ls=":", lw=1.3, zorder=2)
    axA.axhline(bound135, color=C_BOUND, ls="--", lw=1.8, zorder=3)
    axA.axhline(-bound135, color=C_BOUND, ls="--", lw=1.8, zorder=3)
    axA.axhline(4, color=C_MAX, ls="-.", lw=1.5, zorder=4)
    axA.axhline(-4, color=C_MAX, ls="-.", lw=1.5, zorder=4)
    axA.set_xlim(-2, 130)
    axA.set_ylim(-17.5, 20.5)
    axA.set_yticks(np.arange(-14, 15, 2))
    axA.set_xlabel("номер собственного значения (спектр отсортирован по λ)")
    axA.set_ylabel("λ")
    axA.set_title("(а) LPS X^{13,5} (p = 13, q = 5 → PGL(2,5); N = 120, d = 14) — полный спектр\n"
                  "max нетрив. |λ| = 4.0 (= +4, ×34);  2√13 = 7.2111;  отн. = 0.5547 ✓  (запас 3.2111)",
                  fontsize=11.0, pad=6)
    axA.legend(loc="upper left", framealpha=0.96, fontsize=9.4)
    axA.text(126.5, bound135 + 0.7, "±2√13 =\n±7.2111\n(граница)", fontsize=8.4,
             color=C_BOUND, ha="right", va="bottom")
    axA.text(126.5, 4 + 1.2, "±4 = max нетрив. (×34)", fontsize=8.4, color="#9a5b06",
             ha="right", va="bottom")
    axA.text(126.5, 14 - 1.0, "тривиальные ±14", fontsize=8.4, color="0.35",
             ha="right", va="top")
    for txt, xa, ya, xt, yt in (("−4: ×34", 18, -4, 18, -9.6), ("−2: ×25", 48, -2, 48, -7.2),
                                ("+2: ×25", 73, 2, 73, 7.0)):
        axA.annotate(txt, xy=(xa, ya), xytext=(xt, yt), ha="center",
                     fontsize=9.2, color="0.15",
                     arrowprops=dict(arrowstyle="->", lw=0.9, color="0.45"),
                     bbox=dict(boxstyle="round,pad=0.24", fc="white",
                               ec="0.75", alpha=0.92))
    axA.text(0.30, 0.035,
             "спектр: { +14, −14 ×1;  ±4 ×34;  ±2 ×25 } — 6 значений, все чётные\n"
             "Σλ² = 1680 = N·d;  знако-симметрия (граф двудольный)\n"
             "p = q = 5 невозможно: все генераторы вырождены (det ≡ 0 mod 5)",
             transform=axA.transAxes, ha="left", va="bottom", fontsize=9.4,
             bbox=dict(boxstyle="round,pad=0.42", fc="#f6f9fc", ec="#7f9dc0"))

    axZ = axA.inset_axes([0.035, 0.635, 0.36, 0.30])
    vv = [-14, -4, -2, 2, 4, 14]
    cc = [1, 34, 25, 25, 34, 1]
    axZ.bar(range(6), cc, width=0.62,
            color=["#b08a8a", C_LPS, C_LPS, C_LPS, C_LPS, "#b08a8a"])
    for i, c in enumerate(cc):
        axZ.text(i, c + 0.8, str(c), ha="center", fontsize=8.2, color="0.15")
    axZ.set_xticks(range(6))
    axZ.set_xticklabels([str(v) for v in vv], fontsize=8.4)
    axZ.set_ylim(0, 40)
    axZ.set_title("врезка: кратности 6 значений", fontsize=8.6, pad=2.5)
    axZ.tick_params(labelsize=8.0)
    axZ.grid(alpha=0.25)

    # ------------------------------------------------------------------ (б)
    axB = fig.add_subplot(gs_top[0, 1])
    ev_s = np.where(np.abs(ev513) < 1e-9, 0.0, ev513)  # 56 числ. нулей (~5e-14)
    ev_h = np.clip(ev_s, -6.0, 6.0)                    # ±6 с точн. 1.6e-14 (край)
    bb = np.linspace(-6.0, 6.0, 121)
    h, edges = np.histogram(ev_h, bins=bb)
    wbin = edges[1] - edges[0]
    assert h.sum() == 2184
    axB.bar(edges[:-1] + wbin / 2, h, width=wbin * 0.88, color="#4a7fb5",
            alpha=0.92, zorder=3, label="спектр X^{5,13} (гистограмма, 2184 шт.)")
    axB.axhline(bound513, color=C_BOUND, ls="--", lw=1.8, zorder=6)
    axB.axhline(-bound513, color=C_BOUND, ls="--", lw=1.8, zorder=6)
    axB.axhline(lam513, color=C_MAX, ls="-.", lw=1.5, zorder=5)
    axB.axhline(-lam513, color=C_MAX, ls="-.", lw=1.5, zorder=5)
    axB.axhline(6.0, color=C_TRIV, ls=":", lw=1.4, zorder=5)
    axB.axhline(-6.0, color=C_TRIV, ls=":", lw=1.4, zorder=5)
    axB.plot([-6.0, 6.0], [1.0, 1.0], marker="v", ms=9, ls="none",
             color="#8b1a1a", zorder=7)
    axB.annotate("тривиальные ±6 = ±d (×1)", xy=(5.9, 2.2), xytext=(3.55, 30),
                 fontsize=8.5, color="#6b1414",
                 arrowprops=dict(arrowstyle="->", lw=0.9, color="#8b1a1a"))
    axB.text(-6.3, bound513 + 1.6, "±2√5 = ±4.4721 (граница)", fontsize=8.5,
             color=C_BOUND, ha="left", va="bottom")
    axB.text(-6.3, lam513 - 2.6, "±4.2497 (max нетрив.)", fontsize=8.3,
             color="#9a5b06", ha="left", va="top")
    axB.set_xlim(-6.4, 6.4)
    axB.set_ylim(0, 125)
    axB.set_xticks(np.arange(-6, 7, 1))
    axB.set_xlabel("λ  (бина ширина 0.1;  отрицательная ветвь — зеркало)")
    axB.set_ylabel("число собственных значений")
    axB.set_title("(б) LPS X^{5,13} (p = 5, q = 13 → PGL(2,13); N = 2184, d = 6) — гистограмма\n"
                  "max нетрив. |λ| = 4.2497208491 (×36);  2√5 = 4.4721;  отн. = 0.9503 ✓  (запас 4.97%)",
                  fontsize=11.0, pad=6)
    axB.legend(loc="upper left", framealpha=0.96, fontsize=9.2,
               bbox_to_anchor=(0.005, 1.0))
    axB.text(0.015, 0.845,
             "55 кластеров;  Σλ² = 13104 = N·d;  56 нулей (шум ≤ 5·10⁻¹⁴)\n"
             "топ: ±4.249721×36, ±4.246980×24, ±3.694763×36\n"
             "120 нетрив. значений |λ| > 4.24 → затем разрыв до 3.6948\n"
             "красный — граница; оранжевый — max; серый — тривиальные",
             transform=axB.transAxes, ha="left", va="top", fontsize=8.9,
             bbox=dict(boxstyle="round,pad=0.40", fc="#f6f9fc", ec="#7f9dc0"))

    axQ = axB.inset_axes([0.535, 0.655, 0.455, 0.265])
    absv = np.abs(ev_h)
    sel = absv[(absv >= 4.18) & (absv <= 4.50)]
    h2, e2 = np.histogram(sel, bins=np.arange(4.18, 4.502, 0.002))
    axQ.bar(e2[:-1] + 0.001, h2, width=0.0017, color="#7a3b8f", alpha=0.92)
    axQ.axvline(bound513, color=C_BOUND, ls="--", lw=1.4)
    axQ.annotate("×72", xy=(4.2497, 74), xytext=(4.262, 82), fontsize=8.0,
                 color="#4d2260", arrowprops=dict(arrowstyle="->", lw=0.8,
                                                  color="#4d2260"))
    axQ.annotate("×48", xy=(4.2470, 50), xytext=(4.238, 62), fontsize=8.0,
                 color="#4d2260", arrowprops=dict(arrowstyle="->", lw=0.8,
                                                  color="#4d2260"))
    axQ.text(4.476, 46, "2√5 =\n4.4721", fontsize=7.8, color=C_BOUND,
             rotation=90, va="center", ha="left")
    axQ.annotate("запас 0.2224 (4.97%)", xy=(4.42, 26), xytext=(4.262, 27),
                 fontsize=7.8, color="#6b1414",
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#6b1414"))
    axQ.set_xlim(4.228, 4.516)
    axQ.set_ylim(0, 96)
    axQ.set_title("врезка: хвост |λ| (свёрнуто ±), шаг 0.002 — до границы не достаёт",
                  fontsize=8.6, pad=2.5)
    axQ.tick_params(labelsize=8.0)
    axQ.grid(alpha=0.25)

    # ------------------------------------------------------------------ (в)
    axC = fig.add_subplot(gs_bot[0, 0])
    axT = fig.add_subplot(gs_bot[0, 1])
    axT.axis("off")

    rows = [
        ("Пэли q=29 (d=14)", R["paley29"]["ratio"], C_PALEY, ""),
        ("Пэли q=17 (d=8)", R["paley17"]["ratio"], C_PALEY, ""),
        ("LPS X^{13,5} (d=14)", R["lps135"]["ratio"], C_LPS, ""),
        ("LPS X^{5,13} (d=6)", R["lps513"]["ratio"], C_LPS, ""),
        ("sym-циркулянт p=19 (d=4)", R["circ_sym"][19]["ratio"], C_SYM, ""),
        ("sym-циркулянт p=17 (d=4)", R["circ_sym"][17]["ratio"], C_SYM, ""),
        ("dir-циркулянт p=17 (d=2)", R["circ_dir"][17]["ratio"], C_DIR, "⚠"),
        ("dir-циркулянт p=19 (d=2)", R["circ_dir"][19]["ratio"], C_DIR, "⚠"),
        ("dir-циркулянт p=31 (d=2)", R["circ_dir"][31]["ratio"], C_DIR, "⚠"),
        ("dir-циркулянт p=61 (d=2)", R["circ_dir"][61]["ratio"], C_DIR, "⚠"),
        ("sym-циркулянт p=31 (d=4)", R["circ_sym"][31]["ratio"], C_BAD, "✗"),
        ("sym-циркулянт p=61 (d=4)", R["circ_sym"][61]["ratio"], C_BAD, "✗"),
    ]
    rows.sort(key=lambda t: t[1])
    ypos = np.arange(len(rows))
    for yi, (lab, val, col, mark) in zip(ypos, rows):
        axC.barh(yi, val, height=0.62, color=col, alpha=0.9,
                 edgecolor="black" if col == C_BAD else "none", lw=0.8,
                 zorder=4)
        axC.text(val + 0.012, yi, f"{val:.4f}", va="center", fontsize=9.2,
                 color="#6b1414" if col == C_BAD else "0.2")
    axC.set_yticks(ypos)
    labels = [(("✗ " if mark == "✗" else "") + lab) for lab, _, _, mark in rows]
    axC.set_yticklabels(labels, fontsize=8.9)
    for tick, lab in zip(axC.get_yticklabels(), labels):
        if lab.startswith("✗"):
            tick.set_color(C_BAD)
    axC.axvline(1.0, color="black", ls="--", lw=1.6, zorder=5)
    axC.axvline(1 / (2 * math.sqrt(2)), color="0.55", ls=":", lw=1.4, zorder=5)
    axC.text(1.058, 3.10, "граница = 1.0\n(2√(d−1))", fontsize=8.6,
             color="black", ha="left", va="bottom")
    axC.text(1 / (2 * math.sqrt(2)) + 0.008, len(rows) - 0.65,
             "Пэли → 1/(2√2) = 0.3536", fontsize=8.6, color="0.45",
             ha="left", va="top")
    axC.set_xlim(0, 1.30)
    axC.set_xticks(np.arange(0, 1.31, 0.1))
    axC.set_ylim(-0.75, len(rows) - 0.25)
    axC.set_xlabel("отношение  max нетрив. |λ| / 2√(d−1)")
    axC.set_title("(в) Отношение max нетрив. |λ| / 2√(d−1) к границе Рамануджана\n"
                  "LPS и Пэли — внутри; симметризованные циркулянты {10, 10⁻¹} — вне (p = 31, 61)",
                  fontsize=11.4, pad=6)
    axC.legend(handles=[
        Patch(fc=C_LPS, alpha=0.9, label="LPS (X^{5,13}, X^{13,5})"),
        Patch(fc=C_PALEY, alpha=0.9, label="Пэли q = 17, 29"),
        Patch(fc=C_SYM, alpha=0.9, label="циркулянт симметризованный"),
        Patch(fc=C_DIR, alpha=0.9, label="циркулянт направленный (⚠ вырожденный)"),
        Patch(fc=C_BAD, alpha=0.9, ec="black", label="✗ вне границы (нарушение)"),
    ], loc="lower right", framealpha=0.96, fontsize=9.0)

    axT.text(0.0, 1.0,
             "ВЫВОДЫ\n"
             "\n"
             "✓ LPS X^{5,13}: 0.9503 — ближе всех к границе\n"
             "    (запас всего 4.97%). X^{13,5}: 0.5547.\n"
             "✓ Пэли: q=17 → 0.4841; q=29 → 0.4427;\n"
             "    предел 1/(2√2) ≈ 0.3536; скан q < 10⁴\n"
             "    (609 простых q ≡ 1 mod 4): 0 нарушений.\n"
             "✗ циркулянт sym {10,10⁻¹}: p=31 → 1.0125,\n"
             "    p=61 → 1.1288 — ВНЕ границы.\n"
             "⚠ направленный: формально внутри, но\n"
             "    2cos(π/p)/2 → 1, зазор (2−λ₂) → 0 —\n"
             "    вырожденный случай.\n"
             "✗ масс-скан {10^k, 10⁻k}, p < 5000: 646/663\n"
             "    (лит. d=6) и 652/663 (симм.) — вне границы.\n"
             "✓ Мораль: граница Рамануджана отделяет\n"
             "    разностную структуру (LPS, QR Пэли) от\n"
             "    «почти плоских» ДПФ без DS.",
             transform=axT.transAxes, ha="left", va="top", fontsize=9.6,
             bbox=dict(boxstyle="round,pad=0.5", fc="#f7f4ec", ec="#b9a56a"))

    fig.text(0.085, 0.038,
             "Данные: ath/research/ramanujan_graphs.py — спектры LPS пересчитаны независимо этим скриптом (numpy.linalg.eigvalsh); "
             "контроль: Σλ² = N·d, знако-симметрия ≤ 4·10⁻¹⁴, сверка с vis_ram_graphs: 4.2497208491 / 4.0000; "
             "p = q = 5 невозможно (det ≡ 0 mod 5).", fontsize=9.0, color="0.30")
    fig.text(0.085, 0.018,
             "Ассерты: X^{13,5} = {±14×1, ±4×34, ±2×25};  X^{5,13}: ±4.249721×36, ±4.246980×24, ±3.561553×81, ±6×1;  "
             "масс-сканы 646/663 и 652/663, Пэли 609 простых — сверены.  Запуск: /usr/local/bin/python3.14 ath/research/vis_lps.py",
             fontsize=9.0, color="0.30")

    return fig


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS-LPS: лист спектров LPS — X^{13,5}, X^{5,13}, Пэли, циркулянты")
    print(f"python {sys.version.split()[0]} | numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    print("=" * 78)
    R = run_checks()
    fig = build_figure(R)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=150)
    plt.close(fig)
    print(f"[save] {PNG_PATH} ({PNG_PATH.stat().st_size} bytes)")

    Rj = {k: v for k, v in R.items() if not k.startswith("_")}
    Rj["png"] = str(PNG_PATH)
    Rj["png_bytes"] = PNG_PATH.stat().st_size
    Rj["figsize_in"] = [17.6, 12.9]
    Rj["png_px_expected"] = [2640, 1935]
    Rj["env"] = dict(python=sys.version.split()[0], numpy=np.__version__,
                     matplotlib=matplotlib.__version__)
    Rj["elapsed_total"] = time.time() - t0
    METRICS.write_text(json.dumps(Rj, ensure_ascii=False, indent=1),
                       encoding="utf-8")
    print(f"[metrics] {METRICS} ({METRICS.stat().st_size} bytes)")
    print(f"готово за {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
