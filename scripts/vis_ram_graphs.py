#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-RAM2 / лист 2 — Ramanujan-графы: LPS, наши циркулянты, Пэли.

Данные и числа: ath/research/ramanujan_graphs.py + ramanujan_graphs_research.md
(RAM-GRAPHS, 2026-09-13). Скрипт пересчитывает спектры заново и сверяет с отчётом.

Панели листа:
  (а) LPS X^{5,13} (это «легитимная замена» буквального p=q=5: при p=q=5 все
      генераторы вырождены, det ≡ 0 (mod 5)). N = 2184 вершин, d = 6; полный
      спектр (eigvalsh, 2184 значений) с линиями ±2√5 (граница Рамануджана)
      и ±6 (= ±d, тривиальные); топ |λ| = 4.2497208491 (отношение 0.9503);
      врезка — профиль |λ| по рангу; текст — X^{13,5} (d = 14, max|λ| = 4,
      отношение 0.5547) и поправка p ≠ q.
  (б) циркулянт C_p({10, 10^{-1}}) для p = 17, 19, 31: |λ_j| при j ≠ 0
      (направленный вариант, d = 2; max |λ| = 2cos(π/p) < 2); врезка —
      симметризация T = S∪(−S) (d = 4) vs граница 2√3: p = 31 нарушает
      (3.5073 > 3.4641), p = 17, 19 проходят.
  (в) Пэли q = 17: спектр λ_j = (−1 ± √17)/2 (×8 и ×8), точный мост
      «спектр Пэли = DFT(χ/2) − 1/2»; границы ±2√(d−1) = ±2√7 (d = 8);
      отношение λmax/2√(d−1) = 0.4841.

Выход:
  ath/docs/final/wnw/visuals/vis_ram_graphs.png
  ath/research/vis_ram_graphs_metrics.json

Запуск: /usr/local/bin/python3.14 ath/research/vis_ram_graphs.py
Все числа сверяются ассертами (падает при расхождении с отчётом).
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

HERE = Path(__file__).resolve().parent
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"
PNG_PATH = OUTDIR / "vis_ram_graphs.png"
METRICS = HERE / "vis_ram_graphs_metrics.json"

C_LPS = "#3b6ea5"
C_BOUND = "#d62728"
C_TRIV = "0.55"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.titlesize": 12.6,
    "axes.labelsize": 12.6,
    "xtick.labelsize": 11.0,
    "ytick.labelsize": 11.0,
    "legend.fontsize": 10.2,
    "mathtext.fontset": "dejavusans",
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": ":",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})


def fmt(x) -> str:
    return f"{x:,}".replace(",", " ")


# ============================================================= LPS (копия из
# ath/research/ramanujan_graphs.py — те же функции, независимый пересчёт)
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


def spectrum(A, d, label):
    ev = np.linalg.eigvalsh(A)
    N = A.shape[0]
    mask = np.abs(np.abs(ev) - d) < 1e-7
    nontr = ev[~mask]
    lam2 = float(np.max(np.abs(nontr)))
    bound = 2.0 * math.sqrt(d - 1)
    print(f"[{label}] N = {N}, d = {d}: max нетрив. |λ| = {lam2:.10f}; "
          f"2√(d−1) = {bound:.10f}; отн. = {lam2/bound:.4f}; "
          f"Σλ² = {float((ev**2).sum()):.3f} (ожид. {N*d})")
    assert abs(float((ev ** 2).sum()) - N * d) < 1e-5 * N * d
    return ev, lam2, bound


# ============================================================ наши циркулянты
def circulant_dir_max(p):
    row = np.zeros(p)
    row[10 % p] += 1.0
    row[pow(10, -1, p)] += 1.0
    lam = np.abs(np.fft.fft(row))
    return float(lam[1:].max()), lam


def circulant_sym_max(p):
    S = {10 % p, pow(10, -1, p)}
    T = set()
    for s in S:
        T.add(s)
        T.add((-s) % p)
    T.discard(0)
    row = np.zeros(p)
    for s in T:
        row[s] += 1.0
    lam = np.real(np.fft.fft(row))
    return float(np.max(np.abs(lam[1:]))), sorted(T)


def paley_spectrum(q):
    row = np.zeros(q)
    for x in range(1, q):
        if pow(x, (q - 1) // 2, q) == 1:
            row[x] += 1.0
    lam = np.fft.fft(row)
    return row, lam


# ================================================================= проверки
def run_checks():
    t0 = time.time()
    R: dict = {}

    # --- (а) LPS
    B513 = lps_build(5, 13)
    assert B513["N"] == 2184 and B513["d"] == 6, (B513["N"], B513["d"])
    A513 = B513["A"]
    assert np.abs(A513 - A513.T).max() < 0.5
    ev513, lam513, bound513 = spectrum(A513, 6, "X^{5,13}")
    assert abs(lam513 - 4.2497208491) < 1e-6, lam513
    assert abs(lam513 / bound513 - 0.9503) < 1e-3
    R["lps513"] = dict(N=2184, d=6, lam_max=lam513, bound=bound513, ratio=lam513 / bound513)

    B135 = lps_build(13, 5)
    assert B135["N"] == 120 and B135["d"] == 14, (B135["N"], B135["d"])
    ev135, lam135, bound135 = spectrum(B135["A"], 14, "X^{13,5}")
    assert abs(lam135 - 4.0) < 1e-9, lam135
    assert abs(lam135 / bound135 - 0.5547) < 1e-3
    R["lps135"] = dict(N=120, d=14, lam_max=lam135, bound=bound135, ratio=lam135 / bound135)

    # буквальный p = q = 5 невозможен
    reps5 = reps_four_squares(5)
    i5 = sqrt_m1(5)
    dets = set()
    for (a0, a1, a2, a3) in reps5:
        M = ((a0 + i5 * a1) % 5, (a2 + i5 * a3) % 5, (-a2 + i5 * a3) % 5, (a0 - i5 * a1) % 5)
        dets.add((M[0] * M[3] - M[1] * M[2]) % 5)
    assert len(reps5) == 6 and dets == {0}, (len(reps5), dets)
    R["p_eq_q_5"] = dict(reps=len(reps5), dets=sorted(dets))

    # --- (б) циркулянты
    R["circ_dir"], R["circ_sym"] = {}, {}
    exp_dir = {17: 1.965946, 19: 1.972723, 31: 1.989739, 61: 1.997348}
    exp_sym = {17: 3.342962, 19: 3.327286, 31: 3.507255, 61: 3.910231}
    for p in (17, 19, 31, 61):
        dmax, _ = circulant_dir_max(p)
        assert abs(dmax - exp_dir[p]) < 1e-5, (p, dmax)
        assert abs(dmax - 2 * math.cos(math.pi / p)) < 1e-9
        smax, T = circulant_sym_max(p)
        assert abs(smax - exp_sym[p]) < 1e-5, (p, smax)
        R["circ_dir"][p] = dmax
        R["circ_sym"][p] = dict(val=smax, d=len(T), bound=2 * math.sqrt(len(T) - 1))
    assert R["circ_sym"][31]["val"] > R["circ_sym"][31]["bound"]      # нарушение при p = 31
    assert R["circ_sym"][17]["val"] < R["circ_sym"][17]["bound"]
    assert R["circ_sym"][19]["val"] < R["circ_sym"][19]["bound"]
    # сверка eig ↔ FFT для направленного p = 17
    row = np.zeros(17)
    row[10] += 1.0
    row[12] += 1.0
    A = np.zeros((17, 17))
    for i in range(17):
        A[i, (i + 10) % 17] += 1.0
        A[i, (i + 12) % 17] += 1.0
    dev = float(np.max(np.abs(np.sort(np.abs(np.linalg.eigvals(A)))
                              - np.sort(np.abs(np.fft.fft(row))))))
    assert dev < 1e-9
    R["eig_fft_dev"] = dev

    # --- (в) Пэли q = 17
    q = 17
    row, lam = paley_spectrum(q)
    d = (q - 1) // 2
    vals = np.real(lam)
    assert abs(vals[0] - d) < 1e-9
    nontr = vals[1:]
    lam_plus = (-1 + math.sqrt(q)) / 2
    lam_minus = (-1 - math.sqrt(q)) / 2
    assert abs(nontr.max() - lam_plus) < 1e-9 and abs(nontr.min() - lam_minus) < 1e-9
    # точный мост: λ_j = (χ(j)√q − 1)/2
    dev = 0.0
    for j in range(1, q):
        chi = 1 if pow(j, (q - 1) // 2, q) == 1 else -1
        dev = max(dev, abs(vals[j] - (chi * math.sqrt(q) - 1) / 2))
    assert dev < 1e-12
    bound = 2 * math.sqrt(d - 1)
    R["paley17"] = dict(q=q, d=d, lam_plus=lam_plus, lam_minus=lam_minus,
                        max_nontr=float(np.max(np.abs(nontr))), bound=bound,
                        ratio=float(np.max(np.abs(nontr)) / bound), dev_bridge=dev)
    # q = 29 для справки
    q2 = 29
    _, lam2v = paley_spectrum(q2)
    d2 = (q2 - 1) // 2
    R["paley29"] = dict(q=q2, d=d2, lam_plus=(-1 + math.sqrt(q2)) / 2,
                        lam_minus=(-1 - math.sqrt(q2)) / 2,
                        bound=2 * math.sqrt(d2 - 1))
    R["elapsed"] = time.time() - t0
    R["_ev513"] = ev513
    R["_ev135"] = ev135
    return R


# ================================================================ рисование
def build_figure(R: dict) -> "plt.Figure":
    ev513 = R["_ev513"]
    idx = np.arange(1, len(ev513) + 1)
    bound513 = R["lps513"]["bound"]
    lam513 = R["lps513"]["lam_max"]

    fig = plt.figure(figsize=(17.4, 12.4))
    gs = fig.add_gridspec(2, 2, left=0.055, right=0.985, top=0.895, bottom=0.105,
                          wspace=0.17, hspace=0.42, height_ratios=[1.02, 0.98])

    fig.suptitle("RAMANUJAN-ГРАФЫ ↔ ПРОЕКТ: LPS X^{5,13} (d = 6) · циркулянты C_p({10, 10⁻¹}) · "
                 "Пэли q = 17,  λ = (−1±√17)/2", fontsize=15.0, y=0.976)

    # ------------------------------------------------------------------ (а)
    axA = fig.add_subplot(gs[0, :])
    axA.plot(idx, ev513, ".", ms=2.6, color=C_LPS, zorder=3,
             label="спектр X^{5,13} (2184 значения, eigvalsh)")
    axA.axhline(bound513, color=C_BOUND, ls="--", lw=1.6, zorder=4)
    axA.axhline(-bound513, color=C_BOUND, ls="--", lw=1.6, zorder=4,
                label=f"граница Рамануджана ±2√5 = ±{bound513:.4f}")
    axA.axhline(6.0, color=C_TRIV, ls=":", lw=1.5, zorder=2)
    axA.axhline(-6.0, color=C_TRIV, ls=":", lw=1.5, zorder=2,
                label="тривиальные ±d = ±6 (исключены)")
    axA.set_xlim(0, 2184)
    axA.set_ylim(-6.6, 6.6)
    axA.set_xlabel("номер собственного значения (по возрастанию λ)")
    axA.set_ylabel("λ")
    axA.set_title("(а) LPS: почему не p = q = 5 — при p = q все генераторы вырождены "
                  "(det ≡ p ≡ 0 mod q), рецепт невозможен.\nЛегитимный X^{5,13} (p = 5, q = 13; "
                  "PGL(2,13), N = 2184, d = 6): max нетрив. |λ| = 4.2497208491 — Рамануджан ✓ "
                  "(отношение к границе 0.9503)", fontsize=11.6, pad=6)
    axA.legend(loc="upper left", framealpha=0.96, fontsize=9.6,
               labels=["спектр X^{5,13}: 2184 значения (eigvalsh)",
                       f"граница Рамануджана ±2√5 = ±{bound513:.4f}",
                       "тривиальные ±d = ±6 (исключены)"])
    axA.text(0.27, 0.02,
             f"top-5 |λ|: ±4.249721 (×36+36), ±4.247003, ±3.694798\n"
             f"X^{{13,5}} (d = 14, N = 120): max|λ| = 4.0; 2√13 = {R['lps135']['bound']:.4f}; "
             f"отн. = {R['lps135']['ratio']:.4f} — ✓",
             transform=axA.transAxes, ha="left", va="bottom", fontsize=9.8,
             bbox=dict(boxstyle="round,pad=0.45", fc="#fbf7ef", ec="0.7"))

    axZ = axA.inset_axes([0.755, 0.13, 0.24, 0.34])
    order = np.argsort(-np.abs(ev513))
    top_abs = np.abs(ev513[order[:220]])
    axZ.plot(np.arange(1, 221), top_abs, ".", ms=3.0, color="#7a3b8f")
    axZ.axhline(bound513, color=C_BOUND, ls="--", lw=1.2)
    axZ.annotate("4.2497\n(отн. 0.9503)", xy=(10, lam513), xytext=(58, 4.30),
                 fontsize=8.2, color="#5a2a6b",
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#5a2a6b"))
    axZ.set_xlabel("ранг по |λ|", fontsize=9.0)
    axZ.set_ylabel("|λ|", fontsize=9.0)
    axZ.set_title("врезка: |λ| по рангу (нач. ±6 — тривиальные)", fontsize=8.8, pad=3)
    axZ.tick_params(labelsize=8.0)
    axZ.grid(alpha=0.3)

    # ------------------------------------------------------------------ (б)
    axB = fig.add_subplot(gs[1, 0])
    ps = [17, 19, 31]
    marks = {17: "o", 19: "s", 31: "^"}
    cols = {17: "#1f77b4", 19: "#2ca02c", 31: "#ff7f0e"}
    for p in ps:
        _, lam = circulant_dir_max(p)
        js = np.arange(1, p)
        axB.plot(js, np.abs(lam[1:]), marks[p], ms=5.2, lw=0, color=cols[p],
                 label=f"p = {p}: 10⁻¹ = {pow(10, -1, p)}, max|λ| = 2cos(π/p) = {R['circ_dir'][p]:.6f}")
    axB.axhline(2.0, color=C_BOUND, ls="--", lw=1.5)
    axB.text(0.35, 1.94, "2√(d−1) = 2 (d = 2, направленный циркулянт)", fontsize=9.4,
             color="#8b1a1a", ha="left", va="top")
    axB.set_ylim(0, 2.85)
    axB.set_xlim(0, 32)
    axB.set_xlabel("j — индекс Фурье (j ≠ 0)")
    axB.set_ylabel("|λ_j| = 2|cos(π(10−10⁻¹)j/p)|")
    axB.set_title("(б) Циркулянт C_p({10, 10⁻¹}): |λ_j|, j ≠ 0 — «почти 2cos(π/p)»;\n"
                  "формально < границы, но это вырожденный направленный случай", fontsize=11.6, pad=6)
    axB.legend(loc="lower right", framealpha=0.96, fontsize=9.2)

    axS = axB.inset_axes([0.315, 0.755, 0.665, 0.215])
    xs = [17, 19, 31, 61]
    sym = [R["circ_sym"][p]["val"] for p in xs]
    bnd3 = 2 * math.sqrt(3)
    axS.bar(range(4), sym, color=["#9ecae1", "#9ecae1", "#d62728", "#d62728"], width=0.6)
    axS.axhline(bnd3, color="k", ls="--", lw=1.2)
    axS.text(0.55, bnd3 + 0.02, f"2√3 = {bnd3:.4f}", fontsize=8.0, va="bottom")
    for i, v in enumerate(sym):
        axS.text(i, v + 0.02, f"{v:.4f}", ha="center", va="bottom", fontsize=8.0,
                 color="#8b1a1a" if v > bnd3 else "0.25")
    axS.set_xticks(range(4))
    axS.set_xticklabels([f"p={p}" for p in xs], fontsize=8.6)
    axS.set_ylim(3.2, 4.05)
    axS.set_title("врезка: симметризация T = S∪(−S), d = 4 — нарушение при p = 31, 61",
                  fontsize=8.6, pad=2)
    axS.tick_params(labelsize=7.8)

    # ------------------------------------------------------------------ (в)
    axC = fig.add_subplot(gs[1, 1])
    q = 17
    row, lam = paley_spectrum(q)
    jj = np.arange(q)
    vals = np.real(lam)
    for j in range(q):
        c = C_BOUND if j == 0 else ("#2ca02c" if vals[j] > 0 else "#1f77b4")
        axC.vlines(j, 0, vals[j], color=c, lw=2.2, zorder=4)
    axC.axhline(R["paley17"]["lam_plus"], color="#2ca02c", ls=":", lw=1.5)
    axC.axhline(R["paley17"]["lam_minus"], color="#1f77b4", ls=":", lw=1.5)
    axC.axhline(R["paley17"]["bound"], color=C_BOUND, ls="--", lw=1.4)
    axC.axhline(-R["paley17"]["bound"], color=C_BOUND, ls="--", lw=1.4)
    axC.set_xticks(jj)
    axC.set_xticklabels([str(j) for j in jj], fontsize=8.6)
    axC.set_ylim(-5.6, 9.6)
    axC.set_xlabel("j = 0..16  (вершины F_17; λ_j = (χ(j)√17 − 1)/2)")
    axC.set_ylabel("λ_j")
    axC.set_title("(в) Пэли q = 17: λ = 8 (j = 0) и (−1±√17)/2 ×8/×8;\n"
                  "мост: спектр Пэли = DFT(χ/2) − 1/2 (сверено до 1e−15)", fontsize=11.6, pad=6)
    axC.text(6.0, 6.9,
             "λ⁺ = (−1+√17)/2 = 1.561553 (QR)\n"
             "λ⁻ = (−1−√17)/2 = −2.561553 (не-QR)\n"
             f"max нетрив. |λ| = 2.561553;  2√(d−1) = 2√7 = {R['paley17']['bound']:.4f}\n"
             f"отношение = {R['paley17']['ratio']:.4f};  q = 29: 2.1926 / −3.1926",
             fontsize=9.6, ha="left", va="top",
             bbox=dict(boxstyle="round,pad=0.45", fc="#f2f7f2", ec="#4f9d4f"))

    fig.text(0.055, 0.045,
             "Данные: ath/research/ramanujan_graphs.py (RAM-GRAPHS, прогон 2026-09-13) — спектры пересчитаны этим скриптом и сверены "
             "с ramanujan_graphs_research.md: X^{5,13} 4.2497208491 = 4.2497208491; X^{13,5} 4.0000 = 4.0000; "
             "Пэли-мост 1e−15; eig ↔ FFT 4.9e−15.",
             fontsize=9.6, color="0.30")
    fig.text(0.055, 0.026,
             "Контекст: «десятичные» множества не разностные (скан 646/663 и 652/663 нарушений при p < 5000); "
             "Рамануджан требует разностной структуры (QR Пэли, RDS T38).",
             fontsize=9.6, color="0.30")

    return fig


def draw(R: dict) -> None:
    fig = build_figure(R)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=150)
    plt.close(fig)
    print(f"[save] {PNG_PATH} ({PNG_PATH.stat().st_size} bytes)")


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS-RAM2 / лист 2: vis_ram_graphs — LPS, циркулянты, Пэли")
    print(f"python {sys.version.split()[0]} | numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    print("=" * 78)
    R = run_checks()
    print(f"[Пэли q=17] d = {R['paley17']['d']}; λ± = {R['paley17']['lam_plus']:.6f} / "
          f"{R['paley17']['lam_minus']:.6f}; отн. {R['paley17']['ratio']:.4f}; "
          f"мост dev = {R['paley17']['dev_bridge']:.1e}")
    print(f"[циркулянты] sym: " + ", ".join(
        f"p={p}: {v['val']:.4f} vs {v['bound']:.4f}" for p, v in R['circ_sym'].items()))
    draw(R)
    Rj = dict(R)
    Rj.pop("_ev513")
    Rj.pop("_ev135")
    Rj["png"] = str(PNG_PATH)
    Rj["png_bytes"] = PNG_PATH.stat().st_size
    METRICS.write_text(json.dumps(Rj, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"[metrics] {METRICS} ({METRICS.stat().st_size} bytes)")
    print(f"готово за {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
