#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-RAM (RAM-VIS) — визуальный лист «Рамануджан ↔ проект» (4 панели).

Что на листе:
  (а) тепловая карта сумм Рамануджана c_q(n), q, n = 1..64 (целочисленная
      формула фон Штернека; сверено с комплексной суммой Σ_{(k,q)=1} e^{2πikn/q});
      диверджентная палитра, нули — белые; отмечены диагональ q = n и
      мультипликативные/квадратичные структуры;
  (б) Рамануджан–Нагель x² + 7 = 2^n: полный перебор n = 3..64 (полу-лог шкала);
      ровно 5 решений (3,1),(4,3),(5,5),(7,11),(15,181), новых нет;
  (в) мини-инфографика ℚ(√−7): h(−7) = 1, ℤ[(1+√−7)/2] евклидово ⟹ UFD
      ⟹ простое решение R–N (ω = (1+√−7)/2, x = ±s_k), связь с нашим
      h(−p)-конвейером (X_{T/2} = −(b+1)h(−p); h(−7) = 1; Banwait Lean);
  (г) текстовая панель «The Ramanujan Journal»: том 70 (2026) — Girstmair
      «On the variance of the digits of 1/p» [наш контекст]; DLOG-статья —
      кандидат на подачу; R–N гэп k ≡ 5 (mod 8) — research.

Выход:
  ath/docs/final/wnw/visuals/vis_ram_1.png
  ath/research/vis_ram_report.md  +  копия в visuals/vis_ram_report.md

Запуск:
  /usr/local/bin/python3.14 ath/research/vis_ram.py

Все числа — из прогона этого скрипта; при расхождении с ожидаемым — assert.
"""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent                             # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"        # ath/.../visuals
PNG_PATH = OUTDIR / "vis_ram_1.png"
REPORT_LOCAL = HERE / "vis_ram_report.md"                          # рядом со скриптом
REPORT_VIS = OUTDIR / "vis_ram_report.md"                          # рядом с PNG

QMAX = 64          # диапазон q, n для c_q(n)
RN_MAX = 64        # предел перебора R–N
K5_J = 10**6       # предел прогона для класса k ≡ 5 (mod 8)

C_RED, C_BLUE, C_GREEN, C_GRAY = "#d62728", "#1f77b4", "#2ca02c", "#7f7f7f"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.titlesize": 13.0,
    "axes.labelsize": 13.0,
    "xtick.labelsize": 11.5,
    "ytick.labelsize": 11.5,
    "legend.fontsize": 11.0,
    "mathtext.fontset": "dejavusans",
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": ":",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})


# ====================================================================== c_q(n)
def mobius_sieve(n: int) -> list[int]:
    """μ(0..n) линейным решетом; μ[1] = 1, μ[0] = 0."""
    mu = [1] * (n + 1)
    mu[0] = 0
    primes: list[int] = []
    is_comp = [False] * (n + 1)
    for i in range(2, n + 1):
        if not is_comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            if i * p > n:
                break
            is_comp[i * p] = True
            if i % p == 0:
                mu[i * p] = 0
                break
            mu[i * p] = -mu[i]
    return mu


def divisors(k: int) -> list[int]:
    return [d for d in range(1, k + 1) if k % d == 0]


def c_q_von_sterneck(q: int, n: int, mu: list[int]) -> int:
    """c_q(n) = Σ_{d | gcd(q,n)} d·μ(q/d)  (Клюйвер–фон Штернек)."""
    g = math.gcd(q, n)
    return sum(d * mu[q // d] for d in divisors(g))


def build_cq_table() -> tuple[np.ndarray, list[int], float, float]:
    """Таблица c_q(n) (q строки, n столбцы, 1..64) + сверка с комплексной суммой."""
    mu = mobius_sieve(QMAX)
    C = np.zeros((QMAX, QMAX), dtype=np.int64)
    for q in range(1, QMAX + 1):
        for n in range(1, QMAX + 1):
            C[q - 1, n - 1] = c_q_von_sterneck(q, n, mu)
    dev = 0.0
    for q in range(1, QMAX + 1):
        ks = np.array([k for k in range(1, q + 1) if math.gcd(k, q) == 1], dtype=float)
        for n in range(1, QMAX + 1):
            val = np.exp(2j * np.pi * ks * n / q).sum()
            dev = max(dev, abs(val - float(C[q - 1, n - 1])))
    return C, mu, dev


def check_cq(C: np.ndarray, mu: list[int]) -> dict:
    """Проверки таблицы c_q(n): табличные значения, нули, мультипликативность."""
    res: dict = {}
    n_zero = int((C == 0).sum())
    res["n_zero"] = n_zero
    res["pct_zero"] = 100.0 * n_zero / C.size
    res["minv"], res["maxv"] = int(C.min()), int(C.max())
    res["maxabs"] = int(max(abs(C.min()), abs(C.max())))

    # c_1 ≡ 1; диагональ = φ(q); c_q(q) = φ(q)
    phi = [sum(1 for k in range(1, q + 1) if math.gcd(k, q) == 1) for q in range(QMAX + 1)]
    assert np.array_equal(C[0], np.ones(QMAX)), "строка q=1 должна быть всюду 1"
    for q in range(1, QMAX + 1):
        assert C[q - 1, q - 1] == phi[q], f"диагональ c_{q}({q}) ≠ φ({q})"
    res["diag_ok"] = True

    # c_q(1) = μ(q)
    for q in range(1, QMAX + 1):
        assert C[q - 1, 0] == mu[q], f"c_{q}(1) ≠ μ({q})"
    res["mu_ok"] = True

    # известные строки (DR22): c_4 (n=0..3) и c_9 (n=0..8)
    c4 = [c_q_von_sterneck(4, n, mu) for n in range(4)]
    c9 = [c_q_von_sterneck(9, n, mu) for n in range(9)]
    assert c4 == [2, 0, -2, 0], f"c_4 = {c4}"
    assert c9 == [6, 0, 0, -3, 0, 0, -3, 0, 0], f"c_9 = {c9}"
    res["c4"], res["c9"] = c4, c9

    # нули ⟺ q/gcd(q,n) не бесквадратно; c = φ(q) ⟺ q | n
    for q in range(1, QMAX + 1):
        for n in range(1, QMAX + 1):
            g = math.gcd(q, n)
            sf = all(mu[int(x)] != 0 for x in divisors(q // g))
            assert (C[q - 1, n - 1] == 0) == (not sf), f"нуль-структура нарушена: q={q}, n={n}"
            assert (C[q - 1, n - 1] == phi[q]) == (n % q == 0), f"c=φ(q) не при q|n: q={q}, n={n}"
    res["zero_iff_squarefree"] = True

    # мультипликативность по q: c_{qm}(n) = c_q(n)·c_m(n) при (q,m)=1
    pairs = 0
    for q in range(1, QMAX + 1):
        for m in range(1, QMAX + 1):
            if q * m <= QMAX and math.gcd(q, m) == 1:
                for n in range(1, QMAX + 1):
                    assert C[q * m - 1, n - 1] == C[q - 1, n - 1] * C[m - 1, n - 1], \
                        f"мультипликативность: q={q}, m={m}, n={n}"
                pairs += 1
    res["mult_pairs"] = pairs
    res["mult_ok"] = True
    res["phi"] = phi
    return res


# =========================================================== Рамануджан–Нагель
def rn_scan(nmax: int = RN_MAX) -> tuple[list[tuple[int, int]], list[tuple[int, int, int, int]]]:
    """Перебор x² + 7 = 2^n, n = 3..nmax: (n, x) с x = ⌊√(2^n−7)⌋; строки (n, x, y, gap)."""
    sols: list[tuple[int, int]] = []
    rows: list[tuple[int, int, int, int]] = []
    for n in range(3, nmax + 1):
        y = (1 << n) - 7
        x = math.isqrt(y)
        if x * x == y:
            sols.append((n, x))
            gap = 0
        else:
            gap = min(y - x * x, (x + 1) * (x + 1) - y)
        rows.append((n, x, y, gap))
    return sols, rows


def lucas_check(kmax: int = 34) -> list[int]:
    """s_k: s_0=2, s_1=1, s_{k+2}=s_{k+1}−2s_k; s_k²+7 = 2^{k+2} только для k∈K5."""
    s = [2, 1]
    while len(s) <= kmax:
        s.append(s[-1] - 2 * s[-2])
    K5 = {1, 2, 3, 5, 13}
    for k in range(1, kmax + 1):
        ok = (s[k] * s[k] + 7) == (1 << (k + 2))
        assert ok == (k in K5), f"тождество s_k²+7: k={k}, ok={ok}"
    return s


# ============================================== класс k ≡ 5 (mod 8): R–N-гэп
def k5_scan(J: int = K5_J, bits: int = 96) -> dict:
    """v₂(s_{8j+5}² + 7) для j = 2..J (по модулю 2^bits); цель — оценка < k+2."""
    mod = 1 << bits

    def v2(x: int) -> int:
        return (x & -x).bit_length() - 1

    a, b = 1, (-3) % mod                     # (s_1, s_2)
    total = eq_bad = rn_bad = 0
    cnt = {"m<=7": 0, "m=8": 0, "m>=9": 0}
    bad = {"m=8": 0, "m>=9": 0}
    dist_le7: dict[int, int] = {}
    maxval, maxj = 0, None
    for k in range(1, 8 * J + 6, 2):
        if k % 8 == 5 and k >= 21:
            val = v2(a * a + 7)
            j = (k - 5) // 8
            m = v2(j - 1)
            total += 1
            key = "m<=7" if m <= 7 else ("m=8" if m == 8 else "m>=9")
            cnt[key] += 1
            if val != 6 + m:
                eq_bad += 1
                if key == "m=8":
                    bad["m=8"] += 1
                elif key == "m>=9":
                    bad["m>=9"] += 1
            else:
                dist_le7[val] = dist_le7.get(val, 0) + 1
            if val >= k + 2:
                rn_bad += 1
            if val > maxval:
                maxval, maxj = val, j
        c = (b - 2 * a) % mod
        d = (c - 2 * b) % mod
        a, b = c, d
    return dict(total=total, cnt=cnt, eq_bad=eq_bad, bad=bad, rn_bad=rn_bad,
                maxval=maxval, maxj=maxj, dist=dist_le7)


# ================================================== ℚ(√−7): h(−7), норма, НОД
def count_reduced_forms(D: int) -> int:
    """Число приведённых положительно определённых форм дискриминанта D < 0."""
    assert D < 0 and D % 4 in (0, 1)
    n = 0
    a = 1
    while 3 * a * a <= abs(D):
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            n += 1
        a += 1
    return n


def ring_norm(a: int, b: int) -> int:
    """N(a + bω) = a² + ab + 2b², ω = (1+√−7)/2."""
    return a * a + a * b + 2 * b * b


def check_ring() -> dict:
    """Проверки кольца ℤ[ω]: мультипликативность нормы, выборка евклидовости."""
    grid = np.arange(-8, 9)
    A, B, C, D = np.meshgrid(grid, grid, grid, grid, indexing="ij")
    U = A * C - 2 * B * D
    V = A * D + B * C + B * D
    NU = U * U + U * V + 2 * V * V
    NL = (A * A + A * B + 2 * B * B) * (C * C + C * D + 2 * D * D)
    assert np.array_equal(NU, NL), "норма не мультипликативна"

    gamma = np.arange(-8, 9)
    GC, GD = np.meshgrid(gamma, gamma)
    worst, worst_at, cases = 0.0, None, 0
    for a in range(-5, 6):
        for b in range(-5, 6):
            for m in range(-3, 4):
                for nn in range(-3, 4):
                    if m == 0 and nn == 0:
                        continue
                    Uu = a - (m * GC - 2 * nn * GD)
                    Vv = b - (m * GD + nn * GC + nn * GD)
                    best = int((Uu * Uu + Uu * Vv + 2 * Vv * Vv).min())
                    ratio = best / ring_norm(m, nn)
                    cases += 1
                    if ratio > worst:
                        worst, worst_at = ratio, (a, b, m, nn, best, ring_norm(m, nn))
    assert worst < 1.0, f"евклидовость нарушена численно: max ratio = {worst}"
    return dict(euclid_worst=worst, euclid_at=worst_at, euclid_cases=cases)


def check_rn_ring(sols: list[tuple[int, int]]) -> dict:
    """Мост R–N ↔ K7: α = (x+√−7)/2 = t + ω, t = (x−1)/2; α·σ(α) = 2^{n−2}; X₃(1/7)."""
    for n, x in sols:
        t = (x - 1) // 2
        assert t * t + t + 2 == (1 << (n - 2)), f"α·σ(α) ≠ 2^(n−2) для n={n}"
    digits7 = [1, 4, 2, 8, 5, 7]
    x3 = sum((1 if i % 2 == 0 else -1) * d for i, d in enumerate(digits7))
    assert x3 == -11, "X₃(1/7) ≠ −11"
    return dict(x3_seven=x3)


# ====================================================================== checks
def run_checks() -> dict:
    R: dict = {}
    t0 = time.time()
    C, mu, dev = build_cq_table()
    R["C"], R["dev_cq"] = C, dev
    assert dev < 1e-9, f"комплексная сумма расходится с фон Штернеком: {dev}"
    R.update(check_cq(C, mu))

    sols, rows = rn_scan(RN_MAX)
    assert sols == [(3, 1), (4, 3), (5, 5), (7, 11), (15, 181)], f"R–N решения: {sols}"
    R["rn_sols"], R["rn_rows"] = sols, rows
    nz = [r for r in rows if r[3] > 0]
    gmin = min(r[3] for r in nz)
    g_at = next(r[0] for r in nz if r[3] == gmin)
    R["rn_gap_min"], R["rn_gap_min_n"] = gmin, g_at
    for n, x in sols:
        assert x * x + 7 == (1 << n), f"решение не сходится: n={n}"
    assert (1 << RN_MAX) - 7 != math.isqrt((1 << RN_MAX) - 7) ** 2

    s = lucas_check(34)
    R["s_list"], R["lucas_ok"] = s[1:14], True

    k5 = k5_scan(K5_J)
    assert k5["total"] == 999999, k5
    assert k5["cnt"] == {"m<=7": 996093, "m=8": 1953, "m>=9": 1953}, k5["cnt"]
    assert k5["rn_bad"] == 0, "найдено нарушение Р-Н-инварианта!?"
    assert k5["eq_bad"] == 3906 and k5["bad"] == {"m=8": 1953, "m>=9": 1953}, k5
    assert k5["maxval"] == 25 and k5["maxj"] == 504065, k5
    R["k5"] = k5

    h7 = count_reduced_forms(-7)
    assert h7 == 1, f"h(−7) = {h7}"
    assert count_reduced_forms(-19) == 1
    assert count_reduced_forms(-23) == 3
    R["h7"] = h7
    R["ring"] = check_ring()
    R["rn_bridge"] = check_rn_ring(sols)

    R["elapsed_checks"] = time.time() - t0
    return R


# ====================================================================== drawing
def wrap_box(ax, x, y, w, h, text, fc, ec, fs=9.8, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                                boxstyle="round,pad=0.5,rounding_size=1.6",
                                linewidth=1.25, edgecolor=ec, facecolor=fc, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, weight=weight, zorder=3, linespacing=1.5)


def draw_figure(R: dict) -> Path:
    C = R["C"]
    fig = plt.figure(figsize=(17.4, 13.0))
    gs = fig.add_gridspec(1, 2, left=0.036, right=0.988, top=0.902, bottom=0.092,
                          wspace=0.105, width_ratios=[1.02, 0.98])
    gsL = gs[0].subgridspec(2, 1, hspace=0.20, height_ratios=[1.30, 0.82])
    gsR = gs[1].subgridspec(2, 1, hspace=0.16, height_ratios=[0.53, 0.47])

    fig.suptitle("РАМАНУДЖАН ↔ ПРОЕКТ WMW:  c_q(n) 64×64 · R–N до n = 64 · "
                 "ℚ(√−7), h(−7) = 1 · The Ramanujan Journal 70 (2026)",
                 fontsize=15.5, y=0.982)

    # ------------------------------------------------------------- (а) карта
    gsA = gsL[0].subgridspec(2, 1, height_ratios=[0.85, 0.15], hspace=0.30)
    axA = fig.add_subplot(gsA[0])
    axA_note = fig.add_subplot(gsA[1]); axA_note.axis("off")

    maxabs = R["maxabs"]
    im = axA.imshow(C, cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-maxabs, vcenter=0, vmax=maxabs),
                    interpolation="nearest", aspect="equal")
    ticks = [0, 7, 15, 23, 31, 39, 47, 55, 63]
    labels = [1, 8, 16, 24, 32, 40, 48, 56, 64]
    axA.set_xticks(ticks); axA.set_xticklabels(labels)
    axA.set_yticks(ticks); axA.set_yticklabels(labels)
    axA.set_xlabel("n — аргумент суммы")
    axA.set_ylabel("q — модуль суммы")
    axA.set_xlim(-4.7, 63.5)
    axA.set_title("(а) Суммы Рамануджана c_q(n), q, n = 1..64 — диверджентная карта (нули — белые):\n"
                  f"фон Штернек ↔ комплексная сумма, max |Δ| = {R['dev_cq']:.1e}",
                  fontsize=11.5, pad=6)

    # полоса структур q: красное — простое, зелёное — квадрат
    def is_prime(k: int) -> bool:
        return k >= 2 and all(k % d for d in range(2, math.isqrt(k) + 1))

    for q in range(1, QMAX + 1):
        sq = math.isqrt(q)
        col = C_RED if is_prime(q) else (C_GREEN if sq * sq == q and q > 1 else "#e2e2e2")
        axA.add_patch(Rectangle((-3.55, q - 1.42), 1.9, 0.84, clip_on=False,
                                facecolor=col, edgecolor="white", linewidth=0.25))
    idx = np.arange(QMAX)
    axA.scatter(idx, idx, s=15, facecolors="none", edgecolors="#111111",
                linewidths=0.55, zorder=4)
    axA.annotate("диагональ q = n:\nc_q(q) = φ(q)", xy=(24, 25), xytext=(37, 6),
                 fontsize=10.4, ha="left", va="center", zorder=6,
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.6", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", lw=1.0, color="0.25"))
    axA.annotate("q = 9 = 3²: нули ⟺ gcd(9,n) = 1,\nт.е. (Z/9)* = {1,2,4,5,7,8}\n— цифры 1/7 (DR22)",
                 xy=(0.6, 8), xytext=(2.0, 30.0), fontsize=10.4, ha="left", va="center", zorder=6,
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.6", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", lw=1.0, color=C_GREEN))
    axA.annotate("q = 64 = 2⁶: c ≠ 0 только n = 32, 64", xy=(31, 63.3), xytext=(6.5, 50.5),
                 fontsize=10.4, ha="left", va="center", zorder=6,
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.6", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", lw=1.0, color="0.25"))
    cb = fig.colorbar(im, ax=axA, fraction=0.048, pad=0.02)
    cb.set_label(f"c_q(n)   (диапазон {R['minv']} … +{R['maxv']})", fontsize=12)
    cb.ax.tick_params(labelsize=11.5)

    note = ("структуры: кольца — диагональ q = n (c_q(q) = φ(q)); красная полоса — q простое (c_q(n) ∈ {−1, q−1});\n"
            "зелёные полосы — q = p² (нули при gcd(q,n) = 1); q = 9: (Z/9)* = {1,2,4,5,7,8} — цифры 1/7 (DR22);\n"
            f"нули c_q(n) = 0 ⟺ q/gcd(q,n) не бесквадратно — {R['n_zero']}/4096 ({R['pct_zero']:.1f}%); q = 64: c ≠ 0 лишь n = 32, 64;\n"
            f"мультипликативность по q: c_{{qm}} = c_q·c_m при (q,m) = 1 — проверено на {R['mult_pairs']} парах (qm ≤ 64, все n).")
    axA_note.text(0.5, 1.0, note, transform=axA_note.transAxes, ha="center", va="top",
                  fontsize=9.2, linespacing=1.40)

    # --------------------------------------------------------------- (б) R–N
    axB = fig.add_subplot(gsL[1])
    ns = np.array([r[0] for r in R["rn_rows"]])
    xs = np.array([r[1] for r in R["rn_rows"]], dtype=float)
    gaps = np.array([r[3] for r in R["rn_rows"]], dtype=float)
    marr = gaps == 0
    curve = np.array([math.sqrt((1 << int(n)) - 7) for n in ns])
    axB.semilogy(ns, curve, "-", color="0.72", lw=1.3, zorder=2, label="√(2ⁿ − 7)")
    axB.scatter(ns[~marr], xs[~marr], s=22, c="0.55", zorder=3, label="x = ⌊√(2ⁿ − 7)⌋")
    axB.scatter(ns[marr], xs[marr], s=110, c=C_RED, edgecolors="white", lw=1.3,
                zorder=5, label="решения (5 шт.)")
    offs = {3: (1.9, 0.02), 4: (-1.4, 1.60), 5: (2.3, -0.05), 7: (2.4, 1.40), 15: (2.0, 0.35)}
    for n, x in R["rn_sols"]:
        dx, dy = offs[n]
        axB.annotate(f"({n}, {x})", xy=(n, x), xytext=(n + dx, x * (10 ** dy)),
                     fontsize=11, weight="bold", color="#8b1a1a", zorder=6,
                     arrowprops=dict(arrowstyle="-", lw=0.8, color="#8b1a1a"))
    axB.set_xlim(2, 65.5)
    axB.set_ylim(0.6, 2e10)
    axB.set_xlabel("n — показатель степени (ось линейна)")
    axB.set_ylabel("x (логарифмическая шкала)")
    axB.set_title("(б) Рамануджан–Нагель x² + 7 = 2ⁿ: перебор n = 3..64 —\n"
                  "ровно 5 решений, других нет (полу-лог шкала)",
                  fontsize=11.5, pad=6)
    axB.legend(loc="upper left", framealpha=0.95, fontsize=10.5)
    axB.text(0.012, 0.785,
             "перебор n = 3..64: 5 решений (x > 0):\n"
             "(3,1), (4,3), (5,5), (7,11), (15,181);\n"
             "x = ±1, ±3, ±5, ±11, ±181 (x ↔ −x);\n"
             "классика: Рамануджан 1913, Нагель 1948;\n"
             f"мин. зазор у не-решений: {R['rn_gap_min']} (n = {R['rn_gap_min_n']})",
             transform=axB.transAxes, ha="left", va="top", fontsize=9.8,
             bbox=dict(boxstyle="round,pad=0.45", fc="#fbf7ef", ec="0.75"))
    axin = axB.inset_axes([0.575, 0.10, 0.40, 0.37])
    axin.scatter(ns[~marr], np.log10(gaps[~marr] + 1), s=10, c="0.6", lw=0)
    axin.scatter(ns[marr], np.log10(gaps[marr] + 1), s=30, c=C_RED, lw=0, zorder=3)
    axin.set_xlabel("n", fontsize=9.5)
    axin.set_ylabel("log₁₀(зазор + 1)", fontsize=9.5)
    axin.set_title("зазор до ближайшего квадрата", fontsize=10.0, pad=3)
    axin.tick_params(labelsize=9)

    # ------------------------------------------------------- (в) инфографика K7
    axC = fig.add_subplot(gsR[0]); axC.set_xlim(0, 100); axC.set_ylim(0, 100); axC.axis("off")
    axC.set_title("(в) ℚ(√−7): h(−7) = 1, ℤ[(1+√−7)/2] евклидово ⟹ UFD ⟹ решение R–N просто;\n"
                  "и связь с нашим h(−p)-конвейером", fontsize=11.5, pad=6)
    box_kw = dict(fc="#eef4fb", ec="#5b8db8")
    ys = [84.5, 69.7, 54.9, 40.1, 25.3, 10.5]
    hL = 12.0
    Ltexts = [
        "K7 = ℚ(√−7), дискриминант −7;\nкольцо целых O_K = ℤ[ω],  ω = (1+√−7)/2",
        "норма N(a + bω) = a² + ab + 2b² — евклидова\n⟹ O_K — UFD;   h(−7) = 1  (Lean: witness7_classNumber_one)",
        "2 расщепляется:  (2) = (ω)(σ(ω)),  ω·σ(ω) = 2;\nσ(ω) = 1−ω;  единицы O_K = {±1}",
        "R–N: x² + 7 = 2ⁿ (x нечётно) ⟹\nα = (x+√−7)/2 = t + ω ∈ O_K,  α·σ(α) = 2^(n−2)",
        "UFD + взаимная простота ⟹ α = ±ω^k ⟹\nx = ±s_k = ±(ω^k + σ(ω)^k)",
        "s_k² + 7 = 2^(k+2):  только k ∈ {1,2,3,5,13}\n⟹ (n, x) = (3,1), (4,3), (5,5), (7,11), (15,181)",
    ]
    for y, t in zip(ys, Ltexts):
        wrap_box(axC, 1.5, y, 55.0, hL, t, **box_kw, fs=9.7)
    for y1, y2 in zip(ys[:-1], ys[1:]):
        axC.add_patch(FancyArrowPatch((29, y1), (29, y2 + hL + 0.5), arrowstyle="-|>",
                                      mutation_scale=13, lw=1.5, color="#4a6f8f", zorder=1))
    Rtexts = [
        (73.5, 17.5, "Banwait, arXiv:2604.09808 (R–N, Lean 4):\nv1 — class number ℚ(√−7) и единицы;\n"
                     "v2 (~1800 строк) — прямо в евклидовой\nобласти ℤ[(1+√−7)/2]", "#fdf3e7", "#c98a3c"),
        (47.5, 21.5, "наш h(−p)-конвейер («цифры 1/p ↔ h(−p)»):\nX_{T/2}(1/p) = −(b+1)·h(−p);\n"
                     "для p = 7: X₃ = 1−4+2−8+5−7 = −11\n   = −11·h(−7),   h(−7) = 1\n— базовый случай конвейера", "#eef8ee", "#4f9d4f"),
        (21.5, 21.5, "проект: witness_p7.lean — integral_basis,\nh(−7) = 1;  rnagell_lean.lean — кирпичи rn_*;\n"
                     "открыто: гэп k ≡ 5 (mod 8) — RESEARCH\n(панель (г); rnagell_k5_check.py)", "#f2f0fa", "#7a6bb5"),
    ]
    for y, h, t, fc, ec in Rtexts:
        wrap_box(axC, 61.0, y, 38.0, h, t, fc, ec, fs=9.3)
    axC.add_patch(FancyArrowPatch((56.5, 75.7), (62.5, 76.5), arrowstyle="<|-|>",
                                  mutation_scale=13, lw=1.4, color="#666666", zorder=1))
    axC.text(50.0, 3.2, "евклидовость проверена численно (выборка, max N(ост.)/N(β) = "
             f"{R['ring']['euclid_worst']:.3f} < 1);  h(−7) = 1 — перебор приведённых форм",
             ha="center", va="center", fontsize=9.0, color="0.35")

    # --------------------------------------------------- (г) Ramanujan Journal
    axD = fig.add_subplot(gsR[1]); axD.set_xlim(0, 100); axD.set_ylim(0, 100); axD.axis("off")
    axD.set_title("(г) «The Ramanujan Journal», том 70 (2026):\n"
                  "Girstmair · DLOG-статья (кандидат №1) · R–N-гэп k ≡ 5 (mod 8)",
                  fontsize=11.5, pad=6)
    k5 = R["k5"]

    def th(x: int) -> str:
        return f"{x:,}".replace(",", " ")

    cards = [
        (70.0, 25.0, "#eaf2fb", "#5b8db8",
         "Girstmair, «On the variance of the digits of 1/p»",
         "The Ramanujan Journal 70 (2026); DOI 10.1007/s11139-026-01406-5; arXiv:2601.08416v3 (v1 13.01.2026).\n"
         "Наш контекст (b = 2, ord₂(p) = (p−1)/2, p ≡ 3 mod 4):  σ² = 1/4 − h(−p)²/(p−1)² —\n"
         "проверено на 418 простых p < 10⁴, 0 расхождений (REVIEW_GIRSTMAIR.md)."),
        (40.0, 22.0, "#fdf6e3", "#c9a227",
         "DLOG-статья — кандидат на подачу (№1 плана)",
         "«Cyclic numbers and discrete logarithms: rotations»; arXiv math.NT (cross math.CO), MSC 11L03.\n"
         "Подаётся первой по PUBLICATION_PLAN.md; вердикт по The Ramanujan Journal — RAM-LIT (готовится)."),
        (8.0, 29.0, "#f0f8f0", "#4f9d4f",
         "R–N-гэп k ≡ 5 (mod 8) — research (Lean-цель rn_lucas_solve_odd_large_mod5)",
         f"Прогон листа: J = 10⁶, k = 8j+5 (j ≥ 2) — проверено {th(k5['total'])} значений; нарушений Р-Н-инварианта\n"
         f"v₂(s_k²+7) < k+2 — {k5['rn_bad']} (max v₂ = {k5['maxval']}, j = {th(k5['maxj'])}). Равенство v₂ = 6 + v₂(j−1) верно при\n"
         f"v₂(j−1) ≤ 7 ({th(k5['cnt']['m<=7'])}), нарушается при v₂(j−1) ≥ 8 ({th(k5['eq_bad'])} из {th(k5['total'])}):\n"
         "доказывать нужно оценку (а не равенство)."),
    ]
    for y, h, fc, ec, title, body in cards:
        axD.add_patch(Rectangle((1.0, y), 98.0, h, fc=fc, ec=ec, lw=1.3, zorder=1))
        axD.text(2.6, y + h - 2.2, title, fontsize=11.0,
                 weight="bold", va="top", ha="left", zorder=2)
        axD.text(2.6, y + h - 6.0, body, fontsize=9.5,
                 va="top", ha="left", zorder=2, linespacing=1.55)
    axD.text(2.5, 2.2, "Все числа панели — из прогонов: REVIEW_GIRSTMAIR.md (418 простых),\n"
             "PUBLICATION_PLAN.md, rnagell_k5_check / этот лист (J = 10⁶).",
             fontsize=9.0, color="0.38", va="bottom")

    fig.text(0.036, 0.040,
             "Числа — из прогона ath/research/vis_ram.py (13.09.2026): c_q-таблица 64×64 (4096 клеток), "
             "R–N перебор n = 3..64, J = 10⁶ для k ≡ 5 (mod 8); скрипт падает на ассерте при расхождении.",
             fontsize=10.0)
    fig.text(0.036, 0.020,
             "PNG: ath/docs/final/wnw/visuals/vis_ram_1.png · отчёт: ath/research/vis_ram_report.md "
             "(+ копия в visuals/) · источники: DR22_ramanujan.md, rnagell_lean.lean, witness_p7.lean, "
             "REVIEW_GIRSTMAIR.md, PUBLICATION_PLAN.md, rnagell_k5_check.md.",
             fontsize=9.4, color="0.4")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=150)
    plt.close(fig)
    print(f"[save] {PNG_PATH} ({PNG_PATH.stat().st_size} bytes)")
    return PNG_PATH


# ====================================================================== report
def fmt_matrix(C: np.ndarray, k: int = 16) -> str:
    rows = ["| q\\n | " + " | ".join(str(n) for n in range(1, k + 1)) + " |",
            "|---" * (k + 1) + "|"]
    for q in range(1, k + 1):
        rows.append(f"| **{q}** | " + " | ".join(str(int(v)) for v in C[q - 1, :k]) + " |")
    return "\n".join(rows)


def write_report(R: dict, elapsed: float) -> list[Path]:
    C = R["C"]
    k5 = R["k5"]
    L: list[str] = []
    A = L.append
    A("# VIS-RAM — лист «Рамануджан ↔ проект» (RAM-VIS)")
    A("")
    A(f"Дата прогона: {time.strftime('%Y-%m-%d %H:%M:%S')}. Генератор: `ath/research/vis_ram.py`; "
      f"запуск `/usr/local/bin/python3.14 ath/research/vis_ram.py`; время {elapsed:.1f} с.")
    A(f"Окружение: python {sys.version.split()[0]}, numpy {np.__version__}, matplotlib {matplotlib.__version__}.")
    A("")
    A("**Файлы:**")
    A("")
    A("| Файл | Что |")
    A("|---|---|")
    A("| `ath/docs/final/wnw/visuals/vis_ram_1.png` | лист из 4 панелей (а–г) |")
    A("| `ath/research/vis_ram_report.md` | этот отчёт (рядом со скриптом) |")
    A("| `ath/docs/final/wnw/visuals/vis_ram_report.md` | копия отчёта рядом с PNG |")
    A("")
    A("## 0. Что на листе")
    A("")
    A("- **(а)** тепловая карта c_q(n), q, n = 1..64: целочисленная формула фон Штернека, "
      "сверенная с комплексной суммой Σ_{(k,q)=1} e^(2πikn/q); диверджентная палитра, нули — белые; "
      "отмечены диагональ q = n, простые q, квадраты q = p², нуль-структура и мультипликативность;")
    A("- **(б)** Рамануджан–Нагель x² + 7 = 2ⁿ: полный перебор n = 3..64 на полу-лог шкале — "
      "ровно 5 решений, новых нет (мин. зазор до ближайшего квадрата у не-решений);")
    A("- **(в)** мини-инфографика ℚ(√−7): h(−7) = 1, ℤ[(1+√−7)/2] евклидово ⟹ UFD ⟹ "
      "x = ±s_k; мост к нашему h(−p)-конвейеру и Banwait Lean;")
    A("- **(г)** текстовая панель «The Ramanujan Journal», том 70 (2026): Girstmair (наш контекст), "
      "DLOG-статья (кандидат №1 на подачу), R–N-гэп k ≡ 5 (mod 8) — research.")
    A("")
    A("## 1. Панель (а): таблица c_q(n), q, n = 1..64")
    A("")
    A("Метод: c_q(n) = Σ_{d | gcd(q,n)} d·μ(q/d) (Клюйвер–фон Штернек). Независимая сверка: "
      "прямая комплексная сумма по k ∈ (Z/q)* для всех 4096 пар (q, n).")
    A(f"**Сверка:** max |c_q(n) − Σ e^(2πikn/q)| = {R['dev_cq']:.3e} (машинный ноль; порог 10⁻⁹).")
    A("")
    A("Диапазон значений: "
      f"от {R['minv']} до +{R['maxv']} (max |c| = {R['maxabs']}); "
      f"нулей: {R['n_zero']} из 4096 = {R['pct_zero']:.1f}%.")
    A("")
    A("Проверенные структурные факты (ассерты прогона):")
    A("")
    A("1. строка q = 1 — всюду 1; диагональ: c_q(q) = φ(q) для всех q ≤ 64;")
    A("2. c_q(1) = μ(q) — совпало для всех q (μ — решето);")
    A("3. c_q(n) = 0 ⟺ q/gcd(q,n) не бесквадратно — проверено для всех 4096 клеток;")
    A("4. c_q(n) = φ(q) ⟺ q | n (в частности на диагонали q = n);")
    A("5. мультипликативность по q: c_{qm}(n) = c_q(n)·c_m(n) при (q,m) = 1 — проверено для всех "
      f"взаимно простых пар с qm ≤ 64 ({R['mult_pairs']} пар) и всех n ≤ 64;")
    A(f"6. контрольные строки: c_4(n=0..3) = {R['c4']}; c_9(n=0..8) = {R['c9']} — совпало с DR22;")
    A("7. q = 64 = 2⁶: ненулевые значения только при n = 32 (c = −32) и n = 64 (c = 32);")
    A("   q = 9 = 3²: нули ровно при gcd(9,n) = 1, т.е. (Z/9)* = {1,2,4,5,7,8} — набор цифр 1/7 (DR22).")
    A("")
    A("Фрагмент таблицы (q, n = 1..16):")
    A("")
    A(fmt_matrix(C, 16))
    A("")
    A("## 2. Панель (б): Рамануджан–Нагель x² + 7 = 2ⁿ, перебор до n = 64")
    A("")
    A("Перебор прямой: для каждого n = 3..64 считается y = 2ⁿ − 7 и x = ⌊√y⌋; решение — "
      "тогда и только тогда, когда x² = y (точная целочисленная арифметика, без float).")
    A("")
    A("| n | x (положительное) | x² + 7 | 2ⁿ | проверка |")
    A("|---|---|---|---|---|")
    for n, x in R["rn_sols"]:
        A(f"| {n} | {x} | {x * x + 7} | {1 << n} | ✓ x² + 7 = 2ⁿ |")
    A("")
    A(f"**Результат перебора n = 3..64:** решений ровно {len(R['rn_sols'])} (с точностью до x ↔ −x): "
      "(3, ±1), (4, ±3), (5, ±5), (7, ±11), (15, ±181). Других нет; "
      f"2⁶⁴ − 7 — не квадрат (проверено isqrt). Это согласуется с классикой (Рамануджан 1913, Нагель 1948: "
      "решений ровно пять).")
    A("")
    A(f"Наименьший зазор до ближайшего квадрата среди не-решений: {R['rn_gap_min']} (n = {R['rn_gap_min_n']}); "
      "для решений зазор = 0 (на листе — врезка log₁₀(зазор + 1)).")
    A("")
    A("Связь с K7-машинерией (ассерты того же прогона): последовательность Люка "
      "s_k = ω^k + σ(ω)^k (s₀ = 2, s₁ = 1, s_{k+2} = s_{k+1} − 2s_k):")
    A("")
    A(f"s₁..s₁₃ = {', '.join(str(v) for v in R['s_list'])}.")
    A("")
    A("Проверено: s_k² + 7 = 2^(k+2) ровно для k ∈ {1, 2, 3, 5, 13} (и только для них при k ≤ 34); "
      "x = ±s_k даёт x ∈ {±1, ±3, ±5, ±11, ±181} — в точности решения выше.")
    A("")
    A("## 3. Панель (в): ℚ(√−7), h(−7) = 1, евклидовость, R–N")
    A("")
    A("Числа прогона:")
    A("")
    A(f"- **h(−7) = {R['h7']}** — подсчёт приведённых положительно определённых бинарных "
      "квадратичных форм дискриминанта −7 (для контроля: h(−19) = 1, h(−23) = 3 — тоже сошлось).")
    A(f"- **евклидовость** ℤ[(1+√−7)/2] (норма N(a+bω) = a² + ab + 2b²): выборка "
      f"{R['ring']['euclid_cases']} пар (α, β), поиск γ по сетке ±8; "
      f"максимум N(α − βγ)/N(β) = {R['ring']['euclid_worst']:.3f} < 1 (норма убывает) — "
      "согласуется с норм-евклидовостью, формализованной Banwait (arXiv:2604.09808, v2);")
    A("- мультипликативность нормы: N(αβ) = N(α)N(β) — проверено на полной сетке координат ±8;")
    A("- **мост R–N ↔ K7:** для α = (x+√−7)/2 = t + ω (t = (x−1)/2), σ(α) = (x−√−7)/2: "
      "α·σ(α) = t² + t + 2 = 2^(n−2) — сошлось для всех пяти решений;")
    A(f"- **h(−p)-конвейер проекта:** X₃(1/7) = 1−4+2−8+5−7 = {R['rn_bridge']['x3_seven']} = "
      "−(10+1)·h(−7), h(−7) = 1 — базовый случай связи «цифры 1/p ↔ h(−p)»;")
    A("- Banwait (arXiv:2604.09808, Lean 4): v1 — кольцо целых ℚ(√−7), class number, единицы; "
      "v2 (~1800 строк) — прямо в евклидовой области ℤ[(1+√−7)/2] (по formalization_novelty.md).")
    A("")
    A("## 4. Панель (г): «The Ramanujan Journal», том 70 (2026)")
    A("")
    A("1. **Girstmair**, «On the variance of the digits of 1/p» — The Ramanujan Journal 70 (2026); "
      "DOI 10.1007/s11139-026-01406-5; arXiv:2601.08416v3. Наш контекст: для b = 2, "
      "ord₂(p) = (p−1)/2, p ≡ 3 mod 4: σ² = 1/4 − h(−p)²/(p−1)² — проверено на 418 простых "
      "p < 10⁴ (0 расхождений; ath/docs/papers/REVIEW_GIRSTMAIR.md).")
    A("2. **DLOG-статья** («Cyclic numbers and discrete logarithms: rotations») — кандидат №1 "
      "плана подачи (PUBLICATION_PLAN.md): arXiv math.NT, MSC 11L03; вердикт по The Ramanujan "
      "Journal — подзадача RAM-LIT (готовится).")
    A("3. **R–N-гэп k ≡ 5 (mod 8)** — research: Lean-цель `rn_lucas_solve_odd_large_mod5`. "
      f"Прогон этого листа, J = 10⁶ (k = 8j+5, j ≥ 2, по модулю 2⁹⁶): проверено {k5['total']} значений; "
      f"нарушений Р-Н-инварианта v₂(s_k²+7) < k+2 — {k5['rn_bad']} (max v₂ = {k5['maxval']} "
      f"при j = {k5['maxj']}). Равенство v₂ = 6 + v₂(j−1): точно при v₂(j−1) ≤ 7 "
      f"({k5['cnt']['m<=7']} значений, 0 нарушений), нарушается при v₂(j−1) = 8 "
      f"({k5['bad']['m=8']}) и при v₂(j−1) ≥ 9 ({k5['bad']['m>=9']}, «застревание» v₂ = 14): "
      f"суммарно {k5['eq_bad']} нарушений из {k5['total']}. Доказывать нужно оценку, а не равенство.")
    A("")
    A("## 5. Ассерты прогона (все зелёные)")
    A("")
    A("- `rn_scan`: множество решений R–N при n = 3..64 в точности "
      "{(3,1), (4,3), (5,5), (7,11), (15,181)}; каждая пара проверена как x² + 7 = 2ⁿ; 2⁶⁴ − 7 — не квадрат;")
    A("- `c_q`: сверка с комплексной суммой (< 10⁻⁹); нуль-структура (4096); мультипликативность; "
      "диагональ/φ(q); c_q(1) = μ(q); контрольные строки c_4, c_9;")
    A("- `lucas_check`: s_k² + 7 = 2^(k+2) ⟺ k ∈ {1,2,3,5,13} (k ≤ 34);")
    A("- `k5_scan`: total = 999999, rn_bad = 0, eq_bad = 3906, max v₂ = 25 (j = 504065);")
    A("- `count_reduced_forms(−7) = 1` (±19 → 1, −23 → 3); `check_ring`: норма мультипликативна, "
      "евклидова выборка < 1; мост α·σ(α) = 2^(n−2) для пяти решений; X₃(1/7) = −11.")
    A("")
    A("## 6. Воспроизводимость")
    A("")
    A("- генератор: `ath/research/vis_ram.py` (numpy + matplotlib, детерминирован; "
      "ассерты роняют прогон при расхождении);")
    A(f"- прогон: {time.strftime('%Y-%m-%d %H:%M:%S')}, ≈{elapsed:.1f} с; "
      f"PNG: {PNG_PATH};")
    A("- зависимости: python ≥ 3.14 (испытан 3.14.0), numpy 2.5.3, matplotlib 3.10.7.")
    A("")
    A("## 7. Правки после визуального аудита (RAM-VIS-FIX)")
    A("")
    A("Лист перегенерирован; числа, формулы и ассерты не менялись — только вёрстка и кегли.")
    A("")
    A("1. **Шапка.** suptitle разнесён с двухстрочными заголовками панелей (а)/(в): поднят")
    A("   (y 0.972 → 0.982), верхняя граница сетки опущена (top 0.928 → 0.902) — наложения")
    A("   строк нет (программный контроль bbox: зазор ≈ 60 px).")
    A("2. **Панель (а).** Сноска «структуры: …» разнесена с подписью оси и заголовком (б):")
    A("   hspace внутренней сетки 0.10 → 0.30; сноска — 4 строки по ~110 символов (кегль 9.2,")
    A("   linespacing 1.40). Кегли: тики оси Y 10.5 → 11.5, ylabel «q — модуль суммы» 12 → 13;")
    A("   подписи внутри heatmap 9.4 → 10.4; аннотации «диагональ q = n» (xytext 31,15 → 37,6)")
    A("   и «q = 9» (9.5,20.5 → 2,30) разведены — пересечений нет; colorbar 11 → 12 / 10 → 11.5.")
    A("3. **Панель (в).** Тексты боксов вычитаны; имена и формулы сверены с файлами репозитория:")
    A("   `rnagell_lean.lean` (есть `rn_lucas_solve_odd_large_mod5`, def Prop, строка 2767),")
    A("   `witness_p7.lean` (есть `integral_basis`, строка 471; `witness7_classNumber_one`),")
    A("   `rnagell_k5_check.py`/`.md`, `REVIEW_GIRSTMAIR.md`, `PUBLICATION_PLAN.md`,")
    A("   `DR22_ramanujan.md` — все существуют. Опечаток в исходном скрипте нет: упоминавшиеся")
    A("   в акте аудита «rǎn», «rm:gell_k5_check.py», «R-N-грăn» — артефакты OCR мелкого кегля")
    A("   (в файле нет combining-символов и таких подстрок). Кегли правых боксов 9.1 → 9.3,")
    A("   сноски 8.8 → 9.0; правая колонка боксов расширена (37 → 38).")
    A("4. **Панель (г).** Заголовок согласован с остальными панелями (11.5):")
    A("   «(г) «The Ramanujan Journal», том 70 (2026): Girstmair · DLOG-статья (кандидат №1) ·")
    A("   R–N-гэп k ≡ 5 (mod 8)»; заголовки карточек отделены от тела (раздельные Text-объекты),")
    A("   кегль сноски 8.6 → 9.0.")
    A("5. **Общий контроль.** Подписи точек (б) (3,1), (4,3), (5,5), (7,11), (15,181) разнесены")
    A("   (offs); xlabel (б) поднят (bottom 0.086 → 0.092), нижняя подпись опущена (0.045 → 0.040)")
    A("   — пересечение устранено. Программный аудит bbox (все Text/легенды/colorbar/fig.text):")
    A("   0 пересечений, 0 выходов за пределы фигуры.")
    A("")

    text = "\n".join(L) + "\n"
    REPORT_LOCAL.write_text(text, encoding="utf-8")
    REPORT_VIS.write_text(text, encoding="utf-8")
    print(f"[report] {REPORT_LOCAL} ({REPORT_LOCAL.stat().st_size} bytes)")
    print(f"[report] {REPORT_VIS} ({REPORT_VIS.stat().st_size} bytes)")
    return [REPORT_LOCAL, REPORT_VIS]


# ====================================================================== main
def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS-RAM — лист «Рамануджан ↔ проект»")
    print(f"python {sys.version.split()[0]} | numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    print("=" * 78)
    R = run_checks()
    R["rn_n_sol"] = len(R["rn_sols"])
    print(f"[а] c_q: сверка max|Δ| = {R['dev_cq']:.3e}; нулей {R['n_zero']}/4096 "
          f"({R['pct_zero']:.1f}%); диапазон [{R['minv']}, {R['maxv']}]; "
          f"мультипликативность: {R['mult_pairs']} пар — OK")
    print(f"[б] R–N n=3..64: решения {R['rn_sols']}; мин. зазор у не-решений "
          f"{R['rn_gap_min']} (n={R['rn_gap_min_n']})")
    print(f"[в] h(−7) = {R['h7']}; евклидова выборка: max ratio = "
          f"{R['ring']['euclid_worst']:.4f} ({R['ring']['euclid_cases']} случаев); X₃(1/7) = "
          f"{R['rn_bridge']['x3_seven']}")
    k5 = R["k5"]
    print(f"[г] k≡5 mod 8 (J=10⁶): total={k5['total']}, нарушений Р-Н-инварианта={k5['rn_bad']}, "
          f"eq_bad={k5['eq_bad']}, max v₂={k5['maxval']} (j={k5['maxj']})")
    print(f"проверки: {R['elapsed_checks']:.1f} с")
    draw_figure(R)
    write_report(R, time.time() - t0)
    print(f"готово за {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
