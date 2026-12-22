#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-RAM2 / лист 1 — «Карта стыковочных пар» (P, Q = 2P−1), база 10.

Стыковочная пара: простые P, Q = 2P−1, ord_P(10) = P−1 (P full-reptend)
и ord_Q(10) = P−1 (эквивалентно: Q | 10^((P−1)/2) + 1, «Q — компаньон
с m = 2»). Данные: ath/research/orbit_pairs_deep_pairs_1e7.tsv — 2443 пары
до 10⁷ (первые 30 — в ath/research/orbit_pairs_deep.md, §3.2).

Панели листа:
  (а) карта: scatter P vs Q = 2P−1 (log–log); серым — все «кандидаты»
      (P, Q оба простые; пересчёт решетом, 56 155 шт. до 10⁷); цветом —
      2443 пары в разбивке по классам P mod 40 ∈ {7, 19, 21};
      выделены (7,13) и (727,1453); врезка — зум на первые пары;
  (б) плотность: пары по бинам 0.2 декады на [10⁵, 10⁷] vs эвристика
      N(X) ≈ A·li₂(X), A = 0.0555 ≈ 0.37·½·0.30 (Артин · rep-½ · φ(T)/T);
      врезка — сходимость A(X) = N(X)/li₂(X);
  (в) распределения-структуры: классы P mod 40; итог критерия сдвигов
      (fixed/free_bad: полное совпадение только у (7,13)); кандидат
      r = ρ_Q(1)+1 ∈ {5, 6, 9, 10}; текстовая карточка выводов.

Выход:
  ath/docs/final/wnw/visuals/vis_pairs_map.png
  ath/research/vis_pairs_map_metrics.json   (числа для vis_ram2_report)

Запуск: /usr/local/bin/python3.14 ath/research/vis_pairs_map.py
Все числа проверяются ассертами (скрипт падает при расхождении).
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from mpmath import mp, mpf, log as mplog, li as mpli

HERE = Path(__file__).resolve().parent
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"
PNG_PATH = OUTDIR / "vis_pairs_map.png"
METRICS = HERE / "vis_pairs_map_metrics.json"
PAIRS_TSV = HERE / "orbit_pairs_deep_pairs_1e7.tsv"

LIMIT = 10 ** 7
A_MODEL = 0.37 * 0.5 * 0.30        # = 0.0555 (Артин · rep · φ̄)

C_CLS = {7: "#1f77b4", 19: "#d62728", 21: "#2ca02c"}
C_GRAY, C_GOLD = "#bfbfbf", "#f2a900"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.titlesize": 12.6,
    "axes.labelsize": 12.6,
    "xtick.labelsize": 11.0,
    "ytick.labelsize": 11.0,
    "legend.fontsize": 10.4,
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


# ------------------------------------------------------------------ данные
def load_pairs(path: Path):
    rows, header = [], None
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if header is None and line.startswith("P\t"):
                header = line.split("\t")
                continue
            parts = line.split("\t")
            parts += [""] * (len(header) - len(parts))
            rows.append(parts)
    return header, rows


def candidates_upto(limit: int) -> np.ndarray:
    """Простые 5 ≤ P ≤ limit с простым Q = 2P−1 (решето numpy до 2·limit).

    P = 2, 3 исключены (как в отчёте orbit_pairs_deep.md: они выпадают из
    орбитной постановки: gcd(10, P·Q) ≠ 1 для Q = 3, 5).
    """
    sieve = np.ones(2 * limit, dtype=bool)
    sieve[:2] = False
    for i in range(2, math.isqrt(2 * limit) + 1):
        if sieve[i]:
            sieve[i * i:: i] = False
    ps = np.nonzero(sieve[: limit + 1])[0].astype(np.int64)
    ps = ps[ps >= 5]
    ok = sieve[2 * ps - 1]
    return ps[ok]


mp.dps = 30
_C_LI2 = mpli(2) - 2 / mplog(2)      # li₂(x) = li(x) − x/ln x − C, li₂(2) = 0


def li2(x) -> float:
    x = mpf(x)
    return float(mpli(x) - x / mplog(x) - _C_LI2)


# ------------------------------------------------------------- проверки
def run_checks():
    t0 = time.time()
    R: dict = {}

    hdr, rows = load_pairs(PAIRS_TSV)
    assert hdr is not None and len(rows) == 2443, f"пар должно быть 2443, есть {len(rows)}"
    assert rows[0][0] == "7" and rows[0][1] == "13"
    assert rows[1][0] == "727" and rows[1][1] == "1453"
    P = np.array([int(r[0]) for r in rows], dtype=np.int64)
    Q = np.array([int(r[1]) for r in rows], dtype=np.int64)
    assert np.array_equal(Q, 2 * P - 1)
    R["P"], R["Q"] = P, Q
    assert int(P.max()) == 9_993_019 and int(Q.max()) == 19_986_037

    v2 = Counter(r[3] for r in rows)
    assert v2 == Counter({"1": 1845, "2": 598}), dict(v2)
    R["v2"] = {int(k): v for k, v in sorted(v2.items())}

    p40 = Counter(int(r[0]) % 40 for r in rows)
    assert p40 == Counter({7: 933, 19: 912, 21: 598}), dict(p40)
    R["p_mod_40"] = dict(sorted(p40.items()))
    q40 = Counter(int(r[1]) % 40 for r in rows)
    assert q40 == Counter({13: 933, 37: 912, 1: 598}), dict(q40)
    R["q_mod_40"] = dict(sorted(q40.items()))
    # кросс-таблица «класс P mod 40 ↔ (P mod 8, P mod 10)» — эмпирическая жёсткость
    cross = Counter((int(r[0]) % 8, int(r[0]) % 10) for r in rows)
    assert cross == Counter({(7, 7): 933, (3, 9): 912, (5, 1): 598}), dict(cross)
    R["p8_x_p10"] = {f"{a},{b}": c for (a, b), c in sorted(cross.items())}

    fixed = Counter(r[17] for r in rows)
    assert fixed == Counter({"-1": 1, "1": 2442}), dict(fixed)
    free = Counter(r[18] for r in rows)
    assert free == Counter({"-1": 1, "1": 1523, "2": 919}), dict(free)
    R["fixed_bad"] = dict(sorted(fixed.items()))
    R["free_bad"] = dict(sorted(free.items()))
    rcand = Counter(int(r[16]) for r in rows)
    assert rcand == Counter({5: 765, 6: 1080, 9: 260, 10: 338}), dict(rcand)
    R["r_cand"] = dict(sorted(rcand.items()))

    dec = Counter(len(str(int(r[0]))) - 1 for r in rows)
    assert dec == Counter({0: 1, 2: 1, 3: 10, 4: 41, 5: 297, 6: 2093}), dict(dec)
    R["decades"] = dict(sorted(dec.items()))

    cand = candidates_upto(LIMIT)
    assert len(cand) == 56_155, f"кандидатов должно быть 56 155, найдено {len(cand)}"
    R["n_cand"] = int(len(cand))
    R["cand"] = cand
    R["n_pairs"] = int(len(rows))
    R["ratio_cand"] = len(rows) / len(cand)

    # li₂ и модель
    R["li2"] = {f"{10**k:g}": li2(10 ** k) for k in (3, 4, 5, 6, 7)}
    A_at = {}
    for X, n in ((10 ** 3, 2), (10 ** 4, 12), (10 ** 5, 53), (10 ** 6, 350), (10 ** 7, 2443)):
        A_at[f"{X:g}"] = n / li2(X)
    R["A_fact"] = A_at
    R["A_model"] = A_MODEL

    # бины 0.2 декады на [10^5, 10^7]
    edges = [10 ** (5 + 0.2 * m) for m in range(11)]
    fact, model = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        fact.append(int(((P >= a) & (P < b)).sum()))
        model.append(A_MODEL * (li2(b) - li2(a)))
    R["bin_edges"] = edges
    R["bin_fact"] = fact
    R["bin_model"] = model
    assert sum(fact) == 2390, sum(fact)                    # = 2443 − 53 (до 10⁵)
    assert abs(sum(model) - 2417.2) < 1.0, sum(model)      # модель на [10⁵,10⁷]
    R["bin_total_fact"] = sum(fact)
    R["bin_total_model"] = sum(model)

    R["elapsed"] = time.time() - t0
    return R


# -------------------------------------------------------------- рисование
def build_figure(R: dict) -> "plt.Figure":
    P, Q = R["P"], R["Q"]
    cand = R["cand"]
    p40 = P % 40

    fig = plt.figure(figsize=(17.4, 12.4))
    gs = fig.add_gridspec(2, 2, left=0.052, right=0.985, top=0.895, bottom=0.072,
                          wspace=0.155, hspace=0.34, height_ratios=[1.22, 0.78])

    fig.suptitle("СТЫКОВОЧНЫЕ ПАРЫ (P, Q = 2P−1), база 10:  ord_P(10) = P−1, ord_Q(10) = P−1 — "
                 "2443 пары до 10⁷ из 56 155 кандидатов", fontsize=15.0, y=0.976)

    # ------------------------------------------------------------- (а) карта
    axA = fig.add_subplot(gs[0, 0])
    axA.scatter(cand, 2 * cand - 1, s=2.6, c=C_GRAY, alpha=0.55, lw=0, zorder=2,
                label=f"кандидаты (P, Q простые): {fmt(R['n_cand'])}")
    cls_lab = {7: f"класс P≡7 (mod 40): {fmt(R['p_mod_40'][7])}",
               19: f"класс P≡19 (mod 40): {fmt(R['p_mod_40'][19])}",
               21: f"класс P≡21 (mod 40), 16-форма: {fmt(R['p_mod_40'][21])}"}
    for cls, color in C_CLS.items():
        m = p40 == cls
        axA.scatter(P[m], Q[m], s=13, c=color, lw=0, zorder=4, label=cls_lab[cls])
    xline = np.array([5.0, 2.2e7])
    axA.plot(xline, 2 * xline - 1, ls="--", lw=1.3, c="0.45", zorder=1)
    axA.scatter([7, 727], [13, 1453], s=190, facecolors="none", edgecolors=C_GOLD, lw=2.4, zorder=6)
    axA.scatter([7, 727], [13, 1453], s=42, c="#111111", marker="x", lw=1.6, zorder=7)
    axA.text(0.475, 0.965,
             "(7,13) — минимальная: сдвиги совпадают (5 = 10⁻¹ mod 7)\n"
             "(727,1453): 10⁻¹ ≡ 509 — срыв fixed-базы на s = 1",
             transform=axA.transAxes, ha="left", va="top", fontsize=10.2, zorder=9,
             bbox=dict(boxstyle="round,pad=0.35", fc="#fffbe8", ec="#c9a227", alpha=0.97))
    axA.annotate("", xy=(7, 13), xytext=(0.50, 0.86), textcoords="axes fraction",
                 arrowprops=dict(arrowstyle="->", lw=1.0, color="#8a6d1a",
                                 connectionstyle="arc3,rad=0.12"), zorder=8)
    axA.annotate("", xy=(727, 1453), xytext=(0.60, 0.82), textcoords="axes fraction",
                 arrowprops=dict(arrowstyle="->", lw=1.0, color="#8a6d1a",
                                 connectionstyle="arc3,rad=0.10"), zorder=8)
    axA.text(1.6e5, 3.2e5, "Q = 2P−1  (наклон 1)", fontsize=10.4, color="0.35", rotation=34.5,
             ha="center", va="center", zorder=3,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.85))
    axA.set_xscale("log")
    axA.set_yscale("log")
    axA.set_xlim(5.0, 2.2e7)
    axA.set_ylim(9.0, 5.5e7)
    axA.set_xlabel("P — простой, ord_P(10) = P−1  (лог. шкала)")
    axA.set_ylabel("Q = 2P−1, ord_Q(10) = P−1  (лог. шкала)")
    axA.set_title("(а) Карта пар (P, Q = 2P−1) до 10⁷: серые — 56 155 кандидатов, цветные — 2443 пары;\n"
                  "три класса P mod 40; звёздочками — (7,13) и (727,1453)", fontsize=11.8, pad=6)
    axA.legend(loc="lower right", framealpha=0.96, fontsize=9.7, borderpad=0.5)

    axZ = axA.inset_axes([0.045, 0.545, 0.40, 0.41])
    mz = P <= 8000
    cz = cand[cand <= 8000]
    axZ.scatter(cz, 2 * cz - 1, s=3.5, c=C_GRAY, alpha=0.6, lw=0, zorder=2)
    for cls, color in C_CLS.items():
        mm = mz & (p40 == cls)
        axZ.scatter(P[mm], Q[mm], s=17, c=color, lw=0, zorder=4)
    axZ.scatter([7, 727], [13, 1453], s=46, facecolors="none", edgecolors=C_GOLD, lw=1.6, zorder=6)
    axZ.annotate("(7,13)", xy=(7, 13), xytext=(16, 110), fontsize=9.4, zorder=7,
                 arrowprops=dict(arrowstyle="->", lw=0.9, color="0.2"))
    axZ.annotate("(727,1453)", xy=(727, 1453), xytext=(85, 470), fontsize=9.4, zorder=7,
                 arrowprops=dict(arrowstyle="->", lw=0.9, color="0.2"))
    axZ.set_xscale("log")
    axZ.set_yscale("log")
    axZ.set_xlim(5, 8000)
    axZ.set_ylim(9, 16000)
    axZ.set_title("зум: первые 6 пар (P ≤ 8000)", fontsize=9.4, pad=3)
    axZ.tick_params(labelsize=8.4)
    axZ.grid(alpha=0.3)

    # ---------------------------------------------------- (б) плотность+модель
    axB = fig.add_subplot(gs[0, 1])
    edges, fact, model = R["bin_edges"], R["bin_fact"], R["bin_model"]
    A_MOD = R["A_model"]
    for a, b, h in zip(edges[:-1], edges[1:], fact):
        axB.add_patch(Rectangle((a, 0.0), b - a, h, fc="#bcd2e8", ec="#4878a8", lw=0.9, zorder=2))
    centers = [math.sqrt(a * b) for a, b in zip(edges[:-1], edges[1:])]
    axB.plot(centers, model, "o--", color="#d62728", lw=1.7, ms=5.2, zorder=4,
             label="модель по бинам (0.2 декады)")
    axB.set_xscale("log")
    axB.set_xlim(edges[0] * 0.93, edges[-1] * 1.07)
    axB.set_ylim(0, 980)
    axB.set_xlabel("X — граница пары P (лог. шкала)")
    axB.set_ylabel("пар в бине (0.2 декады)")
    axB.set_title("(б) Плотность пар по бинам 10^(k/5) на [10⁵, 10⁷] vs эвристика N ≈ A·li₂(X)",
                  fontsize=11.8, pad=6)
    axB.legend(loc="upper left", framealpha=0.96, fontsize=9.7, title=(
        f"эвристика: A = {A_MOD:.4f} = 0.37·½·0.30  (Артин · rep · φ̄)\n"
        f"10⁵–10⁷: факт {fmt(R['bin_total_fact'])} vs модель {R['bin_total_model']:.0f} "
        f"(×{R['bin_total_fact'] / R['bin_total_model']:.3f}); бины: 0.91–1.07"),
        title_fontsize=9.3)

    axI = axB.inset_axes([0.585, 0.545, 0.375, 0.35])
    xs = [10 ** k for k in (3, 4, 5, 6, 7)]
    ys = [R["A_fact"][f"{x:g}"] for x in xs]
    axI.semilogx(xs, ys, "o-", color="#2ca02c", lw=1.4, ms=5)
    axI.axhline(A_MOD, color="#d62728", ls="--", lw=1.3)
    for x, y in zip(xs, ys):
        axI.annotate(f"{y:.4f}", (x, y), textcoords="offset points", xytext=(0, 6),
                     ha="center", fontsize=7.8, color="#1a5c1a")
    axI.set_xlim(3e2, 3e7)
    axI.set_ylim(0.050, 0.081)
    axI.set_title("врезка: A(X) = N(X)/li₂(X) → 0.055", fontsize=9.2, pad=3)
    axI.tick_params(labelsize=8.2)
    axI.grid(alpha=0.3)

    # ------------------------------------------------- (в) нижний ряд структур
    gsb = gs[1, :].subgridspec(1, 4, wspace=0.34, width_ratios=[0.95, 1.0, 0.78, 1.6])
    axC1 = fig.add_subplot(gsb[0])
    axC2 = fig.add_subplot(gsb[1])
    axC3 = fig.add_subplot(gsb[2])
    axT = fig.add_subplot(gsb[3])
    axT.axis("off")

    classes = [7, 19, 21]
    vals = [R["p_mod_40"][c] for c in classes]
    axC1.bar(range(3), vals, color=[C_CLS[c] for c in classes], width=0.62, zorder=3)
    for i, (c, v) in enumerate(zip(classes, vals)):
        axC1.text(i, v + 22, fmt(v), ha="center", va="bottom", fontsize=11.0, weight="bold")
    axC1.set_xticks(range(3))
    axC1.set_xticklabels(["P≡7\nQ≡13, v₂=1", "P≡19\nQ≡37, v₂=1", "P≡21\nQ≡1, v₂=2"], fontsize=9.8)
    axC1.set_ylim(0, 1120)
    axC1.set_ylabel("пар")
    axC1.set_title("(в1) Разрешённые классы\nP mod 40: {7, 19, 21}", fontsize=11.6, pad=5)

    labels = ["полное\n(7,13)", "срыв s=1\n(нет примит. r)", "срыв s=2\n(ρ_Q(2) ≠ r²−1)"]
    vals2 = [R["free_bad"]["-1"], R["free_bad"]["1"], R["free_bad"]["2"]]
    axC2.bar(range(3), vals2, color=[C_GOLD, "#4878a8", "#d62728"], width=0.62, zorder=3)
    for i, v in enumerate(vals2):
        axC2.text(i, v + 26, fmt(v), ha="center", va="bottom", fontsize=11.0, weight="bold")
    axC2.set_xticks(range(3))
    axC2.set_xticklabels(labels, fontsize=9.3)
    axC2.set_ylim(0, 1800)
    axC2.set_title("(в2) Итог критерия сдвигов\n(свободная база r ≤ 10)", fontsize=11.6, pad=5)

    rs = [5, 6, 9, 10]
    vals3 = [R["r_cand"][r] for r in rs]
    axC3.bar(range(4), vals3, color="#7a6bb5", width=0.62, zorder=3)
    for i, v in enumerate(vals3):
        axC3.text(i, v + 20, fmt(v), ha="center", va="bottom", fontsize=10.2)
    axC3.set_xticks(range(4))
    axC3.set_xticklabels([f"r={r}" for r in rs], fontsize=10.2)
    axC3.set_ylim(0, 1250)
    axC3.set_title("(в3) Кандидат r = ρ_Q(1)+1\n(primitive root mod P?)", fontsize=11.6, pad=5)

    axT.text(0.0, 1.0,
             "Выводы\n"
             "• 2443 пары = 4.35% кандидатов (56 155);\n"
             "• полное совпадение сдвигов — ТОЛЬКО (7,13):\n"
             "   shifts₁₃^{10} = shifts₇^{5},  5 = 10⁻¹ (mod 7);\n"
             "• (727,1453): 10⁻¹ ≡ 509 — срыв на s = 1;\n"
             "• свободная r ≤ 10: 1523 срыва s = 1, 919 — s = 2\n"
             "   (шаг s = 2 не проходит никто, кроме (7,13));\n"
             "• запрещены P ≡ 1 (mod 8) и 6 из 9 классов (mod 40):\n"
             "   остаются ровно {7, 19, 21}.",
             transform=axT.transAxes, ha="left", va="top", fontsize=10.2, linespacing=1.55,
             bbox=dict(boxstyle="round,pad=0.6", fc="#f4f8fc", ec="#4878a8"))

    fig.text(0.052, 0.030,
             "Данные: ath/research/orbit_pairs_deep_pairs_1e7.tsv (2443 пары; перечень и методика — orbit_pairs_deep.md). "
             "Кандидаты пересчитаны решетом numpy (P ≤ 10⁷, Q = 2P−1 простое). li₂(X) = ∫₂ˣ dt/ln²t (mpmath).",
             fontsize=9.8, color="0.30")
    fig.text(0.052, 0.013,
             "Эвристика: N(X) ≈ 0.0555·li₂(X), 0.0555 = 0.37·½·0.30 (Артин · rep · φ̄); по отчёту двухстадийно: "
             "N ≈ 1.27·li₂ · 0.1464 · 0.2979. Генератор: vis_pairs_map.py (все числа — ассерты прогона).",
             fontsize=9.8, color="0.30")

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
    print("VIS-RAM2 / лист 1: vis_pairs_map — карта стыковочных пар (P, Q=2P−1)")
    print(f"python {sys.version.split()[0]} | numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    print("=" * 78)
    R = run_checks()
    print(f"[данные] пар {R['n_pairs']}; кандидатов {fmt(R['n_cand'])}; "
          f"P max = {fmt(int(R['P'].max()))}")
    print(f"[классы] P mod 40: {R['p_mod_40']}; v2: {R['v2']}")
    print(f"[сдвиги] fixed: {R['fixed_bad']}; free: {R['free_bad']}; r_cand: {R['r_cand']}")
    print(f"[модель] A_model = {R['A_model']:.4f}; A_fact: "
          + ", ".join(f"{k}: {v:.4f}" for k, v in R['A_fact'].items()))
    print(f"[бины] факт {fmt(R['bin_total_fact'])} vs модель {R['bin_total_model']:.1f}")
    draw(R)
    Rj = dict(R)
    Rj.pop("cand")
    Rj.pop("P")
    Rj.pop("Q")
    Rj["bin_edges"] = [float(x) for x in Rj["bin_edges"]]
    Rj["png"] = str(PNG_PATH)
    Rj["png_bytes"] = PNG_PATH.stat().st_size
    METRICS.write_text(json.dumps(Rj, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"[metrics] {METRICS} ({METRICS.stat().st_size} bytes)")
    print(f"готово за {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
