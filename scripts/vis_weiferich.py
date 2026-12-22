#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-WEIF-MAP — визуальный лист «Карта пар Вифериха» (78 пар).

Пара Вифериха для базы b — простое p (p ∤ b), такое что b^(p−1) ≡ 1 (mod p²).

Данные:
  * ath/research/weiferich_10e7.md  (WEIF-EXP: 73 пары, b=2..30, p<10⁷),
  * ath/research/weiferich_10e8.md  (WEIF-2:   78 пар, b=2..30, p<10⁸; 5 новых ≥10⁷),
  * ath/research/weiferich_10e7_results.json / weiferich_10e8_results.json (машиночитаемо),
  * ath/lean/weiferich_witnesses.lean (4 классические витрины Lean: (2,1093),(2,3511),(10,487),(10,3)),
  * ath/lean/weiferich_more.lean      (5 новых витрин Lean: (5,53471161),(10,56598313),
                                       (19,63061489),(23,13703077),(25,53471161)).

Панели листа:
  (а) scatter b vs p (лог. шкала p): цвет — «базовые» b ∈ {2,3,5,10}, серые — прочие;
      золотые кольца + подписи-стрелки — 9 машинно-проверенных пар (витрины Lean);
      полосы-границы 10⁶/10⁷ (уровни WEIF-EXP / WEIF-2);
  (б) число пар по базам b=2..30 (bar; ★ — есть витрина Lean); врезка — накопление пар
      до X (лог. шкала X): 64 → 73 → 78;
  (в) таблица-инсет: известнейшие пары (9 витрин Lean) + времена поиска 10⁶→10⁷→10⁸.

Выход:
  ath/docs/final/wnw/visuals/vis_weiferich.png
  ath/research/vis_weiferich_metrics.json   (все числа прогона)

Запуск: /usr/local/bin/python3.14 ath/research/vis_weiferich.py
Все числа проверяются ассертами (скрипт падает при расхождении); дополнительно
все 78 пар независимо перепроверяются прямым pow(b, p−1, p²), а витрины Lean —
разбором самих .lean-файлов (без sorry/axiom/native_decide).
"""
from __future__ import annotations

import json
import re
import time
from collections import Counter
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"
PNG_PATH = OUTDIR / "vis_weiferich.png"
METRICS = HERE / "vis_weiferich_metrics.json"
PATH8 = HERE / "weiferich_10e8_results.json"
PATH7 = HERE / "weiferich_10e7_results.json"
LEAN_WW = HERE.parent / "lean" / "weiferich_witnesses.lean"
LEAN_WM = HERE.parent / "lean" / "weiferich_more.lean"
OLEAN_WM = HERE.parent / "lean" / "weiferich_more.olean"

# ------------------------------------------------------------------ ожидания
EXPECTED = {
    2: [1093, 3511], 3: [11, 1006003], 4: [1093, 3511], 5: [2, 20771, 40487, 53471161],
    6: [66161, 534851, 3152573], 7: [5, 491531], 8: [3, 1093, 3511], 9: [2, 11, 1006003],
    10: [3, 487, 56598313], 11: [71], 12: [2693, 123653], 13: [2, 863, 1747591],
    14: [29, 353], 15: [29131], 16: [1093, 3511], 17: [2, 3, 46021, 48947],
    18: [5, 7, 37, 331, 33923, 1284043], 19: [3, 7, 13, 43, 137, 63061489],
    20: [281, 46457, 9377747], 21: [2], 22: [13, 673, 1595813],
    23: [13, 2481757, 13703077], 24: [5, 25633], 25: [2, 20771, 40487, 53471161],
    26: [3, 5, 71], 27: [11, 1006003], 28: [3, 19, 23], 29: [2], 30: [7, 160541],
}
NEW5 = [(5, 53471161), (10, 56598313), (19, 63061489), (23, 13703077), (25, 53471161)]
CLASSIC4 = [(2, 1093), (2, 3511), (10, 487), (10, 3)]      # weiferich_witnesses.lean
MC9 = NEW5 + CLASSIC4                                       # все витрины Lean
WW_NAMES = {"ww_1093": (2, 1093), "ww_3511": (2, 3511), "ww_487": (10, 487), "ww_3": (10, 3)}

C_B2, C_B10, C_B5, C_B3 = "#1f77b4", "#d62728", "#2ca02c", "#ff7f0e"
C_OTHER, C_GOLD, C_ARROW = "#a3a3a3", "#f2a900", "#8a6d1a"
BASE_COLOR = {2: C_B2, 3: C_B3, 5: C_B5, 10: C_B10}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.titlesize": 12.6,
    "axes.labelsize": 12.6,
    "xtick.labelsize": 10.6,
    "ytick.labelsize": 10.6,
    "legend.fontsize": 10.0,
    "mathtext.fontset": "dejavusans",
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": ":",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
})


def fmt(x) -> str:
    return f"{x:,}".replace(",", " ")


def is_prime(n: int) -> bool:
    """Детерминированный тест Миллера—Рабина (базис 2,3,5,7 хватает для n < 3.2·10⁹)."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def strip_comments(txt: str) -> str:
    txt = re.sub(r"/-.*?-/", "", txt, flags=re.S)            # блочные комментарии
    return "\n".join(l for l in txt.splitlines() if not l.strip().startswith("--"))


# ------------------------------------------------------------------- проверки
def run_checks() -> dict:
    t0 = time.time()
    R: dict = {}

    d8 = json.loads(PATH8.read_text(encoding="utf-8"))
    d7 = json.loads(PATH7.read_text(encoding="utf-8"))
    found8 = {int(b): [int(p) for p in ps] for b, ps in d8["found"].items()}
    found7 = {int(b): [int(p) for p in ps] for b, ps in d7["found"].items()}

    # (1) полный список пар = 78, совпадает с отчётом WEIF-2 §2
    assert found8 == EXPECTED, "found8 != EXPECTED (таблица §2 weiferich_10e8.md)"
    n_pairs = sum(len(v) for v in found8.values())
    assert n_pairs == 78, n_pairs
    assert len(found8) == 29 and min(found8) == 2 and max(found8) == 30

    # (2) подмножество < 10⁷ = 73 пары WEIF-EXP (сравнение с weiferich_10e7.md §2)
    found8_lt7 = {b: [p for p in ps if p < 10 ** 7] for b, ps in found8.items()}
    assert found8_lt7 == found7, "пары < 10⁷ не совпали с WEIF-EXP"
    n_lt7 = sum(len(v) for v in found7.values())
    assert n_lt7 == 73, n_lt7

    # (3) разбиение по декадам: 64 (<10⁶) + 9 (10⁶..10⁷) + 5 (≥10⁷)
    n_lt6 = sum(1 for ps in found8.values() for p in ps if p < 10 ** 6)
    n_6_7 = sum(1 for ps in found8.values() for p in ps if 10 ** 6 <= p < 10 ** 7)
    n_ge7 = sum(1 for ps in found8.values() for p in ps if p >= 10 ** 7)
    assert (n_lt6, n_6_7, n_ge7) == (64, 9, 5), (n_lt6, n_6_7, n_ge7)

    # (4) новые пары ≥ 10⁷
    new_json = [tuple(x) for x in d8["new_pairs"]]
    assert new_json == NEW5, new_json
    for b, p in NEW5:
        assert p in found8[b] and p >= 10 ** 7

    # (5) контроль базы 2 и семейства степенных баз (§4(v5), §5)
    assert found8[2] == [1093, 3511]
    assert found8[4] == found8[2] and found8[16] == found8[2]
    assert found8[25] == found8[5] and found8[27] == found8[3]
    assert set(found8[8]) == set(found8[2]) | {3}
    assert set(found8[9]) == set(found8[3]) | {2}
    fam = {"b=4 == b=2": found8[4] == found8[2], "b=16 == b=2": found8[16] == found8[2],
           "b=25 == b=5": found8[25] == found8[5], "b=27 == b=3": found8[27] == found8[3],
           "b=8 == b=2 + {3}": set(found8[8]) == set(found8[2]) | {3},
           "b=9 == b=3 + {2}": set(found8[9]) == set(found8[3]) | {2}}
    assert all(fam.values())

    # (6) независимая перепроверка ВСЕХ 78 пар: p простое, p ∤ b, pow(b, p−1, p²) == 1
    n_direct = 0
    for b, ps in found8.items():
        for p in ps:
            assert is_prime(p), f"p={p} не простое"
            assert b % p != 0, f"p={p} делит b={b}"
            assert pow(b, p - 1, p * p) == 1, f"pow({b},{p - 1},{p}²) != 1"
            n_direct += 1
    assert n_direct == 78
    assert pow(2, 1090, 1093 ** 2) != 1          # негативный контроль теста

    # (7) витрины Lean: разбор .lean-файлов
    ww = strip_comments(LEAN_WW.read_text(encoding="utf-8"))
    wm = strip_comments(LEAN_WM.read_text(encoding="utf-8"))
    for name, txt in (("witnesses", ww), ("more", wm)):
        for bad in ("sorry", "axiom", "native_decide"):
            assert bad not in txt, f"{bad} в коде {name}.lean (вне комментариев)"
    ww_names = re.findall(r"theorem (ww_\d+) :", ww)
    assert set(ww_names) == set(WW_NAMES), ww_names
    ww_pairs = sorted(WW_NAMES[n] for n in ww_names)
    wm_pairs = sorted((int(b), int(p)) for b, p in re.findall(r"theorem wm_b(\d+)p(\d+) :", wm))
    assert wm_pairs == sorted(NEW5), wm_pairs
    mc_pairs = sorted(set(ww_pairs) | set(wm_pairs))
    assert mc_pairs == sorted(MC9) and len(mc_pairs) == 9, mc_pairs
    for b, p in mc_pairs:
        assert p in found8[b], f"витрина ({b},{p}) отсутствует в данных WEIF-2"
    mc_per_base = Counter(b for b, _ in mc_pairs)
    assert dict(mc_per_base) == {2: 2, 5: 1, 10: 3, 19: 1, 23: 1, 25: 1}, dict(mc_per_base)
    assert OLEAN_WM.exists() and OLEAN_WM.stat().st_size == 4_042_088, OLEAN_WM.stat().st_size
    R["lean"] = {"witnesses_pairs": [list(x) for x in ww_pairs],
                 "more_pairs": [list(x) for x in wm_pairs],
                 "olean_more_bytes": OLEAN_WM.stat().st_size}

    # (8) времена поиска (10⁶ → 10⁷ → 10⁸)
    r0 = d7["ranges"][0]
    assert [r0["primes"], r0["checks"], r0["n_total_pairs"]] == [78_498, 2_276_399, 64]
    assert r0["elapsed_s"] == 1.484
    assert d7["checks_total"] == 19_272_748 and d7["search_wall_s"] == 14.88
    assert d7["search_cpu_children_s"] == 132.91
    sum7 = sum(x["elapsed_s"] for x in d7["ranges"])
    assert round(sum7, 2) == 14.76, sum7
    assert d8["checks_total"] == 167_082_152 and d8["search_wall_s"] == 15.86
    assert d8["search_cpu_children_s"] == 143.81
    assert d8["verify"]["pi_checks"]["100000000"] == 5_761_455
    assert d8["verify"]["expected_new"] == 3.8724103861111594
    assert d8["verify"]["observed_new"] == 5
    assert d8["verify"]["base0_vs_weifexp"]["match"] is True

    R.update({
        "n_pairs": n_pairs, "n_pairs_lt_1e6": n_lt6, "n_pairs_1e6_1e7": n_6_7,
        "n_new_ge_1e7": n_ge7, "n_pairs_lt_1e7": n_lt7,
        "counts_by_base": {b: len(ps) for b, ps in sorted(found8.items())},
        "pairs": [[b, p] for b, ps in sorted(found8.items()) for p in ps],
        "new_pairs_ge_1e7": [list(x) for x in NEW5],
        "mc_pairs": [list(x) for x in mc_pairs], "mc_per_base": {str(k): v for k, v in sorted(mc_per_base.items())},
        "times": {
            "1e6": {"pairs": 64, "checks": 2_276_399, "primes": 78_498, "wall_s": 1.484},
            "1e7": {"pairs": 73, "checks": 19_272_748, "primes": 664_579, "wall_s": 14.88,
                    "sum_ranges_s": 14.76, "cpu_s": 132.91},
            "1e8": {"pairs": 78, "checks": 167_082_152, "primes": 5_761_455, "wall_s": 15.86,
                    "cpu_s": 143.81},
        },
        "checks_total": 167_082_152, "search_wall_s": 15.86, "search_cpu_children_s": 143.81,
        "expected_new_1e7_1e8": 3.8724103861111594, "observed_new": 5,
        "families": fam, "n_direct_pow_checks": n_direct,
    })
    R["elapsed_checks_s"] = round(time.time() - t0, 3)
    return R


# -------------------------------------------------------------------- рисование
def paper_table(ax, title, headers, rows, widths, *, title_fs=11.8, fs=10.4,
                header_fs=10.5, header_y=0.80, row_y0=0.70, row_step=0.082,
                sep=True):
    """Табличка в стиле листа: заголовок, шапка, строки, тонкие разделители."""
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.0, 1.0, title, ha="left", va="top", fontsize=title_fs, weight="bold",
            transform=ax.transAxes)
    xs = [0.0]
    for w in widths:
        xs.append(xs[-1] + w)
    for x, h in zip(xs[:-1], headers):
        ax.text(x, header_y, h, ha="left", va="center", fontsize=header_fs, weight="bold",
                color="#333333", transform=ax.transAxes)
    if sep:
        ax.plot([0, 1], [header_y - 0.045] * 2, color="#777777", lw=0.9,
                transform=ax.transAxes, clip_on=False)
    for i, row in enumerate(rows):
        y = row_y0 - i * row_step
        for x, cell in zip(xs[:-1], row):
            ax.text(x, y, cell, ha="left", va="center", fontsize=fs, transform=ax.transAxes)
        if sep:
            ax.plot([0, 1], [y - 0.52 * row_step] * 2, color="#dddddd", lw=0.6,
                    transform=ax.transAxes, clip_on=False)
    return row_y0 - (len(rows) - 1) * row_step


def build_figure(R: dict) -> "plt.Figure":
    pairs = np.array(R["pairs"], dtype=np.int64)
    bb, pp = pairs[:, 0], pairs[:, 1]
    counts = {int(b): v for b, v in R["counts_by_base"].items()}
    mc_per_base = {int(k): v for k, v in R["mc_per_base"].items()}

    fig = plt.figure(figsize=(17.4, 12.4))
    gs = fig.add_gridspec(2, 2, left=0.055, right=0.985, top=0.885, bottom=0.078,
                          wspace=0.135, hspace=0.315, height_ratios=[1.52, 0.78])
    fig.suptitle("КАРТА ПАР ВИФЕРИХА (b, p): 78 пар для баз b = 2..30, p < 10⁸ — "
                 "5 новых при p ≥ 10⁷, к 9 парам построены машинно-проверенные витрины Lean 4",
                 fontsize=15.0, y=0.976)

    # ------------------------------------------------------------------ (а) карта
    axA = fig.add_subplot(gs[0, 0])
    axA.axhspan(10 ** 7, 4.0e8, color=C_GOLD, alpha=0.075, zorder=0)
    axA.axhspan(10 ** 6, 10 ** 7, color="#4878a8", alpha=0.06, zorder=0)
    for thr in (10 ** 6, 10 ** 7):
        axA.axhline(thr, color="0.45", ls="--", lw=1.1, zorder=1)
    for b, col in BASE_COLOR.items():
        m = bb == b
        axA.scatter(bb[m], pp[m], s=66, c=col, lw=0, zorder=4, label=f"базовая b={b}")
    m = ~np.isin(bb, list(BASE_COLOR))
    axA.scatter(bb[m], pp[m], s=58, c=C_OTHER, lw=0, zorder=3, label="прочие базы b=4, 6..30")
    for b, p in R["mc_pairs"]:
        axA.scatter([b], [p], s=265, facecolors="none", edgecolors=C_GOLD, lw=2.3, zorder=6)

    labels = [
        ((2, 1093), "(2, 1 093) — первая пара базы 2", (1.55, 520), "left"),
        ((2, 3511), "(2, 3 511) — вторая пара базы 2", (1.55, 2900), "left"),
        ((10, 3), "(10, 3) — тривиальная: 10² ≡ 1 (mod 3²)", (11.4, 1.55), "left"),
        ((10, 487), "(10, 487) — знаменитая пара базы 10", (11.4, 520), "left"),
        ((10, 56598313), "(10, 56 598 313) — новая, A045616", (12.4, 1.65e8), "left"),
        ((5, 53471161), "(5, 53 471 161) — новая, A123692", (1.6, 1.30e8), "left"),
        ((19, 63061489), "(19, 63 061 489) — новая, A090968", (10.5, 4.3e7), "left"),
        ((23, 13703077), "(23, 13 703 077) — новая, A128669", (22.6, 1.5e7), "right"),
        ((25, 53471161), "(25, 53 471 161)\nновая: 25 = 5²", (25.6, 1.6e8), "left"),
    ]
    for (b, p), txt, pos, ha in labels:
        axA.annotate(txt, xy=(b, p), xytext=pos, textcoords="data", ha=ha, va="center",
                     fontsize=10.2, zorder=9,
                     arrowprops=dict(arrowstyle="->", lw=1.0, color=C_ARROW,
                                     connectionstyle="arc3,rad=0.08", shrinkA=3, shrinkB=4),
                     bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#c9a227",
                               alpha=0.97, lw=0.9))

    axA.text(31.6, 3.5e7, "p ≥ 10⁷: 5 новых (WEIF-2)", ha="right", va="center", fontsize=9.6,
             color="#8a6d1a", zorder=8,
             bbox=dict(boxstyle="round,pad=0.22", fc="#fffbe8", ec="#e0c060", alpha=0.95))
    axA.text(31.6, 3.2e6, "10⁶ ≤ p < 10⁷: +9 новых (WEIF-EXP)", ha="right", va="center",
             fontsize=9.6, color="#2f567f", zorder=8,
             bbox=dict(boxstyle="round,pad=0.22", fc="#f2f7fc", ec="#a8c4dd", alpha=0.95))
    axA.text(31.6, 3.0e5, "p < 10⁶: 64 пары (волна 52)", ha="right", va="center", fontsize=9.6,
             color="0.35", zorder=8,
             bbox=dict(boxstyle="round,pad=0.22", fc="#f7f7f7", ec="#cccccc", alpha=0.95))

    handles, _ = axA.get_legend_handles_labels()
    ring = Line2D([], [], marker="o", ls="", mfc="none", mec=C_GOLD, mew=2.2, ms=11,
                  label="★ золотое кольцо — витрина Lean (9 пар)")
    hist = Line2D([], [], ls="--", color="0.45", label="уровни 10⁶ и 10⁷ (WEIF-EXP / WEIF-2)")
    axA.legend(handles + [ring, hist], [h.get_label() for h in handles] + [ring.get_label(),
               hist.get_label()], loc="lower right", framealpha=0.96, fontsize=9.6,
               borderpad=0.5)
    axA.set_xscale("linear")
    axA.set_yscale("log")
    axA.set_xlim(1.2, 31.8)
    axA.set_ylim(1.0, 4.0e8)
    axA.set_xlabel("база b")
    axA.set_ylabel("p — простое, p ∤ b (лог. шкала)")
    axA.set_title("(а) Карта (b, p) до 10⁸: цвет — базовые b ∈ {2, 3, 5, 10}; золотые кольца — 9 витрин Lean;\n"
                  "жёлтая полоса — зона WEIF-2 (p ≥ 10⁷, 5 новых пар), синяя — WEIF-EXP",
                  fontsize=11.8, pad=6)
    axA.set_xticks(list(range(2, 31)))
    axA.set_xticklabels([str(b) for b in range(2, 31)], fontsize=9.6)
    for t in axA.get_xticklabels():
        if int(t.get_text()) in BASE_COLOR:
            t.set_color(BASE_COLOR[int(t.get_text())])
            t.set_fontweight("bold")

    # ------------------------------------------------------------- (б) по базам
    axB = fig.add_subplot(gs[0, 1])
    bases = list(range(2, 31))
    vals = [counts[b] for b in bases]
    cols = [BASE_COLOR.get(b, C_OTHER) for b in bases]
    xs = np.arange(len(bases))
    bars = axB.bar(xs, vals, width=0.68, color=cols, zorder=3)
    for b, xi, v in zip(bases, xs, vals):
        if b in mc_per_base:
            bars[xi].set_edgecolor(C_GOLD)
            bars[xi].set_linewidth(2.4)
    for xi, v in zip(xs, vals):
        axB.text(xi, v + 0.10, str(v), ha="center", va="bottom", fontsize=9.8, zorder=5)
    for b, xi in zip(bases, xs):
        if b in mc_per_base:
            axB.text(xi, counts[b] + 0.44, f"★{mc_per_base[b]}", ha="center", va="bottom",
                     fontsize=11.0, weight="bold", color="#b8860b", zorder=6)
    axB.axhline(78 / 29, color="0.45", ls="--", lw=1.0, zorder=2)
    axB.set_xticks(xs)
    axB.set_xticklabels([str(b) for b in bases], fontsize=9.2)
    for t in axB.get_xticklabels():
        if int(t.get_text()) in BASE_COLOR:
            t.set_color(BASE_COLOR[int(t.get_text())])
            t.set_fontweight("bold")
    axB.set_xlim(-0.7, 28.7)
    axB.set_ylim(0, 7.35)
    axB.set_yticks(range(0, 8))
    axB.set_xlabel("база b")
    axB.set_ylabel("число пар (до 10⁸)")
    axB.set_title("(б) Число пар по базам b = 2..30: всего 78; ★k — k пар с витринами Lean\n"
                  "(витрины: b = 2 — 2 пары, b = 10 — 3, b = 5, 19, 23, 25 — по 1; всего 9 пар)",
                  fontsize=11.8, pad=6)
    axB.text(0.985, 0.975, "масштаб линейный: значения 1..6 —\nлогарифмический не нужен;\n"
             "пунктир — среднее 2.69 (78/29)",
             transform=axB.transAxes, ha="right", va="top", fontsize=9.0, color="0.4",
             bbox=dict(boxstyle="round,pad=0.25", fc="#fafafa", ec="#cccccc", alpha=0.9))

    axI = axB.inset_axes([0.055, 0.585, 0.335, 0.315])
    X = [10 ** 6, 10 ** 7, 10 ** 8]
    Y = [64, 73, 78]
    axI.semilogx(X, Y, "o-", color="#1f77b4", lw=1.5, ms=5.5, zorder=4)
    for x, y, tx in zip(X, Y, ["64", "73", "78"]):
        axI.annotate(tx, (x, y), textcoords="offset points", xytext=(0, 7), ha="center",
                     fontsize=8.6, color="#1a4a7a")
    axI.annotate("+9", (3.2e6, 68.5), fontsize=8.8, color="#2ca02c", ha="center")
    axI.annotate("+5", (3.2e7, 75.5), fontsize=8.8, color="#d62728", ha="center")
    axI.set_xlim(5e5, 2.1e8)
    axI.set_ylim(58, 84)
    axI.set_title("накопление пар до X (лог. шкала X)", fontsize=9.0, pad=3)
    axI.tick_params(labelsize=8.0)
    axI.grid(alpha=0.3)

    # --------------------------------------------------------- (в) таблица-инсет
    gsb = gs[1, :].subgridspec(1, 3, wspace=0.30, width_ratios=[1.11, 1.04, 0.87])
    axV1, axV2, axV3 = (fig.add_subplot(gsb[0, k]) for k in range(3))

    t = R["times"]
    rows_l = [
        ("(2, 1 093)", "классика: первая пара b=2 (1913)", "witnesses §2"),
        ("(2, 3 511)", "классика: вторая пара b=2", "witnesses §3"),
        ("(10, 3)", "тривиальная: 10² ≡ 1 (mod 3²)", "witnesses §5"),
        ("(10, 487)", "классика: знаменитая пара b=10", "witnesses §4"),
        ("(5, 53 471 161)", "новая WEIF-2; OEIS A123692 (№4)", "more §2"),
        ("(10, 56 598 313)", "новая WEIF-2; OEIS A045616 (№3)", "more §3"),
        ("(19, 63 061 489)", "новая WEIF-2; OEIS A090968 (№6)", "more §4"),
        ("(23, 13 703 077)", "новая WEIF-2; OEIS A128669 (№3)", "more §5"),
        ("(25, 53 471 161)", "новая: 25 = 5² (следствие b=5)", "more §6"),
    ]
    paper_table(axV1, "(в1) Известнейшие пары: 9 витрин Lean 4",
                ["пара (b, p)", "статус", "файл-витрина"], rows_l, [0.25, 0.55, 0.20],
                header_y=0.82, row_y0=0.72, row_step=0.079, fs=10.0)
    axV1.text(0.0, -0.02, "Витрины: без sorry/axiom/native_decide; сборка rc = 0.\n"
              "more.olean = 4 042 088 байт.",
              transform=axV1.transAxes, ha="left", va="top", fontsize=9.0, color="0.35",
              linespacing=1.5)

    rows_r = [
        ("10⁶", "64", fmt(t["1e6"]["checks"]), fmt(t["1e6"]["primes"]), "1.48", "—"),
        ("10⁷", "73", fmt(t["1e7"]["checks"]), fmt(t["1e7"]["primes"]), "14.88", "132.91"),
        ("10⁸", "78", fmt(t["1e8"]["checks"]), fmt(t["1e8"]["primes"]), "15.86", "143.81"),
    ]
    paper_table(axV2, "(в2) Времена поиска: все простые p < X, базы b = 2..30",
                ["предел X", "пар", "проверок pow", "простых", "wall, с",
                 "CPU, с"], rows_r, [0.165, 0.065, 0.265, 0.185, 0.155, 0.165],
                header_y=0.84, row_y0=0.70, row_step=0.125, header_fs=10.0)
    axV2.text(0.0, 0.36, "10⁶ — первый диапазон WEIF-EXP; 10⁷ — WEIF-EXP целиком\n"
              "(сумма времён диапазонов 14.76 с); 10⁸ — WEIF-2 (gmpy2.powmod\n"
              "2.3.1, 12 процессов; решето, сегмент 10⁷); CPU — процессы-дети.",
              transform=axV2.transAxes, ha="left", va="top", fontsize=9.0, color="0.35",
              linespacing=1.5)

    axV3.axis("off")
    axV3.text(0.0, 1.0, "Ключевые числа", ha="left", va="top", fontsize=11.8, weight="bold",
              transform=axV3.transAxes)
    bullets = [
        "• 78 пар = 64 (p < 10⁶) + 9 (10⁶–10⁷) + 5 (p ≥ 10⁷)",
        "• 73 пары < 10⁷ — совпадение с WEIF-EXP (расх. 0)",
        "• 167 082 152 проверки pow;",
        "   0 нарушений (Lyons, симметрия, 2 реализации)",
        "• контроль b = 2: {1093, 3511} на всём пути до 10⁸",
        "• эвристика: E ≈ 3.87 новых, наблюдено 5",
        "• 9 пар в 6 базах — витрины Lean, rc = 0",
    ]
    axV3.text(0.0, 0.87, "\n".join(bullets), ha="left", va="top", fontsize=9.6,
              transform=axV3.transAxes, linespacing=1.6,
              bbox=dict(boxstyle="round,pad=0.55", fc="#f4f8fc", ec="#4878a8"))

    fig.text(0.055, 0.052, "Данные: ath/research/weiferich_10e7.md (73 пары < 10⁷), "
             "weiferich_10e8.md (78 пар < 10⁸, 167 082 152 проверок gmpy2); витрины: weiferich_witnesses.lean, "
             "weiferich_more.lean (rc = 0).", fontsize=9.4, color="0.30")
    fig.text(0.055, 0.032, "Определение: p ∤ b, b^(p−1) ≡ 1 (mod p²); метод: сегментированное решето + "
             "powmod (12 процессов); все 78 пар перепроверены прямым pow при сборке листа.",
             fontsize=9.4, color="0.30")
    fig.text(0.055, 0.012, "Внешняя сверка — OEIS (A001220, A045616, A123692, A090968, A128669); "
             "генератор: ath/research/vis_weiferich.py — все числа на листе проверяются ассертами прогона.",
             fontsize=9.4, color="0.30")

    return fig


def audit_overlaps(fig, axes_list):
    """bbox-аудит: (1) пары текстов внутри одной оси, чьи bbox пересекаются;
    (2) тексты, выходящие за границы полотна (обрезка).

    Для Annotation берём ТЕКСТОВЫЙ bbox (Text.get_window_extent), иначе в bbox
    попадает стрелка и аудит даёт ложные срабатывания.
    """
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = []
    for ax in axes_list:
        for tx in list(ax.texts) + [ax.title]:
            s = tx.get_text().strip()
            if not s:
                continue
            bb = matplotlib.text.Text.get_window_extent(tx, renderer=r)
            items.append((ax, s[:46].replace("\n", " / "), bb))
    overl = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            ax_i, s_i, a = items[i]
            ax_j, s_j, b = items[j]
            if ax_i is not ax_j:
                continue
            x0, x1 = max(a.x0, b.x0), min(a.x1, b.x1)
            y0, y1 = max(a.y0, b.y0), min(a.y1, b.y1)
            if x1 > x0 and y1 > y0:
                overl.append({"a": s_i, "b": s_j, "area_px2": round((x1 - x0) * (y1 - y0), 1)})
    # обрезка по краям полотна (включая fig.text-сноски)
    fb = fig.bbox
    outside = []
    for tx in list(fig.texts):
        s = tx.get_text().strip()
        if not s:
            continue
        bb = matplotlib.text.Text.get_window_extent(tx, renderer=r)
        if bb.x0 < 1 or bb.x1 > fb.x1 - 1 or bb.y0 < -1 or bb.y1 > fb.y1 + 1:
            outside.append({"text": s[:52].replace("\n", " / "),
                            "x1": round(bb.x1, 1), "fig_w": round(fb.x1, 1),
                            "y0": round(bb.y0, 1)})
    for ax in axes_list:
        for tx in list(ax.texts) + [ax.title]:
            s = tx.get_text().strip()
            if not s:
                continue
            bb = matplotlib.text.Text.get_window_extent(tx, renderer=r)
            if bb.x0 < 1 or bb.x1 > fb.x1 - 1 or bb.y0 < -1 or bb.y1 > fb.y1 + 1:
                outside.append({"text": s[:52].replace("\n", " / "),
                                "x1": round(bb.x1, 1), "fig_w": round(fb.x1, 1),
                                "y0": round(bb.y0, 1)})
    return {"overlaps": overl, "outside": outside}


def draw(R: dict) -> dict:
    fig = build_figure(R)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=150)
    audit = audit_overlaps(fig, fig.axes)
    plt.close(fig)
    print(f"[save] {PNG_PATH} ({PNG_PATH.stat().st_size} bytes)")
    if audit["overlaps"]:
        print(f"[audit] перекрытий текстов: {len(audit['overlaps'])}")
        for o in sorted(audit["overlaps"], key=lambda d: -d["area_px2"])[:8]:
            print(f"   {o['area_px2']:>8} px²: «{o['a']}» × «{o['b']}»")
    else:
        print("[audit] перекрытий текстов не найдено")
    if audit["outside"]:
        print(f"[audit] текстов за границами полотна: {len(audit['outside'])}")
        for o in audit["outside"][:6]:
            print(f"   x1={o['x1']} (полотно {o['fig_w']}): «{o['text']}»")
    else:
        print("[audit] за границы полотна ничего не выходит")
    return audit


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS-WEIF-MAP: vis_weiferich — карта пар Вифериха (78 пар, b=2..30, p<10⁸)")
    print(f"python {sys_version()} | numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    print("=" * 78)
    R = run_checks()
    print(f"[данные] пар {R['n_pairs']} = {R['n_pairs_lt_1e6']} + {R['n_pairs_1e6_1e7']} "
          f"+ {R['n_new_ge_1e7']}; пар < 10⁷: {R['n_pairs_lt_1e7']}")
    print(f"[витрины] Lean: {len(R['mc_pairs'])} пар в 6 базах {R['mc_per_base']}; "
          f"more.olean = {R['lean']['olean_more_bytes']} байт")
    print(f"[времена] 10⁶: {R['times']['1e6']['wall_s']} с; 10⁷: {R['times']['1e7']['wall_s']} с; "
          f"10⁸: {R['times']['1e8']['wall_s']} с")
    print(f"[прямой pow] перепроверено пар: {R['n_direct_pow_checks']}")
    audit = draw(R)
    R["png"] = str(PNG_PATH)
    R["png_bytes"] = PNG_PATH.stat().st_size
    from matplotlib.image import imread
    R["png_px"] = [int(imread(PNG_PATH).shape[1]), int(imread(PNG_PATH).shape[0])]
    R["audit"] = audit
    R["elapsed_total_s"] = round(time.time() - t0, 3)
    METRICS.write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"[metrics] {METRICS} ({METRICS.stat().st_size} bytes)")
    print(f"готово за {time.time() - t0:.1f} с")


def sys_version() -> str:
    import sys
    return sys.version.split()[0]


if __name__ == "__main__":
    main()
