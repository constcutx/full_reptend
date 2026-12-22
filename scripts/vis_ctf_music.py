#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CTF-3 — Цепные дроби и музыка: почему 12 тонов?
(дополнение к музыкальному мосту проекта: MUSIC_DLOG.md §1 / vis16_music_interval.png).

Лист: ath/docs/final/wnw/visuals/vis_ctf_music.png.
Панели:
  (а)  цепная дробь log2(3/2) = [0; 1,1,2,2,3,1,5,2,23,...] и таблица конвергентов
       c_k = p_k/q_k: значение, ошибка шага |x − p/q| (¢), накоплено за q шагов |q·x − p| (¢);
  (б)  ошибки конвергентов в лог-шкале (¢): бары — ошибка одной квинты, ромбы — накоплено
       за q квинт; горизонталь — комма 23.460 ¢;
  (б2) скан по всем q ≤ 120: серая точка — лучшая квинта p/q для данного q; оранжевые ромбы —
       рекорды точности (1, 2, 3, 5, 7, 12, 29, 41, 53); синие кольца — конвергенты;
  (в1) лестница k=0..12: k·log2(3/2) против k·(7/12) (12-TET); зум у k=12: зазор = комма;
  (в2) колесо квинт: 12 узлов цепочки, промах замыкания 7.04° круга = комма; 12-TET
       замыкается точно (12·700 ¢).

Числа (mpmath dps=220; всё проверяется ассертами прогона):
  log2(3/2) = 0.58496250072115618145373894394781650875981440769248106045575265...
  CF = [0;1,1,2,2,3,1,5,2,23,2,2,1,1,55,1,4,3,...]
  конвергенты p/q: 1/1, 1/2, 3/5, 7/12, 24/41, 31/53, 179/306, 389/665, 9126/15601, ...
  комма = 12·log2(3/2) − 7 = 0.0195500086538741774... окт = 23.460010384649... ¢
        = log2(3¹²/2¹⁹) = log2(531441/524288),  531441/524288 = 1.0136432647705078125
  рекорды накопленной ошибки |q·x − p| (q ≤ 200): 1, 2, 5, 12, 41, 53;
  рекорды ошибки шага (q ≤ 120): 1, 2, 3, 5, 7, 12, 29, 41, 53;
  первый q с ошибкой шага < 2 ¢: 12, < 1 ¢: 41, < 0.1 ¢: 53.

Запуск (окружение проекта): /usr/local/bin/python3.14 ath/research/vis_ctf_music.py
                              [--probe]  # только числа, без рисунка
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyBboxPatch
from matplotlib.lines import Line2D

import mpmath as mp

HERE = Path(__file__).resolve().parent                        # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals
PNG = OUTDIR / "vis_ctf_music.png"
PROBE = "--probe" in sys.argv

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 13,
    "mathtext.fontset": "dejavusans",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})

SUBD = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def sub(k) -> str:
    return str(k).translate(SUBD)


def fmt5(v: float) -> str:
    """5 значащих цифр — единый формат чисел/центов в подписях."""
    return f"{v:.5g}"


# --------------------------------------------------------------------------------------
# 1. Числа: log2(3/2), цепная дробь, конвергенты, ошибки, комма, рекорды
# --------------------------------------------------------------------------------------
mp.mp.dps = 220
X = mp.log(mp.mpf(3) / 2) / mp.log(2)          # log2(3/2)
XF = float(X)

X_DIGITS = mp.nstr(X, 62)                      # 60+ знаков
X_STEP_20 = X_DIGITS[:22]                      # для ассерта точности


def cf_terms(x, n):
    out = []
    for _ in range(n):
        a = int(mp.floor(x))
        out.append(a)
        x = 1 / (x - a)
    return out


CF24 = cf_terms(X, 24)
CF_EXPECT = [0, 1, 1, 2, 2, 3, 1, 5, 2, 23, 2, 2, 1, 1, 55, 1, 4, 3]


def convergents(terms):
    """p/q для [a0; a1, a2, ...] от c0 = a0/1."""
    res = []
    p_m1, q_m1 = 1, 0
    p_m2, q_m2 = 0, 1
    for a in terms:
        p = a * p_m1 + p_m2
        q = a * q_m1 + q_m2
        res.append((p, q))
        p_m2, q_m2 = p_m1, q_m1
        p_m1, q_m1 = p, q
    return res


CONV_ALL = convergents(CF24)
CONV = CONV_ALL[1:]                            # c1, c2, ... (без тривиального c0 = 0/1)


def step_cents(p, q):
    """|x − p/q| в октавах и в центах."""
    e = abs(X - mp.mpf(p) / q)
    return e, e * 1200


def acc_cents(p, q):
    """|q·x − p| в октавах и в центах (накоплено за q шагов)."""
    e = abs(q * X - p)
    return e, e * 1200


TAB = []
for k, (p, q) in enumerate(CONV[:8], start=1):
    es, sc = step_cents(p, q)
    ea, ac = acc_cents(p, q)
    TAB.append(dict(k=k, p=p, q=q, val=float(mp.mpf(p) / q),
                    step_c=float(sc), acc_c=float(ac)))

KAPPA = 12 * X - 7                             # комма в октавах
KAPPA_C = KAPPA * 1200                         # комма в центах
COMMA_RATIO_LOG2 = mp.log(mp.mpf(531441) / 524288, 2)


def scan_records(qmax, mode="step"):
    rec, best = [], mp.inf
    for q in range(1, qmax + 1):
        p = int(mp.nint(X * q))
        e = abs(X - mp.mpf(p) / q) if mode == "step" else abs(q * X - p)
        if e < best:
            best = e
            rec.append(q)
    return rec


REC_STEP = scan_records(120, "step")           # рекорды ошибки шага
REC_ACC = scan_records(200, "acc")             # рекорды накопленной ошибки

# вспомогательное: лучший p/q для каждого q ≤ 12 (для отчёта и doc)
BEST_LE12 = []
for q in range(1, 13):
    p = int(mp.nint(X * q))
    _, sc = step_cents(p, q)
    BEST_LE12.append((q, p, float(sc)))

# ---- ассерты (падаем, если числа разошлись) ----
assert X_STEP_20.startswith("0.58496250072115618145"), X_DIGITS
assert CF24[:18] == CF_EXPECT, CF24
assert [p for p, q in CONV[:14]] == [1, 1, 3, 7, 24, 31, 179, 389, 9126, 18641, 46408,
                                     65049, 111457, 6195184], CONV[:14]
assert [q for p, q in CONV[:14]] == [1, 2, 5, 12, 41, 53, 306, 665, 15601, 31867, 79335,
                                     111202, 190537, 10590737], CONV[:14]
assert abs(float(KAPPA) - 0.0195500086539) < 1e-13, float(KAPPA)
assert abs(float(KAPPA_C) - 23.460010384) < 1e-9, float(KAPPA_C)
assert abs(COMMA_RATIO_LOG2 - KAPPA) < mp.mpf("1e-60")
assert REC_STEP == [1, 2, 3, 5, 7, 12, 29, 41, 53], REC_STEP
assert REC_ACC == [1, 2, 5, 12, 41, 53], REC_ACC


# первый q с ошибкой шага < 2 ¢ / < 1 ¢ / < 0.1 ¢
def first_below(limit_cents):
    for q in range(1, 300):
        _, sc = step_cents(int(mp.nint(X * q)), q)
        if float(sc) < limit_cents:
            return q
    return None


FIRST_2C = first_below(2.0)
FIRST_1C = first_below(1.0)
FIRST_01C = first_below(0.1)
assert (FIRST_2C, FIRST_1C, FIRST_01C) == (12, 41, 53), (FIRST_2C, FIRST_1C, FIRST_01C)

# ---- протокол ----
lines = []
lines.append("== CTF-3: ЦЕПНЫЕ ДРОБИ log2(3/2) И 12 ТОНОВ ==")
lines.append(f"python {sys.version.split()[0]}; numpy {np.__version__}; "
             f"matplotlib {matplotlib.__version__}; mpmath {mp.__version__}; dps={mp.mp.dps}")
lines.append(f"x = log2(3/2) = {X_DIGITS}")
lines.append(f"цепная дробь (24): {CF24}")
lines.append("конвергенты p/q: " + ", ".join(f"{p}/{q}" for p, q in CONV[:14]))
lines.append("")
lines.append("k | p/q      | ≈ p/q     | шаг |x−p/q|, ¢ | накоплено |q·x−p|, ¢")
for t in TAB:
    lines.append(f"{t['k']} | {t['p']}/{t['q']:<6} | {t['val']:.7f} | "
                 f"{t['step_c']:.8g} | {t['acc_c']:.8g}")
lines.append("")
lines.append(f"комма = 12·x − 7 = {mp.nstr(KAPPA, 40)} окт = {mp.nstr(KAPPA_C, 30)} ¢")
lines.append(f"log2(3^12/2^19) = log2(531441/524288) = {mp.nstr(COMMA_RATIO_LOG2, 40)} "
             f"(совпадает с коммой)")
lines.append(f"531441/524288 = {mp.mpf(531441) / 524288}")
lines.append(f"квинта: {mp.nstr(X * 1200, 20)} ¢; 12-TET-квинта 700 ¢; разница "
             f"{mp.nstr(mp.mpf(1200) * (X - mp.mpf(7) / 12), 20)} ¢")
lines.append(f"рекорды ошибки шага (q ≤ 120): {REC_STEP}")
lines.append(f"рекорды накопленной ошибки (q ≤ 200): {REC_ACC}")
lines.append("лучшее p/q для q = 1..12 (q | p/q | ¢/шаг): " +
             ", ".join(f"{q}|{p}/{q}|{c:.4g}" for q, p, c in BEST_LE12))
lines.append(f"первый q с ошибкой шага < 2 ¢: {FIRST_2C}; < 1 ¢: {FIRST_1C}; "
             f"< 0.1 ¢: {FIRST_01C}")
lines.append(f"комма / полутон = {float(KAPPA_C) / 100:.5f} (полутон = 100 ¢)")
print("\n".join(lines))

if PROBE:
    sys.exit(0)

# --------------------------------------------------------------------------------------
# 2. Рисунок
# --------------------------------------------------------------------------------------
t0 = time.time()
fig = plt.figure(figsize=(22, 13.2))
gs = fig.add_gridspec(2, 1, left=0.040, right=0.972, top=0.876, bottom=0.052,
                      height_ratios=[1.02, 0.94], hspace=0.38)
top = gs[0].subgridspec(1, 3, width_ratios=[1.14, 1.00, 0.96], wspace=0.15)
bot = gs[1].subgridspec(1, 2, width_ratios=[1.12, 1.00], wspace=0.14)
axA = fig.add_subplot(top[0, 0])
axB = fig.add_subplot(top[0, 1])
axS = fig.add_subplot(top[0, 2])
axV1 = fig.add_subplot(bot[0, 0])
axV2 = fig.add_subplot(bot[0, 1])

fig.suptitle("CTF-3 · Цепные дроби и музыка: почему 12 тонов?", x=0.5, y=0.982,
             fontsize=20, fontweight="bold")
fig.text(0.5, 0.944,
         "log₂(3/2) = [0; 1, 1, 2, 2, 3, 1, 5, 2, 23, …] → конвергент 7/12: 12 квинт ≈ 7 октав; "
         "остаток = комма 23.46 ¢",
         ha="center", fontsize=13.5, color="#333333")

# ---------------------------- панель (а) ---------------------------------------------
axA.set_axis_off()
axA.set_title("(а) Цепная дробь log₂(3/2), конвергенты", loc="left",
              fontsize=15.5, fontweight="bold", pad=14)
axA.text(0.03, 0.958,
         "x = log₂(3/2) = 0.5849625007… окт = 701.955 ¢ (квинта 3:2)",
         transform=axA.transAxes, fontsize=11.5)

# цепочка частичных элементов
def draw_chain(ax, vals, y, x0=0.055, w=0.088, gap=0.122, h=0.068, first_label=None):
    for i, a in enumerate(vals):
        cx = x0 + i * gap
        ax.add_patch(FancyBboxPatch((cx, y), w, h,
                                    boxstyle="round,pad=0.006,rounding_size=0.012",
                                    transform=ax.transAxes, fc="#eaf2fb", ec="#3b6fb6",
                                    lw=1.2))
        ax.text(cx + w / 2, y + h / 2, str(a), transform=ax.transAxes,
                ha="center", va="center", fontsize=14)
        ax.text(cx + w / 2, y - 0.030, f"a{sub(first_label + i)}", transform=ax.transAxes,
                ha="center", va="center", fontsize=9.5, color="#666666")
        if i < len(vals) - 1:
            ax.text(cx + w + (gap - w) / 2, y + h / 2, ";", transform=ax.transAxes,
                    ha="center", va="center", fontsize=14, color="#444444")


draw_chain(axA, CF24[0:7], y=0.870, first_label=0)
draw_chain(axA, CF24[7:13], y=0.748, first_label=7)
axA.text(0.85, 0.870 + 0.033, "…", transform=axA.transAxes, fontsize=18, color="#444444")

axA.text(0.03, 0.672,
         "цепная дробь (24 члена): 0; 1, 1, 2, 2, 3, 1, 5, 2, 23, 2, 2, 1, 1, 55,",
         transform=axA.transAxes, fontsize=10.5, family="monospace")
axA.text(0.03, 0.628,
         "1, 4, 3, 1, 1, 15, 1, 9, 2 …",
         transform=axA.transAxes, fontsize=10.5, family="monospace")
axA.text(0.03, 0.584,
         "q: 1, 2, 5, 12, 41, 53, 306, 665, 15601, … — размерности EDO; A005664",
         transform=axA.transAxes, fontsize=10.5, color="#444444")

col_labels = ["k", "конвергент\np/q", "≈ p/q",
              "ошибка шага,\n¢ на квинту", "накоплено,\n¢ за q квинт"]
rows = []
for t in TAB:
    rows.append([f"c{sub(t['k'])}", f"{t['p']}/{t['q']}", f"{t['val']:.7f}",
                 fmt5(t["step_c"]), fmt5(t["acc_c"])])
tbl = axA.table(cellText=rows, colLabels=col_labels, cellLoc="center",
                loc="lower center", bbox=[0.02, 0.015, 0.965, 0.515])
tbl.auto_set_font_size(False)
tbl.set_fontsize(11.5)
for (r, c), cell in tbl.get_celld().items():
    cell.set_edgecolor("#c9d4e4")
    cell.set_linewidth(0.7)
    if r == 0:
        cell.set_facecolor("#dce9f7")
        cell.set_text_props(fontweight="bold", fontsize=10.5)
    elif r == 4:                       # строка c4 = 7/12
        cell.set_facecolor("#fff3cd")
    else:
        cell.set_facecolor("#ffffff")

axA.text(0.02, -0.010,
         "c₄ = 7/12: ошибка 1.9550 ¢ на квинту; за 12 квинт — 23.460 ¢ = комма",
         transform=axA.transAxes, fontsize=12, color="#c0392b", fontweight="bold")

# ---------------------------- панель (б) ---------------------------------------------
axB.set_title("(б) Ошибки конвергентов (лог-шкала, ¢)", loc="left",
              fontsize=15.5, fontweight="bold", pad=14)

xs = np.arange(1, 9)
step_vals = np.array([t["step_c"] for t in TAB])
acc_vals = np.array([t["acc_c"] for t in TAB])

axB.bar(xs, step_vals, width=0.55, color="#9ecae1", edgecolor="#3b6fb6", zorder=3,
        label="ошибка одной квинты: |x − p/q|")
axB.plot(xs, acc_vals, "--D", color="#d35400", lw=1.4, ms=8, zorder=4,
         label="накоплено за q квинт: |q·x − p|")
axB.axhline(float(KAPPA_C), color="#c0392b", ls="--", lw=1.6, zorder=2)
axB.plot([4], [float(KAPPA_C)], marker="*", ms=17, color="#c0392b",
         markeredgecolor="#ffffff", markeredgewidth=0.8, zorder=6)
axB.text(8.45, 26.5, "комма = 23.460 ¢", fontsize=11, color="#c0392b",
         va="bottom", ha="right")
axB.axhline(100.0, color="#999999", ls=":", lw=1.2, zorder=1)
axB.text(7.65, 122, "полутон = 100 ¢", fontsize=10.5, color="#777777", ha="right")

for xi, v in zip(xs, step_vals):
    axB.annotate(fmt5(v), (xi, v), xytext=(0, 4), textcoords="offset points",
                 ha="center", fontsize=10.5, color="#1f4e79")

axB.set_yscale("log")
axB.set_xlim(0.35, 8.6)
axB.set_ylim(2e-4, 3.5e3)
axB.set_xticks(xs)
axB.set_xticklabels([f"{t['p']}/{t['q']}\n(q={t['q']})" for t in TAB], fontsize=11)
axB.set_ylabel("¢ (лог. шкала)", fontsize=12.5)
axB.grid(axis="y", which="major", alpha=0.25, zorder=0)
hend = [Line2D([], [], color="#9ecae1", marker="s", lw=6, ms=10,
               label="ошибка одной квинты |x − p/q|"),
        Line2D([], [], color="#d35400", marker="D", ls="--", ms=7,
               label="накоплено за q квинт |q·x − p|"),
        Line2D([], [], color="#c0392b", ls="--", lw=1.6, label="комма = 23.460 ¢")]
axB.legend(handles=hend, loc="lower left", fontsize=10, framealpha=0.95, borderpad=0.6)

# ---------------------------- панель (б2): скан по q ≤ 120 ---------------------------
axS.set_title("(б₂) Скан: точность квинты для q ≤ 120", loc="left",
              fontsize=15.5, fontweight="bold", pad=14)
qs = np.arange(1, 121)
qer = np.array([float(step_cents(int(mp.nint(X * q)), q)[1]) for q in qs])
convq = [q for p, q in CONV if q <= 120]
recq = np.array(REC_STEP)

axS.scatter(qs, qer, s=16, color="#b8b8b8", zorder=3, label="все q ≤ 120: лучшая квинта")
axS.scatter(recq, [float(step_cents(int(mp.nint(X * q)), q)[1]) for q in recq],
            s=55, marker="D", color="#e67e22", edgecolor="#a04000", linewidth=0.7,
            zorder=4, label="рекорды: 1, 2, 3, 5, 7, 12, 29, 41, 53")
axS.scatter(convq, [float(step_cents(int(mp.nint(X * q)), q)[1]) for q in convq],
            s=110, facecolor="none", edgecolor="#1f4e79", linewidth=1.6, zorder=5,
            label="конвергенты p/q")
acc_q = [q for p, q in CONV if q <= 120]
acc_v = [float(acc_cents(p, q)[1]) for p, q in CONV if q <= 120]
axS.plot(acc_q, acc_v, "--s", color="#c0392b", lw=1.2, ms=6, zorder=4.5,
         label="накоплено |q·x − p| у конвергентов")
axS.axhline(float(KAPPA_C), color="#c0392b", ls="--", lw=1.4, zorder=2)
axS.text(133, 33, "комма = 23.460 ¢", fontsize=10.5, color="#c0392b", ha="right")

for q in (3, 7, 12, 29, 41, 53):
    iq = np.where(qs == q)[0][0]
    axS.annotate(str(q), (q, qer[iq]), xytext=(2, 5), textcoords="offset points",
                 fontsize=10, color="#a04000")
axS.annotate("q = 12: 7/12 —\nнакоплено = комма!", xy=(12, float(KAPPA_C)),
             xytext=(19, 75), fontsize=10.5, color="#1f4e79",
             arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=1.2))
axS.text(6.0, 280,
         "рекорды: 1, 2, 3, 5, 7, 12, 29, 41, 53\n"
         "< 2 ¢: q = 12;  < 1 ¢: q = 41;  < 0.1 ¢: q = 53",
         fontsize=10, color="#333333", va="center", ha="left")

axS.set_xscale("log")
axS.set_yscale("log")
axS.set_xlim(0.9, 140)
axS.set_ylim(2e-5, 2e3)
axS.set_xlabel("q — делений на октаву", fontsize=12.5)
axS.set_ylabel("¢ на квинту (лог. шкала)", fontsize=12.5)
axS.tick_params(labelsize=10.5)
axS.grid(True, which="major", alpha=0.22, zorder=0)
axS.legend(loc="lower left", fontsize=8.8, framealpha=0.95, borderpad=0.5)

# ---------------------------- панель (в1): лестница ----------------------------------
axV1.set_title("(в₁) Лестница: 12 шагов ×(3/2) против 7 октав", loc="left",
               fontsize=15.5, fontweight="bold", pad=14)
kk = np.arange(0, 13)
y_pure = kk * XF
y_tet = kk * 7.0 / 12.0

for j in range(1, 8):
    axV1.axhline(j, color="#aaaaaa", lw=0.7, ls=":", zorder=1)
axV1.plot(kk, y_tet, "--s", color="#3b6fb6", lw=2.0, ms=5.5, zorder=4,
          label="12-TET: k·(7/12) — квинта 700 ¢")
axV1.plot(kk, y_pure, "-o", color="#e67e22", lw=2.2, ms=6, zorder=5,
          label="чистые квинты: k·log₂(3/2) — 701.955 ¢")
axV1.fill_between(kk, y_tet, y_pure, color="#f5b7b1", alpha=0.55, zorder=2)

axV1.set_xlabel("количество квинт k", fontsize=12.5)
axV1.set_ylabel("высота, октав", fontsize=12.5)
axV1.set_xlim(-0.3, 12.7)
axV1.set_ylim(0, 7.35)
axV1.set_xticks(range(0, 13))
axV1.legend(loc="upper left", fontsize=11, framealpha=0.95)
axV1.grid(axis="x", alpha=0.15)

axV1.annotate("шаг: +0.5849625 окт\n= +701.955 ¢", xy=(3, 3 * XF), xytext=(2.0, 1.2),
              fontsize=11, color="#333333",
              arrowprops=dict(arrowstyle="->", color="#555555", lw=1.1))
axV1.annotate("k = 12: 7.01955 окт", xy=(11.94, 12 * XF), xytext=(7.6, 6.32),
              fontsize=11.5, color="#a04000", fontweight="bold",
              arrowprops=dict(arrowstyle="->", color="#a04000", lw=1.3))
axV1.annotate("ровно 7.00000 окт", xy=(11.9, 7.0), xytext=(6.9, 7.13),
              fontsize=11, color="#1f4e79",
              arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=1.1))

# зум у k = 12 (свободная зона внизу справа)
iz = axV1.inset_axes([0.565, 0.075, 0.415, 0.42])
kk2 = np.linspace(9.6, 12.45, 200)
iz.plot(kk2, kk2 * XF, color="#e67e22", lw=2.0, zorder=4)
iz.plot(kk2, kk2 * 7.0 / 12.0, "--", color="#3b6fb6", lw=2.0, zorder=3)
iz.fill_between([11.0, 12.0], [11.0 * 7 / 12, 12 * 7 / 12],
                [11.0 * XF, 12 * XF], color="#f5b7b1", alpha=0.6, zorder=2)
iz.plot([12], [12 * XF], "o", color="#e67e22", ms=7, zorder=5)
iz.plot([12], [7.0], "s", color="#3b6fb6", ms=6, zorder=5)
iz.annotate("", xy=(12.22, 12 * XF), xytext=(12.22, 7.0),
            arrowprops=dict(arrowstyle="<->", color="#c0392b", lw=1.8))
iz.text(11.05, 7.0,
        f"комма\n{float(KAPPA):.5f} окт\n= {float(KAPPA_C):.2f} ¢",
        fontsize=9.5, color="#c0392b", va="center", ha="center")
iz.set_xlim(9.6, 12.45)
iz.set_ylim(6.988, 7.030)
iz.set_xticks([10, 11, 12])
iz.set_xticklabels(["10", "11", "12"], fontsize=9.5)
iz.tick_params(labelsize=9.5)
iz.set_title("зум у k = 12", fontsize=10.5)
iz.grid(alpha=0.2)
for s in iz.spines.values():
    s.set_edgecolor("#888888")

# ---------------------------- панель (в2): колесо ------------------------------------
axV2.set_title("(в₂) Колесо квинт: промах замыкания = комма", loc="left",
               fontsize=15.5, fontweight="bold", pad=14)
axV2.set_aspect("equal")
axV2.axis("off")

theta0 = 90.0                                  # старт вверху


def ang_deg(k, base=theta0):
    return base + 360.0 * ((k * XF) % 1.0)


notes = ["C", "G", "D", "A", "E", "B", "F♯", "C♯", "G♯", "D♯", "A♯", "F"]
axV2.add_patch(plt.Circle((0, 0), 1.0, fill=False, ec="#cccccc", lw=2.2))
for j in range(12):                            # идеальные 12-TET штрихи
    a = np.deg2rad(theta0 + 30 * j)
    axV2.plot([0.955 * np.cos(a), np.cos(a)], [0.955 * np.sin(a), np.sin(a)],
              color="#9bb7d4", lw=1.3, zorder=2)

for k in range(12):
    a = np.deg2rad(ang_deg(k))
    xk, yk = np.cos(a), np.sin(a)
    col = "#218c5a" if k == 0 else "#e67e22"
    axV2.plot(xk, yk, "o", color=col, ms=8, zorder=5,
              markeredgecolor="#ffffff", markeredgewidth=1.0)
    axV2.text(1.20 * np.cos(a), 1.20 * np.sin(a), notes[k], ha="center", va="center",
              fontsize=12, color="#333333")

th2 = theta0 + 360.0 * float(12 * X - mp.floor(12 * X))
axV2.add_patch(Arc((0, 0), 2.10, 2.10, theta1=theta0, theta2=th2,
                   color="#c0392b", lw=4.0, zorder=6))
a_land = np.deg2rad(th2)
axV2.plot(np.cos(a_land), np.sin(a_land), "o", color="#c0392b", ms=8, zorder=7)
axV2.annotate(f"+{float(KAPPA)*360:.2f}° — промах замыкания\n{float(KAPPA):.5f} окт = "
              f"{float(KAPPA_C):.2f} ¢",
              xy=(-0.064, 1.048), xytext=(0.0, 1.30), fontsize=10.5, color="#c0392b",
              ha="center", va="bottom",
              arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.2))

lines2 = [
    "12 шагов по квинте 3/2:  12·log₂(3/2) = 7.01955 окт",
    "7 октав:  7·1 = 7.00000 окт",
    f"разница = комма:  {float(KAPPA):.5f} окт = {float(KAPPA_C):.3f} ¢",
    "комма = 3¹²/2¹⁹ = 531441/524288 ≈ 1.0136433",
    "12-TET: квинта 700 ¢ (на 1.955 ¢ ниже чистой) —",
    "       12·700 ¢ = 8400 ¢ = 7 октав, замыкание точное",
]
axV2.text(0.0, -1.52, "\n".join(lines2), fontsize=10.5, va="bottom", ha="center",
          bbox=dict(fc="#f8f9fa", ec="#c9d4e4", boxstyle="round,pad=0.5"))
axV2.set_xlim(-1.5, 1.5)
axV2.set_ylim(-1.62, 1.58)

fig.text(0.5, 0.012,
         "CTF-3 · генератор: ath/research/vis_ctf_music.py · mpmath dps=220 · "
         "python " + sys.version.split()[0] + " · числа и проверки: vis_ctf_music_report.md",
         ha="center", fontsize=10.5, color="#777777")

PNG.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(PNG)
print(f"[saved] {PNG}  ({PNG.stat().st_size} B; {time.time() - t0:.1f} s)")
