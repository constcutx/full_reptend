#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS7 — граф («дерево») результатов проекта ath/: что от чего зависит.

Выход:
  ath/docs/final/wnw/visuals/vis7_results_tree.png  — схема (22 узла, 25 связей, слои слева направо)
  ath/docs/final/wnw/visuals/vis7_report.md          — текстовый отчёт: список узлов и связей
                                                       (для проверки корректности человеком).

Запуск: python3.14 ath/research/vis7_results_tree.py   (matplotlib >= 3.5; на этой машине
        matplotlib/numpy стоят в python3.14 — штатный python3 их не содержит)

Легенда:
  • Слои (колонки) слева направо: 1 фундамент (классика/машинерия) → 2 ядро (числа классов,
    DFT-3) → 3 следствия (дисперсия, Майе, δ, WN-инварианты) → 4 WN-результаты и структура →
    5 приложения.
  • Цвет узла = основное направление: NT (теория чисел), Lean (machine-checked, 0 sorry),
    WN (White-Noise Windows), Приложения.
  • Стрелка A → B читается «B опирается на A»: сплошная — «использует», пунктирная — «следствие».

Источники (13.09.2026): ath/docs/ACHIEVEMENTS_20260913.md, ath/docs/math_MASTER.md (§01–02),
ath/docs/FINAL_THEOREMS_M3G.md, ath/docs/final/wnw/STATUS.md, ath/docs/final/wnw/visuals/wnw_visuals_report.md
(стиль листов VIS/VIS2).
"""
from __future__ import annotations

import sys
import time
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.path import Path as MplPath

HERE = Path(__file__).resolve().parent                        # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals
PNG = OUTDIR / "vis7_results_tree.png"
REPORT = OUTDIR / "vis7_report.md"

NODE_W, NODE_H = 3.10, 0.84          # размер блока в data-координатах
COL_X = [0.0, 3.9, 7.8, 11.5, 15.0]  # x-центры пяти колонок (слоёв)

DIR_STYLE = {
    "NT":   dict(face="#d8e6f5", edge="#2e5f8f", label="NT — теория чисел (ядро и классика)"),
    "Lean": dict(face="#e8ddf2", edge="#6a4c9c", label="Lean — machine-checked (0 sorry)"),
    "WN":   dict(face="#d9efe0", edge="#2c7a4e", label="WN — White-Noise Windows (окна/спектры)"),
    "APP":  dict(face="#fce6d0", edge="#b05f1c", label="Приложения — физика/инженерия (мосты)"),
}

COL_TITLES = [
    "1 · ФУНДАМЕНТ:\nклассика и машинерия",
    "2 · ЯДРО:\nчисла классов и DFT-3",
    "3 · СЛЕДСТВИЯ:\nдисперсия, δ, WN-инварианты",
    "4 · WN-РЕЗУЛЬТАТЫ\nи структура (Костас, FCSR)",
    "5 · ПРИЛОЖЕНИЯ:\nакустика, радар/ЯМР",
]

# --------------------------------------------------------------------------- узлы
# id, title, dir, col, y, body (2–3 строки), keys (Lean-имена), src (источник)
NODES = [
    # ---------------- слой 1: фундамент ----------------
    dict(id="midy", title="Миди и обобщённая Миди", dir="NT", col=0, y=4.6,
         body=["A+B = b^m − 1 (T=2m); обобщено на любой n",
               "38 096 проверок; Lean: mg_main_of_order"],
         keys="midy_general.lean", src="math_MASTER §01.1.1"),
    dict(id="gauss", title="Суммы Гаусса и Дирихле", dir="NT", col=0, y=3.2,
         body=["τ(χ)=√p / i√p; знак machine-checked; CRT",
               "L(1,χ_p)=πh₋/√p (Дирихле) — цепочка W-E5"],
         keys="gauss_sign_theta2/3/4, gaussSum_crt, dirichlet_l1_final",
         src="math_MASTER §01/§03"),
    dict(id="dedekind", title="Суммы Дедекинда: взаимность", dir="NT", col=0, y=1.8,
         body=["s(m,n)+s(n,m) = −1/4+(m²+n²+1)/(12mn)",
               "пробел mathlib закрыт: dedekindSum_reciprocity"],
         keys="dedekind_start.lean", src="math_MASTER §03.2 №15"),
    dict(id="bhk", title="BHK-формула (1977)", dir="NT", col=0, y=0.4,
         body=["12·s(a,b) = T+(a+a*)/b−3 (Barkan–Hickerson–Knuth)",
               "BKHClaim_all: machine-checked, 0 sorry"],
         keys="bkh_formula.lean", src="FINAL_THEOREMS_M3G (волны 51–52)"),
    dict(id="zsigmondy", title="Зигмонди-10 (база 10)", dir="NT", col=0, y=-1.0,
         body=["zsigmondy10_full: ∀T≥2 у 10^T−1 есть",
               "примитивный простой делитель; LTE-ядро"],
         keys="zsigmondy_full.lean", src="math_MASTER §01.8.3; ACHIEVEMENTS §1.3"),
    dict(id="reptend", title="n-е рептенды: k | P−1", dir="NT", col=0, y=-2.4,
         body=["k-й рептенд ⇔ k | P−1 (цикличность (Z/P)^×)",
               "reptend_iff; 47 060 пар (P<10⁵), 0 провалов"],
         keys="reptend_n3, reptend_nk", src="math_MASTER §01.8.1; AUDIT_SCRIPTS (5/5)"),

    # ---------------- слой 2: ядро ----------------
    dict(id="hminus_p", title="h(−p) = classNumber K_p", dir="Lean", col=1, y=4.6,
         body=["classNumber(K_p) = h₋(p) = h(−p)",
               "ParamFullClose.main_theorem",
               "все p≡3 mod 4, p≥7 — безусловно"],
         keys="param_full_close.lean", src="FINAL_THEOREMS_M3G (БЛОК A/param, волны 21–23)"),
    dict(id="dft3", title="DFT-3: коэффициентное тождество", dir="NT", col=1, y=3.2,
         body=["X(n/P) = −(n/p)(b+1)h₋; общий k и числитель n",
               "xam_all, xkn_n_exists; 98 727/98 727 (p<10⁶)"],
         keys="x_alt_convolve, x_alt_master_all, x_alt_kn_n",
         src="math_MASTER §01.2; DFT3_STATUS.md"),
    dict(id="hminus_5p", title="h(−5p) — конвейер K5p", dir="Lean", col=1, y=1.8,
         body=["h(−5p) безусловно (вкл. p=3)",
               "K5pFinal.main_theorem_K5p; coeff_identity_K5p",
               "витрины h(−35)=2, h(−15)=2, h(−95)=8"],
         keys="k5p_final.lean", src="FINAL_THEOREMS_M3G (волны 39–50)"),
    dict(id="hminus_2p", title="h(−2p) — конвейер K2p", dir="Lean", col=1, y=0.4,
         body=["h(−2p) безусловно (волны 44–50)",
               "K2pFinal.main_theorem_K2p",
               "витрины h(−24)=2, h(−56)=4, h(−152)=6"],
         keys="k2p_final.lean", src="FINAL_THEOREMS_M3G (волны 44–50)"),

    # ---------------- слой 3: следствия ----------------
    dict(id="legendre_win", title="Лежандр-окна: |X_k| = √p", dir="WN", col=2, y=4.6,
         body=["χ: |X_k| = √p (p=251…4099, dev ≤ 9.95e−14)",
               "SFM = 1, PSLR = 1/(p−1) — эталон плоскости"],
         keys="flat_windows_exact.py", src="wnw/STATUS.md E1/E2"),
    dict(id="wn_lean", title="WN-инварианты (Lean)", dir="Lean", col=2, y=3.2,
         body=["flat_windows_basic 722 + more 314 стр, 0 sorry",
               "Парсеваль, сдвиг, cconv_spec: F(u∗v)=Fu·Fv"],
         keys="flat_windows_basic, flat_windows_more", src="wnw/STATUS.md L1/L2"),
    dict(id="variance", title="Дисперсия цифр: Th.1 (q=2)", dir="NT", col=2, y=1.8,
         body=["σ² = T(b,p) − (b−1)²h(−p)²/(p−1)²",
               "variance_th1_goal_unconditional",
               "b=2: σ² = 1/4 − h²/(p−1)²"],
         keys="variance_final.lean", src="math_MASTER §01.4"),
    dict(id="maillet", title="Майе: QR-суммы через h", dir="NT", col=2, y=0.4,
         body=["2Σ_QR k = p((p−1)/2 − h); TH = −(b−χ(b))h/2",
               "giri_division, maillet_sum_QR_classNumber"],
         keys="giri_division.lean", src="FINAL_THEOREMS_M3G (волны 51–52)"),
    dict(id="octal", title="Октальные δ-суммы (Satz 11)", dir="NT", col=2, y=-1.0,
         body=["δ_k через h(−p), h(−5p), h(−2p); Satz 11:",
               "Σ a_j = 9(p−1)/4 + 9h₁/2",
               "sum9/sum11_ten_classNumber"],
         keys="octal_ultimate.lean", src="math_MASTER §01.3; girstmair_octal_check.md"),

    # ---------------- слой 4: WN-результаты и структура ----------------
    dict(id="sfm_egamma", title="Плоскостность: SFM → e^−γ", dir="WN", col=3, y=4.2,
         body=["E|X_k|²/(Nσ²) = N/(N−1) — точно",
               "SFM 0.5655→0.5619; e^−γ = 0.5615; R4→2"],
         keys="wnw_ensemble_stats.py", src="wnw/STATUS.md E4"),
    dict(id="flat_n8", title="|FLAT(N=8)| = 0", dir="WN", col=3, y=2.8,
         body=["0 плоских из 40 320 (и при N=4…9)",
               "|FLAT_V|=1768; |P8_V|=32=AGL(1,Z₈)"],
         keys="wnw_fclass_n8.py, wnw_flat_smallN.py", src="wnw/STATUS.md F1/B1"),
    dict(id="mseq_chu", title="m-seq / Chu / Франк–Задофф", dir="WN", col=3, y=1.4,
         body=["m-seq: |X_k|²=N+1 (dev ≤1.4e−14), PSLR=1/N",
               "Chu и Франк–Задофф: |X_k|=√N (perfect)"],
         keys="wnw_families_catalog.py", src="wnw/STATUS.md E5"),
    dict(id="fcsr", title="FCSR / линейная сложность", dir="NT", col=3, y=0.0,
         body=["LC ≤ (P+1)/2 (Миди); δ=LC-дефект ∈ {0}∪[2,15]",
               "lc_bound/lc_quantum; FCSR: span=log₂P (S49.3)"],
         keys="lc_bound.lean, lc_quantum.lean", src="math_MASTER §01.1.4; CODE1"),
    dict(id="costas", title="Costas / RDS-теорема", dir="NT", col=3, y=-1.4,
         body=["full reptend ⇔ Δ(S) бьёт все сдвиги ровно раз",
               "⇔ DDC ⇔ Костас; 2D-DFT |Ŝ|²∈{0,1,P,(P−1)²}"],
         keys="verify_rds.py (S80/T38/M23)", src="math_MASTER §02 II.1.3"),

    # ---------------- слой 5: приложения ----------------
    dict(id="app_audio", title="Акустика: MLS, PSLR, маскировка", dir="APP", col=4, y=3.5,
         body=["MLS N=4095: PSLR=−72.25 дБ; +36.12 дБ",
               "против δ; маскировка t*=1/2 (M1); 5 wav-демо"],
         keys="wnw_audio_demo.py", src="wnw/STATUS.md A2/M1; APPLICATIONS_AUDIO.md"),
    dict(id="app_radar", title="Радар / связь / ЯМР", dir="APP", col=4, y=0.2,
         body=["Welch/RDS-массивы; почти-совершенные",
               "|S|²∈{1,(P−1)²}; GPS C/A 1023=2^10−1",
               "диффузоры Шрёдера; ЯМР"],
         keys="M19_P31_GPS_SI_verification.md", src="math_MASTER §02 II.1 (P5/P31/P46/P51)"),
]

# --------------------------------------------------------------------------- связи
# src → dst (dst зависит от src); kind: uses | corollary; label — краткий смысл; why — обоснование
EDGES = [
    dict(src="midy", dst="dft3", kind="uses", label="Миди-комплемент, телескоп",
         why="DFT-3 выводится через Миди-комплемент/телескоп половин периода (midy_reduce, midy_telescope; цепочка S1→S6)."),
    dict(src="gauss", dst="dft3", kind="uses", label="B₁,χ-свёртка; знак τ(χ)",
         why="Свёртка Σ⌊br/p⌋χ(r) = B₁,χ·(b−χ̄(b)); знак τ(χ) machine-checked (gauss_sign_*, gaussSum_crt)."),
    dict(src="hminus_p", dst="dft3", kind="corollary", label="заземление classNumber",
         why="При подстановке classNumber(K_p)=h₋ формула даёт X = −(n/p)(b+1)·classNumber (xcn_X7/19, master_cn*)."),
    dict(src="gauss", dst="hminus_p", kind="uses", label="L(1,χ)=πh/√p",
         why="Аналитическая цепочка ζ_K=ζ·L(χ), L(1,χ_p)=πh/√p; glueGoal_chi_p_closed — безусловно для p≡3 mod 4."),
    dict(src="dedekind", dst="bhk", kind="uses", label="формула для s(a,b)",
         why="BHK-формула — точное тождество для дедекиндовой суммы s(a,b) через неполные частные (BKHClaim_all)."),
    dict(src="dedekind", dst="variance", kind="uses", label="взаимность — ядро вывода",
         why="Ядро вывода Th.1 о дисперсии — дедекиндова взаимность (variance_th1q / variance_final)."),
    dict(src="hminus_p", dst="variance", kind="uses", label="σ² содержит h²/(p−1)²",
         why="σ² = T(b,p) − (b−1)²h(−p)²/(p−1)²; h берётся из ParamFullClose (variance_th1_goal_unconditional)."),
    dict(src="gauss", dst="hminus_5p", kind="uses", label="τ(χ_{5p})=i√(5p); CRT",
         why="τ(χ_{5p}) = i√(5p) без гипотез; chi5p_inversion (все n); CRT-мультипликативность gaussSum_crt."),
    dict(src="hminus_p", dst="hminus_5p", kind="uses", label="методика конвейера",
         why="K5p-конвейер строился по образцу param-цепочки (ground→qr→kd→basis_close→power→identity→final)."),
    dict(src="dft3", dst="hminus_5p", kind="uses", label="машинерия coeff-identity",
         why="Общая машинерия ζ-коэффициентов (coeff_identity_K5p_proved: zetaCoeff(K5P)=Σ_{d|n}χ_{−5p}(d))."),
    dict(src="hminus_5p", dst="hminus_2p", kind="uses", label="по образцу K5p",
         why="K2p-конвейер построен по образцу K5p (волны 44–50; K2pFinal.main_theorem_K2p)."),
    dict(src="hminus_p", dst="octal", kind="uses", label="h₁ = h(−p)",
         why="h₁=h(−p) входит в δ-формулы Th.1/Th.2 (sum9_ten_classNumber; girstmair_octal_check)."),
    dict(src="hminus_5p", dst="octal", kind="uses", label="h₂ = h(−5p)",
         why="h₂=h(−5p): десятичные δ-ветви (Th.1, sum11_ten_classNumber; Satz 11 через K5p)."),
    dict(src="hminus_2p", dst="octal", kind="uses", label="h(−2p): восьмеричные δ",
         why="Восьмеричные δ (Th.3) выражаются через h(−p) и h(−2p)=h(−8p) (sum7_eight_classNumber)."),
    dict(src="hminus_p", dst="maillet", kind="corollary", label="2Σ_QR k = p((p−1)/2−h)",
         why="Maillet-1×1 — следствие classNumber: 2Σ_{QR} k = p((p−1)/2 − h); maillet_sum_QR_classNumber."),
    dict(src="midy", dst="fcsr", kind="uses", label="LC ≤ (P+1)/2",
         why="Граница линейной сложности LC ≤ (P+1)/2 — через Миди-комплемент половин (lc_bound; universal lc_bound_any_even_T)."),
    dict(src="reptend", dst="costas", kind="uses", label="Δ(S) = k копий класса",
         why="RDS-теорема формулируется для full и n-th рептендов: Δ(S)=k копий класса, Ŝ(0,v)=k·η_c."),
    dict(src="zsigmondy", dst="mseq_chu", kind="uses", label="Φ_T(2): 1023=Φ₁Φ₂Φ₅Φ₁₀(2)",
         why="Циклотомический словарь 2^n−1 (m-seq = период дроби со знаменателем 2^n−1; GPS G1: 1023=Φ₁Φ₂Φ₅Φ₁₀(2))."),
    dict(src="gauss", dst="legendre_win", kind="uses", label="χ и граница |X_k|=√p",
         why="Плоский спектр Лежандра |X_k|=√p — граница гауссовых сумм для χ (flat_windows_exact, E1/E2)."),
    dict(src="wn_lean", dst="sfm_egamma", kind="uses", label="Парсеваль; сдвиг",
         why="Парсеваль и инвариантность сдвига — база ансамблевых тождеств E|X|²=Nσ²·N/(N−1) (flat_windows_basic)."),
    dict(src="wn_lean", dst="flat_n8", kind="uses", label="свёртка/комплемент",
         why="Свёрточная теорема и комплемент — критерии перебора N=8 (flat_windows_more: cconv_spec, complement_spec)."),
    dict(src="sfm_egamma", dst="app_audio", kind="uses", label="шумовой пол e^−γ; маскировка",
         why="Шумовой пол SFM≈e^−γ — эталон для аудио-демо и моделей маскировки/выбеливания (M1)."),
    dict(src="mseq_chu", dst="app_audio", kind="uses", label="MLS 4095: PSLR −72.25 дБ",
         why="MLS N=4095: |X_k|=64, PSLR=−72.25 дБ, +36.12 дБ — прямой прототип демо (A2)."),
    dict(src="costas", dst="app_radar", kind="uses", label="Welch/RDS; почти-совершенные",
         why="Welch/RDS-массивы, диффузоры Шрёдера и почти-совершенные (ЯМР: |S|²∈{1,(P−1)²}) — прикладные прочтения (P5/P51)."),
    dict(src="fcsr", dst="app_radar", kind="uses", label="FCSR↔LFSR; GPS C/A 1023",
         why="FCSR↔LFSR-дуальность; GPS C/A 1023=2^10−1; сдвиг кода = дискретный логарифм (P31/P46)."),
]

EDGE_STYLE = {
    "uses": dict(color="#456880", lw=1.7, ls="-"),
    "corollary": dict(color="#b05f1c", lw=1.8, ls=(0, (6, 3))),
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.5,
    "mathtext.fontset": "dejavusans",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


# --------------------------------------------------------------------------- утилиты
def box_of(nd, pad=0.0):
    x, y = COL_X[nd["col"]], nd["y"]
    return (x - NODE_W / 2 - pad, y - NODE_H / 2 - pad,
            x + NODE_W / 2 + pad, y + NODE_H / 2 + pad)


def control_point(p0, p1, rad):
    """Контрольная точка arc3 (как в matplotlib connectionstyle): mid + rad*(dy, -dx)."""
    mx, my = (p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    return (mx + rad * dy, my - rad * dx)


def sample_bezier(p0, c, p1, n=64):
    pts = []
    for i in range(n):
        t = i / (n - 1.0)
        x = (1 - t) ** 2 * p0[0] + 2 * (1 - t) * t * c[0] + t ** 2 * p1[0]
        y = (1 - t) ** 2 * p0[1] + 2 * (1 - t) * t * c[1] + t ** 2 * p1[1]
        pts.append((x, y))
    return pts


def hits_boxes(pts, boxes, eps=0.07):
    n = 0
    for (x, y) in pts:
        for (x0, y0, x1, y1) in boxes:
            if x0 - eps <= x <= x1 + eps and y0 - eps <= y <= y1 + eps:
                n += 1
                break
    return n


def route_via(p0, p1, via):
    """Склейка ломаной p0 → via... → p1 (прямые сегменты; для длинных связей)."""
    return [p0] + list(via) + [p1]


def sample_polyline(pts, n_per_seg=40):
    out = []
    for a, b in zip(pts[:-1], pts[1:]):
        for i in range(n_per_seg):
            t = i / float(n_per_seg)
            out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
    out.append(pts[-1])
    return out


def route_edge(p0, p1, same_col, obstacles, y_lo=-4.35, y_hi=5.55):
    """Подбирает rad квадратичной кривой так, чтобы не задевать блоки узлов.

    Возвращает (rad, n_hits): n_hits = число сэмплов внутри чужих блоков (0 — чисто)."""
    base = [-0.12, -0.22, -0.35, -0.5, 0.12, 0.22, 0.35, 0.5]
    if not same_col:
        base = [0.0, 0.08, -0.08, 0.16, -0.16, 0.25, -0.25, 0.35, -0.35,
                0.5, -0.5, 0.65, -0.65, 0.85, -0.85]
    else:
        base = base + [0.65, -0.65, 0.85, -0.85]
    best, best_hits = None, None
    for rad in base:
        c = control_point(p0, p1, rad)
        pts = sample_bezier(p0, c, p1)
        if any(not (y_lo <= y <= y_hi) for (_, y) in pts):
            continue
        h = hits_boxes(pts, obstacles)
        if h == 0:
            return rad, 0
        if best_hits is None or h < best_hits:
            best, best_hits = rad, h
    return (best if best is not None else 0.0), (best_hits if best_hits is not None else 99)


# --------------------------------------------------------------------------- рисунок
def draw() -> dict:
    by_id = {nd["id"]: nd for nd in NODES}
    out_edges = defaultdict(list)
    in_edges = defaultdict(list)
    for i, e in enumerate(EDGES):
        out_edges[e["src"]].append(i)
        in_edges[e["dst"]].append(i)

    def spread(idxs, key_fn, span=0.58):
        order = sorted(idxs, key=key_fn)
        m = len(order)
        if m == 1:
            return {order[0]: 0.0}
        return {i: (j / (m - 1.0) - 0.5) * span for j, i in enumerate(order)}

    out_off = defaultdict(dict)
    in_off = defaultdict(dict)
    for nid, idxs in out_edges.items():
        out_off[nid].update(spread(idxs, lambda i: by_id[EDGES[i]["dst"]]["y"]))
    for nid, idxs in in_edges.items():
        in_off[nid].update(spread(idxs, lambda i: by_id[EDGES[i]["src"]]["y"]))

    fig = plt.figure(figsize=(19.6, 11.8))
    ax = fig.add_axes([0.010, 0.020, 0.980, 0.910])
    ax.set_xlim(-1.95, 16.75)
    ax.set_ylim(-4.75, 6.30)
    ax.axis("off")

    # светлые полосы-слои
    for cx in COL_X:
        ax.add_patch(Rectangle((cx - 1.80, -4.15), 3.60, 10.6,
                               facecolor="#f6f8fa", edgecolor="#e3e7ec", lw=0.9, zorder=0))

    # заголовки слоёв
    for cx, t in zip(COL_X, COL_TITLES):
        ax.text(cx, 5.72, t, ha="center", va="center", fontsize=11.5, weight="bold",
                color="#3a4550", linespacing=1.35, zorder=5)

    fig.text(0.5, 0.974, "VIS7 · Дерево результатов проекта: что от чего зависит",
             ha="center", va="center", fontsize=17.5, weight="bold", color="#1c2733")
    fig.text(0.5, 0.947,
             "22 узла · 25 связей · стрелка A→B: «B опирается на A» (сплошная — использует, пунктир — следствие) · "
             "источник чисел: ACHIEVEMENTS_20260913, math_MASTER §01–02, FINAL_THEOREMS_M3G, wnw/STATUS",
             ha="center", va="center", fontsize=10.6, color="#5a6673")

    # длинные связи — по заданным «коридорам» (waypoint-трассировка)
    via_builders = {
        ("midy", "fcsr"):
            lambda p0, p1: [(-1.70, p0[1]), (-1.70, -2.95), (9.65, -2.95), (9.65, p1[1])],
        ("zsigmondy", "mseq_chu"):
            lambda p0, p1: [(1.95, p0[1]), (1.95, 5.32), (9.65, 5.32), (9.65, p1[1])],
        ("dedekind", "variance"):
            lambda p0, p1: [(1.95, p0[1]), (1.95, 1.10), (5.85, 1.10), (5.85, p1[1])],
        ("gauss", "legendre_win"):
            lambda p0, p1: [(1.95, p0[1]), (1.95, 3.90), (5.85, 3.90), (5.85, p1[1])],
    }

    # рёбра (под блоками)
    routing = {}
    n_bad = 0
    for i, e in enumerate(EDGES):
        s, d = by_id[e["src"]], by_id[e["dst"]]
        same = s["col"] == d["col"]
        key = (e["src"], e["dst"])
        x_s = COL_X[s["col"]] + NODE_W / 2
        x_d = COL_X[d["col"]] + NODE_W / 2 if same else COL_X[d["col"]] - NODE_W / 2
        if key == ("midy", "fcsr"):
            x_s = COL_X[s["col"]] - NODE_W / 2
        p0 = (x_s, s["y"] + out_off[e["src"]].get(i, 0.0))
        p1 = (x_d, d["y"] + in_off[e["dst"]].get(i, 0.0))
        obstacles = [box_of(nd, 0.0) for nd in NODES
                     if nd["id"] not in (e["src"], e["dst"])]
        st = EDGE_STYLE[e["kind"]]
        if key in via_builders:
            pts = route_via(p0, p1, via_builders[key](p0, p1))
            nh = hits_boxes(sample_polyline(pts), obstacles)
            path = MplPath(pts, [MplPath.MOVETO] + [MplPath.LINETO] * (len(pts) - 1))
            arr = FancyArrowPatch(path=path, arrowstyle="-|>", mutation_scale=13,
                                  zorder=1.6, color=st["color"], lw=st["lw"],
                                  ls=st["ls"], alpha=0.85)
            routing[i] = ("via", nh)
        else:
            rad, nh = route_edge(p0, p1, same, obstacles)
            routing[i] = (rad, nh)
            arr = FancyArrowPatch(p0, p1, connectionstyle=f"arc3,rad={rad}",
                                  arrowstyle="-|>", mutation_scale=13,
                                  shrinkA=2.0, shrinkB=2.0, zorder=1.6,
                                  color=st["color"], lw=st["lw"], ls=st["ls"], alpha=0.85)
        if nh:
            n_bad += 1
        ax.add_patch(arr)

    # блоки узлов
    texts_meta = []
    for nd in NODES:
        st = DIR_STYLE[nd["dir"]]
        x, y = COL_X[nd["col"]], nd["y"]
        ax.add_patch(FancyBboxPatch((x - NODE_W / 2, y - NODE_H / 2), NODE_W, NODE_H,
                                    boxstyle="round,pad=0.02,rounding_size=0.12",
                                    facecolor=st["face"], edgecolor=st["edge"],
                                    lw=1.8, zorder=3))
        t1 = ax.text(x, y + 0.20, nd["title"], ha="center", va="center",
                     fontsize=10.4, weight="bold", color="#16212b", zorder=4)
        t2 = ax.text(x, y - 0.13, "\n".join(nd["body"]), ha="center", va="center",
                     fontsize=7.7, color="#39434d", zorder=4, linespacing=1.32)
        texts_meta.append((nd, t1, t2))

    # легенда: направления
    ly = -3.55
    ax.text(-1.75, ly + 0.42, "направление узла:", fontsize=10.5, color="#5a6673", va="center")
    lx = -0.30
    for key, st in DIR_STYLE.items():
        ax.add_patch(Rectangle((lx, ly - 0.17), 0.34, 0.34,
                               facecolor=st["face"], edgecolor=st["edge"], lw=1.6))
        ax.text(lx + 0.46, ly, st["label"], fontsize=10.2, va="center", color="#333d47")
        lx += 3.35
    # легенда: типы связей
    ax.plot([-1.75, -1.05], [ly - 0.90, ly - 0.90], color="#456880", lw=2.0)
    ax.annotate("", xy=(-1.05, ly - 0.90), xytext=(-1.30, ly - 0.90),
                arrowprops=dict(arrowstyle="-|>", color="#456880", lw=2.0))
    ax.text(-0.92, ly - 0.90, "«использует» (основание → результат)", fontsize=10.2,
            va="center", color="#333d47")
    ax.plot([5.55, 6.25], [ly - 0.90, ly - 0.90], color="#b05f1c", lw=2.0, ls=(0, (6, 3)))
    ax.annotate("", xy=(6.25, ly - 0.90), xytext=(6.00, ly - 0.90),
                arrowprops=dict(arrowstyle="-|>", color="#b05f1c", lw=2.0, ls=(0, (6, 3))))
    ax.text(6.38, ly - 0.90, "«следствие / заземление» (пунктир)", fontsize=10.2,
            va="center", color="#333d47")
    ax.text(-1.75, ly + 1.02,
            "Оранжевые узлы прикладные; узел, попавший в колонку правее, зависит от левых — читать связи слева направо.",
            fontsize=9.8, color="#7a848e", va="center")

    fig.text(0.5, 0.012,
             "Генератор: ath/research/vis7_results_tree.py (matplotlib) · детальный список узлов и связей: "
             "ath/docs/final/wnw/visuals/vis7_report.md",
             ha="center", va="center", fontsize=9.6, color="#8a949e")

    # контроль переполнения текста: измеряем фактические bbox надписей
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    over = []
    for nd, t1, t2 in texts_meta:
        x0, y0, x1, y1 = box_of(nd)
        q0 = ax.transData.transform((x0, y0))
        q1 = ax.transData.transform((x1, y1))
        bw, bh = abs(q1[0] - q0[0]), abs(q1[1] - q0[1])
        for tag, t in (("title", t1), ("body", t2)):
            bb = t.get_window_extent(rend)
            if bb.width > bw - 4 or bb.height > bh - 4:
                over.append(dict(id=nd["id"], part=tag,
                                 w=round(bb.width, 1), bw=round(bw, 1),
                                 h=round(bb.height, 1), bh=round(bh, 1)))
    if over:
        print("[warn] переполнение подписей:", over)
    else:
        print("[ok] все подписи узлов умещаются в блоки")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG, dpi=150)
    plt.close(fig)

    stats = dict(nodes=len(NODES), edges=len(EDGES), bad=n_bad, overflow=over,
                 via_n=sum(1 for v in routing.values() if v[0] == "via"),
                 routing_bad=[(i + 1, EDGES[i]["src"], EDGES[i]["dst"], routing[i][1])
                              for i in range(len(EDGES)) if routing[i][1] > 0],
                 png_bytes=PNG.stat().st_size)
    return stats


# --------------------------------------------------------------------------- отчёт
def check_dag() -> list:
    """Топологическая сортировка (Кан): возвращает порядок узлов (пустой список при цикле)."""
    ids = [nd["id"] for nd in NODES]
    indeg = {i: 0 for i in ids}
    adj = defaultdict(list)
    for e in EDGES:
        adj[e["src"]].append(e["dst"])
        indeg[e["dst"]] += 1
    queue = [i for i in ids if indeg[i] == 0]
    seen = []
    while queue:
        v = queue.pop(0)
        seen.append(v)
        for w in adj[v]:
            indeg[w] -= 1
            if indeg[w] == 0:
                queue.append(w)
    return seen


def write_report(stats: dict) -> None:
    def esc(s) -> str:
        """Экранирование '|' внутри markdown-таблиц."""
        return str(s).replace("|", "\\|")

    order = check_dag()
    assert len(order) == len(NODES), "граф содержит цикл!"

    roots = [nd["id"] for nd in NODES
             if not any(e["dst"] == nd["id"] for e in EDGES)]
    leaves = [nd["id"] for nd in NODES
              if not any(e["src"] == nd["id"] for e in EDGES)]
    L: list[str] = []
    A = L.append
    A("# VIS7 — отчёт: граф результатов проекта («дерево» зависимостей)")
    A("")
    A(f"**Дата прогона:** {time.strftime('%Y-%m-%d %H:%M')}. "
      "**Генератор:** `ath/research/vis7_results_tree.py`.")
    A(f"**Артефакт:** `ath/docs/final/wnw/visuals/vis7_results_tree.png` "
      f"({stats['png_bytes']} B, {stats['nodes']} узлов, {stats['edges']} связей).")
    A("**Воспроизведение:** `python3.14 ath/research/vis7_results_tree.py` (на этой машине matplotlib/numpy "
      "стоят в python3.14; штатный python3 их не содержит) — перезаписывает PNG и этот отчёт.")
    A("**Источники:** `ath/docs/ACHIEVEMENTS_20260913.md`, `ath/docs/math_MASTER.md` (§01–02), "
      "`ath/docs/FINAL_THEOREMS_M3G.md`, `ath/docs/final/wnw/STATUS.md`.")
    A("")
    A("## 0. Как читать")
    A("")
    A("- **Слои слева направо:** 1 фундамент (классика/машинерия) → 2 ядро (числа классов, DFT-3) → "
      "3 следствия (дисперсия, δ, WN-инварианты) → 4 WN-результаты и структура (Костас, FCSR) → 5 приложения.")
    A("- **Цвет узла** — основное направление: NT (теория чисел), Lean (machine-checked, 0 sorry), "
      "WN (White-Noise Windows), Приложения. Многие NT-узлы одновременно machine-checked; цвет показывает, "
      "в какую магистраль узел входит содержательно (не дублируя статус rc=0).")
    A("- **Стрелка A → B** читается «B опирается на A» (A — основание, B — результат). "
      "Сплошная линия — связь «использует», пунктир — «следствие / заземление».")
    A("- Тексты и числа узлов — из `math_MASTER §01–02`, `FINAL_THEOREMS_M3G.md`, `wnw/STATUS.md`; "
      "ничего не выдумано; где узлов несколько — зависимость указана на уровне ключевой магистрали.")
    A("")
    A("## 1. Узлы (22)")
    A("")
    A("| № | id | Название (как на рисунке) | Направление | Слой | Ключевые имена/числа | Источник |")
    A("|---|---|---|---|---|---|---|")
    for i, nd in enumerate(NODES, 1):
        A(f"| {i} | `{nd['id']}` | {esc(nd['title'])} | {nd['dir']} | {nd['col'] + 1} | "
          f"{esc(' · '.join(nd['body']))} · *{esc(nd['keys'])}* | {esc(nd['src'])} |")
    A("")
    A("## 2. Связи (25)")
    A("")
    A("| № | связь (id) | тип | смысл | обоснование |")
    A("|---|---|---|---|---|")
    for i, e in enumerate(EDGES, 1):
        kind = "использует" if e["kind"] == "uses" else "следствие"
        A(f"| {i} | `{e['src']}` → `{e['dst']}` | {kind} | {esc(e['label'])} | {esc(e['why'])} |")
    A("")
    A("## 3. Слои")
    A("")
    for c, t in enumerate(COL_TITLES):
        names = [nd["id"] for nd in NODES if nd["col"] == c]
        A(f"- **Слой {c + 1}** ({t.replace(chr(10), ' ')}): " + ", ".join(f"`{n}`" for n in names))
    A("")
    A("## 4. Проверки (выполняются генератором)")
    A("")
    A(f"- узлов: **{stats['nodes']}** (лимит ТЗ 15–22 — соблюдён); связей: **{stats['edges']}**.")
    A(f"- граф **ациклический** (топологическая сортировка пройдена; корни — {len(roots)}: "
      + ", ".join(f"`{r}`" for r in roots) + ").")
    A("- все id в связях существуют; дубликатов id нет (проверяется assert-ами).")
    A(f"- маршрутизация: из {stats['edges']} рёбер {stats['edges'] - stats['via_n']} — автоматические кривые, "
      f"{stats['via_n']} длинных — по заданным коридорам (обход блоков); "
      f"пересечений с чужими блоками узлов: {stats['bad']} (цель — 0)"
      + (f"; спорные: {stats['routing_bad']}" if stats["bad"] else "") + ".")
    A("- контроль подписей: фактические bbox заголовков/текста измерены рендером — "
      + ("все подписи умещаются в блоки." if not stats.get("overflow")
         else f"переполнение: {stats['overflow']}."))
    deg_out = {nd["id"]: sum(1 for e in EDGES if e["src"] == nd["id"]) for nd in NODES}
    top = sorted(deg_out.items(), key=lambda kv: -kv[1])[:4]
    A("- топ по исходящим связям (самые «опорные» узлы): "
      + ", ".join(f"`{k}` ({v})" for k, v in top) + ".")
    A(f"- листья (только входящие): " + ", ".join(f"`{x}`" for x in leaves) + ".")
    A("")
    A("## 5. Ограничения и честные оговорки")
    A("")
    A("1. Граф **не исчерпывающий**: показаны 22 узла-магистрали и 25 ключевых рёбер; таблицы "
      "`math_MASTER §01–02` содержат десятки более мелких результатов (теоремы A–H орбит, F1/F1x, "
      "Px−1, k-граммы, пары Софи-Жермен и т.д.), не попавших в схему.")
    A("2. **Классификация цветов** — по основному направлению, а не по авторству: например, "
      "`h(−5p)`/`h(−2p)` окрашены Lean (главный артефакт — machine-checked конвейер), хотя это теория чисел; "
      "`fcsr` окрашен NT, хотя его граница LC формализована в Lean.")
    A("3. **Рёбра — магистральные зависимости**, а не полный список упоминаний: например, DFT-3 "
      "опирается ещё на дедекиндову взаимность и Бернулли-кирпичи; у показанных связей в отчёте дано "
      "обоснование по источникам.")
    A("4. **Не включены** прикладные мосты химии/биологии (`math_MASTER §II.2–II.3`: «ароматичность периодов», "
      "де Брёйн-покрытие, p-адическая ДНК) — чтобы не перегружать лист; узлы приложений сфокусированы на "
      "физике/инженерии (акустика, радар/ЯМР/связь).")
    A("5. Статусы и числа — по состоянию источников на 13.09.2026; по расхождениям реестров приоритет "
      "у `FINAL_THEOREMS_M3G.md` / `wnw/STATUS.md` (см. «Замечания по сборке» в math_MASTER).")
    A("")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[report] {REPORT} ({REPORT.stat().st_size} bytes)")


def main() -> None:
    t0 = time.time()
    ids = [nd["id"] for nd in NODES]
    assert len(ids) == len(set(ids)), "дубли id узлов"
    assert 15 <= len(NODES) <= 22, "число узлов вне лимита 15–22"
    for e in EDGES:
        assert e["src"] in ids and e["dst"] in ids, f"неизвестный id в связи: {e}"
        assert e["kind"] in ("uses", "corollary")
    assert len(check_dag()) == len(NODES), "граф содержит цикл"
    print("=" * 78)
    print("VIS7 ->", OUTDIR)
    print("python", sys.version.split()[0], "| matplotlib", matplotlib.__version__)
    print("=" * 78)
    stats = draw()
    write_report(stats)
    print(f"[png] {PNG} ({stats['png_bytes']} bytes); рёбер с пересечениями блоков: {stats['bad']}")
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
