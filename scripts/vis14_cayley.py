#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS14 — графы Кэли мультипликативной группы (Z/p)* с генератором 10 и карты
дискретных логарифмов dlog_10.

Панели:
  (а) p = 7  — полный цикл-6: 1→3→2→6→4→5→1 (все 6 элементов (Z/7)*);
  (б) p = 13 — «бедность»: ⟨10⟩ = {1,10,9,12,3,4} — жирный цикл-6, остальные
      шесть элементов (2·⟨10⟩ = {2,7,5,11,6,8}) серые, без стрелок;
  (в) p = 17 — полный цикл-16;  (г) p = 19 — полный цикл-18 (узлы по кругу);
  (д) тепловая карта dlog₁₀(n), p ∈ {7,13,17,19,23,29,31}: строки = p,
      столбцы n = 1…p−1, цвет = позиция в цикле (dlog, нормировано в строке),
      серое = n ∉ ⟨10⟩; строки full reptend обведены зелёным;
  (е) scatter ord_p(10) против p−1 для простых p < 200 (диагональ = full reptend).

Стрелка/ребро везде x → 10·x mod p; узлы подписаны значениями.

Выход: ath/docs/final/wnw/visuals/vis14_cayley.png (+ vis14_meta.txt)
Отчёт: ath/research/vis14_report.md
Запуск: /usr/local/bin/python3.14 ath/research/vis14_cayley.py

Ключевые числа (ассерты прогона):
  π(200) = 46; full reptend p < 200 — 17 штук:
  [7, 17, 19, 23, 29, 47, 59, 61, 97, 109, 113, 131, 149, 167, 179, 181, 193]
  (сверено с OEIS A001913); доля 17/46 = 36.96 % (17/44 = 38.64 % среди p ∉ {2,5});
  ord_7(10) = 6; ord_13(10) = 6 = (13−1)/2 (подгруппа {1,10,9,12,3,4});
  ord_17(10) = 16; ord_19(10) = 18; ord_23(10) = 22; ord_29(10) = 28; ord_31(10) = 15.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.patches import Circle as MplCircle
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent                      # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"  # ath/docs/final/wnw/visuals

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "mathtext.fontset": "dejavusans",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
    "hatch.linewidth": 0.8,   # VIS14-FIX: тонкие штрихи серых клеток панели (д)
})

CMAP = plt.get_cmap("viridis")
C_FULL = "#2e7d32"      # full reptend (зелёный)
C_PART = "#d95f02"      # неполный цикл (оранжевый)
C_NODE = "#1f4e79"      # стрелки/обод
C_GRAY = "#c9c9c9"      # элементы вне ⟨10⟩

SUBD = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
SUPD = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def sub(k) -> str:
    return str(k).translate(SUBD)


def sup(k) -> str:
    return str(k).translate(SUPD)


def text_color(fc) -> str:
    r, g, b = fc[:3]
    return "black" if 0.299 * r + 0.587 * g + 0.114 * b > 0.55 else "white"


# ------------------------------------------------------------------ числа
def primes_upto(n: int) -> list[int]:
    sieve = np.ones(n, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    return [int(x) for x in np.nonzero(sieve)[0]]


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
    """Порядок a по модулю p (факторизация p−1, быстро)."""
    assert p > 1 and a % p != 0
    d = p - 1
    for f in factorize(p - 1):
        while d % f == 0 and pow(a, d // f, p) == 1:
            d //= f
    return d


def mult_order_bt(a: int, p: int) -> int:
    """Независимая проверка: шагаем x ← x·a mod p, пока не вернёмся в 1."""
    x, k = a % p, 1
    while x != 1:
        x = x * a % p
        k += 1
    return k


def dlog_table(p: int) -> tuple[int, dict[int, int]]:
    """T = ord_p(10) и таблица dlog: n → k, где 10^k ≡ n (mod p)."""
    T = mult_order(10, p)
    d, x = {}, 1
    for k in range(T):
        assert x not in d
        d[x] = k
        x = x * 10 % p
    assert x == 1 and len(d) == T, (p, T, len(d))
    for n, k in d.items():
        assert pow(10, k, p) == n, (p, n, k)
    return T, d


EXPECT_FULL = [7, 17, 19, 23, 29, 47, 59, 61, 97, 109, 113, 131, 149, 167, 179, 181, 193]
HEAT_P = [7, 13, 17, 19, 23, 29, 31]
EXPECT_ORD = {7: 6, 13: 6, 17: 16, 19: 18, 23: 22, 29: 28, 31: 15}


def build_data() -> dict:
    primes = primes_upto(200)
    assert len(primes) == 46 and primes[-1] == 199, len(primes)   # π(200) = 46

    # порядки всех p (кроме p = 2, 5: там 10 не обратимо)
    orders = {}
    for p in primes:
        if p in (2, 5):
            continue
        orders[p] = mult_order(10, p)
        assert mult_order_bt(10, p) == orders[p], p              # независимая проверка

    full = [p for p in primes if orders.get(p) == p - 1]
    assert full == EXPECT_FULL, full
    n_pts = len(orders)
    assert n_pts == 44
    frac46 = len(full) / len(primes)
    frac44 = len(full) / n_pts

    # строки тепловой карты
    heat = []
    for p in HEAT_P:
        T, d = dlog_table(p)
        assert T == EXPECT_ORD[p], (p, T)
        cyc = [pow(10, k, p) for k in range(T)]
        assert cyc[0] == 1 and pow(10, T - 1, p) * 10 % p == 1
        rest = [n for n in range(1, p) if n not in d]
        assert len(rest) == p - 1 - T
        heat.append(dict(p=p, T=T, dlog=d, cycle=cyc, rest=rest,
                         full=(T == p - 1)))
    h7 = next(h for h in heat if h["p"] == 7)
    h13 = next(h for h in heat if h["p"] == 13)
    assert h7["cycle"] == [1, 3, 2, 6, 4, 5], h7["cycle"]
    assert h13["cycle"] == [1, 10, 9, 12, 3, 4], h13["cycle"]
    assert h13["rest"] == [2, 5, 6, 7, 8, 11], h13["rest"]
    # второй (невидимый) цикл p = 13: 2·⟨10⟩
    rc, x = [2], 2
    while True:
        x = x * 10 % 13
        if x == 2:
            break
        rc.append(x)
    assert sorted(rc) == h13["rest"], rc

    n_full_heat = sum(1 for h in heat if h["full"])
    assert n_full_heat == 5                                   # 7, 17, 19, 23, 29

    # статистика для панели (е)
    half = [p for p in orders if orders[p] == (p - 1) // 2]
    assert len(half) == 15 and half[:3] == [3, 13, 31] and 199 in half
    small_ords = sorted((orders[p], p) for p in orders)[:8]
    assert small_ords[0] == (1, 3) and small_ords[1] == (2, 11) and small_ords[2] == (3, 37)

    return dict(primes=primes, orders=orders, full=full, heat=heat,
                n_pts=n_pts, frac46=frac46, frac44=frac44,
                half=half, small_ords=small_ords)


# ------------------------------------------------------------------ панели (а)–(г): графы Кэли
def shrink(p1, p2, d1, d2):
    p1, p2 = np.asarray(p1, float), np.asarray(p2, float)
    v = p2 - p1
    L = float(np.hypot(*v))
    u = v / L
    return p1 + u * d1, p2 - u * d2


def draw_cayley(ax, h) -> None:
    p, T, cyc, rest = h["p"], h["T"], h["cycle"], h["rest"]
    full = h["full"]
    ax.set_aspect("equal")
    ax.axis("off")

    if full:
        ax.set_xlim(-1.62, 1.62)
        ax.set_ylim(-2.10, 1.72)
        R = 1.0
        rn = 0.26 if T <= 6 else (0.17 if T <= 16 else 0.16)
    else:
        ax.set_xlim(-1.90, 1.90)
        ax.set_ylim(-2.30, 1.98)
        # VIS14-FIX (дефект 3): серые узлы отодвинуты наружу — 1.44 → 1.56
        # (кружки уменьшены), чтобы кольцо «вне ⟨10⟩» (6 из 12) не сливалось
        # с цветным циклом; подпись под графом при этом опущена (см. ниже)
        R, Rg = 1.0, 1.56
        rn, rng = 0.26, 0.14
        if T <= 6:
            rn = 0.26

    def pon(ang_deg, r):
        a = np.radians(ang_deg)
        return r * np.cos(a), r * np.sin(a)

    angs = [90.0 - 360.0 * k / T for k in range(T)]

    # стрелки цикла подгруппы: k → k+1 (умножение на 10)
    # VIS14-FIX (дефект 3): тоньше и с меньшим выгибом наружу (3.2/0.20 → 2.6/0.17)
    lw_arr = 2.6 if T <= 6 else 2.2
    for k in range(T):
        pa, pb = pon(angs[k], R), pon(angs[(k + 1) % T], R)
        pa2, pb2 = shrink(pa, pb, rn + 0.045, rn + 0.075)
        rad = 0.17 if T <= 8 else 0.12
        ax.add_patch(FancyArrowPatch(pa2, pb2, connectionstyle=f"arc3,rad={rad}",
                                     arrowstyle="-|>", mutation_scale=13 + 6 * (T <= 8),
                                     lw=lw_arr, color=C_NODE, alpha=0.92, zorder=2))

    # узлы цикла
    for k, v in enumerate(cyc):
        x, y = pon(angs[k], R)
        fc = CMAP(k / max(T - 1, 1))
        ax.add_patch(MplCircle((x, y), rn, facecolor=fc, edgecolor="white",
                               lw=1.6, zorder=4))
        ax.text(x, y, str(v), ha="center", va="center", zorder=5,
                fontsize=15 if T <= 6 else (12 if T <= 16 else 11.2),
                weight="bold", color=text_color(fc))

    # серые элементы вне ⟨10⟩ (без стрелок), в порядке второго цикла
    if not full:
        gray = []
        x = rest[0]
        seen = set()
        while x not in seen:
            seen.add(x)
            gray.append(x)
            x = x * 10 % p
        assert sorted(gray) == rest, (gray, rest)
        g_angs = [60.0 - 360.0 * i / len(gray) for i in range(len(gray))]
        for a, v in zip(g_angs, gray):
            xc, yc = pon(a, Rg)
            ax.add_patch(MplCircle((xc, yc), rng, facecolor="#f0f0f0",
                                   edgecolor="#b3b3b3", lw=1.4, zorder=4))
            ax.text(xc, yc, str(v), ha="center", va="center", zorder=5,
                    fontsize=10.5, color="#8a8a8a")

    # k-метки (степени 10) только у p = 7 и p = 13
    if p in (7, 13):
        for k in range(T):
            xk, yk = pon(angs[k], R + 0.30)
            ax.text(xk, yk, f"10{sup(k)}", ha="center", va="center",
                    fontsize=8.6, color="#4a4a4a", zorder=6)

    # заголовок и подпись панели
    if full:
        ttl = {7: "(а) p = 7: полный цикл-6 —\nвсе 6 элементов",
               17: "(в) p = 17: полный цикл-16",
               19: "(г) p = 19: полный цикл-18"}[p]
        caps = {7: ["ord₇(10) = 6 = 7 − 1 — первообразный корень;",
                    "все 6 элементов (Z/7)* — один цикл:",
                    "1 → 3 → 2 → 6 → 4 → 5 → 1"],
                17: ["ord₁₇(10) = 16 = 17 − 1 — первообразный корень:",
                     "1 → 10 → 15 → 14 → … → 8 → 12 → 1",
                     "все 16 узлов — одна орбита ×10"],
                19: ["ord₁₉(10) = 18 = 19 − 1 — первообразный корень:",
                     "1 → 10 → 5 → 12 → … → 4 → 2 → 1",
                     "все 18 узлов — одна орбита ×10"]}[p]
    else:
        ttl = "(б) p = 13: только половина —\n⟨10⟩ = {1,10,9,12,3,4}"
        caps = ["ord₁₃(10) = 6 = (13 − 1)/2 — «бедность»:",
                "жирный цикл — подгруппа ⟨10⟩ (6 из 12);",
                "2·⟨10⟩ = {2,7,5,11,6,8} — серые, стрелок нет"]
    # VIS14-FIX (дефект 1): двухстрочные заголовки (а)/(б) и кегль 13 — не задевают соседей
    ax.set_title(ttl, fontsize=13.0, pad=6)
    # VIS14-FIX (дефект 3): у (б) подпись опущена ниже отодвинутого кольца
    # серых узлов (иначе нижние серые кружки 5 и 11 задевали строки текста)
    cap_y0 = -1.24 if full else -1.63
    for i, s in enumerate(caps):
        ax.text(0.0, cap_y0 - 0.22 * i, s, ha="center", va="center",
                fontsize=10.8, color="0.2")


# ------------------------------------------------------------------ панель (д): тепловая карта
ROW_H = 1.0


def draw_heatmap(ax, heat) -> None:
    ax.set_xlim(-6.8, 40.5)
    ax.set_ylim(7.95, -1.05)          # инвертировано: строка 0 сверху
    ax.axis("off")

    for i, h in enumerate(heat):
        p, T, d = h["p"], h["T"], h["dlog"]
        for n in range(1, p):
            x0 = n - 1
            if n in d:
                fc = CMAP(d[n] / max(T - 1, 1))
                ax.add_patch(Rectangle((x0 + 0.04, i + 0.12), 0.92, 0.76,
                                       facecolor=fc, edgecolor="white", lw=0.8, zorder=3))
                ax.text(x0 + 0.50, i + 0.50, str(d[n]), ha="center", va="center",
                        fontsize=7.6, color=text_color(fc), zorder=4)
            else:
                # VIS14-FIX (дефект 4): серая клетка «вне ⟨10⟩» — уменьшена (зазор
                # до соседей), с тонкой тёмной рамкой и диагональной штриховкой
                ax.add_patch(Rectangle((x0 + 0.09, i + 0.17), 0.82, 0.66,
                                       facecolor="#e4e4e4", edgecolor="#6f6f6f",
                                       lw=1.2, hatch="////", zorder=3))
                ax.text(x0 + 0.50, i + 0.50, "–", ha="center", va="center",
                        fontsize=7.6, color="#7a7a7a", zorder=4)
        # левая подпись
        ax.text(-0.65, i + 0.62, f"p = {p}", ha="right", va="center",
                fontsize=12.5, weight="bold", color="#111111")
        ax.text(-0.65, i + 0.26, f"ord = {T}", ha="right", va="center",
                fontsize=9.5, color="0.45")
        # правая подпись (колонка)
        if h["full"]:
            ax.text(31.5, i + 0.50, f"✓ {T}/{p - 1} — полный (full reptend)",
                    ha="left", va="center", fontsize=10.8, weight="bold", color=C_FULL)
            ax.add_patch(Rectangle((-0.14, i + 0.045), (p - 1) + 0.28, 0.91,
                                   fill=False, edgecolor=C_FULL, lw=2.2, zorder=6))
        else:
            ax.text(31.5, i + 0.50, f"{T}/{p - 1} — {p - 1 - T} клеток вне ⟨10⟩",
                    ha="left", va="center", fontsize=10.8, color=C_PART)

    # градусник-легенда в пустой части строки p = 7
    grad = np.linspace(0.0, 1.0, 256).reshape(1, -1)
    ax.imshow(grad, extent=(12.0, 22.0, 0.28, 0.66), aspect="auto",
              cmap=CMAP, zorder=3, origin="lower", vmin=0.0, vmax=1.0)
    ax.text(11.8, 0.47, "цвет = dlog₁₀(n):", ha="right", va="center", fontsize=9.0)
    ax.text(12.2, 0.47, "0", ha="left", va="center", fontsize=8.0, color="white")
    ax.text(21.8, 0.47, "T − 1", ha="right", va="center", fontsize=8.0, color="black")
    ax.text(17.0, 0.10, "масштаб внутри строки: 0 … T − 1;   серое со штриховкой — n ∉ ⟨10⟩",
            ha="center", va="center", fontsize=8.6, color="0.35")

    # ось n
    for n in (1, 5, 10, 15, 20, 25, 30):
        ax.text(n - 0.5, -0.42, str(n), ha="center", va="center",
                fontsize=9.0, color="0.35")
    ax.text(-0.65, -0.42, "n =", ha="right", va="center", fontsize=10.0, color="0.35")
    ax.plot([0, 30], [-0.10, -0.10], color="0.8", lw=1.0, zorder=1)

    ax.text(-6.4, 7.55, "жирная зелёная рамка — все p − 1 клеток заполнены "
                        "(10 — первообразный корень, full reptend)",
            ha="left", va="center", fontsize=10.6, color=C_FULL)
    ax.set_title("(д) Тепловая карта dlog₁₀(n): строки p = 7, 13, 17, 19, 23, 29, 31; "
                 "столбцы n = 1…p−1", fontsize=15.5, pad=8)


# ------------------------------------------------------------------ панель (е): scatter
def draw_scatter(ax, data) -> None:
    orders = data["orders"]
    pts = [(p - 1, orders[p], p) for p in orders]
    full = [(x, y) for x, y, p in pts if y == x]
    other = [(x, y) for x, y, p in pts if y != x]

    ax.grid(True, alpha=0.30, ls=":", zorder=0)
    ax.plot([0, 210], [0, 210], ls="--", lw=1.6, color="#9ccc9c", zorder=1)
    ax.plot([0, 210], [0, 105], ls=":", lw=1.2, color="#f0b27a", zorder=1)
    ax.text(186, 214, "y = x", fontsize=11.5, color="#3d8b3d", ha="right", va="bottom")
    ax.text(205, 100, "y = (p−1)/2", fontsize=10.5, color="#c07b2a",
            ha="right", va="bottom", rotation=26)

    ax.scatter([x for x, _ in other], [y for _, y in other], s=34,
               facecolor="#7fa8d0", edgecolor="#1f4e79", lw=0.8, zorder=3,
               label="ниже диагонали: ord < p−1")
    ax.scatter([x for x, _ in full], [y for _, y in full], s=38,
               facecolor="#7dd07d", edgecolor="#1d6b1d", lw=0.9, zorder=4,
               label="диагональ: ord = p−1 (full reptend)")

    ann = [
        (3, 12, 24, "p = 3: 10 ≡ 1, ord = 1"),
        (7, 15, 32, "p = 7: ord = 6 = 7−1 (панель а)"),
        (13, 27, -5, "p = 13: ord = 6 = (p−1)/2 — «половина» (панель б)"),
        (31, 44, 22, "p = 31: ord = 15 = (p−1)/2 (панель д)"),
        (37, 66, 14, "p = 37: ord = 3 (999 = 27·37)"),
        (101, 122, 24, "p = 101: ord = 4 (10² ≡ −1)"),
        (193, 150, 206, "p = 193: ord = 192 — полный цикл"),
    ]
    for p, tx, ty, s in ann:
        ax.annotate(s, xy=(p - 1, orders[p]), xytext=(tx, ty),
                    fontsize=10.5, color="0.15",
                    arrowprops=dict(arrowstyle="->", lw=1.1, color="0.45",
                                    shrinkA=2, shrinkB=4),
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.85",
                              lw=0.7, alpha=0.92))

    # VIS14-FIX (дефект 2): блок статистики уменьшен (11 pt моно → 9.3 pt,
    # прижат к верхнему левому углу) — поле графика почти не закрывается
    nfull = len(data["full"])
    npts = data["n_pts"]
    txt = (f"p < 200: π(200) = 46 простых;  точек — {npts} (p = 2, 5 исключены: 10 ≡ 0)\n"
           f"на диагонали (ord = p−1) — {nfull}:  {nfull}/46 = {100 * data['frac46']:.2f} %  "
           f"({nfull}/{npts} = {100 * data['frac44']:.2f} % среди p ∉ {{2,5}})\n"
           f"ниже диагонали — {npts - nfull};  на y = (p−1)/2 — {len(data['half'])} точек "
           f"(3, 13, 31, … , 199)\n"
           f"константа Артина (эвристика) ≈ 0.3739")
    ax.text(0.012, 0.980, txt, transform=ax.transAxes, ha="left", va="top",
            fontsize=9.3, linespacing=1.30,
            bbox=dict(boxstyle="round,pad=0.35", fc="#f7fbff", ec="0.78",
                      alpha=0.94))

    ax.set_xlim(-8, 215)
    ax.set_ylim(-11, 222)
    ax.set_xlabel("p − 1", fontsize=12.5)
    ax.set_ylabel("ord_p(10)", fontsize=12.5)
    ax.set_xticks([0, 25, 50, 75, 100, 125, 150, 175, 200])
    ax.set_yticks([0, 25, 50, 75, 100, 125, 150, 175, 200])
    # VIS14-FIX (дефект 2): пункты легенды разнесены (labelspacing 0.5 → 1.05)
    ax.legend(loc="lower right", fontsize=10.2, framealpha=0.96,
              labelspacing=1.05, handletextpad=0.9, borderpad=0.8,
              edgecolor="0.75")
    ax.set_title("(е) ord_p(10) против p − 1 для простых p < 200: зелёные — диагональ "
                 "(full reptend), синие — ниже", fontsize=15.5, pad=8)


# ------------------------------------------------------------------ сборка
def _wrap_figtext(fig, text: str, fontsize: float, max_frac: float, **props) -> str:
    """Жёсткий перенос по словам (VIS14-FIX, дефект 1): каждая строка не шире
    max_frac ширины фигуры. Ширина измеряется фактически через renderer,
    поэтому текст гарантированно не вылезает за правый край листа."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    max_px = max_frac * fig.get_figwidth() * fig.dpi

    def width_px(s: str) -> float:
        t = fig.text(0.0, 0.0, s, fontsize=fontsize, **props)
        w = float(t.get_window_extent(renderer).width)
        t.remove()
        return w

    lines: list[str] = []
    cur = ""
    for word in text.split():
        cand = f"{cur} {word}".strip()
        if not cur or width_px(cand) <= max_px:
            cur = cand
        else:
            lines.append(cur)
            cur = word
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def _fit_figtext(fig, obj, max_frac: float = 0.955, min_size: float = 9.0) -> None:
    """Страховка: уменьшает кегль fig.text, пока он не впишется в max_frac ширины."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    max_px = max_frac * fig.get_figwidth() * fig.dpi
    while (obj.get_fontsize() > min_size
           and obj.get_window_extent(renderer).width > max_px):
        obj.set_fontsize(obj.get_fontsize() - 0.5)


def build_figure(data) -> plt.Figure:
    fig = plt.figure(figsize=(20.0, 21.0))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.00, 0.86, 1.02],
                          left=0.030, right=0.975, top=0.910, bottom=0.105,
                          hspace=0.34, wspace=0.15)
    sup = fig.suptitle("VIS14 — ГРАФЫ КЭЛИ (ℤ/p)* С ГЕНЕРАТОРОМ 10 И КАРТЫ dlog₁₀",
                       fontsize=24, weight="bold", y=0.982)
    subt = fig.text(0.5, 0.950,
                    "стрелка x → 10·x mod p; p = 7 — полный цикл-6, p = 13 — «половинный» "
                    "(6 из 12), p = 17, 19 — полные циклы 16 и 18; карта dlog₁₀(n) для "
                    "p = 7…31; ord_p(10) для простых p < 200",
                    ha="center", va="center", fontsize=13.5, color="0.25")

    for j, h in enumerate(data["heat"][:4]):
        ax = fig.add_subplot(gs[0, j])
        draw_cayley(ax, h)

    ax_h = fig.add_subplot(gs[1, :])
    draw_heatmap(ax_h, data["heat"])

    # VIS14-FIX (дефект 1): текст-мост между (д) и (е) — с переносом, без обрезки
    bridge = ("«Бедность» p = 13 наглядно: dlog₁₀ определён только на подгруппе "
              "⟨10⟩ = {1,10,9,12,3,4} — это 6 из 12 = 50 % элементов (в тепловой карте — "
              "серые клетки); у p = 31 — 15 из 30. Полные строки (p = 7, 17, 19, 23, 29) "
              "означают ord_p(10) = p − 1: 10 — первообразный корень, dlog есть у всех "
              "ненулевых вычетов (full reptend, ср. vis3_dlog7).")
    fig.text(0.030, 0.375, _wrap_figtext(fig, bridge, 12.0, 0.94, color="#0b2f52"),
             fontsize=12.0, color="#0b2f52", va="center", ha="left", linespacing=1.30)

    ax_s = fig.add_subplot(gs[2, :])
    draw_scatter(ax_s, data)

    # VIS14-FIX (дефект 1): оба нижних вывода переносятся по фактической ширине
    foot1 = ("Орбита ×10 замкнута: у полных циклов (p = 7, 17, 19) обход круга посещает "
             "все p − 1 элементов — ребро (k → k+1) есть умножение на 10; у p = 13 цикл "
             "⟨10⟩ — лишь половина группы, остальные элементы (2·⟨10⟩) серые и не связаны "
             "стрелками.")
    foot2 = ("Full reptend среди p < 200: 17 из 46 (36.96 %); среди p ∉ {2,5}: 17/44 (38.64 %) — "
             "рядом с константой Артина ≈ 0.3739. Контроль: ord₁₃(10) = 6, ord₃₁(10) = 15 "
             "(ровно (p−1)/2); ord₃(10) = 1, ord₃₇(10) = 3 (999 = 27·37); все числа — "
             "ассерты прогона vis14_cayley.py.")
    f1 = fig.text(0.030, 0.072, _wrap_figtext(fig, foot1, 11.0, 0.94, color="0.30"),
                  fontsize=11.0, color="0.30", va="top", ha="left", linespacing=1.30)
    f2 = fig.text(0.030, 0.040, _wrap_figtext(fig, foot2, 11.0, 0.94, color="0.30"),
                  fontsize=11.0, color="0.30", va="top", ha="left", linespacing=1.30)

    # страховка от обрезки: суптайтл/подзаголовок/выводы вписываются в поля листа
    for t in (sup, subt, f1, f2):
        _fit_figtext(fig, t)
    return fig


# ------------------------------------------------------------------ meta
def write_meta(data, png: Path, px: tuple[int, int]) -> Path:
    L: list[str] = []
    A = L.append
    A("VIS14_META — числа к листу «ГРАФЫ КЭЛИ (Z/p)*, ГЕНЕРАТОР 10, dlog_10» (VIS14)")
    A(f"генератор: ath/research/vis14_cayley.py | python {sys.version.split()[0]} | "
      f"numpy {np.__version__} | matplotlib {matplotlib.__version__}")
    A(f"прогон: {time.strftime('%Y-%m-%d %H:%M:%S')} | dpi = 150")
    try:
        rel = png.relative_to(HERE.parent.parent)
    except ValueError:
        rel = png
    A(f"PNG: {rel} — {px[0]}×{px[1]} px, {png.stat().st_size} bytes")
    A("отчёт: ath/research/vis14_report.md; все числа — из прогона (ассерты в скрипте)")
    A("")
    A("=" * 78)
    A("[А-Г] ГРАФЫ КЭЛИ: x → 10·x mod p")
    A("=" * 78)
    for h in data["heat"][:4]:
        p, T = h["p"], h["T"]
        cyc = " → ".join(str(v) for v in h["cycle"]) + " → 1"
        A(f"  p = {p:2d}: ord = {T:2d} ({'полный цикл' if h['full'] else 'подгруппа (p−1)/2'})")
        A(f"      цикл: {cyc}")
        if not h["full"]:
            A(f"      вне ⟨10⟩ (серые, без стрелок): {h['rest']}")
    A("")
    A("=" * 78)
    A("[Д] ТЕПЛОВАЯ КАРТА dlog_10(n), n = 1…p−1 (серое = n вне ⟨10⟩)")
    A("=" * 78)
    for h in data["heat"]:
        p, T, d = h["p"], h["T"], h["dlog"]
        row = " ".join(f"{n}:{d[n]}" if n in d else f"{n}:–" for n in range(1, p))
        A(f"  p = {p:2d} (ord = {T:2d}, заполнено {T}/{p - 1}"
          f"{' — ПОЛНЫЙ (full reptend)' if h['full'] else ''}):")
        A(f"    dlog: {row}")
    A("")
    A("=" * 78)
    A("[Е] ord_p(10) ДЛЯ ПРОСТЫХ p < 200 (π(200) = 46; p = 2, 5 исключены)")
    A("=" * 78)
    orders = data["orders"]
    for p in data["primes"]:
        if p in (2, 5):
            A(f"  p = {p:3d}: —   (10 ≡ 0 mod p, 10 не обратимо)")
            continue
        T = orders[p]
        tag = "полный (full reptend)" if T == p - 1 else f"ord = {T}"
        A(f"  p = {p:3d}: ord = {T:3d}   (p−1 = {p - 1:3d}; {tag})")
    A("")
    A(f"  full reptend p < 200 ({len(data['full'])} шт.): {data['full']}")
    A(f"  доля: {len(data['full'])}/46 = {100 * data['frac46']:.2f} %  |  "
      f"{len(data['full'])}/44 = {100 * data['frac44']:.2f} % среди p ∉ {{2,5}}")
    A(f"  на y = (p−1)/2 ({len(data['half'])} шт.): {data['half']}")
    A(f"  минимальные порядки (ord, p): {data['small_ords']}")
    A("")
    A("=" * 78)
    A("[ПРОВЕРКИ]")
    A("=" * 78)
    A("  π(200) = 46 — ок; full reptend список == OEIS A001913 (17 шт. до 200) — ок")
    A("  порядки посчитаны факторизацией p−1 и ПЕРЕПРОВЕРЕНЫ шагами x ← 10x mod p — ок")
    A("  10^dlog(n) ≡ n (mod p) для всех клеток всех строк — ок")
    A("  p = 13: ⟨10⟩ = {1,10,9,12,3,4}; 2·⟨10⟩ = {2,7,5,11,6,8} (серые) — ок")
    A("  p = 7: цикл 1 → 3 → 2 → 6 → 4 → 5 → 1 — ок")
    A("  ord_31(10) = 15 = (31−1)/2; ord_37(10) = 3 (999 = 27·37); ord_3(10) = 1 — ок")
    path = OUTDIR / "vis14_meta.txt"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[meta] {path} ({path.stat().st_size} bytes)")
    return path


# ------------------------------------------------------------------ main
def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS14 ->", OUTDIR)
    print("python", sys.version.split()[0], "| numpy", np.__version__,
          "| matplotlib", matplotlib.__version__)
    print("=" * 78)

    data = build_data()
    print(f"[data] π(200) = {len(data['primes'])}; точек = {data['n_pts']}; "
          f"full reptend = {len(data['full'])} ({100 * data['frac46']:.2f} % / 46, "
          f"{100 * data['frac44']:.2f} % / 44)")
    print("[data] full reptend p < 200:", data["full"])
    print("[data] half-order (ord = (p−1)/2):", data["half"])
    print("[data] min ords (ord, p):", data["small_ords"])
    for h in data["heat"]:
        print(f"[heat] p = {h['p']:2d}: ord = {h['T']:2d}, заполнено {h['T']}/{h['p'] - 1}"
              f"{' (полный)' if h['full'] else ''}; цикл: "
              f"{' → '.join(map(str, h['cycle']))}"
              f"{'' if h['full'] else ';  вне ⟨10⟩: ' + str(h['rest'])}")

    fig = build_figure(data)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    png = OUTDIR / "vis14_cayley.png"
    fig.savefig(png, dpi=150)
    px = tuple(int(round(v)) for v in fig.get_size_inches() * 150)
    plt.close(fig)
    print(f"[save] {png.name}: {png.stat().st_size} bytes, {px[0]}×{px[1]} px")
    write_meta(data, png, px)

    # сводная таблица p → ord для stdout (для отчёта)
    print("-" * 78)
    print("p → ord_p(10) для p < 200:")
    chunks = []
    for p in data["primes"]:
        if p in (2, 5):
            chunks.append(f"{p}:—")
        else:
            T = data["orders"][p]
            chunks.append(f"{p}:{T}{'*' if T == p - 1 else ''}")
    for i in range(0, len(chunks), 12):
        print("   " + "  ".join(f"{c:>7}" for c in chunks[i:i + 12]))
    print("   (* — full reptend: ord = p−1)")
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
