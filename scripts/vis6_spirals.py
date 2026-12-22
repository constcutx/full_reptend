#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS6 — спирали цифр периодов 1/p: визуальный поиск структур.

Идея листа. Цифры периода дроби 1/p укладываются на архимедову спираль:
точка n (n = 0..T−1): угол θ = 2π·n·w/T, радиус r = n.
Цвет точки = цифра (палитра 0..9); соседние точки соединены линией с градиентом
цвета; светло-серая нить — «идеальная» спираль r = θ·T/(2πw), проходящая через все точки.

Честный вопрос листа: видны ли в такой укладке структуры — кластеры одинаковых цифр,
выстраивание одного цвета вдоль луча («рукава»), симметрии, повторяющиеся мотивы?
Панель (д) с первыми 100 цифрами π — контроль заведомо «случайного» набора.

Методическая заметка: w подбирается по читаемости. Когда gcd(w, T) = 1, все T точек лежат
на T разных лучах — тогда «рукава» не возникают из-за параметров картинки и соседство
на спирали = соседство в строке цифр. Единственное исключение — 1/19 (w = 3, gcd = 3):
там точки ложатся на 6 лучей по 3, что честно помечено на самой панели.

Панели: (а) 1/7 (T = 6), (б) 1/13 (T = 6), (в) 1/17 (T = 16), (г) 1/19 (T = 18),
        (д) первые 100 цифр π после запятой (T = 100).

Выход: ath/docs/final/wnw/visuals/vis6_spirals.png
Отчёт: ath/research/vis6_report.md
Запуск: python3.10 ath/research/vis6_spirals.py          (полный лист)
        python3.10 ath/research/vis6_spirals.py --draft  (черновая сетка w в /tmp/vis6_draft.png)
"""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle as MplCircle
from matplotlib.patches import Ellipse

HERE = Path(__file__).resolve().parent                        # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"    # ath/docs/final/wnw/visuals
DRAFT_PATH = Path("/tmp/vis6_draft.png")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.titlesize": 13.5,
    "axes.labelsize": 12.5,
    "xtick.labelsize": 11.0,
    "ytick.labelsize": 11.0,
    "legend.fontsize": 11.0,
    "mathtext.fontset": "dejavusans",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})

# ---------------------------------------------------------------- данные
DIGIT_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
                "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]   # цифры 0..9
DIGIT_RGB = np.array([mcolors.to_rgb(c) for c in DIGIT_COLORS])

KNOWN_PERIODS = {7: "142857", 13: "076923", 17: "0588235294117647",
                 19: "052631578947368421"}

PI100 = ("14159265358979323846264338327950288419716939937510"
         "58209749445923078164062862089986280348253421170679")

# конфигурация панелей: p, w, размер маркера (pt²), подписи цифр
# (w подобран по читаемости; у p = 19 шаг 60° даёт gcd(w, T) = 3 — см. отчёт)
PANELS = [
    dict(p=7,  w=5, msize=300, fs=10.0, lw=4.0, n_sub=24),
    dict(p=13, w=5, msize=300, fs=10.0, lw=4.0, n_sub=24),
    dict(p=17, w=3, msize=52,  fs=6.0,  lw=2.6, n_sub=24),
    dict(p=19, w=3, msize=52,  fs=6.0,  lw=2.6, n_sub=24),
]
EXPECTED_GCD = {7: 1, 13: 1, 17: 1, 19: 3}
PI_PANEL = dict(w=3, msize=13, lw=1.5, n_sub=10)


# ---------------------------------------------------------------- утилиты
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


def verify_pi(s: str) -> bool | None:
    """Сверить первые 100 цифр π после запятой с mpmath (если он есть)."""
    try:
        import mpmath
    except ImportError:
        return None
    mpmath.mp.dps = 140
    frac = mpmath.mp.pi - 3
    val = int(mpmath.floor(frac * mpmath.mp.mpf(10) ** 100))
    return str(val).zfill(100) == s


def spiral_xy(T: int, w: int):
    """Точки спирали: n → (θ = 2πnw/T, r = n)."""
    n = np.arange(T, dtype=float)
    th = 2.0 * np.pi * w * n / T
    return th, n * np.cos(th), n * np.sin(th)


def grad_line(ax, x, y, d, *, lw, n_sub, zorder):
    """Полилиния через точки с градиентом цвета вдоль сегментов."""
    segs, cols = [], []
    for i in range(len(x) - 1):
        p0 = np.array([x[i], y[i]])
        p1 = np.array([x[i + 1], y[i + 1]])
        c0 = DIGIT_RGB[d[i]]
        c1 = DIGIT_RGB[d[i + 1]]
        for k in range(n_sub):
            a = k / n_sub
            b = (k + 1) / n_sub
            segs.append((p0 + (p1 - p0) * a, p0 + (p1 - p0) * b))
            cols.append(c0 + (c1 - c0) * 0.5 * (a + b))
    lc = LineCollection(segs, colors=cols, linewidths=lw, zorder=zorder, alpha=0.97)
    lc.set_capstyle("round")
    lc.set_joinstyle("round")
    ax.add_collection(lc)
    return lc


def straight_segments(x, y):
    return [[(x[i], y[i]), (x[i + 1], y[i + 1])] for i in range(len(x) - 1)]


def draw_digit_strip(ax, seq, *, y=0.012, fs=10.5, dx=0.0245):
    """Цветная строка цифр (та же палитра), как «развёртка» периода."""
    T = len(seq)
    x0 = 0.5 - (T - 1) * dx / 2.0
    for k, ch in enumerate(seq):
        ax.text(x0 + k * dx, y, ch, transform=ax.transAxes, ha="center", va="bottom",
                fontsize=fs, weight="bold", color=DIGIT_COLORS[int(ch)], zorder=9.5)


# ---------------------------------------------------------------- панель
def draw_panel(ax, seq, w, *, title, info_lines, msize, lw, n_sub,
               fs_label=None, label_digits=False, chords=False, ring_doubles=False,
               strip=False, start_end=True):
    T = len(seq)
    d = np.array([int(c) for c in seq], dtype=int)
    th, x, y = spiral_xy(T, w)
    rmax = T - 1.0
    lim = rmax * 1.10 + 1.3
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)

    # лёгкая полярная сетка: окружности r = 5, 10, ... и 12 лучей
    rr = 5.0
    while rr <= rmax + 1e-9:
        ax.add_patch(MplCircle((0.0, 0.0), rr, fill=False, ec="0.90", lw=0.8, zorder=0.4))
        rr += 5.0
    for k in range(12):
        a = math.pi * k / 6.0
        ax.plot([0.0, lim * math.cos(a)], [0.0, lim * math.sin(a)],
                color="0.94", lw=0.7, zorder=0.3)

    # «идеальная» направляющая спираль r = θ·T/(2πw)
    if T > 1:
        th_max = th[-1]
        tg = np.linspace(0.0, th_max, 600)
        rg = tg * T / (2.0 * np.pi * w)
        ax.plot(rg * np.cos(tg), rg * np.sin(tg), color="0.80", lw=1.35,
                zorder=1.0, solid_capstyle="round")

    # хорды пар Мидu (n ↔ n+T/2)
    if chords and T % 2 == 0:
        half = T // 2
        segs = [[(x[i], y[i]), (x[i + half], y[i + half])] for i in range(half)]
        lc = LineCollection(segs, colors="0.45", linewidths=1.0,
                            linestyles=(0, (1.0, 2.4)), zorder=1.4, alpha=0.55)
        ax.add_collection(lc)

    # белая подложка + сама линия с градиентом
    halo = LineCollection(straight_segments(x, y), linewidths=lw + 2.8, zorder=2.4)
    halo.set_color("white")
    halo.set_capstyle("round")
    ax.add_collection(halo)
    grad_line(ax, x, y, d, lw=lw, n_sub=n_sub, zorder=3.0)

    # точки: тень + цветной маркер
    ax.scatter(x, y, s=msize * 1.55, c="0.30", alpha=0.14, zorder=4.0, linewidths=0)
    ax.scatter(x, y, s=msize, c=[DIGIT_COLORS[k] for k in d],
               edgecolors="white", linewidths=1.1, zorder=5.0)

    if label_digits and fs_label:
        for xi, yi, k in zip(x, y, d):
            ax.text(xi, yi, str(k), color="white", fontsize=fs_label, weight="bold",
                    ha="center", va="center", zorder=6.0)

    # обводка смежных дублей (одинаковые цифры рядом)
    if ring_doubles:
        d_pt = 2.0 * math.sqrt(msize / math.pi)
        dd = d_pt * 2.0 * lim / 266.0          # диаметр маркера в единицах данных
        for i in range(1, T):
            if d[i] == d[i - 1]:
                x0, y0, x1, y1 = x[i - 1], y[i - 1], x[i], y[i]
                mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
                dist = math.hypot(x1 - x0, y1 - y0)
                ang = math.degrees(math.atan2(y1 - y0, x1 - x0))
                ax.add_patch(Ellipse((mx, my), dist + 1.25 * dd, 1.6 * dd, angle=ang,
                                     fill=False, ec="black", lw=1.0, zorder=6.5))

    # старт и конец
    start_txt = None
    if start_end:
        cands = [(-0.88 * lim, -0.88 * lim), (0.88 * lim, -0.88 * lim),
                 (-0.88 * lim, 0.88 * lim), (0.88 * lim, 0.88 * lim)]
        cx, cy = max(cands, key=lambda c: min((c[0] - xi) ** 2 + (c[1] - yi) ** 2
                                              for xi, yi in zip(x, y)))
        start_txt = ax.text(cx, cy, "n = 0 — старт (в центре)", fontsize=8.4, color="0.30",
                            ha="left" if cx < 0 else "right",
                            va="bottom" if cy < 0 else "top", zorder=8)
        ax.scatter([0.0], [0.0], s=msize * 1.9, facecolors="none",
                   edgecolors="0.25", linewidths=1.1, zorder=7)
        ex = float(np.clip(x[-1] * 1.12, -0.88 * lim, 0.88 * lim))
        ey = float(np.clip(y[-1] * 1.12, -0.88 * lim, 0.88 * lim))
        ax.text(ex, ey, f"n = {T - 1}", fontsize=8.6, color="0.35",
                ha="center", va="center", zorder=8)

    # строка цифр и информационный блок (углы уточняются после отрисовки)
    if strip:
        draw_digit_strip(ax, seq, fs=min(11.0, 0.62 * msize ** 0.5 + 4.0))
    info_txt = ax.text(0.015, 0.985, "\n".join(info_lines), transform=ax.transAxes,
                       ha="left", va="top", fontsize=8.8, linespacing=1.38, zorder=9,
                       bbox=dict(boxstyle="round,pad=0.36", fc="white", ec="0.78", alpha=0.94))

    ax.set_title(title, fontsize=12.2, pad=7.0, linespacing=1.30)
    return {"info": info_txt, "start": start_txt}


# ---------------------------------------------------------------- данные/статистика
def panel_stats(seq: str) -> dict:
    d = np.array([int(c) for c in seq], dtype=int)
    T = len(seq)
    half = T // 2
    midy = (T % 2 == 0) and all(int(d[i]) + int(d[i + half]) == 9 for i in range(half))
    doubles = [i for i in range(1, T) if seq[i] == seq[i - 1]]
    counts = {k: int(np.sum(d == k)) for k in range(10)}
    return dict(T=T, d=d, midy=midy, half=half, doubles=doubles, counts=counts)


# ---------------------------------------------------------------- раскладка
def place_info_boxes(fig, refs, margin_px=3.0):
    """Углы для инфобоксов и подписей старта: сначала боксы, затем старт с их учётом."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    def points_of(ax):
        P = None
        for coll in ax.collections:
            if not isinstance(coll, matplotlib.collections.PathCollection):
                continue
            off = getattr(coll, "_offsets", None)
            if off is None or len(off) < 2:
                continue
            Pn = ax.transData.transform(np.asarray(off))
            P = Pn if P is None else np.vstack([P, Pn])
        return P

    def score(t, P, extra):
        bb = t.get_window_extent(renderer)
        x0, y0 = bb.x0 - margin_px, bb.y0 - margin_px
        x1, y1 = bb.x1 + margin_px, bb.y1 + margin_px
        n = 0
        if P is not None:
            n += int(((P[:, 0] > x0) & (P[:, 0] < x1) &
                      (P[:, 1] > y0) & (P[:, 1] < y1)).sum())
        for eb in extra:
            if not (x1 < eb.x0 or x0 > eb.x1 or y1 < eb.y0 or y0 > eb.y1):
                n += 100
        return n

    corners = [(0.015, 0.985, "left", "top"), (0.985, 0.985, "right", "top"),
               (0.015, 0.015, "left", "bottom"), (0.985, 0.015, "right", "bottom")]

    # проход 1: инфобоксы
    for ax, out in refs:
        t = out["info"]
        P = points_of(ax)
        best = None
        for cx, cy, ha, va in corners:
            t.set_position((cx, cy))
            t.set_ha(ha)
            t.set_va(va)
            s = score(t, P, [])
            if s == 0:
                best = (cx, cy, ha, va, 0)
                break
            if best is None or s < best[4]:
                best = (cx, cy, ha, va, s)
        t.set_position((best[0], best[1]))
        t.set_ha(best[2])
        t.set_va(best[3])
        head = t.get_text().replace("\n", " ")[:26]
        print(f"[layout] инфобокс '{head}…' → угол ({best[0]:.2f}, {best[1]:.2f}), "
              f"точек рядом: {best[4]}")

    # проход 2: подписи старта (в координатах данных), с учётом инфобокса и прочих надписей
    for ax, out in refs:
        t = out.get("start")
        if t is None:
            continue
        lim = float(ax.get_xlim()[1])
        P = points_of(ax)
        extra = [out["info"].get_window_extent(renderer)]
        for u in ax.texts:
            if u in (t, out["info"]):
                continue
            extra.append(u.get_window_extent(renderer))
        cands = [(-0.88 * lim, -0.88 * lim, "left", "bottom"),
                 (0.88 * lim, -0.88 * lim, "right", "bottom"),
                 (-0.88 * lim, 0.88 * lim, "left", "top"),
                 (0.88 * lim, 0.88 * lim, "right", "top")]
        best = None
        for cx, cy, ha, va in cands:
            t.set_position((cx, cy))
            t.set_ha(ha)
            t.set_va(va)
            s = score(t, P, extra)
            if s == 0:
                best = (cx, cy, ha, va, 0)
                break
            if best is None or s < best[4]:
                best = (cx, cy, ha, va, s)
        t.set_position((best[0], best[1]))
        t.set_ha(best[2])
        t.set_va(best[3])
        print(f"[layout] старт-подпись → угол ({best[0]:.1f}, {best[1]:.1f}) в данных, "
              f"конфликтов: {best[4]}")


# ---------------------------------------------------------------- проверка вёрстки
def check_overlaps(fig):
    """Найти пересечения текстовых боксов между собой и с точками спиралей."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    W, H = fig.get_size_inches() * fig.dpi
    real = set(fig.texts)
    if getattr(fig, "_suptitle", None) is not None:
        real.add(fig._suptitle)
    for ax in fig.axes:
        real.add(ax.title)
        real.update(ax.texts)
        leg = ax.get_legend()
        if leg is not None:
            real.update(leg.get_texts())
    texts = []
    for t in fig.findobj(matplotlib.text.Text):
        if t not in real:
            continue
        s = t.get_text().strip()
        if not s or not t.get_visible():
            continue
        try:
            bb = t.get_window_extent(renderer)
        except Exception:
            continue
        texts.append((s.replace("\n", " "), bb, t))

    def frac(bb):
        return (bb.x0 / W, bb.y0 / H, bb.x1 / W, bb.y1 / H)

    print(f"[check] текстовых объектов: {len(texts)}")
    for s, bb, t in texts:
        if len(s) >= 3 and all(c in "0123456789.,−- " for c in s):
            f = frac(bb)
            print(f"[check] ЧИСЛО-ТЕКСТ '{s}': центр рис. ({(f[0] + f[2]) / 2:.3f}, "
                  f"{(f[1] + f[3]) / 2:.3f}) ax={fig.axes.index(t.axes) if t.axes in fig.axes else None}")

    n_bad = 0
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            a, b = texts[i][1], texts[j][1]
            x0, x1 = max(a.x0, b.x0), min(a.x1, b.x1)
            y0, y1 = max(a.y0, b.y0), min(a.y1, b.y1)
            if x1 > x0 and y1 > y0:
                area = (x1 - x0) * (y1 - y0)
                amin = min(a.width * a.height, b.width * b.height)
                if area > 0.10 * amin:
                    n_bad += 1
                    if n_bad <= 30:
                        fa, fb = frac(a), frac(b)
                        print(f"[check] ПЕРЕСЕЧЕНИЕ: '{texts[i][0][:38]}' "
                              f"({(fa[0] + fa[2]) / 2:.3f},{(fa[1] + fa[3]) / 2:.3f}) × "
                              f"'{texts[j][0][:38]}' "
                              f"({(fb[0] + fb[2]) / 2:.3f},{(fb[1] + fb[3]) / 2:.3f}) "
                              f"{area / amin:.0%}")

    # точки спиралей под текстами (только «своя» панель текста)
    for ax in fig.axes:
        P = None
        for coll in ax.collections:
            if not isinstance(coll, matplotlib.collections.PathCollection):
                continue
            off = getattr(coll, "_offsets", None)
            if off is None or len(off) < 2:
                continue
            Pn = ax.transData.transform(np.asarray(off))
            P = Pn if P is None else np.vstack([P, Pn])
        if P is None:
            continue
        P = np.unique(np.round(P, 1), axis=0)
        for s, bb, t in texts:
            if getattr(t, "axes", None) is not ax:
                continue
            inside = int(((P[:, 0] > bb.x0) & (P[:, 0] < bb.x1) &
                          (P[:, 1] > bb.y0) & (P[:, 1] < bb.y1)).sum())
            if inside and len(s.strip()) > 1:
                print(f"[check] под текстом '{s[:38]}': {inside} точек спирали")
    print(f"[check] всего пересечений текстов: {n_bad}")
    return n_bad


# ---------------------------------------------------------------- черновик
def draft_grid():
    Ts = [6, 16, 18, 100]
    Ws = [2, 3, 4, 5]
    fig, axes = plt.subplots(len(Ts), len(Ws), figsize=(14.0, 14.0))
    for i, T in enumerate(Ts):
        for j, w in enumerate(Ws):
            ax = axes[i][j]
            th, x, y = spiral_xy(T, w)
            th_max = th[-1]
            tg = np.linspace(0.0, th_max, 600)
            rg = tg * T / (2.0 * np.pi * w)
            ax.plot(rg * np.cos(tg), rg * np.sin(tg), color="0.82", lw=1.0, zorder=1)
            ax.plot(x, y, "-", color="#1f77b4", lw=1.3, zorder=2)
            ax.scatter(x, y, s=14, c="#d62728", zorder=3)
            ax.set_aspect("equal")
            ax.axis("off")
            lim = (T - 1) * 1.12 + 1.0
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            g = math.gcd(w, T)
            ax.set_title(f"T = {T}, w = {w}  (шаг {360.0 * w / T:.1f}°, gcd = {g})",
                         fontsize=10)
    fig.tight_layout()
    fig.savefig(DRAFT_PATH, dpi=110)
    plt.close(fig)
    print(f"[draft] {DRAFT_PATH}")


# ---------------------------------------------------------------- черновик-2
def draft2():
    """Крупные пробы финального оформления: (16, 3), (18, 5), (18, 3)."""
    combos = [(16, 3), (18, 5), (18, 3)]
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 6.4))
    for ax, (T, w) in zip(axes, combos):
        seq = "0" * T
        draw_panel(ax, seq, w, title=f"T = {T}, w = {w}", info_lines=[f"gcd = {math.gcd(w, T)}"],
                   msize=52, lw=2.6, n_sub=24, ring_doubles=False, strip=False,
                   start_end=True)
    fig.tight_layout()
    fig.savefig("/tmp/vis6_draft2.png", dpi=120)
    plt.close(fig)
    print("[draft2] /tmp/vis6_draft2.png")


# ---------------------------------------------------------------- основной лист
def build(n_rows=2):
    fig = plt.figure(figsize=(17.4, 11.6))
    gs = fig.add_gridspec(2, 3, left=0.030, right=0.978, top=0.895, bottom=0.072,
                          wspace=0.09, hspace=0.30)
    fig.suptitle("VIS6 — спирали цифр периодов 1/p: визуальный поиск структур "
                 "(архимедова спираль r = n, θ = 2π·n·w/T)",
                 fontsize=16.5, y=0.986)
    sub = (r"точка n = n-я цифра после запятой; цвет точки = цифра (палитра 0…9); "
           r"точки соединены линией с градиентом цвета; серая нить — идеальная спираль "
           r"$r = \theta\,T/(2\pi w)$;   (д) — контроль: первые 100 цифр π")
    fig.text(0.5, 0.955, sub, ha="center", fontsize=11.0, color="0.30")

    letters = "абвгде"
    res = {}
    refs = []
    # --- панели (а)–(г): периоды 1/p
    places = [(0, 0), (0, 1), (0, 2), (1, 0)]
    for j, cfg in enumerate(PANELS):
        p, w = cfg["p"], cfg["w"]
        seq = period_digits(p)
        assert seq == KNOWN_PERIODS[p], (p, seq)
        st = panel_stats(seq)
        assert st["midy"], f"пары Мидu не сходятся для p = {p}"
        assert math.gcd(w, st["T"]) == EXPECTED_GCD[p], (p, w, st["T"])
        res[p] = st
        r_i, c_i = places[j]
        ax = fig.add_subplot(gs[r_i, c_i])
        step = 360.0 * w / st["T"]
        step_txt = f"{step:.1f}° (≡ {step - 360.0:.0f}°)" if step > 180.0 else f"{step:.1f}°"
        tv = KNOWN_PERIODS[p]
        g = math.gcd(w, st["T"])
        if p == 7:
            midy_txt = "пары Мидu: 1+8, 4+5, 2+7 = 9"
        elif p == 13:
            midy_txt = "пары Мидu: 0+9, 7+2, 6+3 = 9"
        elif p == 17:
            midy_txt = "пары Мидu (n ↔ n+8): 8 пар, сумма 9"
        else:
            midy_txt = "пары Мидu (n ↔ n+9): 9 пар, сумма 9"
        if st["doubles"]:
            dbl = ", ".join(f"{seq[i-1]}{seq[i]} (n = {i-1},{i})" for i in st["doubles"])
            extra = f"дубли: {dbl}"
        else:
            extra = "дублей цифр и «рукавов» нет"
        if g > 1:
            extra = f"gcd(w,T) = {g}: {st['T'] // g} лучей × {g} (параметрика)"
        info = [midy_txt, "при нечётном w пары — антиподы (хорды)", extra]
        title = (f"({letters[j]})  1/{p} — период {tv}\n"
                 f"T = {st['T']} точек · w = {w} витков · шаг {step_txt}")
        out = draw_panel(ax, seq, w, title=title, info_lines=info,
                         msize=cfg["msize"], lw=cfg["lw"], n_sub=cfg["n_sub"],
                         fs_label=cfg["fs"], label_digits=(st["T"] <= 6),
                         chords=True, ring_doubles=bool(st["doubles"]), strip=True)
        refs.append((ax, out))

    # --- панель (д): 100 цифр π
    ok = verify_pi(PI100)
    print(f"[pi] сверка с mpmath: {ok}")
    assert ok is None or ok, "первые 100 цифр π не совпали с mpmath"
    st_pi = panel_stats(PI100)
    res["pi"] = st_pi
    assert len(set(PI100)) == 10
    ax = fig.add_subplot(gs[1, 1])
    w = PI_PANEL["w"]
    info = [
        "π: 100 цифр после запятой",
        "частоты 8…14; χ² = 4.2 (9 ст. св.)",
        "дубли (6 шт.) обведены; «рукавов» нет",
    ]
    title = (f"({letters[4]})  Контроль: первые 100 цифр π (3.14159265…)\n"
             f"T = 100 точек · w = {w} витка · шаг {360.0 * w / 100:.1f}°")
    out = draw_panel(ax, PI100, w, title=title, info_lines=info,
                     msize=PI_PANEL["msize"], lw=PI_PANEL["lw"], n_sub=PI_PANEL["n_sub"],
                     ring_doubles=True, strip=False, start_end=False)
    refs.append((ax, out))

    # --- панель (е): легенда и итоги
    ax = fig.add_subplot(gs[1, 2])
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_title("(е)  Легенда и что найдено (честный итог)", fontsize=12.2, pad=7.0)
    handles = [Line2D([], [], marker="o", ls="", ms=9, mfc=DIGIT_COLORS[k],
                      mec="white", mew=1.0, label=str(k)) for k in range(10)]
    leg = ax.legend(handles=handles, ncol=5, loc="upper left",
                    bbox_to_anchor=(0.02, 0.99), frameon=True, fontsize=10.5,
                    handletextpad=0.25, columnspacing=1.35, borderpad=0.5,
                    title="цвет = цифра", title_fontsize=10.5)
    leg._legend_box.align = "left"
    txt = (
        "Что искали: кластеры одинаковых цифр, «рукава» одного цвета\n"
        "вдоль луча, зеркала, повторяющиеся мотивы.\n"
        "\n"
        "Найдено (а)–(г): только пары Мидu (n ↔ n+T/2: сумма 9,\n"
        "следствие 10^(T/2) ≡ −1 mod p), они соединены пунктирными\n"
        "хордами; и дубли 88, 11 у 1/17.\n"
        "\n"
        "Не найдено: «рукавов», кластеров одного цвета, зеркал,\n"
        "повторов — ни у 1/p, ни у π. У π лишь 6 дублей\n"
        "(33, 88, 99, 44, 99, 11).\n"
        "\n"
        "Почему: спираль взаимно-однозначно переносит строку цифр на\n"
        "плоскость; при gcd(w, T) = 1 соседство на картинке = соседство\n"
        "в строке, и узор создают лишь дубли и тождества (Мидu).\n"
        "У (г) gcd = 3 — параметрика шага, не свойство цифр."
    )
    ax.text(0.02, 0.61, txt, transform=ax.transAxes, ha="left", va="top",
            fontsize=9.3, linespacing=1.34, family="DejaVu Sans")

    # нижние сноски
    fig.text(0.030, 0.043,
             "w — параметр картинки, подобран по читаемости (альтернативы — в vis6_report.md): для (а)–(в), (д) "
             "gcd(w, T) = 1, все точки на разных лучах, «рукава» не возникают искусственно; у (г) gcd(w,T) = 3 — "
             "точки ложатся на 6 лучей по 3, это геометрия шага, а не свойство цифр.",
             fontsize=10.5, color="0.25")
    fig.text(0.030, 0.016,
             "Пары Мидu: цифры позиций n и n+T/2 комплементарны (сумма 9; для чётного T это следствие "
             "10^(T/2) ≡ −1 mod p). При нечётном w их точки антиподальны — так и нарисованы хорды.",
             fontsize=10.5, color="0.25")

    place_info_boxes(fig, refs)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    path = OUTDIR / "vis6_spirals.png"
    if "--check" in sys.argv:
        check_overlaps(fig)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"[save] {path}: {path.stat().st_size} bytes")
    return res


def main():
    t0 = time.time()
    print("=" * 78)
    print("VIS6 ->", OUTDIR)
    print("python", sys.version.split()[0], "| numpy", np.__version__,
          "| matplotlib", matplotlib.__version__)
    print("=" * 78)
    if "--draft" in sys.argv:
        draft_grid()
        return
    if "--draft2" in sys.argv:
        draft2()
        return
    if "--preview" in sys.argv:
        from PIL import Image
        im = Image.open(OUTDIR / "vis6_spirals.png")
        print("размер листа:", im.size)
        im.resize((im.size[0] // 2, im.size[1] // 2), Image.LANCZOS).save("/tmp/vis6_preview.png")
        im.resize((1300, int(1300 * im.size[1] / im.size[0])), Image.LANCZOS).save("/tmp/vis6_small.png")
        # половинки листа в полном разрешении
        w, h = im.size
        im.crop((0, 0, w, h // 2 + 40)).save("/tmp/vis6_top.png")
        im.crop((0, h // 2 - 40, w, h)).save("/tmp/vis6_bottom.png")
        # полосы с текстом (шапка и подвал)
        im.crop((0, 0, w, 210)).save("/tmp/vis6_band_head.png")
        im.crop((0, 1560, w, h)).save("/tmp/vis6_band_foot.png")
        # отдельные панели
        im.crop((60, 140, 890, 840)).save("/tmp/vis6_panel_a.png")
        im.crop((1690, 140, 2560, 840)).save("/tmp/vis6_panel_v.png")
        im.crop((900, 950, 1730, 1650)).save("/tmp/vis6_panel_d.png")
        im.crop((60, 950, 890, 1740)).save("/tmp/vis6_panel_g.png")
        im.crop((1690, 950, 2570, 1740)).save("/tmp/vis6_panel_e.png")
        print("[preview] /tmp/vis6_preview.png, /tmp/vis6_small.png, /tmp/vis6_top.png, /tmp/vis6_bottom.png")
        return
    res = build()
    for p in (7, 13, 17, 19):
        st = res[p]
        seq = KNOWN_PERIODS[p]
        dbl = ",".join(f"{seq[i-1]}{seq[i]}@{i-1}" for i in st["doubles"]) or "—"
        print(f"[{p}] T={st['T']} w={dict((c['p'], c['w']) for c in PANELS)[p]} "
              f"midy={st['midy']} half={st['half']} doubles={dbl} "
              f"counts={[st['counts'][k] for k in range(10)]}")
    st = res["pi"]
    chi2 = sum((st["counts"][k] - 10) ** 2 / 10.0 for k in range(10))
    print(f"[pi] T={st['T']} counts={[st['counts'][k] for k in range(10)]} chi2={chi2:.2f} "
          f"doubles={[(PI100[i-1]+PI100[i], i-1) for i in st['doubles']]}")
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
