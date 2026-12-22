#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS13 — «π против 1/7»: спектры цифр знаменитых последовательностей.

Четыре последовательности цифр длины N = 1000:
  π  — первые 1000 знаков после запятой (mpmath; контроль: префикс, точка Фейнмана,
       согласие двух точностей расчёта);
  e  — первые 1000 знаков после запятой (mpmath; контроль: префикс и согласие точностей);
  1/7 — рептенд «142857», повторённый до 1000 знаков (1000 = 6·166 + 4 — блок не выровнен);
  случайные — равномерные iid 0…9, seed = 20260926.
Дополнительно: выровненный N = 996 = 6·166 для 1/7 (точная структура, теорема Миди).

Метрики:
  |X_k| — амплитудный спектр ДПФ центрированных цифр (k = 1…500, лог. шкала);
  SFM = GM/AM мощностей |X_k|² (0, если есть нулевые бины);
  max|X| и доля мощности в 5 крупнейших бинах;
  распределение цифр 0…9 и χ²-тест (df = 9) + тест внутри алфавита {1,2,4,5,7,8} (df = 5);
  круговые автокорреляции цифр до лага 50;
  ансамбль Монте-Карло M = 500 случайных последовательностей (перцентили π и e).

Выход: ath/docs/final/wnw/visuals/vis13_pi_vs.png
Отчёт: ath/research/vis13_report.md (по числам прогона)
Запуск: python3.14 ath/research/vis13_pi_vs.py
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
from matplotlib.patches import FancyArrowPatch

from mpmath import mp

HERE = Path(__file__).resolve().parent                        # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"    # ath/docs/final/wnw/visuals

N = 1000                    # длина каждой последовательности (цифр)
SEED_SEQ = 20260926         # seed случайной последовательности (= 20260913 + 13)
SEED_MC = 20260913          # seed ансамбля Монте-Карло
M_MC = 500                  # размер ансамбля
NLAG = 50                   # максимальный лаг автокорреляции
FLOOR = 0.5                 # порог обрезки |X| на графике (ниже — полка)

# первые 100 знаков π и e — контрольные строки для ассертов
PI100 = ("14159265358979323846264338327950288419716939937510"
         "58209749445923078164062862089986280348253421170679")
E100 = ("71828182845904523536028747135266249775724709369995"
        "95749669676277240766303535475945713821785251664274")

COL = {"pi": "#1f77b4", "e": "#d62728", "rep": "#2ca02c", "rand": "#555555"}
NAME = {"pi": "π", "e": "e", "rep": "1/7", "rand": "random"}
ORDER = ["pi", "e", "rep", "rand"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.titlesize": 14.0,
    "axes.labelsize": 12.0,
    "xtick.labelsize": 11.0,
    "ytick.labelsize": 11.0,
    "legend.fontsize": 10.5,
    "mathtext.fontset": "dejavusans",
    "axes.grid": True,
    "grid.alpha": 0.30,
    "grid.linestyle": ":",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})


# ------------------------------------------------------------------ цифры
def extract_decimals(const, n: int = N) -> str:
    """n знаков после запятой у mpmath-константы (const — mp.pi/mp.e).

    Малый хак: считаем при двух точностях и требуем совпадения всех 1000 знаков —
    защита от ошибки округления на последнем знаке.
    """
    mp.dps = 1300
    s = mp.nstr(const, n + 80, strip_zeros=False)
    frac = s.partition(".")[2][:n]
    mp.dps = 1500
    s2 = mp.nstr(const, n + 80, strip_zeros=False)
    frac2 = s2.partition(".")[2][:n]
    assert len(frac) == n and frac == frac2, "цифры нестабильны по точности"
    return frac


def build_sequences() -> tuple[dict[str, np.ndarray], dict[str, str]]:
    pi_s = extract_decimals(mp.pi)
    e_s = extract_decimals(mp.e)
    rep_s = ("142857" * (N // 6 + 2))[:N]

    assert pi_s[:100] == PI100, "префикс π не совпал с эталоном"
    assert e_s[:100] == E100, "префикс e не совпал с эталоном"
    assert pi_s[761:767] == "999999", "точка Фейнмана π (позиции 762–767) не найдена"
    assert pi_s[-10:] == "2164201989", "хвост π не совпал (1000-й знак)"
    assert e_s[-10:] == "9570350354", "хвост e не совпал (1000-й знак)"
    assert rep_s == "142857" * 166 + "1428", "рептенд 1/7 собран неверно"

    rng = np.random.default_rng(SEED_SEQ)
    rand = rng.integers(0, 10, N)

    seqs = {
        "pi": np.array([int(c) for c in pi_s]),
        "e": np.array([int(c) for c in e_s]),
        "rep": np.array([int(c) for c in rep_s]),
        "rand": rand,
    }
    strings = {"pi": pi_s, "e": e_s, "rep": rep_s}
    return seqs, strings


# ------------------------------------------------------------------ статистика
def spectrum(a: np.ndarray) -> np.ndarray:
    """|X_k| для k = 0…N/2 цифр, центрированных по среднему."""
    x = np.asarray(a, float)
    x = x - x.mean()
    return np.abs(np.fft.rfft(x))


def sfm(A: np.ndarray) -> float:
    """Спектральная плоскостность GM/AM мощностей по k ≠ 0; 0 при нулевых бинах."""
    P = np.asarray(A, float)[1:] ** 2
    if P.min() <= 0.0:
        return 0.0
    lgm = float(np.mean(np.log(P)))
    if lgm < -700.0:
        return 0.0
    return math.exp(lgm) / float(P.mean())


def autocorr(a: np.ndarray, m: int = NLAG) -> np.ndarray:
    """Круговая (периодическая) автокорреляция r(l) = Σ xₙ x₍ₙ₊ₗ mod N₎ / Σ xₙ², l = 1…m."""
    x = np.asarray(a, float)
    x = x - x.mean()
    den = float(np.dot(x, x))
    return np.array([float(np.dot(x, np.roll(x, -l)) / den) for l in range(1, m + 1)])


def chi2_p(x: float, df: int) -> float:
    """Верхний хвост χ²: P(χ²_df > x) через mpmath (точная неполная гамма)."""
    z = mp.mpf(df) / 2
    return float(mp.gammainc(z, mp.mpf(x) / 2, mp.inf) / mp.gamma(z))


def digit_stats(a: np.ndarray) -> dict:
    counts = np.bincount(a, minlength=10).astype(float)
    exp = a.size / 10.0
    chi2 = float(((counts - exp) ** 2 / exp).sum())
    return dict(counts=counts, chi2=chi2, p=chi2_p(chi2, 9), mean=float(a.mean()),
                var=float(a.var()), exp=exp)


def analyze(key: str, a: np.ndarray) -> dict:
    A = spectrum(a)
    P = A[1:] ** 2
    top5 = np.sort(P)[-5:]
    st = digit_stats(a)
    r = autocorr(a)
    mx = float(A[1:].max())
    ref_kmx = int(np.argmax(A[1:])) + 1
    st.update(dict(key=key, A=A, sfm=sfm(A), minA=float(A[1:].min()), meanA=float(A[1:].mean()),
                   medA=float(np.median(A[1:])), maxA=mx, kmx=ref_kmx,
                   top5share=float(top5.sum() / P.sum()), r=r, r1=float(r[0]),
                   r3=float(r[2]), r6=float(r[5]), topk=[int(i) + 1 for i in np.argsort(A[1:])[-3:][::-1]]))
    return st


def mc_ensemble(m: int = M_MC, n: int = N) -> dict:
    rng = np.random.default_rng(SEED_MC)
    d = rng.integers(0, 10, size=(m, n))
    x = d.astype(float)
    x -= x.mean(axis=1, keepdims=True)
    X = np.abs(np.fft.rfft(x, axis=1))
    A = X[:, 1:]
    P = A ** 2
    sfm_mc = np.exp(np.log(P).mean(axis=1)) / P.mean(axis=1)
    mx_mc = A.max(axis=1)
    cnt = np.stack([np.bincount(row, minlength=10) for row in d])
    chi2_mc = (((cnt - n / 10.0) ** 2) / (n / 10.0)).sum(axis=1)
    return dict(sfm=sfm_mc, mx=mx_mc, chi2=chi2_mc, spectra=X[:25])


def rep_aligned() -> dict:
    """Выровненный рептенд N = 996 = 6·166: точная структура (нули и зубцы)."""
    a = np.array([int(c) for c in "142857" * 166])
    x = a - 4.5
    A = np.abs(np.fft.rfft(x))
    nz = np.where(A > 1e-9)[0]
    r = autocorr(a, 12)
    return dict(a=a, A=A, nz=nz, r=r)


# ------------------------------------------------------------------ графика
def fnum(x: float) -> str:
    if x == 0.0:
        return "0.0"
    if abs(x) < 0.01:
        return f"{x:.1e}"
    if abs(x) < 1000:
        return f"{x:.3f}"
    return f"{x:.1f}"


def fp(x: float) -> str:
    if x < 1e-4:
        return f"~1e{math.floor(math.log10(x))}"
    return f"{x:.3f}"


def make_figure(stats: dict, mc: dict, al: dict, pct_tab: dict) -> Path:
    fig = plt.figure(figsize=(21.0, 14.8))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.02, 0.80, 0.98], hspace=0.54, wspace=0.30,
                          left=0.050, right=0.990, top=0.885, bottom=0.235)

    fig.suptitle("VIS13 — «π против 1/7»: спектры цифр четырёх знаменитых последовательностей",
                 fontsize=19.5, y=0.985)
    fig.text(0.5, 0.945,
             "N = 1000 цифр · амплитудные спектры |X_k| (k = 1…500, лог. шкала) · SFM = GM/AM мощностей · "
             "χ² распределения цифр · автокорреляции до лага 50 · серые кривые — 25 спектров случайных последовательностей",
             ha="center", va="center", fontsize=12.5, color="0.25")

    kk = np.arange(1, N // 2 + 1)

    # ============ ряд 1: спектры четырёх последовательностей ============
    titles = {"pi": "(а) π — 1000 знаков (mpmath)",
              "e": "(б) e — 1000 знаков (mpmath)",
              "rep": "(в) 1/7 = 142857142857… (рептенд)",
              "rand": "(г) случайные цифры (seed 20260926)"}
    for j, key in enumerate(ORDER):
        st = stats[key]
        ax = fig.add_subplot(gs[0, j])
        for m in range(mc["spectra"].shape[0]):
            ax.semilogy(kk, np.maximum(mc["spectra"][m, 1:], FLOOR), color="0.60",
                        alpha=0.20, lw=0.7, zorder=2)
        ax.semilogy(kk, np.maximum(st["A"][1:], FLOOR), color=COL[key], lw=1.6, zorder=4)
        ax.set_ylim(FLOOR, 4.5e3)
        ax.set_xlim(1, 500)
        ax.set_xlabel("k — номер частоты")
        if j == 0:
            ax.set_ylabel("|X_k|  (лог. шкала)")
        ax.set_title(titles[key], fontsize=13.5)
        lines = [f"SFM = {fnum(st['sfm'])}",
                 f"max|X| = {st['maxA']:.1f}  (k = {st['kmx']})"]
        if key == "rep":
            lines += [f"мин|X| = {st['minA']:.2e}",
                      f"пики: k = {', '.join(str(t) for t in st['topk'])}"]
        else:
            lines += [f"ср|X| = {st['meanA']:.1f}",
                      f"SFM-перцентиль = {pct_tab[key]['sfm']:.0f} %"]
        ax.text(0.985, 0.965, "\n".join(lines), transform=ax.transAxes, ha="right", va="top",
                fontsize=10.5, family="DejaVu Sans Mono", linespacing=1.30, zorder=6,
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.75"))
        if key == "rep":
            axin = ax.inset_axes([0.08, 0.12, 0.55, 0.40])
            axin.semilogy(np.arange(1, 996 // 2 + 1), np.maximum(al["A"][1:], 1.0),
                          color=COL["rep"], lw=1.0)
            axin.set_ylim(0.7, 4.5e3)
            axin.set_xlim(1, 498)
            axin.set_title("N = 996: ненулевых бинов — 2", fontsize=9.0, pad=3)
            axin.tick_params(labelsize=8.5)
            axin.set_xlabel("k", fontsize=9)
            axin.axhline(1.0, color="0.6", lw=0.7)
            tooth = ", ".join(str(int(v)) for v in al["nz"] if v > 0)
            axin.text(0.02, 0.06, f"зубцы k = {tooth}\n(двусторонне: ещё 830 = 996−166)\nостальное = 0",
                      transform=axin.transAxes, fontsize=8.5, va="bottom",
                      bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8"))

    # ============ ряд 2: распределения цифр ============
    for j, key in enumerate(ORDER):
        st = stats[key]
        ax = fig.add_subplot(gs[1, j])
        ax.bar(range(10), st["counts"], color=COL[key], alpha=0.88, width=0.72, zorder=3)
        ax.axhline(st["exp"], color="black", ls="--", lw=1.5, zorder=4)
        ymax = max(140.0, st["counts"].max() * 1.65)
        ax.set_ylim(0, ymax)
        ax.set_xticks(range(10))
        ax.set_xlabel("цифра")
        if j == 0:
            ax.set_ylabel("частота (из 1000)")
        ax.set_title(f"распределение цифр: {NAME[key]}", fontsize=13.5)
        txt = [f"χ²(0…9) = {st['chi2']:.2f}",
               f"p = {fp(st['p'])}",
               f"средняя = {st['mean']:.3f}  var = {st['var']:.2f}"]
        if key == "rep":
            cnt = st["counts"][[1, 2, 4, 5, 7, 8]]
            exp6 = N / 6.0
            chi2_6 = float((((cnt - exp6) ** 2) / exp6).sum())
            txt[-1] = "только {1,2,4,5,7,8}:"
            txt.append(f"χ² = {chi2_6:.4f} (p = {fp(chi2_p(chi2_6, 5))}, df = 5)")
        elif key in ("pi", "e"):
            txt.append(f"χ²-перцентиль = {pct_tab[key]['chi2']:.0f} %")
        ax.text(0.985, 0.965, "\n".join(txt), transform=ax.transAxes, ha="right", va="top",
                fontsize=10.5, family="DejaVu Sans Mono", linespacing=1.30, zorder=6,
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.75"))

    # ============ ряд 3, панель 0: наложение спектров ============
    ax = fig.add_subplot(gs[2, 0])
    for key in ORDER:
        ax.semilogy(kk, np.maximum(stats[key]["A"][1:], FLOOR), color=COL[key], lw=1.4,
                    label=f"{NAME[key]} (SFM = {fnum(stats[key]['sfm'])})")
    ax.axhline(80.5, color="black", ls=":", lw=1.8)
    ax.text(4, 88, "уровень белого шума: среднее Рэлея ≈ 80.5", fontsize=10, color="0.25")
    ax.set_ylim(FLOOR, 4.5e3)
    ax.set_xlim(1, 500)
    ax.set_xlabel("k — номер частоты")
    ax.set_ylabel("|X_k|  (лог. шкала)")
    ax.set_title("(д) Наложение: у 1/7 — редкие высокие зубцы", fontsize=13)
    ax.legend(loc="lower left", fontsize=9.5)
    ax.annotate(f"зубец k = {stats['rep']['kmx']}: |X| = {stats['rep']['maxA']:.0f}",
                xy=(stats["rep"]["kmx"], stats["rep"]["maxA"]),
                xytext=(330, 1.3e3), fontsize=10.5,
                arrowprops=dict(arrowstyle="->", lw=1.4, color="#14512b"), color="#14512b")

    # ============ ряд 3, панель 1: автокорреляции ============
    ax = fig.add_subplot(gs[2, 1])
    lags = np.arange(1, NLAG + 1)
    band = 2.0 / math.sqrt(N)
    ax.axhspan(-band, band, color="0.82", alpha=0.7, zorder=1)
    ax.axhline(0.0, color="0.45", lw=0.8, zorder=2)
    for key in ORDER:
        ax.plot(lags, stats[key]["r"], "-o", color=COL[key], lw=1.4, ms=3.0,
                label=f"{NAME[key]}: r(3) = {stats[key]['r3']:+.3f}, r(6) = {stats[key]['r6']:+.3f}")
    ax.set_ylim(-1.15, 1.15)
    ax.set_xlim(1, NLAG)
    ax.set_xlabel("лаг (сдвиг) l")
    ax.set_ylabel("r(l)")
    ax.set_title("(е) Автокорреляция цифр: π, e, random — шум; 1/7 — период 6", fontsize=13)
    ax.legend(loc="upper right", fontsize=9.5)
    ax.text(0.02, 0.03, f"серая полоса: ±2/√N = ±{band:.3f} —\nзона белого шума", transform=ax.transAxes,
            fontsize=9.5, color="0.25", va="bottom")

    # ============ ряд 3, панель 2: ансамбль SFM ============
    ax = fig.add_subplot(gs[2, 2])
    ax.hist(mc["sfm"], bins=28, color="#9db8d2", edgecolor="white", lw=0.6, zorder=3)
    for key in ("pi", "e", "rand"):
        ax.axvline(stats[key]["sfm"], color=COL[key], lw=2.0, zorder=4,
                   label=f"{NAME[key]} = {stats[key]['sfm']:.3f}")
    ax.axvline(stats["rep"]["sfm"], color=COL["rep"], lw=2.0, zorder=4,
               label=f"1/7 = {fnum(stats['rep']['sfm'])}")
    ax.set_xlabel("SFM")
    ax.set_ylabel("число последовательностей")
    ax.set_title("(ж) SFM ансамбля 500 случайных", fontsize=13)
    ax.legend(loc="upper left", fontsize=9.0)
    ax.text(0.985, 0.60, f"π: перцентиль {pct_tab['pi']['sfm']:.0f} %\n"
                         f"e: перцентиль {pct_tab['e']['sfm']:.0f} %",
            transform=ax.transAxes, ha="right", va="top", fontsize=10.5,
            family="DejaVu Sans Mono",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.75", alpha=0.95))

    # ============ ряд 3, панель 3: ансамбль max|X| ============
    ax = fig.add_subplot(gs[2, 3])
    ax.hist(mc["mx"], bins=28, color="#9db8d2", edgecolor="white", lw=0.6, zorder=3)
    for key in ("pi", "e", "rand"):
        ax.axvline(stats[key]["maxA"], color=COL[key], lw=2.0, zorder=4,
                   label=f"{NAME[key]} = {stats[key]['maxA']:.0f}")
    ax.set_xlabel("max |X_k|  (k = 1…500)")
    ax.set_ylabel("число последовательностей")
    ax.set_title("(з) max|X| ансамбля 500 случайных", fontsize=13)
    ax.legend(loc="upper left", fontsize=9.0)
    ratio = stats["rep"]["maxA"] / float(mc["mx"].max())
    ax.annotate(f"1/7: {stats['rep']['maxA']:.0f} — в {ratio:.1f} раза\n"
                f"выше самого большого из 500",
                xy=(1.0, 0.12), xycoords="axes fraction",
                xytext=(0.28, 0.52), textcoords="axes fraction",
                fontsize=10.5, color="#14512b",
                arrowprops=dict(arrowstyle="->", lw=1.4, color="#14512b"),
                bbox=dict(boxstyle="round,pad=0.35", fc="#eaf7ec", ec="#2ca02c"))

    # ============ нижняя полоса: таблица чисел ============
    hdr = ("последовательность            SFM       max|X| (k*)      ср|X|    χ²(0…9)   p(χ²)     "
           "r(1)     r(3)     r(6)   топ-5")
    rows = [hdr]
    for key in ORDER:
        st = stats[key]
        nm = {"pi": "π (mpmath, 1000)", "e": "e (mpmath, 1000)",
              "rep": "1/7 = 142857… (1000)", "rand": "random (seed 20260926)"}[key]
        rows.append(f"{nm:<28}  {fnum(st['sfm']):>8}  {st['maxA']:>8.1f} ({st['kmx']:>3})"
                    f"  {st['meanA']:>7.1f}  {st['chi2']:>8.2f}  {fp(st['p']):>7}"
                    f"  {st['r1']:>+7.3f}  {st['r3']:>+7.3f}  {st['r6']:>+7.3f}"
                    f"  {100 * st['top5share']:>5.1f} %")
    y = 0.203
    for i, line in enumerate(rows):
        fig.text(0.052, y, line, fontsize=12.2, family="DejaVu Sans Mono", va="center",
                 weight="bold" if i == 0 else "normal")
        y -= 0.021

    fig.text(0.052, 0.100,
             f"π и e: статистически неотличимы от случайных цифр — перцентили в ансамбле из 500: "
             f"SFM {pct_tab['pi']['sfm']:.0f} % / {pct_tab['e']['sfm']:.0f} %, "
             f"max|X| {pct_tab['pi']['mx']:.0f} % / {pct_tab['e']['mx']:.0f} %, "
             f"χ² {pct_tab['pi']['chi2']:.0f} % / {pct_tab['e']['chi2']:.0f} %.",
             fontsize=12.5, color="#0b2f52", va="center")
    fig.text(0.052, 0.073,
             f"1/7: структура, а не шум — χ²(0…9) = {stats['rep']['chi2']:.2f} "
             f"(p = {fp(stats['rep']['p'])}) из-за алфавита {{1,4,2,8,5,7}}; "
             f"r(3) = {stats['rep']['r3']:+.3f}, r(6) = {stats['rep']['r6']:+.3f} "
             f"(в выровненном N = 996 ровно −1 и +1); в топ-5 бинах {100 * stats['rep']['top5share']:.1f} % мощности "
             f"(против ~1 % у случайных).",
             fontsize=12.5, color="#14512b", va="center")
    v166, v498 = float(al["A"][166]), float(al["A"][498])
    fig.text(0.052, 0.046,
             f"N = 996 = 6·166 (выровнено): вся мощность спектра — в 3 бинах (двусторонне): "
             f"k = 166 и 830 (|X| = {v166:.0f}), k = 498 (|X| = {v498:.0f}); остальные 993 бина — ровно нули; "
             f"Миди: 142 + 857 = 999.", fontsize=12.5, color="#14512b", va="center")
    fig.text(0.052, 0.019,
             "SFM = GM/AM мощностей |X_k|² (k = 1…500; 0.0 = есть нулевые бины); r(l) — круговая нормированная автокорреляция цифр; "
             "|X| ниже 0.5 обрезаны на графиках. Цифры π/e — mpmath, контроль: префиксы, точка Фейнмана, две точности.",
             fontsize=11.0, color="0.35", va="center")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    path = OUTDIR / "vis13_pi_vs.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


# ------------------------------------------------------------------ вывод
def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VIS13 — π против 1/7 —>", OUTDIR)
    print("python", sys.version.split()[0], "| numpy", np.__version__, "| matplotlib", matplotlib.__version__)
    print("=" * 78)

    seqs, strings = build_sequences()
    stats = {key: analyze(key, seqs[key]) for key in ORDER}
    mc = mc_ensemble()
    al = rep_aligned()

    def pct(v: float, arr: np.ndarray) -> float:
        return float((arr <= v).mean() * 100.0)

    pct_tab = {key: dict(sfm=pct(stats[key]["sfm"], mc["sfm"]), mx=pct(stats[key]["maxA"], mc["mx"]),
                         chi2=pct(stats[key]["chi2"], mc["chi2"])) for key in ORDER}

    # ------- контрольные ассерты структуры -------
    assert list(int(v) for v in al["nz"] if v > 0) == [166, 498], al["nz"]
    d996 = al["a"]
    assert np.all(d996[:993] + d996[3:996] == 9), "Миди: половинки по 3 цифры суммируются в 9"
    assert abs(al["r"][2] + 1.0) < 1e-12, al["r"][2]          # лаг 3: ровно −1 (Миди)
    assert abs(al["r"][5] - 1.0) < 1e-12, al["r"][5]          # лаг 6: ровно +1
    for key in ("pi", "e", "rand"):
        assert abs(stats[key]["r1"]) < 0.1, (key, stats[key]["r1"])

    path = make_figure(stats, mc, al, pct_tab)

    print("--- детали ---")
    for key in ORDER:
        st = stats[key]
        print(f"[{key}] mean={st['mean']:.4f} var={st['var']:.4f} | min|X|={st['minA']:.3e} "
              f"max|X|={st['maxA']:.2f} (k={st['kmx']}) ср|X|={st['meanA']:.2f} мед|X|={st['medA']:.2f}")
        print(f"      sfm={st['sfm']:.6e}  top5share={100 * st['top5share']:.2f}%  "
              f"top3 k={st['topk']}")
        print(f"      chi2(9)={st['chi2']:.4f} p={st['p']:.3e}  counts={st['counts'].astype(int).tolist()}")
        print(f"      r(1..12)={np.round(st['r'][:12], 4).tolist()}")
    print(f"[mc] SFM: min={mc['sfm'].min():.4f} max={mc['sfm'].max():.4f} mean={mc['sfm'].mean():.4f} "
          f"std={mc['sfm'].std():.4f}; e^-γ={math.exp(-0.5772156649015329):.4f}")
    print(f"[mc] max|X|: min={mc['mx'].min():.1f} max={mc['mx'].max():.1f} mean={mc['mx'].mean():.1f}")
    print(f"[mc] chi2: min={mc['chi2'].min():.2f} max={mc['chi2'].max():.2f} mean={mc['chi2'].mean():.2f}")
    for key in ORDER:
        print(f"[pct] {key}: sfm={pct_tab[key]['sfm']:.1f}% mx={pct_tab[key]['mx']:.1f}% "
              f"chi2={pct_tab[key]['chi2']:.1f}%")
    print(f"[al] N=996: нулевых бинов {np.sum(al['A'][1:] < 1e-9)}; "
          f"зубцы k={[int(v) for v in al['nz'] if v>0]} |X|={[round(float(al['A'][v]), 3) for v in al['nz'] if v>0]}")
    print(f"[al] r(3)={al['r'][2]:.15f}  r(6)={al['r'][5]:.15f}")
    print(f"PNG: {path}  ({path.stat().st_size} bytes)")
    print(f"время: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
