#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DB2 (WN-1): фигуры для статьи «White-Noise Windows» (matplotlib -> PDF/PNG).

Назначение
----------
Скрипт строит набор публикационных фигур (векторный PDF + PNG 150 dpi) для статьи
WN-1 по данным экспериментов E1/E4/E6 и W2-M1 (mixing).  Все подписи на графиках —
английские (для публикации); данные пересчитываются «с нуля» фиксированными seeds,
числа сверяются с отчётами (E1: wnw_spectra_report.md; E4: wnw_ensemble_stats_report.md;
E6: wnw_invisible_subspaces_report.md; W2-M1: wnw_masking_mixing_report.md).

Фигуры
------
  fig1_reference_spectra  -- |X_k| эталонов: delta-импульс, константа, пила,
                             случайная перестановка, Chu, Лежандра (N=64, p=61).
  fig2_max_hist           -- гистограмма max|X|, N=256, M=2000 случайных перестановок
                             (как E4) + метки предсказаний (наивное, K_eff=N/2, выборочное).
  fig3_sfm_calibration    -- SFM-калибровка: случайная перестановка (~e^{-gamma}),
                             Chu (=1), Лежандра (p=251, =1), пила (низкое) -- bar chart.
  fig4_invisible_signal   -- «невидимый» сигнал h из V_K (E6-пример, построен заново):
                             N=64, K={1,2,3,4}; time domain + спектр с отмеченными нулями.
  fig5_perturbation       -- деградация max|X|/sqrt(N) и SFM vs число свопов значений (F7):
                             данные парсятся из ath/research/wnw_perturbation_results.txt
                             (режим G = глобальные свопы; отчёт wnw_perturbation_report.md).
                             Если файла результатов нет — фигура помечается TODO и не строится.
  fig6_mixing             -- W2-M1: p-value оконного chi^2 и SFM(4096) по итерациям для пяти
                             механизмов S-бокса (S3 counter-cheap, DS-struct, main seed).

Запуск
------
    python3 ath/research/wnw_figures.py        (нужны numpy + matplotlib; Agg)

Зависимости: numpy, matplotlib. Для fig6 дополнительно импортируется
ath/research/wnw_masking_mixing.py (только numpy) и перегоняются нужные траектории.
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

HERE = Path(__file__).resolve().parent               # ath/research
FIGDIR = HERE.parent / "docs" / "final" / "wnw" / "figures"

GAMMA = 0.5772156649015329
E_GAMMA = math.exp(-GAMMA)                           # 0.561459...

# ------------------------------------------------------------------ стиль
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 10.0,
    "axes.labelsize": 10.0,
    "axes.titlesize": 10.0,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9.0,
    "ytick.labelsize": 9.0,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linewidth": 0.5,
    "grid.linestyle": ":",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
    "savefig.dpi": 150,
    "legend.frameon": True,
    "legend.framealpha": 0.92,
    "legend.borderpad": 0.35,
})

SAVED: list[Path] = []


def save(fig, name: str) -> Path:
    """Сохраняет фигуру в векторный PDF и PNG (150 dpi); возвращает путь PDF."""
    FIGDIR.mkdir(parents=True, exist_ok=True)
    pdf = FIGDIR / f"{name}.pdf"
    png = FIGDIR / f"{name}.png"
    fig.savefig(pdf)                    # vector PDF
    fig.savefig(png, dpi=150)           # raster preview, 150 dpi
    plt.close(fig)
    SAVED.append(pdf)
    SAVED.append(png)
    return pdf


# ------------------------------------------------------------------ утилиты данных
def perm_window(N: int, seed: int) -> np.ndarray:
    """Перестановочное окно канона WN-1: w_n = 2*x_n/(N-1) - 1, x ~ U(S_N)."""
    rng = np.random.default_rng(seed)
    x = rng.permutation(N).astype(float)
    return 2.0 * x / (N - 1) - 1.0


def chu(N: int) -> np.ndarray:
    """Zadoff-Chu (чётная длина): w_n = exp(i*pi*n^2/N); |X_k| = sqrt(N) для всех k."""
    n = np.arange(N)
    return np.exp(1j * np.pi * n * n / N)


def legendre_chi(p: int) -> np.ndarray:
    """Символ Лежандра chi(n), n = 0..p-1 (chi(0)=0, значения +-1)."""
    ch = np.zeros(p)
    for n in range(1, p):
        ch[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return ch


def sfm(A: np.ndarray) -> float:
    """SFM по канону WN-1 (DEFINITIONS §3.2): GM/AM мощностей по k != 0; нулевой бин => 0."""
    P = np.asarray(A, float) ** 2
    P = P[1:]
    if P.min() <= 0:
        return 0.0
    return float(np.exp(np.mean(np.log(P))) / np.mean(P))


def gumbel_pdf(x, u, b):
    z = (x - u) / b
    return np.exp(-(z + np.exp(-z))) / b


# ==================================================================
# fig1: |X_k| эталонов
# ==================================================================
def fig1_reference_spectra() -> Path:
    N = 64
    p = 61                      # Лежандр: простое, сопоставимое с N
    n = np.arange(N)
    half = N // 2               # 32
    kk = np.arange(0, half + 1)

    # --- сигналы
    w = np.zeros(N); w[0] = 1.0
    A_delta = np.abs(np.fft.fft(w))                      # delta-импульс (X_k == 1)

    w = np.ones(N)
    A_const = np.abs(np.fft.fft(w))                      # константа (только DC)

    w = 2.0 * n / (N - 1) - 1.0
    A_saw = np.abs(np.fft.fft(w))                        # пила (центр. перестановочное окно)
    A_saw_formula = N / ((N - 1) * np.sin(np.pi * np.arange(1, N) / N))
    d_saw = float(np.max(np.abs(A_saw[1:] - A_saw_formula)))

    A_rand = np.abs(np.fft.fft(perm_window(N, 20260913 + N)))    # случайная перестановка

    A_chu = np.abs(np.fft.fft(chu(N)))                   # Chu (комплексная CAZAC)
    d_chu = float(np.max(np.abs(A_chu - math.sqrt(N))))

    chi = legendre_chi(p)
    A_leg = np.abs(np.fft.fft(chi))                      # Лежандра: |X_k|<0> = 0, |X_k| = sqrt(p) (k!=0)
    d_leg = float(np.max(np.abs(A_leg[1:] - math.sqrt(p))))

    # --- график
    FLOOR = 0.3
    fig, ax = plt.subplots(figsize=(7.0, 4.3))
    ax.set_yscale("log")

    ax.plot(kk, A_delta[kk], color="black", lw=1.3,
            label=r"$\delta$ impulse ($|X_k|\equiv 1$: flat)")
    ax.plot([0], [A_const[0]], marker="v", ms=7, color="dimgray", ls="none",
            label=r"constant (DC only: $X_k=0$, $k\neq 0$)")
    ax.plot([1, half], [FLOOR, FLOOR], color="dimgray", lw=1.1, ls=(0, (1, 1.6)))
    kz = np.arange(1, half + 1)
    ax.plot(kz, A_saw[kz], color="tab:orange", lw=1.5,
            label=r"sawtooth ($1/k$ decay)")
    ax.plot(kz, A_rand[kz], color="tab:blue", lw=1.0,
            label="random permutation (Rayleigh chaos)")
    ax.plot(kk, A_chu[kk], color="tab:green", lw=1.7,
            label=r"Chu $N{=}64$ (CAZAC: flat)")
    kl = np.arange(1, (p + 1) // 2)
    ax.plot(kl, A_leg[kl], color="tab:red", lw=1.7, ls="--",
            label=r"Legendre $\chi$, $p{=}61$ (flat, $X_0{=}0$)")
    ax.plot([0], [FLOOR], marker="x", ms=7, mew=1.6, color="tab:red", ls="none")

    ax.annotate(r"constant: $|X_0| = N = 64$", xy=(0.15, 64), xytext=(5.0, 47),
                fontsize=8.5, va="center",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="dimgray"))
    ax.text(0.985, 0.03, "exact zeros shown at the floor", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=7.5, color="0.35")

    ax.set_xlim(-0.7, half + 0.7)
    ax.set_ylim(FLOOR * 0.55, 130)
    ax.set_xlabel(r"frequency bin $k$  (one-sided: $|X_{N-k}| = |X_k|$ for real windows)")
    ax.set_ylabel(r"$|X_k|$  (log scale)")
    ax.legend(loc="upper right", ncol=1)
    fig.tight_layout()

    print(f"[fig1] check: |X|-Chu dev = {d_chu:.2e}; |X|-Legendre dev = {d_leg:.2e}; "
          f"sawtooth formula dev = {d_saw:.2e}")
    print(f"[fig1] levels: delta = 1; const DC = {A_const[0]:.1f}; Chu = {A_chu[1]:.3f}; "
          f"Legendre = {A_leg[1]:.3f}; sawtooth k=1: {A_saw[1]:.2f}; "
          f"random max = {A_rand[1:].max():.2f}")
    assert d_chu < 1e-9 and d_leg < 1e-9 and d_saw < 1e-9
    return save(fig, "fig1_reference_spectra")


# ==================================================================
# fig2: гистограмма max|X| (N=256, M=2000)
# ==================================================================
def fig2_max_hist() -> Path:
    N, M = 256, 2000
    rng = np.random.default_rng(20260913 + N)
    x = np.array([rng.permutation(N) for _ in range(M)], dtype=float)
    w = 2.0 * x / (N - 1) - 1.0
    A = np.abs(np.fft.fft(w, axis=1))[:, 1:]             # k = 1..N-1
    mx = A.max(axis=1)

    mean, std = float(mx.mean()), float(mx.std(ddof=1))
    beta = std * math.sqrt(6.0) / math.pi                # Gumbel MoM (= квант. фит E4)
    u = mean - GAMMA * beta

    sig2 = (N + 1) / (3.0 * (N - 1))
    mu = sig2 * N * N / (N - 1)
    s_r = math.sqrt(mu / 2.0)                            # Rayleigh scale
    naive = math.sqrt(N * sig2) * math.sqrt(math.log(N))          # sigma_m*sqrt(2 ln N)
    Keff = N // 2
    refined = s_r * (math.sqrt(2 * math.log(Keff)) + GAMMA / math.sqrt(2 * math.log(Keff)))

    # KS-контроль MoM-фита (для отчёта)
    xs = np.sort(mx)
    F = (np.arange(1, M + 1) - 0.5) / M
    z = (xs - u) / beta
    C = np.exp(-np.exp(-z))
    ks = float(np.max(np.abs(F - C)))

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ax.hist(mx, bins=30, density=True, color="tab:blue", alpha=0.35,
            edgecolor="tab:blue", linewidth=0.7, label=f"histogram (M={M})")
    xx = np.linspace(mx.min() - 0.6, mx.max() + 0.6, 400)
    ax.plot(xx, gumbel_pdf(xx, u, beta), color="tab:red", lw=1.6,
            label="Gumbel fit (MoM)")
    ax.axvline(naive, color="0.2", ls=":", lw=1.3,
               label=r"naive $\sigma_m\sqrt{2\ln N} = %.2f$" % naive)
    ax.axvline(refined, color="tab:green", ls="--", lw=1.3,
               label=r"$K_\mathrm{eff}=N/2$: %.2f" % refined)
    ax.axvline(mean, color="black", lw=1.3,
               label=r"sample mean $= %.3f$" % mean)

    ax.set_xlabel(r"$\max_{k\neq 0}|X_k|$")
    ax.set_ylabel("probability density")
    ax.set_xlim(mx.min() - 0.8, mx.max() + 0.8)
    ax.legend(loc="upper left")
    fig.tight_layout()

    print(f"[fig2] N={N}, M={M}: mean = {mean:.4f}, std = {std:.4f}; "
          f"naive = {naive:.4f}; refined(Keff) = {refined:.4f}; MoM fit u = {u:.3f}, beta = {beta:.3f}, KS = {ks:.4f}")
    print(f"[fig2] E4 ref: mean 21.5682, std 2.3275, naive 21.8380, refined 21.6851 -> "
          f"diff mean = {abs(mean - 21.5682):.2e}")
    assert abs(mean - 21.5682) < 0.01 and abs(std - 2.3275) < 0.01
    return save(fig, "fig2_max_hist")


# ==================================================================
# fig3: SFM-калибровка (bar chart)
# ==================================================================
def fig3_sfm_calibration() -> Path:
    N = 256
    # случайные перестановки (тот же ансамбль, что фиг.2)
    rng = np.random.default_rng(20260913 + N)
    x = np.array([rng.permutation(N) for _ in range(2000)], dtype=float)
    w = 2.0 * x / (N - 1) - 1.0
    A = np.abs(np.fft.fft(w, axis=1))[:, 1:]
    P = A ** 2
    haszero = (P <= 0.0).any(axis=1)
    with np.errstate(divide="ignore"):
        sfms = np.exp(np.mean(np.log(P), axis=1)) / np.mean(P, axis=1)
    sfms[haszero] = 0.0                       # канон §3.2: нулевой бин => SFM := 0
    nzero = int(haszero.sum())
    rnd, rnd_std = float(sfms.mean()), float(sfms.std(ddof=1))

    n = np.arange(N)
    w = 2.0 * n / (N - 1) - 1.0
    saw = sfm(np.abs(np.fft.fft(w)))

    chu_v = sfm(np.abs(np.fft.fft(chu(N))))

    p = 251
    chi = legendre_chi(p)
    leg_v = sfm(np.abs(np.fft.fft(chi)))

    labels = [f"random perm.\n$M=2000$", f"sawtooth\n$N={N}$",
              f"Chu\n$N={N}$", "Legendre $\\chi$\n$p=251$"]
    vals = [rnd, saw, chu_v, leg_v]
    colors = ["tab:blue", "tab:orange", "tab:green", "tab:red"]

    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    bars = ax.bar(labels, vals, color=colors, width=0.62, alpha=0.85,
                  edgecolor="black", linewidth=0.6)
    ax.errorbar([0], [rnd], yerr=[rnd_std], fmt="none", ecolor="black",
                elinewidth=1.0, capsize=4)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.028, f"{v:.3f}",
                ha="center", va="bottom", fontsize=9)
    ax.text(0.0, rnd + rnd_std + 0.075, r"$\pm 1$ std", ha="center", va="bottom",
            fontsize=7.5, color="0.3")

    ax.axhline(E_GAMMA, color="black", ls="--", lw=1.1,
               label=r"$e^{-\gamma} = 0.5615$ (random/white-noise reference)")
    ax.axhline(1.0, color="0.4", ls=":", lw=1.1, label=r"SFM $=1$ (flat limit)")

    ax.set_ylabel("SFM  (spectral flatness, GM/AM of $P_k$, $k\\neq 0$)")
    ax.set_ylim(0.0, 1.10)
    ax.legend(loc="upper left")
    fig.tight_layout()

    print(f"[fig3] random = {rnd:.5f} (E4 ref 0.56244; std {rnd_std:.4f}; "
          f"windows with exact zero bin: {nzero}/2000); sawtooth = {saw:.5f} "
          f"(E1 ref 0.04471); Chu = {chu_v:.6f}; Legendre p={p}: {leg_v:.6f}")
    assert abs(rnd - 0.56244) < 0.005 and abs(saw - 0.044705) < 1e-4
    assert abs(chu_v - 1.0) < 1e-12 and abs(leg_v - 1.0) < 1e-12
    return save(fig, "fig3_sfm_calibration")


# ==================================================================
# fig4: «невидимый» сигнал h in V_K (пример E6, построен заново)
# ==================================================================
def fig4_invisible_signal() -> Path:
    N = 64
    K = [1, 2, 3, 4]
    n = np.arange(N)
    rng = np.random.default_rng(20260913)

    host = 2.0 * rng.permutation(N) / (N - 1) - 1.0      # хост: случайное перестановочное окно

    # запрещённое подпространство: cos/sin гармоники K; h = проекция случайного вектора на V_K
    B = np.column_stack([f(2.0 * np.pi * k * n / N)
                         for k in K for f in (np.cos, np.sin)])
    Q, _ = np.linalg.qr(B)
    g = rng.standard_normal(N)
    h = g - Q @ (Q.T @ g)
    h /= np.linalg.norm(h)

    Xh = np.fft.fft(h)
    Ah = np.abs(Xh)
    U = sorted(set(K) | {N - k for k in K})
    zero_res = float(np.abs(Xh[U]).max())                # X_k(h) = 0 на U
    dimV = N - len(U)

    eps = 0.1 * np.linalg.norm(host)
    x = host + eps * h
    leak = float(np.abs(np.fft.fft(x) - np.fft.fft(host))[K].max())   # = eps*|X_k(h)| на K

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.0, 5.6), constrained_layout=True,
                                   gridspec_kw=dict(height_ratios=[1.0, 1.15]))

    ax1.plot(n, host, "o", ms=3.0, color="0.55", label=r"host window $w$")
    ax1.plot(n, x, "-", lw=1.25, color="tab:blue",
             label=r"$x = w + \varepsilon h$  ($\varepsilon = 0.1\|w\|$)")
    ax1.set_xlabel(r"sample $n$")
    ax1.set_ylabel(r"$x_n$")
    ax1.set_title("(a) time domain", loc="left")
    ax1.legend(loc="upper right", ncol=2)

    kk = np.arange(0, N // 2 + 1)
    ax2.plot(kk, np.abs(np.fft.fft(host))[kk], ls="--", lw=0.9, color="0.6",
             label=r"$|X_k(w)|$ (host spectrum)")
    ax2.plot(kk, Ah[kk], "-o", ms=3.2, lw=1.1, color="tab:red",
             label=r"$|X_k(h)|$,  $h\in V_K$")
    ax2.plot(K, np.zeros(len(K)), "o", ms=9, mfc="none", mec="black", mew=1.5,
             label=r"exact zeros $k\in K$")
    ax2.annotate(r"$X_k(h) = 0$  for  $k\in K$", xy=(2.5, 0.35), xytext=(7.5, 3.1),
                 fontsize=8.5, arrowprops=dict(arrowstyle="->", lw=0.9))
    ax2.text(0.985, 0.74,
             rf"$K = \{{1,2,3,4\}}$, $\dim V_K = {dimV}$" "\n"
             rf"$\max_{{k\in K}}|X_k(h)| = {zero_res:.1e}$" "\n"
             rf"$\max_{{k\in K}}|X_k(x)-X_k(w)| = {leak:.1e}$",
             transform=ax2.transAxes, ha="right", va="top", fontsize=8.5,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.7", lw=0.7))
    ax2.set_xlabel(r"frequency bin $k$  (one-sided)")
    ax2.set_ylabel(r"$|X_k|$")
    ax2.set_title("(b) spectrum: hidden signal with exact zeros on $K$", loc="left")
    ax2.set_xlim(-0.5, N // 2 + 0.5)
    ax2.legend(loc="upper right", ncol=3)

    print(f"[fig4] N={N}, K={K}: dim V_K = {dimV}; max|X_k(h)| on U = {zero_res:.2e}; "
          f"leak on K after masking = {leak:.2e}; eps = {eps:.4f}")
    assert zero_res < 1e-12 and leak < 1e-13
    return save(fig, "fig4_invisible_signal")


# ==================================================================
# fig5: TODO (F7-отчёт отсутствует)
# ==================================================================
def _parse_f7_G(path: Path):
    """Парсит из wnw_perturbation_results.txt таблицы режима G: семья -> {k: (max/√N, SFM)}."""
    fam, mode, out = None, None, {}
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("### "):
            fam, mode = ln[4:].split(":")[0].strip(), None
            continue
        if ln.startswith("--- режим"):
            mode = "G" if ln.startswith("--- режим G") else None
            continue
        if mode != "G" or fam is None or not ln.startswith("|"):
            continue
        cells = ln.split("|")
        if len(cells) < 6 or not cells[1].strip().isdigit():
            continue
        try:
            maxn = float(cells[2].split("±")[0])
            sfm_v = float(cells[3].split("±")[0])
        except ValueError:
            continue
        out.setdefault(fam, {})[int(cells[1].strip())] = (maxn, sfm_v)
    return out


def fig5_perturbation():
    """Деградация под случайными свопами значений (F7, режим G: глобальные свопы пары).

    Данные — таблицы [2] из wnw_perturbation_results.txt (скрипт wnw_perturbation.py,
    отчёт wnw_perturbation_report.md); сетки k — степени двойки, средние по 200 реализациям.
    """
    txt = HERE / "wnw_perturbation_results.txt"
    if not txt.exists():
        print("[fig5] TODO: wnw_perturbation_results.txt отсутствует -> фигура 'degradation' "
              "не построена (см. figures_report.md).")
        return None
    data = _parse_f7_G(txt)
    fams = [("Chu16",  r"Chu $N{=}16$ (perfect)",            "tab:red",    "o"),
            ("Chu32",  r"Chu $N{=}32$ (perfect)",            "tab:orange", "s"),
            ("Leg257", r"Legendre $\chi$, $p{=}257$ ($\mathcal{C}_0$)", "tab:green", "D"),
            ("MS255",  r"$m$-seq, $N{=}255$ ($\mathcal{C}_0$)", "tab:blue", "^"),
            ("RP256",  "random perm. (control)",             "0.45",       "v")]

    fig, (axa, axb) = plt.subplots(2, 1, figsize=(7.0, 5.8), sharex=True, constrained_layout=True)
    n_ok = 0
    for key, lab, col, mk in fams:
        if key not in data:
            continue
        ks = sorted(k for k in data[key] if k >= 1)
        maxn = np.array([data[key][k][0] for k in ks])
        sfm_v = np.array([data[key][k][1] for k in ks])
        axa.plot(ks, maxn, "-", marker=mk, ms=4.0, lw=1.4, color=col, label=lab)
        axb.plot(ks, sfm_v, "-", marker=mk, ms=4.0, lw=1.4, color=col, label=lab)
        n_ok += 1
    if n_ok == 0:
        print("[fig5] TODO: не удалось распарсить режим G -> фигура не построена.")
        plt.close(fig)
        return None

    axa.axhline(1.0, color="0.55", ls=":", lw=1.0)
    axa.text(1.05, 1.01, r"start: perfect/flat window ($k=0$)", fontsize=7.5, color="0.35")
    axa.set_ylabel(r"$\max_k |X_k| / \sqrt{N}$")
    axa.set_ylim(0.9, 2.6)
    axa.set_title("(a) peak growth under random value swaps", loc="left")
    axa.legend(loc="upper left")

    lo, hi = 0.9 * E_GAMMA, 1.1 * E_GAMMA
    axb.axhspan(lo, hi, color="0.85", alpha=0.55, zorder=0)
    axb.axhline(E_GAMMA, color="black", ls="--", lw=1.0, zorder=1)
    axb.text(0.99, hi + 0.005, r"$e^{-\gamma}=0.5615$ (corridor $\pm 10\%$)",
             transform=axb.get_yaxis_transform(), ha="right", va="bottom", fontsize=7.5)
    axb.text(0.99, 0.03, r"$k_{1/2}(\mathrm{SFM}) \approx N/16$; $k_{90} \approx N/5$",
             transform=axb.transAxes, ha="right", va="bottom", fontsize=7.8, color="0.25")
    axb.set_ylabel("SFM")
    axb.set_ylim(0.45, 1.06)
    axb.set_xlabel(r"number of value swaps $k$  (log scale)")
    axb.set_title("(b) decay of spectral flatness", loc="left")

    xt = [1, 4, 16, 64, 256, 1024, 4096, 16384, 65536]
    axb.set_xscale("log", base=2)
    axb.set_xticks(xt)
    axb.set_xticklabels([str(v) for v in xt], fontsize=8)
    axb.set_xlim(0.85, 120000)

    for key, lab, _, _ in fams:
        if key in data:
            pts = sorted(k for k in data[key] if k >= 1)
            print(f"[fig5] {key}: {len(pts)} points, k = {pts[0]}..{pts[-1]}")
    return save(fig, "fig5_perturbation")


# ==================================================================
# fig6: W2-M1 mixing -- chi^2 p-value и SFM по итерациям
# ==================================================================
REF_PW = {   # wnw_masking_mixing_report.md §4 (DS-struct, S3, main seed): t -> pW
    "(а) static": {1: 0.0, 2: 1.0, 3: 0.4, 5: 0.07, 10: 0.2, 20: 0.5},
    "(б) rotate": {1: 0.0, 2: 0.004, 3: 0.06, 5: 0.3, 10: 0.7, 20: 0.0004},
    "(в) rand":   {1: 0.0, 2: 0.4, 3: 0.01, 5: 0.03, 10: 0.1, 20: 0.08},
    "(г) affine": {1: 0.0, 2: 6e-24, 3: 3e-58, 5: 2e-55, 10: 5e-41, 20: 4e-68},
    "(д) rolnot": {1: 0.0, 2: 0.5, 3: 0.005, 5: 0.002, 10: 0.5, 20: 0.3},
}
MECH_EN = {
    "(а) static": "(a) static",
    "(б) rotate": "(b) rotate",
    "(в) rand":   "(c) rand (fresh)",
    "(г) affine": "(d) affine",
    "(д) rolnot": "(e) rolnot",
}


def fig6_mixing() -> Path:
    sys.path.insert(0, str(HERE))
    import wnw_masking_mixing as wm  # noqa: E402  (numpy-only модуль W2-M1)

    _, ds_struct = wm.make_datasets()
    recs = {}
    ok = True
    for mech in wm.MECH_NAMES:
        rows = wm.run("S3 counter-cheap", ds_struct, mech, wm.SEED)
        recs[mech] = dict(t=np.array([r["t"] for r in rows]),
                          pW=np.array([r["pW"] for r in rows]),
                          sfm=np.array([r["sfm4096"] for r in rows]))
        # сверка с таблицей отчёта §4
        for t, ref in REF_PW[mech].items():
            got = float(recs[mech]["pW"][t - 1])
            if ref == 0.0:
                good = got <= 1e-300
            else:
                # отчёт печатает pW с точностью %.1g (1 знач. цифра) — допуск с учётом округления
                good = abs(math.log10(max(got, 1e-300)) - math.log10(ref)) < 0.30
            if not good:
                ok = False
                print(f"[fig6] MISMATCH {mech} t={t}: got {got:.3g}, report {ref:.3g}")
    pmins = {m: float(r["pW"].min()) for m, r in recs.items()}
    print("[fig6] W2-M1 consistency vs report §4:", "OK" if ok else "FAILED",
          "| min pW:", {MECH_EN[m]: f"{p:.3g}" for m, p in pmins.items()})

    P_FLOOR = 1e-80
    fig, (axa, axb) = plt.subplots(2, 1, figsize=(7.0, 5.8), sharex=True,
                                   constrained_layout=True,
                                   gridspec_kw=dict(height_ratios=[1.0, 1.0]))
    colors = {"(а) static": "tab:blue", "(б) rotate": "tab:orange", "(в) rand": "tab:green",
              "(г) affine": "tab:red", "(д) rolnot": "tab:purple"}
    marks = {"(г) affine": "v"}

    for mech, r in recs.items():
        p = np.clip(r["pW"], P_FLOOR, None)
        axa.semilogy(r["t"], p, "-", lw=1.6 if mech in marks else 1.1,
                     marker=marks.get(mech, None), ms=4,
                     color=colors[mech], label=MECH_EN[mech])
    axa.axhline(0.01, color="black", ls="--", lw=1.1, zorder=2)
    axa.text(0.99, 0.012, r"threshold $p=0.01$", transform=axa.get_yaxis_transform(),
             fontsize=7.5, va="bottom", ha="right")
    axa.text(0.015, 0.97,
             r"values $<10^{-80}$ clipped" "\n" r"(incl. machine underflow)",
             transform=axa.transAxes, ha="left", va="top", fontsize=7.5, color="0.35")
    axa.set_ylabel(r"$p_W$  ($\chi^2$ p-value, window 4096)")
    axa.set_ylim(P_FLOOR * 0.5, 3.0)
    axa.set_title(r"(a) window whiteness: $\chi^2$ p-value vs iteration"
                  r"      (colors as in panel (b))", loc="left")

    lo, hi = 0.9 * E_GAMMA, 1.1 * E_GAMMA
    axb.axhspan(lo, hi, color="0.85", alpha=0.55, zorder=0)
    axb.axhline(E_GAMMA, color="black", ls="--", lw=1.0, zorder=1)
    for mech, r in recs.items():
        axb.plot(r["t"], r["sfm"], "-", lw=1.6 if mech in marks else 1.1,
                 marker=marks.get(mech, None), ms=4,
                 color=colors[mech], markerfacecolor="none" if mech in marks else None,
                 label=MECH_EN[mech])
    axb.text(0.985, 0.40, r"corridor $e^{-\gamma}\pm 10\%$" "\n" + rf"$[{lo:.3f},\,{hi:.3f}]$",
             transform=axb.transAxes, ha="right", va="bottom", fontsize=7.8,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.75", lw=0.6))
    axb.set_ylabel(r"SFM$_{4096}$")
    axb.set_xlabel(r"iteration $t$")
    axb.set_ylim(0.0, 0.75)
    axb.set_xticks(range(1, 21, 1))
    axb.set_title("(b) spectral flatness of the 4096-window (S3 counter-cheap, DS-struct)",
                  loc="left")
    axb.legend(loc="lower right", ncol=3, fontsize=7.8)

    print("[fig6] t=1 pW:", {MECH_EN[m]: f"{float(r['pW'][0]):.1e}" for m, r in recs.items()})
    print("[fig6] SFM t=1->2:", {MECH_EN[m]: f"{float(r['sfm'][0]):.3f}->{float(r['sfm'][1]):.3f}"
                                 for m, r in recs.items()})
    assert ok
    return save(fig, "fig6_mixing")


# ==================================================================
def write_latex_test() -> Path:
    """Пишет минимальный .tex, включающий все фигуры, для проверки сборки pdflatex."""
    items = "\n".join(
        "\\begin{{figure}}[h]\\centering\n"
        "\\includegraphics[width=0.92\\linewidth]{{{p}}}\n"
        "\\caption{{LaTeX inclusion OK: \\texttt{{{n}}}}}\n"
        "\\end{{figure}}\n".format(p=p.resolve(), n=p.name.replace("_", "\\_"))
        for p in SAVED if p.suffix == ".pdf"
    )
    tex = (
        "\\documentclass{article}\n"
        "\\usepackage[margin=2cm]{geometry}\n"
        "\\usepackage{graphicx}\n"
        "\\begin{document}\n"
        "\\section*{WN-1 figures: pdflatex inclusion test}\n\n"
        + items +
        "\\end{document}\n"
    )
    out = Path("/tmp/wnw_figures_latex_test.tex")
    out.write_text(tex, encoding="utf-8")
    print("[latex] test file:", out)
    return out


def main():
    t0 = time.time()
    print("=" * 88)
    print("DB2: WN-1 figures -> PDF (vector) + PNG (150 dpi)")
    print("numpy", np.__version__, "| matplotlib", matplotlib.__version__)
    print("figures dir:", FIGDIR)
    print("=" * 88)

    fig1_reference_spectra()
    fig2_max_hist()
    fig3_sfm_calibration()
    fig4_invisible_signal()
    fig5_perturbation()
    fig6_mixing()
    write_latex_test()

    print("-" * 88)
    print(f"generated {len(SAVED)} files ({len(SAVED)//2} figures):")
    for p in SAVED:
        print(f"  {p.relative_to(HERE.parent.parent)}  ({p.stat().st_size} bytes)")
    print(f"time: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
