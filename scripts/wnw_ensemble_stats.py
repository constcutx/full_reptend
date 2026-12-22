#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E4 — ансамблевая статистика спектров случайных перестановочных окон
(численное углубление E1: ath/research/wnw_spectra_research.py).

Окно длины N: x — случайная равномерная перестановка чисел 0..N-1,
    w_n = 2*x_n/(N-1) - 1  ∈ [-1,1],  затем центрирование w -= mean(w)
(для перестановки mean(w) = 0 точно: вычитание — контрольная операция).

X = fft(w); X_0 = sum(w) = 0.
Точные ориентиры ансамбля (вывод через сигма^2 и Cov(w_n,w_m) = -sigma^2/(N-1)):
    sigma^2 = (N+1)/(3(N-1));  E|X_k|^2 = sigma^2 * N^2/(N-1) = N*sigma^2 * (1+1/(N-1)), k != 0;
    при этом для КАЖДОЙ перестановки sum_{k!=0}|X_k|^2 = N*sum w^2 = sigma^2 N^2  (Parseval).

Ансамбль: M = 2000 независимых перестановок на каждое N ∈ {64,128,256,512};
seed: default_rng(20260913 + N) — числа воспроизводимы одним запуском.

Пункты (постановка E4):
  1) E|X_k|^2 vs N*sigma^2 (k!=0): относительное отклонение и его сходимость;
  2) E|X_k|^4/(E|X_k|^2)^2 vs 2 (Rayleigh-предел);
  3) Cov(Re/Im X_k, X_l) для k!=l (ожидание 0), выборочно;
  4) распределение max_{k!=0}|X_k|: гистограмма, Gumbel-модель sigma_m*sqrt(2 ln K), K=N-1,
     численно лучший фит (квантильный и MLE), контроль iid Rayleigh;
  5) SFM -> exp(-gamma) = 0.56146; PSLR = max_{m!=0}|r(m)|/r(0) (автокорреляционный sidelobe);
  6) масштабирование mean|X|/sqrt(N) -> sqrt(pi/12) = 0.51166.

Только numpy (scipy отсутствует): Gumbel-MLE (профильный по beta, тернарный поиск)
и KS-статистики реализованы вручную.
"""
import platform
import numpy as np

NS = [64, 128, 256, 512]
M = 2000
SEED0 = 20260913
GAMMA = 0.5772156649015329  # постоянная Эйлера


# ---------------------------------------------------------------- утилиты
def make_windows(N, m, seed):
    """M равномерных случайных перестановок 0..N-1 -> окна w = 2p/(N-1)-1, центрированные."""
    rng = np.random.default_rng(seed)
    W = np.empty((m, N), float)
    for i in range(m):
        p = rng.permutation(N)
        W[i] = 2.0 * p / (N - 1.0) - 1.0
    wm = W.mean(axis=1)
    W -= wm[:, None]
    return W, float(np.abs(wm).max())


def hist_lines(vals, nbins=12, lo=None, hi=None, width=60, label="", nd=5):
    """Текстовая гистограмма (numpy-only)."""
    vals = np.asarray(vals, float)
    if lo is None:
        lo = float(vals.min())
    if hi is None:
        hi = float(vals.max())
    if not (hi > lo):
        hi = lo + 1e-12
    cnt, edges = np.histogram(vals, bins=np.linspace(lo, hi, nbins + 1))
    cmax = max(int(cnt.max()), 1)
    print(f"    гистограмма {label} по [{lo:.{nd}g}, {hi:.{nd}g}], {nbins} бинов:")
    for c, l, r in zip(cnt, edges[:-1], edges[1:]):
        bar = "#" * int(round(width * c / cmax))
        print(f"      [{l:11.5g},{r:11.5g}) {c:5d} {bar}")


def gumbel_mle(x):
    """MLE для Gumbel(u, beta): профильная оптимизация по beta (тернарный поиск)."""
    x = np.asarray(x, float)
    n = x.size
    xbar = x.mean()

    def profile(logb):
        b = np.exp(logb)
        z = np.exp(-x / b)
        u = -b * np.log(z.mean())
        ll = -n * np.log(b) - n * (xbar - u) / b - n  # сумма exp(-(x-u)/b) = n по построению u
        return ll, u

    s = x.std()
    lo, hi = np.log(s / 20.0), np.log(s * 5.0)
    for _ in range(120):
        m1 = lo + (hi - lo) / 3.0
        m2 = hi - (hi - lo) / 3.0
        if profile(m1)[0] < profile(m2)[0]:
            lo = m1
        else:
            hi = m2
    ll, u = profile(0.5 * (lo + hi))
    return u, float(np.exp(0.5 * (lo + hi))), ll


def ks_gumbel(x, u, b):
    """KS-расстояние выборки до Gumbel(u, b)."""
    xs = np.sort(np.asarray(x, float))
    n = xs.size
    z = np.clip((xs - u) / b, -500.0, 500.0)
    F = np.exp(-np.exp(-z))
    i = np.arange(1, n + 1)
    return float(max(np.max(i / n - F), np.max(F - (i - 1) / n)))


def gumbel_qfit(x):
    """Фит Gumbel по квантильному графику: x_(i) = u + beta*y_i, y_i = -ln(-ln p_i)."""
    xs = np.sort(np.asarray(x, float))
    n = xs.size
    p = (np.arange(n) + 0.5) / n
    y = -np.log(-np.log(p))
    b, u = np.polyfit(y, xs, 1)
    pred = u + b * y
    r2 = 1.0 - float(np.sum((xs - pred) ** 2) / np.sum((xs - xs.mean()) ** 2))
    return float(u), float(b), r2


def ks2(a, b):
    """Двухвыборочная KS-статистика."""
    a = np.sort(np.asarray(a, float))
    b = np.sort(np.asarray(b, float))
    grid = np.concatenate([a, b])
    ca = np.searchsorted(a, grid, side="right") / a.size
    cb = np.searchsorted(b, grid, side="right") / b.size
    return float(np.max(np.abs(ca - cb)))


def corr_report(C, nk, M):
    """Разбор корреляционной матрицы 2*nk компонент: наборы пар -> (n, mean, std, maxabs, chi2, nz3)."""

    def pack(pairs):
        vals = np.array([C[i, j] for i, j in pairs], float)
        z = vals * np.sqrt(M)
        return (len(vals), float(vals.mean()) if len(vals) else 0.0,
                float(vals.std(ddof=1)) if len(vals) > 1 else 0.0,
                float(np.abs(vals).max()) if len(vals) else 0.0,
                float(np.sum(z ** 2)), int(np.sum(np.abs(z) > 3.0)))

    rr = [(i, j) for i in range(nk) for j in range(i + 1, nk)]
    ii = [(nk + i, nk + j) for i in range(nk) for j in range(i + 1, nk)]
    sk = [(i, nk + i) for i in range(nk)]                       # Re_k vs Im_k (одинаковое k)
    cro = [(i, nk + j) for i in range(nk) for j in range(nk) if j != i]  # Re_k vs Im_l
    return dict(rr=pack(rr), ii=pack(ii), samek=pack(sk), cross=pack(cro))


def run_N(N):
    print("\n" + "=" * 100)
    print(f"### N = {N}   (M = {M}, rng = default_rng({SEED0 + N}))")
    print("=" * 100)

    W, wmmax = make_windows(N, M, SEED0 + N)
    sig2 = float(np.mean(W[0] ** 2))                 # выборочная дисперсия нормированных значений
    sig2_th = (N + 1) / (3 * (N - 1))
    mu_th = N * sig2                                 # "N*sigma^2" из постановки
    mu_ex = sig2 * N * N / (N - 1)                   # точное E|X_k|^2

    X = np.fft.fft(W, axis=1)
    x0 = float(np.abs(X[:, 0]).max())
    A = np.abs(X[:, 1:])
    A2 = A ** 2
    A4 = A2 ** 2
    mu_emp = float(A2.mean())
    ratio1 = mu_emp / mu_th
    perk = A2.mean(axis=0)
    pk_rel = perk / mu_ex - 1.0

    r4w = A4.mean(axis=1) / A2.mean(axis=1) ** 2
    r4_mean = float(r4w.mean())
    r4_se = float(r4w.std(ddof=1) / np.sqrt(M))
    r4_agg = float(A4.mean() / A2.mean() ** 2)
    diag2 = float(abs(complex((X[:, 1] ** 2).mean())) / mu_emp)
    diag_half = float(abs(complex((X[:, N // 2] ** 2).mean())) / mu_emp)
    nzeros = int(np.sum(A2 == 0.0))
    nzwin = int(np.sum((A2 == 0.0).any(axis=1)))

    # --- п.3: корреляции компонент
    klist = [1, 2, 3, 5, 8, 16]
    nk = len(klist)
    Z = np.column_stack([X[:, k].real for k in klist] + [X[:, k].imag for k in klist])
    Cc = np.corrcoef(Z, rowvar=False)
    corr = corr_report(Cc, nk, M)
    names = [f"Re{k}" for k in klist] + [f"Im{k}" for k in klist]
    zall = Cc * np.sqrt(M)
    npairs = 2 * nk * (2 * nk - 1) // 2
    chi2_corr = float(np.sum(zall[np.triu_indices(2 * nk, 1)] ** 2))
    maxz = float(np.max(np.abs(zall[np.triu_indices(2 * nk, 1)])))
    nz3 = int(np.sum(np.abs(zall[np.triu_indices(2 * nk, 1)]) > 3))
    top5 = sorted(((abs(zall[i, j]), names[i], names[j], zall[i, j])
                   for i in range(2 * nk) for j in range(i + 1, 2 * nk)), reverse=True)[:5]

    # --- п.4: максимум
    mx = A.max(axis=1)
    emax = float(mx.mean())
    smax = float(mx.std(ddof=1))
    se_max = smax / np.sqrt(M)
    qs = np.percentile(mx, [1, 5, 25, 50, 75, 95, 99])
    sigma_m = float(np.sqrt(N * sig2 / 2))           # масштаб из постановки
    s_ex = float(np.sqrt(mu_ex / 2))
    K1, K2 = N - 1, N // 2
    lK1, lK2 = np.log(K1), np.log(K2)
    p_task = sigma_m * np.sqrt(2 * np.log(N))
    p1 = s_ex * np.sqrt(2 * lK1)
    p2 = s_ex * np.sqrt(2 * lK2)
    p3 = s_ex * (np.sqrt(2 * lK1) + GAMMA / np.sqrt(2 * lK1))
    p4 = s_ex * (np.sqrt(2 * lK2) + GAMMA / np.sqrt(2 * lK2))
    uq, bq, r2q = gumbel_qfit(mx)
    Dq = ks_gumbel(mx, uq, bq)
    um, bm, _ = gumbel_mle(mx)
    Dm = ks_gumbel(mx, um, bm)
    u_th1, b_th1 = p1, s_ex / np.sqrt(2 * lK1)
    u_th2, b_th2 = p2, s_ex / np.sqrt(2 * lK2)
    D_th1 = ks_gumbel(mx, u_th1, b_th1)
    D_th2 = ks_gumbel(mx, u_th2, b_th2)

    rngc = np.random.default_rng(SEED0 + 1000 + N)
    U2 = rngc.random((M, K2))
    mxc2 = s_ex * np.sqrt(-2.0 * np.log(U2)).max(axis=1)
    U1 = rngc.random((M, K1))
    mxc1 = s_ex * np.sqrt(-2.0 * np.log(U1)).max(axis=1)
    cm2, cs2 = float(mxc2.mean()), float(mxc2.std(ddof=1))
    cm1, cs1 = float(mxc1.mean()), float(mxc1.std(ddof=1))
    ks_ctrl2 = ks2(mx, mxc2)
    ks_ctrl1 = ks2(mx, mxc1)

    # --- п.5: SFM и PSLR
    with np.errstate(divide="ignore"):
        logA2 = np.log(A2)
    logA2 = np.where(A2 > 0.0, logA2, -np.inf)   # окно с точным нулём спектра -> SFM = 0
    mlog = logA2.mean(axis=1)
    amean = A2.mean(axis=1)
    sfm = np.exp(mlog) / amean
    sfm_mean, sfm_std = float(sfm.mean()), float(sfm.std(ddof=1))
    sfm_se = sfm_std / np.sqrt(M)
    sfm_nz_mean = float(sfm[sfm > 0].mean()) if np.any(sfm > 0) else float("nan")
    finite = np.isfinite(mlog)
    mean_logsfm = float(np.mean(mlog[finite] - np.log(amean[finite])))
    rngs = np.random.default_rng(SEED0 + 2000 + N)
    Y = -np.log(rngs.random((M, K2)))
    sfm_c = np.exp(np.log(Y).mean(axis=1)) / Y.mean(axis=1)
    scm, scs = float(sfm_c.mean()), float(sfm_c.std(ddof=1))
    ks_sfm = ks2(sfm, sfm_c)

    AX2 = np.abs(X) ** 2
    R = np.fft.ifft(AX2, axis=1).real
    r0 = R[:, 0]
    side = np.abs(R[:, 1:]).max(axis=1)
    pslr = side / r0
    db = 20.0 * np.log10(pslr)
    pslr_mean, pslr_std = float(pslr.mean()), float(pslr.std(ddof=1))
    db_mean, db_std = float(db.mean()), float(db.std(ddof=1))
    db_q = np.percentile(db, [5, 50, 95])
    vm = float(((R[:, 1:] / r0[:, None]) ** 2).mean())
    c_lnN = pslr_mean / np.sqrt(np.log(N) / N)
    c_2lnN = pslr_mean / np.sqrt(2 * np.log(N) / N)
    c_K2 = pslr_mean / np.sqrt(2 * np.log(K2) / N)          # эффективных лагов ~ N/2
    side_half = np.abs(R[:, 1:K2 + 1]).max(axis=1)
    dup_maxdev = float(np.max(np.abs(side - side_half)))     # r(N-m) = r(m) точно

    # --- п.6: масштабирование
    mean_abs = float(A.mean())
    cN = mean_abs / np.sqrt(N)
    c_ideal = float(np.sqrt(np.pi / 12))
    c_model = float(np.sqrt(np.pi * mu_ex / 4) / np.sqrt(N))

    # ================================ печать ================================
    print("\n[1] E|X_k|^2 vs N*sigma^2 (k != 0), контроль центрирования")
    print(f"  max_n |mean(w_n)| = {wmmax:.3g} (перестановка после нормировки центрирована точно)")
    print(f"  sigma^2 (выборочная дисперсия w) = {sig2:.8f}; (N+1)/(3(N-1)) = {sig2_th:.8f}")
    print(f"  N*sigma^2 = {mu_th:.6f}; N/3*(1+2/(N-1)) = {N / 3 * (1 + 2 / (N - 1)):.6f}")
    print(f"  E|X_k|^2 эмпирическое (по окнам и k) = {mu_emp:.6f}")
    print(f"  отношение  эмпирика/(N sigma^2) = {ratio1:.8f};  точное N/(N-1) = {N / (N - 1):.8f};  1/(N-1) = {1 / (N - 1):.8f}")
    print(f"  отношение к sigma^2*N^2/(N-1) = {mu_emp / mu_ex:.10f} (должно быть 1)")
    print(f"  max_k |X_0| = {x0:.2e} (DC-бин нулевой)")
    print(f"  разброс по k: m_k = mean_окна |X_k|^2; std_k(m_k/mu_ex - 1) = {float(pk_rel.std(ddof=1)):.5f}; "
          f"max_k |m_k/mu_ex - 1| = {float(np.abs(pk_rel).max()):.5f}")
    print(f"  ожидаемый масштаб шума по k: sqrt((R4-1)/M) = {np.sqrt((r4_mean - 1) / M):.5f}")

    print("\n[2] E|X_k|^4 / (E|X_k|^2)^2 vs 2 (Rayleigh-предел)")
    print(f"  агрегатное (mean|X|^4)/(mean|X|^2)^2 = {r4_agg:.6f}")
    print(f"  среднее по окнам от (mean_k|X|^4)/(mean_k|X|^2)^2 = {r4_mean:.6f} ± {r4_se:.5f} (SE)")
    print(f"  std по окнам = {r4w.std(ddof=1):.5f}; отклонение от 2: {r4_mean - 2:+.5f} ({100 * (r4_mean / 2 - 1):+.3f}%)")
    print(f"  диагностика комплексной гауссовости: |E X_1^2|/E|X|^2 = {diag2:.6f} (точно 0 для k=1); "
          f"|E X_(N/2)^2|/E|X|^2 = {diag_half:.6f} (точно 1: X_(N/2) веществен)")
    print(f"  точные нули спектра |X_k|=0 (k!=0): {nzeros} пар (окно,k); окон с нулём: {nzwin} из {M}")

    print("\n[3] Ковариации Re/Im X_k, X_l (k != l): ожидание 0; k-list =", klist)
    print(f"  z = rho*sqrt(M); M = {M}, пар компонент = {npairs}, ожидание sum z^2 = {npairs} ± {np.sqrt(2 * npairs):.1f}")
    for key, lab in [("rr", "Re_k -- Re_l, k<l"), ("ii", "Im_k -- Im_l, k<l"),
                     ("samek", "Re_k -- Im_k, одно k"), ("cross", "Re_k -- Im_l, k != l")]:
        n_, m_, s_, mx_, chi_, n3_ = corr[key]
        print(f"  {lab:24s}: n={n_:3d}  mean rho = {m_:+.5f}  std rho = {s_:.5f}  max|rho| = {mx_:.4f}  "
              f"chi2 = {chi_:.2f} (ожид. {n_})  #|z|>3: {n3_}")
    print(f"  ИТОГО все пары: chi2 = {chi2_corr:.2f} (df={npairs}, ожид. {npairs} ± {np.sqrt(2 * npairs):.1f}); "
          f"max|z| = {maxz:.2f}; #|z|>3 = {nz3}")
    print("  топ-5 |z|:", "; ".join(f"{ni}--{nj} z={z:+.2f}" for _, ni, nj, z in top5))
    print("  Re_k vs Im_k по отдельным k:", "; ".join(
        f"k={k}: z={Cc[i, nk + i] * np.sqrt(M):+.2f}" for i, k in enumerate(klist)))

    print("\n[4] max_{k != 0}|X_k| : эмпирика vs Gumbel/Rayleigh-модель")
    print(f"  E[max] = {emax:.5f} ± {se_max:.5f} (SE), std = {smax:.5f}")
    print(f"  квантили: 1% {qs[0]:.4f} | 5% {qs[1]:.4f} | 25% {qs[2]:.4f} | 50% {qs[3]:.4f} | "
          f"75% {qs[4]:.4f} | 95% {qs[5]:.4f} | 99% {qs[6]:.4f}")
    print(f"  sigma_m = sqrt(N*sigma^2/2) = {sigma_m:.6f};  s_exact = sqrt(mu_ex/2) = {s_ex:.6f}")
    print(f"  предсказание постановки sigma_m*sqrt(2 ln N) = {p_task:.5f};  коэф. E[max]/предск. = {emax / p_task:.5f}")
    print(f"  K=N-1: sqrt(2 ln K)*s = {p1:.5f} (ratio {emax / p1:.5f});  с +gamma/beta: {p3:.5f} (ratio {emax / p3:.5f})")
    print(f"  K=N/2: sqrt(2 ln K)*s = {p2:.5f} (ratio {emax / p2:.5f});  с +gamma/beta: {p4:.5f} (ratio {emax / p4:.5f})")
    print(f"  Gumbel фит по квантилям: u = {uq:.5f}, beta = {bq:.5f}, R^2 = {r2q:.6f}, KS = {Dq:.5f}")
    print(f"  Gumbel MLE:              u = {um:.5f}, beta = {bm:.5f}, KS = {Dm:.5f}")
    print(f"  теория K=N-1: u = {u_th1:.5f}, beta = {b_th1:.5f}, KS = {D_th1:.5f}")
    print(f"  теория K=N/2: u = {u_th2:.5f}, beta = {b_th2:.5f}, KS = {D_th2:.5f}")
    print(f"  из фита: E[max] = u+gamma*b = {uq + GAMMA * bq:.5f}; std = pi*b/sqrt(6) = {np.pi * bq / np.sqrt(6):.5f}")
    print("    квантильная сверка: p | эмпирика | q-fit | теория K=N-1 | теория K=N/2")
    for p in (0.05, 0.25, 0.5, 0.75, 0.95):
        yv = -np.log(-np.log(p))
        print(f"      {p:4.2f} | {np.percentile(mx, 100 * p):8.4f} | {uq + bq * yv:8.4f} | "
              f"{u_th1 + b_th1 * yv:8.4f} | {u_th2 + b_th2 * yv:8.4f}")
    print(f"  контроль iid Rayleigh: K=N/2={K2}: mean = {cm2:.5f}, std = {cs2:.5f}; "
          f"E[max]_перм/E[max]_контр = {emax / cm2:.5f}")
    print(f"                          K=N-1={K1}: mean = {cm1:.5f}, std = {cs1:.5f}; "
          f"E[max]_перм/E[max]_контр = {emax / cm1:.5f}")
    print(f"  KS(перм max, контроль K=N/2) = {ks_ctrl2:.5f};  KS(перм max, контроль K=N-1) = {ks_ctrl1:.5f}")
    hist_lines(mx, nbins=12, label="max|X_k|")

    print("\n[5] SFM и PSLR")
    print(f"  SFM: mean = {sfm_mean:.5f} ± {sfm_se:.5f} (SE); std = {sfm_std:.5f}; "
          f"min = {sfm.min():.4f}; max = {sfm.max():.4f}; квантили 5/50/95% = "
          f"{np.percentile(sfm, 5):.4f}/{np.percentile(sfm, 50):.4f}/{np.percentile(sfm, 95):.4f}")
    print(f"  окон с SFM = 0 (точный нуль спектра): {int(np.sum(sfm == 0))}; "
          f"mean по ненулевым = {sfm_nz_mean:.5f}")
    print(f"  exp(-gamma) = {np.exp(-GAMMA):.5f};  отклонение mean: {sfm_mean - np.exp(-GAMMA):+.5f} "
          f"({100 * (sfm_mean / np.exp(-GAMMA) - 1):+.2f}%)")
    print(f"  exp(mean log SFM) = {np.exp(mean_logsfm):.5f} vs e^-g*(1+1/(2K)) = "
          f"{np.exp(-GAMMA) * (1 + 1 / (2 * K2)):.5f} (K=N/2)")
    print(f"  контроль iid Exp(K=N/2): mean = {scm:.5f} ± {scs / np.sqrt(M):.5f}, std = {scs:.5f}; "
          f"модель e^-g*(1+(pi^2/12+1)/K) = {np.exp(-GAMMA) * (1 + (np.pi ** 2 / 12 + 1) / K2):.5f}")
    print(f"  KS(перм SFM, контроль iid) = {ks_sfm:.5f}")
    hist_lines(sfm, nbins=14, label="SFM")
    print(f"  PSLR (max_{{m != 0}}|r(m)|/r(0)): mean = {pslr_mean:.5f} ± {pslr_std / np.sqrt(M):.5f} (SE); "
          f"std = {pslr_std:.5f}; квантили 5/50/95% = "
          f"{np.percentile(pslr, 5):.4f}/{np.percentile(pslr, 50):.4f}/{np.percentile(pslr, 95):.4f}")
    print(f"  PSLR dB: mean = {db_mean:.3f}, std = {db_std:.3f}, квантили 5/50/95% = "
          f"{db_q[0]:.2f}/{db_q[1]:.2f}/{db_q[2]:.2f}")
    print(f"  масштабирование: cp1 = mean*sqrt(N/lnN) = {c_lnN:.4f};  cp2 = mean*sqrt(N/(2lnN)) = {c_2lnN:.4f}; "
          f"cp3 = mean*sqrt(N/(2ln(N/2))) = {c_K2:.4f}")
    print(f"  дубликаты лагов: max|r| = max_{{m=1..N/2}}|r(m)| (r(N-m)=r(m) точно), макс. откл. = {dup_maxdev:.2e}")
    print(f"  дисперсия лагов: mean_m (r(m)/r0)^2 = {vm:.6g};  *N = {vm * N:.4f} (модель 1/ N для iid)")
    hist_lines(db, nbins=10, label="PSLR dB")

    print("\n[6] Масштабирование mean|X|/sqrt(N)")
    print(f"  mean|X| = {mean_abs:.5f};  mean|X|/sqrt(N) = {cN:.6f}")
    print(f"  sqrt(pi/12) = {c_ideal:.6f};  отношение = {cN / c_ideal:.6f}")
    print(f"  Rayleigh-модель sqrt(pi*mu_ex/4)/sqrt(N) = {c_model:.6f};  отношение = {cN / c_model:.6f}")

    return dict(N=N, sig2=sig2, mu_th=mu_th, mu_ex=mu_ex, mu_emp=mu_emp, ratio1=ratio1, dev1=ratio1 - 1,
                pk_noise=float(pk_rel.std(ddof=1)), pk_noise_model=float(np.sqrt((r4_mean - 1) / M)),
                r4=r4_mean, r4_se=r4_se, r4_agg=r4_agg, diag2=diag2, diag_half=diag_half,
                nzeros=nzeros, nzwin=nzwin,
                chi2_corr=chi2_corr, npairs=npairs, maxz=maxz, nz3=nz3,
                emax=emax, se_max=se_max, smax=smax, p_task=p_task, coef_task=emax / p_task,
                p1=p1, p2=p2, p3=p3, p4=p4,
                uq=uq, bq=bq, Dq=Dq, um=um, bm=bm, Dm=Dm, D_th1=D_th1, D_th2=D_th2,
                cm2=cm2, cs2=cs2, cm1=cm1, cs1=cs1, ks_ctrl2=ks_ctrl2, ks_ctrl1=ks_ctrl1,
                sfm_mean=sfm_mean, sfm_se=sfm_se, sfm_std=sfm_std, sfm_nz_mean=sfm_nz_mean,
                mean_logsfm=mean_logsfm, scm=scm, scs=scs, ks_sfm=ks_sfm,
                pslr_mean=pslr_mean, pslr_std=pslr_std, db_mean=db_mean, db_std=db_std,
                c_lnN=c_lnN, c_2lnN=c_2lnN, c_K2=c_K2, dup_maxdev=dup_maxdev, vm=vm,
                mean_abs=mean_abs, cN=cN, c_ideal=c_ideal, c_model=c_model)


def summary(S):
    Ns = [s["N"] for s in S]
    print("\n" + "=" * 100)
    print("### СВОДНЫЕ ТАБЛИЦЫ")
    print("=" * 100)

    print("\nT1. E|X_k|^2 vs N*sigma^2 (k!=0)")
    print("| N | sigma^2 | N*sigma^2 | E|X|^2 эмпир. | отнош. | 1/(N-1) | шум по k (std) | модель шума |")
    print("|---|---|---|---|---|---|---|---|")
    for s in S:
        print(f"| {s['N']} | {s['sig2']:.6f} | {s['mu_th']:.4f} | {s['mu_emp']:.4f} | "
              f"{s['ratio1']:.6f} | {1 / (s['N'] - 1):.6f} | {s['pk_noise']:.5f} | {s['pk_noise_model']:.5f} |")
    print("(E|X|^2 эмпир. = mean|X|^2; она же = sigma^2 N^2/(N-1) — тождество Parseval)")

    print("\nT2. E|X_k|^4/(E|X_k|^2)^2")
    print("| N | агрегат | среднее по окнам ± SE | отклонение от 2 | |E X_1^2|/E|X|^2 (0) | |E X_(N/2)^2|/E|X|^2 (1) | нули спектра (окон) |")
    print("|---|---|---|---|---|---|---|")
    for s in S:
        print(f"| {s['N']} | {s['r4_agg']:.5f} | {s['r4']:.5f} ± {s['r4_se']:.5f} | "
              f"{200 * (s['r4'] / 2 - 1):+.3f}% | {s['diag2']:.5f} | {s['diag_half']:.5f} | "
              f"{s['nzeros']} ({s['nzwin']}) |")

    print("\nT3. Корреляции Re/Im компонент (ожидание 0)")
    print("| N | пар | chi2 (df=пар) | max\\|z\\| | #\\|z\\|>3 |")
    print("|---|---|---|---|---|")
    for s in S:
        print(f"| {s['N']} | {s['npairs']} | {s['chi2_corr']:.2f} | {s['maxz']:.2f} | {s['nz3']} |")

    print("\nT4. max_{k!=0}|X_k|")
    print("| N | E[max] ± SE | std | sigma_m*sqrt(2lnN) | коэф. | K=N-1: s*sqrt(2lnK) | ratio | K=N/2: s*(sqrt+gamma) | ratio |")
    print("|---|---|---|---|---|---|---|---|---|")
    for s in S:
        print(f"| {s['N']} | {s['emax']:.4f} ± {s['se_max']:.4f} | {s['smax']:.4f} | {s['p_task']:.4f} | "
              f"{s['coef_task']:.4f} | {s['p1']:.4f} | {s['emax'] / s['p1']:.4f} | {s['p4']:.4f} | {s['emax'] / s['p4']:.4f} |")

    print("\nT5. Gumbel-фиты max (квантильный и MLE) + контроль iid Rayleigh")
    print("| N | q-fit u / beta / KS | MLE u / beta / KS | KS теор. K=N-1 | KS теор. K=N/2 | iid K=N/2: mean±std | E/E_iid | KS(перм,iid) | iid K=N-1: mean | E/E_iid |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for s in S:
        print(f"| {s['N']} | {s['uq']:.4f} / {s['bq']:.4f} / {s['Dq']:.4f} | "
              f"{s['um']:.4f} / {s['bm']:.4f} / {s['Dm']:.4f} | {s['D_th1']:.4f} | {s['D_th2']:.4f} | "
              f"{s['cm2']:.4f}±{s['cs2']:.4f} | {s['emax'] / s['cm2']:.4f} | {s['ks_ctrl2']:.4f} | "
              f"{s['cm1']:.4f} | {s['emax'] / s['cm1']:.4f} |")

    print("\nT6. SFM и PSLR")
    print("| N | SFM mean ± SE | SFM std | e^-g | откл. | exp(mean log) | окон SFM=0 | контроль iid mean | KS(перм, iid) | PSLR mean | PSLR dB mean±std |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for s in S:
        print(f"| {s['N']} | {s['sfm_mean']:.5f} ± {s['sfm_se']:.5f} | {s['sfm_std']:.5f} | "
              f"{np.exp(-GAMMA):.5f} | {100 * (s['sfm_mean'] / np.exp(-GAMMA) - 1):+.2f}% | "
              f"{np.exp(s['mean_logsfm']):.5f} | {s['nzwin']} | {s['scm']:.5f} | {s['ks_sfm']:.4f} | "
              f"{s['pslr_mean']:.5f} | {s['db_mean']:.2f} ± {s['db_std']:.2f} |")

    print("\nT7. Масштабирование mean|X|/sqrt(N) и PSLR")
    print("| N | mean|X| | mean|X|/sqrt(N) | sqrt(pi/12) | ratio | модель | ratio | PSLR*cp2 | PSLR*cp3 (K=N/2) | PSLR*cp1 |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for s in S:
        print(f"| {s['N']} | {s['mean_abs']:.4f} | {s['cN']:.6f} | {s['c_ideal']:.6f} | {s['cN'] / s['c_ideal']:.6f} | "
              f"{s['c_model']:.6f} | {s['cN'] / s['c_model']:.6f} | {s['c_2lnN']:.4f} | {s['c_K2']:.4f} | {s['c_lnN']:.4f} |")

    invN = np.array([1.0 / s["N"] for s in S])
    r4s = np.array([s["r4"] for s in S])
    a, c = np.polyfit(invN, r4s, 1)
    c2 = float(np.sum(invN * (r4s - 2)) / np.sum(invN ** 2))
    print(f"\nФиты: R4(N) = {a:+.5f} + {c:+.5f}/N (свободный предел);  R4 = 2 + {c2:+.5f}/N (предел фиксирован = 2)")
    sm = np.array([s["sfm_mean"] for s in S])
    a2, c3 = np.polyfit(invN, sm, 1)
    K2 = np.array([s["N"] / 2 for s in S])
    c4 = float(np.sum((1 / K2) * (sm - np.exp(-GAMMA))) / np.sum((1 / K2) ** 2))
    print(f"SFM mean(N) = {a2:+.5f} + {c3:+.5f}/N (свободный предел);  = e^-g + {c4:+.5f}/K, K=N/2 (предел e^-g)")
    print(f"контроль iid SFM: отклонения mean от e^-g по N: " +
          "; ".join(f"N={s['N']}: {100 * (s['scm'] / np.exp(-GAMMA) - 1):+.2f}%" for s in S))
    print("PSLR-коэффициенты cp2 по N: " + "; ".join(f"{s['c_2lnN']:.4f}" for s in S) +
          " (rel ~ cp2*sqrt(2lnN/N))")
    print("PSLR-коэффициенты cp3 по N: " + "; ".join(f"{s['c_K2']:.4f}" for s in S) +
          " (rel ~ cp3*sqrt(2ln(N/2)/N), K_eff=N/2 из-за r(N-m)=r(m))")
    print(f"дисперсия лагов vm*N: " + "; ".join(f"{s['vm'] * s['N']:.4f}" for s in S) + " (модель 1 для iid)")
    print(f"mean|X|/sqrt(N): " + "; ".join(f"{s['cN']:.6f}" for s in S) +
          f"; sqrt(pi/12) = {np.sqrt(np.pi / 12):.6f}")


def main():
    print("=" * 100)
    print("E4: ансамблевая статистика спектров случайных перестановочных окон")
    print(f"numpy {np.__version__}, python {platform.python_version()}; M={M}; N={NS}; "
          f"seed = default_rng(20260913 + N)")
    print("окно: w = 2x/(N-1)-1, x — случайная равномерная перестановка 0..N-1; w центрировано")
    print("=" * 100)
    S = [run_N(N) for N in NS]
    summary(S)


if __name__ == "__main__":
    main()
