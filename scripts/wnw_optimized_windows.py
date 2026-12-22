#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F4 — «designer windows»: оптимизационный поиск перестановочных окон
с экстремальной спектральной плоскостностью (min max|X_k| / max SFM).

Окно: перестановка x чисел 0..N-1;  w_n = 2*x_n/(N-1) - 1 ∈ [-1,1];
центрирование тождественно: Σx = N(N-1)/2 ⇒ Σw = 0 ⇒ X_0 = 0 точно.

Метрики (k = 1..N-1; X = fft(w)):
  max|X|, mean|X|, min|X|;
  SFM = exp(mean log|X_k|²)/mean|X_k|² ∈ (0,1]  (плоскость ⟺ 1);
  CV = std|X|/mean|X| («непостоянство», у Rayleigh-шума 0.523);
  PSLR = max_{m≠0}|r(m)|/r(0), r = ifft(|X|²);
  floor L = sqrt(Σ_{k≠0}|X_k|²/(N-1)) — универсальный энергетический пол
  (равенство ⟺ |X_k| ≡ const по k≠0; для перестановок L фиксирован);
  excess = max|X|/L ≥ 1 — безразмерный «запас до плоскости».

Методы (цели peak = min max|X| и sfm = max SFM, отдельно; бюджеты по N — см. BUDGET):
  random search (1–2·10^5 сэмплов); hill climbing (случайные свопы, рестарты);
  steepest descent (полный обход всех N(N-1)/2 свопов, до локального оптимума; сотни–тысячи рестартов);
  simulated annealing (геом. охлаждение, T калибруется по медиане |Δ|);
  полировка: улучшение вторичной метрики при ограничении на первичную (Парето).

Эталоны: пила/реверс/bit-reversal/x^(x>>sh)/x^(x<<sh)/Rudin–Shapiro-ranking/
Legendre-perm B (N = p-1, p простое, для N=16, p=17); Chu (комплексный, perfect),
Frank–Zadoff (N=m²), Лежандр χ (длина p).

Артефакты: wnw_optimized_windows_results.txt (полный лог),
wnw_best_windows.json (метрики + перестановки), wnw_best_windows_N{N}_{peak|sfm}.npy.

Запуск: python3 ath/research/wnw_optimized_windows.py [--smoke]
Только numpy; все seed фиксированы, числа воспроизводимы.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

# ---------------------------------------------------------------- конфигурация
NS = [16, 32, 64]
SEED0 = 20260913

# Бюджеты по N (SD-рестарты почти бесплатны, поэтому их тысячи — это повышает шанс
# выйти за пределы локальных оптимумов; для N=16 бюджет увеличен дополнительно)
BUDGET = {
    16: dict(RAND_M=200_000, HC_RESTARTS=100, HC_STEPS=3000, STEEP_RESTARTS=20000,
             STEEP_MAXITER=500, SA_RUNS=40, SA_STEPS=40000),
    32: dict(RAND_M=100_000, HC_RESTARTS=60, HC_STEPS=2500, STEEP_RESTARTS=3000,
             STEEP_MAXITER=500, SA_RUNS=25, SA_STEPS=25000),
    64: dict(RAND_M=100_000, HC_RESTARTS=50, HC_STEPS=2000, STEEP_RESTARTS=200,
             STEEP_MAXITER=400, SA_RUNS=20, SA_STEPS=20000),
}
SA_T0_FACTOR, SA_TEND_FACTOR = 2.0, 0.02   # T0 = factor*med|Δ|, Tend = factor2*med|Δ|
EULER_GAMMA = 0.5772156649015329           # эталон SFM белого шума e^{-γ} = 0.56146

SMOKE = dict(RAND_M=2000, HC_RESTARTS=5, HC_STEPS=300, STEEP_RESTARTS=3,
             STEEP_MAXITER=40, SA_RUNS=3, SA_STEPS=2000)

BASE = os.path.dirname(os.path.abspath(__file__))
LOG = None


def emit(s=""):
    print(s)
    if LOG is not None:
        LOG.write(str(s) + "\n")
        LOG.flush()


def fm(x, nd=5):
    if x is None:
        return "n/a"
    x = float(x)
    if math.isnan(x):
        return "nan"
    return f"{x:.{nd}g}"


# ---------------------------------------------------------------- окна и метрики
def make_w(perm, N):
    return 2.0 * np.asarray(perm, dtype=float) / (N - 1.0) - 1.0


def is_perm(p):
    p = np.asarray(p)
    return np.array_equal(np.sort(p), np.arange(len(p)))


def build_P(N):
    """P[i, k] = exp(-2πi i k / N) — фазовая матрица для инкрементальных свопов."""
    k = np.arange(N)
    return np.exp(-2.0j * np.pi * np.outer(np.arange(N), k) / N)


def sfm_of_a2(a2):
    """SFM по массиву |X|² (без DC). a2: (..., M) — по последней оси."""
    with np.errstate(divide="ignore"):
        lg = np.log(a2)
    lg = np.where(a2 > 0, lg, -np.inf)
    return np.exp(lg.mean(axis=-1)) / a2.mean(axis=-1)


def floor_of_X(X):
    """sqrt(Σ_{k≠0}|X_k|²/(N-1)) — энергетический пол max|X| (равенство ⇔ плоскость)."""
    N = len(X)
    E = float(np.sum(np.abs(X) ** 2))            # = N*Σ|x|²
    return math.sqrt((E - abs(X[0]) ** 2) / (N - 1))


def full_metrics(perm_or_seq, complex_ok=False):
    """Полный набор метрик окна/последовательности (метрики по k = 1..N-1)."""
    x = np.asarray(perm_or_seq)
    N = len(x)
    if not complex_ok:
        x = make_w(x, N)          # перестановка -> окно w = 2x/(N-1)-1 ∈ [-1,1]
    X = np.fft.fft(x)
    A = np.abs(X)
    a = A[1:]
    a2 = a ** 2
    sfm = float(sfm_of_a2(a2))
    r = np.fft.ifft(A ** 2).real
    pslr = float(np.abs(r[1:]).max() / r[0])
    L = floor_of_X(X)
    d = dict(
        N=N, max_abs=float(a.max()), min_abs=float(a.min()), mean_abs=float(a.mean()),
        sfm=sfm, cv=float(a.std() / a.mean()), ptm=float(a.max() / a.mean()),
        max_over_min=float(a.max() / a.min()) if a.min() > 0 else float("inf"),
        pslr=pslr, pslr_excess=float(pslr * (N - 1)),
        floor=L, excess=float(a.max() / L),
        x0=float(abs(X[0])), energy=float(np.sum(A ** 2)),
    )
    if not complex_ok:
        d["is_perm"] = bool(is_perm(x))
        d["sum_w"] = float(x.sum())
    return d


def metrics_line(label, m, extra=""):
    return (f"| {label} | {m['max_abs']:.5g} | {m['mean_abs']:.5g} | {m['min_abs']:.5g} | "
            f"{m['sfm']:.5f} | {m['cv']:.4f} | {m['ptm']:.4f} | {m['excess']:.4f} | "
            f"{m['pslr']:.4f} | {extra} |")


# ---------------------------------------------------------------- цели поиска
def key_peak(X):
    return float(np.abs(X[1:]).max())


def key_sfm(X):
    a2 = (X.real ** 2 + X.imag ** 2)[1:]
    return float(-sfm_of_a2(a2))


def bkey_peak(buf):
    return np.abs(buf[:, 1:]).max(axis=1)


def bkey_sfm(buf):
    a2 = (buf.real ** 2 + buf.imag ** 2)[:, 1:]
    return -sfm_of_a2(a2)


KEYS = {"peak": (key_peak, bkey_peak), "sfm": (key_sfm, bkey_sfm)}


class State:
    __slots__ = ("N", "perm", "w", "X")

    def __init__(self, N, perm):
        self.N = N
        self.perm = np.asarray(perm, dtype=np.int64).copy()
        self.w = make_w(self.perm, N)
        self.X = np.fft.fft(self.w)

    def apply(self, i, j, Xnew):
        self.perm[i], self.perm[j] = self.perm[j], self.perm[i]
        self.w[i], self.w[j] = self.w[j], self.w[i]
        self.X = Xnew

    def resync(self):
        self.X = np.fft.fft(self.w)


def selftest_incremental(N, P, seed=1):
    rng = np.random.default_rng(seed)
    st = State(N, rng.permutation(N))
    i, j = (int(v) for v in rng.integers(N, size=2))
    if i == j:
        j = (j + 1) % N
    dX = (st.w[i] - st.w[j]) * (P[j] - P[i])
    w2 = st.w.copy()
    w2[i], w2[j] = w2[j], w2[i]
    err = float(np.abs((st.X + dX) - np.fft.fft(w2)).max())
    assert err < 1e-9, f"инкрементальная формула сломана: err={err}"
    return err


# ---------------------------------------------------------------- эталоны
def rev_bits(x, bits):
    r = 0
    for _ in range(bits):
        r = (r << 1) | (x & 1)
        x >>= 1
    return r


def rs_seq(N):
    """Rudin–Shapiro ±1 (рекурсия r(2n)=r(n), r(2n+1)=(-1)^n r(n))."""
    r = np.zeros(N, dtype=int)
    r[0] = 1
    for n in range(1, N):
        if n % 2 == 0:
            r[n] = r[n // 2]
        else:
            r[n] = ((-1) ** ((n - 1) // 2)) * r[(n - 1) // 2]
    return r


def rank_by_classes(sign_seq):
    """Ранжирование ±1-последовательности в перестановку 0..N-1:
    +1-класс — младшие ранги по порядку, -1-класс — старшие в обратном порядке
    (аналог Legendre-perm B; «B» — реверс второго класса)."""
    s = np.asarray(sign_seq)
    N = len(s)
    ip = np.where(s > 0)[0]
    im = np.where(s < 0)[0]
    x = np.empty(N, dtype=np.int64)
    x[ip] = np.arange(len(ip))
    x[im] = (N - 1) - np.arange(len(im))
    return x


def rank_by_classes_fwd(sign_seq):
    s = np.asarray(sign_seq)
    N = len(s)
    ip = np.where(s > 0)[0]
    im = np.where(s < 0)[0]
    x = np.empty(N, dtype=np.int64)
    x[ip] = np.arange(len(ip))
    x[im] = len(ip) + np.arange(len(im))
    return x


def legendre_chi(p):
    chi = np.zeros(p)
    for i in range(1, p):
        chi[i] = 1.0 if pow(i, (p - 1) // 2, p) == 1 else -1.0
    return chi


def legendre_permB(N):
    """Legendre-perm B длины N = p-1: ранжирование χ(1..N), класс -1 реверсирован."""
    p = N + 1
    chi = legendre_chi(p)
    return rank_by_classes(chi[1:])


def chu_seq(N):
    n = np.arange(N, dtype=float)
    ph = np.pi * n * n / N if N % 2 == 0 else np.pi * n * (n + 1) / N
    return np.exp(1j * ph)


def frank_seq(m):
    N = m * m
    idx = np.arange(N)
    i, j = idx // m, idx % m
    return np.exp(2j * np.pi * i * j / m)


def structured_seeds(N):
    """Детерминированные стартовые/эталонные окна (перестановки)."""
    out = {}
    x = np.arange(N)
    out["пила (identity)"] = x.copy()
    out["reversed"] = (N - 1) - x
    if N & (N - 1) == 0:
        m = int(math.log2(N))
        sh = m // 2
        out[f"bit-reversal (m={m})"] = np.array([rev_bits(i, m) for i in range(N)])
        out[f"x^(x>>{sh})"] = x ^ (x >> sh)
        out[f"x^(x<<{sh})"] = x ^ ((x << sh) & (N - 1))
    r = rs_seq(N)
    out["RS-perm A"] = rank_by_classes_fwd(r)
    out["RS-perm B"] = rank_by_classes(r)
    if N + 1 in (17, 37, 101, 197):      # p = N+1 простое
        out[f"Legendre-perm B (p={N + 1})"] = legendre_permB(N)
    return out


def floor_perm(N):
    """Точный энергетический пол перестановочного окна (формула, без FFT)."""
    E2 = 2.0 * N * (2 * N - 1) / (3 * (N - 1)) - N
    return math.sqrt(N * E2 / (N - 1)), E2


# ---------------------------------------------------------------- метод: random search
def random_search(N, M, seed, chunk=10000):
    rng = np.random.default_rng(seed)
    base = np.arange(N)
    peaks = np.empty(M)
    sfms = np.empty(M)
    best_peak = (np.inf, None)
    best_sfm = (-np.inf, None)
    pos = 0
    while pos < M:
        m = min(chunk, M - pos)
        perms = rng.permuted(np.broadcast_to(base, (m, N)), axis=1)
        W = make_w(perms, N)
        X = np.fft.fft(W, axis=1)
        A = np.abs(X[:, 1:])
        pk = A.max(axis=1)
        a2 = A * A
        sf = sfm_of_a2(a2)
        peaks[pos:pos + m] = pk
        sfms[pos:pos + m] = sf
        k = int(np.argmin(pk))
        if pk[k] < best_peak[0]:
            best_peak = (float(pk[k]), perms[k].copy())
        k = int(np.argmax(sf))
        if sf[k] > best_sfm[0]:
            best_sfm = (float(sf[k]), perms[k].copy())
        pos += m
    return dict(peaks=peaks, sfms=sfms, best_peak=best_peak, best_sfm=best_sfm)


# ---------------------------------------------------------------- метод: hill climbing
def hill_climb(N, P, key, restarts, steps, seed, inits=(), resync_every=1000):
    rng = np.random.default_rng(seed)
    best = (np.inf, None)
    nacc = 0
    for r in range(restarts):
        perm = np.array(inits[r]) if r < len(inits) else rng.permutation(N)
        st = State(N, perm)
        cur = key(st.X)
        for s in range(steps):
            if s and s % resync_every == 0:
                st.resync()
                cur = key(st.X)
            i = int(rng.integers(N))
            j = int(rng.integers(N))
            if i == j:
                continue
            nX = st.X + (st.w[i] - st.w[j]) * (P[j] - P[i])
            nv = key(nX)
            if nv < cur:
                st.apply(i, j, nX)
                cur = nv
                nacc += 1
        st.resync()
        cur = key(st.X)
        if cur < best[0]:
            best = (cur, st.perm.copy())
    return dict(best_key=best[0], best_perm=best[1], accepted=nacc)


# ---------------------------------------------------------------- метод: steepest descent
def steepest(N, P, key, bkey, restarts, max_iter, seed, inits=()):
    rng = np.random.default_rng(seed)
    iu, ju = np.triu_indices(N, 1)
    dP_all = P[ju] - P[iu]                     # (M, N) — кэш свопов
    best = (np.inf, None)
    iters = []
    for r in range(restarts):
        perm = np.array(inits[r]) if r < len(inits) else rng.permutation(N)
        st = State(N, perm)
        cur = key(st.X)
        it = 0
        while it < max_iter:
            dw = st.w[iu] - st.w[ju]
            buf = st.X[None, :] + dw[:, None] * dP_all
            vals = bkey(buf)
            k = int(np.argmin(vals))
            if not (vals[k] < cur - 1e-14 * max(1.0, abs(cur))):
                break
            st.apply(int(iu[k]), int(ju[k]), buf[k])
            cur = float(vals[k])
            it += 1
        st.resync()
        cur = key(st.X)
        iters.append(it)
        if cur < best[0]:
            best = (cur, st.perm.copy())
    return dict(best_key=best[0], best_perm=best[1], iters=iters)


# ---------------------------------------------------------------- метод: simulated annealing
def calibrate_delta(N, P, key, seed, n_win=8, n_prop=150):
    rng = np.random.default_rng(seed)
    ds = []
    for _ in range(n_win):
        st = State(N, rng.permutation(N))
        cur = key(st.X)
        for _ in range(n_prop):
            i = int(rng.integers(N))
            j = int(rng.integers(N))
            if i == j:
                continue
            nv = key(st.X + (st.w[i] - st.w[j]) * (P[j] - P[i]))
            ds.append(nv - cur)
    med = float(np.median(np.abs(ds)))
    return med if med > 0 else 1e-12


def anneal(N, P, key, runs, steps, T0, Tend, seed, inits=()):
    rng = np.random.default_rng(seed)
    alpha = (Tend / T0) ** (1.0 / (steps - 1))
    best = (np.inf, None)
    nacc = ntot = 0
    for r in range(runs):
        perm = np.array(inits[r]) if r < len(inits) else rng.permutation(N)
        st = State(N, perm)
        cur = key(st.X)
        run_best = cur
        run_best_perm = st.perm.copy()
        T = T0
        for s in range(steps):
            i = int(rng.integers(N))
            j = int(rng.integers(N))
            if i == j:
                continue
            nX = st.X + (st.w[i] - st.w[j]) * (P[j] - P[i])
            nv = key(nX)
            d = nv - cur
            ntot += 1
            if d <= 0 or rng.random() < math.exp(-d / T):
                st.apply(i, j, nX)
                cur = nv
                nacc += 1
                if cur < run_best:
                    run_best = cur
                    run_best_perm = st.perm.copy()
            T *= alpha
        st.resync()
        cur = key(st.X)
        if cur < run_best:
            run_best = cur
            run_best_perm = st.perm.copy()
        if run_best < best[0]:
            best = (run_best, run_best_perm.copy())
    return dict(best_key=best[0], best_perm=best[1], accept_rate=nacc / max(ntot, 1))


# ---------------------------------------------------------------- полировка (Парето)
def polish_peak_then_sfm(N, P, perm, max_iter=300, tol=1e-12):
    """min peak; среди свопов, не ухудшающих peak, максимизируем SFM."""
    iu, ju = np.triu_indices(N, 1)
    dP_all = P[ju] - P[iu]
    st = State(N, perm)
    cp = key_peak(st.X)
    cs = -key_sfm(st.X)
    for _ in range(max_iter):
        dw = st.w[iu] - st.w[ju]
        buf = st.X[None, :] + dw[:, None] * dP_all
        pk = bkey_peak(buf)
        ok = pk <= cp + tol * max(1.0, cp)
        if not np.any(ok):
            break
        sf = -bkey_sfm(buf)
        sf = np.where(ok, sf, -np.inf)
        k = int(np.argmax(sf))
        if not (sf[k] > cs + 1e-14):
            break
        st.apply(int(iu[k]), int(ju[k]), buf[k])
        cp = float(pk[k])
        cs = float(sf[k])
    return st


def polish_sfm_then_peak(N, P, perm, max_iter=300, tol=1e-12):
    """max SFM; среди свопов, не ухудшающих SFM, минимизируем peak."""
    iu, ju = np.triu_indices(N, 1)
    dP_all = P[ju] - P[iu]
    st = State(N, perm)
    cs = -key_sfm(st.X)
    cp = key_peak(st.X)
    for _ in range(max_iter):
        dw = st.w[iu] - st.w[ju]
        buf = st.X[None, :] + dw[:, None] * dP_all
        sf = -bkey_sfm(buf)
        ok = sf >= cs - tol * max(1.0, abs(cs))
        if not np.any(ok):
            break
        pk = bkey_peak(buf)
        pk = np.where(ok, pk, np.inf)
        k = int(np.argmin(pk))
        if not (pk[k] < cp - 1e-14 * max(1.0, cp)):
            break
        st.apply(int(iu[k]), int(ju[k]), buf[k])
        cs = float(sf[k])
        cp = float(pk[k])
    return st


# ---------------------------------------------------------------- главный прогон
def run_N(N, smoke, results):
    t_start = time.time()
    P = build_P(N)
    st_err = selftest_incremental(N, P)
    L_floor, E2 = floor_perm(N)
    emit("")
    emit("=" * 100)
    emit(f"### N = {N}   (пила-стол: L = {L_floor:.6f}, √N = {math.sqrt(N):.6f}, "
         f"L/√N = {L_floor / math.sqrt(N):.4f}; Σ|X|² = {N * E2:.4f} — инвариант)")
    emit("=" * 100)
    emit(f"self-test инкрементального свопа: max err = {st_err:.2e}")

    seeds_dict = structured_seeds(N)
    names_seed = list(seeds_dict.keys())
    inits_seed = list(seeds_dict.values())

    # --- эталоны/структурные окна
    emit("")
    emit("**Эталоны и структурные окна** (метрики по k=1..N-1):")
    emit("| окно | max\\|X\\| | mean\\|X\\| | min\\|X\\| | SFM | CV | max/mean | excess | PSLR | класс |")
    emit("|---|---|---|---|---|---|---|---|---|---|")
    seed_tab = []
    for name, p in zip(names_seed, inits_seed):
        m = full_metrics(p)
        seed_tab.append((name, m))
        emit(metrics_line(name, m, "перестановка"))
    refs = {}
    chu = chu_seq(N)
    refs["Chu (комплексн., perfect)"] = full_metrics(chu, complex_ok=True)
    if int(round(math.isqrt(N))) ** 2 == N:
        fz = frank_seq(int(round(math.isqrt(N))))
        refs["Frank–Zadoff (perfect)"] = full_metrics(fz, complex_ok=True)
    for p in (N - 1, N + 1):
        if p > 4 and all(p % q for q in range(2, int(p ** 0.5) + 1)):
            chi = legendre_chi(p)
            refs[f"Лежандр χ, p={p} (длина {p})"] = full_metrics(chi, complex_ok=True)
    for name, m in refs.items():
        emit(metrics_line(name, m, "эталон (другая структура/длина)"))
    # контроль Chu/FZ/Лежандр: плоскость
    dev_chu = float(np.max(np.abs(np.abs(np.fft.fft(chu))[1:] - math.sqrt(N))))
    emit(f"контроль эталонов: dev(Chu, √N) = {dev_chu:.2e} (по k≠0)")

    # --- бюджеты
    B = dict(SMOKE) if smoke else dict(BUDGET[N])
    emit("бюджеты: " + ", ".join(f"{k}={B[k]}" for k in ("RAND_M", "HC_RESTARTS", "HC_STEPS",
         "STEEP_RESTARTS", "STEEP_MAXITER", "SA_RUNS", "SA_STEPS")))

    # --- random search
    t0 = time.time()
    M = B["RAND_M"]
    rnd = random_search(N, M, seed=SEED0 + 10 * N + 1)
    dt = time.time() - t0
    pk, sf = rnd["peaks"], rnd["sfms"]
    emit("")
    emit(f"**Random search**: M = {M}, t = {dt:.2f} c")
    emit(f"- peak: mean = {pk.mean():.5f} ± {pk.std():.5f}, min = {pk.min():.5f}, "
         f"max = {pk.max():.5f}, квантили 0.1/1/50/99/99.9% = "
         f"{np.percentile(pk, 0.1):.4f}/{np.percentile(pk, 1):.4f}/{np.percentile(pk, 50):.4f}/"
         f"{np.percentile(pk, 99):.4f}/{np.percentile(pk, 99.9):.4f}")
    emit(f"- SFM:  mean = {sf.mean():.5f} ± {sf.std():.5f}, min = {sf.min():.5f}, "
         f"max = {sf.max():.5f}, квантили 0.1/1/50/99/99.9% = "
         f"{np.percentile(sf, 0.1):.5f}/{np.percentile(sf, 1):.5f}/{np.percentile(sf, 50):.5f}/"
         f"{np.percentile(sf, 99):.5f}/{np.percentile(sf, 99.9):.5f}")
    emit(f"- лучший random: peak = {rnd['best_peak'][0]:.5f}, SFM(в этом окне) = "
         f"{full_metrics(rnd['best_peak'][1])['sfm']:.5f}; лучший по SFM = {rnd['best_sfm'][0]:.5f}")
    emit(f"- эталон белого шума SFM → e^(-γ) = {math.exp(-EULER_GAMMA):.5f}; "
         f"Rayleigh CV = {math.sqrt(4 / math.pi - 1):.4f}")

    # --- hill climbing
    hc = {}
    for obj in ("peak", "sfm"):
        kf, _ = KEYS[obj]
        t0 = time.time()
        R = B["HC_RESTARTS"]
        S = B["HC_STEPS"]
        r = hill_climb(N, P, kf, R, S, seed=SEED0 + 10 * N + 2 + (obj == "sfm"),
                       inits=inits_seed)
        hc[obj] = r
        mm = full_metrics(r["best_perm"])
        emit("")
        emit(f"**Hill climbing ({obj}, {R}×{S} свопов)**: accepted = {r['accepted']}, "
             f"t = {time.time() - t0:.2f} c")
        emit("  " + metrics_line(f"HC-{obj}", mm, ""))

    # --- steepest descent
    stp = {}
    for obj in ("peak", "sfm"):
        kf, bkf = KEYS[obj]
        t0 = time.time()
        R = B["STEEP_RESTARTS"]
        IT = B["STEEP_MAXITER"]
        r = steepest(N, P, kf, bkf, R, IT, seed=SEED0 + 10 * N + 3 + (obj == "sfm"),
                     inits=inits_seed)
        stp[obj] = r
        mm = full_metrics(r["best_perm"])
        emit("")
        emit(f"**Steepest descent ({obj}, {R} рестартов, до {IT} итераций)**: "
             f"итераций по рестартам = {r['iters']}, t = {time.time() - t0:.2f} c")
        emit("  " + metrics_line(f"SD-{obj}", mm, ""))

    # --- annealing
    sa = {}
    for obj in ("peak", "sfm"):
        kf, _ = KEYS[obj]
        t0 = time.time()
        med = calibrate_delta(N, P, kf, seed=SEED0 + 10 * N + 4)
        T0, Tend = SA_T0_FACTOR * med, SA_TEND_FACTOR * med
        R = B["SA_RUNS"]
        S = B["SA_STEPS"]
        r = anneal(N, P, kf, R, S, T0, Tend, seed=SEED0 + 10 * N + 5 + (obj == "sfm"),
                   inits=inits_seed)
        sa[obj] = r
        mm = full_metrics(r["best_perm"])
        emit("")
        emit(f"**SA ({obj}, {R}×{S})**: med|Δ| = {med:.4g}, T0 = {T0:.4g} → {Tend:.4g}, "
             f"accept = {r['accept_rate']:.3f}, t = {time.time() - t0:.2f} c")
        emit("  " + metrics_line(f"SA-{obj}", mm, ""))

    # --- свод кандидатов, выбор лучших, полировка
    cands = {}
    cands["random/peak"] = rnd["best_peak"][1]
    cands["random/sfm"] = rnd["best_sfm"][1]
    for obj in ("peak", "sfm"):
        cands[f"HC/{obj}"] = hc[obj]["best_perm"]
        cands[f"SD/{obj}"] = stp[obj]["best_perm"]
        cands[f"SA/{obj}"] = sa[obj]["best_perm"]
    for name, p in zip(names_seed, inits_seed):
        cands[f"seed:{name}"] = p
    mets = {k: full_metrics(v) for k, v in cands.items()}
    best_peak_key = min(mets, key=lambda k: mets[k]["max_abs"])
    best_sfm_key = max(mets, key=lambda k: mets[k]["sfm"])

    pol1 = polish_peak_then_sfm(N, P, cands[best_peak_key])
    pol2 = polish_sfm_then_peak(N, P, cands[best_sfm_key])
    cands["polish(peak→sfm)"] = pol1.perm
    cands["polish(sfm→peak)"] = pol2.perm
    fin1 = steepest(N, P, *KEYS["peak"], 1, 500, seed=SEED0 + 10 * N + 6, inits=[pol1.perm])
    fin2 = steepest(N, P, *KEYS["sfm"], 1, 500, seed=SEED0 + 10 * N + 7, inits=[pol2.perm])
    cands["final-SD(peak)"] = fin1["best_perm"]
    cands["final-SD(sfm)"] = fin2["best_perm"]
    mets = {k: full_metrics(v) for k, v in cands.items()}
    best_peak_key = min(mets, key=lambda k: mets[k]["max_abs"])
    best_sfm_key = max(mets, key=lambda k: mets[k]["sfm"])

    emit("")
    emit("**Все кандидаты (свод)**:")
    emit("| кандидат | max\\|X\\| | SFM | CV | excess | PSLR | PSLR·(N-1) |")
    emit("|---|---|---|---|---|---|---|")
    for k in sorted(mets, key=lambda k: mets[k]["max_abs"]):
        m = mets[k]
        emit(f"| {k} | {m['max_abs']:.5f} | {m['sfm']:.5f} | {m['cv']:.4f} | "
             f"{m['excess']:.4f} | {m['pslr']:.4f} | {m['pslr_excess']:.4f} |")

    mbp = mets[best_peak_key]
    mbs = mets[best_sfm_key]
    frac_pk = float((pk < mbp["max_abs"]).mean())
    frac_sf = float((sf > mbs["sfm"]).mean())
    emit("")
    emit(f"**ИТОГ N={N}**:")
    emit(f"- лучшее по peak: {best_peak_key}: max|X| = {mbp['max_abs']:.5f} "
         f"(floor {L_floor:.5f}, excess {mbp['excess']:.4f}; лучше random-mean на "
         f"{100 * (1 - mbp['max_abs'] / pk.mean()):.1f}%, лучше лучшего из {M} случайных на "
         f"{100 * (1 - mbp['max_abs'] / pk.min()):.1f}%); SFM = {mbp['sfm']:.5f}, "
         f"PSLR = {mbp['pslr']:.4f}; доля случайных окон лучше: {frac_pk:.3g}")
    emit(f"- лучшее по SFM: {best_sfm_key}: SFM = {mbs['sfm']:.5f} "
         f"(e^-γ = {math.exp(-EULER_GAMMA):.5f}); max|X| = {mbs['max_abs']:.5f} "
         f"(excess {mbs['excess']:.4f}); PSLR = {mbs['pslr']:.4f}; доля случайных лучше: {frac_sf:.3g}")
    emit(f"- полы и масштабы: peak-пол L = {L_floor:.5f}, √N = {math.sqrt(N):.4f}; "
         f"PSLR-пол 1/(N-1) = {1 / (N - 1):.5f}; best/L = {mbp['max_abs'] / L_floor:.4f}; "
         f"best/√N = {mbp['max_abs'] / math.sqrt(N):.4f}; PSLR/(1/(N-1)) = "
         f"{mbp['pslr_excess']:.4f} (лучшее по peak), {mbs['pslr_excess']:.4f} (лучшее по SFM)")

    # --- сохранение
    suffix = "_smoke" if smoke else ""
    p1 = os.path.join(BASE, f"wnw_best_windows_N{N}_peak{suffix}.npy")
    p2 = os.path.join(BASE, f"wnw_best_windows_N{N}_sfm{suffix}.npy")
    np.save(p1, np.asarray(cands[best_peak_key], dtype=np.int64))
    np.save(p2, np.asarray(cands[best_sfm_key], dtype=np.int64))

    rec = dict(
        N=N, floor=L_floor, sqrtN=math.sqrt(N), E2=E2, budget=B,
        seeds={name: full_metrics(p) for name, p in zip(names_seed, inits_seed)},
        refs={name: m for name, m in refs.items()},
        random=dict(M=M, peak_mean=float(pk.mean()), peak_std=float(pk.std()),
                    peak_min=float(pk.min()),
                    sf_mean=float(sf.mean()), sf_std=float(sf.std()), sf_max=float(sf.max()),
                    best_peak=float(rnd["best_peak"][0]), best_sfm=float(rnd["best_sfm"][0])),
        hc={o: dict(best=float(hc[o]["best_key"]), accepted=int(hc[o]["accepted"]),
                    perm=list(map(int, hc[o]["best_perm"]))) for o in hc},
        steepest={o: dict(best=float(stp[o]["best_key"]),
                          perm=list(map(int, stp[o]["best_perm"]))) for o in stp},
        sa={o: dict(best=float(sa[o]["best_key"]), accept_rate=float(sa[o]["accept_rate"]),
                    perm=list(map(int, sa[o]["best_perm"]))) for o in sa},
        best_peak=dict(source=best_peak_key, metrics=mbp, perm=list(map(int, cands[best_peak_key]))),
        best_sfm=dict(source=best_sfm_key, metrics=mbs, perm=list(map(int, cands[best_sfm_key]))),
        all_candidates={k: dict(max_abs=mets[k]["max_abs"], sfm=mets[k]["sfm"],
                                excess=mets[k]["excess"], pslr=mets[k]["pslr"],
                                pslr_excess=mets[k]["pslr_excess"]) for k in mets},
        files=[os.path.basename(p1), os.path.basename(p2)],
        runtime_s=time.time() - t_start,
    )
    emit(f"- файлы: {os.path.basename(p1)}; {os.path.basename(p2)}")
    emit(f"- время секции: {time.time() - t_start:.1f} c")
    return rec


def main():
    global LOG
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="быстрый прогон (малые бюджеты)")
    args = ap.parse_args()

    suffix = "_smoke" if args.smoke else ""
    log_path = os.path.join(BASE, f"wnw_optimized_windows_results{suffix}.txt")
    LOG = open(log_path, "w", encoding="utf-8")
    emit("=" * 100)
    emit("F4: оптимизационный поиск перестановочных окон с максимальной плоскостностью")
    emit(f"numpy {np.__version__}, python {sys.version.split()[0]}; seed0 = {SEED0}; "
         f"smoke = {args.smoke}")
    emit(f"цели: min max|X_k| (peak) и max SFM; свопы пар элементов; окно w = 2x/(N-1)-1, x — перестановка")
    emit("=" * 100)

    results = {}
    for N in NS:
        results[str(N)] = run_N(N, args.smoke, results)

    # --- сводная таблица
    emit("")
    emit("=" * 100)
    emit("### СВОДКА")
    emit("=" * 100)
    emit("| N | пол L | √N | random peak mean±std (min) | лучший peak (источник) | excess | "
         "PSLR·(N-1) | лучший SFM (источник) | random SFM mean |")
    emit("|---|---|---|---|---|---|---|---|---|")
    for N in NS:
        r = results[str(N)]
        mbp = r['best_peak']['metrics']
        mbs = r['best_sfm']['metrics']
        emit(f"| {N} | {r['floor']:.4f} | {math.sqrt(N):.4f} | "
             f"{r['random']['peak_mean']:.3f}±{r['random']['peak_std']:.3f} "
             f"({r['random']['peak_min']:.3f}) | "
             f"{mbp['max_abs']:.4f} ({r['best_peak']['source']}) | {mbp['excess']:.4f} | "
             f"{mbp['pslr_excess']:.4f} | {mbs['sfm']:.5f} ({r['best_sfm']['source']}) | "
             f"{r['random']['sf_mean']:.4f} |")

    json_path = os.path.join(BASE, f"wnw_best_windows{suffix}.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(dict(seed0=SEED0, ns=NS, results=results), f, indent=1, ensure_ascii=False)
    emit("")
    emit(f"json: {os.path.basename(json_path)}; лог: {os.path.basename(log_path)}")
    LOG.close()


if __name__ == "__main__":
    main()
