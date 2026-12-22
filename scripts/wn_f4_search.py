#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
WN-F4 — почти-плоские окна N = 16 и N = 32: вычислительное исследование.

Фазы (каждая — с собственным таймлимитом; чекпоинты после каждой фазы):
  0. Каталог конструкций: Zadoff-Chu (все q, включая gcd(q,N)>1), Frank-Zadoff (N=16),
     квадратичные фазы (Re/Im-проекции), Лежандр chi_p, m-последовательности, «почти-CAZAC».
  1. Случайные перестановки (swap-пространство): M выборок (N=16: 2e6, N=32: 8e5) —
     статистика спреда (max-min |X_k|, k!=0) и SFM; + гауссов эталон (SFM -> e^-gamma).
  2. Локальный поиск по перестановкам (swap-ходы): HC (random-pair), SA (геом. охлаждение),
     SD (steepest descent по всем парам); цели: max SFM / min спред / min peak;
     рестарты от случайных стартов + тёплые старты из wnw_best_windows_N*.npy.
  3. Целочисленный критерий плоскости T_d = tau: SD по D = max_d |s*T_d - target|;
     для N=32 tau=7600 (целое!) — проверяем, достижимо ли D=0.
  4. Проверка, артефакты: wn_f4_results.json, wn_f4_ckpt.json, wn_f4_search_run.txt (+ md-таблицы).

Конвенции (совместимы с wnw_*): x — перестановка 0..N-1; w = 2x/(N-1) - 1; X_k = fft(w);
метрики по k = 1..N-1 (DC исключён); SFM = exp(mean log|X|^2)/mean|X|^2; спред = max-min |X|.

Только numpy. Запуск:
  python3 ath/research/wn_f4_search.py            # полный прогон (~25 мин)
  python3 ath/research/wn_f4_search.py --smoke    # быстрый smoke (~1 мин)
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

SEED0 = 20260913
GAMMA = 0.5772156649015328606
E_GAMMA = math.exp(-GAMMA)
HERE = Path(__file__).resolve().parent

CFG = {
    16: dict(random_M=2_500_000, hc_restarts=1500, hc_steps=3000, sa_runs=180, sa_steps=40000,
             sd_restarts=300_000, sd_iters=400, int_restarts=3000, int_iters=200,
             int_sample=400_000, top_k=25),
    32: dict(random_M=1_000_000, hc_restarts=1200, hc_steps=2500, sa_runs=70, sa_steps=30000,
             sd_restarts=50_000, sd_iters=300, int_restarts=4000, int_iters=400,
             int_sample=200_000, top_k=25),
}
BUDGETS = {
    16: dict(const=120, random=180, hc=180, sa=300, sd=600, integer=150),
    32: dict(const=120, random=180, hc=120, sa=180, sd=600, integer=200),
}


def tau_of(N: int) -> float:
    """tau = N(3N^2 - 7N + 2)/12 (целевая константа циклических корреляций)."""
    return N * (3 * N * N - 7 * N + 2) / 12.0


def floor_L(N: int) -> float:
    """Точный энергетический пол max|X| >= L_N (равенство <=> плоскость)."""
    return N / (N - 1.0) * math.sqrt((N + 1.0) / 3.0)


class Log:
    def __init__(self, path: Path, append: bool = False):
        self.path = Path(path)
        self.f = open(self.path, 'a' if append else 'w', encoding='utf-8')
        self.t0 = time.monotonic()

    def __call__(self, msg: str = ''):
        line = f'[{time.monotonic() - self.t0:8.2f}s] {msg}'
        print(line)
        self.f.write(line + '\n')
        self.f.flush()

    def raw(self, s: str = ''):
        print(s)
        self.f.write(s + '\n')
        self.f.flush()

    def close(self):
        self.f.close()


def jf(v):
    """numpy/float -> json-safe."""
    if isinstance(v, (np.floating, float)):
        return float(v)
    if isinstance(v, (np.integer, int)):
        return int(v)
    if isinstance(v, np.ndarray):
        return [jf(t) for t in v.tolist()]
    if isinstance(v, dict):
        return {k: jf(t) for k, t in v.items()}
    if isinstance(v, (list, tuple)):
        return [jf(t) for t in v]
    return v


def qstats(a) -> dict:
    a = np.asarray(a, dtype=np.float64)
    if a.size == 0:
        return {'n': 0}
    qs = np.percentile(a, [0, 1, 10, 50, 90, 99, 100])
    return {'n': int(a.size), 'min': float(qs[0]), 'p1': float(qs[1]), 'p10': float(qs[2]),
            'median': float(qs[3]), 'p90': float(qs[4]), 'p99': float(qs[5]), 'max': float(qs[6]),
            'mean': float(a.mean()), 'std': float(a.std())}


# ---------------------------------------------------------------- метрики

def metrics_perm(x) -> dict:
    """Полные метрики перестановочного окна (прямой fft, без инкремента)."""
    x = np.asarray(x, dtype=np.int64)
    N = len(x)
    w = 2.0 * x / (N - 1) - 1.0
    X = np.fft.fft(w)
    A = np.abs(X)
    A1 = A[1:]
    E = float(np.sum(w * w))
    L = math.sqrt(N * E / (N - 1)) if E > 0 else 0.0
    A2 = A1 * A1
    sfm = float(np.exp(np.mean(np.log(np.maximum(A2, 1e-300)))) / np.mean(A2))
    r = np.real(np.fft.ifft(A * A))
    pslr = float(np.max(np.abs(r[1:])) / r[0]) if r[0] > 0 else float('nan')
    return {
        'N': int(N), 'max': float(A1.max()), 'min': float(A1.min()),
        'spread': float(A1.max() - A1.min()),
        'spread_norm': float((A1.max() - A1.min()) / A1.mean()),
        'mean': float(A1.mean()), 'sfm': sfm,
        'cv': float(A1.std() / A1.mean()),
        'maxmin': float(A1.max() / max(A1.min(), 1e-300)),
        'excess': float(A1.max() / L) if L > 0 else float('nan'),
        'pslr': pslr, 'energy': E, 'x0': float(abs(X[0])),
        'is_perm': bool(np.array_equal(np.sort(x), np.arange(N))),
    }


def metrics_seq(w, name: str, kind: str, params: str = '', note: str = '') -> dict:
    """Метрики произвольной (комплексной/вещественной) конструкции."""
    w = np.asarray(w)
    N = len(w)
    X = np.fft.fft(w)
    A = np.abs(X)
    A1 = A[1:]
    amax = float(A.max()) if A.size else 0.0
    tol = 1e-9 * max(amax, 1e-300)
    n_zero = int(np.sum(A1 <= tol))
    E = float(np.sum(np.abs(w) ** 2))
    tot = float(np.sum(A1 ** 2))
    L = math.sqrt(tot / (N - 1)) if N > 1 and tot > 0 else 0.0
    A2 = A1 * A1
    sfm = float(np.exp(np.mean(np.log(np.maximum(A2, 1e-300)))) / np.mean(A2)) if np.mean(A2) > 0 else 0.0
    r = np.fft.ifft(A * A)
    r0 = float(np.real(r[0]))
    pslr = float(np.max(np.abs(r[1:])) / r0) if r0 > 0 else float('nan')
    an = A1 / math.sqrt(N)
    distinct = sorted({round(float(v), 5) for v in an})
    return {
        'family': name.split()[0] if name.split() else name,
        'name': name, 'N': int(N), 'kind': kind, 'params': params, 'note': note,
        'x0': float(abs(X[0])), 'min': float(A1.min()) if A1.size else 0.0,
        'max': float(A1.max()) if A1.size else 0.0, 'mean': float(A1.mean()) if A1.size else 0.0,
        'spread': float(A1.max() - A1.min()) if A1.size else 0.0,
        'spread_norm': float((A1.max() - A1.min()) / A1.mean()) if A1.size and A1.mean() > 0 else 0.0,
        'sfm': sfm, 'cv': float(A1.std() / A1.mean()) if A1.size and A1.mean() > 0 else 0.0,
        'maxmin': float(A1.max() / max(A1.min(), 1e-300)) if A1.size else 0.0,
        'excess': float(A1.max() / L) if L > 0 else float('nan'),
        'pslr': pslr, 'energy': E, 'support': int(N - 1 - n_zero), 'n_zero': n_zero,
        'distinct_norm': distinct,
    }


# ---------------------------------------------------------------- top-list

class TopList:
    def __init__(self, size: int, minimize: bool):
        self.size = size
        self.minimize = minimize
        self.items: list = []
        self.keys: set = set()

    def _better(self, a, b):
        return a < b if self.minimize else a > b

    def offer(self, x, score, tag: str = '') -> bool:
        key = tuple(int(v) for v in x)
        if key in self.keys:
            return False
        if len(self.items) >= self.size and not self._better(score, self.items[-1]['score']):
            return False
        m = metrics_perm(x)
        self.keys.add(key)
        self.items.append({'x': [int(v) for v in x], 'score': float(score), 'metrics': m, 'tag': tag})
        self.items.sort(key=lambda z: z['score'], reverse=(not self.minimize))
        if len(self.items) > self.size:
            for r in self.items[self.size:]:
                self.keys.discard(tuple(r['x']))
            self.items = self.items[:self.size]
        return True

    def load(self, items):
        for it in items:
            key = tuple(int(v) for v in it['x'])
            if key in self.keys:
                continue
            self.keys.add(key)
            self.items.append(it)
        self.items.sort(key=lambda z: z['score'], reverse=(not self.minimize))
        self.items = self.items[:self.size]

    def dump(self):
        return self.items


# ---------------------------------------------------------------- state / moves

def make_state(x) -> dict:
    x = np.asarray(x, dtype=np.int64).copy()
    N = len(x)
    w = 2.0 * x / (N - 1) - 1.0
    P = np.exp(-2j * np.pi * np.outer(np.arange(N), np.arange(N)) / N)   # P[n,k]
    X = w @ P
    return {'x': x, 'w': w, 'P': P, 'X': X, 'N': N}


def resync(st):
    st['X'] = np.fft.fft(st['w'])


def do_swap(st, i: int, j: int):
    wi, wj = st['w'][i], st['w'][j]
    st['X'] = st['X'] + (wi - wj) * (st['P'][j] - st['P'][i])
    st['w'][i], st['w'][j] = wj, wi
    st['x'][i], st['x'][j] = st['x'][j], st['x'][i]


def cand_X(st, i: int, j: int):
    return st['X'] + (st['w'][i] - st['w'][j]) * (st['P'][j] - st['P'][i])


def score_from_A2(A2, goal: str) -> float:
    if goal == 'sfm':
        return -math.exp(float(np.mean(np.log(np.maximum(A2, 1e-300))))) / float(np.mean(A2))
    if goal == 'spread':
        A = np.sqrt(A2)
        return float(A.max() - A.min())
    if goal == 'peak':
        return float(A2.max())
    raise ValueError(goal)


def score_from_X(X, goal: str) -> float:
    A2 = X[1:].real ** 2 + X[1:].imag ** 2
    return score_from_A2(A2, goal)


def hill_climb(st, goal: str, steps: int, rng, deadline=None, resync_every: int = 5000):
    N = st['N']
    cur = score_from_X(st['X'], goal)
    for t in range(steps):
        if deadline is not None and (t & 1023) == 0 and time.monotonic() > deadline:
            break
        i = int(rng.integers(N))
        j = int(rng.integers(N))
        if i == j:
            continue
        s = score_from_X(cand_X(st, i, j), goal)
        if s < cur - 1e-15:
            do_swap(st, i, j)
            cur = s
        if (t + 1) % resync_every == 0:
            resync(st)
            cur = score_from_X(st['X'], goal)
    resync(st)
    return st


def anneal(st, goal: str, steps: int, rng, deadline=None, resync_every: int = 5000):
    """Геометрический отжиг; возвращает (best_x, best_score)."""
    N = st['N']
    deltas = []
    s0 = score_from_X(st['X'], goal)
    for _ in range(200):
        i = int(rng.integers(N))
        j = int(rng.integers(N))
        if i == j:
            continue
        deltas.append(abs(score_from_X(cand_X(st, i, j), goal) - s0))
    med = float(np.median(deltas)) if deltas else 1.0
    med = max(med, 1e-12)
    T0, Tend = 2.0 * med, 0.02 * med
    alpha = (Tend / T0) ** (1.0 / max(steps - 1, 1))
    T = T0
    cur = s0
    best_s, best_x = cur, st['x'].copy()
    for t in range(steps):
        if deadline is not None and (t & 1023) == 0 and time.monotonic() > deadline:
            break
        i = int(rng.integers(N))
        j = int(rng.integers(N))
        if i == j:
            T *= alpha
            continue
        s = score_from_X(cand_X(st, i, j), goal)
        d = s - cur
        if d <= 0.0 or rng.random() < math.exp(-d / max(T, 1e-300)):
            do_swap(st, i, j)
            cur = s
            if s < best_s:
                best_s, best_x = s, st['x'].copy()
        T *= alpha
        if (t + 1) % resync_every == 0:
            resync(st)
            cur = score_from_X(st['X'], goal)
    return best_x, best_s


def steepest(st, goal: str, max_iter: int, deadline=None, tol: float = 1e-12):
    """Steepest descent: за итерацию — полный обход пар, применяем лучший своп."""
    N = st['N']
    I, J = np.triu_indices(N, 1)
    for _ in range(max_iter):
        if deadline is not None and time.monotonic() > deadline:
            break
        c = st['w'][I] - st['w'][J]
        dP = st['P'][J] - st['P'][I]
        Xc = st['X'][None, :] + c[:, None] * dP
        A2 = Xc[:, 1:].real ** 2 + Xc[:, 1:].imag ** 2
        if goal == 'sfm':
            s = -np.exp(np.mean(np.log(np.maximum(A2, 1e-300)), axis=1)) / np.mean(A2, axis=1)
        elif goal == 'spread':
            A = np.sqrt(A2)
            s = A.max(axis=1) - A.min(axis=1)
        else:
            s = A2.max(axis=1)
        k = int(np.argmin(s))
        cur = score_from_X(st['X'], goal)
        if s[k] < cur - tol:
            do_swap(st, int(I[k]), int(J[k]))
        else:
            break
    resync(st)
    return st


# ---------------------------------------------------------------- целочисленный критерий

def integer_T(x, N: int):
    ds = np.arange(1, N)
    Xm = x[(np.arange(N)[:, None] + ds[None, :]) % N]
    return x @ Xm


def integer_sd(x0, N: int, scale: int, target: int, max_iter: int, deadline=None):
    """SD по D = max_d |scale*T_d - target| (T_d — целочисленные циклические корреляции)."""
    x = np.asarray(x0, dtype=np.int64).copy()
    I, J = np.triu_indices(N, 1)
    ds = np.arange(1, N)
    T = integer_T(x, N)
    best_D = int(np.abs(scale * T - target).max())
    best_x = x.copy()
    for _ in range(max_iter):
        if deadline is not None and time.monotonic() > deadline:
            break
        T = integer_T(x, N)
        base = scale * T - target
        p = I[:, None]
        q = J[:, None]
        dd = ds[None, :]
        a = (x[J] - x[I])[:, None]
        xp1 = x[(p + dd) % N]
        xq1 = x[(q + dd) % N]
        xm1 = x[(p - dd) % N]
        xm2 = x[(q - dd) % N]
        dT = a * (xp1 - xq1) + a * (xm1 - xm2)
        mask = (dd == ((J - I) % N)[:, None]) | (dd == ((I - J) % N)[:, None])
        dT = dT - (a ** 2) * mask
        D = np.abs(base[None, :] + scale * dT).max(axis=1)
        k = int(np.argmin(D))
        cur = int(np.abs(base).max())
        if D[k] < cur:
            i, j = int(I[k]), int(J[k])
            x[i], x[j] = x[j], x[i]
            if D[k] < best_D:
                best_D = int(D[k])
                best_x = x.copy()
        else:
            break
    T = integer_T(best_x, N)
    best_D = int(np.abs(scale * T - target).max())
    return best_x, best_D, T


def batch_D(xs, N: int, scale: int, target: int, chunk: int = 4000):
    out = np.empty(len(xs), dtype=np.int64)
    ds = np.arange(1, N)
    for s in range(0, len(xs), chunk):
        x = np.asarray(xs[s:s + chunk], dtype=np.int64)
        idx = (np.arange(N)[:, None] + ds[None, :]) % N          # (N, N-1)
        Xm = x[:, idx]                                          # (B, N, N-1)
        T = np.einsum('bn,bnd->bd', x, Xm)
        out[s:s + chunk] = np.abs(scale * T - target).max(axis=1)
    return out


# ---------------------------------------------------------------- случайная выборка

def run_random_sampling(N: int, M: int, rng, log: Log, chunk: int | None = None) -> dict:
    chunk = chunk or (20000 if N <= 16 else 15000)
    base = np.arange(N)
    stats = np.empty((M, 5), dtype=np.float64)
    top_sfm = TopList(40, False)
    top_spread = TopList(40, True)
    top_peak = TopList(20, True)
    done = 0
    while done < M:
        B = min(chunk, M - done)
        rows = np.tile(base, (B, 1))
        rng.permuted(rows, axis=1, out=rows)
        w = 2.0 * rows / (N - 1) - 1.0
        X = np.fft.fft(w, axis=1)
        A = np.abs(X[:, 1:])
        A2 = A * A
        mx = A.max(axis=1)
        mn = A.min(axis=1)
        mean = A.mean(axis=1)
        sfm = np.exp(np.mean(np.log(np.maximum(A2, 1e-300)), axis=1)) / np.mean(A2, axis=1)
        sl = slice(done, done + B)
        stats[sl, 0] = mx
        stats[sl, 1] = mn
        stats[sl, 2] = mx - mn
        stats[sl, 3] = sfm
        stats[sl, 4] = mean
        cand = np.unique(np.concatenate([np.argpartition(sfm, min(5, B - 1))[:5],
                                         np.argpartition(sfm, max(0, B - 6))[-5:]]))
        for ii in cand:
            top_sfm.offer(rows[ii], float(sfm[ii]), 'random')
        sp = mx - mn
        cand = np.unique(np.concatenate([np.argpartition(sp, min(5, B - 1))[:5],
                                         np.argpartition(sp, max(0, B - 6))[-5:]]))
        for ii in cand:
            top_spread.offer(rows[ii], float(sp[ii]), 'random')
        cand = np.argpartition(mx, 5)[:5]
        for ii in cand:
            top_peak.offer(rows[ii], float(mx[ii]), 'random')
        done += B
        if N >= 32 and done % (chunk * 20) == 0:
            log(f'random N={N}: {done}/{M}')
    mx = stats[:, 0]
    mn = stats[:, 1]
    sp = stats[:, 2]
    sfm = stats[:, 3]
    out = {
        'M': int(M),
        'max_abs': qstats(mx), 'min_abs': qstats(mn), 'spread': qstats(sp), 'sfm': qstats(sfm),
        'frac_spread_lt_1': float(np.mean(sp < 1.0)),
        'frac_spread_lt_0p5': float(np.mean(sp < 0.5)),
        'frac_spread_lt_0p2': float(np.mean(sp < 0.2)),
        'frac_spread_lt_0p1': float(np.mean(sp < 0.1)),
        'frac_sfm_gt_egamma': float(np.mean(sfm > E_GAMMA)),
        'frac_sfm_gt_0p9': float(np.mean(sfm > 0.9)),
        'frac_sfm_gt_0p99': float(np.mean(sfm > 0.99)),
        'frac_sfm_gt_0p999': float(np.mean(sfm > 0.999)),
        'corr_sfm_spread': float(np.corrcoef(sfm, sp)[0, 1]),
        'best_spread': float(sp.min()), 'best_sfm': float(sfm.max()), 'best_peak': float(mx.min()),
        'top_sfm': top_sfm.dump(), 'top_spread': top_spread.dump(), 'top_peak': top_peak.dump(),
    }
    return out


def run_random_gauss(N: int, M: int, rng) -> dict:
    w = rng.standard_normal((M, N))
    X = np.fft.fft(w, axis=1)
    A = np.abs(X[:, 1:])
    A2 = A * A
    sfm = np.exp(np.mean(np.log(np.maximum(A2, 1e-300)), axis=1)) / np.mean(A2, axis=1)
    sp = A.max(axis=1) - A.min(axis=1)
    return {'M': int(M), 'sfm': qstats(sfm), 'spread': qstats(sp)}


# ---------------------------------------------------------------- конструкции

def legendre_seq(p: int):
    w = np.zeros(p, dtype=np.float64)
    for n in range(1, p):
        w[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return w


def fz_seq(m: int):
    w = np.empty(m * m, dtype=np.complex128)
    for a in range(m):
        for b in range(m):
            w[a * m + b] = np.exp(2j * np.pi * a * b / m)
    return w


def find_mseq(m: int):
    """Находит m-последовательность периода 2^m - 1 (перебор пар отводов)."""
    L = (1 << m) - 1
    for a in range(0, m):
        for b in range(a + 1, m):
            start = tuple([1] + [0] * (m - 1))
            st = list(start)
            seq = []
            for _ in range(L):
                seq.append(st[0])
                fb = st[a] ^ st[b]
                st = st[1:] + [fb]
            if tuple(st) != start:
                continue
            full = True
            st = list(start)
            for _ in range(1, L):
                fb = st[a] ^ st[b]
                st = st[1:] + [fb]
                if tuple(st) == start:
                    full = False
                    break
            if full:
                return np.array(seq, dtype=np.int64)
    return None


def build_constructions(N: int) -> list:
    rows = []
    n = np.arange(N)
    for q in range(N):
        w = np.exp(1j * np.pi * q * n ** 2 / N)
        rows.append(metrics_seq(w, f'ZC-lit q={q}', 'complex',
                                params=f'gcd(q,N)={math.gcd(q, N)}',
                                note='лит. Chu e^{i pi q n^2/N}'))
    if N == 16:
        w = fz_seq(4)
        rows.append(metrics_seq(w, 'Frank-Zadoff m=4', 'complex', params='N=m^2', note='CAZAC (perfect)'))
    for q in (1, 2, 4):
        z = np.exp(1j * np.pi * q * n ** 2 / N)
        rows.append(metrics_seq(np.real(z), f'ReZC q={q}', 'real', params='cos(pi q n^2/N)'))
        rows.append(metrics_seq(np.imag(z), f'ImZC q={q}', 'real', params='sin(pi q n^2/N)'))
    for p in (17, 31):
        chi = legendre_seq(p)
        rows.append(metrics_seq(chi, f'Legendre period p={p}', 'real', params=f'chi_p (len {p})'))
        cut1 = chi[:N]
        cut2 = chi[1:N + 1] if p >= N + 1 else None
        if len(cut1) == N:
            rows.append(metrics_seq(cut1, f'Legendre cut[0:{N}]', 'real', params=f'p={p}'))
        if cut2 is not None and len(cut2) == N:
            rows.append(metrics_seq(cut2, f'Legendre cut[1:{N + 1}]', 'real', params=f'p={p}'))
    for m in (4, 5):
        seq = find_mseq(m)
        if seq is not None:
            w = 2.0 * seq - 1.0
            rows.append(metrics_seq(w, f'm-seq m={m}', 'real', params=f'period {2 ** m - 1}',
                                    note='|X_k|=sqrt(N+1) при k!=0 (точно)'))
    return rows


# ---------------------------------------------------------------- локальный поиск

def load_warm(N: int) -> list:
    warm = []
    for name in (f'wnw_best_windows_N{N}_sfm.npy', f'wnw_best_windows_N{N}_peak.npy'):
        p = HERE / name
        if p.exists():
            try:
                x = np.load(p)
                if len(x) == N and sorted(int(v) for v in x) == list(range(N)):
                    warm.append(x.copy())
            except Exception:
                pass
    return warm


def run_searches(N: int, cfg: dict, rng, warm: list, log: Log, deadline: float, tops: dict) -> dict:
    stats = {'hc': [], 'sa': [], 'sd': []}

    def sink(x, tag, kind):
        m = metrics_perm(x)
        tops['sfm'].offer(x, m['sfm'], tag)
        tops['spread'].offer(x, m['spread'], tag)
        tops['peak'].offer(x, m['max'], tag)
        stats[kind].append((m['sfm'], m['spread'], m['max'], tag))
        return m

    def bests_str():
        b = lambda t: tops[t].items[0]['metrics'] if tops[t].items else {}
        s = b('sfm'); sp = b('spread'); pk = b('peak')
        return (f"best sfm={s.get('sfm', float('nan')):.6f} spread={sp.get('spread', float('nan')):.6f} "
                f"peak={pk.get('max', float('nan')):.5f}")

    # --- HC
    n, steps = cfg['hc_restarts'], cfg['hc_steps']
    log(f'N={N} HC: restarts={n}, steps={steps}')
    for r in range(n):
        if time.monotonic() > deadline:
            log(f'HC N={N}: deadline, stop at {r}/{n}')
            break
        x0 = warm[r % len(warm)] if r < len(warm) else rng.permutation(N)
        goal = 'sfm' if r % 2 == 0 else 'spread'
        st = make_state(x0)
        hill_climb(st, goal, steps, rng, deadline)
        sink(st['x'].copy(), f'hc/{goal}/{r}', 'hc')
        if (r + 1) % 100 == 0:
            log(f'HC N={N}: {r + 1}/{n}   {bests_str()}')

    # --- SA
    n = cfg['sa_runs']
    log(f'N={N} SA: runs={n}, steps={cfg["sa_steps"]}')
    for r in range(n):
        if time.monotonic() > deadline:
            log(f'SA N={N}: deadline, stop at {r}/{n}')
            break
        x0 = warm[r % len(warm)] if r < len(warm) else rng.permutation(N)
        goal = 'sfm' if r % 2 == 0 else 'spread'
        st = make_state(x0)
        bx, bs = anneal(st, goal, cfg['sa_steps'], rng, deadline)
        sink(bx, f'sa/{goal}/{r}', 'sa')
        if (r + 1) % 10 == 0:
            log(f'SA N={N}: {r + 1}/{n}   {bests_str()}')

    # --- SD
    goals = ['sfm'] * 4 + ['spread'] * 4 + ['peak'] * 2
    n = cfg['sd_restarts']
    log(f'N={N} SD: restarts={n}, iters<={cfg["sd_iters"]}')
    for r in range(n):
        if time.monotonic() > deadline:
            log(f'SD N={N}: deadline, stop at {r}/{n}')
            break
        goal = goals[r % len(goals)]
        if r < len(warm):
            x0 = warm[r]
        elif r % 5 == 2:
            # интенсификация: возмущение лучшего окна текущей цели
            if goal == 'sfm' and tops['sfm'].items:
                src = tops['sfm'].items[0]['x']
            elif goal == 'spread' and tops['spread'].items:
                src = tops['spread'].items[0]['x']
            elif tops['peak'].items:
                src = tops['peak'].items[0]['x']
            else:
                src = None
            if src is None:
                x0 = rng.permutation(N)
            else:
                x0 = np.array(src, dtype=np.int64)
                for _ in range(int(rng.integers(1, 4))):
                    a, b = (int(v) for v in rng.integers(0, N, 2))
                    if a != b:
                        x0[a], x0[b] = x0[b], x0[a]
        else:
            x0 = rng.permutation(N)
        st = make_state(x0)
        steepest(st, goal, cfg['sd_iters'], deadline)
        sink(st['x'].copy(), f'sd/{goal}/{r}', 'sd')
        if (r + 1) % 2000 == 0:
            log(f'SD N={N}: {r + 1}/{n}   {bests_str()}')

    # --- полировка верхушек
    pol = []
    for tag in ('sfm', 'spread'):
        for it in tops[tag].items[:6]:
            pol.append(it['x'])
    log(f'N={N} polish: {len(pol)} стартов x (sfm,spread)')
    for x0 in pol:
        for goal in ('sfm', 'spread'):
            if time.monotonic() > deadline:
                break
            st = make_state(x0)
            steepest(st, goal, cfg['sd_iters'], deadline)
            sink(st['x'].copy(), f'polish/{goal}', 'sd')
    log(f'N={N} поиск завершён: {bests_str()}')

    out = {}
    for kind, arr in stats.items():
        if not arr:
            continue
        sf = np.array([a[0] for a in arr])
        sp = np.array([a[1] for a in arr])
        mx = np.array([a[2] for a in arr])
        out[kind] = {'n': int(len(arr)), 'sfm': qstats(sf), 'spread': qstats(sp), 'max': qstats(mx),
                     'frac_spread_lt_1': float(np.mean(sp < 1.0)),
                     'frac_spread_lt_0p5': float(np.mean(sp < 0.5)),
                     'frac_spread_lt_0p2': float(np.mean(sp < 0.2)),
                     'frac_spread_lt_0p1': float(np.mean(sp < 0.1))}
    return out


# ---------------------------------------------------------------- печать таблиц

def md_row(cells) -> str:
    return '| ' + ' | '.join('' if c is None else str(c) for c in cells) + ' |'


def emit_constructions_md(rows, log: Log, N: int):
    log.raw(f'\n### Конструкции N={N} (фактические вычисления)\n')
    hdr = ['name', 'N', 'kind', 'params', 'min|X|', 'max|X|', 'spread', 'spread/mean', 'SFM',
           'excess', 'PSLR', 'zeros(k≠0)', 'distinct |X|/√N']
    log.raw(md_row(hdr))
    log.raw(md_row(['---'] * len(hdr)))
    for r in rows:
        log.raw(md_row([r['name'], r['N'], r['kind'], r['params'],
                        f"{r['min']:.6g}", f"{r['max']:.6g}", f"{r['spread']:.6g}",
                        f"{r['spread_norm']:.4g}", f"{r['sfm']:.6g}",
                        (f"{r['excess']:.6g}" if math.isfinite(r['excess']) else 'inf'),
                        f"{r['pslr']:.4g}", r['n_zero'],
                        '; '.join(f'{v:.4g}' for v in r['distinct_norm'])]))
    log.raw('')


def emit_best_md(tops: dict, log: Log, N: int):
    log.raw(f'\n### Лучшие окна N={N}\n')
    hdr = ['goal', 'tag', 'max|X|', 'min|X|', 'спред', 'спред/mean', 'SFM', 'excess', 'PSLR', 'x']
    log.raw(md_row(hdr))
    log.raw(md_row(['---'] * len(hdr)))
    for goal in ('sfm', 'spread', 'peak'):
        if not tops[goal].items:
            continue
        it = tops[goal].items[0]
        m = it['metrics']
        log.raw(md_row([goal, it['tag'], f"{m['max']:.6f}", f"{m['min']:.6f}",
                        f"{m['spread']:.6f}", f"{m['spread_norm']:.4f}", f"{m['sfm']:.6f}",
                        f"{m['excess']:.5f}", f"{m['pslr']:.5f}", str(it['x'])]))
    log.raw('')


# ---------------------------------------------------------------- main

def save_json(path: Path, obj):
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(jf(obj), f, ensure_ascii=False, indent=1)


def main():
    ap = argparse.ArgumentParser(description='WN-F4: почти-плоские окна N=16 и N=32')
    ap.add_argument('--smoke', action='store_true')
    ap.add_argument('--minutes', type=float, default=55.0)
    ap.add_argument('--seed', type=int, default=SEED0)
    ap.add_argument('--log', type=str, default=str(HERE / 'wn_f4_search_run.txt'))
    ap.add_argument('--resume', action='store_true')
    args = ap.parse_args()

    t_start = time.monotonic()
    log = Log(Path(args.log))
    log(f'WN-F4 start: seed={args.seed}, smoke={args.smoke}, minutes={args.minutes}')
    log(f'e^-gamma = {E_GAMMA:.9f}; L(16)={floor_L(16):.6f}, L(32)={floor_L(32):.6f}; '
        f'tau(16)={tau_of(16):.6f} (целое? {float(tau_of(16)).is_integer()}), '
        f'tau(32)={tau_of(32):.3f} (целое? {float(tau_of(32)).is_integer()})')
    rng = np.random.default_rng(args.seed)
    global_deadline = t_start + args.minutes * 60.0

    ckpt_path = HERE / 'wn_f4_ckpt.json'
    results = {'seed': args.seed, 'smoke': args.smoke, 'e_gamma': E_GAMMA,
               'floors': {16: floor_L(16), 32: floor_L(32)},
               'tau': {16: tau_of(16), 32: tau_of(32)}, 'times': {}, 'done': {}}
    resume_data = None
    if args.resume and ckpt_path.exists():
        try:
            with open(ckpt_path, encoding='utf-8') as f:
                resume_data = json.load(f)
            log(f'resume: чекпоинт найден ({ckpt_path.name}), done={resume_data.get("done")}')
        except Exception as e:
            log(f'resume: не удалось прочитать чекпоинт: {e}')

    # self-check инкрементального свопа
    x = np.random.default_rng(7).permutation(16)
    st = make_state(x)
    err0 = float(np.max(np.abs(st['X'] - np.fft.fft(st['w']))))
    rng_chk = np.random.default_rng(8)
    for _ in range(1000):
        i, j = rng_chk.integers(0, 16, 2)
        if i != j:
            do_swap(st, int(i), int(j))
    err1 = float(np.max(np.abs(st['X'] - np.fft.fft(st['w']))))
    log(f'self-check: |X_state - fft| = {err0:.2e} (init), {err1:.2e} (после 1000 свопов)')

    for N in (16, 32):
        cfg = dict(CFG[N])
        bud = dict(BUDGETS[N])
        if args.smoke:
            cfg.update(random_M=20000 if N == 16 else 10000, hc_restarts=10, hc_steps=300,
                       sa_runs=2, sa_steps=2000, sd_restarts=40, sd_iters=60,
                       int_restarts=8, int_iters=40, int_sample=20000)
            bud = {k: 40 for k in bud}
        log(f'\n================ N = {N} ================')
        log(f'конфиг: {cfg}')
        if resume_data and resume_data.get('done', {}).get(f'const_{N}'):
            results[f'N{N}'] = resume_data['results'][f'N{N}']
            rows = resume_data['results'][f'N{N}'].get('constructions', [])
            log('const: взято из чекпоинта')
        else:
            t0 = time.monotonic()
            rows = build_constructions(N)
            results[f'N{N}'] = {'constructions': rows}
            results['times'][f'const_{N}'] = time.monotonic() - t0
            results['done'][f'const_{N}'] = True
            log(f'constructions N={N}: {len(rows)} строк за {time.monotonic() - t0:.2f}s')
            emit_constructions_md(rows, log, N)
            save_json(ckpt_path, {'results': results, 'done': results['done']})

        # --- random
        if resume_data and resume_data.get('done', {}).get(f'random_{N}'):
            results[f'N{N}']['random'] = resume_data['results'][f'N{N}']['random']
            log('random: взято из чекпоинта')
        else:
            t0 = time.monotonic()
            rd = run_random_sampling(N, cfg['random_M'], rng, log)
            gauss = run_random_gauss(N, 100_000, rng)
            rd['gauss'] = gauss
            results[f'N{N}']['random'] = rd
            results['times'][f'random_{N}'] = time.monotonic() - t0
            results['done'][f'random_{N}'] = True
            log(f'random N={N}: M={cfg["random_M"]} за {time.monotonic() - t0:.2f}s; '
                f'best spread={rd["best_spread"]:.4f}, best sfm={rd["best_sfm"]:.6f}, '
                f'frac(spread<1)={rd["frac_spread_lt_1"]:.2e}')
            save_json(ckpt_path, {'results': results, 'done': results['done']})

        # --- поиск
        pd = min(global_deadline, time.monotonic() + bud['hc'] + bud['sa'] + bud['sd'])
        tops = {'sfm': TopList(cfg['top_k'], False), 'spread': TopList(cfg['top_k'], True),
                'peak': TopList(cfg['top_k'], True)}
        if resume_data and f'search_{N}' in resume_data.get('results', {}).get(f'N{N}', {}):
            prev = resume_data['results'][f'N{N}']['search']
            for g in tops:
                tops[g].load(prev['tops'].get(g, []))
            log('search: tops восстановлены из чекпоинта')
        warm = load_warm(N)
        log(f'тёплые старты: {len(warm)} окон из wnw_best_windows_N{N}_*.npy')
        t0 = time.monotonic()
        sstats = run_searches(N, cfg, rng, warm, log, pd, tops)
        results[f'N{N}']['search'] = {'tops': {g: tops[g].dump() for g in tops}, 'stats': sstats}
        results['times'][f'search_{N}'] = time.monotonic() - t0
        results['done'][f'search_{N}'] = True
        save_json(ckpt_path, {'results': results, 'done': results['done']})
        emit_best_md(tops, log, N)
        for g in tops:
            if tops[g].items:
                np.save(HERE / f'wn_f4_best_N{N}_{g}.npy',
                        np.array(tops[g].items[0]['x'], dtype=np.int64))
        log(f'search N={N}: {time.monotonic() - t0:.1f}s')

        # --- целочисленный критерий
        if resume_data and resume_data.get('done', {}).get(f'integer_{N}'):
            results[f'N{N}']['integer'] = resume_data['results'][f'N{N}']['integer']
        else:
            t0 = time.monotonic()
            idl = min(global_deadline, time.monotonic() + bud['integer'])
            tau = tau_of(N)
            if abs(tau - round(tau)) < 1e-9:
                scale, target = 1, int(round(tau))
            else:
                scale, target = 12, int(round(12 * tau))
            log(f'integer N={N}: scale={scale}, target={target} (D = max_d |{scale}*T_d - {target}|)')
            int_top = TopList(15, True)
            axd = None
            n_ir = cfg['int_restarts']
            for r in range(n_ir):
                if time.monotonic() > idl:
                    log(f'integer N={N}: deadline, stop at {r}/{n_ir}')
                    break
                x0 = warm[r % len(warm)] if r < len(warm) else rng.permutation(N)
                bx, bD, T = integer_sd(x0, N, scale, target, cfg['int_iters'], idl)
                int_top.offer(bx, float(bD), f'int/{r}')
                if (r + 1) % 100 == 0:
                    log(f'integer N={N}: {r + 1}/{n_ir}, best D={int_top.items[0]["score"]:.0f}')
            # случайная выборка D
            Ms = cfg['int_sample']
            xs = np.tile(np.arange(N), (Ms, 1))
            rng.permuted(xs, axis=1, out=xs)
            Ds = batch_D(xs, N, scale, target)
            out = {
                'scale': scale, 'target': target,
                'n_restarts': n_ir, 'top': int_top.dump(),
                'random_D': qstats(Ds), 'frac_random_D0': float(np.mean(Ds == 0)),
                'best_D': float(int_top.items[0]['score']) if int_top.items else None,
            }
            if int_top.items:
                bx = np.array(int_top.items[0]['x'], dtype=np.int64)
                T = integer_T(bx, N)
                out['best_T'] = [int(v) for v in T]
                out['best_metrics'] = metrics_perm(bx)
                out['best_deficits'] = [int(v) for v in np.abs(scale * T - target)]
            results[f'N{N}']['integer'] = out
            results['times'][f'integer_{N}'] = time.monotonic() - t0
            results['done'][f'integer_{N}'] = True
            save_json(ckpt_path, {'results': results, 'done': results['done']})
            log(f'integer N={N}: best D={out["best_D"]}, random D stats={out["random_D"]}')

    # --- финальная сводка
    log('\n================ СВОДКА ================')
    log(f'e^-gamma = {E_GAMMA:.6f}')
    for N in (16, 32):
        rd = results[f'N{N}'].get('random', {})
        if rd:
            log(f'N={N}: random M={rd["M"]}: спред median={rd["spread"]["median"]:.4f} '
                f'p1={rd["spread"]["p1"]:.4f} min={rd["spread"]["min"]:.4f}; '
                f'SFM median={rd["sfm"]["median"]:.4f} (e^-gamma={E_GAMMA:.4f}); '
                f'frac(spread<1)={rd["frac_spread_lt_1"]:.2e}')
        tops = results[f'N{N}'].get('search', {}).get('tops', {})
        for g in ('sfm', 'spread', 'peak'):
            if tops.get(g):
                it = tops[g][0]
                m = it['metrics']
                log(f'N={N} best {g}: spred={m["spread"]:.6f} SFM={m["sfm"]:.8f} '
                    f'max={m["max"]:.6f} excess={m["excess"]:.5f} tag={it["tag"]} x={it["x"]}')
    results['times']['total'] = time.monotonic() - t_start
    log(f'все времена (с): {json.dumps(jf(results["times"]))}')
    save_json(HERE / 'wn_f4_results.json', results)
    # отдельный файл лучших окон (требование задания)
    best = {}
    for N in (16, 32):
        best[f'N{N}'] = results[f'N{N}'].get('search', {}).get('tops', {})
    save_json(HERE / 'wn_f4_best_windows.json', best)
    log('артефакты: wn_f4_results.json, wn_f4_best_windows.json, wn_f4_ckpt.json')
    log.close()


if __name__ == '__main__':
    main()
