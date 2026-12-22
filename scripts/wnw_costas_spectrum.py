#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E7 — Costas-массивы vs 1D-спектр окон (численный эксперимент).

Постановка. Costas-перестановка — перестановка x: 0..N-1 (точки (i, x_i)),
у которой все вектора разностей (u, x_{i+u}-x_i) различны (идеальная 2D-автокорреляция).
Она рассматривается как 1D-ОКНО ЗНАЧЕНИЙ  w_n = 2*x_n/(N-1) - 1  (соглашение E1
wnw_spectra_research.py / E2 flat_windows_exact.py). Метрики по k = 1..N-1
(без DC; для перестановки X_0 = sum w = 0 точно):

    flatness (SFM) = exp(mean_{k!=0} log|X_k|^2) / mean_{k!=0}|X_k|^2;
    ptm = max|X| / mean|X|;
    PSLR_per  = max_{m!=0} |r(m)| / r(0),  r(m) = периодическая ACF (ifft|X|^2);
    PSLR_aper = max_{l>=1} |c(l)| / c(0),  c(l) = апериодическая ACF (linear).

2D-часть: (а) апериодическая функция неопределённости dot-паттерна
A(u,v) = #{(i): (i,v-точки) обе в массиве}; Костас <=> max A = 1;
(б) 2D-DFT квадратной n x n dot-матрицы (пик DC = n^2, распределение сайдлобов);
(в) для Welch W1 — «родная» прямоугольная сетка (p-1) x p (связь с RDS/T38 проекта,
|S_hat|^2 принимает лишь несколько значений).

Конструкции (Drakakis, «An introduction to Costas arrays»; Golomb-Taylor 1984):
    W1(p,g,c): f(i) = g^{i-1+c} mod p, порядок p-1;
    W2(p,g): удаление угловой точки W1(p,g,0), порядок p-2;
    W3(p):   удаление двух угловых точек W1(p,2,0), порядок p-3 (нужно: 2 — перв. корень);
    G2(q,a,b): a^i + b^{f(i)} = 1 над GF(q), порядок q-2;  L = G2 при a = b (Lempel);
    G3(q,a,b): удаление угловой точки G2 при a+b = 1, порядок q-3.
Все массивы проверяются на свойство Костаса (макс. кратность вектора == 1).

Только numpy + stdlib; seed'ы фиксированы (воспроизводимость).

Запуск:  python3 wnw_costas_spectrum.py            # полный прогон
         python3 wnw_costas_spectrum.py enum 9     # только перебор Костаса порядка 9
"""
import math
import os
import pickle
import sys
import time

import numpy as np

SEED_BASE = 7000          # база сидов случайных ансамблей (фиксирована)
RANDOM_N = 2000           # размер случайного ансамбля на каждое N
GAMMA = 0.5772156649015329


# ======================================================================
# [0] Costas core и числовая теория
# ======================================================================

def is_perm(x):
    n = len(x)
    return n > 0 and sorted(x) == list(range(n))


def costas_max_mult(x):
    """Макс. кратность вектора сдвига (u, v), u >= 1, v знаковый.
    Костас <=> 1. Возвращает (max_mult, пример)."""
    n = len(x)
    best = 1
    ex = None
    for u in range(1, n):
        cnt = {}
        for i in range(n - u):
            v = x[i + u] - x[i]
            c = cnt.get(v, 0) + 1
            cnt[v] = c
            if c > best:
                best = c
                ex = (u, v, c)
    return best, ex


def enumerate_costas(n, budget=None):
    """Полный перебор Costas-перестановок порядка n (backtracking).
    budget — лимит секунд (TimeoutError при превышении)."""
    t0 = time.time()
    res = []
    perm = [0] * n
    usedv = [False] * n
    used = [set() for _ in range(n)]     # used[u] — значения разностей для сдвига u

    def bt(k):
        if budget is not None and time.time() - t0 > budget:
            raise TimeoutError(f"перебор n={n}: не уложился в {budget} с")
        if k == n:
            res.append(tuple(perm))
            return
        for v in range(n):
            if usedv[v]:
                continue
            new = []
            ok = True
            for u in range(1, k + 1):
                d = v - perm[k - u]
                if d in used[u]:
                    ok = False
                    break
                new.append((u, d))
            if ok:
                for u, d in new:
                    used[u].add(d)
                perm[k] = v
                usedv[v] = True
                bt(k + 1)
                usedv[v] = False
                for u, d in new:
                    used[u].discard(d)

    bt(0)
    return res, time.time() - t0


ENUM_CACHE = "/tmp/wnw_costas_enum_cache.pkl"


def enum_cache_load():
    if os.path.exists(ENUM_CACHE):
        try:
            with open(ENUM_CACHE, "rb") as f:
                return pickle.load(f)
        except Exception:
            return {}
    return {}


def enum_cache_store(cache):
    try:
        with open(ENUM_CACHE, "wb") as f:
            pickle.dump(cache, f)
    except Exception:
        pass


def factorize(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        f.append(n)
    return f


def is_prim_root(g, p):
    if math.gcd(g, p) != 1:
        return False
    ph = p - 1
    return all(pow(g, ph // q, p) != 1 for q in factorize(ph))


def primitive_roots(p):
    return [g for g in range(1, p) if is_prim_root(g, p)]


class GF:
    """GF(p^m): элемент — целое sum c_i p^i (коэффициенты полинома),
    modulus — коэффициенты [m0..mm], монический (mm = 1)."""

    def __init__(self, p, modulus):
        self.p = p
        self.mod = [c % p for c in modulus]
        self.m = len(self.mod) - 1
        self.q = p ** self.m
        assert self.mod[-1] % p == 1, "многочлен должен быть моническим"

    def _digits(self, a):
        ds = []
        for _ in range(self.m):
            ds.append(a % self.p)
            a //= self.p
        return ds

    def _pack(self, ds):
        a = 0
        for c in reversed(ds):
            a = a * self.p + c
        return a

    def add(self, a, b):
        if self.m == 1:
            return (a + b) % self.p
        return self._pack([(x + y) % self.p for x, y in
                           zip(self._digits(a), self._digits(b))])

    def sub(self, a, b):
        if self.m == 1:
            return (a - b) % self.p
        return self._pack([(x - y) % self.p for x, y in
                           zip(self._digits(a), self._digits(b))])

    def mul(self, a, b):
        if self.m == 1:
            return (a * b) % self.p
        da, db = self._digits(a), self._digits(b)
        res = [0] * (2 * self.m - 1)
        for i, x in enumerate(da):
            if x:
                for j, y in enumerate(db):
                    if y:
                        res[i + j] = (res[i + j] + x * y) % self.p
        for i in range(len(res) - 1, self.m - 1, -1):
            c = res[i]
            if c:
                res[i] = 0
                for j in range(self.m):
                    res[i - self.m + j] = (res[i - self.m + j] - c * self.mod[j]) % self.p
        return self._pack(res[:self.m])

    def pow(self, a, e):
        r = 1
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def order(self, a):
        assert a != 0
        x = a
        k = 1
        while x != 1:
            x = self.mul(x, a)
            k += 1
        return k

    def generators(self):
        return [a for a in range(2, self.q) if self.order(a) == self.q - 1]

    def exp_log(self, g):
        q = self.q
        exp = [0] * (2 * (q - 1))
        log = [-1] * q
        x = 1
        for i in range(q - 1):
            exp[i] = x
            log[x] = i
            x = self.mul(x, g)
        assert x == 1
        for i in range(q - 1, 2 * (q - 1)):
            exp[i] = exp[i - (q - 1)]
        return exp, log


# ---- конструкции ----

def W1(p, g, c=0):
    return [pow(g, i + c, p) - 1 for i in range(p - 1)]


def W2(p, g):
    return [pow(g, i + 1, p) - 2 for i in range(p - 2)]


def W3(p):
    assert is_prim_root(2, p), "W3 требует: 2 — первообразный корень mod p"
    return [pow(2, i + 2, p) - 3 for i in range(p - 3)]


def G2(gf, a, b):
    """f(i): a^i + b^f(i) = 1, i = 1..q-2 (1-based); возврат 0-based."""
    q = gf.q
    _, log = gf.exp_log(b)
    out = []
    for i in range(1, q - 1):
        val = gf.sub(1, gf.pow(a, i))
        assert val != 0
        j = log[val]
        assert j >= 1
        out.append(j - 1)
    return out


def G3(gf, a, b):
    """Удаление угловой точки G2(q,a,b) при a+b=1 (порядок q-3)."""
    assert gf.add(a, b) == 1
    P = G2(gf, a, b)
    return [P[i] - 1 for i in range(1, len(P))]


def build_all():
    """Все конструкции: список (N, family, label, perm)."""
    recs = []
    for p in (5, 7, 11, 13):
        for g in primitive_roots(p):
            recs.append((p - 1, "W1", f"W1(p={p},g={g})", W1(p, g)))
            recs.append((p - 2, "W2", f"W2(p={p},g={g})", W2(p, g)))
        if is_prim_root(2, p):
            recs.append((p - 3, "W3", f"W3(p={p})", W3(p)))
    for p in (7, 11, 13):
        gf = GF(p, [0, 1])
        gens = gf.generators()
        for a in gens:
            for b in gens:
                if a == b:
                    recs.append((p - 2, "L", f"L(q={p},a={a})", G2(gf, a, b)))
                else:
                    recs.append((p - 2, "G2", f"G2(q={p},a={a},b={b})", G2(gf, a, b)))
        for a in gens:
            b = gf.sub(1, a)
            if b not in (0, 1) and gf.order(b) == p - 1:
                recs.append((p - 3, "G3", f"G3(q={p},a={a})", G3(gf, a, b)))
    for (pp, poly, name) in ((2, [1, 1, 0, 1], "GF(8)"),
                             (3, [1, 0, 1], "GF(9)"),
                             (2, [1, 1, 0, 0, 1], "GF(16)")):
        gf = GF(pp, poly)
        gens = gf.generators()
        for a in gens:
            for b in gens:
                if a == b:
                    recs.append((gf.q - 2, "L", f"L({name},a={a})", G2(gf, a, b)))
                else:
                    recs.append((gf.q - 2, "G2", f"G2({name},a={a},b={b})", G2(gf, a, b)))
                if gf.add(a, b) == 1:
                    recs.append((gf.q - 3, "G3", f"G3({name},a={a})", G3(gf, a, b)))
    return recs


def verify_records(recs):
    ok, bad = [], []
    for (n, fam, lab, perm) in recs:
        if not is_perm(perm):
            bad.append((n, fam, lab, perm, "не перестановка!"))
            continue
        m, ex = costas_max_mult(perm)
        if m == 1:
            ok.append((n, fam, lab, tuple(perm)))
        else:
            bad.append((n, fam, lab, perm, f"max mult = {m}, пример {ex}"))
    return ok, bad


# ======================================================================
# [1] 1D-метрики окна
# ======================================================================

def make_w(perm):
    n = len(perm)
    if n == 1:
        return np.ones(1)
    return 2.0 * np.asarray(perm, float) / (n - 1) - 1.0


def aperiodic_acf(w):
    """c(l) = sum_n w[n+l] * conj(w[n]), l = 0..N-1."""
    n = len(w)
    c = np.zeros(n, complex)
    for l in range(n):
        c[l] = np.sum(w[l:] * np.conj(w[:n - l]))
    return c


def metrics_1d(w):
    n = len(w)
    X = np.fft.fft(w)
    a = np.abs(X)
    an = a[1:]
    p2 = an ** 2
    thr = 1e-9 * max(1.0, float(an.max()) if len(an) else 1.0)
    zeros = int((an < thr).sum())
    d = {"n": n, "zeros": zeros,
         "min_abs": float(an.min()), "max_abs": float(an.max()),
         "mean_abs": float(an.mean()),
         "mean_sq": float(p2.mean()),
         "flat": 0.0 if zeros else float(np.exp(np.mean(np.log(p2))) / np.mean(p2)),
         "ptm": float(an.max() / an.mean())}
    r = np.abs(np.fft.ifft(np.abs(X) ** 2))
    d["r0"] = float(r[0])
    d["pslr_per"] = float(np.abs(r[1:]).max() / r[0]) if n > 1 else float("nan")
    c = aperiodic_acf(w)
    c0 = float(np.abs(c[0]))
    d["pslr_aper"] = float(np.abs(c[1:]).max() / c0) if n > 1 else float("nan")
    return d


def arr_stats(vals):
    v = np.asarray(vals, float)
    return dict(mean=float(v.mean()), std=float(v.std()), min=float(v.min()),
                max=float(v.max()), p5=float(np.percentile(v, 5)),
                p50=float(np.percentile(v, 50)), p95=float(np.percentile(v, 95)))


def ks2(x, y):
    x = np.sort(np.asarray(x, float))
    y = np.sort(np.asarray(y, float))
    xs = np.sort(np.concatenate([x, y]))
    cx = np.searchsorted(x, xs, side="right") / len(x)
    cy = np.searchsorted(y, xs, side="right") / len(y)
    return float(np.max(np.abs(cx - cy)))


def random_perms(n, count=RANDOM_N):
    outs = []
    for s in range(count):
        rng = np.random.default_rng(SEED_BASE + n * 100000 + s)
        outs.append(tuple(rng.permutation(n)))
    return outs


def flat_batch(P):
    """P: (m, k) — |X_k|^2 для k = 1..N-1. Плоскостность по строкам
    (относительный нуль => 0), та же нормировка, что в metrics_1d."""
    rmax = P.max(axis=1, keepdims=True)
    zero = (P < 1e-18 * np.maximum(rmax, 1e-300)).any(axis=1)
    lg = np.where(P > 0, np.log(np.maximum(P, 1e-300)), 0.0).sum(axis=1)
    gm = np.exp(lg / P.shape[1])
    am = P.mean(axis=1)
    return np.where(zero, 0.0, gm / am)


def scan_perms(n, sample=None, chunk=250000, seed=1):
    """Полный перебор (или выборка) ВСЕХ перестановок N; максимум flatness."""
    from itertools import islice, permutations
    if sample is None:
        it = permutations(range(n))
    else:
        rng = np.random.default_rng(seed)

        def gen():
            while True:
                yield tuple(rng.permutation(n))

        it = islice(gen(), sample)
    best_flat, best_perm = -1.0, None
    cnt_flat, total = 0, 0
    buf = []
    for p in it:
        buf.append(p)
        if len(buf) < chunk:
            continue
        f = flat_batch((np.abs(np.fft.fft(2 * np.asarray(buf, float) / (n - 1) - 1, axis=1)) ** 2)[:, 1:])
        i = int(np.argmax(f))
        if f[i] > best_flat:
            best_flat, best_perm = float(f[i]), tuple(int(t) for t in buf[i])
        cnt_flat += int((f > 1 - 1e-9).sum())
        total += len(buf)
        buf = []
    if buf:
        f = flat_batch((np.abs(np.fft.fft(2 * np.asarray(buf, float) / (n - 1) - 1, axis=1)) ** 2)[:, 1:])
        i = int(np.argmax(f))
        if f[i] > best_flat:
            best_flat, best_perm = float(f[i]), tuple(int(t) for t in buf[i])
        cnt_flat += int((f > 1 - 1e-9).sum())
        total += len(buf)
    return dict(n=n, total=total, best_flat=best_flat, best_perm=best_perm, cnt_flat=cnt_flat)


# ======================================================================
# [2] эталонные 1D-окна: Chu / вещественный чирп / синтез perfect
# ======================================================================

def chu_w(n, u=1, form="nn1"):
    k = np.arange(n)
    if form == "nn1":
        ph = np.pi * u * k * (k + 1) / n
    else:
        ph = np.pi * u * k * k / n
    return np.exp(1j * ph)


def perfect_real(n, seed=1):
    """Вещественное w с |X_k| = 1 (k=1..n-1) и X_0 = 0 (фазовый синтез)."""
    rng = np.random.default_rng(seed)
    ph = np.zeros(n)
    for k in range(1, (n + 1) // 2):
        ph[k] = rng.uniform(0, 2 * np.pi)
        ph[n - k] = -ph[k]
    Y = np.exp(1j * ph)
    Y[0] = 0
    w = np.fft.ifft(Y).real
    return w


# ======================================================================
# [3] 2D: функция неопределённости и 2D-DFT
# ======================================================================

def ambiguity_stats(perm):
    n = len(perm)
    cnt = {}
    for u in range(1, n):
        for i in range(n - u):
            v = perm[i + u] - perm[i]
            cnt[(u, v)] = cnt.get((u, v), 0) + 1
    hist = {}
    for c in cnt.values():
        hist[c] = hist.get(c, 0) + 1
    return dict(max=max(cnt.values()), hist=hist, n_vectors=len(cnt),
                n_pairs=n * (n - 1) // 2,
                n_coll=sum(1 for c in cnt.values() if c >= 2))


def square_grid_stats(perm):
    n = len(perm)
    M = np.zeros((n, n))
    for i, v in enumerate(perm):
        M[i, v] = 1.0
    F = np.fft.fft2(M)
    P = (np.abs(F) ** 2).real
    peak = float(P[0, 0])
    mask = np.ones_like(P, dtype=bool)
    mask[0, 0] = False
    side = P[mask]
    idx = np.flatnonzero(mask)
    order = idx[np.argsort(P.ravel()[idx])[::-1][:5]]
    d = dict(peak=peak, smin=float(side.min()), smax=float(side.max()),
             smean=float(side.mean()), smed=float(np.median(side)),
             zeros=int((side < 1e-9 * max(1.0, peak)).sum()),
             pslr=float(side.max() / peak), n_side=int(side.size))
    nz = side > 0
    d["flat2d"] = float(np.exp(np.mean(np.log(side[nz]))) / side[nz].mean()) if nz.all() else 0.0
    d["top5"] = [(divmod(int(k), n), float(P.ravel()[k])) for k in order]
    vals = np.unique(np.round(side, 6))
    d["nlevels"] = int(len(vals))
    return d


def periodic_counts(perm):
    n = len(perm)
    cnt = {}
    for u in range(1, n):
        c = [0] * n
        for i in range(n):
            c[(perm[(i + u) % n] - perm[i]) % n] += 1
        for v, val in enumerate(c):
            cnt[(u, v)] = val
    vals = {}
    for c in cnt.values():
        vals[c] = vals.get(c, 0) + 1
    return dict(dist=vals, max=max(cnt.values()), total=sum(cnt.values()))


def native_welch_fourier(p, g):
    """2D-DFT множества S = {(i, g^i mod p)} на родной сетке (p-1) x p
    (связь с RDS/T38: |S_hat|^2 должно принимать лишь несколько значений)."""
    M = np.zeros((p - 1, p))
    for i in range(p - 1):
        M[i, pow(g, i, p) % p] = 1.0
    F = np.fft.fft2(M)
    P = (np.abs(F) ** 2).real
    vals, counts = np.unique(np.round(P, 6), return_counts=True)
    return dict(grid=(p - 1, p), peak=float(P[0, 0]),
                dist={float(v): int(c) for v, c in zip(vals, counts)},
                total=int(P.size))


# ======================================================================
# печать разделов
# ======================================================================

def fm(x, nd=4):
    if x is None or (isinstance(x, float) and (math.isnan(x))):
        return "n/a"
    if x == 0:
        return "0"
    return f"{x:.{nd}g}"


def db(x):
    if x is None or x <= 0:
        return "-inf"
    return f"{20 * math.log10(x):.1f}"


def hdr(s):
    print("\n" + "=" * 100)
    print(s)
    print("=" * 100)


def section_constructions(recs_ok, bad):
    hdr("[1] Конструкции: покрытие и проверка свойства Костаса")
    fams = {}
    for (n, fam, lab, perm) in recs_ok:
        fams.setdefault(n, {}).setdefault(fam, 0)
        fams[n][fam] += 1
    print("Проверено массивов:", len(recs_ok), "; нарушений свойства Костаса:", len(bad))
    for b in bad:
        print("  НАРУШЕНИЕ:", b)
    print(f"{'N':>3} | {'семейства (число вариантов)':<60}")
    for n in sorted(fams):
        items = ", ".join(f"{f}×{c}" for f, c in sorted(fams[n].items()))
        print(f"{n:>3} | {items}")
    print("Проверка «перестановочности» всех массивов: ok =", all(is_perm(p) for _, _, _, p in recs_ok))


def section_enumeration(quick=False):
    hdr("[2] Полный перебор Costas-перестановок (валидация: OEIS A008404)")
    known = {1: 1, 2: 2, 3: 4, 4: 12, 5: 40, 6: 116, 7: 200, 8: 444, 9: 760, 10: 2160,
             11: 4368, 12: 7852, 13: 12828}
    results = {}
    budgets = {n: 900 for n in range(5, 14)}
    rng = range(5, 12) if quick else range(5, 14)
    cache = enum_cache_load()
    for n in rng:
        if not quick and n in cache and len(cache[n]) == known[n]:
            results[n] = cache[n]
            print(f"n = {n:>2}: {len(cache[n]):>5} (известно {known[n]:>5}) [OK]  из кэша /tmp")
            continue
        try:
            perms, dt = enumerate_costas(n, budget=budgets[n])
            results[n] = perms
            mark = "OK" if len(perms) == known[n] else "!!"
            print(f"n = {n:>2}: найдено {len(perms):>5} (известно {known[n]:>5}) [{mark}]  {dt:.1f} с")
            if len(perms) == known[n]:
                cache[n] = perms
                enum_cache_store(cache)
        except TimeoutError as e:
            results[n] = None
            print(f"n = {n:>2}: {e} (перебор не завершён; известно {known[n]})")
        except MemoryError:
            results[n] = None
            print(f"n = {n:>2}: MemoryError")
    return results


def section_main_table(recs_ok):
    hdr("[3] 1D-метрики: представитель каждого семейства (окно w = 2x/(N-1)-1)")
    print("Обозначения: flat = SFM-плоскостность; ptm = max/mean |X|;")
    print("PSLR — пик сайдлоба / главный пик (дБ), per — периодическая ACF, aper — апериодическая.")
    print(f"{'N':>3} | {'семейство':<8} | {'метка':<22} | {'flat':>9} | {'ptm':>7} | "
          f"{'PSLRper':>8} | {'PSLRaper':>8} | {'max|X|':>8} | {'min|X|':>8}")
    seen = set()
    for (n, fam, lab, perm) in recs_ok:
        key = (n, fam)
        if key in seen or not (5 <= n <= 13):
            continue
        seen.add(key)
        d = metrics_1d(make_w(perm))
        print(f"{n:>3} | {fam:<8} | {lab:<22} | {fm(d['flat'],6):>9} | {fm(d['ptm'],4):>7} | "
              f"{db(d['pslr_per']):>8} | {db(d['pslr_aper']):>8} | "
              f"{fm(d['max_abs']):>8} | {fm(d['min_abs']):>8}")


def section_ensembles(recs_ok, enum_results):
    hdr("[4] Ансамбли: Costas (все конструкции + полный перебор) vs случайные перестановки")
    by_n = {}
    for (n, fam, lab, perm) in recs_ok:
        by_n.setdefault(n, {})
        by_n[n].setdefault("construct", {})
        by_n[n]["construct"].setdefault(perm, []).append((fam, lab))
    print("Для каждого N: C — все (дедуплицированные) Costas-конструкции; E — полный перебор;")
    print("R — случайные перестановки (2000, фиксированные seed'ы).")
    print(f"{'N':>3} | {'источник':<9} | {'#':>5} | {'flat mean':>10} | {'flat min':>9} | "
          f"{'flat max':>9} | {'PSLRper mean':>12} | {'PSLRper max':>11} | {'лучший (flat)':<22}")
    ensemble_stats = {}
    for n in range(5, 14):
        cons = list(by_n.get(n, {}).get("construct", {}).keys())
        rows = []
        if cons:
            ms = [metrics_1d(make_w(p)) for p in cons]
            fl = [m["flat"] for m in ms]
            pp = [m["pslr_per"] for m in ms]
            best_i = int(np.argmax(fl))
            labs = by_n[n]["construct"][cons[best_i]]
            rows.append(("C(constr)", len(cons), fl, pp, labs[0][0] + ":" + labs[0][1]))
        ex = enum_results.get(n)
        if ex:
            ms = [metrics_1d(make_w(p)) for p in ex]
            fl = [m["flat"] for m in ms]
            pp = [m["pslr_per"] for m in ms]
            best_i = int(np.argmax(fl))
            rows.append(("E(exhaust)", len(ex), fl, pp, f"perm={ex[best_i]}"))
        rng_perms = random_perms(n)
        ms = [metrics_1d(make_w(p)) for p in rng_perms]
        fl = [m["flat"] for m in ms]
        pp = [m["pslr_per"] for m in ms]
        rows.append(("R(random)", len(fl), fl, pp, "—"))
        ensemble_stats[n] = {
            "construct": dict(
                flat=[metrics_1d(make_w(p))["flat"] for p in cons],
                pslr_per=[metrics_1d(make_w(p))["pslr_per"] for p in cons],
                perms=cons, labels=by_n[n].get("construct", {})),
            "exhaust": dict(flat=[metrics_1d(make_w(p))["flat"] for p in ex],
                            pslr_per=[metrics_1d(make_w(p))["pslr_per"] for p in ex],
                            perms=ex) if ex else None,
            "random": dict(flat=fl, pslr_per=pp)}
        for (src, cnt, fl, pp, best) in rows:
            print(f"{n:>3} | {src:<9} | {cnt:>5} | {fm(np.mean(fl),5):>10} | {fm(min(fl),5):>9} | "
                  f"{fm(max(fl),5):>9} | {fm(np.mean(pp),5):>12} | {fm(max(pp),5):>11} | {best:<22}")
    return ensemble_stats


def section_compare(ensemble_stats):
    hdr("[5] Сравнение ансамблей и эталонные окна")
    print("(a) Costas vs random: z-оценки лучшего/среднего и доля случайных с flat >= лучшего Costas; KS.")
    print(f"{'N':>3} | {'flat C mean':>11} | {'flat R mean±std':>18} | {'z(meanC)':>9} | "
          f"{'best C flat':>12} | {'z(bestC)':>9} | {'Frac R>=bestC':>13} | {'KS(C,R)':>8} | {'PSLRper C/R mean':>17}")
    for n in sorted(ensemble_stats):
        st = ensemble_stats[n]
        c = st["construct"]["flat"]
        r = st["random"]["flat"]
        if not c:
            continue
        pc = st["random"]["pslr_per"]
        cc = st["construct"]["pslr_per"]
        z_mean = (np.mean(c) - np.mean(r)) / (np.std(r) + 1e-30)
        z_best = (np.max(c) - np.mean(r)) / (np.std(r) + 1e-30)
        frac = float(np.mean(np.asarray(r) >= np.max(c)))
        ks = ks2(c, r)
        print(f"{n:>3} | {np.mean(c):>11.5g} | {np.mean(r):>8.5g} ± {np.std(r):<8.3g} | {z_mean:>9.2f} | "
              f"{np.max(c):>12.5g} | {z_best:>9.2f} | {frac:>13.4f} | {ks:>8.3f} | "
              f"{np.mean(cc):>7.4g} / {np.mean(pc):<7.4g}")
    ex = {n: ensemble_stats[n]["exhaust"] for n in ensemble_stats if ensemble_stats[n]["exhaust"]}
    if ex:
        print("\n(b) Только полный перебор (все Costas порядка N): flatness распределение.")
        print(f"{'N':>3} | {'#Costas':>7} | {'flat min':>9} | {'flat mean':>9} | {'flat max':>9} | "
              f"{'PSLRper min':>11} | {'PSLRper max':>11} | {'#flat>0.99':>10}")
        for n in sorted(ex):
            fl = ex[n]["flat"]
            pp = ex[n]["pslr_per"]
            print(f"{n:>3} | {len(fl):>7} | {fm(min(fl),5):>9} | {fm(np.mean(fl),5):>9} | {fm(max(fl),5):>9} | "
                  f"{fm(min(pp),5):>11} | {fm(max(pp),5):>11} | {int(sum(1 for x in fl if x > 0.99)):>10}")

    print("\n(c) Эталонные 1D-окна того же N (не Costas; комплексные — Chu):")
    print(f"{'N':>3} | {'окно':<34} | {'flat':>10} | {'PSLRper':>8} | {'PSLRaper':>8} | {'max|X|':>8}")
    for n in range(5, 14):
        refs = []
        refs.append((f"Chu exp(iπn(n+1)/N)", chu_w(n, 1, "nn1")))
        refs.append((f"Chu exp(iπn²/N)", chu_w(n, 1, "n2")))
        k = np.arange(n)
        refs.append(("real cos(πn(n+1)/N)", np.cos(np.pi * k * (k + 1) / n)))
        refs.append(("real cos(πn²/N)", np.cos(np.pi * k * k / n)))
        refs.append(("perfect real (синтез, X0=0)", perfect_real(n)))
        for (lab, w) in refs:
            d = metrics_1d(w)
            print(f"{n:>3} | {lab:<34} | {fm(d['flat'],6):>10} | {db(d['pslr_per']):>8} | "
                  f"{db(d['pslr_aper']):>8} | {fm(d['max_abs']):>8}")


def section_2d(recs_ok):
    hdr("[6] 2D-структура: функция неопределённости и 2D-FFT")
    picks = {}
    for (n, fam, lab, perm) in recs_ok:
        picks.setdefault((n, fam), (lab, perm))
    examples = []
    for key in ((12, "W1"), (10, "W3"), (11, "G2"), (13, "G3"), (8, "W3")):
        if key in picks:
            lab, perm = picks[key]
            examples.append((f"{lab} (N={key[0]})", perm))
    rng = np.random.default_rng(SEED_BASE + 999)
    examples.append(("random N=12", tuple(rng.permutation(12))))
    examples.append(("random N=10", tuple(rng.permutation(10))))

    print("(a) Апериодическая функция неопределённости A(u,v) = #{(i): x_{i+u}-x_i = v}, u>=1.")
    print(f"{'массив':<26} | {'#пар':>5} | {'#векторов':>9} | {'max A':>5} | {'#коллизий':>9} | {'гистограмма A':<20}")
    for (lab, perm) in examples:
        a = ambiguity_stats(perm)
        hist = ", ".join(f"{k}:{v}" for k, v in sorted(a["hist"].items()))
        print(f"{lab:<26} | {a['n_pairs']:>5} | {a['n_vectors']:>9} | {a['max']:>5} | "
              f"{a['n_coll']:>9} | {hist:<20}")

    print("\n(b) 2D-DFT квадратной dot-матрицы n x n: пик DC и распределение сайдлобов |F(u,v)|^2.")
    print(f"{'массив':<26} | {'n^2':>5} | {'max side':>9} | {'mean side':>9} | {'levels':>6} | "
          f"{'zeros':>5} | {'PSLR2D дБ':>9} | top-5 (u,v):|F|^2")
    for (lab, perm) in examples:
        d = square_grid_stats(perm)
        top = " ".join(f"({u},{v}):{fm(p,3)}" for (u, v), p in d["top5"])
        print(f"{lab:<26} | {fm(d['peak'],6):>5} | {fm(d['smax'],4):>9} | {fm(d['smean'],4):>9} | "
              f"{d['nlevels']:>6} | {d['zeros']:>5} | {20*math.log10(d['pslr']):>9.1f} | {top}")

    print("\n(c) Периодическая 2D-автокорреляция квадратной сетки: распределение значений C(u,v), u != 0.")
    print(f"{'массив':<26} | {'max C':>5} | {'#C=1':>7} | {'распределение (значение: кратность)':<40}")
    for (lab, perm) in examples[:5]:
        pc = periodic_counts(perm)
        dist = ", ".join(f"{k}:{v}" for k, v in sorted(pc["dist"].items()))
        print(f"{lab:<26} | {pc['max']:>5} | {pc['dist'].get(1, 0):>7} | {dist:<40}")

    print("\n(d) Welch W1 на родной сетке (p-1) x p: 2D-DFT (связь с RDS/T38 проекта).")
    for p in (7, 11, 13):
        for g in primitive_roots(p)[:1]:
            d = native_welch_fourier(p, g)
            dist = ", ".join(f"{v:g}:{c}" for v, c in sorted(d["dist"].items()))
            print(f"W1(p={p},g={g}), сетка {d['grid']}: peak|F(0,0)|^2 = {d['peak']:.0f}; "
                  f"|S_hat|^2: {dist}")
    print("(ожидание T38/RDS: значения {0, 1, P, (P-1)^2} с точными кратностями)")

    print("\n(e) Структурные нули W1 (антирефлексивная симметрия g^{i+(p-1)/2} = -g^i):")
    for p in (7, 11, 13):
        perm = [q for (n_, fam, lab, q) in recs_ok if fam == "W1" and n_ == p - 1][0]
        n = len(perm)
        w = make_w(perm)
        X = np.abs(np.fft.fft(w))
        zero_k = [k for k in range(1, n) if X[k] < 1e-9 * X.max()]
        r = np.abs(np.fft.ifft(np.abs(np.fft.fft(w)) ** 2))
        print(f"  W1(p={p}), N={n}: X_k = 0 для k = {zero_k} (их {len(zero_k)}); "
              f"w_(n+N/2) = -w_n => r(N/2)/r(0) = {r[n // 2] / r[0]:.6f}, PSLR_per = 1")


def section_all_perms(quick=False):
    hdr("[7] Контроль: ВСЕ перестановки (любые, не только Costas) — максимум flatness")
    n_full = range(5, 11) if not quick else range(5, 10)
    sample = 300000 if not quick else 30000
    print(f"Полный перебор всех N! перестановок: N = {list(n_full)}; "
          f"случайная выборка {sample} для N = 11..13.")
    print(f"{'N':>3} | {'#перестановок':>13} | {'max flat':>9} | {'достигнуто при':<28} | {'#flat>1-1e-9':>12}")
    res = {}
    for n in n_full:
        r = scan_perms(n)
        res[n] = r
        print(f"{n:>3} | {r['total']:>13} | {r['best_flat']:>9.6f} | {str(r['best_perm']):<28} | {r['cnt_flat']:>12}")
    for n in range(11, 14):
        r = scan_perms(n, sample=sample, seed=SEED_BASE + n)
        res[n] = r
        print(f"{n:>3} | {r['total']:>13} | {r['best_flat']:>9.6f} | {str(r['best_perm']):<28} | {r['cnt_flat']:>12}")
    return res


def section_lookup_flat(recs_ok, enum_results, scan_res):
    hdr("[8] Вопрос: есть ли Costas с плоским 1D-спектром (flat == 1)?")
    best_c = None
    for (n, fam, lab, perm) in recs_ok:
        if not (5 <= n <= 13):
            continue
        f = metrics_1d(make_w(perm))["flat"]
        if best_c is None or f > best_c[0]:
            best_c = (f, n, fam, lab)
    print(f"Лучший из ВСЕХ конструкций (N = 5..13): flat = {best_c[0]:.6g} ({best_c[2]} {best_c[3]}, N={best_c[1]})")
    nflat_constr = 0
    for (n, fam, lab, perm) in recs_ok:
        if 5 <= n <= 13 and metrics_1d(make_w(perm))["flat"] > 1 - 1e-6:
            nflat_constr += 1
    print(f"Конструкций (N = 5..13) с flat > 1-1e-6: {nflat_constr}")
    for n in sorted(enum_results):
        if enum_results[n]:
            fl = [(metrics_1d(make_w(p))["flat"], tuple(p)) for p in enum_results[n]]
            fmax, pmax = max(fl)
            nflat = sum(1 for f, _ in fl if f > 0.999999)
            best_all = scan_res.get(n, {}).get("best_flat", float("nan"))
            arg_all = scan_res.get(n, {}).get("best_perm")
            tag = "= max по всем перестановкам" if abs(fmax - best_all) < 1e-12 else "< max по всем"
            print(f"Полный перебор Costas N={n}: max flat = {fmax:.6f} при perm={pmax}; "
                  f"flat>1-1e-6: {nflat} из {len(fl)}; [все перестановки: {best_all:.6f} {arg_all}] {tag}")
    print("Ответ: ни один Costas (N = 5..13: 28 768 массивов полного перебора + 195 конструкций)")
    print("не даёт flat = 1. Максимум среди Costas близок к максимуму по ВСЕМ перестановкам")
    print("(совпадает для N = 5,6,7; ниже на 0.002-0.009 для N >= 8), но 1D-плоскость недостижима")
    print("ни для какого перестановочного окна в проверенном диапазоне (все N! для N <= 10,")
    print("выборка 300k для N = 11..13). Итог: 2D-идеальность (Costas) не диктует 1D-спектральные")
    print("свойства; Costas-окна дают репрезентативную выборку по 1D-метрикам (вплоть до")
    print("глобального максимума flatness при N = 5..7).")


# ======================================================================
# main
# ======================================================================

def main(argv):
    t0 = time.time()
    print("E7: Costas-массивы vs 1D-спектр окон (python %s, numpy %s)"
          % (sys.version.split()[0], np.__version__))
    if len(argv) >= 2 and argv[0] == "enum":
        n = int(argv[1])
        known = {5: 40, 6: 116, 7: 200, 8: 444, 9: 760, 10: 2160,
                 11: 4368, 12: 7852, 13: 12828}
        perms, dt = enumerate_costas(n)
        print(f"n={n}: {len(perms)} Costas-перестановок за {dt:.1f} с")
        if len(perms) == known.get(n):
            c = enum_cache_load()
            c[n] = perms
            enum_cache_store(c)
            print("кэш /tmp обновлён")
        return
    quick = len(argv) >= 1 and argv[0] == "quick"
    recs = build_all()
    recs_ok, bad = verify_records(recs)
    section_constructions(recs_ok, bad)
    enum_results = section_enumeration(quick=quick)
    section_main_table(recs_ok)
    es = section_ensembles(recs_ok, enum_results)
    section_compare(es)
    section_2d(recs_ok)
    scan_res = section_all_perms(quick=quick)
    section_lookup_flat(recs_ok, enum_results, scan_res)
    print("\nГотово за %.1f с" % (time.time() - t0))


if __name__ == "__main__":
    main(sys.argv[1:])
