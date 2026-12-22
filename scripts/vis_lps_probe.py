#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS-LPS / probe — разведка чисел для листа LPS (X^{13,5}, X^{5,13}, Пэли, циркулянты).

Только печать: точные спектры, мультиплотности, хвост |λ|, границы, отношения.
Запуск: /usr/local/bin/python3.14 ath/research/vis_lps_probe.py
"""
from __future__ import annotations

import math
import time

import numpy as np

# ---------------------------------------------------------------- LPS (копия
# функций из ath/research/ramanujan_graphs.py — тот же рецепт)


def sqrt_m1(q):
    for i in range(1, q):
        if i * i % q == q - 1:
            return i
    raise ValueError("no sqrt(-1) mod %d" % q)


def reps_four_squares(p):
    reps = []
    r = math.isqrt(p)
    evens = [v for v in range(-r, r + 1) if v % 2 == 0]
    for a1 in evens:
        for a2 in evens:
            for a3 in evens:
                s = p - a1 * a1 - a2 * a2 - a3 * a3
                if s <= 0:
                    continue
                a0 = math.isqrt(s)
                if a0 * a0 == s and a0 % 2 == 1:
                    reps.append((a0, a1, a2, a3))
    return reps


def mat_mul(M, N, q):
    a, b, c, d = M
    e, f, g, h = N
    return ((a * e + b * g) % q, (a * f + b * h) % q,
            (c * e + d * g) % q, (c * f + d * h) % q)


def mat_norm(M, q):
    a, b, c, d = (x % q for x in M)
    for v in (a, b, c, d):
        if v:
            inv = pow(v, q - 2, q)
            return ((a * inv) % q, (b * inv) % q, (c * inv) % q, (d * inv) % q)
    raise ValueError("zero matrix")


def lps_generators(p, q):
    i = sqrt_m1(q)
    gens = set()
    for (a0, a1, a2, a3) in reps_four_squares(p):
        M = ((a0 + i * a1) % q, (a2 + i * a3) % q,
             (-a2 + i * a3) % q, (a0 - i * a1) % q)
        gens.add(mat_norm(M, q))
    return sorted(gens)


def build_group(gens, q):
    idm = (1, 0, 0, 1)
    idx = {idm: 0}
    order = [idm]
    head = 0
    while head < len(order):
        g = order[head]
        head += 1
        for s in gens:
            h = mat_norm(mat_mul(g, s, q), q)
            if h not in idx:
                idx[h] = len(order)
                order.append(h)
    return order, idx


def lps_build(p, q):
    reps = reps_four_squares(p)
    gens = lps_generators(p, q)
    order, idx = build_group(gens, q)
    N = len(order)
    d = len(gens)
    A = np.zeros((N, N))
    for s in gens:
        for x in range(N):
            A[x, idx[mat_norm(mat_mul(order[x], s, q), q)]] += 1.0
    return dict(reps=reps, gens=gens, N=N, d=d, A=A)


def show_spectrum(A, d, label):
    t0 = time.time()
    ev = np.linalg.eigvalsh(A)
    N = A.shape[0]
    mask = np.abs(np.abs(ev) - d) < 1e-7
    nontr = ev[~mask]
    lam = float(np.max(np.abs(nontr)))
    bound = 2.0 * math.sqrt(d - 1)
    sym = np.abs(np.sort(ev) + np.sort(ev)[::-1]).max()
    print(f"\n=== {label}: N = {N}, d = {d}, eigvalsh {time.time()-t0:.2f}s")
    print(f"  max нетрив. |lambda| = {lam:.12f}; 2sqrt(d-1) = {bound:.12f}; "
          f"отн. = {lam/bound:.6f}; зазор = {bound-lam:.12f}")
    print(f"  Sum lambda = {float(ev.sum()):.3e}; Sum lambda^2 = {float((ev**2).sum()):.6f} "
          f"(= N*d = {N*d}); |sort(ev)+sort(ev)[::-1]|max = {sym:.2e}")
    # уникальные значения и кратности
    vals, cnts = np.unique(np.round(ev, 8), return_counts=True)
    print(f"  различных значений (round 8) = {len(vals)}")
    order = np.argsort(-np.abs(nontr))
    top = nontr[order[:24]]
    tvals, tcnts = np.unique(np.round(top, 8), return_counts=True)
    print("  top-24 |lambda| нетрив. (значение x кратность в топе): " +
          ", ".join(f"{v:+.6f} x{c}" for v, c in zip(tvals[::-1], tcnts[::-1])))
    # хвост: сколько нетрив. значений вне ±4 для X^{5,13}
    for cut in (4.0, 4.1, 4.2, 4.24, 4.2497, 4.25, 4.3, 4.4, bound):
        cnt = int(np.sum(np.abs(nontr) >= cut))
        if cnt:
            print(f"    |lambda| >= {cut:.6f}: {cnt} шт.")
    # крупные кластеры
    big = [(v, c) for v, c in zip(vals, cnts) if c >= 2]
    big.sort(key=lambda t: -abs(t[0]))
    print("  крупнейшие |lambda| с кратностями: " +
          ", ".join(f"{v:+.6f} x{c}" for v, c in big[:16]))
    return ev, lam, bound


t00 = time.time()
B135 = lps_build(13, 5)
assert B135["N"] == 120 and B135["d"] == 14
ev135, lam135, bound135 = show_spectrum(B135["A"], 14, "X^{13,5} (p=13,q=5)")
print("  уникальные значения/кратности:",
      dict(zip(*[x.tolist() for x in np.unique(np.round(ev135, 8), return_counts=True)])))

B513 = lps_build(5, 13)
assert B513["N"] == 2184 and B513["d"] == 6
ev513, lam513, bound513 = show_spectrum(B513["A"], 6, "X^{5,13} (p=5,q=13)")

# взгляд на распределение (для выбора bins)
print("\n  квантили ev513:", [f"{np.quantile(ev513, q):.4f}" for q in
                              (0.0, 0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999, 1.0)])

# ---------------------------------------------------------------- Пэли
def paley_lam(q):
    row = np.zeros(q)
    for x in range(1, q):
        if pow(x, (q - 1) // 2, q) == 1:
            row[x] += 1.0
    lam = np.fft.fft(row)
    return np.real(lam)


for q in (17, 29):
    d = (q - 1) // 2
    lam = paley_lam(q)
    nt = lam[1:]
    bound = 2 * math.sqrt(d - 1)
    print(f"\n=== Пэли q={q}: d={d}, lambda+={(-1+math.sqrt(q))/2:.6f}, "
          f"lambda-={(-1-math.sqrt(q))/2:.6f}; max|nt|={np.max(np.abs(nt)):.6f}; "
          f"2sqrt(d-1)={bound:.6f}; отн.={np.max(np.abs(nt))/bound:.6f}")

# ---------------------------------------------------------------- циркулянты
def circ_stats(p):
    row = np.zeros(p)
    row[10 % p] += 1.0
    row[pow(10, -1, p)] += 1.0
    lam_dir = np.abs(np.fft.fft(row))
    T = set()
    for s in (10 % p, pow(10, -1, p)):
        T.add(s)
        T.add((-s) % p)
    T.discard(0)
    row2 = np.zeros(p)
    for s in T:
        row2[s] += 1.0
    lam_sym = np.real(np.fft.fft(row2))
    b3 = 2 * math.sqrt(3)
    return (float(lam_dir[1:].max()), float(np.max(np.abs(lam_sym[1:]))),
            len(T), b3)


print("\n=== циркулянты C_p({10,10^-1})")
for p in (17, 19, 31, 61):
    dm, sm, dT, b3 = circ_stats(p)
    print(f"  p={p:2d}: dir max = {dm:.6f} (отн. {dm/2:.6f}; 2cos(pi/p) = "
          f"{2*math.cos(math.pi/p):.6f}); sym d={dT}: {sm:.6f} vs 2sqrt3 = {b3:.6f} "
          f"(отн. {sm/b3:.6f}{'  НАРУШЕНИЕ' if sm > b3 else ''})")

# ---------------------------------------------------------------- масс-сканы
def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def circulant_max(p, S):
    row = np.zeros(p)
    for s in S:
        row[s % p] += 1.0
    return float(np.abs(np.fft.fft(row))[1:].max())


bad_lit = bad_sym = cnt = 0
worst_lit = worst_sym = (0.0, None)
for p in primes_upto(5000):
    if p < 17:
        continue
    cnt += 1
    S = sorted({pow(10, k, p) for k in (1, 2, 3)} |
               {pow(10, -k, p) for k in (1, 2, 3)})
    r = circulant_max(p, S) / (2 * math.sqrt(5))
    if r > 1.0 + 1e-12:
        bad_lit += 1
    if r > worst_lit[0]:
        worst_lit = (r, p)
    T = set()
    for s in S:
        T.add(s)
        T.add((-s) % p)
    T.discard(0)
    T = sorted(T)
    rs = circulant_max(p, T) / (2 * math.sqrt(len(T) - 1))
    if rs > 1.0 + 1e-12:
        bad_sym += 1
    if rs > worst_sym[0]:
        worst_sym = (rs, p)
print(f"\n=== масс-скан степенных множеств p<5000 (простых >= 17: {cnt}): "
      f"лит. нарушений {bad_lit}/{cnt} (max отн. {worst_lit[0]:.4f}, p={worst_lit[1]}); "
      f"симм. нарушений {bad_sym}/{cnt} (max отн. {worst_sym[0]:.4f}, p={worst_sym[1]})")

cnt = bad = 0
worst = (0.0, None)
for q in primes_upto(10000):
    if q % 4 != 1:
        continue
    cnt += 1
    r = ((math.sqrt(q) + 1) / 2) / (2 * math.sqrt((q - 1) // 2 - 1))
    if r > worst[0]:
        worst = (r, q)
    tb = math.sqrt(q - 5)
    if (math.sqrt(q) + 1) / 2 > tb + 1e-12:
        bad += 1
print(f"=== скан Пэли q=1 mod 4, q<10^4: простых {cnt}; max отн. = {worst[0]:.6f} "
      f"(q={worst[1]}); нарушений тест-границы sqrt(q-5): {bad}; асимптотика "
      f"1/(2sqrt2) = {1/(2*math.sqrt(2)):.6f}")
print(f"\nготово за {time.time()-t00:.1f} с")
