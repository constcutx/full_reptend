#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
dlp_sums_probe.py — п.3, ПЕРВЫЙ ЗОНД: |S_b(a)|² для DLP-сумм (full reptend).
S_b(a) = Σ_{n=1}^{T} ω_T^{b·s(n)−a(n−1)}, s(n) = log_g(n), T = p−1.
Гипотеза: |S_b(a)|² ∈ ℤ (целочисленный спектр DLP-перестановки Уэлча).
Проверка: высокоточное вычисление, |значение − round| < 1e-25 ⟹ целое.
"""
import math
import mpmath as mp

mp.mp.dps = 60

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d*d <= n:
        if n % d == 0: return False
        d += 2
    return True

def prim_root(p):
    m = p - 1; facts = []; mm = m; d = 2
    while d*d <= mm:
        if mm % d == 0:
            facts.append(d)
            while mm % d == 0: mm //= d
        d += 1
    if mm > 1: facts.append(mm)
    for g in range(2, p):
        if all(pow(g, (p-1)//q, p) != 1 for q in facts):
            return g
    return None

def probe(p, g, quick=False):
    T = p - 1
    # s(n) = log_g(n): n = 1..p−1 ⟹ s ∈ 0..T−1
    s = [0]*p
    r = 1
    for e in range(T):
        s[r] = e
        r = r*g % p
    w = mp.exp(2*mp.pi*1j/T)
    nonint = []
    vals = {}
    Bs = range(1, T) if quick else range(T)
    As = range(1, T) if quick else range(T)
    for b in Bs:
        for a in As:
            S = mp.mpc(0)
            for n in range(1, p):
                S += w**(b*s[n] - a*(n-1))
            v = abs(S)**2
            rv = round(v.real)
            if abs(v.real - rv) > 1e-25:
                nonint.append((a, b, v.real))
            vals[v.real] = vals.get(v.real, 0) + 1
    return nonint, vals

def main():
    print("Зонд: |S_b(a)|² (T=p−1, full) — целочисленность (a,b≠0, и все):")
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
        if not is_prime(p): continue
        g = prim_root(p)
        nonint, vals = probe(p, g)
        print(f"  p={p:>3} (T={p-1:>2}): нецелых среди (a,b≠0): {len(nonint)}; "
              f"целые значения: {sorted(set(round(k) for k in vals if abs(k-round(k))<1e-25))}")
        if nonint and p in (11, 13):
            print(f"    примеры нецелых: {[(a, b, mp.nstr(v, 12)) for a, b, v in nonint[:3]]}")
    # структура p=11: значения в Q(√5) = (m + n√5)/2
    g = prim_root(11)
    nonint, vals = probe(11, g)
    print("\np=11: проверка «значения = (m+n√5)/2, целые m,n»:")
    sqrt5 = mp.sqrt(5)
    bad = 0
    for v in vals:
        found = False
        for m in range(-40, 41):
            n2 = (2*v - m) / sqrt5
            if abs(n2 - round(n2)) < 1e-12:
                found = True
                break
        if not found:
            bad += 1
    print(f"  значений: {len(vals)}, не представимых (m+n√5)/2 с |m|≤40: {bad}")

if __name__ == "__main__":
    main()
