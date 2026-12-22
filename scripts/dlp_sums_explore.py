#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
dlp_sums_explore.py — исследование |S_b(a)|², где
S_b(a) = Σ_{n=1}^{p−1} ω_T^{b·s(n)}·ω_T^{−a(n−1)}, s(n) = log_g(n), T = p−1 (full).
Это DLP-суммы из 2D-FFT (14e): F[a][b] = X_b·S_b(a). Парсеваль: Σ_b|S_b(a)|² = T².
Ищем: распределение |S_b(a)|², точные значения, связь с Лежандром/структурой.
"""
import cmath
import gmpy2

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

def dlp_sums(p):
    g = prim_root(p)
    T = p - 1
    # s(n) = log_g(n) mod T
    logg = [0]*p
    r = 1
    for e in range(T):
        logg[r] = e
        r = r*g % p
    # S_b(a) = Σ_n ω_T^{b·s(n)}·ω_T^{−a(n−1)}
    # эффективно: предвычислить все значения
    om = cmath.exp(2j*cmath.pi/T)
    # для каждого b и a: |S|² = Σ_{n,m} ω_T^{b(s(n)−s(m)) − a(n−m)}
    # вычислим напрямую для небольших p
    vals = {}
    nz = 0
    for a in range(T):
        for b in range(T):
            S = 0j
            for n in range(1, p):
                ang = (b*logg[n] - a*(n-1)) % T
                S += om**ang
            m2 = round(abs(S)**2, 6)
            vals[m2] = vals.get(m2, 0) + 1
            if m2 < 1e-9: nz += 1
    return vals, nz

def main():
    for p in (7, 17, 19, 29):
        vals, nz = dlp_sums(p)
        T = p - 1
        print(f"p={p} (T={T}): значений |S|²: {len(vals)}, нулевых: {nz}")
        # показать распределение, отсортировать
        items = sorted(vals.items())
        # сгруппировать: топ значений
        for v, c in items[:25]:
            print(f"   |S|²={v:10.2f}  ×{c}")
        # максимум
        mx = max(vals.keys())
        print(f"   max |S|² = {mx}")
        # связь: |S_b(a)|² vs p, p−1, ...: уникальные целые значения
        ints = sorted({int(round(v)) for v in vals.keys() if abs(v - round(v)) < 1e-6})
        print(f"   целые значения: {ints[:40]}")
        print()

if __name__ == "__main__":
    main()
