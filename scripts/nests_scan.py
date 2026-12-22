#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nests_scan.py — B3: m-множества компаньонов для full p (база 10), p < 2000.
Компаньон Q = 1 + m·T, T = p−1, Q простое, ord_Q(10) = T ровно
(проверка: 10^T ≡ 1 mod Q и 10^{T/q} ≠ 1 для всех простых q | T).
Вывод: p, T, m_min, число компаньонов с m ≤ M, m-множество.
"""
import gmpy2

M_LIM = 20000

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

def factor(n):
    f = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: f.append(n)
    return f

def companions(p, T, qdivs, M=M_LIM):
    out = []
    for m in range(1, M+1):
        Q = 1 + m*T
        if not gmpy2.is_prime(Q): continue
        if pow(10, T, Q) != 1: continue
        ok = all(pow(10, T//q, Q) != 1 for q in qdivs)
        if ok: out.append(m)
    return out

def main():
    print(f"B3: компаньоны Q=1+mT для full p (база 10), p<2000, m ≤ {M_LIM}")
    print(f"{'p':>5} {'число комп.':>11} {'m_min':>8}   m-множество")
    rows = []
    for p in range(7, 2000):
        if not gmpy2.is_prime(p): continue
        T = ord_p(10, p)
        if T != p-1: continue
        qdivs = factor(T)
        ms = companions(p, T, qdivs)
        rows.append((p, len(ms), ms[0] if ms else None, ms))
    # статистика
    n_any = sum(1 for r in rows if r[2] is not None)
    n_none = len(rows) - n_any
    m2 = [r[0] for r in rows if r[2] == 2]
    print(f"\nВсего full p < 2000: {len(rows)}; с компаньоном m≤{M_LIM}: {n_any}; без: {n_none}")
    print(f"m_min = 2 (Софи-Жермен пары P, 2P−1): {m2}")
    print()
    for p, n, mmin, ms in rows:
        if mmin is not None and (n >= 3 or mmin <= 100):
            print(f"{p:>5} {n:>11} {mmin:>8}   {ms[:12]}")
    print(f"\nПолные данные: {len(rows)} строк")

if __name__ == "__main__":
    main()
