#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
dlp_trace_formulas.py — п.3 шаг 2: ЯВНЫЕ ФОРМУЛЫ |S_b(a)|² через счётчики коллизий.
N_{b,a}(u) = #{(n,m) ∈ [1,T]² : b(s(n)−s(m)) − a(n−m) ≡ u (mod T)}.
ТОЧНАЯ формула: |S_b(a)|² = Σ_{u=0}^{T−1} N_{b,a}(u)·cos(2πu/T)
(ибо N(u) = N(−u), пары сопряжены).
Для T=10 (Q(√5)) и T=12 (Q(√3)) cos — явные радикалы ⟹ замкнутые формы.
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

def counts(p, g, b, a):
    T = p - 1
    s = [0]*p
    r = 1
    for e in range(T):
        s[r] = e
        r = r*g % p
    N = [0]*T
    for n in range(1, p):
        for m in range(1, p):
            u = (b*(s[n]-s[m]) - a*(n-m)) % T
            N[u] += 1
    return N

def S2_direct(p, g, b, a):
    T = p - 1
    s = [0]*p
    r = 1
    for e in range(T):
        s[r] = e
        r = r*g % p
    w = mp.exp(2*mp.pi*1j/T)
    S = mp.mpc(0)
    for n in range(1, p):
        S += w**(b*s[n] - a*(n-1))
    return abs(S)**2

def main():
    print("п.3 шаг 2: проверка |S|² = Σ N(u)·cos(2πu/T) и явных форм для T=10, 12")
    # --- T=10 (p=11) ---
    p, g = 11, 2
    T = p - 1
    cases = [(1, 1), (2, 1), (3, 1), (2, 3), (5, 5)]
    print(f"\nT=10 (p=11, Q(√5)):")
    sqrt5 = mp.sqrt(5)
    for b, a in cases:
        N = counts(p, g, b, a)
        # точная формула через cos
        s_cos = sum(N[u]*mp.cos(2*mp.pi*u/T) for u in range(T))
        # явная: A + B√5; cos(π/5)=(1+√5)/4, cos(2π/5)=(−1+√5)/4,
        # cos(3π/5)=(1−√5)/4, cos(4π/5)=(−1−√5)/4
        A = (N[0]-N[5]) + mp.mpf(N[1]+N[9]-N[2]-N[8]+N[3]+N[7]-N[4]-N[6])/4
        B = mp.mpf(N[1]+N[9]+N[2]+N[8]-N[3]-N[7]-N[4]-N[6])/4
        S2 = S2_direct(p, g, b, a)
        print(f"  (b,a)=({b},{a}): direct={mp.nstr(S2, 16)}; cos={mp.nstr(s_cos, 16)}; "
              f"A={mp.nstr(A, 8)}, B={mp.nstr(B, 8)} ⟹ A+B√5={mp.nstr(A+B*sqrt5, 16)}; "
              f"совпадение: {abs(S2-s_cos) < 1e-25 and abs(S2-(A+B*sqrt5)) < 1e-25}")
    # --- T=12 (p=13) ---
    p, g = 13, 2
    T = p - 1
    sqrt3 = mp.sqrt(3)
    print(f"\nT=12 (p=13, Q(√3)):")
    cases = [(1, 1), (5, 1), (3, 3), (2, 4)]
    for b, a in cases:
        N = counts(p, g, b, a)
        s_cos = sum(N[u]*mp.cos(2*mp.pi*u/T) for u in range(T))
        C = (N[0]-N[6]) + mp.mpf(N[2]+N[10]-N[4]-N[8])/2
        D = mp.mpf(N[1]+N[11]-N[5]-N[7])/2
        S2 = S2_direct(p, g, b, a)
        print(f"  (b,a)=({b},{a}): direct={mp.nstr(S2, 16)}; cos={mp.nstr(s_cos, 16)}; "
              f"C={mp.nstr(C, 8)}, D={mp.nstr(D, 8)} ⟹ C+D√3={mp.nstr(C+D*sqrt3, 16)}; "
              f"совпадение: {abs(S2-s_cos) < 1e-25 and abs(S2-(C+D*sqrt3)) < 1e-25}")
    # --- общая формула для T=16 (p=17) — через cos, точность ---
    p, g = 17, 3
    T = p - 1
    print(f"\nT=16 (p=17, Q(ζ₁₆)⁺): проверка общей cos-формулы:")
    for b, a in ((1, 1), (3, 2), (7, 5)):
        N = counts(p, g, b, a)
        s_cos = sum(N[u]*mp.cos(2*mp.pi*u/T) for u in range(T))
        S2 = S2_direct(p, g, b, a)
        print(f"  (b,a)=({b},{a}): direct={mp.nstr(S2, 18)}; cos={mp.nstr(s_cos, 18)}; "
              f"совпадение: {abs(S2-s_cos) < 1e-25}")

if __name__ == "__main__":
    main()
