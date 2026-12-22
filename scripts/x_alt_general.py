#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_general.py — ОБЩАЯ ФОРМУЛА X_{T/2} для k-го рептенда (T чётное).

X_{T/2} = Σ_{i=0}^{T−1} d_i·(−1)^i, d_i — цифры периода 1/p (база b).

ЛЕММА (Миди-телескоп, любое k, любой n): если T ≡ 0 (mod 4), то X_{T/2} = 0.

ТЕОРЕМА (T ≡ 2 mod 4): пусть ψ = ψ_{2k} — характер порядка 2k (ψ(g) = e^{2πi/2k}),
b = g^a, a = k·e (e нечётно, gcd(e,T)=1 ⟹ ψ(b) = −1). Тогда
    X_{T/2} = (1/k)·Σ_{j=0}^{k−1} B₁,ψ^{1+2j}·(b − ψ(b)^{1+2j}),
где B₁,χ = (1/p)Σ_{a=1}^{p−1}χ(a)·a.
Частные случаи:
  k=1: ψ₂ = Лежандр: X = −(b+1)·h(−p) [Гирстмайр (5)/Дирихле].
  k=2: X = (b+1)·Re(B₁,ψ₄) [НОВОЕ; ψ₄ биквадратичный].
  k=3: X = (b+1)·(2·Re(B₁,ψ₆) − h(−p))/3 [НОВОЕ].
  k=4: X = (1/2)·Re[B₁,ψ₈(10−ψ₈(10)) + B₁,ψ₈³(10−ψ₈(10)³)] [НОВОЕ].
Вывод: индикатор ⟨b⟩ = (1/k)Σ_{χ^k=1}χ; χ₀(r) = (−1)^i = ψ_{2k}(r) на ⟨b⟩;
X = Σ_r⌊br/p⌋χ₀(r)1_⟨b⟩(r) = (1/k)Σ_j B₁,ψ^{1+2j}(b − ψ(b)^{1+2j})
(используется классическая формула Σ_r⌊br/p⌋χ(r) = B₁,χ·(b − χ̄(b)),
родственная T26/S50 Эйзенштейна–Лерха).
"""
import math, cmath
import gmpy2

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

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

def char_B(p, g, order, mult):
    S = [0]*order
    r = 1
    for e in range(p-1):
        S[e % order] += r
        r = r*g % p
    om = cmath.exp(2j*math.pi/order)
    return sum(S[m]*om**(mult*m) for m in range(order)) / p

def x_alt(b, p, T, n0=1):
    r = n0 % p
    s = 0
    for i in range(T):
        s += ((b*r)//p) * (1 if i % 2 == 0 else -1)
        r = (b*r) % p
    return s

def general_formula(p, b, k):
    g = prim_root(p)
    order = 2*k
    om = cmath.exp(2j*math.pi/order)
    r = 1
    a = None
    for e in range(p-1):
        if r == b % p: a = e
        r = r*g % p
    psi_b = om**a
    tot = 0j
    for j in range(k):
        m = (1 + 2*j) % order
        B = char_B(p, g, order, m)
        tot += B * (b - psi_b**m)
    return tot / k

def main():
    # Миди-телескоп: T ≡ 0 mod 4 ⟹ X = 0 (для всех k)
    print("=== ЛЕММА: T ≡ 0 mod 4 ⟹ X_{T/2} = 0 (любое k) ===")
    tot = bad = 0
    for p in range(7, 3000):
        if not gmpy2.is_prime(p): continue
        T = ord_p(10, p)
        if T is None or T % 2 != 0 or T % 4 != 0: continue
        X = x_alt(10, p, T)
        tot += 1
        if X != 0: bad += 1
    print(f"  {tot-bad}/{tot} OK")

    # Общая формула для k = 1..8
    for k in range(1, 9):
        cnt = bad = 0
        for p in range(7, 3000):
            if not gmpy2.is_prime(p): continue
            if (p-1) % k != 0: continue
            T = ord_p(10, p)
            if T is None or T != (p-1)//k: continue
            if T % 4 != 2: continue
            X = x_alt(10, p, T)
            pred = general_formula(p, 10, k)
            cnt += 1
            if abs(X - pred.real) > 1e-6:
                bad += 1
                if bad <= 3:
                    print(f"  FAIL k={k} p={p}: X={X}, pred={pred.real:.6f}")
        if cnt:
            print(f"  k={k}: общая формула: {cnt-bad}/{cnt} OK")

    # Общая формула для других баз
    print("=== Общая формула в базах 2,3,7,13 ===")
    for b in (2, 3, 7, 13):
        tot = bad = 0
        for p in range(7, 1500):
            if not gmpy2.is_prime(p): continue
            T = ord_p(b, p)
            if T is None or T % 4 != 2: continue
            k = (p-1)//T
            if k > 8: continue
            X = x_alt(b, p, T)
            pred = general_formula(p, b, k)
            tot += 1
            if abs(X - pred.real) > 1e-6:
                bad += 1
                if bad <= 3:
                    print(f"  FAIL b={b} p={p} k={k}: X={X}, pred={pred.real:.6f}")
        print(f"  b={b}: {tot-bad}/{tot} OK")

if __name__ == "__main__":
    main()
