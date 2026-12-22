#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_class_numbers.py — связь |B₁,ψ₄|² с числами классов:
  (1) h₄⁻ = |B₁,ψ|²/2  (относительное число классов подполя K₄ ⊂ Q(ζ_p), ст. 4;
      классика: Вашингтон Thm 4.17, h⁻ = Q·w·Π_{χ∈X⁻}(−½B₁,χ)).
  (2) Полное число классов K₄ (при h⁺=1 равно h₄⁻) vs h(−p)·h(−4p)/2·u,
      u — индекс единиц (Hasse unit index, u ∈ {1,2}).
Проверяем для half p≡5 mod 8.
"""
import math
import gmpy2

def legendre(a, p):
    return int(gmpy2.jacobi(int(a), int(p)))

def h_neg_4p(p):
    """h(Q(√−p)) для p ≡ 1 mod 4: фундаментальный дискриминант D = −4p,
    χ_D(a) = (−1)^{(a−1)/2}·(a/p), нечётные a."""
    s = 0
    for a in range(1, 4*p):
        if a % 2 == 0: continue
        sgn = 1 if ((a-1)//2) % 2 == 0 else -1
        s += sgn * legendre(a, p) * a
    return -s // (4*p)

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

def quartic_B(p):
    g = prim_root(p)
    S = [0]*4
    r = 1
    for e in range(p-1):
        S[e % 4] += r
        r = r*g % p
    return (S[0]-S[2])/p, (S[1]-S[3])/p

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

def main():
    print("half p≡5 mod 8: h₄⁻ = |B₁,ψ|²/2 (относительное число классов K₄ ⊂ Q(ζ_p))")
    print(f"{'p':>6} {'h(−4p)':>7} {'|B|²':>6} {'h₄⁻=|B|²/2':>10} {'h₄⁻/(h(−4p)/2)':>16}")
    tot = bad = 0
    for p in range(5, 2000):
        if not gmpy2.is_prime(p) or p % 8 != 5: continue
        T = ord_p(10, p)
        if T != (p-1)//2: continue
        re, im = quartic_B(p)
        nb = round(re*re + im*im)
        h4 = h_neg_4p(p)
        if nb % 2 != 0:
            bad += 1
            print(f"{p:>6}: |B|²={nb} НЕЧЁТНОЕ — h₄⁻ не целое!")
            continue
        h4m = nb // 2
        ratio = h4m / (h4 / 2)
        tot += 1
        print(f"{p:>6} {h4:>7} {nb:>6} {h4m:>10} {ratio:>16.4f}")
    print(f"проверено: {tot}, нецелых h₄⁻: {bad}")

if __name__ == "__main__":
    main()
