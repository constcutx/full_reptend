#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_quartic_fit.py — связь Re(B₁,ψ), Im(B₁,ψ) с A, B (p = A²+B²), h(−4p).
Использует gmpy2 (jacobi, is_prime) — быстро.
"""
import math
import gmpy2

def prim_root(p):
    m = p - 1
    facts = []
    mm = m
    d = 2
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

def legendre(a, p):
    return int(gmpy2.jacobi(int(a), int(p)))

def h_neg_4p(p):
    s = 0
    for a in range(1, 4*p):
        if a % 2 == 0: continue
        sgn = 1 if ((a-1)//2) % 2 == 0 else -1
        s += sgn * legendre(a, p) * a
    return -s // (4*p)

def two_squares(p):
    for A in range(1, int(math.sqrt(p))+1):
        B2 = p - A*A
        B = int(math.sqrt(B2))
        if B*B == B2 and A % 2 == 1:
            return A, B
    return None, None

def quartic_B(p):
    g = prim_root(p)
    S = [0]*4
    r = 1
    for e in range(p-1):
        S[e % 4] += r
        r = r*g % p
    return (S[0]-S[2])/p, (S[1]-S[3])/p, S

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

def main():
    LIM = 3000
    print('p      A    B   h(-4p)  Re  Im  |B|^2   A-2Re  B-2Im   (A-2Re)^2+(B-2Im)^2')
    count = 0
    for p in range(5, LIM):
        if not gmpy2.is_prime(p): continue
        if p % 8 != 5: continue
        T = ord_p(10, p)
        if T != (p-1)//2: continue
        A, B = two_squares(p)
        h = h_neg_4p(p)
        re, im, S = quartic_B(p)
        a2 = A - 2*round(re)
        b2 = B - 2*round(im)
        q = a2*a2 + b2*b2
        count += 1
        print(f'{p:5d} {A:4d} {B:4d} {h:6d} {re:+3.0f} {im:+3.0f} {re*re+im*im:6.0f} {a2:6d} {b2:6d} {q:8d}')
    print(f'\nВсего: {count}')

if __name__ == "__main__":
    main()
