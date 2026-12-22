#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_trichotomy.py — полная трихотомия знакопеременной суммы для half-рептендов (base 10):
  p ≡ 3 mod 4 (T нечётно):  X_{T/2} не существует; сумма цифр S = 9(T − h(−p))/2 (13c, Girstmair).
  p ≡ 5 mod 8 (T ≡ 2 mod 4): X_{T/2} = (b+1)·Re(B₁,ψ) — НОВАЯ ФОРМУЛА.
  p ≡ 1 mod 8 (T ≡ 0 mod 4): X_{T/2} = 0 (Миди).
Плюс: полная проверка full-формулы и val₀ = −Re(B₁,ψ) для k=4 на p < 3000.
"""
import math
import gmpy2

def legendre(a, p):
    return int(gmpy2.jacobi(int(a), int(p)))

def h_neg_p(p):
    s = sum(legendre(a, p)*a for a in range(1, p))
    return -s // p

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

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

def digits(b, p, T, n0=1):
    r = n0 % p
    out = []
    for _ in range(T):
        out.append((b*r)//p)
        r = (b*r) % p
    return out

def quartic_B(p):
    g = prim_root(p)
    S = [0]*4
    r = 1
    for e in range(p-1):
        S[e % 4] += r
        r = r*g % p
    return (S[0]-S[2])/p, (S[1]-S[3])/p

def main():
    LIM = 3000
    b = 10
    n_full = n_full_bad = 0
    n_half5 = n_half5_bad = 0
    n_half1 = n_half1_bad = 0
    n_half3 = n_half3_bad = 0
    n_k4 = n_k4_bad = 0
    re_odd_bad = 0
    for p in range(5, LIM):
        if not gmpy2.is_prime(p): continue
        T = ord_p(b, p)
        if T is None: continue
        if T == p-1:
            # full
            ds = digits(b, p, T)
            X = sum(d*(-1)**i for i, d in enumerate(ds))
            if p % 4 == 3:
                n_full += 1
                if X != -(b+1)*h_neg_p(p):
                    n_full_bad += 1
                    print(f"  FAIL full p={p}")
            else:
                n_full += 1
                if X != 0:
                    n_full_bad += 1
                    print(f"  FAIL full p≡1 p={p}")
        elif T == (p-1)//2:
            ds = digits(b, p, T)
            X = sum(d*(-1)**i for i, d in enumerate(ds))
            if p % 8 == 5:
                n_half5 += 1
                re, im = quartic_B(p)
                if abs(re - round(re)) > 1e-9 or abs(im - round(im)) > 1e-9 \
                   or round(re) % 2 == 0 or round(im) % 2 == 0:
                    re_odd_bad += 1
                if X != (b+1)*round(re):
                    n_half5_bad += 1
                    print(f"  FAIL half5 p={p}: X={X}, 11Re={11*re}")
            elif p % 8 == 1:
                n_half1 += 1
                if X != 0:
                    n_half1_bad += 1
                    print(f"  FAIL half1 p={p}: X={X}")
            else:  # p ≡ 3 mod 4, T нечётно — X_{T/2} нет; проверяем сумму цифр (13c)
                n_half3 += 1
                S = sum(ds)
                if S != 9*(T - h_neg_p(p))//2:
                    n_half3_bad += 1
                    print(f"  FAIL half3 p={p}: S={S}, 9(T−h)/2={9*(T-h_neg_p(p))//2}")
        elif T == (p-1)//4 and p % 8 == 5:
            g = prim_root(p)
            re, im = quartic_B(p)
            S0 = sum(digits(b, p, T, 1))
            S1 = sum(digits(b, p, T, (g*g) % p))
            v0 = T - 2*S0/9
            n_k4 += 1
            if abs(v0 + re) > 1e-9:
                n_k4_bad += 1
                print(f"  FAIL k4 p={p}: val0={v0}, −Re={-re}")
    print(f"full (p≡3: X=−(b+1)h; p≡1: X=0): {n_full-n_full_bad}/{n_full} OK")
    print(f"half p≡5 mod 8: X=(b+1)Re(B₁,ψ): {n_half5-n_half5_bad}/{n_half5} OK; "
          f"Re,Im нечётные целые: {n_half5-re_odd_bad}/{n_half5}")
    print(f"half p≡1 mod 8: X=0: {n_half1-n_half1_bad}/{n_half1} OK")
    print(f"half p≡3 mod 4 (T нечётно): S=9(T−h(−p))/2: {n_half3-n_half3_bad}/{n_half3} OK")
    print(f"k=4 p≡5 mod 8: val₀=−Re(B₁,ψ): {n_k4-n_k4_bad}/{n_k4} OK")

if __name__ == "__main__":
    main()
