#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_all_n.py — X_{T/2}(n/P) = Σ d_i(n/P)·(−1)^i для ВСЕХ числителей n.

ГИПОТЕЗЫ (обобщение теоремы DFT-3 на n-й числитель):
  FULL p≡3 mod 4, b full (χ = символ Лежандра):
      X_{T/2}(n/P) = χ(n)·X_{T/2}(1/P) = (n/p)·(−(b+1)·h(−p)).
      (доказательство: (−1)^i = χ(r_i)·χ(n) при r_i = n·b^i, χ(b) = −1)
  FULL p≡1 mod 4: X_{T/2}(n/P) = 0 для всех n (Миди).
  HALF p≡5 mod 8 (ψ биквадратичный, ψ(b) = −1):
      X_{T/2}(n/P) = ψ̄(n)·C_n,  C_n = Σ_{r∈n⟨b⟩}⌊br/p⌋ψ(r).
      Гипотеза структуры C_n: C_n = ψ(n)·C_1? (проверить численно)
  HALF p≡1 mod 8: X_{T/2}(n/P) = 0 для всех n (Миди).
"""
import gmpy2

def legendre(a, p):
    return int(gmpy2.jacobi(int(a), int(p)))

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

def digits(b, p, T, n0):
    r = n0 % p
    out = []
    for _ in range(T):
        out.append((b*r)//p)
        r = (b*r) % p
    return out

def x_alt(ds):
    return sum(d*(-1)**i for i, d in enumerate(ds))

def x_alt_ord10(p, T, n0):
    """Быстрое вычисление X_{T/2}(n/P) для b=10: r_i = n·10^i mod p."""
    r = n0 % p
    s = 0
    for i in range(T):
        s += ((10*r)//p) * (1 if i % 2 == 0 else -1)
        r = (10*r) % p
    return s

def psi_vals(p):
    """ψ(g^e) = i^e: возвращает словарь значение->(re,im) и ψ(x) для x."""
    g = prim_root(p)
    logg = [0]*p
    r = 1
    for e in range(p-1):
        logg[r] = e
        r = r*g % p
    # ψ(x) = i^{logg[x] % 4} -> (re, im)
    re = [0]*p; im = [0]*p
    for x in range(1, p):
        m = logg[x] % 4
        if m == 0: re[x], im[x] = 1, 0
        elif m == 1: re[x], im[x] = 0, 1
        elif m == 2: re[x], im[x] = -1, 0
        else: re[x], im[x] = 0, -1
    return re, im

def check_full(p, b):
    T = ord_p(b, p)
    X1 = x_alt_ord10(p, T, 1)
    bad = 0
    for n in range(2, p):
        Xn = x_alt_ord10(p, T, n)
        if p % 4 == 3:
            if Xn != legendre(n, p)*X1:
                bad += 1
        else:
            if Xn != 0:
                bad += 1
    return bad

def check_half(p, b):
    T = ord_p(b, p)
    X1 = x_alt_ord10(p, T, 1)
    re, im = psi_vals(p)
    bad = 0
    for n in range(1, p):
        cr = ci = 0
        r = n % p
        for _ in range(T):
            d = (b*r)//p
            cr += d*re[r]; ci += d*im[r]
            r = (b*r) % p
        Xn = x_alt_ord10(p, T, n)
        res = re[n]*cr + im[n]*ci
        resi = re[n]*ci - im[n]*cr
        if resi != 0 or res != Xn:
            bad += 1
    return bad, X1

def main():
    b = 10
    print("=== FULL p≡3 mod 4: X(n/P) = (n/p)·X(1/P) для всех n ===")
    tot = bad = 0
    for p in range(7, 1200):
        if not gmpy2.is_prime(p) or p % 4 != 3: continue
        if ord_p(b, p) != p-1: continue
        bb = check_full(p, b)
        tot += 1
        if bb: bad += 1; print(f"  FAIL p={p}: {bb} нарушений")
    print(f"  {tot-bad}/{tot} OK")
    print("=== FULL p≡1 mod 4: X(n/P) = 0 для всех n ===")
    tot = bad = 0
    for p in range(5, 1200):
        if not gmpy2.is_prime(p) or p % 4 != 1: continue
        if ord_p(b, p) != p-1: continue
        bb = check_full(p, b)
        tot += 1
        if bb: bad += 1; print(f"  FAIL p={p}: {bb} нарушений")
    print(f"  {tot-bad}/{tot} OK")
    print("=== HALF p≡5 mod 8: X(n/P) = Re(ψ̄(n)·C_n) для всех n ===")
    tot = bad = 0
    for p in range(13, 1200):
        if not gmpy2.is_prime(p) or p % 8 != 5: continue
        if ord_p(b, p) != (p-1)//2: continue
        bb, X1 = check_half(p, b)
        tot += 1
        if bb: bad += 1; print(f"  FAIL p={p}: {bb} нарушений")
    print(f"  {tot-bad}/{tot} OK")
    print("=== HALF p≡1 mod 8: X(n/P) = 0 для всех n ===")
    tot = bad = 0
    for p in range(5, 3000):
        if not gmpy2.is_prime(p) or p % 8 != 1: continue
        if ord_p(b, p) != (p-1)//2: continue
        T = ord_p(b, p)
        for n in range(1, p):
            if x_alt(digits(b, p, T, n)) != 0:
                bad += 1; break
        tot += 1
    print(f"  {tot-bad}/{tot} OK")

    # Структура C_n для half p≡5 mod 8: C_n = (b+1)·[Re(B) (QR); i·Im(B) (NQR)]
    print("=== HALF p≡5 mod 8: C_n = (b+1)·[Re(B) для n∈QR; i·Im(B) для n∈NQR] ===")
    bad = tot = 0
    for p in range(13, 3000):
        if not gmpy2.is_prime(p) or p % 8 != 5: continue
        T = ord_p(b, p)
        if T != (p-1)//2: continue
        re, im = psi_vals(p)
        g = prim_root(p)
        S = [0]*4
        r = 1
        for e in range(p-1):
            S[e % 4] += r
            r = r*g % p
        ReB = (S[0]-S[2])/p
        ImB = (S[1]-S[3])/p
        tot += 1
        ok = True
        for n in range(1, p):
            cr = ci = 0
            r = n % p
            for _ in range(T):
                d = (b*r)//p
                cr += d*re[r]; ci += d*im[r]
                r = (b*r) % p
            if legendre(n, p) == 1:
                pr, pi = (b+1)*ReB, 0
            else:
                pr, pi = 0, (b+1)*ImB
            if cr != pr or ci != pi:
                ok = False
                if bad == 0:
                    print(f"  FAIL p={p} n={n}: C_n=({cr},{ci}) vs ({pr},{pi})")
        if not ok: bad += 1
    print(f"  {tot-bad}/{tot} OK")

    # и главное: X(n/P) = ψ̄(n)·C_n  с точным C_n
    print("=== HALF p≡5 mod 8: X(n/P) = ψ̄(n)·C_n (точная формула) для всех n ===")
    bad = tot = 0
    for p in range(13, 3000):
        if not gmpy2.is_prime(p) or p % 8 != 5: continue
        T = ord_p(b, p)
        if T != (p-1)//2: continue
        re, im = psi_vals(p)
        g = prim_root(p)
        S = [0]*4
        r = 1
        for e in range(p-1):
            S[e % 4] += r
            r = r*g % p
        ReB = (S[0]-S[2])/p
        ImB = (S[1]-S[3])/p
        tot += 1
        ok = True
        for n in range(1, p):
            Xn = x_alt(digits(b, p, T, n))
            if legendre(n, p) == 1:
                cr, ci = (b+1)*ReB, 0
            else:
                cr, ci = 0, (b+1)*ImB
            res = re[n]*cr + im[n]*ci
            resi = re[n]*ci - im[n]*cr
            if resi != 0 or res != Xn:
                ok = False
        if not ok: bad += 1
    print(f"  {tot-bad}/{tot} OK")

if __name__ == "__main__":
    main()
