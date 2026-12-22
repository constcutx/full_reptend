#!/usr/bin/env python3
"""eb10_7m8_check.py — численная проверка CRT-атак EB8-типа на ветвь 7 mod 8 точки EB10 1.

Точная арифметика. Проверяем:
  (A)  gamma_10,1 - gamma_10,3 = -((1+chi2)/2) h5   (= -h5 при 7 mod 8, 0 при 3 mod 8)
  (B)  gamma_10,2 - gamma_10,4 = -h5/2              (все p = 3 mod 4)
  (C)  T5  = sum_{i<5p}  chi5(i) chi_p(i) i  =  10 p (gamma_10,2 - gamma_10,4)
  (C10)T10 = sum_{i<10p} psi10(i) chi_p(i) i = 20 p chi(10) psi5(p) (gamma_10,1-gamma_10,3)
  (D)  gamma_10,1 = ((3+chi2+chi5-chi10) h1 - (1+chi2) h5)/4   [сама точка EB10 1]
  (E)  мосты: T5 = -5p h5 ; T10 = 10p (1-chi2 psi5(2)) (-h5)
h1 = h(-p), h5 = h(-5p) — перебор приведённых форм.
"""
import sys, math

def primes_upto(n):
    sieve = bytearray([1])*(n+1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, int(n**0.5)+1):
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(sieve[i*i::i]))
    return [i for i in range(2, n+1) if sieve[i]]

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p-1)//2, p) == 1 else -1

def chi2(p): return 1 if p % 8 in (1, 7) else -1
def chi5v(p): return 1 if p % 5 in (1, 4) else -1

def class_number(D):
    """h(-D), D>0, перебор приведённых форм (a,b,c), b^2-4ac=-D, |b|<=a<=c."""
    h = 0
    amax = math.isqrt(D//3)
    for a in range(1, amax+1):
        for b in range(-a, a+1):
            if (b*b + D) % 4 != 0:
                continue
            if (b*b + D) % (4*a) != 0:
                continue
            c = (b*b + D)//(4*a)
            if c < a:
                continue
            if abs(b) == a and b < 0:
                continue
            if a == c and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            h += 1
    return h

def main():
    PMAX = 10000
    bad = 0
    npr = 0
    rows = []
    ps = [p for p in primes_upto(PMAX) if p >= 7 and p % 4 == 3]
    for p in ps:
        # таблица chi
        chi = [0]*(10*p)
        for r in range(10*p):
            chi[r] = legendre(r, p)
        pref = [0]*(10*p)
        s = 0
        for r in range(10*p):
            s += chi[r]
            pref[r] = s
        def gamma(b, k):
            hi = (k*p)//b
            return pref[hi]
        h1 = class_number(p)
        h5 = class_number(5*p)
        c2, c5 = chi2(p), chi5v(p)
        c10 = c2*c5
        g1, g2, g3, g4, g5 = (gamma(10,k) for k in range(1,6))
        # T5, T10
        T5 = 0
        for i in range(1, 5*p):
            ii = i % 5
            w = 0 if ii == 0 else (1 if ii in (1,4) else -1)
            T5 += chi[i]*w*i
        T10 = 0
        for i in range(1, 10*p):
            ii = i % 10
            w = 0 if ii in (0,2,4,5,6,8) else (1 if ii in (1,9) else -1)
            T10 += chi[i]*w*i
        psi5p = 1 if p % 5 in (1,4) else -1
        ok = True
        if g1 - g3 != -((1+c2)//2)*h5: ok=False; print("A FAIL", p, g1-g3, -((1+c2)//2)*h5)
        if 2*(g2-g4) != -h5: ok=False; print("B FAIL", p, g2-g4, -h5/2)
        if T5 != 10*p*(g2-g4): ok=False; print("C FAIL", p, T5, 10*p*(g2-g4))
        if T10 != 20*p*c10*psi5p*(g1-g3): ok=False; print("C10 FAIL", p, T10, 20*p*c10*psi5p*(g1-g3))
        if 4*g1 != (3+c2+c5-c10)*h1-(1+c2)*h5: ok=False; print("D FAIL", p, g1, ((3+c2+c5-c10)*h1-(1+c2)*h5)/4)
        if T5 != -5*p*h5: ok=False; print("E1 FAIL", p, T5, -5*p*h5)
        if T10 != 10*p*(1-c2*(-1))*(-h5): ok=False; print("E2 FAIL", p, T10, 10*p*(1+c2)*(-h5))
        npr += 1
        if not ok: bad += 1
        if p <= 200 or (p % 8 == 7 and p < 400):
            rows.append((p, p % 8, p % 5, c2, c5, h1, h5, g1, g2, g3, g4, g5, T5, T10))
    print(f"primes p=3 mod 4, 7<=p<{PMAX}: {npr}, failures: {bad}")
    print("p  mod8 mod5 c2 c5 h1 h5 | g1 g2 g3 g4 g5 | T5 T10")
    for r in rows:
        print(r)

if __name__ == "__main__":
    main()
