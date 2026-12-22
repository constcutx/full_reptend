#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_val_k10_12.py — val-метод для k=10 (n=5 нечётно, 5 классов) и k=12 (n=6 чётно,
ВСЕ 12 классов) + B9: 5-адический аналог (база 5, k=4).

Формулы (выведены из 14c/14l):
  k=10: h⁻(K₁₀) = h(−p)·|F₁|²·|F₃|²/16,  F_m = Σ_{j=0}^{4} val_j·ω₁₀^{2jm}  (5 классов)
  k=12: h⁻(K₁₂) = h(−p)·|B₁|²·|B₃|²·|B₅|²/64,  B_m = −F_m/2,
        F_m = Σ_{j=0}^{11} val_j·ω₁₂^{jm}  (все 12 классов)
  (h⁻(K_k) = h(−p)·Π_{нечётные χ≠χ₂}(−½B₁,χ) — Вашингтон Thm 4.17)

B9 (5-адический): база 5, half p ≡ 21 или 29 mod 40, p≡5 mod 8:
  X_{T/2}(1/p в базе 5) = (5+1)·Re(B₁,ψ₄) = 6·Re(B₁,ψ₄)
  + val-метод в базе 5: val_j = T − 2S_j/(b−1) = T − S_j/2, S_j — суммы ПЯТЕРИЧНЫХ цифр.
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

def legendre(a, p):
    return int(gmpy2.jacobi(int(a), int(p)))

def h_neg_p(p):
    s = sum(legendre(a, p)*a for a in range(1, p))
    return -s // p

def digits(b, p, T, n0=1):
    r = n0 % p
    out = []
    for _ in range(T):
        out.append((b*r)//p)
        r = (b*r) % p
    return out

def char_B(p, g, order, mult):
    S = [0]*order
    r = 1
    for e in range(p-1):
        S[e % order] += r
        r = r*g % p
    om = cmath.exp(2j*math.pi/order)
    return sum(S[m]*om**(mult*m) for m in range(order)) / p

def main():
    # ---- k=10 (n=5 нечётно, 5 классов, как 14c) ----
    print("=== B2a: k=10, p≡3 mod 4, T=(p−1)/10 нечётно: h⁻(K₁₀) = h(−p)·|F₁|²|F₃|²/16 ===")
    om10 = cmath.exp(2j*math.pi/10)
    tot = bad = 0
    for p in range(11, 4000):
        if not gmpy2.is_prime(p) or p % 4 != 3: continue
        T = ord_p(10, p)
        if T != (p-1)//10: continue
        if T % 2 == 0: continue
        g = prim_root(p)
        vals = []
        for j in range(5):
            S = sum(digits(10, p, T, pow(g, 2*j, p)))
            vals.append(T - 2*S/9)
        F1 = sum(vals[j]*om10**(2*j) for j in range(5))
        F3 = sum(vals[j]*om10**(6*j) for j in range(5))
        h = h_neg_p(p)
        pred = round(h * abs(F1)**2 * abs(F3)**2 / 16)
        # прямой подсчёт: h⁻(K₁₀) = h(−p)·|B₁,ψ₁₀|²·|B₁,ψ₁₀³|²/16
        B1 = char_B(p, g, 10, 1)
        B3 = char_B(p, g, 10, 3)
        direct = round(h * abs(B1)**2 * abs(B3)**2 / 16)
        tot += 1
        ok = (pred == direct) and abs(abs(F1) - abs(B1)) < 1e-9 and abs(abs(F3) - abs(B3)) < 1e-9
        if not ok:
            bad += 1
            print(f"  FAIL p={p}: val-метод={pred}, прямо={direct}, |F|/|B|={abs(F1)/abs(B1):.4f},{abs(F3)/abs(B3):.4f}")
        elif tot <= 8:
            print(f"  p={p:>5} T={T:>3} h(−p)={h:>3} h⁻(K₁₀)={pred:>10} (val=прямому ✓)")
    print(f"  {tot-bad}/{tot} OK")

    # ---- k=12 (n=6: классы g^j H, j=0..5 — половина по парам {C_j, C_{j+6}};
    # для n ЧЁТНОГО выбор «чётных» классов g^{2j} НЕ работает: −1 ∈ g⁶H (чётный класс)) ----
    # h⁻(K₁₂) = Q·w·Π(−½B₁,χ) = |B₁|²|B₃|²|B₅|²/32 (w=2, Q=1, 3 пары характеров)
    print("\n=== B2b: k=12, p≡1 mod 4 (p≡13 mod 24), T нечётно: классы g^j (j=0..5), h⁻(K₁₂)=|F₁|²|F₃|²|F₅|²/32 ===")
    om12 = cmath.exp(2j*math.pi/12)
    tot = bad = 0
    for p in range(13, 8000):
        if not gmpy2.is_prime(p) or p % 24 != 13: continue
        T = ord_p(10, p)
        if T != (p-1)//12: continue
        if T % 2 == 0: continue
        g = prim_root(p)
        vals = []
        for j in range(6):
            S = sum(digits(10, p, T, pow(g, j, p)))
            vals.append(T - 2*S/9)
        Fs = {}
        for m in (1, 3, 5):
            Fs[m] = sum(vals[j]*om12**(j*m) for j in range(6))
        B1 = char_B(p, g, 12, 1)
        B3 = char_B(p, g, 12, 3)
        B5 = char_B(p, g, 12, 5)
        direct = round(abs(B1)**2 * abs(B3)**2 * abs(B5)**2 / 32)
        pred = round(abs(Fs[1])**2 * abs(Fs[3])**2 * abs(Fs[5])**2 / 32)
        tot += 1
        ok = (pred == direct) and abs(abs(Fs[1]) - abs(B1)) < 1e-9
        if not ok:
            bad += 1
            print(f"  FAIL p={p}: val-метод={pred}, прямо={direct}, |F₁|/|B₁|={abs(Fs[1])/abs(B1):.4f}")
        elif tot <= 8:
            print(f"  p={p:>5} T={T:>3} h⁻(K₁₂)={pred:>10} (val=прямому ✓)")
    print(f"  {tot-bad}/{tot} OK")

    # ---- B9: 5-адический X_{T/2} и val-метод (база 5) ----
    print("\n=== B9: база 5, half p ≡ 21/29 mod 40, p≡5 mod 8: X_{T/2} = 6·Re(B₁,ψ₄) ===")
    tot = bad = 0
    rows = []
    for p in range(13, 1500):
        if not gmpy2.is_prime(p) or p % 8 != 5: continue
        if p % 40 not in (21, 29): continue
        T = ord_p(5, p)
        if T != (p-1)//2: continue
        g = prim_root(p)
        re, im = None, None
        S4 = [0]*4
        r = 1
        for e in range(p-1):
            S4[e % 4] += r
            r = r*g % p
        re = (S4[0]-S4[2])/p
        im = (S4[1]-S4[3])/p
        ds = digits(5, p, T)
        X = sum(d*(-1)**i for i, d in enumerate(ds))
        tot += 1
        ok = (X == 6*round(re))
        if not ok:
            bad += 1
            print(f"  FAIL p={p}: X={X}, 6Re={6*re}")
        else:
            rows.append((p, T, X, round(re), round(im)))
    print(f"  {tot-bad}/{tot} OK")
    for p, T, X, re, im in rows[:10]:
        print(f"  p={p:>4} T={T:>3} X={X:+3d} Re={re:+3d} Im={im:+3d} (база 5!)")

    # 5-адический val-метод для k=4 (T нечётно), база 5:
    # n = k/2 = 2; для n ЧЁТНОГО половина = {g⁰H, g¹H} (не g^{2j}! −1 ∈ g²H — чётный класс);
    # F₁ = val₀ + i·val₁ = −B₁,ψ₄ ⟹ h⁻(K₄) = |B|²/2 = (val₀²+val₁²)/2.
    print("\n=== B9b: база 5, k=4, p≡5 mod 8 (T нечётно): h⁻(K₄) = (val₀²+val₁²)/2 из ПЯТЕРИЧНЫХ цифр ===")
    tot = bad = 0
    for p in range(17, 2000):
        if not gmpy2.is_prime(p) or p % 8 != 5: continue
        T = ord_p(5, p)
        if T != (p-1)//4: continue
        if T % 2 == 0: continue
        g = prim_root(p)
        S4 = [0]*4
        r = 1
        for e in range(p-1):
            S4[e % 4] += r
            r = r*g % p
        reB = (S4[0]-S4[2])/p
        imB = (S4[1]-S4[3])/p
        h4 = round((reB*reB + imB*imB)/2)
        # половина классов: g⁰H и g¹H
        v0 = T - sum(digits(5, p, T, 1))/2
        v1 = T - sum(digits(5, p, T, g))/2
        pred = round((v0*v0 + v1*v1)/2)
        tot += 1
        ok = (pred == h4)
        if not ok:
            bad += 1
            print(f"  FAIL p={p}: val-метод={pred}, h⁻(K₄)={h4}, val=({v0},{v1})")
        elif tot <= 8:
            print(f"  p={p:>5} T={T:>3} h⁻(K₄) из пятеричных цифр = {pred} (прямое {h4} ✓)")
    print(f"  {tot-bad}/{tot} OK")

if __name__ == "__main__":
    main()
