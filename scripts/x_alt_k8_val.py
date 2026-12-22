#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_k8_val.py — ПОЛНЫЙ val-метод для k=8, p ≡ 1 mod 8 (T = (p−1)/8 нечётно).

ТОЧНЫЕ ФОРМУЛЫ (выведены 07.09, доказательство через индикатор класса):
  S_j = Σ_{k∈g^{j}⟨10⟩} θ_10(k) — сумма цифр по классу (j = 0..7).
  S_j = (b/8)·Σ_{m=0}^{7} ω₈^{−jm}·B_{ψ₈^m}·(b − ψ₈^{−m}(b)) = (9/8)·Σ_m ω₈^{−jm}B_{ψ₈^m}
  (b ∈ H ⟹ b − ψ(b) = 9).  Отсюда val_j := T − 2S_j/9 = −(1/4)Σ_{m=1}^{7} ω₈^{−jm}B_{ψ₈^m}.
  F_m := Σ_{j=0}^{7} val_j·ω₈^{jm} = −2·B_{ψ₈^m}·(1 + 1_{m кратно...})
  Точнее: F_m = −2·B_{ψ₈^m} для m нечётных (m = 1,3,5,7), т.к. Σ_j ω₈^{j(m−m')} = 8·δ_{m≡m' mod 8}.
ПРОВЕРКА: F_m = Σ_{j=0}^{7} val_j·ω₈^{jm} = −2·B_{ψ₈^m} (m нечётно).
Замечание: для n=k/2 чётного характеры вырождаются на чётных классах — нужны ВСЕ 8 классов
(в отличие от 14c, где k=6 ⟹ n=3 нечётно и хватает n классов).
Тогда h⁻(K₈) = w·Q·Π_{χ∈X⁻}(−½B₁,χ) = |B₁,ψ₈|²·|B₁,ψ₈³|²/8 (w=2, Q=1).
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

def digits(b, p, T, n0):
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
    b = 10
    om = cmath.exp(2j*math.pi/8)
    print("k=8, p ≡ 1 mod 8 (T нечётно): ВСЕ 8 классов;  F_m = −2·B₁,ψ₈^m ⟹ h⁻(K₈)=|B₁|²|B₃|²/8")
    print(f"{'p':>6} {'T':>6} {'h⁻(K₈) из val':>12} {'h⁻(K₈) из B':>12} {'совп.':>5}")
    tot = bad = 0
    for p in range(17, 2000):
        if not gmpy2.is_prime(p) or p % 8 != 1: continue
        T = ord_p(b, p)
        if T != (p-1)//8: continue
        g = prim_root(p)
        # val_j для ВСЕХ 8 классов g^j⟨10⟩
        vals = []
        for j in range(8):
            n0 = pow(g, j, p)
            S = sum(digits(b, p, T, n0))
            vals.append(T - 2*S/9)
        # F_m = Σ_j val_j·ω₈^{jm} = −2·B₁,ψ₈^m  (m нечётный)
        B1 = -sum(vals[j]*om**(j) for j in range(8))/2
        B3 = -sum(vals[j]*om**(3*j) for j in range(8))/2
        # прямые B для контроля
        B1_d = char_B(p, g, 8, 1)
        B3_d = char_B(p, g, 8, 3)
        okB = abs(B1 - B1_d) < 1e-9 and abs(B3 - B3_d) < 1e-9
        h_val = round(abs(B1)**2 * abs(B3)**2 / 8)
        h_dir = round(abs(B1_d)**2 * abs(B3_d)**2 / 8)
        tot += 1
        ok = okB and abs(abs(B1)**2*abs(B3)**2/8 - h_val) < 1e-9
        if not okB:
            bad += 1
            print(f"{p:>6}: F_m ≠ −2B₁,ψ₈^m!")
        print(f"{p:>6} {T:>6} {h_val:>12} {h_dir:>12} {'✓' if okB else '✗':>5}")
    print(f"проверено: {tot}, F_m≠−2B: {bad}")

if __name__ == "__main__":
    main()
