#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
b6_hplus_verify.py — B6: АНАЛИТИЧЕСКАЯ ВЕРИФИКАЦИЯ h⁺ без PARI.

Формула классов вещественного подполя K⁺ = Q(ζ_p + ζ_p^{-1}) (n⁺ = (p−1)/2, w = 2):
    h⁺·R⁺ = √|d⁺|·Π_{χ even ≠ χ₀} L(1,χ) / 2^{n⁺−1}
           = p^{(p−3)/4}·Π_{even≠1}L(1,χ) / 2^{(p−3)/2}.
Для чётных χ: L(1,χ) = −(τ(χ)/p)·Σ_{a=1}^{p−1} χ̄(a)·log(2·sin(πa/p))
(проверено на p=5: L(1,χ₂) = √5·0.4304... = 2·log φ/√5 ✓).

Если R_C (регулятор циклотомических единиц) = R⁺, то h⁺ = 1;
иначе h⁺ = R_C / R⁺_analytic — независимое вычисление h⁺ из НАШИХ объектов
(B-числа не нужны — только суммы Гаусса + циклотомические единицы)!

Проверка: p ≤ 67 ⟹ ожидаем h⁺ = 1 (литература); p = 163 ⟹ ожидаем h⁺ = 4.
"""
import math
import mpmath as mp

mp.mp.dps = 200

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

def logg_table(p, g):
    logg = [0]*p
    r = 1
    for e in range(p-1):
        logg[r] = e
        r = r*g % p
    return logg

def tau_chi(p, g, logg, j):
    """τ(χ_j) = Σ_{a=1}^{p−1} χ_j(a)·ζ_p^a, χ_j(g^e) = ζ_{p−1}^{e·j}."""
    zeta_p = mp.exp(2*mp.pi*1j/p)
    zeta_m = mp.exp(2*mp.pi*1j/(p-1))
    s = mp.mpc(0)
    for a in range(1, p):
        s += zeta_m**(logg[a]*j) * zeta_p**a
    return s

def L1_even(p, g, logg, j):
    """L(1,χ_j) для ЧЁТНОГО j: −(τ(χ_j)/p)·Σ χ̄(a)·log(2·sin(πa/p))."""
    tau = tau_chi(p, g, logg, j)
    zeta_m = mp.exp(2*mp.pi*1j/(p-1))
    s = mp.mpc(0)
    for a in range(1, p):
        s += zeta_m**(-logg[a]*j) * mp.log(2*mp.sin(mp.pi*a/p))
    return -(tau/p) * s

def regulator_C(p):
    """Регулятор циклотомических единиц R_C (= R⁺ при h⁺=1)."""
    tmax = (p-1)//2
    M = []
    for t in range(1, tmax+1):
        row = []
        for a in range(2, tmax+1):
            row.append(mp.log(abs(mp.sin(mp.pi*a*t/p) / mp.sin(mp.pi*t/p))))
        M.append(row)
    M2 = mp.matrix(M[1:])
    return abs(mp.det(M2))

def R_plus_analytic(p):
    """R⁺ = p^{(p−3)/4}·Π_{even≠1}L(1,χ)/2^{(p−3)/2} (при h⁺=1)."""
    g = prim_root(p)
    logg = logg_table(p, g)
    prod = mp.mpf(1)
    for j in range(2, p-1, 2):
        prod *= L1_even(p, g, logg, j)
    return mp.mpf(p)**((p-3)/4) * abs(prod) / mp.mpf(2)**((p-3)//2)

def main():
    print("B6-verify: h⁺ = R_C / R⁺_analytic (независимое вычисление h⁺ без PARI)")
    print(f"{'p':>5} {'R_C':>16} {'R⁺_analytic':>16} {'h⁺ = R_C/R⁺':>14}")
    for p in list(range(5, 68)) + [163]:
        if not is_prime(p): continue
        rc = regulator_C(p)
        rp = R_plus_analytic(p)
        ratio = rc / rp
        print(f"{p:>5} {mp.nstr(rc, 8):>16} {mp.nstr(rp, 8):>16} {mp.nstr(ratio, 8):>14}")

if __name__ == "__main__":
    main()
