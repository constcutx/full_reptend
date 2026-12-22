#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
b6_hplus.py — B6: вещественные числа классов h⁺ циклических полей Q(ζ_p).
Метод (без PARI):
  (1) h⁻(p) = w·Q·Π_{odd χ}(−½B₁,χ) = 2p·Π_{odd}(−½B₁,χ)  [Вашингтон Thm 4.17]
      вычисляем из наших обобщённых чисел Бернулли B₁,χ = (1/p)Σχ(a)a
      (пары сопряжённых: вклад |B|²/4; χ₂ (p≡3 mod 4): −B = h(−p) ⟹ вклад h(−p)/2);
  (2) h⁺ = 1 для p ≤ 67 (литература; первое нетривиальное h⁺ = 4 при p = 163)
      ⟹ полное число классов h(Q(ζ_p)) = h⁻(p) — сравнить с таблицами;
  (3) регулятор циклотомических единиц R_C = |det(log|σ_t(u_a)|)|,
      u_a = sin(aπ/p)/sin(π/p), a=2..(p−1)/2, σ_t: ζ→ζ^t, t=1..(p−1)/2 —
      при h⁺=1 это полный регулятор R⁺ (сравнить с известными значениями).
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

def h_minus(p):
    """h⁻(Q(ζ_p)) = 2p·Π_{odd χ}(−½B₁,χ). ВЕЩЕСТВЕННАЯ стабильная версия:
    пары сопряжённых характеров дают |B_j|²/4 (через cos/sin — стабильнее
    комплексных степеней), средний характер χ₂ — точное целое −h(−p) (Дирихле)."""
    m = p - 1
    g = prim_root(p)
    res = []
    r = 1
    for e in range(m):
        res.append(r)
        r = r*g % p
    # пары сопряжённых нечётных характеров: j и m−j, j < m/2
    prod = mp.mpf(1)
    for j in range(1, m//2, 2):
        Sre = mp.mpf(0)
        Sim = mp.mpf(0)
        for e in range(m):
            ang = mp.mpf(2) * mp.pi * ((e*j) % m) / m
            Sre += mp.cos(ang) * res[e]
            Sim += mp.sin(ang) * res[e]
        norm2 = (Sre*Sre + Sim*Sim) / (p*p)
        prod *= norm2 / 4
    # средний характер: j = m/2 нечётен ⟺ m ≡ 2 mod 4 ⟺ p ≡ 3 mod 4
    if m % 4 == 2:
        # χ₂: B₁,χ₂ = (1/p)Σ(a/p)·a = −h(−p) (Дирихле); вклад (−½B) = h(−p)/2
        s = 0
        for a in range(1, p):
            lg = pow(a, m//2, p)
            s += (-1 if lg == p-1 else 1) * a
        hmid = -s // p
        prod *= mp.mpf(hmid) / 2
    return int(mp.nint(2*p*prod))

def regulator_C(p):
    """Регулятор циклотомических единиц (полный регулятор R⁺ при h⁺=1)."""
    r = (p-3)//2                       # ранг
    # матрица ((p−1)/2) × r: M[t][a] = log|sin(a·t·π/p)/sin(t·π/p)|
    tmax = (p-1)//2
    M = []
    for t in range(1, tmax+1):
        row = []
        for a in range(2, tmax+1):
            v = mp.log(abs(mp.sin(mp.pi*a*t/p) / mp.sin(mp.pi*t/p)))
            row.append(v)
        M.append(row)
    # детерминант после удаления первой строки (t=1: σ₁ — тождество)
    M2 = mp.matrix(M[1:])
    return abs(mp.det(M2))

def main():
    print("B6: h⁻(Q(ζ_p)) и регулятор циклотомических единиц R_C (при h⁺=1: R_C = R⁺)")
    print(f"{'p':>4} {'h⁻':>12} {'R_C':>16} {'R_C/2':>16}  h = h⁺h⁻")
    for p in range(5, 68):
        if not is_prime(p): continue
        h_int = h_minus(p)
        rc = regulator_C(p)
        print(f"{p:>4} {h_int:>12} {mp.nstr(rc, 8):>16} {mp.nstr(rc/2, 8):>16}  (h⁺=1 ⟹ h = {h_int})")

if __name__ == "__main__":
    main()
