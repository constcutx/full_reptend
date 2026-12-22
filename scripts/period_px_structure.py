#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
period_px_structure.py — ТЕОРЕМА ПОЛЬЗОВАТЕЛЯ 3 (07.09, pro_math_prove):
Для простого Px и системы счисления NS > Px: если для простого P > Px
ord_NS(P) = T := Px−1, то структура периода 1/P имеет общую модель:
  1) P | Φ_T(NS) (гнездо — известное, §VI);
  2) Миди: d_{i+T/2} = NS−1−d_i (комплемент половин);
  3) движения АНТИсимметричны: Δ_{i+T/2} = −Δ_i (зигзаг «вверх-вниз» с
     симметричным замыканием — то, что пользователь видит);
  4) ТОЧНАЯ ФОРМУЛА для T=6: период = [q, x, x−q−1, NS−1−q, NS−1−x, NS+q−x],
     q = ⌊NS/P⌋, x = ⌊NS·(NS mod P)/P⌋ — и ранг-паттерн (если цифры различны)
     один из ДВУХ: 132645 (как 1/7 в базе 10) или 154623 (как 1/7 в базе 12).
  5) для общих T = Px−1: сколько форм (классов ранг-паттернов)?
Скан: NS = 8..60, T ∈ {6,10,12,16,18,22,28}, P — простые делители Φ_T(NS).
"""
import gmpy2
import sympy

T_LIST = [6, 10, 12, 16, 18, 22, 28]
NS_MAX = 60
B = 10**6

def cyclotomic(n, x):
    """Φ_n(x) через произведение (x^d − 1)^{μ(n/d)}."""
    import sympy as sp
    d = sp.divisors(n)
    num = 1
    den = 1
    for dd in d:
        e = sp.mobius(n // dd)
        if e == 1:
            num *= (x**dd - 1)
        elif e == -1:
            den *= (x**dd - 1)
    return num // den

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

def period_digits(ns, p, T):
    r = 1
    d = []
    for _ in range(T):
        d.append(ns*r//p)
        r = (ns*r) % p
    return d, (r == 1)

def rank_pattern(digits):
    s = sorted(set(digits))
    if len(s) != len(digits):
        return None, s
    return tuple(s.index(x)+1 for x in digits), s

def canon(patt):
    """Мин. вращение (форма с точностью до циклического сдвига)."""
    n = len(patt)
    best = patt
    for i in range(1, n):
        rot = patt[i:] + patt[:i]
        if rot < best:
            best = rot
    return best

def canon_mirror(patt):
    """Мин. вращение с учётом зеркала (rev)."""
    rev = tuple(reversed(patt))
    return min(canon(patt), canon(rev))

def main():
    results = {T: {} for T in T_LIST}
    print("Скан (NS = 8..60): пары (P, NS) с ord_NS(P) = T = Px−1")
    for ns in range(8, NS_MAX+1):
        for T in T_LIST:
            Phi = cyclotomic(T, ns)
            # делители ≤ B
            fac = sympy.factorint(Phi, limit=B)
            cof = Phi
            for p0, e in fac.items():
                for _ in range(e):
                    cof //= p0
            if cof > 1 and gmpy2.is_prime(cof):
                fac[cof] = fac.get(cof, 0) + 1
            for P in fac:
                if P <= T + 1:   # P > Px = T+1
                    continue
                if ord_p(ns, P) != T:
                    continue
                dg, closed = period_digits(ns, P, T)
                if not closed:
                    print(f"  ПРОБЛЕМА: период не замкнулся: P={P}, NS={ns}, T={T}")
                    continue
                patt, _ = rank_pattern(dg)
                key = canon_mirror(patt) if patt else None
                if key not in results[T]:
                    results[T][key] = []
                results[T][key].append((P, ns))
    # отчёт
    for T in T_LIST:
        entries = results[T]
        print(f"\n=== T = {T} (Px = {T+1}) ===")
        shapes = [k for k in entries if k is not None]
        deg = entries.get(None, [])
        print(f"  пар (P,NS): {sum(len(v) for v in entries.values())}; "
              f"форм ранг-паттернов (с точностью до вращения+зеркала): {len(shapes)}; "
              f"вырожденных (цифры повторяются): {len(deg)}")
        for k in sorted(shapes):
            print(f"    {k}: {entries[k][:4]}")
        if deg:
            print(f"    вырожденные: {deg[:4]}")

if __name__ == "__main__":
    main()
