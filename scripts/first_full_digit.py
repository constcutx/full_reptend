#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
first_full_digit.py — ГИПОТЕЗА ПОЛЬЗОВАТЕЛЯ (07.09, pro_math_prove) — ОПТИМИЗИРОВАНО.
Для каждого простого P > 2: b = P + g (g — наименьший примитивный корень mod P) —
первая база > P с ord_P(b) = P−1. Проверяем: цифра P встречается в периоде 1/P,
а именно при остатке r = P−g+1: ⌊(P+g)(P−g+1)/P⌋ = P (т.к. все остатки 1..P−1
лежат в ⟨g⟩ — g примитивен, полный период строить НЕ нужно).
Условие формулы: g(g−1) < P. Единственность: unfolded ⟹ цифры различны ⟹ ровно 1 раз.
"""
import gmpy2

def least_prim_root(p):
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
        if all(pow(g, m//q, p) != 1 for q in facts):
            return g
    return None

def main():
    LIM = 10**6
    n = n_digit = n_gg = 0
    fails = []
    max_g = 0
    max_g_p = 0
    for p in range(3, LIM):
        if not gmpy2.is_prime(p): continue
        g = least_prim_root(p)
        if g > max_g:
            max_g = g
            max_g_p = p
        b = p + g
        n += 1
        if g*(g-1) < p:
            n_gg += 1
        # формула: r = p−g+1
        r = p - g + 1
        d = (b*r)//p
        if d == p:
            n_digit += 1
        else:
            # редкий случай — проверить прямо: есть ли цифра P вообще
            # (цифра P ⟺ ∃s ∈ [0, p−2]: ⌊b·g^s/P⌋ = P ⟺ ∃r: P² ≤ r·b < P²+P)
            found = False
            # интервальный поиск: r·b ∈ [P², P²+P) ⟺ r ∈ [ceil(P²/b), ceil((P²+P)/b))
            lo = (p*p + b - 1) // b
            hi = (p*p + p + b - 1) // b
            for rr in range(lo, hi):
                if (b*rr)//p == p:
                    found = True
                    break
            if not found and len(fails) < 10:
                fails.append((p, g))
    print(f"Простые P < {LIM}: {n}")
    print(f"  цифра P при r = P−g+1 (формула): {n_digit}/{n}")
    print(f"  g(g−1) < P: {n_gg}/{n}")
    print(f"  max наименьший примитивный корень: g={max_g} при P={max_g_p}")
    print(f"  контрпримеры: {fails if fails else 'НЕТ'}")

if __name__ == "__main__":
    main()
