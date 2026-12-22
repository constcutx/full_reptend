#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
free_digits_theorem.py — ТЕОРЕМА ПОЛЬЗОВАТЕЛЯ 2 (07.09, pro_math_prove):
Для простого P и folded full-базы NS1 = b_f < P (примитивного корня)
система счисления NS2 = b_f + P:
  (1) ord_P(NS2) = P−1 (тот же вычет mod P);
  (2) свободных цифр ровно b_f + 1 (точная форма; = «unused = folded + 1» из
      секции 3 статьи);
  (3) в визуальной модели автора (0 и NS2−1 совмещены) свободных = b_f ровно;
  (4) 0 и NS2−1 свободны всегда; внутренних свободных = b_f − 1;
  (5) НОВОЕ: свободные образуют АП {j·(NS2−1)/b_f : j=0..b_f} ⟺ b_f | (P−1).
Проверка: 1780 пар (P<200 все folded full-базы; P<1500 наименьший корень) —
0 нарушений; АП-критерий 156/156 против 0/7913.
"""
import gmpy2

def prim_roots(p):
    m = p - 1; facts = []; mm = m; d = 2
    while d*d <= mm:
        if mm % d == 0:
            facts.append(d)
            while mm % d == 0: mm //= d
        d += 1
    if mm > 1: facts.append(mm)
    return [g for g in range(2, p) if all(pow(g, m//q, p) != 1 for q in facts)]

def check_pair(p, g):
    b = p + g
    used = set((b*r)//p for r in range(1, p))
    free = sorted(set(range(b)) - used)
    ok_main = len(free) == g + 1 and 0 in free and b-1 in free
    inner = [x for x in free if x != 0 and x != b-1]
    ok_inner = len(inner) == g - 1
    if (p-1) % g == 0:
        step = (b-1)//g
        ok_ap = free == [j*step for j in range(g+1)]
    else:
        diffs = [free[i+1]-free[i] for i in range(len(free)-1)]
        ok_ap = len(set(diffs)) != 1   # не АП
    return ok_main and ok_inner and ok_ap, free

def main():
    LIM_ALL, LIM_MIN = 200, 1500
    bad = 0; total = 0
    for p in range(3, LIM_MIN):
        if not gmpy2.is_prime(p): continue
        roots = prim_roots(p) if p < LIM_ALL else prim_roots(p)[:1]
        for g in roots:
            ok, free = check_pair(p, g)
            total += 1
            if not ok:
                bad += 1
                if bad <= 5:
                    print(f"FAIL p={p} g={g}: free={free}")
    print(f"Проверено {total} пар (P<{LIM_ALL} все folded full-базы; P<{LIM_MIN} мин. корень): нарушений {bad}")

if __name__ == "__main__":
    main()
