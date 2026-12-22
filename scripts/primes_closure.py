#!/usr/bin/env python3
"""primes_closure.py — «модель развёртывания» простых (гипотеза владельца, 22.12.2026).

Идея: из простого P можно получить «циклические числа» в разных базах b; декомпозиция их
периодов 1/P даёт группу новых простых (соседей). Начать с минимального множества и
развёртывать — покрывает ли это все простые?

Соседи P (для баз b = 2..B):
   digits    — простые цифры периода (0..b-1);
   substr    — простые подстроки длины 1..L (без ведущего нуля);
   factors   — простые множители ВСЕХ подстрок длины 1..L (сюда входят и «не простые»,
               напр. 57 = 3·19 → 3, 19);
   rot_fac   — простые множители вращений (полных чисел-периодов, сдвигов) — как в M20.

BFS: старт S0 → шаг 1 (соседи S0), шаг 2 (соседи новых), ...
Вопрос: покрытие первых K простых после k шагов.

Запуск: python3 math/research/primes_closure.py [B=20] [L=6] [N=300] [K=100]
"""
from __future__ import annotations

import sys
from collections import deque
from sympy import isprime, factorint, primerange


def order_mod(a: int, P: int) -> int:
    a %= P
    if a == 0:
        return 0
    o = P - 1
    for q in factorint(P - 1):
        while o % q == 0 and pow(a, o // q, P) == 1:
            o //= q
    return o


def period_digits(P: int, b: int) -> list[int]:
    T = order_mod(b, P)
    if T == 0:
        return []
    r = 1
    d = []
    for _ in range(T):
        r *= b
        d.append(r // P)
        r %= P
    return d


def neighbours(P: int, B: int, L: int, Tmax: int = 60) -> set[int]:
    """Простые-соседи P по базам b=2..B (подстроки длины 1..L + множители + вращения).

    Базы с T = ord_P(b) > Tmax пропускаются (ограничение вычислимости).
    """
    out: set[int] = set()
    for b in range(2, B + 1):
        if b % P == 0:
            continue
        d = period_digits(P, b)
        T = len(d)
        if T == 0 or T > Tmax:
            continue
        # digits
        for x in d:
            if x >= 2 and isprime(x):
                out.add(int(x))
        # substrings (length 1..L), simple + factors
        for i in range(T):
            if d[i] == 0:
                continue
            n = 0
            for j in range(i, min(T, i + L)):
                n = n * b + d[j]
                if n < 2:
                    continue
                if isprime(n):
                    out.add(int(n))
                else:
                    out.update(int(q) for q in factorint(n))
        # rotations (full numbers) factors — как M20 (только для коротких T)
        if T <= 12:
            for i in range(T):
                n = 0
                for k in range(T):
                    n = n * b + d[(i + k) % T]
                if n > 1:
                    out.update(int(q) for q in factorint(n))
    return out


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    L = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    K = int(sys.argv[4]) if len(sys.argv) > 4 else 100
    Tmax = int(sys.argv[5]) if len(sys.argv) > 5 else 60

    primes = list(primerange(2, N + 1))
    firstK = list(primerange(2, 10000))[:K]   # «первые K простых» — цель покрытия

    start = {7}
    seen = set(start)
    frontier = set(start)
    step = 0
    print(f"primes_closure: B={B}, L={L}, N={N}, K={K}; старт={sorted(start)}; простых всего до {N}: {len(primes)}")
    while frontier and step < 20:
        step += 1
        new = set()
        for P in sorted(frontier):
            nb = neighbours(P, B, L, Tmax)
            nb = {q for q in nb if q <= N}
            new |= nb - seen
        seen |= new
        frontier = new
        cov_all = len(seen & set(primes)) / len(primes)
        covK = len(seen & set(firstK)) / len(firstK)
        print(f"шаг {step:2d}: новых {len(new):4d}; всего {len(seen):4d}; "
              f"покрыто из простых<={N}: {len(seen & set(primes))}/{len(primes)} ({cov_all:.1%}); "
              f"из первых {K}: {len(seen & set(firstK))}/{K} ({covK:.1%})")
        if not new:
            break
    miss = sorted(set(primes) - seen)
    print(f"\nне покрыто (из <={N}): {len(miss)}: {miss[:60]}")
    missK = sorted(set(firstK) - seen)
    print(f"не покрыто из первых {K}: {len(missK)}: {missK[:30]}")


if __name__ == "__main__":
    main()
