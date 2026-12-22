#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""f1_user_claims_check.py — проверка формулировок пользователя (13.09.2026).

(A) «Первая система NS > P, в которой период 1/P равен P−1, содержит цифру P»:
    NS = P + g (g — наименьший примитивный корень mod P). Ищем исключения (P=409, ...).

(B) «В любой последующей системе NS + P*n цифра P ВСЕГДА в 1/P»:
    проверяем n = 0..6 для всех простых P < limit, ищем контрпримеры,
    показываем объясняющий точный критерий: ((P^2 mod q) + P > q).

Запуск: python3 ath/research/f1_user_claims_check.py [limit]
"""
import sys
from math import isqrt


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(2, n + 1) if sieve[i]]


def factorize(n):
    f = {}
    while n % 2 == 0:
        f[2] = f.get(2, 0) + 1
        n //= 2
    d = 3
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def is_prim_root(s, p, fac):
    if s % p == 0:
        return False
    return all(pow(s, (p - 1) // q, p) != 1 for q in fac)


def first_prim_root(p, fac):
    for s in range(2, p):
        if is_prim_root(s, p, fac):
            return s
    return None


def digits(P, q):
    return [q * r // P for r in range(1, P)]


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    # ---------- (A) первая полная база ----------
    total = 0
    fails_A = []
    for P in primes_upto(limit):
        if P < 3:
            continue
        fac = factorize(P - 1)
        g = first_prim_root(P, fac)
        q = P + g
        total += 1
        if P not in set(digits(P, q)):
            fails_A.append((P, g))
    print("(A) простых проверено:", total)
    print("(A) исключений (цифры P нет в первой полной базе P+g):", len(fails_A), fails_A[:20])

    # ---------- (B) NS + P*n ----------
    checked = misses = 0
    first_miss = []
    ok_examples = []
    for P in primes_upto(min(limit, 300)):
        if P < 3:
            continue
        fac = factorize(P - 1)
        g = first_prim_root(P, fac)
        NS = P + g
        miss_n = []
        for n in range(0, 7):
            q = NS + P * n
            checked += 1
            has = P in set(digits(P, q))
            crit = ((P * P) % q) + P > q
            assert crit == has, (P, n, q, crit, has)
            if has:
                if n <= 2:
                    ok_examples.append((P, q, n))
            else:
                misses += 1
                miss_n.append(n)
        if miss_n:
            first_miss.append((P, NS, miss_n[0], miss_n))
    print("(B) пар (P, n<=6) проверено:", checked, "| без цифры P:", misses)
    print("(B) примеры 'работает':", ok_examples[:10])
    print("(B) первые 12 провалов (P, NS, первый n-провал, все n-провалы):")
    for rec in first_miss[:12]:
        print("   ", rec)

    # ---------- (C) сколько n вообще выживают ----------
    stats = {0: 0, 1: 0, 2: 0, 3: 0}
    for rec in first_miss:
        stats[min(rec[2], 3)] = stats.get(min(rec[2], 3), 0) + 1
    print("(C) распределение первого провала n (0,1,2,3=3+):", stats)
    print("RESULT: анализ завершён")


if __name__ == "__main__":
    main()
