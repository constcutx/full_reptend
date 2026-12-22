#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""reptend_n3_check.py — проверка гипотезы о 3rd reptend (13.09.2026).

ОПРЕДЕЛЕНИЕ (ath/docs/nth_reptend_prime.tex §n-th Reptend Primes):
  P — k-й рептенд в базе b, если ord_P(b) = (P-1)/k  (период 1/P в базе b равен (P-1)/k).

ГИПОТЕЗА ПОЛЬЗОВАТЕЛЯ (3rd reptend, k=3):
  P имеет 3rd reptend (в некоторой базе) ⟺ (P-1)/2 имеет множитель 3 (⟺ 3 | (P-1)/2).

Проверяем для всех простых P < limit:
  (A) ∃ b: ord_P(b) = (P-1)/3   [перебор баз, только если 3 | P-1]
  (B) 3 | (P-1)/2
Сравнение (A) vs (B), минимальные базы, прямая длина периода 1/P в базе b_min.
Плюс заготовка обобщения: для k = 2..8 проверить ∃b: ord = (P-1)/k при k | P-1.

Запуск: python3 ath/research/reptend_n3_check.py [limit]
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


def order_of(b, p, fac_pm1):
    o = p - 1
    for q in fac_pm1:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def period_len_direct(P, b):
    """Длина периода 1/P в базе b (эмуляция длинного деления)."""
    r = 1 % P
    seen = {}
    steps = 0
    while r not in seen:
        seen[r] = steps
        r = (r * b) % P
        steps += 1
    return steps - seen[r]


def find_base(P, k):
    """Наименьшая база b (2..P-1) с ord_P(b) = (P-1)/k, или None."""
    if (P - 1) % k != 0:
        return None
    fac = factorize(P - 1)
    target = (P - 1) // k
    for b in range(2, P):
        if order_of(b, P, fac) == target:
            return b
    return None


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    primes = [p for p in primes_upto(limit) if p > 3]
    cntA = cntB = 0
    mism = []
    examples = []
    for P in primes:
        bmin = find_base(P, 3)
        A = bmin is not None
        B = ((P - 1) // 2) % 3 == 0
        cntA += A
        cntB += B
        if A != B:
            mism.append((P, A, B))
        if A and len(examples) < 12:
            plen = period_len_direct(P, bmin)
            examples.append((P, bmin, (P - 1) // 3, plen, plen == (P - 1) // 3))
    print("(3rd reptend) простых проверено:", len(primes))
    print("(A) существует база с ord=(P-1)/3:", cntA, "| (B) 3 | (P-1)/2:", cntB)
    print("расхождений A vs B:", len(mism), mism[:10])
    print("примеры (P, b_min, (P-1)/3, период_напрямую, совпало):")
    for e in examples:
        print("   ", e)

    # ---- заготовка обобщения: k = 2..8 ----
    small = [p for p in primes_upto(5000) if p > 10]
    for k in range(2, 9):
        tested = found = missing = 0
        for P in small:
            if (P - 1) % k != 0:
                continue
            tested += 1
            if find_base(P, k) is not None:
                found += 1
            else:
                missing += 1
                if missing <= 5:
                    print("   MISS k=", k, P)
        print(f"(обобщение) k={k}: простых с k|P-1: {tested}, найдено баз: {found}, не найдено: {missing}")
    print("RESULT: завершено")


if __name__ == "__main__":
    main()
