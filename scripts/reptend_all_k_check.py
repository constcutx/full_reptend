#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""reptend_all_k_check.py — конструктивная проверка ОБЩЕЙ ТЕОРЕМЫ k-х рептендов (13.09.2026).

Общая теорема: k-й рептенд существует ⟺ k | P-1.
Конструкция базы: если g — примитивный корень mod P и k | P-1, то
b = g^k имеет ord_P(b) = (P-1)/gcd(P-1,k) = (P-1)/k.

Для каждого простого P < limit и каждого k in 2..kmax с k | (P-1):
проверяем ord_P(g^k) == (P-1)/k напрямую (по определению порядка).

Запуск: python3 ath/research/reptend_all_k_check.py [limit] [kmax]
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


def order_of(b, p, fac_pm1):
    o = p - 1
    for q in fac_pm1:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 21
    pairs = 0
    fails = 0
    stats = {}
    examples = {}
    for P in primes_upto(limit):
        if P < 3:
            continue
        fac = factorize(P - 1)
        g = first_prim_root(P, fac)
        for k in range(2, kmax + 1):
            if (P - 1) % k:
                continue
            b = pow(g, k, P)
            o = order_of(b, P, fac)
            pairs += 1
            stats[k] = stats.get(k, 0) + 1
            if o != (P - 1) // k:
                fails += 1
                if fails <= 10:
                    print("FAIL", P, k, "got", o, "want", (P - 1) // k)
            if k in (2, 3, 4, 5, 6, 7) and len(examples.get(k, [])) < 6:
                examples.setdefault(k, []).append(P)
    print(f"limit={limit}, kmax={kmax}: пар (P,k) проверено: {pairs}, провалов: {fails}")
    print("распределение по k (P<limit):", dict(sorted(stats.items())))
    print("первые простые по k:", {k: v for k, v in sorted(examples.items())})
    print("RESULT:", "ALL OK" if fails == 0 else "HAS FAILURES")


if __name__ == "__main__":
    main()
