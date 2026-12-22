#!/usr/bin/env python3
"""primes_from_periods.py — гипотеза владельца «цифры периода 1/P → группы простых» (22.12.2026).

Для простого P и базы b (2 <= b <= B) берём период 1/P в базе b (длина T = ord_P(b)) и
«декомпозируем» его в группы простых:

  digits     — простые среди цифр периода (0..b-1);
  subcyclic  — простые ПРЕФИКСЫ вращений периода (длина < T, старшая цифра != 0) [M20];
  substrings — простые среди всех подстрок периода (любая длина, без ведущего нуля);
  factors    — простые множители всех вращений (период как число, сдвиги);
  union      — объединение трёх множеств (subcyclic ∪ substrings ∪ factors) — «группа» базы b.

Запуск:
    python3 math/research/primes_from_periods.py 7          # P=7, базы 2..40
    python3 math/research/primes_from_periods.py 7 60
    python3 math/research/primes_from_periods.py 5
"""
from __future__ import annotations

import sys
from sympy import isprime, factorint


def factor_set(n: int) -> set[int]:
    return set(factorint(int(n)).keys())


def order_mod(a: int, P: int) -> int:
    """ord_P(a); 0 если a % P == 0."""
    a %= P
    if a == 0:
        return 0
    o = P - 1
    for q in factorint(P - 1):
        while o % q == 0 and pow(a, o // q, P) == 1:
            o //= q
    return o


def period_digits(P: int, b: int) -> tuple[int, list[int]]:
    """Цифры периода 1/P в базе b (длина T = ord_P(b))."""
    T = order_mod(b, P)
    r = 1
    digits = []
    for _ in range(T):
        r *= b
        digits.append(r // P)
        r %= P
    return T, digits


def val(digits: list[int], b: int) -> int:
    n = 0
    for d in digits:
        n = n * b + d
    return n


def analyze(P: int, b: int) -> dict:
    T, d = period_digits(P, b)
    rots = [d[i:] + d[:i] for i in range(T)]

    prime_digits = sorted({x for x in d if x >= 2 and isprime(x)})

    # sub-cyclic: простые префиксы вращений, длина < T, без ведущего нуля
    subcyclic: set[int] = set()
    for r in rots:
        if not r or r[0] == 0:
            continue
        n = 0
        for k in range(T - 1):
            n = n * b + r[k]
            if n >= 2 and isprime(n):
                subcyclic.add(n)

    # любые подстроки периода (без ведущего нуля)
    substrings: set[int] = set()
    for i in range(T):
        if d[i] == 0:
            continue
        n = 0
        for j in range(i, T):
            n = n * b + d[j]
            if n >= 2 and isprime(n):
                substrings.add(n)

    # простые множители вращений (циклические числа C·j)
    factors: set[int] = set()
    for r in rots:
        n = val(r, b)
        if n:
            factors |= factor_set(n)

    union = subcyclic | substrings | factors
    return dict(T=T, d=d, full=(T == P - 1), prime_digits=prime_digits,
                subcyclic=sorted(subcyclic), substrings=sorted(substrings),
                factors=sorted(factors), union=sorted(union))


def fmt_list(xs, limit=18):
    xs = list(xs)
    if len(xs) <= limit:
        return ", ".join(map(str, xs))
    return ", ".join(map(str, xs[:limit])) + f", … ({len(xs)} всего)"


def main():
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    B = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    print(f"=== primes_from_periods: P={P}, базы b=2..{B} ===")
    print("b    T  full  digits  period            prime_digits      |subcyc| |substr| |fac|  union")
    for b in range(2, B + 1):
        if b == P:
            continue
        a = analyze(P, b)
        print(f"{b:<4} {a['T']:<3} {'yes' if a['full'] else ' no'}   "
              f"{str(a['d']):<20} {str(a['prime_digits']):<18} "
              f"{len(a['subcyclic']):<8} {len(a['substrings']):<8} {len(a['factors']):<6} {len(a['union'])}")
    print()
    print("--- детали по базам (subcyclic / substrings / factors) ---")
    for b in range(2, B + 1):
        if b == P:
            continue
        a = analyze(P, b)
        print(f"\nb={b}  T={a['T']} {'FULL-REPTEND' if a['full'] else ''}  period={' '.join(map(str, a['d']))}")
        print("  subcyclic :", fmt_list(a["subcyclic"]))
        print("  substrings:", fmt_list(a["substrings"]))
        print("  factors   :", fmt_list(a["factors"]))
        print("  union     :", fmt_list(a["union"]))


if __name__ == "__main__":
    main()
