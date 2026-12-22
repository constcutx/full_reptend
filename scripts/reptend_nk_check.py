#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""reptend_nk_check.py — проверка семейства k-х рептендов (13.09.2026).

Формулировки пользователя (13.09, дословно):
  (1) «Для любого P >= 3 всегда будет NS система счисления, в которой 1/P будет
       2nd reptend prime — т.е. содержать два цикла и длина каждого будет (P-1)/2».
  (2) «Если для простого числа P в результат выражения P-1 кратен 4м, то у этого
       числа будет 4th reptend форма».
  (0) Общее (наша проверяемая форма): k-й рептенд (ord_P(b) = (P-1)/k) существует
      ⟺ k | P-1.

Проверяем (простые P < limit):
  * k=2: все простые P>2 должны иметь базу (свод + минимальные базы);
  * k=4: все простые P≡1 (mod 4) должны иметь базу;
  * k=5..21: сводка found/missing;
  * составные P <= 400 (контроль части (1) для не-простых: ищем провалы).

Запуск: python3 ath/research/reptend_nk_check.py [limit]
"""
import sys
from math import gcd, isqrt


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


def find_base(P, k, fac, b_top):
    """Наименьшая база b in [2, b_top] с ord_P(b) = (P-1)/k, или None."""
    if (P - 1) % k != 0:
        return None
    target = (P - 1) // k
    for b in range(2, b_top + 1):
        if b % P == 0:
            continue
        if order_of(b, P, fac) == target:
            return b
    return None


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    primes = [p for p in primes_upto(limit) if p > 3]

    # ---------- k = 2 ----------
    fac_cache = {}
    found2 = missing2 = 0
    ex2 = []
    for P in primes:
        fac = fac_cache.setdefault(P, factorize(P - 1))
        b = find_base(P, 2, fac, 2 * P + 2)
        if b is None:
            missing2 += 1
            if missing2 <= 10:
                print("MISS k=2:", P)
        else:
            found2 += 1
            if len(ex2) < 15:
                ex2.append((P, b, (P - 1) // 2))
    print(f"(k=2) простых проверено: {len(primes)}, найдено: {found2}, нет: {missing2}")
    print("(k=2) примеры (P, b_min, период (P-1)/2):", ex2)

    # ---------- k = 4 ----------
    p4 = [p for p in primes if (p - 1) % 4 == 0]
    found4 = missing4 = 0
    ex4 = []
    for P in p4:
        fac = fac_cache.setdefault(P, factorize(P - 1))
        b = find_base(P, 4, fac, 2 * P + 2)
        if b is None:
            missing4 += 1
            if missing4 <= 10:
                print("MISS k=4:", P)
        else:
            found4 += 1
            if len(ex4) < 15:
                ex4.append((P, b, (P - 1) // 4))
    print(f"(k=4) простых P≡1 mod 4: {len(p4)}, найдено: {found4}, нет: {missing4}")
    print("(k=4) примеры (P, b_min, период (P-1)/4):", ex4)

    # ---------- k = 5..21 ----------
    small = [p for p in primes_upto(5000) if p > 3]
    for k in range(5, 22):
        tested = found = missing = 0
        first_ex = []
        for P in small:
            if (P - 1) % k != 0:
                continue
            tested += 1
            fac = fac_cache.setdefault(P, factorize(P - 1))
            b = find_base(P, k, fac, 2 * P + 2)
            if b is None:
                missing += 1
                if missing <= 5:
                    print(f"MISS k={k}:", P)
            else:
                found += 1
                if len(first_ex) < 3:
                    first_ex.append((P, b))
        print(f"(k={k}) с k|P-1: {tested}, найдено: {found}, нет: {missing}, примеры: {first_ex}")

    # ---------- составные (контроль формулировки (1) для не-простых) ----------
    comp_bad = []
    comp_ok = 0
    for P in range(5, 401):
        if P in set(primes_upto(400)):
            continue
        if (P - 1) % 2 != 0:
            continue
        fac = factorize(P - 1)
        b = find_base(P, 2, fac, 2 * P + 2)
        if b is None:
            comp_bad.append(P)
        else:
            comp_ok += 1
    print(f"(составные, 2nd) ok: {comp_ok}, провалы: {len(comp_bad)} → первые: {comp_bad[:15]}")
    print("RESULT: завершено")


if __name__ == "__main__":
    main()
