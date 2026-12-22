#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""binary_cyclic_research.py — классы full-reptend по базам + бинарные циклические числа (13.09.2026).

Секции:
  A. Классы F_b = {простые P : ord_P(b) = P−1} (b — примитивный корень mod P) для b=2..12:
     мощность/плотность до LIMIT, первые элементы, распределение по P mod 8 (b=2),
     контроль: F_b = ∅ при b = квадрат (4, 9, ...).
  B. Бинарные циклические числа C = (2^(P−1)−1)/P для P ∈ F_2 (P ≤ B2):
     T1: число единиц в C == (P−1)/2 (сумма цифр периода = (b−1)(P−1)/2);
     T2: половины периода — побитовые комплементы (A + B == 2^h − 1, без переносов);
     T3: 1/P = Σ_{n≥0} (−1)^n a / 2^(h(n+1))  с a = (2^h+1)/P — целым! (знакопеременная прогрессия);
     Дискрепанс X = Σ(−1)^i d_i по полному периоду.
  C. Последовательность F_2: гэпы, мода 8, крайние значения.
  D. Пересечения классов F_b ∩ F_c; сравнение с плотностью 0.3739558136 (Артин).
  E. Тернарные циклические числа: для P ∈ F_3 — сумма цифр периода = (3−1)(P−1)/2 = P−1;
     знакопеременная прогрессия с (3^h+1)/P.

Запуск: python3 ath/research/binary_cyclic_research.py [LIMIT] [B2]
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


def order_of(b, p, fac):
    o = p - 1
    for q in fac:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def period_digits(num, den, base):
    r = num % den
    digs = []
    rems = []
    for _ in range(den - 1):
        d = (r * base) // den
        r = (r * base) % den
        digs.append(d)
        rems.append(r)
        if r == num % den:
            break
    return digs


def main():
    LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    B2 = int(sys.argv[2]) if len(sys.argv) > 2 else 5000
    primes = [p for p in primes_upto(LIMIT) if p > 2]
    facs = {p: factorize(p - 1) for p in primes}
    print(f"=== A. КЛАССЫ F_b (простые до {LIMIT}, всего {len(primes)}) ===")
    A_ARTIN = 0.3739558136
    F = {}
    for b in range(2, 13):
        F[b] = [p for p in primes if b % p != 0 and order_of(b, p, facs[p]) == p - 1]
        dens = len(F[b]) / len(primes)
        print(f"b={b:2d}: |F_b|={len(F[b]):5d}  плотность={dens:.4f}  (Артин~{A_ARTIN:.4f})  первые: {F[b][:12]}")
    print("контроль квадратов: |F_4| =", len(F[4]), "| |F_9| =", len(F[9]), "(ожидается 0)")
    # b=2 по модулю 8
    buckets = {}
    for p in F[2]:
        buckets[p % 8] = buckets.get(p % 8, 0) + 1
    print("F_2 mod 8:", dict(sorted(buckets.items())), " (теория: только 3 и 5)")

    print()
    print(f"=== B. БИНАРНЫЕ ЦИКЛИЧЕСКИЕ ЧИСЛА (P из F_2, P <= {B2}) ===")
    ok1 = ok2 = ok3 = 0
    fails = []
    rows = []
    f2_small = [p for p in F[2] if p <= B2]
    for p in f2_small:
        C = (pow(2, p - 1) - 1) // p
        bits = bin(C)[2:].rjust(p - 1, "0")
        h = (p - 1) // 2
        ones = bits.count("1")
        c1 = (ones == h)
        A = int(bits[:h], 2)
        B = int(bits[h:], 2)
        c2 = (A + B == (1 << h) - 1)
        c3 = (((1 << h) + 1) % p == 0)
        X = sum((1 if i % 2 == 0 else -1) * int(ch) for i, ch in enumerate(bits))
        ok1 += c1
        ok2 += c2
        ok3 += c3
        if not (c1 and c2 and c3):
            fails.append((p, c1, c2, c3))
        if len(rows) < 16 or p <= 67:
            rows.append((p, str(C), bits, ones, h, X))
    for (p, C, bits, ones, h, X) in rows:
        print(f"P={p:3d} h={h:3d} C={C if len(C)<=40 else C[:37]+'...'} bits={bits if len(bits)<=44 else bits[:41]+'...'} ones={ones} X={X}")
    n = len(f2_small)
    print(f"ИТОГ: проверено P: {n}; T1(ones=(P-1)/2): {ok1}/{n}; T2(halves complement): {ok2}/{n}; T3(P | 2^h+1): {ok3}/{n}")
    if fails:
        print("ПРОВАЛЫ:", fails[:10])

    print()
    print("=== C. СЕКВЕНЦИЯ F_2: гэпы/статистика ===")
    gaps = [F[2][i + 1] - F[2][i] for i in range(len(F[2]) - 1)]
    from collections import Counter
    cnt = Counter(gaps)
    print("топ-10 гэпов:", cnt.most_common(10))
    print("max гэп:", max(gaps), "при P=", F[2][gaps.index(max(gaps))] if gaps else None)
    print("первые 30 F_2:", F[2][:30])
    print("последние 5 F_2 до", LIMIT, ":", F[2][-5:])

    print()
    print("=== D. ПЕРЕСЕЧЕНИЯ КЛАССОВ ===")
    pairs = [(2, 3), (2, 5), (2, 7), (2, 10), (3, 5), (3, 6), (5, 7)]
    for (b1, b2) in pairs:
        s1, s2 = set(F[b1]), set(F[b2])
        inter = s1 & s2
        print(f"|F_{b1} ∩ F_{b2}| = {len(inter)}  доля={len(inter)/len(primes):.4f}  (A^2≈{A_ARTIN**2:.4f})  первые: {sorted(inter)[:8]}")

    print()
    print(f"=== E. ТЕРНАРНЫЕ ЦИКЛИЧЕСКИЕ ЧИСЛА (P из F_3, P <= {min(B2, 2000)}) ===")
    okE1 = okE2 = 0
    nE = 0
    shown = 0
    for p in [x for x in F[3] if x <= min(B2, 2000)]:
        digs = period_digits(1, p, 3)
        if len(digs) != p - 1:
            continue
        nE += 1
        c1 = (sum(digs) == p - 1)
        h = (p - 1) // 2
        c2 = (((3 ** h) + 1) % p == 0)
        okE1 += c1
        okE2 += c2
        if shown < 8:
            print(f"P={p:3d}: период(3)= {''.join(map(str,digs))[:48]}  сумма={sum(digs)}  (3^h+1)%P==0: {c2}")
            shown += 1
    print(f"ИТОГ тернар: {nE} простых; сумма цифр = P-1: {okE1}/{nE}; P | 3^h+1: {okE2}/{nE}")
    print("RESULT: завершено")


if __name__ == "__main__":
    main()
