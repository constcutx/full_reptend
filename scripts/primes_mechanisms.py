#!/usr/bin/env python3
"""primes_mechanisms.py — механизмы связей «сети простых» (22.12.2026).

Проверяет два структурных факта о соседях P в базе b (T = ord_P(b)):

  (1) Блок из k цифр периода 1/P, начинающийся с остатка j in [1,P-1],
      равен floor(j*b^k / P)  (k <= T);
  (2) Число вращения периода (длина T) равно j * C, где C = (b^T - 1)/P,
      поэтому все простые множители вращений делят b^T - 1.

Плюс доля sub-простых q (простых значений подстрок длины <= L), для которых
q | b^k - 1 или q | b^k + 1 при некотором k <= T (наблюдение: доля не
универсальна, 37-59% по (P,b)).

Запуск: python3 math/research/primes_mechanisms.py [N=100] [B=20] [L=5] [Tmax=60]
"""
from __future__ import annotations

import sys
from statistics import mean

from sympy import isprime, primerange

from primes_closure import period_digits


def block_value(digits, b, start, k):
    """Значение k цифр периода, начиная с позиции start (0-based, по кругу)."""
    T = len(digits)
    n = 0
    for t in range(k):
        n = n * b + digits[(start + t) % T]
    return n


def check_floor_formula(P, b, digits):
    """(1): блок из k цифр == floor(j*b^k/P), где j = b^start mod P."""
    T = len(digits)
    ok = 0
    tot = 0
    for start in range(T):
        j = pow(b, start, P)
        for k in range(1, T + 1):
            val = block_value(digits, b, start, k)
            tot += 1
            if val == (j * b ** k) // P:
                ok += 1
    return ok, tot


def check_rotation_factor(P, b, digits):
    """(2): вращение длины T делится на C=(b^T-1)/P (и C | b^T-1)."""
    T = len(digits)
    C = (b ** T - 1) // P
    assert (b ** T - 1) % P == 0
    ok = 0
    for start in range(T):
        val = block_value(digits, b, start, T)
        if val % C == 0 and C % C == 0 and (b ** T - 1) % C == 0:
            ok += 1
    return ok, T


def divides_pm_one(q, b, T):
    """Есть ли k in [1,T] с q | b^k - 1 или q | b^k + 1."""
    r = 1
    for _ in range(T):
        r = (r * b) % q
        if r == 1 or r == q - 1:
            return True
    return False


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    B = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    L = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    Tmax = int(sys.argv[4]) if len(sys.argv) > 4 else 60

    ps = list(primerange(3, N + 1))
    ok1 = tot1 = ok2 = tot2 = 0
    fracs = []
    by_p = {}          # P -> [good, total] (все базы)
    all_sub = set()
    good_sub = set()
    for P in ps:
        gp = tp = 0
        for b in range(2, B + 1):
            if b % P == 0:
                continue
            d = period_digits(P, b)
            T = len(d)
            if T == 0 or T > Tmax:
                continue
            a1, t1 = check_floor_formula(P, b, d)
            ok1 += a1
            tot1 += t1
            a2, t2 = check_rotation_factor(P, b, d)
            ok2 += a2
            tot2 += t2
            # sub-простые (длины 1..L, без ведущего нуля)
            subs = set()
            for i in range(T):
                if d[i] == 0:
                    continue
                n = 0
                for j in range(i, min(T, i + L)):
                    n = n * b + d[j]
                    if n >= 2 and isprime(n):
                        subs.add(int(n))
            if subs:
                good = {q for q in subs if divides_pm_one(q, b, T)}
                fracs.append(len(good) / len(subs))
                gp += len(good)
                tp += len(subs)
                all_sub |= subs
                good_sub |= good
        if tp:
            by_p[P] = (gp, tp)

    frac_p = [g / t for g, t in by_p.values()]
    print(f"primes_mechanisms: N={N}, B={B}, L={L}, Tmax={Tmax}")
    print(f"(1) блок k цифр == floor(j*b^k/P): {ok1}/{tot1}")
    print(f"(2) вращение делится на C=(b^T-1)/P: {ok2}/{tot2}")
    print(f"sub-простых всего (различных): {len(all_sub)}; "
          f"из них q | b^k±1 (k<=T): {len(good_sub)} ({len(good_sub)/max(1,len(all_sub)):.1%})")
    print(f"доля по парам (P,b) с непустым sub-множеством: "
          f"min={min(fracs):.1%}, max={max(fracs):.1%}, mean={mean(fracs):.1%} "
          f"(пар: {len(fracs)})")
    print(f"доля по P (все базы 2..{B}): "
          f"min={min(frac_p):.1%}, max={max(frac_p):.1%}, mean={mean(frac_p):.1%} "
          f"(P: {len(frac_p)})")


if __name__ == "__main__":
    main()
