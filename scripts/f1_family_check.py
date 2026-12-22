#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""f1_family_check.py — численная разведка семейства F1x (13.09.2026).

Проверяет МАСТЕР-КРИТЕРИЙ цифрового спектра unfolded-баз q = m*P + s
(s — примитивный корень mod P, т.е. q — полная база: ord_P(q) = P-1):

  (M)  цифра d появляется в периоде 1/P (база q)  <=>  (d*P mod q) > q - P;
       позиция: r = floor(d*P/q) + 1  (уникальна).

Следствия:
  (1) все цифры периода РАЗЛИЧНЫ (q > P) — ровно P-1 различных цифр;
  (2) пропущено ровно q - P + 1 цифр;
  (3) F1 (частный случай m=1, d=P): цифра P есть <=>
      существует k: (k-1)P < s(s-k) <= kP;
  (4) каскад цифр у стыка (m=1, r = P-s+k):
      d_k = floor((P+s)(P-s+k)/P) = P + k - ceil(s(s-k)/P),  k = 1..s-1.

Прогон: python3 ath/research/f1_family_check.py [limit]   (limit по умолчанию 2000)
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


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    bases = 0
    total_d = 0
    crit_bad = dist_bad = skip_bad = f1_bad = casc_bad = pos_bad = 0
    for P in primes_upto(limit):
        if P < 3:
            continue
        fac = factorize(P - 1)
        roots = [s for s in range(2, P) if is_prim_root(s, P, fac)]
        for s in roots[:2]:
            for m in (1, 2, 3):
                q = m * P + s
                bases += 1
                # цифры периода: r = 1..P-1 (полная база => все остатки)
                ds = [q * r // P for r in range(1, P)]
                dset = set(ds)
                # (1) все различны
                if len(dset) != P - 1:
                    dist_bad += 1
                    print("DIST FAIL", P, s, m, len(dset))
                # (2) число пропущенных = q - P + 1
                if q - len(dset) != q - P + 1:
                    skip_bad += 1
                    print("SKIP FAIL", P, s, m, q - len(dset), q - P + 1)
                # (M) мастер-критерий и позиция
                for d in range(q):
                    total_d += 1
                    crit = (d * P) % q > q - P
                    pres = d in dset
                    if crit != pres:
                        crit_bad += 1
                        if crit_bad <= 5:
                            print("CRIT FAIL", P, s, m, d, "pres=", pres, "crit=", crit)
                    elif crit:
                        rp = d * P // q + 1
                        if q * rp // P != d:
                            pos_bad += 1
                            if pos_bad <= 5:
                                print("POS FAIL", P, s, m, d)
                if m == 1:
                    # (3) F1: d=P есть <=> существует k: (k-1)P < s(s-k) <= kP
                    presP = P in dset
                    critk = any((k - 1) * P < s * (s - k) <= k * P for k in range(1, s))
                    if presP != critk:
                        f1_bad += 1
                        print("F1 FAIL", P, s)
                    # (4) каскад у стыка
                    for k in range(1, s):
                        dk = (q * (P - s + k)) // P
                        formula = P + k - (s * (s - k) + P - 1) // P
                        if dk != formula:
                            casc_bad += 1
                            print("CASC FAIL", P, s, k, dk, formula)
    print("P-limit:", limit)
    print("bases:", bases, "| d-checks:", total_d)
    print("crit_bad:", crit_bad, "| pos_bad:", pos_bad, "| dist_bad:", dist_bad,
          "| skip_bad:", skip_bad, "| f1_bad:", f1_bad, "| casc_bad:", casc_bad)
    ok = (crit_bad == pos_bad == dist_bad == skip_bad == f1_bad == casc_bad == 0)
    print("RESULT:", "ALL OK" if ok else "HAS FAILURES")


if __name__ == "__main__":
    main()
