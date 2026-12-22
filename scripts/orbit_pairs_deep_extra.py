#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
orbit_pairs_deep_extra.py — дополнительные проверки к orbit_pairs_deep.py.

1. Универсальная квартика: для всех пар проверить 10^{(Q-1)/4} mod Q == Q-1
   (10 — QR, но НЕ биквадратичный вычет mod Q).
2. Детали критерия сдвигов: (7,13), (727,1453), примеры пар, срывающихся на s=2.
3. Кросс-проверка статьи для базы 2 (до 2*10^5): пары (P, 2P-1), Q mod 16,
   Q=a^2+16b^2 (ожидание 91/91) и Q=a^2+64b^2 (ожидание 0/91).

Запуск: python3 ath/research/orbit_pairs_deep_extra.py [--tsv ...] [--limit2 200000]
Выход:  ath/research/orbit_pairs_deep_extra.txt
"""
import argparse
import os
from math import isqrt

import numpy as np


def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool)
    s[0:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def distinct_primes_small(n):
    r = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            r.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        r.append(n)
    return r


def full_rep(P, b):
    qs = distinct_primes_small(P - 1)
    return all(pow(b, (P - 1) // q, P) != 1 for q in qs) and pow(b, P - 1, P) == 1


def solve_rep(Q, k):
    bmax = isqrt(Q // k)
    for b in range(0, bmax + 1):
        r = Q - k * b * b
        a = isqrt(r)
        if a * a == r:
            return (a, b)
    return None


def qr_count_less(x, Q):
    c = 0
    half = (Q - 1) // 2
    for y in range(1, x):
        if pow(y, half, Q) == 1:
            c += 1
    return c


def shift_full(P, Q, base):
    T = P - 1
    seqQ = []
    cur = 1
    for _ in range(T):
        seqQ.append(cur)
        cur = cur * 10 % Q
    order = sorted(seqQ)
    rankmap = {v: i for i, v in enumerate(order)}
    ranksQ = [rankmap[v] for v in seqQ]
    seqP = []
    cur = 1
    for _ in range(T):
        seqP.append(cur)
        cur = cur * base % P
    ok = all(ranksQ[s] == seqP[s] - 1 for s in range(T))
    shiftsQ = [0] * T
    for s, v in enumerate(seqQ):
        shiftsQ[rankmap[v]] = s
    return ok, ranksQ, seqP, shiftsQ


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tsv', default=os.path.join(
        os.path.dirname(os.path.abspath(__file__)), 'orbit_pairs_deep_pairs.tsv'))
    ap.add_argument('--limit2', type=int, default=200000)
    args = ap.parse_args()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       'orbit_pairs_deep_extra.txt')
    W = open(out, 'w')
    def w(s):
        print(s)
        W.write(s + '\n')

    # ---------- 1+2: по TSV ----------
    rows = []
    with open(args.tsv) as f:
        hdr = f.readline().strip().split('\t')
        for line in f:
            v = line.rstrip('\n').split('\t')
            rows.append(dict(zip(hdr, v)))
    w("=" * 72)
    w(f"EXTRA: пар в TSV = {len(rows)}")
    w("=" * 72)
    # квантика 10
    vals = {}
    n_minus1 = n_plus1 = 0
    for r in rows:
        Q = int(r['Q'])
        e = (Q - 1) // 4
        v = pow(10, e, Q)
        vals[v] = vals.get(v, 0) + 1
        if v == Q - 1:
            n_minus1 += 1
        if v == 1:
            n_plus1 += 1
    w("\n[1] 10^((Q-1)/4) mod Q (все пары): распределение значений")
    w(f"    пар с 10^((Q-1)/4) == -1: {n_minus1}/{len(rows)}  "
      f"(всего различных значений: {len(vals)})")
    w(f"    пар с 10^((Q-1)/4) == +1: {n_plus1}/{len(rows)}")

    # (7,13)
    P0, Q0 = 7, 13
    ok5, rk5, sq5, sh5 = shift_full(P0, Q0, 5)
    ok10, rk10, sq10, sh10 = shift_full(P0, Q0, 10)
    w("\n[2a] (7,13): полные массивы")
    w(f"    база 5 (10^-1 mod 7): ranks={rk5}, seq={sq5}, совпадение={ok5}")
    w(f"    сдвиги орбиты 1/13 (sorted) = {sh5}")
    w(f"    база 10: ranks={rk10}, совпадение={bool(int(ok10))}")
    w(f"    база 12 (12 mod 7 = 5): тот же rank-паттерн => сдвиги те же")
    # (727,1453)
    P, Q = 727, 1453
    b_inv = pow(10, -1, P)
    rho1 = qr_count_less(10, Q)
    w(f"\n[2b] (727,1453):")
    w(f"    T={P-1}; 10^-1 mod P = {b_inv} ( > 9 ) => fixed-критерий рушится на s=1:")
    w(f"    цель s=1: {b_inv-1}; фактический rank_Q(10) = {rho1} (<=9)")
    w(f"    свободная база: r=rho1+1={rho1+1}; primitive root mod 727: "
      f"{all(pow(rho1+1, (P-1)//q, P) != 1 for q in distinct_primes_small(P-1))}")
    w(f"    при s=2 цель (r^2 mod P -1) = {(rho1+1)**2 % P - 1 if rho1+1 < P else 'n/a'}; "
      f"rank_Q(100 mod Q) = {qr_count_less(100 % Q, Q)}")
    # примеры fb=2
    ex = [r for r in rows if r['free_bad'] == '2'][:3]
    w("\n[2c] примеры пар, прошедших s=1 (свободная база) и сорвавшихся на s=2:")
    for r in ex:
        P = int(r['P']); Q = int(r['Q'])
        rho1 = int(r['rho1']); rc = int(r['r_cand'])
        t2 = pow(rc, 2, P) - 1
        a2 = qr_count_less(100 % Q, Q)
        t3 = pow(rc, 3, P) - 1
        a3 = qr_count_less(1000 % Q, Q)
        w(f"    P={P} Q={Q} r={rc} (rho1={rho1}): s2 target={t2}, fact={a2}; "
          f"s3 target={t3}, fact={a3}")

    # ---------- 3: база 2 до limit2 ----------
    N = args.limit2
    S = sieve_bool(2 * N)
    sb = S.tobytes()
    w(f"\n[3] база b=2 (до {N}): пары (P full_2, Q=2P-1 prime, ord_Q(2)=P-1)")
    pairs2 = []
    cand2 = 0
    for P in range(7, N + 1):
        if not sb[P]:
            continue
        Q = 2 * P - 1
        if not sb[Q]:
            continue
        cand2 += 1
        if not full_rep(P, 2):
            continue
        qs = distinct_primes_small(P - 1)
        if pow(2, P - 1, Q) != 1:
            continue
        if all(pow(2, (P - 1) // q, Q) != 1 for q in qs):
            pairs2.append(P)
    w(f"    candidates={cand2}, пар={len(pairs2)}; первые: {pairs2[:10]}")
    mod16 = {}
    rep16 = rep64 = 0
    for P in pairs2:
        Q = 2 * P - 1
        mod16[Q % 16] = mod16.get(Q % 16, 0) + 1
        if solve_rep(Q, 16):
            rep16 += 1
        if solve_rep(Q, 64):
            rep64 += 1
    w(f"    Q mod 16: {dict(sorted(mod16.items()))}")
    w(f"    Q=a^2+16b^2: {rep16}/{len(pairs2)};  Q=a^2+64b^2: {rep64}/{len(pairs2)}")
    w(f"    (статья: 91/91 с 16-формой, 0/91 с 64-формой)")
    # квартика 2
    q2 = sum(1 for P in pairs2 if pow(2, (2 * P - 2) // 4, 2 * P - 1) == 2 * P - 2)
    w(f"    2^((Q-1)/4) == -1: {q2}/{len(pairs2)}")

    # выборочные примеры пар до 10^7 (первые/последние) для отчёта
    w("\n[4] первые/последние пары base 10 (из TSV):")
    for r in rows[:12]:
        w(f"    P={r['P']}, Q={r['Q']}, T={r['T']}, v2={r['v2T']}, "
          f"Q%16={r['Q%16']}, rep16={r['rep16_a']},{r['rep16_b']}, "
          f"fixed_bad={r['fixed_bad']}, free_bad={r['free_bad']}")
    w("    ...")
    for r in rows[-5:]:
        w(f"    P={r['P']}, Q={r['Q']}, T={r['T']}, v2={r['v2T']}, "
          f"Q%16={r['Q%16']}, rep16={r['rep16_a']},{r['rep16_b']}")
    W.close()
    print(f"\nwritten: {out}")


if __name__ == '__main__':
    main()
