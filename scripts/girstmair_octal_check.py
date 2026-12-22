#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Numerical verification of K. Girstmair,
"On the decimal digits of 1/p" (arXiv:2510.07873v4; Arch. Math. (Basel) 2026):
Theorems 1 and 2 (decimal digits) and Theorem 3 (octal digits).

Exact statements verified (as printed in the paper)
---------------------------------------------------
Notation. p > 3 prime, base b >= 2, 1/p = 0.(a_1 a_2 ... a_q) with
q = ord_p(b);  n_k = frequency of digit k in the period.
h1 = h(-p).  For Theorems 1, 2: h2 = h(-5p).  For Theorem 3: h2 = h(-2p).

Theorem 1  (p = 3 mod 4, ord_p(10) = (p-1)/2;  n_k counts all j = 1..(p-1)/2):

    n_k = (1/2) * ( floor((k+1) p / 10) - floor(k p / 10) + delta_k ),
    n_{9-k} = n_k - delta_k,      k = 0,...,4,

    p = 3 mod 8:   delta_0 = 0,
                   delta_1 = delta_4 = 3 h1 / 2 - h2 / 4,
                   delta_2 = -delta_1,
                   delta_3 = 3 h1 / 2 + h2 / 4;
    p = 7 mod 8:   delta_0 = h1 - h2/2,
                   delta_1 = h2/4,
                   delta_2 = 3 h2/4,
                   delta_3 = delta_4 = -delta_1.

Theorem 2  (p = 3 mod 4, 10 is a primitive root mod p; period length p-1;
            n_k counts odd positions j, n_k* counts even positions j):

    n_k = (1/2) * ( floor((k+1) p / 10) - floor(k p / 10) + delta_k ),
    n_{9-k} = n_k - delta_k,      k = 0,...,4,

    p = 3 mod 8:   delta_0 = h1,  delta_1 = -h2/4,
                   delta_2 = delta_3 = -delta_1,
                   delta_4 = 2 h1 - h2/4;
    p = 7 mod 8:   delta_0 = h1 - h2/2,
                   delta_1 = h1/2 + h2/4,
                   delta_2 = -h1/2 + 3 h2/4,
                   delta_3 = h1/2 - h2/4,
                   delta_4 = -delta_1;

    moreover  n_k* = n_{9-k}  for k = 0,...,9.

Theorem 3  (octal; p = 3 mod 4, ord_p(8) = (p-1)/2, hence p = 7 mod 8;
            n_k counts all j = 1..(p-1)/2):

    n_k = (1/2) * ( floor((k+1) p / 8) - floor(k p / 8) + delta_k ),
    n_{7-k} = n_k - delta_k,      k = 0,...,3,

    delta_0 = h1 - h2/4,  delta_1 = delta_2 = h2/4,  delta_3 = -delta_1;

    consequence:  4 (n_1 - n_6) = h2,   n_0 + n_1 - n_6 - n_7 = h1.

Method
------
* digit periods: r_0 = m, a_j = floor(b r_{j-1} / p), r_j = b r_{j-1} mod p
  (this is a_j = theta_b(m b^{j-1}), theta_b(k) = (b k_p - (b k)_p)/p);
* class numbers h(-p), h(-5p), h(-2p) = h(-8p) are computed by direct
  enumeration of reduced primitive positive definite binary quadratic forms
  of the fundamental discriminant (-5p, -p are = 1 mod 4 for p = 3 mod 4;
  disc Q(sqrt(-2p)) = -8p since -2p = 2 mod 4);
* the elementary forms counter is cross-validated against Dirichlet's class
  number formula h(D) = |sum_{a=1}^{|D|-1} a (D|a)| / |D| on a sample.

Usage:  girstmair_octal_check.py [N]     (default N = 10000)
"""

import sys
import time
from fractions import Fraction as F
from math import gcd

# ----------------------------------------------------------------------
# elementary number theory
# ----------------------------------------------------------------------


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray((n - i * i) // i + 1)
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def factorize(n):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs.append(n)
    return fs


def order_mod(b, p):
    """multiplicative order of b mod prime p"""
    o = p - 1
    for q in factorize(o):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def period_digits(b, p, m=1):
    """[a_1, ..., a_q], a_j = theta_b(m b^{j-1}), q = ord_p(b)"""
    q = order_mod(b, p)
    r = m % p
    out = []
    for _ in range(q):
        out.append((b * r) // p)
        r = (b * r) % p
    return out


def period_string(b, p, m=1):
    return "".join(str(d) for d in period_digits(b, p, m))


# ----------------------------------------------------------------------
# class numbers: reduced forms + Dirichlet cross-check
# ----------------------------------------------------------------------


def class_number_forms(D):
    """h(D), D < 0 fundamental: number of reduced primitive positive
    definite binary quadratic forms a x^2 + b x y + c y^2, b^2-4ac = D."""
    if D >= 0:
        raise ValueError("D must be negative")
    Dabs = -D
    h = 0
    a = 1
    while 3 * a * a <= Dabs:
        for b in range(-a, a + 1):
            num = b * b + Dabs
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if b < 0 and (b == -a or a == c):
                continue
            if gcd(gcd(a, abs(b)), c) != 1:
                continue
            h += 1
        a += 1
    return h


def jacobi(a, n):
    """Jacobi symbol (a|n), n odd positive"""
    if n <= 0 or n % 2 == 0:
        raise ValueError("jacobi: n must be odd positive")
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def kronecker(x, y):
    """Kronecker symbol (x|y), y > 0"""
    if y <= 0:
        raise ValueError("kronecker: y must be positive")
    sign = 1
    v = 0
    while y % 2 == 0:
        y //= 2
        v += 1
    if v:
        # (x|2) = 0 for even x, +1 for x = 1,7 mod 8, -1 for x = 3,5 mod 8
        if x % 2 == 0:
            return 0
        if x % 8 in (3, 5) and v % 2:
            sign = -1
    return sign * jacobi(x, y)


def h_dirichlet(D):
    """h(D), D < -4 fundamental, by Dirichlet's class number formula:
    h(D) = |sum_{a=1}^{|D|-1} a (D|a)| / |D|."""
    Dabs = -D
    s = sum(a * kronecker(D, a) for a in range(1, Dabs))
    if s % Dabs:
        raise AssertionError("Dirichlet sum not divisible by |D|")
    return abs(s) // Dabs


# ----------------------------------------------------------------------
# predicted delta_k  (Fractions: some deltas are half-integers)
# ----------------------------------------------------------------------


def deltas_th1(p, h1, h2):
    if p % 8 == 3:
        d1 = F(3 * h1, 2) - F(h2, 4)
        return [F(0), d1, -d1, F(3 * h1, 2) + F(h2, 4), d1]
    d1 = F(h2, 4)
    return [F(h1) - F(h2, 2), d1, F(3 * h2, 4), -d1, -d1]


def deltas_th2(p, h1, h2):
    if p % 8 == 3:
        d1 = -F(h2, 4)
        return [F(h1), d1, -d1, -d1, F(2 * h1) - F(h2, 4)]
    d1 = F(h1, 2) + F(h2, 4)
    return [F(h1) - F(h2, 2), d1, -F(h1, 2) + F(3 * h2, 4),
            F(h1, 2) - F(h2, 4), -d1]


def deltas_th3(h1, h2):
    d1 = F(h2, 4)
    return [F(h1) - d1, d1, d1, -d1]


# ----------------------------------------------------------------------
# the three checks; each returns (data..., h1, h2, fails)
# ----------------------------------------------------------------------


def check_th1(p):
    """Theorem 1: decimal, ord_p(10) = (p-1)/2, n_k over the whole period."""
    fails = []
    h1 = class_number_forms(-p)
    h2 = class_number_forms(-5 * p)
    seq = period_digits(10, p)
    if len(seq) != (p - 1) // 2:
        fails.append("period_len=%d" % len(seq))
    n = [0] * 10
    for d in seq:
        n[d] += 1
    if sum(n) != (p - 1) // 2:
        fails.append("sum_n=%d" % sum(n))
    W = [(k + 1) * p // 10 - k * p // 10 for k in range(10)]
    dp = deltas_th1(p, h1, h2)
    for k in range(5):
        if F(n[k]) != (F(W[k]) + dp[k]) / 2:
            fails.append("n_%d" % k)
        if F(n[9 - k]) != F(n[k]) - dp[k]:
            fails.append("n_%d_comp" % (9 - k))
    s = sum(k * n[k] for k in range(10))
    s_comp = sum((9 - k) * n[k] for k in range(10))
    # NOTE on the printed mean-value formula (arXiv HTML: 9(p-1)/4 + 9h1/2).
    # For the paper's setting (m in Q, here m = 1) direct computation gives
    #   sum_{j=1}^{(p-1)/2} a_j = 9(p-1)/4 - 9h1/2
    # (= 9(p-1)/4 + 9 B_{1,chi}/2 with B_{1,chi} = -h1; cf. Murty-Thangadurai
    # Cor. 2). The printed "+" formula holds for the complementary digits
    # 9 - a_j (i.e. for m a quadratic NON-residue). Both identities checked:
    if F(s) != F(9 * (p - 1), 4) - F(9 * h1, 2):
        fails.append("mean_first_half_minus")
    if F(s_comp) != F(9 * (p - 1), 4) + F(9 * h1, 2):
        fails.append("mean_complement_plus")
    return n, W, dp, h1, h2, fails


def check_th2(p):
    """Theorem 2: decimal, 10 primitive root; n_k odd j, n_k* even j."""
    fails = []
    h1 = class_number_forms(-p)
    h2 = class_number_forms(-5 * p)
    seq = period_digits(10, p)
    if len(seq) != p - 1:
        fails.append("period_len=%d" % len(seq))
    nodd = [0] * 10
    nev = [0] * 10
    for idx, d in enumerate(seq):
        if idx % 2 == 0:
            nodd[d] += 1
        else:
            nev[d] += 1
    if sum(nodd) != (p - 1) // 2 or sum(nev) != (p - 1) // 2:
        fails.append("sums")
    W = [(k + 1) * p // 10 - k * p // 10 for k in range(10)]
    dp = deltas_th2(p, h1, h2)
    for k in range(5):
        if F(nodd[k]) != (F(W[k]) + dp[k]) / 2:
            fails.append("n_%d" % k)
        if F(nodd[9 - k]) != F(nodd[k]) - dp[k]:
            fails.append("n_%d_comp" % (9 - k))
    for k in range(10):
        if nev[k] != nodd[9 - k]:
            fails.append("nstar_%d" % k)
    # paper's set characterization: n_k = |Q cap I_k|, n_k* = |N cap I_k|
    if p > 10:
        qr = set((i * i) % p for i in range(1, p))
        nq = [0] * 10
        nn = [0] * 10
        for r in range(1, p):
            k = (10 * r) // p
            if r in qr:
                nq[k] += 1
            else:
                nn[k] += 1
        for k in range(10):
            if nq[k] != nodd[k]:
                fails.append("Q_%d" % k)
            if nn[k] != nev[k]:
                fails.append("N_%d" % k)
    return nodd, nev, W, dp, h1, h2, fails


def check_th3(p):
    """Theorem 3: octal, ord_p(8) = (p-1)/2, h2 = h(-2p)."""
    fails = []
    h1 = class_number_forms(-p)
    h2 = class_number_forms(-8 * p)          # disc Q(sqrt(-2p)) = -8p
    seq = period_digits(8, p)
    q = (p - 1) // 2
    if len(seq) != q:
        fails.append("period_len=%d" % len(seq))
    n = [0] * 8
    for d in seq:
        n[d] += 1
    if sum(n) != q:
        fails.append("sum_n=%d" % sum(n))
    W = [(k + 1) * p // 8 - k * p // 8 for k in range(8)]
    dp = deltas_th3(h1, h2)
    for k in range(4):
        if F(n[k]) != (F(W[k]) + dp[k]) / 2:
            fails.append("n_%d" % k)
        if F(n[7 - k]) != F(n[k]) - dp[k]:
            fails.append("n_%d_comp" % (7 - k))
    if 4 * (n[1] - n[6]) != h2:
        fails.append("conseq_h2")
    if n[0] + n[1] - n[6] - n[7] != h1:
        fails.append("conseq_h1")
    return n, W, dp, h1, h2, fails


# ----------------------------------------------------------------------
# paper examples
# ----------------------------------------------------------------------


def run_examples():
    fails = []
    print("---- examples from the paper ----")

    # Th.1, p = 67 (paper eq. (2)); h1 = 1, h2 = 18, delta = (0,-3,3,6,-3)
    p = 67
    n, W, dp, h1, h2, fl = check_th1(p)
    s = period_string(10, p)
    exp_s = "014925373134328358208955223880597"
    exp_n = [3, 2, 5, 6, 2, 5, 0, 2, 5, 3]
    exp_d = [0, -3, 3, 6, -3]
    print("Th.1 p=67: h1=%d h2=%d (paper: 1, 18)" % (h1, h2))
    print("   period = %s (paper: %s) %s" % (s, exp_s, "OK" if s == exp_s else "FAIL"))
    print("   delta  = %s (paper: %s) %s"
          % ([str(dp[k]) for k in range(5)], exp_d,
             "OK" if all(dp[k] == exp_d[k] for k in range(5)) else "FAIL"))
    print("   n      = %s (paper: %s) %s"
          % (n, exp_n, "OK" if n == exp_n else "FAIL"))
    sf = sum(k * n[k] for k in range(10))
    sc = sum((9 - k) * n[k] for k in range(10))
    print("   digit sums: first half (m=1, m in Q) = %d = 9(p-1)/4 - 9h1/2? %s"
          % (sf, F(sf) == F(9 * (p - 1), 4) - F(9 * h1, 2)))
    print("               complement (m non-residue) = %d = 9(p-1)/4 + 9h1/2? %s"
          % (sc, F(sc) == F(9 * (p - 1), 4) + F(9 * h1, 2)))
    if s != exp_s or n != exp_n:
        fails.append("Th1 p=67")

    # Th.1, p = 31 (first prime of the list), h1 = 3, h2 = 4
    p = 31
    n, W, dp, h1, h2, fl = check_th1(p)
    print("Th.1 p=31: h1=%d h2=%d (expected 3, 4); n=%s; delta=%s"
          % (h1, h2, n, [str(x) for x in dp]))

    # Th.1 remark 2: p = 79, orbit of QR / <10>, 3 periods of length 13
    p = 79
    h1 = class_number_forms(-p)
    h2 = class_number_forms(-5 * p)
    q = order_mod(10, p)
    H = set(pow(10, j, p) for j in range(q))
    qr = set((i * i) % p for i in range(1, p))
    seen = set()
    reps = []
    for x in sorted(qr):
        if x in seen:
            continue
        reps.append(x)
        seen |= set((x * h) % p for h in H)
    n = [0] * 10
    for m in reps:
        for d in period_digits(10, p, m):
            n[d] += 1
    dp = deltas_th1(p, h1, h2)
    W = [(k + 1) * p // 10 - k * p // 10 for k in range(10)]
    ok_k = all(F(n[k]) == (F(W[k]) + dp[k]) / 2 for k in range(5))
    ok_c = all(F(n[9 - k]) == F(n[k]) - dp[k] for k in range(5))
    print("Th.1 remark (orbit), p=79: h1=%d h2=%d; coset reps=%s" % (h1, h2, reps))
    print("   n~ = %s (paper: [4,5,7,3,3,5,5,1,3,3]); delta=%s (paper: [1,2,6,-2,-2])"
          % (n, [str(x) for x in dp]))
    print("   formula k=0..4: %s ; n_{9-k} relation: %s" %
          ("OK" if ok_k else "FAIL", "OK" if ok_c else "FAIL"))
    strs = dict((m, period_string(10, p, m)) for m in (1, 9, 2))
    exp_strs = {1: "0126582278481", 9: "1139240506329", 2: "0253164556962"}
    print("   periods m=1,9,2: %s / %s / %s (paper: %s / %s / %s)"
          % (strs[1], strs[9], strs[2], exp_strs[1], exp_strs[9], exp_strs[2]))
    if not (ok_k and ok_c and strs[1] == exp_strs[1] and strs[9] == exp_strs[9]
            and strs[2] == exp_strs[2] and n == [4, 5, 7, 3, 3, 5, 5, 1, 3, 3]):
        fails.append("Th1 p=79 orbit")

    # Th.2, p = 47 (paper example); h1 = 5, h2 = 2
    p = 47
    nodd, nev, W, dp, h1, h2, fl = check_th2(p)
    exp_odd = [4, 4, 2, 3, 1, 4, 1, 3, 1, 0]
    exp_d = [4, 3, -1, 2, -3]
    s = period_string(10, p)
    exp_s = "0212765957446808510638297872340425531914893617"
    print("Th.2 p=47: h1=%d h2=%d (paper: 5, 2)" % (h1, h2))
    print("   period = %s (paper: %s) %s" % (s, exp_s, "OK" if s == exp_s else "FAIL"))
    print("   n_k (odd j) = %s (paper: %s) %s"
          % (nodd, exp_odd, "OK" if nodd == exp_odd else "FAIL"))
    print("   delta = %s (paper: %s) ; n_k* = reversed: %s"
          % ([str(x) for x in dp], exp_d,
             "OK" if nev == nodd[::-1] else "FAIL"))
    if nodd != exp_odd or nev != list(reversed(exp_odd)):
        fails.append("Th2 p=47")

    # Th.2, p = 19 (p = 3 mod 8 branch)
    p = 19
    nodd, nev, W, dp, h1, h2, fl = check_th2(p)
    print("Th.2 p=19 (3 mod 8): h1=%d h2=%d; n_odd=%s; delta=%s"
          % (h1, h2, nodd, [str(x) for x in dp]))

    # Th.3, p = 23 (octal); h1 = 3, h2 = h(-2*23) = 4
    p = 23
    n, W, dp, h1, h2, fl = check_th3(p)
    s = period_string(8, p)
    exp_s = "02620544131"
    exp_n = [2, 2, 2, 1, 2, 1, 1, 0]
    print("Th.3 p=23: h1=%d h2=%d (expected 3, 4); 1/23 = 0.%s_8" % (h1, h2, s))
    print("   n = %s (expected %s); delta = %s (expected [2,1,1,-1])"
          % (n, exp_n, [str(x) for x in dp]))
    print("   4(n1-n6)=%d=h2? %s ; n0+n1-n6-n7=%d=h1? %s"
          % (4 * (n[1] - n[6]), 4 * (n[1] - n[6]) == h2,
             n[0] + n[1] - n[6] - n[7], n[0] + n[1] - n[6] - n[7] == h1))
    if n != exp_n or s != exp_s:
        fails.append("Th3 p=23")

    # class-number spot checks against values quoted in the paper
    spot = [(19, None), (23, 4), (31, 4), (43, None), (47, 2), (67, 18), (79, 8)]
    print("---- class number spot checks (h(-p), h(-5p); h(-2p) via -8p) ----")
    for p, h5 in spot:
        print("   p=%2d: h(-p)=%d h(-5p)=%d h(Q(sqrt(-2p)))=%d"
              % (p, class_number_forms(-p), class_number_forms(-5 * p),
                 class_number_forms(-8 * p)))
    return fails


# ----------------------------------------------------------------------
# main
# ----------------------------------------------------------------------


def summarize(label, series, checker):
    bad = []
    nsub = 0
    for p in series:
        fl = checker(p)[-1]
        if fl:
            bad.append((p, fl))
            nsub += len(fl)
    print("%s: %d primes tested, %d primes with mismatch, %d failed subchecks"
          % (label, len(series), len(bad), nsub))
    for p, fl in bad[:8]:
        print("   p=%d: %s%s" % (p, fl[:6], " ..." if len(fl) > 6 else ""))
    return bad


def validate_forms(series, Dfun, label, sample=15):
    bad = []
    for p in series[:sample]:
        D = Dfun(p)
        if class_number_forms(D) != h_dirichlet(D):
            bad.append((p, D))
    print("forms vs Dirichlet %s: %d sampled, %d mismatches %s"
          % (label, min(sample, len(series)), len(bad), bad))
    return bad


def main():
    t0 = time.time()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    primes = primes_upto(N)
    th1 = [p for p in primes if p > 3 and p % 4 == 3
           and order_mod(10, p) == (p - 1) // 2]
    th2 = [p for p in primes if p > 3 and p % 4 == 3
           and order_mod(10, p) == p - 1]
    th3 = [p for p in primes if p > 3 and p % 4 == 3
           and order_mod(8, p) == (p - 1) // 2]

    print("=== Girstmair arXiv:2510.07873v4, numerical verification ===")
    print("N = %d  (#primes = %d, #p=3 mod 4 = %d)"
          % (N, len(primes), sum(1 for p in primes if p % 4 == 3)))
    print("Th.1 set: %d primes (p mod 8: %d x 3, %d x 7)"
          % (len(th1), sum(1 for p in th1 if p % 8 == 3),
             sum(1 for p in th1 if p % 8 == 7)))
    print("Th.2 set: %d primes (p mod 8: %d x 3, %d x 7)"
          % (len(th2), sum(1 for p in th2 if p % 8 == 3),
             sum(1 for p in th2 if p % 8 == 7)))
    print("Th.3 set: %d primes (all p mod 8 = 7: %s)"
          % (len(th3), all(p % 8 == 7 for p in th3)))
    print("")

    bad1 = summarize("Th.1 (decimal, ord(10)=(p-1)/2)", th1, check_th1)
    print("")
    th2_main = [p for p in th2 if p >= 11]
    th2_small = [p for p in th2 if p < 11]
    bad2 = summarize("Th.2 (decimal, 10 primitive, p>=11)", th2_main, check_th2)
    if th2_small:
        print("   primes 3 < p < 10 in Th.2 conditions: %s (separate check below)"
              % th2_small)
        for p in th2_small:
            fl = check_th2(p)[-1]
            print("   p=%d: %d failed subchecks -> %s" % (p, len(fl), fl[:8]))
    print("")
    bad3 = summarize("Th.3 (octal, ord(8)=(p-1)/2)", th3, check_th3)
    print("")

    print("---- cross-validation of class numbers (sample) ----")
    validate_forms(th1, lambda p: -p, "h(-p) [Th.1]")
    validate_forms(th1, lambda p: -5 * p, "h(-5p) [Th.1]")
    validate_forms(th2_main, lambda p: -p, "h(-p) [Th.2]")
    validate_forms(th2_main, lambda p: -5 * p, "h(-5p) [Th.2]")
    validate_forms(th3, lambda p: -p, "h(-p) [Th.3]")
    validate_forms(th3, lambda p: -8 * p, "h(-8p)=h(-2p) [Th.3]")
    print("")

    ex_fails = run_examples()
    print("")
    print("---- summary ----")
    print("Th.1: %d primes, %d mismatching" % (len(th1), len(bad1)))
    print("Th.2: %d primes (p>=11), %d mismatching" % (len(th2_main), len(bad2)))
    print("Th.3: %d primes, %d mismatching" % (len(th3), len(bad3)))
    print("examples: %d failures %s" % (len(ex_fails), ex_fails))
    print("SUMMARY N=%d th1=%d/%d th2=%d/%d th3=%d/%d examples_bad=%d time=%.1fs"
          % (N, len(bad1), len(th1), len(bad2), len(th2_main), len(bad3),
             len(th3), len(ex_fails), time.time() - t0))


if __name__ == "__main__":
    main()
