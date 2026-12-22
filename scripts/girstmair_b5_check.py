#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
b = 5: numerical verification of the class number case for base 5
=================================================================

Source: K. Girstmair, "Digit frequencies and class numbers",
arXiv:2606.04512v1 [math.NT], 03 Jun 2026.

The paper's Theorem 1 (classification): for p = 3 mod 4 the "class number
case" occurs exactly for b in {5, 10} and for divisors b of 24, b >= 2.
The paper gives explicit formulas only for b = 24 (Section 4) and quotes
b = 10 from [Gir25]; for b = 5 it only states that the case occurs
(proof of Th. 1: "Hence only the cases b=5 and b=10 are left over";
"The set X_5^+ consists of the principal character and psi_5^+, the latter
being defined by the Legendre symbol, psi_5^+(j) = (j|5)").  Here we
derive the explicit b = 5 formula from the paper's engine (2)-(10) and
verify it numerically.

Setting (paper, Sections 1-2)
-----------------------------
p > 3 prime, p = 3 mod 4, p not | 5, m = ord_p(5) = (p-1)/2;
1/p = 0.(c_1 ... c_m) in base 5;  n_{5,k} = #{j <= m : c_j = k}, k = 0..4;
chi = ( . | p ) (odd quadratic character mod p);
delta_{b,k} = |Q cap I_k| - |N cap I_k|,  I_k = (kp/b, (k+1)p/b);
n_{b,k} = (1/2) ( |Z cap I_k| + delta_{b,k} )                     (4)
delta_{b,k} = gamma_{b,k+1} - gamma_{b,k}                         (5)
gamma_{b,k} = sum_{1 <= r <= kp/b} chi(r),
gamma_{b,k} = gamma_{b/d,k/d},  d = (b,k)                         (6)
gamma_{b,k} = -B_chi + (chi(b)/phi(b)) sum_{psi in X_b} conj(psi)(-kp) B_{chi psi}
            (b,k) = 1                                            (7)
p = 3 mod 4:  gamma_{b,k} = -B_chi + (chi(b)/phi(b)) sum_{psi in X_b^+} conj(psi)(kp) B_{chi psi}
                                                                  (8)
X_b^+ = even Dirichlet characters mod b;
B_chi = (1/p) sum_{j=1}^{p-1} j chi(j),  B_{chi psi} = (1/(bp)) sum_{j=1}^{bp-1} j chi(j) psi(j);
B_{chi psi} = prod_{q|b} (1 - chi psi_f(q)) B_{chi psi_f}          (10)
(psi_f = primitive character mod f inducing psi).

Explicit b = 5 formula derived in this script
---------------------------------------------
X_5^+ = {psi_0, psi_5}, psi_0 principal, psi_5(j) = (j|5);  phi(5) = 4.
B_chi = -h(-p)  (Dirichlet, p = 3 mod 4);
B_{chi psi_5} = B_{chi_{-5p}} = -h(-5p)  (chi_{-p} chi_5 = chi_{-5p}, disc -5p is fundamental);
B_{chi psi_0} = (1 - e) B_chi = -(1 - e) h(-p),  e = chi(5) = (5|p) = (p|5)   [(10), q=5].
Hence for k = 1,2,3,4 (all coprime to 5), and conj(psi_5) = psi_5:

  gamma_{5,k} = ((5 - e)/4) h(-p) - ((k|5)/4) h(-5p),              (B5-gamma)

  gamma_{5,0} = gamma_{5,5} = 0  (definition and (6) with b=5,d=5: gamma_{1,1}=0),

  delta_{5,k} = gamma_{5,k+1} - gamma_{5,k}  (k = 0..4),           (B5-delta)
  n_{5,k} = (1/2) ( |Z cap I_k| + delta_{5,k} ),                   (B5-n)
  |Z cap I_k| = ((k+1)p - 1)//5 - (kp)//5   (open interval, 5 not | p).

In the data set (p = 3 mod 4, ord_p(5) = (p-1)/2) one has (5|p) = 1, so
e = +1 automatically, and (B5-gamma) specialises to

  gamma_{5,1} = gamma_{5,4} = h(-p) - h(-5p)/4,
  gamma_{5,2} = gamma_{5,3} = h(-p) + h(-5p)/4,
  delta_5 = ( h(-p) - h(-5p)/4,  h(-5p)/2,  0,  -h(-5p)/2,  -h(-p) + h(-5p)/4 ).

Checks performed
----------------
A. (B5-gamma) vs direct character sums sum_{r <= kp/5} chi(r) for ALL
   p = 3 mod 4, 3 < p < N (both signs of e; class numbers from reduced
   forms).  This is the exact identity behind the class number case.
B. For the data set S = {p < N : p = 3 mod 4, ord_p(5) = (p-1)/2} (the
   paper's condition m = ord_p(b) = (p-1)/2):
   * direct digit counts n_{5,k} from the period of 1/p in base 5
     (r -> 5r mod p)  vs  (B5-n) with delta from (B5-delta) using
     independently computed h(-p), h(-5p);
   * delta_k from digits (2n_k - |Z cap I_k|) vs gamma-differences;
   * n_{4-k} = n_k - delta_k, delta_2 = 0, sum n_k = (p-1)/2,
     sum k n_k = (p-1) - 2 h(-p)  (Murty-Thangadurai Cor. 2 / Satz 11).
C. Class numbers h(-p), h(-5p) by explicit enumeration of reduced positive
   definite primitive forms (as in girstmair_octal_check.py), cross-checked
   against Dirichlet's formula h(D) = |sum_{a<|D|} a (D|a)| / |D|  on a sample.
D. Engine cross-validation: the same reading of (7),(8),(10) is applied to
   b = 10, and the resulting delta_{10,k} are compared with the published
   formulas of [Gir25, Theorem 1] (p = 3 mod 4, ord_p(10) = (p-1)/2).

Class numbers are computed independently of the digit data.

Usage:  girstmair_b5_check.py [N]      (default N = 30000)
"""

import sys
import time
from fractions import Fraction as F
from math import gcd


# ----------------------------------------------------------------------
# elementary number theory (shared with girstmair_octal_check.py)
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
    """[c_1, ..., c_q], c_j = theta_b(m b^{j-1}), q = ord_p(b)"""
    q = order_mod(b, p)
    r = m % p
    out = []
    for _ in range(q):
        out.append((b * r) // p)
        r = (b * r) % p
    return out


def period_string(b, p, m=1):
    return "".join(str(d) for d in period_digits(b, p, m))


def leg(a, p):
    """Legendre symbol (a|p), p odd prime"""
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def chi_prefix(p):
    """prefix sums of chi(r) = (r|p): pref[t] = sum_{r=1}^{t} chi(r)"""
    pref = [0] * (p + 1)
    s = 0
    for r in range(1, p):
        s += 1 if pow(r, (p - 1) // 2, p) == 1 else -1
        pref[r] = s
    pref[p] = s
    return pref


# ----------------------------------------------------------------------
# class numbers: reduced forms + Dirichlet cross-check
# (same code as girstmair_octal_check.py)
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
# b = 5 formulas (derived from (7),(8),(10) above)
# ----------------------------------------------------------------------

def gamma5_formula(p, k, h1, h2):
    """(B5-gamma): gamma_{5,k} = ((5-e)/4) h(-p) - ((k|5)/4) h(-5p), k=1..4"""
    e = leg(5, p)
    A = F(5 - e, 4) * h1
    return A - F(leg(k % 5, 5), 4) * h2


def gamma5_direct(pref, p, k):
    """sum_{1 <= r <= kp/5} chi(r), from the chi-prefix table"""
    return pref[(k * p) // 5]


def delta5_formula(p, h1, h2):
    """delta_{5,k} = gamma_{5,k+1} - gamma_{5,k}, k = 0..4 (gamma_{5,0}=gamma_{5,5}=0)"""
    g = [F(0)] + [gamma5_formula(p, k, h1, h2) for k in range(1, 5)] + [F(0)]
    return [g[k + 1] - g[k] for k in range(5)]


def count5(p, k):
    """|Z cap (kp/5, (k+1)p/5)| for 5 not | p"""
    return ((k + 1) * p - 1) // 5 - (k * p) // 5


# ----------------------------------------------------------------------
# b = 10: reproduction of [Gir25, Theorem 1] via the same engine (7),(8),(10)
# ----------------------------------------------------------------------

def deltas_th1_gir25(p, h1, h2):
    """published [Gir25] Th.1 deltas (p = 3 mod 4, ord_p(10) = (p-1)/2)"""
    if p % 8 == 3:
        d1 = F(3 * h1, 2) - F(h2, 4)
        return [F(0), d1, -d1, F(3 * h1, 2) + F(h2, 4), d1]
    d1 = F(h2, 4)
    return [F(h1) - F(h2, 2), d1, F(3 * h2, 4), -d1, -d1]


def gamma10_engine(p, k, h1, h2):
    """gamma_{10,k} from (7),(8),(10); uses (6) for (10,k) > 1."""
    if k <= 0 or k >= 10:
        return F(0)
    d = gcd(10, k)
    if d > 1:
        kk = k // d
        if d == 2:                      # gamma_{10,k} = gamma_{5,k/2}
            return gamma5_formula(p, kk, h1, h2)
        if d == 5:                      # gamma_{10,5} = gamma_{2,1}
            c2 = leg(2, p)
            return F(2 - c2) * h1
        raise ValueError(k)
    # (k,10) = 1: gamma_{10,k} = h1 - (chi(10)/4) [ (1-c2)(1-c5) h1
    #                                             + psi_11(kp)(1+c2) h2 ]
    c2 = leg(2, p)
    c5 = leg(5, p)
    c10 = c2 * c5
    psi11 = leg(k % 5, 5) * c5          # psi_11(kp) = (kp|5) = (k|5)(p|5)
    return h1 - F(c10, 4) * (F((1 - c2) * (1 - c5)) * h1
                             + F((1 + c2) * psi11) * h2)


def delta10_engine(p, h1, h2):
    g = [gamma10_engine(p, k, h1, h2) for k in range(11)]
    return [g[k + 1] - g[k] for k in range(10)]


# ----------------------------------------------------------------------
# checks
# ----------------------------------------------------------------------

def check_gamma_all_p(N, verbose=True):
    """(A) gamma_{5,k} identity on ALL p = 3 mod 4, 3 < p < N (both e signs)."""
    bad = []
    np_ = 0
    ecnt = {1: 0, -1: 0}
    if verbose:
        print("--- (A) gamma_{5,k} = ((5-e)/4)h(-p) - ((k|5)/4)h(-5p) ---")
        print("    all primes p = 3 mod 4, 3 < p < %d, p != 5" % N)
    for p in primes_upto(N):
        if p <= 3 or p % 4 != 3 or p == 5:
            continue
        np_ += 1
        ecnt[leg(5, p)] += 1
        h1 = class_number_forms(-p)
        h2 = class_number_forms(-5 * p)
        pref = chi_prefix(p)
        holes = []
        for k in range(1, 5):
            if F(gamma5_direct(pref, p, k)) != gamma5_formula(p, k, h1, h2):
                holes.append(k)
        if pref[p] != 0:
            holes.append(("sum_chi_to_p", pref[p]))
        if holes:
            bad.append((p, holes))
    print("    tested %d primes (e=+1: %d, e=-1: %d), %d mismatching %s"
          % (np_, ecnt[1], ecnt[-1], len(bad), bad[:6] if bad else ""))
    return bad


def check_dataset(N, verbose=True):
    """(B) full digit-frequency check on S = {p<N: p=3mod4, ord_p(5)=(p-1)/2}."""
    if verbose:
        print("--- (B) digit frequencies in base 5 on the paper's data set ---")
        print("    S = {p < %d : p = 3 mod 4, ord_p(5) = (p-1)/2}" % N)
    S = []
    bad = []
    examples = []
    ndelta_bad = ncmp_bad = mean_bad = len_bad = 0
    for p in primes_upto(N):
        if p <= 3 or p % 4 != 3:
            continue
        if order_mod(5, p) != (p - 1) // 2:
            continue
        S.append(p)
        h1 = class_number_forms(-p)
        h2 = class_number_forms(-5 * p)
        # digits of 1/p in base 5
        seq = period_digits(5, p)
        m = (p - 1) // 2
        holes = []
        if len(seq) != m:
            holes.append("period_len=%d" % len(seq))
            len_bad += 1
        n = [0] * 5
        for d in seq:
            n[d] += 1
        if sum(n) != m:
            holes.append("sum_n=%d" % sum(n))
        # formula
        dp = delta5_formula(p, h1, h2)
        W = [count5(p, k) for k in range(5)]
        nf = []
        for k in range(5):
            half = (F(W[k]) + dp[k]) / 2
            if half.denominator != 1:
                holes.append("nonint_n_%d" % k)
            nf.append(int(half))
            if n[k] != int(half):
                holes.append("n_%d" % k)
        # delta from digits vs delta from gamma (class numbers)
        ddig = [F(2 * n[k] - W[k]) for k in range(5)]
        if ddig != [F(dp[k]) for k in range(5)]:
            holes.append("delta")
            ndelta_bad += 1
        # complementarity relation n_{4-k} = n_k - delta_k
        for k in range(5):
            if F(n[4 - k]) != F(n[k]) - dp[k]:
                holes.append("comp_%d" % k)
                ncmp_bad += 1
        # Murty-Thangadurai Cor.2 / Satz 11 with g = 5
        sdig = sum(k * n[k] for k in range(5))
        if F(sdig) != F(p - 1) - 2 * h1:
            holes.append("digit_sum")
            mean_bad += 1
        # delta_2 = 0 identically (symmetry)
        if dp[2] != 0:
            holes.append("delta2")
        # direct gamma vs formula gamma (already checked in (A), repeated for S)
        pref = chi_prefix(p)
        for k in range(1, 5):
            if F(gamma5_direct(pref, p, k)) != gamma5_formula(p, k, h1, h2):
                holes.append("gamma_%d" % k)
        if holes:
            bad.append((p, holes))
        if len(examples) < 6:
            examples.append(dict(p=p, e=leg(5, p), h1=h1, h2=h2, W=W,
                                 delta=[str(x) for x in dp], n=n,
                                 nf=nf, seq="".join(str(d) for d in seq)))
    if verbose:
        print("    |S| = %d primes; mismatching primes: %d" % (len(S), len(bad)))
        if bad:
            print("    first mismatches:", bad[:6])
        print("    sub-check counters: delta_bad=%d comp_bad=%d mean_bad=%d len_bad=%d"
              % (ndelta_bad, ncmp_bad, mean_bad, len_bad))
        print("    primes by p mod 20:",
              {r: sum(1 for p in S if p % 20 == r) for r in (11, 19)})
        print("    all (5|p) = +1 in S: %s" % all(leg(5, p) == 1 for p in S))
        print("    examples (first 6 primes of S):")
        for ex in examples:
            print("      p=%d: e=%+d h(-p)=%d h(-5p)=%d" %
                  (ex["p"], ex["e"], ex["h1"], ex["h2"]))
            print("        digits  = %s" % ex["seq"])
            print("        |ZcapI| = %s   delta = %s" % (ex["W"], ex["delta"]))
            print("        n direct= %s   n formula = %s  %s" %
                  (ex["n"], ex["nf"], "OK" if ex["n"] == ex["nf"] else "FAIL"))
    return S, bad, examples


def check_class_numbers(S, verbose=True):
    """(C) forms counter vs Dirichlet on a sample of the data set."""
    if verbose:
        print("--- (C) class numbers: reduced forms vs Dirichlet ---")
    sample = S[:6] + S[-6:]
    bad = []
    for p in sample:
        for D in (-p, -5 * p):
            hf = class_number_forms(D)
            hd = h_dirichlet(D)
            if hf != hd:
                bad.append((p, D, hf, hd))
    print("    sampled %d primes (first 6 + last 6), %d mismatches"
          % (len(sample), len(bad)))
    return bad


def check_b10_engine(N, verbose=True):
    """(D) apply the same reading of (7),(8),(10) to b=10 and compare with
    the published deltas of [Gir25, Th.1]; p = 3 mod 4, ord_p(10) = (p-1)/2."""
    if verbose:
        print("--- (D) engine cross-validation on b = 10 ([Gir25, Th.1]) ---")
    T = [p for p in primes_upto(N)
         if p > 3 and p % 4 == 3 and order_mod(10, p) == (p - 1) // 2]
    bad = []
    for p in T:
        h1 = class_number_forms(-p)
        h2 = class_number_forms(-5 * p)
        d = delta10_engine(p, h1, h2)
        pub = deltas_th1_gir25(p, h1, h2)
        if d[:5] != pub or any(d[k] != -d[9 - k] for k in range(10)):
            bad.append((p, [str(x) for x in d[:5]], [str(x) for x in pub]))
    print("    |T| = %d primes, %d mismatching %s"
          % (len(T), len(bad), bad[:4] if bad else ""))
    # paper's example p = 67 [Gir25, Th.1]
    p = 67
    h1 = class_number_forms(-p)
    h2 = class_number_forms(-5 * p)
    d = delta10_engine(p, h1, h2)
    print("    example p=67: h1=%d h2=%d, delta_10 = %s (paper: [0,-3,3,6,-3]) %s"
          % (h1, h2, [str(x) for x in d[:5]],
             "OK" if d[:5] == [F(0), F(-3), F(3), F(6), F(-3)] else "FAIL"))
    return T, bad


def main():
    t0 = time.time()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 30000

    print("=== Girstmair arXiv:2606.04512, base b = 5, class number case ===")
    print("N = %d, python exact (Fraction) arithmetic" % N)
    print("formula checked: gamma_{5,k} = ((5-e)/4)h(-p) - ((k|5)/4)h(-5p),")
    print("                 e = (5|p), k = 1..4; delta_{5,k} = gamma_{5,k+1}-gamma_{5,k};")
    print("                 n_{5,k} = (|Z cap I_k| + delta_{5,k})/2.")
    print("")

    badA = check_gamma_all_p(min(N, 10000))
    print("")
    S, badB, examples = check_dataset(N)
    print("")
    badC = check_class_numbers(S)
    print("")
    T, badD = check_b10_engine(N)
    print("")

    print("--- summary ---")
    print("(A) gamma identity, all p=3 mod 4 < %d: %d violations" % (min(N, 10000), len(badA)))
    print("(B) base-5 digit frequencies on S (|S|=%d, p<%d): %d violating primes"
          % (len(S), N, len(badB)))
    print("(C) class number cross-check (forms vs Dirichlet): %d violations" % len(badC))
    print("(D) engine on b=10 vs [Gir25,Th.1] (|T|=%d): %d violations" % (len(T), len(badD)))
    print("VERDICT b=5 class number case: %s"
          % ("CONFIRMED" if not (badA or badB or badC) else "FAILED"))
    print("time = %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
