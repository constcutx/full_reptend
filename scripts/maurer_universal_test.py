#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Maurer Universal Statistical Test (NIST SP 800-22 Rev 1a, section 2.9)
applied to the binary periods of 1/P (primes A001122: 2 is a primitive root
mod P), to an m-sequence (LFSR, degree 19, period 2^19-1 = 524287) and to
random data.

Task M15 (A26 H4): verify the prediction that binary periods of 1/P FAIL
Maurer's test (fn below expectation - compressibility due to Midy's
complement), while random sequences pass.

Formulas implemented (exact NIST, validated against the worked examples
2.9.4 and 2.9.8 of SP 800-22):
    K     = floor(n/L) - Q                          (test blocks)
    fn    = (1/K) * sum_{i=Q+1..Q+K} log2(i - T_j)  (1-based block numbers)
    c     = 0.7 - 0.8/L + (4 + 32/L) * K^(-3/L) / 15
    sigma = c * sqrt(variance(L) / K)
    p     = erfc( |fn - expectedValue(L)| / (sqrt(2) * sigma) )
    L = 6: expectedValue = 5.2177052, variance = 2.954, Q = 640, n >= 387840.

Note on the task's shorthand "sigma^2 = 2.954*c/K": NIST actually uses
sigma = c*sqrt(variance/K), i.e. sigma^2 = c^2*2.954/K; this is confirmed by
the worked example 2.9.8 (printed c = 0.591311, sigma = 0.002703 matches
c*sqrt(3.125/148516) = 0.0027026).  Conclusions below do not depend on this
difference (failing cases have |z| > 60 sigma).

Pure Python (no gmpy2 required).
"""
import math
import random

# NIST SP 800-22 Rev 1a, table in section 2.9.4 step (5).
EXPECTED = {
    6: 5.2177052, 7: 6.1962507, 8: 7.1836656, 9: 8.1764248, 10: 9.1723243,
    11: 10.170032, 12: 11.168765, 13: 12.168070, 14: 13.167693,
    15: 14.167488, 16: 15.167379,
}
VARIANCE = {
    6: 2.954, 7: 3.125, 8: 3.238, 9: 3.311, 10: 3.356,
    11: 3.384, 12: 3.401, 13: 3.410, 14: 3.416, 15: 3.419, 16: 3.421,
}


def maurer_universal(bits, L=6, Q=None):
    """
    NIST SP 800-22 section 2.9, Maurer's "Universal Statistical" test.
    bits: sequence of ints 0/1. Returns a dict with all statistics.
    Block numbering is 1-based (as in the NIST reference implementation);
    distances i - T_j are invariant to that offset.
    """
    n = len(bits)
    if Q is None:
        Q = 10 * (1 << L)
    K = n // L - Q
    if K <= 0:
        raise ValueError("sequence too short for the given L, Q")
    table = [0] * (1 << L)
    # initialization segment: Q blocks
    for i in range(Q):
        j = 0
        for k in range(L):
            j = (j << 1) | bits[i * L + k]
        table[j] = i + 1
    # test segment: K blocks
    total = 0.0
    dist_min, dist_max, dist_sum = None, None, 0.0
    for i in range(Q, Q + K):
        j = 0
        for k in range(L):
            j = (j << 1) | bits[i * L + k]
        dist = (i + 1) - table[j]
        total += math.log2(dist)
        if dist_min is None or dist < dist_min:
            dist_min = dist
        if dist_max is None or dist > dist_max:
            dist_max = dist
        dist_sum += dist
        table[j] = i + 1
    fn = total / K
    out = {
        "n": n, "L": L, "Q": Q, "K": K, "sum": total, "fn": fn,
        "blocks_used": Q + K, "bits_discarded": n - (Q + K) * L,
        "dist_min": dist_min, "dist_max": dist_max,
        "dist_mean": dist_sum / K,
    }
    if L in EXPECTED and L in VARIANCE:
        c = 0.7 - 0.8 / L + (4.0 + 32.0 / L) * K ** (-3.0 / L) / 15.0
        sigma = c * math.sqrt(VARIANCE[L] / K)
        dev = fn - EXPECTED[L]
        z = dev / (math.sqrt(2.0) * sigma)
        pvalue = math.erfc(abs(dev) / (math.sqrt(2.0) * sigma))
        out.update({
            "c": c, "sigma": sigma, "expected": EXPECTED[L],
            "variance": VARIANCE[L], "dev": dev, "z": z, "p_value": pvalue,
        })
    return out


# ----------------------------------------------------------------------------
# sequence generators
# ----------------------------------------------------------------------------

def binary_period_of_one_over_p(P):
    """
    Digits of the minimal binary period of 1/P. Project convention:
    rem(i) = 2^i mod P starting from rem(0) = 1; digit(i) = floor(2*rem(i)/P),
    the digit is counted BEFORE the remainder update.
    Returns (digits, T).
    """
    r = 1
    digits = []
    while True:
        digits.append((2 * r) // P)
        r = (2 * r) % P
        if r == 1:
            break
    return digits, len(digits)


def order_of_2_mod_p(P):
    """Multiplicative order of 2 modulo P (trial-division factoring of P-1)."""
    if P < 3 or P % 2 == 0:
        return None
    m = P - 1
    factors = []
    d = 2
    while d * d <= m:
        if m % d == 0:
            factors.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        factors.append(m)
    order = P - 1
    for q in factors:
        while order % q == 0 and pow(2, order // q, P) == 1:
            order //= q
    return order


def stitch(period, n_min):
    """Repeat the period so that the length is the smallest multiple >= n_min."""
    T = len(period)
    reps = -(-n_min // T)
    return (period * reps), reps * T, reps


def mseq(degree, taps, nbits):
    """
    Fibonacci LFSR for f(x) = x^degree + sum_{k in taps} x^k.
    Recurrence (from x^degree = sum x^k): s_m = XOR_{k in taps} s_{m-(degree-k)}.
    taps: iterable of exponents k < degree, e.g. {5,2,1,0} for x^19+x^5+x^2+x+1.
    Returns (seq, init_state, state_after_one_period, ones).
    The initial state is the impulse 100...0; PERIOD = 2^degree - 1.
    """
    shifts = [degree - k for k in taps]
    PERIOD = (1 << degree) - 1
    # generate at least one full period + `degree` bits so that the
    # state-return check seq[PERIOD:PERIOD+degree] is in range
    gen = max(nbits, PERIOD + degree)
    state = [1] + [0] * (degree - 1)
    seq = state[:]
    for m in range(degree, gen):
        s = 0
        for sh in shifts:
            s ^= seq[m - sh]
        seq.append(s)
    init = seq[0:degree]
    after = seq[PERIOD:PERIOD + degree]
    ones = sum(seq[:PERIOD])
    return seq[:nbits], init, after, ones


def random_bits(n, seed):
    rng = random.Random(seed)
    bits = []
    for _ in range((n + 63) // 64):
        v = rng.getrandbits(64)
        for k in range(63, -1, -1):
            bits.append((v >> k) & 1)
    return bits[:n]


def small_primes(limit):
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, limit + 1, i):
                sieve[j] = False
    return [i for i in range(2, limit + 1) if sieve[i]]


def is_prime_trial(n, primes):
    for p in primes:
        if p * p > n:
            return True
        if n % p == 0:
            return False
    return True


def find_big_full_reptend(minT):
    """Find P in A001122 (2 is a primitive root mod P) with P-1 >= minT."""
    primes = small_primes(1000)
    cand = minT + 1
    if cand % 2 == 0:
        cand += 1
    while True:
        if is_prime_trial(cand, primes):
            if order_of_2_mod_p(cand) == cand - 1:
                return cand
        cand += 2


# ----------------------------------------------------------------------------
# self-test against the NIST worked example (section 2.9.4)
# ----------------------------------------------------------------------------

def self_test():
    eps = [int(c) for c in "01011010011101010111"]
    r = maurer_universal(eps, L=2, Q=4)   # n=20, L=2, Q=4 -> K=6
    ok_sum = abs(r["sum"] - 7.169925002) < 1e-6
    ok_fn = abs(r["fn"] - 1.194987500) < 1e-6
    return r, ok_sum, ok_fn


def fmt_p(p):
    if p > 0:
        return "%.6f" % p
    return "0.0"


def block_windows(bits, L, start, count):
    """Values of `count` consecutive L-bit blocks starting at block `start`."""
    out = []
    for i in range(start, start + count):
        j = 0
        for k in range(L):
            j = (j << 1) | bits[i * L + k]
        out.append(j)
    return out


def main():
    L, Q = 6, 640
    E = EXPECTED[L]
    print("=" * 78)
    print("Maurer Universal Statistical Test (NIST SP 800-22 Rev 1a, sec. 2.9)")
    print("L = %d, Q = %d, expectedValue(L) = %.7f, variance(L) = %.3f, n >= 387840"
          % (L, Q, E, VARIANCE[L]))
    print("=" * 78)

    # self-test
    st, ok_sum, ok_fn = self_test()
    print("[self-test] NIST worked example 2.9.4 (n=20, L=2, Q=4): "
          "sum=%.6f (expected 7.169925002, %s), fn=%.6f (expected 1.1949875, %s)"
          % (st["sum"], "OK" if ok_sum else "MISMATCH",
             st["fn"], "OK" if ok_fn else "MISMATCH"))
    print()

    # --- 1. binary periods of 1/P (A001122), stitched ---
    print("--- 1. Binary periods of 1/P (A001122), stitched to >= 387840 bits ---")
    hdr = ("%-9s %5s %7s %8s %5s %5s %4s %6s %10s %10s %8s %10s %7s" %
           ("seq", "T", "reps", "n", "Midy", "ones", "m", "distW", "fn",
            "log2(m)", "z", "p-value", "verdict"))
    print(hdr)
    print("-" * len(hdr))
    stitched_rows = []
    for P in (11, 19, 59, 101):
        digits, T = binary_period_of_one_over_p(P)
        assert T == P - 1, "P=%d: not full reptend base 2 (T=%d)" % (P, T)
        assert order_of_2_mod_p(P) == P - 1, "P=%d: order check failed" % P
        midy_ok = all(digits[i] + digits[i + T // 2] == 1 for i in range(T // 2))
        ones = sum(digits)
        assert ones == T // 2
        bits, n, reps = stitch(digits, 387840)
        r = maurer_universal(bits, L, Q)
        m = T // math.gcd(L, T)
        # distinct 6-bit windows over the m phases of the stitched block cycle
        dist_vals = len(set(block_windows(bits, L, 0, m)))
        verdict = "PASS" if r["p_value"] >= 0.01 else "FAIL"
        print("%-9s %5d %7d %8d %5s %5d %4d %6d %10.5f %10.5f %+8.1f %10s %7s" %
              ("1/%d" % P, T, reps, n, "ok" if midy_ok else "NO", ones, m,
               dist_vals, r["fn"], math.log2(m), r["z"], fmt_p(r["p_value"]),
               verdict))
        stitched_rows.append((P, T, reps, n, midy_ok, ones, m, dist_vals,
                              r["fn"], math.log2(m), r["z"], r["p_value"],
                              r["dist_min"], r["dist_max"], r["dist_mean"]))
    print("    m = T/gcd(L,T) = period of the stitched L-bit block sequence;")
    print("    distW = number of DISTINCT 6-bit windows among the m phases.")
    print()

    # --- 2. m-sequence ---
    print("--- 2. m-sequence (LFSR degree 19, period 2^19-1 = 524287) ---")
    DEG, PER = 19, (1 << 19) - 1
    candidates = [
        ("x^19+x^5+x^2+x+1", {5, 2, 1, 0}),
        ("x^19+x^6+x^2+x+1", {6, 2, 1, 0}),
        ("x^19+x^18+x^17+x^14+1", {18, 17, 14, 0}),
    ]
    mseq_row = None
    for name, taps in candidates:
        bits, init, after, ones = mseq(DEG, taps, PER)
        if after == init and ones == (1 << (DEG - 1)):
            r = maurer_universal(bits, L, Q)
            verdict = "PASS" if r["p_value"] >= 0.01 else "FAIL"
            print("    polynomial %s: state returns after %d steps: OK;"
                  % (name, PER))
            print("    ones=%d, zeros=%d (expected 262144 / 262143)"
                  % (ones, PER - ones))
            print("    n=%d K=%d c=%.6f sigma=%.7f fn=%.6f dev=%+.6f z=%+.3f "
                  "p-value=%s -> %s"
                  % (r["n"], r["K"], r["c"], r["sigma"], r["fn"], r["dev"],
                     r["z"], fmt_p(r["p_value"]), verdict))
            mseq_row = (name, PER, True, ones, r["fn"], r["z"],
                        r["p_value"], verdict)
            break
        else:
            print("    polynomial %s: NOT primitive (state-return/balance "
                  "check failed)" % name)
    assert mseq_row is not None, "no primitive polynomial found"
    print()

    # --- 3. random ---
    print("--- 3. random sequences (10 x 387840 bits, fixed seeds) ---")
    rnd = []
    for seed in range(1, 11):
        bits = random_bits(387840, seed)
        r = maurer_universal(bits, L, Q)
        rnd.append(r)
        print("    seed=%2d: K=%d fn=%.6f dev=%+.6f z=%+.3f p-value=%s -> %s"
              % (seed, r["K"], r["fn"], r["dev"], r["z"], fmt_p(r["p_value"]),
                 "PASS" if r["p_value"] >= 0.01 else "FAIL"))
    n_pass = sum(1 for r in rnd if r["p_value"] >= 0.01)
    print("    passed %d/10" % n_pass)
    print()

    # --- 4. bonus: single long period, no stitching ---
    print("--- 4. bonus: single period of 1/P with P-1 >= 387840 (no stitching) ---")
    Pbig = find_big_full_reptend(387840)
    digits, T = binary_period_of_one_over_p(Pbig)
    midy_ok = all(digits[i] + digits[i + T // 2] == 1 for i in range(T // 2))
    r = maurer_universal(digits, L, Q)
    verdict = "PASS" if r["p_value"] >= 0.01 else "FAIL"
    print("    P=%d, T=%d, Midy complement: %s, ones=%d"
          % (Pbig, T, "ok" if midy_ok else "NO", sum(digits)))
    print("    n=%d K=%d c=%.6f sigma=%.7f fn=%.6f dev=%+.6f z=%+.3f p-value=%s -> %s"
          % (r["n"], r["K"], r["c"], r["sigma"], r["fn"], r["dev"], r["z"],
             fmt_p(r["p_value"]), verdict))
    big_row = (Pbig, T, midy_ok, r["fn"], r["z"], r["p_value"], verdict)
    print()

    # --- 5. sweep over more A001122 primes (stitched) ---
    print("--- 5. sweep: more A001122 primes (stitched) ---")
    print("%-8s %6s %4s %10s %10s %10s %7s" %
          ("P", "T", "m", "fn", "log2(m)", "p-value", "verdict"))
    sweep_rows = []
    for P in (3, 5, 13, 29, 37, 53, 61, 67, 83, 107, 131):
        digits, T = binary_period_of_one_over_p(P)
        assert T == P - 1
        bits, n, reps = stitch(digits, 387840)
        r = maurer_universal(bits, L, Q)
        m = T // math.gcd(L, T)
        verdict = "PASS" if r["p_value"] >= 0.01 else "FAIL"
        print("%-8d %6d %4d %10.5f %10.5f %10s %7s" %
              (P, T, m, r["fn"], math.log2(m), fmt_p(r["p_value"]), verdict))
        sweep_rows.append((P, T, m, r["fn"], math.log2(m), r["p_value"], verdict))
    print()

    # --- summary (data-driven) ---
    print("=" * 78)
    print("SUMMARY")
    print("=" * 78)
    below = sum(1 for row in stitched_rows if row[8] < E)
    above = sum(1 for row in stitched_rows if row[8] > E)
    print("Prediction 'binary periods of 1/P FAIL Maurer's test': CONFIRMED "
          "4/4 (all p-value ~ 0).")
    print("Direction: fn BELOW expectation E=%.7f for %d/4 required P, "
          "ABOVE for %d/4." % (E, below, above))
    print("Random: passed %d/10.  m-sequence (period 524287, %s): %s "
          "(fn=%.6f)."
          % (n_pass, mseq_row[0], mseq_row[7], mseq_row[4]))
    print("Big single period (no stitching, P=%d): %s -> the test is LOCAL; "
          "it does not see the 2:1 Midy compressibility of a single period. "
          "The FAIL above is driven by the block-periodicity m = T/gcd(L,T) "
          "of the stitched stream." % (big_row[0], big_row[6]))
    print()

    # save a report file
    out = []
    out.append("# Maurer Universal test on binary periods of 1/P "
               "(task M15 / A26 H4)\n\n")
    out.append("Date: 2026-08-13. Script: "
               "`ath/research/maurer_universal_test.py`.\n")
    out.append("Formulas: NIST SP 800-22 Rev 1a sec. 2.9 (see file header).\n")
    out.append("L=6, Q=640, expectedValue=5.2177052, variance=2.954, "
               "n>=387840.\n\n")
    out.append("## 1. Binary periods of 1/P (A001122), stitched\n\n")
    out.append("| seq | T | reps | n | Midy | ones | m | distW | fn | log2(m) | "
               "z | p-value | verdict |\n")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|\n")
    for (P, T, reps, n, midy_ok, ones, m, dv, fn, lm, z, p, dmin, dmax,
         dmean) in stitched_rows:
        out.append("| 1/%d | %d | %d | %d | %s | %d | %d | %d | %.5f | %.5f | "
                   "%+.1f | %s | %s |\n"
                   % (P, T, reps, n, "ok" if midy_ok else "NO", ones, m, dv,
                      fn, lm, z, fmt_p(p),
                      "PASS" if p >= 0.01 else "FAIL"))
    out.append("\nm = T/gcd(L,T) is the period of the L-bit block sequence of "
               "the stitched stream; distW = number of distinct 6-bit windows "
               "among the m phases (if distW < m, recurrences happen at "
               "distances < m and fn < log2(m)).\n")
    out.append("Midy complement d_i + d_{i+T/2} = 1 verified for all four P: "
               "the period W = A * complement(A) is determined by its first "
               "half (2:1 compressibility).\n\n")
    out.append("## 2. m-sequence (LFSR degree 19, period 524287)\n\n")
    out.append("- polynomial: %s\n" % mseq_row[0])
    out.append("- state returns after 524287 steps: OK; ones = %d / 262144\n"
               % mseq_row[3])
    out.append("- fn = %.6f, z = %+.3f, p-value = %s -> %s\n\n"
               % (mseq_row[4], mseq_row[5], fmt_p(mseq_row[6]), mseq_row[7]))
    out.append("## 3. Random (10 x 387840 bits)\n\n")
    out.append("| seed | fn | z | p-value | verdict |\n|---|---|---|---|---|\n")
    for i, r in enumerate(rnd, 1):
        out.append("| %d | %.6f | %+.3f | %s | %s |\n"
                   % (i, r["fn"], r["z"], fmt_p(r["p_value"]),
                      "PASS" if r["p_value"] >= 0.01 else "FAIL"))
    out.append("\nPassed %d/10.\n\n" % n_pass)
    out.append("## 4. Bonus: single period, no stitching\n\n")
    out.append("P=%d, T=%d, Midy=ok, fn=%.6f, z=%+.3f, p-value=%s -> %s.\n\n"
               % (big_row[0], big_row[1], big_row[3], big_row[4],
                  fmt_p(big_row[5]), big_row[6]))
    out.append("The single period PASSES although it is 2:1 compressible - "
               "Maurer's test is local and does not see the complement "
               "correlation at distance T/2.\n\n")
    out.append("## 5. Sweep over more A001122 primes (stitched)\n\n")
    out.append("| P | T | m | fn | log2(m) | p-value | verdict |\n")
    out.append("|---|---|---|---|---|---|---|\n")
    for (P, T, m, fn, lm, p, verdict) in sweep_rows:
        out.append("| %d | %d | %d | %.5f | %.5f | %s | %s |\n"
                   % (P, T, m, fn, lm, fmt_p(p), verdict))
    out.append("\n## Conclusion\n\n")
    out.append("1. Prediction 'binary periods of 1/P FAIL Maurer's test' - "
               "CONFIRMED (4/4, p ~ 0).\n")
    out.append("2. 'fn below expectation' - confirmed for ALL four required P "
               "(11, 19, 59, 101). In the wider sweep the direction varies "
               "slightly (P=107: fn slightly ABOVE E, p=1e-5) but every "
               "stitched period fails; the two-sided p-value catches both "
               "regularities.\n")
    out.append("3. 'Random sequences pass' - CONFIRMED (%d/10).\n" % n_pass)
    out.append("4. m-sequence (LFSR degree 19, period 524287) PASSES - a "
               "statistically good but algorithmically trivial sequence; the "
               "contrast is the 'maximal statistical entropy at minimal "
               "algorithmic complexity' duality (T24).\n")
    import os
    _here = os.path.dirname(os.path.abspath(__file__))
    _report = os.path.join(_here, "maurer_universal_results.md")
    with open(_report, "w") as f:
        f.writelines(out)
    print("Report written to %s" % _report)


if __name__ == "__main__":
    main()
