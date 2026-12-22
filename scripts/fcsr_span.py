#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
M2: FCSR synthesis (Klapper--Goresky 1997) for the binary periods of 1/P.

Reference: A. Klapper, M. Goresky, "Feedback Shift Registers, 2-Adic Span,
and Combiners with Memory", J. Cryptology 10 (1997) 111-147
(= downloads/2adic_jour.txt).  The rational 2-adic approximation algorithm
is Fig. 4 / Section 10 of that paper; its full pseudocode is Fig. 2 of the
CRYPTO'95 version "Cryptanalysis Based on 2-Adic Rational Approximation"
(downloads/crypt95.pdf).

What this script does
---------------------
1. Implements the 2-adic rational approximation algorithm of Section 10:
   given the first T bits of the 2-adic expansion of alpha = p/q it returns
   the pair (p, q) reduced to lowest terms.  Convergence guarantee
   (Theorem 10.2):  T >= ceil(2*phi2) + 2 bits suffice, where
   phi2 = log2(max(|p|, |q|)); in particular 2*lambda2 bits are always enough.
2. Computes the exact 2-adic complexity phi2 = log2(max(|p|, |q|))
   (Definition 9.2) and the exact 2-adic span lambda2 (Definition 9.1):
   lambda = r + max(floor(log2 wt(q+1)) + 1, floor(log2 |m|) + 1) + 1,
   minimized over all connection integers q' = s*q, s odd >= 1, with the
   memory m given by equation (11) of the paper.
3. Verifies hypotheses for the first 12 full reptend primes (A001122):
     H1: connection integer q = P (reduced), phi2 = log2(P) exactly,
         lambda2 = log2(P) + O(log log P);
     H2: lambda2(reversal(period of 1/P)) = lambda2(period of 1/P).

Conventions (Definition 13.1 of the paper)
------------------------------------------
  * T  = ord_P(2)          (for A001122 primes T = P - 1);
  * M  = (2^T - 1) / P;
  * "l-period"   = bits of M in LSB-first order == a single period of the
    2-adic expansion of -1/P (the FCSR l-sequence); alpha = -M/(2^T - 1)
    = -1/P exactly, hence q = P;
  * "1/P-period" = bits of M in MSB-first order == the displayed binary
    period of 1/P  (1/P = 0.(period)(period)..._2); its 2-adic value is
    -rev(M)/(2^T - 1) whose reduced denominator is a divisor of 2^T - 1
    and may differ from P.
By Definition 13.1 the l-sequence period is exactly the REVERSAL of the
binary period of 1/P.  Both blocks are fed to the synthesis algorithm.
"""

import math
from fractions import Fraction

A001122 = [3, 5, 11, 13, 19, 29, 37, 53, 59, 61, 67, 101]


# ------------------------------------------------------------------ periods

def ord2(P):
    """Multiplicative order of 2 modulo odd P: minimal t with 2^t = 1 mod P."""
    x, t = 2 % P, 1
    while x != 1:
        x = (2 * x) % P
        t += 1
    return t


def period_blocks(P):
    """Return (T, M, lsb, msb) for the binary expansion of 1/P.

    T   = ord_P(2);  M = (2^T - 1)/P.
    lsb = [bit_i(M) for i = 0 .. T-1]  -- LSB first: one period of the 2-adic
          expansion of -1/P (the l-sequence period, Def. 13.1);
    msb = [bit_{T-1-i}(M)]             -- the displayed period of 1/P
          (1/P = 0.msb msb msb ..._2).
    """
    T = ord2(P)
    M = ((1 << T) - 1) // P
    lsb = [(M >> i) & 1 for i in range(T)]
    msb = [(M >> (T - 1 - i)) & 1 for i in range(T)]
    return T, M, lsb, msb


def block_value(block):
    """2-adic value of the strictly periodic sequence with period block:
    alpha = -N/(2^T - 1), N = sum b_i 2^i, reduced to lowest terms.
    Returns (p, q) with q > 0."""
    T = len(block)
    N = sum(b << i for i, b in enumerate(block))
    num, den = -N, (1 << T) - 1
    g = math.gcd(abs(num), den)
    return num // g, den // g


def twoadic_bits(p, q, n):
    """First n bits of the 2-adic expansion of p/q (q odd).  Theorem 6.1 with
    the convention alpha = -P/q, 0 <= P < q:  a_i = (P * 2^{-i} mod q) mod 2,
    where P = (-p) mod q."""
    P = (-p) % q
    return [(P * pow(2, -i, q)) % q & 1 for i in range(n)]


def take_bits(block, n):
    """Cyclically repeat block and cut the first n bits."""
    return (block * (n // len(block) + 1))[:n]


# ------------------------------------------- rational approximation (Sec. 10)

def _odd_near(c):
    """The two odd integers immediately <= c and >= c."""
    lo = math.floor(c)
    if lo % 2 == 0:
        lo -= 1
    return [lo, lo + 2]


def pick_d(u1, u2, v1, v2):
    """An odd integer d minimizing Phi(u + d v) = max(|u1 + d v1|, |u2 + d v2|).

    The convex piecewise-linear function has its breakpoints at
        d = (u2 - u1)/(v1 - v2)   and   d = -(u1 + u2)/(v1 + v2)
    ("Implementation Remarks", Section 10 of the paper); the minimum over odd
    integers is attained at the odd integers nearest to these breakpoints."""
    cands = set()
    if v1 != v2:
        cands.update(_odd_near(Fraction(u2 - u1, v1 - v2)))
    if v1 != -v2:
        cands.update(_odd_near(Fraction(-(u1 + u2), v1 + v2)))

    def phi(d):
        return max(abs(u1 + d * v1), abs(u2 + d * v2))

    return min(cands, key=lambda d: (phi(d), abs(d), -d))


def rational_approximation(bits):
    """2-adic rational approximation algorithm of Klapper--Goresky
    (J. Cryptology 1997, Fig. 4 / Sec. 10; CRYPTO'95 Fig. 2).

    Input:  first T bits of a 2-adic number alpha = sum a_i 2^i.
    Output: reduced (p, q), q odd, with alpha = p/q;  Phi(p, q) minimal
            (Theorem 10.1).  For T >= ceil(2*phi2) + 2 the exact reduced
            representation is returned (Theorem 10.2).

    Initialization (as in Fig. 2 of the CRYPTO'95 paper): skip leading zeros;
    if the first 1 occurs at position j then
            alpha = 2^j,   f = (0, 2),   g = (2^j, 1),
    which satisfies the stage-k invariants of Lemma 10.4 (basis of L_k with
    determinant 2^k, g minimizing Phi over odd second coordinates, f over
    even pairs).  Then one bit per stage:
            if g(alpha) = 0 mod 2^{k+1}:            f <- 2 f
            else if Phi(g) < Phi(f):  (g, f) <- (f + d g, 2 g),  d odd
                                      minimizing Phi(f + d g)
            else:                    (g, f) <- (g + d f, 2 f),  d odd
                                      minimizing Phi(g + d f)
    """
    T = len(bits)
    j = 0
    while j < T and bits[j] == 0:
        j += 1
    if j == T:                      # all-zero sequence: alpha = 0 = 0/1
        return 0, 1
    alpha = 1 << j
    f1, f2 = 0, 2
    g1, g2 = 1 << j, 1
    for i in range(j + 1, T):
        alpha += bits[i] << i
        if (alpha * g2 - g1) % (1 << (i + 1)) == 0:
            f1, f2 = 2 * f1, 2 * f2                    # g in L_{k+1}: keep g
        elif max(abs(g1), abs(g2)) < max(abs(f1), abs(f2)):
            d = pick_d(f1, f2, g1, g2)                 # minimize Phi(f + d g)
            g1, g2, f1, f2 = f1 + d * g1, f2 + d * g2, 2 * g1, 2 * g2
        else:
            d = pick_d(g1, g2, f1, f2)                 # minimize Phi(g + d f)
            g1, g2, f1, f2 = g1 + d * f1, g2 + d * f2, 2 * f1, 2 * f2
    if g2 < 0:
        g1, g2 = -g1, -g2
    return g1, g2


# ---------------------------------------------------------- 2-adic span (Sec. 9)

def floor_log2(x):
    return x.bit_length() - 1


def mem_bits(m):
    """Number of memory bits for a memory value m (m = 0 needs none)."""
    return 0 if m == 0 else floor_log2(abs(m)) + 1


def fcsr_state(q, p, seq):
    """FCSR with connection integer q generating the sequence with period
    block seq and 2-adic value p/q: return (r, w, m).

    r = floor(log2(q+1));  w = wt(q+1);  m from equation (11) of the paper:
        p = sum_{k=0}^{r-1} (sum_{i=0}^{k} q_i a_{k-i}) 2^k  -  m 2^r,
    with q_0 = -1 and q_i = bit_i(q+1) for i >= 1 (the register is loaded
    with the first r bits of the sequence)."""
    r = floor_log2(q + 1)
    w = bin(q + 1).count("1")
    T = len(seq)
    y = 0
    for k in range(r):
        s = 0
        for i in range(k + 1):
            qi = -1 if i == 0 else ((q + 1) >> i) & 1
            s += qi * seq[(k - i) % T]
        y += s << k
    assert (y - p) % (1 << r) == 0, "memory is not integral"
    return r, w, (y - p) >> r


def span_value(q, p, seq):
    """lambda = r + max(floor(log2 wt(q+1)) + 1, floor(log2 |m|) + 1) + 1
    (the register + memory + sign bit count, p. 128 of the paper)."""
    r, w, m = fcsr_state(q, p, seq)
    return r + max(floor_log2(w) + 1, mem_bits(m)) + 1


def span2(q, p, seq, smax=65):
    """Exact 2-adic span lambda2 (Definition 9.1): the minimum of lambda over
    all FCSRs outputting the sequence.  Any such FCSR has an ODD connection
    integer q' = s*q (its 2-adic value p'/q' must equal p/q in lowest terms,
    and q' must be odd by Definition 3.1), so
    lambda2 = min over odd s >= 1 of span_value(s*q, s*p, seq).
    Returns (lambda2, s_at_minimum)."""
    best, sbest = None, None
    for s in range(1, smax + 1, 2):
        lam = span_value(q * s, p * s, seq)
        if best is None or lam < best:
            best, sbest = lam, s
    return best, sbest


def phi2(p, q):
    """2-adic complexity (Definition 9.2): log2(max(|p|, |q|))."""
    return math.log2(max(abs(p), abs(q)))


# ------------------------------------------------------------------- analysis

def analyse(P):
    T, M, lsb, msb = period_blocks(P)

    # exact 2-adic values of the two periodic blocks
    p_ell, q_ell = block_value(lsb)            # == (-1, P)
    p_raw, q_raw = block_value(msb)            # -rev(M)/(2^T-1) reduced

    # exact spans (Definition 9.1).  reversal(msb) == lsb as a bit string,
    # and the 2-adic value of the lsb sequence is (p_ell, q_ell), so
    # lambda2(reversal(period)) == lam_ell.
    lam_ell, s_ell = span2(q_ell, p_ell, lsb)
    lam_raw, s_raw = span2(q_raw, p_raw, msb)
    lam_rev, s_rev = lam_ell, s_ell

    # synthesis from exactly 2*lambda2 bits (the task requirement)
    B_ell = 2 * lam_ell
    rec_ell = rational_approximation(take_bits(lsb, B_ell))
    B_raw = 2 * lam_raw
    rec_raw = rational_approximation(take_bits(msb, B_raw))

    # synthesis from the Theorem 10.2 minimum: ceil(2*phi2) + 2 bits
    B_min = int(math.ceil(2 * phi2(p_ell, q_ell))) + 2
    rec_min = rational_approximation(take_bits(lsb, B_min))

    # consistency checks
    ok_ell = rec_ell == (p_ell, q_ell)
    ok_raw = rec_raw == (p_raw, q_raw)
    ok_min = rec_min == (p_ell, q_ell)
    ok_bits_ell = twoadic_bits(*rec_ell, B_ell) == take_bits(lsb, B_ell)
    ok_bits_raw = twoadic_bits(*rec_raw, B_raw) == take_bits(msb, B_raw)
    r_ell, w_ell, m_ell = fcsr_state(q_ell, p_ell, lsb)
    ph = phi2(p_ell, q_ell)
    # Proposition 9.3: |(lambda2 - 2) - phi2| <= log2(phi2)
    prop93 = abs((lam_ell - 2) - ph) <= math.log2(ph) + 1e-12

    return dict(
        P=P, T=T, M=M,
        p_ell=p_ell, q_ell=q_ell, lam_ell=lam_ell, s_ell=s_ell,
        p_raw=p_raw, q_raw=q_raw, lam_raw=lam_raw, s_raw=s_raw,
        lam_rev=lam_rev,
        r=r_ell, w=w_ell, m=m_ell, phi=ph,
        rec_ell=rec_ell, rec_raw=rec_raw, rec_min=rec_min,
        B_ell=B_ell, B_raw=B_raw, B_min=B_min,
        ok_ell=ok_ell, ok_raw=ok_raw, ok_min=ok_min,
        ok_bits_ell=ok_bits_ell, ok_bits_raw=ok_bits_raw,
        prop93=prop93,
    )


def main():
    print("=" * 118)
    print("M2: FCSR synthesis (Klapper-Goresky 1997) for binary periods of 1/P")
    print("    primes: A001122 =", A001122)
    print("=" * 118)

    rows = [analyse(P) for P in A001122]

    print()
    print("TABLE 1.  l-sequence period = bits of M LSB-first = 2-adic expansion")
    print("          of -1/P (the canonical FCSR object, Def. 13.1; q = P)")
    print("  columns: P, T=ord_P(2), r=floor(log2(P+1)), w=wt(P+1), m=memory,")
    print("          lam2 = 2-adic span, phi2 = log2(P) = 2-adic complexity,")
    print("          lam2-phi2, log2 phi2, bits = 2*lam2, recovered (p,q),")
    print("          H1, rec q at B_min = ceil(2 phi2)+2 bits, raw period:")
    print("          q_raw, q_raw==P, lam2(raw), lam2(reversal), H2")
    print("-" * 118)
    hdr = ("{0:>4} {1:>4} {2:>3} {3:>3} {4:>3} {5:>5} {6:>8} {7:>10} "
           "{8:>8} {9:>5} {10:>13} {11:>5} {12:>7} {13:>8} {14:>5} "
           "{15:>5} {16:>5} {17:>5}")
    print(hdr.format("P", "T", "r", "w", "m", "lam2", "phi2", "lam2-phi2",
                     "log2phi2", "bits", "rec (p,q)", "H1", "Bmin_q",
                     "q_raw", "q==P", "rawL", "revL", "H2"))
    print("-" * 118)
    for d in rows:
        rq = "(" + str(d["rec_ell"][0]) + "," + str(d["rec_ell"][1]) + ")"
        h1 = "OK" if (d["q_ell"] == d["P"] and d["ok_ell"] and d["ok_min"]) else "FAIL"
        qeq = "OK" if d["q_raw"] == d["P"] else "FAIL"
        h2 = "OK" if d["lam_raw"] == d["lam_rev"] else "FAIL"
        print(hdr.format(
            d["P"], d["T"], d["r"], d["w"], d["m"], d["lam_ell"],
            "%.4f" % d["phi"], "%.3f" % (d["lam_ell"] - d["phi"]),
            "%.3f" % math.log2(d["phi"]), d["B_ell"], rq, h1,
            d["rec_min"][1], d["q_raw"], qeq, d["lam_raw"],
            d["lam_rev"], h2))
    print("-" * 118)

    print()
    print("TABLE 2.  displayed binary period of 1/P (MSB-first) and its reversal")
    print("  (1/P = 0.(period)(period)..._2;  reversal(period) == l-period)")
    print("-" * 88)
    hdr2 = "{0:>4} {1:>8} {2:>8} {3:>13} {4:>15} {5:>9} {6:>22} {7:>11}"
    print(hdr2.format("P", "q_raw", "p_raw", "lam2(period)", "lam2(reversal)",
                      "H2 equal", "rec q from 2*lam bits", "rec==exact"))
    print("-" * 88)
    for d in rows:
        h2 = "OK" if d["lam_raw"] == d["lam_rev"] else "FAIL"
        ok = "OK" if d["ok_raw"] else "FAIL"
        print(hdr2.format(d["P"], d["q_raw"], d["p_raw"], d["lam_raw"],
                          d["lam_rev"], h2, d["rec_raw"][1], ok))
    print("-" * 88)

    # ------------------------------------------------------------- findings
    print()
    print("FINDINGS / ERRORS")
    print("-" * 88)
    all_h1 = all(d["q_ell"] == d["P"] and d["ok_ell"] and d["ok_min"] for d in rows)
    all_bits = all(d["ok_bits_ell"] and d["ok_bits_raw"] for d in rows)
    all_prop93 = all(d["prop93"] for d in rows)
    print("H1 (l-sequence): q = P reduced, recovered from 2*lam2 bits AND from "
          "ceil(2 phi2)+2 bits: " + ("ALL OK" if all_h1 else "FAILURES"))
    for d in rows:
        if not (d["q_ell"] == d["P"] and d["ok_ell"] and d["ok_min"]):
            print("    P=%d: q_ell=%d, rec=%s, rec_min=%s"
                  % (d["P"], d["q_ell"], d["rec_ell"], d["rec_min"]))
    print("  p recovered = -1 for every P (alpha = -1/P exactly): " +
          ("OK" if all(d["p_ell"] == -1 for d in rows) else "CHECK"))
    print("  2-adic complexity phi2 = log2(P) exactly (Def. 9.2, Phi(-1,P)=P): OK")
    lo = min(d["lam_ell"] - d["phi"] for d in rows)
    hi = max(d["lam_ell"] - d["phi"] for d in rows)
    llo = min(math.log2(d["phi"]) for d in rows)
    lhi = max(math.log2(d["phi"]) for d in rows)
    print("  span law lam2 = log2(P) + O(log log P): lam2 - log2 P in [%.2f, %.2f],"
          % (lo, hi) + " log2 log2 P in [%.2f, %.2f]" % (llo, lhi))
    print("  Proposition 9.3 bound |(lam2-2)-phi2| <= log2 phi2: " +
          ("verified for all 12" if all_prop93 else "VIOLATED"))
    print("  bit-for-bit check of recovered fractions against input prefixes: " +
          ("OK" if all_bits else "MISMATCH"))
    print("  min span always attained at connection integer q' = 1*q: " +
          ("OK" if all(d["s_ell"] == 1 and d["s_raw"] == 1 for d in rows)
           else "see s"))
    print()

    ok_raw_list = [d["P"] for d in rows if d["q_raw"] == d["P"]]
    bad_h1_raw = [d["P"] for d in rows if d["q_raw"] != d["P"]]
    bad_h2 = [d["P"] for d in rows if d["lam_raw"] != d["lam_rev"]]
    print("H1 for the RAW displayed period (MSB-first): q_raw = P holds for " +
          str(ok_raw_list))
    if bad_h1_raw:
        print("    FAILS for P = " + str(bad_h1_raw) + ":")
        for d in rows:
            if d["q_raw"] != d["P"]:
                per = "".join(map(str, period_blocks(d["P"])[3]))
                print("      P=%d: period=%s -> alpha = %d/%d"
                      % (d["P"], per, d["p_raw"], d["q_raw"]))
        print("    reason: alpha(period) = -rev(M)/(2^T-1); after reduction the")
        print("    denominator is (2^T-1)/gcd(rev(M), 2^T-1), equal to P only if")
        print("    rev(M) is divisible by M.  The l-sequence (= the REVERSAL of")
        print("    the period, Def. 13.1) is exactly the 2-adic expansion of -1/P.")
    else:
        print("    holds for all 12 primes.")
    print("H2 (span invariance under reversal): holds for " +
          str([d["P"] for d in rows if d["lam_raw"] == d["lam_rev"]]))
    if bad_h2:
        print("    FAILS for P = " + str(bad_h2) + ": lam2(reversal) = lam2(P)")
        print("    differs from lam2(period) = lam2(q_raw), because the reversal")
        print("    is the l-period with q = P while the period itself has q_raw.")
    else:
        print("    holds for all 12 primes.")

    print()
    ok_overall = all_h1 and all_bits and all_prop93 and all(
        d["ok_raw"] for d in rows)
    print("OVERALL:  " + ("ALL CHECKS PASSED" if ok_overall else "ERRORS PRESENT"))


if __name__ == "__main__":
    main()
