#!/usr/bin/env python3.10
"""
M11 (S65 extension): Artin-Mertens constants for bases 2, 3, 5, 7, 10.

    C_b := lim_{x->inf} [ sum_{p in FR(b), p <= x} 1/p  -  A * ln ln x ]

(A = Artin's constant, A005596).  Computed with Richardson extrapolation
over x = 10^k, k = 3..7 (model: S(x) = C + a1/ln x + a2/ln^2 x + ...).

Also computes:
  * P_FR(2) = sum_{p in FR(10)} 1/p^2    (new constant, A17 G5)
  * P_FR(3) = sum_{p in FR(10)} 1/p^3    (new constant)
  * G3 check (A17): E_b = sum_FR - A*sum_all = -A*sum_bad + (1-A)*sum_FR
    (the "fast correction" is (1-A)*sum_FR); bad primes = {p: ord_p(b) < p-1}.
  * M_bad = lim [ sum_{bad} 1/p - (1-A)*ln ln x ]  ->  C_10 = M - M_bad.
  * Sanity: Richardson of sum_all - ln ln x must recover M (A077761).

Data: ath/research/multibase/periods_b{b}.txt rewritten up to 10^6
(bases 2,3,5,7,10).  Sums are accumulated up to LIMIT (default 10^7).
Results: ath/research/m11_artin_mertens_results.txt

Natural FR definition (used by A17 and here): ord_p(b) = p-1 with
gcd(p,b) = 1, including p = 2 for odd b (period 1 = p-1, degenerate)
and p = 3, 5 for b = 2.  NOTE: for b = 5 the refined Artin density is
delta(5) = 20A/19 (b == 1 mod 4 squarefree), so sum - A*ln ln x drifts
like (delta(5)-A)*ln ln x = (A/19)*ln ln x; the honest constant for b=5
is C_5^delta = lim(sum - delta(5)*ln ln x), reported separately.
"""
import os
import sys
import time
from array import array

import gmpy2
from gmpy2 import mpfr, powmod, gcd

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(ROOT, "multibase")
RES_PATH = os.path.join(ROOT, "m11_artin_mertens_results.txt")

# ---------------- constants (OEIS) ----------------
A = mpfr("0.3739558136192022880547280543462664151399956933998743703062")   # A005596
M = mpfr("0.2614972128476427837554268386086958590516486985327841405135")   # A077761
P2_ALL = mpfr("0.4522474200410654985065433648322479341732313432398924")    # A085548
P3_ALL = mpfr("0.1747626392994435364231133146657067009754121219261492")    # A085541
BRUN2 = mpfr("1.902160583104")                                             # A065421

# refined Artin densities delta(b) = A * F_b (F_5 = 20/19; b == 1 mod 4)
DELTA = {2: A, 3: A, 5: A * mpfr(20) / mpfr(19), 7: A, 10: A}
BASES = [2, 3, 5, 7, 10]


def spf_sieve(limit):
    """Smallest prime factor of odd n (0 for odd primes), stored at index n//2."""
    half = limit // 2
    spf = array('I', [0]) * (half + 1)
    r = int(limit ** 0.5)
    for i in range(3, r + 1, 2):
        if spf[i >> 1] == 0:
            for j in range((i * i) >> 1, half + 1, i):
                if spf[j] == 0:
                    spf[j] = i
    return spf


def primes_upto(limit):
    s = bytearray(b'\x01') * (limit + 1)
    s[0:2] = b'\x00\x00'
    r = int(limit ** 0.5)
    for i in range(2, r + 1):
        if s[i]:
            s[i * i:limit + 1:i] = b'\x00' * (((limit - i * i) // i) + 1)
    return [i for i in range(3, limit + 1, 2) if s[i]]


def factor(n, spf):
    f = []
    while n > 1:
        if (n & 1) == 0:
            p = 2
        else:
            p = spf[n >> 1]
            if p == 0:
                p = n
        while n % p == 0:
            n //= p
        f.append(p)
    return f


def period(P, b, phifac):
    if gcd(P, b) > 1:
        return 0
    o = P - 1
    for q in phifac:
        while o % q == 0 and powmod(b, o // q, P) == 1:
            o //= q
    return o


def richardson(vals, ks):
    """Richardson/Neville extrapolation to h=0 with abscissae h_i = 1/k_i.

    Model: S(10^k) = C + a1/k + a2/k^2 + ... ; returns full table T,
    T[j][j] = extrapolation using k_0..k_j points."""
    n = len(vals)
    T = [[mpfr(0)] * n for _ in range(n)]
    for i in range(n):
        T[0][i] = mpfr(vals[i])
    for j in range(1, n):
        for i in range(j, n):
            ui = mpfr(1) / ks[i]
            uj = mpfr(1) / ks[i - j]
            T[j][i] = (uj * T[j - 1][i] - ui * T[j - 1][i - 1]) / (uj - ui)
    return T


def lln(k):
    """ln ln 10^k"""
    return gmpy2.log(mpfr(k) * gmpy2.const_pi() * 0 + gmpy2.log(mpfr(10)) * 0 + gmpy2.log(mpfr(10**0)) * 0 + mpfr(10 ** k)) if False else \
        gmpy2.log(gmpy2.log(mpfr(10 ** k)))


def tail_p2(x, dens):
    """dens * int_x^inf t^-2 / ln t dt  (asymptotic series in 1/ln x)."""
    u = gmpy2.log(mpfr(x))
    s = mpfr(0)
    term = mpfr(1) / u           # (-1)^k k! / u^(k+1), k = 0
    kfac = 1
    for k in range(0, 9):
        s += term
        kfac *= (k + 1)
        term = mpfr((-1) ** (k + 1)) * kfac / (u ** (k + 2)) if False else term * mpfr(-(k + 1)) / u
    return dens * (s / mpfr(x))


def tail_p3(x, dens):
    """dens * int_x^inf t^-3 / ln t dt."""
    u = gmpy2.log(mpfr(x))
    s = mpfr(0)
    term = mpfr(1) / (2 * u)
    for k in range(0, 8):
        s += term
        term *= mpfr(-(k + 1)) / (2 * u)
    return dens * (s / mpfr(x) ** 2)


def main():
    LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 7
    gmpy2.get_context().precision = 160
    t0 = time.perf_counter()

    spf = spf_sieve(LIMIT)
    primes = primes_upto(LIMIT)
    t1 = time.perf_counter()
    print(f"sieved primes <= {LIMIT}: {len(primes) + 1} ({t1 - t0:.2f} s)")

    ks = [k for k in (3, 4, 5, 6, 7) if 10 ** k <= LIMIT]
    mk = {k: 10 ** k for k in ks}

    # ---------- per-base accumulators ----------
    S_fr = {b: mpfr(0) for b in BASES}      # sum 1/p over FR(b)
    C_fr = {b: 0 for b in BASES}
    S_all = mpfr(0)                          # sum 1/p over ALL primes
    P2sum = mpfr(0)                          # sum 1/p^2 over FR(10)
    P3sum = mpfr(0)                          # sum 1/p^3 over FR(10)
    P2all = mpfr(0)                          # sum 1/p^2 over all primes (sanity)
    P3all = mpfr(0)
    bad10 = []                               # first bad primes for base 10 (p, ord)

    hist = {k: None for k in ks}             # k -> snapshot dict

    # file handles (periods_b{b}.txt rewritten up to 10^6)
    files = {}
    for b in BASES:
        fh = open(os.path.join(OUT_DIR, f"periods_b{b}.txt"), "w")
        # prime 2
        t2 = 0 if gcd(2, b) > 1 else 1
        fh.write(f"2 {t2}\n")
        files[b] = fh

    # prime 2 in sums
    S_all += mpfr(1) / 2
    inv2sq = mpfr(1) / 4
    P2all += inv2sq
    P3all += mpfr(1) / 8
    for b in BASES:
        if gcd(2, b) > 1:
            continue
        # ord_2(b) = 1 = 2-1 -> full reptend (degenerate)
        S_fr[b] += mpfr(1) / 2
        C_fr[b] += 1
        if b == 10:
            pass
    if 10 in BASES:
        bad10.append((2, 0))

    def snapshot(k):
        return {
            "S_all": str(S_all),
            **{f"S_fr_{b}": str(S_fr[b]) for b in BASES},
            **{f"C_fr_{b}": C_fr[b] for b in BASES},
            "P2_fr10": str(P2sum), "P3_fr10": str(P3sum),
            "P2_all": str(P2all), "P3_all": str(P3all),
        }

    midx = 0
    for P in primes:
        phifac = factor(P - 1, spf)
        inv = mpfr(1) / P
        S_all += inv
        P2all += inv * inv
        P3all += inv * inv * inv
        for b in BASES:
            t = period(P, b, phifac)
            if P <= 10 ** 6:
                files[b].write(f"{P} {t}\n")
            if t == P - 1:
                S_fr[b] += inv
                C_fr[b] += 1
                if b == 10:
                    P2sum += inv * inv
                    P3sum += inv * inv * inv
            elif b == 10 and len(bad10) < 30:
                bad10.append((P, t))
        while midx < len(ks) and P > mk[ks[midx]]:
            hist[ks[midx]] = snapshot(ks[midx])
            midx += 1
    # final snapshot if LIMIT itself is a milestone
    if LIMIT in mk.values():
        k = next(k for k in ks if mk[k] == LIMIT)
        hist[k] = snapshot(k)
    t2 = time.perf_counter()

    for fh in files.values():
        fh.close()
    print(f"periods done ({t2 - t1:.2f} s)")

    # ---------- analysis ----------
    lines = []
    w = lines.append
    w(f"M11 (S65 extension): Artin-Mertens constants  (2026-08-13)")
    w(f"LIMIT = {LIMIT};  milestones x = 10^k for k = {ks}")
    w("")
    w(f"A  (Artin, A005596)        = {mpfr(200)}".replace("mpfr(200)", ""))
    w(f"A = {A}")
    w(f"M  (Meissel-Mertens A077761) = {M}")
    w("")

    # sanity: Mertens constant recovery
    D_all = [hist[k]["S_all"] for k in ks]
    v_all = [mpfr(d) - lln(k) for k, d in zip(ks, D_all)]
    T_all = richardson(v_all, ks)
    w("SANITY: sum_all - ln ln x  (must tend to M = 0.2614972...)")
    for i, k in enumerate(ks):
        w(f"  x=1e{k}: {v_all[i]}")
    w(f"  Richardson diagonal: " + ", ".join(f"{T_all[j][j]}" for j in range(len(ks))))
    w("")

    # per-base C_b with plain A
    for b in BASES:
        sfr = [hist[k][f"S_fr_{b}"] for k in ks]
        vb = [mpfr(s) - A * lln(k) for k, s in zip(ks, sfr)]
        Tb = richardson(vb, ks)
        cnt = hist[ks[-1]][f"C_fr_{b}"]
        cnt6 = hist[6][f"C_fr_{b}"] if 6 in ks else cnt
        w(f"BASE b={b}:  FR count (x=1e6) = {cnt6},  (x=1e{ks[-1]}) = {cnt}")
        w(f"  D_b(x) = sum_FR - A*ln ln x :")
        for i, k in enumerate(ks):
            w(f"    x=1e{k}: {vb[i]}")
        w(f"  Richardson (model C + a1/ln x + a2/ln^2 x + ...):")
        for j in range(len(ks)):
            w(f"    order {j}: {Tb[j][j]}")
        w(f"  --> C_{b} (Richardson, plain A) = {Tb[len(ks)-1][len(ks)-1]}")
        # E_b route: E_b = sum_FR - A*sum_all -> C_b = A*M + E_b
        sall = [hist[k]["S_all"] for k in ks]
        eb = [mpfr(sfr[i]) - A * mpfr(sall[i]) for i in range(len(ks))]
        Te = richardson(eb, ks)
        w(f"  E_b(x) = sum_FR - A*sum_all : " + ", ".join(f"{eb[i]}" for i in range(len(ks))))
        w(f"  E_b Richardson: {Te[len(ks)-1][len(ks)-1]}")
        w(f"  --> C_{b} (via A*M + E_b)   = {A * M + Te[len(ks)-1][len(ks)-1]}")
        if DELTA[b] != A:
            vb2 = [mpfr(s) - DELTA[b] * lln(k) for k, s in zip(ks, sfr)]
            Tb2 = richardson(vb2, ks)
            w(f"  NOTE b=5: delta(5)=20A/19={DELTA[b]} (refined Artin density);")
            w(f"    D_b^delta(x) = sum_FR - delta(b)*ln ln x : "
              + ", ".join(f"{vb2[i]}" for i in range(len(ks))))
            w(f"    C_5^delta (Richardson) = {Tb2[len(ks)-1][len(ks)-1]}")
            w(f"    drift (delta-A)*ln ln x at x=1e{ks[-1]} = "
              f"{(DELTA[b] - A) * lln(ks[-1])}")
        w("")

    # ---------- base 10 extras ----------
    sfr10 = [hist[k]["S_fr_10"] for k in ks]
    sall = [hist[k]["S_all"] for k in ks]
    sbad = [mpfr(sall[i]) - mpfr(sfr10[i]) for i in range(len(ks))]
    e10 = [mpfr(sfr10[i]) - A * mpfr(sall[i]) for i in range(len(ks))]

    w("BASE 10 (G3 check, A17):")
    w(f"  bad primes (first 30, ord_p(10) < p-1): "
      + ", ".join(f"{p}({t})" for p, t in bad10))
    for i, k in enumerate(ks):
        w(f"  x=1e{k}: sum_FR={sfr10[i]}  sum_bad={sbad[i]}  sum_all={sall[i]}")
    # G3 identity
    for i, k in enumerate(ks):
        lhs = e10[i]
        rhs = -A * sbad[i] + (mpfr(1) - A) * mpfr(sfr10[i])
        w(f"  x=1e{k}: E_b = {lhs};  -A*sum_bad + (1-A)*sum_FR = {rhs};  diff = {lhs - rhs}")
    # M_bad route
    vbad = [sbad[i] - (mpfr(1) - A) * lln(k) for k, i in zip(ks, range(len(ks)))] \
        if False else [sbad[i] - (mpfr(1) - A) * lln(ks[i]) for i in range(len(ks))]
    Tbad = richardson(vbad, ks)
    w("  M_bad(x) = sum_bad - (1-A)*ln ln x  (must tend to M_bad = M - C_10):")
    for i, k in enumerate(ks):
        w(f"    x=1e{k}: {vbad[i]}")
    w(f"  M_bad Richardson: {Tbad[len(ks)-1][len(ks)-1]}")
    w(f"  --> C_10 = M - M_bad = {M - Tbad[len(ks)-1][len(ks)-1]}")
    w("")

    # P_FR(2), P_FR(3)
    p2_6 = mpfr(hist[6]["P2_fr10"]) if 6 in ks else mpfr(0)
    p3_6 = mpfr(hist[6]["P3_fr10"]) if 6 in ks else mpfr(0)
    p2_7 = mpfr(hist[7]["P2_fr10"]) if 7 in ks else mpfr(0)
    p3_7 = mpfr(hist[7]["P3_fr10"]) if 7 in ks else mpfr(0)
    w("P_FR(2) = sum_{p in FR(10)} 1/p^2,  P_FR(3) = sum 1/p^3  (new constants):")
    w(f"  partial to 1e6:  P_FR(2) = {p2_6},  P_FR(3) = {p3_6}")
    if 7 in ks:
        w(f"  partial to 1e7:  P_FR(2) = {p2_7},  P_FR(3) = {p3_7}")
        x = mpfr(10 ** 7)
        w(f"  tail estimate from 1e7: P_FR(2) tail ~ {tail_p2(x, A)}; "
          f"P_FR(3) tail ~ {tail_p3(x, A)}")
        w(f"  P_FR(2) ~ {p2_7 + tail_p2(x, A)}")
        w(f"  P_FR(3) ~ {p3_7 + tail_p3(x, A)}")
    w(f"  (sanity, all primes: P2_all(1e6)+tail = "
      f"{mpfr(hist[6]['P2_all']) + tail_p2(10**6, mpfr(1))} vs A085548 = {P2_ALL})")
    w("")

    # OEIS references
    w("OEIS constants (decimal expansions):")
    w(f"  A005596 Artin's constant A = {A}")
    w(f"  A077761 Meissel-Mertens M = {M}")
    w(f"  A085548 prime zeta P(2)  = {P2_ALL}")
    w(f"  A085541 prime zeta P(3)  = {P3_ALL}")
    w(f"  A065421 Brun's constant   = {BRUN2}")
    w(f"  Carella's claim A*M (not supported) = {A * M}")

    report = "\n".join(lines)
    print(report)
    with open(RES_PATH, "w") as f:
        f.write(report + "\n")
    print(f"\nresults written to {RES_PATH}")


if __name__ == "__main__":
    main()
