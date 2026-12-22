#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nth_reptend_min.py --- least prime of prescribed period in base 10.

DEFINITION (our paper convention).
    Let b >= 2, p prime, gcd(p, b) = 1.  p is an *n-reptend prime in base b*
    ("n-th reptend prime", period n) iff  ord_p(b) = n,
    i.e. the base-b repetend of 1/p has length exactly n.
    Full reptend primes (n = p - 1) are the diagonal case n + 1 prime.

MAIN OBJECT.
    T_b(n) = min{ p prime : ord_p(b) = n }              (base b; b = 10 default)
           = least primitive prime divisor of 10^n - 1
           = least prime factor q of Phi_n(10) with q not dividing n.
    For b = 10 this is OEIS A007138:
        "Smallest primitive factor of 10^n - 1. Also smallest prime p such
         that 1/p has repeating decimal expansion of period n."
    Offset 1 (n = period).  Terms n = 1..508 are known (b-file); as of the
    Aug-2026 revision a(509), a(557), a(589), a(647), a(657), a(671) are
    still unknown.

MODES.
    verify      structural checks of the reference table n = 1..200
    sieve       INDEPENDENT recomputation: smallest prime per multiplicative
                order among all primes q <= LIM (exact wherever T(10,n) <= LIM)
    scan        m-scan (q = 1 + m*n, criterion ord = n) for n <= NMAX, m <= MLIM
    table       Markdown table for the paper (default n = 1..100)
    stats       statistics n <= 100 (sizes, m-values, parity, m = 1 diagonal)
    crosscheck  reference table vs. our earlier zsigmondy_full_probe.md data
    all         verify + crosscheck + stats + table(1..100)

SOURCES / PROVENANCE.
    * OEIS A007138 b-file (terms n = 1..508), fetched 2026-09-10 --- reference
      values for n = 1..200 are embedded below exactly as in the b-file.
    * ath/docs/zsigmondy_full_probe.md (our machine M2, 08.09.2026): independent
      m-scan (m <= 2*10^7) + cyclotomic factorization, T = 2..200.  189 values
      were exact there; 10 values (71, 83, 101, 111, 163, 171, 175, 185, 191,
      194) had only PROVEN lower bounds q_min > 1 + 2*10^7*T --- all resolved
      by the OEIS b-file; the lower bounds are re-checked here (PROBE_LB).
    * ath/lean/zsigmondy_full.lean: existence for all T >= 2 (Zsigmondy for
      (10,1), no exceptions), the key iff q | Phi_T(10), q !| T ==> ord_q = T.

USAGE (no shell metacharacters needed).
    python3 ath/research/nth_reptend_min.py all
    python3 ath/research/nth_reptend_min.py sieve --lim 2000000
    python3 ath/research/nth_reptend_min.py table --lo 101 --hi 200
"""

import sys

try:
    import sympy  # type: ignore
    HAVE_SYMPY = True
except Exception:  # pragma: no cover
    sympy = None
    HAVE_SYMPY = False

# ----------------------------------------------------------------------------
# Reference data: T(10, n) = A007138(n) for n = 1..200 (OEIS b-file b007138.txt)
# ----------------------------------------------------------------------------
REF = {
    1: 3, 2: 11, 3: 37, 4: 101, 5: 41, 6: 7, 7: 239, 8: 73, 9: 333667, 10: 9091,
    11: 21649, 12: 9901, 13: 53, 14: 909091, 15: 31, 16: 17, 17: 2071723, 18: 19,
    19: 1111111111111111111,
    20: 3541, 21: 43, 22: 23,
    23: 11111111111111111111111,
    24: 99990001, 25: 21401, 26: 859, 27: 757, 28: 29, 29: 3191, 30: 211,
    31: 2791, 32: 353, 33: 67, 34: 103, 35: 71, 36: 999999000001, 37: 2028119,
    38: 909090909090909091,
    39: 900900900900990990990991,
    40: 1676321, 41: 83, 42: 127, 43: 173, 44: 89, 45: 238681, 46: 47,
    47: 35121409, 48: 9999999900000001, 49: 505885997, 50: 251,
    51: 613, 52: 521, 53: 107, 54: 70541929, 55: 1321, 56: 7841, 57: 21319,
    58: 59, 59: 2559647034361, 60: 61, 61: 733,
    62: 909090909090909090909090909091,
    63: 10837, 64: 19841, 65: 162503518711, 66: 599144041, 67: 493121,
    68: 28559389, 69: 277, 70: 4147571,
    71: 241573142393627673576957439049,
    72: 3169, 73: 12171337159, 74: 7253, 75: 151,
    76: 722817036322379041, 77: 5237, 78: 157, 79: 317, 80: 5070721, 81: 163,
    82: 2670502781396266997, 83: 3367147378267, 84: 226549, 85: 262533041,
    86: 57009401, 87: 4003, 88: 617, 89: 497867, 90: 29611, 91: 547, 92: 1289,
    93: 900900900900900900900900900900990990990990990990990990990991,
    94: 6299, 95: 191, 96: 97, 97: 12004721, 98: 197, 99: 199, 100: 60101,
    101: 4531530181816613234555190841,
    102: 291078844423, 103: 1031, 104: 1580801, 105: 30703738801,
    106: 9090909090909090909090909090909090909090909090909091,
    107: 643, 108: 109, 109: 1192679, 110: 331, 111: 30557051518647307,
    112: 113, 113: 227, 114: 1458973, 115: 31511, 116: 349,
    117: 240396841140769, 118: 1889, 119: 923441,
    120: 100009999999899989999000000010001,
    121: 15973, 122: 81131, 123: 1811791, 124: 2049349, 125: 751, 126: 5274739,
    127: 18797, 128: 1265011073, 129: 210769832431, 130: 131, 131: 80173,
    132: 5419170769, 133: 1597,
    134: 909090909090909090909090909090909090909090909090909090909090909091,
    135: 1577071, 136: 152533657, 137: 2467, 138: 31051, 139: 119124859925363,
    140: 421, 141: 283, 142: 290249, 143: 2823679, 144: 8929, 145: 9605671,
    146: 293, 147: 63799, 148: 149, 149: 12517,
    150: 10000099999999989999899999000000000100001,
    151: 907, 152: 457, 153: 307, 154: 463, 155: 311, 156: 3121,
    157: 301670477, 158: 1423, 159: 351391, 160: 1634881, 161: 6763, 162: 1459,
    163: 5764066668537270911379761,
    164: 68389, 165: 471241, 166: 167, 167: 18843947, 168: 11189053009,
    169: 11831, 170: 87211, 171: 229162071140015324614111, 172: 338669,
    173: 347, 174: 638453709757, 175: 18525843918490695886751, 176: 10100113,
    177: 3187, 178: 179, 179: 359, 180: 181, 181: 12671, 182: 21705503,
    183: 2520277, 184: 2393, 185: 6511230041186560022095681, 186: 373,
    187: 143899867, 188: 45121, 189: 878075126908698927928483,
    190: 1812604116731, 191: 4473297929, 192: 193, 193: 773,
    194: 102527361354613106010527, 195: 1951,
    196: 999999999999990000000000000099999999999999000000000000009999999999999900000000000001,
    197: 52009, 198: 7093127053, 199: 797, 200: 401,
}

# Proven LOWER bounds from our own zsigmondy probe (m-scan m <= 2*10^7).
# The OEIS b-file resolves all ten values; every REF[n] must exceed its bound.
PROBE_LB = {
    71: 1420000001, 83: 1660000001, 101: 2020000001, 111: 2220000001,
    163: 3260000001, 171: 3420000001, 175: 3500000001, 185: 3700000001,
    191: 3820000001, 194: 3880000001,
}

# Spot values from ath/docs/zsigmondy_full_probe.md (independent computation).
PROBE_SPOT = {
    2: 11, 3: 37, 4: 101, 5: 41, 6: 7, 7: 239, 8: 73, 9: 333667, 10: 9091,
    13: 53, 14: 909091, 15: 31, 16: 17, 18: 19, 19: 1111111111111111111,
    22: 23, 23: 11111111111111111111111, 28: 29, 33: 67, 36: 999999000001,
    49: 505885997, 59: 2559647034361, 62: 909090909090909090909090909091,
    65: 162503518711, 73: 12171337159, 76: 722817036322379041, 82: 2670502781396266997,
    93: 900900900900900900900900900900990990990990990990990990990991,
    106: 9090909090909090909090909090909090909090909090909091,
    120: 100009999999899989999000000010001, 128: 1265011073,
    150: 10000099999999989999899999000000000100001, 189: 878075126908698927928483,
    196: 999999999999990000000000000099999999999999000000000000009999999999999900000000000001,
    200: 401,
}

# ----------------------------------------------------------------------------
# Basic number theory helpers
# ----------------------------------------------------------------------------

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    """Primality test.  sympy if available (BPSW), else deterministic MR."""
    if n < 2:
        return False
    if HAVE_SYMPY:
        return bool(sympy.isprime(n))
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True  # deterministic for n < 3.317e24; use sympy above that


def factorize(n):
    """Prime factorization as dict p -> e (sympy if available)."""
    if HAVE_SYMPY:
        return dict(sympy.factorint(n))
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def distinct_primes(n):
    return sorted(factorize(n))


def order_mod(b, p):
    """multiplicative order of b modulo prime p (gcd(b, p) = 1)."""
    e = p - 1
    for r in distinct_primes(p - 1):
        while e % r == 0 and pow(b, e // r, p) == 1:
            e //= r
    return e


def is_order(b, q, n):
    """True iff ord_q(b) = n, by pow-tests only (no factorization of q-1)."""
    if pow(b, n, q) != 1:
        return False
    for r in distinct_primes(n):
        if pow(b, n // r, q) == 1:
            return False
    return True


def mobius(n):
    f = factorize(n)
    if any(e > 1 for e in f.values()):
        return 0
    return -1 if len(f) % 2 else 1


def divisors(n):
    ds = []
    i = 1
    while i * i <= n:
        if n % i == 0:
            ds.append(i)
            if i != n // i:
                ds.append(n // i)
        i += 1
    return sorted(ds)


def cyclotomic_int(n, x=10):
    """Phi_n(x) as an exact integer (n small, x small)."""
    num = 1
    den = 1
    for d in divisors(n):
        mu = mobius(n // d)
        if mu == 1:
            num *= x ** d - 1
        elif mu == -1:
            den *= x ** d - 1
    return num // den


# ----------------------------------------------------------------------------
# Modes
# ----------------------------------------------------------------------------

def mode_verify(nmax=200):
    print("== verify: structural checks of the reference table n = 1..%d ==" % nmax)
    bad = 0
    for n in range(1, nmax + 1):
        p = REF[n]
        ok = True
        why = []
        if not is_prime(p):
            ok = False
            why.append("not prime")
        if n > 1 and p % n != 1:
            ok = False
            why.append("p != 1 mod n")
        if not is_order(10, p, n):
            ok = False
            why.append("ord != n")
        import math
        if math.gcd(p, n) != 1:
            ok = False
            why.append("gcd(p, n) > 1")
        if cyclotomic_int(n) % p != 0:
            ok = False
            why.append("p does not divide Phi_n(10)")
        if n % 2 == 0 and pow(10, n // 2, p) != p - 1:
            ok = False
            why.append("no Midy (+-1) at n/2")
        if not ok:
            bad += 1
            print("  n=%3d FAIL: %s" % (n, ", ".join(why)))
    print("  checked %d values, failures: %d" % (nmax, bad))
    return bad == 0


def mode_crosscheck():
    print("== crosscheck vs zsigmondy_full_probe.md (our earlier computation) ==")
    bad = 0
    for n, p in sorted(PROBE_SPOT.items()):
        if REF[n] != p:
            bad += 1
            print("  n=%3d MISMATCH spot: probe %d vs OEIS %d" % (n, p, REF[n]))
    for n, lb in sorted(PROBE_LB.items()):
        if REF[n] <= lb:
            bad += 1
            print("  n=%3d VIOLATION of proven lower bound: %d <= %d" % (n, REF[n], lb))
    print("  spot values checked: %d, lower bounds checked: %d, problems: %d"
          % (len(PROBE_SPOT), len(PROBE_LB), bad))
    return bad == 0


def spf_sieve(lim):
    """smallest prime factor table 0..lim."""
    from array import array
    spf = array('i', [0]) * (lim + 1)
    i = 2
    while i <= lim:
        if spf[i] == 0:
            spf[i] = i
            if i * i <= lim:
                for j in range(i * i, lim + 1, i):
                    if spf[j] == 0:
                        spf[j] = i
        i += 1
    return spf


def factors_from_spf(x, spf):
    f = {}
    while x > 1:
        p = spf[x]
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        f[p] = e
    return f


def mode_sieve(lim=1000000, nmax=200):
    print("== sieve: least prime per order, all primes q <= %d ==" % lim)
    spf = spf_sieve(lim)
    first = {}
    q = 7
    checked = 0
    while q <= lim:
        if spf[q] == q:  # prime
            e = q - 1
            for r in factors_from_spf(q - 1, spf):
                while e % r == 0 and pow(10, e // r, q) == 1:
                    e //= r
            if e not in first:
                first[e] = q
            checked += 1
        q += 1
    print("  primes processed: %d; distinct orders seen: %d" % (checked, len(first)))
    covered = [n for n in range(1, nmax + 1) if n in first]
    bad = 0
    for n in covered:
        if first[n] != REF[n]:
            bad += 1
            print("  n=%3d MISMATCH: sieve %d vs OEIS %d" % (n, first[n], REF[n]))
    extra = [n for n in first if n > nmax]
    print("  n <= %d with T(n) <= %d: %d (all match: %s)"
          % (nmax, lim, len(covered), bad == 0))
    print("  orders n > %d seen as well: %d (largest %d)"
          % (nmax, len(extra), max(extra) if extra else 0))
    return bad == 0


def mode_scan(nmax=50, mlim=10000):
    print("== scan: q = 1 + m*n, m <= %d (criterion ord = n) ==" % mlim)
    bad = 0
    for n in range(1, nmax + 1):
        found = None
        for m in range(1, mlim + 1):
            q = 1 + m * n
            if q <= n:
                continue
            if is_prime(q) and is_order(10, q, n):
                found = (q, m)
                break
        ref = REF[n]
        if found is None:
            if ref <= 1 + mlim * n:
                bad += 1
                print("  n=%3d NOT FOUND but reference %d is within reach" % (n, ref))
            else:
                print("  n=%3d not found (reference %d exceeds reach %d)"
                      % (n, ref, 1 + mlim * n))
        else:
            if found[0] != ref:
                bad += 1
                print("  n=%3d MISMATCH: scan %d vs reference %d" % (n, found[0], ref))
            else:
                print("  n=%3d T(n)=%d  m=%d  ok" % (n, found[0], found[1]))
    return bad == 0


def mode_table(lo=1, hi=100):
    print("| n | T(n) | digits | m = (T(n)-1)/n |")
    print("|---:|---:|---:|---:|")
    for n in range(lo, hi + 1):
        p = REF[n]
        m = (p - 1) // n
        print("| %d | %d | %d | %d |" % (n, p, len(str(p)), m))


def digits(n):
    return len(str(REF[n]))


def mode_stats(nmax=100):
    print("== stats n <= %d ==" % nmax)
    ns = list(range(1, nmax + 1))
    sizes = {n: digits(n) for n in ns}
    small = [n for n in ns if REF[n] <= 1000]
    mid = [n for n in ns if 1000 < REF[n] <= 10 ** 6]
    big = [n for n in ns if REF[n] > 10 ** 6]
    huge = [n for n in ns if REF[n] > 10 ** 20]
    print("  T(n) <= 10^3: %d values" % len(small))
    print("  10^3 < T(n) <= 10^6: %d values" % len(mid))
    print("  T(n) > 10^6: %d values" % len(big))
    print("  T(n) > 10^20: %d values" % len(huge))
    print("  max digits: %d at n=%d; min digits: %d at n=%d"
          % (max(sizes.values()), max(sizes, key=lambda k: sizes[k]),
             min(sizes.values()), min(sizes, key=lambda k: sizes[k])))
    # m-values and parity
    mvals = {n: (REF[n] - 1) // n for n in ns}
    odd_n = [n for n in ns if n > 1 and n % 2 == 1]
    par_bad = [n for n in odd_n if mvals[n] % 2 != 0]
    print("  odd n > 1: %d values; m odd (would break q odd): %d"
          % (len(odd_n), len(par_bad)))
    # m = 1 <-> n + 1 full reptend prime (period n)
    diag = [n for n in ns if mvals[n] == 1]
    print("  m = 1 (diagonal, n+1 full reptend): n = %s" % diag)
    diag_pred = [n for n in ns if is_prime(n + 1) and n + 1 > 5 and order_mod(10, n + 1) == n]
    print("  predicted by n+1 full reptend:      n = %s" % diag_pred)
    # prime n: T(n) is the smallest prime factor of the repunit R_n
    primes_n = [n for n in ns if is_prime(n) and n > 2]
    print("  prime n: T(n) divides repunit R_n; smallest n with T(n) = R_n: %s"
          % [n for n in primes_n if REF[n] == (10 ** n - 1) // 9])
    # monotonicity
    bad_mono = 0
    for n in ns[:-1]:
        if REF[n] < REF[n + 1]:
            bad_mono += 1
    print("  pairs with T(n) < T(n+1): %d of %d (no monotonicity)" % (bad_mono, len(ns) - 1))


def mode_all():
    ok = True
    ok &= mode_verify(200)
    ok &= mode_crosscheck()
    mode_stats(100)
    print()
    print("== first 20 terms of A007138 (base 10) ==")
    print(", ".join(str(REF[n]) for n in range(1, 21)))
    print()
    mode_table(1, 100)
    return ok


def parse_args(argv):
    opts = {}
    i = 0
    while i < len(argv):
        a = argv[i]
        if a.startswith("--") and i + 1 < len(argv):
            opts[a[2:]] = argv[i + 1]
            i += 2
        else:
            opts.setdefault("mode", a)
            i += 1
    return opts


def main(argv):
    opts = parse_args(argv)
    mode = opts.get("mode", "all")
    if mode == "verify":
        mode_verify(int(opts.get("nmax", 200)))
    elif mode == "crosscheck":
        mode_crosscheck()
    elif mode == "sieve":
        mode_sieve(int(opts.get("lim", 1000000)), int(opts.get("nmax", 200)))
    elif mode == "scan":
        mode_scan(int(opts.get("nmax", 50)), int(opts.get("mlim", 10000)))
    elif mode == "table":
        mode_table(int(opts.get("lo", 1)), int(opts.get("hi", 100)))
    elif mode == "stats":
        mode_stats(int(opts.get("nmax", 100)))
    elif mode == "all":
        mode_all()
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
