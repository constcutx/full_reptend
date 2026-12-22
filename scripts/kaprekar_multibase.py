#!/usr/bin/env python3.10
# -*- coding: utf-8 -*-
"""
M8 / GZ10 extension (A11, H2): Kaprekar criterion for MULTIBASE full reptend primes.

Criterion (S53 / T27):
    For a full reptend prime P in base b (ord_P(b) = P-1),
    the cyclic number  C(P,b) = (b^(P-1)-1)/P
    is a Kaprekar number (split: the right part has exactly P-1 base-b digits)
        <=>  q_P(b) := C(P,b) = 1 (mod P).

Analytic remark (why the criterion is exact):
    C^2 = A*b^n + B,  0 <= B < b^n,  n = P-1;  Kaprekar <=> A + B = C.
    b^n - 1 = b^(P-1) - 1 = C*P,  hence
    A + B = C  <=>  C^2 = A*b^n + C - A  <=>  A*(b^n-1) = C*(C-1)
    <=>  A = C*(C-1)/(C*P) = (C-1)/P is an integer  <=>  C = 1 (mod P).
So "Kaprekar" <=> q_P(b) = 1 (mod P). Here we VERIFY this numerically with a
direct big-integer Kaprekar test for EVERY pair (P,b) with P <= LIMIT.

Also: q_P(b) = 1 (mod P)  <=>  b^(P-1) = 1 + P*q = 1 + P (mod P^2)
    <=>  b^(P-1) = P + 1 (mod P^2).   (checked as an independent computation)

Usage:  python3.10 kaprekar_multibase.py [LIMIT] [MAX_BASE] [EXT_LIMIT]
Defaults: LIMIT=10**4, MAX_BASE=16, EXT_LIMIT=10**6
  LIMIT    - exhaustive direct Kaprekar verification up to this P
  EXT_LIMIT- fast criterion-only scan (pow mod P^2) up to this P, for OEIS lists
Output:  stdout summary + full report file ath/research/kaprekar_multibase_report.md
"""
import os
import sys
import time
from math import log

HERE = os.path.dirname(os.path.abspath(__file__))


def sieve_primes(n):
    bs = bytearray(b'\x01') * (n + 1)
    bs[0:2] = b'\x00\x00'
    i = 2
    while i * i <= n:
        if bs[i]:
            bs[i * i::i] = b'\x00' * len(bs[i * i::i])
        i += 1
    return [i for i in range(2, n + 1) if bs[i]]


def sieve_spf(n):
    spf = list(range(n + 1))
    i = 2
    while i * i <= n:
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def distinct_pf(x, spf):
    out = []
    while x > 1:
        p = spf[x]
        out.append(p)
        while x % p == 0:
            x //= p
    return out


def is_full_reptend(P, b, spf):
    """ord_P(b) == P-1."""
    if P == 2:
        return b % 2 == 1          # ord_2(b) = 1 = P-1 for odd b
    if b % P == 0:
        return False
    if pow(b, P - 1, P) != 1:
        return False
    x = P - 1
    for q in distinct_pf(x, spf):
        if pow(b, x // q, P) == 1:
            return False
    return True


def kaprekar_direct(C, n, b):
    """Kaprekar test: C^2 = A*b^n + B, 0<=B<b^n;  Kaprekar <=> A+B==C."""
    bn = pow(b, n)
    N2 = C * C
    B = N2 % bn
    A = N2 // bn
    return (A + B == C), A, B


def main():
    t0 = time.time()
    LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 10**4
    MAX_BASE = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    EXT = int(sys.argv[3]) if len(sys.argv) > 3 else 10**6
    assert MAX_BASE >= 2 and LIMIT >= 2 and EXT >= LIMIT

    spf = sieve_spf(EXT)
    primes = sieve_primes(LIMIT)
    primes_ext = sieve_primes(EXT)
    print(f"primes <= {LIMIT}: {len(primes)};  <= {EXT}: {len(primes_ext)} "
          f"({time.time()-t0:.2f}s)")

    lnln_L = log(log(LIMIT))
    lnln_E = log(log(EXT))

    rows = []          # per base stats
    for b in range(2, MAX_BASE + 1):
        fr, kap, wie = [], [], []
        direct_ok = 0
        t1 = time.time()
        for P in primes:
            if not is_full_reptend(P, b, spf):
                continue
            fr.append(P)
            C = (pow(b, P - 1) - 1) // P          # cyclic number / Fermat quotient
            q_mod = C % P
            # independent computation of q mod P via b^(P-1) mod P^2
            r = pow(b, P - 1, P * P)
            assert r % P == 1
            q2 = (r - 1) // P
            assert q2 == q_mod, (P, b, q_mod, q2)
            # direct big-integer Kaprekar verification
            kap_res, A, B = kaprekar_direct(C, P - 1, b)
            assert kap_res == (q_mod == 1), \
                f"MISMATCH P={P} b={b} qmod={q_mod} A={A} B={B} C={C}"
            direct_ok += 1
            if q_mod == 1:
                kap.append(P)
            if q_mod == 0:
                wie.append(P)
        s_inv = sum(1.0 / P for P in fr)
        rows.append(dict(b=b, fr=fr, kap=kap, wie=wie, nfr=len(fr),
                         nkap=len(kap), s_inv=s_inv,
                         sec=time.time() - t1))
        print(f"b={b:2d}  FR={len(fr):4d}  Kaprekar={len(kap):2d}  "
              f"Wieferich={len(wie):2d}  direct_checked={direct_ok}  "
              f"({rows[-1]['sec']:.2f}s)")

    # ---------------- extended criterion-only scan (OEIS lists) -------------
    print(f"\nExtended scan to {EXT} (criterion only, q mod P via P^2) ...")
    ext_kap = {}
    ext_nfr = {}
    t1 = time.time()
    for b in range(2, MAX_BASE + 1):
        lst, nfr = [], 0
        for P in primes_ext:
            if not is_full_reptend(P, b, spf):
                continue
            nfr += 1
            r = pow(b, P - 1, P * P)
            q = (r - 1) // P
            if q % P == 1:
                lst.append(P)
        ext_kap[b] = lst
        ext_nfr[b] = nfr
    print(f"extended scan done ({time.time()-t1:.2f}s)")

    # scan WITHOUT the full-reptend condition (Kaprekar criterion for ALL primes)
    all_kap = {}
    for b in range(2, MAX_BASE + 1):
        lst = []
        for P in primes_ext:
            if P == b:
                continue
            if P == 2 and b % 2 == 0:
                continue
            r = pow(b, P - 1, P * P)
            if r == 1 + P:          # q_P(b) ≡ 1 (mod P)
                lst.append(P)
        all_kap[b] = lst

    # ---------------- report ----------------
    L = []
    L.append("# Kaprekar criterion q_P(b) ≡ 1 (mod P): multibase check (M8 / GZ10)")
    L.append("")
    L.append(f"Generated: {time.strftime('%Y-%m-%d %H:%M:%S')} by "
             f"`ath/research/kaprekar_multibase.py`")
    L.append(f"Exhaustive direct Kaprekar verification: P <= {LIMIT}, bases 2..{MAX_BASE}.")
    L.append(f"Extended criterion-only scan (OEIS lists): P <= {EXT}.")
    L.append("")
    L.append("## Definitions")
    L.append("- Full reptend prime in base b: ord_P(b) = P-1 (period of 1/P has length P-1).")
    L.append("- Cyclic number / Fermat quotient:  C(P,b) = q_P(b) = (b^(P-1)-1)/P.")
    L.append("- Kaprekar (split P-1 digits):  C^2 = A*b^n + B, 0 <= B < b^n, n = P-1, "
             "A + B = C.")
    L.append("- Criterion (S53/T27):  C(P,b) is Kaprekar  <=>  q_P(b) ≡ 1 (mod P)")
    L.append("  <=>  b^(P-1) ≡ P + 1 (mod P^2).")
    L.append("- Analytic reason: A = C(C-1)/(b^n-1) = C(C-1)/(C·P) = (C-1)/P, integer "
             "iff C ≡ 1 (mod P).")
    L.append("")
    L.append("## Result of the direct verification")
    L.append(f"ALL {sum(r['nfr'] for r in rows)} full-reptend pairs (P,b) with P <= {LIMIT} "
             "passed:")
    L.append("- direct big-integer Kaprekar test == (q_P(b) ≡ 1 mod P): NO exceptions;")
    L.append("- independent q via b^(P-1) mod P^2: NO exceptions;")
    L.append("- Wieferich pairs q ≡ 0 (mod P) are NEVER Kaprekar: A = (C-1)/P is not "
             "an integer when C ≡ 0 (mod P).")
    L.append("")
    # explicit splittings for the found solutions
    L.append("## Explicit Kaprekar splittings for the found solutions (P <= %d)" % LIMIT)
    L.append("C^2 = A*b^n + B,  n = P-1,  A + B = C.  (long numbers truncated)")
    L.append("")
    L.append("| P | b | C | A | B |")
    L.append("|---|---|---|---|---|")

    def fmt(x):
        s = str(x)
        return s if len(s) <= 42 else s[:14] + "..." + s[-10:] + "  (%d digits)" % len(s)

    for r in sorted(rows, key=lambda r: r['b']):
        for P in r['kap']:
            C = (pow(r['b'], P - 1) - 1) // P
            N2 = C * C
            B = N2 % pow(r['b'], P - 1)
            A = N2 // pow(r['b'], P - 1)
            assert A + B == C, (P, r['b'])
            L.append(f"| {P} | {r['b']} | {fmt(C)} | {fmt(A)} | {fmt(B)} |")
    L.append("")
    L.append("## Table by base (P <= %d)" % LIMIT)
    L.append("| b | #FR | #Kaprekar | #Wieferich | sum(1/P) over FR | solutions P |")
    L.append("|---|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: -r['nkap']):
        plist = ", ".join(str(p) for p in r['kap']) if r['kap'] else "-"
        L.append(f"| {r['b']} | {r['nfr']} | **{r['nkap']}** | {len(r['wie'])} | "
                 f"{r['s_inv']:.3f} | {plist} |")
    L.append("")
    L.append(f"Reference values: ln ln {LIMIT} = {lnln_L:.4f};  "
             f"ln ln {EXT} = {lnln_E:.4f};")
    L.append("(Heuristic: #Kaprekar ~ sum over FR P of 1/P ~ Artin_fraction * ln ln X "
             "per base.)")
    L.append("")
    L.append("### Bases that give more solutions (sorted by #solutions)")
    for r in sorted(rows, key=lambda r: -r['nkap']):
        if r['nkap']:
            L.append(f"- base {r['b']}: {r['nkap']} solutions {r['kap']}")
    L.append("")
    L.append("### Base 10 uniqueness check")
    b10 = [r for r in rows if r['b'] == 10][0]
    L.append(f"base 10 solutions (P <= {LIMIT}): {b10['kap']}  -> "
             f"{'142857 UNIQUE' if b10['kap'] == [7] else 'NOT unique!'}")
    L.append("")
    L.append("### Wieferich full-reptend pairs (q ≡ 0 mod P), P <= %d" % LIMIT)
    for r in rows:
        if r['wie']:
            L.append(f"- b={r['b']}: {r['wie']}")
    if not any(r['wie'] for r in rows):
        L.append("- none")
    L.append("")
    L.append("### Notes on trivial P=2")
    L.append("P=2 is full reptend for odd b: C(2,b) = (b-1)/2 (single digit), Kaprekar "
             "iff b ≡ 3 (mod 4) (b = 3,7,11,15). These are trivial single-digit cases; "
             "the OEIS lists below show P >= 3 separately (A-style lists exclude P=2).")
    L.append("")
    L.append("## OEIS-candidate sequences (P <= %d, criterion q_P(b) ≡ 1 mod P)" % EXT)
    L.append("Format: primes P such that ord_P(b) = P-1 (full reptend) and "
             "((b^(P-1)-1)/P) ≡ 1 (mod P), i.e. b^(P-1) ≡ P+1 (mod P^2).")
    L.append("")
    for b in range(2, MAX_BASE + 1):
        lst = ext_kap[b]
        lst3 = [p for p in lst if p >= 3]
        L.append(f"### Base {b} (P <= {EXT}, {ext_nfr[b]} full-reptend primes)")
        if lst:
            L.append(f"Full list (incl. trivial P=2 if present): {', '.join(map(str, lst))}")
        L.append(f"P >= 3: {', '.join(map(str, lst3)) if lst3 else '(none)'}")
        L.append("")
    L.append("## Full-reptend-free variant (ALL primes with b^(P-1) ≡ P+1 mod P^2)")
    L.append("(superset without the ord_P(b)=P-1 condition; for b=2 this is exactly "
             "A125854)")
    L.append("")
    for b in range(2, MAX_BASE + 1):
        L.append(f"- b={b}: {', '.join(map(str, all_kap[b])) if all_kap[b] else '(none)'}")
    L.append("")
    # intersections across bases
    L.append("## Primes Kaprekar in SEVERAL bases (P <= %d)" % EXT)
    from collections import Counter
    cnt = Counter()
    for b in range(2, MAX_BASE + 1):
        for p in ext_kap[b]:
            if p >= 3:
                cnt[p] += 1
    multi = sorted(((p, n) for p, n in cnt.items() if n >= 2), key=lambda x: -x[1])
    L.append(f"P >= 3 shared by >= 2 bases: {len(multi)}")
    for p, n in multi:
        bs = [b for b in range(2, MAX_BASE + 1) if p in ext_kap[b]]
        L.append(f"- P={p}: bases {bs}")
    L.append("")
    # heuristic comparison
    L.append("## Heuristic check (~ln ln X per base)")
    L.append("| b | #solutions <= %d | #solutions <= %d | Artin-fraction*ln ln X (LIMIT) | sum_{FR P<=LIMIT} 1/P |" % (LIMIT, EXT))
    L.append("|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: r['b']):
        frac = r['nfr'] / len(primes)
        L.append(f"| {r['b']} | {r['nkap']} | {len(ext_kap[r['b']])} | "
                 f"{frac*lnln_L:.3f} | {r['s_inv']:.3f} |")
    L.append("")
    L.append("## Cross-check statement")
    L.append("For every checked pair the direct Kaprekar test and the criterion agree; "
             "therefore the 'Kaprekar <=> q_P(b) ≡ 1 (mod P)' criterion is CONFIRMED "
             "for all full reptend P <= %d, bases 2..%d." % (LIMIT, MAX_BASE))
    L.append("")

    out = os.path.join(HERE, "kaprekar_multibase_report.md")
    with open(out, "w") as f:
        f.write("\n".join(L))
    print(f"\nReport written: {out}")
    print(f"Total time: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
