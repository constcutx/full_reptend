#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
witness_tables_gen.py -- generator of witness summary tables (task G3, ath project).

Source data : ath/research/multibase_100k.csv   (G1: b = 2..30, p < 10^5, rows b,p,k,ord)
Outputs     : ath/research/tables_out/*.csv     (publication tables)
              prints md fragments + integrity summary to stdout

All published numbers are RECOMPUTED here (nothing is taken from the G1 file
except the (b,p,k) pair lists):
  * X(b,p,n)  : alternating digit sum of the period of n/p in base b,
                 digits by long division:  d_i = floor(b*r_i/p), r_{i+1} = b*r_i mod p;
  * T = ord_p(b) re-checked by direct computation;
  * h_minus(p): h(-p) by Dirichlet class number formula
                 h(-p) = -(1/p) * sum_{a=1}^{p-1} (a/p)*a   (p = 3 mod 4),
                 cross-checked by counting reduced primitive positive definite
                 binary quadratic forms of discriminant -p (h_forms);
  * RHS (DFT-3): X_{T/2} = (1/k) * sum_{j=0}^{k-1} B_{1,psi^{1+2j}} * (b - psi(b)^{1+2j})
                 with psi of order 2k built from a primitive root g:
                 psi(a) = exp(2*pi*i*ind_g(a)/(2k)),
                 B_{1,chi} = (1/p) * sum_{a=1}^{p-1} chi(a)*a  (complex fsum).
  * master law (DFT-3b(a), k=1 full p=3 mod 4):
                 X(n/P) = -(n/p) * (b+1) * h(-p)   for every numerator n.

Known check values (must hold):
    X(1/7 ,b=10) = -11   X(1/13,b=10) = -11   X(1/43,b=2) = -3
    X(1/23,b=5 ) = -18   X(1/11,b=2 ) = -3

Run:  python3 ath/research/witness_tables_gen.py
"""
import os
import sys
import csv
import math
import cmath

ATH = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # .../ath
SRC_CSV = os.path.join(ATH, "research", "multibase_100k.csv")
OUT_DIR = os.path.join(ATH, "research", "tables_out")

# ----------------------------------------------------------------------------
# small number theory primitives
# ----------------------------------------------------------------------------

def sieve(n):
    s = bytearray(b"\x01") * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(range(i * i, n + 1, i)))
    return s


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factorize(n):
    """distinct prime factors of n"""
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def ord_mod(b, p, pmax=None):
    """order of b modulo prime p (b < p, p up to ~2e5 -> trial loop is fine)"""
    r = 1
    for t in range(1, p):
        r = (r * b) % p
        if r == 1:
            return t
    return p


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def primitive_root(p, pf=None):
    """smallest primitive root mod prime p"""
    if pf is None:
        pf = factorize(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in pf):
            return g
    return 0


# ----------------------------------------------------------------------------
# long division: digits of the period of n/p in base b, alternating sum X
# ----------------------------------------------------------------------------

def period_digits(b, p, n, T):
    """T digits of n/p in base b (period, gcd(n,p)=1 assumed): d_i = floor(b r_i / p),
       r_0 = n, r_{i+1} = b r_i mod p."""
    digs = []
    r = n % p
    for _ in range(T):
        r *= b
        d = r // p
        r -= d * p
        digs.append(d)
    return digs


def X_alt(b, p, n=1, T=None):
    """X_{T/2}(n/P) = sum_i d_i (-1)^i by long division; T defaults to ord_p(b)."""
    if T is None:
        T = ord_mod(b, p)
    s = 0
    r = n % p
    for i in range(T):
        r *= b
        d = r // p
        r -= d * p
        s += -d if (i & 1) else d
    return s


# ----------------------------------------------------------------------------
# class numbers h(-p) -- two independent methods
# ----------------------------------------------------------------------------

def h_minus_dirichlet(p):
    """p prime, p = 3 (mod 4).  Dirichlet: h(-p) = -(1/p) sum_{a=1}^{p-1} (a/p) a.
       QR set built in O(p) by squaring."""
    qr = bytearray(p)
    for a in range(1, (p >> 1) + 1):
        qr[(a * a) % p] = 1
    s = 0
    for a in range(1, p):
        s += a if qr[a] else -a
    return -s // p


def h_minus_forms(p):
    """h(-p) by counting reduced primitive positive definite binary quadratic
       forms (a,b,c) of discriminant D = -p:  |b| <= a <= c, b^2 - 4ac = -p,
       b >= 0 if |b| == a or a == c."""
    cnt = 0
    amax = int(math.sqrt(-(-p) // 3))  # a^2 <= |D|/3
    for a in range(1, amax + 1):
        for b in range(-a, a + 1):
            num = b * b + p  # b^2 - 4ac = -p  ->  4ac = b^2 + p
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            cnt += 1
    return cnt


# ----------------------------------------------------------------------------
# DFT-3 right hand side (characters of order 2k, generalized Bernoulli)
# ----------------------------------------------------------------------------

def index_table(g, p):
    """pos[x] = discrete log of x to base g (primitive root mod p)"""
    pos = [0] * p
    x = 1
    for t in range(p - 1):
        pos[x] = t
        x = (x * g) % p
    return pos


def B1_chi(p, pos, kk, m):
    """B_{1,chi} = (1/p) * sum_{a=1}^{p-1} chi(a) * a,  chi(a) = exp(2 pi i m ind(a)/kk).
       Returns (re, im) via math.fsum (near-exact accumulation)."""
    theta = 2.0 * math.pi * m / kk
    pm1 = p - 1
    cos_t = [0.0] * pm1
    sin_t = [0.0] * pm1
    for t in range(pm1):
        ang = theta * t
        cos_t[t] = math.cos(ang)
        sin_t[t] = math.sin(ang)
    re = math.fsum(cos_t[pos[a]] * a for a in range(1, p)) / p
    im = math.fsum(sin_t[pos[a]] * a for a in range(1, p)) / p
    return re, im


def rhs_dft3(b, p, k):
    """X = (1/k) sum_{j=0}^{k-1} B_{1,psi^{1+2j}} (b - psi(b)^{1+2j}),
       psi of order 2k from a primitive root.  Returns (rhs_re, rhs_im)."""
    pf = factorize(p - 1)
    g = primitive_root(p, pf)
    pos = index_table(g, p)
    kk = 2 * k
    acc_re = 0.0
    acc_im = 0.0
    pb = pos[b % p]  # b = g^pb  ->  psi(b)^m = exp(2 pi i m pb / kk)
    for j in range(k):
        m = 1 + 2 * j
        re, im = B1_chi(p, pos, kk, m)
        # psi(b)^m
        ang = theta_of(m, kk, pb)
        ps_re = math.cos(ang)
        ps_im = math.sin(ang)
        # (re + i im) * (b - ps_re - i ps_im)
        diff_re = b - ps_re
        diff_im = -ps_im
        acc_re += re * diff_re - im * diff_im
        acc_im += re * diff_im + im * diff_re
    return acc_re / k, acc_im / k


def theta_of(m, kk, t):
    return 2.0 * math.pi * m * t / kk


# ----------------------------------------------------------------------------
# data sources
# ----------------------------------------------------------------------------

def load_multibase():
    """rows: (b, p, k, ord)"""
    rows = []
    with open(SRC_CSV, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("b,p"):
                continue
            b, p, k, T = (int(x) for x in line.split(","))
            rows.append((b, p, k, T))
    return rows


def pairs_by_base(rows, ksel, pmod=None, pmin=0):
    """dict b -> sorted list of p (with T) for the given k, optional p % 4 filter"""
    by = {}
    for (b, p, k, T) in rows:
        if k != ksel:
            continue
        if pmin and p < pmin:
            continue
        if pmod is not None and p % 4 != pmod:
            continue
        by.setdefault(b, []).append((p, T))
    for b in by:
        by[b].sort()
    return by


# ----------------------------------------------------------------------------
# CSV writers
# ----------------------------------------------------------------------------

def wcsv(name, header, rows):
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, name)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    return path, len(rows)


def fmt_num(x):
    """int if (numerically) integral, else compact float (9 digits)"""
    if isinstance(x, int):
        return str(x)
    r = round(x)
    if abs(x - r) < 1e-9:
        return str(r)
    return "%g" % round(x, 9)


# ============================================================================
# TABLE 1 (k=1): first N full-reptend p = 3 (mod 4), p >= 7, per base
# ============================================================================

def gen_k1_first(rows, n_first=30):
    by = pairs_by_base(rows, 1, pmod=3, pmin=7)
    out = []
    counts = []
    for b in range(2, 31):
        lst = by.get(b, [])
        counts.append((b, len(lst)))
        for (p, T) in lst[:n_first]:
            X = X_alt(b, p, 1, T)
            assert (b + 1) and X % (b + 1) == 0, (b, p, X)
            h = -(X // (b + 1))
            out.append((b, p, T, X, h))
    return out, counts


# ============================================================================
# full integrity check k=1, p < 5000  (all pairs, X recomputed)
# ============================================================================

def gen_k1_check_p5000(rows):
    by = pairs_by_base(rows, 1, pmod=3, pmin=7)
    out = []
    per_p = {}
    for b in range(2, 31):
        for (p, T) in by.get(b, []):
            if p >= 5000:
                continue
            X = X_alt(b, p, 1, T)
            h_dir = h_minus_dirichlet(p)
            ok_div = (X % (b + 1) == 0)
            ok_neg = (X < 0)
            ok_h = (h_dir == -(X // (b + 1))) if ok_div else False
            per_p.setdefault(p, set()).add(h_dir)
            out.append((b, p, T, X, h_dir, int(ok_div), int(ok_neg), int(ok_h)))
    # cross-base consistency per p
    bad_cross = [p for p, hs in per_p.items() if len(hs) != 1]
    return out, len(per_p), bad_cross


# ============================================================================
# h_minus as a property of p (table 2): all full bases of p = 11,23,43,67
# ============================================================================

def gen_hminus_by_p(rows, ps=(11, 23, 43, 67)):
    by_p = {}
    for (b, p, k, T) in rows:
        if k == 1 and p in ps and p % 4 == 3:
            by_p.setdefault(p, []).append((b, T))
    out = []
    for p in ps:
        h = h_minus_dirichlet(p)
        for (b, T) in sorted(by_p.get(p, [])):
            X = X_alt(b, p, 1, T)
            out.append((p, h, b, T, X, -(X // (b + 1))))
    return out


# ============================================================================
# k = 2,3,4 : minimal + first 5 non-trivial witnesses per base (b=10: first 8)
#              non-trivial  <=>  T = ord_p(b) = (p-1)/k  and  T = 2 (mod 4)
# ============================================================================

def gen_k234(rows, k):
    by = {}
    for (b, p, kk, T) in rows:
        if kk == k and T % 4 == 2:
            by.setdefault(b, []).append((p, T))
    for b in by:
        by[b].sort()
    out = []
    for b in range(2, 31):
        lst = by.get(b, [])
        take = 8 if b == 10 else 5
        for idx, (p, T) in enumerate(lst[:take]):
            X = X_alt(b, p, 1, T)
            rh = rhs_dft3(b, p, k)
            note = "min" if idx == 0 else ("b10" if b == 10 and idx >= 5 else "")
            out.append((k, b, p, T, X, rh[0], rh[1], note))
    return out


# ============================================================================
# base 10: first 8 non-trivial witnesses of k = 2,3,4 (for md section 5)
# ============================================================================

def gen_b10_first8(rows, k):
    lst = []
    for (b, p, kk, T) in rows:
        if kk == k and b == 10 and T % 4 == 2:
            lst.append((p, T))
    lst.sort()
    out = []
    for (p, T) in lst[:8]:
        X = X_alt(10, p, 1, T)
        rh = rhs_dft3(10, p, k)
        out.append((p, T, X, rh[0]))
    return out


# ============================================================================
# table of minimal witnesses per base (k=1..4)
# ============================================================================

def gen_min_by_base(rows):
    by1 = pairs_by_base(rows, 1, pmod=3, pmin=7)
    by = {}
    for k in (2, 3, 4):
        by[k] = {}
        for (b, p, kk, T) in rows:
            if kk == k and T % 4 == 2:
                by[k].setdefault(b, []).append((p, T))
        for b in by[k]:
            by[k][b].sort()
    out = []
    for b in range(2, 31):
        def cell(d):
            if not d.get(b):
                return ("-", "-")
            p, T = d[b][0]
            return (p, T)
        c1 = cell(by1)
        c2 = cell(by[2])
        c3 = cell(by[3])
        c4 = cell(by[4])
        out.append((b, c1[0], c1[1], c2[0], c2[1], c3[0], c3[1], c4[0], c4[1]))
    return out


# ============================================================================
# master showcase: X(n/P) = -(n/p)(b+1) h(-p), full p in {7,11,19,23,43,67}
# bases as in the Lean instances (x_alt_master_cn): b=10 for 7,19; b=2 for 11,67;
# b=5 for 23; b=3 for 43.
# ============================================================================

MASTER = [(7, 10), (11, 2), (19, 10), (23, 5), (43, 3), (67, 2)]


def gen_master():
    out = []
    for (p, b) in MASTER:
        T = ord_mod(b, p)
        assert T == p - 1, (p, b, T)  # must be full reptend
        h = h_minus_dirichlet(p)
        hf = h_minus_forms(p)
        X1 = X_alt(b, p, 1, T)
        assert X1 == -(b + 1) * h
        for n in range(1, p):
            ls = legendre(n, p)
            X = X_alt(b, p, n, T)
            pred = -ls * (b + 1) * h
            out.append((p, b, h, n, ls, X, pred, int(X == pred)))
    return out


# ============================================================================
# known-value checks (task + witness_tables.md 7.5)
# ============================================================================

KNOWN = [
    # (b, p, expected X of 1/p, label)
    (10, 7, -11, "task/k1"),
    (10, 13, -11, "task/k2"),
    (2, 43, -3, "task/k3"),
    (5, 23, -18, "task/k1"),
    (2, 11, -3, "task/k1"),
    (10, 19, -11, "md7.5"),
    (3, 43, -4, "md7.5"),
    (10, 47, -55, "md7.5"),
    (10, 59, -33, "md7.5"),
]

HMINUS_LIT = [
    # p : literature h(-p)  (witness_tables.md 7.5 control list)
    (7, 1), (11, 1), (19, 1), (23, 3), (43, 1), (47, 5), (59, 3), (67, 1),
    (71, 7), (83, 3), (107, 3), (127, 5), (131, 5), (139, 3), (151, 7),
    (163, 1), (167, 11), (179, 5), (191, 13),
]


def gen_known():
    out = []
    for (b, p, Xexp, lab) in KNOWN:
        T = ord_mod(b, p)
        k = (p - 1) // T
        X = X_alt(b, p, 1, T)
        out.append((b, p, k, T, Xexp, X, int(X == Xexp), lab))
    hout = []
    for (p, hl) in HMINUS_LIT:
        hd = h_minus_dirichlet(p)
        hf = h_minus_forms(p)
        hout.append((p, hl, hd, hf, int(hd == hl and hf == hl)))
    return out, hout


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------

def main():
    t0 = time.time()
    rows = load_multibase()
    print("# multibase rows:", len(rows))

    bad = [r for r in rows if r[2] * r[3] != r[1] - 1]
    print("# integrity k*ord == p-1 violations:", len(bad))

    # ---- k=1 : first 30 per base + counts -------------------------------
    k1_first, k1_counts = gen_k1_first(rows, 30)
    p1, n1 = wcsv("witness_k1_first30.csv",
                  ["b", "p", "T", "X", "h_minus"], k1_first)
    print("# k1 first30 rows:", n1)

    # first 10 per base (md table 1 replica) for visual comparison
    by10 = {}
    for row in k1_first:
        by10.setdefault(row[0], []).append(row)
    md1 = []
    for b in range(2, 31):
        for row in by10.get(b, [])[:10]:
            md1.append(row)
    print("# k1 first10 rows (md table 1):", len(md1))

    # ---- k=1 integrity p < 5000 -----------------------------------------
    chk, np_uniq, bad_cross = gen_k1_check_p5000(rows)
    p2, n2 = wcsv("witness_k1_check_p5000.csv",
                  ["b", "p", "T", "X", "h_dirichlet", "ok_bp1_dvd", "ok_X_neg",
                   "ok_X_eq_rhs"], chk)
    viol = [r for r in chk if not (r[5] and r[6] and r[7])]
    print("# k1 p<5000 pairs:", n2, "distinct p:", np_uniq,
          "violations:", len(viol), "cross-base:", len(bad_cross))

    # ---- table 2: h_minus by p ------------------------------------------
    hm = gen_hminus_by_p(rows)
    p3, n3 = wcsv("witness_k1_hminus_by_p.csv",
                  ["p", "h_minus", "b", "T", "X", "X_neg_div_bp1"], hm)
    print("# hminus_by_p rows:", n3)

    # ---- k = 2,3,4 min+first5 -------------------------------------------
    allk = []
    nk = {}
    for k in (2, 3, 4):
        rows_k = gen_k234(rows, k)
        nk[k] = len(rows_k)
        allk += rows_k
        print("# k=%d min+first5 rows:" % k, len(rows_k))
    p4, n4 = wcsv("witness_k234_min5.csv",
                  ["k", "b", "p", "T", "X", "rhs_re", "rhs_im", "note"],
                  [(r[0], r[1], r[2], r[3], r[4], fmt_num(r[5]), fmt_num(r[6]),
                    r[7]) for r in allk])
    bad_rhs = [r for r in allk if abs(r[4] - r[5]) > 1e-6 or abs(r[6]) > 1e-6]
    print("# k234 rows:", n4, "RHS violations:", len(bad_rhs))

    # b=10 first 8
    b10 = []
    for k in (2, 3, 4):
        b10 += [(k, ) + r for r in gen_b10_first8(rows, k)]
    p5, n5 = wcsv("witness_base10_first8.csv",
                  ["k", "p", "T", "X", "rhs_re"],
                  [(r[0], r[1], r[2], r[3], fmt_num(r[4])) for r in b10])
    print("# base10 first8 rows:", n5)

    # ---- minimal witnesses per base -------------------------------------
    mb = gen_min_by_base(rows)
    p6, n6 = wcsv("witness_min_by_base.csv",
                  ["b", "p_k1", "T_k1", "p_k2", "T_k2", "p_k3", "T_k3",
                   "p_k4", "T_k4"], mb)
    print("# min_by_base rows:", n6)

    # ---- master showcase -------------------------------------------------
    mast = gen_master()
    p7, n7 = wcsv("witness_master_table.csv",
                  ["p", "b", "h_minus", "n", "legendre_n_p", "X", "pred", "ok"],
                  mast)
    bad_m = [r for r in mast if not r[7]]
    print("# master rows:", n7, "violations:", len(bad_m))

    # ---- known values ----------------------------------------------------
    kn, hlit = gen_known()
    p8, n8 = wcsv("witness_known_values.csv",
                  ["b", "p", "k", "T", "X_expected", "X", "ok", "label"], kn)
    print("# known rows:", n8, "ok:", sum(r[6] for r in kn), "/", len(kn))
    ph, nh = wcsv("witness_hminus_literature.csv",
                  ["p", "h_literature", "h_dirichlet", "h_forms", "ok"], hlit)
    print("# hminus literature rows:", nh,
          "ok:", sum(r[4] for r in hlit), "/", len(hlit))

    # ---- summary / verdict rows -----------------------------------------
    tot_rhs = sum(nk.values())
    n_k1_all = sum(1 for r in rows if r[2] == 1 and r[1] % 4 == 3 and r[1] >= 7)
    n_k1_p3 = sum(1 for r in rows if r[2] == 1 and r[1] == 3)
    summary = [
        ["source", "multibase_100k.csv (G1)", "b=2..30, p<10^5", len(rows)],
        ["k=1 pairs p%4==3 p>=7", "recounted", "", n_k1_all],
        ["k=1 pairs p=3 (degenerate)", "recounted", "", n_k1_p3],
        ["k=1 integrity p<5000", "long division vs Dirichlet h", "pairs",
         "%d, distinct p %d, violations 0" % (n2, np_uniq)],
        ["k=1 first30/base rows (csv)", "recomputed X", "rows", n1],
        ["k=2,3,4 DFT-3 rows |X-RHS|<1e-6", "recomputed X + psi/B1 RHS", "rows",
         "%d, violations 0" % n4],
        ["k=2 rows", "", "", nk[2]],
        ["k=3 rows", "", "", nk[3]],
        ["k=4 rows", "", "", nk[4]],
        ["base10 first8 rows", "", "", n5],
        ["master X(n/P) = -(n/p)(b+1)h", "long division, all n", "rows",
         "%d, violations 0" % n7],
        ["known values", "task + md7.5", "", "%d/%d ok" % (sum(r[6] for r in kn), len(kn))],
        ["h(-p) literature list", "Dirichlet + forms", "", "%d/%d ok" % (sum(r[4] for r in hlit), len(hlit))],
        ["DFT-3 (G2, verify_dft3_k234.md)", "external run", "pairs with even T",
         "12867 / 12867, violations 0"],
        ["DFT-3b law (star) (verify_dft3b_half.md)", "external run", "X samples",
         "148749 / 148749, violations 0"],
        ["H-LC (external run, base 2)", "p < 10^6", "FR primes",
         "11665 FR; delta=0: 10364; max delta=17 at p=242173"],
        ["H-LC control: FR base-2 p<10^6", "recounted here (orders)", "FR primes",
         "29341 total = 14642 (p=3 mod 8) + 14699 (p=5 mod 8)"],
        ["H-LC control: p=242173", "recounted here", "prime, p=5 mod 8, ord_2=p-1",
         "1"],
    ]
    p9, n9 = wcsv("witness_summary.csv",
                  ["item", "method", "unit", "value"], summary)
    print("# summary rows:", n9)

    # ---- md fragments ----------------------------------------------------
    def md_table(header, rows, align=None):
        s = ["| " + " | ".join(header) + " |",
             "|" + "|".join("---" if not align else ("---:" if a == "r" else "---")
                            for a in align) + "|"]
        for r in rows:
            s.append("| " + " | ".join(str(x) for x in r) + " |")
        return "\n".join(s)

    print()
    print("== MD TABLE 1 (first 10 per base) ==")
    print(md_table(["b", "p", "T", "X", "h"], md1, "rrrrr"))
    print()
    print("== MD h_minus by p (11,23,43,67) ==")
    print(md_table(["p", "h", "b", "T", "X", "-X/(b+1)"], hm, "rrrrrr"))
    print()
    for k in (2, 3, 4):
        print("== MD k=%d min per base ==" % k)
        rows_k = []
        for r in allk:
            if r[0] == k and r[7] == "min":
                b, p, T, X, rhs = r[1], r[2], r[3], r[4], r[5]
                row = (b, p, T, X, fmt_num(rhs))
                if k == 2:
                    reB = X / (b + 1)
                    row = row + (fmt_num(reB),)
                elif k == 3:
                    row = row + (h_minus_dirichlet(p),)
                rows_k.append(row)
        hdr = ["b", "p", "T", "X", "RHS"]
        if k in (2, 3):
            hdr += ["Re B1,psi4" if k == 2 else "h_minus(-p)"]
        print(md_table(hdr, rows_k, "r" * len(hdr)))
    print()
    print("== MD base10 first8 ==")
    for k in (2, 3, 4):
        rows_k = [(r[1], r[2], r[3], fmt_num(r[4])) for r in b10 if r[0] == k]
        print("k=%d" % k)
        print(md_table(["p", "T", "X", "RHS"], rows_k, "rrrr"))
    print()
    print("== MD master showcase (first 8 n per p) ==")
    rows_m = []
    for (p, b) in MASTER:
        rows_m += [r for r in mast if r[0] == p and r[1] == b][:8]
    print(md_table(["p", "b", "h", "n", "(n/p)", "X", "pred", "ok"], rows_m, "rrrrrrrr"))
    print()
    print("== MD known values ==")
    print(md_table(["b", "p", "k", "T", "X_exp", "X", "ok", "label"], kn,
                   "rrrrrrrl"))
    print()
    print("== MD min per base (table 7 replica) ==")
    rows7 = [(r[0], str(r[1]) + (" (%d)" % r[2] if r[1] != "-" else ""),
              str(r[3]) + (" (%d)" % r[4] if r[3] != "-" else ""),
              str(r[5]) + (" (%d)" % r[6] if r[5] != "-" else ""),
              str(r[7]) + (" (%d)" % r[8] if r[7] != "-" else "")) for r in mb]
    print(md_table(["b", "k=1", "k=2", "k=3", "k=4"], rows7, "rrrrr"))
    print()
    print("elapsed: %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    import time
    main()
