#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
girstmair_variance_check.py
===========================

EXACT (rational / Gaussian-rational / integer) numerical verification of the
main theorems of three Girstmair papers (HTML sources in ath/docs/papers/):

[A] 2601.08416  "On the variance of the digits of 1/p"
    sigma^2 = (1/q) sum_j (c_j - m)^2,   m = (1/q) sum_j c_j,  q = ord_p(b)
    (3)   q = p-1 (b primitive root):
          sigma^2 = 2*b*s(p,b)/(p-1) + (b-1)*(b*p-3*b+p+3)/(12*(p-1)),
          s(p,b) = sum_{k=1}^{b-1} ((k/b))((pk/b))   (Dedekind sum)
    Thm 1 (p = 3 mod 4, ord_p(b) = (p-1)/2):
          sigma^2 = T(b,p) - (b-1)^2/(p-1)^2 * h(-p)^2,     T(b,p) := RHS of (3)
    Thm 2 (p = 1 mod 4, ord_p(b) = (p-1)/2):
          sigma^2 = T(b,p) + 2b/(p-1) sum_{d|b} chi(d)/phi(d) *
                    sum_{psi in X_d^-} conj(psi)(p) * B_{chi psi} * B_{conj psi}
          B_psi = (1/b) sum_{k=1}^{b-1} psi(k) k,
          B_{chi psi} = (1/(pb)) sum_{k=1}^{pb-1} chi(k) psi(k) k,
          chi = Legendre symbol mod p, X_d^- = odd characters mod d;
          imprimitive psi reduced to the primitive conductor via (5):
          B_psi = prod_{l|d} (1 - psi'(l)) B_{psi'} (l prime).
    Cor 1 (b=10, p = 1 mod 4, ord_p(10)=(p-1)/2):
          p = eps mod 10:  sigma^2 = T(10,p) + eps*6/(p-1)*Re(B_{chi psi5}(-3+i))
          p = 3 eps mod 10: sigma^2 = T(10,p) + eps*2/(p-1)*Re(B_{chi psi5}(7+i))

[B] 2606.04512  "Digit frequencies and class numbers"  (m = (p-1)/2 = ord_p(b))
    (2)   c_j = k  <=>  (b^{j-1})_p in (kp/b,(k+1)p/b)
    (4)   n_{b,k} = ( N_k + delta_{b,k} ) / 2,
          N_k = #(Z cap (kp/b,(k+1)p/b))
    (5)   delta_{b,k} = gamma_{b,k+1} - gamma_{b,k}
    (6)   gamma_{b,k} = gamma_{b/d, k/d},  d = gcd(b,k)
    (7)   gamma_{b,k} = -B_chi + chi(b)/phi(b) *
          sum_{psi in X_b} conj(psi)(-kp) B_{chi psi}        ((b,k)=1)
          B_chi = (1/p) sum_{j=1}^{p-1} j chi(j),
          B_{chi psi} = (1/(bp)) sum_{j=1}^{bp-1} j chi(j) psi(j)

[C] 2510.07873v4  "On the decimal digits of 1/p"
    Thm 1 (p = 3 mod 4, p>3, ord_p(10)=(p-1)/2, period (a_1..a_{(p-1)/2})):
          n_k = 1/2 ( floor((k+1)p/10) - floor(kp/10) + delta_k ),
          n_{9-k} = n_k - delta_k,   k=0..4,
          p = 3 mod 8: delta_0=0, delta_1=delta_4=3h1/2-h2/4,
                       delta_2=-delta_1, delta_3=3h1/2+h2/4
          p = 7 mod 8: delta_0=h1-h2/2, delta_1=h2/4, delta_2=3h2/4,
                       delta_3=delta_4=-delta_1
          h1 = h(Q(sqrt(-p))), h2 = h(Q(sqrt(-5p)))
          (the mean identity: sum a_j = 9(p-1)/4 + 9h1/2 is also checked)
    Thm 2 (p = 3 mod 4, 10 a primitive root; n_k / n_k^* = frequencies of
          digit k at odd / even positions j of the period, j=1..p-1):
          same shape of formula with delta from (12)/(13):
          p = 3 mod 8: delta_0=h1, delta_1=-h2/4, delta_2=delta_3=-delta_1,
                       delta_4=2h1-h2/4
          p = 7 mod 8: delta_0=h1-h2/2, delta_1=h1/2+h2/4,
                       delta_2=-h1/2+3h2/4, delta_3=h1/2-h2/4, delta_4=-delta_1

Everything below is computed in EXACT arithmetic (Fraction, plus a tiny
Gaussian-rational class), so a mismatch is a genuine counterexample, not a
rounding artefact.

Usage:  python3 girstmair_variance_check.py [Nmax] [freq_Nmax]
        (defaults: Nmax = 30000 for variance checks,
                   freq_Nmax = Nmax for class-number frequency checks)
"""

import sys
import time
from math import gcd
from fractions import Fraction as F

try:
    import numpy as np
except Exception:                                    # pragma: no cover
    np = None

T0 = time.time()
OUT = []


def log(msg):
    print("[%7.2fs] %s" % (time.time() - T0, msg), flush=True)
    OUT.append(msg)


# --------------------------------------------------------------------------
# Gaussian rationals
# --------------------------------------------------------------------------
class G(object):
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = F(re)
        self.im = F(im)

    def __add__(self, o):
        return G(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return G(self.re - o.re, self.im - o.im)

    def __neg__(self):
        return G(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, G):
            return G(self.re * o.re - self.im * o.im,
                     self.re * o.im + self.im * o.re)
        f = F(o)
        return G(self.re * f, self.im * f)

    __rmul__ = __mul__

    def conj(self):
        return G(self.re, -self.im)

    def __pow__(self, n):
        r = G(1)
        for _ in range(n):
            r = r * self
        return r

    def __eq__(self, o):
        return self.re == o.re and self.im == o.im

    def __ne__(self, o):
        return not self.__eq__(o)

    def __repr__(self):
        return "(%s) + (%s)*i" % (self.re, self.im)


def gsum(it):
    s = G(0)
    for x in it:
        s = s + x
    return s


# --------------------------------------------------------------------------
# number theoretic helpers
# --------------------------------------------------------------------------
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


def primes_upto(n, spf):
    return [k for k in range(2, n + 1) if spf[k] == k]


def mult_order(a, p, spf):
    """order of a mod p (p prime, p does not divide a)"""
    o = p - 1
    x = o
    while x > 1:
        q = spf[x]
        while x % q == 0:
            x //= q
        while o % q == 0 and pow(a, o // q, p) == 1:
            o //= q
    return o


def period_digits(p, q, b=10):
    """(c_1..c_q): period of 1/p in base b (length q = ord_p(b))"""
    digs = []
    r = 1
    for _ in range(q):
        r *= b
        c = r // p
        r -= c * p
        digs.append(c)
    return digs


def period_digits_m(p, m, q, b=10):
    """(c_1..c_q): period of m/p in base b (length q = ord_p(b))"""
    digs = []
    r = m % p
    for _ in range(q):
        r *= b
        c = r // p
        r -= c * p
        digs.append(c)
    return digs


def smallest_nonresidue(p):
    m = 2
    while legendre(m, p) != -1:
        m += 1
    return m


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def qr_array(p):
    """bytearray of quadratic residues mod p"""
    if np is not None:
        qr = np.zeros(p, dtype=bool)
        k = np.arange(1, (p - 1) // 2 + 1, dtype=np.int64)
        qr[(k * k) % p] = True
        return qr
    qr = bytearray(p)
    for k in range(1, (p - 1) // 2 + 1):
        qr[(k * k) % p] = 1
    return qr


def h_minus_p(p):
    """h(-p) for p = 3 mod 4 (fundamental, D=-p=1 mod 4):
       h(-p) = -(1/p) sum_{a=1}^{p-1} a (a/p)"""
    qr = qr_array(p)
    if np is not None:
        a = np.arange(1, p, dtype=np.int64)
        chi = np.where(qr[a], 1, -1)
        s = int((a * chi).sum())
    else:
        s = 0
        for a in range(1, p):
            s += a * (1 if qr[a] else -1)
    assert s % p == 0, ("h(-p) not integral", p, s)
    return (-s) // p


def h_minus_5p(p):
    """h(-5p) for p = 3 mod 4 (D = -5p = 1 mod 4 fundamental), p != 5.
       chi_D(a) = chi_D(2)^v * (u/5) * (u/p) for a = 2^v u, u odd,
       chi_D(2) = +1 if p = 3 mod 8 else -1;
       h(D) = -(1/|D|) sum_{a=1}^{|D|-1} a chi_D(a)"""
    Dabs = 5 * p
    eps2 = 1 if p % 8 == 3 else -1
    if np is not None:
        qr = qr_array(p)
        total = 0
        v = 0
        while (1 << v) < Dabs:
            upper = (Dabs - 1) >> v
            u = np.arange(1, upper + 1, 2, dtype=np.int64)
            if u.size:
                c5 = np.where(u % 5 == 0, 0,
                              np.where((u % 5 == 1) | (u % 5 == 4), 1, -1))
                up = u % p
                cp = np.where(up == 0, 0, np.where(qr[up], 1, -1))
                s = int((u * c5 * cp).sum())
                total += (eps2 ** v) * (1 << v) * s
            v += 1
    else:
        qr = qr_array(p)
        total = 0
        v = 0
        while (1 << v) < Dabs:
            upper = (Dabs - 1) >> v
            s = 0
            for u in range(1, upper + 1, 2):
                c5 = 0 if u % 5 == 0 else (1 if u % 5 in (1, 4) else -1)
                if c5:
                    up = u % p
                    cp = 0 if up == 0 else (1 if qr[up] else -1)
                    s += u * c5 * cp
            total += (eps2 ** v) * (1 << v) * s
            v += 1
    assert total % Dabs == 0, ("h(-5p) not integral", p, total)
    return (-total) // Dabs


def class_number_forms(D):
    """h(D) for fundamental D<0 by counting reduced primitive forms
       (used only for validation / examples)"""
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


# --------------------------------------------------------------------------
# Dedekind sum and T(b,p)  (formula (3) of [A])
# --------------------------------------------------------------------------
def saw(x):
    """((x)) = x - floor(x) - 1/2 if x not integer, else 0  (x Fraction)"""
    if x.denominator == 1:
        return F(0)
    fl = x.numerator // x.denominator
    return x - fl - F(1, 2)


def dedekind_sum(p, b):
    s = F(0)
    for k in range(1, b):
        s += saw(F(k, b)) * saw(F(p * k, b))
    return s


def T_bp(p, b):
    s = dedekind_sum(p, b)
    return F(2 * b) * s / (p - 1) + F((b - 1) * (b * p - 3 * b + p + 3),
                                      12 * (p - 1))


# --------------------------------------------------------------------------
# Dirichlet characters mod 2, 5, 10 and generalized Bernoulli numbers B_{1,chi}
# --------------------------------------------------------------------------
PSI5 = {1: G(1), 2: G(0, 1), 3: G(0, -1), 4: G(-1)}      # psi5(2) = i
PSI5c = {k: v.conj() for k, v in PSI5.items()}           # conjugate char
E10 = {1: 0, 3: 1, 9: 2, 7: 3}                           # 3^e = k mod 10


def psi5(k):
    k %= 5
    return PSI5[k] if k else G(0)


def psi5c(k):
    return psi5(k).conj()


def char_b(b, idx, k):
    """idx-th Dirichlet character mod b (b in {2,5,10}); 0 unless gcd(k,b)=1"""
    k %= b
    if b == 2:
        return G(1) if k == 1 else G(0)
    if b == 5:
        if k == 0:
            return G(0)
        return G(0, 1) ** (idx * E5[k])
    if b == 10:
        if k not in E10:
            return G(0)
        return G(0, 1) ** (idx * E10[k])
    raise ValueError(b)


E5 = {1: 0, 2: 1, 3: 3, 4: 2}          # 2^e = k mod 5
PHI = {2: 1, 5: 4, 10: 4}


def B_chi(p, qr=None):
    """B_{1,chi} = (1/p) sum_{j=1}^{p-1} j*chi(j), chi Legendre mod p"""
    s = F(0)
    for j in range(1, p):
        s += F(j * legendre(j, p))
    return s / p


def B_chi_psi(p, b, idx, qr=None):
    """B_{chi psi} = (1/(pb)) sum_{j=1}^{pb-1} j*chi(j)*psi(j)  (Gaussian)"""
    if qr is None:
        qr = qr_array(p)
    s = G(0)
    for j in range(1, p * b):
        u = j % p
        if u == 0:
            continue
        ch = 1 if qr[u] else -1
        v = char_b(b, idx, j)
        if v.re or v.im:
            s = s + v * (ch * j)
    return s * F(1, p * b)


def B5_crt(p, qr):
    """B_{chi psi5} = (1/(5p)) sum_{j=1}^{5p-1} j chi(j) psi5(j)
       computed via CRT factorization (exact, fast):
       j <-> (u mod p, v mod 5), j = u + p*t,  t = (v-u)*p^{-1} mod 5.
       sum_v psi5(v) = 0  =>  B = (1/5) sum_{s=0..4} S[s] T[s],
       S[s] = sum_{v=1..4} psi5(v) t(s,v),  T[s] = sum_{u=s mod 5} chi(u)."""
    c = pow(p % 5, -1, 5)
    S = []
    for s in range(5):
        acc = G(0)
        for v in range(1, 5):
            t = (c * (v - s)) % 5
            acc = acc + PSI5[v] * t
        S.append(acc)
    if np is not None:
        a = np.arange(1, p, dtype=np.int64)
        chi = np.where(qr[a], 1, -1)
        Ts = []
        cls = a % 5
        for s in range(5):
            Ts.append(int(chi[cls == s].sum()))
    else:
        Ts = [0] * 5
        for u in range(1, p):
            Ts[u % 5] += 1 if qr[u] else -1
    tot = G(0)
    for s in range(5):
        tot = tot + S[s] * Ts[s]
    return tot * F(1, 5)


def thm2_correction_b10(p, qr):
    """formula (4) of [A] specialized to b=10 (exact Gaussian arithmetic):
       corr = 2b/(p-1) [ chi(5)/phi(5) sum_{psi in X_5^-} conj(psi)(p) Bcp Bp
                       + chi(10)/phi(10) sum_{psi in X_10^-} conj(psi)(p) Bcp Bp ]
       X_5^-  = {psi5, conj(psi5)} (primitive mod 5),
       X_10^- = {psiA, psiB} induced from psi5 / conj(psi5); for imprimitive
       characters the corrections (5) of [A] are used:
         B_{chi psiA} = (1 - chi(2)*i)   B_{chi psi5}
         B_{conj psiA} = (1 + i) B_{conj psi5}
         B_{chi psiB} = (1 + chi(2)*i)   B_{conj psi5}
         B_{conj psiB} = (1 - i) B_{psi5}
    """
    B5 = B5_crt(p, qr)
    B5c = B5.conj()
    b5 = G(F(-3, 5), F(-1, 5))          # B_{psi5} = (1/5)(1+2i-3i-4)
    b5c = b5.conj()                      # B_{conj psi5}
    chi2 = legendre(2, p)
    chi5 = legendre(5, p)
    chi10 = legendre(10, p)
    p5 = psi5(p)                         # psi5(p mod 5)
    p5c = p5.conj()
    # d = 5 terms
    t5 = p5c * B5 * b5c + p5 * B5c * b5
    # d = 10 terms (psiA induced from psi5, psiB from conj(psi5))
    tA = p5c * ((G(1) - G(0, chi2)) * B5) * ((G(1) + G(0, 1)) * b5c)
    tB = p5 * ((G(1) + G(0, chi2)) * B5c) * ((G(1) - G(0, 1)) * b5)
    corr = (t5 * F(chi5, 4) + (tA + tB) * F(chi10, 4)) * F(2 * 10, p - 1)
    return corr


def cor1_correction_b10(p, qr):
    """Corollary 1 of [A] (b=10): closed form correction term"""
    B5 = B5_crt(p, qr)
    pm = p % 10
    if pm in (1, 9):
        eps = 1 if pm == 1 else -1
        w = G(-3, 1)
        coef = F(6, p - 1)
    elif pm in (3, 7):
        eps = 1 if pm == 3 else -1
        w = G(7, 1)
        coef = F(2, p - 1)
    else:
        raise ValueError("p mod 10 = %d impossible here" % pm)
    return (B5 * w).re * coef * eps


# --------------------------------------------------------------------------
# check machinery
# --------------------------------------------------------------------------
def var_and_mean(digs):
    q = len(digs)
    S1 = sum(digs)
    S2 = sum(d * d for d in digs)
    var = F(q * S2 - S1 * S1, q * q)
    return var, F(S1, q)


class Stat(object):
    def __init__(self, name):
        self.name = name
        self.n = 0
        self.ok = 0
        self.bad = []
        self.maxdiff = 0.0
        self.examples = []

    def add(self, ok, p, lhs, rhs):
        self.n += 1
        if ok:
            self.ok += 1
        else:
            if len(self.bad) < 20:
                self.bad.append((p, str(lhs), str(rhs)))

        def _num(x):
            return float(x.re) if isinstance(x, G) else float(x)

        try:
            d = abs(_num(lhs) - _num(rhs))
        except Exception:
            d = 0.0
        if d > self.maxdiff:
            self.maxdiff = d

    def report(self):
        log("  %s: checked %d, exact matches %d, MISMATCHES %d, max|diff|=%.3e"
            % (self.name, self.n, self.ok, self.n - self.ok, self.maxdiff))
        for p, l, r in self.bad[:5]:
            log("     MISMATCH p=%d lhs=%s rhs=%s" % (p, l, r))


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 30000
    Nfreq = int(sys.argv[2]) if len(sys.argv) > 2 else N

    log("Nmax (variance checks) = %d;  class-number freq checks = %d" % (N, Nfreq))

    spf = sieve_spf(N)
    primes = [p for p in primes_upto(N, spf) if p > 5]

    # ---- unit tests: class numbers ----
    KNOWN = {-3: 1, -4: 1, -7: 1, -8: 1, -11: 1, -15: 2, -19: 1, -20: 2,
             -23: 3, -24: 2, -31: 3, -35: 2, -39: 4, -40: 2, -43: 1,
             -47: 5, -71: 7, -151: 7, -235: 2, -699: 10, -3495: 36}
    bad = [(D, h, class_number_forms(D)) for D, h in KNOWN.items()
           if class_number_forms(D) != h]
    log("class_number_forms unit tests: %d values, mismatches=%d %s"
        % (len(KNOWN), len(bad), bad))

    ok_nd = 0
    for p in primes:
        if p % 4 == 3 and p < 700:
            assert h_minus_p(p) == class_number_forms(-p), p
            assert h_minus_5p(p) == class_number_forms(-5 * p), p
            ok_nd += 1
    log("h(-p)/h(-5p) (fast numpy) cross-checked vs reduced forms for %d primes < 700: OK"
        % ok_nd)

    # ---- statistics objects ----
    sA = Stat("A: (3) full reptend  sigma^2 == T(p,10)")
    sB = Stat("B: [A] Thm 1 (p=3 mod4, ord=(p-1)/2)")
    sC = Stat("C: [A] Thm 2 (p=1 mod4, ord=(p-1)/2) general formula")
    sC1 = Stat("C1:[A] Cor 1 (b=10 closed form) == Thm 2")
    sD1 = Stat("D1:[C] Thm 1 digit frequencies (p=3 mod4, ord=(p-1)/2)")
    sD1m = Stat("D1m:[C] mean identity m in Q: sum a_j = 9(p-1)/4 - 9h1/2")
    sD1N = Stat("D1N:[C] Remark, m in N: freqs with delta signs flipped")
    sD1Nm = Stat("D1Nm:[C] mean identity m in N: sum a_j = 9(p-1)/4 + 9h1/2")
    sD2 = Stat("D2:[C] Thm 2 odd-position freq (p=3 mod4, 10 primitive root)")
    sD2s = Stat("D2:[C] Thm 2 even-position freq n_k^* = n_{9-k}")
    sE7 = Stat("E: [B] eq.(7) gamma formula vs direct character sum")
    sEn = Stat("E: [B] eq.(4) freq n_{b,k} via Bernoulli numbers")

    cats = {"full": 0, "half3": 0, "half1": 0}
    examples_A, examples_B, examples_C = [], [], []
    specials = {}
    mQ_plus_hits = [0]
    mQ_minus_hits = [0]
    mN_plus_hits = [0]
    mN_minus_hits = [0]

    def add_example(lst, row):
        if len(lst) < 14:
            lst.append(row)

    B_sample = [p for p in primes if p <= 300 and
                (2 * mult_order(10, p, spf) == p - 1)] + [373]
    B_sample = sorted(set(B_sample))

    for p in primes:
        ord10 = mult_order(10, p, spf)
        half = (p - 1) // 2
        if ord10 == p - 1:
            cat = "full"
        elif ord10 == half and p % 4 == 3:
            cat = "half3"
        elif ord10 == half and p % 4 == 1:
            cat = "half1"
        else:
            continue
        cats[cat] += 1
        digs = period_digits(p, ord10)
        var, mean = var_and_mean(digs)

        if cat == "full":
            T = T_bp(p, 10)
            sA.add(var == T and mean == F(9, 2), p, var, T)
            if p in (7, 17, 19, 23, 47, 59, 61, 97, 109, 149):
                add_example(examples_A, (p, var, T, mean))
        elif cat == "half3":
            qr = qr_array(p)
            h1 = h_minus_p(p)
            T = T_bp(p, 10)
            rhs = T - F((10 - 1) ** 2) * h1 * h1 / F((p - 1) ** 2)
            sB.add(var == rhs, p, var, rhs)
            if p in (43, 67, 79, 103, 127, 139, 151, 163, 223, 307, 331, 379, 439, 499, 523, 571, 607, 619, 643, 691, 739, 787, 811, 823, 859):
                add_example(examples_B, (p, var, rhs, h1, mean))
            if p == 151:
                specials["p151_thm1"] = (var, rhs, T, h1,
                                         var == rhs == F(5046, 625))
            # --- frequencies [C] Thm 1 + Thm 2 / [B] eq.(7) ---
            if p <= Nfreq:
                h2 = h_minus_5p(p)
                # Thm 1 (half period digits of 1/p)
                cnt = [0] * 10
                for d in digs:
                    cnt[d] += 1
                if p % 8 == 3:
                    dl = [F(0), F(3 * h1, 2) - F(h2, 4),
                          -(F(3 * h1, 2) - F(h2, 4)),
                          F(3 * h1, 2) + F(h2, 4),
                          F(3 * h1, 2) - F(h2, 4)]
                else:
                    dl = [F(h1) - F(h2, 2), F(h2, 4), F(3 * h2, 4),
                          -F(h2, 4), -F(h2, 4)]
                nk = [None] * 10
                okall = True
                for k in range(5):
                    Nk = ((k + 1) * p) // 10 - (k * p) // 10
                    val = F(Nk) + dl[k]
                    assert val % 2 == 0
                    nk[k] = val // 2
                    nk[9 - k] = nk[k] - dl[k]
                for k in range(10):
                    if nk[k] != cnt[k]:
                        okall = False
                sD1.add(okall, p, sum(cnt), sum(nk))
                # ---- mean identity for m in Q (m=1) ----
                sumQ = sum(digs)
                rhs_plus = F(9 * (p - 1), 4) + F(9 * h1, 2)
                rhs_minus = F(9 * (p - 1), 4) - F(9 * h1, 2)
                sD1m.add(sumQ == rhs_minus, p, sumQ, rhs_minus)
                mQ_plus_hits[0] += 1 if sumQ == rhs_plus else 0
                mQ_minus_hits[0] += 1 if sumQ == rhs_minus else 0
                # ---- m in N: Remark "delta signs interchanged" + mean identity ----
                mN = smallest_nonresidue(p)
                digsN = period_digits_m(p, mN, half)
                cntN = [0] * 10
                for d in digsN:
                    cntN[d] += 1
                nkN = [None] * 10
                okN = True
                for k in range(5):
                    Nk = ((k + 1) * p) // 10 - (k * p) // 10
                    val = F(Nk) - dl[k]
                    if val % 2:
                        okN = False
                        break
                    nkN[k] = val // 2
                    nkN[9 - k] = nkN[k] + dl[k]
                if okN:
                    okN = all(nkN[k] == cntN[k] for k in range(10))
                sD1N.add(okN, p, sum(cntN), sum(cntN))
                sumN = sum(digsN)
                sD1Nm.add(sumN == rhs_plus, p, sumN, rhs_plus)
                mN_plus_hits[0] += 1 if sumN == rhs_plus else 0
                mN_minus_hits[0] += 1 if sumN == rhs_minus else 0
                if p == 31:
                    specials["p31_mN"] = (mN, sumN, rhs_plus, okN)
            if p < 300 or p == 373:
                ok7, okn = check_paper_B(p, digs, qr)
                sE7.add(ok7, p, 1 if ok7 else 0, 1)
                sEn.add(okn, p, 1 if okn else 0, 1)
        else:  # half1
            qr = qr_array(p)
            T = T_bp(p, 10)
            corr = thm2_correction_b10(p, qr)
            assert corr.im == 0, ("complex correction", p, corr)
            rhs = T + corr.re
            sC.add(var == rhs, p, var, rhs)
            corr1 = cor1_correction_b10(p, qr)
            sC1.add(corr == G(corr1), p, corr, corr1)
            if p in (13, 37, 89, 109, 149, 157, 193, 229, 241, 277, 313, 337, 349, 373, 397, 409, 421, 433, 457, 541, 577, 601, 613, 661, 673, 709, 733, 757, 769, 829, 853, 877, 881, 929, 937, 941, 953, 997):
                add_example(examples_C, (p, var, rhs, corr.re, mean))
            if p == 373:
                specials["p373"] = (var, rhs, T, B5_crt(p, qr),
                                    var == rhs == F(3205, 372))
            if p < 300 or p == 373:
                ok7, okn = check_paper_B(p, digs, qr)
                sE7.add(ok7, p, 1 if ok7 else 0, 1)
                sEn.add(okn, p, 1 if okn else 0, 1)

    # ------------------------------------------------------------------
    # [C] Theorem 2: primitive-root case, p = 3 mod 4
    # ------------------------------------------------------------------
    for p in primes:
        if p % 4 != 3 or p > Nfreq:
            continue
        if mult_order(10, p, spf) != p - 1:
            continue
        digs = period_digits(p, p - 1)
        h1 = h_minus_p(p)
        h2 = h_minus_5p(p)
        odd = [digs[j] for j in range(0, p - 1, 2)]
        even = [digs[j] for j in range(1, p - 1, 2)]
        cnt_o = [0] * 10
        cnt_e = [0] * 10
        for d in odd:
            cnt_o[d] += 1
        for d in even:
            cnt_e[d] += 1
        if p % 8 == 3:
            dl = [F(h1), -F(h2, 4), F(h2, 4), F(h2, 4), F(2 * h1) - F(h2, 4)]
        else:
            dl = [F(h1) - F(h2, 2), F(h1, 2) + F(h2, 4),
                  -F(h1, 2) + F(3 * h2, 4), F(h1, 2) - F(h2, 4),
                  -(F(h1, 2) + F(h2, 4))]
        nk = [None] * 10
        for k in range(5):
            Nk = ((k + 1) * p) // 10 - (k * p) // 10
            val = F(Nk) + dl[k]
            assert val % 2 == 0, (p, k, val)
            nk[k] = val // 2
            nk[9 - k] = nk[k] - dl[k]
        sD2.add(all(nk[k] == cnt_o[k] for k in range(10)), p,
                sum(cnt_o), sum(nk))
        sD2s.add(all(nk[9 - k] == cnt_e[k] for k in range(10)), p,
                 sum(cnt_e), sum(nk))
        if p == 47:
            sD2.examples.append((p, tuple(cnt_o), tuple(nk)))

    # ------------------------------------------------------------------
    log("prime classes: full reptend=%d, p=3 mod4 half=%d, p=1 mod4 half=%d"
        % (cats["full"], cats["half3"], cats["half1"]))
    log("")
    log("=== VERIFICATION RESULTS (exact arithmetic) ===")
    for s in (sA, sB, sC, sC1, sD1, sD1m, sD1N, sD1Nm, sD2, sD2s, sE7, sEn):
        s.report()
    log("  mean-identity counters (m in Q, m=1): printed '+9h1/2' hits %d,  '-9h1/2' hits %d"
        % (mQ_plus_hits[0], mQ_minus_hits[0]))
    log("  mean-identity counters (m in N):       '+9h1/2' hits %d,  '-9h1/2' hits %d"
        % (mN_plus_hits[0], mN_minus_hits[0]))

    log("")
    log("=== PAPER EXAMPLES ===")
    if "p151_thm1" in specials:
        var, rhs, T, h1, ok = specials["p151_thm1"]
        log("[A] p=151,b=10 (Thm 1): digits sigma^2=%s, T=%s, h(-p)=%d, rhs=%s  OK=%s (paper: 5046/625=8.0736)"
            % (var, T, h1, rhs, ok))
    if "p373" in specials:
        var, rhs, T, B5, ok = specials["p373"]
        log("[A] p=373,b=10 (Cor 1): B_{chi psi5}=%s (paper: 10-4i), T=%s, digits sigma^2=%s, rhs=%s, OK=%s (paper: 3205/372)"
            % (B5, T, var, rhs, ok))

    # p=47 example of [C] Theorem 2
    p47 = 47
    if p47 <= N:
        digs = period_digits(47, 46)
        odd = [digs[j] for j in range(0, 46, 2)]
        c = [0] * 10
        for d in odd:
            c[d] += 1
        log("[C] p=47 (Thm 2): odd-position frequencies=%s (paper: 4,4,2,3,1,4,1,3,1,0)" % (tuple(c),))

    if "p31_mN" in specials:
        mN, sumN, rhs_plus, okN = specials["p31_mN"]
        log("[C] p=31, m=%d (smallest nonresidue): digit sum=%s, 9(p-1)/4+9h1/2=%s, "
            "flipped-delta frequencies OK=%s" % (mN, sumN, rhs_plus, okN))

    # [A] Corollary 2 example p=233, b=15 (arithmetic + independent digit check)
    ok233 = False
    try:
        p = 233
        q15 = mult_order(15, p, spf)
        T15 = T_bp(p, 15)
        digs15 = period_digits(p, q15, b=15)
        var15, mean15 = var_and_mean(digs15)
        def psi5_mod15(j):
            if gcd(j, 15) != 1:
                return G(0)
            return psi5(j)

        def B_mod(p, b, psifn):
            s = G(0)
            for j in range(1, b * p):
                l = legendre(j, p)
                if l:
                    v = psifn(j)
                    if v.re or v.im:
                        s = s + v * (l * j)
            return s * F(1, b * p)

        cands = [("15p", B_mod(p, 15, psi5_mod15)),
                 ("15p*", B_mod(p, 15, lambda j: psi5_mod15(j).conj())),
                 ("5p", B_chi_psi(p, 5, 1)),
                 ("5p*", B_chi_psi(p, 5, 3))]
        target = G(-2, -8)
        B5b15 = None
        used = "none"
        for name, Bv in cands:
            if Bv == target:
                B5b15, used = Bv, name
        if B5b15 is None:
            B5b15, used = cands[0][1], "no candidate matched -2-8i (first used)"
        # Cor 2 (second formula, p=233=8 mod 15 => eps=-1):
        h3p = class_number_forms(-3 * p)
        h15p = class_number_forms(-15 * p)
        w = G(1, -2)
        corr2 = F(10 * h3p + 15 * h15p, 2 * (p - 1)) + \
            F(12 * (-1), 2 * (p - 1)) * (B5b15 * w).re
        rhs15 = T15 + corr2
        ok233 = (q15 == 116 and T15 == F(539, 29) and
                 var15 == rhs15 and rhs15 == F(1185, 58))
        log("[A] p=233,b=15 (Cor 2, bonus): ord=%d, T(15,233)=%s (paper 539/29), "
            "B_{chi psi5} candidates %s used=%s, h(-3p)=%d, h(-15p)=%d, "
            "digits sigma^2=%s, rhs=%s (paper 1185/58) OK=%s"
            % (q15, T15, [(n, str(v)) for n, v in cands], used,
               h3p, h15p, var15, rhs15, ok233))
    except Exception as e:
        log("[A] p=233 bonus check failed: %r" % (e,))

    log("")
    log("=== EXAMPLES (10-p table) ===")
    log("A) full reptend, p, digits sigma^2, T(10,p):")
    for row in examples_A[:6]:
        log("   p=%d var=%s formula=%s mean=%s" % row)
    log("B) [A] Thm 1 (p=3 mod4, ord=(p-1)/2): p, sigma^2, rhs, h(-p), mean")
    for row in examples_B[:8]:
        log("   p=%d var=%s rhs=%s h(-p)=%d mean=%s" % row)
    log("C) [A] Thm 2/Cor 1 (p=1 mod4, ord=(p-1)/2): p, sigma^2, rhs, corr, mean")
    for row in examples_C[:8]:
        log("   p=%d var=%s rhs=%s corr=%s mean=%s" % row)

    log("")
    log("done in %.1f s" % (time.time() - T0))


# --------------------------------------------------------------------------
# [B] paper check: eq.(7) gamma and eq.(4) frequencies, for one prime p
# --------------------------------------------------------------------------
def check_paper_B(p, digs, qr):
    """returns (ok_gamma_eq7, ok_freq_eq4)"""
    # B_{chi psi} for the four characters mod 10: idx = 0,1,2,3
    idxs = [0, 1, 2, 3]
    Bcp = {}
    for idx in idxs:
        Bcp[idx] = B_chi_psi(p, 10, idx, qr)
    Bc = B_chi(p)
    chi10 = legendre(10, p)

    def gamma_explicit(k):
        n = (k * p) // 10
        return sum(legendre(r, p) for r in range(1, n + 1))

    # (7) checked for k coprime to 10 (1,3,7,9)
    ok7 = True
    for k in (1, 3, 7, 9):
        s = G(0)
        for idx in idxs:
            val = char_b(10, idx, (-k * p) % 10).conj()
            s = s + val * Bcp[idx]
        gam = G(-Bc) + s * F(chi10, 4)
        if gam.im != 0 or gam.re != gamma_explicit(k):
            ok7 = False
    # gamma for k=0..10: formula (6) reduces non-coprime k
    g = {}
    g[0] = F(0)
    for k in (1, 3, 7, 9):
        s = G(0)
        for idx in idxs:
            val = char_b(10, idx, (-k * p) % 10).conj()
            s = s + val * Bcp[idx]
        gam = G(-Bc) + s * F(chi10, 4)
        g[k] = gam.re
    # b=5 versions for reductions via (6)
    Bcp5 = {idx: B_chi_psi(p, 5, idx) for idx in range(4)}
    Bc5 = B_chi(p)
    chi5v = legendre(5, p)

    def gamma5(k):
        s = G(0)
        for idx in range(4):
            val = char_b(5, idx, (-k * p) % 5).conj()
            s = s + val * Bcp5[idx]
        gam = G(-Bc5) + s * F(chi5v, 4)
        assert gam.im == 0
        return gam.re

    def gamma2(k):
        s = G(0)
        for idx in (0,):
            val = char_b(2, idx, (-k * p) % 2).conj()
            s = s + val * B_chi_psi(p, 2, idx, qr)
        gam = G(-Bc5 if False else -B_chi(p)) + s * F(legendre(2, p), 1)
        assert gam.im == 0
        return gam.re

    g[10] = F(0)
    g[2] = gamma5(1)        # (6): gamma_{10,2} = gamma_{5,1}
    g[4] = gamma5(2)
    g[5] = gamma2(1)        # (6): gamma_{10,5} = gamma_{2,1}
    g[6] = gamma5(3)
    g[8] = gamma5(4)
    for k in (1, 2, 3, 4, 6, 7, 8, 9):
        if F(gamma_explicit(k)) != g[k]:
            ok7 = False
    # frequencies via (4)
    cnt = [0] * 10
    for d in digs:
        cnt[d] += 1
    okn = True
    for k in range(10):
        if k == 9:
            Nk = (p - 1) - (9 * p) // 10      # open interval: p excluded
        else:
            Nk = ((k + 1) * p) // 10 - (k * p) // 10
        dk = g[k + 1] - g[k]
        val = F(Nk) + dk
        if val % 2 or val // 2 != cnt[k]:
            okn = False
    return ok7, okn


if __name__ == "__main__":
    main()
