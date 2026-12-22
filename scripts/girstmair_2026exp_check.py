#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""girstmair_2026exp_check.py

Численная проверка формул K. Girstmair (2026) о цифрах 1/p:

  * arXiv:2606.29930  "Mean values and variances of the digits of 1/p"
      - l = (p-1)/2^m, m >= 1:  среднее S = sum c_j  (Thm 1) и
        T = sum c_j^2 / дисперсия sigma^2 = T/l - S^2/l^2  (Thm 2).
  * arXiv:2607.13663  "The mean value of the digits of 1/p"
      - ПРОИЗВОЛЬНОЕ нечётное l = (p-1)/q (q чётно): Thm 1:
            S = (b-1)l/2 + (b-1)E/2,
            E = (2/q) * sum_{j=1,3,...,q-1} B_{chi^j},
        где chi -- характер mod p порядка q, B_chi = (1/p) sum_{k=1}^{p-1} k chi(k);

Запуск (секции):
    python3 girstmair_2026exp_check.py mean      # среднее, все p<10^4 (b=10) + выборка до 10^5
    python3 girstmair_2026exp_check.py bern      # проверка E=(2/q)sum B_{chi^j} (компл. арифметика)
    python3 girstmair_2026exp_check.py var       # дисперсия 2606, b=10, m=1,2,3
    python3 girstmair_2026exp_check.py examples  # примеры статей (p=1609 b=10; p=601 b=12)
    python3 girstmair_2026exp_check.py all

Только стандартная библиотека; numpy используется как ускоритель (бернуллиевы суммы).
"""

import sys
import math
import cmath
import random
from fractions import Fraction

try:
    import numpy as np
    HAVE_NP = True
except ImportError:  # pragma: no cover
    HAVE_NP = False
    np = None

B = 10          # основная база
N_FULL = 10 ** 4
N_SAMPLE = 10 ** 5
random.seed(20260910)

# ---------------------------------------------------------------- утилиты ---


def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(2, n + 1) if sieve[i]]


def factorize(n):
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


def mult_order(b, p, fac=None):
    """ord_p(b) для p простого, b % p != 0."""
    if fac is None:
        fac = factorize(p - 1)
    l = p - 1
    for q in fac:
        while l % q == 0 and pow(b, l // q, p) == 1:
            l //= q
    return l


def digits_sums(b, p, l):
    """Цифры периода 1/p в базе b (ровно l штук) -> (S, T), S=sum c_j, T=sum c_j^2."""
    r = 1
    S = 0
    T = 0
    for _ in range(l):
        c = (b * r) // p
        r = (b * r) % p
        S += c
        T += c * c
    if r != 1:
        raise ArithmeticError("период не замкнулся: p=%d b=%d l=%d" % (p, b, l))
    return S, T


def subgroup_elements(g, p, l):
    """Элементы подгруппы <g> порядка l в F_p^* (список, старт с 1)."""
    els = []
    x = 1
    for _ in range(l):
        els.append(x)
        x = (x * g) % p
    if x != 1:
        raise ArithmeticError("подгруппа не замкнулась")
    return els


def primitive_root(p, fac):
    for g in range(2, p):
        ok = True
        for q in fac:
            if pow(g, (p - 1) // q, p) == 1:
                ok = False
                break
        if ok:
            return g
    raise ArithmeticError("нет первообразного корня p=%d" % p)


def ind_table(p, g):
    ind = [0] * p
    x = 1
    for t in range(p - 1):
        ind[x] = t
        x = (x * g) % p
    return ind


def is_pow2(q):
    return q >= 1 and (q & (q - 1)) == 0


# ------------------------------------------------------- секция 1: среднее ---


def mean_stats(primes, b):
    st = dict(n=0, even=0, odd=0, odd_qpow2=0, odd_qother=0, E_zero=0,
              badA=0, badB=0, badC=0, badD=0, badE=0,
              qpow2_firstcase=0, qpow2_secondcase=0, bad2606=0,
              maxdev=0.0, rows=[], rows_odd=[])
    for p in primes:
        if p % b == 0:
            continue
        st["n"] += 1
        fac = factorize(p - 1)
        l = mult_order(b % p, p, fac)
        S, T = digits_sums(b, p, l)
        H = subgroup_elements(b % p, p, l)
        Hs = sum(H)
        q = (p - 1) // l
        # (A) точная формула (5) статьи 2607: S = (b-1)/p * sum_{k in <b>} k
        A = Fraction((b - 1) * Hs, p)
        if A != S:
            st["badA"] += 1
        if l % 2 == 0:
            st["even"] += 1
            pred = Fraction((b - 1) * l, 2)          # 2607: чётное l
            dev = abs(float(pred - S))
            st["maxdev"] = max(st["maxdev"], dev)
            if pred != S:
                st["badB"] += 1
        else:
            st["odd"] += 1
            if is_pow2(q):
                st["odd_qpow2"] += 1
            else:
                st["odd_qother"] += 1
            if q % 2 != 0:
                st["badE"] += 1
            g = primitive_root(p, fac)
            g2 = pow(g, (p - 1) // (2 * l), p)
            G = subgroup_elements(g2, p, 2 * l)
            Gs = sum(G)
            K = 2 * Hs - Gs
            E = Fraction(K, p)                        # E = (1/p) sum_{chi^2=1} k chi(k)
            pred = Fraction(b - 1, 2) * (l + E)       # 2607 Thm 1 (нечётное l)
            dev = abs(float(pred - S))
            st["maxdev"] = max(st["maxdev"], dev)
            if pred != S:
                st["badC"] += 1
            pred2 = Fraction(b - 1, 2) * l + Fraction(b - 1, 2 * p) * K   # 2607 ф-ла (7)
            if pred2 != S:
                st["badD"] += 1
            if E == 0:
                st["E_zero"] += 1
            # согласование с 2606 Thm 1 для q = 2^m: E совпадает с [B_chi]_0
            if is_pow2(q):
                mm = q.bit_length() - 1
                if (p - 1) % (2 ** (mm + 1)) == 0:      # p = 1 mod 2^{m+1}
                    st["qpow2_firstcase"] += 1
                    pred2606 = Fraction((b - 1) * (p - 1), 2 ** (mm + 1))
                else:                                   # p = 2^m + 1 mod 2^{m+1}
                    st["qpow2_secondcase"] += 1
                    pred2606 = (Fraction((b - 1) * (p - 1), 2 ** (mm + 1))
                                + Fraction(b - 1, 2) * E)
                if pred2606 != S:
                    st["bad2606"] += 1
            if len(st["rows_odd"]) < 14:
                st["rows_odd"].append((p, l, q, S, E, 2 * Hs - Gs))
        if len(st["rows"]) < 12:
            st["rows"].append((p, l, q, S, T))
    return st


def print_mean(st, title):
    print("=" * 78)
    print(title)
    print("=" * 78)
    print("проверено p: %d | l чётных: %d | l нечётных: %d (q=2^m: %d, q другое: %d)"
          % (st["n"], st["even"], st["odd"], st["odd_qpow2"], st["odd_qother"]))
    print("[A] S == (b-1)/p * sum(H), H=<b>:                         нарушений %d"
          % st["badA"])
    print("[B] l чётное: S == (b-1)l/2 (2607, вступление):           нарушений %d"
          % st["badB"])
    print("[C] l нечётное: S == (b-1)(l+E)/2, E=2sum(H)/p-l:         нарушений %d"
          % st["badC"])
    print("[D] l нечётное: S == (b-1)l/2+(b-1)K/(2p), K=2sum(H)-sum(G): нарушений %d"
          % st["badD"])
    print("[E] l нечётное => q чётно:                                нарушений %d"
          % st["badE"])
    print("[F] 2606 Thm1 при q=2^m (случай 1: %d, случай 2: %d):      нарушений %d"
          % (st["qpow2_firstcase"], st["qpow2_secondcase"], st["bad2606"]))
    print("E == 0 (должно не быть ни разу): %d | max |ΔS| по всем проверкам: %.3g"
          % (st["E_zero"], st["maxdev"]))
    print("примеры (p, l, q, S, T):")
    for r in st["rows"]:
        print("   p=%-6d l=%-6d q=%-6d S=%-8d T=%d" % r)
    print("примеры нечётных l (p, l, q, S=act, E=K/p, K):")
    for r in st["rows_odd"]:
        print("   p=%-6d l=%-6d q=%-5d S=%-7d E=%-6s K=%d"
              % (r[0], r[1], r[2], r[3], r[4], r[5]))
    print()


def section_mean():
    pr = [p for p in primes_upto(N_FULL) if p >= 3 and p != 2 and p != 5]
    pr = [p for p in pr if p % B != 0]
    st = mean_stats(pr, B)
    print_mean(st, "СЕКЦИЯ 1a: среднее цифр 1/p, b=10, ВСЕ простые p<10^4")
    # выборка до 10^5
    allp = [p for p in primes_upto(N_SAMPLE) if p >= 10 ** 4 and p % B != 0]
    step = max(1, len(allp) // 170)
    samp = allp[::step]
    st2 = mean_stats(samp, B)
    print_mean(st2, "СЕКЦИЯ 1b: среднее цифр 1/p, b=10, выборка p<10^5 (каждый %d-й)" % step)


# --------------------------------- секция 2: бернуллиева форма E (2607 (8)) ---

PSI5 = [0, 1, 1j, -1j, -1]                    # psi_5(2) = i


def psi5hat_vals():
    vals = [0] * 10
    for k in range(10):
        if math.gcd(k, 10) == 1:
            vals[k] = PSI5[k % 5]
    return vals


PSI5H = psi5hat_vals()


def bern_check(p, b):
    """E_int (точное) и E_bern = (2/q) sum_{j odd} B_{chi^j} (компл. арифметика)."""
    fac = factorize(p - 1)
    l = mult_order(b % p, p, fac)
    if l % 2 == 0:
        return None
    q = (p - 1) // l
    g = primitive_root(p, fac)
    H = subgroup_elements(b % p, p, l)
    Hs = sum(H)
    g2 = pow(g, (p - 1) // (2 * l), p)
    G = subgroup_elements(g2, p, 2 * l)
    Gs = sum(G)
    E = Fraction(2 * Hs - Gs, p)
    ind = ind_table(p, g)
    if HAVE_NP:
        k = np.arange(1, p)
        tt = np.array([ind[i] for i in range(1, p)], dtype=np.int64)
        s = 0j
        for j in range(1, q, 2):
            e = (j * tt) % q
            z = np.exp(2j * math.pi * e / q)
            s += (k * z).sum() / p
        Eb = (2 / q) * s
    else:
        s = 0j
        for j in range(1, q, 2):
            for kk in range(1, p):
                s += kk * cmath.exp(2j * math.pi * ((j * ind[kk]) % q) / q) / p
        Eb = (2 / q) * s
    dev = abs(Eb - float(E))
    return l, q, E, Eb, dev


def section_bern():
    print("=" * 78)
    print("СЕКЦИЯ 2: 2607 Thm 1, E = (2/q) sum_{j odd} B_{chi^j}  (b=10)")
    print("=" * 78)
    if not HAVE_NP:
        print("numpy недоступен: секция пропущена")
        return
    pr = [p for p in primes_upto(N_FULL) if p >= 3 and p % B != 0]
    rows = []
    n = 0
    maxdev = 0.0
    bad = 0
    pow2cnt = 0
    for p in pr:
        r = bern_check(p, B)
        if r is None:
            continue
        l, q, E, Eb, dev = r
        if q <= 64:
            n += 1
            if is_pow2(q):
                pow2cnt += 1
            maxdev = max(maxdev, dev)
            tol = 1e-5 * max(1.0, abs(float(E))) + 1e-7
            if dev > tol:
                bad += 1
                if len(rows) < 12:
                    rows.append((p, l, q, E, Eb, dev, "BAD"))
            elif len(rows) < 12:
                rows.append((p, l, q, E, Eb, dev, "ok"))
    print("нечётных l, q<=64: %d (из них q=2^m: %d); нарушений (tol~1e-5): %d; max|ΔE| = %.3g"
          % (n, pow2cnt, bad, maxdev))
    print("выборка (p, l, q, E_int, E_bern, |Δ|, статус):")
    for r in rows:
        print("   p=%-6d l=%-6d q=%-4d E=%-8.4f E_b=(%+.6f%+.6fj) |d|=%.2g %s"
              % (r[0], r[1], r[2], float(r[3]), r[4].real, r[4].imag, r[5], r[6]))
    # отдельно: q>64 (небольшая выборка, p<3000)
    print("-" * 78)
    print("крупные q (>64), p<3000 (выборка до 12):")
    pr2 = [p for p in primes_upto(3000) if p >= 3 and p % B != 0]
    big = []
    for p in pr2:
        r = bern_check(p, B)
        if r is None:
            continue
        l, q, E, Eb, dev = r
        if q > 64:
            big.append((p, l, q, E, Eb, dev))
        if len(big) >= 12:
            break
    maxdev2 = 0.0
    bad2 = 0
    for (p, l, q, E, Eb, dev) in big:
        maxdev2 = max(maxdev2, dev)
        tol = 1e-5 * max(1.0, abs(float(E))) + 1e-7
        if dev > tol:
            bad2 += 1
        print("   p=%-6d l=%-6d q=%-5d E=%-9.4f E_b=(%+.6f%+.6fj) |d|=%.2g %s"
              % (p, l, q, float(E), Eb.real, Eb.imag, dev, "BAD" if dev > tol else "ok"))
    print("крупные q: проверено %d, нарушений %d, max|ΔE| = %.3g" % (len(big), bad2, maxdev2))
    print()


# ----------------------------------------- секция 3: дисперсия (2606 Thm 2) ---


def dedekind_s(p, b):
    """Классическая сумма Дедекинда s(p,b), точно (Fraction)."""
    s = Fraction(0)
    for k in range(1, b):
        x = Fraction(k, b)
        ax = x - Fraction(1, 2)                    # 0<x<1
        y = Fraction((p * k) % b, b)
        ay = Fraction(0) if y == 0 else y - Fraction(1, 2)
        s += ax * ay
    return s


def T0_value(p, b):
    s = dedekind_s(p, b)
    return 2 * b * s + Fraction(b - 1, 6) * (2 * b * p - p - 3 * b + 3)


def legendre_arr(p):
    vals = [0] * p
    e = (p - 1) // 2
    for k in range(1, p):
        vals[k] = 1.0 if pow(k, e, p) == 1 else -1.0
    return np.array(vals, dtype=np.complex128)


def chi_arr_of_order(p, r, ind):
    """характер порядка 2^r mod p через дискретный логарифм (ind)."""
    if r == 1:
        return legendre_arr(p)
    if r == 2:
        vals = [0] * p
        for k in range(1, p):
            vals[k] = (1j) ** (ind[k] % 4)
        return np.array(vals, dtype=np.complex128)
    if r == 3:
        z = cmath.exp(2j * math.pi / 8)
        vals = [0] * p
        for k in range(1, p):
            vals[k] = z ** (ind[k] % 8)
        return np.array(vals, dtype=np.complex128)
    raise ValueError(r)


def Bchi(chi_arr, p):
    """B_chi = (1/p) sum_{k=1}^{p-1} k chi(k)."""
    k = np.arange(1, p)
    return (k * chi_arr[1:p]).sum() / p


def B_of_psi(psi_vals, M):
    k = np.arange(1, M)
    psi = np.array(psi_vals, dtype=np.complex128)
    return (k * psi[k % len(psi_vals)]).sum() / M


PSI5BAR = [complex(np.conj(x)) for x in PSI5]
PSI5HBAR = [complex(np.conj(x)) for x in PSI5H]


def A_residues(p, chi_arr, d):
    """A[r] = sum_{1<=a<=p-1, a=r mod d} chi(a)."""
    vals = chi_arr[1:p]
    idx = np.arange(1, p) % d
    A = np.zeros(d, dtype=np.complex128)
    for r in range(d):
        mask = idx == r
        A[r] = vals[mask].sum()
    return A


def B_chi_psi_fast(p, A, psi_vals):
    """B_{chi psi}=(1/(dp)) sum_{k=1}^{dp-1} k chi psi (k) через CRT (gcd(p,d)=1):
        B = (1/d) sum_c psi(c) T_c,  T_c = sum_r ((c-r)*p^{-1} mod d) * A[r].
    (первое слагаемое sum_c psi(c)*SA исчезает: psi неглавный)."""
    d = len(psi_vals)
    pinv = pow(p % d, -1, d)
    T = 0j
    for c in range(d):
        psi_c = psi_vals[c % d]
        if psi_c == 0:
            continue
        s = 0j
        for r in range(d):
            t = ((c - r) * pinv) % d
            if t:
                s += t * A[r]
        T += psi_c * s
    return T / d


def T_r_fast(p, chi_arr):
    """2606 (8) для b=10 (d=5,10) с CRT-суммами; возвращает T_r (комплексное)."""
    A5 = A_residues(p, chi_arr, 5)
    A10 = A_residues(p, chi_arr, 10)
    psi_p = PSI5[p % 5]
    B5a = B_chi_psi_fast(p, A5, PSI5)
    B5b = B_chi_psi_fast(p, A5, PSI5BAR)
    B10a = B_chi_psi_fast(p, A10, PSI5H)
    B10b = B_chi_psi_fast(p, A10, PSI5HBAR)
    Bb5 = B_of_psi(PSI5BAR, 5)
    Bb10 = B_of_psi(PSI5HBAR, 10)
    B5 = B_of_psi(PSI5, 5)
    B10 = B_of_psi(PSI5H, 10)
    C5 = np.conj(psi_p) * B5a * Bb5 + psi_p * B5b * B5
    C10 = np.conj(psi_p) * B10a * Bb10 + psi_p * B10b * B10
    return 5 * (np.conj(chi_arr[5 % p]) * C5 + np.conj(chi_arr[10 % p]) * C10)


def var_check_all(p, b):
    """2606 Thm 1/2 для l=(p-1)/2^m, m in {1,2,3}; все m за один проход по p."""
    if not HAVE_NP:
        return []
    fac = factorize(p - 1)
    l = mult_order(b % p, p, fac)
    q = (p - 1) // l
    if not is_pow2(q) or q < 2:
        return []
    m = q.bit_length() - 1
    if m < 1 or m > 3:
        return []
    S, T = digits_sums(b, p, l)
    g = primitive_root(p, fac)
    ind = ind_table(p, g)
    if l % 2 == 1:                       # E (2607) и S
        Hs = sum(subgroup_elements(b % p, p, l))
        g2 = pow(g, (p - 1) // (2 * l), p)
        Gs = sum(subgroup_elements(g2, p, 2 * l))
        E = Fraction(2 * Hs - Gs, p)
        S_pred = Fraction(b - 1, 2) * (l + E)
    else:
        E = None
        S_pred = Fraction((b - 1) * l, 2)
    T0 = T0_value(p, b)
    chi1 = chi_arr_of_order(p, 1, ind)
    T1g = T_r_fast(p, chi1)
    Bchi1 = Bchi(chi1, p)
    chi2 = T2g = Bchi2 = None
    if m >= 2:
        chi2 = chi_arr_of_order(p, 2, ind)
        T2g = T_r_fast(p, chi2)
        Bchi2 = Bchi(chi2, p)
    T30 = None
    B30 = None
    if m >= 3 and p % 16 == 9:           # chi3 нечётный: формулы (11)-(14)
        tt = np.array([ind[i] for i in range(1, p)], dtype=np.int64)
        kk = np.arange(1, p)
        bs = 0j
        for j in (1, 3, 5, 7):
            zc = np.exp(2j * math.pi * ((j * tt) % 8) / 8)
            bs = bs + (kk * zc).sum() / p
        B30 = bs / 4
        T30 = 81 * B30
    elif m >= 3 and p % 16 == 1:         # chi3 чётный: T_3 из (8), [T3]_0 = Tr/4
        z8 = cmath.exp(2j * math.pi / 8)
        T3sum = 0j
        for j in (1, 3, 5, 7):
            vals = [0] * p
            for k in range(1, p):
                vals[k] = z8 ** ((j * ind[k]) % 8)
            chi3j = np.array(vals, dtype=np.complex128)
            T3sum = T3sum + T_r_fast(p, chi3j)
        T30 = T3sum / 4
    res = dict(p=p, l=l, q=q, m=m, S=S, T=T, S_pred=S_pred)
    if m == 1:
        if l % 2 == 1 and p % 4 == 3:
            T1 = 81 * Bchi1
            res["T1_src"] = "2606 (9): 81*B_chi1"
        else:
            T1 = T1g
            res["T1_src"] = "2606 (8)/(11)"
        res["T0"] = T0
        res["T1"] = T1
        Tpred = (float(T0) + complex(T1)) / 2
    elif m == 2:
        res["T0"] = T0
        res["T1"] = T1g
        if p % 8 == 5:               # chi2 нечётный -> (9)
            T2 = 81 * Bchi2
            T20 = 81 * complex(Bchi2).real
            res["T2_src"] = "2606 (9): 81*B_chi2"
        else:                        # chi2 чётный -> (8)/(13)
            T2 = T2g
            T20 = complex(T2g).real
            res["T2_src"] = "2606 (8)/(13)"
        res["T2"] = T2
        res["T20"] = T20
        Tpred = (float(T0) + complex(T1g)) / 4 + T20 / 2
    else:
        if T30 is None:              # страховка (не должен срабатывать)
            res["Tpred"] = None
            res["note"] = "T30 не вычислен"
            return [res]
        res["T0"] = T0
        res["T1"] = T1g
        res["T2"] = T2g
        res["T20"] = complex(T2g).real
        res["T30"] = T30
        res["B3_0"] = B30
        Tpred = ((float(T0) + complex(T1g)) / 8 + complex(T2g).real / 4
                 + complex(T30).real / 2)
    res["Tpred_im"] = abs(complex(Tpred).imag)
    Tpred = complex(Tpred).real
    res["Tpred"] = Tpred
    res["Tpred_int"] = int(round(Tpred))
    res["Tpred_dev"] = abs(Tpred - round(Tpred))
    res["T_ok"] = (res["Tpred_int"] == T)
    res["S_ok"] = (S_pred == S)
    res["sigma2_act"] = T / l - (S / l) ** 2
    res["sigma2_pred"] = res["Tpred_int"] / l - (float(S_pred) / l) ** 2
    return [res]


def section_var():
    print("=" * 78)
    print("СЕКЦИЯ 3: 2606 Thm 2 (T=sum c_j^2, sigma^2=T/l-S^2/l^2), b=10, l=(p-1)/2^m")
    print("=" * 78)
    if not HAVE_NP:
        print("numpy недоступен: секция пропущена")
        return
    pr = [p for p in primes_upto(N_FULL) if p >= 3 and p % B != 0]
    by_m = {1: [], 2: [], 3: []}
    for p in pr:
        for r in var_check_all(p, B):
            by_m[r["m"]].append(r)
    for m in (1, 2, 3):
        rows_all = by_m[m]
        goods = [r for r in rows_all if r.get("Tpred") is not None]
        skipped = len(rows_all) - len(goods)
        tot = len(goods)
        okT = sum(1 for r in goods if r["T_ok"])
        okS = sum(1 for r in goods if r["S_ok"])
        maxdev = max([r["Tpred_dev"] for r in goods], default=0.0)
        maxsig = max([abs(r["sigma2_pred"] - r["sigma2_act"]) for r in goods], default=0.0)
        maxim = max([r["Tpred_im"] for r in goods], default=0.0)
        print("m=%d: пар %d (пропущено из-за чётного chi_m: %d) | T: совпало %d/%d"
              % (m, tot, skipped, okT, tot))
        print("      S: совпало %d/%d | max|Tpred-round|=%.3g | max|Im Tpred|=%.3g | max|Δsigma^2|=%.3g"
              % (okS, tot, maxdev, maxim, maxsig))
        for r in goods[:6]:
            print("   p=%-6d l=%-6d %s: T_act=%-8d T_pred=%-8d sigma2_act=%.6f sigma2_pred=%.6f"
                  % (r["p"], r["l"], ("(нечёт)" if r["l"] % 2 else "(чёт)"),
                     r["T"], r["Tpred_int"], r["sigma2_act"], r["sigma2_pred"]))
    print()
    print("-" * 78)
    print("выборка p<10^5 (b=10):")
    allp = [p for p in primes_upto(N_SAMPLE) if p >= N_FULL and p % B != 0]
    samp = {1: [], 2: [], 3: []}
    for p in allp[::17]:
        for r in var_check_all(p, B):
            if r.get("Tpred") is not None and len(samp[r["m"]]) < 50:
                samp[r["m"]].append(r)
        if all(len(samp[mm]) >= 50 for mm in (1, 2, 3)):
            break
    for m in (1, 2, 3):
        goods = samp[m]
        cnt = len(goods)
        if not cnt:
            print("   m=%d: в выборке нет пар" % m)
            continue
        okT = sum(1 for r in goods if r["T_ok"])
        okS = sum(1 for r in goods if r["S_ok"])
        maxdev = max(r["Tpred_dev"] for r in goods)
        maxsig = max(abs(r["sigma2_pred"] - r["sigma2_act"]) for r in goods)
        pmax = max(r["p"] for r in goods)
        print("   m=%d: пар %d (max p=%d), T совпало %d/%d, S совпало %d/%d, max|Tpred-round|=%.3g, max|Δsigma^2|=%.3g"
              % (m, cnt, pmax, okT, cnt, okS, cnt, maxdev, maxsig))
    print()


# ------------------------------------------------------------ примеры статей ---


def section_examples():
    print("=" * 78)
    print("СЕКЦИЯ 4: примеры из статей")
    print("=" * 78)
    # 2606, пример 1: p=1609, b=10 -> S=801, T=4917
    p, b = 1609, 10
    fac = factorize(p - 1)
    l = mult_order(b % p, p, fac)
    S, T = digits_sums(b, p, l)
    print("p=1609, b=10: l=ord=%d, S_act=%d (статья: 801), T_act=%d (статья: 4917)"
          % (l, S, T))
    r = next((x for x in var_check_all(p, b) if x["m"] == 3), None)
    if r:
        print("   T0=%.0f (статья 45804), T1=%.6f (статья 504)" % (float(r["T0"]), r["T1"].real))
        if "T2" in r:
            print("   T2=(%.6f%+.6fj) (статья 240+408i), [T2]0=%.6f (статья 240)"
                  % (r["T2"].real, r["T2"].imag, r["T20"]))
        if "T30" in r:
            print("   [B_chi3]0=%.6f (статья -23), [T3]0=%.6f (статья -1863)"
                  % (r["B3_0"].real, r["T30"].real))
        print("   T_pred=%d, sigma2=%.6f" % (r["Tpred_int"], r["sigma2_act"]))
    # 2606, пример 2: p=601, b=12 -> S=330, T=2402
    p2, b2 = 601, 12
    l2 = mult_order(b2 % p2, p2, factorize(p2 - 1))
    S2, T2v = digits_sums(b2, p2, l2)
    print("p=601, b=12: l=ord=%d, S_act=%d (статья: 330), T_act=%d (статья: 2402)"
          % (l2, S2, T2v))
    # маленький пример нечётного l: p=37, b=10 (l=3)
    p3, b3 = 37, 10
    l3 = mult_order(b3 % p3, p3, factorize(p3 - 1))
    S3, T3 = digits_sums(b3, p3, l3)
    H = subgroup_elements(b3 % p3, p3, l3)
    Hs = sum(H)
    g = primitive_root(p3, factorize(p3 - 1))
    g2 = pow(g, (p3 - 1) // (2 * l3), p3)
    Gs = sum(subgroup_elements(g2, p3, 2 * l3))
    Ev = Fraction(2 * Hs - Gs, p3)
    print("p=37, b=10: l=%d (нечёт), S=%d, E=%s, (b-1)(l+E)/2=%s"
          % (l3, S3, Ev, Fraction(b3 - 1, 2) * (l3 + Ev)))
    # X-сумма (наш DFT-3) vs S (Girstmair) на общем примере p=13, b=10
    p4, b4 = 13, 10
    l4 = mult_order(b4 % p4, p4, factorize(p4 - 1))
    r = 1
    digs = []
    for _ in range(l4):
        digs.append((b4 * r) // p4)
        r = (b4 * r) % p4
    X4 = sum(d * ((-1) ** i) for i, d in enumerate(digs))
    S4 = sum(digs)
    print("p=13, b=10: l=%d, цифры=%s, S=%d (среднее=%.3f), X=sum d_i(-1)^i=%d"
          % (l4, "".join(map(str, digs)), S4, S4 / l4, X4))
    print()


# ------------------------------------------------------------------- main ---


def main():
    sec = sys.argv[1] if len(sys.argv) > 1 else "all"
    if sec in ("mean", "all"):
        section_mean()
    if sec in ("bern", "all"):
        section_bern()
    if sec in ("var", "all"):
        section_var()
    if sec in ("examples", "all"):
        section_examples()


if __name__ == "__main__":
    main()
