#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
var_th2_check.py — VAR-TH2: точная проверка Теоремы 2 Girstmair и поиск структуры corr(b,p).

Статья: K. Girstmair, "On the variance of the digits of 1/p", arXiv:2601.08416v3
(Ramanujan J. 70 (2026), Art. 27). Случай p = 1 (mod 4), ord_p(b) = (p-1)/2:

    sigma^2 = T(b,p) + (2b/(p-1)) * corr(b,p),

    corr(b,p) = sum_{d|b} chi(d)/phi(d) * sum_{psi in X_d^-}
                conj(psi)(p) * B_{chi psi} * B_{conj psi},                 (4)

    chi          = Legendre symbol mod p (even char),
    X_d^-        = ODD Dirichlet characters mod d (zero on non-units),
    B_psi        = (1/d) * sum_{k=1}^{d-1} psi(k)*k,                       (модуль d)
    B_{chi psi}  = (1/(p*d)) * sum_{k=1}^{p*d-1} chi(k) psi(k)*k,          (модуль p*d)
    T(b,p)       = 2b*s(p,b)/(p-1) + (b-1)(bp-3b+p+3)/(12(p-1)),
                   s(p,b) = sum_{k=1}^{b-1} ((k/b))((pk/b))   (сумма Дедекинда).

Для непримитивных psi прямое определение с модулем p*d автоматически даёт
эйлеровы множители формулы (5) статьи; это проверяется численно (мосты).

Арифметика ТОЧНАЯ: значения характеров — корни 12-й степени из 1, поле Q(zeta_12)
(базис 1, z, z^2, z^3, z = exp(2*pi*i/12), z^4 = z^2 - 1). Классовые числа —
подсчёт приведённых примитивных положительных бинарных квадратичных форм.

Запуск:  python3 var_th2_check.py [NMAX] [BMAX] [NMAX2]
    NMAX  = 2000  — основной скан простых p < NMAX, p = 1 mod 4, базы b = 2..BMAX
    BMAX  = 12    — базы (обязательны 2..10; 12 — бонус классового случая;
                    b = 11 не поддержана: нужны корни 10-й степени вне Q(zeta_12))
    NMAX2 = 0     — если > 0: доп. скан класс-случая b in {2,3,4,6,8,12} до NMAX2.

Результаты (лог) пишутся в var_th2_check_results.txt рядом со скриптом.
"""

import os
import sys
import time
import itertools
from math import gcd
from fractions import Fraction as F

try:
    import numpy as np
except Exception:                                    # pragma: no cover
    np = None

T0 = time.time()
LOGF = None
OUTPATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "var_th2_check_results.txt")


def log(msg):
    line = "[%7.2fs] %s" % (time.time() - T0, msg)
    print(line, flush=True)
    if LOGF is not None:
        LOGF.write(line + "\n")
        LOGF.flush()


# ---------------------------------------------------------------------------
# §1. Q(zeta_12):  a0 + a1 z + a2 z^2 + a3 z^3,  z = exp(2 pi i /12), z^4 = z^2 - 1
# ---------------------------------------------------------------------------
ZERO = (F(0), F(0), F(0), F(0))
ONE = (F(1), F(0), F(0), F(0))

_POW = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
        (-1, 0, 1, 0), (0, -1, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0),
        (0, 0, -1, 0), (0, 0, 0, -1), (1, 0, -1, 0), (0, 1, 0, -1)]


def zpow(k):
    t = _POW[k % 12]
    return (F(t[0]), F(t[1]), F(t[2]), F(t[3]))


def zadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def zneg(a):
    return (-a[0], -a[1], -a[2], -a[3])


def zsub(a, b):
    return zadd(a, zneg(b))


def zscale(a, c):
    c = F(c)
    return (a[0] * c, a[1] * c, a[2] * c, a[3] * c)


def zmul(a, b):
    r = [F(0)] * 12
    for i in range(4):
        ai = a[i]
        if ai:
            for j in range(4):
                bj = b[j]
                if bj:
                    r[(i + j) % 12] += ai * bj
    # z^4 = z^2 - 1, z^5 = -z+z^3, z^6 = -1, z^7 = -z, z^8 = -z^2,
    # z^9 = -z^3, z^10 = 1 - z^2, z^11 = z - z^3
    return (r[0] - r[4] - r[6] + r[10],
            r[1] - r[5] - r[7] + r[11],
            r[2] + r[4] - r[8] - r[10],
            r[3] + r[5] - r[9] + r[11])


def zconj(a):
    # conj(z) = z^11 = z - z^3 ; conj(z^2) = 1 - z^2 ; conj(z^3) = -z^3
    return (a[0] + a[2], a[1], -a[2], -a[1] - a[3])


def zrat(a):
    """Рациональное значение или None."""
    if a[1] == 0 and a[2] == 0 and a[3] == 0:
        return a[0]
    return None


def zre(a):
    return zscale(zadd(a, zconj(a)), F(1, 2))


def zcomplex(a):
    import cmath
    z = cmath.exp(2j * cmath.pi / 12)
    return complex(a[0]) + a[1] * z + a[2] * z * z + a[3] * z ** 3


def zstr(a):
    r = zrat(a)
    if r is not None:
        return str(r)
    c = zcomplex(a)
    return "%.6f%+.6fi" % (c.real, c.imag)


# ---------------------------------------------------------------------------
# §2. Числа: решето, порядок, Лежандр, Дедекинд, классовые числа
# ---------------------------------------------------------------------------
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
    return [i for i in range(2, n + 1) if spf[i] == i]


def factorize(n, spf):
    f = {}
    while n > 1:
        q = spf[n]
        while n % q == 0:
            n //= q
            f[q] = f.get(q, 0) + 1
    return f


def mult_order(a, p, spf):
    a %= p
    if a == 0:
        return None
    o = p - 1
    for q in factorize(p - 1, spf):
        while o % q == 0 and pow(a, o // q, p) == 1:
            o //= q
    return o


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def qr_table(p):
    qr = [False] * p
    for a in range(1, (p - 1) // 2 + 1):
        qr[(a * a) % p] = True
    return qr


def saw(x):
    """((x)) — пилообразная функция; x — Fraction."""
    if x.denominator == 1:
        return F(0)
    return x - (x.numerator // x.denominator) - F(1, 2)


def dedekind_sum(p, b):
    s = F(0)
    for k in range(1, b):
        s += saw(F(k, b)) * saw(F(p * k, b))
    return s


def T_bp(p, b):
    return (F(2 * b, p - 1) * dedekind_sum(p, b)
            + F((b - 1) * (b * p - 3 * b + p + 3), 12 * (p - 1)))


_CN = {}


def class_number_forms(D):
    """Число приведённых примитивных положительных форм дискриминанта D < 0.
    Для фундаментальных D это h(Q(sqrt(D)))."""
    assert D < 0
    n = -D
    if n in _CN:
        return _CN[n]
    cnt = 0
    a = 1
    while 3 * a * a <= n:
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if gcd(gcd(a, abs(b)), c) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            cnt += 1
        a += 1
    _CN[n] = cnt
    return cnt


def kron2(a):
    """Kronecker (a/2) для нечётного a."""
    a %= 8
    if a in (1, 7):
        return 1
    if a in (3, 5):
        return -1
    return 0


def phi(n):
    r, m, q = n, n, 2
    while q * q <= m:
        if m % q == 0:
            while m % q == 0:
                m //= q
            r -= r // q
        q += 1
    if m > 1:
        r -= r // m
    return r


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


# ---------------------------------------------------------------------------
# §3. Характеры Дирихле mod d (d <= 16), значения в Q(zeta_12)
#     expo[r] = e, если psi(r) = zeta_12^e (r — единица), иначе None.
# ---------------------------------------------------------------------------
_UNIT_STRUCT = {
    2:  ([1], [], {1: ()}),
    3:  ([1, 2], [2], {1: (0,), 2: (1,)}),
    4:  ([1, 3], [3], {1: (0,), 3: (1,)}),
    5:  ([1, 2, 3, 4], [2], {1: (0,), 2: (1,), 3: (3,), 4: (2,)}),
    6:  ([1, 5], [5], {1: (0,), 5: (1,)}),
    7:  ([1, 2, 3, 4, 5, 6], [3],
         {1: (0,), 3: (1,), 2: (2,), 6: (3,), 4: (4,), 5: (5,)}),
    8:  ([1, 3, 5, 7], [3, 5], {1: (0, 0), 3: (1, 0), 5: (0, 1), 7: (1, 1)}),
    9:  ([1, 2, 4, 5, 7, 8], [2],
         {1: (0,), 2: (1,), 4: (2,), 8: (3,), 7: (4,), 5: (5,)}),
    10: ([1, 3, 7, 9], [3], {1: (0,), 3: (1,), 9: (2,), 7: (3,)}),
    12: ([1, 5, 7, 11], [5, 7], {1: (0, 0), 5: (1, 0), 7: (0, 1), 11: (1, 1)}),
    13: ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], [2],
         {1: (0,), 2: (1,), 4: (2,), 8: (3,), 3: (4,), 6: (5,), 12: (6,),
          11: (7,), 9: (8,), 5: (9,), 10: (10,), 7: (11,)}),
    14: ([1, 3, 5, 9, 11, 13], [3],
         {1: (0,), 3: (1,), 9: (2,), 13: (3,), 11: (4,), 5: (5,)}),
    15: ([1, 2, 4, 7, 8, 11, 13, 14], [2, 11],
         {1: (0, 0), 2: (1, 0), 4: (2, 0), 8: (3, 0),
          11: (0, 1), 7: (1, 1), 14: (2, 1), 13: (3, 1)}),
    16: ([1, 3, 5, 7, 9, 11, 13, 15], [3, 15],
         {1: (0, 0), 3: (1, 0), 9: (2, 0), 11: (3, 0),
          15: (0, 1), 13: (1, 1), 7: (2, 1), 5: (3, 1)}),
}


def build_chars():
    chars = {}
    for d, (units, gens, dlogs) in _UNIT_STRUCT.items():
        orders = []
        for g in gens:
            o, x = 1, g % d
            while x != 1:
                x = (x * g) % d
                o += 1
            orders.append(o)
        lst = []
        tuples = [()] if not orders else list(itertools.product(*[range(o) for o in orders]))
        for js in tuples:
            expo = [None] * d
            for r in units:
                e = 0
                for j, a, o in zip(js, dlogs[r], orders):
                    e += j * a * (12 // o)
                expo[r] = e % 12
            odd = (d > 2) and (expo[d - 1] == 6)     # psi(-1) = -1
            lst.append({'expo': expo, 'odd': odd, 'js': js})
        chars[d] = lst
    return chars


CHARS = build_chars()


def odd_chars(d):
    return [c for c in CHARS[d] if c['odd']]


def Bpsi(d, ch):
    expo = ch['expo']
    S = [0] * 12
    for k in range(1, d):
        e = expo[k % d]
        if e is not None:
            S[e] += k
    res = ZERO
    for e in range(12):
        if S[e]:
            res = zadd(res, zscale(zpow(e), F(S[e], d)))
    return res


def BchiPsi(p, d, ch, qrn):
    """B_{chi psi} = (1/(p d)) sum_{k=1}^{pd-1} k chi(k) psi(k) — точно."""
    pd = p * d
    expo = ch['expo']
    if np is not None:
        k = np.arange(1, pd, dtype=np.int64)
        a = k % p
        chi = np.where(qrn[a], 1, -1).astype(np.int64)
        chi[a == 0] = 0
        e_arr = np.array([expo[r] if expo[r] is not None else -1
                          for r in range(d)], dtype=np.int64)
        e = e_arr[k % d]
        w = k * chi
        S = [0] * 12
        for ee in range(12):
            m = (e == ee)
            if m.any():
                S[ee] = int(w[m].sum())
    else:
        S = [0] * 12
        for k in range(1, pd):
            a = k % p
            if a == 0:
                continue
            chv = 1 if qrn[a] else -1
            e = expo[k % d]
            if e is not None:
                S[e] += k * chv
    res = ZERO
    for ee in range(12):
        if S[ee]:
            res = zadd(res, zscale(zpow(ee), F(S[ee], pd)))
    return res


# ---------------------------------------------------------------------------
# §4. Цифры и дисперсия
# ---------------------------------------------------------------------------
def digits_and_var(p, b, q):
    c = []
    r = 1
    for _ in range(q):
        r *= b
        d = r // p
        r %= p
        c.append(d)
    assert r == 1, (p, b)
    S = sum(c)
    Q = sum(ci * ci for ci in c)
    var = F(q * Q - S * S, q * q)
    return c, S, Q, var


# ---------------------------------------------------------------------------
# §5. Счётчики проверок
# ---------------------------------------------------------------------------
BRIDGE = {}
HYP = {}
STATS = {}


def bump(dct, name, ok, info=""):
    e = dct.setdefault(name, [0, 0, None])
    e[0] += 1
    if not ok:
        e[1] += 1
        if e[2] is None:
            e[2] = info


_BRIDGED = set()


def check_bridge(p, d, ch, Bcp):
    """Мосты B_{chi psi} <-> классовые числа (для квадратичных psi)."""
    key = (p, d, ch['js'])
    if key in _BRIDGED:
        return
    _BRIDGED.add(key)
    expo = ch['expo']
    r = zrat(Bcp)
    name = None
    exp = None
    if d == 3:
        name = 'B_{chi psi3} = -h(-3p)'
        exp = -class_number_forms(-3 * p)
    elif d == 4:
        name = 'B_{chi psi4} = -h(Q(sqrt(-p))) = -h(-4p) [p=1 mod 4]'
        exp = -class_number_forms(-4 * p)
    elif d == 6:
        name = 'B_{chi psi6} = (1+(2|p))*(-h(-3p))'
        exp = (1 + legendre(2, p)) * (-class_number_forms(-3 * p))
    elif d == 8:
        if expo[3] == 6:
            name = 'B_{chi psi8a} = -h(-4p)  [h(Q(sqrt(-p)))]'
            exp = -class_number_forms(-4 * p)
        else:
            name = 'B_{chi psi8b} = -h(-8p)  [h(Q(sqrt(-2p)))]'
            exp = -class_number_forms(-8 * p)
    elif d == 9:
        if expo[2] == 6:
            name = 'B_{chi psi9(ord2)} = -h(-3p)'
            exp = -class_number_forms(-3 * p)
        else:
            return
    elif d == 12:
        if expo[5] == 6 and expo[7] == 0:
            name = 'B_{chi psi12(lift3)} = (1+(2|p))*(-h(-3p))'
            exp = (1 + legendre(2, p)) * (-class_number_forms(-3 * p))
        elif expo[5] == 0 and expo[7] == 6:
            name = 'B_{chi psi12(lift4)} = (1+(3|p))*(-h(-4p))'
            exp = (1 + legendre(3, p)) * (-class_number_forms(-4 * p))
        else:
            return
    else:
        return
    ok = (r is not None) and (r == F(exp))
    bump(BRIDGE, name, ok,
         "p=%d d=%d js=%s B=%s exp=%s" % (p, d, ch['js'], zstr(Bcp), exp))


# ---------------------------------------------------------------------------
# §6. Скан
# ---------------------------------------------------------------------------
def scan(pmax, blist, spf, tag):
    primes = [p for p in primes_upto(pmax, spf) if p % 4 == 1]
    results = {b: [] for b in blist}
    npairs = 0
    for b in blist:
        divs = [d for d in divisors(b) if d >= 2]
        if any(d not in CHARS for d in divs):
            log("SKIP b=%d (нужны характеры mod %s — нет в Q(zeta_12))"
                % (b, [d for d in divs if d not in CHARS]))
            continue
        oc = {d: odd_chars(d) for d in divs}
        for p in primes:
            if p <= b:
                continue
            if mult_order(b % p, p, spf) != (p - 1) // 2:
                continue
            q = (p - 1) // 2
            c, S, Q, var = digits_and_var(p, b, q)
            T = T_bp(p, b)
            corr = F(p - 1, 2 * b) * (var - T)
            if np is not None:
                qrn = np.array(qr_table(p))
            else:
                qrn = qr_table(p)
            corr_c = ZERO
            for d in divs:
                ph = phi(d)
                chid = legendre(d % p, p)
                for ch in oc[d]:
                    Bcp = BchiPsi(p, d, ch, qrn)
                    Bp = Bpsi(d, ch)
                    psibar = zpow((-ch['expo'][p % d]) % 12)
                    term = zscale(zmul(zmul(psibar, Bcp), zconj(Bp)),
                                  F(chid, ph))
                    corr_c = zadd(corr_c, term)
                    check_bridge(p, d, ch, Bcp)
            r = zrat(corr_c)
            ok = (r is not None) and (r == corr)
            row = {'p': p, 'S': S, 'Q': Q, 'var': var, 'T': T,
                   'corr': corr, 'corr_c': corr_c, 'ok': ok}
            results[b].append(row)
            npairs += 1
            if not ok:
                log("MISMATCH p=%d b=%d: corr=%s  char-side=%s"
                    % (p, b, corr, zstr(corr_c)))
    STATS[('Thm2', tag)] = [npairs, 0, None]
    log("scan[%s]: p<%d, p=1 mod 4: %d primes; pairs (p,b) = %d"
        % (tag, pmax, len(primes), npairs))
    for b in blist:
        rows = results[b]
        if not rows:
            continue
        good = sum(1 for r in rows if r['ok'])
        STATS[('Thm2', tag)][1] += (len(rows) - good)
        log("  b=%2d: %4d пар, Thm2 точно %4d, mismatch %d"
            % (b, len(rows), good, len(rows) - good))
    return results


# ---------------------------------------------------------------------------
# §7. Гипотезы/замкнутые формы для corr(b,p) и мосты
# ---------------------------------------------------------------------------
def check_closed_forms(results, tag):
    for b, rows in sorted(results.items()):
        for row in rows:
            p, corr = row['p'], row['corr']
            if b == 2:
                bump(HYP, '%s b=2: corr=0' % tag, corr == 0, "p=%d" % p)
                bump(HYP, '%s b=2: sigma^2=T(2,p)=1/4' % tag,
                     row['var'] == F(1, 4), "p=%d" % p)
            elif b == 3:
                exp = F(class_number_forms(-3 * p), 6)
                bump(HYP, '%s b=3: corr = h(-3p)/6' % tag, corr == exp,
                     "p=%d corr=%s exp=%s" % (p, corr, exp))
            elif b == 4:
                exp = F(class_number_forms(-4 * p), 4)
                bump(HYP, '%s b=4: corr = h(Q(sqrt(-p)))/4 = h(-4p)/4' % tag,
                     corr == exp, "p=%d corr=%s exp=%s" % (p, corr, exp))
            elif b == 6:
                exp = F(5 if legendre(2, p) == 1 else 1, 6) * class_number_forms(-3 * p)
                bump(HYP, '%s b=6: corr = h(-3p)*[1/6 или 5/6]' % tag,
                     corr == exp, "p=%d corr=%s exp=%s" % (p, corr, exp))
            elif b == 8:
                c8 = legendre(2, p)
                psib = 1 if p % 8 == 1 else -1
                exp = (F(class_number_forms(-4 * p), 4)      # вклад d = 4
                       + F(c8 * class_number_forms(-4 * p), 8)      # d = 8, psi8a
                       + F(c8 * psib * class_number_forms(-8 * p), 4))  # d = 8, psi8b
                bump(HYP, '%s b=8: corr = h(-4p)/4 + chi8*h(-4p)/8 + chi8*psib*h(-8p)/4' % tag,
                     corr == exp, "p=%d corr=%s exp=%s" % (p, corr, exp))
            elif b == 12:
                chi2 = legendre(2, p)
                coeff = F(1, 6) + F(chi2 * (1 + chi2), 3) + F(1 + chi2, 6)
                exp = coeff * class_number_forms(-3 * p)
                exp += F(1, 4) * class_number_forms(-4 * p)
                if legendre(3, p) == 1:
                    exp += F(class_number_forms(-4 * p), 2)
                bump(HYP, '%s b=12: corr = coeff*h(-3p) + (1/4+[psi3(p)=1]/2)h(-4p)' % tag,
                     corr == exp, "p=%d corr=%s exp=%s" % (p, corr, exp))


def check_b5_closed(results, tag):
    for row in results.get(5, []):
        p = row['p']
        ch5 = [c for c in odd_chars(5) if c['expo'][2] == 3][0]     # psi5(2) = i
        qrn = np.array(qr_table(p)) if np is not None else qr_table(p)
        B5 = BchiPsi(p, 5, ch5, qrn)
        psibar = zpow((-ch5['expo'][p % 5]) % 12)
        w = (F(-3), F(0), F(0), F(1))                                # -3 + i  (i = z^3)
        z = zre(zmul(zmul(psibar, B5), w))
        ee = zrat(zscale(z, F(legendre(5, p), 10)))
        ok = (ee is not None) and (ee == row['corr'])
        bump(HYP, '%s b=5: corr = (chi(5)/10)Re(psibar5(p)B5(-3+i))' % tag,
             ok, "p=%d corr=%s exp=%s" % (p, row['corr'], ee))


def check_cor1_b10(results, tag):
    for row in results.get(10, []):
        p = row['p']
        ch5 = [c for c in odd_chars(5) if c['expo'][2] == 3][0]
        qrn = np.array(qr_table(p)) if np is not None else qr_table(p)
        B5 = BchiPsi(p, 5, ch5, qrn)
        pm = p % 10
        if pm in (1, 9):
            eps = 1 if pm == 1 else -1
            w = (F(-3), F(0), F(0), F(1))                            # -3 + i
            coef = F(6, p - 1)
        elif pm in (3, 7):
            eps = 1 if pm == 3 else -1
            w = (F(7), F(0), F(0), F(1))                             # 7 + i
            coef = F(2, p - 1)
        else:
            raise ValueError(p)
        re = zrat(zre(zmul(B5, w)))
        ok = (re is not None) and (row['var'] == row['T'] + eps * coef * re)
        bump(HYP, '%s b=10: Cor 1 [A]' % tag, ok,
             "p=%d var=%s rhs=%s" % (p, row['var'], row['T'] + eps * coef * (re or 0)))


WITNESSES = {
    (37, 3):   {'var': F(8, 9),   'T': F(2, 3),       'corr': F(4, 3)},
    (373, 10): {'var': F(3205, 372), 'T': F(1019, 124), 'corr': F(37, 5)},
    (13, 10):  {'var': F(115, 12), 'T': F(29, 4),     'corr': F(7, 5)},
    (233, 15): {'var': F(1185, 58), 'T': F(539, 29),  'corr': F(214, 15)},
    (17, 2):   {'var': F(1, 4)},
}


def check_witnesses(results):
    log("=== Витрины (сверка с variance_th2.lean §6) ===")
    for (p, b), w in sorted(WITNESSES.items()):
        rows = [r for r in results.get(b, []) if r['p'] == p]
        if not rows:
            log("  (p=%d, b=%d) — вне скана (b не сканировалась или p>=NMAX)" % (p, b))
            continue
        row = rows[0]
        msg = []
        ok = True
        for key, expect in w.items():
            good = (row[key] == expect)
            ok = ok and good
            msg.append("%s=%s %s" % (key, row[key], "OK" if good else "!= %s FAIL" % expect))
        log("  (p=%d, b=%2d): %s" % (p, b, "; ".join(msg)))
        bump(HYP, 'Lean-витрины §6 variance_th2', ok, "p=%d b=%d" % (p, b))


def control_thm1(pmax, blist, spf):
    """Контроль аппарата: Теорема 1 для p = 3 mod 4 (безусловна в Lean)."""
    primes = [p for p in primes_upto(pmax, spf) if p % 4 == 3]
    cnt = bad = 0
    first = []
    for b in blist:
        for p in primes:
            if p <= b:
                continue
            if mult_order(b % p, p, spf) != (p - 1) // 2:
                continue
            q = (p - 1) // 2
            c, S, Q, var = digits_and_var(p, b, q)
            T = T_bp(p, b)
            h = class_number_forms(-p)
            exp = T - F(((b - 1) ** 2) * h * h, (p - 1) ** 2)
            cnt += 1
            if var != exp:
                bad += 1
                if len(first) < 5:
                    first.append((p, b))
    log("Контроль Thm 1 (p=3 mod 4, b=2..%d, p<%d): пар %d, mismatch %d %s"
        % (max(blist), pmax, cnt, bad, first if first else ""))


def dump_counters(dct, title):
    log("=== %s ===" % title)
    if not dct:
        log("  (пусто)")
        return
    for name in sorted(dct):
        n, bad, ex = dct[name]
        s = "  %-62s checked=%6d  mismatch=%d" % (name, n, bad)
        if ex:
            s += "   first: " + ex
        log(s)


def dump_examples(results, b, n=6):
    rows = results.get(b, [])[:n]
    if not rows:
        return
    log("--- b=%d: первые пары (p, corr) ---" % b)
    for r in rows:
        log("   p=%4d  sigma2=%-12s T=%-12s corr=%s"
            % (r['p'], r['var'], r['T'], r['corr']))


def main():
    global LOGF
    args = sys.argv[1:]
    NMAX = int(args[0]) if len(args) > 0 else 2000
    BMAX = int(args[1]) if len(args) > 1 else 12
    NMAX2 = int(args[2]) if len(args) > 2 else 0
    LOGF = open(OUTPATH, 'w')
    log("var_th2_check.py: NMAX=%d BMAX=%d NMAX2=%d" % (NMAX, BMAX, NMAX2))
    log("квадратичные/классовые числа через приведённые формы; B-числа — точно в Q(zeta_12)")
    spf = sieve_spf(max(NMAX, NMAX2) + 16)

    # внутренние контроли класс-чисел (фундаментальные дискриминанты)
    assert class_number_forms(-111) == 8, class_number_forms(-111)     # Q(sqrt(-111)), disc -111
    assert class_number_forms(-52) == 2, class_number_forms(-52)       # Q(sqrt(-13)), disc -52
    assert class_number_forms(-39) == 4, class_number_forms(-39)       # Q(sqrt(-39)), disc -39
    assert class_number_forms(-164) == 8, class_number_forms(-164)     # Q(sqrt(-41)), disc -164
    assert class_number_forms(-136) == 4, class_number_forms(-136)     # Q(sqrt(-34)), disc -136
    log("контроль h: h(-111)=8, h(-52)=2, h(-39)=4, h(-164)=8, h(-136)=4 — OK")

    blist = [b for b in range(2, BMAX + 1)]
    results = scan(NMAX, blist, spf, 'main')
    check_closed_forms(results, 'main')
    check_b5_closed(results, 'main')
    check_cor1_b10(results, 'main')
    check_witnesses(results)
    control_thm1(NMAX, blist, spf)

    if NMAX2 > 0:
        blist2 = [b for b in (2, 3, 4, 6, 8, 12) if b <= BMAX]
        res2 = scan(NMAX2, blist2, spf, 'ext')
        check_closed_forms(res2, 'ext')
        check_b5_closed(res2, 'ext')
        check_witnesses(res2)

    log("")
    dump_counters(STATS, "Thm 2 (главная формула (4)): пары/нарушения")
    dump_counters(HYP, "Гипотезы/замкнутые формы/витрины")
    dump_counters(BRIDGE, "Мосты B_{chi psi} <-> классовые числа")

    log("")
    log("=== Примеры corr(b,p) ===")
    for b in sorted(results):
        dump_examples(results, b)
        log("")

    log("DONE.")
    LOGF.close()


if __name__ == '__main__':
    main()
