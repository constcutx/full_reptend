#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Численная проверка «class number case» b = 24 по статье
    K. Girstmair, "Digit frequencies and class numbers", arXiv:2606.04512v1 (2026).

Что проверяем (точные формулы статьи)
-------------------------------------
p > 3 простое, p ∤ 24, m = ord_p(24) = (p−1)/2; n_{24,k} — частоты цифр
периода 1/p в базе 24 (k = 0..23):

  (4)  n_{24,k} = (1/2) ( |Z ∩ (kp/24, (k+1)p/24)| + delta_{24,k} ),
  (5)  delta_{24,k} = gamma_{24,k+1} − gamma_{24,k},
  (6)  gamma_{24,k} = gamma_{24/d, k/d},  d = gcd(24,k),
       gamma_{24,k} = sum_{1 <= r <= kp/24} chi(r),   chi(r) = (r/p),
  (8)  p == 3 mod 4:  gamma_{b,k} = h(-p) + (chi(b)/phi(b)) sum_{psi in X_b^+} psi(kp) B_{chi psi}
       (B_chi = −h(−p), X_b^+ — чётные характеры mod b),
  (9)  p == 1 mod 4:  gamma_{b,k} = −(chi(b)/phi(b)) sum_{psi in X_b^-} psi(kp) B_{chi psi}
       (B_chi = 0, X_b^- — нечётные характеры mod b).

Для b = 24 (самый сложный class number case) статья даёт:

  p == 3 mod 4, (k,24)=1 — формула (13):
    gamma_{24,k} = h(-p) − (chi(6)/8) [ (1−chi(2))(1−chi(3)) h(−p)
                    + psi8+(kp)(1+chi(3)) h(−2p)
                    + psi12+(kp) h(−3p) + psi24+(kp) h(−6p) ],
    где h(m) = число классов Q(sqrt(m)); B_{chi psi8+} = −h(−2p),
    B_{chi psi12+} = −h(−3p), B_{chi psi24+} = −h(−6p).

  p == 1 mod 4, (k,24)=1 — формула (14):
    gamma_{24,k} = (chi(6)/8) [ psi3−(kp)(1+chi(2)) h(−3p) + psi4−(kp)(1+chi(3)) h(−p)
                    + psi8−(kp)(1−chi(3)) h(−2p) + psi24−(kp) h(−6p) ].

Характеры mod 24 (определения статьи, строки 625–636):
  psi8+(3) = −1 (чётный, conductor 8)    => (2/.)
  psi8−(3) = +1 (нечётный, conductor 8)  => (−2/.)
  psi3−(2) = −1 (mod 3), psi4−(3) = −1 (mod 4),
  psi1 — главный; psi12+ = psi3−·psi4− (:= (3/.)), psi24+ = psi3−·psi8−,
  psi24− = psi3−·psi8+.

Для индексов k с gcd(k,24) > 1 используем (6): gamma_{24,k} = gamma_{d,l},
d = 24/gcd(24,k), l = k/gcd(24,k); для d < 24 — тот же class number case
(все характеры mod d, d | 24, квадратичны), формулы получаются из (8)/(9)
с теми же четырьмя числами классов (множители приведения (10)).

Независимые численные методы
----------------------------
* n_{24,k} — напрямую из периода 1/p в базе 24 (деление уголком);
* числа классов h(D) — перебор приведённых примитивных положительно
  определённых бинарных квадратичных форм фундаментальных дискриминантов
  D = −p, −8p, −12p, −24p (p==3 mod 4) и D = −4p, −8p, −3p, −24p (p==1 mod 4);
  т.е. h(Q(sqrt(-p))), h(Q(sqrt(-2p))), h(Q(sqrt(-3p))), h(Q(sqrt(-6p)));
* gamma_{24,k} — независимо как частичная сумма chi(r) (определение);
* сверка delta из цифр с (3): delta_{24,k} = |Q ∩ I_k| − |N ∩ I_k|;
* для выборки простых — независимое вычисление B_{chi psi} по определению
  B_{chi psi} = (1/(24p)) sum_{j=1}^{24p−1} j chi(j) psi(j) и сверка с
  −h(−p), −h(−2p), −h(−3p), −h(−6p) и множителями приведения (10).

Запуск:
    python3 girstmair_b24_check.py [nmax] [--sample S] [--examples]
nmax по умолчанию 10000; S — сколько первых простых каждого случая
проверять B-определением (по умолчанию 30).
"""

from math import gcd, isqrt
import sys
import time

try:
    import numpy as np
    HAVE_NP = True
except ImportError:                                    # pragma: no cover
    np = None
    HAVE_NP = False


# ---------------------------------------------------------------------------
# базовые утилиты
# ---------------------------------------------------------------------------
def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            start = i * i
            sieve[start::i] = bytearray(len(range(start, n + 1, i)))
    return [i for i in range(2, n + 1) if sieve[i]]


def factorize(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            f.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        f.append((n, 1))
    return f


def mult_order(a, p, fac):
    """ord_p(a), fac = факторизация p−1."""
    o = p - 1
    for q, _ in fac:
        while o % q == 0 and pow(a, o // q, p) == 1:
            o //= q
    return o


def legendre(a, p):
    r = a % p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1


def is_squarefree(n):
    if n % 4 == 0:
        return False
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1 if d == 2 else 2
    return True


def is_fundamental_discriminant(D):
    if D >= 0:
        return False
    if D % 4 == 1:
        return is_squarefree(-D)
    if D % 4 == 0:
        m = D // 4
        if m % 4 not in (2, 3):
            return False
        return is_squarefree(-m)
    return False


# ---------------------------------------------------------------------------
# числа классов: приведённые примитивные формы
# ---------------------------------------------------------------------------
def class_number_forms(D):
    """h(D) для D < 0: число приведённых примитивных положительно
    определённых бинарных квадратичных форм [a,b,c] дискриминанта D
    (|b| <= a <= c; b >= 0, если |b| = a или a = c)."""
    if D >= 0:
        raise ValueError("D должно быть < 0")
    if HAVE_NP:
        return _class_number_np(D)
    return _class_number_py(D)


def _class_number_np(D):
    Dabs = -D
    A = isqrt(Dabs // 3)
    while 3 * (A + 1) * (A + 1) <= Dabs:
        A += 1
    while 3 * A * A > Dabs:
        A -= 1
    if A == 0:
        return 0
    a = np.arange(1, A + 1, dtype=np.int64)
    b = np.arange(-A, A + 1, dtype=np.int64)
    aa = a[:, None]
    B = b[None, :]
    num = B * B + Dabs
    mask = (np.abs(B) <= aa) & (num % (4 * aa) == 0)
    C = num // (4 * aa)
    mask &= (C >= aa)
    mask &= ~((B < 0) & ((B == -aa) | (aa == C)))
    mask &= (np.gcd(np.gcd(aa, np.abs(B)), C) == 1)
    return int(mask.sum())


def _class_number_py(D):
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


def selftest_class_numbers():
    """Известные значения h(D) для контроля алгоритма форм."""
    known = {-3: 1, -4: 1, -7: 1, -8: 1, -11: 1, -15: 2, -19: 1, -20: 2,
             -23: 3, -24: 2, -31: 3, -35: 2, -39: 4, -40: 2, -43: 1,
             -47: 5, -52: 2, -55: 4, -56: 4, -67: 1, -71: 7, -163: 1,
             # из примера статьи p=71 (h(-2p), h(-3p), h(-6p)):
             -568: 4, -852: 8, -1704: 24}
    bad = []
    for D, h in known.items():
        got = class_number_forms(D)
        if got != h:
            bad.append((D, h, got))
    return bad


# ---------------------------------------------------------------------------
# характеры mod 24
# ---------------------------------------------------------------------------
def psi1(n):
    return 1


def psi8p(n):
    """psi8+: чётный характер mod 8, psi(3) = −1  (= (2/.))"""
    r = n % 8
    return 1 if r in (1, 7) else -1


def psi8m(n):
    """psi8−: нечётный характер mod 8, psi(3) = +1  (= (−2/.))"""
    r = n % 8
    return 1 if r in (1, 3) else -1


def psi3m(n):
    """psi3− mod 3: psi(2) = −1"""
    return 1 if n % 3 == 1 else -1


def psi4m(n):
    """psi4− mod 4: psi(3) = −1"""
    return 1 if n % 4 == 1 else -1


def psi12p(n):
    """psi12+ = psi3−·psi4−  (= (3/.))"""
    return psi3m(n) * psi4m(n)


def psi24p(n):
    """psi24+ = psi3−·psi8−"""
    return psi3m(n) * psi8m(n)


def psi24m(n):
    """psi24− = psi3−·psi8+"""
    return psi3m(n) * psi8p(n)


# ---------------------------------------------------------------------------
# период цифр 1/p в базе b
# ---------------------------------------------------------------------------
def period_digits(p, b=24):
    digits = []
    r = 1
    while True:
        r *= b
        d = r // p
        r %= p
        digits.append(d)
        if r == 1:
            return digits


# ---------------------------------------------------------------------------
# chi(r) = (r/p), префиксные суммы для gamma по определению
# ---------------------------------------------------------------------------
def chi_prefix(p):
    """Возвращает (chi, pref): chi[r] = (r/p) для r = 0..p−1; pref[j] = sum_{r=1..j} chi[r],
    массив длины p+1 (pref[0] = 0, pref[p] = 0)."""
    if HAVE_NP:
        chi = np.zeros(p, dtype=np.int64)
        k = np.arange(1, (p - 1) // 2 + 1, dtype=np.int64)
        chi[(k * k) % p] = 1
        chi = np.where(chi == 1, 1, -1).astype(np.int64)
        chi[0] = 0
        pref = np.zeros(p + 1, dtype=np.int64)
        pref[1:p] = np.cumsum(chi[1:])      # pref[j] = sum_{r=1..j} chi[r]
        return chi, pref
    chi = [0] * p
    for k in range(1, (p - 1) // 2 + 1):
        chi[(k * k) % p] = 1
    for r in range(1, p):
        if chi[r] != 1:
            chi[r] = -1
    pref = [0] * (p + 1)
    s = 0
    for r in range(1, p):
        s += chi[r]
        pref[r] = s
    return chi, pref


def gamma_direct(k, p, pref):
    """gamma_{24,k} = sum_{r <= kp/24} chi(r) по определению."""
    if k <= 0 or k >= 24:
        return 0
    return int(pref[(k * p) // 24])


# ---------------------------------------------------------------------------
# gamma по формулам статьи (13)/(14) и их частным случаям d | 24
# ---------------------------------------------------------------------------
def _div(a, b):
    assert a % b == 0, ("не делится", a, b)
    return a // b


def gamma_pred(k, p, case, hv, chi2, chi3):
    """Предсказание gamma_{24,k}.

    case == 3 — p == 3 mod 4 (формула (13)); case == 1 — p == 1 mod 4 ((14)).
    hv = (h(−p), h(−2p), h(−3p), h(−6p)); chi2 = (2/p), chi3 = (3/p).
    Для gcd(k,24) > 1 применяется (6) и частные случаи (8)/(9) для d | 24.
    """
    if k <= 0 or k >= 24:
        return 0
    g = gcd(24, k)
    d, l = 24 // g, k // g
    h1, h2, h3, h6 = hv
    lp = l * p                                # сомножитель p не мешает (n mod d)
    chi6 = chi2 * chi3
    if case == 3:
        if d == 2:
            # gamma_{2,1} = −B_chi + chi(2) B_{chi psi1} = (2 − chi(2)) h(−p)
            return _div(h1 * (2 - chi2), 1)
        if d == 3:
            # gamma_{3,l} = h1 − (chi(3)/2)(1−chi(3)) h1
            return _div(h1 * (3 - chi3), 2)
        if d == 4:
            # gamma_{4,l} = h1 − (chi(4)/2)(1−chi(2)) h1 = h1 (1+chi(2))/2
            return _div(h1 * (1 + chi2), 2)
        if d == 6:
            # gamma_{6,l} = h1 − (chi(6)/2)(1−chi(2))(1−chi(3)) h1
            return _div(h1 * (2 - chi6 * (1 - chi2) * (1 - chi3)), 2)
        if d == 8:
            # gamma_{8,l} = h1 − (chi(8)/4)[(1−chi(2))h1 + psi8+(lp) h2]
            return _div(h1 * 4 - chi2 * ((1 - chi2) * h1 + psi8p(lp) * h2), 4)
        if d == 12:
            # gamma_{12,l} = h1 − (chi(12)/4)[(1−chi(2))(1−chi(3))h1 + psi12+(lp) h3]
            return _div(h1 * 4 - chi3 * ((1 - chi2) * (1 - chi3) * h1
                                         + psi12p(lp) * h3), 4)
        if d == 24:
            # формула (13)
            return _div(8 * h1 - chi6 * ((1 - chi2) * (1 - chi3) * h1
                       + psi8p(lp) * (1 + chi3) * h2
                       + psi12p(lp) * h3 + psi24p(lp) * h6), 8)
    else:
        if d == 2:
            # X_2^- пусто
            return 0
        if d == 3:
            # gamma_{3,l} = (chi(3)/2) psi3−(lp) h3
            return _div(chi3 * psi3m(lp) * h3, 2)
        if d == 4:
            # gamma_{4,l} = (chi(4)/2) psi4−(lp) h1
            return _div(psi4m(lp) * h1, 2)
        if d == 6:
            # (10): множитель 1+chi(2)
            return _div(chi6 * psi3m(lp) * (1 + chi2) * h3, 2)
        if d == 8:
            # X_8^- = {psi8−, psi4− (индуцированный)} — ДВА нечётных характера:
            #   B_{chi psi8−} = −h2,  B_{chi psi4−} = −h1 (множитель (10) = 1),
            #   gamma_{8,l} = −(chi(8)/4)[psi8−(lp)(−h2)+psi4−(lp)(−h1)]
            #               = (chi(8)/4)[psi8−(lp) h2 + psi4−(lp) h1]
            return _div(chi2 * (psi8m(lp) * h2 + psi4m(lp) * h1), 4)
        if d == 12:
            return _div(chi6 * (psi3m(lp) * (1 + chi2) * h3
                                + psi4m(lp) * (1 + chi3) * h1), 4)
        if d == 24:
            # формула (14)
            return _div(chi6 * (psi3m(lp) * (1 + chi2) * h3
                                + psi4m(lp) * (1 + chi3) * h1
                                + psi8m(lp) * (1 - chi3) * h2
                                + psi24m(lp) * h6), 8)
    raise ValueError("неизвестный d: %r" % (d,))


# ---------------------------------------------------------------------------
# обобщённые числа Бернулли B_{chi psi} по определению
# ---------------------------------------------------------------------------
def char_table(psi, b):
    tab = np.zeros(b, dtype=np.int64)
    for r in range(b):
        if gcd(r, b) == 1:
            tab[r] = psi(r)
    return tab


def B_chi_psi(p, b, psi, qr):
    """B_{chi psi} = (1/(bp)) sum_{j=1}^{bp−1} j chi(j) psi(j)  (b >= 1).

    psi — характер mod b (значения берутся по j mod b; 0 при gcd(j,b)>1),
    qr — булев массив квадратичных вычетов mod p (qr[0] = False)."""
    js = np.arange(1, b * p, dtype=np.int64)
    chi = np.where(js % p == 0, 0,
                   np.where(qr[js % p], 1, -1)).astype(np.int64)
    pv = char_table(psi, b)[js % b] if b > 1 else np.ones_like(js)
    total = int((js * chi * pv).sum())
    assert total % (b * p) == 0, ("B не целое", p, b, total)
    return total // (b * p)


def B_check(p, hv, chi2, chi3, case, qr):
    """Сверка B_{chi psi} (по определению) с числами классов; возвращает список
    (имя, получено, ожидалось) и список ошибок."""
    h1, h2, h3, h6 = hv
    rows = []
    errs = []
    if case == 3:
        B1 = B_chi_psi(p, 24, psi1, qr)
        rows.append(("B_{chi psi1 mod 24}", B1, (1 - chi2) * (1 - chi3) * (-h1)))
        B8 = B_chi_psi(p, 24, psi8p, qr)
        Bp8 = B_chi_psi(p, 8, psi8p, qr)
        rows.append(("B_{chi psi8+} (prim, mod 8)", Bp8, -h2))
        rows.append(("B_{chi psi8+ hat} (mod 24)", B8, (1 + chi3) * (-h2)))
        B12 = B_chi_psi(p, 24, psi12p, qr)
        Bp12 = B_chi_psi(p, 12, psi12p, qr)
        rows.append(("B_{chi psi12+} (prim, mod 12)", Bp12, -h3))
        rows.append(("B_{chi psi12+ hat} (mod 24)", B12, -h3))
        B24 = B_chi_psi(p, 24, psi24p, qr)
        rows.append(("B_{chi psi24+} (mod 24)", B24, -h6))
    else:
        B3 = B_chi_psi(p, 24, psi3m, qr)
        Bp3 = B_chi_psi(p, 3, psi3m, qr)
        rows.append(("B_{chi psi3-} (prim, mod 3)", Bp3, -h3))
        rows.append(("B_{chi psi3- hat} (mod 24)", B3, (1 + chi2) * (-h3)))
        B4 = B_chi_psi(p, 24, psi4m, qr)
        Bp4 = B_chi_psi(p, 4, psi4m, qr)
        rows.append(("B_{chi psi4-} (prim, mod 4)", Bp4, -h1))
        rows.append(("B_{chi psi4- hat} (mod 24)", B4, (1 + chi3) * (-h1)))
        B8 = B_chi_psi(p, 24, psi8m, qr)
        Bp8 = B_chi_psi(p, 8, psi8m, qr)
        rows.append(("B_{chi psi8-} (prim, mod 8)", Bp8, -h2))
        rows.append(("B_{chi psi8- hat} (mod 24)", B8, (1 - chi3) * (-h2)))
        B24 = B_chi_psi(p, 24, psi24m, qr)
        rows.append(("B_{chi psi24-} (mod 24)", B24, -h6))
    for name, got, exp in rows:
        if got != exp:
            errs.append((name, got, exp))
    return rows, errs


# ---------------------------------------------------------------------------
# проверка одного простого
# ---------------------------------------------------------------------------
def check_prime(p, qr, want_B=False):
    """Полная проверка p; возвращает dict с результатами."""
    m = (p - 1) // 2
    case = 3 if p % 4 == 3 else 1
    if case == 3:
        discs = (-p, -8 * p, -12 * p, -24 * p)
    else:
        discs = (-4 * p, -8 * p, -3 * p, -24 * p)
    assert all(is_fundamental_discriminant(D) for D in discs), (p, discs)
    hv = tuple(class_number_forms(D) for D in discs)
    chi2 = legendre(2, p)
    chi3 = legendre(3, p)

    chi, pref = chi_prefix(p)

    dig = period_digits(p, 24)
    assert len(dig) == m, (p, len(dig), m)
    n_dig = [0] * 24
    for d in dig:
        n_dig[d] += 1

    floors = [(k * p) // 24 for k in range(25)]
    # |Z ∩ (kp/24,(k+1)p/24)| — ОТКРЫТЫЙ интервал: при k = 23 правый конец
    # равен p (целое), и его надо исключить.
    def zcount(k):
        hi = floors[k + 1]
        if ((k + 1) * p) % 24 == 0:
            hi -= 1
        return hi - floors[k]
    delta_dig = [2 * n_dig[k] - zcount(k) for k in range(24)]
    # gamma из цифр (телескоп (5)) и gamma по определению — обе стороны
    gam_from_dig = [0] * 25
    s = 0
    for k in range(24):
        s += delta_dig[k]
        gam_from_dig[k + 1] = s
    gam_def = [0] + [gamma_direct(k, p, pref) for k in range(1, 24)] + [0]

    # gamma по формуле
    gam_pred = [gamma_pred(k, p, case, hv, chi2, chi3) for k in range(25)]
    n_pred = []
    for k in range(24):
        dl = gam_pred[k + 1] - gam_pred[k]
        num = zcount(k) + dl
        assert num % 2 == 0, (p, k, num)
        n_pred.append(num // 2)

    out = {
        "p": p, "case": case, "m": m, "h": hv,
        "n_dig": n_dig, "n_pred": n_pred,
        "delta_dig": delta_dig,
        "gam_def": gam_def, "gam_pred": gam_pred, "gam_from_dig": gam_from_dig,
        "floors": floors,
        "chi2": chi2, "chi3": chi3,
        "err_gam_def_vs_dig": [k for k in range(25)
                               if gam_def[k] != gam_from_dig[k]],
        "err_gam_pred_vs_def": [(k, gam_pred[k], gam_def[k])
                                for k in range(25) if gam_pred[k] != gam_def[k]],
        "err_n": [(k, n_pred[k], n_dig[k]) for k in range(24)
                  if n_pred[k] != n_dig[k]],
        "sum_delta": sum(delta_dig),
        "sum_n": sum(n_dig),
    }
    if case == 1:
        out["err_sym"] = [k for k in range(12)
                          if n_dig[k] != n_dig[23 - k]]
        out["err_sym_pred"] = [k for k in range(12)
                               if n_pred[k] != n_pred[23 - k]]
    if want_B:
        rows, errs = B_check(p, hv, chi2, chi3, case, qr)
        out["B_rows"] = rows
        out["B_errs"] = errs
    return out


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    nmax = int(args[0]) if args else 10000
    sample = 30
    if "--sample" in sys.argv:
        sample = int(sys.argv[sys.argv.index("--sample") + 1])
    show_examples = "--examples" in sys.argv

    t0 = time.time()
    print("=" * 78)
    print("Проверка class number case b = 24 (Girstmair, arXiv:2606.04512v1)")
    print("=" * 78)
    bad = selftest_class_numbers()
    print("selftest чисел классов (известные значения):", "OK" if not bad else bad)
    assert not bad

    primes = primes_upto(nmax)
    cases = {3: [], 1: []}
    qr_cache = {}

    def get_qr(p):
        if p not in qr_cache:
            if HAVE_NP:
                q = np.zeros(p, dtype=bool)
                k = np.arange(1, (p - 1) // 2 + 1, dtype=np.int64)
                q[(k * k) % p] = True
            else:
                q = [False] * p
                for k in range(1, (p - 1) // 2 + 1):
                    q[(k * k) % p] = True
            qr_cache[p] = q
        return qr_cache[p]

    all_err_gam = []
    all_err_n = []
    all_err_gam_self = []
    B_checked = {3: 0, 1: 0}
    B_fail = []
    examples = {}
    sum_res = {}

    n_primes_total = 0
    for p in primes:
        if p <= 3:
            continue
        fac = factorize(p - 1)
        if mult_order(24, p, fac) != (p - 1) // 2:
            continue
        n_primes_total += 1
        case = 3 if p % 4 == 3 else 1
        cases[case].append(p)
        want_B = (B_checked[case] < sample)
        res = check_prime(p, get_qr(p), want_B=want_B)
        sum_res[p] = res
        if want_B:
            B_checked[case] += 1
            if res["B_errs"]:
                B_fail.append((p, res["B_errs"]))
        if res["err_gam_pred_vs_def"]:
            all_err_gam.append((p, res["err_gam_pred_vs_def"]))
        if res["err_n"]:
            all_err_n.append((p, res["err_n"]))
        if res["err_gam_def_vs_dig"]:
            all_err_gam_self.append((p, res["err_gam_def_vs_dig"]))
        if p in (71, 149):
            examples[p] = res
        # кэш qr может расти; чистим
        if len(qr_cache) > 8:
            qr_cache.clear()

    dt = time.time() - t0
    print()
    print("Простых p < %d с m = ord_p(24) = (p−1)/2: %d" % (nmax, n_primes_total))
    for case in (3, 1):
        ps = cases[case]
        print("  p == %d mod 4: %4d простых%s" % (
            case, len(ps),
            (", первые: " + ", ".join(map(str, ps[:10])) + ", ...") if ps else ""))
    print("Время: %.1f с" % dt)
    print()
    print("--- (A) delta(из цифр) vs |Q∩I|−|N∩I| (лемма (2)/(3)); "
          "gamma(из цифр) vs gamma(по сумме chi) ---")
    print("    расхождений gamma_def_vs_dig: %d" % len(all_err_gam_self))
    if all_err_gam_self:
        print("    примеры:", all_err_gam_self[:5])
    print()
    print("--- (B) gamma по формулам (13)/(14) [и (6) для нечётных индексов] "
          "против gamma по определению ---")
    print("    расхождений: %d" % len(all_err_gam))
    if all_err_gam:
        for p, errs in all_err_gam[:10]:
            print("    p=%d: %s" % (p, errs[:6]))
    print()
    print("--- (C) частоты n_{24,k}: формула против прямого периода 1/24-разложения ---")
    print("    расхождений: %d" % len(all_err_n))
    if all_err_n:
        for p, errs in all_err_n[:10]:
            print("    p=%d: %s" % (p, errs[:6]))
    print()
    print("--- (D) независимая сверка B_{chi psi} по определению с числами классов ---")
    for case in (3, 1):
        print("    p == %d mod 4: проверено %d простых, ошибок %d" % (
            case, B_checked[case], sum(1 for p, _ in B_fail if p % 4 == case)))
    if B_fail:
        for p, errs in B_fail[:5]:
            print("      p=%d: %s" % (p, errs))
    print()
    print("--- (E) структурные контроли ---")
    for case in (3, 1):
        bad_sum = [p for p in cases[case]
                   if sum_res[p]["sum_delta"] != 0
                   or sum_res[p]["sum_n"] != sum_res[p]["m"]]
        print("    p == %d mod 4: sum_k delta_k = 0 и sum_k n_k = m — "
              "нарушений %d" % (case, len(bad_sum)))
    sym_bad = [p for p in cases[1] if sum_res[p].get("err_sym")]
    sym_bad_pred = [p for p in cases[1] if sum_res[p].get("err_sym_pred")]
    print("    p == 1 mod 4: симметрия n_{24,23−k} = n_{24,k} — "
          "нарушений %d (по цифрам), %d (по формуле)"
          % (len(sym_bad), len(sym_bad_pred)))
    print()

    for p in (71, 149):
        if p not in examples:
            print("ВНИМАНИЕ: p=%d не попало в проверку" % p)
            continue
        r = examples[p]
        print("--- Пример p = %d (case p==%d mod 4) ---" % (p, r["case"]))
        print("    m = %d, h(−p)=%d h(−2p)=%d h(−3p)=%d h(−6p)=%d,"
              " chi(2)=%d chi(3)=%d" % (
                  r["m"], r["h"][0], r["h"][1], r["h"][2], r["h"][3],
                  r["chi2"], r["chi3"]))
        print("    k :  n_dig  n_pred  delta_dig  gamma_pred  gamma_def")
        for k in range(24):
            print("    %2d : %6d %6d %8d %10d %10d" % (
                k, r["n_dig"][k], r["n_pred"][k], r["delta_dig"][k],
                r["gam_pred"][k + 1], r["gam_def"][k + 1]))
        print("    gamma_{24,k} для (k,24)=1 (формула (13)/(14)):")
        for k in (1, 5, 7, 11, 13, 17, 19, 23):
            print("      k=%2d: pred=%4d def=%4d" % (
                k, r["gam_pred"][k], r["gam_def"][k]))
        print("    расхождения n: %s; gamma: %s" % (r["err_n"],
              r["err_gam_pred_vs_def"]))
        if "B_rows" in r:
            print("    B_{chi psi} по определению vs числа классов:")
            for name, got, exp in r["B_rows"]:
                print("      %-28s got=%6d expected=%6d %s" % (
                    name, got, exp, "OK" if got == exp else "FAIL"))
        print()
    print("--- ИТОГ ---")
    verdict = (not all_err_gam and not all_err_n and not all_err_gam_self
               and not B_fail)
    print("все проверки пройдены: %s" % verdict)
    print("(N простых = %d; p==3 mod4: %d, p==1 mod4: %d)" % (
        n_primes_total, len(cases[3]), len(cases[1])))


if __name__ == "__main__":
    main()
