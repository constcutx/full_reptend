#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
K3P6-SCOUT: численная разведка полей K3p = Q(sqrt(-3p)) и K6p = Q(sqrt(-6p)).

Что считаем
-----------
1. Фундаментальные дискриминанты (p простое, p != 2,3):
   D3(p) = -3p   при p == 1 (mod 4)   (Q(sqrt(-3p)),  -3p == 1 mod 4)
   D3(p) = -12p  при p == 3 (mod 4)   (Q(sqrt(-3p)),  -3p == 3 mod 4 -> D = 4*(-3p))
   D6(p) = -24p  всегда                (Q(sqrt(-6p)),  -6p == 2 mod 4 -> D = 4*(-6p))
2. h(D) — числом приведённых положительно определённых бинарных квадратичных
   форм (a,b,c), b^2-4ac = D, |b| <= a <= c, b >= 0 при |b| = a или a = c.
3. Независимая сверка: сумма Дирихле h = -S/|D|, S = sum_{a=1}^{|D|-1} chi_D(a)*a,
   chi_D — символ Кронекера (полный).
4. Сверка с атласом ath/lean/classnos_ref.csv (|D| -> h) и с числами статьи
   arXiv:2606.04512 (p=71: h(-852)=8, h(-1704)=24; p=149: h(-447)=6, h(-3576)=28).
5. Витрины: группировка h3/h6, первые p с "красивыми" значениями, S-суммы
   (для Lean-витрин через decide).
6. Характеры: проверка тождеств
   chi3p(a) = chi4(a)*(a/3)*(a/p)          == (-12p/a)  (p==3 mod 4)
   chi6p(a) = chi4(a)*chi8(a)*(a/3)*(a/p)  == (-24p/a)  (для всех p)
   на полном периоде; квадратичность; chetность (chi(-1) = -1).
7. QR: корень f3 = X^2+3p mod q  <=>  chi3p(q)=1 (q неразветвлённое);
       корень f6 = X^2+6p mod q  <=>  chi6p(q)=1.
8. Сумма Гаусса: tau = sum_{a<M} chi(a)*exp(2 pi i a / M) ~= i*sqrt(M).
9. b=24-домен статьи: p < 500 с ord_p(24) = (p-1)/2 и их (h3,h6).

Запуск: python3 k3p6_recon.py  (из ath/research; быстрый, до p<=500)
"""

from math import gcd, isqrt
import cmath

LIMIT = 500


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            start = i * i
            sieve[start::i] = bytearray(len(range(start, n + 1, i)))
    return [i for i in range(2, n + 1) if sieve[i]]


def jacobi(a, n):
    """Jacobi symbol (a/n), n>0 нечётное."""
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def kronecker(a, n):
    """Символ Кронекера (a/n) для n != 0 (n может быть чётным/отрицательным)."""
    if n == 0:
        return 1 if a in (1, -1) else 0
    if n < 0:
        if a < 0:
            return -kronecker(a, -n)
        return kronecker(a, -n)
    # n > 0
    if n == 1:
        return 1
    e = 0
    while n % 2 == 0:
        n //= 2
        e += 1
    sym2 = 1
    if e:
        if a % 2 == 0:
            return 0
        sym2 = 1 if a % 8 in (1, 7) else -1
        if e % 2 == 0:
            sym2 = 1
    return sym2 * jacobi(a, n)


def chi_D(D, a):
    """chi_D(a) = (D/a) — символ Кронекера, D в числителе (D<0 фундаментальный)."""
    return kronecker(D, a)


def h_forms2(D):
    """Приведённые формы: |b| <= a <= c, b >= 0 если |b|=a или a=c."""
    h = 0
    a = 1
    while 3 * a * a <= -D:
        b = -a
        while b <= a:
            num = b * b - D
            if num % (4 * a) == 0:
                c = num // (4 * a)
                if c >= a:
                    if (b == -a or a == c) and b < 0:
                        pass
                    else:
                        h += 1
            b += 1
        a += 1
    return h


def h_dirichlet(D):
    """h = -S/|D|, S = sum_{a=1}^{|D|-1} chi_D(a)*a (независимый контроль)."""
    M = -D
    S = 0
    for a in range(1, M):
        S += chi_D(D, a) * a
    assert (-S) % M == 0, (D, S)
    return (-S) // M


def chi3p(a, p):
    """chi_{D3}(a) = (D3/a), D3 = -12p при p==3 mod 4, -3p при p==1 mod 4.
    p==3 mod 4:  chi = chi4(a)*(a/3)*(a/p);
    p==1 mod 4:  chi = (a/3)*(a/p)."""
    l3 = 0 if a % 3 == 0 else (1 if a % 3 == 1 else -1)
    lp = 0 if a % p == 0 else (1 if pow(a % p, (p - 1) // 2, p) == 1 else -1)
    if p % 4 == 3:
        c4 = 0 if a % 2 == 0 else (1 if a % 4 == 1 else -1)
        return c4 * l3 * lp
    return l3 * lp


def chi6p(a, p):
    """chi_{D6}(a) = (-24p/a), D6 = -24p.
    p==3 mod 4:  chi = chi4(a)*chi8(a)*(a/3)*(a/p)  (= chi_{-8}(a)*(a/3)*(a/p));
    p==1 mod 4:  chi = chi8(a)*(a/3)*(a/p)."""
    if a % 2 == 0:
        c8 = 0
    else:
        c8 = 1 if a % 8 in (1, 7) else -1
    l3 = 0 if a % 3 == 0 else (1 if a % 3 == 1 else -1)
    lp = 0 if a % p == 0 else (1 if pow(a % p, (p - 1) // 2, p) == 1 else -1)
    if p % 4 == 3:
        c4 = 0 if a % 2 == 0 else (1 if a % 4 == 1 else -1)
        return c4 * c8 * l3 * lp
    return c8 * l3 * lp


def ord_p(a, p):
    """ord_p(a)."""
    if a % p == 0:
        return None
    o = p - 1
    x = 1
    for k in range(1, p):
        x = x * a % p
        if x == 1:
            return k
    return None


def main():
    P = [p for p in primes_upto(LIMIT) if p not in (2, 3)]

    # --- 0. Атлас classnos_ref.csv
    ref = {}
    with open("/home/cc/src/wmw/ath/lean/classnos_ref.csv") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(",")
            if len(parts) == 2:
                try:
                    n, h = int(parts[0]), int(parts[1])
                    ref[n] = h
                except ValueError:
                    pass
    print("# атлас classnos_ref.csv: %d записей (|D| -> h)" % len(ref))

    rows = []
    for p in P:
        if p % 4 == 1:
            D3 = -3 * p
        else:
            D3 = -12 * p
        D6 = -24 * p
        h3 = h_forms2(D3)
        h6 = h_forms2(D6)
        rows.append((p, p % 4, D3, h3, D6, h6))

    # --- 1. сверка приведённых форм с Дирихле (все p, |D|<=12000)
    bad = 0
    for (p, m4, D3, h3, D6, h6) in rows:
        if h_dirichlet(D3) != h3 or h_dirichlet(D6) != h6:
            bad += 1
            print("MISMATCH Dirichlet p=%d D3=%d h3=%d h6=%d" % (p, D3, h3, h6))
    print("# сверка форм vs Дирихле: расхождений = %d (из %d p)" % (bad, len(rows)))

    # --- 2. сверка с атласом
    bad2 = 0
    for (p, m4, D3, h3, D6, h6) in rows:
        for D, h in ((D3, h3), (D6, h6)):
            if -D in ref and ref[-D] != h:
                bad2 += 1
                print("MISMATCH ref: |D|=%d ref=%d our=%d" % (-D, ref[-D], h))
    print("# сверка с атласом: расхождений = %d" % bad2)

    # --- 3. сверка с примером статьи arXiv:2606.04512
    for p, exp3, exp6 in ((71, 8, 24), (149, 14, 28)):
        D3 = -3 * p if p % 4 == 1 else -12 * p
        D6 = -24 * p
        got = (h_forms2(D3), h_forms2(D6))
        print("# статья p=%d: D3=%d D6=%d получено %s, ожидалось %s %s"
              % (p, D3, D6, got, (exp3, exp6), "OK" if got == (exp3, exp6) else "FAIL"))

    # --- 4. таблица
    print()
    print("| p | p mod 4 | D3 | h(-3p) | D6 | h(-6p) | B24-домен |")
    print("|---:|---:|---:|---:|---:|---:|:--:|")
    b24 = []
    for (p, m4, D3, h3, D6, h6) in rows:
        op = ord_p(24 % p, p)
        indom = "да" if op == (p - 1) // 2 else ""
        if indom:
            b24.append((p, m4, D3, h3, D6, h6))
        print("| %d | %d | %d | %d | %d | %d | %s |" % (p, m4, D3, h3, D6, h6, indom))

    # --- 5. витрины: группировка по (h3,h6), первые представители; только p==3 mod 4
    print()
    print("## Витрины p == 3 mod 4 (первые представители по (h3,h6))")
    seen = {}
    for (p, m4, D3, h3, D6, h6) in rows:
        if m4 != 3:
            continue
        key = (h3, h6)
        if key not in seen:
            seen[key] = (p, D3, D6, D3 * h3, D6 * h6)
    for key in sorted(seen):
        p, D3, D6, S3, S6 = seen[key]
        print("h3=%d h6=%d : first p=%d (D3=%d D6=%d; S3=%d S6=%d)"
              % (key[0], key[1], p, D3, D6, S3, S6))

    print()
    print("## Витрины p == 1 mod 4 (первые представители по (h3,h6))")
    seen1 = {}
    for (p, m4, D3, h3, D6, h6) in rows:
        if m4 != 1:
            continue
        key = (h3, h6)
        if key not in seen1:
            seen1[key] = (p, D3, D6, D3 * h3, D6 * h6)
    for key in sorted(seen1):
        p, D3, D6, S3, S6 = seen1[key]
        print("h3=%d h6=%d : first p=%d (D3=%d D6=%d; S3=%d S6=%d)"
              % (key[0], key[1], p, D3, D6, S3, S6))

    # --- 6. сверка характеров на полном периоде и пара (чётность)
    print()
    badc = 0
    for (p, m4, D3, h3, D6, h6) in rows:
        M3 = -D3
        M6 = -D6
        for a in range(1, M3):
            lhs = chi_D(D3, a)
            rhs = chi3p(a, p)
            if lhs != rhs:
                badc += 1
                if badc < 5:
                    print("chi3p mismatch p=%d a=%d lhs=%d rhs=%d" % (p, a, lhs, rhs))
        for a in range(1, M6):
            if chi_D(D6, a) != chi6p(a, p):
                badc += 1
                if badc < 5:
                    print("chi6p mismatch p=%d a=%d lhs=%d rhs=%d"
                          % (p, a, chi_D(D6, a), chi6p(a, p)))
    print("# сверка chi-тождеств по полному периоду: расхождений = %d" % badc)

    # чётность: chi(-1) = -1
    badp = 0
    for (p, m4, D3, h3, D6, h6) in rows:
        if chi3p(-1, p) != -1 or chi6p(-1, p) != -1:
            badp += 1
    print("# chi_D(-1) = -1 (нечётность, D<0): нарушений = %d" % badp)

    # --- 7. QR: корень f3/f6 mod q  <=>  chi(q) = 1
    print()
    badqr = 0
    for (p, m4, D3, h3, D6, h6) in rows[:30]:
        if m4 != 3:
            continue
        for q in primes_upto(40):
            if q in (2, 3, p):
                continue
            # f3 = X^2+3p mod q
            r3 = any((x * x + 3 * p) % q == 0 for x in range(q))
            e3 = chi3p(q, p) == 1
            r6 = any((x * x + 6 * p) % q == 0 for x in range(q))
            e6 = chi6p(q, p) == 1
            if r3 != e3 or r6 != e6:
                badqr += 1
                if badqr < 8:
                    print("QR mismatch p=%d q=%d r3=%s chi3=%d r6=%s chi6=%d"
                          % (p, q, r3, chi3p(q, p), r6, chi6p(q, p)))
    print("# QR-сверка (p==3 mod 4, p<40, q<40): расхождений = %d" % badqr)

    # --- 8. Гауссова сумма tau = sum chi(a) e^{2 pi i a/M} ~= i sqrt(M)
    print()
    print("# сумма Гаусса tau(chi_D) (ожидается i*sqrt(M)):")
    for (p, m4, D3, h3, D6, h6) in [r for r in rows if r[0] in (7, 11, 19, 71)]:
        for (D, M) in ((D3, -D3), (D6, -D6)):
            s = 0j
            for a in range(1, M):
                s += chi_D(D, a) * cmath.exp(2j * cmath.pi * a / M)
            print("  p=%d D=%d M=%d tau=%.6f%+.6fj  i*sqrt(M)=%.6f%+.6fj"
                  % (p, D, M, s.real, s.imag, 0.0, M ** 0.5))

    # --- 9. b=24-домен: список p == 3 mod 4, p < 500, ord_p(24)=(p-1)/2
    print()
    print("## b=24-домен (ord_p(24)=(p-1)/2), p<500:")
    for (p, m4, D3, h3, D6, h6) in rows:
        op = ord_p(24 % p, p)
        if op == (p - 1) // 2:
            print("  p=%d (%s mod 4): D3=%d h3=%d; D6=%d h6=%d"
                  % (p, m4, D3, h3, D6, h6))

    # --- 10. genus-теория (число простых дискриминантных множителей)
    #  D3 = -12p (p==3): (-4)(3)(p) -> 3 множителя -> 4 | h3;
    #  D6 = -24p: (-8)(3)(p) -> 3 множителя -> 4 | h6 (все p);
    #  D3 = -3p (p==1): (-3)(p) -> 2 множителя -> 2 | h3.
    badg = 0
    for (p, m4, D3, h3, D6, h6) in rows:
        if m4 == 3 and h3 % 4 != 0:
            badg += 1
            print("genus mismatch: p=%d D3=%d h3=%d" % (p, D3, h3))
        if h6 % 4 != 0:
            badg += 1
            print("genus mismatch: p=%d D6=%d h6=%d" % (p, D6, h6))
    print("# genus: p==3 -> 4|h3; все p -> 4|h6: нарушений = %d" % badg)
    badg2 = sum(1 for (p, m4, D3, h3, D6, h6) in rows if m4 == 1 and h3 % 2 != 0)
    print("# genus: p==1 -> 2|h3: нарушений = %d" % badg2)


if __name__ == "__main__":
    main()
