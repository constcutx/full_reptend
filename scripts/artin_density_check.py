#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
artin_density_check.py — эмпирическая проверка плотности Артина для
full-reptend простых (ath/research; раздел статьи «плотность Артина эмпирически»).

Full-reptend prime по базе b: простое p, gcd(p, b) = 1 и ord_p(b) = p - 1
(период разложения 1/p в системе счисления с основанием b равен p-1).

Критерий (без вычисления порядка явно):
    ord_p(b) = p-1  <=>  для каждого простого q | (p-1):  b^((p-1)/q) != 1 (mod p).

Гипотеза Артина (неспециальные базы: не квадраты и не точные степени):
доля таких простых в [2, x] стремится к
    C = prod_{q prime} (1 - 1/(q(q-1))) = 0.3739558136192023...

Запуск:
    python3 artin_density_check.py                      # limit=10^6, все базы
    python3 artin_density_check.py 10000000 2 3 5 10    # свой предел и набор баз

Скрипт пишет только в stdout (файлы не создаёт).
"""

import sys
import time
from bisect import bisect_right
from math import isqrt, sqrt

C_ARTIN_REF = 0.3739558136192023  # известное значение (Moree, survey)

# «неспециальные» базы (не квадраты, не точные степени)
MAIN_BASES = [2, 3, 5, 6, 7, 10, 11, 12, 13, 15, 17, 19, 21, 22, 23]
# квадраты и кубы — изучаем отдельно (спец-случаи гипотезы Артина)
SPECIAL_BASES = [4, 8, 9, 16, 25, 27]


def sieve(limit):
    """Простые числа <= limit (решето Эратосфена на bytearray)."""
    comp = bytearray(limit + 1)
    if limit >= 0:
        comp[0:1] = b"\x01"
    if limit >= 1:
        comp[1:2] = b"\x01"
    for i in range(2, isqrt(limit) + 1):
        if not comp[i]:
            start = i * i
            comp[start::i] = b"\x01" * ((limit - start) // i + 1)
    return [i for i in range(2, limit + 1) if not comp[i]]


def build_spf(limit):
    """SPF[n] — наименьший простой делитель n (numpy-векторизация, если есть)."""
    try:
        import numpy as np
    except Exception:
        np = None
    if np is not None:
        spf = np.arange(limit + 1, dtype=np.int32)
        for i in range(2, isqrt(limit) + 1):
            if int(spf[i]) == i:
                sl = spf[i * i::i]
                sl[sl == np.arange(i * i, limit + 1, i, dtype=np.int32)] = i
        return spf
    spf = list(range(limit + 1))
    for i in range(2, isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def distinct_prime_factors(m, spf):
    """Различные простые делители m (по таблице SPF)."""
    fs = []
    while m > 1:
        q = int(spf[m])
        fs.append(q)
        while m % q == 0:
            m //= q
    return fs


def pow10label(n):
    if n in (0, 1):
        return str(n)
    s = str(n)
    if s[0] == "1" and set(s[1:]) == {"0"}:
        return "1e%d" % (len(s) - 1)
    return s


def rng_label(lo, hi):
    return "[%s,%s)" % (pow10label(lo), pow10label(hi))


def is_prime(n):
    if n < 2:
        return False
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def diag(limit, bases_d, qs):
    """Локальные факторы: P(b^((p-1)/q) = 1 | q | p-1) для простых q.

    В модели Артина P(q | p-1) = 1/(q-1) и P(fail | q | p-1) = 1/q,
    т.е. вклад q в плотность: 1 - 1/(q(q-1)).
    """
    primes = sieve(limit)
    print("=" * 78)
    print("DIAG: local failure factors, limit = %d" % limit)
    print("=" * 78)
    print("%4s %4s %10s %9s %10s %10s %8s" % (
        "b", "q", "N(q|p-1)", "N(fail)", "P(fail)", "1/q", "ratio"))
    for b in bases_d:
        for q in qs:
            n_tot = 0
            n_fail = 0
            for p in primes:
                if p <= b and b % p == 0:
                    continue
                if (p - 1) % q:
                    continue
                n_tot += 1
                if pow(b, (p - 1) // q, p) == 1:
                    n_fail += 1
            pf = n_fail / n_tot if n_tot else 0.0
            print("%4d %4d %10d %9d %10.5f %10.5f %8.3f" % (
                b, q, n_tot, n_fail, pf, 1.0 / q, pf * q if n_tot else 0.0))


def main():
    t0 = time.perf_counter()
    args = sys.argv[1:]

    if args and args[0] == "diag":
        limit_d = int(args[1]) if len(args) > 1 else 10 ** 6
        if len(args) > 2:
            bs = [int(x) for x in args[2:]]
            qs = [2, 3, 5, 7, 11, 13]
        else:
            bs = [5]
            qs = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
        diag(limit_d, bs, qs)
        return
    limit = int(args[0]) if args else 10 ** 6
    if len(args) > 1:
        bases = [int(x) for x in args[1:]]
    else:
        bases = MAIN_BASES + SPECIAL_BASES

    print("=" * 78)
    print("ARTIN DENSITY CHECK: full-reptend primes, empirical density")
    print("=" * 78)
    print("limit = %d" % limit)

    primes = sieve(limit)
    pi_total = len(primes)
    print("pi(limit) = %d" % pi_total)

    # диапазоны [10^k, 10^(k+1))
    bounds = [0]
    p10 = 100
    while p10 < limit:
        bounds.append(p10)
        p10 *= 10
    bounds.append(limit)
    ranges = [(bounds[i], bounds[i + 1]) for i in range(len(bounds) - 1)]
    n_r = len(ranges)

    # константа Артина: частичное произведение (плюс эталонное значение)
    c_part = 1.0
    for q in primes:
        c_part *= 1.0 - 1.0 / (q * (q - 1))
    print("C_Artin (partial product, q<=limit) = %.12f" % c_part)
    print("C_Artin (reference)                  = %.16f" % C_ARTIN_REF)
    C = C_ARTIN_REF

    pi_r = [0] * n_r
    for p in primes:
        pi_r[bisect_right(bounds, p) - 1] += 1
    print("pi per range: " + "  ".join(
        "%s=%d" % (rng_label(lo, hi), pi_r[i]) for i, (lo, hi) in enumerate(ranges)))
    print("generic bases : %s" % [b for b in bases if b not in SPECIAL_BASES])
    print("special bases : %s" % [b for b in bases if b in SPECIAL_BASES])

    spf = build_spf(limit)
    print("spf ready (%.2f s); main loop..." % (time.perf_counter() - t0))

    counts = [[0] * n_r for _ in bases]
    fr_sets = {b: set() for b in bases}
    npr = len(primes)
    for idx, p in enumerate(primes):
        m = p - 1
        qs = distinct_prime_factors(m, spf) if m > 1 else []
        ri = bisect_right(bounds, p) - 1
        for bi, b in enumerate(bases):
            if p <= b and b % p == 0:
                continue  # gcd(p,b) > 1 — порядок не определён
            ok = True
            for q in qs:
                if pow(b, m // q, p) == 1:
                    ok = False
                    break
            if ok:
                counts[bi][ri] += 1
                fr_sets[b].add(p)
        if idx % 200000 == 199999:
            print("  ... %d/%d primes (%.1f s)" % (idx + 1, npr, time.perf_counter() - t0))

    print("main loop done (%.2f s)" % (time.perf_counter() - t0))

    # ---------------- ТОТАЛЫ ----------------
    sig_tot = sqrt(pi_total * C * (1.0 - C))
    print()
    print("-" * 78)
    print("TOTALS per base (p < %d)" % limit)
    print("-" * 78)
    print("%4s %7s %9s %11s %9s %7s %7s" % ("b", "FR", "density", "dev_abs", "dev_rel%", "z", "chi2"))
    for bi, b in enumerate(bases):
        N = sum(counts[bi])
        d = N / pi_total
        z = (N - C * pi_total) / sig_tot
        chi2 = sum((counts[bi][i] - C * pi_r[i]) ** 2 / (C * pi_r[i]) for i in range(n_r))
        tag = "  [special]" if b in SPECIAL_BASES else ""
        print("%4d %7d %9.6f %+11.6f %+9.3f %+7.2f %7.1f%s" % (
            b, N, d, d - C, (d - C) / C * 100.0, z, chi2, tag))

    # ---------------- СЧЁТЫ ПО ДИАПАЗОНАМ ----------------
    print()
    print("-" * 78)
    print("FR counts per range: value = FR / pi(range)")
    print("-" * 78)
    print("%4s " % "b" + " ".join("%13s" % rng_label(lo, hi) for lo, hi in ranges) + " %9s" % "TOTAL")
    for bi, b in enumerate(bases):
        cells = " ".join("%13s" % ("%d/%d" % (counts[bi][i], pi_r[i])) for i in range(n_r))
        print("%4d %s %9d" % (b, cells, sum(counts[bi])))

    # ---------------- ПЛОТНОСТИ ПО ДИАПАЗОНАМ ----------------
    print()
    print("-" * 78)
    print("DENSITY per range (FR/pi)")
    print("-" * 78)
    print("%4s " % "b" + " ".join("%12s" % rng_label(lo, hi) for lo, hi in ranges) + " %10s" % "TOTAL")
    for bi, b in enumerate(bases):
        cells = " ".join("%12.5f" % (counts[bi][i] / pi_r[i]) for i in range(n_r))
        print("%4d %s %10.6f" % (b, cells, sum(counts[bi]) / pi_total))

    # ---------------- z ПО ДИАПАЗОНАМ (ключевые базы) ----------------
    key = [b for b in [2, 3, 5, 6, 7, 10, 11, 13] if b in bases]
    if key:
        print()
        print("-" * 78)
        print("z per range for key bases: z = (FR - C*pi)/sqrt(pi*C*(1-C))")
        print("-" * 78)
        print("%4s " % "b" + " ".join("%9s" % rng_label(lo, hi) for lo, hi in ranges))
        for b in key:
            bi = bases.index(b)
            cells = []
            for i in range(n_r):
                E = C * pi_r[i]
                cells.append("%+9.2f" % ((counts[bi][i] - E) / sqrt(E * (1.0 - C))))
            print("%4d " % b + " ".join(cells))

    # ---------------- ПУЛ по неспециальным базам ----------------
    gen = [b for b in bases if b not in SPECIAL_BASES]
    if gen:
        print()
        print("-" * 78)
        print("POOLED over %d generic bases" % len(gen))
        print("-" * 78)
        print("%-13s %11s %11s %10s %9s %8s" % ("range", "FR_pooled", "M*pi", "density", "dev_rel%", "z"))
        tot = 0
        for i, (lo, hi) in enumerate(ranges):
            Np = sum(counts[bi][i] for bi, b in enumerate(bases) if b in gen)
            Mpi = len(gen) * pi_r[i]
            d = Np / Mpi if Mpi else 0.0
            z = (Np - C * Mpi) / sqrt(Mpi * C * (1.0 - C)) if Mpi else 0.0
            tot += Np
            print("%-13s %11d %11d %10.5f %+9.3f %+8.2f" % (
                rng_label(lo, hi), Np, Mpi, d, (d - C) / C * 100.0, z))
        Np = tot
        Mpi = len(gen) * pi_total
        d = Np / Mpi
        z = (Np - C * Mpi) / sqrt(Mpi * C * (1.0 - C))
        print("%-13s %11d %11d %10.5f %+9.3f %+8.2f" % ("TOTAL", Np, Mpi, d, (d - C) / C * 100.0, z))

    # ---------------- НАКОПЛЕННАЯ ПЛОТНОСТЬ ----------------
    if key:
        print()
        print("-" * 78)
        print("CUMULATIVE density up to x (key bases)")
        print("-" * 78)
        print("%4s " % "b" + " ".join("%9s" % rng_label(0, bounds[i + 1]) for i in range(n_r)))
        for b in key:
            bi = bases.index(b)
            row = []
            cum = 0
            cum_pi = 0
            for i in range(n_r):
                cum += counts[bi][i]
                cum_pi += pi_r[i]
                row.append("%9.5f" % (cum / cum_pi))
            print("%4d " % b + " ".join(row))

    # ---------------- СПЕЦИАЛЬНЫЕ БАЗЫ ----------------
    print()
    print("-" * 78)
    print("SPECIAL BASES (squares / perfect powers)")
    print("-" * 78)
    if 4 in bases:
        print("b=4  (2^2): FR count = %d   [теория: 0 — 4 — квадрат]" % len(fr_sets[4]))
    if 9 in bases:
        s = sorted(fr_sets[9])
        print("b=9  (3^2): FR count = %d %s   [теория: только тривиальное p=2]" % (
            len(s), s[:6]))
    if 16 in bases:
        print("b=16 (2^4): FR count = %d   [теория: 0]" % len(fr_sets[16]))
    if 25 in bases:
        s = sorted(fr_sets[25])
        print("b=25 (5^2): FR count = %d %s   [теория: только тривиальное p=2]" % (
            len(s), s[:6]))
    if 8 in bases and 2 in bases:
        s2, s8 = fr_sets[2], fr_sets[8]
        pred = set(p for p in s2 if (p - 1) % 3 != 0)
        cond = len(pred) / len(s2) if s2 else 0.0
        print("b=8  (2^3): FR = %d;  FR(8) == FR(2) ∩ {3 ∤ p-1}:  %s" % (len(s8), s8 == pred))
        print("     P(3∤p-1 | FR(2)) = %.4f;  FR(8)/FR(2) = %.4f  [эвристика 0.5/(5/6) = 0.6]" % (
            cond, len(s8) / len(s2) if s2 else 0.0))
    if 27 in bases and 3 in bases:
        s3, s27 = fr_sets[3], fr_sets[27]
        pred = set(p for p in s3 if (p - 1) % 3 != 0)
        cond = len(pred) / len(s3) if s3 else 0.0
        print("b=27 (3^3): FR = %d;  FR(27) == FR(3) ∩ {3 ∤ p-1}:  %s" % (len(s27), s27 == pred))
        print("     P(3∤p-1 | FR(3)) = %.4f;  FR(27)/FR(3) = %.4f" % (
            cond, len(s27) / len(s3) if s3 else 0.0))

    # ---------------- КОНТРОЛЬНЫЕ СВЕРКИ ----------------
    print()
    print("-" * 78)
    # ---------------- СПЕЦ-ПОПРАВКА: ПРОСТЫЕ БАЗЫ b ≡ 1 (mod 4) ----------------
    # Для простого b ≡ 1 (mod 4): при p ≡ 1 (mod b) квадратичный закон взаимности
    # даёт (b/p) = (p/b) = 1, т.е. b — вычет. Поэтому событие отказа q=b
    # (b | p-1 и b^((p-1)/b) = 1) ВЛОЖЕНО в событие отказа q=2 (b — невычет).
    # Условие q=b избыточно: delta(b) = C / (1 - 1/(b(b-1))) = C*b(b-1)/(b(b-1)-1).
    print()
    print("-" * 78)
    print("CORRECTED expectation for prime bases b ≡ 1 (mod 4): delta = C*b(b-1)/(b(b-1)-1)")
    print("-" * 78)
    for b in bases:
        if b in SPECIAL_BASES or not is_prime(b) or b % 4 != 1:
            continue
        bi = bases.index(b)
        N = sum(counts[bi])
        kappa = b * (b - 1) / (b * (b - 1) - 1.0)
        pred = C * kappa
        z = (N - pred * pi_total) / sqrt(pi_total * pred * (1 - pred))
        # прямая проверка механизма: не должно быть p ≡ 1 (mod b) с (b/p) = -1
        viol = 0
        for p in primes:
            if p == b:
                continue
            if (p - 1) % b == 0 and pow(b, (p - 1) // 2, p) != 1:
                viol += 1
        print("  b=%2d: kappa=%.6f  pred=%.6f  obs=%.6f  z=%+.2f  [p≡1 mod %d, (b/p)=-1: %d]" % (
            b, kappa, pred, N / pi_total, z, b, viol))

    print("CROSS-CHECKS")
    print("-" * 78)
    if limit == 10 ** 6:
        print("pi(1e6) = %d  (known 78498)  %s" % (pi_total, "OK" if pi_total == 78498 else "MISMATCH!"))
    if limit == 10 ** 7:
        print("pi(1e7) = %d  (known 664579) %s" % (pi_total, "OK" if pi_total == 664579 else "MISMATCH!"))
    if 2 in bases:
        print("FR(2) = %d  [перепись H-LC в hlc_full_progress.log: 29341]" % len(fr_sets[2]))
        print("  first FR(2): %s" % sorted(fr_sets[2])[:12])
        print("  [OEIS A001122: 3, 5, 11, 13, 19, 29, 37, 53, 59, 61, 67, 83, ...]")
    if 10 in bases:
        print("FR(10) = %d  [в kaprekar_multibase_report.md указано 29500]" % len(fr_sets[10]))
        print("  first FR(10): %s" % sorted(fr_sets[10])[:12])
        print("  [OEIS A001913: 7, 17, 19, 23, 29, 47, 59, 61, 97, 109, 113, 131, ...]")

    # ---------------- ПЕРЕСЕЧЕНИЯ ----------------
    print()
    print("-" * 78)
    print("PAIRWISE OVERLAPS  FR(b1) ∩ FR(b2)  [ожидание при независимости: |A||B|/pi]")
    print("-" * 78)
    for b1, b2 in [(2, 3), (2, 5), (2, 7), (2, 10), (3, 5), (5, 10), (10, 13), (2, 8), (2, 4)]:
        if b1 in bases and b2 in bases:
            A, B = fr_sets[b1], fr_sets[b2]
            inter = len(A & B)
            exp = len(A) * len(B) / pi_total
            print("  b1=%2d b2=%2d: inter=%6d  exp=%8.1f  ratio=%.3f" % (
                b1, b2, inter, exp, inter / exp if exp else 0.0))

    print()
    print("total time: %.2f s" % (time.perf_counter() - t0))


if __name__ == "__main__":
    main()
