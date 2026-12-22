#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""f2_artin_pairs.py — парные плотности классов F_b (численное исследование корреляций).

F_b = { p простое : gcd(p,b) = 1, ord_p(b) = p - 1 }  («полные» базы b).

Считаем для простых p <= N (по умолчанию N = 2*10^5):
  * |F_b ∩ F_c| / pi(N) для всех 28 пар b<c из MAIN = (2,3,5,6,7,8,10,11);
  * отклонения от наивного ожидания A^2, A = 0.3739558136192023 (константа Артина);
  * контроль-квадраты 4 = 2^2, 9 = 3^2 (теория: для нечётных p квадрат всегда
    проваливает тест q=2: b^((p-1)/2) = a^(p-1) = 1, значит F_4 пусто, F_9 = {2});
  * структурные проверки: (2,8) 8 = 2^3; (2,4); (3,9); произведения
    6 = 2·3, 10 = 2·5 — пары (2,6), (3,6), (2,10), (5,10), (6,10);
  * эталон для независимых пар P2 = prod_q (1 - 2/(q(q-1)) + 1/(q^2(q-1)))
    (Chebotarev: «a,b оба q-степени» независимы), P2 ≈ 1.05·A^2.

Запуск: python3 ath/research/f2_artin_pairs.py [N]
         python3 ath/research/f2_artin_pairs.py diag [N]   # dlog-диагностика пар с 3 и 5
Печатает только в stdout. Отчёт: ath/research/f2_artin_pairs_report.md
"""
import sys
import time
from bisect import bisect_right
from itertools import combinations
from math import isqrt

A_REF = 0.3739558136192023          # константа Артина (Moree, survey)
MAIN = [2, 3, 5, 6, 7, 8, 10, 11]   # 28 пар
CONTROL = [4, 9]                    # квадраты: контроль (ожидание 0)
ALL_BASES = sorted(MAIN + CONTROL)


def sieve(n):
    """Простые числа <= n (решето Эратосфена)."""
    if n < 2:
        return []
    comp = bytearray(n + 1)
    comp[0] = comp[1] = 1
    for i in range(2, isqrt(n) + 1):
        if not comp[i]:
            comp[i * i::i] = b"\x01" * ((n - i * i) // i + 1)
    return [i for i in range(2, n + 1) if not comp[i]]


def build_spf(n):
    """SPF[m] — наименьший простой делитель m."""
    spf = list(range(n + 1))
    for i in range(2, isqrt(n) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def distinct_prime_factors(m, spf):
    fs = []
    while m > 1:
        q = spf[m]
        fs.append(q)
        while m % q == 0:
            m //= q
    return fs


def dlog_bsgs(g, h, p):
    """Дискретный логарифм h по основанию g (g — первообразный корень mod p)."""
    m = isqrt(p - 1) + 1
    table = {}
    e = 1
    for j in range(m):
        if e not in table:
            table[e] = j
        e = e * g % p
    factor = pow(g, p - 1 - m, p)  # g^{-m}
    gamma = h % p
    for i in range(m + 1):
        if gamma in table:
            return i * m + table[gamma]
        gamma = gamma * factor % p
    return None


def run_diag(N):
    """Диагностика аномалий пар (2,3),(2,5),(2,6),(2,10) через dlog по базе 2."""
    from math import gcd
    primes, sets = build_sets(N, [2, 3, 5, 6, 10])
    f2 = sorted(sets[2])
    stat = {k: 0 for k in ("y_odd", "y_even", "j_odd", "j_even",
                           "gcd_y", "gcd_y1", "gcd_j", "gcd_j1",
                           "gcd_j1_even", "gcd_j_odd", "gcd_y1_even", "gcd_y_odd")}
    skipped = []
    for p in f2:
        m = p - 1
        y = dlog_bsgs(2, 3, p)  # 3 = 2^y
        j = dlog_bsgs(2, 5, p)  # 5 = 2^j
        if y is None or j is None:
            skipped.append(p)  # вырождение: база ≡ 0 (mod p)
            continue
        gy, gy1 = gcd(y, m) == 1, gcd(y + 1, m) == 1
        gj, gj1 = gcd(j, m) == 1, gcd(j + 1, m) == 1
        stat["y_odd" if y % 2 else "y_even"] += 1
        stat["j_odd" if j % 2 else "j_even"] += 1
        stat["gcd_y"] += gy
        stat["gcd_y1"] += gy1
        stat["gcd_j"] += gj
        stat["gcd_j1"] += gj1
        if j % 2 == 0:
            stat["gcd_j1_even"] += gj1
        else:
            stat["gcd_j_odd"] += gj
        if y % 2 == 0:
            stat["gcd_y1_even"] += gy1
        else:
            stat["gcd_y_odd"] += gy
    piN = len(primes)
    print("ДИАГНОСТИКА: p ∈ F_2, dlog по базе 2 (N = %d, |F_2| = %d)" % (N, len(f2)))
    print("  y = ind_2(3), j = ind_2(5).  Проверки: |F_2∩F_3| = %d, |F_2∩F_5| = %d, "
          "|F_2∩F_6| = %d, |F_2∩F_10| = %d" % (
              len(sets[2] & sets[3]), len(sets[2] & sets[5]),
              len(sets[2] & sets[6]), len(sets[2] & sets[10])))
    print("  {gcd(y,m)=1} -> F_3: %d ;  {gcd(y+1,m)=1} -> F_6: %d ;  "
          "{gcd(j,m)=1} -> F_5: %d ;  {gcd(j+1,m)=1} -> F_10: %d" % (
              stat["gcd_y"], stat["gcd_y1"], stat["gcd_j"], stat["gcd_j1"]))
    print("  пропущены (вырождение dlog, база ≡ 0 mod p): %s" % skipped)
    print("  чётность y: odd %d (%.4f), even %d (%.4f)" % (
        stat["y_odd"], stat["y_odd"] / len(f2), stat["y_even"], stat["y_even"] / len(f2)))
    print("  чётность j: odd %d (%.4f), even %d (%.4f)" % (
        stat["j_odd"], stat["j_odd"] / len(f2), stat["j_even"], stat["j_even"] / len(f2)))
    print("  P(gcd(y,m)=1 | y odd) = %d/%d = %.4f ;  P(gcd(y+1,m)=1 | y even) = %d/%d = %.4f" % (
        stat["gcd_y_odd"], stat["y_odd"], stat["gcd_y_odd"] / stat["y_odd"],
        stat["gcd_y1_even"], stat["y_even"], stat["gcd_y1_even"] / stat["y_even"]))
    print("  P(gcd(j,m)=1 | j odd) = %d/%d = %.4f ;  P(gcd(j+1,m)=1 | j even) = %d/%d = %.4f" % (
        stat["gcd_j_odd"], stat["j_odd"], stat["gcd_j_odd"] / stat["j_odd"],
        stat["gcd_j1_even"], stat["j_even"], stat["gcd_j1_even"] / stat["j_even"]))
    print("  pi(N) = %d" % piN)


def build_sets(N, bases):
    """F_b для каждого b: ord_p(b) = p-1 <=> b^((p-1)/q) != 1 для всех q | p-1."""
    primes = sieve(N)
    spf = build_spf(N)
    sets = {b: set() for b in bases}
    for p in primes:
        m = p - 1
        qs = distinct_prime_factors(m, spf) if m > 1 else []
        for b in bases:
            if b % p == 0:
                continue  # gcd(p,b) > 1 — порядок не определён
            ok = True
            for q in qs:
                if pow(b, m // q, p) == 1:
                    ok = False
                    break
            if ok:
                sets[b].add(p)
    return primes, sets


def main():
    t0 = time.perf_counter()
    if len(sys.argv) > 1 and sys.argv[1] == "diag":
        run_diag(int(sys.argv[2]) if len(sys.argv) > 2 else 200000)
        return
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    NSTAB = 100000

    primes, sets = build_sets(N, ALL_BASES)
    piN = len(primes)
    pi_stab = bisect_right(primes, NSTAB)
    A2 = A_REF * A_REF

    # константы-эталоны (частичные произведения)
    qs = sieve(200000)
    A_part, P2 = 1.0, 1.0
    for q in qs:
        A_part *= 1.0 - 1.0 / (q * (q - 1))
        P2 *= 1.0 - 2.0 / (q * (q - 1)) + 1.0 / (q * q * (q - 1))

    sig = (piN * A2 * (1.0 - A2)) ** 0.5
    E2 = A2 * piN

    print("=" * 100)
    print("ПАРНЫЕ ПЛОТНОСТИ КЛАССОВ F_b (b — первообразный корень mod p)")
    print("=" * 100)
    print("N = %d (простые p <= N);  pi(N) = %d;  pi(1e5) = %d" % (N, piN, pi_stab))
    print("A_REF = %.16f   A^2 = %.16f" % (A_REF, A2))
    print("A (частичное произведение, q <= 2e5)  = %.16f" % A_part)
    print("P2 (оценка для пары независимых баз)  = %.16f  = %.4f * A^2" % (P2, P2 / A2))
    print("MAIN (28 пар): %s ;  контроль-квадраты: %s" % (MAIN, CONTROL))
    print("Построение множеств: %.2f s" % (time.perf_counter() - t0))

    # ---------- одиночные плотности ----------
    print()
    print("-" * 100)
    print("ТАБЛИЦА 1. Одиночные плотности: |F_b|/pi(N)  (сравнение с A)")
    print("-" * 100)
    print("%4s %8s %12s %12s %9s %8s" % ("b", "|F_b|", "dens", "dens - A", "dev %", "z"))
    for b in ALL_BASES:
        cnt = len(sets[b])
        d = cnt / piN
        z = (cnt - A_REF * piN) / (piN * A_REF * (1 - A_REF)) ** 0.5
        print("%4d %8d %12.6f %+12.6f %+9.2f %+8.2f%s" % (
            b, cnt, d, d - A_REF, (d / A_REF - 1) * 100, z,
            "   [квадрат]" if b in CONTROL else ""))

    # ---------- 28 пар MAIN ----------
    rows = []
    for b, c in combinations(MAIN, 2):
        inter = sets[b] & sets[c]
        cnt = len(inter)
        cnt1 = sum(1 for x in inter if x <= NSTAB)
        dens = cnt / piN
        rows.append({
            "b": b, "c": c,
            "cb": len(sets[b]), "cc": len(sets[c]),
            "cnt": cnt, "cnt1": cnt1,
            "dens": dens,
            "dens1": cnt1 / pi_stab if pi_stab else 0.0,
            "ratio": dens / A2,
            "dev": (dens / A2 - 1) * 100.0,
            "z": (cnt - E2) / sig,
        })

    hdr = ("%4s %4s %7s %7s %7s %11s %9s %9s %9s %10s" %
           ("b", "c", "|F_b|", "|F_c|", "|∩|", "dens", "dens/A2", "dev %", "z_naive", "dens@1e5"))

    print()
    print("-" * 100)
    print("ТАБЛИЦА 2. Пересечения 28 пар MAIN (лексикографически); наивное ожидание A^2 = %.6f" % A2)
    print("-" * 100)
    print(hdr)
    for r in sorted(rows, key=lambda r: (r["b"], r["c"])):
        print("%4d %4d %7d %7d %7d %11.6f %9.3f %+9.1f %+9.1f %10.6f" % (
            r["b"], r["c"], r["cb"], r["cc"], r["cnt"], r["dens"],
            r["ratio"], r["dev"], r["z"], r["dens1"]))

    print()
    print("-" * 100)
    print("ТАБЛИЦА 3. Те же 28 пар, отсортированы по dens/A2 (убывание)")
    print("-" * 100)
    print(hdr)
    for r in sorted(rows, key=lambda r: -r["ratio"]):
        tag = ""
        if r["cnt"] == r["cb"]:
            tag += "   F%d⊆F%d" % (r["b"], r["c"])
        if r["cnt"] == r["cc"]:
            tag += "   F%d⊆F%d" % (r["c"], r["b"])
        print("%4d %4d %7d %7d %7d %11.6f %9.3f %+9.1f %+9.1f %10.6f%s" % (
            r["b"], r["c"], r["cb"], r["cc"], r["cnt"], r["dens"],
            r["ratio"], r["dev"], r["z"], r["dens1"], tag))

    rmax = max(rows, key=lambda r: r["ratio"])
    rmin = min(rows, key=lambda r: r["ratio"])
    print()
    print("КРАЙНИЕ ПАРЫ (из 28):")
    print("  MAX: (%d,%d)  dens = %.6f  (A^2 * %.3f, dev %+.1f%%, z_naive %+.1f)" % (
        rmax["b"], rmax["c"], rmax["dens"], rmax["ratio"], rmax["dev"], rmax["z"]))
    print("  MIN: (%d,%d)  dens = %.6f  (A^2 * %.3f, dev %+.1f%%, z_naive %+.1f)" % (
        rmin["b"], rmin["c"], rmin["dens"], rmin["ratio"], rmin["dev"], rmin["z"]))

    # ---------- контроль: квадраты ----------
    print()
    print("-" * 100)
    print("ТАБЛИЦА 4. Контроль: пары с квадратами 4 = 2^2, 9 = 3^2 (теория: пересечение тривиально)")
    print("-" * 100)
    print("%4s %4s %7s %7s %7s %11s" % ("b", "c", "|F_b|", "|F_c|", "|∩|", "dens"))
    for b, c in combinations(ALL_BASES, 2):
        if b in CONTROL or c in CONTROL:
            inter = sets[b] & sets[c]
            print("%4d %4d %7d %7d %7d %11.6f" % (
                b, c, len(sets[b]), len(sets[c]), len(inter), len(inter) / piN))
    print("   F_4 = %s ;  F_9 = %s" % (sorted(sets[4]), sorted(sets[9])))

    # ---------- структурные проверки ----------
    print()
    print("-" * 100)
    print("СТРУКТУРНЫЕ ПРОВЕРКИ")
    print("-" * 100)
    f2, f3, f5, f6, f8, f10 = (sets[x] for x in (2, 3, 5, 6, 8, 10))
    pred8 = {p for p in f2 if (p - 1) % 3 != 0}
    print("1) F_4 = %s (ожидание: пусто)" % sorted(sets[4]))
    print("2) F_9 = %s (ожидание: {2}; для нечётных p 9^((p-1)/2) = 3^(p-1) = 1)" % sorted(sets[9]))
    print("3) F_8 == F_2 ∩ {p: 3 ∤ (p-1)}:  %s   |F_8| = %d, |F_2| = %d, |F_8|/|F_2| = %.4f (эвристика 0.6)" % (
        f8 == pred8, len(f8), len(f2), len(f8) / len(f2) if f2 else 0.0))
    t236 = f2 & f3 & f6
    t2510 = f2 & f5 & f10
    print("4) |F_2 ∩ F_3 ∩ F_6| = %d   (теория: 0 — конфликт чётности dlog: y чёт и y+1 чёт)" % len(t236))
    print("   |F_2 ∩ F_5 ∩ F_10| = %d  (аналогично)" % len(t2510))
    print("5) F_8 ⊆ F_2: %s ;  F_8 ⊆ F_6: %s ;  F_8 ⊆ F_10: %s" % (
        f8 <= f2, f8 <= f6, f8 <= f10))
    print("6) произведения: доли |F_b ∩ F_c| / |F_b|:")
    for (b, c) in [(2, 3), (2, 5), (2, 6), (2, 10), (3, 6), (5, 10), (6, 10)]:
        fa, fb = sets[b], sets[c]
        inter = fa & fb
        print("     (%2d,%2d): |∩| = %-6d  |∩|/|F_%2d| = %.4f   dens/A^2 = %.3f" % (
            b, c, len(inter), b,
            len(inter) / len(fa) if fa else 0.0,
            len(inter) / piN / A2))

    # ---------- устойчивость ----------
    print()
    print("-" * 100)
    print("УСТОЙЧИВОСТЬ: dens при pi(1e5) = %d и pi(N) = %d (все 28 пар, убывание dens@N)" % (pi_stab, piN))
    print("-" * 100)
    print("%4s %4s %12s %12s %12s" % ("b", "c", "dens@1e5", "dens@N", "diff*1e4"))
    for r in sorted(rows, key=lambda r: -r["dens"]):
        print("%4d %4d %12.6f %12.6f %+12.1f" % (
            r["b"], r["c"], r["dens1"], r["dens"], (r["dens"] - r["dens1"]) * 1e4))

    # ---------- TSV ----------
    print()
    print("-" * 100)
    print("TSV: b c |F_b| |F_c| inter dens ratio_A2 dev_pct z_naive dens1e5")
    print("-" * 100)
    for r in sorted(rows, key=lambda r: (r["b"], r["c"])):
        print("%d\t%d\t%d\t%d\t%d\t%.6f\t%.4f\t%+.2f\t%+.1f\t%.6f" % (
            r["b"], r["c"], r["cb"], r["cc"], r["cnt"], r["dens"],
            r["ratio"], r["dev"], r["z"], r["dens1"]))

    print()
    print("total time: %.2f s" % (time.perf_counter() - t0))


if __name__ == "__main__":
    main()
