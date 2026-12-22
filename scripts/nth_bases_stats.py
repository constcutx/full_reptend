#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nth_bases_stats.py --- статистика МИНИМАЛЬНЫХ БАЗ k-х рептендов (13.09.2026).

Дано: простое P, база b >= 2, gcd(b, P) = 1.  P --- k-й рептенд в базе b,
если  ord_P(b) = (P-1)/k  (период дроби 1/P в базе b равен ровно (P-1)/k).

Объект:  b_min(P,k) = min{ b >= 2 : ord_P(b) = (P-1)/k }.

Задача: для простых P < LIMIT и всех k | (P-1), 2 <= k <= KMAX (по умолчанию
KMAX = 24) собрать b_min и статистику:
  * распределение b_min (гистограмма по "декадам": 2-9, 10-19, ..., 10000+);
  * доля b_min <= 100; max b_min и аргмакс (P, k); top-20 значений;
  * таблицы первых 20 простых для k = 2, 3, 4 (обновление ранее известных
    значений из reptend_nk_check.py / witness-таблиц);
  * связь b_min с формой d = (P-1)/k: d простое vs составное; d чётное vs
    нечётное; разбиение по omega(P-1) (числу различных простых делителей n);
  * проверки: b_min != 1 (по построению) и "может ли b_min быть полным
    квадратом" (для k >= 2 может; для k = 1 --- нет, т.к. квадрат имеет
    порядок | (P-1)/2; здесь k >= 2, ограничение снято).

Перебор b: от 2 до 2*P + 2 (запас; фактически достаточно P + 1: нужный
остаток всегда найдётся среди 2..P-1, а для d = 1 (k = P-1, P <= 23)
минимальная база b = P + 1 > P).

Однопроходная схема: для каждого P сканируем b = 2, 3, ... один раз;
для каждого b считаем ord_P(b) и запоминаем первое попадание в каждое
целевое d = (P-1)/k.  Быстрый отсев: при k >= 2 все d делят (P-1)/2,
поэтому b с b^((P-1)/2) != 1 (не квадратичный вычет) сразу отбрасываются.

Запуск:
    python3 ath/research/nth_bases_stats.py                  # LIMIT = 100000
    python3 ath/research/nth_bases_stats.py --limit 20000    # быстрый прогон
    python3 ath/research/nth_bases_stats.py --kmax 24
"""

import sys
import math
from math import isqrt
from collections import Counter, defaultdict

LIMIT = 100000
KMAX = 24


# ---------------------------------------------------------------------------
# Базовая теория чисел
# ---------------------------------------------------------------------------

def primes_upto(n):
    """Все простые <= n (решето Эратосфена)."""
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(2, n + 1) if sieve[i]]


def factorize(n):
    """Каноническое разложение n (n < 10^12): {p: e}."""
    f = {}
    while n % 2 == 0:
        f[2] = f.get(2, 0) + 1
        n //= 2
    d = 3
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def order_of(b, p, fac_pm1):
    """Порядок b по модулю простого p (fac_pm1 = разложение p-1)."""
    o = p - 1
    for q in fac_pm1:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def is_order(b, p, d, fac_d):
    """Независимая проверка ord_p(b) == d (только тесты pow, знаем fac(d))."""
    if pow(b, d, p) != 1:
        return False
    return all(pow(b, d // q, p) != 1 for q in fac_d)


def is_square(n):
    r = isqrt(n)
    return r * r == n


def phi_from_fac(d, fac_d=None):
    """phi(d) по разложению d."""
    if fac_d is None:
        fac_d = factorize(d)
    r = d
    for q in fac_d:
        r = r // q * (q - 1)
    return r


# ---------------------------------------------------------------------------
# Сбор b_min(P, k)
# ---------------------------------------------------------------------------

def collect_bmin(limit, kmax):
    """Список (P, k, d, b_min) для простых P < limit, k | (P-1), 2 <= k <= kmax.

    Однопроходный скан b = 2..2P+2 на каждое P; сканируем до тех пор, пока
    не найдены все целевые d.
    """
    res = []
    for P in primes_upto(limit):
        if P < 3:
            continue
        n = P - 1
        fac = factorize(n)
        ks = [k for k in range(2, min(kmax, n) + 1) if n % k == 0]
        if not ks:
            continue
        dmap = {n // k: k for k in ks}          # d -> k (d различны)
        targets = set(dmap)
        found = {}
        # L = lcm(целевых d): ord(b) | L для любой подходящей b, поэтому
        # b^L != 1 --- верный быстрый отсев (для всех k одновременно).
        L = 1
        for d in targets:
            L = L // math.gcd(L, d) * d
        bound = 2 * P + 2
        b = 2
        while b <= bound and len(found) < len(targets):
            if b % P != 0 and pow(b, L, P) == 1:      # быстрый отсев
                o = n
                for q in fac:
                    while o % q == 0 and pow(b, o // q, P) == 1:
                        o //= q
                if o in targets and o not in found:
                    found[o] = b
            b += 1
        if len(found) != len(targets):              # теоретически невозможно
            raise AssertionError(f"не все базы найдены: P={P}, ks={ks}, found={found}")
        for d, k in dmap.items():
            res.append((P, k, d, found[d]))
    return res


# ---------------------------------------------------------------------------
# Вспомогательная статистика
# ---------------------------------------------------------------------------

def mean(xs):
    return sum(xs) / len(xs)


def median(xs):
    s = sorted(xs)
    m = len(s) // 2
    return s[m] if len(s) % 2 else (s[m - 1] + s[m]) / 2


def share(xs, thr):
    return 100.0 * sum(1 for x in xs if x <= thr) / len(xs)


def p90(xs):
    s = sorted(xs)
    return s[min(len(s) - 1, int(0.9 * len(s)))]


def mlog2(xs):
    return mean([math.log2(x) for x in xs])


BIN_EDGES = ([2] + list(range(10, 100, 10)) + list(range(100, 1000, 100))
             + [1000, 2000, 3000, 5000, 10000, 10 ** 9])


def bin_label(lo, hi):
    if hi >= 10 ** 9:
        return f"{lo}+"
    return f"{lo}-{hi}"


def bin_of(b):
    for i in range(len(BIN_EDGES) - 1):
        lo, hi = BIN_EDGES[i], BIN_EDGES[i + 1] - 1
        if lo <= b <= hi:
            return bin_label(lo, hi)
    return f"{BIN_EDGES[-2]}+"


def group_metrics(rows):
    """rows: список (P, k, d, b_min) -> метрики группы."""
    xs = [r[3] for r in rows]
    xs.sort()
    return {
        "n": len(xs),
        "mean": mean(xs),
        "median": median(xs),
        "p90": p90(xs),
        "mlog2": mlog2(xs),
        "s10": share(xs, 10),
        "s100": share(xs, 100),
        "s1000": share(xs, 1000),
        "max": xs[-1],
    }


def fmt_metrics(m):
    return (f"| {m['n']} | {m['mean']:.2f} | {m['median']:.1f} | {m['p90']} | "
            f"{m['mlog2']:.3f} | {m['s10']:.1f}% | {m['s100']:.1f}% | "
            f"{m['s1000']:.1f}% | {m['max']} |")


# ---------------------------------------------------------------------------
# Отчёт
# ---------------------------------------------------------------------------

def main():
    args = sys.argv[1:]
    limit, kmax = LIMIT, KMAX
    i = 0
    while i < len(args):
        if args[i] == "--limit" and i + 1 < len(args):
            limit = int(args[i + 1]); i += 2
        elif args[i] == "--kmax" and i + 1 < len(args):
            kmax = int(args[i + 1]); i += 2
        else:
            i += 1

    print("=" * 78)
    print(f"nth_bases_stats: P < {limit}, k | P-1, 2 <= k <= {kmax}")
    print("=" * 78)
    rows = collect_bmin(limit, kmax)
    Ps = sorted({r[0] for r in rows})
    print(f"простых P (нечётных, P >= 3): {len(Ps)}")
    print(f"пар (P, k): {len(rows)}")

    # ---- независимые проверки ----
    fac_cache = {P: factorize(P - 1) for P in Ps}
    bad_ord = 0
    for (P, k, d, b) in rows:
        if not is_order(b, P, d, factorize(d)):
            bad_ord += 1
    bad_bound = [r for r in rows if r[3] > r[0] + 1]
    one = [r for r in rows if r[3] == 1]
    print(f"проверка ord_P(b_min) == d: сбоев {bad_ord} из {len(rows)}")
    print(f"b_min > P+1: {len(bad_bound)}  |  b_min == 1: {len(one)}")
    bmax = max(rows, key=lambda r: r[3])
    print(f"max b_min = {bmax[3]} при P={bmax[0]}, k={bmax[1]} (d={bmax[2]})")

    # ---- гистограмма ----
    hist = Counter(bin_of(r[3]) for r in rows)
    labels = []
    for i in range(len(BIN_EDGES) - 1):
        lo, hi = BIN_EDGES[i], BIN_EDGES[i + 1] - 1
        labels.append(bin_label(lo, hi))
    print("\n-- гистограмма b_min (все пары) --")
    print("| интервал | кол-во | доля |")
    print("|---|---:|---:|")
    cum = 0
    for lab in labels:
        c = hist.get(lab, 0)
        cum += c
        print(f"| {lab} | {c} | {100.0*c/len(rows):.2f}% |")
    print(f"| ИТОГО | {len(rows)} | 100% |")

    # ---- базовые сводки ----
    xs = [r[3] for r in rows]
    print("\n-- сводка --")
    print(f"доля b_min <= 10:   {share(xs,10):.2f}%")
    print(f"доля b_min <= 100:  {share(xs,100):.2f}%")
    print(f"доля b_min <= 1000: {share(xs,1000):.2f}%")
    print(f"среднее b_min: {mean(xs):.3f}, медиана: {median(xs):.1f}, "
          f"p90: {p90(xs)}, max: {max(xs)}")
    print(f"mean log2(b_min): {mlog2(xs):.3f}")

    # ---- top-20 ----
    top = sorted(rows, key=lambda r: -r[3])[:20]
    print("\n-- top-20 b_min --")
    print("| # | b_min | P | k | d=(P-1)/k |")
    print("|---:|---:|---:|---:|---:|")
    for j, (P, k, d, b) in enumerate(top, 1):
        print(f"| {j} | {b} | {P} | {k} | {d} |")

    # ---- таблицы k = 2, 3, 4 ----
    for k0 in (2, 3, 4):
        sel = [r for r in rows if r[1] == k0][:20]
        print(f"\n-- k = {k0}: первые 20 простых P --")
        print("| # | P | P-1 | d=(P-1)/k | b_min | b_min^2? |")
        print("|---:|---:|---:|---:|---:|:--:|")
        for j, (P, k, d, b) in enumerate(sel, 1):
            print(f"| {j} | {P} | {P-1} | {d} | {b} | "
                  f"{'да' if is_square(b) else 'нет'} |")

    # ---- per-k ----
    print("\n-- распределение b_min по k --")
    print("| k | пар | среднее | медиана | p90 | mean log2 | <=10 | <=100 | <=1000 | max |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    byk = defaultdict(list)
    for r in rows:
        byk[r[1]].append(r)
    for k in sorted(byk):
        print(f"| {k} " + fmt_metrics(group_metrics(byk[k])))
    # средние по k (в порядке k)
    print("\nсреднее b_min по k:")
    for k in sorted(byk):
        m = group_metrics(byk[k])
        print(f"  k={k:2d}: n={m['n']:5d}, mean={m['mean']:7.2f}, "
              f"median={m['median']:6.1f}, max={m['max']}")

    # ---- форма d = (P-1)/k ----
    print("\n-- связь b_min с формой d = (P-1)/k --")
    g_prime = [r for r in rows if r[2] > 1 and all(r[2] % q for q in range(2, isqrt(r[2]) + 1))]
    g_comp = [r for r in rows if r[2] > 1 and not all(r[2] % q for q in range(2, isqrt(r[2]) + 1))]
    g_one = [r for r in rows if r[2] == 1]
    for name, grp in (("d простое (q)", g_prime), ("d составное", g_comp), ("d = 1 (k = P-1)", g_one)):
        if grp:
            print(f"{name}: " + fmt_metrics(group_metrics(grp)))
    g_odd = [r for r in rows if r[2] % 2 == 1 and r[2] > 1]
    g_even = [r for r in rows if r[2] % 2 == 0]
    print(f"d нечётное (>=3): " + fmt_metrics(group_metrics(g_odd)))
    print(f"d чётное:         " + fmt_metrics(group_metrics(g_even)))
    # d = 2q (удвоенное простое) --- частый "полубезопасный" случай
    g2q = [r for r in rows if r[2] % 2 == 0 and r[2] // 2 > 1 and
           all((r[2] // 2) % q for q in range(2, isqrt(r[2] // 2) + 1))]
    if g2q:
        print(f"d = 2q (q простое): " + fmt_metrics(group_metrics(g2q)))

    # ---- omega(P-1) ----
    print("\n-- b_min и omega(P-1) (число различных простых делителей P-1) --")
    print("| omega | пар | среднее | медиана | <=100 |")
    print("|---:|---:|---:|---:|---:|")
    byw = defaultdict(list)
    for r in rows:
        byw[len(fac_cache[r[0]])].append(r)
    for w in sorted(byw):
        m = group_metrics(byw[w])
        print(f"| {w} | {m['n']} | {m['mean']:.2f} | {m['median']:.1f} | {m['s100']:.1f}% |")

    # ---- частые значения b_min ----
    print("\n-- самые частые значения b_min --")
    freq = Counter(xs)
    print("| b_min | кол-во | доля |")
    print("|---:|---:|---:|")
    for v, c in freq.most_common(10):
        print(f"| {v} | {c} | {100.0*c/len(rows):.2f}% |")

    # ---- модель плотности: b_min ~ k * d/phi(d) ----
    # доля баз с ord = d равна phi(d)/(P-1), поэтому ожидаемая длина скана
    # (обратная плотность) ~ k * d/phi(d), где d = (P-1)/k.
    print("\n-- модель плотности: x = k * d/phi(d) vs b_min --")
    lx, ly, ratios = [], [], []
    for (P, k, d, b) in rows:
        x = k * d / phi_from_fac(d)
        lx.append(math.log(x))
        ly.append(math.log(b))
        ratios.append(b / x)
    mx, my = mean(lx), mean(ly)
    cov = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    sx = math.sqrt(sum((a - mx) ** 2 for a in lx))
    sy = math.sqrt(sum((b - my) ** 2 for b in ly))
    r = cov / (sx * sy)
    ratios.sort()
    print(f"Pearson r(log x, log b_min) = {r:.4f}  (n = {len(rows)})")
    print(f"b_min / x: медиана {median(ratios):.3f}, среднее {mean(ratios):.3f}, "
          f"квартили [{ratios[len(ratios)//4]:.3f}, {ratios[3*len(ratios)//4]:.3f}]")
    print(f"x = k * d/phi(d): медиана {median(sorted(k*d/phi_from_fac(d) for (P,k,d,b) in rows)):.1f}")

    # ---- квадраты ----
    sq = [r for r in rows if is_square(r[3])]
    print(f"\n-- b_min --- полный квадрат? --")
    print(f"квадратов: {len(sq)} из {len(rows)} ({100.0*len(sq)/len(rows):.2f}%)")
    print("первые 12 примеров (P, k, d, b_min, sqrt):")
    for r in sq[:12]:
        print(f"  P={r[0]}, k={r[1]}, d={r[2]}, b_min={r[3]} (= {isqrt(r[3])}^2)")

    # ---- d = 1 (особые случаи) ----
    if g_one:
        print("\n-- особые d = 1 (k = P-1, P <= k+1 <= 25): b_min = P+1 (остаток 1 mod P) --")
        for (P, k, d, b) in g_one:
            print(f"  P={P}, k={k}, d=1, b_min={b}=P+1")

    print("\nRESULT: готово")


if __name__ == "__main__":
    main()
