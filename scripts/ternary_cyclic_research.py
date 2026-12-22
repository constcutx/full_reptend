#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ternary_cyclic_research.py — тернарный аналог исследования циклических чисел (база 3).

Для простых P < LIMIT с ord_P(3) = P−1 (P ∈ F_3; 3 — первообразный корень mod P):

  T1. период 1/P в базе 3: длина P−1, сумма цифр = P−1  (= (b−1)(P−1)/2, b=3);
  T2. спектр цифр {0,1,2}: доли, среднее (= 1.0 ровно), отклонения от 1/3;
      жёсткая формула: c0 = c2 = ⌊(P−1)/3⌋ (отклонения детерминированы);
  T3. Midy-комплемент: d_{i+h} = 2 − d_i,  h = (P−1)/2  (следствие: c0 = c2);
  T4. знакопеременная прогрессия: a = (3^h + 1)/P ∈ Z;
      1/P = Σ_{n≥0} (−1)^n · a / 3^{h(n+1)},  S_N = (1 − (−1/3^h)^N)/P,
      ошибка |S_N − 1/P| = 1/(P·3^{hN})  (точная проверка целыми числами);
  T5. комплементарность половин: A + B = 3^h − 1 (A, B — числа половин);
      усиление: A = a − 1 = ⌊3^h/P⌋, B = 3^h − a  (лемма «блок = ⌊b^m·r/N⌋»);
  T6. статистика A/3^h:
      (a) по простым  — сгущение у 1/P (x_P = 1/P − (P−1)/(P·3^h)), не равномерно;
      (b) по P−1 ротациям — квазиравномерная сетка x_j = r_j/P − (P−r_j)/(P·3^h),
          где r_j = 3^j mod P пробегает все ненулевые вычеты.

Запуск: python3 ath/research/ternary_cyclic_research.py [LIMIT]   (по умолчанию 5000)
"""
import sys
import time
from math import isqrt
import bisect


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(2, n + 1) if sieve[i]]


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def order_of(b, p, fac):
    o = p - 1
    for q in fac:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def period_digits(num, den, base):
    """Цифры периода num/den в базе base (останавливаемся при возврате остатка)."""
    r = num % den
    start = r
    digs = []
    while True:
        r *= base
        digs.append(r // den)
        r %= den
        if r == start:
            return digs


def digits_value(digs, base=3):
    v = 0
    for d in digs:
        v = v * base + d
    return v


def digits_str(digs):
    return "".join(str(d) for d in digs)


def ks_uniform(xs_sorted):
    """Статистика Колмогорова D для выборки против U(0,1) (xs_sorted — по возрастанию)."""
    n = len(xs_sorted)
    dmax = 0.0
    for i, x in enumerate(xs_sorted):
        hi = (i + 1) / n - x
        lo = x - i / n
        if hi > dmax:
            dmax = hi
        if lo > dmax:
            dmax = lo
    return dmax


def quantile(sorted_v, q):
    if not sorted_v:
        return None
    return sorted_v[int(q * (len(sorted_v) - 1))]


def hist_counts(values, edges):
    """Счётчики по бинам [edges[i], edges[i+1]) + число значений вне диапазона."""
    counts = [0] * (len(edges) - 1)
    outside = 0
    for v in values:
        i = bisect.bisect_right(edges, v) - 1
        if 0 <= i < len(counts):
            counts[i] += 1
        else:
            outside += 1
    return counts, outside


def main():
    t0 = time.time()
    LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    primes_all = primes_upto(LIMIT)
    primes = [p for p in primes_all if p > 3]
    facs = {p: factorize(p - 1) for p in primes}
    F3 = [p for p in primes if order_of(3, p, facs[p]) == p - 1]

    print("=== 1. КЛАСС F_3: простые P, где 3 — первообразный корень (P < %d) ===" % LIMIT)
    print(f"всего простых < {LIMIT}: {len(primes_all)};  |F_3| = {len(F3)};  "
          f"плотность = {len(F3)/len(primes_all):.4f} (константа Артина ≈ 0.3739558)")
    print("первые 12:", F3[:12])
    mod12 = {}
    for p in F3:
        mod12[p % 12] = mod12.get(p % 12, 0) + 1
    print("F_3 mod 12:", dict(sorted(mod12.items())), " (теория: (3/P)=−1 ⟹ P ≡ 5, 7 mod 12)")

    # ---------- аккумуляторы ----------
    check_names = [
        "T0_period_eq_cyclic_number",
        "T1_len_p_minus_1",
        "T1_digit_sum_p_minus_1",
        "T2_mean_eq_1",
        "T2b_c0_eq_c2",
        "T2c_c0=c2=floor((P-1)/3)",
        "T3_midy_d[i+h]=2-d[i]",
        "T4a_a_integer",
        "T4b_partial_sums_and_error",
        "T5_A+B=3^h-1",
        "T5b_A=a-1=floor(3^h/P)",
        "T6b_rot_identity",
    ]
    stats = {name: [0, 0, []] for name in check_names}

    def chk(name, ok, p):
        s = stats[name]
        if ok:
            s[0] += 1
        else:
            s[1] += 1
            if len(s[2]) < 8:
                s[2].append(p)

    n_primes = 0
    n_digits = 0
    pooled = [0, 0, 0]
    share_lists = ([], [], [])          # доли цифр 0/1/2 по простым: (f, P)
    dev0_all = []                       # отклонение доли нулей от 1/3 по простым: (dev0, P)
    dev_all = []                        # все отклонения f_j − 1/3
    top_dev = []                        # (|dev|, dev, P, j)
    maxdev_by_prime = []                # (P, max_j |f_j − 1/3|)
    x_by_prime = []                     # (P, A/3^h)
    rot_x_all = []                      # все x_j по всем ротациям всех P
    rot_ks = []                         # (P, KS ротационной выборки против U(0,1))
    grid_dev_max = (0.0, None)          # макс |x_j − r_j/P| и его P
    showcase = []                       # первые 8 простых
    small_examples = []
    ranges = [(5, 100), (100, 500), (500, LIMIT + 1)]
    range_stats = {rg: {"md": [], "d0": []} for rg in ranges}

    for p in F3:
        n_primes += 1
        digs = period_digits(1, p, 3)
        n = len(digs)
        h = (p - 1) // 2
        s = sum(digs)
        c = [digs.count(0), digs.count(1), digs.count(2)]
        n_digits += n

        # T0: цифры периода суть циклическое число C_3(P) = (3^(P−1)−1)/P
        C = (pow(3, p - 1) - 1) // p
        chk("T0_period_eq_cyclic_number", digits_value(digs) == C, p)
        chk("T1_len_p_minus_1", n == p - 1, p)
        chk("T1_digit_sum_p_minus_1", s == p - 1, p)
        chk("T2_mean_eq_1", s == n, p)
        chk("T2b_c0_eq_c2", c[0] == c[2], p)
        chk("T2c_c0=c2=floor((P-1)/3)",
            c[0] == (p - 1) // 3 and c[2] == (p - 1) // 3, p)

        # T3: Midy-комплемент
        ok_midy = all(digs[i] + digs[i + h] == 2 for i in range(h))
        chk("T3_midy_d[i+h]=2-d[i]", ok_midy, p)

        # T4: знакопеременная прогрессия
        p3h = pow(3, h)
        a = (p3h + 1) // p
        chk("T4a_a_integer", (p3h + 1) % p == 0 and a * p == p3h + 1, p)
        ok_ps = True
        for N in (1, 2, 3):
            # S_N = Σ_{k<N} (−1)^k a / 3^{h(k+1)};  проверяем S_N·P·3^{hN} == 3^{hN} − (−1)^N
            lhs = sum((-1) ** k * a * p * pow(3, h * (N - k - 1)) for k in range(N))
            rhs = pow(3, h * N) - (-1) ** N
            if lhs != rhs:
                ok_ps = False
        chk("T4b_partial_sums_and_error", ok_ps, p)

        # T5: комплементарность половин
        A = digits_value(digs[:h])
        B = digits_value(digs[h:])
        chk("T5_A+B=3^h-1", A + B == p3h - 1, p)
        chk("T5b_A=a-1=floor(3^h/P)",
            A == a - 1 and A * p == p3h + 1 - p and B == p3h - a, p)

        # T6a: x = A/3^h по простым
        x = A / p3h
        x_by_prime.append((p, x))

        # T6b: ротации — r_j = 3^j mod P пробегает все ненулевые вычеты
        ok_rot = True
        r = 1
        xs = []
        for _ in range(p - 1):
            # тождество x_j = r_j/P − (P−r_j)/(P·3^h)  ⟺  (a·r−1)·P = r·3^h − (P−r)
            if (a * r - 1) * p != r * p3h - (p - r):
                ok_rot = False
            xj = (a * r - 1) / p3h
            xs.append(xj)
            gd = abs(xj - r / p)
            if gd > grid_dev_max[0]:
                grid_dev_max = (gd, p)
            r = (r * 3) % p
        chk("T6b_rot_identity", ok_rot, p)
        rot_x_all.extend(xs)
        xs.sort()
        rot_ks.append((p, ks_uniform(xs)))

        # статистика цифр
        for j in range(3):
            fj = c[j] / n
            share_lists[j].append((fj, p))
            dev = fj - 1 / 3
            dev_all.append(dev)
            top_dev.append((abs(dev), dev, p, j))
        dev0 = c[0] / n - 1 / 3
        dev0_all.append((dev0, p))
        pooled[0] += c[0]
        pooled[1] += c[1]
        pooled[2] += c[2]
        md = max(abs(c[j] / n - 1 / 3) for j in range(3))
        maxdev_by_prime.append((p, md))
        for rg in ranges:
            if rg[0] <= p < rg[1]:
                range_stats[rg]["md"].append(md)
                range_stats[rg]["d0"].append(abs(dev0))
                break

        if len(showcase) < 8:
            showcase.append((p, h, digits_str(digs[:h]), digits_str(digs[h:]), s, a, A, B, x))
        if len(small_examples) < 8:
            small_examples.append((p, c, [c[j] / n for j in range(3)]))

    # ---------- 2. витрина ----------
    print()
    print("=== 2. ВИТРИНА: первые 8 простых P ∈ F_3 ===")
    print(f"{'P':>4} {'h':>4}  {'A':>14}|{'B':>14}  {'sum':>4} {'a':>6} {'A':>10} {'B':>10} "
          f"{'A+B':>10} {'x=A/3^h':>10}  {'C=(3^(P-1)-1)/P':>20}")
    for (p, h, sa, sb, s, a, A, B, x) in showcase:
        C = (pow(3, p - 1) - 1) // p
        Cs = str(C)
        print(f"{p:>4} {h:>4}  {sa:>14}|{sb:>14}  {s:>4} {a:>6} {A:>10} {B:>10} "
              f"{A + B:>10} {x:>10.6f}  {(Cs[:34] + '...') if len(Cs) > 37 else Cs:>20}")

    # ---------- 3. проверки ----------
    print()
    print("=== 3. ИТОГИ ПРОВЕРОК (по всем P ∈ F_3, P < %d; всего %d простых) ===" % (LIMIT, n_primes))
    for name in check_names:
        ok, bad, badp = stats[name]
        extra = f"  ПРОВАЛЫ: {badp}" if bad else ""
        print(f"  {name:34s}: OK {ok}/{ok + bad}{extra}")

    # ---------- 4. спектр цифр ----------
    print()
    print("=== 4. СПЕКТР ЦИФР {0,1,2} ===")
    pf = [pooled[j] / n_digits for j in range(3)]
    print(f"всего цифр: {n_digits};  pooled counts: 0→{pooled[0]}, 1→{pooled[1]}, 2→{pooled[2]}")
    print(f"pooled доли: {pf[0]:.6f}, {pf[1]:.6f}, {pf[2]:.6f};  "
          f"отклонения от 1/3: {pf[0]-1/3:+.6f}, {pf[1]-1/3:+.6f}, {pf[2]-1/3:+.6f}")
    print("средняя цифра: ровно 1.0 для каждого P (Σ цифр = P−1 = длина) — T2 OK %d/%d"
          % (stats["T2_mean_eq_1"][0], n_primes))
    print("структура (T2b): c0 = c2 для всех P ⟹ dev1 = −2·dev0 (одна свободная величина)")
    print("жёсткая формула (T2c): c0 = c2 = ⌊(P−1)/3⌋, c1 = (P−1) − 2⌊(P−1)/3⌋ — OK %d/%d"
          % (stats["T2c_c0=c2=floor((P-1)/3)"][0], n_primes))
    print("  ⟹ отклонения детерминированы: dev0 = dev2 = −((P−1) mod 3)/(3(P−1)) ∈ {0, −1/(3(P−1))}; "
          "dev1 = +2((P−1) mod 3)/(3(P−1))")
    n_z = sum(1 for (d, _) in dev0_all if abs(d) < 1e-15)
    n_m = sum(1 for (d, _) in dev0_all if d < -1e-15)
    print(f"  по факту: dev0 = 0 у {n_z} простых [P ≡ 7 mod 12: {mod12.get(7, 0)}], "
          f"dev0 < 0 у {n_m} [P ≡ 5 mod 12: {mod12.get(5, 0)}]")
    for j in range(3):
        vals = [f for (f, _) in share_lists[j]]
        pmin = min(share_lists[j], key=lambda t: t[0])
        pmax = max(share_lists[j], key=lambda t: t[0])
        mean = sum(vals) / len(vals)
        sd = (sum((v - mean) ** 2 for v in vals) / len(vals)) ** 0.5
        print(f"  f{j}: min={pmin[0]:.6f} (P={pmin[1]}), max={pmax[0]:.6f} (P={pmax[1]}), "
              f"mean={mean:.6f}, sd={sd:.6f}")
    dev0_sorted = sorted(d for (d, _) in dev0_all)
    print(f"отклонение доли нулей dev0 = f0 − 1/3 (по простым, всего {len(dev0_all)}):")
    print(f"  min={dev0_sorted[0]:+.6f}, max={dev0_sorted[-1]:+.6f}, "
          f"mean={sum(dev0_sorted)/len(dev0_sorted):+.6f}")
    qs = [0.0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1.0]
    print("  квантили:", ", ".join(f"{q:.0%}:{quantile(dev0_sorted, q):+.5f}" for q in qs))
    for lim in (0.1, 0.05, 0.02, 0.01):
        k = sum(1 for d in dev0_sorted if abs(d) > lim)
        print(f"  |dev0| > {lim:5.2f}: {k}/{len(dev0_sorted)}")
    top_dev.sort(key=lambda t: -t[0])
    print("  топ-5 |отклонений| (все цифры):")
    for (ad, dv, p, j) in top_dev[:5]:
        print(f"    P={p:4d}: цифра {j}: долевое отклонение {dv:+.6f}")
    edges = [round(-0.20 + 0.02 * i, 2) for i in range(21)]
    cnt, out = hist_counts(dev0_sorted, edges)
    print("  гистограмма dev0 (шаг 0.02):", " ".join(
        f"[{edges[i]:+.2f},{edges[i+1]:+.2f}):{cnt[i]}" for i in range(len(cnt))), f"вне: {out}")
    print("  конвергенция (средний max_j|f_j−1/3| и средний |dev0| по диапазонам P):")
    for rg in ranges:
        md = range_stats[rg]["md"]
        d0 = range_stats[rg]["d0"]
        if md:
            print(f"    P ∈ [{rg[0]},{rg[1]}): n={len(md):3d}, "
                  f"mean max|dev|={sum(md)/len(md):.5f}, mean |dev0|={sum(d0)/len(d0):.5f}")
    print("  (объяснение: P ≡ 7 (mod 12) — отклонений нет вовсе; P ≡ 5 (mod 12) — ровно ±1/(3(P−1)), ±2/(3(P−1)))")

    # ---------- 5. примеры прогрессии ----------
    print()
    print("=== 5. ЗНАКОПЕРЕМЕННАЯ ПРОГРЕССИЯ (примеры точных ошибок) ===")
    for p in (5, 7, 17):
        h = (p - 1) // 2
        p3h = pow(3, h)
        a = (p3h + 1) // p
        errs = [1 / (p * pow(3, h * N)) for N in (1, 2, 3)]
        print(f"  P={p}: h={h}, a=(3^h+1)/P={a}; 1/{p} = Σ(−1)^n·{a}/3^{{{h}(n+1)}}; "
              f"ошибки |S_N−1/P| = 1/(P·3^{{hN}}): N=1..3 → "
              + ", ".join(f"{e:.3e}" for e in errs))

    # ---------- 6. комплементарность половин (примеры) ----------
    print()
    print("=== 6. КОМПЛЕМЕНТАРНОСТЬ ПОЛОВИН (примеры) ===")
    for (p, h, sa, sb, s, a, A, B, x) in showcase:
        p3h = pow(3, h)
        print(f"  P={p:3d}: A={sa}_3={A}, B={sb}_3={B}, A+B={A+B}=3^{h}−1={p3h-1}, "
              f"A=a−1={a-1}, B=3^h−a={p3h-a}")

    # ---------- 7. статистика A/3^h ----------
    print()
    print("=== 7. СТАТИСТИКА A/3^h ===")
    xs = [x for (_, x) in x_by_prime]
    xs_sorted = sorted(xs)
    pmin = min(x_by_prime, key=lambda t: t[1])
    pmax = max(x_by_prime, key=lambda t: t[1])
    print(f"(a) по простым (n={len(xs)}): min={pmin[1]:.6f} (P={pmin[0]}), "
          f"max={pmax[1]:.6f} (P={pmax[0]}), mean={sum(xs)/len(xs):.6f}, "
          f"median={quantile(xs_sorted, 0.5):.6f}")
    print(f"    KS против U(0,1): D={ks_uniform(xs_sorted):.4f}  ⟹ равномерность ОТВЕРГАЕТСЯ")
    print(f"    причина: A=⌊3^h/P⌋=a−1 ⟹ x_P = 1/P − (P−1)/(P·3^h) ≈ 1/P (скучено у 0, x ≤ 1/9)")
    edges = [round(0.01 * i, 2) for i in range(13)]
    cnt, out = hist_counts(xs, edges)
    print("    гистограмма x (шаг 0.01):", " ".join(
        f"[{edges[i]:.2f},{edges[i+1]:.2f}):{cnt[i]}" for i in range(len(cnt))), f"вне: {out}")
    print(f"(b) по ротациям (все {len(rot_x_all)} значений x_j = A_j/3^h, P−1 сдвигов на P):")
    rx_sorted = sorted(rot_x_all)
    print(f"    mean={sum(rot_x_all)/len(rot_x_all):.6f}, median={quantile(rx_sorted, 0.5):.6f}, "
          f"KS против U(0,1): D={ks_uniform(rx_sorted):.5f}")
    ks_list = [d for (_, d) in rot_ks]
    kd_max = max(rot_ks, key=lambda t: t[1])
    kd_min = min(rot_ks, key=lambda t: t[1])
    print(f"    KS внутри одного P (сетка {{r/P}}, n=P−1 значений): mean D={sum(ks_list)/len(ks_list):.5f}, "
          f"min={kd_min[1]:.5f} (P={kd_min[0]}), max={kd_max[1]:.5f} (P={kd_max[0]})")
    print(f"    макс |x_j − r_j/P| = {grid_dev_max[0]:.6f} (P={grid_dev_max[1]}); "
          f"теория: (P−1)/(P·3^h) < 1/3^h → при P=5 это 4/45≈0.0889")
    print(f"    ⟹ ротационная сетка квазиравномерна: x_j = r_j/P − (P−r_j)/(P·3^h), "
          f"r_j пробегает все 1..P−1")

    print()
    print(f"RESULT: завершено за {time.time() - t0:.2f} c; простых F_3: {n_primes}; "
          f"суммарная длина периодов: {n_digits} цифр")


if __name__ == "__main__":
    main()
