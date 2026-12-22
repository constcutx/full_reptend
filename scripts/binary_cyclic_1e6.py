#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""binary_cyclic_1e6.py — численное расширение классов F_b до 10^6 (13.09.2026).

F_b = {простые P : ord_P(b) = P−1}  (b — примитивный корень mod P).

Секции:
  0. Контекст: число простых P < LIMIT, константа Артина.
  1. |F_b| и плотности для b ∈ {2,3,5,6,7,8,10,11}.
  2. F_2: распределение по mod 8 и mod 24 (+ контекст по всем простым).
  3. Проверка H6: F_8 = {P ∈ F_2 : 3 ∤ P−1} (равенство множеств, доля).
  4. F_2: гэпы — топ-15 распределения, максимальный, средний.
  5. Пересечения: F_2∩F_3, F_2∩F_5, F_2∩F_10 (доли).
  6. Время и завершение.

Оптимизация: наименьший простой делитель (решето) для факторизации P−1,
тесты примитивности pow при делении порядка на простые делители.

Запуск: python3 ath/research/binary_cyclic_1e6.py [LIMIT]
"""
import sys
import time
from collections import Counter

A_ARTIN = 0.3739558136
BASES = (2, 3, 5, 6, 7, 8, 10, 11)


def spf_upto(n):
    """Наименьший простой делитель всех чисел до n (решето Эратосфена)."""
    spf = list(range(n + 1))
    if n >= 0:
        spf[0] = 0
    if n >= 1:
        spf[1] = 1
    i = 2
    while i * i <= n:
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def factorize_spf(n, spf):
    """Факторизация n по таблице наименьших простых делителей."""
    f = {}
    while n > 1:
        q = spf[n]
        c = 0
        while n % q == 0:
            n //= q
            c += 1
        f[q] = c
    return f


def order_of(b, p, fac):
    """ord_p(b): сведение порядка (p−1) делением на простые делители."""
    o = p - 1
    for q in fac:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
    t0 = time.time()
    spf = spf_upto(limit)
    primes2 = [p for p in range(3, limit) if spf[p] == p]  # нечётные простые P < limit
    nP = len(primes2)
    facs = {p: factorize_spf(p - 1, spf) for p in primes2}
    t_pre = time.time() - t0

    print("=== 0. КОНТЕКСТ ===")
    print(f"LIMIT = {limit} (простые P < {limit})")
    print(f"простых всего: {nP + 1} (включая 2); нечётных (база плотностей): {nP}")
    print(f"константа Артина A = {A_ARTIN:.10f};  A^2 = {A_ARTIN ** 2:.6f}")
    print(f"решето + факторизации P−1: {t_pre:.2f} с")
    print()

    print("=== 1. КЛАССЫ F_b: мощность и плотность (доля от числа нечётных простых) ===")
    F = {}
    for b in BASES:
        lst = [p for p in primes2 if b % p != 0 and order_of(b, p, facs[p]) == p - 1]
        F[b] = lst
        dens = len(lst) / nP
        dev = (dens / A_ARTIN - 1.0) * 100.0
        print(f"b={b:2d}: |F_{b}|={len(lst):5d}  плотность={dens:.6f}  отклонение от A={dev:+.2f}%  "
              f"первые: {', '.join(map(str, lst[:10]))}")
        print(f"        последние: {', '.join(map(str, lst[-3:]))}")
    print()

    print("=== 2. F_2: РАСПРЕДЕЛЕНИЕ ПО mod 8 И mod 24 ===")
    f2 = F[2]
    m8 = Counter(p % 8 for p in f2)
    m24 = Counter(p % 24 for p in f2)
    print("F_2 mod 8:", {r: m8.get(r, 0) for r in (1, 3, 5, 7)})
    print(f"  доля ≡3 mod 8: {m8.get(3, 0) / len(f2):.6f};  доля ≡5 mod 8: {m8.get(5, 0) / len(f2):.6f}")
    print("F_2 mod 24 (ненулевые):", {r: m24[r] for r in range(24) if m24.get(r, 0)})
    pm24 = Counter(p % 24 for p in primes2)
    print("контекст: все нечётные простые по mod 24 (ненулевые):",
          {r: pm24[r] for r in range(24) if pm24.get(r, 0)})
    print("контекст: доля F_2 внутри класса mod 24:")
    for r in range(24):
        if pm24.get(r, 0):
            print(f"  r={r:2d}: простых {pm24[r]:5d}; из них F_2 {m24.get(r, 0):4d} "
                  f"(доля {m24.get(r, 0) / pm24[r]:.4f})")
    print()

    print("=== 3. H6: F_8 = {P ∈ F_2 : 3 ∤ P−1}? ===")
    f8 = F[8]
    s2, s8 = set(f2), set(f8)
    target = {p for p in f2 if (p - 1) % 3 != 0}
    sym = s8 ^ target
    print(f"|F_2|={len(s2)};  |F_8|={len(s8)};  |{{P∈F_2 : 3∤P−1}}|={len(target)}")
    print(f"равенство множеств: {s8 == target};  |симметрическая разность| = {len(sym)}")
    if sym:
        print("первые расхождения:", sorted(sym)[:10])
    print(f"доля |F_8| / |F_2| = {len(s8) / len(s2):.6f}  ({len(s8) / len(s2) * 100:.2f}%)")
    cnt_5_11 = sum(1 for p in f2 if p % 24 in (5, 11))
    cnt_13_19 = sum(1 for p in f2 if p % 24 in (13, 19))
    print(f"внутри F_2:  P≡5 или 11 mod 24: {cnt_5_11} ({cnt_5_11 / len(s2):.6f});  "
          f"P≡13 или 19 mod 24: {cnt_13_19} ({cnt_13_19 / len(s2):.6f})")
    print(f"(3∤P−1 ⇔ P≡5,11 mod 24, кроме P=3; проверка: 3∈F_2: {3 in s2}, 3∈F_8: {3 in s8})")
    print()

    print("=== 4. F_2: ГЭПЫ ===")
    gaps = [f2[i + 1] - f2[i] for i in range(len(f2) - 1)]
    cnt = Counter(gaps)
    print(f"число гэпов: {len(gaps)}; средний: {sum(gaps) / len(gaps):.3f}; "
          f"медиана: {sorted(gaps)[len(gaps) // 2]}")
    print("топ-15 гэпов (гэп, число, доля):")
    for g, c in cnt.most_common(15):
        print(f"  gap={g:5d}: {c:5d}  доля={c / len(gaps):.6f}")
    mg = max(gaps)
    i = gaps.index(mg)
    print(f"максимальный гэп: {mg}  между P={f2[i]} и P={f2[i + 1]}")
    print("топ-8 по величине гэпа:", sorted(cnt.items(), key=lambda kv: -kv[0])[:8])
    print()

    print("=== 5. ПЕРЕСЕЧЕНИЯ КЛАССОВ ===")
    for (b1, b2) in ((2, 3), (2, 5), (2, 10)):
        sa, sb = set(F[b1]), set(F[b2])
        inter = sa & sb
        print(f"|F_{b1} ∩ F_{b2}| = {len(inter)}  доля от простых = {len(inter) / nP:.6f}  "
              f"доля от |F_{b1}| = {len(inter) / len(sa):.6f}  (A^2≈{A_ARTIN ** 2:.6f})")
        print(f"        первые: {', '.join(map(str, sorted(inter)[:8]))}")
    print()

    t1 = time.time()
    print(f"ВРЕМЯ ПРОГОНА (без I/O): {t1 - t0:.1f} с (из них подготовка {t_pre:.1f} с)")
    print("RESULT: завершено")


if __name__ == "__main__":
    main()
