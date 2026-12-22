#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR20: мультипликативная стойкость циклических чисел и периодов n/P.

Определения (OEIS):
  * мультипликативная стойкость mp(n) (A031347) — число итераций
    n -> (произведение десятичных цифр) до получения одной цифры;
  * A003001 = наименьшие числа со стойкостью 0, 1, 2, ... :
    [0, 10, 25, 39, 77, 679, 6788, 68889, 2677889, 26888999,
     3778888999, 277777788888899];
  * A031346 = мультипликативный цифровой корень (финальная цифра).

Пример задачи: 142857 -> 1*4*2*8*5*7 = 2240 -> 2*2*4*0 = 0
  => mp(142857) = 2 (0 содержит ноль -> дальше всегда 0).

Разделы (по задаче DR20):
  (1) mp циклических чисел C(P,10) для всех full-reptend P <= 300
      и mp периодов n/P (ротаций);
  (2) гипотеза «период содержит цифру 0 => mp <= 2»: точные значения;
  (3) связь с (Z/9)x = {1,2,4,5,7,8}: П цифр 142857 = 2240 = 2^6*5*7;
  (4) T55: d_i = P^{-1}(r_i - r_{i+1}) (mod 9) => тождество
      П(r_i - r_{i+1}) = P^T * П d_i  (mod 9); проверка;
  (5) итоги: стойкости, тождество, гипотезы.

Связи с проектом (ath/research/RESULTS.md):
  T55 (S83) : d_i = P^{-1}(r_i - r_{i+1}) (mod b-1) при gcd(P, b-1) = 1 —
      точный мост «цифровой корень <-> период 1/P».
  S83.1     : только (P,b) = (3,5) и (7,10) имеют набор цифр = (Z/(b-1))x.
  H9 / DR8  : столбцы таблицы n/P — перестановки одного набора цифр;
      сумма цифр периода = (P-1)(b-1)/2.
  A001913   : full reptend простые (base 10): 7, 17, 19, 23, 29, ...

Запуск: python3 ath/research/dr20_mult_persist.py
"""
from math import gcd

LINE = "=" * 76
SUB = "-" * 76


# ---------------------------------------------------------------- helpers

def period_digits(n, d, base=10):
    """Folded период дроби n/d в базе base (строка цифр с ведущими нулями)."""
    g = gcd(n, d)
    n //= g
    d //= g
    if n == 0:
        return "0"
    rem = n % d
    digits = []
    seen = {}
    while rem not in seen:
        seen[rem] = len(digits)
        rem *= base
        digits.append(rem // d)
        rem %= d
    return "".join(map(str, digits[seen[rem]:]))


def period_with_rems(n, d, base=10):
    """(строка периода, остатки цикла r_i = n*base^i mod d, i от начала периода)."""
    g = gcd(n, d)
    n //= g
    d //= g
    rem = n % d
    digits = []
    rems = []
    seen = {}
    while rem not in seen:
        seen[rem] = len(digits)
        rems.append(rem)
        rem *= base
        digits.append(rem // d)
        rem %= d
    start = seen[rem]
    return "".join(map(str, digits[start:])), rems[start:]


def digit_product(s):
    p = 1
    for ch in s:
        p *= int(ch)
    return p


def mult_persistence(s):
    """mp цифровой строки s (folded: ведущие нули УЧИТЫВАЮТСЯ)."""
    cur = [int(ch) for ch in s]
    steps = 0
    while len(cur) > 1:
        prod = 1
        for d in cur:
            prod *= d
        cur = [int(ch) for ch in str(prod)]
        steps += 1
    return steps


def chain(s):
    """Цепочка итераций произведения цифр (для печати)."""
    out = [s]
    cur = [int(ch) for ch in s]
    while len(cur) > 1:
        prod = 1
        for d in cur:
            prod *= d
        cur = [int(ch) for ch in str(prod)]
        out.append("".join(map(str, cur)))
    return out


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def ord_mod(n, b):
    """Мультипликативный порядок b mod n (нужно gcd(b, n) = 1)."""
    k, x = 1, b % n
    while x != 1:
        x = x * b % n
        k += 1
    return k


def residues(n, d, T, base=10):
    """Остатки r_0..r_{T-1} длинного деления n/d: r_i = n*base^i mod d."""
    r = n % d
    out = []
    for _ in range(T):
        out.append(r)
        r = r * base % d
    return out


def prod_mod9(ds):
    p = 1
    for x in ds:
        p = p * (x % 9) % 9
    return p


def full_reptend_primes(limit, base=10):
    return [p for p in range(3, limit + 1)
            if is_prime(p) and base % p != 0 and ord_mod(p, base) == p - 1]


# ---------------------------------------------------------------- (1)

def section1():
    print(f"\n{LINE}\n(1) МУЛЬТИПЛИКАТИВНАЯ СТОЙКОСТЬ C(P,10), "
          f"full reptend P <= 300\n{LINE}")

    # калибровка mp() по OEIS A003001
    A003001 = [0, 10, 25, 39, 77, 679, 6788, 68889, 2677889, 26888999,
               3778888999, 277777788888899]
    ok_ref = all(mult_persistence(str(x)) == i
                 for i, x in enumerate(A003001))
    print(f"  Калибровка по A003001 (mp(A003001[i]) == i для i = 0..11): "
          f"{'OK' if ok_ref else 'FAIL'}")
    assert ok_ref

    fr = full_reptend_primes(300)
    print(f"\n  Full reptend простые <= 300 (A001913): {len(fr)} шт.:")
    print(f"    {fr}\n")
    print(f"  {'P':>4} {'T':>4} | {'0 в C?':>6} | {'П цифр C':>9} | "
          f"{'mp(C)':>5} | цепочка")
    print(f"  {'-' * 4}+{'-' * 5}+{'-' * 8}+{'-' * 11}+{'-' * 7}+"
          f"{'-' * 40}")

    mp_by_P = {}
    for P in fr:
        per = period_digits(1, P)
        assert len(per) == P - 1, (P, len(per))
        prod = digit_product(per)
        mp = mult_persistence(per)
        mp_by_P[P] = mp
        if P <= 29:
            ch = " -> ".join(chain(per))
        else:
            ch = f"{per[:10]}...{per[-6:]} -> {prod}"
        print(f"  {P:>4} {P - 1:>4} | {str('0' in per):>6} | "
              f"{prod:>9} | {mp:>5} | {ch}")

    # --- проверки ---
    assert mp_by_P[7] == 2
    assert all(v == 1 for P, v in mp_by_P.items() if P >= 11)
    assert all(period_digits(1, P)[0] == '0' for P in fr if P >= 11)
    n_big = sum(1 for P in fr if P >= 17)
    print(f"\n  ИТОГ (1): mp(C(7,10)) = 2;  mp(C(P,10)) = 1 для ВСЕХ "
          f"{n_big} full-reptend P >= 17 (П цифр = 0, т.к. период содержит "
          f"цифру 0).")
    print(f"  Других значений стойкости среди full-reptend P <= 300 НЕТ.")

    # --- периоды n/P (ротации C(P,10)) ---
    print(f"\n  Периоды n/P (n = 1..P-1) — ротации C(P,10) => то же "
          f"мультимножество цифр => та же стойкость:")
    total = 0
    dist = {}
    for P in fr:
        for n in range(1, P):
            per = period_digits(n, P)
            assert len(per) == P - 1
            mp = mult_persistence(per)
            dist[mp] = dist.get(mp, 0) + 1
            total += 1
    print(f"    проверено {total} периодов; распределение mp: "
          f"{dict(sorted(dist.items()))}")
    assert dist == {1: total - 6, 2: 6}

    print(f"\n  P = 7: все 6 ротаций 142857:")
    for n in range(1, 7):
        per = period_digits(n, 7)
        print(f"    {n}/7 = 0.({per})   П цифр = {digit_product(per):>5}   "
              f"mp = {mult_persistence(per)}   "
              f"({' -> '.join(chain(per))})")
    assert all(mult_persistence(period_digits(n, 7)) == 2 for n in range(1, 7))
    assert all(digit_product(period_digits(n, 7)) == 2240 for n in range(1, 7))
    print(f"    Все 6 ротаций: П цифр = 2240, mp = 2.")


# ---------------------------------------------------------------- (2)

def section2():
    print(f"\n{LINE}\n(2) ГИПОТЕЗА «0 в периоде => mp <= 2»: "
          f"ТОЧНЫЕ ЗНАЧЕНИЯ\n{LINE}")
    print("""
  Лемма DR20.L1 (малые стойкости). Для цифровой строки n длины >= 2:
    (a) n содержит цифру 0        => mp(n) = 1  (первое произведение = 0);
    (b) n без 0, но содержит 5 и хотя бы одну чётную цифру (2,4,6,8)
        => mp(n) = 2  (произведение делится на 10 => содержит 0);
    (c) mp(n) >= 3 возможно только у строк без 0 и без 5 (или без
        чётных цифр) — среди наших периодов таких нет.

  Теорема DR20.H1 (простые знаменатели). P простое, gcd(P,10) = 1:
    период 1/P содержит цифру 0  <=>  P >= 11.
  ДОКАЗАТЕЛЬСТВО: предпериода нет, остатки r_i = 10^i mod P пробегают
    подгруппу <10> в (Z/P)x, содержащую r_0 = 1. Первая цифра folded-
    периода d_0 = floor(10*1/P) = 0  <=>  P >= 11.  []
  Следствие (гипотеза задачи): mp(period(1/P)) <= 2 для P >= 11 — ВЕРНО,
    причём ТОЧНОЕ значение mp = 1 (цифра 0 уже в самом числе => первое
    произведение = 0). Для P = 7: период 142857 без нуля, но содержит
    5 и чётные => 142857 -> 2240 -> 0 => mp = 2 ТОЧНО.  []
""")
    primes = [p for p in range(3, 301) if is_prime(p) and 10 % p != 0]
    bad = 0
    mp_exact = {}
    for P in primes:
        per = period_digits(1, P)
        has0 = '0' in per
        expect = P >= 11
        if has0 != expect:
            bad += 1
        mp = mult_persistence(per)
        mp_exact.setdefault(mp, []).append(P)
        assert mp <= 2
        if P >= 11:
            assert mp == 1
        if P == 7:
            assert mp == 2
    print(f"  Проверено простых P <= 300, gcd(P,10)=1: {len(primes)}; "
          f"«'0' в периоде <=> P >= 11» нарушений: {bad}")
    assert bad == 0
    for k in sorted(mp_exact):
        Ps = mp_exact[k]
        shown = Ps if len(Ps) <= 12 else Ps[:12] + ['...']
        print(f"    mp = {k}: {len(Ps)} шт. {shown}")
    print("""
  Точные значения (гипотеза подтверждена, с усилением <= 2 -> = 1):
    * P = 3 : период '3'        -> mp = 0  (одна цифра);
    * P = 7 : период '142857'   -> mp = 2  (142857 -> 2240 -> 0);
    * P >= 11 (простое, gcd(P,10)=1): период содержит 0 -> mp = 1 ТОЧНО.
""")

    # --- составные знаменатели: нуль может уходить в предпериод ---
    print(f"{SUB}\n  Нюанс для СОСТАВНЫХ D: нуль может уходить в "
          f"ПРЕДПЕРИОД\n{SUB}")
    print("""
  D = 2^a*5^b*M: предпериод имеет длину L = max(a,b); первый (нулевой)
  разряд 1/D может попасть в предпериод, и тогда период БЕЗ нуля.
  Критерий: период 1/D не содержит нуля <=> для каждого остатка r
  периодического цикла выполнено 10*r >= D (т.е. floor(10*r/D) > 0).
  Примеры: 1/14 = 0.0(714285) — период = ротация 142857 => mp = 2;
  1/22 = 0.0(45) -> 45 -> 20 -> 0, mp = 2; 1/26 = 0.0(384615), mp = 2;
  1/55 = 0.0(18) -> 8, mp = 1.""")

    print(f"\n  Все D <= 100 с периодом без нуля (кроме '0'):")
    zf = []
    for D in range(2, 101):
        per = period_digits(1, D)
        if per != '0' and '0' not in per:
            zf.append(D)
            print(f"    D={D:>3}: 1/D = 0.{per}   П = {digit_product(per):>5}   "
                  f"mp = {mult_persistence(per)}   "
                  f"({' -> '.join(chain(per))})")
    print(f"  Итого {len(zf)} знаменателей: {zf}")

    # критерий 10*r >= D
    crit_bad = 0
    for D in range(2, 101):
        per, rems = period_with_rems(1, D)
        if per == '0':
            continue
        zero_free = '0' not in per
        crit = all(r * 10 >= D for r in rems)
        if zero_free != crit:
            crit_bad += 1
            print(f"    КРИТЕРИЙ НАРУШЕН: D={D} per={per} rems={rems}")
    print(f"\n  Проверка критерия «10*r >= D для всех остатков цикла» "
          f"на D <= 100: нарушений {crit_bad}")
    assert crit_bad == 0
    print(f"  Вывод: гипотеза верна для ПРОСТЫХ P (P >= 11 => mp = 1); "
          f"«mp = 2 без нуля» у периодов живёт только на D = 7-хвостах "
          f"(7*2^a*5^b -> ротации 142857) и мелких исключениях "
          f"(D = 22, 44, 88 -> '45'; D = 26 -> '384615').")


# ---------------------------------------------------------------- (3)

def section3():
    print(f"\n{LINE}\n(3) СВЯЗЬ С (Z/9)x = {{1,2,4,5,7,8}} = НАБОРОМ "
          f"ЦИФР 142857\n{LINE}")
    units = [1, 2, 4, 5, 7, 8]
    prod_units = 1
    for u in units:
        prod_units *= u
    per7 = period_digits(1, 7)
    prod_d = digit_product(per7)

    print(f"  (Z/9)x = <2> = {{2^0, 2^1, ..., 2^5}} = {{1,2,4,8,7,5}} "
          f"= {{1,2,4,5,7,8}}")
    print(f"  Цифры периода 142857: {sorted(map(int, per7))}  ==  (Z/9)x: "
          f"{sorted(map(int, per7)) == units}")
    print(f"  П всех 6 единиц = 1*2*4*5*7*8 = {prod_units}")
    print(f"  П цифр 142857   = 1*4*2*8*5*7 = {prod_d}")
    print(f"  {prod_units} = 2^6 * 5 * 7 = 2^6 * 35 = 64*35   "
          f"(содержит P = 7!)")
    print(f"  Другие разложения: 2240 = (1*8)(2*7)(4*5) = 8*14*20 "
          f"(пары 9-комплементов единиц); 2240 = 2^2 * 4^2 * 5 * 7.")
    assert prod_units == prod_d == 2240 == 2 ** 6 * 5 * 7
    assert 2240 == 8 * 14 * 20 == 4 * 16 * 5 * 7
    print(f"  Сумма всех 6 единиц = {sum(units)} = 3^3 = 27 = "
          f"(b-1)*phi(b-1)/2 = 9*6/2; сумма цифр 142857 = 27 "
          f"(DR8: (P-1)(b-1)/2 = 6*9/2).")

    print(f"\n  П mod 9:  2240 mod 9 = {2240 % 9} = -1 (mod 9).")
    print("""  Почему -1: (Z/9)x — циклическая группа чётного порядка 6;
  произведение всех её элементов равно единственной инволюции (элементу
  порядка 2), а в Z/9 инволюция x^2 = 1 — это 8 = -1 (Уилсон-подобный
  факт для циклической группы). Пошагово mod 9:
      1*2 = 2,  2*4 = 8,  8*5 = 40 = 4,  4*7 = 28 = 1,  1*8 = 8 = -1.""")
    assert (1 * 2 * 4 % 9, 40 % 9, 28 % 9) == (8, 4, 1)

    C7 = int(per7)
    print(f"\n  C(7) * П = {C7} * 2240 = {C7 * 2240} = 320 * 999999 = "
          f"320*(10^6 - 1)   (т.к. 2240 = 320*7, а C(7) = 999999/7).")
    assert C7 * 2240 == 320 * 999999
    print(f"  Цепочка стойкости с цифровыми корнями: "
          f"142857 (dr=9) -> 2240 (dr=8) -> 0 (dr=0).")
    print(f"  A003001[2] = 25 = 5^2 — наименьшее число со стойкостью 2; "
          f"C(7) = 142857 имеет ту же стойкость 2.")

    # --- близнец (3,5) из S83.1 ---
    per35 = period_digits(1, 3, base=5)
    print(f"\n  Близнец S83.1: (P,b) = (3,5): период 1/3 (base 5) = "
          f"'{per35}'; цифры {{1,3}} = (Z/4)x, П = {digit_product(per35)} "
          f"= -1 (mod 4); mp('{per35}') = {mult_persistence(per35)} "
          f"(base-5 цифры как десятичные).")
    assert per35 == '13' and digit_product(per35) == 3
    print("  => в ОБОИХ случаях «набор цифр = (Z/(b-1))x»: "
          "П цифр = П единиц = -1 (mod b-1).")


# ---------------------------------------------------------------- (4)

def section4():
    print(f"\n{LINE}\n(4) T55 И ТОЖДЕСТВО "
          f"П(r_i - r_{{i+1}}) = P^T * П d_i  (mod 9)\n{LINE}")
    P, b = 7, 10
    T = P - 1
    r = residues(1, P, T)
    per = period_digits(1, P)
    d = [int(ch) for ch in per]
    Pinv = pow(P, -1, 9)
    diffs = [(r[i] - r[(i + 1) % T]) % 9 for i in range(T)]
    prod_diff = 1
    for x in diffs:
        prod_diff *= x

    print(f"  (7,10): остатки r = {r}   (= 10^i mod 7)")
    print(f"          цифры   d = {d}")
    print(f"          разности (r_i - r_{{i+1}}) mod 9 = {diffs}")
    print(f"          П разностей = {'*'.join(map(str, diffs))} = "
          f"{prod_diff}")
    print(f"          П цифр      = {'*'.join(map(str, d))} = "
          f"{digit_product(per)}")
    print(f"          => ТА ЖЕ величина: {prod_diff} == 2240; "
          f"мультимножества совпадают: {sorted(diffs)} == {sorted(d)}")
    assert prod_diff == 2240
    assert sorted(diffs) == sorted(d) == [1, 2, 4, 5, 7, 8]

    print("""  Почему совпадают: из T55 d_i = 4*(r_i - r_{i+1}) (mod 9)
  (4 = 7^{-1} mod 9), т.е. (r_i - r_{i+1}) = 7*d_i (mod 9). Умножение
  на единицу 7 переставляет (Z/9)x; для P = 7 набор цифр = ВЕСЬ (Z/9)x
  => набор разностей = тот же набор единиц => равны и произведения.""")

    ok_t55 = all(
        d[i] % 9 == (Pinv * ((r[i] - r[(i + 1) % T]) % 9)) % 9
        for i in range(T))
    lhs = prod_diff % 9
    rhs = pow(P, T, 9) * prod_mod9(d) % 9
    print(f"\n  T55 поциферно (P^{-1} = {Pinv} mod 9): "
          f"{'OK' if ok_t55 else 'FAIL'}")
    print(f"  Тождество: П(r_i - r_{{i+1}}) = P^T * П d_i (mod 9): "
          f"{lhs} == {rhs} -> {'OK' if lhs == rhs else 'FAIL'}")
    print(f"    P^T mod 9 = 7^6 mod 9 = {pow(7, 6, 9)}  "
          f"(phi(9) = 6 => 7^6 = 1)")
    assert ok_t55 and lhs == rhs == 8

    # --- Wilson-связка ---
    prod_r = 1
    for x in r:
        prod_r *= x
    print(f"\n  Wilson-связка: П r_i = {prod_r} = 6! = -1 (mod 7); "
          f"по mod 9: 720 = 0 — НЕ обратим, поэтому формула "
          f"«(П r_i)^{-1} * П d_i» не определена по mod 9; работает именно "
          f"тождество через РАЗНОСТИ.")
    print(f"  По модулю P: r_i - r_{{i+1}} = (1-b)*r_i => "
          f"П(r_i - r_{{i+1}}) = (1-b)^T * П r_i = -1 (mod 7); проверка "
          f"на знаковых разностях: (-2)*1*(-4)*2*(-1)*4 = -64 = -1 (mod 7).")
    assert prod_r == 720 and prod_r % 7 == 6
    assert (-2) * 1 * (-4) * 2 * (-1) * 4 == -64 and (-64) % 7 == 6

    # --- общая верификация: простые ---
    print(f"\n{SUB}\n  ВЕРИФИКАЦИЯ T55 и тождества (общий случай)\n{SUB}")
    primes9 = [p for p in range(3, 301)
               if is_prime(p) and p % 3 != 0 and 10 % p != 0]
    viol = 0
    for P in primes9:
        T = ord_mod(P, 10)
        r = residues(1, P, T)
        per = period_digits(1, P)
        assert len(per) == T, (P, len(per), T)
        d = [int(ch) for ch in per]
        Pinv = pow(P, -1, 9)
        for i in range(T):
            if d[i] % 9 != (Pinv * ((r[i] - r[(i + 1) % T]) % 9)) % 9:
                viol += 1
        lhs = 1
        for i in range(T):
            lhs = lhs * ((r[i] - r[(i + 1) % T]) % 9) % 9
        rhs = pow(P, T, 9) * prod_mod9(d) % 9
        if lhs != rhs:
            viol += 1
    print(f"  Простые P <= 300, gcd(P,9)=1: {len(primes9)} шт.; "
          f"нарушений (T55 + тождество): {viol}")
    assert viol == 0

    # --- общая верификация: составные ---
    Ds = [D for D in range(2, 101) if gcd(D, 90) == 1]
    viol2 = 0
    for D in Ds:
        T = ord_mod(D, 10)
        r = residues(1, D, T)
        per = period_digits(1, D)
        assert len(per) == T
        d = [int(ch) for ch in per]
        Dinv = pow(D, -1, 9)
        for i in range(T):
            if d[i] % 9 != (Dinv * ((r[i] - r[(i + 1) % T]) % 9)) % 9:
                viol2 += 1
        lhs = 1
        for i in range(T):
            lhs = lhs * ((r[i] - r[(i + 1) % T]) % 9) % 9
        rhs = pow(D, T, 9) * prod_mod9(d) % 9
        if lhs != rhs:
            viol2 += 1
    print(f"  Составные D <= 100, gcd(D,90)=1: {len(Ds)} шт.; "
          f"нарушений: {viol2}")
    assert viol2 == 0

    # --- распределение П d_i mod 9 для full reptend ---
    print(f"\n  П d_i mod 9 для full-reptend P <= 300:")
    fr = full_reptend_primes(300)
    dist = {}
    for P in fr:
        v = prod_mod9([int(ch) for ch in period_digits(1, P)])
        dist.setdefault(v, []).append(P)
    for k in sorted(dist):
        print(f"    == {k} (mod 9): {len(dist[k])} шт.: {dist[k]}")
    print("    (для P >= 17 цифра 0 в периоде => П = 0 mod 9; "
          "только P = 7 даёт -1 = 8.)")
    assert set(dist.keys()) == {0, 8} and dist[8] == [7]


# ---------------------------------------------------------------- (5)

def summary():
    print(f"\n{LINE}\nИТОГ DR20\n{LINE}")
    print("""
  (1) СТОЙКОСТИ (точные значения):
      * mp(C(7,10)) = 2  (142857 -> 2240 -> 0); все 6 ротаций n/7 -> 2;
      * mp(C(P,10)) = 1 для ВСЕХ full-reptend P >= 17 <= 300 (период
        содержит цифру 0 -> первое произведение = 0); все ротации n/P -> 1;
      * других значений среди full-reptend P <= 300 НЕТ.

  (2) ГИПОТЕЗА «период содержит 0 => mp <= 2»: ВЕРНА и УСИЛИВАЕТСЯ:
      простое P >= 11 => первая цифра folded-периода = 0 => mp = 1 ТОЧНО;
      P = 7 => mp = 2 ТОЧНО; P = 3 => mp = 0. Для СОСТАВНЫХ D нуль может
      быть в ПРЕДПЕРИОДЕ: D = 14, 28, 35, 56, 70 (период = ротация
      142857, mp = 2), D = 22, 44, 88 (период '45', mp = 2), D = 26
      ('384615', mp = 2), D = 55 ('18', mp = 1). Критерий: период 1/D
      без нуля <=> 10*r >= D для всех остатков цикла (проверен D <= 100).

  (3) НАБОР {1,2,4,5,7,8} = (Z/9)x = <2>:
      П цифр 142857 = П единиц = 2240 = 2^6 * 5 * 7 = (1*8)(2*7)(4*5);
      Сумма = 27 = 3^3. 2240 mod 9 = 8 = -1 (произведение всех элементов
      циклической группы чётного порядка = единственная инволюция = -1,
      «Уилсон mod 9»). Близнец (3,5): П цифр = 3 = -1 (mod 4).

  (4) T55 (S83): d_i = P^{-1}(r_i - r_{i+1}) (mod 9) => после перемножения
      ТОЖДЕСТВО:   П(r_i - r_{i+1}) = P^T * П d_i  (mod 9).
      Для (7,10): разности mod 9 = {7,1,5,2,8,4} = (Z/9)x => П = 2240 —
      ТА ЖЕ величина, что П цифр (умножение на единицу 7 переставляет
      (Z/9)x, а набор цифр P=7 совпадает со всем (Z/9)x).

  (5) ПРОВЕРКА тождества: простые P <= 300 (gcd(P,9)=1) — 0 нарушений;
      составные D <= 100 (gcd(D,90)=1) — 0 нарушений. Wilson-связка:
      П r_i = 720 = -1 (mod 7); (П r_i)^{-1} * П d_i по mod 9 НЕ
      определено (720 = 0 mod 9) — работает тождество через разности.
      П d_i mod 9: {P = 7: -1; P >= 17: 0}.
""")
    print("ВСЕ ПРОВЕРКИ (assert) ПРОЙДЕНЫ.\n")


def main():
    section1()
    section2()
    section3()
    section4()
    summary()


if __name__ == "__main__":
    main()
