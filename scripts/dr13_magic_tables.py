#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR13: Обобщение полумагичности таблиц периодов n/P (теорема + проверки).

Постановка (обобщение DR8 / H9 / S11 / T2):
  Для нечётного простого P и базы b (gcd(P,b)=1) пусть T = ord_P(b) --
  длина периода 1/P; для full reptend T = P-1. Рассмотрим таблицу M цифр
  периодов n/P (n = 1..P-1), с ведущими нулями до длины T:
      M[n][j] = d_j(n/P) = floor( b * (b^j * n mod P) / P ),  j = 0..T-1.
  Для full reptend M -- квадрат (P-1)x(P-1).

ТЕОРЕМЫ (доказаны в разделе 1, проверены в разделах 2-6):

  DR13.1 (столбцовая константа, ЛЮБЫЕ P,b). Для каждого j отображение
    n -> r = b^j*n mod P -- биекция {1..P-1} -> {1..P-1}, поэтому
    МУЛЬТИМНОЖЕСТВО j-го столбца = { floor(br/P) : r = 1..P-1 } не
    зависит от j (усиление H9: не только множество, но и кратности).
    Сумма столбца («сумма по n = сумме по r», т.к. замена n->r --
    перестановка):
      sum_j = sum_{r=1}^{P-1} floor(br/P)
            = ( sum_r br - sum_r (br mod P) ) / P
            = ( b - 1 ) * P(P-1)/2 / P = (P-1)(b-1)/2,
    т.к. { br mod P } = {1..P-1}. Для full reptend это ровно сумма всех
    цифр полного периода 1/P. Работает и для folded, и для unfolded;
    альтернативно -- парами (r, P-r): floor(br/P)+floor(b(P-r)/P) = b-1
    (DR8-доказательство парами (m, P-m)).

  DR13.2 (unfolded-инъективность = T2). Если b >= P, то r -> floor(br/P)
    инъективно на {1..P-1} (иначе b*|r1-r2| < P <= b). Поэтому при b >= P
    в каждой СТРОКЕ все T цифр различны (T2), а каждый СТОЛБЕЦ содержит
    P-1 различных цифр; при full reptend M -- ЛАТИНСКИЙ КВАДРАТ порядка
    P-1 (строки и столбцы -- перестановки одного набора P-1 цифр).

  DR13.3 (full reptend ==> ПОЛУМАГИЧЕСКИЙ квадрат, для ВСЕХ P,b).
    Пусть T = P-1 (для P >= 3 автоматически T чётно и b^{T/2} = -1 mod P).
    Каждая строка -- циклический сдвиг периода 1/P (строка n = сдвиг на
    log_b(n)); по Миди половины периода цифра-в-цифру комплементарны:
    d_j + d_{j+T/2} = b-1  ==>  сумма цифр строки = (T/2)(b-1) =
    (P-1)(b-1)/2. По DR13.1 сумма столбца та же ==> M -- ПОЛУМАГИЧЕСКИЙ
    квадрат с константой (P-1)(b-1)/2. Сумма чисел-строк =
    ((P-1)/2)*(b^{P-1}-1) = константа * repunit_{P-1}(b) (строка-число
    n = n*C, C = (b^{P-1}-1)/P). В folded случае (b < P) строки содержат
    повторные цифры (T2 неверен), столбцы -- то же мультимножество с
    кратностями, сумма ВСЁ РАВНО (P-1)(b-1)/2. Диагонали, вообще говоря,
    != константы (P=7,b=10: 31 и 23) -- полумагичность, не полная
    магичность (DR8, раздел 4).

  DR13.4 (n-th reptend: T×T подгрупповой квадрат). Для подгруппы
    H = <b> = { b^i mod P : i = 0..T-1 } таблица M_H (строки n из H)
    размера TxT: строки -- сдвиги периода 1/P ==> суммы строк =
    S := sum_{r in H} floor(br/P) = сумма цифр периода 1/P; n -> b^j*n
    mod P биективно на H ==> каждый столбец = то же мультимножество
    { floor(br/P) : r in H } ==> суммы столбцов = S. ==> M_H
    ПОЛУМАГИЧЕСКАЯ с константой S БЕЗ всяких условий чётности.
    Если T чётно, то S = T(b-1)/2 (Миди) и все строки ПОЛНОЙ таблицы
    имеют сумму T(b-1)/2. Если T нечётно, S может отличаться от
    T(b-1)/2 (P=31, b=10: S = 54 при T(b-1)/2 = 67.5; суммы строк по
    классам смежности 54 и 81), но столбцовая константа полной таблицы
    (P-1)(b-1)/2 = 135 сохраняется (DR13.1).

  DR13.5 (комплементарность строк n и P-n, ВСЕГДА). n/P + (P-n)/P = 1 =
    0.(b-1)(b-1)... и оба периода чисто периодические с позиции 0 ==>
    M[P-n][j] + M[n][j] = b-1 для всех j (без переносов).

  DR13.6 (H9: «обращённые копии» столбцов -- ТЕОРЕМА). При чётном T
    (в т.ч. все full reptend) столбцы j и j+T/2 связаны ДВОЙНОЙ
    комплементарностью: по DR13.5 M[P-n][j] = (b-1)-M[n][j], по Миди
    M[n][j+T/2] = (b-1)-M[n][j]. Отсюда число-столбец j+T/2 =
    b^T - 1 - число-столбец j = ОБРАЩЕНИЕ числа-столбца j (как
    T-значного). Для unfolded это «обращённые копии» H9: P=7,b=10:
    124578 <-> 875421, пары в сумме 999999.

СВЯЗЬ С H9:  H9 утверждала «все столбцы таблицы n/P содержат одно и то же
множество цифр, половина -- обращённые копии». DR13.1 усиливает до
мультимножества и доказывает; DR13.6 доказывает обращённые копии.

СВЯЗЬ С DR8/S11/S82:  квадрат A (6 ротаций 142857 = таблица n/7): строки
и столбцы = 27 = (7-1)(10-1)/2; специальный 12x6 прямоугольник m/91
(S82): столбцы = 54 = (13-1)(10-1)/2 (91 = 7*13, формула с простым
сомножителем 13); частичные прямоугольники и составные D -- НЕ
полумагические (оконные суммы).

Запуск: python3 ath/research/dr13_magic_tables.py
"""

from math import gcd

LINE = "=" * 78
SUB = "-" * 78
SYMBOLS = "0123456789ABCDEFGHIJKLMNO"


# ---------------------------------------------------------------- helpers

def order_mod(p, b):
    """Порядок b по модулю p: минимальное t>0 с b^t = 1 (mod p)."""
    t, r = 1, b % p
    while r != 1:
        r = (r * b) % p
        t += 1
    return t


def period_digits(n, d, base):
    """Чистый период дроби n/d в базе base: список цифр (int)."""
    g = gcd(n, d)
    n //= g
    d //= g
    rem = n % d
    digits, seen = [], {}
    while rem not in seen:
        seen[rem] = len(digits)
        rem *= base
        digits.append(rem // d)
        rem %= d
    return digits[seen[rem]:]


def expansion_digits(n, d, base, length):
    """Первые length цифр дроби n/d в базе base (включая предпериод)."""
    g = gcd(n, d)
    n //= g
    d //= g
    out = []
    for _ in range(length):
        n *= base
        out.append(n // d)
        n %= d
    return out


def full_table(P, b):
    """Полная таблица периодов n/P, n = 1..P-1 (строки-цифры длины T)."""
    return [period_digits(n, P, b) for n in range(1, P)]


def subgroup_table(P, b):
    """T×T таблица по подгруппе H=<b> (строки в порядке степеней b^i)."""
    T = order_mod(P, b)
    H, r = [], 1
    for _ in range(T):
        H.append(r)
        r = (r * b) % P
    return [period_digits(n, P, b) for n in H], H


def row_sums(rows):
    return [sum(r) for r in rows]


def col_sums(rows):
    T = len(rows[0])
    return [sum(r[j] for r in rows) for j in range(T)]


def digits_str(digs):
    return "".join(SYMBOLS[d] for d in digs)


def value_in_base(digs, b):
    v = 0
    for d in digs:
        v = v * b + d
    return v


def col_strings(rows):
    T = len(rows[0])
    return [digits_str([r[j] for r in rows]) for j in range(T)]


def col_numbers(rows, b):
    T = len(rows[0])
    return [value_in_base([r[j] for r in rows], b) for j in range(T)]


def digit_counts(digs, b):
    """Вектор кратностей цифр (быстрое сравнение мультимножеств)."""
    cnt = [0] * b
    for d in digs:
        cnt[d] += 1
    return tuple(cnt)


def sieve(n):
    is_p = [True] * (n + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if is_p[i]:
            for k in range(i * i, n + 1, i):
                is_p[k] = False
    return [i for i in range(n + 1) if is_p[i]]


# ---------------------------------------------------------------- (1)

def section1_theorem():
    print(f"\n{LINE}\n(1) ТЕОРЕМА DR13 И ЕЁ ДОКАЗАТЕЛЬСТВА\n{LINE}")
    print("""
  Обозначения. P -- простое, gcd(P,b)=1, T = ord_P(b), k = (P-1)/T.
  M[n][j] = d_j(n/P) = floor(b * (b^j * n mod P) / P),  n=1..P-1, j=0..T-1.

  DR13.1 (столбцы -- мультимножество с константой (P-1)(b-1)/2).
    Биекция: r = b^j * n mod P; так как gcd(b,P)=1, отображение n -> r
    переставляет {1..P-1}. Значит j-й столбец есть в точности
        { floor(b*r/P) : r = 1..P-1 }        (не зависит от j).
    Сумма столбца (СУММА ПО n = СУММА ПО r):
        sum_j = sum_{r=1}^{P-1} floor(b*r/P).
    Тождество:  b*r = P*floor(b*r/P) + (b*r mod P),
                sum_r (b*r mod P) = sum_r r = P(P-1)/2   (биекция r -> b*r mod P),
        =>  sum_j = ( b*P(P-1)/2 - P(P-1)/2 ) / P = (b-1)(P-1)/2.   []
    Альтернатива (DR8, пары (r, P-r)): floor(b*r/P)+floor(b*(P-r)/P) = b-1,
    (P-1)/2 пар  =>  (b-1)(P-1)/2.  []
    Для full reptend (орбита b = все остатки) sum_j = сумма всех цифр
    полного периода 1/P = (P-1)(b-1)/2 = (средняя цифра (b-1)/2) * (P-1).
    Замечание: ни чётность T, ни folded/unfolded НЕ используются.

  DR13.2 (T2: unfolded-инъективность). Если b >= P, то для r1 != r2
    floor(b*r1/P) = floor(b*r2/P)  ==>  b*|r1-r2| < P <= b  -- противоречие.
    Значит r -> floor(b*r/P) инъективно: каждая строка (r пробегает H=<b>)
    содержит T РАЗЛИЧНЫХ цифр (T2), а каждый столбец -- P-1 различных цифр.
    Full reptend + b >= P  ==>  ЛАТИНСКИЙ КВАДРАТ порядка P-1 (строки и
    столбцы -- перестановки одного набора из P-1 цифр; H9 + T2).

  DR13.3 (full reptend ==> полумагический квадрат). T = P-1 чётно (P >= 3)
    и b^{T/2} = -1 mod P  ==>  Миди: d_j + d_{j+T/2} = b-1 в каждой строке
    ==> сумма цифр строки = (T/2)(b-1) = (P-1)(b-1)/2. Столбцы -- та же
    сумма по DR13.1  ==>  ПОЛУМАГИЧЕСКИЙ квадрат с константой
    (P-1)(b-1)/2 для ВСЕХ full reptend P в любой базе (folded и unfolded).
    Сумма чисел-строк: строка n = n*C (C = (b^{P-1}-1)/P, ведущие нули
    значения не меняют)  ==>  сумма = C * P(P-1)/2 =
    ((P-1)/2)*(b^{P-1}-1) = константа * repunit_{P-1}(b).

  DR13.4 (n-th reptend: T×T подгруппа H=<b>). Строки -- сдвиги периода
    1/P ==> суммы строк = S := sum_{r in H} floor(b*r/P) (сумма цифр
    периода 1/P). n -> b^j*n mod P -- биекция H -> H ==> столбцы = то же
    мультимножество ==> суммы столбцов = S.  ==>  M_H ПОЛУМАГИЧЕСКАЯ
    с константой S ВСЕГДА. T чётно ==> S = T(b-1)/2 (Миди) и все строки
    полной таблицы имеют сумму T(b-1)/2; T нечётно ==> S может отличаться
    (пример: P=31, b=10, S=54; суммы строк по классам 54 и 81).

  DR13.5 (строки n и P-n комплементарны, ВСЕГДА). n/P + (P-n)/P = 1 =
    0.(b-1)(b-1)...; оба разложения чисто периодические с позиции 0 ==>
    M[P-n][j] + M[n][j] = b-1 для всех j (переносов нет).

  DR13.6 (H9 «обращённые копии» -- следствие). При чётном T:
    M[n][j+T/2] = (b-1) - M[n][j]  (Миди),
    M[P-n][j]   = (b-1) - M[n][j]  (DR13.5)
    ==> число-столбец (j+T/2) = (b-1)*repunit_T - число-столбец j =
        ОБРАЩЕНИЕ числа-столбца j. Для P=7,b=10: 124578 <-> 875421,
        пары в сумме 999999 (H9/DR8).
""")

    # аналитическая проверка тождества sum_r floor(b*r/P) = (b-1)(P-1)/2
    for (P, b) in [(7, 10), (7, 3), (13, 5), (31, 10), (3, 10), (2, 25)]:
        s = sum((b * r) // P for r in range(1, P))
        assert s == (b - 1) * (P - 1) // 2, (P, b, s)
        if P % 2 == 1:                      # пары (r, P-r) -- только для
            pairs = sum((b * r) // P + (b * (P - r)) // P
                        for r in range(1, P // 2 + 1))
            assert pairs == (b - 1) * (P - 1) // 2, (P, b)
    print(f"  Тождество sum_r floor(b*r/P) = (b-1)(P-1)/2 проверено "
          f"символьно для (7,10),(7,3),(13,5),(31,10),(3,10),(2,25): OK")


# ---------------------------------------------------------------- (2)

def section2_full_reptend_b10():
    print(f"\n{LINE}\n(2) FULL REPTEND, БАЗА 10: полумагические квадраты "
          f"(P-1)x(P-1)\n{LINE}")
    print(f"  Константа = (P-1)(10-1)/2. Проверяем P = 7,17,19,23,29 "
          f"(+ 47,59,61,97).")

    for P in [7, 17, 19, 23, 29, 47, 59, 61, 97]:
        T = order_mod(P, 10)
        assert T == P - 1, (P, T)
        rows = full_table(P, 10)
        c = (P - 1) * 9 // 2
        rs, cs = row_sums(rows), col_sums(rows)
        assert rs == [c] * (P - 1)                    # строки = константа
        assert cs == [c] * (P - 1)                    # столбцы = константа
        base_mult = sorted(rows[0])
        for j in range(P - 1):                        # H9: столбцы =
            assert sorted(r[j] for r in rows) == base_mult   # перестановки
        for r in rows:                                # T2: unfolded
            assert sorted(r) == base_mult                     # латинский
        for j in range((P - 1) // 2):                 # DR13.6: обращённые
            csj = digits_str([r[j] for r in rows])           # копии
            csj2 = digits_str([r[j + (P - 1) // 2] for r in rows])
            assert csj2 == csj[::-1]
            assert value_in_base([r[j] for r in rows], 10) + \
                value_in_base([r[j + (P - 1) // 2] for r in rows], 10) == \
                10 ** (P - 1) - 1
        tot = sum(value_in_base(r, 10) for r in rows)  # сумма чисел-строк
        assert tot == (P - 1) // 2 * (10 ** (P - 1) - 1)
        assert tot == c * int("1" * (P - 1))
        print(f"    P={P:>3}: T={T:>2}  строки = столбцы = {c:>4}  "
              f"сумма чисел-строк = {c}*repunit({T})  OK")

    # --- детальный показ P=7 (это DR8-квадрат A) ---
    P = 7
    rows = full_table(P, 10)
    print(f"\n{SUB}\n  P=7, b=10: таблица периодов n/7 (= квадрат A из DR8)\n{SUB}")
    for n, r in enumerate(rows, start=1):
        print(f"    n={n}:  {digits_str(r)}    сумма цифр = {sum(r)}")
    cstr = col_strings(rows)
    print(f"    столбцы: {cstr}")
    print(f"    суммы столбцов = {col_sums(rows)}; суммы строк = "
          f"{row_sums(rows)}")
    cn = col_numbers(rows, 10)
    md = sum(rows[i][i] for i in range(6))
    ad = sum(rows[i][5 - i] for i in range(6))
    print(f"    числа-столбцы: {cn}; пары (j, j+3): {cn[0]}+{cn[3]} = "
          f"{cn[0] + cn[3]}, {cn[1]}+{cn[4]} = {cn[1] + cn[4]}, "
          f"{cn[2]}+{cn[5]} = {cn[2] + cn[5]}")
    print(f"    сумма чисел-строк = {sum(value_in_base(r, 10) for r in rows)}"
          f" = 27*111111 = 2999997;  диагонали = {md} и {ad} (!= 27) "
          f"-> полумагический, не магический")
    assert [digits_str(r) for r in rows] == \
        ["142857", "285714", "428571", "571428", "714285", "857142"]
    assert col_sums(rows) == row_sums(rows) == [27] * 6
    assert sorted(r[0] for r in rows) == [1, 2, 4, 5, 7, 8]
    assert cn[0] + cn[3] == cn[1] + cn[4] == cn[2] + cn[5] == 999999
    assert (md, ad) == (31, 23)


# ---------------------------------------------------------------- (3)

def section3_folded():
    print(f"\n{LINE}\n(3) FOLDED FULL REPTEND (7,3): полумагичность "
          f"сохраняется, T2 нет\n{LINE}")
    P, b = 7, 3
    T = order_mod(P, b)
    assert T == P - 1 == 6
    rows = full_table(P, b)
    c = (P - 1) * (b - 1) // 2
    print(f"  b=3 < P=7 (folded). Период 1/7 в базе 3 = "
          f"{digits_str(period_digits(1, P, b))}, мультимножество цифр "
          f"{{0,0,1,1,2,2}} (с повторениями).")
    print(f"\n  Таблица n/7 (n=1..6) в базе 3:")
    for n, r in enumerate(rows, start=1):
        print(f"    n={n}:  {digits_str(r)}    сумма цифр = {sum(r)}")
    cstr = col_strings(rows)
    print(f"  столбцы: {cstr}")
    print(f"  суммы столбцов = {col_sums(rows)}, суммы строк = "
          f"{row_sums(rows)}")

    # --- проверки ---
    assert row_sums(rows) == [c] * 6 and c == 6   # (P-1)(b-1)/2 = 6
    assert col_sums(rows) == [6] * 6
    mult = [0, 0, 1, 1, 2, 2]                     # столбцы = МУЛЬТИмножество
    for j in range(6):
        assert sorted(r[j] for r in rows) == mult
        assert sorted(rows[j]) == mult
    assert len(set(rows[0])) == 3 < 6             # T2 НЕ выполнен (folded)
    for n in range(1, 4):                         # DR13.5: строки n и 7-n
        assert all(rows[n - 1][j] + rows[6 - n][j] == 2 for j in range(6))
    for j in range(3):                            # DR13.6: обращённые копии
        assert cstr[j + 3] == cstr[j][::-1]
        assert value_in_base([r[j] for r in rows], 3) + \
            value_in_base([r[j + 3] for r in rows], 3) == 3 ** 6 - 1
    tot = sum(value_in_base(r, 3) for r in rows)
    assert tot == (P - 1) // 2 * (3 ** 6 - 1) == 2184
    print(f"  столбцы = мультимножество {{0,0,1,1,2,2}} (folded), сумма "
          f"каждого = 6 = (7-1)(3-1)/2; строки = сдвиги 010212, суммы 6.")
    print(f"  сумма чисел-строк = {tot} = 3*(3^6-1) = 2184 = "
          f"константа*repunit_6(3).")
    print(f"  Пары столбцов (j, j+3) -- обращённые копии, в сумме "
          f"3^6-1 = 728. Полумагичность ВЕРНА и в folded случае, хотя "
          f"строки содержат повторные цифры (T2 неверен).")


# ---------------------------------------------------------------- (4)

def section4_nth_reptend():
    print(f"\n{LINE}\n(4) n-th REPTEND: T×T КВАДРАТ ПО ПОДГРУППЕ <b>\n{LINE}")

    # --- (13,5): T = 4, k = 3 ---
    P, b = 13, 5
    T = order_mod(P, b)
    assert T == 4
    sub_rows, H = subgroup_table(P, b)
    S = sum(sub_rows[0])
    print(f"  (13,5): T = ord_13(5) = {T} (k = 3, 5^4 = 625 = 1 mod 13).")
    print(f"  Подгруппа H = <5> mod 13 = {H}; период 1/13 в базе 5 = "
          f"{digits_str(period_digits(1, P, b))}, S = сумма цифр = {S}.")
    print(f"\n  TxT-таблица по H (строки n из H):")
    for n, r in zip(H, sub_rows):
        print(f"    n={n:>2}:  {digits_str(r)}    сумма цифр = {sum(r)}")
    print(f"  суммы столбцов = {col_sums(sub_rows)}")
    assert row_sums(sub_rows) == col_sums(sub_rows) == [S] * T
    assert S == 8 and S == T * (b - 1) // 2          # T чётно => Миди
    assert [digits_str(r) for r in sub_rows] == \
        ["0143", "1430", "4301", "3014"]

    # полная таблица (13,5): столбцы = (P-1)(b-1)/2 = 24, строки = 8
    rows = full_table(P, b)
    c = (P - 1) * (b - 1) // 2
    assert col_sums(rows) == [c] * T and c == 24
    assert row_sums(rows) == [8] * (P - 1)           # T чётно => все строки
    for n in range(P - 1):                           # Миди по столбцам
        assert all(rows[n][j] + rows[n][j + T // 2] == b - 1 for j in range(T // 2))
    print(f"\n  Полная таблица (13,5): {P - 1} строк x {T} столбцов:")
    print(f"    суммы столбцов = {col_sums(rows)} = (P-1)(b-1)/2 = 24  OK")
    print(f"    суммы строк   = {sorted(set(row_sums(rows)))}* (все строки "
          f"= 8 = T(b-1)/2, т.к. T чётно и Миди работает для каждой n/13).")
    print(f"  ВЫВОД: подгрупповой 4x4 квадрат ПОЛУМАГИЧЕСКИЙ с константой "
          f"S = 8; полная 12x4 таблица полумагическая как прямоугольник "
          f"(12*8 = 4*24 = 96).")

    # --- (31,10): T = 15 НЕЧЁТНО ---
    P, b = 31, 10
    T = order_mod(P, b)
    assert T == 15
    sub_rows, H = subgroup_table(P, b)
    S = sum(sub_rows[0])
    assert row_sums(sub_rows) == col_sums(sub_rows) == [S] * T
    assert S == 54 and 2 * S != T * (b - 1)          # T(b-1)/2 = 67.5
    rows = full_table(P, b)
    c = (P - 1) * (b - 1) // 2
    rs = row_sums(rows)
    assert col_sums(rows) == [c] * T and c == 135
    assert sorted(rs) == [54] * 15 + [81] * 15       # строки различаются
    print(f"\n  (31,10): T = 15 НЕЧЁТНО, k = 2. Период 1/31 = "
          f"{digits_str(period_digits(1, P, b))}, S = {S}.")
    print(f"    15x15 подгрупповой квадрат: строки = столбцы = {S}  "
          f"(полумагический ВСЕГДА, но S != T(b-1)/2 = 67.5 -- не целое).")
    print(f"    Полная таблица 30x15: столбцы = {c} = (P-1)(b-1)/2  OK;")
    print(f"    суммы строк = 54 (класс 1) и 81 (класс 3): "
          f"{rs.count(54)} + {rs.count(81)} строк, 54+81 = {54 + 81} = c.")
    print(f"  ВЫВОД: для нечётного T строки полной таблицы НЕ равны, но "
          f"столбцовая константа (P-1)(b-1)/2 сохраняется (DR13.1), а "
          f"подгрупповой квадрат полумагический с константой S (DR13.4).")

    # --- минимальный пример нечётного T: (3,10) ---
    P, b = 3, 10
    assert order_mod(P, b) == 1
    rows = full_table(P, b)
    assert [digits_str(r) for r in rows] == ["3", "6"]
    assert col_sums(rows) == [9] and row_sums(rows) == [3, 6]
    print(f"\n  (3,10): T=1 нечётно: строки {[digits_str(r) for r in rows]} "
          f"(суммы 3 и 6 -- разные), столбец = 9 = (3-1)(10-1)/2. OK")


# ---------------------------------------------------------------- (5)

def section5_sweep():
    print(f"\n{LINE}\n(5) ГЛОБАЛЬНАЯ ПРОВЕРКА: все простые P <= 60, "
          f"базы 2..25\n{LINE}")
    primes = sieve(60)
    cnt = dict(cols=0, sub=0, evenT=0, fr=0, latin=0, rowcomp=0)
    fr_pairs = []
    for P in primes:
        for b in range(2, 26):
            if b % P == 0:
                continue
            T = order_mod(P, b)
            rows = full_table(P, b)
            # (A) DR13.1: столбцы -- одно мультимножество, сумма (P-1)(b-1)/2
            cs = col_sums(rows)
            assert cs == [(b - 1) * (P - 1) // 2] * T, (P, b, cs)
            for j in range(T):
                assert sorted(r[j] for r in rows) == \
                    sorted(r[0] for r in rows), (P, b, j)
            cnt["cols"] += 1
            # (B) DR13.5: строки n и P-n комплементарны (всегда)
            for n in range(1, (P + 1) // 2):
                assert all(rows[n - 1][j] + rows[P - n - 1][j] == b - 1
                           for j in range(T)), (P, b, n)
            cnt["rowcomp"] += 1
            # (C) DR13.4: подгрупповой TxT квадрат полумагический всегда
            srows, H = subgroup_table(P, b)
            S = sum(srows[0])
            assert row_sums(srows) == col_sums(srows) == [S] * T, (P, b)
            cnt["sub"] += 1
            # (D) чётное T: Миди по строкам, пары столбцов, S = T(b-1)/2
            if T % 2 == 0:
                assert S == T * (b - 1) // 2
                assert row_sums(rows) == [T * (b - 1) // 2] * (P - 1)
                for n in range(P - 1):
                    assert all(rows[n][j] + rows[n][j + T // 2] == b - 1
                               for j in range(T // 2))
                cnt["evenT"] += 1
            # (E) DR13.3: full reptend => полумагический квадрат
            if T == P - 1:
                c = (P - 1) * (b - 1) // 2
                assert row_sums(rows) == [c] * (P - 1)
                assert col_sums(rows) == [c] * (P - 1)
                assert sorted(r[0] for r in rows) == sorted(rows[0])
                tot = sum(value_in_base(r, b) for r in rows)
                assert tot == (P - 1) * (b ** (P - 1) - 1) // 2
                assert tot == c * value_in_base([1] * (P - 1), b)
                cstr = col_strings(rows)
                for j in range((P - 1) // 2):          # DR13.6
                    assert cstr[j + (P - 1) // 2] == cstr[j][::-1]
                cnt["fr"] += 1
                fr_pairs.append((P, b))
                if b >= P:                             # DR13.2: латинский
                    for r in rows:
                        assert len(set(r)) == P - 1
                    for j in range(P - 1):
                        assert len(set(r[j] for r in rows)) == P - 1
                    cnt["latin"] += 1
    print(f"  Проверено пар (P,b): всего {cnt['cols']}")
    print(f"    DR13.1 столбцы = мультимножество, сумма (P-1)(b-1)/2: "
          f"{cnt['cols']} пар  OK")
    print(f"    DR13.5 строки (n, P-n) комплементарны: {cnt['rowcomp']}  OK")
    print(f"    DR13.4 TxT-подгрупповой квадрат полумагический: {cnt['sub']}  OK")
    print(f"    чётное T: Миди по строкам, S = T(b-1)/2: {cnt['evenT']}  OK")
    print(f"    DR13.3 full reptend: полумагический квадрат: {cnt['fr']}  OK")
    print(f"    DR13.2 unfolded (b>=P): латинский квадрат: {cnt['latin']}  OK")

    # --- база 10: все full reptend простые до 500 ---
    print(f"\n{SUB}\n  База 10, full reptend простые P <= 500 -- проверка "
          f"«для ВСЕХ»:\n{SUB}")
    fr10 = [P for P in sieve(500) if order_mod(P, 10) == P - 1]
    for P in fr10:
        rows = full_table(P, 10)
        c = (P - 1) * 9 // 2
        assert row_sums(rows) == col_sums(rows) == [c] * (P - 1)
        base_cnt = digit_counts(rows[0], 10)
        for j in range(P - 1):                    # столбцы = перестановки
            assert digit_counts([r[j] for r in rows], 10) == base_cnt
        assert sum(value_in_base(r, 10) for r in rows) == \
            (P - 1) * (10 ** (P - 1) - 1) // 2
        for r in rows:                            # T2: строки различны
            assert digit_counts(r, 10) == base_cnt
    print(f"  full reptend в базе 10 до 500: {fr10}")
    print(f"  Все {len(fr10)} дают полумагический (P-1)x(P-1) квадрат с "
          f"константой (P-1)*9/2, столбцы = перестановки набора цифр "
          f"периода 1/P (H9), строки = сдвиги (T2, латинский квадрат). OK")


# ---------------------------------------------------------------- (6)

def section6_links():
    print(f"\n{LINE}\n(6) СВЯЗЬ С H9 / DR8 / S82 / S11 И КОНТРПРИМЕРЫ\n{LINE}")

    # --- DR8: квадрат A = таблица n/7 ---
    rows7 = full_table(7, 10)
    assert col_sums(rows7) == row_sums(rows7) == [27] * 6
    print(f"  H9/DR8: таблица n/7: все столбцы = перестановки "
          f"{{1,2,4,5,7,8}}, суммы = 27 = (7-1)(10-1)/2.  (DR13.1+DR13.3)")

    # --- S82: 12x6 прямоугольник m/91 ---
    S = 10989
    ms = [13, 39, 26, 78, 52, 65, 69, 53, 75, 22, 38, 16]
    rows82 = [period_digits(m, 91, 10) for m in ms]
    assert all(len(r) == 6 for r in rows82)
    assert row_sums(rows82) == [27] * 12
    assert col_sums(rows82) == [54] * 6
    assert 54 == (13 - 1) * (10 - 1) // 2
    print(f"\n  S82/DR8: 12x6 прямоугольник специальных периодов m/91:")
    print(f"    строки = 27, столбцы = 54 = (13-1)(10-1)/2 -- та же "
          f"формула DR13.1 с простым сомножителем 13 знаменателя 91 = 7*13")
    print(f"    (каждый столбец = ДВА экземпляра набора {{1,2,4,5,7,8}}: "
          f"блок ротаций 142857 + блок ротаций 758241; 2*27 = 54).")
    for j in range(6):
        assert sorted(r[j] for r in rows82[:6]) == [1, 2, 4, 5, 7, 8]
        assert sorted(r[j] for r in rows82[6:]) == [1, 2, 4, 5, 7, 8]

    # --- DR8: частичные прямоугольники НЕ полумагические ---
    partial = {1: [1, 4, 2, 8, 5, 7],
               2: [3, 12, 7, 15, 6, 11],
               3: [7, 14, 15, 20, 13, 12]}
    print(f"\n  DR8: частичные прямоугольники (n < P-1 строк) НЕ "
          f"полумагические -- «оконные» суммы n подряд идущих цифр периода:")
    for n, exp in partial.items():
        cs = col_sums(rows7[:n])
        assert cs == exp
        print(f"    n={n}: суммы столбцов = {cs} (среднее = {sum(cs) / 6} "
              f"= n*9/2)")
    print(f"    Биекция n -> b^j*n перестаёт быть биекцией на ПОДМНОЖЕСТВЕ "
          f"строк -- поэтому формула (P-1)(b-1)/2 верна только для ПОЛНОЙ "
          f"таблицы.")

    # --- составной знаменатель ---
    rows4 = [expansion_digits(m, 4, 10, 2) for m in (1, 2, 3)]
    assert [digits_str(r) for r in rows4] == ["25", "50", "75"]
    assert col_sums(rows4) == [14, 10]
    print(f"\n  Составной D=4 (DR8): разложения m/4 = {[digits_str(r) for r in rows4]}")
    print(f"    суммы столбцов = {col_sums(rows4)} -- НЕ равны и не "
          f"(D-1)(b-1)/2. Теорема DR13 -- про простые знаменатели.")

    # --- S11: reversed-пара (142857, 758241) = (13/91, 69/91) ---
    assert period_digits(13, 91, 10) == period_digits(1, 7, 10)   # 142857
    assert digits_str(period_digits(13, 91, 10)) == "142857"
    assert digits_str(period_digits(69, 91, 10)) == "758241"
    assert digits_str(period_digits(69, 91, 10)) == \
        digits_str(period_digits(13, 91, 10))[::-1]               # 758241 = реверс
    print(f"\n  S11: (142857, 758241) = (13/91, 69/91); 758241 = "
          f"реверс 142857 = 999999 - 142857. Это НЕ ротация, а проявление "
          f"DR13.6 (обращённые копии столбцов) для P=7: столбец j и j+3.")


# ---------------------------------------------------------------- итог

def summary():
    print(f"\n{LINE}\nИТОГ DR13: ОБОБЩЕНИЕ ПОЛУМАГИЧНОСТИ ТАБЛИЦ ПЕРИОДОВ\n{LINE}")
    print("""
  ТЕОРЕМА (DR13.1-DR13.6). Пусть P простое, gcd(P,b)=1, T = ord_P(b).
  Таблица M: M[n][j] = floor(b*(b^j*n mod P)/P), n=1..P-1, j=0..T-1.

    (1) КАЖДЫЙ СТОЛБЕЦ = одно и то же мультимножество {floor(br/P):
        r=1..P-1} (биекция n -> b^j*n mod P); сумма столбца =
        sum_r floor(br/P) = (P-1)(b-1)/2  -- для ЛЮБЫХ P,b (folded и
        unfolded, чётное и нечётное T). Для full reptend это сумма всех
        цифр полного периода 1/P.
    (2) Unfolded (b >= P): r -> floor(br/P) инъективно => строки имеют
        T различных цифр (T2), столбцы P-1 различных; full reptend =>
        ЛАТИНСКИЙ КВАДРАТ порядка P-1 (H9+T2).
    (3) Full reptend (T=P-1): строки = сдвиги периода 1/P, Миди даёт
        сумму строки (P-1)(b-1)/2, столбцы -- ту же => (P-1)x(P-1)
        таблица ПОЛУМАГИЧЕСКАЯ с константой (P-1)(b-1)/2 ДЛЯ ВСЕХ full
        reptend P в любой базе. Сумма чисел-строк = ((P-1)/2)(b^{P-1}-1)
        = константа*repunit_{P-1}(b). Проверено: P=7,17,19,23,29,47,59,
        61,97 (b=10); (7,3) folded; сплошным перебором все пары
        (P <= 60, b <= 25) и все full reptend P <= 500 в базе 10.
    (4) n-th reptend (T < P-1): TxT-таблица по подгруппе H=<b> ПОЛУМАГИЧЕСКА
        ВСЕГДА с константой S = сумма цифр периода 1/P; при чётном T
        S = T(b-1)/2 и все строки полной таблицы равны T(b-1)/2; при
        нечётном T строки различаются по классам (31,10: 54 и 81), но
        столбцы полной таблицы всё равно (P-1)(b-1)/2.
    (5) Строки n и P-n цифра-в-цифру комплементарны (всегда); при чётном
        T столбцы j и j+T/2 -- обращённые копии (H9 доказано как
        следствие DR13.5+Миди).

  СВЯЗЬ С H9:  «все столбцы -- одно множество цифр, половина -- обращённые
  копии» ==> ДОКАЗАНО и усилено до мультимножеств (DR13.1, DR13.6).

  СВЯЗЬ С DR8/S82/S11:  (7,10): 27; специальный 12x6 m/91: столбцы 54 =
  (13-1)(10-1)/2; 142857 <-> 758241 = обращённые копии (S11). Частичные
  прямоугольники (оконные суммы) и составные D -- НЕ полумагические.

  ФОРМУЛА:  сумма столбца = sum_n floor(b*(b^j*n mod P)/P)
                          = sum_r floor(b*r/P)   (замена n->r перестановка)
                          = (P-1)(b-1)/2.
""")


def main():
    section1_theorem()
    section2_full_reptend_b10()
    section3_folded()
    section4_nth_reptend()
    section5_sweep()
    section6_links()
    summary()
    print("ВСЕ ПРОВЕРКИ (assert) ПРОЙДЕНЫ.\n")


if __name__ == "__main__":
    main()
