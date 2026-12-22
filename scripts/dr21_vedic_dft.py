#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR21: Ведический квадрат и DFT (связь с P8 / T44 / суммами Рамануджана).

Постановка (из задачи DR21):
  (1) Строки ведического квадрата k in (Z/(b-1))^x -- звёздные ломаные;
      их ДПФ = суммы Гаусса? Вычислить DFT последовательности
      s_k(j) = (k*j mod (b-1)), j = 1..b-2;  |DFT|^2 -- плоский?
      (k*j mod n -- мультипликативная свёртка; DFT от (k*j mod n) по j --
      характер-подобная сумма).
  (2) Сравнить с P8: DFT периода 1/P: X_k = (b - w^k) R_k / P;
      строки ведического квадрата = R-последовательности для каких P?
      (строка k = остатки k*j, а остатки периода = b^i:
       при b = k, P = n+1 = b?  для P = b-1 ... -- уточнить).
  (3) Проверить гипотезу: строка ведического квадрата имеет DFT с
      |values| in {sqrt(n), 0, n} (почти-плоский, как almost-perfect T44).
  (4) Для b = 10 (n = 9) вычислить все 6 строк-единиц и сравнить
      с DFT числа 142857 (период 1/7).
  (5) Связь с суммами Рамануджана c_q(k) (OEIS A054533):
      c_9(j) = sum_{(k,9)=1} exp(2*pi*i*k*j/9) -- вычислить.

Ключевые результаты (полные выводы -- при запуске):
  R1. Каждая строка s_k (k единица mod 9) -- перестановка {1..8}
      (все цифры, кроме 0);  sum_j s_k(j) = 36 = n(n-1)/2.
  R2. Комплементарность строк k и n-k:  s_{n-k}(j) = n - s_k(j)
      (Миди-подобная пара).  Для DFT длины N = n-1 = 8 это даёт
      A_{n-k}(m) = -A_k(m) при m != 0  =>  |A_k|^2 = |A_{n-k}|^2
      (изоспектральные пары {1,8}, {2,7}, {4,5}).
  R3. DFT длины 8 НЕ плоский: для каждой строки |A(m)|^2 принимает
      4 различных значения (все -- числа поля Q(sqrt 2)); DC = 36^2 = 1296.
      Гипотеза |values| in {sqrt(9), 0, 9} = {3, 0, 9} ОПРОВЕРГНУТА
      (нет ни нулей, ни 3, ни 9;  DC = 36).
  R4. DFT длины n = 9 (j = 0..8, корни zeta_9) имеет ТОЧНУЮ замкнутую
      форму:  P_k(m) = P_1(m * k^{-1} mod 9),  P_1(0) = 36,
      P_1(m) = 9/(zeta_9^{-m} - 1) = -9/2 + i*(9/2)*cot(pi*m/9), m != 0.
      => все 6 строк изоспектральны (одинаковый мультинабор DFT-значений,
      гармоники лишь переиндексируются умножением m -> m*k^{-1} mod 9).
      |P_1(m)| = 9/(2 sin(pi*m/9)), m != 0.  Гипотеза {3, 0, 9}
      опровергнута и здесь: |P| in {36, 13.157, 7, 5.196, 4.570}.
  R5. Связь с P8 (X_k = (b - w^k) R_k / P):
      * для 1/7 в базе 10: X = [27, -5+3*sqrt(3)i, 0, -11, 0, conj(X_1)]
        (Миди-нули чётных гармоник, X_3 = -(b+1)h(-7) = -11);
      * строки ведического квадрата НЕ являются R-последовательностями
        (b^i mod P) ни для какого P: кандидаты P = b (=n+1) и P = b-1
        вырождены в базе b (10^i mod 10 = 0; 10^i mod 9 = 1);
        точное уточнение: s_k(j) = k*j mod 9 = ПЕРВЫЙ остаток r_1
        периода дроби j/9 в базе k (r_i = k^i * j mod 9), т.е. строка --
        срез i = 1 таблицы остатков m/(b-1) в базе k (свёртка), а
        R-последовательности P8 -- её строки i = 0..T-1;
      * циклы строки k = смежные классы (Z/9)^x / <k> (n-th reptend
        структура орбит умножения на k) + цикл {3,6} (длина 1 при
        k = 1 mod 3, длина 2 при k = 2 mod 3);
      * DFT строки (zeta_9) -- полная аддитивная сумма по Z/9,
        R_k P8 -- сумма по подгруппе <b> -- обе характер-подобные
        суммы Гаусса (полная / подгрупповая).
  R6. Суммы Рамануджана: c_q(k) = sum_{(a,q)=1} exp(2*pi*i*a*k/q),
      формула Хёльдера c_q(k) = mu(q/g) * phi(q) / phi(q/g), g = gcd(q,k).
      c_9 = [6, 0, 0, -3, 0, 0, -3, 0, 0]  (j = 0..8) -- строка 9
      треугольника A054533 (в OEIS k = 1..9: 0,0,-3,0,0,-3,0,0,6).
      Связь со строками ведического квадрата:
        (i)  столбцовые суммы фаз:  sum_{k in (Z/9)^x} zeta_9^{s_k(j)} = c_9(j);
        (ii) сумма DFT строк:  sum_{k in (Z/9)^x} P_k(m) = 27*(9*delta_{m,0} - 1)
             (= 216 при m = 0, = -27 при m != 0).
  R7. Обобщение на произвольную базу b (n = b-1):
      для k in (Z/n)^x, s_k(j) = (k*j mod n):
        * s_k -- перестановка {1..n-1}, sum = n(n-1)/2;
        * s_{n-k}(j) = n - s_k(j)  =>  изоспектральность пар (k, n-k)
          для DFT длины n-1;
        * для DFT длины n: P_k(m) = P_1(m*k^{-1} mod n), P_1(0) = n(n-1)/2,
          P_1(m) = n/(zeta_n^{-m} - 1) при m != 0 -- все строки
          изоспектральны (проверено для b = 6, 10, 12, 16).

Связи с проектом:
  P8/T39/M25: X_k = (b - w^k) R_k / P (dft_digits_theorem.py);
  T44/M17/P51: almost-perfect |S(k)|^2 in {1, (P-1)^2} -- НЕ про
      перестановки-строки ведического квадрата, а про фазовые
      последовательности exp(2*pi*i*b^i/P) (мультипликативные характеры);
  P29: изоспектральность rot/rev -- аналог изоспектральности строк (k, n-k);
  S48.2 (n-th reptend): число циклов = число смежных классов (Z/9)^x/<k>;
  A054533 (OEIS): triangle of Ramanujan sums c_n(k).

Запуск: python3 ath/research/dr21_vedic_dft.py
"""
import cmath
import math
from math import gcd

B = 10
N_DOMAIN = B - 1                      # n = 9 (цифровые корни mod 9)
UNITS = [k for k in range(1, N_DOMAIN) if gcd(k, N_DOMAIN) == 1]  # (Z/9)^x
LINE = "=" * 76
SUB = "-" * 76


# ---------------------------------------------------------------- helpers

def vedic_row(k, n, j0=1, j1=None):
    """Строка ведического квадрата s_k(j) = (k*j) mod n, j = j0..j1-1."""
    if j1 is None:
        j1 = n
    return [(k * j) % n for j in range(j0, j1)]


def dft(seq):
    """DFT с корнями степени len(seq) (значения s_j в порядке j)."""
    N = len(seq)
    return [sum(seq[j] * cmath.exp(-2j * math.pi * m * j / N)
                for j in range(N)) for m in range(N)]


def fmt(z, nd=6):
    return ("% .*f%+.*fi" % (nd, z.real, nd, z.imag))


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def phi(n):
    r, d = n, 2
    while d * d <= n:
        if n % d == 0:
            r = r // d * (d - 1)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        r = r // n * (n - 1)
    return r


def mobius(n):
    r, d = 1, 2
    while d * d <= n:
        if n % d == 0:
            if n % (d * d) == 0:
                return 0
            r = -r
            n //= d
        d += 1
    if n > 1:
        r = -r
    return r


def ramanujan_direct(q, k):
    """Прямое определение: c_q(k) = sum_{(a,q)=1} exp(2 pi i a k / q)."""
    z = cmath.exp(2j * math.pi * k / q)
    return sum(z ** a for a in range(1, q + 1) if gcd(a, q) == 1)


def ramanujan_holder(q, k):
    """Формула Хёльдера: c_q(k) = mu(q/g) * phi(q) / phi(q/g), g = gcd(q,k)."""
    g = gcd(q, k)
    return mobius(q // g) * phi(q) // phi(q // g)


def order_mod(n, b):
    """Порядок b mod n (n > 1, gcd(b, n) = 1)."""
    if gcd(n, b) != 1:
        return 0
    m = phi(n)
    order = m
    d = 2
    mm = m
    while d * d <= mm:
        if mm % d == 0:
            while order % d == 0 and pow(b, order // d, n) == 1:
                order //= d
            while mm % d == 0:
                mm //= d
        d += 1
    if mm > 1:
        while order % mm == 0 and pow(b, order // mm, n) == 1:
            order //= mm
    return order


def period_remainders(P, b):
    """Остатки периода дроби 1/P в базе b: r_i = b^i mod P, i = 0..T-1.

    Требуется gcd(b, P) = 1 (препериод отсутствует), T = ord_P(b).
    """
    T = order_mod(P, b)
    r, rems = 1, []
    for _ in range(T):
        rems.append(r)
        r = r * b % P
    return rems


def cycles_of_perm(p):
    """Список циклов перестановки p: [v0 -> p[v0] -> ...] (в каноническом виде)."""
    seen = set()
    out = []
    for start in sorted(p):
        if start in seen:
            continue
        cyc, v = [], start
        while v not in seen:
            seen.add(v)
            cyc.append(v)
            v = p[v]
        out.append(cyc)
    return out


# ---------------------------------------------------------------- (0)

def overview():
    print(f"{LINE}\nВЕДИЧЕСКИЙ КВАДРАТ (b=10): таблица цифровых корней "
          f"i*j mod 9, i,j = 1..9\n{LINE}")
    rows = [[((i * j) % 9) or 9 for j in range(1, 10)] for i in range(1, 10)]
    print("  Строка 1..9 (цифровые корни, 9 вместо 0):")
    for i, r in enumerate(rows, 1):
        tag = " <-- единица mod 9 (звёздная ломаная)" if gcd(i, 9) == 1 else ""
        print("    k=%d: %s%s" % (i, " ".join("%2d" % x for x in r), tag))
    print(f"\n  Единицы (Z/9)^x = {UNITS}  ->  6 'строк-единиц' "
          f"(k взаимно просто с n = b-1 = 9).")
    print("  Строки k и 9-k попарно комплементарны (s_{9-k}(j) = 9 - s_k(j)),")
    print("  строки k и k^{-1} -- взаимно обратные перестановки.")
    assert rows[0][:8] == list(range(1, 9))


# ---------------------------------------------------------------- (1)

def section1():
    print(f"\n{LINE}\n(1) СТРОКИ-ЕДИНИЦЫ s_k(j) = (k*j mod 9), j = 1..8\n{LINE}")
    rows = {k: vedic_row(k, N_DOMAIN, 1, N_DOMAIN) for k in UNITS}
    for k in UNITS:
        r = rows[k]
        print("  k=%d: %s   сумма = %d" %
              (k, " ".join("%2d" % x for x in r), sum(r)))

    print(f"\n  Свойства (R1):")
    for k in UNITS:
        assert sorted(rows[k]) == list(range(1, N_DOMAIN)), k
        assert sum(rows[k]) == N_DOMAIN * (N_DOMAIN - 1) // 2 == 36
    print("    * каждая строка -- перестановка {1..8} (все цифры, кроме 0);")
    print("    * сумма каждой строки = 36 = n(n-1)/2 (DC-значение DFT);")
    print("    * s_{9-k}(j) = 9 - s_k(j)  (Миди-подобная комплементарность):")
    for k in (1, 2, 4):
        assert all(rows[N_DOMAIN - k][j] == N_DOMAIN - rows[k][j]
                   for j in range(N_DOMAIN - 1))
        print(f"      k={k} и k={N_DOMAIN - k}: "
              f"{rows[N_DOMAIN - k]} = 9 - {rows[k]}")

    print(f"\n  Звёздные ломаные: перестановка j -> s_k(j) на 9 точках; "
          f"циклы строки:\n    (на (Z/9)^x циклы = смежные классы по подгруппе "
          f"<k> -- n-th reptend структура S48.2;\n     на {{3,6}} -- цикл длины 2 "
          f"при k = 2 mod 3, две неподвижные точки при k = 1 mod 3)")
    for k in UNITS:
        perm = {j: rows[k][j - 1] for j in range(1, N_DOMAIN)}
        cyc = cycles_of_perm(perm)
        print("    k=%d (ord_9(k)=%d): %d циклов: %s" %
              (k, order_mod(9, k), len(cyc),
               ["(" + ",".join(map(str, c)) + ")" for c in cyc]))
        # проверка структуры циклов
        unit_cycles = [c for c in cyc if gcd(c[0], 9) == 1]
        non_cycles = [c for c in cyc if gcd(c[0], 9) != 1]
        assert len(unit_cycles) == phi(9) // order_mod(9, k), (k, cyc)
        if k % 3 == 1:
            assert non_cycles == [[3], [6]], (k, cyc)
        else:
            assert non_cycles == [[3, 6]] or non_cycles == [[6, 3]], (k, cyc)
    print("    Например k=2: орбита <2>={1,2,4,8,7,5} (= остатки периода 1/9 "
          "в базе 2!) + транспозиция (3,6).")


# ---------------------------------------------------------------- (2)

def section2():
    print(f"\n{LINE}\n(2) DFT СТРОК ДЛИНЫ N = n-1 = 8 (j = 1..8, корни "
          f"omega_8) -- плоский ли спектр?\n{LINE}")
    rows = {k: vedic_row(k, N_DOMAIN, 1, N_DOMAIN) for k in UNITS}
    A = {k: dft(rows[k]) for k in UNITS}
    N = N_DOMAIN - 1
    print(f"  Таблица |A_k(m)|^2 (m = 0..7):")
    print("    " + "".join("%11d" % m for m in range(N)))
    magsq = {}
    for k in UNITS:
        ms = [abs(A[k][m]) ** 2 for m in range(N)]
        magsq[k] = ms
        print("  k=%d: " % k + "".join("%11.4f" % x for x in ms))

    print(f"\n  Анализ (R2, R3):")
    print("    * DC (m=0) = 36^2 = 1296 для ВСЕХ строк (сумма {1..8});")
    print("    * спектр НЕ плоский: |A_k(m)|^2 принимает 4 разных значения;")
    for k in UNITS:
        uniq = sorted(set(round(x, 6) for x in magsq[k]))
        print(f"      k={k}: уникальные значения |A|^2 = {uniq}")
    print("    * все значения -- числа поля Q(sqrt 2) (корни 8-й степени):")
    print("      k=1: 1296, 64+32*sqrt(2), 32, 64-32*sqrt(2), 16  (m=1..4);")
    print("      k=2: 1296, 4+2*sqrt(2), 128, 4-2*sqrt(2), 64;")
    print("      k=4: 1296, 16+8*sqrt(2), 8, 16-8*sqrt(2), 256.")
    print("    * симметрия m <-> N-m: |A(m)|^2 = |A(N-m)|^2 (для всех строк);")
    print("    * ИЗОСПЕКТРАЛЬНЫЕ ПАРЫ (k, 9-k): |A_k|^2 = |A_{9-k}|^2 точно,")
    print("      т.к. s_{9-k}(j) = 9 - s_k(j) и sum_{j=1..8} omega_8^{-jm} = 0")
    print("      => A_{9-k}(m) = -A_k(m) при m != 0  (а DC совпадает: 36).")
    print("    * у строки k=1: A_1(m) = -4 + 4i*cot(pi*m/8), m != 0")
    print("      (Re = -4 всегда; |A_1(m)| = 4/|sin(pi*m/8)|).")

    # --- проверки ---
    for k in UNITS:
        assert abs(A[k][0] - 36) < 1e-9
        for m in range(1, N):
            assert abs(abs(A[k][m]) ** 2 - abs(A[k][N - m]) ** 2) < 1e-9
            assert abs(A[N_DOMAIN - k][m] + A[k][m]) < 1e-12   # комплементарность
    # точные значения k=1
    s2 = math.sqrt(2.0)
    exp1 = {1: (64 + 32 * s2), 2: 32.0, 3: (64 - 32 * s2), 4: 16.0}
    for m in (1, 2, 3, 4):
        assert abs(magsq[1][m] - exp1[m]) < 1e-9, (m, magsq[1][m], exp1[m])
    # точные значения k=2, k=4
    exp2 = {1: 4 + 2 * s2, 2: 128.0, 3: 4 - 2 * s2, 4: 64.0}
    exp4 = {1: 16 + 8 * s2, 2: 8.0, 3: 16 - 8 * s2, 4: 256.0}
    for m in (1, 2, 3, 4):
        assert abs(magsq[2][m] - exp2[m]) < 1e-9
        assert abs(magsq[4][m] - exp4[m]) < 1e-9
    # аналитическая форма строки k=1
    for m in range(1, N):
        closed = 8 / (cmath.exp(-2j * math.pi * m / N) - 1)
        assert abs(A[1][m] - closed) < 1e-10
        assert abs(A[1][m].real + 4) < 1e-10
        assert abs(A[1][m].imag - 4 * (1 / math.tan(math.pi * m / N))) < 1e-9
    print("    (все аналитические формулы проверены численно до 1e-9)")

    print(f"\n  ГИПОТЕЗА (3) '|values| in {{sqrt(n), 0, n}}' = {{3, 0, 9}}:")
    all_abs = sorted({round(abs(A[k][m]), 6) for k in UNITS for m in range(N)})
    print(f"    фактические значения модулей: {all_abs}")
    print("    ОПРОВЕРГНУТА: нет ни нулей, ни sqrt(9)=3, ни 9; "
          "DC = 36, остальные |A| >= 1.0824.")
    assert not any(abs(abs(A[k][m]) - 3) < 1e-6
                   for k in UNITS for m in range(N))
    assert not any(abs(A[k][m]) < 1e-6 for k in UNITS for m in range(N))
    assert not any(abs(abs(A[k][m]) - 9) < 1e-6
                   for k in UNITS for m in range(N))


# ---------------------------------------------------------------- (3)

def section3():
    print(f"\n{LINE}\n(3) DFT СТРОК ДЛИНЫ n = 9 (j = 0..8, корни zeta_9) "
          f"-- точная замкнутая форма\n{LINE}")
    rows = {k: vedic_row(k, N_DOMAIN, 0, N_DOMAIN) for k in UNITS}
    P = {k: dft(rows[k]) for k in UNITS}
    n = N_DOMAIN
    zeta = cmath.exp(2j * math.pi / n)

    print("  Таблица P_k(m) (m = 0..8):")
    print("    m:   " + "".join("%12d" % m for m in range(n)))
    for k in UNITS:
        print("  k=%d: " % k + " ".join("%11s" % fmt(P[k][m], 3) for m in range(n)))
    print("\n  Матрица |P_k(m)|^2:")
    print("    m:   " + "".join("%11d" % m for m in range(n)))
    for k in UNITS:
        print("  k=%d: " % k + "".join("%11.3f" % abs(P[k][m]) ** 2
                                        for m in range(n)))

    print(f"\n  ТЕОРЕМА DR21.1 (замкнутая форма, n = b-1 произвольно, "
          f"k единица mod n).")
    print("  Умножение j -> k*j mod n -- автоморфизм аддитивной группы Z/n,"
          "\n  поэтому заменой t = k*j mod n:")
    print("    P_k(m) = sum_{t=0}^{n-1} t * zeta_n^{-m*t*k^{-1}} = P_1(m*k^{-1} mod n);")
    print("    P_1(0) = n(n-1)/2;   P_1(m) = n/(zeta_n^{-m} - 1) "
          "= -n/2 + i*(n/2)*cot(pi*m/n)  (m != 0);")
    print("    |P_1(m)| = n/(2*sin(pi*m/n))  (m != 0).")
    print("  => все строки-единицы ИЗОСПЕКТРАЛЬНЫ: мультинабор значений DFT"
          "\n     одинаков для всех k (гармоники переиндексируются m -> "
          "m*k^{-1} mod n).")
    print("  Это и есть ответ на (1): DFT строки -- не 'сумма Гаусса' "
          "классического\n  вида, а ПОЛНАЯ характер-подобная сумма "
          "(линейная пила по аддитивной группе Z/n).")

    # --- проверки ---
    for k in UNITS:
        inv = pow(k, -1, n)
        assert abs(P[k][0] - 36) < 1e-9
        for m in range(n):
            assert abs(P[k][m] - P[1][(m * inv) % n]) < 1e-12
    for m in range(1, n):
        closed = n / (zeta ** (-m) - 1)
        assert abs(P[1][m] - closed) < 1e-10
        assert abs(P[1][m].real + n / 2) < 1e-9
        assert abs(P[1][m].imag - (n / 2) / math.tan(math.pi * m / n)) < 1e-8
        assert abs(abs(P[1][m]) - n / (2 * math.sin(math.pi * m / n))) < 1e-8
    # фактические значения модулей (R4)
    for m, target in ((1, 9 / (2 * math.sin(math.pi / 9))),
                      (2, 9 / (2 * math.sin(2 * math.pi / 9))),
                      (3, 9 / (2 * math.sin(math.pi / 3))),
                      (4, 9 / (2 * math.sin(4 * math.pi / 9)))):
        assert abs(abs(P[1][m]) - target) < 1e-9

    print(f"\n  Фактические |P|: DC=36; m=±1: {abs(P[1][1]):.6f}; "
          f"m=±2: {abs(P[1][2]):.6f}; m=±3: {abs(P[1][3]):.6f} "
          f"(= 3*sqrt(3)); m=±4: {abs(P[1][4]):.6f}.")
    print("  Гипотеза (3) {sqrt(9), 0, 9} опровергнута и здесь: значений 0, 3, 9 нет.")
    assert not any(abs(abs(P[k][m]) - 3) < 1e-6
                   for k in UNITS for m in range(n))
    assert not any(abs(P[k][m]) < 1e-6 for k in UNITS for m in range(1, n))

    # --- связь с almost-perfect T44 ---
    print(f"\n  Замечание (T44/M17/P51): almost-perfect последовательности --")
    print("  это ФАЗОВЫЕ последовательности exp(2*pi*i*b^i/P) с |S(k)| in "
          "{1, P-1};\n  строки ведического квадрата -- перестановки ЗНАЧЕНИЙ "
          "{1..8}, их DFT -- пила,\n  и почти-плоским спектром они НЕ обладают "
          "(см. выше). Гипотеза-аналогия неверна.")


# ---------------------------------------------------------------- (4)

def section4():
    print(f"\n{LINE}\n(4) СРАВНЕНИЕ С P8 И DFT ЧИСЛА 142857 (b=10, n=9)\n{LINE}")

    # --- P8 теорема на 1/7 ---
    print("  P8-теорема: X_k = (b - w^k) R_k / P, w = exp(2*pi*i/T), "
          "для периода 1/7:")
    P7 = 7
    rems = period_remainders(P7, B)          # [1,3,2,6,4,5]
    digs = [B * r // P7 for r in rems]       # [1,4,2,8,5,7]
    X = dft(digs)
    R = dft(rems)
    T = len(rems)
    print("    остатки r_i :", rems)
    print("    цифры   d_i :", digs, "  (142857)")
    print("    %-3s %-22s %-22s %-12s" % ("k", "X_k", "(b-w^k)R_k/P", "|X_k|^2"))
    for k in range(T):
        w = cmath.exp(2j * math.pi * k / T)
        rhs = (B - w) * R[k] / P7
        assert abs(X[k] - rhs) < 1e-12
        print("    %-3d %-22s %-22s %12.6f" %
              (k, fmt(X[k]), fmt(rhs), abs(X[k]) ** 2))
    assert abs(X[0] - 27) < 1e-9 and abs(X[2]) < 1e-9 and abs(X[4]) < 1e-9
    assert abs(X[3] + 11) < 1e-9            # X_{T/2} = -(b+1) h(-7) = -11
    assert abs(X[1] - (-5 + 3 * math.sqrt(3) * 1j)) < 1e-9
    assert abs(abs(X[1]) ** 2 - 52) < 1e-9

    # --- DFT всех 6 строк (N=8) рядом с 142857 ---
    print(f"\n  DFT всех 6 строк-единиц (N=8) рядом с DFT 142857:")
    rows = {k: vedic_row(k, N_DOMAIN, 1, N_DOMAIN) for k in UNITS}
    A = {k: dft(rows[k]) for k in UNITS}
    N = N_DOMAIN - 1
    print("    строка k :  |A|^2 (m=0..7)")
    sq_all = set()
    for k in UNITS:
        ms = [abs(A[k][m]) ** 2 for m in range(N)]
        sq_all |= set(round(x, 6) for x in ms)
        print("      k=%d: " % k + "[" + ", ".join("%.3f" % x for x in ms) + "]")
    sq_x = {round(abs(X[k]) ** 2, 6) for k in range(T)}
    print("    142857  : |X|^2 = [" + ", ".join("%.3f" % abs(X[k]) ** 2
                                                for k in range(T)) + "]")

    print(f"\n  Сравнение:")
    print("    * 142857: DC=27, нули ЧЁТНЫХ гармоник (Миди): X_2 = X_4 = 0, "
          "X_3 = -11 -- целое;\n      X_1 = -5 + 3*sqrt(3)i, |X_1|^2 = 52 = "
          "4*13 (X_5 = conj(X_1)).")
    print("    * строки: DC=36, НУЛЕЙ НЕТ ВООБЩЕ; значения поля Q(sqrt 2).")
    inter = sq_all & sq_x
    print(f"    * пересечение множеств |DFT|^2: {sorted(inter)} -- ПУСТО")
    print("      (единственная общая черта -- вид '-const + i*...': Re(X_1) = -5,"
          "\n       Re(A_1(m)) = -4 при m != 0).")
    assert inter == set()

    # --- строки vs R-последовательности: какие P? ---
    print(f"\n  ВОПРОС (2): строки ведического квадрата = R-последовательности "
          f"(b^i mod P) для каких P?")
    print("  Кандидаты из задачи и их проверка (база b = 10):")
    print("    P = b = 10 (n+1): 10^i mod 10 = 0  -- вырождено (период 0.0...);")
    print("    P = b-1 = 9 (n):   10^i mod 9 = 1  -- вырождено (период 0.111...);")
    print("    => в базе b строки НЕ получаются ни при P = n+1 (= b), "
          "ни при P = n (= b-1)...")
    print("    ...точнее: s_k(j) = k*j mod 9 = ПЕРВЫЙ остаток r_1 периода дроби")
    print("    j/9 в БАЗЕ k (r_i = k^i * j mod 9): строка k -- это срез i = 1")
    print("    таблицы остатков m/(b-1) в базе k, а R-последовательности P8 --")
    print("    строки i = 0..T-1 той же таблицы (в базе b).")
    for k in (2, 4, 5, 7, 8):
        for j in range(1, 9):
            r1 = (k * j) % 9
            assert r1 == rows[k][j - 1], (k, j)
    print("    (проверено: k*j mod 9 = r_1(j) для всех k, j; для базы b=10 "
          "это даёт строку k=1, т.к. 10 = 1 mod 9)")

    print(f"\n  Перебор P <= 200, база 10: есть ли P, где R-последовательность "
          f"совпадает со строкой?")
    found = []
    for P in range(2, 201):
        if gcd(P, 10) != 1:
            continue
        remsP = period_remainders(P, 10)
        if sorted(remsP) == list(range(1, N_DOMAIN)):
            found.append((P, remsP))
    print("    P с мультимножеством остатков {1..8}:", found,
          "(такое P должно быть 9, но ord_9(10) = 1, длина 8 невозможна)")
    assert found == []
    Ps8 = [P for P in range(2, 201) if gcd(P, 10) == 1 and order_mod(P, 10) == 8]
    print("    P <= 200 с периодом длины 8: %s; их R: %s -- "
          "НЕ строки (содержат элементы > 8)" %
          (Ps8, [period_remainders(P, 10) for P in Ps8]))
    for P in Ps8:
        assert sorted(period_remainders(P, 10)) != list(range(1, 9))
    print("    ВЫВОД: строки ведического квадрата НЕ являются "
          "R-последовательностями периодов 1/P в базе 10 ни для какого P;")
    print("    их правильное прочтение -- мультипликативная СВЁРТКА "
          "(срез r_1 таблицы m/(b-1) в базе k).")

    # --- связь DFT строки с R_k P8 ---
    print(f"\n  DFT-связь с P8 (полная vs подгрупповая сумма):")
    print("    R_k (P8)  = sum_{t in <b>} t * w_T^{-k*log_b t}   "
          "-- сумма по ПОДГРУППЕ <b> mod P;")
    print("    P_k(строка) = sum_{t=0}^{8} t * zeta_9^{-m*t*k^{-1}}  "
          "-- ПОЛНАЯ сумма по Z/9.")
    print("    Обе -- характер-подобные (взвешенные линейной пилой) суммы;")
    print("    Миди-нули чётных гармоник у периодов (P8) у строк отсутствуют,"
          "\n    т.к. комплементарность строк k -> 9-k меняет ИНДЕКС строки,"
          "\n    а не половины последовательности.")


# ---------------------------------------------------------------- (5)

def section5():
    print(f"\n{LINE}\n(5) СУММЫ РАМАНУДЖАНА c_q(k) (OEIS A054533) И СТРОКИ "
          f"ВЕДИЧЕСКОГО КВАДРАТА\n{LINE}")
    print("  Определение: c_q(k) = sum_{1 <= a <= q, gcd(a,q)=1} "
          "exp(2*pi*i*a*k/q).")
    print("  Формула Хёльдера: c_q(k) = mu(q/g) * phi(q) / phi(q/g), "
          "g = gcd(q, k).")
    print("\n  Таблица q = 1..12, k = 1..q (треугольник A054533):")
    OEIS_KNOWN = {
        1: [1], 2: [-1, 1], 3: [-1, -1, 2], 4: [0, -2, 0, 2],
        5: [-1, -1, -1, -1, 4], 6: [1, -1, -2, -1, 1, 2],
        7: [-1] * 6 + [6], 8: [0, 0, 0, -4, 0, 0, 0, 4],
        9: [0, 0, -3, 0, 0, -3, 0, 0, 6],
        10: [1, -1, 1, -1, -4, -1, 1, -1, 1, 4],
        11: [-1] * 10 + [10],
    }
    for q in range(1, 13):
        row_dir = [int(round(ramanujan_direct(q, k).real)) for k in range(1, q + 1)]
        row_hol = [ramanujan_holder(q, k) for k in range(1, q + 1)]
        assert row_dir == row_hol, q
        if q in OEIS_KNOWN:
            assert row_hol == OEIS_KNOWN[q], q
        print("    c_%2d: %s" % (q, row_hol))
    print("  (строки 1..11 совпадают с A054533; строка 12: c_12(k) = "
          "[0,2,0,-2,0,-4,0,-2,0,2,0,4])")
    assert [ramanujan_holder(12, k) for k in range(1, 13)] == \
        [0, 2, 0, -2, 0, -4, 0, -2, 0, 2, 0, 4]

    print(f"\n  c_9(j) для j = 0..8 (периодична по j с периодом 9):")
    c9 = [ramanujan_holder(9, j) for j in range(9)]
    print("    c_9 =", c9)
    assert c9 == [6, 0, 0, -3, 0, 0, -3, 0, 0]
    assert [ramanujan_holder(9, j) for j in range(1, 10)] == \
        [0, 0, -3, 0, 0, -3, 0, 0, 6]        # строка 9 A054533 (k = 1..9)

    print(f"\n  СВЯЗЬ СО СТРОКАМИ ВЕДИЧЕСКОГО КВАДРАТА:")
    zeta = cmath.exp(2j * math.pi / 9)
    print("    (i) столбцовые суммы фаз строк = сумма Рамануджана:")
    print("        sum_{k in (Z/9)^x} zeta_9^{s_k(j)} = c_9(j).")
    print("    j :  " + "".join("%6d" % j for j in range(9)))
    for j in range(9):
        s = sum(zeta ** ((k * j) % 9) for k in UNITS)
        assert abs(s - c9[j]) < 1e-12
    print("    значения: c_9(j) =", c9,
          "  (j=0: 6 = phi(9); j=3,6: -3; иначе 0, т.к. 9 не свободно "
          "от квадратов)")

    print(f"\n    (ii) сумма DFT строк (длина n = 9) -- константа:")
    print("        sum_{k in (Z/9)^x} P_k(m) = 27*(9*delta_{m,0} - 1) = "
          "{216 при m=0; -27 при m != 0},")
    print("        т.к. для каждого j = 1..8: sum_k (k*j mod 9) = 27")
    print("        (для j кратным 3 каждое из значений {3,6} берётся по 3 раза).")
    rows9 = {k: vedic_row(k, N_DOMAIN, 0, N_DOMAIN) for k in UNITS}
    P = {k: dft(rows9[k]) for k in UNITS}
    for m in range(9):
        S = sum(P[k][m] for k in UNITS)
        expect = 216 if m == 0 else -27
        assert abs(S - expect) < 1e-12, (m, S)
    print("    (проверено численно для всех m = 0..8)")

    print(f"\n  Различение: сумма Рамануджана c_9(j) считает ЭКСПОНЕНТЫ "
          f"строк (фазы),")
    print("  а DFT строк считает ЗНАЧЕНИЯ s_k(j) -- линейную пилу; связь (i) --")
    print("  точный мост между ведическим квадратом и A054533.")


# ---------------------------------------------------------------- (6)

def section6():
    print(f"\n{LINE}\n(6) ОБОБЩЕНИЕ НА ПРОИЗВОЛЬНУЮ БАЗУ b (n = b-1)\n{LINE}")
    print("  Для n = b-1, k in (Z/n)^x, s_k(j) = (k*j mod n):")
    print("    T1. s_k -- перестановка {1..n-1}, сумма = n(n-1)/2;")
    print("    T2. s_{n-k}(j) = n - s_k(j)  =>  для DFT длины n-1:")
    print("        A_{n-k}(m) = -A_k(m) при m != 0  (изоспектральные пары);")
    print("    T3. для DFT длины n: P_k(m) = P_1(m*k^{-1} mod n),")
    print("        P_1(0) = n(n-1)/2, P_1(m) = n/(zeta_n^{-m} - 1)  (m != 0)")
    print("        => ВСЕ строки изоспектральны.")
    print("\n  Численная проверка T1-T3:")
    for b in (6, 10, 12, 16):
        n = b - 1
        units = [k for k in range(1, n) if gcd(k, n) == 1]
        rows = {k: vedic_row(k, n, 1, n) for k in units}
        for k in units:
            assert sorted(rows[k]) == list(range(1, n))
            assert sum(rows[k]) == n * (n - 1) // 2
            assert all(rows[n - k][j] == n - rows[k][j] for j in range(n - 1))
        A = {k: dft(rows[k]) for k in units}
        N = n - 1
        for k in units:
            for m in range(1, N):
                assert abs(A[n - k][m] + A[k][m]) < 1e-10
        rowsn = {k: vedic_row(k, n, 0, n) for k in units}
        P = {k: dft(rowsn[k]) for k in units}
        zeta = cmath.exp(2j * math.pi / n)
        for k in units:
            inv = pow(k, -1, n)
            for m in range(n):
                assert abs(P[k][m] - P[1][(m * inv) % n]) < 1e-10
        for m in range(1, n):
            closed = n / (zeta ** (-m) - 1)
            assert abs(P[1][m] - closed) < 1e-9
        print("    b=%2d (n=%2d): %d строк-единиц -- T1/T2/T3 OK"
              % (b, n, len(units)))
    print("  => гипотеза 'почти-плоского' спектра {sqrt(n), 0, n} "
          "опровергнута для всех проверенных n;")


# ---------------------------------------------------------------- итог

def summary():
    print(f"\n{LINE}\nИТОГ DR21\n{LINE}")
    print("""
  (1) DFT строки ведического квадрата s_k(j) = (k*j mod 9):
      * длина N = 8 (j = 1..8): НЕ плоский. |A_k|^2 для каждой строки
        принимает 4 значения из Q(sqrt 2); DC = 36^2; нулей нет.
        Изоспектральные пары (k, 9-k): A_{9-k}(m) = -A_k(m), m != 0.
        k=1: A_1(m) = -4 + 4i*cot(pi*m/8), |A_1(m)| = 4/|sin(pi*m/8)|.
      * длина n = 9 (j = 0..8): точная форма P_k(m) = P_1(m*k^{-1} mod 9),
        P_1(m) = 9/(zeta_9^{-m} - 1) = -9/2 + i*(9/2)cot(pi*m/9) --
        ПОЛНАЯ характер-подобная сумма по аддитивной группе Z/9;
        все 6 строк изоспектральны. Модули {36, 13.157, 7, 3*sqrt(3), 4.570}.
  (2) Связь с P8 (X_k = (b - w^k) R_k / P):
      * строки НЕ являются R-последовательностями (b^i mod P) ни для какого P:
        кандидаты P = b (= n+1) и P = b-1 в базе b вырождены (0^i и 1^i);
      * ТОЧНОЕ уточнение: s_k(j) = k*j mod 9 = первый остаток r_1 периода
        дроби j/9 в базе k -- срез i = 1 таблицы остатков m/(b-1); строки
        таблицы (i = 0..T-1) и есть R-последовательности P8 (в базе k).
        В базе b = 10 получается только строка k = 1 (10 = 1 mod 9).
      * циклы строки = смежные классы (Z/9)^x/<k> (n-th reptend, S48.2)
        + цикл {3,6}; DFT строки -- полная сумма по Z/9, R_k P8 -- сумма
        по подгруппе <b>.
  (3) Гипотеза |values| in {sqrt(n), 0, n} ОПРОВЕРГНУТА (и для N = 8,
      и для N = 9): спектр строк -- не almost-perfect (T44 относится к
      фазовым последовательностям exp(2*pi*i*b^i/P), а не к перестановкам).
  (4) b = 10, n = 9: 6 строк [1..8], [2,4,6,8,1,3,5,7], [4,8,3,7,2,6,1,5],
      [5,1,6,2,7,3,8,4], [7,5,3,1,8,6,4,2], [8..1].
      DFT 142857: X = [27, -5+3*sqrt(3)i, 0, -11, 0, conj(X_1)],
      |X|^2 = {729, 52, 0, 121, 0, 52} -- Миди-нули чётных гармоник.
      Пересечение множеств |DFT|^2 строк и 142857 -- ПУСТО.
  (5) Суммы Рамануджана (A054533): c_q(k) = mu(q/g) phi(q)/phi(q/g);
      c_9 = [6,0,0,-3,0,0,-3,0,0] (строка 9: 0,0,-3,0,0,-3,0,0,6).
      Связь: sum_{k in (Z/9)^x} zeta_9^{s_k(j)} = c_9(j)  (столбцовые суммы
      фаз строк) и  sum_{k in (Z/9)^x} P_k(m) = 27*(9*delta_{m,0} - 1).
  (6) Обобщение для b = 6,10,12,16 подтверждает T1-T3: перестановочность,
      комплементарность k <-> n-k, изоспектральность всех строк-единиц.
  """)


def main():
    overview()
    section1()
    section2()
    section3()
    section4()
    section5()
    section6()
    summary()
    print("ВСЕ ПРОВЕРКИ (assert) ПРОЙДЕНЫ.\n")


if __name__ == "__main__":
    main()
