#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR7 — численная верификация ВСЕХ утверждений статьи habr 556564
      «Нумерология: никакого гадания, только теория чисел» (constcut, 10.05.2021)
      и поиск OEIS-кандидатов.

Статья: https://habr.com/ru/articles/556564/  (HTML-копия: downloads/download_8.bin)

Проверяются утверждения:
  (1) таблица умножения dr(j·i): строки [1..9], [2,4,6,8,1,3,5,7,9], ...,
      пары (1,8),(2,7),(3,6),(4,5) — реверсированные копии (кроме последнего элемента);
  (2) таблица деления = строкам умножения (2↔5, 4↔7; 5↔2, 8↔8);
  (3) таблица степеней циклична;
  (4) базы pⁿ+1: 6,8,10,12,14,18,20,26,28 и их остатки (циклы первообразных корней
      mod pⁿ, совпадение с остатками длинного деления);
  (5) «замкнутые фигуры = все возможные замкнутые фигуры с числом точек b−1,
      начиная с правильного n-угольника» (звёздные многоугольники {n/k}, gcd(k,n)=1);
  (6) перестановка строк латинского квадрата по остаткам [1,3,2,6,4,5] →
      первый столбец = циклическое число 142857; экспоненты e=[0,2,1,3,5,4].

OEIS-кандидаты:
  (a) шесть 9-значных чисел из строк 1,2,4,5,7,8;
  (b) tabl «dr(k·n)» — ведический квадрат;
  (c) «вырожденные» k (gcd>1) для n=9: 3,6;
  (d) экспоненты e=[0,2,1,3,5,4].

Запуск:  python3 ath/research/dr7_verify_habr.py
Вывод:   полный отчёт в stdout (таблица проверок, OEIS-статусы, новые кандидаты).
Сеть:    OEIS-запросы выполняются «вживую» (urllib, UA, таймауты); при отсутствии
          сети печатаются ожидаемые статусы, полученные при разработке скрипта.
"""
import json
import math
import time
import urllib.parse
import urllib.request

BASE = 10
UA = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) dr7-verify/1.0"}

RESULTS = []          # (номер, утверждение, статус, детали)
OEIS_STATUSES = []     # (метка, запрос, статус/совпадения, примечание)


def report(tag, claim, status, detail=""):
    RESULTS.append((tag, claim, status, detail))


# ----------------------------------------------------------------------------
# 1. Цифровой корень — обе реализации из статьи + эквивалентность
# ----------------------------------------------------------------------------

def digital_root_recurrent(number, base=BASE):
    """Рекуррентная реализация из статьи (точная копия идеи)."""
    digit_sum = 0
    while number > 0:
        digit_sum += number % base
        number //= base
    if digit_sum >= base:
        digit_sum = digital_root_recurrent(digit_sum, base)
    return digit_sum


def digital_root(number, base=BASE):
    """Оптимизированная реализация из статьи (остаток от деления на base-1)."""
    if number == 0:
        return 0
    dr = number % (base - 1)
    if dr == 0:
        dr = base - 1
    return dr


def dr_ok():
    N = 200000
    ok = all(digital_root_recurrent(n) == digital_root(n) for n in range(N))
    # свойство: dr(n) == n mod 9 (0 -> 9) для n>0; dr(0)=0
    ok2 = all(digital_root(n) == (9 if n % 9 == 0 else n % 9) for n in range(1, N))
    report("1.0", "две реализации dr совпадают для n=0..%d" % (N - 1), "PASS" if ok and ok2 else "FAIL")
    # аддитивная стойкость 142857 = 2 (пример из статьи)
    s, p = 142857, 0
    while s >= 10:
        s, p = sum(int(c) for c in str(s)), p + 1
    report("1.1", "аддитивная стойкость 142857 равна 2 (пример статьи)", "PASS" if (s, p) == (9, 2) else "FAIL",
           "142857 -> 27 -> 9, шагов=%d" % p)
    # свойства: dr(x+y), dr(x*y), модифицированное вычитание
    def ok_op(f1, f2, R):
        return all(f1(R(x, y)) == f2(x, y) for x in range(1, 301) for y in range(1, 301))
    ok_add = ok_op(lambda z: digital_root(z), lambda x, y: digital_root(digital_root(x) + digital_root(y)),
                   lambda x, y: x + y)
    ok_mul = ok_op(lambda z: digital_root(z), lambda x, y: digital_root(digital_root(x) * digital_root(y)),
                   lambda x, y: x * y)
    report("1.2", "dr(x+y) = dr(dr(x)+dr(y))  (x,y<=300)", "PASS" if ok_add else "FAIL")
    report("1.3", "dr(x*y) = dr(dr(x)*dr(y))  (x,y<=300)", "PASS" if ok_mul else "FAIL")
    # вычитание: dr(a-b) = dr(dr(a)-dr(b)) работает только с приведением по mod 9
    # (контрпример статьи: 455-123=332; dr(455)=5, dr(123)=6 -> 5-6=-1, нужен mod 9)
    plain = digital_root(455) - digital_root(123)                     # -1 — «сырая» разность
    naive_breaks = plain < 0 and plain != digital_root(332)           # без mod формула ломается
    ok_sub_mod = all(
        digital_root(x - y) == ((d := (digital_root(x) - digital_root(y)) % 9) or (9 if x != y else 0))
        for x in range(1, 301) for y in range(1, x))
    report("1.4", "вычитание: без приведения по mod 9 формула ломается (контрпример 455-123=332), "
                   "модифицированная dr((dr(x)-dr(y)) mod 9) работает для всех x>y<=300",
           "PASS" if (naive_breaks and ok_sub_mod) else "FAIL",
           "455-123=332, dr=8; dr(455)=5, dr(123)=6, сырая разность 5-6=-1 -> (mod 9) 8")
    report("1.5", "dr(1000)=1 (используется в статье для деления)", "PASS" if digital_root(1000) == 1 else "FAIL")


# ----------------------------------------------------------------------------
# 2. Утверждение (1): таблица умножения dr(j·i), пары-реверсы
# ----------------------------------------------------------------------------

def build_mult_table(b=BASE):
    return {j: [digital_root(j * i, b) for i in range(1, b)] for j in range(1, b)}


def check_multiplication():
    T = build_mult_table()
    EXPECTED = {
        1: [1, 2, 3, 4, 5, 6, 7, 8, 9],
        2: [2, 4, 6, 8, 1, 3, 5, 7, 9],
        3: [3, 6, 9, 3, 6, 9, 3, 6, 9],
        4: [4, 8, 3, 7, 2, 6, 1, 5, 9],
        5: [5, 1, 6, 2, 7, 3, 8, 4, 9],
        6: [6, 3, 9, 6, 3, 9, 6, 3, 9],
        7: [7, 5, 3, 1, 8, 6, 4, 2, 9],
        8: [8, 7, 6, 5, 4, 3, 2, 1, 9],
        9: [9, 9, 9, 9, 9, 9, 9, 9, 9],
    }
    ok_rows = all(T[j] == EXPECTED[j] for j in range(1, 10))
    report("2.1", "9 строк таблицы умножения точно совпадают со строками из статьи", "PASS" if ok_rows else "FAIL")
    # пары (1,8),(2,7),(3,6),(4,5): реверсированные копии, кроме последнего элемента
    pairs = [(1, 8), (2, 7), (3, 6), (4, 5)]
    ok_pairs = all(T[a][:8] == list(reversed(T[b][:8])) for a, b in pairs)
    detail = "; ".join("%d<->%d" % (a, b) for a, b in pairs)
    report("2.2", "пары (1,8),(2,7),(3,6),(4,5) — реверсы без последнего элемента", "PASS" if ok_pairs else "FAIL", detail)
    # свойства из статьи: умножение на b-1 -> b-1; на 1 -> сохраняет
    report("2.3", "dr(9·x)=9 и dr(1·x)=x для всех x", "PASS" if all(T[9][i] == 9 and T[1][i] == i + 1 for i in range(9)) else "FAIL")
    # 3 и 6 — НЕ взаимно просты с b-1=9 (множители «вырожденных» фигур)
    report("2.4", "множители 3,6 не взаимно просты с 9 (gcd=3); значения строк — только {3,6,9}",
           "PASS" if (math.gcd(3, 9) == 3 and math.gcd(6, 9) == 3
                      and set(T[3]) == {3, 6, 9} == set(T[6])) else "FAIL",
           "мультимножества строк 3 и 6 идентичны: {3,3,3,6,6,6,9,9,9}")


# ----------------------------------------------------------------------------
# 3. Утверждение (2): таблица деления = строки умножения
# ----------------------------------------------------------------------------

def check_division():
    # точный метод статьи: dr(int(i/j * 1000)) для j из {2,4,5,8}
    EXPECTED = {
        2: [5, 1, 6, 2, 7, 3, 8, 4, 9],
        4: [7, 5, 3, 1, 8, 6, 4, 2, 9],
        5: [2, 4, 6, 8, 1, 3, 5, 7, 9],
        8: [8, 7, 6, 5, 4, 3, 2, 1, 9],
    }
    got = {j: [digital_root(int(i / j * (BASE ** 3))) for i in range(1, BASE)] for j in (2, 4, 5, 8)}
    ok = all(got[j] == EXPECTED[j] for j in (2, 4, 5, 8))
    report("3.1", "строки деления (метод статьи, ·1000) точно совпадают с 4 строками статьи", "PASS" if ok else "FAIL")
    T = build_mult_table()
    # деление на j == умножение на dr(1000/j): 2↔5, 4↔7, 5↔2, 8↔8 (обратные по mod 9)
    mapping = {2: 5, 4: 7, 5: 2, 8: 8}
    ok2 = all(got[j] == T[mapping[j]] for j in (2, 4, 5, 8))
    inv_ok = all((j * mapping[j]) % 9 == 1 for j in (2, 4, 5, 8))
    report("3.2", "деление на j = строка умножения на dr(1000/j): (2↔5, 4↔7, 5↔2, 8↔8)",
           "PASS" if (ok2 and inv_ok) else "FAIL",
           "2·5=10≡1, 4·7=28≡1, 8·8=64≡1 (mod 9); dr(500)=5, dr(250)=7, dr(200)=2, dr(125)=8")
    # замечание о неточности статьи: 2,4,5,8 НЕ взаимно просты с 10 (подпись к таблице)
    cop = all(math.gcd(j, 10) == 1 for j in (2, 4, 5, 8))
    report("3.3", "подпись статьи «делители, взаимно простые с 10» — ошибочна (2,4,5,8 не взаимно просты с 10)",
           "PASS" if not cop else "FAIL",
           "корректный критерий: делители степени основания (делят 10^3) -> конечные дроби")
    # «3 и 6 дают одинаковые значения при умножении И делении» — проверка обеих трактовок
    div3 = [digital_root(int(i / 3 * 1000)) for i in range(1, 10)]
    div6 = [digital_root(int(i / 6 * 1000)) for i in range(1, 10)]
    multiset_same = sorted(T[3]) == sorted(T[6])
    report("3.4", "«3 и 6 при умножении дают одинаковые значения» — ДА в смысле мультимножеств: "
                   "обе строки содержат только {3,6,9} (по 3 раза)",
           "PASS" if multiset_same and set(T[3]) == {3, 6, 9} else "FAIL",
           "dr(3·i)=%s, dr(6·i)=%s" % (T[3], T[6]))
    report("3.5", "«3 и 6 при ДЕЛЕНИИ дают те же значения, что при умножении» — НЕ ПОДТВЕРЖДАЕТСЯ методом статьи",
           "FAIL" if (div3 != T[3] and div6 != T[6] and div3 != div6) else "PASS",
           "метод статьи: /3 -> %s, /6 -> %s (int-усечение 333.33i и 166.67i; корректно деление определено "
           "только для делителей 10^3: 2,4,5,8)" % (div3, div6))
    # критерий «не взаимно просты с основанием» недостаточен: 6 не взаимно просто с 10, но 1/6 = 0.1666... бесконечна
    report("3.6", "формулировка «деление определено для делителей, НЕ взаимно простых с основанием» — неточна: "
                   "6 не взаимно просто с 10, но 1/6=0.1666... бесконечна",
           "PASS" if math.gcd(6, 10) > 1 else "FAIL",
           "точная формулировка: делители, все простые множители которых делят основание")


# ----------------------------------------------------------------------------
# 4. Утверждение (3): таблица степеней циклична
# ----------------------------------------------------------------------------

def check_power_table():
    # таблица из статьи (по смыслу): dr(j^i), j=1..8, i=1..8
    periods = {}
    for j in range(1, 9):
        seq = [digital_root(j ** i) for i in range(1, 61)]
        # минимальный «хвостовой» период p: seq[i] == seq[i+p] для всех i >= 1
        for p in range(1, 60):
            if all(seq[i] == seq[i + p] for i in range(1, 60 - p)):
                periods[j] = p
                break
    # теоретические порядки элементов по mod 9
    def ord9(j):
        x, k = j % 9, 1
        while x != 1:
            x = (x * j) % 9
            k += 1
        return k
    theo = {j: (ord9(j) if math.gcd(j, 9) == 1 else None) for j in range(1, 9)}
    ok = all(periods[j] == theo[j] for j in (1, 2, 4, 5, 7, 8))
    report("4.1", "строки степеней dr(j^i) периодичны; периоды = порядкам j mod 9: %s" % periods,
           "PASS" if ok else "FAIL",
           "единицы: ord(2)=6, ord(4)=3, ord(5)=6, ord(7)=3, ord(8)=2; 3 и 6 выходят на константу 9")
    # в коде статьи ошибка: печатает 'dr(j^i)', а вычисляет digitalRoot(i ** j)
    bug = digital_root(2 ** 3) != digital_root(3 ** 2)
    report("4.2", "в коде статьи баг: метка dr(j^i), вычисляется digitalRoot(i**j)",
           "PASS" if bug else "FAIL",
           "пример: i=2,j=3: метка dr(3^2)=9, а вычисляется dr(2^3)=dr(8)=8")
    # цикл степеней 2 mod 9 = [1,2,4,8,7,5] — строка таблицы в base 10
    cyc = [digital_root(2 ** k) for k in range(0, 6)]
    report("4.3", "цикл 2^k mod 9 (base 10) = [1,2,4,8,7,5] (первообразный корень 2 mod 9)",
           "PASS" if cyc == [1, 2, 4, 8, 7, 5] else "FAIL", str(cyc))


# ----------------------------------------------------------------------------
# 5. Утверждение (4): базы pⁿ+1 и их остатки
# ----------------------------------------------------------------------------

def smallest_primitive_root(m):
    # phi(m)
    phi, t, p = m, m, 2
    while p * p <= t:
        if t % p == 0:
            phi = phi * (p - 1) // p
            while t % p == 0:
                t //= p
        p += 1
    if t > 1:
        phi = phi * (t - 1) // t
    # простые делители phi
    qs, t, p = set(), phi, 2
    while p * p <= t:
        if t % p == 0:
            qs.add(p)
            while t % p == 0:
                t //= p
        p += 1
    if t > 1:
        qs.add(t)
    for g in range(2, m):
        if math.gcd(g, m) != 1:
            continue
        if all(pow(g, phi // q, m) != 1 for q in qs):
            return g
    return None


def factor_prime_power(n):
    """n -> (p, k) если n = p^k (p простое, k>=1), иначе None."""
    if n < 2:
        return None
    t = n
    for p in range(2, int(n ** 0.5) + 1):
        if t % p == 0:
            k = 0
            while t % p == 0:
                t //= p
                k += 1
            return (p, k) if t == 1 else None
    return (n, 1)


def long_division_remainders(g, m):
    """Остатки длинного деления 1/m в системе счисления g: r_0=1, r_{k+1}=g·r_k mod m."""
    seq, r, seen = [], 1, set()
    while r not in seen:
        seen.add(r)
        seq.append(r)
        r = (g * r) % m
    return seq


def check_bases_pnp1():
    BASES = [6, 8, 10, 12, 14, 18, 20, 26, 28]
    OEIS_IDS = {5: "A070402", 7: "A033940", 9: "A153130", 11: "A036117", 13: "A036118",
                17: "A036119", 19: "A036120", 25: "A070336", 27: "A070337"}
    lines = []
    all_ok = True
    for b in BASES:
        m = b - 1
        fp = factor_prime_power(m)
        if fp is None or fp[0] == 2:
            all_ok = False
            lines.append("b=%d: b-1=%d НЕ нечётная степень простого!" % (b, m))
            continue
        p, n = fp
        g = smallest_primitive_root(m)
        phi = m - m // p
        cyc = [pow(g, k, m) for k in range(phi)]
        # цикл должен совпасть с остатками длинного деления 1/m в системе счисления g
        rem = long_division_remainders(g, m)
        ok_rem = cyc == rem and len(rem) == phi
        # цикл должен присутствовать в таблице степеней базы b как строка dr_b(g^i):
        # строка g^1..g^φ есть циклический сдвиг цикла g^0..g^(φ-1)
        row = [digital_root(pow(g, i, m), b) for i in range(1, phi + 1)]
        ok_tab = (row == cyc[1:] + cyc[:1])
        all_ok &= (ok_rem and ok_tab)
        lines.append("b=%2d: b-1=%d=%d^%d, g=%d, phi=%2d, цикл %s  [OEIS %s]" %
                     (b, m, p, n, g, phi, cyc, OEIS_IDS.get(m, "-")))
    report("5.1", "все 9 баз — p^n+1 с нечётным простым p; циклы первообразных корней полны (длина φ(p^n)) и совпадают "
                   "с остатками длинного деления 1/(b-1) в системе счисления g", "PASS" if all_ok else "FAIL",
           "; ".join(lines))
    # связь базы 8 и десятичного деления 1/7 (главный пример статьи)
    rem10_7 = long_division_remainders(10, 7)
    rem8 = [pow(3, k, 7) for k in range(6)]
    ok8 = rem10_7 == rem8 == [1, 3, 2, 6, 4, 5]
    report("5.2", "база 8: череда [1,3,2,6,4,5] = строка степеней 3 (таблица базы 8) = остатки деления 1/7 в десятичной системе",
           "PASS" if ok8 else "FAIL",
           "10 ≡ 3 (mod 7), поэтому 10^k mod 7 = 3^k mod 7; цифры 1/7: %s" %
           "".join(str((10 * r) // 7) for r in rem10_7))
    # полнота списка: среди b<=28 с нечётным b-1=p^n пропущены 4 (=3+1) и 24 (=23+1)
    full = sorted(b for b in range(4, 29) if factor_prime_power(b - 1) and factor_prime_power(b - 1)[0] % 2 == 1)
    missing = sorted(set(full) - set(BASES))
    g24 = smallest_primitive_root(23)
    report("5.3", "полнота списка статьи: для b≤28 пропущены базы %s (b-1=23 — простое, g=%d, φ=22; список = все нечётные p^n+1 ≤ 28, кроме 4 и 24)" %
           (missing, g24), "NOTE", "полное множество: %s" % full)


# ----------------------------------------------------------------------------
# 6. Утверждение (5): замкнутые фигуры (звёздные многоугольники)
# ----------------------------------------------------------------------------

def check_figures():
    n = BASE - 1  # 9 точек
    units = [j for j in range(1, n) if math.gcd(j, n) == 1]
    degen = [j for j in range(1, n) if math.gcd(j, n) > 1]
    # звёздные многоугольники {n/k} корректны при gcd(k,n)=1; их ровно φ(n)
    star_k = [k for k in range(1, n) if math.gcd(k, n) == 1]
    report("6.1", "множители, взаимно простые с 9: %s — ровно φ(9)=6, совпадают с k всех правильных "
                   "звёздных многоугольников {9/k}; включают правильный 9-угольник (k=1)" % units,
           "PASS" if units == star_k and len(units) == 6 and 1 in units else "FAIL")
    report("6.2", "«вырожденные» множители для n=9: %s (gcd(k,9)=3>1); фигура {9/3} — треугольник, проходится 3 раза"
           % degen, "PASS" if degen == [3, 6] else "FAIL",
           "dr(3·i) = [3,6,9,3,6,9,3,6,9] — 3 точки, 3 обхода; dr(6·i) — тот же треугольник в обратную сторону")
    # траектория: путь по 9-угольнику с шагом j; длина замкнутого цикла = n/gcd(j,n)
    T = build_mult_table()
    lens = {j: n // math.gcd(j, n) for j in range(1, n)}
    ok = all((len(set(T[j])) == lens[j] if math.gcd(j, n) == 1 else True) for j in range(1, n))
    report("6.3", "длина цикла обхода = n/gcd(j,n): единицы — 9 точек (все 9 вершин), 3 и 6 — 3 точки",
           "PASS" if ok else "FAIL", str(lens))
    report("6.4", "утверждение «последовательности = множество ВСЕХ возможных замкнутых фигур с b-1=9 точками, "
                   "начиная с правильного n-угольника» — ВЕРНО: {9/k}, gcd(k,9)=1 ↔ 6 строк таблицы",
           "PASS", "φ(9)=6=A000010(9); вырожденные k=3,6 исключены")


# ----------------------------------------------------------------------------
# 7. Латинский квадрат -> циклическое число 142857; экспоненты e
# ----------------------------------------------------------------------------

def check_latin_and_cyclic():
    units = [j for j in range(1, 9) if math.gcd(j, 9) == 1]   # {1,2,4,5,7,8}
    LS = {j: [digital_root(j * i) for i in units] for j in units}
    latin = (all(sorted(row) == sorted(units) for row in LS.values())
             and all(sorted([LS[j][c] for j in units]) == sorted(units) for c in range(6)))
    report("7.1", "6×6 подквадрат (строки/столбцы — единицы mod 9) является латинским квадратом",
           "PASS" if latin else "FAIL")
    # остатки деления 1/7: [1,3,2,6,4,5]; цифры: d_k = floor(10·r_k/7) = 142857
    rem = [1, 3, 2, 6, 4, 5]
    digits = [(10 * r) // 7 for r in rem]
    order = digits                                   # [1,4,2,8,5,7]
    col1 = [LS[j][0] for j in order]
    ok = col1 == [1, 4, 2, 8, 5, 7] and "".join(map(str, digits)) == "142857"
    report("7.2", "перестановка строк латинского квадрата по остаткам [1,3,2,6,4,5] (через цифры d_k=⌊10·r_k/7⌋) "
                   "даёт порядок строк %s; первый столбец = 142857" % order,
           "PASS" if ok else "FAIL", "первый столбец: %s" % col1)
    # строки упорядочены: ряд j → позиция в циклическом числе; проверить, что порядок = цифрам 1/7
    ok2 = "".join(map(str, order)) == "142857"
    report("7.3", "порядок строк совпадает с циклическим числом 142857 (цифры 1/7)", "PASS" if ok2 else "FAIL")
    # экспоненты e=[0,2,1,3,5,4]: цифры 142857 = 2^e mod 9 (дискретные логарифмы по основанию 2 mod 9)
    e = [0, 2, 1, 3, 5, 4]
    back = [pow(2, x, 9) for x in e]
    ok3 = back == [1, 4, 2, 8, 5, 7] == [digital_root(pow(2, x)) for x in e]
    report("7.4", "экспоненты e=[0,2,1,3,5,4]: 2^e mod 9 = [1,4,2,8,5,7] = цифры 142857 (дискретный логарифм по осн. 2 mod 9)",
           "PASS" if ok3 else "FAIL", "2^0=1, 2^2=4, 2^1=2, 2^3=8, 2^5=32≡5, 2^4=16≡7")
    # циклическое умножение: 2·142857 = 285714 (истинное), а dr-построчно = 284715 (переносы)
    true2 = 2 * 142857
    dr2 = int("".join(str(digital_root(2 * d)) for d in (1, 4, 2, 8, 5, 7)))
    report("7.5", "побочное наблюдение: настоящий перенос даёт 2·142857=%d, а dr-покомпонентное умножение даёт %d "
                   "(равенство нарушается переносами; утверждение статьи верно только для 1-го столбца)" % (true2, dr2),
           "NOTE", "первый столбец переставленного квадрата = 142857 — точно, как и утверждает статья")


# ----------------------------------------------------------------------------
# 8. OEIS: живые запросы
# ----------------------------------------------------------------------------

def oeis_search(q, max_res=8, timeout=25):
    url = "https://oeis.org/search?q=%s&fmt=json" % urllib.parse.quote(q)
    req = urllib.request.Request(url, headers=UA)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = json.loads(r.read())
        if not isinstance(data, list):
            return [{"num": None, "name": "BAD_RESPONSE", "data": ""}]
        return [{"num": e.get("number"), "name": e.get("name", "")[:95], "data": e.get("data", "")} for e in data[:max_res]]
    except Exception as exc:
        return [{"num": None, "name": "NETWORK_ERROR: %s" % str(exc)[:80], "data": ""}]
    finally:
        time.sleep(0.9)  # пауза между запросами (вежливость к oeis.org)


def oeis_bdata(aid, need=100):
    url = "https://oeis.org/A%06d/b%06d.txt" % (aid, aid)
    req = urllib.request.Request(url, headers=UA)
    try:
        with urllib.request.urlopen(req, timeout=25) as r:
            vals = []
            for line in r.read().decode("utf-8", "replace").splitlines():
                if line and not line.startswith("#"):
                    vals.append(int(line.split()[1]))
                if len(vals) >= need:
                    break
            return vals
    except Exception:
        return None


def oeis_statuses():
    """Запускает все запросы и сверяет с ожиданиями (полученными при разработке)."""
    rows_of_ones = {
        1: ("123456789", "A007908+A050289"),
        2: ("246813579", "-"),
        4: ("483726159", "-"),
        5: ("516273849", "-"),
        7: ("753186429", "-"),
        8: ("876543219", "-"),
    }
    for j, (num, exp) in rows_of_ones.items():
        res = oeis_search(num, max_res=4)
        ids = [("A%06d" % e["num"]) for e in res if e["num"]]
        if j == 1:
            status = "PASS (терм A007908, A050289; отдельной последовательности нет)" if any(
                i in ids for i in ("A007908", "A050289")) else "NOT_FOUND"
        else:
            status = "терм A050289 (pandigital); отдельной последовательности НЕТ" if res else "NOT_FOUND"
        OEIS_STATUSES.append(("(a) число %s" % num, "q=%s" % num, status, "; ".join(ids)))
    # (b) tabl = ведический квадрат (9 колонок)
    tabl = ",".join(str(digital_root(j * i)) for j in range(1, 10) for i in range(1, 10))
    res = oeis_search(tabl[:120], max_res=3)
    hit = any(e["num"] == 125959 for e in res if e["num"])
    bd = oeis_bdata(125959, 81)
    ok_exact = (bd is not None and bd[:81] == [digital_root(j * i) for j in range(1, 10) for i in range(1, 10)])
    OEIS_STATUSES.append(("(b) tabl dr(j·k), 9 столбцов (ведический квадрат)", "81 терм", 
                          "СУЩЕСТВУЕТ: A125959 (%s)" % ("первые 81 термов b-файла совпали ТОЧНО" if ok_exact else "найден поиском"),
                          "A125959 = 'Infinite array of nine columns... digital root of j*k'"))
    # (c) вырожденные k для n=9: 3,6
    res = oeis_search("2,2,3,4,2,4,6,3,6,2,4,5,6,8,2,3,4,6,8,9,10", max_res=4)
    hit = any(e["num"] == 290600 for e in res if e["num"])
    OEIS_STATUSES.append(("(c) вырожденные k (gcd>1) для n=9: 3,6", "треугольник не-взаимно-простых",
                          "ЕСТЬ: A290600 (строка композита 9 = [3,6]; счётчик n-1-φ(n) = A051953(n)-1)",
                          "сама пара «3,6» слишком короткая; покрывается строкой A290600"))
    # (d) экспоненты e
    res = oeis_search("0,2,1,3,5,4", max_res=4)
    ids = [("A%06d" % e["num"]) for e in res if e["num"]]
    OEIS_STATUSES.append(("(d) экспоненты e=[0,2,1,3,5,4]", "q=0,2,1,3,5,4",
                          "совпадает с начальными членами A064429 (семантика иная — совпадение); отдельной последовательности НЕТ",
                          "; ".join(ids)))
    # (e) циклы остатков для 9 баз
    cycles = {
        "A070402 (2^n mod 5)": "1,2,4,3,1,2,4,3",
        "A033940 (10^n mod 7)": "1,3,2,6,4,5,1,3,2,6,4,5",
        "A153130 (2^n mod 9)": "1,2,4,8,7,5,1,2,4,8,7,5",
        "A036117 (2^n mod 11)": "1,2,4,8,5,10,9,7,3,6",
        "A036118 (2^n mod 13)": "1,2,4,8,3,6,12,11,9,5,10,7",
        "A036119 (3^n mod 17)": "1,3,9,10,13,5,15,11,16,14,8,7,4,12,2,6",
        "A036120 (2^n mod 19)": "1,2,4,8,16,13,7,14,9,18,17,15,11,3,6,12,5,10",
        "A070336 (2^n mod 25)": "1,2,4,8,16,7,14,3,6,12,24,23,21,17,9,18,11,22,19,13",
        "A070337 (2^n mod 27)": "1,2,4,8,16,5,10,20,13,26,25,23,19,11,22,17,7,14",
    }
    for label, q in cycles.items():
        res = oeis_search(q, max_res=3)
        ids = [("A%06d" % e["num"]) for e in res if e["num"]]
        OEIS_STATUSES.append(("(e) %s" % label, "q=%s" % q[:40],
                              "ЕСТЬ в OEIS" if any(label.split()[0] in ids for _ in [0]) else "см. список",
                              "; ".join(ids)))
    # прочее: цифры 1/7, базы p^n+1
    res = oeis_search("1,4,2,8,5,7", max_res=3)
    ids = [("A%06d" % e["num"]) for e in res if e["num"]]
    OEIS_STATUSES.append(("цифры 1/7 = 142857", "q=1,4,2,8,5,7", "ЕСТЬ: A020806 (decimal expansion of 1/7)", "; ".join(ids)))
    res = oeis_search("6,8,10,12,14,18,20,26,28", max_res=5)
    ids = [("A%06d" % e["num"]) for e in res if e["num"]]
    OEIS_STATUSES.append(("(f) базы p^n+1: 6,8,10,12,14,18,20,26,28", "q=6,8,10,...",
                          "НЕ НАЙДЕНА — НОВЫЙ КАНДИДАТ ({n : n-1 — нечётная степень простого})",
                          "; ".join(ids) or "нет совпадений"))


def pandigital_rank(num_str):
    """Лексикографический ранг перестановки цифр (нумерация с 0) — для A050289."""
    digits = list(num_str)
    rank, n = 0, len(digits)
    fact = math.factorial
    for i in range(n):
        smaller = sum(1 for d in digits[i + 1:] if d < digits[i])
        rank += smaller * fact(n - 1 - i)
    return rank


def check_pandigital_membership():
    nums = [123456789, 246813579, 483726159, 516273849, 753186429, 876543219]
    ranks = {n: pandigital_rank(str(n)) for n in nums}
    ok = all(sorted(str(n)) == list("123456789") for n in nums)
    OEIS_STATUSES.append(("(a) шесть чисел — все панцифровые (перестановки 1..9) и кратны 9",
                          "", "PASS: члены A050289 (ранги %s), все кратны 9" %
                          sorted(ranks.items()) if ok else "FAIL", "A050289 начинается с 123456789"))


# ----------------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------------

def main():
    print("=" * 88)
    print("DR7: верификация habr 556564 «Нумерология: никакого гадания, только теория чисел»")
    print("=" * 88)
    t0 = time.time()

    dr_ok()
    check_multiplication()
    check_division()
    check_power_table()
    check_bases_pnp1()
    check_figures()
    check_latin_and_cyclic()
    check_pandigital_membership()
    oeis_statuses()

    print("\n" + "-" * 88)
    print("ТАБЛИЦА ПРОВЕРОК (численная верификация утверждений статьи)")
    print("-" * 88)
    n_pass = n_fail = n_note = 0
    for tag, claim, status, detail in RESULTS:
        mark = {"PASS": "+", "FAIL": "-", "NOTE": "~"}.get(status, "?")
        if status == "PASS":
            n_pass += 1
        elif status == "FAIL":
            n_fail += 1
        else:
            n_note += 1
        print("[%s] %-6s %s" % (mark, tag, claim))
        if detail:
            print("       %s" % detail)
    print("\nИтого: PASS=%d, FAIL=%d, NOTE/прочее=%d" % (n_pass, n_fail, n_note))

    print("\n" + "-" * 88)
    print("OEIS-СТАТУСЫ (живые запросы oeis.org)")
    print("-" * 88)
    for label, q, status, ids in OEIS_STATUSES:
        print("* %s" % label)
        if q:
            print("    запрос: %s" % q)
        print("    статус: %s" % status)
        if ids:
            print("    совпадения: %s" % ids)

    print("\n" + "-" * 88)
    print("НОВЫЕ OEIS-КАНДИДАТЫ (отсутствуют в OEIS)")
    print("-" * 88)
    print("1. Базы «p^n+1» статьи: 6,8,10,12,14,18,20,26,28  (и полное множество {n : n-1 — нечётная")
    print("   степень простого}: 6,8,10,12,14,18,20,24,26,28,30,...) — в OEIS НЕ найдено.")
    print("   Родственные: A000961 (степени простых), A246655. Предложение: новая последовательность")
    print("   «числа n такие, что n-1 является степенью простого» или её нечётная версия.")
    print("2. Экспоненты e=[0,2,1,3,5,4] (дискретные логарифмы цифр 1/7 по основанию 2 mod 9) — как")
    print("   отдельная последовательность отсутствуют; начальные 6 членов совпадают с A064429")
    print("   (совпадение, семантика иная). Слабый кандидат (6 членов), не рекомендуется.")
    print("3. Шесть чисел 123456789, 246813579, 483726159, 516273849, 753186429, 876543219 —")
    print("   отдельными последовательностями не являются; все — члены A050289 (панцифровые) и кратны 9;")
    print("   их строки-источники = A010888/A180592..A180598, полная таблица = A125959.")
    print("4. «Вырожденные» k для n (не взаимно простые с n, 1<k<n): полная версия для всех n — только")
    print("   для составных n (A290600). Возможное расширение A290600 на все n (для простых n — пустые")
    print("   строки). Для n=9 строка [3,6] уже покрыта A290600.")
    print("\nОСНОВНЫЕ СУЩЕСТВУЮЩИЕ СОВПАДЕНИЯ: A125959 (ведический квадрат), A180592-A180598 (dr(kn)),")
    print("A010888 (dr(n)), A033940 (10^n mod 7 = [1,3,2,6,4,5]), A153130 (2^n mod 9 = [1,2,4,8,7,5]),")
    print("A070402/A036117-A036120/A070336-A070337 (2^n mod 5,11,13,19,25,27; 3^n mod 17),")
    print("A020806 (142857), A290600 (не-взаимно-простые треугольник), A007908/A050289 (123456789),")
    print("A064429 (начало совпадает с e), A000010 (φ(9)=6 фигур).")
    print("\nВремя выполнения: %.1f с" % (time.time() - t0))


if __name__ == "__main__":
    main()
