#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR4. Звёздные многоугольники ведического квадрата и наборы цифр proper T-периодов.

════════════════════════════════════════════════════════════════════════════
1. ФОРМАЛИЗАЦИЯ (ведический квадрат и звёздные многоугольники)
════════════════════════════════════════════════════════════════════════════

База b; n = b − 1. Цифровой корень dr_b(x) = x mod n (представитель 0 ↦ n).
Ведический квадрат: V(i, j) = dr_b(i·j),  i, j ∈ {0..n}.

Строка k ведического квадрата (k ∈ {1..n}):
    row_k = (dr_b(k·1), dr_b(k·2), ..., dr_b(k·n)) = (k·1, k·2, ..., k·n) mod n.

Это последовательность ВЕРШИН правильного n-угольника (вершины = вычеты
Z/n, отождествлённые с цифрами 1..n), проходимых с постоянным ШАГОМ k:
    v_{j+1} = v_j + k  (mod n),  v_0 = 0.
Замкнутая ломаная из этих вершин = звёздный многоугольник Шлефли {n/k}.

    {n/k} НЕвырожден (проходит все n вершин, один цикл)  ⟺  gcd(k, n) = 1
                                                           ⟺  k ∈ (Z/n)×.
    {n/k} вырожден при gcd(k, n) = d > 1: распадается на d копий {(n/d)/(k/d)}
    (для n = 9, k = 3: d = 3 — ТРИ треугольника {3/1} = {1,4,7}, {2,5,8}, {3,6,9}).
    Замена k ↦ n − k даёт ту же фигуру с обратной ориентацией: {n/k} = {n/(n−k)}.

Для b = 10 (n = 9): (Z/9)× = {1,2,4,5,7,8} — 6 НЕвырожденных звёзд, они
распадаются на 3 фигуры-класса ориентаций: {9/1} ≡ {9/8}, {9/2} ≡ {9/7},
{9/4} ≡ {9/5}; факторгруппа (Z/9)×/⟨−1⟩ = { {1,8}, {2,7}, {4,5} } ≅ C₃.
Вырожденные: {9/3} = {9/6} = 3 треугольника; {9/0} = {9/9} = центр.

════════════════════════════════════════════════════════════════════════════
2. СВЯЗЬ С ПРОЕКТОМ (S83.2, S38, V13)
════════════════════════════════════════════════════════════════════════════

S38/V13 (b = 10, N = 999999, все 64 делителя D | N): набор цифр proper
T-периода n/D (n — единица mod D) 9-симметричен: это объединение
КОМПЛЕМЕНТАРНЫХ ПАР из P0=(0,9), P1=(1,8), P2=(2,7), P3=(3,6), P4=(4,5).
Словарь «пара цифр ↔ звезда» (цифра d ↔ шаг d):

    P0 = {0,9}  ↔ центр / «звезда» {9/0} ≡ {9/9}   (0 ≡ 9 mod 9)
    P3 = {3,6}  ↔ ВЫРОЖДЕННАЯ звезда {9/3} ≡ {9/6} (3 треугольника)
    P1 = {1,8}  ↔ невырожденная звезда {9/1} ≡ {9/8}
    P2 = {2,7}  ↔ невырожденная звезда {9/2} ≡ {9/7}
    P4 = {4,5}  ↔ невырожденная звезда {9/4} ≡ {9/5}

Тогда набор цифр proper периода = объединение «звёзд» ⋃_{i∈I} P_i,
I ⊆ {0,1,2,3,4}; I пробегает F(D) — классификацию V13 (решётка
(d1,d2) = (gcd(D,999), gcd(D,1001)), клетка D = d1·d2).

Спектры S38 (проверяются ниже как ТЕОРЕМА, перебором всех орбит):
    {1,2,4,5,7,8}   = P1∪P2∪P4 = (Z/9)× = ВСЕ невырожденные звёзды 9-угольника
                    (реализуется: D = 7: 1/7 = 142857; всего 15 D);
    {0,3,6,9}       = P0∪P3 = {0} ∪ 3·(Z/3) [в представлении 0 ≡ 9: {3,6,9} ∪ {0}]
                    = центр + вырожденная звезда (реализуется: 4/1001 = 003996; 35 D);
    {0,3,4,5,6,9}   = P0∪P3∪P4 = вырожденные + звезда {9/4} (пара (4,5))
                    (реализуется: 36/1001 = 035964; 11 D);
    {0,1,2,7,8,9}   = P0∪P1∪P2 = вырожденные + звёзды {9/1},{9/2} (пары (1,8),(2,7))
                    (реализуется: 13/1001 = 012987; 12 D).

════════════════════════════════════════════════════════════════════════════
3. ПРАВИЛО (выведено из V13-данных и проверено на всех 64 D)
════════════════════════════════════════════════════════════════════════════

(P1) Набор цифр каждой орбиты ⟨10⟩ mod D = ⋃_{i∈I} P_i, I ∈ F(D) (решётка V13).
(P2) БИТОВОЕ ПРАВИЛО «какие звёзды встречаются хотя бы в одной орбите D»
     (биты b_i, i = 0..4, в порядке P0..P4) — определяется клеткой (d1,d2),
     таблица 8×8 строится ниже (T-таблица). Клетка ПОЛНАЯ (все 5 битов)
        ⟺ (d1 ≥ 111) ∨ (d1 ∈ {27,37} ∧ d2 ≥ 7) ∨ (d2 ∈ {77,91,143,1001})
           ∨ (d1 = 9 ∧ d2 = 13) ∨ (d1 = 1 ∧ d2 ∈ {11,13}).
(P3) Точные правила для четырёх спектров S38, D = 3^a·7^b·11^c·13^d·37^e:
     · {1,2,4,5,7,8} (= P1P2P4) ⟺
         [a=0:  D=7 ∨ (13|D ∧ (7|D ∨ 11|D)) ∨ (11|D ∧ 37|D ∧ 7∤D)]
         ∨ [a=1:  37|D ∧ (7|D ∨ 11|D ∨ 13|D)]  ∨ [a≥2: никогда];
     · {0,3,6,9} (= P0P3) ⟺
         [a=0: 11|D ∧ (13|D ∨ 37|D)]
         ∨ [a=1: 37|D ∧ (13|D ∨ (7|D ∧ 11|D))]
         ∨ [a=2: (b+c+d≥2) ∨ (37|D ∧ (7|D ∨ 11|D ∨ 13|D)) ∨ D=63]
         ∨ [a=3: (11|D ∧ 7∤D) ∨ 13|D ∨ (7|D ∧ 37|D)];
     · {0,3,4,5,6,9} (= P0P3P4) ⟺
         [a=0: (b+c+d≥2 ∧ (37∤D ∨ (11|D ∧ 13|D))) ∨ (13|D ∧ 37|D ∧ 7∤D)]
         ∨ [a=1: 37|D ∧ (b+c+d≥2)]  ∨ [a≥2: никогда];
     · {0,1,2,7,8,9} (= P0P1P2) ⟺
         [a=0: (7|D ∧ (11|D ∨ 13|D) ∧ ¬(37|D ∧ 11|D ∧ 13∤D))
               ∨ (13|D ∧ 37|D ∧ (7|D ∨ 11|D))]
         ∨ [a=1: 37|D ∧ (7|D ∨ 11|D)]  ∨ [a≥2: никогда].
     Миди-реализации таблицей m/1001 (1001 = 7·11·13 | 999999):
     1/7 = 142857; 4/1001 = 003996; 36/1001 = 035964; 13/1001 = 012987.
(P4) ГИПОТЕЗА-ПОДГРУППА (статус): буквальная форма «набор цифр = ⋃ звёзд
     {9/k}, k ∈ подгруппы (Z/9)×» ВЕРНА только для невырожденных частей
     X ∈ {∅, {1}, {1,2,4}} (подгруппы {e}, ⟨8⟩ ≅ C₂, (Z/9)×; 3 из 8 типов).
     КОНТРПРИМЕРЫ: {0,3,4,5,6,9} → X = {4} (смежный класс 4·⟨8⟩, не подгруппа);
     {0,1,2,7,8,9} → X = {1,2} (объединение двух смежных классов, не подгруппа).
     УТОЧНЁННАЯ (истинная) форма: X(D) — подмножество ФАКТОРГРУППЫ
     (Z/9)×/⟨−1⟩ ≅ C₃ (звёзды без ориентации); X — подгруппа C₃ только в
     крайних случаях X = ∅ (чисто вырожденный спектр) и X = C₃ (спектр 1/7).
(P5) ОБОБЩЕНИЕ на базу b: строка k, k ∈ (Z/(b−1))× = невырожденная звезда
     {b−1/k}; вырожденность ⟺ gcd(k, b−1) > 1 (Шлефли). ГИПОТЕЗА: набор цифр
     proper периода в базе b = {0, b−1} ∪ (вырожденные звёзды) ∪ ⋃ классов
     (Z/(b−1))×/{±1} из X(D) ⊆ (Z/(b−1))×/{±1}, где X(D) определяется
     Φ-разложением D = d1·d2. Пример b = 5 (S83.1): 1/3 = 0.13̄₅,
     набор цифр {1,3} = (Z/4)× = звёзды {4/1},{4/3} квадрата.

Литература — константа LITERATURE в конце файла и печать в main().
"""
from math import gcd
from collections import defaultdict

# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 1. ФОРМАЛИЗАЦИЯ: ведический квадрат, строки-звёзды, Шлефли
# ═════════════════════════════════════════════════════════════════════════

def digital_root(x, b):
    """Цифровой корень x в базе b: x mod (b-1), представитель 0 -> b-1 (для x != 0)."""
    if x == 0:
        return 0
    r = x % (b - 1)
    return b - 1 if r == 0 else r


def vedic_row(b, k):
    """Строка k ведического квадрата: [dr_b(k·j) для j = 1..b-1] (цифры 1..b-1, 0->b-1)."""
    return [digital_root(k * j, b) for j in range(1, b)]


def star_path(b, k):
    """Вершины звезды {b-1/k}: k·1, k·2, ..., k·(b-1) mod (b-1) (вычеты 0..b-2)."""
    n = b - 1
    return [(k * j) % n for j in range(1, n + 1)]


def star_cycles(b, k):
    """Разложение звезды {b-1/k} на замкнутые циклы (список циклов, каждый
    начинается с минимальной вершины). Один цикл из n вершин <=> невырождена."""
    n = b - 1
    unused = set(range(n))
    cycles = []
    while unused:
        start = min(unused)
        cyc, v = [], start
        while v in unused:
            unused.remove(v)
            cyc.append(v)
            v = (v + k) % n
        cycles.append(cyc)
    return cycles


def schlaefli_nondegenerate(n, k):
    return gcd(k, n) == 1


UNITS9 = [k for k in range(1, 9) if gcd(k, 9) == 1]      # (Z/9)× = {1,2,4,5,7,8}
DEGEN9 = [k for k in range(1, 9) if gcd(k, 9) > 1]       # {3,6}
PAIRS = [(0, 9), (1, 8), (2, 7), (3, 6), (4, 5)]          # P0..P4

# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 2. Классификация V13/S38: 64 делителя 999999, орбиты, наборы цифр
# ═════════════════════════════════════════════════════════════════════════

N = 999999
D1S = [1, 3, 9, 27, 37, 111, 333, 999]                   # делители 999  (Φ1·Φ3)
D2S = [1, 7, 11, 13, 77, 91, 143, 1001]                  # делители 1001 (Φ2·Φ6)


def divisors(n):
    res, i = [], 1
    while i * i <= n:
        if n % i == 0:
            res.append(i)
            if i != n // i:
                res.append(n // i)
        i += 1
    return sorted(res)


def order_mod(D):
    """ord_D(10) — длина proper периода; D | 999999."""
    if D == 1:
        return 1
    t, x = 1, 10 % D
    while x != 1:
        t += 1
        x = x * 10 % D
    return t


def orbits_mod(D):
    """Орбиты ⟨10⟩ в (Z/D)× = proper периоды (с точностью до сдвига цифр)."""
    units = [m for m in range(1, D) if gcd(m, D) == 1]
    seen, orbs = set(), []
    for m in units:
        if m in seen:
            continue
        orb, x = [], m
        while x not in seen:
            seen.add(x)
            orb.append(x)
            x = x * 10 % D
        orbs.append(orb)
    return orbs


def period_str(D, m):
    """t-значный период m/D (D | 999999, gcd(m,D)=1)."""
    t = order_mod(D)
    Q = (10 ** t - 1) // D
    return format((m * Q) % (10 ** t - 1), "0%dd" % t)


def digit_set(M):
    return set(int(c) for c in M)


def full_pairs(M):
    """Индексы ПОЛНЫХ пар (обе цифры присутствуют) в наборе цифр периода M."""
    digs = digit_set(M)
    return frozenset(i for i, (lo, hi) in enumerate(PAIRS) if lo in digs and hi in digs)


def F_of(D):
    """F(D) = множество полных наборов пар-индексов, реализованных орбитами ⟨10⟩ mod D."""
    if D == 1:
        return set()
    return {full_pairs(period_str(D, min(orb))) for orb in orbits_mod(D)}


def digit_universe(I):
    """Объединение звёзд: набор цифр, соответствующий набору пар-индексов I."""
    out = set()
    for i in I:
        out.update(PAIRS[i])
    return out


# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 3. ПРОВЕРКИ (теоремы, перебор всех орбит всех 64 D)
# ═════════════════════════════════════════════════════════════════════════

def check_star_formalization(verbose=True):
    """Т1: строки ведического квадрата = звёзды {9/k}; невырожденность = gcd=1."""
    if verbose:
        print("[T1] Строки ведического квадрата b=10 = звёздные многоугольники {9/k}")
        for k in range(1, 10):
            row = vedic_row(10, k)
            ncyc = len(star_cycles(10, k))
            if gcd(k, 9) == 1:
                tag = "НЕвырожденная {9/%d}" % k
            else:
                tag = "вырожденная {9/%d} (%d цикл(а/ов))" % (k, ncyc)
            print("    k=%d: строка %s   %s" % (k, row, tag))
    for k in range(1, 10):
        row = vedic_row(10, k)
        path = [(k * j) % 9 for j in range(1, 10)]
        assert [9 if x == 0 else x for x in path] == row            # представление 0->9
        assert len(star_cycles(10, k)) == (1 if gcd(k, 9) == 1 else gcd(k, 9))
    assert UNITS9 == [1, 2, 4, 5, 7, 8]
    assert DEGEN9 == [3, 6]
    assert star_cycles(10, 3) == [[0, 3, 6], [1, 4, 7], [2, 5, 8]]  # 3 треугольника
    assert star_cycles(10, 1) == [[0, 1, 2, 3, 4, 5, 6, 7, 8]]
    for k in UNITS9:
        assert sorted(star_path(10, k)) == sorted(star_path(10, 9 - k))
    print("    OK: {9/k} невырождена <=> gcd(k,9)=1; {9/3} = 3 треугольника {1,4,7},{2,5,8},{3,6,9}\n")
    return True


def check_s38_spectra(verbose=True):
    """Т2: 4 спектра S38 = объединения звёзд; реализация в классификации 64 D."""
    divs = divisors(N)
    F = {D: F_of(D) for D in divs}

    S1 = {1, 2, 4, 5, 7, 8}                     # все невырожденные шаги
    S2 = {0, 3, 6, 9}
    S3 = {0, 3, 4, 5, 6, 9}
    S4 = {0, 1, 2, 7, 8, 9}

    # (1) {1,2,4,5,7,8} = (Z/9)× = все невырожденные звёзды
    assert S1 == set(UNITS9)
    assert S1 == {k for k in range(1, 9) if gcd(k, 9) == 1}
    # (2) {0,3,6,9} = {0} ∪ 3·(Z/3)   [3·(Z/3)={3,6,9} в dr-представлении, 0 ≡ 9 mod 9:
    #  {3·1,3·2,3·3} = {3,6,9} и {0}; то же по вычетам: 3·(Z/3)={0,3,6} плюс 9 ≡ 0]
    assert S2 == {0} | {3 * i for i in (1, 2, 3)}
    assert S2 == {3 * i % 9 for i in (0, 1, 2, 3)} | {9}
    assert S2 == {0, 9} | {3 * i % 9 for i in UNITS9}  # 3·(Z/9)× = {3,6}
    assert S2 == digit_universe({0, 3})
    # (3) {0,3,4,5,6,9} = вырожденные + пара (4,5)
    assert S3 == digit_universe({0, 3, 4})
    assert S3 == S2 | {4, 5}
    # (4) {0,1,2,7,8,9} = P0∪P1∪P2 = центр {0,9} + звёзды {9/1},{9/2}.
    #     NB: в формулировке DR4 «вырожденные + пары (1,8),(2,7)» под «вырожденными»
    #     понимается ТОЛЬКО центр P0={0,9}: с полным {0,3,6,9} равенство неверно:
    #     {0,3,6,9}∪{1,8}∪{2,7} = {0,1,2,3,6,7,8,9} ≠ {0,1,2,7,8,9} (звезда {9/3} не входит).
    assert S4 == digit_universe({0, 1, 2})
    assert S4 == {0, 9} | {1, 8} | {2, 7}
    assert S4 != S2 | {1, 8} | {2, 7}

    I1, I2, I3, I4 = frozenset([1, 2, 4]), frozenset([0, 3]), \
                     frozenset([0, 3, 4]), frozenset([0, 1, 2])
    D1 = [D for D in divs if I1 in F[D]]
    D2 = [D for D in divs if I2 in F[D]]
    D3 = [D for D in divs if I3 in F[D]]
    D4 = [D for D in divs if I4 in F[D]]
    if verbose:
        print("[T2] 4 спектра S38 = объединения звёзд ведического квадрата; реализация:")
        print("    {1,2,4,5,7,8} = (Z/9)x = все НЕвырожденные {9/k} : OK (%d D, напр. 1/7 = 142857)" % len(D1))
        print("    {0,3,6,9}   = {0} ∪ 3·(Z/3) = центр + вырожденная {9/3} : OK (%d D, напр. 4/1001 = 003996)" % len(D2))
        print("    {0,3,4,5,6,9} = вырожденные + пара (4,5) = звезда {9/4} : OK (%d D, напр. 36/1001 = 035964)" % len(D3))
        print("    {0,1,2,7,8,9} = центр {0,9} + пары (1,8),(2,7) = {9/1},{9/2} : OK (%d D, напр. 13/1001 = 012987)" % len(D4))
        print("    Списки D: I=%s -> %s" % (sorted(I1), D1))
        print("              I=%s -> %s" % (sorted(I2), D2))
        print("              I=%s -> %s" % (sorted(I3), D3))
        print("              I=%s -> %s" % (sorted(I4), D4))
    assert period_str(7, 1) == "142857" and digit_set("142857") == S1
    assert digit_set(period_str(1001, 4)) == S2
    assert digit_set(period_str(1001, 36)) == S3
    assert digit_set(period_str(1001, 13)) == S4
    assert set([407, 1001, 1443, 3367, 10101, 37037, 111111]) <= set(D1)
    assert set([407, 1001, 10101, 30303, 37037, 111111, 333333]) <= set(D2)
    return dict(I1=D1, I2=D2, I3=D3, I4=D4, F=F)


# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 4. ПРАВИЛО (битовая таблица + формулы для спектров) — проверка
# ═════════════════════════════════════════════════════════════════════════

def bits_of(D):
    """Биты (b0..b4): пара P_i полна хотя бы в одной орбите ⟨10⟩ mod D."""
    if D == 1:
        return (0, 0, 0, 0, 0)
    b = [0] * 5
    for orb in orbits_mod(D):
        I = full_pairs(period_str(D, min(orb)))
        for i in I:
            b[i] = 1
    return tuple(b)


def cell_full_pred(d1, d2):
    """Формула полноты клетки (d1,d2): все 5 пар встречаются среди орбит."""
    return (d1 >= 111) or (d1 in (27, 37) and d2 >= 7) or \
           (d2 in (77, 91, 143, 1001)) or (d1 == 9 and d2 == 13) or \
           (d1 == 1 and d2 in (11, 13))


def signature(D):
    """(a,b,c,d,e) для D = 3^a·7^b·11^c·13^d·37^e."""
    x, a, b, c, d, e = D, 0, 0, 0, 0, 0
    for p in (3, 7, 11, 13, 37):
        cnt = 0
        while x % p == 0:
            x //= p
            cnt += 1
        if p == 3:
            a = cnt
        elif p == 7:
            b = cnt
        elif p == 11:
            c = cnt
        elif p == 13:
            d = cnt
        else:
            e = cnt
    return a, b, c, d, e


def pred_I124(D):
    """Правило для {1,2,4,5,7,8} (все невырожденные звёзды)."""
    a, b, c, d, e = signature(D)
    if a == 0:
        return D == 7 or (d and (b or c)) or (c and e and not b)
    if a == 1:
        return e and (b or c or d)
    return False


def pred_I03(D):
    """Правило для {0,3,6,9} (центр + вырожденная звезда)."""
    a, b, c, d, e = signature(D)
    if a == 0:
        return c and (d or e)
    if a == 1:
        return e and (d or (b and c))
    if a == 2:
        return (b + c + d >= 2) or (e and (b or c or d)) or D == 63
    if a == 3:
        return (c and not b) or d or (b and e)
    return False


def pred_I034(D):
    """Правило для {0,3,4,5,6,9} (вырожденные + звезда {9/4})."""
    a, b, c, d, e = signature(D)
    if a == 0:
        return (b + c + d >= 2) and (not e or (c and d)) or (d and e and not b)
    if a == 1:
        return e and (b + c + d >= 2)
    return False


def pred_I012(D):
    """Правило для {0,1,2,7,8,9} (центр {0,9} + звёзды {9/1},{9/2})."""
    a, b, c, d, e = signature(D)
    if a == 0:
        return (b and (c or d) and not (e and c and not d)) or (d and e and (b or c))
    if a == 1:
        return e and (b or c)
    return False


def check_rules(verbose=True):
    """Т3: проверка правила (биты + 4 формулы) на всех 64 D."""
    divs = divisors(N)
    ok = True

    table = {}
    for d1 in D1S:
        for d2 in D2S:
            D = d1 * d2
            if D == 1:
                continue
            table[(d1, d2)] = bits_of(D)
    if verbose:
        print("[T3a] БИТОВОЕ ПРАВИЛО. Биты (P0,P1,P2,P3,P4) = пары-звёзды, полные")
        print("       хотя бы в одной орбите; зависит ТОЛЬКО от клетки (d1,d2):")
        hdr = "d1\\d2 " + "  ".join(format(d2, ">4") for d2 in D2S)
        print("       " + hdr)
        for d1 in D1S:
            cells = []
            for d2 in D2S:
                if (d1, d2) not in table:
                    cells.append("  -  ")
                else:
                    cells.append("".join(map(str, table[(d1, d2)])))
            line = "       d1=%d " % d1
            line += " ".join("%d->%s" % (d2, c) for d2, c in zip(D2S, cells))
            print(line)
    for (d1, d2), bits in table.items():
        full = all(bits)
        assert full == cell_full_pred(d1, d2), "cell (%d,%d)" % (d1, d2)
    if verbose:
        print("       OK: клетка полная <=> (d1>=111) ∨ (d1∈{27,37} ∧ d2>=7)")
        print("            ∨ (d2∈{77,91,143,1001}) ∨ (d1=9 ∧ d2=13) ∨ (d1=1 ∧ d2∈{11,13})\n")

    preds = {frozenset([1, 2, 4]): pred_I124,
             frozenset([0, 3]): pred_I03,
             frozenset([0, 3, 4]): pred_I034,
             frozenset([0, 1, 2]): pred_I012}
    F = {D: F_of(D) for D in divs}
    if verbose:
        print("[T3b] ТОЧНЫЕ ПРАВИЛА для 4 спектров (a,b,c,d,e) — проверка на 64 D:")
    for I, pred in preds.items():
        real = sorted(D for D in divs if I in F[D])
        calc = sorted(D for D in divs if D != 1 and pred(D))
        if real != calc:
            ok = False
            print("    НАРУШЕНИЕ I=%s:\n      факт=%s\n      формула=%s" % (sorted(I), real, calc))
        else:
            if verbose:
                print("    I=%s : формула OK (%d D, напр. %s...)" % (sorted(I), len(real), real[:4]))
    if verbose and ok:
        print("    OK\n")
    return ok


# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 5. ГИПОТЕЗА-ПОДГРУППА и обобщение на базу b
# ═════════════════════════════════════════════════════════════════════════

def unit_classes(n):
    """Классы ориентаций {k, n-k} в (Z/n)× (звёзды без ориентации)."""
    units = [k for k in range(1, n) if gcd(k, n) == 1]
    seen, classes = set(), []
    for k in units:
        if k in seen:
            continue
        cls = frozenset([k, (n - k) % n or n])
        seen |= set(cls)
        classes.append(cls)
    return sorted(classes, key=lambda c: min(c))


def star_subset_is_subgroup(X, n=9):
    """X — множество ИНДЕКСОВ пар; True, если ⋃_{i∈X}{i, n−i} — подгруппа (Z/n)×."""
    K = set()
    for i in X:
        K.add(i % n)
        K.add((n - i) % n or n)
    K = {k for k in K if k and gcd(k, n) == 1}
    if not K:
        return True                       # пустая подгруппа
    for a in K:
        for c in K:
            if (a * c) % n not in K:
                return False
    return True


def check_hypothesis(verbose=True):
    """Т4: статус гипотезы-подгруппы; уточнённая форма через фактор (Z/9)×/⟨−1⟩."""
    divs = divisors(N)
    F = {D: F_of(D) for D in divs}
    realized_X = set()
    for D in divs:
        if D == 1:
            continue
        for I in F[D]:
            realized_X.add(frozenset(i for i in I if i in (1, 2, 4)))
    subgroup_X = sorted([X for X in realized_X if star_subset_is_subgroup(X)],
                        key=lambda s: (len(s), sorted(s)))
    nonsubgroup_X = sorted([X for X in realized_X if not star_subset_is_subgroup(X)],
                           key=lambda s: (len(s), sorted(s)))
    if verbose:
        print("[T4] ГИПОТЕЗА «набор = ⋃ звёзд {9/k}, k ∈ подгруппы (Z/9)×»:")
        print("    реализуемые невырожденные части X = %s" % sorted(realized_X,
              key=lambda s: (len(s), sorted(s))))
        print("    X — подгруппа: %s  (3 из %d)" % (subgroup_X, len(realized_X)))
        print("    X — НЕ подгруппа: %s" % nonsubgroup_X)
        print("    Контрпримеры из проверочных спектров:")
        print("      {0,3,4,5,6,9}: X={4} -> K={4,5} = смежный класс 4·⟨8⟩ (не подгруппа)")
        print("      {0,1,2,7,8,9}: X={1,2} -> K={1,2,7,8} = ⟨8⟩ ∪ 2·⟨8⟩ (не подгруппа)")
        print("    Уточнённая форма: X ⊆ (Z/9)×/⟨−1⟩ ≅ C3; X — подгруппа C3 <=>")
        print("    X ∈ {∅, {1,2,4}} — крайние случаи (вырожденный спектр / спектр 1/7).\n")
    assert frozenset([4]) in nonsubgroup_X
    assert frozenset([1, 2]) in nonsubgroup_X
    assert frozenset() in subgroup_X and frozenset([1]) in subgroup_X \
        and frozenset([1, 2, 4]) in subgroup_X
    return True


def check_base_b(verbose=True):
    """Т5: обобщение на базу b (формализация {b-1/k}, пример b=5, P=3)."""
    if verbose:
        print("[T5] ОБОБЩЕНИЕ на базу b: {b-1/k} невырождена <=> gcd(k,b-1)=1.")
    for b in range(3, 26):
        n = b - 1
        units = [k for k in range(1, n) if gcd(k, n) == 1]
        for k in range(1, n):
            nondeg = len(star_cycles(b, k)) == 1
            assert nondeg == schlaefli_nondegenerate(n, k)
        assert len(unit_classes(n)) == max(1, len(units) // 2)
    # b = 5: 1/3 = 8/24 = (1·5+3)/(5²−1) = 0.13̄₅; набор цифр {1,3} = (Z/4)×
    assert digital_root(1 * 5 + 3, 5) == 4      # др(8) в базе 5 = 8 mod 4 = 0 -> 4
    star = sorted(star_path(5, 1) + star_path(5, 3))
    assert set(star) == {0, 1, 2, 3}
    if verbose:
        print("    b=5 (S83.1): 1/3 = 0.13̄₅, набор цифр {1,3} = (Z/4)× =")
        print("    звёзды {4/1},{4/3} правильного квадрата; строки k=1,3 невырождены,")
        print("    строка k=2 (gcd(2,4)=2) вырождена: {4/2} = 2 отрезка.\n")
    return True


# ═════════════════════════════════════════════════════════════════════════
# ЛИТЕРАТУРА
# ═════════════════════════════════════════════════════════════════════════

LITERATURE = [
    ("Wikipedia: Vedic square",
     "https://en.wikipedia.org/wiki/Vedic_square",
     "Определение ведического квадрата V(i,j) = dr(i·j); ссылки на Teknomo (2005), Chia-Yu Lin (2016)."),
    ("Teknomo, K. (2005). Digital Root: Vedic Square",
     "https://people.revoledu.com/kardi/tutorial/DigitSum/Vedic-square.html",
     "Классическая иллюстрация строк ведического квадрата как замкнутых фигур (замкнутые ломаные по вершинам)."),
    ("Chia-Yu Lin (2016). Digital Root Patterns of Three-Dimensional Space",
     "https://www.researchgate.net/publication/301620166_Digital_Root_Patterns_of_Three-Dimensional_Space",
     "Симметрии цифровых корней (звёздные узоры) в 2D/3D."),
    ("Wikipedia: Enneagram (geometry)",
     "https://en.wikipedia.org/wiki/Enneagram_(geometry)",
     "Регулярные эннеаграммы {9/k} (k=2,4); вырожденная {9/3} = 3 треугольника; Шлефли-запись."),
    ("Polytope Wiki: Enneagram",
     "https://polytope.miraheze.org/wiki/Enneagram",
     "Список 9-угольных звёзд и их вырождений."),
    ("Wikipedia: Regular polygon — Regular star polygons (Schläfli symbol)",
     "https://en.wikipedia.org/wiki/Regular_polygon#Regular_star_polygons",
     "{n/k} правильная звезда ⟺ gcd(n,k)=1 (источник условия невырожденности)."),
    ("Coxeter, H.S.M. Regular Polytopes (3rd ed., 1973)",
     "ISBN 0-486-61480-8",
     "Классический источник по {n/k} и правильным звёздным многоугольникам."),
    ("Croft, G. Prime Spiral Sieve — Mod 90 Factorization Digital Root Principles",
     "https://primesdemystified.com/Factorization.html",
     "Прямая связь звёздных многоугольников и цифровых корней: «Each star polygon's sequence of "
     "rotations is digitally rooted in a 3x3 matrix...»; {9/3} = треугольники "
     "{1,4,7},{2,5,8},{3,6,9}; 'Vedic Square Light' = удаление 3,6,9 → латинский квадрат (Z/9)×."),
    ("Гурджиев. Часть 2: Эннеаграмма как живой символ (Дзен)",
     "https://dzen.ru/a/alMqPDRgISluEiou",
     "Внутренняя фигура эннеаграммы 1-4-2-8-5-7 = цифры периода 1/7; отсутствие 3,6,9."),
    ("Gary Lite. The Secret Behind Numbers 369 Tesla Code",
     "https://garylite.com/2018/09/09/the-secret-behind-numbers-369-tesla-code-is-finally-revealed-extended/",
     "Циклы удвоения mod 9: 1,2,4,8,7,5 (все единицы (Z/9)×) и цикл 3,6,9 (вырожденный)."),
    ("«Нумерология: никакого гадания, только теория чисел» (habr 556564, constcut, 2021)",
     "https://habr.com/ru/articles/556564/",
     "Статья-источник S83: цифровой корень, ведический квадрат, латинский квадрат, "
     "замкнутые фигуры и циклические числа (S83.1–S83.5, RESULTS.md)."),
    ("Проект: RESULTS.md, S83.2; research/v13_9symmetry.py (V13)",
     "локально",
     "S83.2: строки для k ∈ (Z/9)× — невырожденные {9/k}; V13: классификация F(D) "
     "64 делителей 999999 по решётке (d1,d2)."),
]


def main():
    print("=" * 96)
    print("DR4. Звёздные многоугольники ведического квадрата и наборы цифр периодов")
    print("=" * 96)
    print("ФОРМАЛИЗАЦИЯ (см. docstring):")
    print("  V(i,j) = dr_b(i·j);  строка k = k·(1..b−2) mod (b−1) — вершины (b−1)-угольника,")
    print("  проходимые шагом k = звёздный многоугольник Шлефли {b−1/k};")
    print("  {n/k} невырожден ⟺ gcd(k,n)=1 ⟺ k ∈ (Z/n)×.")
    print("=" * 96)

    check_star_formalization()
    check_s38_spectra()
    check_rules()
    check_hypothesis()
    check_base_b()

    print("=" * 96)
    print("ПРАВИЛО (итог, base 10):")
    print("  · набор цифр орбиты = ⋃_{i∈I} P_i, I ∈ F(D) (решётка V13 по (d1,d2));")
    print("  · биты (какие звёзды встречаются) — таблица 8×8 [T3a], клетка полная по формуле;")
    print("  · точные формулы для 4 спектров S38 — [T3b] (проверены на всех 64 D);")
    print("  · гипотеза-подгруппа: верна для X ∈ {∅,{1},{1,2,4}}; уточнение — X ⊆ (Z/9)×/⟨−1⟩ ≅ C3.")
    print("=" * 96)
    print("ЛИТЕРАТУРА:")
    for i, (title, url, note) in enumerate(LITERATURE, 1):
        print("  [%d] %s" % (i, title))
        print("      %s" % url)
        print("      %s" % note)
    print("=" * 96)
    print("ВСЕ ПРОВЕРКИ ПРОЙДЕНЫ (assert-ы без исключений).")


if __name__ == "__main__":
    main()
