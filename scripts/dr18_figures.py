#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR18. «Замкнутые фигуры» статьи habr 556564 — полная формализация.

Статья (https://habr.com/ru/articles/556564/, constcut, 2021):
    «…последовательности [строки ведического квадрата] можно рассмотреть как
    множество всех возможных замкнутых фигур с количеством точек, равным b−1,
    начиная с правильного n-угольника».

ФОРМАЛИЗАЦИЯ (модель)
─────────────────────
База b, n = b − 1. Вершины правильного n-угольника = аддитивная циклическая
группа Z/n (вычеты 0..n−1; цифровой корень dr_b(x) = x mod n, 0 ↦ n).
Строка k ведического квадрата (k = 1..n−1):

    row_k = (dr_b(k·1), …, dr_b(k·(n−1))) ≡ (k, 2k, …, (n−1)k) mod n.

Это замкнутая ломаная, проходящая вершины в порядке

    v_j = j·k (mod n),  j = 0, 1, …, n−1,   v_n = v_0,

то есть звёздный многоугольник Шлефли {n/k} (шаг k).

    {n/k} невырожден (один цикл из n вершин)  ⟺  gcd(k, n) = 1  ⟺  k ∈ (Z/n)×;
    {n/k} вырожден при d = gcd(k, n) > 1: распадается на d копий {(n/d)/(k/d)}.
    {n/k} = {n/(n−k)} как множество хорд (обратная ориентация);
    k и k⁻¹ (mod n) дают один и тот же ТОПОЛОГИЧЕСКИЙ ТИП замкнутой ломаной
    (граф-цикл длины n; habr-статья их не различает — отождествляем).

Эквивалентности фигур (уровни):
    L0  ориентированные звёзды:                 k ∈ (Z/n)×          → φ(n);
    L1  без ориентации (k ↦ n−k):               (Z/n)×/⟨−1⟩         → φ(n)/2 (n > 2);
    L2  полная симметрия (k ↦ n−k и k ↦ k⁻¹):   орбиты ⟨−1, inv⟩    → F₁(n);
    L3  все фигуры:  L2 + вырожденные (k↦n−k) + центр (k≡0)        → F_all(n).

ОБЩАЯ ФОРМУЛА (задача (2), по Бёрнсайду для группы G = {id, −1, inv, −inv}
на (Z/n)×; n > 2 → у −1 неподвижных точек нет):

    F₁(n) = ( φ(n) + f(−1) + s₂(n) + s₋₁(n) ) / 4,

    f(−1) = φ(n) при n ∈ {1,2}, иначе 0   (неподвижные точки k ↦ −k);
    s₂(n)  = #{k ∈ (Z/n)× : k² ≡ 1 (mod n)}
           = 2^ω · (1 при v₂(n) ≤ 1;  2 при v₂(n) = 2;  4 при v₂(n) ≥ 3),
             ω = число нечётных простых делителей n;
    s₋₁(n) = #{k ∈ (Z/n)× : k² ≡ −1 (mod n)}
           = 0, если 4 | n или есть нечётный простой делитель p ≡ 3 (mod 4);
           = 2^{ω₊} иначе, ω₊ = число нечётных простых делителей ≡ 1 (mod 4).

Полное число замкнутых фигур n-угольника (с вырожденными и центром):

    F_all(n) = F₁(n) + O_non(n) + 1,
    O_non(n) = орбиты действия k ↦ n−k на не-единицах {k: 1 ≤ k < n, gcd(k,n) > 1}
             = (n−1−φ(n))/2,                       n нечётно;
             = (n−2−φ(n))/2 + 1,                   n чётно, n > 2   (k = n/2 неподвижна);
             = 0,                                  n = 2;  F_all(1) = 1.

Классификация b = 10 (n = 9) — задача (1):
    (Z/9)× = {1,2,4,5,7,8}  →  6 невырожденных звёзд  (L0);
    L1: 3 класса {1,8}, {2,7}, {4,5}  (фактор C₃, см. DR4);
    L2: 2 фигуры {1,8} = правильный 9-угольник и {2,4,5,7} = эннеаграмма
        (2⁻¹ ≡ 5, 4 = 2·2 — {9/2} и {9/4} объединяются);
    вырожденные: {9/3} = {9/6} = 3 треугольника {1,4,7},{2,5,8},{3,6,9};
    центр k = 0 ≡ 9 — точка.  Итого L3: F_all(9) = 2 + 1 + 1 = 4 фигуры.

ПАРАЛЛЕЛЬ С T13 — задача (3), (4):
─────────────────────────────────
T13 (MATH_NEXT.md, v15_primescales.py): для простого P число баз b ∈ {1..P−1}
с мультипликативным порядком d (d | P−1) равно φ(d).

Структурная параллель: для P, n = P−1,
    · вершины n-угольника — аддитивная циклическая группа Z/n ≅ C_n;
    · остатки (Z/P)× — мультипликативная циклическая группа ≅ C_{P−1};
    · в циклической группе порядка N число элементов порядка d = φ(d).
Примитивный корень g mod P задаёт изоморфизм Z/n → (Z/P)×,  k ↦ g^k.
Тогда для каждого k ∈ Z/n:

    аддитивный порядок k  = n / gcd(k, n)  =  мультипликативный порядок g^k mod P.

Словарь «фигуры ↔ базы-остатки» (биекция k ↦ b = g^k):
    невырожденная фигура  (gcd(k,n)=1, 1 цикл по всем n вершинам)
        ⟺ full-reptend база (ord_P(b) = n = P−1, 1 цикл по всем остаткам);
    фигура из d копий    (gcd(k,n)=d, d циклов по n/d вершин)
        ⟺ база порядка n/d (d орбит ⟨b⟩ по n/d остатков);
    #{фигур (L0) с gcd = d} = φ(n/d) = #{баз с порядком n/d} = φ(n/d)  (T13).

Следствие (4), аналог S10.3 «P=11 first has double cycle (4 positions)»:
число НЕвырожденных фигур (P−1)-угольника = φ(P−1) = число folded
full-reptend баз (примитивных корней mod P, b ∈ 2..P−1). Первое значение 4 —
при n = P−1 = 10, P = 11: 4 звезды {10/1},{10/3},{10/7},{10/9} ↔ 4 базы 2,6,7,8.

Пример P = 11, g = 2:  k ↦ 2^k:  1↦2, 3↦8, 7↦7, 9↦6 — ровно folded базы S10.3.
Пример P = 7,  g = 3:  k ↦ 3^k:  1↦3, 5↦5 — folded базы S10.2 (пары 3,5).
Пример P = 13, g = 2:  k ↦ 2^k:  1↦2, 5↦6, 7↦11, 11↦7 — folded базы 2,6,7,11.

Запуск: python3 ath/research/dr18_figures.py
Вывод: полный отчёт; возврат main() — словарь результатов (см. RESULTS_KEY).
"""
import time
from math import gcd

# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 1. Модель: строки ведического квадрата = звёздные многоугольники {n/k}
# ═════════════════════════════════════════════════════════════════════════

def digital_root(x, b):
    """Цифровой корень x в базе b: x mod (b-1), представитель 0 -> b-1 (для x != 0)."""
    if x == 0:
        return 0
    r = x % (b - 1)
    return b - 1 if r == 0 else r


def vedic_row(b, k):
    """Строка k ведического квадрата: [dr_b(k·j) для j = 1..b-1]."""
    return [digital_root(k * j, b) for j in range(1, b)]


def star_path(n, k):
    """Вершины звезды {n/k} в порядке обхода: j·k mod n, j = 0..n-1."""
    return [(k * j) % n for j in range(n)]


def star_cycles(n, k):
    """Разложение {n/k} на замкнутые циклы (каждый с минимальной вершины)."""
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


def edge_set(n, k):
    """Множество хорд {n/k}: {(j·k, (j+1)·k) mod n : j = 0..n-1} (неориентированные)."""
    return frozenset(frozenset(((k * j) % n, (k * (j + 1)) % n)) for j in range(n))


def inv_mod(a, n):
    """Обратный к a по модулю n (для единиц); n=1 → 0."""
    return pow(a, -1, n)


# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 2. Классификация b = 10 (n = 9) — задача (1)
# ═════════════════════════════════════════════════════════════════════════

def classify_nine():
    """Полная классификация замкнутых фигур ведического квадрата b = 10."""
    rows = {k: vedic_row(10, k) for k in range(1, 10)}
    classes = {}
    for k in range(1, 9):
        d = gcd(k, 9)
        cycles = star_cycles(9, k)
        classes[k] = dict(
            row=rows[k],
            g=d,
            n_cycles=len(cycles),
            cycles=cycles,
            kind=("NON-DEGENERATE {9/%d}" % k) if d == 1 else "DEGENERATE {9/%d}" % k,
        )
    # уровни эквивалентности
    L0 = [k for k in range(1, 9) if gcd(k, 9) == 1]                  # 6 звёзд
    L1 = [frozenset([k, (9 - k) % 9 or 9]) for k in sorted(L0) if k < (9 - k) % 9 or (9 - k) % 9 == 9]
    L2 = _unit_orbits(9)                                             # {1,8}, {2,4,5,7}
    degen = [k for k in range(1, 9) if gcd(k, 9) > 1]                # {3,6}
    return dict(rows=rows, classes=classes, L0=L0, L1=L1, L2=L2, degen=degen)


# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 3. Орбиты и формулы числа фигур — задача (2)
# ═════════════════════════════════════════════════════════════════════════

def _unit_orbits(n):
    """Орбиты действия G = ⟨k ↦ n−k, k ↦ k⁻¹⟩ на (Z/n)× (прямой подсчёт)."""
    if n == 1:
        return [frozenset([0])]
    units = [k for k in range(1, n) if gcd(k, n) == 1]
    seen = set()
    orbits = []
    for k0 in units:
        if k0 in seen:
            continue
        orb, stack = set(), [k0]
        while stack:
            k = stack.pop()
            if k in seen:
                continue
            seen.add(k)
            orb.add(k)
            stack.append((n - k) % n or n)      # отражение  (0 не встретится при n>2)
            stack.append(inv_mod(k, n) % n or n)  # инверсия
        orbits.append(frozenset(orb))
    return orbits


def _nonunit_orbits(n):
    """Орбиты действия k ↦ n−k на не-единицах {1..n-1} (вырожденные фигуры)."""
    if n <= 2:
        return []
    nonunits = [k for k in range(1, n) if gcd(k, n) > 1]
    seen = set()
    orbits = []
    for k0 in nonunits:
        if k0 in seen:
            continue
        k = k0
        orb = set()
        while k not in seen:
            seen.add(k)
            orb.add(k)
            k = (n - k) % n or n
        orbits.append(frozenset(orb))
    return orbits


def factorize(n):
    fs = []
    m, p = n, 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            fs.append((p, e))
        p += 1 if p == 2 else 2
    if m > 1:
        fs.append((m, 1))
    return fs


def phi(n):
    if n <= 0:
        return 0
    if n == 1:
        return 1
    res = n
    for p, _ in factorize(n):
        res -= res // p
    return res


def s2(n):
    """#{k ∈ (Z/n)× : k² ≡ 1 (mod n)} = 2^ω · (1 / 2 / 4 по v₂(n))."""
    if n <= 2:
        return phi(n)            # n=1: 1; n=2: k=1, 1²≡1
    fs = factorize(n)
    a = dict(fs).get(2, 0)
    omega = sum(1 for p, _ in fs if p > 2)
    c = 1 if a <= 1 else (2 if a == 2 else 4)
    return (1 << omega) * c


def sm1(n):
    """#{k ∈ (Z/n)× : k² ≡ −1 (mod n)} = 2^{ω₊} если v₂ ≤ 1 и все p≠2 ≡ 1 (mod 4), иначе 0."""
    if n <= 2:
        return phi(n)            # mod 1: 0²≡−1; mod 2: 1²≡−1
    fs = factorize(n)
    a = dict(fs).get(2, 0)
    if a >= 2:
        return 0
    w1 = sum(1 for p, _ in fs if p > 2 and p % 4 == 1)
    w3 = sum(1 for p, _ in fs if p > 2 and p % 4 == 3)
    return (1 << w1) if w3 == 0 else 0


def F1_formula(n):
    """F₁(n): число невырожденных фигур с точностью до отражения И инверсии (L2).

    Burnside по G = {id, −1, inv, −inv} на (Z/n)×:
        F₁ = (φ(n) + f(−1) + s₂(n) + s₋₁(n)) / 4,
        f(−1) = φ(n) при n ≤ 2 (k ≡ −k), иначе 0.
    """
    fminus1 = phi(n) if n <= 2 else 0
    return (phi(n) + fminus1 + s2(n) + sm1(n)) // 4


def F_all_formula(n):
    """F_all(n): все фигуры (L3) = невырожденные (L2) + вырожденные (k↦n−k) + центр."""
    if n == 1:
        return 1
    nonunits = (n - 1) - phi(n)
    if n == 2:
        o_non = 0
    elif n % 2 == 1:
        o_non = nonunits // 2
    else:
        o_non = (nonunits - 1) // 2 + 1        # k = n/2 неподвижна под k ↦ n−k
    return F1_formula(n) + o_non + 1


def figure_counts(n, verify=True):
    """Все уровни числа фигур n-угольника; формула vs прямой подсчёт орбит."""
    L0 = phi(n)                                   # ориентированные звёзды
    L1 = phi(n) // 2 if n > 2 else (1 if n == 2 else 0)
    L2_form = F1_formula(n)
    L2_direct = len(_unit_orbits(n))
    O_non_form = F_all_formula(n) - L2_form - (1 if n >= 2 else 0)
    O_non_direct = len(_nonunit_orbits(n))
    F_all = F1_formula(n) + len(_nonunit_orbits(n)) + (1 if n >= 2 else 0)
    if verify:
        assert L2_form == L2_direct, "n=%d: F1 formula %d != direct %d" % (n, L2_form, L2_direct)
        assert O_non_form == O_non_direct, "n=%d: O_non formula %d != direct %d" % (n, O_non_form, O_non_direct)
        assert F_all == F_all_formula(n)
    return dict(n=n, L0=L0, L1=L1, L2=L2_form, F_all=F_all,
                unit_orbits=L2_direct, nonunit_orbits=O_non_direct)


# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 4. Параллель с T13 (примитивные корни) — задачи (3), (4)
# ═════════════════════════════════════════════════════════════════════════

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


def primes_up_to(n):
    return [m for m in range(2, n + 1) if is_prime(m)]


def order_mod_P(b, P):
    """ord_P(b) — мультипликативный порядок b по модулю простого P."""
    if gcd(b, P) != 1:
        return 0
    t, x = 1, b % P
    while x != 1:
        t += 1
        x = x * b % P
    return t


def primitive_root(P):
    """Наименьший примитивный корень mod P (P простое)."""
    for g in range(2, P):
        if order_mod_P(g, P) == P - 1:
            return g
    return None


def folded_fr_bases(P):
    """Folded full-reptend базы (примитивные корни) b ∈ 2..P−1."""
    return [b for b in range(2, P) if order_mod_P(b, P) == P - 1]


def t13_parallel(P):
    """Для простого P, n = P−1, g = примитивный корень:

    (a) биекция k ↦ g^k между шагами k ∈ (Z/n)× (невырожденные звёзды {n/k})
        и folded full-reptend базами mod P;
    (b) аддитивный порядок k = мультипликативный порядок g^k для всех k;
    (c) #{k: gcd(k,n)=d} = #{b: ord_P(b)=n/d} = φ(n/d)  — T13.
    Возвращает dict с проверками.
    """
    n = P - 1
    g = primitive_root(P)
    if g is None:                       # P=2: n=1 — особый случай (единицы только {1}):
        ok = (P == 2)                   # T13 при d=1: база b=1 (ord_2(1)=1=P−1) = φ(1)
        return dict(P=P, n=n, g=None, phi=phi(n), bases=[], map_={0: 1},
                    ok_bij=ok, ok_ord=ok, ok_counts=ok, note="P=2: n=1, база 1")
    im = {k: pow(g, k, P) for k in range(n)}
    bases = sorted(folded_fr_bases(P))
    star_k = [k for k in range(1, n) if gcd(k, n) == 1]
    ok_bij = sorted(im[k] for k in star_k) == bases
    ok_ord = all(order_mod_P(im[k], P) == n // gcd(k, n) for k in range(n))
    ok_counts = all(
        sum(1 for k in range(n) if gcd(k, n) == d) == sum(1 for b in range(1, P)
                                                          if order_mod_P(b, P) == n // d)
        for d in divisors(n))
    return dict(P=P, n=n, g=g, phi=phi(n), bases=bases, map_=im,
                ok_bij=ok_bij, ok_ord=ok_ord, ok_counts=ok_counts)


def divisors(n):
    res, i = [], 1
    while i * i <= n:
        if n % i == 0:
            res.append(i)
            if i != n // i:
                res.append(n // i)
        i += 1
    return sorted(res)


def s103_table(maxP):
    """Аналог S10.3: для простых P — φ(P−1) фигур = число folded FR баз."""
    rows = []
    for P in primes_up_to(maxP):
        bases = folded_fr_bases(P)
        rows.append((P, P - 1, phi(P - 1), len(bases), bases))
    return rows


# ═════════════════════════════════════════════════════════════════════════
# ЧАСТЬ 5. Проверки
# ═════════════════════════════════════════════════════════════════════════

def check_classification_nine(verbose=True):
    """Т1 (задача 1): классификация всех фигур b = 10."""
    r = classify_nine()
    c = r["classes"]
    assert [k for k in range(1, 9) if gcd(k, 9) == 1] == [1, 2, 4, 5, 7, 8]
    assert [k for k in range(1, 9) if gcd(k, 9) > 1] == [3, 6]
    assert c[1]["cycles"] == [[0, 1, 2, 3, 4, 5, 6, 7, 8]]
    assert c[3]["cycles"] == [[0, 3, 6], [1, 4, 7], [2, 5, 8]]
    assert c[6]["cycles"] == [[0, 6, 3], [1, 7, 4], [2, 8, 5]]
    assert len(r["L0"]) == 6 and len(r["L1"]) == 3 and len(r["L2"]) == 2
    assert sorted(map(sorted, r["L2"])) == [[1, 8], [2, 4, 5, 7]]
    # строки ведического квадрата = пути (0 -> 9)
    for k in range(1, 9):
        path = [(k * j) % 9 for j in range(1, 10)]
        assert [9 if x == 0 else x for x in path] == vedic_row(10, k)
    # {9/k} = {9/(9−k)} как множества хорд; {9/2} ≠ {9/4} (разные хорды),
    # но 4 ≡ 2·2 — та же эннеаграмма как граф-цикл (инверсия 2⁻¹ ≡ 5)
    assert edge_set(9, 2) == edge_set(9, 7)
    assert edge_set(9, 4) == edge_set(9, 5)
    assert edge_set(9, 1) == edge_set(9, 8)
    assert edge_set(9, 2) != edge_set(9, 4)
    assert sorted(star_path(9, 2)) == sorted(star_path(9, 4)) == list(range(9))
    if verbose:
        print("[T1] b = 10 (n = 9): классификация всех замкнутых фигур")
        for k in range(1, 9):
            d = c[k]["g"]
            if d == 1:
                tag = "НЕвырожденная звезда {9/%d}, 1 цикл" % k
            elif k == d:
                tag = "вырожденная {9/%d}: %d копии {3/1} = треугольники" % (k, d)
            else:
                tag = "вырожденная {9/%d}: %d копии {3/%d} ≡ {3/1} = треугольники" % (k, d, k // d)
            print("    k=%d  строка %s  → %s" % (k, "".join(map(str, c[k]["row"])), tag))
        print("    L0 (ориентированные):      %s  — 6 невырожденных звёзд" % r["L0"])
        print("    L1 (k↔n−k):                3 класса {1,8},{2,7},{4,5} = (Z/9)×/⟨−1⟩ ≅ C₃")
        print("    L2 (k↔n−k и k↔k⁻¹):        2 фигуры: {1,8} = правильный 9-угольник;")
        print("                                {2,4,5,7} = эннеаграмма (2⁻¹≡5, 4≡2·2)")
        print("    вырожденные k=3,6:         {9/3} = {9/6} = 3 треугольника {1,4,7},{2,5,8},{3,6,9}")
        print("    центр k=0≡9:               точка.  ИТОГО F_all(9) = 4 фигуры\n")
    return r


def check_general_formula(maxn=300, verbose=True):
    """Т2 (задача 2): F₁ (Burnside) и F_all — формула = прямые орбиты для n = 1..maxn."""
    for n in range(1, maxn + 1):
        figure_counts(n, verify=True)
    tab = [(n, F1_formula(n), len(_nonunit_orbits(n)) if n >= 2 else 0,
            F_all_formula(n)) for n in range(1, 26)]
    if verbose:
        print("[T2] ОБЩАЯ ФОРМУЛА числа фигур (проверена n = 1..%d, формула = орбиты)" % maxn)
        print("     F₁(n) = (φ + f(−1) + s₂ + s₋₁)/4   — невырожденные, полная симметрия;")
        print("     F_all(n) = F₁ + O_non + 1          — с вырожденными и центром.")
        print("     n :  " + " ".join("%3d" % n for n, *_ in tab))
        print("     F₁ :  " + " ".join("%3d" % a for _, a, *_ in tab))
        print("     O_n :  " + " ".join("%3d" % b for _, _, b, _ in tab))
        print("     F_al:  " + " ".join("%3d" % c for *_, c in tab))
        print("     b=10: n=9 → F₁(9)=2, O_non=1, F_all(9)=4 ✓\n")
    return tab


def check_t13(maxP=150, verbose=True):
    """Т3 (задачи 3,4): параллель фигуры ↔ базы-остатки, T13, аналог S10.3."""
    ok_all = True
    for P in primes_up_to(maxP):
        r = t13_parallel(P)
        ok = r["ok_bij"] and r["ok_ord"] and r["ok_counts"]
        ok_all &= ok
        assert ok, "P=%d failed" % P
    tab = s103_table(maxP)
    if verbose:
        print("[T3] ПАРАЛЛЕЛЬ С T13: для простого P, n = P−1, g = примитивный корень:")
        print("     k ↦ g^k — биекция {шаги k ∈ (Z/n)×} ↔ {folded full-reptend базы mod P};")
        print("     адд. порядок k = n/gcd(k,n) = мульт. порядок g^k — для ВСЕХ k;")
        print("     #{k: gcd(k,n)=d} = #{b: ord_P(b)=n/d} = φ(n/d)  (T13), все P ≤ %d ✓" % maxP)
        print("     Примеры P=7: g=3 → k:1↦3, 5↦5  = пары (3,5) S10.2")
        print("            P=11: g=2 → k:1↦2, 3↦8, 7↦7, 9↦6 = базы {2,6,7,8} S10.3")
        print("            P=13: g=2 → k:1↦2, 5↦6, 7↦11, 11↦7 = базы {2,6,7,11}")
        print("     Аналог S10.3 («4 positions» = φ(10) = 4 фигуры 10-угольника):")
        for P, n, ph, cnt, bases in tab:
            if P <= 31:
                if P == 2:
                    print("     P=%d: φ(%d)=%d — folded (2..P−1) пусто; T13-база b=1 (1..P−1)" % (P, n, ph))
                else:
                    print("     P=%d: φ(%d)=%d — %d folded баз(ы) %s" % (P, n, ph, cnt, bases))
        print("     Полная сверка φ(P−1) = #folded FR баз: %d простых, 0 расхождений\n" % len(tab))
    return dict(ok=ok_all, table=tab)


def check_edge_identities(verbose=True):
    """Т4: тождества фигур: {n/k} = {n/(n−k)}; {n/(u·k)} ≠ {n/k} при u ∉ {±1} (хорды)."""
    for n in range(3, 40):
        for k in range(1, n):
            assert edge_set(n, k) == edge_set(n, (n - k) % n)
    # {9/2} и {9/4}: разные множества хорд, но одинаковые граф-циклы (L2 их отождествляет)
    assert edge_set(9, 2) != edge_set(9, 4)
    assert len(_unit_orbits(9)) == 2
    if verbose:
        print("[T4] {n/k} = {n/(n−k)} как множества хорд (n = 3..39) ✓;")
        print("     k↔k⁻¹ — не конгруэнтность вписанных фигур ({9/2} ≠ {9/4} по хордам),")
        print("     а совпадение ТИПА замкнутой ломаной (граф-цикл C₉): habr их не различает, L2 = 2.\n")
    return True


# ═════════════════════════════════════════════════════════════════════════
# ИТОГИ
# ═════════════════════════════════════════════════════════════════════════

RESULTS_KEY = dict(
    title="DR18: замкнутые фигуры ведического квадрата (habr 556564)",
    classification_b10=None,
    formula="F₁(n) = (φ(n) + f(−1) + s₂(n) + s₋₁(n)) / 4;  F_all(n) = F₁ + O_non + 1",
    t13_parallel=None,
)

LITERATURE = [
    ("habr 556564 «Нумерология: никакого гадания, только теория чисел» (constcut, 2021)",
     "https://habr.com/ru/articles/556564/",
     "Статья-источник: строки ведического квадрата = множество всех возможных замкнутых фигур "
     "с числом точек b−1, начиная с правильного n-угольника."),
    ("Wikipedia: Regular polygon — Regular star polygons (Schläfli symbol {n/k})",
     "https://en.wikipedia.org/wiki/Regular_polygon#Regular_star_polygons",
     "{n/k} — правильная звезда ⟺ gcd(n,k)=1; {n/k} = {n/(n−k)}; при gcd(n,k)=d>1 — d копий."),
    ("Wikipedia: Enneagram (geometry)",
     "https://en.wikipedia.org/wiki/Enneagram_(geometry)",
     "Регулярные эннеаграммы {9/2}, {9/4}; вырожденная {9/3} = 3 треугольника."),
    ("Проект: MATH_NEXT.md T13; research/v15_primescales.py; RESULTS.md S10.2/S10.3",
     "локально",
     "T13: число баз (1..P−1) с порядком d = φ(d); S10.3: P=11 — первое с 4 folded "
     "full-reptend позициями; S10.2: пары (b, b⁻¹)."),
    ("Проект: research/dr4_stars.py (DR4)",
     "локально",
     "Строки ведического квадрата = звёздные многоугольники; фактор (Z/9)×/⟨−1⟩ ≅ C₃; "
     "связь наборов цифр периодов со звёздами."),
]


def main():
    t0 = time.time()
    print("=" * 96)
    print("DR18. Замкнутые фигуры ведического квадрата (habr 556564) — формализация")
    print("=" * 96)
    print("Модель: строка k = (k, 2k, …, (n−1)k) mod n — вершины правильного n-угольника,")
    print("проходимые шагом k = звёздный многоугольник Шлефли {n/k}; n = b−1.")
    print("=" * 96)

    r1 = check_classification_nine()
    r2 = check_general_formula()
    r3 = check_t13()
    check_edge_identities()

    F9 = figure_counts(9)
    print("=" * 96)
    print("ОТВЕТЫ НА ЗАДАЧУ DR18:")
    print("(1) b=10: k=1,2,4,5,7,8 — 6 невырожденных звёзд {9/k}; k=3,6 — вырожденные")
    print("    (3 треугольника); центр k≡0. С точностью до симметрии: 2 невырожденные")
    print("    фигуры ({1,8} = 9-угольник, {2,4,5,7} = эннеаграмма) + треугольники + центр = 4.")
    print("(2) ОБЩАЯ ФОРМУЛА: F₁(n) = (φ(n) + [n≤2]·φ(n) + s₂(n) + s₋₁(n)) / 4 — орбиты")
    print("    ⟨k↦n−k, k↦k⁻¹⟩ на (Z/n)× (Бёрнсайд); s₂ = #k²≡1 = 2^ω·(1/2/4 по v₂),")
    print("    s₋₁ = #k²≡−1 = 2^ω₊ при v₂≤1 и всех p≡1 (mod 4), иначе 0.")
    print("    Все фигуры: F_all(n) = F₁(n) + O_non(n) + 1. Для n=9: 2+1+1 = 4.")
    print("    F₁(n) для n=1..25: 1,1,1,1,2,1,2,2,2,2,3,2,4,2,3,3,5,2,5,3,4,3,6,4,6 —")
    print("    кандидат в OEIS (проверить наличие).")
    print("(3) T13: невырожденные ⟺ k ∈ (Z/n)×, их число φ(n); для P, n=P−1 и")
    print("    примитивного корня g: k ↦ g^k — биекция «фигуры ↔ базы-остатки», причём")
    print("    адд. порядок k = мульт. порядок g^k: #{шагов с gcd=d} = φ(n/d) = #{баз ord=n/d}.")
    print("(4) n = P−1: φ(P−1) фигур = число folded full-reptend баз — аналог S10.3")
    print("    («P=11 first has double cycle (4 positions)»: φ(10)=4 = базы 2,6,7,8).")
    print("=" * 96)
    print("Время: %.2f с. Все assert-проверки пройдены." % (time.time() - t0))

    RESULTS_KEY.update(classification_b10=r1, t13_parallel=r3, counts_n9=F9)
    print("=" * 96)
    print("ЛИТЕРАТУРА:")
    for i, (title, url, note) in enumerate(LITERATURE, 1):
        print("  [%d] %s\n      %s\n      %s" % (i, title, url, note))
    return RESULTS_KEY


if __name__ == "__main__":
    RESULTS = main()
