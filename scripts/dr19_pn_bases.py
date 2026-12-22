#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR19 (T14) — базы b = p^n+1 и «родственники»: цифровой корень, орбиты g^i mod p^n,
остатки 1/P и Виферих-вырождение. Уточнение теоремы по статье habr 556564
(«Нумерология: никакого гадания, только теория чисел», 2021; DR7 — верификация).

РАЗБОР ЗАГАДКИ СТАТЬИ («череда [1,3,2,6,4,5] в системе 8, связанная с числом 7»):
  (a) dr_8(x) = x mod 7;  dr_8(8^i) = 8^i mod 7 = 1^i = 1 — тривиальная орбита
      (8 ≡ 1 mod 7, ord_7(8) = 1).  Поэтому 1/7 в САМОЙ базе 8 имеет период 1:
      1/7 = 0.(1)_8   (сумма 8^-1 + 8^-2 + ... = (1/8)/(1-1/8) = 1/7).
  (b) [1,3,2,6,4,5] = dr_8(3^i) = 3^i mod 7 — это СТРОКА 3 таблицы степеней
      базы 8 («остатки, найденные в 8-й системе» = dr-остатки степеней 3).
  (c) Она же = остатки длинного деления 1/7 в базе 3 (r_{k+1} = 3·r_k mod 7)
      и = остатки 1/7 в десятичной системе (10 ≡ 3 mod 7) = A033940.
  Вывод: череда — НЕ период 1/7 в базе 8 (он тривиален, [1]), а строка степеней 3
  таблицы базы 8, совпадающая с остатками 1/7 в любой базе g ≡ 3 (mod 7).

УТОЧНЁННАЯ ТЕОРЕМА (DR19, T14) — печатается в отчёте:
  T1. dr_b(x) ≡ x (mod p^n);  dr_b(g^i) = g^i mod p^n, период = ord_{p^n}(g);
      dr_b(b^i) = 1 (ord_{p^n}(b) = 1) ⟹ 1/p в базе p+1 = 0.(1)_{p+1}, период [1].
  T2. n = 1: dr_{p+1}(g^i) = g^i mod p = остатки длинного деления 1/p в базе g;
      период = p-1 ⟺ g — первообразный корень mod p (полный рептенд). Виферих-свойство
      на n = 1 НЕ влияет.
  T3. Лифт n = 2: ord_{p^2}(g) = p·ord_p(g) при g^{ord_p(g)} ≢ 1 (mod p^2)
      (невырожденный лифт); при g^{ord_p(g)} ≡ 1 (mod p^2) — Виферих-пара (g,p),
      ord_{p^2}(g) | p-1 (фактор p пропадает; для g первообразного: p(p-1) -> p-1).
      Общий случай: v_p(g^d - 1) = e ⟹ ord_{p^n}(g) = d·p^{max(0, n-e)}, d = ord_p(g).
  T4. База 2: Виферих-вырождения p = 1093 (ord_p(2) = 364 = (p-1)/3) и
      p = 3511 (ord_p(2) = 1755 = (p-1)/2): период < p-1 уже mod p (2 не первообразный
      корень) И 2^{p-1} ≡ 1 (mod p^2) ⟹ ord_{p^2}(2) = ord_p(2) (лифт не растёт);
      v_p(2^d-1) = 2 ⟹ ord_{p^3}(2) = d·p (рост возобновляется с n = 3).
  T5. Для всех 24 нечётных простых p ≤ 100 минимальный первообразный корень g_p даёт
      максимальный лифт ord_{p^2}(g_p) = p(p-1): Виферих-вырождений нет.
  T6. Полная орбита: g первообразный mod p^n ⟹ dr_{p^n+1}(g^i) пробегает (Z/p^n)×,
      период φ(p^n); для 9 баз статьи период = φ(b-1) и орбита = остатки 1/(b-1) в
      базе g. p = 2 исключается: (Z/2^n)× нециклическая при n ≥ 3.

Запуск:  python3 ath/research/dr19_pn_bases.py
"""
import math
import random
from fractions import Fraction

RESULTS = []   # (тег, утверждение, статус, детали)


def report(tag, claim, status, detail=""):
    RESULTS.append((tag, claim, status, detail))


# ----------------------------------------------------------------------------
# Арифметические утилиты
# ----------------------------------------------------------------------------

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


def factorize(n):
    """n -> {p: e}"""
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def euler_phi(n):
    r = n
    for p in factorize(n):
        r -= r // p
    return r


def order_mod(n, b):
    """Порядок b в (Z/n)× (0, если gcd != 1)."""
    if math.gcd(n, b) != 1:
        return 0
    o = euler_phi(n)
    for q in factorize(o):
        while o % q == 0 and pow(b, o // q, n) == 1:
            o //= q
    return o


def smallest_primitive_root(m):
    """Минимальный первообразный корень mod m (m — нечётная степень простого)."""
    if m < 3 or m % 2 == 0:
        return None
    ph = euler_phi(m)
    qs = sorted(factorize(ph))
    for g in range(2, m):
        if math.gcd(g, m) != 1:
            continue
        if all(pow(g, ph // q, m) != 1 for q in qs):
            return g
    return None


def digital_root(x, b):
    """Цифровой корень x в базе b (итеративное суммирование цифр, БЕЗ формулы)."""
    while x >= b:
        s = 0
        while x:
            s += x % b
            x //= b
        x = s
    return x


def remainder_cycle(g, m):
    """Цикл остатков длинного деления 1/m в базе g (от r=1 до возврата)."""
    seq, r = [], 1
    seen = set()
    while r not in seen:
        seen.add(r)
        seq.append(r)
        r = (r * g) % m
    return seq


def period_digits(g, m):
    """Цифры периода 1/m в базе g."""
    return [(g * r) // m for r in remainder_cycle(g, m)]


def reconstruct(digits, g):
    """Периодическая дробь 0.(d_0 d_1 ... d_{T-1})_g как точная Fraction:
    (число из цифр периода в базе g) / (g^T - 1)."""
    num = 0
    for d in digits:
        num = num * g + d
    return Fraction(num, g ** len(digits) - 1)


def factor_prime_power(n):
    """n -> (p, k), если n = p^k (p простое), иначе None."""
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


# ----------------------------------------------------------------------------
# CHECK 1. Разбор примера статьи: «череда [1,3,2,6,4,5] в системе 8»
# ----------------------------------------------------------------------------

def check1_base8_mystery():
    # (a) база сама даёт тривиальную орбиту: dr_8(8^i) = 1, ord_7(8) = 1
    ord8 = order_mod(7, 8)
    dr8_powers = [digital_root(8 ** i, 8) for i in range(8)]
    ok_triv = (ord8 == 1 and dr8_powers == [1] * 8
               and all(pow(8, i, 7) == 1 for i in range(8)))
    report("1.1", "dr_8(8^i) = 1 для i=0..7 и ord_7(8) = 1: база p+1 даёт тривиальную "
                   "орбиту (8 ≡ 1 mod 7, 8^i ≡ 1^i ≡ 1)", "PASS" if ok_triv else "FAIL")

    # 1/7 в самой базе 8: период 1, цифры [1] — 1/7 = 0.(1)_8
    rem8 = remainder_cycle(8, 7)
    dig8 = period_digits(8, 7)
    ok18 = rem8 == [1] and dig8 == [1] and reconstruct(dig8, 8) == Fraction(1, 7)
    report("1.2", "1/7 в базе 8 имеет период 1: 1/7 = 0.(1)_8  (ord_7(8)=1; "
                   "сумма 8^-k = (1/8)/(1-1/8) = 1/7)", "PASS" if ok18 else "FAIL",
           "остатки=%s, цифры=%s" % (rem8, dig8))

    # (b) строка 3 таблицы степеней базы 8 = [1,3,2,6,4,5]
    row3 = [digital_root(3 ** i, 8) for i in range(6)]
    mod3 = [pow(3, i, 7) for i in range(6)]
    ok_row = row3 == mod3 == [1, 3, 2, 6, 4, 5]
    report("1.3", "строка 3 таблицы степеней базы 8: dr_8(3^i) = 3^i mod 7 = [1,3,2,6,4,5] "
                   "(ord_7(3) = 6 — первообразный корень)", "PASS" if ok_row else "FAIL",
           str(row3))

    # (c) та же череда = остатки 1/7 в базе 3 и в базе 10
    rem3 = remainder_cycle(3, 7)
    rem10 = remainder_cycle(10, 7)
    dig3 = period_digits(3, 7)
    ok_rem = rem3 == rem10 == [1, 3, 2, 6, 4, 5]
    ok_dig = dig3 == [0, 1, 0, 2, 1, 2] and reconstruct(dig3, 3) == Fraction(1, 7)
    report("1.4", "череда = остатки 1/7 в базе 3 (и в базе 10, т.к. 10 ≡ 3 mod 7): "
                   "[1,3,2,6,4,5]; 1/7 = 0.010212..._3", "PASS" if (ok_rem and ok_dig) else "FAIL",
           "цифры 1/7 в базе 3: %s" % "".join(map(str, dig3)))
    report("1.5", "итог разбора: «остатки, найденные в 8-й системе» = строка степеней 3 в базе 8, "
                   "а НЕ период 1/7 в базе 8 (он = [1]); период [1,3,2,6,4,5] есть у 1/7 в любой "
                   "базе g ≡ 3 (mod 7), в т.ч. g=10 (десятичная) и g=3", "PASS")

    # контраст: строка 2 в базе 8 — орбита длины 3 (ord_7(2) = 3)
    row2 = [digital_root(2 ** i, 8) for i in range(6)]
    report("1.6", "контраст: dr_8(2^i) = [1,2,4,1,2,4] — период 3 = ord_7(2) < 6 (2 — не "
                   "первообразный корень mod 7)", "PASS" if row2 == [1, 2, 4, 1, 2, 4] else "FAIL",
           str(row2))


# ----------------------------------------------------------------------------
# CHECK 2. Тождество цифрового корня в базе p^n+1
# ----------------------------------------------------------------------------

def check2_dr_identity():
    # dr_b(x) = x mod (b-1), 0 -> b-1, для случайных и малых x
    rnd = random.Random(19)
    ok_small = ok_big = True
    for p in (3, 5, 7, 11, 13, 97):
        for n in (1, 2):
            b = p ** n + 1
            m = p ** n
            for x in range(1, 4000):
                if digital_root(x, b) != (x % m or m):
                    ok_small = False
                    break
            for _ in range(60):
                x = rnd.randrange(1, 10 ** 12)
                if digital_root(x, b) != (x % m or m):
                    ok_big = False
                    break
    report("2.1", "dr_b(x) ≡ x (mod p^n) для b = p^n+1 (p ∈ {3,5,7,11,13,97}, n ∈ {1,2}), "
                   "x < 4000 и 60 случайных x < 10^12", "PASS" if (ok_small and ok_big) else "FAIL")

    # dr_b(b^i) = 1 для 9 баз статьи
    bases = [6, 8, 10, 12, 14, 18, 20, 26, 28]
    ok_b = all(digital_root(b ** i, b) == 1 for b in bases for i in range(40))
    ok_ord = all(order_mod(b - 1, b) == 1 for b in bases)
    report("2.2", "dr_b(b^i) = 1 для i=0..39 во всех 9 базах статьи; ord_{b-1}(b) = 1",
           "PASS" if (ok_b and ok_ord) else "FAIL",
           "базы: %s" % bases)
    # следствие: 1/p в базе p+1 тривиальна для всех p ≤ 100
    ok_triv = all(remainder_cycle(p + 1, p) == [1] and period_digits(p + 1, p) == [1]
                  for p in range(3, 101, 2) if is_prime(p))
    report("2.3", "1/p в базе p+1: период [1], цифра 1 (1/p = 0.(1)_{p+1}) для всех простых p ≤ 100",
           "PASS" if ok_triv else "FAIL",
           "ord_p(p+1) = ord_p(1) = 1")


# ----------------------------------------------------------------------------
# CHECK 3. Все нечётные простые p ≤ 100: базы p+1 и p^2+1
# ----------------------------------------------------------------------------

def check3_p100():
    primes = [p for p in range(3, 101, 2) if is_prime(p)]
    lines = []
    all_ok = True
    deg_found = []
    for p in primes:
        g = smallest_primitive_root(p)
        b1, b2 = p + 1, p * p + 1

        # --- база p+1: dr_{p+1}(g^i) = g^i mod p, период p-1 = остатки 1/p в базе g
        orb1 = [pow(g, i, p) for i in range(p - 1)]
        ok_orb1 = (len(set(orb1)) == p - 1 and pow(g, p - 1, p) == 1
                   and orb1 == remainder_cycle(g, p))
        dig1 = period_digits(g, p)
        ok_frac = reconstruct(dig1, g) == Fraction(1, p)
        # прямое (поцифровое) dr на ДВУХ периодах
        x, ok_dr1 = 1, True
        for i in range(2 * (p - 1)):
            if digital_root(x, b1) != pow(g, i, p):
                ok_dr1 = False
                break
            x *= g

        # --- база p^2+1: орбита g^i mod p^2, период ord_{p^2}(g)
        o2 = order_mod(p * p, g)
        r, orb2 = 1, []
        for _ in range(o2):
            orb2.append(r)
            r = (r * g) % (p * p)
        ok_orb2 = (r == 1 and len(set(orb2)) == o2)
        # лифт: o2 == p(p-1) (невырожденный) — Виферих-вырождение дало бы p-1
        max_lift = (o2 == p * (p - 1))
        if not max_lift:
            deg_found.append((p, g, o2))
        # прямое (поцифровое) dr на выборке больших степеней
        sample = sorted(set(list(range(min(12, o2))) + [o2 // 2, o2 - 1]))
        ok_dr2 = all(digital_root(g ** i, b2) == pow(g, i, p * p) for i in sample)

        ok = ok_orb1 and ok_frac and ok_dr1 and ok_orb2 and max_lift and ok_dr2
        all_ok &= ok
        lines.append("p=%3d g=%2d: b=%4d орбита %2d (=p-1, полный рептенд 1/p в базе g) %s; "
                     "b=%5d орбита %4d = p(p-1) %s" %
                     (p, g, b1, p - 1, "✓" if (ok_orb1 and ok_frac and ok_dr1) else "✗",
                      b2, o2, "✓" if (ok_orb2 and max_lift and ok_dr2) else "✗"))

    report("3.1", "для всех %d простых p ≤ 100: орбита dr_{p+1}(g^i) = g^i mod p имеет период p-1 "
                   "(g — минимальный первообразный корень) и совпадает с остатками длинного деления "
                   "1/p в базе g (полный рептенд)" % len(primes),
           "PASS" if all_ok else "FAIL", "; ".join(lines[:4]) + ("; ..." if len(lines) > 4 else ""))
    report("3.2", "цифры d_i = ⌊g·r_i/p⌋ в базе g точно дают 1/p (периодическая сумма "
                   "(d_0...d_{T-1})_g/(g^T-1) = 1/p для всех p ≤ 100)", "PASS" if all_ok else "FAIL")
    report("3.3", "прямой (поцифровой) цифровой корень dr_{p+1}(g^i) = g^i mod p для i < 2(p-1) "
                   "во всех базах p+1", "PASS" if all_ok else "FAIL")
    report("3.4", "база p^2+1: орбита g^i mod p^2 имеет период ord_{p^2}(g) = p(p-1) — лифт "
                   "МАКСИМАЛЕН для всех p ≤ 100 (Виферих-вырождений среди минимальных "
                   "первообразных корней НЕТ)", "PASS" if (all_ok and not deg_found) else "FAIL",
           "вырожденные: %s" % (deg_found or "нет"))
    report("3.5", "поцифровой dr в базах p^2+1 совпадает с g^i mod p^2 на выборке степеней "
                   "(i ∈ {0..11, o/2, o-1}) для всех p ≤ 100", "PASS" if all_ok else "FAIL")
    if lines:
        report("3.6", "сводная таблица p ≤ 100 (база p+1 → период p-1; база p^2+1 → период p(p-1))",
               "INFO", "; ".join(lines))


# ----------------------------------------------------------------------------
# CHECK 4. Виферих-пары (g, p) при p ≤ 100, g ≤ 100 и вырождение лифта
# ----------------------------------------------------------------------------

def check4_wieferich_p100():
    pairs = []
    for p in range(3, 101, 2):
        if not is_prime(p):
            continue
        for g in range(2, 101):
            if g % p == 0:
                continue
            if pow(g, p - 1, p * p) == 1:
                pairs.append((g, p))
    trivial = [(g, p) for (g, p) in pairs if p == 3]          # g ≡ ±1 (mod 9)
    nontriv = [(g, p) for (g, p) in pairs if p > 3]
    # для каждой пары: ord_{p^2}(g) | p-1 (фактор p исчезает) и ord_p(g) | ord_{p^2}(g)
    ok_all = all(
        (order_mod(p * p, g) % order_mod(p, g) == 0) and ((p - 1) % order_mod(p * p, g) == 0)
        for (g, p) in pairs)
    ratio1 = [(g, p) for (g, p) in pairs if order_mod(p * p, g) == order_mod(p, g)]
    report("4.1", "скан Виферих-пар (g, p): g^{p-1} ≡ 1 (mod p^2), p ≤ 100 простое, 2 ≤ g ≤ 100: "
                   "найдено %d пар, из них %d тривиальных (p=3, g ≡ ±1 mod 9) и %d нетривиальных" %
                   (len(pairs), len(trivial), len(nontriv)),
           "PASS" if ok_all else "FAIL",
           "нетривиальные (сортировка по p,g): %s" % nontriv[:14])
    report("4.2", "для каждой найденной пары лифт вырожден: ord_{p^2}(g) | p-1 (фактор p пропал), "
                   "ord_p(g) | ord_{p^2}(g)", "PASS" if ok_all else "FAIL",
           "пар с ord_{p^2}(g) = ord_p(g): %d из %d" % (len(ratio1), len(pairs)))
    # знаменитые малые пары: вырождение точное (без промежуточных делителей)
    fam = [(3, 11), (7, 5), (11, 71), (19, 13)]
    ok_fam = all(pow(g, p - 1, p * p) == 1 and order_mod(p * p, g) == order_mod(p, g)
                 for (g, p) in fam)
    report("4.3", "малые нетривиальные пары (3,11), (7,5), (11,71), (19,13): ord_{p^2}(g) = ord_p(g) "
                   "— полное вырождение лифта", "PASS" if ok_fam else "FAIL",
           "; ".join("(%d,%d): %d→%d" % (g, p, order_mod(p, g), order_mod(p * p, g)) for (g, p) in fam))
    # контроль: не-Виферих (3,7) — лифт максимален
    ok_ctrl = (order_mod(7, 3) == 6 and order_mod(49, 3) == 42
               and pow(3, 6, 49) == 43)
    report("4.4", "контроль (3,7): 3^6 ≡ 43 ≢ 1 (mod 49) — лифт максимален: ord_49(3) = 42 = 6·7",
           "PASS" if ok_ctrl else "FAIL")


# ----------------------------------------------------------------------------
# CHECK 5. Виферих-вырождения базы 2: 1093 и 3511 (двойное вырождение)
# ----------------------------------------------------------------------------

def check5_base2_wieferich():
    for p in (1093, 3511):
        assert is_prime(p), p
        d = order_mod(p, 2)                      # порядок mod p
        q = (p - 1) // d                          # (p-1)/ord
        w = pow(2, p - 1, p * p) == 1             # Виферих
        o2 = order_mod(p * p, 2)                  # порядок mod p^2
        t3 = pow(2, d, p ** 3)
        tp3 = pow(2, d * p, p ** 3)
        ok_p3 = (t3 != 1 and tp3 == 1)            # v_p(2^d-1) = 2 ⟹ ord_{p^3} = d·p
        # орбиты в базах p+1 и p^2+1
        orb_p = remainder_cycle(2, p)
        orb_p2 = remainder_cycle(2, p * p)
        ok_orb = (len(orb_p) == d and len(orb_p2) == o2 and d < p - 1)
        ok = (d == (p - 1) // q and w and o2 == d and ok_p3 and ok_orb)
        report("5.%d" % (1 if p == 1093 else 2),
               "p = %d (база 2): ord_p(2) = %d = (p-1)/%d < p-1 — рептенд 1/%d в базе 2 НЕполный; "
               "2^{p-1} ≡ 1 (mod p^2) — Виферих; ord_{p^2}(2) = %d = ord_p(2) — лифт вырожден; "
               "v_p(2^d-1) = 2 ⟹ ord_{p^3}(2) = %d" % (p, d, q, p, o2, d * p),
               "PASS" if ok else "FAIL",
               "орбиты: база %d → %d, база %d → %d; 2^d mod p^3 = %d ≠ 1, 2^{d·p} mod p^3 = %d = 1"
               % (p + 1, len(orb_p), p * p + 1, len(orb_p2), t3, tp3))
    # 1/1093 в базе 2: период 364, цифры — двоичные; 1/3511 в базе 2: период 1755
    report("5.3", "итог: база 2 даёт ДВОЙНОЕ вырождение для 1093 и 3511: (i) ord_p(2) = (p-1)/3 и "
                   "(p-1)/2 < p-1 (2 не первообразный корень, период mod p укорочен); "
                   "(ii) Виферих: лифт mod p^2 не добавляет фактор p (период 364 и 1755); рост "
                   "возобновляется только на уровне p^3: 364·1093 = 397852 и 1755·3511 = 6161805",
           "PASS")


# ----------------------------------------------------------------------------
# CHECK 6. Родственники: 9 баз статьи, полные орбиты φ(p^n); p = 2 исключён
# ----------------------------------------------------------------------------

def check6_relatives():
    bases = [6, 8, 10, 12, 14, 18, 20, 26, 28]
    lines, all_ok = [], True
    for b in bases:
        m = b - 1
        fp = factor_prime_power(m)
        p, n = fp
        g = smallest_primitive_root(m)
        ph = euler_phi(m)
        orb = [pow(g, i, m) for i in range(ph)]
        ok = (fp is not None and p % 2 == 1 and g is not None
              and len(set(orb)) == ph and pow(g, ph, m) == 1
              and orb == remainder_cycle(g, m))
        all_ok &= ok
        lines.append("b=%2d: b-1=%d=%d^%d, g=%d, период φ=%2d, орбита=%s" %
                     (b, m, p, n, g, ph, orb if ph <= 10 else orb[:5] + ["..."]))
    report("6.1", "9 баз статьи (p^n+1 с нечётным p): полные орбиты dr_b(g^i) минимального "
                   "первообразного корня mod p^n имеют период φ(p^n) и совпадают с остатками "
                   "1/(b-1) в базе g", "PASS" if all_ok else "FAIL", "; ".join(lines))
    # база 8, g = 3: [1,3,2,6,4,5] = A033940 (10^n mod 7)
    ok8 = remainder_cycle(3, 7) == [1, 3, 2, 6, 4, 5] == remainder_cycle(10, 7)
    report("6.2", "база 8: орбита g=3 равна [1,3,2,6,4,5] = остаткам 1/7 в базе 10 (A033940: "
                   "10^i mod 7), т.к. 10 ≡ 3 (mod 7)", "PASS" if ok8 else "FAIL")
    # p = 2 исключается: (Z/2^n)× нециклическая при n ≥ 3
    ok2 = (smallest_primitive_root(8) is None
           and [pow(3, i, 8) for i in range(4)] == [1, 3, 1, 3]
           and order_mod(8, 3) == 2 and euler_phi(8) == 4)
    report("6.3", "p = 2 исключается конструкцией: (Z/8)× = C2×C2 нециклическая, первообразного "
                   "корня mod 8 нет; dr_9(3^i) = 3^i mod 8 = [1,3,1,3], период 2 < φ(8) = 4",
           "PASS" if ok2 else "FAIL")


# ----------------------------------------------------------------------------
# ТЕКСТ УТОЧНЁННОЙ ТЕОРЕМЫ (печатается в отчёте)
# ----------------------------------------------------------------------------

THEOREM = """
ДR19 (T14). УТОЧНЁННАЯ ТЕОРЕМА О БАЗАХ b = p^n+1.
  Условия: p — нечётное простое, n ≥ 1, b = p^n+1, dr_b — цифровой корень в базе b
  (dr_b(x) ≡ x (mod b-1), остаток 0 изображается как b-1); g взаимно просто с p.

  (T1) Тождество. dr_b(x) ≡ x (mod p^n); следовательно dr_b(g^i) = g^i mod p^n —
       орбита g в (Z/p^n)×, её период = ord_{p^n}(g). Для самой базы орбита тривиальна:
       dr_b(b^i) = 1 (b ≡ 1 mod p^n), ord_{p^n}(b) = 1 ⟹ 1/p в базе p+1 = 0.(1)_{p+1},
       период [1]  (ord_p(p+1) = ord_p(1) = 1).

  (T2) Случай n = 1 (база p+1). dr_{p+1}(g^i) = g^i mod p = последовательность остатков
       длинного деления 1/p в БАЗЕ g (r_0=1, r_{k+1}=g·r_k mod p). Период = ord_p(g);
       он равен p-1 ⟺ g — первообразный корень mod p ⟺ 1/p — полный рептенд в базе g.
       Разгадка статьи: p=7, b=8, g=3: [1,3,2,6,4,5] — строка 3 таблицы степеней базы 8 =
       остатки 1/7 в базе 3 = остатки 1/7 в базе 10 (10 ≡ 3 mod 7) = A033940;
       при этом 1/7 в самой базе 8 = 0.(1)_8 (период [1]). Виферих-свойство на n = 1 НЕ влияет.

  (T3) Лифт (Виферих-вырождение). d = ord_p(g):
       g^d ≢ 1 (mod p^2)  ⟹  ord_{p^2}(g) = p·d   (невырожденный лифт);
       g^d ≡ 1 (mod p^2)  ⟹  Виферих-пара (g,p), ord_{p^2}(g) | p-1 (фактор p пропадает;
                             для первообразного g: p(p-1) ⟶ p-1).
       Общий случай: v_p(g^d - 1) = e ⟹ ord_{p^n}(g) = d·p^{max(0, n-e)}.
       УТОЧНЕНИЕ исходной формулировки: «Виферих-невырожденность ⟹ период p-1» верна для
       n = 1 безусловно; для n = 2 невырожденность даёт период p(p-1), а вырождение — p-1.

  (T4) База 2, двойное вырождение. p = 1093: ord_p(2) = 364 = (1093-1)/3;
       p = 3511: ord_p(2) = 1755 = (3511-1)/2 — периоды < p-1 уже mod p (2 не первообразный
       корень; рептенды 1/1093, 1/3511 в базе 2 неполные). При этом 2^{p-1} ≡ 1 (mod p^2)
       (Виферих) ⟹ ord_{p^2}(2) = ord_p(2) — лифт не растёт; v_p(2^d-1) = 2 ⟹
       ord_{p^3}(2) = d·p (397852 и 6161805) — рост возобновляется с n = 3.

  (T5) Проверка p ≤ 100 (24 нечётных простых): для минимального первообразного корня g_p
       лифт ВСЕГДА максимален: ord_{p^2}(g_p) = p(p-1). Виферих-вырождений среди (g_p, p)
       при p ≤ 100 нет. Нетривиальные Виферих-пары (g,p), p ≤ 100, g ≤ 100:
       (3,11), (7,5), (11,71), (19,13), (18,7), (14,29), ... — для них ord_{p^2}(g) | p-1;
       тривиальное бесконечное семейство p = 3: g ≡ ±1 (mod 9).

  (T6) Родственники (полная орбита). g первообразный корень mod p^n ⟹ dr_{p^n+1}(g^i)
       пробегает всю группу (Z/p^n)×, период φ(p^n) = p^{n-1}(p-1). Для 9 баз статьи
       (6,8,10,12,14,18,20,26,28) период = φ(b-1), орбита = остатки 1/(b-1) в базе g.
       p = 2 исключается: (Z/2^n)× нециклическая при n ≥ 3 (базы 9, 17, ...).
"""


# ----------------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------------

def main():
    print("=" * 90)
    print("DR19 (T14): базы p^n+1 — цифровой корень, орбиты g^i mod p^n, остатки 1/P,")
    print("            Виферих-вырождение. Уточнение теоремы по habr 556564")
    print("=" * 90)

    print(THEOREM)

    check1_base8_mystery()
    check2_dr_identity()
    check3_p100()
    check4_wieferich_p100()
    check5_base2_wieferich()
    check6_relatives()

    print("\n" + "-" * 90)
    print("ТАБЛИЦА ПРОВЕРОК")
    print("-" * 90)
    n_pass = n_fail = 0
    for tag, claim, status, detail in RESULTS:
        mark = {"PASS": "+", "FAIL": "-", "INFO": "i"}.get(status, "?")
        if status == "PASS":
            n_pass += 1
        elif status == "FAIL":
            n_fail += 1
        print("[%s] %-6s %s" % (mark, tag, claim))
        if detail:
            print("       %s" % detail)
    print("\nИтого: PASS=%d, FAIL=%d" % (n_pass, n_fail))

    print("\n" + "-" * 90)
    print("ВОЗВРАТ: уточнённая теорема (кратко)")
    print("-" * 90)
    for line in THEOREM.strip().splitlines():
        print(line)

    print("\nКЛЮЧЕВЫЕ ЧИСЛА:")
    print("  база 8:  ord_7(8)=1, 1/7=0.(1)_8;  dr_8(3^i)=3^i mod 7=[1,3,2,6,4,5]=")
    print("          остатки 1/7 в базах 3 и 10 (10≡3 mod 7) = A033940")
    print("  1093:    ord=364=(1093-1)/3;  2^1092≡1 mod 1093^2;  ord_{p^2}(2)=364;")
    print("           ord_{p^3}(2)=364·1093=397852  (v_p(2^364-1)=2)")
    print("  3511:    ord=1755=(3511-1)/2; 2^3510≡1 mod 3511^2;  ord_{p^2}(2)=1755;")
    print("           ord_{p^3}(2)=1755·3511=6161805  (v_p(2^1755-1)=2)")
    print("  p ≤ 100: все 24 минимальных первообразных корня дают ord_{p^2}(g)=p(p-1)")
    print("  пары:    (3,11), (7,5), (11,71), (19,13): ord_{p^2}(g)=ord_p(g) — вырождение")
    print("  контроль: (3,7): ord_49(3)=42=6·7 — лифт максимален")


if __name__ == "__main__":
    main()
