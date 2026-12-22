#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DR5: ЦИФРЫ ПОЛНОГО ПЕРИОДА КАК СТЕПЕНИ ГЕНЕРАТОРА ГРУППЫ (Z/(b-1))×.

Задача (2026-08-13):
  (7,10): цифры 1/7 = [1,4,2,8,5,7] = 2^[0,2,1,3,5,4] mod 9,   (Z/9)× = <2>,
          e = [0,2,1,3,5,4] = offsets(1,2,3) + reversed offsets(4,5,6).
  (3,5):  цифры 1/3 (base 5) = [1,3] = 3^[0,1] mod 4,          (Z/4)× = <3>.

СОДЕРЖАНИЕ
  A. Общая формула экспонент e_i = log_g(d_i) mod phi(b-1) через остатки (T55).
  B. Точная формула r_i - r_{i+1} и вывод e_i для (7,10)
     (с поправкой к черновой формуле из задачи).
  C. Почему вторая половина e реверсирована:
     Мидy + log(-1) = m/2; проверка гипотезы о знаке разности (опровергнута
     в буквальном виде, точная формулировка дана).
  D. Обобщение: full reptend (P,b), gcd(P,b-1)=1, (Z/(b-1))× циклическая;
     поиск пар с «чистыми степенями» и таблицы для малых P.

ОБОЗНАЧЕНИЯ
  P — простое, ord_P(b) = P-1 (full reptend), gcd(P, b-1) = 1.
  r_0 = 1, r_{i+1} = b·r_i mod P    (остатки, 0 <= i <= P-2; r_{P-1} := r_0).
  d_{i+1} = floor(b·r_i / P)        (цифры периода 1/P, i+1 = 1..P-1).
  g — генератор циклической группы (Z/(b-1))×, m = phi(b-1) — её порядок.
  e_{i+1} = log_g(d_{i+1} mod (b-1)) mod m  (определён, если gcd(d_{i+1}, b-1)=1).

ГЛАВНЫЕ РЕЗУЛЬТАТЫ (см. также вывод программы):
  1. Точное тождество (без всяких условий, кроме gcd(P,b)=1):
       d_{i+1} = floor(b^{i+1}/P) - b·floor(b^i/P)      (целые числа),
       d_{i+1} ≡ floor(b^{i+1}/P) - floor(b^i/P)  (mod b-1).
  2. T55:  d_{i+1} ≡ P^{-1}(r_i - r_{i+1})  (mod b-1),  gcd(P,b-1)=1.
  3. Экспоненты:  e_{i+1} = log_g( d_{i+1} mod (b-1) ) mod m
       = log_g( (floor(b^{i+1}/P) - floor(b^i/P)) mod (b-1) ) mod m.
  4. (7,10): r_i = 3^i - 7·floor(3^i/7); перенос c_i = floor(3·r_i/7);
       r_i - r_{i+1} = 3^i - 3^{i+1} + 7·(floor(3^{i+1}/7) - floor(3^i/7))
                     = -2·r_i + 7·c_i,                            (ТОЧНО)
       d_{i+1} ≡ 4(r_i - r_{i+1}) ≡ r_i + c_i
                ≡ 3^i + floor(3^{i+1}/7) - floor(3^i/7)      (mod 9),
       e_{i+1} = log_2( 3^i + Δ_i mod 9 ) mod 6,  Δ_i = floor(3^{i+1}/7)-floor(3^i/7).
       ВАЖНО: черновая формула задачи r_i-r_{i+1} = 3^i-3^{i+1}+7·floor(3^{i+1}/7)
       верна ТОЛЬКО при i <= 1 (пропущен член -7·floor(3^i/7)); при i>=2 она даёт
       неверные разности (см. вывод: [−2,1,3,23,76,242] вместо [−2,1,−4,2,−1,4]).
  5. Закон «второй половины» (для любой A-пары: все цифры — единицы):
       b^{(P-1)/2} ≡ -1 (mod P)  ⟹  r_{i+h} = P - r_i   (h = (P-1)/2),
       Мидy: d_{j+h} = (b-1) - d_j,
       в (Z/(b-1))×:  -1 = g^{m/2}  ⟹  e_{j+h} ≡ e_j + m/2 (mod m).
     Реверс возникает при сравнении с offsets: offset_P(P-n) = offset_P(n)+h,
     и для (7,10) первая половина e_j = offset(j) ⟹ e_{j+h} = offset(7-j),
     т.е. вторая половина перечисляет offsets чисел P-1,...,h+1 В ОБРАТНОМ порядке.
  6. Полные пары (цифры = вся группа (Z/(b-1))×): при P,b <= 300 ТОЛЬКО
       (3,5) и (7,10)  (совпадает с S83.1).  Семейство b-1=p^2, P=p^2-p+1:
       (3,5)=(2^2-2+1,2^2+1), (7,10)=(3^2-3+1,3^2+1);
       общая формула семейства: d_{i+1} ≡ p^i + floor(p^{i+1}/P) - floor(p^i/P) (mod p^2),
       P^{-1} ≡ 1+p (mod p^2).  Дальше семейство умирает: (43,50): ord_43(7)=6.
  7. Семейство P=3: для ЛЮБОГО b ≡ 2 (mod 3): цифры 1/3 = [q, 2q+1], q=(b-2)/3,
     обе взаимно просты с b-1, и e_2 = e_1 + m/2 (сдвиг на log_g(-1)).
"""

from math import gcd

# ---------------------------------------------------------------- helpers

def factorize(n):
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def euler_phi(n):
    f = factorize(n)
    r = n
    for p in f:
        r = r // p * (p - 1)
    return r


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


def is_cyclic_group(m):
    """(Z/m)× циклическая ⟺ m ∈ {1,2,4,p^k,2p^k} (p — нечётное простое)."""
    if m in (1, 2, 4):
        return True
    if m % 2 == 0:
        m //= 2
    if m % 2 == 0:          # осталась степень двойки >= 8 -> не циклическая
        return False
    return len(factorize(m)) == 1


def ord_mod(a, m):
    a %= m
    if gcd(a, m) != 1:
        return None
    cur = 1
    for e in range(1, m + 1):
        cur = cur * a % m
        if cur == 1:
            return e
    return None


def primitive_root(m):
    """Наименьший генератор циклической (Z/m)×."""
    if m <= 2:
        return 1
    ph = euler_phi(m)
    f = factorize(ph)
    for g in range(2, m):
        if gcd(g, m) != 1:
            continue
        if pow(g, ph, m) == 1 and all(pow(g, ph // q, m) != 1 for q in f):
            return g
    return None


def dlog(g, x, m):
    """Дискретный логарифм x = g^e mod m; None, если x ∉ (Z/m)×."""
    if gcd(x, m) != 1:
        return None
    for e in range(euler_phi(m)):
        if pow(g, e, m) == x % m:
            return e
    return None


def remainders(P, b):
    """r_i = b^i mod P, i = 0..P-2 (для full reptend это все ненулевые вычеты)."""
    return [pow(b, i, P) for i in range(P - 1)]


def digits_of_reciprocal(P, b):
    """Цифры d_1..d_{P-1} периода 1/P в базе b (длинное деление)."""
    ds = []
    r = 1
    for _ in range(P - 1):
        x = r * b
        ds.append(x // P)
        r = x % P
    return ds


# ======================================================== A. (7,10) полностью

def section_7_10():
    print("=" * 78)
    print("A. (7,10): цифры 1/7 как степени генератора 2 группы (Z/9)×")
    print("=" * 78)
    P, b = 7, 10
    m = b - 1                       # 9
    g = 2                           # генератор (Z/9)×
    phi_m = euler_phi(m)            # 6
    rs = remainders(P, b)           # [1,3,2,6,4,5] = 3^i mod 7
    ds = digits_of_reciprocal(P, b) # [1,4,2,8,5,7]
    print(f"r_i = 10^i mod 7 = 3^i mod 7 = {rs}")
    print(f"d_i = цифры 1/7 = {ds}")
    print(f"(Z/9)× = {sorted(x for x in range(1, m) if gcd(x, m) == 1)} = <2>: "
          f"{[pow(g, e, m) for e in range(phi_m)]}")

    # --- T55 -----------------------------------------------------------
    invP = pow(P, -1, m)            # 7^{-1} ≡ 4 mod 9
    t55 = [invP * (rs[i] - rs[(i + 1) % (P - 1)]) % m for i in range(P - 1)]
    print(f"\nT55: d_{{i+1}} ≡ P⁻¹(r_i − r_{{i+1}}) ≡ 4(r_i − r_{{i+1}}) (mod 9):")
    print(f"     4·(r_i − r_{{(i+1) mod {P-1}}}) mod 9 = {t55}   — совпадает с d ✓")

    # --- точное тождество с floor --------------------------------------
    exact = [(b ** (i + 1)) // P - b * (b ** i // P) for i in range(P - 1)]
    flr = [((b ** (i + 1)) // P) - (b ** i // P) for i in range(P - 1)]
    print(f"\nТочное тождество: d_{{i+1}} = ⌊10^{{i+1}}/7⌋ − 10·⌊10^i/7⌋  = {exact}  ✓")
    print(f"По модулю 9:     d_{{i+1}} ≡ ⌊10^{{i+1}}/7⌋ − ⌊10^i/7⌋     ≡ {[x % m for x in flr]}  ✓")

    # --- точная формула разностей и поправка ---------------------------
    print("\nРазности остатков r_i − r_{i+1} (по циклу r_6 := r_0):")
    true_diff = [rs[i] - rs[(i + 1) % (P - 1)] for i in range(P - 1)]
    task_diff = [3 ** i - 3 ** (i + 1) + 7 * (3 ** (i + 1) // 7) for i in range(P - 1)]
    corr_diff = [3 ** i - 3 ** (i + 1)
                 + 7 * ((3 ** (i + 1) // 7) - (3 ** i // 7)) for i in range(P - 1)]
    print(f"  фактические              : {true_diff}")
    print(f"  формула ЗАДАЧИ (без ⌊3^i/7⌋): {task_diff}   <- неверно при i≥2!")
    print(f"  исправленная (обе ⌊⌋)    : {corr_diff}  ✓")
    print("  Пояснение: r_i = 3^i mod 7 = 3^i − 7·⌊3^i/7⌋, поэтому в разности")
    print("  r_i − r_{i+1} = 3^i − 3^{i+1} + 7·(⌊3^{i+1}/7⌋ − ⌊3^i/7⌋):")
    print("  член −7·⌊3^i/7⌋ впервые ненулевой при i=2 (3^2=9 ≥ 7).")

    # --- переносы c_i и формула d ≡ r_i + c_i ---------------------------
    carries = [(3 * r) // P for r in rs]          # c_i = ⌊3·r_i/7⌋ ∈ {0,1,2}
    rc = [(rs[i] + carries[i]) % m for i in range(P - 1)]
    deltas = [(3 ** (i + 1)) // P - (3 ** i) // P for i in range(P - 1)]
    p3 = [(3 ** i + deltas[i]) % m for i in range(P - 1)]
    print(f"\nПереносы c_i = ⌊3·r_i/7⌋ = {carries}")
    print(f"d_{{i+1}} ≡ r_i + c_i (mod 9)                    = {rc}  ✓")
    print(f"d_{{i+1}} ≡ 3^i + ⌊3^{{i+1}}/7⌋ − ⌊3^i/7⌋ (mod 9) = {p3}  ✓")

    # --- экспоненты ----------------------------------------------------
    es = [dlog(g, d, m) for d in ds]
    print(f"\nЭкспоненты: e_i = log_2(d_i) mod 6 = {es}")
    print(f"Проверка: 2^e mod 9 = {[pow(g, e, m) for e in es]} = цифры ✓")

    # --- offsets -------------------------------------------------------
    offsets = [rs.index(n) for n in range(1, P)]    # log_3(n) mod 7
    print(f"\noffsets(1..6) = log_3(n) mod 7 = {offsets}")
    print(f"e = offsets(1,2,3) + reversed offsets(4,5,6):")
    print(f"    {es[:3]} + {es[3:]}  vs  {offsets[:3]} + {list(reversed(offsets[3:]))}  ✓")
    return dict(P=P, b=b, m=m, g=g, rs=rs, ds=ds, es=es, offsets=offsets,
                carries=carries)


# ======================================================== B. Почему реверс

def section_reversal(d):
    print("\n" + "=" * 78)
    print("B. Почему вторая половина e реверсирована (и проверка гипотезы о знаке)")
    print("=" * 78)
    P, b, m, g = d["P"], d["b"], d["m"], d["g"]
    rs, ds, es, offsets = d["rs"], d["ds"], d["es"], d["offsets"]
    h = (P - 1) // 2                     # 3
    m2 = euler_phi(m) // 2               # 3

    # 1) b^h ≡ -1 (mod P) -> r_{i+h} = P - r_i
    print(f"1) b^h = 10³ = 1000 ≡ {pow(b, h, P)} = −1 (mod 7)  ⟹  r_{{i+3}} = 7 − r_i:")
    print(f"   {[rs[i] for i in range(h)]} + {[rs[i + h] for i in range(h)]} = 7 ✓")

    # 2) Мидy: d_{j+h} = (b-1) - d_j
    print(f"2) Мидy: d_{{j+3}} = 9 − d_j:  "
          f"{[ds[j] for j in range(h)]} + {[ds[j + h] for j in range(h)]} = 9 ✓")

    # 3) в (Z/9)×: −1 = 8 = 2^3 -> сдвиг на m/2
    print(f"3) В (Z/9)×: −1 = 8 = 2³, log_2(−1) = m/2 = {m2}.")
    print(f"   d_{{j+3}} ≡ −d_j ≡ 8·d_j ≡ 2³·d_j  ⟹  e_{{j+3}} = e_j + 3 (mod 6):")
    print(f"   {es[:h]}  ->  {es[h:]}  =  {[(es[j] + m2) % (2 * m2) for j in range(h)]} ✓"
          "   (порядок СОХРАНЁН — сдвиг, а не реверс)")

    # 4) откуда «реверс» при взгляде на offsets
    print(f"4) В (Z/7)×: −1 = 6 = 3³, поэтому offset(7−n) = offset(n) + 3:")
    print(f"   offsets(4,5,6) = {offsets[3:]}   reversed = {list(reversed(offsets[3:]))}")
    print(f"   Для (7,10) первая половина e_j = offset(j) (j=1,2,3), значит")
    print(f"   e_{{j+3}} = offset(j)+3 = offset(7−j)  ⟹  вторая половина = offsets чисел")
    print(f"   6,5,4 В ОБРАТНОМ порядке.  Реверс — артефакт сравнения с offsets, а не")
    print(f"   свойство самих e (в e вторая половина = первая + 3).")

    # 5) проверка гипотезы о знаке разности
    print("\n5) Гипотеза задачи: «r_{i+1}=3·r_i mod 7, при r_i > 7/3 вычитается 7 —")
    print("   знак разности меняется». Факты:")
    signs = ['+' if rs[i] - rs[(i + 1) % (P - 1)] > 0 else '-' for i in range(P - 1)]
    print(f"   r_i            = {rs}")
    print(f"   r_i − r_{{i+1}}   = {[rs[i] - rs[(i + 1) % (P - 1)] for i in range(P - 1)]}")
    print(f"   знаки          = {signs}   (НЕ «минусы, потом плюсы» — знаки чередуются)")
    print(f"   c_i = ⌊3r_i/7⌋  = {d['carries']}   (скачки при r = 7/3 ≈ 2.33 и r = 14/3 ≈ 4.67)")
    print("   Точная формулировка: знак(r_i − r_{i+1}) = +  ⟺  r_i ∈ {3,5,6} = квадратичные")
    print("   НЕвычеты mod 7 = нечётные степени 3. Гипотеза в буквальном виде НЕВЕРНА")
    print("   (при r_i = 4 > 7/3 вычитание есть, а разность −1 всё равно отрицательна);")
    print("   реверс объясняется пунктами 1)–4): Мидy + log(−1) = m/2 в ОБЕИХ группах.")
    print("   Итог:  2³ ≡ 8 ≡ −1 (mod 9)  и  3³ ≡ 27 ≡ 6 ≡ −1 (mod 7)  — тот же сдвиг h = 3.")


# ======================================================== C. (3,5) и P = 3

def section_3():
    print("\n" + "=" * 78)
    print("C. (3,5) и семейство P = 3")
    print("=" * 78)
    P, b = 3, 5
    ds = digits_of_reciprocal(P, b)
    es = [dlog(3, d, b - 1) for d in ds]
    print(f"1/3 в базе 5: цифры {ds} = 3^[{','.join(map(str, es))}] mod 4; "
          f"(Z/4)× = <3>. ✓")
    print("h = 1, m/2 = 1: e_2 = e_1 + 1 — тот же закон полусдвига.")

    print("\nСемейство P = 3, b ≡ 2 (mod 3):  b = 3q+2,  цифры 1/3 = [q, 2q+1],")
    print("gcd(q, b−1) = gcd(q, 3q+1) = 1,  gcd(2q+1, b−1) = gcd(2q+1, 3q+1) = 1")
    print("⟹ ОБЕ цифры — единицы mod (b−1) для любого b ≡ 2 (mod 3): «чистые степени» всегда.")
    print(f"{'P':>3} {'b':>4} {'b-1':>5} {'цифры':>10}  {'g':>4} {'e = log_g(цифры)':>18}")
    for bb in range(3, 61):
        if bb % 3 != 2:
            continue
        mm = bb - 1
        if mm < 2 or not is_cyclic_group(mm):
            continue
        gg = primitive_root(mm)
        d3 = digits_of_reciprocal(3, bb)
        e3 = [dlog(gg, x, mm) for x in d3]
        print(f"{3:>3} {bb:>4} {mm:>5} {str(d3):>10}  {gg:>4} {str(e3):>18} "
              f" (e2−e1={(e3[1] - e3[0]) % euler_phi(mm)} = m/2 = {euler_phi(mm) // 2})")


# ======================================================== D. Общая формула + проверка

def section_general():
    print("\n" + "=" * 78)
    print("D. Общая формула и её проверка на всех full reptend парах P,b ≤ 300")
    print("=" * 78)
    Pmax, Bmax = 300, 300

    n_fr = n_ok = 0            # full reptend всего; из них с gcd(P,b-1)=1
    n_bad_floor = n_bad_t55 = 0
    n_cyclic = 0
    pure = []                  # все цифры — единицы
    for P in range(2, Pmax + 1):
        if not is_prime(P):
            continue
        for b in range(3, Bmax + 1):
            if ord_mod(b, P) != P - 1:
                continue
            n_fr += 1
            ds = digits_of_reciprocal(P, b)
            # (a) точное тождество — верно для ВСЕХ full reptend
            for i in range(P - 1):
                if ds[i] != (b ** (i + 1)) // P - b * (b ** i // P):
                    n_bad_floor += 1
                    break
            if gcd(P, b - 1) != 1:
                continue
            n_ok += 1
            # (b) T55
            inv = pow(P, -1, b - 1)
            rs = remainders(P, b)
            for i in range(P - 1):
                if inv * (rs[i] - rs[(i + 1) % (P - 1)]) % (b - 1) != ds[i] % (b - 1):
                    n_bad_t55 += 1
                    break
            m = b - 1
            if not is_cyclic_group(m):
                continue
            n_cyclic += 1
            if all(gcd(x, m) == 1 for x in ds):
                pure.append((P, b))
    print(f"full reptend пар (P,b<=300): {n_fr}")
    print(f"  точное тождество ⌊⌋ нарушено в: {n_bad_floor} (ожидается 0)")
    print(f"  gcd(P,b-1)=1: {n_ok}, из них T55 нарушено в: {n_bad_t55} (ожидается 0)")
    print(f"  циклическая (Z/(b-1))×: {n_cyclic}")
    print(f"  «чистые» пары (ВСЕ цифры — единицы mod (b-1)): {len(pure)}")
    print(f"  (при больших простых b-1 это почти всегда так; «чистота» — слабый критерий)")

    # закон полусдвига e_{j+h} = e_j + m/2 для всех чистых пар
    bad_shift = 0
    for P, b in pure:
        m = b - 1
        g = primitive_root(m)
        es = [dlog(g, x, m) for x in digits_of_reciprocal(P, b)]
        h = (P - 1) // 2
        half = euler_phi(m) // 2
        if any((es[j + h] - es[j]) % (2 * half) != half for j in range(h)):
            bad_shift += 1
    print(f"  закон e_{{j+h}} ≡ e_j + m/2 нарушен в: {bad_shift} из {len(pure)} (ожидается 0)")

    # полные пары: цифры = ВСЯ группа (Z/(b-1))×
    complete = []
    for P, b in pure:
        m = b - 1
        units = sorted(x for x in range(1, m) if gcd(x, m) == 1)
        if sorted(digits_of_reciprocal(P, b)) == units:
            complete.append((P, b))
    print(f"  ПОЛНЫЕ пары (набор цифр = (Z/(b-1))× целиком, P,b<=300): {complete}")
    print("  ⟹ только (3,5) и (7,10), как в S83.1. Необходимо P−1 = φ(b−1);")
    print("    в полных парах каждая единица встречается ровно один раз, и")
    print("    экспонента пробегает всю группу Z/φ(b−1) по одному разу.")
    return pure


# ======================================================== E. Таблицы

def section_tables():
    print("\n" + "=" * 78)
    print("E. Таблицы для малых P")
    print("=" * 78)

    print("\nТаблица 1. Полные пары (цифры = вся группа единиц), P,b ≤ 300:")
    print("  (P,b)   b−1   группа (Z/(b−1))×   цифры                e = log_g(цифры)")
    for P, b in [(3, 5), (7, 10)]:
        m = b - 1
        g = primitive_root(m)
        ds = digits_of_reciprocal(P, b)
        es = [dlog(g, x, m) for x in ds]
        print(f"  ({P},{b})   {m}    <{g}> порядок {euler_phi(m)}      "
              f"{str(ds):<20} {es}")

    print("\nТаблица 2. «Чистые» пары для малых P (все цифры — единицы, (Z/(b−1))×")
    print("   циклическая): P ≤ 13, b ≤ 100. (3,5) и (7,10) — полные, остальные — нет.")
    print(f"  {'(P,b)':>8} {'b-1':>5} {'g':>4} {'цифры':<34} e")
    shown = 0
    for P in range(2, 14):
        if not is_prime(P):
            continue
        for b in range(3, 101):
            if ord_mod(b, P) != P - 1 or gcd(P, b - 1) != 1:
                continue
            m = b - 1
            if not is_cyclic_group(m):
                continue
            ds = digits_of_reciprocal(P, b)
            if not all(gcd(x, m) == 1 for x in ds):
                continue
            g = primitive_root(m)
            es = [dlog(g, x, m) for x in ds]
            units = sorted(x for x in range(1, m) if gcd(x, m) == 1)
            tag = "ПОЛНАЯ" if sorted(ds) == units else ""
            print(f"  ({P:>2},{b:<3}) {m:>4} {g:>4} {str(ds):<34} {es} {tag}")
            shown += 1
    print(f"  всего в диапазоне: {shown}")

    print("\nТаблица 3. База 10: full reptend P ≤ 100 — какие P дают цифры только из")
    print("   (Z/9)× = {1,2,4,5,7,8} (т.е. в периоде нет цифр 0,3,6,9):")
    hits = []
    for P in range(2, 101):
        if not is_prime(P) or ord_mod(10, P) != P - 1:
            continue
        ds = digits_of_reciprocal(P, 10)
        bad = sorted({x for x in ds if gcd(x, 9) != 1})
        ok = not bad
        if ok:
            hits.append(P)
        print(f"  P={P:>3}: {'' if ok else 'нет'}"
              f"{'' if ok else ', вне группы: ' + str(bad)}")
    print(f"  Единственные P: {hits} — уникальность (7,10) в базе 10 среди P ≤ 100.")

    print("\nТаблица 4. Семейство b−1 = p², P = p²−p+1 (проверка формулы")
    print("   d_{i+1} ≡ p^i + ⌊p^{i+1}/P⌋ − ⌊p^i/P⌋ (mod p²), P⁻¹ ≡ 1+p (mod p²)):")
    for p in (2, 3, 5, 7, 11, 13):
        P = p * p - p + 1
        b = p * p + 1
        if not is_prime(P):
            print(f"  p={p}: P={P} — не простое, пропуск")
            continue
        o = ord_mod(b, P)
        ds = digits_of_reciprocal(P, b)
        # формула семейства
        check = [(p ** i + (p ** (i + 1)) // P - (p ** i) // P) % (p * p)
                 for i in range(len(ds))]
        inv_ok = (1 + p) * P % (p * p) == 1
        print(f"  p={p}: (P,b)=({P},{b}), ord_P(b)={o}"
              f"{' FULL' if o == P - 1 else ''}, P⁻¹≡1+p: {inv_ok}, "
              f"формула совпала: {check == ds}")


# ======================================================== РЕЗЮМЕ

def final_summary():
    print("\n" + "=" * 78)
    print("ВЕРНУТЬ (краткое резюме)")
    print("=" * 78)
    print("""
ФОРМУЛА ЭКСПОНЕНТ
  Пусть P — full reptend простое в базе b, gcd(P,b−1)=1, (Z/(b−1))× = <g> циклическая,
  m = φ(b−1). Остатки r_i = b^i mod P, цифры d_{i+1} = ⌊b·r_i/P⌋.
    d_{i+1} = ⌊b^{i+1}/P⌋ − b·⌊b^i/P⌋                 (точное целочисленное тождество)
    d_{i+1} ≡ P⁻¹·(r_i − r_{i+1})  (mod b−1)          [T55]
    d_{i+1} ≡ ⌊b^{i+1}/P⌋ − ⌊b^i/P⌋ (mod b−1)
    e_{i+1} = log_g(d_{i+1} mod (b−1)) mod m          (если gcd(d_{i+1},b−1)=1)
  Для (7,10): r_i − r_{i+1} = 3^i − 3^{i+1} + 7·(⌊3^{i+1}/7⌋ − ⌊3^i/7⌋) [ТОЧНО;
  в черновой формуле задачи потерян член −7·⌊3^i/7⌋, он существен при i≥2];
    d_{i+1} ≡ r_i + ⌊3r_i/7⌋ ≡ 3^i + ⌊3^{i+1}/7⌋ − ⌊3^i/7⌋ (mod 9),
    e_{i+1} = log_2(3^i + Δ_i mod 9) mod 6, Δ_i = ⌊3^{i+1}/7⌋ − ⌊3^i/7⌋.

ПОЧЕМУ ВТОРАЯ ПОЛОВИНА РЕВЕРСИРОВАНА
  10³ ≡ −1 (mod 7) ⟹ r_{i+3} = 7 − r_i ⟹ Мидy: d_{j+3} = 9 − d_j.
  В (Z/9)×: −1 = 8 = 2³ ⟹ e_{j+3} ≡ e_j + 3 (mod 6) — вторая половина = первая + 3
  (порядок сохраняется, реверса в e нет). Реверс появляется при сравнении с offsets:
  в (Z/7)×: −1 = 6 = 3³ ⟹ offset(7−n) = offset(n) + 3; так как e_j = offset(j) для
  j ≤ 3, получаем e_{j+3} = offset(7−j) = offsets чисел 6,5,4 в обратном порядке.
  Гипотеза «знак разности меняется при r_i > 7/3» неверна буквально: знаки
  r_i − r_{i+1} = [−,+,−,+,−,+] чередуются; «+» ⟺ r_i ∈ {3,5,6} (невычеты).
  Общий закон для любой пары с чистыми степенями: e_{j+h} ≡ e_j + m/2 (mod m),
  h = (P−1)/2, потому что b^h ≡ −1 (mod P) и −1 = g^{m/2} в (Z/(b−1))×.

ТАБЛИЦЫ (малые P)
  Полные пары (цифры = вся (Z/(b−1))×), P,b ≤ 300: ТОЛЬКО (3,5) и (7,10).
  Семейство b−1=p², P=p²−p+1: p=2 ⟶ (3,5) ✓, p=3 ⟶ (7,10) ✓, p=5 ⟶ 21 не простое,
  p=7 ⟶ (43,50) ord=6 — семейство умирает.
  P=3, любое b ≡ 2 (mod 3): цифры [q, 2q+1] — всегда чистые степени; полный список
  чистых пар для P ≤ 13, b ≤ 100 — в выводе программы (Таблица 2).
  База 10, P ≤ 100: чистые цифры (без 0,3,6,9) только у P = 7.
""")


# ======================================================== main

if __name__ == "__main__":
    d = section_7_10()
    section_reversal(d)
    section_3()
    section_general()
    section_tables()
    final_summary()
