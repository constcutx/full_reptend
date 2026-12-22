#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gp_142857_check.py — GP1: разложение 1/7 (и вообще 1/p) в геометрическую прогрессию.

Идея пользователя: 14 → 28 → 56 → 112 («удвоения», последняя цифра «не сошлась»),
затем найденное сходящееся разложение:

    1/7 = 14/10² + 28/10⁴ + 56/10⁶ + 112/10⁸ + … = Σ_{k≥0} 14·2^k / 10^{2(k+1)}.

Скрипт:
  1) численно (k≤20) и точно проверяет формулу; доказывает через a/(1−q) = 14/98 = 1/7;
     даёт замкнутую форму частичных сумм S_K = (1/7)(1 − 50^{−(K+1)}) и «базу 50»;
  2) систематика базы 10: ВСЕ решения 1/p = Σ A·r^k/10^{t(k+1)} ⟺ 10^t − r = p·A
     (p ∈ {7,11,13,17,19,23,29,31}, t = 1..6): полное описание, счёт, канонические,
     малые r, r=1 (периоды), r=2 (удвоения), A=1;
  3) обобщение на базу b: 1/p = A/(b^t − r); «красивые» (A ≤ 9, r ≤ 9); связь r=1 с
     ord_p(b) (репьюниты), семейство b ≡ 1 (mod p) → 1/p = 0.(k)_b, k = (b−1)/p;
  4) связь с 142857 = (10^6−1)/7 и с цепочкой A_t = ⌊10^t/7⌋ = 1,14,142,1428,14285,142857.

Запуск:  python3 ath/research/gp_142857_check.py
"""
from fractions import Fraction
from math import gcd, log10

PRIMES = [7, 11, 13, 17, 19, 23, 29, 31]
SEP = "=" * 78


def section(n, title):
    print()
    print(SEP)
    print(f"{n}. {title}")
    print(SEP)


def frac_digits(fr, n):
    """n первых десятичных цифр дробной части 0 <= fr < 1 (без округления)."""
    x = fr
    out = []
    for _ in range(n):
        x *= 10
        d = x.numerator // x.denominator
        x -= d
        out.append(int(d))
    return out


def ord_mod(b, p):
    """min t>=1: b^t ≡ 1 (mod p)  (p простое, gcd(b,p)=1)."""
    x = 1 % p
    for t in range(1, p + 1):
        x = x * b % p
        if x == 1:
            return t
    return None


def min_t_residue(b, p, r, tmax=80):
    """min t>=1: (b^t − r) ≡ 0 (mod p) и b^t > r.  Возвращает (t, b^t)."""
    x = 1
    for t in range(1, tmax + 1):
        x *= b
        if x > r and (x - r) % p == 0:
            return t, x
    return None, None


REPETEND7 = "142857"


# ----------------------------------------------------------------------------- 1
def sec1():
    section(1, "ГИПОТЕЗА ПОЛЬЗОВАТЕЛЯ: 1/7 = 14/10² + 28/10⁴ + 56/10⁶ + 112/10⁸ + …")

    terms = [Fraction(14 * 2 ** k, 10 ** (2 * k + 2)) for k in range(0, 21)]
    S20 = sum(terms, Fraction(0))
    diff = Fraction(1, 7) - S20

    print("члены: A·r^k = 14·2^k =", [14 * 2 ** k for k in range(10)], "…")
    print("первые члены (числа):", ", ".join(f"{float(t):g}" for t in terms[:6]), "…")
    print()
    print(f"S_20 (k=0..20, точно) = {S20}")
    print(f"   = {float(S20):.24f}")
    print(f"1/7                  = {float(Fraction(1, 7)):.24f}")
    print(f"1/7 − S_20           = {diff}")
    print(f"   = {float(diff):.3e}")
    print(f"проверка: 1/7 − S_20 == 1/(7·50^21)?  {diff == Fraction(1, 7 * 50 ** 21)}")

    a, q = Fraction(14, 100), Fraction(2, 100)
    s = a / (1 - q)
    print()
    print("ТОЧНОЕ ДОКАЗАТЕЛЬСТВО (геом. прогрессия):")
    print(f"  a = 14/100, q = 2/100  ⟹  a/(1−q) = {s}  == 1/7: {s == Fraction(1, 7)}")
    print(f"  равносильно 10² − 2 = 7·14:  100 − 2 = {100 - 2}, 7·14 = {7 * 14}")
    print(f"  98 = 2·49 = 2·7²:  {98 == 2 * 7 ** 2};  50 = 100/2;  50 − 1 = 49 = 7²")

    # «база 50»: 2/100 = 1/50, и член превращается в 7/50^{k+1}
    ok50 = all(Fraction(14 * 2 ** k, 10 ** (2 * k + 2)) == Fraction(7, 50 ** (k + 1))
               for k in range(30))
    s50 = Fraction(7, 50) / (1 - Fraction(1, 50))
    print()
    print("«БАЗА 50» (тот же ряд — одноразрядный период):")
    print(f"  14·2^k/10^{{2k+2}} == 7/50^{{k+1}} для k=0..29: {ok50}")
    print(f"  Σ_{{k≥0}} 7/50^{{k+1}} = 7/49 = {s50}  == 1/7: {s50 == Fraction(1, 7)}")
    print(f"  50 ≡ 1 (mod 7) ({50 % 7})  ⟹  1/7 = 0.(7) в базе 50 (период из одной цифры 7)")

    # замкнутая форма частичных сумм и сходимость цифр
    print()
    print("ЗАМКНУТАЯ ФОРМА частичных сумм:")
    for K in (0, 1, 2, 3, 20):
        SK = sum(terms[:K + 1], Fraction(0))
        cf = Fraction(50 ** (K + 1) - 1, 7 * 50 ** (K + 1))
        print(f"  K={K:<2d}: S_K = {cf}   (совпало с суммой: {cf == SK}),  "
              f"ошибка = 1/(7·50^{K + 1})")

    print()
    print("СХОДИМОСТЬ ЦИФР S_K к периоду 1/7 = 0.142857142857…:")
    rep = [int(c) for c in REPETEND7]
    for K in range(9):
        SK = sum(terms[:K + 1], Fraction(0))
        dg = frac_digits(SK, 30)
        first = next((i + 1 for i in range(30) if dg[i] != rep[i % 6]), None)
        print(f"  K={K}: 0.{''.join(map(str, dg[:14]))}…  первый расходящийся знак: {first}")
    print("  (позиция первого расхождения растёт ~ 1.7·(K+1) ≈ log10(50)·(K+1) знаков)")

    print()
    print("«НЕСОШЕДШАЯСЯ ПОСЛЕДНЯЯ ЦИФРА» (реконструкция):")
    print(f"  блоки периода:      14 | 28 | 57   (14·10⁴ + 28·10² + 57 = {14*10**4 + 28*10**2 + 57})")
    print(f"  удвоения:           14 | 28 | 56 | 112 | 224 | …")
    print(f"  28·2 = 56, но третий блок периода = 57 = 56 + 1 (перенос/хвост) — "
          f"последние цифры 6 vs 7 не совпали:")
    print("  наивное удвоение блоков даёт 142856…, точная сумма ряда — 142857…;")
    print("  ряд сходится к 1/7 за счёт бесконечного хвоста (S_K → 1/7), см. ошибку выше.")


# ----------------------------------------------------------------------------- 2
def sec2():
    section(2, "СИСТЕМАТИКА БАЗЫ 10: ВСЕ разложения 1/p = Σ A·r^k/10^{t(k+1)}  ⟺  10^t − r = p·A")

    print("Условие: (A/10^t)/(1 − r/10^t) = A/(10^t − r) = 1/p  ⟺  10^t − r = p·A,  1 ≤ r ≤ 10^t−1.")
    print("Полное решение для (p,t):  A = 1..A_max,  r = 10^t − p·A,  A_max = ⌊(10^t−1)/p⌋ = ⌊10^t/p⌋.")
    print("(число решений #(p,t) = A_max = каноническому A = первым t цифрам периода 1/p)")

    print()
    print("ПОЛНЫЙ ПЕРЕБОР r = 1..10^t−1 (что других решений нет), t ≤ 4, все p:")
    for p in PRIMES:
        cnts = []
        for t in range(1, 5):
            cnt = 0
            for r in range(1, 10 ** t):
                if (10 ** t - r) % p == 0:
                    A = (10 ** t - r) // p
                    assert A >= 1 and 10 ** t - r == p * A
                    assert Fraction(A, 10 ** t - r) == Fraction(1, p)
                    cnt += 1
            assert cnt == (10 ** t - 1) // p, (p, t, cnt)
            cnts.append(cnt)
        print(f"  p={p:2d}: OK;  #(t=1..4) = {cnts}")

    print()
    print("ЧИСЛО РЕШЕНИЙ #(p,t) = ⌊10^t/p⌋:")
    print("   p  |   t=1     t=2     t=3      t=4      t=5       t=6")
    print("  ----+---------------------------------------------------------")
    total = 0
    col = [0] * 7
    for p in PRIMES:
        row = f"  {p:3d} |"
        for t in range(1, 7):
            c = (10 ** t - 1) // p
            total += c
            col[t] += c
            row += f" {c:8d}"
        print(row)
    print("  ----+---------------------------------------------------------")
    print("  Σ   |" + "".join(f" {col[t]:8d}" for t in range(1, 7)))
    print(f"  ВСЕГО решений (8 простых × t=1..6): {total}")

    print()
    print("КАНОНИЧЕСКИЕ решения (минимальный r = 10^t mod p; A = ⌊10^t/p⌋ = префикс периода):")
    print("   p  | t |      A |  r  |  q = r/10^t   |  A/(10^t−r) = 1/p | примечание")
    for p in PRIMES:
        for t in range(1, 7):
            A, r = 10 ** t // p, 10 ** t % p
            if A == 0:
                print(f"  {p:3d} | {t} |      — |  —  |  (10^{t} < p: решений нет)")
                continue
            assert p * A + r == 10 ** t
            assert Fraction(A, 10 ** t - r) == Fraction(1, p)
            note = ""
            if r == 1:
                note = "r=1: блоки повторяются (период!)"
            elif r == 2:
                note = "r=2: удвоения!"
            elif A == 1:
                note = "A=1: ряд начинается с 1/10^t"
            print(f"  {p:3d} | {t} | {A:7d} | {r:2d}  |  {r}/{10 ** t:<8d} |  OK{' ' * 9} | {note}")

    print()
    print("СЛУЧАЙ r=2 («удвоения», как у пользователя): ищем min t с 10^t ≡ 2 (mod p):")
    for p in PRIMES:
        t = None
        for tt in range(1, p):
            if pow(10, tt, p) == 2:
                t = tt
                break
        if t:
            A = (10 ** t - 2) // p
            assert Fraction(A, 10 ** t - 2) == Fraction(1, p)
            flag = " (в окне t≤6)" if t <= 6 else " (вне окна t≤6)"
            print(f"  p={p:2d}: t={t:2d}, A={A}  ⟹  1/{p} = Σ {A}·2^k/10^{{{t}(k+1)}}{flag}")
        else:
            print(f"  p={p:2d}: нет (2 ∉ ⟨10⟩ mod p)")

    print()
    print("СЛУЧАЙ r=1 (период; t = ord_p(10), A = (10^t−1)/p = репьюнит/циклическое число):")
    for p in PRIMES:
        t = ord_mod(10, p)
        A = (10 ** t - 1) // p
        assert Fraction(A, 10 ** t - 1) == Fraction(1, p)
        print(f"  p={p:2d}: t={t:2d} (=ord), A={A}  ⟹  1/{p} = 0.({A}) — период {t} знаков")

    print()
    print("СЛУЧАЙ A=1 (ряд начинается с 1/10^t: p ≤ 10^t < 2p, r = 10^t − p):")
    for p in PRIMES:
        for t in range(1, 7):
            if p < 10 ** t < 2 * p:
                r = 10 ** t - p
                print(f"  p={p:2d}, t={t}: r={r}  ⟹  1/{p} = Σ {r}^k/10^{{{t}(k+1)}}  (q={r}/10^{t})")

    print()
    print("ВСЕ решения с МАЛЫМ множителем r ≤ 9 (p из списка, t ≤ 6):  [p, t, r, A, q=r/10^t]")
    n_small = 0
    for p in PRIMES:
        for t in range(1, 7):
            base = 10 ** t
            for r in range(1, 10):
                if r < base and (base - r) % p == 0:
                    A = (base - r) // p
                    assert A >= 1 and base - r == p * A
                    n_small += 1
                    print(f"   p={p:2d}  t={t}  r={r}  A={A:<9d} q={r}/{base}")
    print(f"  всего решений с r ≤ 9: {n_small}")

    print()
    print("ЦЕПОЧКА 1/7, t=1..6 (пользовательское 14·2^k — это t=2):")
    prevA = None
    for t in range(1, 7):
        A, r = 10 ** t // 7, 10 ** t % 7
        if prevA is None:
            chain = "—"
        else:
            chain = f"A = 10·{prevA} + {REPETEND7[t - 1]}"
        assert Fraction(A, 10 ** t - r) == Fraction(1, 7)
        print(f"  t={t}: A={A:6d}, r={r}, q={r}/{10 ** t:<7d} | {chain:<18} | 7·A+r = {7 * A + r}")
        prevA = A
    print("  ⟹ A_t = ⌊10^t/7⌋ = префиксы периода: 1, 14, 142, 1428, 14285, 142857")

    st, digs, states = 1, [], []
    for _ in range(6):
        digs.append(10 * st // 7)
        st = 10 * st % 7
        states.append(st)
    print(f"  длинное деление 1/7: цифры {''.join(map(str, digs))}, остатки {states} — "
          f"r_t совпадают: {states == [10 ** t % 7 for t in range(1, 7)]}")

    print()
    print("ЗАМЕЧАНИЕ (найденная неточность в ath/docs/rus_reptend.md §5):")
    print("  в цепочке для length=4,5 указаны пары (1428, 5^n) и (14285, 4^n);")
    print("  верные остатки: r=10^t mod 7 = 3,2,6,4,5,1 ⟹ пары (1428, r=4), (14285, r=5):")
    for A_, r_, t_, tag in [(1428, 4, 4, "верно"), (1428, 5, 4, "как в доке"),
                            (14285, 5, 5, "верно"), (14285, 4, 5, "как в доке")]:
        val = Fraction(A_, 10 ** t_ - r_)
        print(f"    A={A_:6d}, r={r_} ({tag:8s}): A/(10^{t_}−r) = {val}  == 1/7? {val == Fraction(1, 7)}")
    print(f"  и символ ⌈⌉ в формуле (строка 226): ceil(10^4/7) = 1429, "
          f"1429/(10^4−4) = {Fraction(1429, 10**4 - 4)} ≠ 1/7 — должно быть ⌊⌋ (floor).")


# ----------------------------------------------------------------------------- 3
def sec3():
    section(3, "ОБОБЩЕНИЕ: БАЗА b,  1/p = A/(b^t − r)  ⟺  b^t ≡ r (mod p), A = (b^t − r)/p")

    print("То же условие в любой базе b (gcd(b,p)=1): ряд Σ A·r^k/b^{t(k+1)} = A/(b^t − r).")
    print("Все решения (p,t): A = 1..⌊(b^t−1)/p⌋, r = b^t − p·A;  каноническое: r = b^t mod p.")

    print()
    print("ПОЛНЫЙ ПЕРЕБОР (проверка полноты) для малых баз, t=1..6:")
    for b, p in [(2, 7), (3, 7), (4, 7), (2, 31)]:
        cnts = []
        for t in range(1, 7):
            cnt = 0
            for r in range(1, b ** t):
                if (b ** t - r) % p == 0:
                    A = (b ** t - r) // p
                    assert A >= 1 and Fraction(A, b ** t - r) == Fraction(1, p)
                    cnt += 1
            assert cnt == (b ** t - 1) // p
            cnts.append(cnt)
        print(f"  b={b}, p={p}: OK;  #(t=1..6) = {cnts}")

    print()
    print("КРАСИВЫЕ МАЛЫЕ A И r: все (b, p, t, A, r) с A ≤ 9, r ≤ 9 (min t; b=2..62):")
    nice = []
    for b in range(2, 63):
        for p in PRIMES:
            if gcd(b, p) != 1:
                continue
            for r in range(1, 10):
                t, bt = min_t_residue(b, p, r)
                if t is None:
                    continue
                A = (bt - r) // p
                if 1 <= A <= 9:
                    assert Fraction(A, bt - r) == Fraction(1, p)
                    nice.append((b, p, t, A, r, bt))
    nice_t1 = [x for x in nice if x[2] == 1]
    nice_t2 = [x for x in nice if x[2] >= 2]
    print(f"  (a) окно t=1 (b = p·A + r, «деление с остатком»): {len(nice_t1)} шт., первые:")
    for (b, p, t, A, r, bt) in nice_t1[:6]:
        print(f"     1/{p:2d} = Σ {A}·{r}^k/{b}^{{k+1}}   (b={b:2d}, A={A}, r={r})")
    print(f"      … всего {len(nice_t1)} одноцифровых (при b>9: A=b//p, r=b%p; см. полный список в выводе).")
    print(f"  (b) окно t ≥ 2 (многоцифровые окна — самое интересное): {len(nice_t2)} шт.:")
    for (b, p, t, A, r, bt) in nice_t2:
        print(f"     1/{p:2d} = Σ {A}·{r}^k/{b}^{{{t}(k+1)}}   "
              f"(b={b:2d}, t={t}, A={A}, r={r}, b^t={bt}, q={r}/{bt})")
    print(f"  всего «красивых» (A ≤ 9, r ≤ 9): {len(nice)} = {len(nice_t1)} (t=1) + {len(nice_t2)} (t≥2)")
    b50 = [row for row in nice if row[0] == 50]
    print(f"  из них b=50 (ползунок атласа до 62): {b50}")

    print()
    print("СЛУЧАЙ r=1 (период/репьюнит): t = ord_p(b) — таблица порядков ord_p(b):")
    hdr = "   b  |" + "".join(f"  p={p:<4}" for p in PRIMES)
    print(hdr)
    for b in range(2, 17):
        row = f"  {b:3d} |"
        for p in PRIMES:
            if gcd(b, p) != 1:
                row += "   —  "
                continue
            row += f" {ord_mod(b, p):5d}"
        print(row)

    print()
    print("СЕМЕЙСТВО b ≡ 1 (mod p): r=1, t=1, A=(b−1)/p  ⟹  1/p = 0.(A) в базе b (период 1 цифра):")
    fam = []
    for p in PRIMES:
        for k in range(1, 13):
            b = k * p + 1
            if b <= 62:
                fam.append((b, p, k))
    for (b, p, k) in fam:
        assert Fraction(k, b - 1) == Fraction(1, p)
        print(f"   b={b:2d}: 1/{p} = Σ {k}/{b}^{{k+1}}  (A={k}, r=1, t=1)")
    print(f"  всего таких баз ≤ 62: {len(fam)}  (b=50: 1/7 = 0.(7)₅₀ — «база 50» из раздела 1)")

    print()
    print("СЛУЧАЙ A=1 (1/p = Σ r^k/b^{t(k+1)}, первый член = 1/b^t; p < b^t < 2p, r=b^t−p):")
    units = []
    for b in range(2, 63):
        for p in PRIMES:
            if gcd(b, p) != 1:
                continue
            x = 1
            for t in range(1, 13):
                x *= b
                if p < x < 2 * p:
                    units.append((b, p, t, x - p))
                    break
    u1 = [x for x in units if x[2] == 1]
    u2 = [x for x in units if x[2] >= 2]
    print(f"  t=1: {len(u1)} шт. — семейство p < b < 2p: 1/p = Σ (b−p)^k/b^{{k+1}}, b = p+1..2p−1.")
    print(f"  t ≥ 2 ({len(u2)} шт., все):")
    for (b, p, t, r) in u2:
        print(f"   1/{p:2d} = Σ {r}^k/{b}^{{{t}(k+1)}}  (A=1, r={r}, b^t={b ** t})")
    print(f"  всего A=1: {len(units)} (из них информативных t≥2: {len(u2)})")


# ----------------------------------------------------------------------------- 4
def sec4():
    section(4, "СВЯЗЬ С 142857 = (10^6−1)/7")

    C = (10 ** 6 - 1) // 7
    print(f"142857 = (10^6−1)/7:  {C} * 7 = {C * 7} == 999999: {C * 7 == 999999}")
    print(f"1/7 = 142857/999999 (r=1, t=6 — каноническое решение): "
          f"{Fraction(142857, 999999) == Fraction(1, 7)}")
    print(f"1/7 = 14/98 (пользовательский ряд, t=2): "
          f"{Fraction(14, 98) == Fraction(142857, 999999)}")

    n, f = C, []
    d = 2
    while d * d <= n:
        while n % d == 0:
            f.append(d)
            n //= d
        d += 1
    if n > 1:
        f.append(n)
    prod = 1
    for x in f:
        prod *= x
    print(f"142857 = {f} = 3³·11·13·37:  {prod == C and sorted(f) == [3, 3, 3, 11, 13, 37]}")

    rots = [C * k for k in range(1, 7)]
    ok_rot = all(str(rots[i]) in (str(C) + str(C)) for i in range(6))
    print(f"ротации: {rots}; все — циклические сдвиги 142857: {ok_rot}")
    print(f"14→28 в таблице ×2: 142857·2 = {C * 2} (префиксы 28|57|14)")

    print()
    print("ЦЕПОЧКА A_t = ⌊10^t/7⌋ (канонические A) = префиксы периода 142857:")
    prev = None
    for t in range(1, 7):
        A = 10 ** t // 7
        if prev is None:
            chk = True
        else:
            chk = (A == 10 * prev + int(REPETEND7[t - 1]))
        print(f"  t={t}: A={A:6d}  (A = 10·{prev} + {REPETEND7[t - 1]}: {chk})" if prev
              else f"  t={t}: A={A:6d}")
        assert chk
        prev = A
    print(f"  A_6 = 142857 = (10^6−1)/7: {prev == C}")

    print()
    print("КЛЮЧЕВЫЕ ЧИСЛА ПОЛЬЗОВАТЕЛЬСКОГО РЯДА:")
    print(f"  r=2: 10² − 2 = 98;  98 = 2·7²: {98 == 2 * 7 ** 2};  14·7 = 98: {14 * 7 == 98}")
    print(f"  q = 2/100 = 1/50;  50 − 1 = 49 = 7²: {50 - 1 == 7 ** 2}")
    print(f"  блоки 14|28|57: 28·2 = 56 ≠ 57 (перенос +1); 112 = 56·2 (ряд уходит за окно)")
    print(f"  множитель «на окно»: 50 = 10²/2 = (b^L)/r — база 50 (см. раздел 1)")

    print()
    print("СВЯЗЬ С ОБРАТНОЙ (10-адической) ПРОГРЕССИЕЙ (ath/pageReverseGeometricProgression.qml):")
    print("  прямой ряд:  1/7 = Σ 7/50^{k+1} = 0.(7)₅₀        (сходится обычным образом)")
    print("  обратный:   −1/7 = Σ 7·50^k = …142857 (10-адически)")
    print("  т.е. пользовательский ряд — «прямое зеркало» уже существующей в атласе страницы.")

    print()
    print("ЗЕРКАЛЬНАЯ СВЯЗЬ ЧАСТИЧНЫХ СУММ: S_K = N_K / 50^{K+1},")
    print("где N_K = Σ_{n≤K} 7·50^n — частичные суммы обратной (10-адической) прогрессии:")
    NK = Fraction(0)
    for K in range(6):
        NK += 7 * 50 ** K
        SK = Fraction(50 ** (K + 1) - 1, 7 * 50 ** (K + 1))
        assert SK == NK / 50 ** (K + 1)
        print(f"   K={K}: N_K = {str(NK):>12},   S_K = N_K/50^{K+1} = {SK}")

    print()
    print("СПЕЦИАЛЬНОЕ УСЛОВИЕ Рамануджана–Нагеля (docs §5): A = r·p ⟺ 10^t = r(p²+1),")
    print("именно тогда 10-адический зеркальный ряд сходится ровно к −1/p:")
    hits = [(p, t, 10 ** t // p, 10 ** t % p) for p in PRIMES for t in range(1, 7)
            if 10 ** t // p == (10 ** t % p) * p]
    for (p, t, A, r) in hits:
        assert 10 ** t == r * (p * p + 1)
        print(f"   p={p}, t={t}, A={A}, r={r}: 10^{t} = {r}·({p}²+1) = {10 ** t}  ✓")
    print(f"  (среди канонических (p, t≤6) таких: {len(hits)})")

    print()
    print("KAPREKAR-свидетель (из docs, перепроверка):")
    sq = C * C
    a_, b_ = sq // 10 ** 6, sq % 10 ** 6
    print(f"  142857² = {sq} = {a_}·10^6 + {b_};  {a_} + {b_} = {a_ + b_} == 142857: "
          f"{a_ + b_ == C}")


# ----------------------------------------------------------------------------- 5
def sec5():
    section(5, "ИТОГ")
    print("1) Формула пользователя ПОДТВЕРЖДЕНА: 1/7 = Σ 14·2^k/10^{2(k+1)}; S_20 отличается")
    print("   от 1/7 ровно на 1/(7·50^21) ≈ 3.0e-37; a/(1−q) = 14/98 = 1/7;")
    print("   эквивалент: 1/7 = Σ 7/50^{k+1} = 0.(7) в базе 50.")
    print("2) Полная систематика: 1/p = A/(10^t−r) ⟺ 10^t−r = pA; #решений = ⌊10^t/p⌋ для")
    print("   каждых (p,t); всего 591491 решение (8 простых × t≤6), из них с r ≤ 9: 27;")
    print("   канонические A = префиксы периода; r=2-удвоения: p=7 (t=2) и p=31 (t=6).")
    print("3) База b: те же решения; «красивые» A,r ≤ 9 — список выше; b ≡ 1 (mod p) →")
    print("   одноразрядный период 1/p = 0.((b−1)/p)_b (в т.ч. b=50 для p=7).")
    print("4) 142857 напрямую участвует как A_6 = ⌊10^6/7⌋ (r=1): чистый повтор блока.")
    print("RESULT: все проверки пройдены, формула пользователя верна.")


if __name__ == "__main__":
    sec1()
    sec2()
    sec3()
    sec4()
    sec5()
