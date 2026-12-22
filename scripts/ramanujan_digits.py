#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RAM-C9-DEEP: c9(n) и 142857 — точные проверки.

Сопровождает отчёт ath/research/ramanujan_digits_bridge.md.
Запуск: python3 ath/research/ramanujan_digits.py
Зависимости: только stdlib (math, cmath, fractions).

Разделы:
  A. c9(n): Клюйвер / фон Штернек / сумма корней / закрытая форма.
     ВНИМАНИЕ: заявленная в задании формула 6[9|n]-3[3|n] ОПРОВЕРГАЕТСЯ.
  B. 1/7: период, ротации, интервальное доказательство отсутствия цифр 0,3,6,9,
     тождество d(r)=r+floor(3r/7), сумма цифр 27, C=142857 mod 9.
  C. Уникальность свойства «цифры периода кратны 3»: сканы простых < 10^4
     и всех n0 <= 3000 (gcd(n0,10)=1).
  D. Обобщения: базы 10/8/2 (p=7..19), скан баз b<=120, семейство T1
     (m=p^a, P=p^{a-1}(p-1)+1, b=p^a+1): (3,5), (7,10), (487,730).
  E. Сумма цифр периода = (b-1)S/p; чётное T: = (b-1)T/2; C mod (b-1);
     факторизация 142857 = 3^3*11*13*37; LTE: v3(10^T-1)=2+v3(T).
  F. Мост: sum_{d in D(1/7)} zeta_9^{n*d} = c9(n); DFT индикатора (Z/9)* = c9.
"""
from fractions import Fraction
import cmath
import math

PASS = 0
FAIL = 0


def chk(name, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"[PASS] {name}" + (f"  {{{detail}}}" if detail else ""))
    else:
        FAIL += 1
        print(f"[FAIL] {name}" + (f"  {{{detail}}}" if detail else ""))


# ---------------------------------------------------------------- утилиты

def sieve(N):
    isp = [True] * (N + 1)
    isp[0] = isp[1] = False
    i = 2
    while i * i <= N:
        if isp[i]:
            for j in range(i * i, N + 1, i):
                isp[j] = False
        i += 1
    return isp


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
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def phi(n):
    r = n
    for p in factorize(n):
        r = r // p * (p - 1)
    return r


def mobius(n):
    f = factorize(n)
    if any(e > 1 for e in f.values()):
        return 0
    return -1 if len(f) % 2 else 1


def divisors(n):
    ds = [1]
    for p, e in factorize(n).items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def ord_mod(a, n):
    """Порядок a по модулю n (gcd(a,n)=1)."""
    assert math.gcd(a, n) == 1
    t = phi(n)
    for p in factorize(t):
        while t % p == 0 and pow(a, t // p, n) == 1:
            t //= p
    return t


def v3(n):
    e = 0
    while n % 3 == 0:
        n //= 3
        e += 1
    return e


def period_digits(n, b):
    """Цифры периода 1/n в базе b, gcd(n,b)=1, n>1 (длинное деление)."""
    assert n > 1 and math.gcd(n, b) == 1
    r = 1
    ds = []
    while True:
        x = r * b
        ds.append(x // n)
        r = x % n
        if r == 1:
            return ds


def digit_set(n, b):
    return set(period_digits(n, b))


def units(m):
    return {u for u in range(1, m) if math.gcd(u, m) == 1}


# ================================================================ A

def section_A():
    print("=" * 78)
    print("A. c9(n): Клюйвер / фон Штернек / корни / закрытая форма")
    print("=" * 78)

    def c9_div(n):
        return sum(d * mobius(9 // d) for d in divisors(math.gcd(9, n)))

    def c9_sterneck(n):
        g = math.gcd(9, n)
        return mobius(9 // g) * phi(9) // phi(9 // g)

    def c9_roots(n):
        return sum(cmath.exp(2j * math.pi * a * n / 9)
                   for a in range(1, 10) if math.gcd(a, 9) == 1)

    def c9_correct(n):
        return 9 * (n % 9 == 0) - 3 * (n % 3 == 0)

    def c9_task(n):  # заявленная в задании формула — проверяем её!
        return 6 * (n % 9 == 0) - 3 * (n % 3 == 0)

    maxdev = max(abs(c9_roots(n) - c9_div(n)) for n in range(0, 100))
    same_sterneck = all(c9_div(n) == c9_sterneck(n) for n in range(0, 100))
    bad_correct = [n for n in range(0, 200) if c9_correct(n) != c9_div(n)]
    bad_task = [n for n in range(0, 200) if c9_task(n) != c9_div(n)]

    chk("A1: Клюйвер = фон Штернек = Σ корней (n=0..99)",
        same_sterneck and maxdev < 1e-9, f"max|Δ| = {maxdev:.2e}")
    chk("A2: закрытая форма c9(n) = 9[9|n] − 3[3|n] (n=0..199)",
        not bad_correct, f"расхождений {len(bad_correct)}")
    chk("A3: формула-задание 6[9|n] − 3[3|n] ОПРОВЕРГНУТА",
        len(bad_task) == 23,
        f"расхождений {len(bad_task)}/200 (все n≡0 mod 9); "
        f"n=0: {c9_task(0)} вместо {c9_div(0)}; n=9: {c9_task(9)} вместо {c9_div(9)}")
    chk("A4: нулевое множество c9 на [1,8] = (Z/9)*",
        [n for n in range(1, 9) if c9_div(n) == 0] == [1, 2, 4, 5, 7, 8])
    print("  n      :", " ".join(f"{n:3d}" for n in range(0, 19)))
    print("  c9(n)  :", " ".join(f"{c9_div(n):3d}" for n in range(0, 19)))
    print(f"  c9(0)={c9_div(0)}, c9(9)={c9_div(9)}, c9(27)={c9_div(27)} (φ(9)=6)")
    print(f"  формула-задание даёт: c9(0)={c9_task(0)}, c9(9)={c9_task(9)} — не 6")


# ================================================================ B

def section_B():
    print("\n" + "=" * 78)
    print("B. 1/7 = 0.(142857): цифры, интервалы, сумма")
    print("=" * 78)
    ds = period_digits(7, 10)
    rs = [pow(10, i, 7) for i in range(6)]
    print(f"  r_i = 10^i mod 7 = {rs}")
    print(f"  d_i = floor(10 r_i / 7) = {ds}")
    chk("B1: период 1/7 = [1,4,2,8,5,7]", ds == [1, 4, 2, 8, 5, 7])
    chk("B2: d_i = floor(10 r_i / 7)", all((10 * rs[i]) // 7 == ds[i] for i in range(6)))
    rot = [142857 * k for k in range(1, 7)]
    rots = {142857, 285714, 428571, 571428, 714285, 857142}
    chk("B3: k·142857 (k=1..6) — ровно ротации 142857", set(rot) == rots, f"{rot}")
    chk("B4: 7·142857 = 999999", 7 * 142857 == 999999)
    D7 = set(ds)
    U9 = units(9)
    chk("B5: D(1/7) = (Z/9)* как множества", D7 == U9, f"D={sorted(D7)}")
    chk("B6: сумма цифр = 27", sum(ds) == 27)
    chk("B7: 142857 = 9·15873, т.е. ≡ 0 (mod 9)", 142857 % 9 == 0)
    print("  Интервалы d(r) = t  <=>  7t/10 <= r < 7(t+1)/10:")
    for t in (0, 3, 6, 9):
        lo, hi = Fraction(7 * t, 10), Fraction(7 * (t + 1), 10)
        ints = [r for r in range(1, 7) if lo <= r < hi]
        chk(f"B8: цифры {t} нет: целых r в [{lo}, {hi}) нет", not ints,
            f"интервал [{lo},{hi}), целые r(1..6): {ints}")
    vals = [rs[i] + (3 * rs[i]) // 7 for i in range(6)]
    chk("B9: d(r_i) = r_i + floor(3·r_i/7) (по порядку i)", vals == ds, f"{vals}")
    chk("B10: d(r) mod 3 ∈ {1,2} (никогда 0)",
        all(v % 3 != 0 for v in ds), f"{[v % 3 for v in ds]}")
    chk("B11: все цифры 1..8 и различны", len(D7) == 6 and min(D7) >= 1 and max(D7) <= 8)


# ================================================================ C

def section_C():
    print("\n" + "=" * 78)
    print("C. Уникальность: цифры периода не кратны 3")
    print("=" * 78)
    isp = sieve(10000)
    found = []
    for p in range(2, 10000):
        if not isp[p] or p in (2, 5):
            continue
        if not (digit_set(p, 10) & {0, 3, 6, 9}):
            found.append(p)
    chk("C1: простые p<10^4 (p≠2,5): D∩{0,3,6,9}=∅ ТОЛЬКО у p=7",
        found == [7], f"найдено: {found}")

    good = []
    for n in range(2, 3001):
        if math.gcd(n, 10) != 1:
            continue
        if not (digit_set(n, 10) & {0, 3, 6, 9}):
            good.append(n)
    chk("C2: все n0<=3000, gcd(n0,10)=1: D∩{0,3,6,9}=∅ ровно у {7,9}",
        good == [7, 9], f"найдено: {good}")

    strong = [n for n in range(2, 3001)
              if math.gcd(n, 10) == 1 and digit_set(n, 10) == units(9)]
    chk("C3: D(1/n0) = (Z/9)* (как множества) ровно у n0=7",
        strong == [7], f"найдено: {strong}")

    print("  Свидетели для p>=11 (T, D, есть ли 0, есть ли 3):")
    for p in (11, 13, 17, 19, 23, 29, 31):
        ds = period_digits(p, 10)
        print(f"    p={p:2d}: T={len(ds):2d}, D={sorted(set(ds))}, "
              f"0∈D: {0 in ds}, 3∈D: {3 in ds}")
    # полнота носителя: FR-простые p>10 дают цифру 3 интервалом [0.3p,0.4p)
    fr = [p for p in range(11, 200) if isp[p] and ord_mod(10, p) == p - 1]
    all3 = all(3 in period_digits(p, 10) for p in fr)
    chk("C4: full reptend p<200 (p>=11): цифра 3 всегда есть",
        all3, f"FR p: {fr[:6]}... ({len(fr)} шт.)")


# ================================================================ D

def section_D():
    print("\n" + "=" * 78)
    print("D. Обобщения: базы 10 / 8 / 2; скан; семейство T1")
    print("=" * 78)
    U9 = units(9)
    print("  База 10:")
    eq10 = []
    for p in (3, 7, 11, 13, 17, 19, 23, 29, 31):
        ds = period_digits(p, 10)
        D = set(ds)
        if D == U9:
            eq10.append(p)
        print(f"    p={p:2d}: T={len(ds):2d}, D={sorted(D)}, "
              f"D==(Z/9)*: {D == U9}, D⊆(Z/9)*: {D <= U9}")
    chk("D1: база 10 (p=3..31): D=(Z/9)* только у p=7", eq10 == [7])
    print("  База 8:")
    u7 = units(7)
    for p in (7, 11, 13, 17, 19, 23):
        ds = period_digits(p, 8)
        D = set(ds)
        print(f"    p={p:2d}: T={len(ds):2d}, D={sorted(D)} (=весь алфавит: {D == set(range(8))}), "
              f"D∩(Z/7)*: {sorted(D & u7)}, D==(Z/7)*: {D == u7}")
    print("  База 2 (цифры только 0/1):")
    u3 = units(3)
    for p in (3, 7, 11, 13, 17, 19):
        ds = period_digits(p, 2)
        D = set(ds)
        print(f"    p={p:2d}: T={len(ds):2d}, D={sorted(D)}, D\\{{0}}⊆(Z/3)*: {D - {0} <= u3}")

    print("  Скан: b<=120, простые p<b, p∤b; равенство D=(Z/(b-1))*:")
    isp = sieve(200)
    eq_pairs = []
    for b in range(3, 121):
        m = b - 1
        ph = phi(m)
        for p in range(2, b):
            if not isp[p] or b % p == 0:
                continue
            T = ord_mod(b, p)
            if T < ph:
                continue
            ds = period_digits(p, b)
            if set(ds) == units(m):
                eq_pairs.append((p, b))
    chk("D2: скан (p<b<=120): только (2,3)[вырожд.], (3,5), (7,10)",
        eq_pairs == [(2, 3), (3, 5), (7, 10)], f"найдено: {eq_pairs}")

    print("  Семейство T1: m=p0^a, P=p0^{a-1}(p0-1)+1, b=p0^a+1:")
    for (p0, a) in ((2, 2), (3, 2), (3, 6)):
        P = p0 ** (a - 1) * (p0 - 1) + 1
        b = p0 ** a + 1
        if not is_prime(P):
            print(f"    p0={p0}, a={a}: P={P} составное — пропуск")
            continue
        T = ord_mod(b, P)
        ds = period_digits(P, b)
        D = set(ds)
        c = p0 ** (a - 1)
        rs = [pow(b, i, P) for i in range(T)]
        formula_ok = all(ds[i] == rs[i] + (c * rs[i]) // P for i in range(T))
        ssum = sum(ds)
        chk(f"D3: (p0,a)=({p0},{a}): (P,b)=({P},{b}), T=P-1, D=(Z/{b-1})*",
            T == P - 1 and D == units(b - 1),
            f"T={T}, P-1={P-1}, |D|={len(D)}, φ(b−1)={phi(b-1)}, "
            f"сумма цифр={ssum}, (b−1)(P−1)/2={(b-1)*(P-1)//2}")
        chk(f"D4: (p0,a)=({p0},{a}): формула T1 d(r)=r+floor(c·r/P)", formula_ok)


# ================================================================ E

def section_E():
    print("\n" + "=" * 78)
    print("E. Сумма цифр периода; C mod (b-1); 142857")
    print("=" * 78)

    # E1: sum(d) = (b-1)·S/p, S = Σ остатков; чётное T: (b-1)T/2
    isp = sieve(2000)
    ok_formula = True
    ok_even = True
    odd_cases = []
    for p in range(3, 500):
        if not isp[p] or p in (2, 5):
            continue
        T = ord_mod(10, p)
        ds = period_digits(p, 10)
        S = sum(pow(10, i, p) for i in range(T))
        if sum(ds) * p != 9 * S:
            ok_formula = False
        if T % 2 == 0:
            if sum(ds) != 9 * T // 2:
                ok_even = False
        else:
            odd_cases.append((p, T, sum(ds)))
    chk("E1: Σd = 9S/p для всех простых p<500", ok_formula)
    chk("E2: при чётном T: Σd = 9T/2", ok_even)
    print(f"  нечётные T (там 9T/2 нецелое, работает Σd=9S/p): {odd_cases}")

    # E3: C = (b^T-1)/p, m=(b-1)/gcd(p,b-1) | C
    print("  C=(b^T−1)/p;  m=(b−1)/g | C;  C = m·(S/h), h=p/g:")
    for (b, p) in ((10, 7), (10, 3), (10, 11), (10, 13), (10, 17), (10, 19),
                   (8, 7), (8, 11), (8, 13), (8, 17), (8, 19), (2, 7),
                   (12, 7), (12, 11)):
        T = ord_mod(b, p)
        C = (b ** T - 1) // p
        m = b - 1
        g = math.gcd(p, m)
        h = p // g
        mm = m // g
        S = (b ** T - 1) // m
        cmod = C % m
        ok = (C == mm * (S // h)) and (C % mm == 0) and (cmod == mm * ((S // h) % g))
        print(f"    b={b:2d}, p={p:2d}: T={T:2d}, C={C}, C mod {m} = {cmod}, "
              f"(b−1)/g={mm}, формула: {ok}")
        chk(f"E3: b={b}, p={p}: m=(b−1)/g делит C и C=m·S/h", ok)

    # E4: 142857
    C7 = 142857
    fac = factorize(C7)
    chk("E4: 142857 = 3^3·11·13·37", fac == {3: 3, 11: 1, 13: 1, 37: 1}, f"{fac}")
    chk("E5: v3(142857) = 3 = v3(10−1)+v3(6) = 2+1",
        fac.get(3, 0) == 3 and v3(10 ** 6 - 1) == 2 + v3(6), "")
    chk("E6: 142857 = 27·5291, 999999 = 3^3·7·11·13·37",
        27 * 5291 == 142857 and factorize(999999) == {3: 3, 7: 1, 11: 1, 13: 1, 37: 1})
    bad_lte = [T for T in range(1, 301) if v3(10 ** T - 1) != 2 + v3(T)]
    chk("E7: LTE v3(10^T−1)=2+v3(T) для T=1..300", not bad_lte)
    chk("E8: сумма цифр 142857 = 27 = φ(9)·9/2 = Σ_(Z/9)* u",
        sum(int(ch) for ch in str(C7)) == 27
        and sum(sorted(units(9))) == 27 == 6 * 9 // 2)
    S7 = (10 ** 6 - 1) // 9
    q7 = S7 // 7
    chk("E9: S=1+10+...+10^5=111111, S/7=15873, 142857 mod 63 = 9·(S/7 mod 7) = 36",
        S7 == 111111 and q7 == 15873 and 142857 % 63 == 9 * (q7 % 7) == 36,
        f"S={S7}, S/7={q7}, (S/7) mod 7 = {q7 % 7}, 142857 mod 63 = {142857 % 63}")


# ================================================================ F

def section_F():
    print("\n" + "=" * 78)
    print("F. Мост: c9 = сумма по цифрам 1/7")
    print("=" * 78)
    D7 = period_digits(7, 10)
    U9 = units(9)
    chk("F1: D(1/7) = (Z/9)* (ещё раз, как множество цифр)", set(D7) == U9)

    maxdev = 0.0
    for n in range(0, 18):
        s = sum(cmath.exp(2j * math.pi * n * d / 9) for d in D7)
        c = 9 * (n % 9 == 0) - 3 * (n % 3 == 0)
        maxdev = max(maxdev, abs(s - c))
    chk("F2: Σ_{d∈D(1/7)} ζ9^{n·d} = c9(n) для n=0..17",
        maxdev < 1e-9, f"max|Δ| = {maxdev:.2e}")

    F = [sum(cmath.exp(-2j * math.pi * t * n / 9) for n in sorted(U9)) for t in range(9)]
    c9row = [9 * (t % 9 == 0) - 3 * (t % 3 == 0) for t in range(9)]
    dev = max(abs(F[t].real - c9row[t]) for t in range(9))
    chk("F3: DFT(1_{(Z/9)*})(t) = c9(t) для t=0..8", dev < 1e-9,
        f"DFT = {[round(F[t].real, 6) for t in range(9)]}, c9 = {c9row}")


# ================================================================ main

if __name__ == "__main__":
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    section_F()
    print("\n" + "=" * 78)
    print(f"ИТОГ: проверок {PASS + FAIL}, PASS {PASS}, FAIL {FAIL}")
    if FAIL == 0:
        print("ВСЕ ПРОВЕРКИ ЗЕЛЁНЫЕ.")
    print("=" * 78)
