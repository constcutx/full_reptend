#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V13: Полная классификация 9-симметрии наборов цифр для T = 6 (base 10).

Постановка (S38, открытый вопрос): наборы цифр proper периодов дробей n/D,
D | 999999 = 10^6 - 1, суть объединения комплементарных пар (d, 9-d) из
{(0,9),(1,8),(2,7),(3,6),(4,5)}. Вопрос: какие КОМБИНАЦИИ пар реализуются
для данного D?

Здесь для ВСЕХ 64 делителей D числа 999999:
  - t = ord_D(10)  (длина proper периода);
  - орбиты ⟨10⟩ в (Z/DZ)^× = все proper периоды (с точностью до циклического
    сдвига цифр); для представителя n орбиты период n/D = t-значная запись
    M = (n·Q) mod (10^t - 1),  Q = (10^t - 1)/D;
  - паттерн каждой орбиты по 5 парам: 'B' (обе цифры — пара ПОЛНАЯ),
    'L'/'R' (только младшая/старшая), '-' (нет);
  - F(D) = множество подмножеств пар (индексы 0..4), реализованных как
    "полные" наборы хотя бы одной орбиты.

ПРАВИЛО (доказывается и проверяется ниже):
  999999 = Φ1·Φ2·Φ3·Φ6 = 9·11·111·91 = 3^3·7·11·13·37.
  Пусть d1 = gcd(D, 999)  — Φ1Φ3-часть,  d2 = gcd(D, 1001) — Φ2Φ6-часть,
  D = d1·d2.  Тогда:
  (T1) t = lcm(ord(3^a), 2·[11|D], 3·[27|D или 37|D], 6·[7|D или 13|D]) ∈ {1,2,3,6};
  (T2) МИДИ: набор цифр каждой орбиты 9-симметричен (только 'B'/'-')
       ⟺ d1 = 1  ⟺  D | 1001  ⟺  10^(t/2) ≡ -1 (mod D); тогда
       F(D) = { пары набора цифр периода n/D : n по орбитам ⟨10⟩ mod D };
  (T3) ИНТЕРВАЛЬНЫЙ КРИТЕРИЙ полноты пары: пара (i, 9-i) полна в некоторой
       орбите  ⟺  ∃ m ∈ {0..t-1} и единица z mod D:
           i·D ≤ 10·z < (i+1)·D   и   (9-i)·D ≤ 10·(z·10^m mod D) < (10-i)·D.
       (цифра i стоит в позиции k периода n/D  ⟺  10^k·n mod D ∈ [iD/10,(i+1)D/10);
       оба конца пары ⟺ орбита попадает в два комплементарных интервала);
  (T4) s/u-РАЗЛОЖЕНИЕ (t=6): M = n·Q,  Q = 999999/D;
       u = M mod 1000,  s = M mod 999,  v = (s - u) mod 999  ⟹  M = u + 1000·v,
       набор цифр орбиты = digits(u) ∪ digits(v).  При d1 = 1 имеем s = 0,
       v = 999 - u (Миди: вторая половина — поразрядный 9-комплемент первой).
  (T5) ИТОГОВАЯ ТАБЛИЦА-ПРАВИЛО F(D) по Φ-компонентам — решётка 8×8 (d1, d2)
       ниже; все клетки проверены против полного перебора орбит.
       Замкнутые следствия решётки (t=6, D = 3^a·7^b·11^c·13^d·37^e):
       · ВСЕ 10 пар полны:  a=0: 11·13|D и (37|D или 7|D);
                            a=1: 37|D и ≥2 из {7,11,13} делят D;
                            a=2: 37|D или 7·11·13|D;
                            a=3: 37|D или 7·13|D или 11·13|D.
       · ВСЕ 10 троек полны: a=0: 7·11·13|D;  a=1: 37|D и (7·11|D или 11·13|D);
                              a≥2: никогда.
       · F = всё кроме полного набора {01234} ⟺ D ∈ {8547, 15873, 37037, 111111};
         D = 1001: всё кроме {P1} и полного набора.
"""
from math import gcd
from collections import Counter, defaultdict

N = 999999                     # 10^6 - 1
PAIRS = [(0, 9), (1, 8), (2, 7), (3, 6), (4, 5)]  # P0..P4
D1S = [1, 3, 9, 27, 37, 111, 333, 999]             # делители 999  (Φ1·Φ3-части)
D2S = [1, 7, 11, 13, 77, 91, 143, 1001]            # делители 1001 (Φ2·Φ6-части)


def divisors(n):
    res, i = [], 1
    while i * i <= n:
        if n % i == 0:
            res.append(i)
            if i != n // i:
                res.append(n // i)
        i += 1
    return sorted(res)


def factor_str(D):
    if D == 1:
        return "1"
    parts, p, x = [], 2, D
    while p * p <= x:
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        if e:
            parts.append(f"{p}^{e}" if e > 1 else f"{p}")
        p += 1
    if x > 1:
        parts.append(str(x))
    return "·".join(parts)


def order_mod(D):
    """ord_D(10) — длина (proper) периода; D | 999999, gcd(D,10)=1."""
    if D == 1:
        return 1
    t, x = 1, 10 % D
    while x != 1:
        t += 1
        x = x * 10 % D
    return t


def orbits_mod(D):
    """Орбиты ⟨10⟩ в (Z/DZ)^× (proper периоды)."""
    units = [n for n in range(1, D) if gcd(n, D) == 1]
    seen, orbits = set(), []
    for n in units:
        if n in seen:
            continue
        orb, x = [], n
        while x not in seen:
            seen.add(x)
            orb.append(x)
            x = x * 10 % D
        orbits.append(orb)
    return orbits


def digit_set(M, t):
    return set(int(c) for c in f"{M:0{t}d}")


def pattern(digs):
    """Паттерн по 5 парам: B / L / R / - (порядок P0=(0,9) ... P4=(4,5))."""
    chars = []
    for lo, hi in PAIRS:
        if lo in digs and hi in digs:
            chars.append('B')
        elif lo in digs:
            chars.append('L')
        elif hi in digs:
            chars.append('R')
        else:
            chars.append('-')
    return ''.join(chars)


def analyze(D):
    """-> (t, Q, pat_counter, full_counter) для D | 999999."""
    if D == 1:
        return 1, 9, Counter(), Counter()   # 1/1 = 1: периодов нет
    t = order_mod(D)
    Nt = 10 ** t - 1
    Q = Nt // D
    pat_cnt, full_cnt = Counter(), Counter()
    for orb in orbits_mod(D):
        M = (min(orb) * Q) % Nt
        pat = pattern(digit_set(M, t))
        pat_cnt[pat] += 1
        full_cnt[frozenset(i for i, c in enumerate(pat) if c == 'B')] += 1
    return t, Q, pat_cnt, full_cnt


def fmt_subset(fs):
    return '{' + ''.join(str(i) for i in sorted(fs)) + '}'


def fmt_F(full_cnt):
    """Компактная запись множества F = набор full-подмножеств (без кратностей)."""
    sets = set(full_cnt.keys())
    singles = {frozenset([i]) for i in range(5)}
    pairs10 = {frozenset([i, j]) for i in range(5) for j in range(i + 1, 5)}
    trips10 = {frozenset([i, j, k]) for i in range(5) for j in range(i + 1, 5)
               for k in range(j + 1, 5)}
    tags = []
    if singles <= sets:
        sets -= singles
        tags.append('+S')
    if pairs10 <= sets:
        sets -= pairs10
        tags.append('+P')
    if trips10 <= sets:
        sets -= trips10
        tags.append('+T')
    parts = [fmt_subset(fs) for fs in sorted(sets, key=lambda s: (len(s), sorted(s)))]
    parts += tags
    return ' '.join(parts) if parts else '{}'


def pair_full_criterion(D, t, i):
    """(T3): пара (i, 9-i) полна в некоторой орбите?
    ∃ m ∈ [0,t), ∃ единица z mod D:
        i·D ≤ 10z < (i+1)·D  и  (9-i)·D ≤ 10·(z·10^m mod D) < (10-i)·D."""
    for m in range(t):
        p = pow(10, m, D)
        for z in range(1, D):
            if gcd(z, D) != 1:
                continue
            if i * D <= 10 * z < (i + 1) * D:
                z2 = z * p % D
                if (9 - i) * D <= 10 * z2 < (10 - i) * D:
                    return True
    return False


def main():
    divs = divisors(N)
    assert len(divs) == 64, f"divisors: {len(divs)}"
    print("V13. 9-симметрия наборов цифр proper периодов, T=6, base 10")
    print("N = 999999 = 3^3·7·11·13·37 = Φ1(10)·Φ2(10)·Φ3(10)·Φ6(10) = 9·11·111·91")
    print("Пары: P0=(0,9) P1=(1,8) P2=(2,7) P3=(3,6) P4=(4,5);")
    print("F(D) = подмножества индексов пар, ПОЛНОСТЬЮ реализованные орбитами ⟨10⟩ mod D")
    print("(как множества 'B'-позиций паттернов; кратности орбит в скобках).\n")

    data = {}
    for D in divs:
        data[D] = analyze(D)

    print("=" * 100)
    print("ТАБЛИЦА 1. D -> t, #орбит, F(D) с числом орбит на каждое подмножество.")
    print("=" * 100)
    for D in divs:
        t, Q, pat_cnt, full_cnt = data[D]
        fac = factor_str(D)
        d1, d2 = gcd(D, 999), gcd(D, 1001)
        norb = sum(pat_cnt.values())
        fsets = ' '.join(fmt_subset(fs) + f"×{c}" for fs, c in
                         sorted(full_cnt.items(), key=lambda kv: (len(kv[0]), sorted(kv[0]))))
        print(f"D={D:<6} [{fac:<16}] d1={d1:<3} d2={d2:<4} t={t}  #orb={norb:<6} F={fsets}")

    print()
    print("=" * 100)
    print("ТАБЛИЦА 2 (ПРАВИЛО). Решётка 8×8: строки d1 = gcd(D,999) (Φ1Φ3-часть),")
    print("столбцы d2 = gcd(D,1001) (Φ2Φ6-часть); клетка = D = d1·d2, значение F(D).")
    print("Обозначения: {} пусто, +S все 5 синглетонов, +P все 10 пар, +T все 10 троек.")
    print("=" * 100)
    hdr = 'd1\\d2 ' + ' '.join(f'{d2:>6}' for d2 in D2S)
    print(hdr)
    for d1 in D1S:
        cells = []
        for d2 in D2S:
            D = d1 * d2
            t, Q, pat_cnt, full_cnt = data[D]
            if D == 1:
                cells.append('   —  ')
                continue
            cells.append(fmt_F(full_cnt))
        row = f'{d1:>5} |'
        for c, d2 in zip(cells, D2S):
            row += f' {c:<6}' if False else f' [ {c} ]'
        print(f"d1={d1:<3} d2: " + ' | '.join(f"{d2}->{c}" for d2, c in zip(D2S, cells)))

    print()
    print("=" * 100)
    print("ПРОВЕРКИ ПРАВИЛА (против полного перебора орбит)")
    print("=" * 100)

    # (T2) Миди: 9-симметрия каждой орбиты ⟺ D | 1001.
    print("\n[T2] 9-симметрия всех орбит (нет L/R) ⟺ D | 1001 = 7·11·13:")
    ok = True
    for D in divs:
        t, Q, pat_cnt, full_cnt = data[D]
        if D == 1:
            continue
        symmetric = all(set(p) <= set('B-') for p in pat_cnt)
        if symmetric != (1001 % D == 0):
            ok = False
            print(f"  НАРУШЕНИЕ D={D}: symmetric={symmetric}")
    print("  OK" if ok else "  ЕСТЬ НАРУШЕНИЯ")

    # Комплементарность: для D ∤ 1001 орбиты n и -n дают 9-комплементарные наборы.
    print("\n[COMPL] Для D ∤ 1001 мультимножество паттернов инвариантно при L<->R:")
    tr = str.maketrans('LR', 'RL')
    ok = True
    for D in divs:
        t, Q, pat_cnt, full_cnt = data[D]
        if D == 1 or 1001 % D == 0:
            continue
        m = Counter()
        for p, c in pat_cnt.items():
            m[p.translate(tr)] += c
        if m != pat_cnt:
            ok = False
            print(f"  НАРУШЕНИЕ D={D}")
    print("  OK" if ok else "  ЕСТЬ НАРУШЕНИЯ")

    # (T3) Интервальный критерий полноты пары.
    print("\n[T3] Интервальный критерий: пара (i,9-i) полна в некоторой орбите")
    print("     ⟺ ∃m∈[0,t), единица z: iD≤10z<(i+1)D и (9-i)D≤10(z·10^m mod D)<(10-i)D:")
    ok = True
    for D in divs:
        if D == 1:
            continue
        t, Q, pat_cnt, full_cnt = data[D]
        unionF = set().union(*full_cnt.keys()) if full_cnt else set()
        for i in range(5):
            pred = pair_full_criterion(D, t, i)
            real = any(i in fs for fs in full_cnt.keys())
            if pred != real:
                ok = False
                print(f"  НАРУШЕНИЕ D={D}, пара P{i}: criterion={pred}, перебор={real}")
    print("  OK (5 пар × 63 D)" if ok else "  ЕСТЬ НАРУШЕНИЯ")

    # (T4) s/u-разложение для t=6.
    print("\n[T4] s/u-разложение: digits(M) = digits(u) ∪ digits(v), u=M mod 1000,")
    print("     s=M mod 999, v=(s-u) mod 999, M=u+1000·v (для всех орбит всех t=6 D):")
    ok = True
    for D in divs:
        t, Q, pat_cnt, full_cnt = data[D]
        if t != 6:
            continue
        for orb in orbits_mod(D):
            M = (min(orb) * Q) % N
            u, s = M % 1000, M % 999
            v = (s - u) % 999
            if M != u + 1000 * v or digit_set(M, 6) != digit_set(u, 3) | digit_set(v, 3):
                ok = False
                print(f"  НАРУШЕНИЕ D={D}, n={min(orb)}")
                break
        if not ok:
            break
    print("  OK" if ok else "  ЕСТЬ НАРУШЕНИЯ")

    # (T5) Ключевые под-правила таблицы.
    print("\n[T5] Под-правила таблицы:")
    def F_of(D):
        return set(data[D][3].keys())

    def eq(D, expected):
        return F_of(D) == expected

    S = lambda *ix: frozenset(ix)
    ok = True

    # t = 1,2,3
    empty = {frozenset()}
    t1 = all(F_of(D) == empty for D in (3, 9))
    t2 = (F_of(11) == {S(i) for i in range(5)}) and \
         F_of(33) == empty and F_of(99) == empty
    t3 = (F_of(27) == empty | {S(1)} and
          F_of(37) == empty | {S(1), S(2), S(4)} and
          all(F_of(D) == empty | {S(i) for i in range(5)}
              for D in (111, 333, 999)))
    print(f"  t=1: F(3)=F(9)={{∅}}                        : {'OK' if t1 else 'FAIL'}")
    print(f"  t=2: F(11)=все синглетоны, F(33)=F(99)={{∅}} : {'OK' if t2 else 'FAIL'}")
    print(f"  t=3: F(27)={{∅}},P1; F(37)={{∅}},P1,P2,P4;      : {'OK' if t3 else 'FAIL'}")
    print(f"       F(111)=F(333)=F(999)={{∅}}+синглетоны     : {'OK' if t3 else 'FAIL'}")
    ok &= t1 and t2 and t3

    all10p = {S(i, j) for i in range(5) for j in range(i + 1, 5)}
    all10t = {S(i, j, k) for i in range(5) for j in range(i + 1, 5)
              for k in range(j + 1, 5)}
    base = {frozenset()} | {S(i) for i in range(5)}

    def sig(D):
        """(a,b,c,d,e) для D = 3^a·7^b·11^c·13^d·37^e."""
        x = D
        a = b = c = d = e = 0
        while x % 3 == 0:
            a += 1
            x //= 3
        while x % 7 == 0:
            b += 1
            x //= 7
        while x % 11 == 0:
            c += 1
            x //= 11
        while x % 13 == 0:
            d += 1
            x //= 13
        while x % 37 == 0:
            e += 1
            x //= 37
        return a, b, c, d, e

    # R-P: все 10 пар полны
    rP = True
    for D in divs:
        if data[D][0] != 6:
            continue
        a, b, c, d, e = sig(D)
        if a == 0:
            pred = (c == 1 and d == 1 and (e == 1 or b == 1))
        elif a == 1:
            pred = (e == 1 and b + c + d >= 2)
        elif a == 2:
            pred = (e == 1 or (b == 1 and c == 1 and d == 1))
        else:  # a == 3
            pred = (e == 1 or (b == 1 and d == 1) or (c == 1 and d == 1))
        real = all10p <= F_of(D)
        if pred != real:
            rP = False
            print(f"    НАРУШЕНИЕ D={D}: pred={pred}")
    print("  R-P (все 10 пар полны) при t=6:")
    print("      a=0: ⟺ 11·13|D и (37|D или 7|D);   a=1: ⟺ 37|D и ≥2 из {7,11,13}|D;")
    print("      a=2: ⟺ 37|D или 7·11·13|D;        a=3: ⟺ 37|D или 7·13|D или 11·13|D :",
          'OK' if rP else 'FAIL')
    ok &= rP

    # R-T: все 10 троек полны
    rT = True
    for D in divs:
        if data[D][0] != 6:
            continue
        a, b, c, d, e = sig(D)
        if a == 0:
            pred = (b == 1 and c == 1 and d == 1)
        elif a == 1:
            pred = (e == 1 and (b == 1 and c == 1 or c == 1 and d == 1))
        else:
            pred = False
        real = all10t <= F_of(D)
        if pred != real:
            rT = False
            print(f"    НАРУШЕНИЕ D={D}: pred={pred}")
    print("  R-T (все 10 троек полны) при t=6:")
    print("      a=0: ⟺ 7·11·13|D;  a=1: ⟺ 37|D и (7·11|D или 11·13|D);  a≥2: никогда :",
          'OK' if rT else 'FAIL')
    ok &= rT

    # t=6: "всё, кроме полного набора 01234"
    everything = base | all10p | all10t
    r4 = [D for D in divs if data[D][0] == 6 and F_of(D) == everything]
    r4_exp = [8547, 15873, 37037, 111111]
    print(f"  t=6: F = ВСЁ кроме полного набора ⟺ D ∈ {r4_exp}:")
    print(f"       вычислено: {sorted(r4)}  : {'OK' if sorted(r4) == r4_exp else 'FAIL'}")
    ok &= sorted(r4) == r4_exp

    # особый случай D=1001: всё, кроме ∅, {1} и полного набора
    r1001 = F_of(1001) == (everything - {frozenset(), S(1)})
    print(f"  D=1001: F = всё, кроме ∅, синглетона {{P1}} и полного набора :"
          f" {'OK' if r1001 else 'FAIL'}")
    ok &= r1001

    # S38 (исторические спектры): спектр 1/7 = пары {1,2,4}; спектр {0,3,6,9} = {0,3}
    spec17 = [D for D in divs if S(1, 2, 4) in F_of(D)]
    spec369 = [D for D in divs if S(0, 3) in F_of(D)]
    s38_17 = [407, 1001, 1443, 3367, 10101, 37037, 111111]
    s38_369 = [407, 1001, 10101, 30303, 37037, 111111, 333333]
    print(f"  [S38] пары {{P1,P2,P4}} (=спектр 1/7 {{1,2,4,5,7,8}}) реализуются:")
    print(f"        D = {sorted(spec17)}")
    print(f"        список S38 {s38_17} ⊆ вычисленного : {set(s38_17) <= set(spec17)}")
    print(f"  [S38] пары {{P0,P3}} (=спектр {{0,3,6,9}}) реализуются:")
    print(f"        D = {sorted(spec369)}")
    print(f"        список S38 {s38_369} ⊆ вычисленного : {set(s38_369) <= set(spec369)}")
    ok &= set(s38_17) <= set(spec17) and set(s38_369) <= set(spec369)

    # Миди (d1=1): F(D) = пары наборов цифр периодов n/D.
    r5 = True
    for D in divs:
        if D == 1 or data[D][0] != 6 or gcd(D, 999) != 1:
            continue
        t, Q, pat_cnt, full_cnt = data[D]
        pred = set()
        for orb in orbits_mod(D):
            M = (min(orb) * Q) % N
            dig = digit_set(M, 6)
            pred.add(frozenset(i for i, (lo, hi) in enumerate(PAIRS)
                               if lo in dig and hi in dig))
        if pred != set(full_cnt.keys()):
            r5 = False
            print(f"    НАРУШЕНИЕ D={D}")
    print(f"  Миди (d1=1): F(D) = пары наборов цифр периодов n/D    : {'OK' if r5 else 'FAIL'}")
    ok &= r5

    print()
    print("ИТОГ: все проверки пройдены" if ok else "ИТОГ: ЕСТЬ НАРУШЕНИЯ")


if __name__ == "__main__":
    main()
