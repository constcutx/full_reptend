#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
k_orbits.py --- K-ORBITS: генерализация «чередования орбит» на k-е рептенды (база b=10).

МОТИВАЦИЯ. Для простого p, T = ord_p(10), k = (p-1)/T. Дроби n/p (n = 1..p-1)
распадаются на k орбит циклического сдвига периода; орбита числа n --- смежный
класс O_j = g^j * <10> (j = 0..k-1), g --- наименьший первообразный корень mod p.
Для k=2 (sym13.py) известно «чередование орбит» вдоль цепочек умножения и два
вида симметрии отражения n <-> p-n (палиндром при p=1 mod 4, антисимметрия при
p=3 mod 4 --- машинно проверенная Теорема G, orbit_symmetry.lean). Здесь то же
строится и проверяется для ВСЕХ k = 1..6 и шире.

ВСЕ числа в отчёте k_orbits_research.md берутся из ЭТОГО прогона (точная
целочисленная арифметика; комплек. суммы --- cmath, сверка с допуском 1e-6).

БЛОКИ.
  B1. Примеры p для k=1..6: орбиты O_j (списки/размеры), периоды
      представителей g^j/p, разбиение 1..p-1, |O_j| = T, δ-table.
  B2. Действие x -> g*x: O_j -> O_{j+1} (цикл порядка k); цепочки x -> m*x:
      индексный сдвиг t = ind_g(m) mod k, период k/gcd(t,k); x_{i+T} = m^T x_i;
      m^T = -1 <=> (k чётно и t = k/2). Обратное действие n -> p-n = x*(-1):
      O_j -> O_{j+δ}, δ = ((p-1)/2) mod k (проверка наборами).
  B3. ТАБЛИЦА δ(k,p) и ПРАВИЛО: δ = 0 <=> T чётно («палиндром», самодополнение);
      δ = k/2 <=> T нечётно (k автоматически чётно); иначе не бывает. Связь
      с p mod 4: для k=2 эквивалентно (p=1 mod 4 <=> δ=0 --- Теорема G), для
      k>=3 p mod 4 НЕ определяет δ (контрпримеры p=53, k=4 и p=103, k=3).
      Скан p<3000 (0 нарушений), наборная проверка p<2000.
  B4. Цифровые структуры:
      - телескоп X: T чётно  X = (b+1)/p * S;  T нечётно  X = ((b+1)S - 2n)/p,
        S = Σ(-1)^i r_i;
      - X(n*10^s) = (-1)^s X(n) --- ТОЛЬКО при чётном T; при нечётном T
        X(10n) = 2 d_0(n) - X(n);
      - отражение: X(p-n) = -X(n) (T чётно) / (b-1) - X(n) (T нечётно);
      - поразрядный 9-комплемент d_i((p-n)/p) = 9 - d_i(n/p) --- всегда;
      - наборы цифр орбит: при T чётном каждая орбита 9-замкнута; при T нечётном
        набор O_{j+k/2} = 9-комплемент набора O_j;
      - k=2 (T чётно): X(g^j) = (b+1)*(Re B_{1,ψ4}, Im B_{1,ψ4});
      - k=3: X(1) - X(g) + X(g²) = -(b+1)h и формулы через u,v;
      - ОБЩАЯ ГИПОТЕЗА (T чётно): Σ_j ψ(g^j) X(g^j) = (b+1)*B_{1,ψκ},
        где κ(g)=1, κ(10)=-1 (характер κ определён только при чётном T).
  B5. Статистика k(p) для p < LIMIT (по умолчанию 10^6): доли k=1,2,3,4,>=5;
      подтверждение «3-и реже 2-х» числами; разбиения по p mod 8/12/4.
  B6. Итоговая сводка проверок.

Запуск: python3 ath/research/k_orbits.py [LIMIT]   (LIMIT по умолчанию 10**6).
Пишет k_orbits_results.txt рядом с собой.
"""

import sys
import time
import math
import cmath
from math import gcd, isqrt, pi
from pathlib import Path

OUT = Path(__file__).resolve().parent / "k_orbits_results.txt"
LINES = []


def emit(s=""):
    LINES.append(str(s))
    print(s)


# ============================================================ утилиты

def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if sieve[i]]


def factor_distinct(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f.append(n)
    return f


def order_mod(b, p):
    """ord_p(b), p простое, p ∤ b."""
    o = p - 1
    for q in factor_distinct(p - 1):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def primitive_root(p):
    """Наименьший первообразный корень mod p."""
    phi = p - 1
    qs = factor_distinct(phi)
    g = 2
    while any(pow(g, phi // q, p) == 1 for q in qs):
        g += 1
    return g


def period(n, p, T, b=10):
    """T цифр периода n/p делением в столбик + остатки; замыкание проверяется."""
    r = n % p
    digs = []
    rests = []
    for _ in range(T):
        rests.append(r)
        digs.append((b * r) // p)
        r = (b * r) % p
    assert r == n % p, "период не замкнулся: p=%d n=%d" % (p, n)
    return digs, rests


def xval(digs):
    """X = Σ (-1)^i d_i."""
    return sum(d if i % 2 == 0 else -d for i, d in enumerate(digs))


def dstr(digs, limit=48):
    s = "".join(str(d) for d in digs)
    return s if len(s) <= limit else s[:limit] + "..."


def orbit_sets(p, b, T, k, g):
    """O_j = g^j * <b> (как множества), j = 0..k-1."""
    O = []
    for j in range(k):
        base = pow(g, j, p)
        O.append({base * pow(b, s, p) % p for s in range(T)})
    return O


def ind_table(p, g):
    """ind_g[x] для x = 1..p-1."""
    ind = [0] * p
    v = 1
    for m in range(p - 1):
        ind[v] = m
        v = v * g % p
    return ind


def kof(p, b=10):
    """(T, k) для простого p, p ∤ b."""
    T = order_mod(b, p)
    return T, (p - 1) // T


class Chk:
    def __init__(self, name):
        self.name = name
        self.ok = 0
        self.bad = 0
        self.ex = []

    def add(self, cond, tag=""):
        if cond:
            self.ok += 1
        else:
            self.bad += 1
            if len(self.ex) < 6:
                self.ex.append(tag)

    def line(self):
        s = "  [%-34s] ok=%-8d bad=%d" % (self.name, self.ok, self.bad)
        if self.bad:
            s += "   BAD: " + "; ".join(self.ex)
        emit(s)
        return self.bad


T0 = time.time()
LIM = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 6

emit("=" * 78)
emit("K-ORBITS --- чередование орбит для k-х рептендов (база 10)")
emit("run: %s   python: %s   LIMIT(stats)=%d" %
     (time.strftime("%Y-%m-%d %H:%M:%S"), sys.version.split()[0], LIM))
emit("=" * 78)

# ============================================================ B1. ПРИМЕРЫ

EXAMPLES = {
    1: [7, 17, 19, 23, 29],
    2: [13, 67, 107, 157, 191, 197, 199],
    3: [103, 127, 139, 349],
    4: [53, 173, 769],
    5: [251, 1061],
    6: [79, 547, 997],
}

emit("\n[B1] ПРИМЕРЫ p для k = 1..6: орбиты O_j = g^j*<10>, периоды представителей.")
emit("     δ = индекс орбиты, содержащей -1 (= ((p-1)/2) mod k); T = ord_p(10);")
emit("     период = цифры g^j/p (представитель g^j; при T>48 обрезан).")

b1 = {}
for k0 in sorted(EXAMPLES):
    for p in EXAMPLES[k0]:
        T, k = kof(p)
        assert k == k0, "p=%d: k=%d, ожидалось %d" % (p, k, k0)
        g = primitive_root(p)
        O = orbit_sets(p, 10, T, k, g)
        delta = ((p - 1) // 2) % k
        b1[p] = dict(T=T, k=k, g=g, O=O, delta=delta)
        emit("")
        emit("  k=%d  p=%d  T=%d  (T%%4=%d)  p%%4=%d  p%%12=%d  g=%d  δ=%d%s" %
             (k, p, T, T % 4, p % 4, p % 12, g, delta,
              "  (= k/2)" if k % 2 == 0 and delta == k // 2 and delta != 0 else
              ("  (= 0)" if delta == 0 else "")))
        for j in range(k):
            oj = O[j]
            rep = pow(g, j, p)
            digs, _ = period(rep, p, T)
            mn = min(oj)
            mn_digs, _ = period(mn, p, T)
            if p <= 23:
                lst = "{" + ",".join(str(x) for x in sorted(oj)) + "}"
            else:
                lst = "|O|=%d, min=%d, элементы (первые 12 по величине): {%s%s}" % (
                    len(oj), mn,
                    ",".join(str(x) for x in sorted(oj)[:12]),
                    ",..." if len(oj) > 12 else "")
            emit("    O_%d (*<10>): %s" % (j, lst))
            emit("        период g^%d/p = %s   (мин. элемент %d: %s)" %
                 (j, dstr(digs), mn, dstr(mn_digs, 30)))

# проверки B1
emit("")
chk1 = Chk("B1: орбиты и δ")
for p, d in b1.items():
    T, k, g, O, delta = d["T"], d["k"], d["g"], d["O"], d["delta"]
    U = set().union(*O)
    chk1.add(U == set(range(1, p)), "p=%d: объединение != 1..p-1" % p)
    pairs_ok = True
    for i in range(k):
        for j in range(i + 1, k):
            if O[i] & O[j]:
                pairs_ok = False
    chk1.add(pairs_ok, "p=%d: орбиты пересекаются" % p)
    for j in range(k):
        chk1.add(len(O[j]) == T, "p=%d O_%d: |O|!=T" % (p, j))
        chk1.add(all((10 * x) % p in O[j] for x in O[j]) and
                 len({(10 * x) % p for x in O[j]}) == T, "p=%d O_%d: не замкнута ×10" % (p, j))
    chk1.add((p - 1) in O[delta], "p=%d: -1 не в O_δ" % p)
    chk1.add(delta == (0 if T % 2 == 0 else k // 2), "p=%d: δ != правило" % p)
chk1.line()

# ============================================================ B2. ДЕЙСТВИЯ

emit("\n[B2] ДЕЙСТВИЕ x -> m*x и n -> p-n.")
emit("     (a) ×g: O_j -> O_{j+1} (цикл порядка k);  ×m, m = g^t: O_j -> O_{j+t}.")
emit("     (b) ×(-1) = n -> p-n: O_j -> O_{j+δ}, δ = ((p-1)/2) mod k.")
emit("     Цепочка x_{i+1} = m*x_i: индекс орбиты = (j0 + i*t) mod k;")
emit("     период по орбитам = k/gcd(t,k); x_{i+T} = m^T x_i; m^T = -1 <=> t = k/2.")

chk2 = Chk("B2: ×g, цепочки, ×(-1)")
emit("")
emit("  p    k  g  m: (t, период-цикл, m^T, x_{i+T}=m^T*x_i, m^T=-1?)")
for p, d in b1.items():
    T, k, g, O, delta = d["T"], d["k"], d["g"], d["O"], d["delta"]
    ind = ind_table(p, g)
    # (a) ×g
    for j in range(k):
        im = {(g * x) % p for x in O[j]}
        chk2.add(im == O[(j + 1) % k], "p=%d ×g O_%d" % (p, j))
    for m in range(1, k):
        gm = pow(g, m, p)
        for j in range(k):
            im = {(gm * x) % p for x in O[j]}
            chk2.add(im == O[(j + m) % k], "p=%d ×g^%d O_%d" % (p, m, j))
    # порядок k у перестановки: ×g^m не тождественна на O_j при 1<=m<k
    for m in range(1, k):
        gm = pow(g, m, p)
        okk = any({(gm * x) % p for x in O[0]} != O[0] for m in [m])
        chk2.add(okk, "p=%d: ×g^%d тождественна" % (p, m))
    # (b) ×(-1) наборно
    neg = {(p - x) % p for x in O[0]}
    chk2.add(neg == O[delta], "p=%d: ×(-1) O_0 -> O_δ" % p)
    for j in range(k):
        negj = {(p - x) % p for x in O[j]}
        chk2.add(negj == O[(j + delta) % k], "p=%d: ×(-1) O_%d" % (p, j))
    # цепочки
    mults = [g, pow(g, -1, p), 10]
    if k > 1:
        mults.append(min(O[1]))
    if k % 2 == 0:
        mults.append(pow(g, k // 2, p))
    seen = set()
    for m0 in mults:
        m = m0 % p
        if m in seen:
            continue
        seen.add(m)
        t = ind[m] % k
        x = 1
        xs = [x]
        for i in range(2 * T + 2):
            x = x * m % p
            xs.append(x)
        oi = [ind[v] % k for v in xs]
        ok_chain = all(oi[i] == (i * t) % k for i in range(len(oi)))
        chk2.add(ok_chain, "p=%d m=%d цепочка индексов" % (p, m))
        per = k // gcd(t, k) if k > 1 else 1
        ok_per = all(oi[i + per] == oi[i] for i in range(len(oi) - per))
        chk2.add(ok_per, "p=%d m=%d период орбит" % (p, m))
        cT = pow(m, T, p)
        ok_shift = all(xs[i + T] == (xs[i] * cT) % p for i in range(T + 2))
        chk2.add(ok_shift, "p=%d m=%d x_{i+T}" % (p, m))
        is_neg1 = (cT == p - 1)
        chk2.add(is_neg1 == (k % 2 == 0 and t == k // 2),
                 "p=%d m=%d m^T=-1<->t=k/2 (t=%d)" % (p, m, t))
        emit("  %-4d %d  %-2d m=%-4d (t=%d, цикл орбит=%d, m^T=%d, x_{i+T}=m^T x_i: да, m^T=-1: %s)" %
             (p, k, g, m0, t, per, cT, "ДА" if is_neg1 else "нет"))
    # пример чередования для k=2
    if k == 2:
        m = min(O[1]) if min(O[1]) != 10 else min(O[0])
        x = 1
        seq = []
        for i in range(2 * T):
            seq.append(ind[x] % 2)
            x = x * m % p
        alt = all(seq[i + 1] != seq[i] for i in range(len(seq) - 1))
        chk2.add(alt, "p=%d: k=2 чередование" % p)
        emit("       k=2, m=%d (в O_1): первые 12 орбит вдоль цепочки: %s --- строгое чередование: %s" %
             (m, "".join(map(str, seq[:12])), "ДА" if alt else "НЕТ"))
chk2.line()

# ============================================================ B3. ТАБЛИЦА δ

emit("\n[B3] ТАБЛИЦА δ(k,p) и ПРАВИЛО.")
emit("     δ = ((p-1)/2) mod k.  ПРАВИЛО: δ = 0 <=> T чётно (орбиты самодополнимы:")
emit("     -1 = 10^{T/2} ∈ <10>);  δ = k/2 <=> T нечётно (тогда k автоматически чётно).")
emit("")
emit("  k  p      T    T%2  p%4  p%8  p%12  δ=((p-1)/2)%k  δ_rule=(k/2)(T%2)  тип")
for k0 in sorted(EXAMPLES):
    for p in EXAMPLES[k0]:
        T, k = kof(p)
        delta = ((p - 1) // 2) % k
        drule = (k // 2) * (T % 2) if k % 2 == 0 else 0
        tip = ("палиндром/самодополнение (δ=0)" if delta == 0 else
               "обмен O_j <-> O_{j+%d} (δ=k/2)" % delta)
        emit("  %-2d %-5d %-4d %-4d %-4d %-4d %-5d %-5d %-5d  %s" %
             (k, p, T, T % 2, p % 4, p % 8, p % 12, delta, drule, tip))

# скан p<3000
emit("")
chk3 = Chk("B3: δ-правило (скан)")
chk3b = Chk("B3: k=2: T%2=0 <-> p%4=1")
chk3c = Chk("B3: k=3: p%12<->T%4, p%3=1")
chk3d = Chk("B3: ×(-1) наборно p<2000")
chk3e = Chk("B3: k not odd with T odd")
scanned = 0
for p in primes_upto(3000):
    if p in (2, 5):
        continue
    T, k = kof(p)
    delta_ar = ((p - 1) // 2) % k
    drule = (k // 2) * (T % 2) if k % 2 == 0 else 0
    chk3.add(delta_ar == drule, "p=%d δ=%d rule=%d" % (p, delta_ar, drule))
    chk3e.add(not (k % 2 == 1 and T % 2 == 1), "p=%d k=%d T=%d" % (p, k, T))
    if k == 2:
        chk3b.add((T % 2 == 0) == (p % 4 == 1), "p=%d T=%d" % (p, T))
    if k == 3:
        chk3c.add(p % 3 == 1, "p=%d" % p)
        chk3c.add(T % 4 in (0, 2), "p=%d T=%d" % (p, T))
        chk3c.add((p % 12 == 1) == (T % 4 == 0), "p=%d T=%d" % (p, T))
        chk3c.add((p % 12 == 7) == (T % 4 == 2), "p=%d T=%d" % (p, T))
    scanned += 1
# наборная проверка ×(-1) для p<2000
for p in primes_upto(2000):
    if p in (2, 5):
        continue
    T, k = kof(p)
    g = primitive_root(p)
    O = orbit_sets(p, 10, T, k, g)
    delta = ((p - 1) // 2) % k
    ok = ((p - 1) in O[delta])
    for j in range(k):
        ok = ok and ({(p - x) % p for x in O[j]} == O[(j + delta) % k])
    chk3d.add(ok, "p=%d" % p)
emit("  Скан p<3000 (%d праймов, p≠2,5):" % scanned)
chk3.line()
chk3b.line()
chk3c.line()
chk3d.line()
chk3e.line()
emit("  Примечание: «иначе» не встречается: δ всегда 0 или k/2; при нечётном k")
emit("  δ=0 всегда (T чётно вынужденно: p-1 = kT чётно, k нечётно => T чётно).")

# ============================================================ B4. ЦИФРОВЫЕ СТРУКТУРЫ

emit("\n[B4] ЦИФРОВЫЕ СТРУКТУРЫ.")

chk_tel = Chk("B4: телескоп X (все n примеров)")
chk_comp = Chk("B4: 9-комплемент цифр (все n)")
chk_refl = Chk("B4: X(p-n) правило")
chk_shift = Chk("B4: X(n*10^s)=(-1)^s X(n) (T чётно)")
chk_shift_odd = Chk("B4: X(10n)=2d_0-X(n) (T нечётно)")
chk_mset = Chk("B4: 9-наборы цифр орбит")
chk_lema = Chk("B4: лемма A (сдвиг цифр, выборочно)")
chk_digsum = Chk("B4: Σ S_j = p(p-1)/2; 9S_j/p; tot=T·9S_j/p")

emit("  (i) ТЕЛЕСКОП: T чётно: p*X = (b+1)*S;  T нечётно: p*X = (b+1)*S - 2n, S=Σ(-1)^i r_i.")
emit("  (ii) 9-комплемент: d_i((p-n)/p) = 9 - d_i(n/p).")
emit("  (iii) отражение X: T чётно X -> -X;  T нечётно X -> 9 - X.")
emit("  (iv) сдвиг X: X(n*10^s) = (-1)^s X(n) при чётном T.")
emit("  (v) наборы цифр орбит: T чётно --- 9-замкнутость каждой; T нечётно ---")
emit("      набор O_{j+k/2} = 9-комплемент набора O_j.")
emit("")
for p, d in b1.items():
    T, k, g, O, delta = d["T"], d["k"], d["g"], d["O"], d["delta"]
    # (i)-(iv) по всем n
    for n in range(1, p):
        digs, rests = period(n, p, T)
        X = xval(digs)
        S = sum(r if i % 2 == 0 else -r for i, r in enumerate(rests))
        if T % 2 == 0:
            chk_tel.add(p * X == 11 * S, "p=%d n=%d" % (p, n))
        else:
            chk_tel.add(p * X == 11 * S - 2 * n, "p=%d n=%d" % (p, n))
        digs2, _ = period(p - n, p, T)
        chk_comp.add(digs2 == [9 - dd for dd in digs], "p=%d n=%d" % (p, n))
        X2 = xval(digs2)
        if T % 2 == 0:
            chk_refl.add(X2 == -X, "p=%d n=%d X2=%d X=%d" % (p, n, X2, X))
        else:
            chk_refl.add(X2 == 9 - X, "p=%d n=%d" % (p, n))
        if T % 2 == 0:
            # проверка через сдвиг списка цифр (лемма A); полный перебор s для n<=8
            s_range = range(T) if n <= 8 else range(min(T, 6))
            for s in s_range:
                ds = digs[s:] + digs[:s]
                chk_shift.add(xval(ds) == ((-1) ** s) * X, "p=%d n=%d s=%d" % (p, n, s))
        else:
            ds = digs[1:] + digs[:1]
            chk_shift_odd.add(xval(ds) == 2 * digs[0] - X, "p=%d n=%d" % (p, n,))
        if n <= 5:
            for s in range(min(T, 6)):
                dm, _ = period(pow(10, s, p) * n % p, p, T)
                chk_lema.add(dm == digs[s:] + digs[:s], "p=%d n=%d s=%d" % (p, n, s))
    # (v) наборы цифр орбит
    from collections import Counter
    ms = [Counter() for _ in range(k)]
    for j in range(k):
        for n in O[j]:
            digs, _ = period(n, p, T)
            ms[j].update(digs)
    comp = lambda c: Counter({9 - dd: cnt for dd, cnt in c.items()})
    if T % 2 == 0:
        for j in range(k):
            chk_mset.add(ms[j] == comp(ms[j]), "p=%d O_%d 9-замкнутость" % (p, j))
    else:
        for j in range(k):
            chk_mset.add(ms[(j + k // 2) % k] == comp(ms[j]), "p=%d O_%d 9-обмен" % (p, j))
    sumdig = [sum(ms[j].values()) for j in range(k)]
    tot = [sum(dd * cnt for dd, cnt in ms[j].items()) for j in range(k)]
    Sj = [sum(O[j]) for j in range(k)]
    chk_digsum.add(sum(Sj) == p * (p - 1) // 2, "p=%d Σ S_j" % p)
    for j in range(k):
        chk_digsum.add((9 * Sj[j]) % p == 0, "p=%d j=%d 9S_j/p" % (p, j))
        chk_digsum.add(tot[j] == T * (9 * Sj[j] // p), "p=%d j=%d tot" % (p, j))
    emit("  p=%-5d T=%-4d k=%d: Σ элементов S_j по орбитам: %s; сумма цифр на числитель 9S_j/p: %s" %
         (p, T, k, Sj, [9 * s // p for s in Sj]))

chk_tel.line()
chk_comp.line()
chk_refl.line()
chk_shift.line()
chk_shift_odd.line()
chk_mset.line()
chk_lema.line()
chk_digsum.line()

# --- k=2: X_j = (b+1)(Re B, Im B),  B = B_{1,ψ4}, ψ4(g)=i
emit("")
emit("  k=2: X(g^0) = 11*Re B_{1,ψ4},  X(g^1) = 11*Im B_{1,ψ4},  ψ4(g)=i (T чётно).")
chk_k2 = Chk("B4: k=2 Re/Im B_1,ψ4 (T чётно)")
chk_k2odd = Chk("B4: k=2 Re/Im B_1,ψ4 (T нечётно)")
k2T_even = k2T_odd = 0
for p in primes_upto(2000):
    if p in (2, 5, 3):
        continue
    T, k = kof(p)
    if k != 2:
        continue
    g = primitive_root(p)
    ind = ind_table(p, g)
    B = sum((1j) ** (ind[r] % 4) * r for r in range(1, p)) / p
    X0 = xval(period(1, p, T)[0])
    X1 = xval(period(g, p, T)[0])
    if T % 2 == 0:
        k2T_even += 1
        chk_k2.add(abs(X0 - 11 * B.real) < 1e-6 and abs(X1 - 11 * B.imag) < 1e-6,
                   "p=%d X=(%d,%d) B=(%.3f,%.3f)" % (p, X0, X1, 11 * B.real, 11 * B.imag))
    else:
        k2T_odd += 1
        chk_k2odd.add(abs(X0 - 11 * B.real) < 1e-6 and abs(X1 - 11 * B.imag) < 1e-6,
                      "p=%d" % p)
chk_k2.line()
chk_k2odd.line()
emit("  k=2 с чётным T: %d праймов p<2000 --- формула подтверждена; с нечётным T: %d ---"
     " совпадений %d из %d (формула НЕ выполняется: κ не определён)." %
     (k2T_even, k2T_odd, chk_k2odd.ok, k2T_odd))

# --- k=3: X0-X1+X2 = -(b+1)h и u,v-формулы
emit("")
emit("  k=3: X(1)-X(g)+X(g²) = -11h; X(1)=11(2u-h)/3, X(g)=11(v+(u+h)/3), X(g²)=11(v-(u+h)/3);")
emit("  u=Re B_{1,ψ6}, v=Im B_{1,ψ6}/√3, ψ6(g)=ζ6, h=h₋(-p)=-(1/p)Σ(r/p)r.")
chk_k3 = Chk("B4: k=3 X-комбинация -11h")
chk_k3uv = Chk("B4: k=3 u,v-формулы (T%4=2)")
chk_k3zero = Chk("B4: k=3 X=0 (T%4=0)")
k3n = k3e = k3z = 0
for p in primes_upto(3000):
    if p in (2, 5):
        continue
    T, k = kof(p)
    if k != 3:
        continue
    g = primitive_root(p)
    ind = ind_table(p, g)
    z6 = cmath.exp(1j * pi / 3)
    B = sum(z6 ** (ind[r] % 6) * r for r in range(1, p)) / p
    u, v = B.real, B.imag / math.sqrt(3)
    hs = sum(r if pow(r, (p - 1) // 2, p) == 1 else -r for r in range(1, p))
    h = -(hs // p)
    X0 = xval(period(1, p, T)[0])
    X1 = xval(period(g, p, T)[0])
    X2 = xval(period(g * g % p, p, T)[0])
    chk_k3.add(X0 - X1 + X2 == -11 * h, "p=%d X=(%d,%d,%d) h=%d" % (p, X0, X1, X2, h))
    k3n += 1
    if T % 4 == 0:
        k3z += 1
        chk_k3zero.add(X0 == X1 == X2 == 0, "p=%d X=(%d,%d,%d)" % (p, X0, X1, X2))
    else:
        k3e += 1
        chk_k3uv.add(abs(X0 - 11 * (2 * u - h) / 3) < 1e-6 and
                     abs(X1 - 11 * (v + (u + h) / 3)) < 1e-6 and
                     abs(X2 - 11 * (v - (u + h) / 3)) < 1e-6,
                     "p=%d X=(%d,%d,%d) u=%.3f v=%.3f h=%d" % (p, X0, X1, X2, u, v, h))
        chk_k3uv.add(abs(u - round(u)) < 1e-9 and abs(v - round(v)) < 1e-9, "p=%d u,v не целые" % p)
chk_k3.line()
chk_k3uv.line()
chk_k3zero.line()
emit("  k=3 p<3000: всего %d (в т.ч. T%%4=2: %d --- нетривиальный X; T%%4=0: %d --- X=0, h=0)." %
     (k3n, k3e, k3z))
# k=3 расписание по p mod 12
mods = {}
for p in primes_upto(3000):
    if p in (2, 5):
        continue
    T, k = kof(p)
    if k == 3:
        mods.setdefault(p % 12, []).append((p, T % 4))
emit("  k=3 p<3000 по p mod 12: " +
     "; ".join("%d: %d шт. (T%%4=%s)" % (m, len(v), sorted({t for _, t in v}))
               for m, v in sorted(mods.items())) +
     " --- в отличие от k3_numerator_report (там только p≡7 mod 12),")
emit("  есть ВЕТВЬ p≡1 mod 12 (T≡0 mod 4, X≡0, h=0): 349, 421, 457, ...")

# --- ОБЩАЯ ГИПОТЕЗА: Σ_j ψ(g^j)X(g^j) = (b+1)B_{1,ψκ}
emit("")
emit("  ОБЩАЯ ГИПОТЕЗА (T чётно): Σ_j ψ(g^j) X(g^j) = 11*B_{1,ψ̃},")
emit("  где ψ --- любой характер mod p, а ψ̃ --- единственный характер с ψ̃(g)=ψ(g),")
emit("  ψ̃(10)=-1 (при чётном T он же задаётся формулой ψ̃(x)=ψ(g^{j(x)})·(-1)^{i(x)}).")
emit("  Проверка: ψ = ψ_m(x)=ζ_m^{ind(x) mod m} для m ∈ {2,k,2k} (m | p-1).")
chk_gen = Chk("B4: Σ χX = (b+1)B (T чётно)")
chk_gen_odd = Chk("B4: то же при T нечётно (ожидается провал)")
gen_even = gen_odd = 0
for p, d in b1.items():
    T, k, g, O = d["T"], d["k"], d["g"], d["O"]
    ind = ind_table(p, g)
    # κ(x) = (-1)^i, x = g^j 10^i: i-таблица
    pow10 = {}
    v = 1
    for s in range(T):
        pow10[v] = s
        v = v * 10 % p
    kap = [1] * p
    ok_kap = True
    for x in range(1, p):
        j = ind[x] % k
        y = x * pow(g, -j, p) % p
        if y not in pow10:
            ok_kap = False
            break
        kap[x] = -1 if pow10[y] % 2 == 1 else 1
    assert ok_kap, "p=%d: κ не определён (T нечётно)" % p
    Xj = [xval(period(pow(g, j, p), p, T)[0]) for j in range(k)]
    mlist = sorted({1, 2, k} | ({2 * k} if (p - 1) % (2 * k) == 0 else set()))
    for m in mlist:
        if (p - 1) % m != 0:
            continue
        zm = cmath.exp(2j * pi / m)
        lhs = sum(zm ** (j % m) * Xj[j] for j in range(k))
        rhs = 11 * sum(zm ** ((ind[r] % k) % m) * kap[r] * r for r in range(1, p)) / p
        if m != 1:
            emit("      p=%-5d m=%-2d T%%2=%d:  Σ ψ(g^j)X(g^j) = %-10s  11·B_{1,ψ̃} = %-10s  %s" %
                 (p, m, T % 2, ("%.4f" % lhs.real).rstrip("0").rstrip("."),
                  ("%.4f" % rhs.real).rstrip("0").rstrip("."),
                  "OK" if abs(lhs - rhs) < 1e-6 else "fail"))
        if T % 2 == 0:
            gen_even += 1
            chk_gen.add(abs(lhs - rhs) < 1e-6, "p=%d m=%d lhs=%.4f rhs=%.4f" % (p, m, lhs.real, rhs.real))
        else:
            gen_odd += 1
            chk_gen_odd.add(abs(lhs - rhs) < 1e-6, "p=%d m=%d" % (p, m))
chk_gen.line()
emit("  проверено случаев (p,ψ): T чётно --- %d, T нечётно --- %d." % (gen_even, gen_odd))
chk_gen_odd.line()

# ============================================================ B5. СТАТИСТИКА

def spf_sieve(n):
    spf = list(range(n + 1))
    i = 2
    while i * i <= n:
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


emit("\n[B5] СТАТИСТИКА k(p) для p < %d (база 10, p≠2,5)." % LIM)
emit("  (k = (p-1)/ord_p(10); считается точным факторингом p-1 решетом SPF.)")
spf = spf_sieve(LIM)

def kof_fast(p):
    n = p - 1
    o = n
    while n > 1:
        q = spf[n]
        while n % q == 0 and o % q == 0 and pow(10, o // q, p) == 1:
            o //= q
        while n % q == 0:
            n //= q
    return o, (p - 1) // o

cnt = {}
tot = 0
oddT = {}
for p in primes_upto(LIM):
    if p in (2, 5):
        continue
    T, k = kof_fast(p)
    cnt[k] = cnt.get(k, 0) + 1
    tot += 1
    oddT.setdefault(k, 0)
    if T % 2 == 1:
        oddT[k] += 1
emit("  всего праймов p≠2,5: %d" % tot)
emit("  k       число     доля(%% от tot)   из них T нечётно")
for k in sorted(cnt):
    if k <= 10 or k in (11, 12, 16, 17, 20, 24, 25, 28, 30, 33, 34, 44, 54, 92):
        emit("  %-6d %-9d %-14.4f %d" % (k, cnt[k], 100.0 * cnt[k] / tot, oddT[k]))
frac = lambda *ks: sum(cnt.get(x, 0) for x in ks) / tot
emit("  доли: k=1: %.4f; k=2: %.4f; k=3: %.4f; k=4: %.4f; k>=5: %.4f" %
     (frac(1), frac(2), frac(3), frac(4), sum(v for kk, v in cnt.items() if kk >= 5) / tot))
if 2 in cnt and 3 in cnt:
    emit("  СРАВНЕНИЕ: k=2 --- %d (%.4f); k=3 --- %d (%.4f); k=2/k=3 = %.3f  =>  3-и РЕЖЕ 2-х: %s" %
         (cnt[2], frac(2), cnt[3], frac(3), cnt[2] / cnt[3], "ДА" if cnt[3] < cnt[2] else "НЕТ"))
# разбиения
split2 = {1: 0, 3: 0}
split3 = {}
split4T = {0: 0, 1: 0}
for p in primes_upto(LIM):
    if p in (2, 5):
        continue
    T, k = kof_fast(p)
    if k == 2:
        split2[p % 4] = split2.get(p % 4, 0) + 1
    if k == 3:
        split3[p % 12] = split3.get(p % 12, 0) + 1
    if k == 4:
        split4T[T % 2] += 1
emit("  k=2: p≡1 mod 4 (T чётно, δ=0): %d; p≡3 mod 4 (T нечётно, δ=1): %d" %
     (split2.get(1, 0), split2.get(3, 0)))
emit("  k=3 по p mod 12: %s" % ", ".join("%d: %d" % (m, c) for m, c in sorted(split3.items())))
emit("  k=4: T чётно (δ=0): %d; T нечётно (δ=2): %d" % (split4T[0], split4T[1]))
# проверка: при нечётном k все T чётны
bad_odd = sum(v for kk, v in oddT.items() if kk % 2 == 1)
emit("  контроль: праймов с нечётным k и нечётным T: %d (должно быть 0)" % bad_odd)

# ============================================================ B6. ИТОГ

emit("")
emit("=" * 78)
emit("B6. ИТОГ (счётчики проверок; bad=0 --- все пройдены).")
tot_ok = tot_bad = 0
for ch in [chk1, chk2, chk3, chk3b, chk3c, chk3d, chk3e, chk_tel, chk_comp, chk_refl,
           chk_shift, chk_shift_odd, chk_mset, chk_k2, chk_k3, chk_k3uv,
           chk_k3zero, chk_gen, chk_lema, chk_digsum]:
    tot_ok += ch.ok
    tot_bad += ch.bad
emit("  суммарно проверок (без заведомо ожидаемых провалов при T нечётном): ok=%d bad=%d" %
     (tot_ok, tot_bad))
emit("  [информ.] общая гипотеза при T НЕчётном: совпало %d из %d случаев (тождество" %
     (chk_gen_odd.ok, chk_gen_odd.ok + chk_gen_odd.bad))
emit("  выведено для чётного T; при нечётном T знак (-1)^i не факторизуется через x).")
emit("  [информ.] k=2 формула Re/Im B_{1,ψ4} при T НЕчётном: совпало %d из %d случаев." %
     (chk_k2odd.ok, k2T_odd))
emit("  время прогона: %.1f с" % (time.time() - T0))
emit("")
emit("Файл сгенерирован k_orbits.py; числа воспроизводимы повторным запуском.")

OUT.write_text("\n".join(LINES) + "\n", encoding="utf-8")
print("\n[written] %s" % OUT)
