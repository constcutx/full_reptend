#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sym13.py --- SYM-13: чередование орбит для k=2 (2-й рептенд) и два вида симметрии.

Задача: численно зафиксировать для простых p с ord_p(10)=(p-1)/2 (k=2, half-period,
база 10) структуру двух орбит дробей n/p, «чередование орбит» вдоль цепочек
умножения и ДВА ВИДА СИММЕТРИИ отражения n <-> p-n в зависимости от p mod 4.

ВСЕ числа, попадающие в отчёт sym13_research.md / sym13_fragment.tex,
вычисляются ЭТИМ прогоном (никаких внешних данных).

Блоки:
  B1. Список k=2 праймов p<300 (проверка подсказки (13,67,107,157,191,197,199)).
  B2. Орбиты A=<10> (квадратичные вычеты) и B (невычеты): инварианты, -1.
  B3. 1/13 подробно: таблицы n=1..12 (орбита, период, остатки), цепочки
      умножения (m=2,7 из B; m=4 из A) --- чередование орбит.
  B4. Универсальные проверки для ВСЕХ k=2 p<300 и ВСЕХ n:
      S1 отражение n->p-n: сохраняет/меняет орбиту (тип I/II);
      S2 поразрядный 9-комплемент (registr 12xxx / os_dn_comp);
      S3 Теорема H (os_nine_sym) при чётном T; при нечётном T половинного
         комплемента нет (перебор h);
      S4 мультимножества цифр орбит: 9-замкнутость (тип I) / обмен (тип II);
      S5 цепочка n_{j+1}=m*n_j (m из B): чередование орбит; n_{j+T}=p-n_j.
  B5. Подробные пары: тип I (13, 89, 157, 197, 293) и тип II (67, 107, 191, 199).
  B6. Сводная таблица для LaTeX + полный период 1/13.
  B7. Статистика проверок.

Запуск:  python3 sym13.py   (пишет sym13_results.txt рядом с собой).
"""

import sys
import time
from math import isqrt
from pathlib import Path

OUT = Path(__file__).resolve().parent / "sym13_results.txt"
LINES = []

def emit(s=""):
    LINES.append(s)
    print(s)

# ---------------------------------------------------------------- утилиты

def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(2, n + 1) if sieve[i]]

def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f

def ord_mod(b, p):
    """Точный порядок b mod p (p простое, p не делит b)."""
    o = p - 1
    for q in factor(p - 1):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o

def period(n, p, T):
    """T цифр периода n/p (длинное деление) и остатки r_i."""
    digs, rests = [], []
    r = n % p
    for _ in range(T):
        rests.append(r)
        d = (10 * r) // p
        digs.append(d)
        r = (10 * r) % p
    assert r == n % p
    return digs, rests

def pstr(digs):
    return "".join(str(d) for d in digs)

# ---------------------------------------------------------------- B1

PMAX = 300
primes = [p for p in primes_upto(PMAX) if p not in (2, 5)]
k2_all = [p for p in primes if ord_mod(10, p) == (p - 1) // 2]
k2 = [p for p in k2_all if p != 3]   # p=3 --- вырожденный: 10=1 (mod 3), T=1

GUESS = [13, 67, 107, 157, 191, 197, 199]

emit("=" * 78)
emit("SYM-13 --- k=2 (half-period, ord_p(10)=(p-1)/2), база 10")
emit("run: %s   python: %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), sys.version.split()[0]))
emit("=" * 78)

emit("\n[B1] Простые p<300 с ord_p(10)=(p-1)/2  (k=2, half-period):")
emit("  всего формально: %d (включая вырожденный p=3: 10=1 (mod 3), T=1 ---" % len(k2_all))
emit("  тривиальный период '3'; исключён из таблиц как вырожденный).")
emit("  невырожденных k=2: %d" % len(k2))
emit("  список: %s" % ", ".join(map(str, k2)))
g1 = [p for p in k2 if p % 4 == 1]
g3 = [p for p in k2 if p % 4 == 3]
emit("  p=1 (mod 4): %s  (%d шт.)" % (", ".join(map(str, g1)), len(g1)))
emit("  p=3 (mod 4): %s  (%d шт.)" % (", ".join(map(str, g3)), len(g3)))
emit("  проверка подсказки: все из %s в списке? %s" % (GUESS, all(p in k2 for p in GUESS)))
extra = [p for p in k2 if p not in GUESS]
emit("  ПРОПУЩЕНЫ в подсказке (%d): %s" % (len(extra), ", ".join(map(str, extra))))
emit("  поправка к группировке: 157 mod 4 = %d, поэтому 157 --- тип I (как 13, 197),"
     % (157 % 4))
emit("  а к типy II <300 относятся: %s." % ", ".join(map(str, g3)))
k2_1000 = [p for p in primes_upto(1000) if p not in (2, 5) and p != 3
           and ord_mod(10, p) == (p - 1) // 2]
emit("  (контекст: до 1000 --- %d невырожденных таких простых)" % len(k2_1000))

# контекст: сколько простых p<300 имеют (10/p)=+1 (ord | (p-1)/2) и проверка
# соседних «похожих» простых, НЕ являющихся k=2.
chi10 = [p for p in primes if pow(10, (p - 1) // 2, p) == 1]
emit("  контекст: (10/p)=+1 (ord | (p-1)/2) для %d простых p<300; k=2 --- строгая" % len(chi10))
emit("  подпоследовательность (%d из %d); остальные имеют ord < (p-1)/2." % (len(k2_all), len(chi10)))
for q in (239,):
    o = ord_mod(10, q)
    emit("  контроль-исключение: ord_%d(10)=%d, k=(p-1)/ord=%d --- НЕ k=2 (10^{%d}=1, но"
         % (q, o, (q - 1) // o, (q - 1) // 2))
    emit("    порядок падает до %d; (10/%d)=%d, так что ord | (p-1)/2, но не равен ему)."
         % (o, q, 1 if pow(10, (q - 1) // 2, q) == 1 else -1))

# ---------------------------------------------------------------- B2

emit("\n[B2] Орбиты каждого k=2 прайма p<300;  A=<10> (орбита 1), B = дополнение:")
emit("  p  mod4  T=(p-1)/2  |A|=|B|  A=QR?  -1 in A?  a^T=1/all A  m^T=-1/all B  период 1/p")
orbits = {}
info = {}
for p in k2:
    T = (p - 1) // 2
    A = sorted({pow(10, i, p) for i in range(T)})
    B = sorted(set(range(1, p)) - set(A))
    QR = {a * a % p for a in range(1, p)}
    okA = (set(A) == QR and len(A) == T and len(B) == T)
    minus1_in_A = (p - 1) in A
    ok_a = all(pow(a, T, p) == 1 for a in A)
    ok_b = all(pow(b, T, p) == p - 1 for b in B)
    digs, _ = period(1, p, T)
    orbits[p] = (A, B, QR)
    info[p] = dict(T=T, A=A, B=B, minus1_in_A=minus1_in_A, digs=digs)
    emit("  %3d  %d    %3d       %3d/%3d  %s   %s      %s           %s         %s"
         % (p, p % 4, T, len(A), len(B), "да" if okA else "НЕТ",
            "да" if minus1_in_A else "нет",
            "да" if ok_a else "НЕТ", "да" if ok_b else "НЕТ", pstr(digs[:12]) + ("..." if T > 12 else "")))
emit("  контроль: A = QR-множеству, |A|=|B|=T, a^T=1, b^T=-1 --- для всех %d праймов." % len(k2))

# ---------------------------------------------------------------- B3

emit("\n[B3] 1/13 подробно (p=13, T=6, k=2):")
p = 13
A, B, QR = orbits[p]
emit("  орбита 1 A = <10> = {%s}   (= квадратичные вычеты)" % ", ".join(map(str, A)))
emit("  орбита 2 B = {%s}  (невычеты)" % ", ".join(map(str, B)))
emit("  периоды всех 12 дробей n/13:")
emit("    n  орб  период   остатки r_i = n*10^i mod 13")
for n in range(1, 13):
    digs, rests = period(n, p, 6)
    orb = 1 if n in A else 2
    emit("    %2d   %d   %s   %s" % (n, orb, pstr(digs), ",".join(str(r) for r in rests)))
# чередование: цепочка умножения на m=2 (невычет), обратная m=7=2^{-1}, и m=4 (вычет)
for m in (2, 7, 4):
    chain, orbs_, pers = [], [], []
    x = 1
    for j in range(12):
        digs, _ = period(x, p, 6)
        chain.append(x)
        orbs_.append(1 if x in A else 2)
        pers.append(pstr(digs))
        x = (x * m) % p
    emit("  цепочка n_{j+1}=%d*n_j mod 13 (m=%s, %s):" % (m, m, "невычет (B)" if m in B else "вычет (A)"))
    emit("    n_j     : %s" % ", ".join("%2d" % v for v in chain))
    emit("    орбита  : %s" % ", ".join("%2d" % v for v in orbs_))
    emit("    период  : %s" % " ".join(pers))
    alt = all(orbs_[j + 1] != orbs_[j] for j in range(11))
    emit("    строгое чередование орбит (соседние --- из разных)? %s" % ("ДА" if alt else "нет"))
    if m in B:
        half = all(chain[j + 6] == p - chain[j] for j in range(6))
        comp = all(period(chain[j + 6], p, 6)[0] == [9 - d for d in period(chain[j], p, 6)[0]]
                   for j in range(6))
        lab = [orbs_[j + 6] == orbs_[j] for j in range(6)]
        emit("    сдвиг на T=6: n_{j+6} = 13-n_j? %s ; период(j+6)=9-комплемент? %s ; орбита та же? %s"
             % ("ДА" if half else "нет", "ДА" if comp else "нет", "ДА" if all(lab) else "нет"))
emit("  проверка классики: 1/13=0.(076923); 2/13=0.(153846); 3/13=0.(230769):")
emit("    1/13 = %s... ; 2/13 = %s... ; 3/13 = %s..."
     % (pstr(period(1, 13, 6)[0]) * 2, pstr(period(2, 13, 6)[0]) * 2, pstr(period(3, 13, 6)[0]) * 2))

emit("\n[B3b] Узор орбит по натуральному порядку n=1..p-1 (1=A=QR, 2=B=NQR);")
emit("  отражение n->p-n: палиндром (тип I) / анти-палиндром 1<->2 (тип II):")
pat_ok = 0
for p in k2:
    A, B, QR = orbits[p]
    seq = [1 if n in A else 2 for n in range(1, p)]
    rev = seq[::-1]
    if p % 4 == 1:
        okp = (seq == rev)
        kind = "палиндром"
    else:
        okp = (seq == [3 - x for x in rev])
        kind = "анти-палиндром (1<->2)"
    pat_ok += okp
    show = "".join(map(str, seq[:12])) + ("..." if p > 25 else "")
    emit("    p=%3d (mod4=%d): %s  %s? %s" % (p, p % 4, "".join(map(str, seq)) if p <= 31 else show,
                                              kind, "ДА" if okp else "НЕТ"))
emit("  контроль: узор-палиндром/анти-палиндром --- %d/%d праймов." % (pat_ok, len(k2)))

# ---------------------------------------------------------------- B4

emit("\n[B4] Универсальные проверки: все k=2 p<300, все n=1..p-1, база 10.")
cnt = dict(reflect_same=0, reflect_swap=0, comp_ok=0, comp_bad=0,
           H_ok=0, H_bad=0, H_na=0, H_odd_candidates=0,
           chain_alt_ok=0, chain_half_ok=0, multi_ok=0)
tex_rows = []
for p in k2:
    T = (p - 1) // 2
    A, B, QR = orbits[p]
    # S1: отражение и S2: комплемент
    same = 0
    for n in range(1, p):
        rn = (p - n) % p
        o1 = (n in A)
        o2 = (rn in A)
        if o1 == o2:
            cnt["reflect_same"] += 1
            same += 1
        else:
            cnt["reflect_swap"] += 1
        d1, _ = period(n, p, T)
        d2, _ = period((p - n) % p, p, T)
        if d2 == [9 - d for d in d1]:
            cnt["comp_ok"] += 1
        else:
            cnt["comp_bad"] += 1
    # S3: Теорема H (только чётное T)
    if T % 2 == 0:
        h = T // 2
        ok = True
        for n in range(1, p):
            d, _ = period(n, p, T)
            if any(d[i + h] != 9 - d[i] for i in range(h)):
                ok = False
        if ok:
            cnt["H_ok"] += (p - 1)
        else:
            cnt["H_bad"] += (p - 1)
    else:
        cnt["H_na"] += (p - 1)
        # нет h: перебор для n=1
        d, _ = period(1, p, T)
        found = [h for h in range(1, T) if all(d[(i + h) % T] == 9 - d[i] for i in range(T))]
        cnt["H_odd_candidates"] += len(found)
    # S4: мультимножества цифр орбит
    def mset(nums):
        m = {}
        for n in nums:
            for d in period(n, p, T)[0]:
                m[d] = m.get(d, 0) + 1
        return m
    mA, mB = mset(A), mset(B)
    mA9 = {9 - d: c for d, c in mA.items()}
    if T % 2 == 0:  # тип I: каждая орбита 9-замкнута
        if mA9 == mA and {9 - d: c for d, c in mB.items()} == mB:
            cnt["multi_ok"] += 1
    else:           # тип II: орбиты переходят друг в друга
        if mA9 == mB and {9 - d: c for d, c in mB.items()} == mA:
            cnt["multi_ok"] += 1
    # S5: цепочка по m = min(B): чередование и половинный сдвиг
    m = min(B)
    x = 1
    ch, orb = [], []
    for j in range(2 * T):
        ch.append(x)
        orb.append(1 if x in A else 2)
        x = (x * m) % p
    if all(orb[j + 1] != orb[j] for j in range(2 * T - 1)):
        cnt["chain_alt_ok"] += 1
    if all(ch[j + T] == p - ch[j] for j in range(T)):
        cnt["chain_half_ok"] += 1
    # строка для LaTeX-таблицы
    dg = info[p]["digs"]
    typ = "I" if T % 2 == 0 else "II"
    tex_rows.append((p, p % 4, T, ("чёт" if T % 2 == 0 else "нечёт"), typ,
                     ("да" if info[p]["minus1_in_A"] else "нет"),
                     pstr(dg[:15]) + ("\\ldots" if T > 15 else ""), T))

emit("  S1 отражение n->p-n:  сохраняет орбиту %d раз, меняет %d раз" % (cnt["reflect_same"], cnt["reflect_swap"]))
emit("  S2 поразрядный 9-комплемент d_i((p-n)/p)=9-d_i(n/p):  ok=%d, нарушений=%d"
     % (cnt["comp_ok"], cnt["comp_bad"]))
emit("  S3 Теорема H при чётном T:  проверено %d (n,p), нарушений=%d ; при нечётном T (T всегда нечётно): %d (n,p) не имеют половинного h (перебор h для n=1: подходящих %d)"
     % (cnt["H_ok"], cnt["H_bad"], cnt["H_na"], cnt["H_odd_candidates"]))
emit("  S4 мультимножества цифр орбит: ok=%d из %d праймов (тип I: 9-замкнутость каждой; тип II: обмен A<->B)"
     % (cnt["multi_ok"], len(k2)))
emit("  S5 чередование вдоль цепочки m=min(B): ok=%d из %d ; n_{j+T}=p-n_j: ok=%d из %d"
     % (cnt["chain_alt_ok"], len(k2), cnt["chain_half_ok"], len(k2)))
emit("  T чётно <=> p=1 (mod 4): %s" % all((((p - 1) // 2) % 2 == 0) == (p % 4 == 1) for p in k2))

# ---------------------------------------------------------------- B5

emit("\n[B5] Подробности для ключевых праймов.")
def detail(p):
    T = (p - 1) // 2
    A, B, QR = orbits[p]
    d1, r1 = period(1, p, T)
    dlast, _ = period(p - 1, p, T)
    o_last = 1 if (p - 1) in A else 2
    emit("  p=%d: p mod 4=%d, T=%d (%s), -1 in орбите %s, орбита(1)=1, орбита(p-1)=%d"
         % (p, p % 4, T, "чётно" if T % 2 == 0 else "НЕЧЁТНО",
            "1=A" if (p - 1) in A else "2=B", o_last))
    emit("    период 1/%d (T=%d): %s" % (p, T, pstr(d1)))
    emit("    период (%d-1)/%d   : %s" % (p, p, pstr(dlast)))
    if T % 2 == 0:
        h = T // 2
        ok = all(d1[i + h] == 9 - d1[i] for i in range(h))
        emit("    Теорема H: d_{i+%d}=9-d_i для 1/%d? %s" % (h, p, "ДА" if ok else "НЕТ"))
    else:
        found = [h for h in range(1, T) if all(d1[(i + h) % T] == 9 - d1[i] for i in range(T))]
        emit("    T нечётно: половинного комплемента нет (перебор h: найдено %d)" % len(found))
    same = sum(1 for n in range(1, p) if (n in A) == (((p - n) % p) in A))
    emit("    отражение n->p-n: сохраняет орбиту у %d/%d числителей, меняет у %d"
         % (same, p - 1, p - 1 - same))

for p in (13, 89, 157, 197, 293):
    detail(p)
emit("  ---")
for p in (67, 107, 191, 199):
    detail(p)
emit("  --- тип II, p=67: цепочка m=2 (2 in B), первые 12 шагов:")
p = 67
A, B, QR = orbits[p]
x = 1
for j in range(12):
    orb = 1 if x in A else 2
    dg, _ = period(x, p, 33)
    emit("    j=%2d  n_j=%2d  орбита=%d  период(33)=%s%s" % (j, x, orb, pstr(dg[:12]), "..."))
    x = (x * 2) % p
emit("    (n_{j+33} = 67-n_j и смена орбиты на полшаге --- проверено машинно в S5)")

# ---------------------------------------------------------------- B6

emit("\n[B6] Сводная таблица (для LaTeX): k=2, p<300")
emit("  p & p mod 4 & T & T чётно? & тип & -1 in <10>? & первые цифры 1/p & T")
for row in tex_rows:
    p_, m4, T, par, typ, m1, dg, Tl = row
    emit("  %d & %d & %d & %s & %s & %s & %s & %d" % (p_, m4, T, par, typ, m1, dg, Tl))

# ---------------------------------------------------------------- B7

emit("\n[B7] Итог: суммарные счётчики (0 нарушений = все проверки пройдены):")
emit("  S2 комплементарных пар (p,n): ok=%d bad=%d" % (cnt["comp_ok"], cnt["comp_bad"]))
emit("  S3 троек (p,n,h) Теоремы H: ok=%d bad=%d" % (cnt["H_ok"], cnt["H_bad"]))
emit("  S5 цепочек чередования: %d/%d" % (cnt["chain_alt_ok"], len(k2)))
emit("")
emit("Файл сгенерирован sym13.py; числа воспроизводимы повторным запуском.")

OUT.write_text("\n".join(LINES) + "\n", encoding="utf-8")
print("\n[written] %s" % OUT)
