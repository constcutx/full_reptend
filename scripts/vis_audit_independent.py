#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS-AUDIT — независимая проверка математики визуальных листов (13.09.2026).

Принцип независимости: никакой код генераторов листов (vis3_dlog.py, vis10_midy.py,
vis14_cayley.py, gp_beautiful.py, vis7_results_tree.py, vis5_sonify.py) не импортируется
и не копируется. Все числа пересчитываются с нуля; используются только stdlib + numpy
(FFT, полный перебор N=8) + fractions.Fraction (точные дроби).

Сверяемые артефакты (только как «эталон подписи», чтение):
  * ath/docs/final/wnw/visuals/vis3_meta.txt          (лист vis3_dlog7)
  * ath/research/vis10_midy_report.md                 (лист vis10_midy)
  * ath/research/vis14_report.md                      (лист vis14_cayley)
  * ath/research/gp_beautiful_report.md               (лист vis_gp_best)
  * ath/docs/final/wnw/MUSIC_DLOG.md                  (лист vis_music_dlog)
  * ath/docs/final/wnw/visuals/vis7_report.md         (лист vis7_results_tree)
  * источники: ath/docs/final/wnw/STATUS.md, ath/docs/verify_dft3_1e6.md,
    ath/docs/DFT3_STATUS.md, ath/docs/math_MASTER.md, ath/docs/ACHIEVEMENTS_20260913.md

Запуск:  python3 ath/research/vis_audit_independent.py
"""

import math
import os
import re
import time
from fractions import Fraction
from itertools import permutations

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
T0 = time.time()

CHECKS = []  # (sheet, name, expected_str, got_str, ok)


def check(sheet, name, expected, got, ok=None):
    if ok is None:
        ok = (expected == got)
    CHECKS.append((sheet, name, str(expected), str(got), bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {sheet} | {name} | exp={expected} | got={got}")
    return ok


def norm(s):
    for ch in ("\u00a0", "\u202f", "\u2009"):
        s = s.replace(ch, " ")
    return re.sub(r"\s+", " ", s)


def src_check(sheet, name, path, needles):
    """Проверка наличия числа/строки в файле-источнике (после нормализации пробелов)."""
    try:
        with open(os.path.join(ROOT, path), encoding="utf-8") as f:
            t = norm(f.read())
    except OSError as e:
        check(sheet, name + " [файл " + path + "]", True, "OSError: %s" % e, False)
        return
    hit = None
    for n in needles:
        if n in t:
            hit = n
            break
    check(sheet, name, True, ("найдено: " + hit) if hit else ("НЕ найдено: " + " | ".join(needles)),
          hit is not None)


# ---------------------------------------------------------------- утилиты с нуля

def sieve_bytes(n):
    s = bytearray(b"\x01") * n
    if n > 0:
        s[0] = 0
    if n > 1:
        s[1] = 0
    i = 2
    while i * i < n:
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n, i)))
        i += 1
    return s


def primes_below(n):
    s = sieve_bytes(n)
    return [i for i in range(n) if s[i]]


def factorize(m):
    f = {}
    d = 2
    while d * d <= m:
        while m % d == 0:
            f[d] = f.get(d, 0) + 1
            m //= d
        d += 1 if d == 2 else 2
    if m > 1:
        f[m] = f.get(m, 0) + 1
    return f


def carmichael(n):
    if n == 1:
        return 1
    lam = 1
    for p, e in factorize(n).items():
        if p == 2:
            pe = 1 if e <= 2 else 2 ** (e - 2)
        else:
            pe = (p - 1) * p ** (e - 1)
        lam = lam * pe // math.gcd(lam, pe)
    return lam


def order_mod(b, n):
    """минимальное d>=1: b^d = 1 (mod n), gcd(b,n)=1."""
    lam = carmichael(n)
    d = lam
    for q in factorize(lam):
        while d % q == 0 and pow(b, d // q, n) == 1:
            d //= q
    return d


def period_of(n, p, T):
    """T десятичных цифр периода дроби n/p (n>=1, gcd(p,10)=1), длинное деление."""
    r = n % p
    out = []
    for _ in range(T):
        r *= 10
        out.append(str(r // p))
        r %= p
    return "".join(out)


def dec_add(a, b):
    """сложение десятичных строк (ведущие нули — значимы)."""
    res = []
    carry = 0
    for x, y in zip(reversed(a), reversed(b)):
        s = int(x) + int(y) + carry
        res.append(str(s % 10))
        carry = s // 10
    if carry:
        res.append(str(carry))
    return "".join(reversed(res))


def cyc_left(s, k):
    k %= len(s)
    return s[k:] + s[:k]


def cycle(p, start=1):
    seq = [start]
    x = start
    while True:
        x = x * 10 % p
        if x == start:
            break
        seq.append(x)
    return seq


# ================================================================ VIS3 — vis3_dlog7
print("=" * 110)
print("VIS3 — лист vis3_dlog7 (эталон подписей: ath/docs/final/wnw/visuals/vis3_meta.txt)")
print("=" * 110)
S = "vis3_dlog7"

vals = [pow(10, j, 7) for j in range(6)]
check(S, "[А] 10^j mod 7, j=0..5", [1, 3, 2, 6, 4, 5], vals, vals == [1, 3, 2, 6, 4, 5])
check(S, "[А] 10^6 mod 7 = 1, ord_7(10) = 6", True,
      pow(10, 6, 7) == 1 and order_mod(10, 7) == 6)
check(S, "[А] 1000000 = 7*142857 + 1", 1000000, 7 * 142857 + 1)

digs = "".join(str(10 * pow(10, j, 7) // 7) for j in range(6))
check(S, "[А] цифры периода 1/7 = floor(10*r_j/7), r_j=10^j mod 7", "142857", digs, digs == "142857")

dlog7 = {pow(10, k, 7): k for k in range(6)}
check(S, "[Б] dlog_10(1..6) mod 7", [0, 2, 1, 4, 5, 3], [dlog7[n] for n in range(1, 7)])
check(S, "[Б] 10^{dlog(n)} ≡ n (mod 7) для n=1..6", True,
      all(pow(10, dlog7[n], 7) == n for n in range(1, 7)))

pos7 = [str(142857 * n).index("1") for n in range(1, 7)]
check(S, "[Б] позиция '1' в 142857·n", [0, 4, 5, 2, 1, 3], pos7, pos7 == [0, 4, 5, 2, 1, 3])
check(S, "[Б] позиция '1' = (−dlog) mod 6", True,
      all(pos7[n - 1] == (-dlog7[n]) % 6 for n in range(1, 7)))

prods = [142857 * n for n in range(1, 7)]
check(S, "[В] 142857·n, n=1..6", [142857, 285714, 428571, 571428, 714285, 857142], prods)
check(S, "[В] 142857·n == cyc_left('142857', dlog(n)), n=1..6", True,
      all(str(142857 * n) == cyc_left("142857", dlog7[n]) for n in range(1, 7)))
check(S, "[В] сдвиги {1:0, 2:2, 3:1, 4:4, 5:5, 6:3}", {1: 0, 2: 2, 3: 1, 4: 4, 5: 5, 6: 3},
      {n: dlog7[n] for n in range(1, 7)})


def dlog_full(p):
    T = order_mod(10, p)
    assert T == p - 1, "ожидался full reptend"
    dlog = {pow(10, k, p): k for k in range(T)}
    return T, dlog, period_of(1, p, T)


# --- p = 17
T17, dl17, P17 = dlog_full(17)
check(S, "[Д] p=17: ord_17(10) = 16 = p−1 (full reptend)", True, T17 == 16)
check(S, "[Д] p=17: 10^10 mod 17 = 2, dlog(2) = 10", True, pow(10, 10, 17) == 2 and dl17[2] == 10)
check(S, "[Д] p=17: 10^11 mod 17 = 3", 3, pow(10, 11, 17))
check(S, "[Д] p=17: dlog(1..6) = [0,10,11,4,7,5]", [0, 10, 11, 4, 7, 5], [dl17[n] for n in range(1, 7)])
check(S, "[Д] p=17: 10^k mod 17 (=n), k=dlog(n), n=1..6", [1, 2, 3, 4, 5, 6],
      [pow(10, dl17[n], 17) for n in range(1, 7)])
check(S, "[Д] p=17: период 1/17", "0588235294117647", P17, P17 == "0588235294117647")
pos17 = [i for i, c in enumerate(P17) if c == "1"]
check(S, "[Д] p=17: позиции '1' в периоде (2 шт.)", [10, 11], pos17, pos17 == [10, 11])
rows17 = {1: "0588235294117647", 2: "1176470588235294", 3: "1764705882352941",
          4: "2352941176470588", 5: "2941176470588235", 6: "3529411764705882"}
check(S, "[Д] p=17: строки (1/17)·n, n=1..6, == сдвиг на dlog(n)", True,
      all(period_of(n, 17, T17) == cyc_left(P17, dl17[n]) == rows17[n] for n in range(1, 7)))
check(S, "[Д] p=17: сплошной перебор n=1..16 — все сдвиги (16 различных)", True,
      all(period_of(n, 17, T17) == cyc_left(P17, dl17[n]) for n in range(1, 17))
      and len({period_of(n, 17, T17) for n in range(1, 17)}) == 16)
check(S, "[Д] p=17: 10^{dlog(n)} ≡ n для всех n=1..16", True,
      all(pow(10, dl17[n], 17) == n for n in range(1, 17)))

# --- p = 19
T19, dl19, P19 = dlog_full(19)
check(S, "[Д] p=19: ord_19(10) = 18 = p−1 (full reptend)", True, T19 == 18)
check(S, "[Д] p=19: 10^17 mod 19 = 2, dlog(2) = 17", True, pow(10, 17, 19) == 2 and dl19[2] == 17)
check(S, "[Д] p=19: 10^5 mod 19 = 3", 3, pow(10, 5, 19))
check(S, "[Д] p=19: dlog(1..6) = [0,17,5,16,2,4]", [0, 17, 5, 16, 2, 4], [dl19[n] for n in range(1, 7)])
check(S, "[Д] p=19: 10^k mod 19 (=n), k=dlog(n), n=1..6", [1, 2, 3, 4, 5, 6],
      [pow(10, dl19[n], 19) for n in range(1, 7)])
check(S, "[Д] p=19: период 1/19", "052631578947368421", P19, P19 == "052631578947368421")
pos19 = [i for i, c in enumerate(P19) if c == "1"]
check(S, "[Д] p=19: позиции '1' в периоде (2 шт.)", [5, 17], pos19, pos19 == [5, 17])
rows19 = {1: "052631578947368421", 2: "105263157894736842", 3: "157894736842105263",
          4: "210526315789473684", 5: "263157894736842105", 6: "315789473684210526"}
check(S, "[Д] p=19: строки (1/19)·n, n=1..6, == сдвиг на dlog(n)", True,
      all(period_of(n, 19, T19) == cyc_left(P19, dl19[n]) == rows19[n] for n in range(1, 7)))
check(S, "[Д] p=19: сплошной перебор n=1..18 — все сдвиги (18 различных)", True,
      all(period_of(n, 19, T19) == cyc_left(P19, dl19[n]) for n in range(1, 19))
      and len({period_of(n, 19, T19) for n in range(1, 19)}) == 18)
check(S, "[Д] p=19: 10^{dlog(n)} ≡ n для всех n=1..18", True,
      all(pow(10, dl19[n], 19) == n for n in range(1, 19)))

# ================================================================ VIS10 — vis10_midy
print("=" * 110)
print("VIS10 — лист vis10_midy (эталон: ath/research/vis10_midy_report.md)")
print("=" * 110)
S = "vis10_midy"

pr100 = primes_below(100)
check(S, "простых p<100 всего (2,5 — конечные дроби)", 25, len(pr100))
ev_pr, od_pr = [], []
for p in pr100:
    if p in (2, 5):
        continue
    if order_mod(10, p) % 2 == 0:
        ev_pr.append(p)
    else:
        od_pr.append(p)
check(S, "§1: простые p<100 с чётным T — 13 (список листа)",
      [7, 11, 13, 17, 19, 23, 29, 47, 59, 61, 73, 89, 97], ev_pr)
check(S, "§4.4: простые p<100 с нечётным T — 10 (список листа)",
      [3, 31, 37, 41, 43, 53, 67, 71, 79, 83], od_pr)

exp_midy = {
    11: ("0", "9"),
    7: ("142", "857"),
    13: ("076", "923"),
    73: ("0136", "9863"),
    17: ("05882352", "94117647"),
    19: ("052631578", "947368421"),
    23: ("04347826086", "95652173913"),
    29: ("03448275862068", "96551724137931"),
    89: ("0112359550561797752808", "9887640449438202247191"),
    47: ("02127659574468085106382", "97872340425531914893617"),
    59: ("01694915254237288135593220338", "98305084745762711864406779661"),
    61: ("016393442622950819672131147540", "983606557377049180327868852459"),
    97: ("010309278350515463917525773195876288659793814432",
         "989690721649484536082474226804123711340206185567"),
}
npass13 = 0
print("  %-4s %-4s %-4s  %s" % ("p", "T", "m", "A | B  ->  A+B"))
for p in ev_pr:
    T = order_mod(10, p)
    m = T // 2
    P = period_of(1, p, T)
    A, B = P[:m], P[m:]
    s = dec_add(A, B)
    ea, eb = exp_midy[p]
    row_ok = (A == ea and B == eb and s == "9" * m and pow(10, m, p) == p - 1
              and all(int(A[i]) + int(B[i]) == 9 for i in range(m)))
    npass13 += int(row_ok)
    print("  %-4d %-4d %-4d  %s | %s  ->  %s  (10^m mod p = %d = p−1: %s)"
          % (p, T, m, A, B, s, pow(10, m, p), pow(10, m, p) == p - 1))
    check(S, "p=%d (T=%d, m=%d): строки A|B из §1 + A+B=9..9 + поцифровое + 10^m≡−1" % (p, T, m),
          True, row_ok)
check(S, "§1: все 13 строк таблицы подтверждены (13/13)", 13, npass13)

# --- составные N < 100 (контрольная «красная» серия)
sb100 = sieve_bytes(100)
comp_even100 = []
for N in range(2, 100):
    if math.gcd(N, 10) != 1 or sb100[N]:
        continue
    if order_mod(10, N) % 2 == 0:
        comp_even100.append(N)
check(S, "§4.4: составных N<100 c чётным T — 12 (список листа)",
      [21, 33, 39, 49, 51, 57, 63, 69, 77, 87, 91, 99], comp_even100)
holders, violators, mism100 = [], [], 0
for N in comp_even100:
    T = order_mod(10, N)
    m = T // 2
    P = period_of(1, N, T)
    A, B = P[:m], P[m:]
    midi = (dec_add(A, B) == "9" * m)
    crit = (pow(10, m, N) + 1) % N == 0
    mism100 += int(midi != crit)
    (holders if midi else violators).append(N)
check(S, "§4.4: Миди при N<100 держат ровно 49, 77, 91", [49, 77, 91], holders)
check(S, "§4.4: нарушители при N<100 — остальные 9", [21, 33, 39, 51, 57, 63, 69, 87, 99], violators)
check(S, "§4.4: критерий N | 10^m+1 ⟺ A+B=9..9 (N<100), расхождений", 0, mism100)
P21 = period_of(1, 21, 6)
check(S, "§4.4: пример 1/21: период 047619, 047+619", ("047619", "666"),
      (P21, dec_add(P21[:3], P21[3:])))
P63 = period_of(1, 63, 6)
check(S, "§4.4: пример 1/63: период 015873, 015+873", ("015873", "888"),
      (P63, dec_add(P63[:3], P63[3:])))

# --- сплошной контроль: простые p<10000 (A+B и поцифровое) и p<100000 (10^{T/2}≡−1)
t1 = time.time()
pr10k = primes_below(10000)
ord10k = {p: order_mod(10, p) for p in pr10k}
ev10k = [p for p in pr10k if p not in (2, 5) and ord10k[p] % 2 == 0]
check(S, "§5: простых p<10000 c чётным T — 819", 819, len(ev10k))
bad_ab = bad_dw = 0
for p in ev10k:
    T = ord10k[p]
    m = T // 2
    P = period_of(1, p, T)
    A, B = P[:m], P[m:]
    if dec_add(A, B) != "9" * m:
        bad_ab += 1
    if any(int(A[i]) + int(B[i]) != 9 for i in range(m)):
        bad_dw += 1
check(S, "§5: p<10000, A+B = 10^m−1 — нарушений 0 (819 простых)", 0, bad_ab)
check(S, "§5: p<10000, поцифровое d_i+d_{i+m}=9 — нарушений 0", 0, bad_dw)
print("  ... p<10000: %.1f с" % (time.time() - t1))

t1 = time.time()
pr100k = primes_below(100000)
ord100k = {p: order_mod(10, p) for p in pr100k}
ev100k = [p for p in pr100k if p not in (2, 5) and ord100k[p] % 2 == 0]
check(S, "§5: простых p<100000 c чётным T — 6394", 6394, len(ev100k))
bad_half = sum(1 for p in ev100k if pow(10, ord100k[p] // 2, p) != p - 1)
check(S, "§5: p<100000, 10^{T/2} ≡ −1 (mod p) — нарушений 0 (6394 простых)", 0, bad_half)
print("  ... p<100000: %.1f с" % (time.time() - t1))

# --- сплошной контроль: составные N<10000, критерий N | 10^m + 1
t1 = time.time()
sb10k = sieve_bytes(10000)
comp_all = []
for N in range(2, 10000):
    if math.gcd(N, 10) != 1 or sb10k[N]:
        continue
    T = order_mod(10, N)
    if T % 2 == 0:
        comp_all.append((N, T))
check(S, "§5: составных N<10000 c чётным T — 2399", 2399, len(comp_all))
mism2 = 0
for N, T in comp_all:
    m = T // 2
    P = period_of(1, N, T)
    A, B = P[:m], P[m:]
    if (dec_add(A, B) == "9" * m) != ((pow(10, m, N) + 1) % N == 0):
        mism2 += 1
check(S, "§5: критерий N | 10^m+1 ⟺ A+B=9..9 (все N<10000), расхождений", 0, mism2)
print("  ... составные N<10000: %.1f с" % (time.time() - t1))

# ================================================================ VIS14 — vis14_cayley
print("=" * 110)
print("VIS14 — лист vis14_cayley (эталон: ath/research/vis14_report.md)")
print("=" * 110)
S = "vis14_cayley"

exp_ord7 = {7: 6, 13: 6, 17: 16, 19: 18, 23: 22, 29: 28, 31: 15}
got_ord7 = {p: order_mod(10, p) for p in exp_ord7}
check(S, "ord_p(10) для p=7,13,17,19,23,29,31", exp_ord7, got_ord7, got_ord7 == exp_ord7)

pr200 = [p for p in primes_below(200) if p not in (2, 5)]
check(S, "простых p<200 (π(200)=46; рабочих p∉{2,5} — 44)", (46, 44),
      (len(primes_below(200)), len(pr200)), (len(primes_below(200)), len(pr200)) == (46, 44))
full = [p for p in pr200 if order_mod(10, p) == p - 1]
exp_full = [7, 17, 19, 23, 29, 47, 59, 61, 97, 109, 113, 131, 149, 167, 179, 181, 193]
check(S, "full reptend p<200: 17 штук (список листа / OEIS A001913)", exp_full, full)
check(S, "доля full reptend: 17/46 = 36.96% и 17/44 = 38.64%", (round(17 / 46, 6), round(17 / 44, 6)),
      (round(len(full) / len(primes_below(200)), 6), round(len(full) / len(pr200), 6)),
      len(full) == 17 and len(pr200) == 44 and len(primes_below(200)) == 46)
half = [p for p in pr200 if order_mod(10, p) == (p - 1) // 2]
exp_half = [3, 13, 31, 43, 67, 71, 83, 89, 107, 151, 157, 163, 191, 197, 199]
check(S, "ord = (p−1)/2: 15 простых (список листа)", exp_half, half)

check(S, "цикл p=7: 1→3→2→6→4→5→1", [1, 3, 2, 6, 4, 5], cycle(7))
check(S, "цикл p=13: 1→10→9→12→3→4→1", [1, 10, 9, 12, 3, 4], cycle(13))
check(S, "цикл p=17: длина 16", 16, len(cycle(17)))
check(S, "цикл p=19: длина 18", 18, len(cycle(19)))
check(S, "цикл p=31 (15 элементов, как в §«Панель (д)»)",
      [1, 10, 7, 8, 18, 25, 2, 20, 14, 16, 5, 19, 4, 9, 28], cycle(31))
check(S, "p=13: серая половина 2·⟨10⟩ = {2,5,6,7,8,11}", {2, 5, 6, 7, 8, 11},
      {2 * x % 13 for x in cycle(13)})

# ================================================================ GP2 — vis_gp_best
print("=" * 110)
print("GP2 — лист vis_gp_best (эталон: ath/research/gp_beautiful_report.md)")
print("=" * 110)
S = "gp_beautiful"

rows15 = [
    (3, 1, 1, 3, 3), (7, 1, 3, 1, 3), (11, 2, 1, 9, 4), (19, 2, 5, 5, 4),
    (47, 2, 6, 2, 4), (31, 2, 7, 3, 4), (23, 2, 8, 4, 4), (13, 2, 9, 7, 4),
    (29, 2, 13, 3, 5), (43, 2, 14, 2, 5), (17, 2, 15, 5, 5), (41, 2, 18, 2, 5),
    (37, 2, 26, 2, 5), (59, 2, 41, 1, 5), (53, 2, 47, 1, 5),
]
check(S, "§3: ТОП-15 — по одному на каждое простое p<60, p∤10", 15, len(rows15))

ident_ok, score_ok = True, True
for (p, t, r, A, sc) in rows15:
    if Fraction(A, 10 ** t - r) != Fraction(1, p):
        ident_ok = False
    if len(str(A)) + t + len(str(r)) != sc:
        score_ok = False
check(S, "§3: 1/p = A/(10^t − r) точно (Fraction) — все 15 строк", True, ident_ok)
check(S, "§3: score = цифры(A) + t + цифры(r) — все 15 строк", True, score_ok)

for i, (p, t, r, A, sc) in enumerate(rows15[:3]):
    check(S, "§3 ТОП-%d: %d/(10^%d − %d) = 1/%d" % (i + 1, A, t, r, p), True,
          Fraction(A, 10 ** t - r) == Fraction(1, p))

# --- точная сходимость: 1/p − S_K = q^{K+1}/p (Fraction; q = r/10^t)
conv_ok = True
for (p, t, r, A, sc) in rows15:
    q = Fraction(r, 10 ** t)
    base = Fraction(A, 10 ** t)
    for K in (0, 1, 2, 5, 10, 30):
        S_K = sum((base * q ** k for k in range(K + 1)), Fraction(0))
        if Fraction(1, p) - S_K != Fraction(1, p) * q ** (K + 1):
            conv_ok = False
check(S, "сходимость: |1/p − S_K| = q^{K+1}/p точно (все 15, K=0,1,2,5,10,30)", True, conv_ok)

# числовой пример «S12» из STATUS (vis_gp_1p7): 1/7 = Σ 14·2^k/10^{2(k+1)}
err7 = float(Fraction(1, 7) * Fraction(2, 100) ** 13)
check(S, "пример (vis_gp_1p7): ошибка S₁₂ для 1/7 = q¹³/7 = 1.17e−23", True,
      abs(err7 - 1.17e-23) / 1.17e-23 < 0.01)

# --- счётчики §2.1: #(p,t) = floor((10^t−1)/p), всего 1 886 014
win_primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59]
per_p = {p: sum((10 ** t - 1) // p for t in range(1, 7)) for p in win_primes}
total = sum(per_p.values())
exp_per_p = {2: 555549, 3: 370368, 5: 222216, 7: 158727, 11: 101007, 13: 85467,
             17: 65356, 19: 58477, 23: 48306, 29: 38311, 31: 35840, 37: 30028,
             41: 27098, 43: 25837, 47: 23638, 53: 20960, 59: 18829}
check(S, "§2.1: Σ#(p,t) для p<60, t≤6", 1886014, total, total == 1886014)
check(S, "§2.1: суммы по каждому p (17 значений таблицы)", exp_per_p, per_p, per_p == exp_per_p)
row7 = [(10 ** t - 1) // 7 for t in range(1, 7)]
check(S, "§2.1: у p=7 столбец t = 1, 14, 142, 1428, 14285, 142857", [1, 14, 142, 1428, 14285, 142857], row7)

# --- специальные подмножества
check(S, "§5.2: «удвоения» r=2 в окне t≤6: 1/7 (t=2, A=14), 1/31 (t=6, A=32258)", True,
      (10 ** 2 - 2) == 7 * 14 and (10 ** 6 - 2) == 31 * 32258
      and pow(10, 2, 7) == 2 and pow(10, 6, 31) == 2)
check(S, "§3 (примечание): 1/2 = Σ 4·2^k/10^{k+1} (score 3)", True,
      Fraction(4, 10 - 2) == Fraction(1, 2) and len("4") + 1 + len("2") == 3)
check(S, "§3 (примечание): 1/5 = Σ 5^k/10^{k+1} (A=1, score 3)", True,
      Fraction(1, 10 - 5) == Fraction(1, 5) and len("1") + 1 + len("5") == 3)
prim56 = [(2, 1, 2, 4), (3, 1, 1, 3), (7, 2, 2, 14)]
check(S, "§5.6: примитивные A = r·p: (2,1,2,4), (3,1,1,3), (7,2,2,14)", True,
      all(A == r * p and 10 ** t == r * (p * p + 1) for (p, t, r, A) in prim56))

# решения с r ≤ 9 (все p<60, t≤6, r=1..9)
cnt_r9_all = cnt_r9_clean = 0
pr60 = primes_below(60)
for p in pr60:
    for t in range(1, 7):
        for r in range(1, 10):
            if (10 ** t - r) % p == 0 and (10 ** t - r) // p >= 1:
                cnt_r9_all += 1
                if p not in (2, 5):
                    cnt_r9_clean += 1
check(S, "§5.3: все решения с r≤9 — 80 (в т.ч. 50 при p∤10)", (80, 50), (cnt_r9_all, cnt_r9_clean),
      (cnt_r9_all, cnt_r9_clean) == (80, 50))

# ================================================================ MUSIC — vis_music_dlog
print("=" * 110)
print("MUSIC — лист vis_music_dlog (эталон: ath/docs/final/wnw/MUSIC_DLOG.md)")
print("=" * 110)
S = "vis_music_dlog"

check(S, "log₂(2) = 1", True, math.log2(2) == 1.0)
n_semi = 12 * math.log2(440 / 220)
check(S, "220 → 440 = +12 полутонов: n = 12·log₂(440/220) = 12", 12, n_semi, abs(n_semi - 12) < 1e-12)
check(S, "формула f = f₀·2^{n/12}: 220·2^{12/12} = 440", True, 220 * 2 ** (12 / 12) == 440.0)
check(S, "полутон 2^{1/12} ≈ 1.0594631", True, abs(2 ** (1 / 12) - 1.0594631) < 1e-7)
check(S, "×2 = +2 сдвига: 142857·2 = 285714 = L₂", True,
      142857 * 2 == 285714 and cyc_left("142857", 2) == "285714")
for n in (12, 41, 53, 306, 665, 15601):
    dev = n * math.log2(1.5)
    check(S, "EDO n=%d: |n·log₂(3/2)−round| = %.5f (< 0.06)" % (n, abs(dev - round(dev))), True,
          abs(dev - round(dev)) < 0.06)

# ================================================================ VIS7 — vis7_results_tree
print("=" * 110)
print("VIS7 — лист vis7_results_tree (эталон: visuals/vis7_report.md + источники)")
print("=" * 110)
S = "vis7_results_tree"

# (1) E4: E|X|²/(Nσ²) = N/(N−1) — «точно» (детерминированное тождество Парсеваля)
for N in (64, 256):
    rng = np.random.default_rng(N)
    x = rng.permutation(N).astype(float)
    w = 2 * x / (N - 1) - 1.0
    w -= w.mean()
    P = np.abs(np.fft.fft(w)[1:]) ** 2
    sigma2 = (N + 1) / (3 * (N - 1))
    ratio = P.mean() / (N * sigma2)
    check(S, "узел 16 (E4): среднее|X_k|²/(Nσ²) = N/(N−1) точно (N=%d)" % N,
          "%.12f" % (N / (N - 1)), "%.12f" % ratio, abs(ratio - N / (N - 1)) < 1e-10)
check(S, "узел 16: 1/(N−1) при N=64,512 = 1.59%, 0.20% (STATUS E4)", True,
      abs(1 / 63 - 0.0159) < 1e-3 and abs(1 / 511 - 0.0020) < 1e-3)

# (2) SFM → e^{−γ}: константа и независимый ансамбль перестановок
gamma = 0.57721566490153286060651209008240243104
e_mg = math.exp(-gamma)
check(S, "узел 16: e^{−γ} = 0.561459… (число)", "0.561459", "%.6f" % e_mg, abs(e_mg - 0.561459) < 1e-6)


def sfm_mean(N, M, seed):
    rng = np.random.default_rng(seed)
    acc = 0.0
    for _ in range(M):
        x = rng.permutation(N).astype(float)
        w = 2 * x / (N - 1) - 1.0
        w -= w.mean()
        P = np.abs(np.fft.fft(w)[1:]) ** 2
        if np.any(P == 0.0):
            continue  # конвенция проекта: точный нуль |X_k| => SFM = 0
        acc += math.exp(np.mean(np.log(P))) / P.mean()
    return acc / M


m64 = sfm_mean(64, 1000, 11)
m256 = sfm_mean(256, 600, 22)
check(S, "узел 16: независимый ансамбль M=1000, N=64: SFM ≈ 0.5655 (допуск 0.560–0.571)", True,
      0.560 < m64 < 0.571)
check(S, "узел 16: независимый ансамбль M=600, N=256: SFM ≈ 0.5624 (допуск 0.558–0.567)", True,
      0.558 < m256 < 0.567)
print("  (независимые значения: N=64: SFM=%.5f; N=256: SFM=%.5f; e^−γ=%.6f)" % (m64, m256, e_mg))

# (3) FLAT(N=8) = 0 из 40320 — полный перебор с нуля
N = 8
perms = np.array(list(permutations(range(N))), dtype=float)
w = 2 * perms / (N - 1) - 1.0
w -= w.mean(axis=1, keepdims=True)
X = np.abs(np.fft.fft(w, axis=1))[:, 1:]
spread = X.max(axis=1) - X.min(axis=1)
nflat = int((spread < 1e-9).sum())
mins = float(spread.min())
check(S, "узел 17 (F1): |FLAT(N=8)| = 0 из 40320 (независимый перебор)", (0, 40320),
      (nflat, len(perms)), (nflat, len(perms)) == (0, 40320))
check(S, "узел 17: min разброс |X| (N=8) = 0.334391580496", "0.334391580496", "%.12f" % mins,
      abs(mins - 0.334391580496) < 1e-9)
argmin64 = int(np.isclose(spread, mins, atol=1e-12).sum())
check(S, "узел 17: окон-аргминов 64 (как в wnw_f3: «ровно 64 окна»)", 64, argmin64, argmin64 == 64)

# (4) DFT-3: 98 727 / 98 727 (p<10⁶) — согласованность источников + арифметика
check(S, "узел 8: 98 727 + 135 502 = 234 229 (арифметика)", 234229, 98727 + 135502,
      98727 + 135502 == 234229)
src_check(S, "узел 8: '98727 / 98727' в verify_dft3_1e6.md",
          "ath/docs/verify_dft3_1e6.md", ["98727 / 98727", "98727/98727"])
src_check(S, "узел 8: '234229' и '135502' в verify_dft3_1e6.md (объёмы)",
          "ath/docs/verify_dft3_1e6.md", ["234229", "135502"])
src_check(S, "узел 8: '98727/98727' в math_MASTER.md (§01.2)",
          "ath/docs/math_MASTER.md", ["98727/98727"])
src_check(S, "узел 8: '98727/98727' в DFT3_STATUS.md",
          "ath/docs/DFT3_STATUS.md", ["98727/98727"])

# (5) Зигмонди: независимая проверка существования примитивного простого делителя 10^T−1
#     для каждого T=2..120. Схема: (a) прямой поиск q ≡ 1 (mod T), q < 3·10^6;
#     (б) для не найденных — Φ_T(10) (формула Мёбиуса), факторизация (Миллер–Рабин +
#     Поллард ро/brent) и проверка ord_q(10) = T.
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


def phi_int(b, n):
    """Φ_n(b) точно: Π_{d|n} (b^d−1)^{μ(n/d)}."""
    num = den = 1
    for d in divisors(n):
        mu = mobius(n // d)
        if mu == 1:
            num *= b ** d - 1
        elif mu == -1:
            den *= b ** d - 1
    return num // den


def is_prime_ok(n):
    """Миллер–Рабин: детерминированные основания до 2^64 + добивка для больших n."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022, 41, 43, 47, 53, 59, 61):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


DEADLINE = [float("inf")]  # абсолютный дедлайн факторизации (mutable)


def brent_rho(n, c):
    if n % 2 == 0:
        return 2
    y, r, q, g = 2, 1, 1, 1
    x = ys = y
    while g == 1:
        if time.time() > DEADLINE[0]:
            return n
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            if time.time() > DEADLINE[0]:
                return n
            ys = y
            for _ in range(min(128, r - k)):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = math.gcd(q, n)
            k += 128
        r *= 2
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = math.gcd(abs(x - ys), n)
    return g


SP_SMALL = primes_below(50000)


def find_prime_factor(n):
    for p in SP_SMALL:
        if p * p > n:
            break
        if n % p == 0:
            return p
    if is_prime_ok(n):
        return n
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 101, 1009, 65537):
        if time.time() > DEADLINE[0]:
            return None
        d = brent_rho(n, c)
        if 1 < d < n:
            if is_prime_ok(d):
                return d
            return find_prime_factor(d)
    return None


def ord_eq(q, T):
    return pow(10, T, q) == 1 and all(pow(10, T // d, q) != 1 for d in factorize(T))


Tmax = 120
LIMIT = 3_000_000
sb = sieve_bytes(LIMIT)
found = {}
t_z = time.time()
for T in range(2, Tmax + 1):
    m = 1
    while True:
        q = 1 + m * T
        if q >= LIMIT:
            break
        if sb[q] and ord_eq(q, T):
            found[T] = q
            break
        m += 1
print("  ... Зигмонди: прямой поиск q<3M — %d/%d свидетелей, %.1f с" % (len(found), Tmax - 1,
                                                                       time.time() - t_z),
      flush=True)
missing = [T for T in range(2, Tmax + 1) if T not in found]
PER_T = 20.0          # секунд на один T в фазе Φ_T-факторизации
GLOBAL_BUDGET = 240.0  # секунд суммарно на фазу
t_z = time.time()
global_end = t_z + GLOBAL_BUDGET
for T in missing:
    if time.time() > global_end:
        break
    DEADLINE[0] = min(time.time() + PER_T, global_end)
    Phi = phi_int(10, T)
    n = Phi
    for _ in range(16):
        if n == 1:
            break
        q = find_prime_factor(n)
        if q is None:
            break
        while n % q == 0:
            n //= q
        if q > T and ord_eq(q, T):
            found[T] = q
            break
    sPhi = str(Phi)
    print("     T=%-4d Φ_T(10) [%d цифр]: %s … q=%s  (%.1f с)" % (
        T, len(sPhi), sPhi[:20], found.get(T, "не найден в бюджете"), time.time() - t_z),
        flush=True)
print("  ... Зигмонди: Φ_T-факторизация — %.1f с" % (time.time() - t_z), flush=True)
n70 = sum(1 for T in range(2, 71) if T in found)
check(S, "узел 5: T=2..70 — у 10^T−1 найден примитивный простой делитель для всех 69 (численно)",
      69, n70, n70 == 69)
found_ok = all(ord_eq(found[T], T) for T in found)
check(S, "узел 5: все найденные свидетели корректны (q простое, ord_q(10) = T)", True, found_ok,
      found_ok)
extra = [T for T in range(71, Tmax + 1) if T in found]
notfound = [T for T in range(71, Tmax + 1) if T not in found]
print("  свидетели вне T≤70, найденные независимо:", extra, flush=True)
print("  T>70 без численного свидетеля (факторизация R_T/Cunningham — вне бюджета):", notfound,
      flush=True)
print("  примеры свидетелей (q: ord_q(10)=T):",
      {T: found[T] for T in (2, 6, 10, 19, 23, 47, 59, 60) if T in found})
src_check(S, "узел 5: 'база 10 полностью, ∀T ≥ 2' в ACHIEVEMENTS_20260913.md (§1.3)",
          "ath/docs/ACHIEVEMENTS_20260913.md", ["база 10 полностью, ∀T ≥ 2"])

# (6) дополнительные сверки листа с источниками
src_check(S, "узел 16: 'SFM 0.5655 → 0.5619' в STATUS.md (E4)",
          "ath/docs/final/wnw/STATUS.md", ["SFM 0.5655 → 0.5619"])
src_check(S, "узел 16: '1.59% → 0.20%' и '0.5615' в STATUS.md",
          "ath/docs/final/wnw/STATUS.md", ["1.59% → 0.20%", "0.5615"])
src_check(S, "узел 17: '0 из 40320' в STATUS.md (F1)",
          "ath/docs/final/wnw/STATUS.md", ["0 из 40320"])
src_check(S, "узел 21: '72.25 дБ, +36.12 дБ' в STATUS.md (A2)",
          "ath/docs/final/wnw/STATUS.md", ["72.25 дБ, +36.12 дБ"])
src_check(S, "узел 1: '38 096' в math_MASTER.md (§01.1.1, обобщённая Миди)",
          "ath/docs/math_MASTER.md", ["38 096 случаев"])
src_check(S, "GP2 (лист vis_gp_best): '1 886 014' в STATUS.md",
          "ath/docs/final/wnw/STATUS.md", ["1 886 014"])
src_check(S, "F10 (лист vis10_midy): '13/13 простых p<100' в STATUS.md",
          "ath/docs/final/wnw/STATUS.md", ["13/13 простых p<100"])

# (7) арифметика узла 21 (аудио): MLS N=4095
Nmls = 4095
check(S, "узел 21: MLS N=4095, |X_k| = √(N+1) = 64", 64, "%.6f" % math.sqrt(Nmls + 1),
      abs(math.sqrt(Nmls + 1) - 64) < 1e-12)
pslr_db = 20 * math.log10(1 / Nmls)
check(S, "узел 21: PSLR = 1/N = −72.245 дБ (заявлено −72.25)", True,
      abs(pslr_db - (-72.25)) < 0.01)
gain_db = 10 * math.log10(Nmls)
check(S, "узел 21: выигрыш против δ = 10·log₁₀(4095) = +36.1225 дБ (заявлено +36.12)", True,
      abs(gain_db - 36.12) < 0.01)
print("  (аудио: PSLR = %.4f дБ; выигрыш = %.4f дБ)" % (pslr_db, gain_db))

# ================================================================ ИТОГ
print("=" * 110)
fails = [c for c in CHECKS if not c[4]]
npass = len(CHECKS) - len(fails)
print("ИТОГО проверок: %d | PASS: %d | FAIL: %d | время: %.1f с" % (len(CHECKS), npass, len(fails),
                                                                    time.time() - T0))
for c in fails:
    print("  FAIL: %s | %s | exp=%s | got=%s" % (c[0], c[1], c[2], c[3]))
