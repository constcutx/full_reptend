#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
athaide_pilot.py — пилот «рептенды в базе ε_F» (Athaide–Cardwell–Thompson).

Источник: E. Athaide, E. Cardwell, C. Thompson,
"Class Number Formulas for Certain Biquadratic Fields",
arXiv:2309.04066v1 (HRJ 46 (2023) 63–89).

Установка: F = Q(sqrt(3)), eps = 2 + sqrt(3) (totally positive фундаментальная
единица, t = 1, Tr(eps) = 4), p ≡ 3 (mod 4), (3/p) = −1 (p инертно).

Что считаем (точная арифметика, fractions.Fraction):
  A. Жадное разложение 1/p в базе eps (Pisot number): цифры, префикс, период.
     Сверка с Table 2 статьи (p = 7, 19, 31, 43, 67, 79).
  B. Порядок eps в (O_F/pO_F)^x ~ F_{p^2}^x — сравнение с периодом из A,
     проверка ℓ | p+1 (следствие Norm(eps) = +1), сверка с Table 2.
  C. Shintani set R_{F,p} = {A/p + B/p·eps : A in (0,p], B in [0,p)} (t=1),
     действие eps*(r1 + r2 eps) = (1−r2) + {r1 + 4 r2} eps; циклы;
     сравнение числа циклов (p^2−1)/ℓ с Table 2.
  D. Теорема 1.2: h = (1/4) Σ_{r∈R−O_F} χ(r)·Q(r), где χ — квадратичный
     характер (символ Лежандра в F_{p^2}), Q = 4(r1²+r1r2+r2²).
     Сверка со Table 2 (h: 2, 2, 6, 6, 6, 30) и с разложением примера p=7
     (вклад каждого цикла −220/7, +228/7, −188/7, +212/7, −180/7, +204/7).
  E. Теорема 1.1 (алгебраическая форма) при p = 7: ряды X,Y (C=33,D=12),
     редукция (3.1)–(3.4), знакопеременная сумма 48 членов -> h = 2.
     Сверка со списком членов в тексте статьи.

Запуск: python3 ath/research/athaide_pilot.py
Лог:    ath/research/athaide_pilot_run.txt (дублируется автоматически).
"""

import math
import sys
from fractions import Fraction as Fr

LOG = open('/home/cc/src/wmw/ath/research/athaide_pilot_run.txt', 'w')


class Tee:
    def __init__(self, *fhs):
        self.fhs = fhs

    def write(self, s):
        for f in self.fhs:
            f.write(s)

    def flush(self):
        for f in self.fhs:
            f.flush()


out = Tee(sys.stdout, LOG)


def p(*a):
    print(*a, file=out)


# ---------------------------------------------------------------------------
# Точная арифметика в Q(sqrt(3)): элемент (u, v) = u + v*sqrt(3), u,v Fraction
# ---------------------------------------------------------------------------

def e_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def e_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def e_mul(x, y):
    return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


EPS = (Fr(2), Fr(1))  # 2 + sqrt(3)


def floor_val(x):
    """Точный floor(a + b*sqrt(3)) для рациональных a,b."""
    a, b = x
    if b == 0:
        return a.numerator // a.denominator
    approx = float(a) + float(b) * math.sqrt(3.0)
    k = math.floor(approx)

    def ge(m):  # a + b*sqrt3 >= m ?
        c = Fr(m) - a  # b*sqrt3 >= c
        if b > 0:
            return c <= 0 or 3 * b * b >= c * c
        return c <= 0 and 3 * b * b <= c * c

    while ge(k + 1):
        k += 1
    while not ge(k):
        k -= 1
    return k


def frac_left(t):
    """Дробная часть в (0,1] (для Fraction)."""
    f = t - (t.numerator // t.denominator)
    return f if f != 0 else Fr(1)


def frac_right(t):
    """Дробная часть в [0,1)."""
    return t - (t.numerator // t.denominator)


# ---------------------------------------------------------------------------
# A. Жадное разложение в базе eps
# ---------------------------------------------------------------------------

def expansion(alpha, maxlen=600):
    """Разложение alpha в базе eps. Возвращает (digits, pre, period_len).

    digits[0] — цифра при eps^0, digits[k] — цифра при eps^{-k}.
    Ищем повтор состояния x_k = eps*(x_{k-1} - d_{k-1}).
    """
    digits = []
    states = {}
    x = alpha
    for k in range(maxlen):
        if x in states:
            return digits, states[x], k - states[x]
        states[x] = k
        d = floor_val(x)
        digits.append(d)
        x = e_mul(e_sub(x, (Fr(d), Fr(0))), EPS)
    raise RuntimeError('expansion: period not found')


def fmt_expansion(digits, pre, per):
    intpart = str(digits[0])
    pretail = ''.join(str(d) for d in digits[1:pre])
    block = ''.join(str(d) for d in digits[pre:pre + per])
    return '0.' + pretail + ' ' + block


# ---------------------------------------------------------------------------
# B. Модульная арифметика в F_p[sqrt3] = O_F/pO_F (p инертно)
# ---------------------------------------------------------------------------

def m_mul(x, y, p):
    return ((x[0] * y[0] + 3 * x[1] * y[1]) % p,
            (x[0] * y[1] + x[1] * y[0]) % p)


def m_pow(x, e, p):
    r = (1, 0)
    while e:
        if e & 1:
            r = m_mul(r, x, p)
        x = m_mul(x, x, p)
        e >>= 1
    return r


def eps_order_mod(p):
    """Порядок eps + pO_F в (O_F/pO_F)^x = орбита мультипликативной группы."""
    cur = (1, 0)
    k = 0
    while True:
        k += 1
        cur = m_mul(cur, (2 % p, 1), p)
        if cur == (1, 0):
            return k


def legendre_p2(A, B, p):
    """Квадратичный характер F_{p^2} на alpha = A + B*eps (mod p): +-1."""
    a = ((A + 2 * B) % p, B % p)
    r = m_pow(a, (p * p - 1) // 2, p)
    if r == (1, 0):
        return 1
    if r == (p - 1, 0):
        return -1
    raise RuntimeError('legendre_p2: not +-1: %r' % (r,))


# ---------------------------------------------------------------------------
# C. Shintani set и действие eps
# ---------------------------------------------------------------------------

def act(A, B, p, Tr=4):
    """eps * (A/p + B/p eps) в R_{F,p} (t=1): (p-B, (A+Tr*B) mod p)."""
    return (p - B, (A + Tr * B) % p)


def shintani_cycles(p, Tr=4):
    """Нетривиальные Shintani-циклы (без r = 1)."""
    seen = set()
    cycles = []
    for A in range(1, p + 1):
        for B in range(0, p):
            if (A, B) == (p, 0):  # r = 1 in O_F
                continue
            if (A, B) in seen:
                continue
            cyc = []
            cur = (A, B)
            while cur not in seen:
                seen.add(cur)
                cyc.append(cur)
                cur = act(cur[0], cur[1], p, Tr=Tr)
            assert cur == (A, B), 'walk did not close a cycle'
            cycles.append(cyc)
    assert len(seen) == p * p - 1
    return cycles


def Qval(A, B, p):
    """Q_F(r) = Tr(eps)(r1^2 + r2^2) + 4 r1 r2 = 4(A^2+AB+B^2)/p^2."""
    return Fr(4 * (A * A + A * B + B * B), p * p)


def thm_1_2(p, Tr=4):
    cycles = shintani_cycles(p, Tr=Tr)
    total = Fr(0)
    contribs = []
    for cyc in cycles:
        A0, B0 = cyc[0]
        ch = legendre_p2(A0, B0, p)
        s = sum(Qval(A, B, p) for A, B in cyc)
        total += ch * s
        contribs.append((cyc[0], ch, s))
    return total / 4, cycles, contribs


# ---------------------------------------------------------------------------
# E. Теорема 1.1 (пример p = 7, F = Q(sqrt(3)))
# ---------------------------------------------------------------------------

def thm_1_1_p7():
    p_, a, b = 7, 6, 1
    N, T = -3, 0  # тета = sqrt(3): норма -3, след 0
    C = a * a + a * b * T + N * b * b      # 33
    D = 2 * a + b * T                      # 12
    # ряды x(m), y(m): (1 - D z + C z^2) * sum = a z - C z^2 (для X); b z (для Y)
    x = [0, a, D * a - C]
    y = [0, b, D * b]
    for m in range(3, p_ * p_):
        x.append(D * x[-1] - C * x[-2])
        y.append(D * y[-1] - C * y[-2])
    assert x[1:5] == [6, 39, 270, 1953], x[1:5]
    assert y[1:5] == [1, 12, 111, 936], y[1:5]
    terms = []
    for m in range(1, p_ * p_):
        xt = frac_left(Fr(x[m] - 2 * y[m], p_))  # x~1(m), (0,1]
        yt = frac_right(Fr(y[m], p_))            # y~1(m), [0,1)
        x1 = p_ * (2 * xt - 1)
        y1 = p_ * (2 * yt - 1)
        Q = 4 * (x1 * x1 + x1 * y1 + y1 * y1)
        terms.append(int((-1) ** m * Q))
    S = sum(terms)
    h = Fr(S, 16 * p_ * p_)
    return C, D, S, h, terms


# ===========================================================================
# ПРОГОН
# ===========================================================================

p('=' * 78)
p('ATHAIDE-PILOT: «рептенды в базе ε_F», F = Q(sqrt(3)), ε_F = 2 + sqrt(3)')
p('=' * 78)

# --- A/B: разложения и порядки -------------------------------------------
primes = [7, 19, 31, 43, 67, 79]
paper = {7: (8, 2), 19: (5, 2), 31: (32, 6), 43: (11, 6), 67: (34, 6), 79: (80, 30)}
# (префикс после точки, период) из Table 2 статьи (arXiv:2309.04066v1)
paper_exp = {
    7: ('01', '32202230'),
    19: ('002', '22231'),
    31: ('001', '21320231203222210023032001222230'),
    43: ('001', '02311222230'),
    67: ('0002', '3110011313222221320122102312222231'),
    79: ('0002', '12210103101121303121101301012211322222201001211302110030300112031121001022222231'),
}

p('')
p('--- A. Разложение 1/p в базе ε_F (жадный алгоритм) и B. порядок ε mod p ---')
p('')
p('%-4s %-6s %-70s %-5s %-5s %-7s' %
  ('p', 'префикс', 'период (блок)', 'pre', 'per', 'ord ε'))
for q in primes:
    digits, pre, per = expansion((Fr(1, q), Fr(0)), maxlen=800)
    intpart = str(digits[0])
    pretail = ''.join(str(d) for d in digits[1:pre])
    block = ''.join(str(d) for d in digits[pre:pre + per])
    od = eps_order_mod(q)
    assert od == per, (q, od, per)
    assert (q + 1) % od == 0
    assert intpart == '0', intpart
    p('%-4d %-6s %-70s %-5d %-5d %-7d' % (q, pretail, block, pre, per, od))
    assert per == paper[q][0], (q, per, paper[q])
    assert pretail == paper_exp[q][0], (q, pretail, paper_exp[q])
    assert block == paper_exp[q][1], (q, block, paper_exp[q])

p('')
p('Примечания:')
p('  • цифры разложения лежат в {0,...,⌊ε⌋} = {0,1,2,3}, ⌈ε⌉ = Tr(ε) = 4;')
p('  • период ℓ_{F,p} = порядку ε в F_{p²}^× = (O_F/pO_F)^×; ℓ | p+1;')
p('  • префикс (pre) — предпериод; per — длина периода; сверено с Table 2.')

# контроль префиксов p=31,43,67,79 vs текст (сравним по строкам Table 2)
digits7, pre7, per7 = expansion((Fr(1, 7), Fr(0)), maxlen=800)
p('')
p('p=7 : 1/7 = %s   (в статье: 0.01 32202230, ℓ=8)' % fmt_expansion(digits7, pre7, per7))
digits19, pre19, per19 = expansion((Fr(1, 19), Fr(0)), maxlen=800)
p('p=19: 1/19 = %s  (в статье: 0.002 22231, ℓ=5)' % fmt_expansion(digits19, pre19, per19))
digits43, pre43, per43 = expansion((Fr(1, 43), Fr(0)), maxlen=800)
p('p=43: 1/43 = %s  (в статье: 0.001 02311222230, ℓ=11)' % fmt_expansion(digits43, pre43, per43))

# --- C: циклы Шинтани, p=7 ------------------------------------------------
p('')
p('--- C. Shintani set R_{F,7} и его циклы под действием ε (p=7) ---')
cycles7 = shintani_cycles(7)
p('|R−O_F| = 7²−1 = 48; циклов = %d; длина каждого = %d' %
  (len(cycles7), len(cycles7[0])))
assert len(cycles7) == 6 and all(len(c) == 8 for c in cycles7)
L_paper = [(1, 1), (1, 0), (1, 4), (1, 5), (2, 2), (3, 0)]  # реп-ы из статьи
by_rep = {}
for cyc in cycles7:
    for el in cyc:
        by_rep[el] = cyc
p('Циклы через представителей L статьи:')
for rep in L_paper:
    cyc = by_rep[rep]
    ch = legendre_p2(rep[0], rep[1], 7)
    s = sum(Qval(A, B, 7) for A, B in cyc)
    p('  r = %d/7 + %d/7·ε : |цикл|=%d, χ=%+d, ΣQ=%s (= %s)' %
      (rep[0], rep[1], len(cyc), ch, s, float(s)))

# --- D: Теорема 1.2 для шести простых --------------------------------------
p('')
p('--- D. Теорема 1.2: h_F(√−p) = (1/4) Σ_{r∈R−O_F} χ(r) Q(r) ---')
p('')
p('%-4s %-6s %-8s %-8s %-10s %-12s %s' %
  ('p', 'ℓ', 'циклов', 'Σ χQ', 'h = Σ/4', 'h статьи', 'сверка'))
for q in primes:
    h, cycles, contribs = thm_1_2(q)
    ncyc = len(cycles)
    assert ncyc == (q * q - 1) // paper[q][0]
    assert h.denominator == 1
    ok = (h == paper[q][1])
    p('%-4d %-6d %-8d %-8s %-10s %-12d %s' %
      (q, paper[q][0], ncyc, sum(c[1] * c[2] for c in contribs), h, paper[q][1],
       'OK' if ok else 'FAIL'))
    assert ok, (q, h, paper[q])
p('')
p('Сверка вкладов циклов для p=7 с текстом статьи (L = 6 реп-ов):')
h7, cycles7b, contribs7 = thm_1_2(7)
expect7 = {(1, 1): -220, (1, 0): 228, (1, 4): -188,
           (1, 5): 212, (2, 2): -180, (3, 0): 204}
by_rep7 = {}
for cyc in cycles7b:
    for el in cyc:
        by_rep7[el] = cyc
order7 = [(1, 1), (1, 0), (1, 4), (1, 5), (2, 2), (3, 0)]
for rep in order7:
    cyc = by_rep7[rep]
    ch = legendre_p2(rep[0], rep[1], 7)
    s = sum(Qval(A, B, 7) for A, B in cyc)
    val = int(ch * s * 7)
    exp = expect7[rep]
    p('  r = %d/7 + %d/7·ε : χ=%+d, χ·ΣQ = %d/7   (в статье: %d/7) %s' %
      (rep[0], rep[1], ch, val, exp, 'OK' if val == exp else 'MISMATCH'))
    assert val == exp
p('  Σ = 56/7 = 8; h = 8/4 = 2  (статья: 2)')

# --- F: та же p, две базы: период 1/p по основанию 10 (наша сторона) --------
p('')
p('--- F. Двойственность периодов: наша база 10 (ord_p(10) | p−1) vs ε_F (ℓ | p+1) ---')
p('')
p('%-4s %-12s %-10s %-10s %-10s' % ('p', 'ord_p(10)', 'ord|p−1', 'ℓ_{F,p}', 'ℓ|p+1'))
for q in primes:
    o10 = 0
    cur = 1
    while True:
        o10 += 1
        cur = (cur * 10) % q
        if cur == 1:
            break
    assert (q - 1) % o10 == 0, (q, o10)
    od = eps_order_mod(q)
    p('%-4d %-12d %-10s %-10d %-10s' % (q, o10, 'да', od, 'да'))
p('')
p('(при p=7: 1/7 = 0.(142857) в базе 10 — полный рептенд, период 6 = p−1;')
p(' в базе ε_F: 0.01(32202230) — полный ε-рептенд, период 8 = p+1.)')

# --- E: Теорема 1.1, p = 7, полный список 48 членов -------------------------
p('')
p('--- E. Теорема 1.1 (алгебраическая форма), p = 7: 48 членов ---')
C, D, S, h, terms = thm_1_1_p7()
paper_terms = [-84, 76, -300, 52, -28, 436, -100, 148, -196, 52, -108, 124,
               -84, 148, -36, 172, -28, 124, -12, 76, -196, 172, -4, 156,
               -84, 76, -300, 52, -28, 156, -100, 316, -196, 52, -108, 124,
               -84, 316, -36, 228, -28, 124, -12, 76, -196, 228, -4, 436]
p('C = %d, D = %d; x(1..4) = [6, 39, 270, 1953]; y(1..4) = [1, 12, 111, 936]' % (C, D))
p('наши  (−1)^m Q члены: %s' % terms)
p('статья(−1)^m Q члены: %s' % paper_terms)
p('совпадение списка: %s' % (terms == paper_terms))
p('Σ = %d; h = %d/(16·49) = %s' % (S, S, h))
assert h == 2, h

p('')
p('=' * 78)
p('ИТОГ: все сверки пройдены (A–E).')
p('=' * 78)

LOG.close()
