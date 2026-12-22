#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CTF-2: Цепные дроби вокруг 1/p — собственные эксперименты (точная арифметика).

Секции (нумерация соответствует плану задания):
  S1 (a)  CF(1/p) и CF(m/p) для простых p=7..97: разложения, знаменатели конвергентов,
          статистика (число шагов vs Heilbronn, геом. среднее vs Khinchin);
          короткие CF (2 члена) <=> m | p-1.
  S2      двойственность дополнения: CF(1-x) по CF(x) (классика, проверяем точно).
  S3 (d)  реверс CF = модульная инверсия; орбита остатков r_j = 10^j mod p:
          CF(r_j/p), зеркало j <-> T-j, дополнение p - r_j в орбите <=> T чётно.
  S4 (b)  репьюниты R_T = (10^T-1)/9, T=2..30: CF тривиальна ([R_T] — целое!),
          поэтому интересны факторизации; простые репьюниты R_2, R_19, R_23.
  S5 (c)  C = 142857: CF, конвергенты, повороты; 0.142857 = [0; 7, 142857].
  S6 (e)  само-подобие R/10^T = [0; p, R] для всех p | 10^T - 1; обобщение на базы b.
  S7      префиксы десятичной дроби: минимальная L*, при которой 1/p — конвергент.
  S8      сводка счётчиков проверок.

Запуск: python3 ath/research/ctf_around_1p.py
Пишет:  ath/research/ctf_around_1p_results.txt
"""
import os
from collections import defaultdict
from fractions import Fraction
from math import log, pi, exp

from sympy import n_order, factorint, isprime, primerange, divisors

HERE = os.path.dirname(os.path.abspath(__file__))
RES_PATH = os.path.join(HERE, 'ctf_around_1p_results.txt')

HEIL = 12 * log(2) / pi ** 2        # 0.8427659131554419  (Heilbronn / Dixon)
KHINCHIN = 2.6854520010653064       # Khinchin's constant

checks = defaultdict(int)


class Tee:
    """Печать одновременно на stdout и в файл результатов."""

    def __init__(self, path):
        self.f = open(path, 'w', encoding='utf-8')

    def __call__(self, *args):
        s = ' '.join(str(x) for x in args)
        print(s)
        self.f.write(s + '\n')

    def close(self):
        self.f.close()


out = Tee(RES_PATH)


def hdr(title):
    out('')
    out('=' * 78)
    out(title)
    out('=' * 78)


# ---------------------------------------------------------------- утилиты CF

def cf(x):
    """Простая цепная дробь неотрицательного рационального x (каноническая)."""
    n, d = x.numerator, x.denominator
    a = []
    while d:
        q, r = divmod(n, d)
        a.append(q)
        n, d = d, r
    return a or [0]


def cf_int(n, d):
    """CF дроби n/d на целых числах (быстро); n, d > 0."""
    a = []
    while d:
        q, r = divmod(n, d)
        a.append(q)
        n, d = d, r
    return a or [0]


def cs(a):
    """Строка вида [a0; a1, a2, ...]."""
    if len(a) == 1:
        return f'[{a[0]}]'
    return '[' + str(a[0]) + '; ' + ', '.join(map(str, a[1:])) + ']'


def from_cf(a):
    x = Fraction(a[-1])
    for q in a[-2::-1]:
        x = q + 1 / x
    return x


def convergents(a):
    pm1, pm2 = 1, 0
    qm1, qm2 = 0, 1
    res = []
    for ai in a:
        p = ai * pm1 + pm2
        q = ai * qm1 + qm2
        res.append(Fraction(p, q))
        pm2, pm1 = pm1, p
        qm2, qm1 = qm1, q
    return res


def cf_complement(a):
    """CF(1-x) для x = CF(a), 0 < x < 1 (a каноническая, a[0]=0).

    Правило:  x = [0; a1, a2, ..., ak]
      1-x = [0; 1, a1-1, a2, ..., ak]   при a1 >= 2
      1-x = [0; a2+1, a3, ..., ak]      при a1 = 1
    """
    if len(a) == 2:
        a1 = a[1]
        if a1 == 1:
            return [0]
        return [0, 1, a1 - 1]
    a1 = a[1]
    if a1 >= 2:
        return [0, 1, a1 - 1] + list(a[2:])
    return [0, a[2] + 1] + list(a[3:])


def rev(a):
    """Разворот последовательности частичных частных (с сохранением ведущего 0)."""
    return [a[0]] + list(a[:0:-1])


def cf_stats(p):
    """Статистика CF(m/p) по всем m=1..p-1."""
    tot_steps = 0
    n_terms = 0
    logsum = 0.0
    maxlen = 0
    argmax = 1
    for m in range(1, p):
        a = cf_int(m, p)
        k = len(a) - 1
        tot_steps += k
        if k > maxlen:
            maxlen, argmax = k, m
        for x in a[1:]:
            logsum += log(x)
            n_terms += 1
    return {
        'n': p - 1,
        'steps': tot_steps,
        'mean_steps': tot_steps / (p - 1),
        'max': maxlen, 'argmax': argmax,
        'geo': exp(logsum / n_terms),
        'n_terms': n_terms,
    }


def orbit(p):
    """r[j] = 10^j mod p, j=0..T-1 (T = ord_p(10)); требует gcd(10,p)=1."""
    r = [1]
    while True:
        r.append(r[-1] * 10 % p)
        if r[-1] == 1:
            r.pop()
            return r


def slope(pts):
    """МНК-наклон y по x для списка (x, y)."""
    n = len(pts)
    mx = sum(x for x, y in pts) / n
    my = sum(y for x, y in pts) / n
    num = sum((x - mx) * (y - my) for x, y in pts)
    den = sum((x - mx) ** 2 for x, y in pts)
    c = num / den
    return c, my - c * mx


# ================================================================ S1
hdr('S1(a). ЦЕПНЫЕ ДРОБИ m/p ДЛЯ ПРОСТЫХ p: РАЗЛОЖЕНИЯ И ЗНАМЕНАТЕЛИ КОНВЕРГЕНТОВ')
out('Замечание: 1/p — рациональное число, CF конечна; 1/p = [0; p] (тривиально).')
out('Содержательное — разложения всех m/p, m=1..p-1 (это в точности шаги алгоритма Евклида).')

for p in [7, 11, 13, 17, 19, 23]:
    T = n_order(10, p)
    R = (10 ** T - 1) // p
    out(f'\n--- p={p}:  T=ord_p(10)={T},  (p-1)/T={(p - 1) // T},  repetend R={R} ---')
    for m in range(1, p):
        a = cf(Fraction(m, p))
        qs = [c.denominator for c in convergents(a)]
        out(f'  {m:>2}/{p} = {cs(a):<26} шагов={len(a) - 1:<3} знаменатели конвергентов: {qs}')

hdr('S1(б). СТАТИСТИКА CF(m/p): шаги Евклида vs Heilbronn 12*ln2/pi^2 * ln p; геом. среднее vs Khinchin')
out(f'HEILBRONN = 12 ln2 / pi^2 = {HEIL:.6f};   KHINCHIN = {KHINCHIN:.6f}')
out(f'{"p":>6} {"T":>4} {"(p-1)/T":>8} {"max шагов":>10} {"argmax":>7} {"средние шаги":>12} {"HEIL*ln p":>10} {"гео-среднее":>12}')
pts_small = []
for p in primerange(7, 100):
    st = cf_stats(p)
    T = n_order(10, p)
    pts_small.append((log(p), st['mean_steps']))
    out(f'{p:>6} {T:>4} {(p - 1) // T:>8} {st["max"]:>10} {st["argmax"]:>7} {st["mean_steps"]:>12.4f} '
        f'{HEIL * log(p):>10.4f} {st["geo"]:>12.4f}')
checks['S1 статистика по p<100 посчитана'] = len(pts_small)

BIG = [1009, 5003, 10007, 49999, 99991]
out('')
out('Большие p (асимптотика):')
out(f'{"p":>6} {"T":>6} {"max шагов":>10} {"argmax":>8} {"средние шаги":>12} {"HEIL*ln p":>10} {"гео-среднее":>12}')
pts_big = []
for p in BIG:
    st = cf_stats(p)
    pts_big.append((log(p), st['mean_steps']))
    out(f'{p:>6} {n_order(10, p):>6} {st["max"]:>10} {st["argmax"]:>8} {st["mean_steps"]:>12.4f} '
        f'{HEIL * log(p):>10.4f} {st["geo"]:>12.4f}')
c_s, d_s = slope(pts_small)
c_b, d_b = slope(pts_big)
c_a, d_a = slope(pts_small + pts_big)
out('')
out(f'МНК-наклон средних шагов по ln p:  малые p<100: c={c_s:.4f}  большие p: c={c_b:.4f}  все: c={c_a:.4f}')
out(f'Heilbronn/Dixon:  12 ln2 / pi^2 = {HEIL:.4f}   (ожидаемый наклон c)')

hdr('S1(в). КОРОТКИЕ CF: ровно 2 члена после нуля <=> m — делитель p-1 (m>=2)')
out('Доказательство: m/p = [0; a1, a2] => m/p = a2/(a1*a2 + 1) => m = a2, p = a1*a2 + 1,')
out('значит m | p-1. Обратно: если m | p-1, m>=2, то m/p = [0; (p-1)/m, m].')
out('Единственный случай одного члена после нуля: m=1, 1/p = [0; p].')
n2_bad = 0
n2_tot = 0
one_term_bad = 0
for p in primerange(2, 200):
    twoterm = {m for m in range(1, p) if len(cf(Fraction(m, p))) == 3}
    expected = set(divisors(p - 1)) - {1}
    oneterm = {m for m in range(1, p) if len(cf(Fraction(m, p))) == 2}
    n2_tot += 1
    if twoterm != expected:
        n2_bad += 1
        out(f'  РАСХОЖДЕНИЕ p={p}: 2-членные {sorted(twoterm)} vs делители\\{{1\\}} {sorted(expected)}')
    if oneterm != {1}:
        one_term_bad += 1
        out(f'  РАСХОЖДЕНИЕ p={p}: 1-членные {sorted(oneterm)} != {{1}}')
checks['S1(в) 2-членные CF = делители p-1 без 1 (p<200)'] = n2_tot if n2_bad == 0 else 0
if n2_bad == 0:
    out(f'Подтверждено для всех простых p<200 ({n2_tot} шт.): {{m: CF(m/p) из ДВУХ членов после 0}} = делители(p-1) без 1.')
    out(f'Число таких m = tau(p-1) - 1. Единственный m с одним членом (m=1, [0; p]), расхождений: {one_term_bad}.')
out('')
out('Пример p=97 (96 = 2^5*3): каждая m|96 даёт CF ровно из двух членов [0; 96/m, m]:')
for d in divisors(96):
    a = cf(Fraction(d, 97))
    out(f'  m={d:>2}: {d}/97 = {cs(a)}')
out('  (обратите внимание на симметрию: m и 96/m дают (a1,a2) и (a2,a1) с точностью до перестановки)')
out('')
out('Дополнение к 2-членным (m -> 97-m) имеет 3 члена [0; 1, (p-1)/m - 1, m]:')
for d in divisors(96):
    a = cf(Fraction(97 - d, 97))
    out(f'  m={97 - d:>2}: {97 - d}/97 = {cs(a)}')


# ================================================================ S2
hdr('S2. ДВОЙСТВЕННОСТЬ ДОПОЛНЕНИЯ: 1 - [0; a1, a2, ..., ak]  (классика, точная проверка)')
out('Правило:  a1 >= 2:  1-x = [0; 1, a1-1, a2, ..., ak]')
out('          a1 = 1:   1-x = [0; a2+1, a3, ..., ak]')
ok = tot = 0
for p in primerange(2, 200):
    for m in range(1, p):
        a = cf(Fraction(m, p))
        b = cf_complement(a)
        tot += 1
        if from_cf(b) == Fraction(p - m, p):
            ok += 1
checks['S2 1-x по правилу'] = ok
out(f'Проверено: {ok}/{tot} (все простые p<200, все m) — {"PASS" if ok == tot else "FAIL"}')
out('')
for p in (7, 13):
    out(f'--- p={p} (пары m <-> p-m) ---')
    for m in range(1, p):
        a = cf(Fraction(m, p))
        out(f'  {m:>2}/{p} = {cs(a):<24}  <->  {p - m:>2}/{p} = {cs(cf(Fraction(p - m, p)))}')


# ================================================================ S3
hdr('S3(d). РЕВЕРС CF = МОДУЛЬНАЯ ИНВЕРСИЯ; ОРБИТА ОСТАТКОВ r_j = 10^j mod p')
out('Факт (континуанты + Евклид): если m/p = [0; a1, ..., ak] и q_{k-1} — предпоследний')
out('знаменатель конвергента, то m*q_{k-1} = (-1)^(k+1) (mod p); при этом')
out('разворот [0; ak, ..., a1] = q_{k-1}/p.  Т.е. реверс CF = (+-m^{-1} mod p)/p.')
ok = tot = 0
for p in primerange(2, 200):
    for m in range(1, p):
        a = cf(Fraction(m, p))
        k = len(a) - 1
        xr = from_cf(rev(a))
        s = 1 if (k + 1) % 2 == 0 else p - 1
        expected_q = (s * pow(m, p - 2, p)) % p
        tot += 1
        if xr == Fraction(expected_q, p):
            ok += 1
checks['S3 реверс CF = +-инверсия'] = ok
out(f'Проверено: {ok}/{tot} (все простые p<200, все m) — {"PASS" if ok == tot else "FAIL"}')
out('')
out('Орбита остатков: r_j = 10^j mod p (j=0..T-1), T = ord_p(10).')
out('Тогда реверс CF(r_j/p) даёт (+-10^{-j} mod p)/p = (+-r_{T-j})/p:')
out('цепные дроби гоняют цикл остатков в обратную сторону (j <-> T-j).')
out('')

for p in (7, 17, 19):
    r = orbit(p)
    T = len(r)
    out(f'--- p={p}: T={T}, T чётно={T % 2 == 0} ---')
    out(f'{"j":>3} {"r_j":>5} {"r_j/p":>14} {"шагов":>6}   {"реверс CF":>18} {"= r_?/p":>10}   j\'(комплемент)')
    for j, rj in enumerate(r):
        a = cf(Fraction(rj, p))
        k = len(a) - 1
        ar = rev(a)
        xr = from_cf(ar)
        jr = None
        for jj, rr in enumerate(r):
            if Fraction(rr, p) == xr:
                jr = jj
        comp = (p - rj) % p
        jc = None
        for jj, rr in enumerate(r):
            if rr == comp:
                jc = jj
        out(f'{j:>3} {rj:>5} {cs(a):>14} {k:>6}   {cs(ar):>18} {("r_" + str(jr) + "/p"):>10}   '
            f'{("r_" + str(jc) + "/p" if jc is not None else "нет в орбите")}')
    out('')

# массовые проверки зеркала и комплемента
ok_mir = tot_mir = 0
p_even_comp_ok = p_even_comp_bad = 0
p_odd_list = []
for p in primerange(7, 200):
    if p == 5:
        continue
    r = orbit(p)
    T = len(r)
    rset = set(r)
    for j, rj in enumerate(r):
        a = cf(Fraction(rj, p))
        k = len(a) - 1
        xr = from_cf(rev(a))
        s = 1 if (k + 1) % 2 == 0 else p - 1
        exp_q = (s * r[(T - j) % T]) % p
        tot_mir += 1
        if xr == Fraction(exp_q, p):
            ok_mir += 1
        comp = (p - rj) % p
        if T % 2 == 0:
            if comp == r[(j + T // 2) % T]:
                p_even_comp_ok += 1
            else:
                p_even_comp_bad += 1
        else:
            if comp in rset:
                out(f'  НАРУШЕНИЕ: p={p}, T={T} нечётно, но p-r_j в орбите')
checks['S3 зеркало j->T-j'] = ok_mir
out(f'Зеркало (реверс CF(r_j/p) = +-r_(T-j)/p): {ok_mir}/{tot_mir} — {"PASS" if ok_mir == tot_mir else "FAIL"}')
out(f'Комплемент p-r_j при чётном T лежит в орбите на позиции j+T/2: {p_even_comp_ok} проверок OK, '
    f'{p_even_comp_bad} FAIL')
checks['S3 комплемент в орбите (T чётно)'] = p_even_comp_ok
out('Теорема-объяснение: T чётно <=> 10^(T/2) = -1 (mod p) => p-10^j = 10^(j+T/2) mod p;')
out('при нечётном T элемент -1 не лежит в подгруппе <10>, поэтому p-r_j в орбиту не попадает.')
odd_ps = [p for p in primerange(7, 200) if orbit(p).__len__() % 2 == 1]
out(f'Простые p<200 с нечётным T (комплемент вне орбиты): {odd_ps}')


hdr('S3(б). ПАЛИНДРОМНЫЕ CF(m/p): разложение равно своему развороту')
out('Критерий: m/p = [0; a1..ak], реверс даёт q/p, где m*q = (-1)^(k+1) (mod p).')
out('CF палиндромна (как значение) <=> q = m <=> m^2 = (-1)^(k+1) (mod p).')
out('Следствие: палиндромные случаи — это m с m^2 = -1 (mod p) при чётном k')
out('и m с m^2 = 1, т.е. m=1 (но не m=p-1) при нечётном k.')
okp = totp = 0
pal_examples = []
for p in primerange(2, 200):
    for m in range(1, p):
        a = cf(Fraction(m, p))
        k = len(a) - 1
        ispal = (cf(from_cf(rev(a))) == a)
        crit = (pow(m, 2, p) == (1 if (k + 1) % 2 == 0 else p - 1) % p)
        totp += 1
        if ispal == crit:
            okp += 1
        if ispal and p <= 97:
            pal_examples.append((p, m, a))
checks['S3(б) палиндром <=> m^2 = +-1'] = okp
out(f'Проверка критерия: {okp}/{totp} — {"PASS" if okp == totp else "FAIL"}')
out('Примеры палиндромных CF (p<100):')
for p, m, a in pal_examples:
    out(f'  {m}/{p} = {cs(a)}   (m^2 = {m * m % p} mod {p})')


# ================================================================ S4
hdr('S4(b). РЕПЬЮНИТЫ R_T = (10^T - 1)/9, T = 2..30: CF и ФАКТОРИЗАЦИИ')
out('ВАЖНО: R_T — целое число, а CF целого всегда тривиальна: CF(R_T) = [R_T].')
out('Запись "[3,37]" из плана — это ФАКТОРИЗАЦИЯ 111 = 3*37, а не цепная дробь:')
out('   [3; 37] = 3 + 1/37 = 112/37 ~ 3.027, что не равно 111. Цепная дробь 111 = [111].')
out('Живая структура репьюнитов — делимость/факторизация (R_a | R_b <=> a | b), см. ниже.')
out('')
primes_T = []
for T in range(2, 31):
    R = (10 ** T - 1) // 9
    a = cf(Fraction(R))
    assert a == [R]
    fac = factorint(R)
    fs = ' * '.join(f'{q}^{e}' if e > 1 else str(q) for q, e in sorted(fac.items()))
    isp = isprime(R)
    if isp:
        primes_T.append(T)
    mark = '   <== ПРОСТОЕ (repunit prime)' if isp else ''
    out(f'T={T:>2}: R_T = {R}  CF={cs(a):>32}  = {fs}{mark}')
checks['S4 CF(R_T)=[R_T] тривиальна'] = 29
out('')
out(f'Простые репьюниты среди T<=30: R_T при T = {primes_T}')
out('(известно: R_2=11, R_19, R_23 — простые; далее T=317, 1031, ... — MathWorld/OEIS A004023)')

# делимость R_a | R_b <=> a | b
div_ok = div_tot = 0
for a_ in range(2, 31):
    Ra = (10 ** a_ - 1) // 9
    for b_ in range(2, 31):
        Rb = (10 ** b_ - 1) // 9
        div_tot += 1
        if (Rb % Ra == 0) == (b_ % a_ == 0):
            div_ok += 1
checks['S4 R_a | R_b <=> a | b (T<=30)'] = div_ok
out(f'Проверка делимости: Ra | Rb <=> a | b — {div_ok}/{div_tot} — {"PASS" if div_ok == div_tot else "FAIL"}')

# само-подобие репьюнита: R_T/10^T = [0; 9, R_T]
ok = 0
for T in range(2, 31):
    R = (10 ** T - 1) // 9
    if cf(Fraction(R, 10 ** T)) == [0, 9, R]:
        ok += 1
checks['S4 R_T/10^T = [0;9,R_T]'] = ok
out(f'А вот где CF репьюнита встречается: 0.111...1 (T единиц) = R_T/10^T = [0; 9, R_T]: {ok}/29 PASS')
out('  (т.к. 10^T/R_T = 9 + 1/R_T; пример: 0.1111 = 1111/10^4 = [0; 9, 1111] = 1/(9 + 1/1111))')
out('')
out('Замечательные случаи (фольклор, проверено):')
out('  111 = 3*37 и 27*37 = 999:  1/27 = 0.(037),  1/37 = 0.(027) — взаимо-перестановка цифр')
for x, per in ((27, '037'), (37, '027')):
    v = Fraction(int(per), 999)
    out(f'    Fraction({per},999) = {v} = 1/{x}? {v == Fraction(1, x)}')
out('  142857 = 9 * R_6 / 7 = 9 * 15873:  999999 = 9 * 111111 = 7 * 142857')
out(f'    проверка: 9*((10**6-1)//9)//7 = {9 * ((10 ** 6 - 1) // 9) // 7}, 7*142857 = {7 * 142857}')


# ================================================================ S5
hdr('S5(c). ЦИКЛИЧЕСКОЕ ЧИСЛО 142857')
C = 142857
out(f'CF(142857) = {cs(cf(Fraction(C)))}   # целое — тривиально')
out(f'0.(142857) = 1/7:  CF = {cs(cf(Fraction(1, 7)))}   # тривиально (рациональное)')
x = Fraction(C, 10 ** 6)
out(f'ОБРЕЗАННЫЙ период: 0.142857 = 142857/10^6 = {cs(cf(x))}   <== само-подобие!')
conv = convergents(cf(x))
out('конвергенты [0; 7, 142857]:')
for i, c in enumerate(conv):
    out(f'    c{i} = {c}  = {float(c):.9f}')
out(f'    1/7 = {float(Fraction(1, 7)):.9f};  142857/10^6 = 0.142857000000')
out('=> 1/7 — уже первый нетривиальный конвергент 0.142857; т.е. шесть цифр периода')
out('   дают наилучшее приближение 1/7 с точностью 1/(7*10^6) при знаменателе 7.')
out('')
out('Повороты (k*142857) и их CF:')
for k in range(1, 7):
    Ck = k * C
    xk = Fraction(Ck, 10 ** 6)
    out(f'  k={k}: {Ck} = k*(10^6-1)/7,  {Ck}/10^6 = {cs(cf(xk)):<30} = (k/7)*(1-10^-6)')
out('')
out('Ср. с p=7-подобными: 0.14 = 14/100 = [0; 7, 7] — третий конвергент 1/7? '
    f'{Fraction(1, 7) in convergents(cf(Fraction(14, 100)))}')


# ================================================================ S6
hdr('S6(e). САМО-ПОДОБИЕ R/10^T = [0; p, R] ДЛЯ ВСЕХ p | 10^T - 1; ОБОБЩЕНИЕ НА БАЗУ b')
out('Тождество: если p | 10^T - 1 и R = (10^T - 1)/p, то 10^T = p*R + 1, поэтому')
out('  R/10^T = 1/(p + 1/R) = [0; p, R].  Пример: 142857/10^6 = [0; 7, 142857].')
ok = tot = ok_can = 0
examples = []
for p in range(2, 301):
    if p % 2 == 0 or p % 5 == 0:
        continue
    T = n_order(10, p)
    R = (10 ** T - 1) // p
    val = Fraction(R, 10 ** T)
    tot += 1
    if from_cf([0, p, R]) == val:
        ok += 1
    if R >= 2 and cf(val) == [0, p, R]:
        ok_can += 1
    if p in (3, 7, 11, 13, 37, 101, 111, 999, 41, 271):
        examples.append((p, T, R))
checks['S6 R/10^T = [0;p,R] (p<300, p|10^T-1)'] = ok
checks['S6 каноничность при R>=2'] = ok_can
out(f'Проверено (p<300, gcd(p,10)=1): значение OK {ok}/{tot}, каноническая форма при R>=2: {ok_can}')
out('Примеры:')
for p, T, R in examples:
    out(f'  p={p:>4} (T={T:>3}, R={R}):  R/10^T = {cs(cf(Fraction(R, 10 ** T)))}')
out('')
out('Обобщение на базу b: если p | b^T - 1, R = (b^T - 1)/p, то R/b^T = [0; p, R].')
ok_b = tot_b = 0
for b in (2, 3, 7, 16):
    for p in primerange(2, 100):
        if b % p == 0:
            continue
        T = n_order(b, p)
        R = (b ** T - 1) // p
        tot_b += 1
        if from_cf([0, p, R]) == Fraction(R, b ** T):
            ok_b += 1
checks['S6 база b=2,3,7,16'] = ok_b
out(f'  Проверено для b=2,3,7,16, простых p<100: {ok_b}/{tot_b} — {"PASS" if ok_b == tot_b else "FAIL"}')
out('  Пример (b=2, p=7): T=3, R=1: 1/8 = [0; 7, 1] = 1/(7+1) = 1/8')


# ================================================================ S7
hdr('S7. ПРЕФИКСЫ ДЕСЯТИЧНОЙ ДРОБИ: минимальное L, при котором 1/p — конвергент префикса')
out('Для префикса R_L/10^L (первые L цифр периода 1/p) ищем минимальное L*, при котором')
out('1/p входит в конвергенты R_L/10^L; L_leg — длина, начиная с которой выполнено')
out('неравенство Лежандра |1/p - R_L/10^L| < 1/(2p^2) (достаточное условие).')
out('')
out(f'{"p":>5} {"T":>3} {"L*":>3} {"L_leg":>5} {"L_leg-L*":>8}   первые цифры периода')
n_eq = n_tot = 0
for p in primerange(7, 100):
    T = n_order(10, p)
    R = (10 ** T - 1) // p
    s = str(R).zfill(T)
    one = Fraction(1, p)
    Lstar = Lleg = None
    for L in range(1, 3 * T + 20):
        pref = int((s * 30)[:L])
        xl = Fraction(pref, 10 ** L)
        if Lstar is None and one in convergents(cf(xl)):
            Lstar = L
        if Lleg is None and abs(one - xl) < Fraction(1, 2 * p * p):
            Lleg = L
        if Lstar is not None and Lleg is not None:
            break
    n_tot += 1
    if Lstar is not None and Lleg is not None and Lstar <= Lleg:
        n_eq += 1
    out(f'{p:>5} {T:>3} {str(Lstar):>3} {str(Lleg):>5} {str((Lleg - Lstar)) if Lleg and Lstar else "?":>8}   '
        f'0.{s[:14]}...')
checks['S7 L* <= L_leg'] = n_eq
out(f'Всего простых p<100: {n_tot}; L* <= L_leg выполнено: {n_eq}')


# ================================================================ S8
hdr('S8. СВОДКА СЧЁТЧИКОВ ПРОВЕРОК')
for k in sorted(checks):
    out(f'  {k}: {checks[k]}')

out('')
out('=' * 78)
out('ГОТОВО. Результаты: ctf_around_1p_results.txt')
out('=' * 78)
out.close()
