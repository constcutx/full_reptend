"""DELTA-CLOSE: численная сверка (независимо от Lean).

1) H8-профиль b=8 (p%8=3): delta_8[0..3] = (s, -s, 3h1-s, s), s = (6h1-h2)/4.
2) delta_0 b=10 (p%8=3): delta_10[0] = (1+chi5)*h1/2.
Точная арифметика: символы Лежандра; h(D) — перебор приведённых форм.

Запуск: python3 ath/research/delta_close_check.py [P]
"""
import sys
import sympy as sp
from sympy import legendre_symbol as chi

def gamma(p, b, k):
    return sum(chi(r, p) for r in range(1, k * p // b + 1))

def deltas(p, b):
    return [gamma(p, b, k + 1) - gamma(p, b, k) for k in range(b - 1)]

def h_neg(D):
    # число приведённых примитивных положительно определённых форм дискриминанта D<0
    n = 0
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            num = b * b - D
            if num % (4 * a) == 0:
                c = num // (4 * a)
                if c >= a and (a < c or b >= 0):
                    n += 1
        a += 1
    return n

P = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
primes = [p for p in range(7, P) if sp.isprime(p) and p % 4 == 3]
ok8 = ok10 = tot = 0
bad = []
for p in primes:
    if p % 8 != 3:
        continue
    tot += 1
    d8 = deltas(p, 8)
    d10 = deltas(p, 10)
    h1 = h_neg(-p)
    h2 = h_neg(-8 * p)
    s = sp.Rational(6 * h1 - h2, 4)
    if [sp.Rational(x) for x in d8[:4]] == [s, -s, 3 * h1 - s, s]:
        ok8 += 1
    else:
        bad.append((p, 'H8', d8[:4], s))
    c5 = chi(p, 5)
    if sp.Rational(d10[0]) == sp.Rational((1 + c5) * h1, 2):
        ok10 += 1
    else:
        bad.append((p, 'd10', d10[0], (1 + c5) * h1 / 2))
print('H8 profile: %d/%d  (primes p%%8=3, p<%d)' % (ok8, tot, P))
print('delta0 b=10: %d/%d' % (ok10, tot))
print('mismatches:', bad[:5] if bad else 'нет')
