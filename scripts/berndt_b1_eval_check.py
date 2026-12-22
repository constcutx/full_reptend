#!/usr/bin/env python3
"""berndt_b1_eval_check.py — численная сверка замкнутых форм (B1) кирпича BERNDT-6.

Проверяет для простых p ≡ 3 (mod 4), 7 ≤ p < 500 (точная целочисленная арифметика):
  * h1 = h(−p), h2 = h(−2p), h5 = h(−5p) — перебор приведённых примитивных форм;
  * γ_{b,k} = Σ_{r ≤ ⌊kp/b⌋} (r/p) — прямые интервальные суммы;
  * замкнутые формы (B1) из berndt_pilot6.lean:
      EB2  : γ_{2,1} = (2−χ(2))·h1                                   (P1)
      EB4  : γ_{4,1} = (1+χ(2))·h1/2
      EB5  : γ_{5,1} = ((5−χ(5))h1 − h5)/4,  γ_{5,2} = (…+ h5)/4
      EB8  : γ_{8,1} = ((5−χ(2))h1 − h2)/4,  γ_{8,3} = (… + h2)/4
      EB10 : γ_{10,1} = ((3+c2+c5−c10)h1 − (1+c2)h5)/4,
             γ_{10,3} = ((3+c2+c5−c10)h1 + (1+c2)h5)/4
    (для b=8 формы выведены при подстановке ветвей p mod 8 в общую
     формулу (B1); здесь проверяется их сводка через χ(2));
  * редукции γ_{10,2}=γ_{5,1}, γ_{10,4}=γ_{5,2}, γ_{10,5}=γ_{2,1}.

Вывод: ath/research/tables_out/berndt_b1_eval_check.txt
"""
from fractions import Fraction


def legendre(p, r):
    r %= p
    if r == 0:
        return 0
    ls = pow(r, (p - 1) // 2, p)
    return 1 if ls == 1 else -1


def gamma(p, b, k):
    n = (k * p) // b
    return sum(legendre(p, r) for r in range(1, n + 1))


def class_number(D):
    """h(D) для D < 0: перебор приведённых примитивных положительных форм."""
    assert D < 0 and D % 4 in (0, 1)
    cnt = 0
    a = 1
    while a * a <= -D // 3 + 1:
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if b < 0 and (a == -b or a == c):
                continue
            from math import gcd
            if gcd(gcd(a, abs(b)), c) != 1:
                continue
            cnt += 1
        a += 1
    return cnt


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def main():
    out = []
    total = 0
    bad = 0
    for p in range(7, 500):
        if not is_prime(p) or p % 4 != 3:
            continue
        h1 = class_number(-p)
        h2 = class_number(-8 * p)  # h(−2p) = h(−8p): фундаментальный дискриминант −8p
        h5 = class_number(-5 * p)
        c2 = legendre(p, 2)
        c5 = legendre(p, 5)
        c10 = c2 * c5
        checks = []
        # EB2 (P1)
        checks.append(('EB2 g21', Fraction(gamma(p, 2, 1)), Fraction((2 - c2) * h1)))
        # EB4
        checks.append(('EB4 g41', Fraction(gamma(p, 4, 1)), Fraction((1 + c2) * h1, 2)))
        # EB5
        checks.append(('EB5 g51', Fraction(gamma(p, 5, 1)),
                       Fraction((5 - c5) * h1 - h5, 4)))
        checks.append(('EB5 g52', Fraction(gamma(p, 5, 2)),
                       Fraction((5 - c5) * h1 + h5, 4)))
        # EB8 (сводная форма через χ(2))
        checks.append(('EB8 g81', Fraction(gamma(p, 8, 1)),
                       Fraction((5 - c2) * h1 - h2, 4)))
        checks.append(('EB8 g83', Fraction(gamma(p, 8, 3)),
                       Fraction((5 - c2) * h1 + h2, 4)))
        # EB10
        checks.append(('EB10 g101', Fraction(gamma(p, 10, 1)),
                       Fraction((3 + c2 + c5 - c10) * h1 - (1 + c2) * h5, 4)))
        checks.append(('EB10 g103', Fraction(gamma(p, 10, 3)),
                       Fraction((3 + c2 + c5 - c10) * h1 + (1 + c2) * h5, 4)))
        # редукции
        checks.append(('red g102', Fraction(gamma(p, 10, 2)), Fraction(gamma(p, 5, 1))))
        checks.append(('red g104', Fraction(gamma(p, 10, 4)), Fraction(gamma(p, 5, 2))))
        checks.append(('red g105', Fraction(gamma(p, 10, 5)), Fraction(gamma(p, 2, 1))))
        for name, lhs, rhs in checks:
            total += 1
            if lhs != rhs:
                bad += 1
                out.append('  РАСХОЖДЕНИЕ p=%d %s: %s != %s' % (p, name, lhs, rhs))
    hdr = ('berndt_b1_eval_check: простые p ≡ 3 (mod 4), 7 ≤ p < 500; '
           'проверок = %d, расхождений = %d' % (total, bad))
    out.insert(0, hdr)
    txt = '\n'.join(out) + '\n'
    with open('/home/cc/src/wmw/ath/research/tables_out/berndt_b1_eval_check.txt',
              'w', encoding='utf-8') as f:
        f.write(txt)
    print(txt)
    return 1 if bad else 0


if __name__ == '__main__':
    raise SystemExit(main())
