#!/usr/bin/env python3
"""berndt_lift5_check.py — численная проверка лифтов (B3) кирпича BERNDT-5.

Точная целочисленная арифметика (fractions.Fraction). Для всех простых p ≡ 3 (mod 4), p < LIM:
  1) B_{χψ₀^{(8)}}  = (1 − χ(2))·B_χ;
  2) B_{χψ₀^{(10)}} = (1 − χ(2))(1 − χ(5))·B_χ;
  3) B_{χψ₅^{(10)}} = (1 − χ(2)·ψ₅(2))·B_{χψ₅},
где B_χ = (1/p)Σ_{k<p}kχ(k); B_{χψ₅} = (1/5p)Σ_{k<5p}kχ(k)ψ₅(k) (ψ₅(5|k)=0);
B-числа — прямые суммы SUZ'95 с нулём на необратимых классах.
"""
from fractions import Fraction
from sympy import primerange, legendre_symbol

LIM = 500


def chi(p, k):
    return legendre_symbol(k, p)


def b8_zero(p):
    return Fraction(sum(k * chi(p, k) for k in range(1, 8 * p) if k % 2 == 1), 8 * p)


def b10_zero(p):
    return Fraction(sum(k * chi(p, k) for k in range(1, 10 * p)
                         if k % 2 == 1 and k % 5 != 0), 10 * p)


def b5(p):
    return Fraction(sum(k * chi(p, k) * legendre_symbol(k, 5) for k in range(1, 5 * p)
                         if k % 5 != 0), 5 * p)


def b5_lift(p):
    return Fraction(sum(k * chi(p, k) * legendre_symbol(k, 5) for k in range(1, 10 * p)
                         if k % 2 == 1 and k % 5 != 0), 10 * p)


def main():
    n = 0
    fail1 = fail2 = fail3 = 0
    for p in primerange(3, LIM):
        if p % 4 != 3:
            continue
        n += 1
        c2, c5 = chi(p, 2), chi(p, 5)
        bchi = Fraction(sum(k * chi(p, k) for k in range(1, p)), p)
        if b8_zero(p) != (1 - c2) * bchi:
            fail1 += 1
        if b10_zero(p) != (1 - c2) * (1 - c5) * bchi:
            fail2 += 1
        if b5_lift(p) != (1 - c2 * legendre_symbol(2, 5)) * b5(p):
            fail3 += 1
    print(f'простых p ≡ 3 (mod 4), p < {LIM}: {n}')
    print(f'лифт b=8,  ψ₀: расхождений {fail1}')
    print(f'лифт b=10, ψ₀: расхождений {fail2}')
    print(f'лифт b=10, ψ₅: расхождений {fail3}')


if __name__ == '__main__':
    main()
