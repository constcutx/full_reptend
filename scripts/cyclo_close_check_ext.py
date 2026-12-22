#!/usr/bin/env python3
"""cyclo_close_check_ext.py — расширенная численная сверка циклотомического моста
(CYCLO-CLOSE, №61): P1 / DF / DIV для q = 1..64 (sympy, целочисленные полиномы).

P1: G_q = Φ_q' · ∏_{d|q, d<q} Φ_d
DF: G_q · Φ_q = Φ_q' · (x^q − 1)
DIV: G_q = Σ_{d|q} μ(q/d)·d·x^{d−1}·(x^q−1)/(x^d−1)   [как целочисленный полином]
"""
from sympy import symbols, Poly, cyclotomic_poly, mobius, divisors, expand

x = symbols('x')
QMAX = 64


def c_q(q, n):
    from math import gcd
    g = gcd(q, n)
    return int(sum(d * mobius(q // d) for d in divisors(g)))


def G(q):
    p = Poly(0, x)
    for n in range(1, q + 1):
        p += c_q(q, n) * Poly(x ** (n - 1), x)
    return p


def phi(q):
    return Poly(cyclotomic_poly(q, x), x)


def main():
    print(f"=== CYCLO-CLOSE: расширенная сверка моста для q = 1..{QMAX} ===\n")
    bad = []
    for q in range(1, QMAX + 1):
        g = G(q)
        ph = phi(q)
        prod = Poly(1, x)
        for d in divisors(q):
            if d < q:
                prod *= phi(d)
        ok1 = expand(g.as_expr() - (ph.diff(x) * prod).as_expr()) == 0
        ok2 = expand(g.as_expr() * ph.as_expr()
                     - ph.diff(x).as_expr() * (x ** q - 1)) == 0
        divform = Poly(0, x)
        for d in divisors(q):
            gsum = sum(Poly(x ** (k * d), x) for k in range(0, q // d))
            divform += mobius(q // d) * d * Poly(x ** (d - 1), x) * gsum
        ok3 = expand(g.as_expr() - divform.as_expr()) == 0
        if not (ok1 and ok2 and ok3):
            bad.append(q)
        print(f"{'OK ' if (ok1 and ok2 and ok3) else 'FAIL'} q={q:>2}: "
              f"P1={'+' if ok1 else '-'} DF={'+' if ok2 else '-'} DIV={'+' if ok3 else '-'}")
    print()
    n_ok = QMAX - len(bad)
    print(f"ИТОГ: {n_ok}/{QMAX} совпало" + (f"; РАСХОЖДЕНИЯ: {bad}" if bad
                                            else " (расхождений нет)"))


if __name__ == "__main__":
    main()
