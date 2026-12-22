#!/usr/bin/env python3
"""cyclo_bridge_check.py — численная сверка циклотомического моста (LEANIFY №61).

Тождество (форма отчёта ramanujan_dft_report.md, §61):

    G_q(x) := Σ_{n=1..q} c_q(n)·x^{n−1}
            = Φ_q'(x) · ∏_{d | q, d < q} Φ_d(x)          (P1)
            = Φ_q'(x) · (x^q − 1)/Φ_q(x)                 (P2, тождество рациональных функций)

и бесделительная (division-free) форма

    G_q(x)·Φ_q(x) = Φ_q'(x)·(x^q − 1).                   (DF)

Плюс divisor-форма (проверяем как отдельное тождество — из неё следует P1):

    G_q(x) = Σ_{d | q} μ(q/d)·d·x^{d−1}·(x^q − 1)/(x^d − 1).        (DIV)

и 'log-производная' форма (рут-сумма, эквивалент):

    Σ_{d | q} μ(q/d)·d·x^{d−1}/(x^d − 1) = Φ_q'(x)/Φ_q(x).          (LOG)

Проверяется для q = 1..36 (символьно, целочисленные полиномы) и витрины 7, 12, 13.
"""
from sympy import symbols, Poly, cyclotomic_poly, totient, mobius, divisors, div, diff, Rational, simplify
from sympy import factor, expand

x = symbols('x')


def c_q(q, n):
    """Сумма Рамануджана c_q(n) = Σ_{d | gcd(q,n)} d·μ(q/d)."""
    from math import gcd
    g = gcd(q, n)
    s = 0
    for d in divisors(g):
        s += d * mobius(q // d)
    return int(s)


def G(q):
    """G_q(x) = Σ_{n=1..q} c_q(n)·x^{n−1}."""
    p = Poly(0, x)
    for n in range(1, q + 1):
        p += c_q(q, n) * Poly(x ** (n - 1), x)
    return p


def phi(q):
    return Poly(cyclotomic_poly(q, x), x)


def proper_divisors(q):
    return [d for d in divisors(q) if d < q]


def prod_phi_proper(q):
    p = Poly(1, x)
    for d in proper_divisors(q):
        p *= phi(d)
    return p


def main():
    print("=== CYCLO-BRIDGE: сверка тождества G_q = Φ_q'·∏_{d|q,d<q}Φ_d (q ≤ 36) ===\n")
    bad = []
    for q in range(1, 37):
        g = G(q)
        rhs = phi(q).diff(x) * prod_phi_proper(q)
        # P1
        ok1 = expand(g.as_expr() - rhs.as_expr()) == 0
        # P2: G_q = Φ_q'·(x^q − 1)/Φ_q
        lhs2 = expand(g.as_expr() * phi(q).as_expr())
        rhs2 = expand(phi(q).diff(x).as_expr() * (x ** q - 1))
        ok2 = expand(lhs2 - rhs2) == 0
        # DIV-форма: (x^q−1)/(x^d−1) = 1+x^d+...+x^{q−d}
        divform = Poly(0, x)
        for d in divisors(q):
            gsum = sum(Poly(x ** (k * d), x) for k in range(0, q // d))
            divform += mobius(q // d) * d * Poly(x ** (d - 1), x) * gsum
        ok3 = expand(g.as_expr() - divform.as_expr()) == 0
        # LOG-форма (рациональная)
        logsum = 0
        for d in divisors(q):
            logsum += mobius(q // d) * d * x ** (d - 1) / (x ** d - 1)
        ok4 = simplify(logsum - phi(q).diff(x).as_expr() / phi(q).as_expr()) == 0
        status = "OK " if (ok1 and ok2 and ok3 and ok4) else "FAIL"
        if not (ok1 and ok2 and ok3 and ok4):
            bad.append(q)
        print(f"{status} q={q:>2}: deg G={g.degree():>2}, deg Φ={phi(q).degree()}, "
              f"deg(Φ'·∏')={rhs.degree():>2} | P1={'+' if ok1 else '-'} P2={'+' if ok2 else '-'} "
              f"DIV={'+' if ok3 else '-'} LOG={'+' if ok4 else '-'}")

    print()
    n_ok = 36 - len(bad)
    print(f"ИТОГ: {n_ok}/36 тождеств совпало" + (f"; РАСХОЖДЕНИЯ: {bad}" if bad else " (расхождений нет)"))

    print("\n=== Витрины q = 7, 12, 13 (явные многочлены) ===\n")
    for q in (7, 12, 13):
        g = G(q)
        rhs = phi(q).diff(x) * prod_phi_proper(q)
        print(f"q={q}:")
        print(f"  Φ_{q}    = {phi(q).as_expr()}")
        print(f"  Φ_{q}'   = {phi(q).diff(x).as_expr()}")
        print(f"  ∏_{{d|{q}, d<{q}}} Φ_d = {prod_phi_proper(q).as_expr()}")
        print(f"  G_{q}    = {g.as_expr()}")
        print(f"  RHS     = {expand(rhs.as_expr())}")
        print(f"  G_q = RHS? {expand(g.as_expr() - rhs.as_expr()) == 0}")
        print()

    # несколько классических частных значений c_q(n) для отчёта
    print("=== c_q(n) для витрин ===")
    for q in (7, 12, 13):
        vals = [c_q(q, n) for n in range(1, q + 1)]
        print(f"  q={q:>2}: c_q(1..q) = {vals}")


if __name__ == "__main__":
    main()
