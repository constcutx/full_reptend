#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_quartic_periods.py — связь Re(B₁,ψ), Im(B₁,ψ) с биквадратичными периодами Гаусса
и представлением p = A²+B².

Классика (Гаусс, биквадратичные периоды): η_j = Σ_{a∈g^j⟨g⁴⟩} ζ_p^a.
Ищем эмпирические связи: (η₀−η₂), (η₁−η₃) ↔ (A, B, h(−4p)) и ↔ (Re(B), Im(B)).
"""
import cmath, math

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d*d <= n:
        if n % d == 0: return False
        d += 2
    return True

def legendre_sym(a, p):
    r = pow(a % p, (p-1)//2, p)
    return 0 if r == 0 else (1 if r == 1 else -1)

def prim_root(p):
    m = p - 1; facts = []; mm = m; d = 2
    while d*d <= mm:
        if mm % d == 0:
            facts.append(d)
            while mm % d == 0: mm //= d
        d += 1
    if mm > 1: facts.append(mm)
    for g in range(2, p):
        if all(pow(g, (p-1)//q, p) != 1 for q in facts):
            return g
    return None

def h_neg_4p(p):
    s = 0
    for a in range(1, 4*p):
        if a % 2 == 0: continue
        sgn = 1 if ((a-1)//2) % 2 == 0 else -1
        s += sgn * legendre_sym(a, p) * a
    return -s // (4*p)

def two_squares(p):
    """p = A² + B², A > 0 odd, B > 0."""
    for A in range(1, int(math.sqrt(p))+1):
        B2 = p - A*A
        B = int(math.sqrt(B2))
        if B*B == B2 and A % 2 == 1:
            return A, B
    return None, None

def quartic_data(p):
    """Периоды Гаусса порядка 4 + B₁,ψ (ψ(g)=i)."""
    g = prim_root(p)
    zeta = cmath.exp(2j*cmath.pi/p)
    eta = [0j]*4
    # классы g^j⟨g⁴⟩
    classes = [set() for _ in range(4)]
    r = 1
    for e in range(p-1):
        classes[e % 4].add(r)
        r = r*g % p
    for j in range(4):
        eta[j] = sum(zeta**a for a in classes[j])
    # B₁,ψ: S_0 − S_2 + i(S_1 − S_3), ψ(g^e) = i^e
    S = [sum(c) for c in classes]
    re = (S[0] - S[2])/p
    im = (S[1] - S[3])/p
    return eta, S, re, im

def main():
    print("Классические формулы ГАУССА для биквадратичных периодов (p = A²+B², A нечётно):")
    print("  (η₀−η₂)² + (η₁−η₃)² = −p  [всегда]")
    print("  (η₀−η₂)² − (η₁−η₃)² = ±A·√p ;  2(η₀−η₂)(η₁−η₃) = ±B·√p  [знаки согласованы с выбором g и A mod 4]")
    print("Проверка:")
    print(f"{'p':>6} {'A':>4} {'B':>4}  {'sum+p':>12}  {'diff/(A√p)':>12}  {'2prod/(B√p)':>12}")
    for p in (13, 157, 197, 293, 373, 557, 653, 677, 877):
        if not is_prime(p): continue
        A, B = two_squares(p)
        h = h_neg_4p(p)
        eta, S, re, im = quartic_data(p)
        d02 = eta[0] - eta[2]
        d13 = eta[1] - eta[3]
        sp = math.sqrt(p)
        s = d02*d02 + d13*d13
        d = d02*d02 - d13*d13
        pr = 2*d02*d13
        print(f"{p:>6} {A:>4} {B:>4}  {s.real+p:>12.4f}  {d.real/(A*sp):>12.4f}  {pr.real/(B*sp):>12.4f}")
    print("(sum+p ≈ 0; diff/(A√p) = ±1; 2prod/(B√p) = ±1)")

if __name__ == "__main__":
    main()
