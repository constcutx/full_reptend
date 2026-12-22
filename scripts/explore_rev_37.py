"""
Research v10: reversed-pair characterization for D = 37*k and other generators.

Goal: find for which k the denominator D = 37*k has PROPER reversed pairs
(both numerators coprime to D), and when the product c = m*m' mod D is constant.
Hypothesis candidates: k squarefree, ord_k(10) divisible by 3 (or k=3).
"""
import math
from sympy import factorint, isprime


def period_digits(num, den, base):
    seen = {}
    r = num % den
    pos = 0
    while r not in seen:
        seen[r] = pos
        r = (r * base) % den
        pos += 1
    start = seen[r]
    L = pos - start
    r = num % den
    for _ in range(start):
        r = (r * base) % den
    out = []
    for _ in range(L):
        r *= base
        out.append(r // den)
        r %= den
    return out


def rotations(p):
    L = len(p)
    return {tuple(p[s:] + p[:s]) for s in range(L)}


def order_mod(n, b):
    phi = n
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            phi -= phi // d
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        phi -= phi // m
    order = phi
    mm = phi
    facts = []
    dd = 2
    while dd * dd <= mm:
        if mm % dd == 0:
            facts.append(dd)
            while mm % dd == 0:
                mm //= dd
        dd += 1
    if mm > 1:
        facts.append(mm)
    for q in facts:
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def analyze(D, b=10, verbose=False):
    """Proper reversed pairs for D. Returns dict or None."""
    if math.gcd(D, b) != 1:
        return None
    T = order_mod(D, b)
    if T < 2:
        return None
    uniq = {}
    for m in range(1, D):
        if math.gcd(m, D) != 1:
            continue
        d = tuple(period_digits(m, D, b))
        if len(d) == T:
            uniq.setdefault(d, []).append(m)
    pairs = []
    for p in sorted(uniq):
        r = tuple(reversed(p))
        if r in uniq and r != p and r not in rotations(p):
            pairs.append((uniq[p][0], uniq[r][0], ''.join(map(str, p))))
    if not pairs:
        return None
    cs = {}
    for (m1, m2, p) in pairs:
        cs.setdefault((m1 * m2) % D, []).append((m1, m2))
    return {'T': T, 'n_pairs': len(pairs), 'c_values': sorted(cs), 'pairs': pairs}


def main():
    print("=" * 90)
    print("V5. D = 37*k: proper reversed pairs and constant c")
    print("=" * 90)
    print(f"{'k':>4} {'D':>5} {'sqfree':>6} {'ord_k10':>7} {'T':>3} {'pairs':>5} {'c values':<30}")
    const_k = []
    for k in range(2, 101):
        if math.gcd(k, 10) != 1:
            continue
        D = 37 * k
        r = analyze(D)
        ord_k = order_mod(k, 10) if math.gcd(k, 10) == 1 else '-'
        # squarefree?
        fac = factorint(k)
        sqfree = all(e == 1 for e in fac.values())
        ord3 = (ord_k % 3 == 0) if isinstance(ord_k, int) else False
        if r is None:
            continue
        cstr = str(r['c_values']) if len(r['c_values']) <= 4 else f"{len(r['c_values'])} vals"
        print(f"{k:>4} {D:>5} {str(sqfree):>6} {ord_k:>7} {r['T']:>3} {r['n_pairs']:>5} {cstr:<30}")
        if len(r['c_values']) == 1:
            const_k.append((k, D, r['c_values'][0], ord_k, sqfree))
    print("\nD = 37*k with CONSTANT c:")
    for k, D, c, ord_k, sqfree in const_k:
        print(f"   k={k} D={D}: c={c}, ord_k(10)={ord_k}, squarefree={sqfree}")
    print()
    print("=" * 90)
    print("V6. Other generators: D = 91*k (7*13), D = 101*k, D = 11*k")
    print("=" * 90)
    for gen, name in [(91, '91=7*13'), (101, '101'), (11, '11')]:
        consts = []
        for k in range(1, 51):
            if math.gcd(k, 10) != 1:
                continue
            D = gen * k
            if math.gcd(gen, k) != 1:
                continue
            r = analyze(D)
            if r is None:
                continue
            if len(r['c_values']) == 1:
                consts.append((k, D, r['c_values'][0], r['T']))
        print(f"  {name}: proper-pair D with constant c: {consts[:20]}")


if __name__ == "__main__":
    main()
