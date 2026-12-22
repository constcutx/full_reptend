"""
Research v9: reversed-pair numerators structure.
Open question S26: for D=481 all nontrivial reversed pairs (m, m') satisfy
m*m' == 40 (mod 481). Investigate:
  V1. Pairs (m, m') lie in different orbits of multiplication by b.
  V2. The constant c = m*m' mod D: when is it constant? Relation to D, T, b^(T/2).
  V3. Full list of D <= 1000 with constant c (single value for all nontrivial pairs).
"""
import math
from sympy import factorint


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


def analyze_D(D, b=10):
    """Find nontrivial reversed pairs and orbit structure."""
    if math.gcd(D, b) != 1:
        return None
    T = order_mod(D, b)
    if T < 2:
        return None
    # all numerators with full-length period
    uniq = {}
    for m in range(1, D):
        if math.gcd(m, D) != 1:
            continue
        d = tuple(period_digits(m, D, b))
        if len(d) == T:
            uniq.setdefault(d, []).append(m)
    # orbits under multiplication by b
    orbits = []
    seen = set()
    for m in uniq.values():
        for x in m:
            if x in seen:
                continue
            orb = []
            y = x
            while y not in seen:
                seen.add(y)
                orb.append(y)
                y = (y * b) % D
            orbits.append(orb)
    # nontrivial reversed pairs
    pairs = []
    for p in sorted(uniq):
        r = tuple(reversed(p))
        if r in uniq and r != p and r not in rotations(p):
            m1 = uniq[p][0]
            m2 = uniq[r][0]
            pairs.append((m1, m2, tuple(p)))
    # constants c = m*m' mod D
    cs = {}
    for (m1, m2, p) in pairs:
        c = (m1 * m2) % D
        cs.setdefault(c, []).append((m1, m2))
    # orbit membership
    orb_of = {}
    for i, orb in enumerate(orbits):
        for x in orb:
            orb_of[x] = i
    cross = all(orb_of[m1] != orb_of[m2] for (m1, m2, p) in pairs) if pairs else None
    return {
        'D': D, 'T': T, 'factor': factorint(D), 'n_pairs': len(pairs),
        'c_values': sorted(cs), 'n_orbits': len(orbits), 'cross_orbits': cross,
        'pairs_sample': [(m1, m2) for (m1, m2, p) in pairs[:4]],
    }


def main():
    print("V1-V3. Reversed-pair structure (base 10, D <= 500):")
    print(f"{'D':>4} {'T':>2} {'fact':<20} {'pairs':>5} {'c values':<24} {'orbits':>6} cross")
    const_list = []
    for D in range(3, 501):
        r = analyze_D(D)
        if r is None or r['n_pairs'] == 0:
            continue
        fac = '*'.join(f'{p}^{e}' for p, e in sorted(r['factor'].items()))
        print(f"{D:>4} {r['T']:>2} {fac:<20} {r['n_pairs']:>5} "
              f"{str(r['c_values']):<24} {r['n_orbits']:>6} {r['cross_orbits']}")
        if len(r['c_values']) == 1:
            const_list.append((D, r['T'], r['c_values'][0], fac))
    print("\nD with CONSTANT c (single value for all nontrivial pairs):")
    for D, T, c, fac in const_list:
        print(f"   D={D}: T={T}, c={c}, {fac}")
    print(f"\ncount: {len(const_list)}")


if __name__ == "__main__":
    main()
