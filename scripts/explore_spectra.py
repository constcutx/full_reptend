"""
Research v13: digital spectra of proper reversed periods.

User observation: some periods of D=407 have the same digit SET as 1/7
(142857 -> {1,2,4,5,7,8}), others use {0,3,6,9} (multiples of 3).

Hypotheses to verify:
  V13.1. The digit set of any proper reversed period is a union of pairs {d, 9-d}
          (symmetric under 9's complement): d in set => 9-d in set.
  V13.2. Which D have periods with the 1/7 spectrum {1,2,4,5,7,8}?
          Which have {0,3,6,9}?
  V13.3. The digit sets of const-c D (481: {0,3,4,5,6,9}, 777: {0,1,2,7,8,9})
          and of 407 ({0,3,6,9}, {1,2,4,5,7,8}) - find pattern in terms of s=R/D.
"""
import math
from collections import Counter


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


def rev_num(n, T, b=10):
    r = 0
    for _ in range(T):
        r = r * b + (n % b)
        n //= b
    return r


def digits_set(n, T, b=10):
    s = set()
    for _ in range(T):
        s.add(n % b)
        n //= b
    return frozenset(s)


def analyze(D, b=10):
    """Return proper reversed pairs info: (T, list of (m, mp, period_num, digits_set))."""
    if math.gcd(D, b) != 1:
        return None
    T = order_mod(D, b)
    if T < 2:
        return None
    R = b ** T - 1
    if R % D != 0:
        return None
    s = R // D
    periods = {}
    for m in range(1, D):
        if math.gcd(m, D) != 1:
            continue
        p = (m * s) % R
        periods[p] = m
    pairs = []
    for p, m in periods.items():
        rv = rev_num(p, T)
        if rv == p:
            continue
        # rotation of p only
        x = p
        is_rot = False
        for _ in range(1, T):
            x = (x * b) % R
            if x == rv:
                is_rot = True
                break
        if is_rot:
            continue
        if rv not in periods:
            continue
        pairs.append((m, periods[rv], p, digits_set(p, T, b)))
    return {'T': T, 's': s, 'R': R, 'pairs': pairs}


def main():
    b = 10
    SPEC17 = frozenset([1, 2, 4, 5, 7, 8])   # spectrum of 1/7
    SPEC369 = frozenset([0, 3, 6, 9])        # multiples of 3
    print("=" * 80)
    print("V13. Digital spectra of proper reversed periods (base 10, D <= 2000)")
    print("=" * 80)
    hits_17 = []     # D with periods having 1/7 spectrum
    hits_369 = []    # D with periods having {0,3,6,9} spectrum
    all_sets = {}    # spectrum -> list of D
    print(f"{'D':>5} {'T':>2} {'s':>7} {'#pairs':>6} {'#sets':>5}  sets")
    for D in range(3, 2001):
        r = analyze(D, b)
        if r is None or not r['pairs']:
            continue
        sets = sorted(set(p[3] for p in r['pairs']))
        for st in sets:
            all_sets.setdefault(st, []).append(D)
            if st == SPEC17:
                hits_17.append((D, r['T'], r['s']))
            if st == SPEC369:
                hits_369.append((D, r['T'], r['s']))
        # 9-symmetry check
        sym = all(all((9 - d) in st for d in st) for st in sets)
        print(f"{D:>5} {r['T']:>2} {r['s']:>7} {len(r['pairs']):>6} {len(sets):>5}  "
              f"{[sorted(st) for st in sets]}  sym9={'Y' if sym else 'N'}")
    print()
    print("D с периодами со спектром 1/7 {1,2,4,5,7,8}:")
    print("  ", hits_17)
    print("D с периодами со спектром {0,3,6,9}:")
    print("  ", hits_369)
    print()
    print("Все встречающиеся спектры proper периодов (D <= 2000):")
    for st in sorted(all_sets, key=lambda x: sorted(x)):
        print(f"  {sorted(st)}: D = {all_sets[st][:25]}")


if __name__ == "__main__":
    main()
