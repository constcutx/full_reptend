"""
Research v11: extended search for constant c (reversed pairs).
V7. D = 37*k, k up to 300: which k give constant c? pattern?
V8. Base 7: denominators with nontrivial reversed pairs - constant c?
V9. General formula check: m*s == c*R/D (mod R) for all nontrivial proper pairs.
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


def analyze(D, b=10):
    """Returns None or dict with T, pairs, c_values, and formula check."""
    if math.gcd(D, b) != 1:
        return None
    T = order_mod(D, b)
    if T < 2:
        return None
    R = b ** T - 1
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
    # c values and formula check m*s == c*R/D (mod R)
    cs = {}
    formula_ok = True
    for (m, mp, pstr) in pairs:
        s = int(''.join(map(str, reversed([int(ch) for ch in pstr])))) if b <= 10 else None
        if b <= 10:
            # s = rev period as number in base b
            digs = [int(ch) for ch in pstr]
            s = 0
            for dg in reversed(digs):
                s = s * b + dg
            c = (m * mp) % D
            lhs = (m * s) % R
            rhs = (c * (R // D)) % R if R % D == 0 else None
            if rhs is not None and lhs != rhs:
                formula_ok = False
            cs.setdefault(c, []).append((m, mp))
    return {'T': T, 'n_pairs': len(pairs), 'c_values': sorted(cs), 'formula_ok': formula_ok}


def main():
    print("V7. D = 37*k, k <= 300 (base 10): k with constant c")
    const = []
    allk = []
    for k in range(2, 301):
        if math.gcd(k, 10) != 1:
            continue
        D = 37 * k
        r = analyze(D)
        if r is None:
            continue
        allk.append(k)
        if len(r['c_values']) == 1:
            const.append((k, r['T'], r['c_values'][0]))
    print(f"   all k with proper pairs: {allk}")
    print(f"   k with CONSTANT c: {const}")
    print()
    print("V8. Base 7: denominators with nontrivial proper pairs, constant c?")
    const7 = []
    for D in range(3, 1001):
        r = analyze(D, 7)
        if r is None:
            continue
        if len(r['c_values']) == 1:
            const7.append((D, r['T'], r['c_values'][0]))
    print(f"   D (base 7) with constant c: {const7}")
    print()
    print("V9. Formula m*s == c*(b^T-1)/D (mod b^T-1) check:")
    ok_all = True
    total = 0
    for D in range(3, 601):
        r = analyze(D, 10)
        if r is None:
            continue
        total += 1
        if not r['formula_ok']:
            ok_all = False
            print(f"   FAIL D={D}")
    print(f"   checked {total} D (base 10, proper pairs): formula OK = {ok_all}")


if __name__ == "__main__":
    main()
