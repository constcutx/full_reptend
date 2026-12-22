"""Research v12: full const-c search base 10 (optimized)."""
import math
from sympy import factorint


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
    digs = []
    for _ in range(T):
        digs.append(n % b)
        n //= b
    # digs = младшие разряды первыми; обращение цифр
    r = 0
    for d in reversed(digs):
        r = r * b + d
    return r


def analyze(D, b=10, maxD=None):
    if math.gcd(D, b) != 1:
        return None
    T = order_mod(D, b)
    if T < 2:
        return None
    R = b ** T - 1
    if R % D != 0:
        return None
    s = R // D
    # все периоды coprime m: p = m*s, ротации заранее
    periods = {}   # p -> m
    for m in range(1, D):
        if math.gcd(m, D) != 1:
            continue
        p = (m * s) % R
        periods[p] = m
    # множество всех ротаций
    all_rots = set()
    for p in periods:
        x = p
        for _ in range(T):
            all_rots.add(x)
            x = (x * b) % R
    Svals = set()
    npairs = 0
    for p, m in periods.items():
        rv = rev_num(p, T)
        if rv in all_rots or rv == p:
            continue
        if rv not in periods:
            continue
        mp = periods[rv]
        # проверим: rv % s == 0 автоматически (rv = период => rv = mp*s)
        Svals.add((p * rv) % R)
        npairs += 1
    if npairs == 0:
        return None
    return {'T': T, 'S': sorted(Svals), 'n_pairs': npairs // 2}


def main():
    print("const-c D (base 10, D <= 1500):")
    consts = []
    for D in range(3, 1501):
        r = analyze(D)
        if r is None:
            continue
        if len(r['S']) == 1:
            consts.append((D, r['T'], r['S'][0], factorint(D)))
    for D, T, S, fac in consts:
        k = D // 37 if D % 37 == 0 else None
        print(f"  D={D}: T={T}, S={S}, {fac}, k=D/37={k}")


if __name__ == "__main__":
    main()
