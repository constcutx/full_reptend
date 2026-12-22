"""
Research v8: reversed-period denominator theorem + uniform unfolded for n-th reptend.

T10. THEOREM (reversed denominator): for any P (prime), period T = ord_P(10):
     minimal denominator of reversed(period(1/P)) divides 10^(T/2)+1 when T even.
     In fact D_rev = (10^T-1)/gcd(rev, 10^T-1) and D_rev | 10^(T/2)+1 for T even.
T11. Uniform unfolded n-th reptend: for b > P (unfolded), the T period digits
     of n-th reptend fraction are all DISTINCT (=> entropy log2(T), empty = b - T).
"""
import math
from sympy import isprime, factorint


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
    d = 2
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


def check_T10(maxP=200):
    """D_rev | 10^(T/2)+1 for even T."""
    ok = True
    good = 0
    fails = []
    for P in range(3, maxP + 1):
        if not isprime(P):
            continue
        for b in range(2, min(2 * P, 50)):
            if b % P == 0:
                continue
            T = order_mod(P, b)
            if T < 2 or T % 2 != 0:
                continue
            per = period_digits(1, P, b)
            if len(per) != T:
                continue
            rev = 0
            for d in reversed(per):
                rev = rev * b + d
            R = b ** T - 1
            g = math.gcd(rev, R)
            Dp = R // g
            half = b ** (T // 2) + 1
            if half % Dp != 0:
                ok = False
                fails.append((P, b, T, Dp))
            else:
                good += 1
    print(f"T10. D_rev | b^(T/2)+1 (T even): {'OK' if ok else 'FAIL'} ({good} cases)")
    if fails:
        print("   fails:", fails[:8])
    return ok


def check_T10b(maxP=200):
    """Exact: D_rev = (b^(T/2)+1)/t, t small. Show K = D_rev/P factors."""
    print("T10b. D_rev factorization for n-th reptend (base 10):")
    for P in range(3, maxP + 1):
        if not isprime(P):
            continue
        b = 10
        if b % P == 0:
            continue
        T = order_mod(P, b)
        if T < 2:
            continue
        per = period_digits(1, P, b)
        if len(per) != T:
            continue
        rev = 0
        for d in reversed(per):
            rev = rev * b + d
        R = b ** T - 1
        g = math.gcd(rev, R)
        Dp = R // g
        if Dp % P != 0:
            continue
        print(f"   P={P:3d} T={T:2d}: D_rev={Dp:12d} = P * {Dp//P:8d} = P * {factorint(Dp//P)}"
              f"   half+1={b**(T//2)+1 if T%2==0 else 'n/a'}")


def check_T11(maxP=120, maxB=120):
    """Unfolded (b > P) n-th reptend: T period digits all distinct."""
    ok = True
    good = 0
    bad = []
    for P in range(3, maxP + 1):
        if not isprime(P):
            continue
        for b in range(P + 1, maxB + 1):
            if b % P == 0:
                continue
            T = order_mod(P, b)
            if T < 2:
                continue
            per = period_digits(1, P, b)
            if len(per) != T:
                continue
            if len(set(per)) != T:
                ok = False
                bad.append((P, b, T, len(set(per))))
            else:
                good += 1
    print(f"T11. Unfolded n-th reptend: T distinct digits: {'OK' if ok else 'FAIL'} ({good} cases)")
    if bad:
        print("   counterexamples:", bad[:10])
    return ok


if __name__ == "__main__":
    print("=" * 78)
    print("ATH research v8: reversed denominator theorem + uniform unfolded n-th")
    print("=" * 78)
    check_T10(200)
    check_T10b(120)
    check_T11(120, 120)
    print("\nDone.")
