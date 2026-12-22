"""
Quick hypothesis verifications from the 30-agent survey (2026-08-13, ~17:51).

Check 1 (S66): does Wieferich-ness break the k-gram balance of 1/P?
    Our T22 formula depends only on the SET of remainders {1..P-1}, so it should
    hold for ALL full reptend P including Wieferich (487). Stoneham/Nellore-Ward
    require primitive root mod P^2 — hypothesis: unnecessarily strong.
Check 2 (A19/H3): 125 = 5^3 in base 7 has reversed pairs with D_rev = 125.
Check 3 (A30/H1): prime denominators of convergents of log2(3/2) are n-th
    reptend in base 10; generate OEIS candidate (P, ord_10(P)).
Check 4 (A24/H-A2): digit-indicator word of folded full-reptend period is a
    palindrome (Midy corollary).
"""
import math
import time
from collections import Counter


def factorize(n):
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def euler_phi(n):
    f = factorize(n)
    r = n
    for p in f:
        r -= r // p
    return r


def order_mod(n, b):
    if math.gcd(n, b) != 1:
        return 0
    phi = euler_phi(n)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(sieve[i*i::i]))
        i += 1
    return [i for i in range(3, n + 1) if sieve[i]]


def period_digits(P, b):
    """Digits of 1/P (P full reptend in b): T = P-1 digits."""
    T = P - 1
    digits = []
    r = 1
    for _ in range(T):
        digits.append((b * r) // P)
        r = (b * r) % P
    return digits


def christoffel_mult(P, b, k):
    Bk = b ** k
    res = {}
    for j in range(Bk):
        m = ((j + 1) * P + Bk - 1) // Bk - ((j * P + Bk - 1) // Bk)
        if j == 0:
            m -= 1
        if j == Bk - 1 and P % Bk == 0:
            m -= 1
        res[j] = m
    return res


def check_1():
    print("=" * 70)
    print("Check 1: k-gram balance of Wieferich full-reptend primes (T22 vs Stoneham)")
    print("=" * 70)
    ok_formula = 0
    ok_balance = 0
    bad = []
    n_pairs = 0
    Ps = primes_upto(200)
    for P in Ps:
        for b in range(2, 201):
            if order_mod(P, b) != P - 1:
                continue
            if pow(b, P - 1, P * P) != 1:
                continue  # not Wieferich for base b
            n_pairs += 1
            digits = period_digits(P, b)
            T = P - 1
            for k in range(1, 4):
                if b ** k > 10 * P:
                    break
                Bk = b ** k
                obs = Counter()
                for i in range(T):
                    num = 0
                    for t in range(k):
                        num = num * b + digits[(i + t) % T]
                    obs[num] += 1
                formula = christoffel_mult(P, b, k)
                # compare with zero-handling (Counter misses zero-count grams)
                match = all(obs.get(j, 0) == formula[j] for j in range(Bk))
                if match:
                    ok_formula += 1
                else:
                    bad.append(('formula', P, b, k))
                lo = P // Bk
                hi = (P + Bk - 1) // Bk
                if all(lo <= obs.get(j, 0) <= hi for j in range(Bk)):
                    ok_balance += 1
                else:
                    bad.append(('balance', P, b, k))
    print(f"  Wieferich full-reptend pairs (P<=200,b<=200): {n_pairs}")
    print(f"  T22 Christoffel formula: {ok_formula} OK, violations: "
          f"{[x for x in bad if x[0]=='formula'][:5]}")
    print(f"  Balance property (floor/ceil): {ok_balance} OK, violations: "
          f"{[x for x in bad if x[0]=='balance'][:5]}")
    # P = 487 (Wieferich base 10)
    P = 487
    digits = period_digits(P, 10)
    T = P - 1
    print(f"  P=487 (Wieferich base 10), T={T}:")
    for k in (1, 2):
        Bk = 10 ** k
        obs = Counter()
        for i in range(T):
            num = 0
            for t in range(k):
                num = num * 10 + digits[(i + t) % T]
            obs[num] += 1
        formula = christoffel_mult(P, 10, k)
        print(f"    k={k}: formula match = {dict(obs) == formula}, "
              f"balance = {all((P//Bk) <= v <= (P+Bk-1)//Bk for v in obs.values())}")


def rev_num_digits(digits, b):
    r = 0
    for d in digits:
        r = r * b + d
    return r


def check_2():
    print("=" * 70)
    print("Check 2: reversed pairs in 1/125 base 7 (prediction D_rev = 125)")
    print("=" * 70)
    P_e, b = 125, 7
    T = order_mod(P_e, b)
    print(f"  ord_125(7) = {T}")
    digits = []
    r = 1
    for _ in range(T):
        digits.append((b * r) // P_e)
        r = (b * r) % P_e
    C = rev_num_digits(digits, b)
    rev_digits = list(reversed(digits))
    revC = rev_num_digits(rev_digits, b)
    R = b ** T - 1
    g = math.gcd(revC, R)
    D_rev = R // g
    print(f"  period digits (base 7): {''.join(map(str, digits))}")
    print(f"  C = {C}, rev(C) = {revC}, gcd(revC, 7^{T}-1) = {g}")
    print(f"  D_rev = {D_rev}  (prediction: 125 -> {D_rev == 125})")
    # S40/T18 formula: A = first half (m = T/2 digits)
    if T % 2 == 0:
        m = T // 2
        bm = b ** m
        A_digits = digits[:m]
        A = rev_num_digits(A_digits, b)
        revA = rev_num_digits(list(reversed(A_digits)), b)
        rhs = (bm - 1) * (bm - revA)
        print(f"  S40 check: (7^{m}-1)*(7^{m}-rev(A)) = {rhs}, rev(C)={revC}, "
              f"match={rhs == revC}")
        g2 = math.gcd(bm + 1, revA + 1)
        print(f"  g = gcd(7^{m}+1, rev(A)+1) = {g2}, D_rev = (7^{m}+1)/g = "
              f"{(bm + 1) // g2}")
    # pairs
    s = R // P_e
    pairs = []
    for m_ in range(1, P_e):
        if math.gcd(m_, P_e) != 1:
            continue
        p = m_ * s
        # reverse p as T-digit base-7 number
        dd = []
        x = p
        for _ in range(T):
            dd.append(x % b)
            x //= b
        rv = rev_num_digits(dd, b)
        if rv == p:
            continue
        # rotation check
        x = p
        is_rot = False
        for _ in range(1, T):
            x = (x * b) % R
            if x == rv:
                is_rot = True
                break
        if is_rot:
            continue
        if rv % s != 0:
            continue
        mp = rv // s
        if mp >= P_e or math.gcd(mp, P_e) != 1:
            continue
        pairs.append((m_, mp))
    cs = Counter((m_ * mp) % P_e for m_, mp in pairs)
    print(f"  proper nontrivial reversed pairs: {len(pairs)}")
    print(f"  c = m*m' mod 125 values: {dict(cs)}")
    print(f"  first pairs: {pairs[:6]}")


def check_3():
    print("=" * 70)
    print("Check 3: convergents of log2(3/2) as n-th reptend primes (base 10)")
    print("=" * 70)
    alpha = math.log2(3.0) - 1.0
    # continued fraction
    cf = []
    x = alpha
    for _ in range(40):
        a = int(math.floor(x))
        cf.append(a)
        frac = x - a
        if frac < 1e-15:
            break
        x = 1.0 / frac
        if abs(x - round(x)) < 1e-13:
            cf.append(int(round(x)))
            break
    # convergents
    h0, h1 = 0, 1
    k0, k1 = 1, 0
    rows = []
    for a in cf:
        h2 = a * h1 + h0
        k2 = a * k1 + k0
        h0, h1 = h1, h2
        k0, k1 = k1, k2
        rows.append((k2, h2))
    print(f"  cf(log2(3/2)) first terms: {cf}")
    print("  denominators D <= 10^13, prime ones with ord_10:")
    for D, num in rows:
        if D > 10 ** 13:
            break
        if not is_prime(D):
            continue
        T = order_mod(D, 10)
        k = (D - 1) // T if T else None
        print(f"    P={D}: ord_10={T}, k=(P-1)/T={k}, full={T == D - 1}")


def check_4():
    print("=" * 70)
    print("Check 4: digit-indicator of folded period is a palindrome")
    print("=" * 70)
    ok = 0
    bad = []
    for P in primes_upto(200):
        for b in range(2, P):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            I = [1 if any(d == j for d in digits) else 0 for j in range(b)]
            if I == list(reversed(I)):
                ok += 1
            else:
                bad.append((P, b, I))
    print(f"  palindrome indicators: {ok} OK, violations: {len(bad)} {bad[:5]}")


if __name__ == "__main__":
    check_1()
    check_2()
    check_3()
    check_4()
