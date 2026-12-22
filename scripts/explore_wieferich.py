"""Research v4: Wieferich hypothesis + extended reversed-pair search."""
import math
import gmpy2


def is_prime(n):
    return gmpy2.is_prime(n)


def factorize(n):
    factors = set()
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors.add(d)
            n //= d
        d += 1
    if n > 1:
        factors.add(n)
    return factors


def order_mod(n, b):
    phi = n
    for q in factorize(n):
        phi = phi // q * (q - 1)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def is_full_reptend(P, b):
    if not is_prime(P) or b % P == 0:
        return False
    phi = P - 1
    if pow(b, phi, P) != 1:
        return False
    return all(pow(b, phi // q, P) != 1 for q in factorize(phi))


def frac_period_digits(num, den, base):
    seen = {}
    r = num % den
    pos = 0
    while r not in seen:
        seen[r] = pos
        r = (r * base) % den
        pos += 1
    start = seen[r]
    period = pos - start
    r = num % den
    for _ in range(start):
        r = (r * base) % den
    out = []
    for _ in range(period):
        r *= base
        out.append(r // den)
        r %= den
    return out


def digits_to_int(ds, base):
    v = 0
    for d in ds:
        v = v * base + d
    return v


# ---------------------------------------------------------------- Wieferich
def check_wieferich(maxP=200, maxB=200):
    """If b^(P-1) == 1 mod P^2 (P is Wieferich prime base b), then
    period of 1/P^2 in base b is P-1, and digits(1/P^2)*P mod (b^(P-1)-1) == C(P,b)."""
    print("W. Wieferich primes base b (b^(P-1) == 1 mod P^2):")
    ok_all = True
    found = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b in range(2, maxB + 1):
            if b % P == 0 or not is_full_reptend(P, b):
                continue
            if pow(b, P - 1, P * P) == 1:
                found += 1
                per = order_mod(P * P, b)
                C = (pow(b, P - 1) - 1) // P
                mod = pow(b, P - 1) - 1
                d = frac_period_digits(1, P * P, b)
                prod = (digits_to_int(d, b) * P) % mod
                ok = (per == P - 1) and (prod == C)
                if not ok:
                    ok_all = False
                print(f"   Wieferich: P={P} b={b}: ord_(P^2)(b)={per} (==P-1: {per == P - 1}), "
                      f"digits(1/P^2)*P mod (b^(P-1)-1) == C: {prod == C}")
    print(f"   total Wieferich pairs (P<={maxP}, b<={maxB}): {found}; all OK: {ok_all}")
    return ok_all


# ---------------------------------------------------------------- extended reversed search
def find_reversed_D(base, maxD):
    found = []
    for D in range(3, maxD + 1):
        if math.gcd(D, base) != 1:
            continue
        p1 = frac_period_digits(1, D, base)
        L = len(p1)
        if L < 2:
            continue
        uniq = set()
        for m in range(1, D):
            if math.gcd(m, D) != 1:
                continue
            uniq.add(tuple(frac_period_digits(m, D, base)))
        revs = 0
        pals = 0
        for p in uniq:
            r = tuple(reversed(p))
            if r == p:
                pals += 1
            elif r in uniq:
                revs += 1
        if revs > 0 or pals > 0:
            found.append((D, order_mod(D, base), len(uniq), revs // 2, pals))
    return found


def check_extended(maxD=1000):
    print(f"J2. denominators with reversed pairs, base 10, D<= {maxD}:")
    f10 = find_reversed_D(10, maxD)
    for (D, o, n, r, pal) in f10:
        print(f"      D={D}: ord={o}, periods={n}, rev pairs={r}, pals={pal}")
    print("   sequence D:", [x[0] for x in f10])
    print(f"   base 7, D<= {maxD}:")
    f7 = find_reversed_D(7, maxD)
    print("   sequence D:", [x[0] for x in f7])


if __name__ == "__main__":
    print("=" * 78)
    print("ATH research v4")
    print("=" * 78)
    check_wieferich(200, 200)
    check_extended(1000)
    print("Done.")
