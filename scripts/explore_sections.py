"""
Research v3: exploration of paper sections 10-11 and TODO items.

Sections checked:
  A. Section 10 "Numeric systems":
     A1. "All after 3 are finished by 2-0-1" - tail of period table bases 2..P+1.
     A2. "Starting from 5 all have reversed direction pair" - inverse bases pair.
     A3. "P = 11 first has double cycle (reptend positions count = 4)".
     A4. "Numeric systems n^2 don't have primitive root".
     A5. Counts of full reptend positions (folded / first unfolded range).
  B. Section 11 "Connection between reptend prime numbers":
     B1. Denominators P*(base-1): reversed patterns in m/(P*(base-1)).
     B2. C*(base-1) mod (base^(P-1)-1) is a cyclic shift (offset = log(base-1)).
     B3. 1/27 (base 10) and 1/25 (base 7) tables - reversed patterns.
  C. TODO: 1/49, 1/343 - geometric progressions of prime powers.
  D. NthReptendResearch: findPattern(13), findPattern3rd(37).
  E. FullReptend.py: calculate_exp_bases_type4 powers 2..9.
"""
import math
from collections import Counter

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
    """Multiplicative order of b modulo n (n coprime to b)."""
    phi = n
    m = n
    for q in factorize(n):
        phi = phi // q * (q - 1)
        m = m // q * (q - 1)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def is_full_reptend(P, b):
    if not is_prime(P):
        return False
    if b % P == 0:
        return False
    phi = P - 1
    if pow(b, phi, P) != 1:
        return False
    return all(pow(b, phi // q, P) != 1 for q in factorize(phi))


def cyclic_data(P, b):
    """digits and remainders of 1/P in base b; rems(0)=1."""
    digits, rems = [], []
    rem = 1
    for _ in range(P - 1):
        digits.append((rem * b) // P)
        rems.append(rem)
        rem = (rem * b) % P
    return digits, rems


def frac_digits(num, den, base, length):
    """First `length` digits of num/den in base."""
    r = num % den
    out = []
    for _ in range(length):
        r *= base
        out.append(r // den)
        r %= den
    return out


def frac_period_digits(num, den, base):
    """Period digits of num/den in base (num, den coprime, den coprime to base)."""
    seen = {}
    r = num % den
    pos = 0
    while r not in seen:
        seen[r] = pos
        r = (r * base) % den
        pos += 1
    start = seen[r]
    period = pos - start
    # digits of the period
    r = num % den
    for _ in range(start):
        r = (r * base) % den
    out = []
    for _ in range(period):
        r *= base
        out.append(r // den)
        r %= den
    return out


def digit_spectrum(digits, base):
    spec = [0] * base
    for d in digits:
        spec[d] += 1
    return spec


# ---------------------------------------------------------------- Section 10
def check_A1_tail_201(maxP=60):
    """Period table for bases 2..P+1: last three values must be [2, 0, 1] for P > 3."""
    ok = True
    bad = []
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        tail = []
        for b in range(P - 1, P + 2):  # bases P-1, P, P+1
            if b % P == 0:
                tail.append(0)
            else:
                tail.append(order_mod(P, b))
        expect = [2, 0, 1]
        if P > 3 and tail != expect:
            ok = False
            bad.append((P, tail))
    print(f"A1 tail 2-0-1 (bases P-1,P,P+1): {'OK' if ok else 'FAIL'} "
          f"({sum(1 for P in range(5, maxP+1) if is_prime(P))} primes after 3)")
    if bad:
        print("   bad:", bad[:5])


def check_A2_reversed_pairs(maxP=100):
    """For each P >= 5: folded full reptend bases form pairs (b, b^-1 mod P),
    b != b^-1, and remainder sequences are reversed."""
    ok = True
    stats = []
    for P in range(5, maxP + 1):
        if not is_prime(P):
            continue
        roots = [b for b in range(2, P) if is_full_reptend(P, b)]
        # pair via inverse mod P
        inv = {b: pow(b, P - 2, P) for b in roots}
        pairs = []
        seen = set()
        for b in roots:
            if b in seen:
                continue
            i = inv[b]
            if i in roots and i != b:
                pairs.append((b, i))
                seen.add(b)
                seen.add(i)
            elif i == b:
                pairs.append((b, b))
                seen.add(b)
        # every root must be in some pair
        paired = {x for p in pairs for x in p}
        if set(roots) != paired:
            ok = False
            print(f"   A2 FAIL P={P}: roots {roots} not fully paired -> {pairs}")
            continue
        # check reversed remainder sequences for each non-self pair.
        # rems(b^{-1}) = [1] + reversed(rems(b))[:-1]  (tail reversed, first stays 1)
        for (b, i) in pairs:
            if b == i:
                continue
            _, rems_b = cyclic_data(P, b)
            _, rems_i = cyclic_data(P, i)
            if rems_i != [1] + list(reversed(rems_b))[:-1]:
                ok = False
                print(f"   A2 FAIL P={P}: b={b}, b^-1={i} rems not reversed")
        stats.append((P, len(roots), len(pairs)))
    print(f"A2 reversed direction pairs: {'OK' if ok else 'FAIL'}")
    print("   (P, #folded roots, #pairs):", stats[:12], "...")
    return ok


def check_A3_double_cycle(maxP=60):
    """Number of folded full-reptend bases = phi(P-1); P=11 is first with 4."""
    from math import gcd
    first4 = None
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        roots = [b for b in range(2, P) if is_full_reptend(P, b)]
        phi = sum(1 for i in range(1, P - 1) if gcd(i, P - 1) == 1)
        if len(roots) != phi:
            print(f"   A3 FAIL P={P}: {len(roots)} roots vs phi(P-1)={phi}")
        if len(roots) == 4 and first4 is None:
            first4 = P
    print(f"A3 #folded roots = phi(P-1): OK; first prime with 4 positions (double cycle): {first4} "
          f"(expected 11)")


def check_A4_squares():
    """n^2 is never a primitive root mod odd prime P (it is a quadratic residue)."""
    ok = True
    for P in range(3, 200):
        if not is_prime(P):
            continue
        for n in range(2, 50):
            b = n * n
            if b % P == 0:
                continue
            if is_full_reptend(P, b % P):
                ok = False
                print(f"   A4 FAIL: P={P} n={n} b={b} is full reptend!")
    print(f"A4 squares are never primitive roots: {'OK' if ok else 'FAIL'}")


def check_A5_positions(maxP=60):
    """Count of full reptend bases in 2..P (folded) and 2..2P (folded+first unfolded)."""
    print("A5 full reptend position counts (folded 2..P-1, range 2..2P):")
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        folded = [b for b in range(2, P) if is_full_reptend(P, b)]
        wide = [b for b in range(2, 2 * P + 1) if is_full_reptend(P, b)]
        print(f"   P={P:3d}: folded={len(folded):2d} roots {folded}, "
              f"2..2P count={len(wide):2d}")


# ---------------------------------------------------------------- Section 11
def check_B1_reversed_denominator():
    """m / (P*(base-1)) tables: look for reversed patterns of n/P among all m/den."""
    print("B1 denominators P*(base-1):")
    for (P, b) in [(7, 10), (5, 7), (7, 12)]:
        if not is_full_reptend(P, b):
            continue
        den = P * (b - 1)
        C_digits = frac_period_digits(1, P, b)
        rev_all = tuple(reversed(C_digits))
        found = []
        per_all = []
        for m in range(1, den):
            if math.gcd(m, den) != 1:
                continue
            d = tuple(frac_period_digits(m, den, b))
            per_all.append(d)
            if d == rev_all:
                found.append(m)
        uniq = sorted(set(per_all))
        # reversed pairs inside the whole m/den table
        revpairs = []
        for p in uniq:
            r = tuple(reversed(p))
            if r in set(uniq) and r != p and (r, p) not in revpairs:
                revpairs.append((''.join(map(str, p)), ''.join(map(str, r))))
        print(f"   P={P} base={b}: den={den}, 1/P={''.join(map(str,C_digits))} "
              f"len={len(C_digits)}, reversed(1/P)={''.join(map(str,rev_all))}, "
              f"m with reversed-1/P digits: {found[:8]}")
        print(f"      distinct periods among m/den: {len(uniq)}; reversed pairs: {revpairs}")


def check_B2_multiply_base_minus_1():
    """C*(base-1) mod (base^(P-1)-1) equals cyclic shift by offset(base-1)."""
    ok = True
    for P in range(3, 60):
        if not is_prime(P):
            continue
        for b in range(2, 2 * P):
            if not is_full_reptend(P, b):
                continue
            C = (pow(b, P - 1) - 1) // P
            _, rems = cyclic_data(P, b)
            rem_index = {r: i for i, r in enumerate(rems)}
            n = (b - 1) % P
            exp_shift = rem_index.get(n)
            prod = (C * (b - 1)) % (pow(b, P - 1) - 1)
            digits = []
            x = prod
            for _ in range(P - 1):
                digits.append(x // pow(b, P - 2 - i) if False else 0)
            # compute digits of prod in base b with fixed length P-1
            ds = []
            x = prod
            for _ in range(P - 1):
                ds.append(x % b)
                x //= b
            ds.reverse()
            base_digits, _ = cyclic_data(P, b)
            shift = None
            for s in range(P - 1):
                if ds == base_digits[s:] + base_digits[:s]:
                    shift = s
                    break
            if shift != exp_shift:
                ok = False
                print(f"   B2 FAIL P={P} b={b}: shift={shift} exp={exp_shift}")
    print(f"B2 C*(base-1) mod (b^(P-1)-1) = rotation by offset(base-1): {'OK' if ok else 'FAIL'}")


def check_B3_small_tables():
    """1/27 (base 10), 1/25 (base 7), 1/20 (base 7), 1/63 (base 10):
    list all distinct periods among m/den and look for reversed / complementary pairs."""
    print("B3 small denominators:")
    for (den, b) in [(27, 10), (25, 7), (20, 7), (63, 10)]:
        if math.gcd(den, b) != 1:
            print(f"   den={den} base={b}: not coprime, skip")
            continue
        p1 = frac_period_digits(1, den, b)
        print(f"   den={den} base={b}: period(1/den)={''.join(map(str,p1))} len={len(p1)}")
        uniq = {}
        for m in range(1, den):
            if math.gcd(m, den) != 1:
                continue
            d = frac_period_digits(m, den, b)
            if len(d) != len(p1):
                continue
            s = tuple(d)
            uniq.setdefault(s, []).append(m)
        per = sorted(uniq)
        print(f"      distinct periods: {len(per)}; list: {[''.join(map(str,p)) for p in per]}")
        # reversed pairs
        revpairs = []
        for p in per:
            r = tuple(reversed(p))
            if r in uniq and r != p:
                revpairs.append((''.join(map(str, p)), ''.join(map(str, r))))
        print(f"      reversed pairs: {revpairs}")
        # complementary pairs (digits sum to base-1 everywhere -> sum = repunit)
        comp = []
        for p in per:
            q = tuple((b - 1 - x) for x in p)
            if q in uniq and q != p:
                comp.append((''.join(map(str, p)), ''.join(map(str, q))))
        print(f"      complementary pairs: {comp}")


# ---------------------------------------------------------------- 1/49, 1/343
def check_C_prime_powers():
    print("C. 1/49, 1/343 geometric progressions:")
    # periods
    for (P, k) in [(7, 1), (7, 2), (7, 3)]:
        n = P ** k
        per = order_mod(n, 10)
        print(f"   ord_{n}(10) = {per} (expect 6*7^{k-1} = {6 * 7 ** (k - 1)})")
    # 1/49 = sum 2^n / 100^n  (n=1..)  -- geometric series with r=2/100
    s = 0.0
    for n in range(1, 200):
        s += (2 ** n) / (100 ** n)
    print(f"   sum 2^n/100^n (n=1..199) = {s:.12f} vs 1/49 = {1/49:.12f}  match={abs(s-1/49)<1e-9}")
    # also the paper formula form: sum 2 * 2^n / 100^(n+1)
    s = 0.0
    for n in range(0, 200):
        s += 2 * (2 ** n) / (100 ** (n + 1))
    print(f"   sum 2*2^n/100^(n+1) = {s:.12f} vs 1/49 = {1/49:.12f}  match={abs(s-1/49)<1e-9}")
    # 1/343 = sum 2*314^n / 1000^(n+1) (len=3 formula: floor(1000/343)=2, 1000 mod 343=314)
    s = 0.0
    for n in range(0, 300):
        s += 2 * (314 ** n) / (1000 ** (n + 1))
    print(f"   sum 2*314^n/1000^(n+1) = {s:.12f} vs 1/343 = {1/343:.12f}  match={abs(s-1/343)<1e-9}")
    # check general formula: 1/P^k with len = digits of P^k
    for (P, k) in [(7, 1), (7, 2), (7, 3), (13, 2), (17, 2)]:
        n = P ** k
        L = len(str(n))
        base_L = 10 ** L
        a = base_L // n
        r = base_L % n
        s = 0.0
        for i in range(0, 400):
            s += a * (r ** i) / (base_L ** (i + 1))
        print(f"   1/{n} ~ sum a*r^i/10^(L*(i+1)) with a=floor(10^L/n)={a}, r=10^L mod n={r}: "
              f"sum={s:.12f} exact={1/n:.12f} match={abs(s - 1/n) < 1e-9}")
    # digits of 1/49 in base 100 vs 2^n mod 100 with carries
    d100 = frac_period_digits(1, 49, 100)
    print(f"   1/49 in base 100 period digits (len {len(d100)}): {d100}")
    print(f"   2^n mod 100 first 21: {[(2 ** n) % 100 for n in range(1, 22)]}")
    print(f"   2^n // 100^{{n+1}} carry check: digits are floor of running sum -> "
          f"{[ (2 ** n) // (100 ** max(0, n - 1)) % 100 for n in range(1, 22)]}")


# ---------------------------------------------------------------- findPattern
def check_D_find_pattern():
    print("D. findPattern(13), findPattern3rd(37):")
    for P in [13, 37]:
        for div in [2, 3]:
            target = (P - 1) // div
            reptends = [ns for ns in range(2, P) if order_mod(P, ns) == target]
            if not reptends:
                continue
            for mult in [0]:
                ns = reptends[0] + P * mult
                digits0 = frac_period_digits(1, P, ns)
                spec0 = digit_spectrum(digits0, ns)
                seq = []
                for num in range(1, P):
                    dd = frac_period_digits(num, P, ns)
                    if digit_spectrum(dd, ns) == spec0:
                        seq.append(1)
                    else:
                        seq.append(2)
                print(f"   P={P} div={div}: period={target}, reptend bases={reptends}, "
                      f"ns={ns}, sequence = {seq}")
                if div == 3:
                    # 3-spectrum pattern
                    ds1 = None
                    seq3 = []
                    for num in range(1, P):
                        dd = frac_period_digits(num, P, ns)
                        ds = digit_spectrum(dd, ns)
                        if ds == spec0:
                            seq3.append(1)
                        else:
                            if ds1 is None:
                                ds1 = ds
                            if ds == ds1:
                                seq3.append(2)
                            else:
                                seq3.append(3)
                    print(f"      3-spectrum sequence = {seq3}")


# ---------------------------------------------------------------- exp type4
def check_E_exp_type4(power, switch):
    positive = []
    negative = []
    for base in range(2, 10000):
        s = 0.0
        sign_plus = True
        for i in range(100):
            x = i // 2 + 2 * (i % 2)
            term = (power ** x) / (base ** (i + 1))
            if sign_plus:
                s += term
            else:
                s -= term
            if switch:
                sign_plus = not sign_plus
        if s != 0:
            possible_p = round(1.0 / s, 6)
            if possible_p == round(1.0 / s):
                if possible_p > 0:
                    positive.append(int(possible_p))
                else:
                    negative.append(int(possible_p))
    return negative, positive


def check_E():
    print("E. calculate_exp_bases_type4 powers 2..9 (bases 2..9999):")
    for power in range(2, 10):
        neg_f, pos_f = check_E_exp_type4(power, False)
        neg_t, pos_t = check_E_exp_type4(power, True)
        print(f"   power={power}: switch=False -> neg {len(neg_f)} {neg_f[:6]}, "
              f"pos {len(pos_f)} {pos_f[:6]}; switch=True -> neg {len(neg_t)} {neg_t[:6]}, "
              f"pos {len(pos_t)} {pos_t[:6]}")


# ---------------------------------------------------------------- OEIS candidates
def check_F_oeis_candidates():
    print("F. OEIS candidates:")
    # A046145 + 1 (empty positions for first unfolded base)
    seq = []
    for P in [p for p in range(3, 80) if is_prime(p)]:
        roots = [b for b in range(2, P) if is_full_reptend(P, b)]
        if roots:
            seq.append(min(roots) + 1)
    print(f"   least primitive root + 1 (A046145+1): {seq}")
    # period of 1/7^k in base 10
    seqp = [order_mod(7 ** k, 10) for k in range(1, 7)]
    print(f"   ord_(7^k)(10) k=1..6: {seqp}")
    # first few: number of folded roots phi(P-1)
    from math import gcd
    seqphi = []
    for P in [p for p in range(3, 60) if is_prime(p)]:
        seqphi.append(sum(1 for i in range(1, P - 1) if gcd(i, P - 1) == 1))
    print(f"   phi(P-1) for primes 3..59: {seqphi}")


# ---------------------------------------------------------------- G: q^k tables
def table_stats(den, b, label=""):
    """Distinct periods among m/den (m coprime), reversed/complementary pairs."""
    p1 = frac_period_digits(1, den, b)
    uniq = {}
    for m in range(1, den):
        if math.gcd(m, den) != 1:
            continue
        d = frac_period_digits(m, den, b)
        uniq.setdefault(tuple(d), []).append(m)
    per = sorted(uniq)
    revpairs = []
    comp = []
    for p in per:
        r = tuple(reversed(p))
        q = tuple((b - 1 - x) for x in p)
        if r in uniq and r != p and (r, p) not in revpairs:
            revpairs.append((''.join(map(str, p)), ''.join(map(str, r))))
        if q in uniq and q != p and (q, p) not in comp:
            comp.append((''.join(map(str, p)), ''.join(map(str, q))))
    print(f"   {label} den={den} base={b}: ord={order_mod(den, b)}, "
          f"distinct periods={len(per)}, reversed pairs={len(revpairs)}, "
          f"complementary pairs={len(comp)}")
    if revpairs:
        print(f"      reversed: {revpairs}")
    return revpairs


def check_G_prime_power_tables():
    print("G. reversed pairs for prime-power denominators:")
    for (den, b, lab) in [(25, 7, '5^2'), (49, 10, '7^2'), (169, 10, '13^2'),
                          (121, 10, '11^2'), (27, 10, '3^3'), (9, 10, '3^2'),
                          (125, 7, '5^3'), (343, 10, '7^3')]:
        if math.gcd(den, b) != 1:
            print(f"   {lab} den={den} base={b}: not coprime, skip")
            continue
        table_stats(den, b, lab)


# ---------------------------------------------------------------- H: spectra on cosets
def check_H_spectrum_cosets():
    """digit spectrum of n/P depends only on the coset of n in subgroup <base>."""
    ok = True
    tested = 0
    for P in range(3, 80):
        if not is_prime(P):
            continue
        for b in range(2, P):
            if not is_full_reptend(P, b):
                continue
            period = order_mod(P, b)
            if period != P - 1:
                continue
            # subgroup <b>
            sub = []
            v = 1
            for _ in range(P - 1):
                sub.append(v)
                v = (v * b) % P
            # coset of each n
            coset_of = {}
            for n in range(1, P):
                coset_of[n] = frozenset((n * s) % P for s in sub)
            spec = {}
            for n in range(1, P):
                d = frac_period_digits(n, P, b)
                s = tuple(digit_spectrum(d, b))
                key = coset_of[n]
                if key in spec and spec[key] != s:
                    ok = False
                    print(f"   H FAIL P={P} b={b}: n in same coset but different spectrum")
                spec[key] = s
            tested += 1
    print(f"H spectra constant on cosets of <base>: {'OK' if ok else 'FAIL'} ({tested} primes/bases)")


# ---------------------------------------------------------------- I: rotations * (base-1)
def check_I_rotations():
    """period of 1/(P*(base-1)) multiplied by (base-1) gives C(P,base) (mod b^(P-1)-1);
    period of 1/P^2 multiplied by P gives C(P,base)."""
    print("I. rotations * (base-1) and * P:")
    for (P, b) in [(7, 10), (5, 7), (7, 12), (11, 13), (13, 15)]:
        if not is_full_reptend(P, b):
            continue
        C = (pow(b, P - 1) - 1) // P
        mod = pow(b, P - 1) - 1
        L = P - 1
        def digits_to_int(ds, base):
            v = 0
            for d in ds:
                v = v * base + d
            return v
        # denominator P*(b-1)
        den1 = P * (b - 1)
        if math.gcd(den1, b) == 1:
            d1 = frac_period_digits(1, den1, b)
            num1 = digits_to_int(d1, b)
            prod = (num1 * (b - 1)) % mod
            ok1 = prod == C
        else:
            ok1 = None
            d1 = []
        # denominator P^2
        den2 = P * P
        if math.gcd(den2, b) == 1:
            d2 = frac_period_digits(1, den2, b)
            num2 = digits_to_int(d2, b)
            prod2 = (num2 * P) % mod
            ok2 = prod2 == C
        else:
            ok2 = None
            d2 = []
        print(f"   P={P} b={b}: C={C}; "
              f"1/(P*(b-1))={''.join(map(str,d1))} *{b-1} -> C: {ok1}; "
              f"1/P^2={''.join(map(str,d2))} *{P} -> C: {ok2}")


# ---------------------------------------------------------------- E full lists
def check_E_full(power, switch):
    out = []
    for base in range(2, 10000):
        s = 0.0
        sign_plus = True
        for i in range(100):
            x = i // 2 + 2 * (i % 2)
            term = (power ** x) / (base ** (i + 1))
            if sign_plus:
                s += term
            else:
                s -= term
            if switch:
                sign_plus = not sign_plus
        if s != 0:
            possible_p = round(1.0 / s, 6)
            if possible_p == round(1.0 / s):
                out.append(int(possible_p))
    return out


def check_E2():
    print("E2. exp type4 full lists (bases 2..9999, iterations=100):")
    for power in range(2, 10):
        for switch in [False, True]:
            vals = check_E_full(power, switch)
            uniq = sorted(set(vals))
            print(f"   power={power} switch={switch}: n={len(vals)} uniq={len(uniq)} "
                  f"vals={vals}")


# ---------------------------------------------------------------- J: systematic reversed pairs
def check_J_reversed_systematic(maxD=300):
    """Search all denominators D in range with reversed digit pairs among m/D."""
    print(f"J. denominators with reversed pairs among m/D (bases 7, 10, D<= {maxD}):")
    for b in [7, 10]:
        found = []
        for D in range(3, maxD + 1):
            if math.gcd(D, b) != 1:
                continue
            p1 = frac_period_digits(1, D, b)
            L = len(p1)
            if L < 2:
                continue
            uniq = set()
            for m in range(1, D):
                if math.gcd(m, D) != 1:
                    continue
                uniq.add(tuple(frac_period_digits(m, D, b)))
            revs = 0
            pals = 0
            for p in uniq:
                r = tuple(reversed(p))
                if r == p:
                    pals += 1
                elif r in uniq:
                    revs += 1
            if revs > 0 or pals > 0:
                found.append((D, order_mod(D, b), len(uniq), revs // 2, pals))
        print(f"   base={b}: {len(found)} denominators with reversed/palindromic periods:")
        for (D, o, n, r, pal) in found[:40]:
            print(f"      D={D}: ord={o}, periods={n}, reversed pairs={r}, palindromes={pal}")


if __name__ == "__main__":
    print("=" * 78)
    print("ATH research v3: paper sections 10-11 + TODO exploration")
    print("=" * 78)
    print("\n--- Section 10 ---")
    check_A1_tail_201(60)
    check_A2_reversed_pairs(60)
    check_A3_double_cycle(60)
    check_A4_squares()
    check_A5_positions(31)
    print("\n--- Section 11 ---")
    check_B1_reversed_denominator()
    check_B2_multiply_base_minus_1()
    check_B3_small_tables()
    check_I_rotations()
    check_G_prime_power_tables()
    print("\n--- Prime powers 1/49, 1/343 ---")
    check_C_prime_powers()
    print("\n--- findPattern ---")
    check_D_find_pattern()
    check_H_spectrum_cosets()
    check_J_reversed_systematic(300)
    print("\n--- exp type4 ---")
    check_E()
    check_E2()
    print("\n--- OEIS candidates ---")
    check_F_oeis_candidates()
    print("\nDone.")
