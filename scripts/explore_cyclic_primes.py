"""
Research v6: cyclic primes (new class of primes from the author's habr article)
+ sub-cyclic primes + connection formula between numeric systems.

From habr articles:
  - "Новый класс простых чисел, который я открыл случайно" (2021)
  - "Обратные простые числа сквозь призму систем счисления" (2022)

Ideas to verify:
  T1. Cyclic primes: substrings of the infinite repetition of the cyclic number C(P,b)
      that are prime. For P=7,b=10 (C=142857) the first lengths are
      7,8,13,15,25,29,31,34,41,104,273,304,355,440,571,823,2215,2523,4379,4510,7553,7679,9536
      (23 primes below 10^1000).
  T2. Sub-cyclic primes: prime PREFIXES of the cyclic string (shorter than C):
      for P=7,b=10: 2, 5, 7, 71, 571, 2857, 28571. Claimed finite set.
  T3. Connection formula: C(P, k*b) = ((k^(P-1)-1)/P)*b^(P-1) + C(P,b) for gcd(k,P)=1.
      Consequence: C(P, k*b) mod b^(P-1) = C(P,b), i.e. in base b the cyclic number
      of base k*b ends with the cyclic number of base b. Explains groups {10,40}, {12,24}.
  T4. Cyclic primes from n-th reptend periods (e.g. 1/13 = 076923 period 6, k=2):
      769230769... and 1538461...
"""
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
    if not gmpy2.is_prime(P) or b % P == 0:
        return False
    return order_mod(P, b) == P - 1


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


def cyclic_number(P, b):
    return (pow(b, P - 1) - 1) // P


# ---------------------------------------------------------------- T1: cyclic primes
def find_cyclic_primes(P, b, max_len, max_found=40):
    """Substrings of infinite repetition of period of 1/P in base b, that are primes
    (interpreted as base-b numbers, leading digit nonzero). Return list of lengths."""
    per = period_digits(1, P, b)
    L = len(per)
    s = ''.join(map(str, per))
    s2 = (s * 3)  # enough repetition
    found = []
    for n in range(2, max_len + 1):
        # check all starting positions (L of them) for length n
        for start in range(L):
            if s2[start] == '0':
                continue
            sub = (s * ((n + start + L - 1) // L + 1))[start:start + n]
            val = int(sub, b)
            if is_prime(val):
                found.append((n, start, sub[:40]))
                break  # first occurrence per length (like in the article)
        if len(found) >= max_found:
            break
    return found


def check_T1():
    print("T1. Cyclic primes (substrings of repeated period, prime):")
    # P=7, b=10 - compare with article lengths
    P, b = 7, 10
    article = [7, 8, 13, 15, 25, 29, 31, 34, 41, 104, 273, 304, 355, 440, 571, 823,
               2215, 2523, 4379, 4510, 7553, 7679, 9536]
    found = find_cyclic_primes(P, b, 200)
    lens = [n for n, s, sub in found]
    print(f"   P=7 b=10: first lengths {lens}")
    print(f"   article first 9: {article[:9]}, match: {lens[:9] == article[:9]}")
    # substrings
    per = ''.join(map(str, period_digits(1, P, b)))
    for n, start, sub in found[:9]:
        print(f"      len={n}: start={start} {sub}...")
    # P=17, 19, 23
    for P in [17, 19, 23, 29]:
        if not is_full_reptend(P, 10):
            continue
        found = find_cyclic_primes(P, 10, 100, max_found=12)
        lens = [n for n, s, sub in found]
        print(f"   P={P} b=10: first cyclic-prime lengths: {lens}")


# ---------------------------------------------------------------- T2: sub-cyclic primes
def find_subcyclic_primes(P, b):
    """Prime prefixes of all rotations of the period (shorter than full period).
    For P=7,b=10 the article lists: 2, 5, 7, 71, 571, 2857, 28571."""
    per = period_digits(1, P, b)
    L = len(per)
    s = ''.join(map(str, per))
    s2 = s * 2
    found = set()
    for start in range(L):
        for n in range(1, L):  # shorter than period
            if s2[start] == '0':
                continue
            sub = s2[start:start + n]
            val = int(sub, b)
            if is_prime(val):
                found.add(val)
    return sorted(found)


def check_T2():
    print("\nT2. Sub-cyclic primes (prime prefixes of rotations, shorter than period):")
    for P, b in [(7, 10), (17, 10), (19, 10), (23, 10), (29, 10)]:
        if not is_full_reptend(P, b):
            continue
        subs = find_subcyclic_primes(P, b)
        print(f"   P={P} b={b}: {subs}")
    print("   (article P=7: 2, 5, 7, 71, 571, 2857, 28571)")


# ---------------------------------------------------------------- T3: connection formula
def check_T3(maxP=50, maxK=200):
    """C(P, k*b) = ((k^(P-1)-1)/P)*b^(P-1) + C(P,b)  for gcd(k,P)=1, both full reptend."""
    ok = True
    good = 0
    groups = {}
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        # first folded base b0 = smallest primitive root
        roots = [b for b in range(2, P) if is_full_reptend(P, b)]
        if not roots:
            continue
        for b in roots:
            for k in range(1, maxK + 1):
                b2 = k * b
                if b2 % P == 0:
                    continue
                if not is_full_reptend(P, b2):
                    continue
                C1 = cyclic_number(P, b)
                C2 = cyclic_number(P, b2)
                # formula: C2 = ((k^(P-1)-1)//P) * b^(P-1) + C1
                q = (pow(k, P - 1, P * P) - 1) // P  # careful: (k^(P-1)-1)/P integer iff k^(P-1)≡1 mod P
                # k^(P-1) mod P == 1 always (Fermat) if gcd(k,P)=1; but division must be exact on integers
                q = (pow(k, P - 1) - 1) // P
                pred = q * pow(b, P - 1) + C1
                if pred != C2:
                    ok = False
                    print(f"   T3 FAIL P={P} b={b} k={k} b2={b2}")
                else:
                    good += 1
                # group: C(P,b2) mod b^(P-1) == C(P,b)
                if C2 % pow(b, P - 1) != C1:
                    ok = False
                    print(f"   T3b FAIL P={P} b={b} k={k} b2={b2}")
                groups.setdefault(P, set()).add(b2)
    print(f"\nT3. C(P,k*b) = ((k^(P-1)-1)/P)*b^(P-1) + C(P,b): {'OK' if ok else 'FAIL'} ({good} cases)")
    # show groups for P=7
    P = 7
    gr = sorted(x for x in groups.get(P, []) if x < 200)
    print(f"   P=7 group bases (b2 = k*b0, b0=3): {gr[:30]}")
    print(f"   -> bases with same 'tail' C(7,3)=C(7,10) mod 3^6 / 10^6")


# ---------------------------------------------------------------- T4: n-th reptend cyclic primes
def check_T4():
    print("\nT4. Cyclic primes from n-th reptend periods:")
    # P=13, period 6 (k=2): 1/13 = 076923, 2/13 = 153846
    for (P, b) in [(13, 10)]:
        T = order_mod(P, b)
        print(f"   P={P} b={b}: period T={T}, k={(P-1)//T}")
        for num in range(1, T + 1):  # fractions with the same period length
            per = period_digits(num, P, b)
            if len(per) != T:
                continue
            s = ''.join(map(str, per))
            print(f"      {num}/{P} = 0.({s})")
            # cyclic primes from this period
            found = find_cyclic_primes_from_string(s, b, 60, max_found=5)
            print(f"         cyclic prime lengths: {found}")
    # P=37 b=10: period 3 (1/37 = 027)
    P, b = 37, 10
    T = order_mod(P, b)
    print(f"   P={P} b={b}: period T={T}")
    for num in range(1, T + 1):
        per = period_digits(num, P, b)
        if len(per) != T:
            continue
        s = ''.join(map(str, per))
        found = find_cyclic_primes_from_string(s, b, 50, max_found=5)
        print(f"      {num}/{P} = 0.({s}): cyclic prime lengths {found}")


def find_cyclic_primes_from_string(per_str, b, max_len, max_found=5):
    L = len(per_str)
    s = per_str
    found = []
    for n in range(1, max_len + 1):
        for start in range(L):
            if s[start] == '0':
                continue
            sub = (s * ((n + start + L - 1) // L + 1))[start:start + n]
            val = int(sub, b)
            if is_prime(val):
                found.append((n, start, sub[:30]))
                break
        if len(found) >= max_found:
            break
    return found


if __name__ == "__main__":
    print("=" * 78)
    print("ATH research v6: cyclic primes / sub-cyclic primes / system connections")
    print("=" * 78)
    check_T1()
    check_T2()
    check_T3()
    check_T4()
    print("\nDone.")
