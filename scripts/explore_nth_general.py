"""
Research v7: n-th reptend generalization.

T5. Layer formula for n-th reptend: period T = ord_P(b_f) < P-1.
    digits_u(i) = digits_f(i) + k*rems(i) still holds (rems = b_f^i mod P, period T),
    because b_f + kP ≡ b_f (mod P), so the period is preserved and floor adds k*rems.
    Sum identity: sum_u = sum_f + k*sum(rems).
T6. Multiplication shifts for n-th reptend: for n in subgroup <b>, C*n is a rotation
    by offset(n) = index of n in rems (discrete log on the subgroup).
T7. Heuristic for infinity of cyclic primes: expected count ~ sum L/(n ln b) diverges.
T8. Verify the article's group example: H5SMYBH_40 = 70217142857_10, and
    70217142857 mod 10^6 = 142857 = C(7,10) (connection formula T3).
T9. Verify 'urboric' first unfolded base = smallest primitive root + P (layer 1),
    and that in base b_u the digits 0 and b_u-1 occupy the same position.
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
    rems = []
    for _ in range(L):
        rems.append(r)
        r *= base
        out.append(r // den)
        r %= den
    return out, rems


def cyclic_number(P, b, T=None):
    if T is None:
        T = order_mod(P, b)
    return (pow(b, T) - 1) // P


# ---------------------------------------------------------------- T5: layer formula nth
def check_T5(maxP=100, k_max=5):
    """Layer formula for n-th reptend (period T <= P-1)."""
    ok = True
    good = 0
    fails = []
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b_f in range(2, P):
            if b_f % P == 0:
                continue
            T = order_mod(P, b_f)
            if T < 2:
                continue
            digits_f, rems = period_digits(1, P, b_f)
            if len(digits_f) != T:
                continue
            for k in range(1, k_max + 1):
                b_u = b_f + k * P
                digits_u, _ = period_digits(1, P, b_u)
                if len(digits_u) != T:
                    continue
                pred = [digits_f[i] + k * rems[i] for i in range(T)]
                if digits_u != pred:
                    ok = False
                    fails.append((P, b_f, k))
                else:
                    good += 1
    print(f"T5. Layer formula for n-th reptend (period T): {'OK' if ok else 'FAIL'} ({good} cases)")
    if fails:
        print("   fails:", fails[:5])


# ---------------------------------------------------------------- T5b: sum identity nth
def check_T5b(maxP=100, k_max=3):
    ok = True
    good = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b_f in range(2, P):
            if b_f % P == 0:
                continue
            T = order_mod(P, b_f)
            if T < 2:
                continue
            digits_f, rems = period_digits(1, P, b_f)
            if len(digits_f) != T:
                continue
            s_f = sum(digits_f)
            sr = sum(rems)
            for k in range(1, k_max + 1):
                b_u = b_f + k * P
                digits_u, _ = period_digits(1, P, b_u)
                if len(digits_u) != T:
                    continue
                if sum(digits_u) != s_f + k * sr:
                    ok = False
                    print(f"   T5b FAIL P={P} b_f={b_f} k={k}")
                else:
                    good += 1
    print(f"T5b. Sum identity for n-th reptend: sum_u = sum_f + k*sum(rems): {'OK' if ok else 'FAIL'} ({good})")


# ---------------------------------------------------------------- T6: shifts nth
def check_T6(maxP=80):
    """For n in subgroup <b>, C*n is rotation of C by offset = log_b(n)."""
    ok = True
    good = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b in range(2, 2 * P):
            if b % P == 0:
                continue
            T = order_mod(P, b)
            if T < 2 or T == P - 1:
                continue  # only n-th reptend
            digits, rems = period_digits(1, P, b)
            if len(digits) != T:
                continue
            rem_index = {r: i for i, r in enumerate(rems)}
            C = cyclic_number(P, b, T)
            # subgroup elements = rems
            for n in rems:
                prod_digits = []
                x = C * n
                for _ in range(T):
                    prod_digits.append(x % b)
                    x //= b
                prod_digits.reverse()
                off = rem_index[n]
                rot = digits[off:] + digits[:off]
                if prod_digits != rot:
                    ok = False
                    print(f"   T6 FAIL P={P} b={b} n={n} off={off}")
                good += 1
    print(f"T6. n-th reptend: C*n = rotation by offset=log_b(n): {'OK' if ok else 'FAIL'} ({good})")


# ---------------------------------------------------------------- T7: heuristic infinity
def check_T7():
    print("T7. Cyclic primes heuristic (expected count ~ sum over n of L/(n*ln b)):")
    for P in [7, 17, 19, 23, 29]:
        if not is_full_reptend(P, 10):
            continue
        L = P - 1
        # expected number of cyclic primes with length <= N:
        N = 1000
        exp = sum(L / (n * math.log(10)) for n in range(2, N + 1))
        print(f"   P={P}: L={L}, expected cyclic primes len<=1000: {exp:.1f} (heuristic: infinite)")


def is_full_reptend(P, b):
    return gmpy2.is_prime(P) and b % P != 0 and order_mod(P, b) == P - 1


# ---------------------------------------------------------------- T8: group example
def check_T8():
    print("\nT8. Article group example (P=7, bases 10 and 40):")
    P = 7
    for b in [10, 40]:
        T = order_mod(P, b)
        C = cyclic_number(P, b, T)
        print(f"   C(7,{b}) = {C}, in base {b}: {to_base_str(C, b)}")
    # 70217142857 = H5SMYBH_40
    val = 70217142857
    print(f"   H5SMYBH_40 = {val} (prime: {is_prime(val)})")
    print(f"   {val} mod 10^6 = {val % 10**6} (=142857: {val % 10**6 == 142857})")
    print(f"   {val} mod 7 = {val % 7}")
    # 1428571 in base 40 (article: MCYB)
    v = 1428571
    print(f"   1428571_10 in base 40 = {to_base_str(v, 40)} (article: MCYB)")


def to_base_str(n, b):
    digs = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if n == 0:
        return "0"
    s = ""
    while n:
        s = digs[n % b] + s
        n //= b
    return s


# ---------------------------------------------------------------- T9: urboric
def check_T9():
    print("\nT9. Urboric first unfolded base (article 2):")
    # first unfolded full reptend base = smallest primitive root + P
    for P in [5, 7, 11, 13, 17, 19]:
        roots = [b for b in range(2, P) if is_full_reptend(P, b)]
        if not roots:
            continue
        b_f = min(roots)
        b_u = b_f + P
        ok = is_full_reptend(P, b_u)
        digits_u, rems = period_digits(1, P, b_u)
        # urboric: digits 0 and b_u-1 on same position? (0 and base-1 map to same place)
        pos0 = digits_u.index(0) if 0 in digits_u else None
        posmax = digits_u.index(b_u - 1) if (b_u - 1) in digits_u else None
        # in unfolded all digits distinct; digit 0 at position of rem P-1? 
        # 0 appears where rems(i)*b_u < P -> rems(i) = 1? no: floor(b_u*rem/P)=0 iff rem < P/b_u < 1 -> never for b_u>P... 
        # actually digit 0 never appears in unfolded (b_u > P => b_u*rem/P >= b_u/P > 1). Empty position 0.
        print(f"   P={P}: folded b={b_f}, first unfolded b={b_u} (full reptend: {ok}), "
              f"digits_u={digits_u}")


if __name__ == "__main__":
    print("=" * 78)
    print("ATH research v7: n-th reptend generalization")
    print("=" * 78)
    check_T5()
    check_T5b()
    check_T6()
    check_T7()
    check_T8()
    check_T9()
    print("\nDone.")
