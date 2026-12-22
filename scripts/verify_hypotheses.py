"""
Research v2: verification of hypotheses about full reptend primes and cyclic numbers.

Corrected remainder sequence: rems = [b^0, b^1, ..., b^(P-2)] mod P = [1, b%P, ...]
(remainders BEFORE each digit), so digit(i) = floor(b * rems(i) / P).

Hypotheses:
  H1. Layer formula: for folded base b_f (full reptend, b_f < P) and
      unfolded base b_u = b_f + k*P (k>=1, full reptend):
      digits_u(i) = digits_f(i) + k*rems(i), rems(i) = b_f^i mod P.
      Consequence: sum(digits_u) = sum(digits_f) + k*P*(P-1)/2.
  H1c. Unfolded form: all P-1 digits are DISTINCT (uniform distribution);
       empty digit positions = b_u - (P-1) = b_u - P + 1;
       entropy = log2(P-1) bits.
  H2. Multiplication shift: offset(n) == index of n in rems sequence.
  H3. Sum of Movements (cyclic digit differences) == 0.
  H4. Folded form: all b_f positions used; entropy < log2(b_f).
      Unfolded: entropy == log2(P-1) exactly (uniform over distinct digits).
  H5. Cyclic numbers C unique over (P, base) grid.
  H6. Inverse: from C recover (P, base) uniquely for UNFOLDED forms (b > P).
  H7. C mod (base-1) == 0.
  H8. For P and Pn full reptend in base, Pn mod base == P:
      digit_spectrum(Pn) == digit_spectrum(P) + (Pn//base).
  H9. Columns of n/P table contain same digit set; half are reversed copies.
  H10. Reversed fraction positions via P1*P2 denominator (base 10, P1=7, P2=13).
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


def is_full_reptend(P, b):
    if not is_prime(P):
        return False
    if b % P == 0:
        return False
    phi = P - 1
    if pow(b, phi, P) != 1:
        return False
    for q in factorize(phi):
        if pow(b, phi // q, P) == 1:
            return False
    return True


def cyclic_data(P, b):
    """Digits and remainders of 1/P in base b.
    rems(i) = b^i mod P, rems(0) = 1; digit(i) = floor(b * rems(i) / P)."""
    digits = []
    rems = []
    rem = 1
    for i in range(P - 1):
        d = (rem * b) // P
        digits.append(d)
        rems.append(rem)
        rem = (rem * b) % P
    return digits, rems


def cyclic_number(P, b):
    return (pow(b, P - 1) - 1) // P


def digits_of_number(n, b, length):
    out = []
    for _ in range(length):
        out.append(n % b)
        n //= b
    out.reverse()
    return out


def rotation(digits, offset):
    offset %= len(digits)
    return digits[offset:] + digits[:offset]


def shannon_entropy_bits(counts, total):
    h = 0.0
    for c in counts:
        if c > 0:
            p = c / total
            h -= p * math.log2(p)
    return h


def num_digits_in_base(n, b):
    nd = 0
    while n > 0:
        n //= b
        nd += 1
    return nd


def check_layer_formula(maxP=100, k_max=5):
    ok = True
    good = 0
    fails = []
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        folded = [b for b in range(2, P) if is_full_reptend(P, b)]
        for b_f in folded:
            digits_f, rems = cyclic_data(P, b_f)
            for k in range(1, k_max + 1):
                b_u = b_f + k * P
                if not is_full_reptend(P, b_u):
                    continue
                digits_u, _ = cyclic_data(P, b_u)
                pred = [digits_f[i] + k * rems[i] for i in range(P - 1)]
                if digits_u != pred:
                    ok = False
                    fails.append((P, b_f, k))
                else:
                    good += 1
    print(f"H1 layer formula: {'OK' if ok else 'FAIL'} ({good} cases, {len(fails)} fails)")
    if fails:
        print("   first fails:", fails[:8])
    return ok


def check_layer_sums(maxP=100, k_max=5):
    ok = True
    good = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        folded = [b for b in range(2, P) if is_full_reptend(P, b)]
        for b_f in folded:
            digits_f, _ = cyclic_data(P, b_f)
            s_f = sum(digits_f)
            for k in range(1, k_max + 1):
                b_u = b_f + k * P
                if not is_full_reptend(P, b_u):
                    continue
                digits_u, _ = cyclic_data(P, b_u)
                pred = s_f + k * P * (P - 1) // 2
                if sum(digits_u) != pred:
                    ok = False
                else:
                    good += 1
    print(f"H1b sum formula: {'OK' if ok else 'FAIL'} ({good} cases)")


def check_unfolded_distinct(maxP=100, k_max=5):
    """Unfolded cyclic digits are all distinct; empty = b_u - P + 1; entropy = log2(P-1)."""
    ok_distinct = True
    ok_empty = True
    ok_entropy = True
    good = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        folded = [b for b in range(2, P) if is_full_reptend(P, b)]
        for b_f in folded:
            for k in range(1, k_max + 1):
                b_u = b_f + k * P
                if not is_full_reptend(P, b_u):
                    continue
                digits_u, _ = cyclic_data(P, b_u)
                if len(set(digits_u)) != P - 1:
                    ok_distinct = False
                    print(f"   distinct FAIL P={P} b_u={b_u}")
                if b_u - len(set(digits_u)) != b_u - P + 1:
                    ok_empty = False
                spec = Counter(digits_u)
                h = shannon_entropy_bits([spec.get(i, 0) for i in range(b_u)], P - 1)
                if abs(h - math.log2(P - 1)) > 1e-9:
                    ok_entropy = False
                    print(f"   entropy FAIL P={P} b_u={b_u} H={h:.6f} log2(P-1)={math.log2(P-1):.6f}")
                good += 1
    print(f"H1c unfolded: distinct={'OK' if ok_distinct else 'FAIL'}, "
          f"empty=b-P+1={'OK' if ok_empty else 'FAIL'}, "
          f"entropy=log2(P-1)={'OK' if ok_entropy else 'FAIL'} ({good} cases)")


def check_folded_used(maxP=100):
    """Folded form uses all digit positions 0..b_f-1."""
    ok = True
    good = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        folded = [b for b in range(2, P) if is_full_reptend(P, b)]
        for b_f in folded:
            digits_f, _ = cyclic_data(P, b_f)
            if set(digits_f) != set(range(b_f)):
                ok = False
                print(f"   folded FAIL P={P} b_f={b_f} used={sorted(set(digits_f))}")
            else:
                good += 1
    print(f"H4 folded uses all positions: {'OK' if ok else 'FAIL'} ({good} cases)")


def check_offset(maxP=100):
    ok = True
    good = 0
    checked = 0
    ex = None
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b in range(2, P * 2):
            if not is_full_reptend(P, b):
                continue
            digits, rems = cyclic_data(P, b)
            rem_index = {r: i for i, r in enumerate(rems)}
            pos_by_digit = {}
            for i, d in enumerate(digits):
                pos_by_digit.setdefault(d, []).append(i)
            C = cyclic_number(P, b)
            for n in range(1, P):
                prod_digits = digits_of_number(C * n, b, P - 1)
                first_d = (n * b) // P
                shift = None
                for cand in pos_by_digit.get(first_d, []):
                    if rotation(digits, cand) == prod_digits:
                        shift = cand
                        break
                checked += 1
                if shift == rem_index.get(n):
                    good += 1
                else:
                    ok = False
                if ex is None and P == 7 and b == 10:
                    ex = [rem_index.get(n) for n in range(1, P)]
    print(f"H2 offset(n) == index in remainders: {'OK' if ok else 'FAIL'} ({good}/{checked})")
    if ex:
        print(f"   offsets for P=7 base=10 (n=1..6): {ex}")
    return ok


def check_movements(maxP=100):
    ok = True
    good = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b in range(2, P * 2):
            if not is_full_reptend(P, b):
                continue
            digits, _ = cyclic_data(P, b)
            moves = [digits[(i + 1) % (P - 1)] - digits[i] for i in range(P - 1)]
            if sum(moves) != 0:
                ok = False
            else:
                good += 1
    print(f"H3 sum(Movements) == 0: {'OK' if ok else 'FAIL'} ({good} cases)")


def check_uniqueness(maxP=200, maxBase=200):
    seen = {}
    dup = []
    h7_ok = True
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b in range(2, maxBase + 1):
            if not is_full_reptend(P, b):
                continue
            C = cyclic_number(P, b)
            if C % (b - 1) != 0:
                h7_ok = False
            if C in seen:
                dup.append((seen[C], (P, b), C))
            else:
                seen[C] = (P, b)
    print(f"H5 unique C: {'OK' if not dup else 'FAIL'} ({len(seen)} cyclic numbers, {len(dup)} dups)")
    print(f"H7 C mod (base-1) == 0: {'OK' if h7_ok else 'FAIL'}")
    return not dup


def check_inverse_unfolded(maxP=120, maxBase=120):
    """Inverse recovery works for unfolded forms (b > P)."""
    pairs = []
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b in range(2, maxBase + 1):
            if not is_full_reptend(P, b):
                continue
            pairs.append((P, b))
    by_bb_nd = {}
    for (P, b) in pairs:
        by_bb_nd.setdefault((b, P - 1), []).append(P)
    ok = True
    tested = 0
    for (P, b) in pairs:
        if b <= P:      # folded: leading zeros break digit-count recovery
            continue
        C = cyclic_number(P, b)
        found = []
        for bb in range(2, maxBase + 1):
            if C % (bb - 1) != 0:
                continue
            nd = num_digits_in_base(C, bb)
            for bp in by_bb_nd.get((bb, nd), []):
                if (C * bp + 1) % bb == 0:
                    found.append((bp, bb))
        tested += 1
        if (P, b) not in found:
            ok = False
            print(f"   H6 FAIL P={P} b={b}: candidates {found[:5]}")
            break
    print(f"H6 inverse for unfolded (b>P): {'OK' if ok else 'FAIL'} ({tested} tests)")


def check_bins_addition(maxP=300):
    ok = True
    good = 0
    for b in [10]:
        for P in range(3, maxP + 1):
            if not is_prime(P) or not is_full_reptend(P, b):
                continue
            digits_P, _ = cyclic_data(P, b)
            spec_P = [0] * b
            for d in digits_P:
                spec_P[d] += 1
            for Pn in range(P + 1, maxP * 2 + 1):
                if not is_prime(Pn) or Pn % b != P:
                    continue
                if not is_full_reptend(Pn, b):
                    continue
                digits_Pn, _ = cyclic_data(Pn, b)
                spec_Pn = [0] * b
                for d in digits_Pn:
                    spec_Pn[d] += 1
                add = Pn // b
                pred = [spec_P[i] + add for i in range(b)]
                if spec_Pn != pred:
                    ok = False
                else:
                    good += 1
    print(f"H8 spectrum(Pn) = spectrum(P) + Pn//base: {'OK' if ok else 'FAIL'} ({good} cases)")


def check_nP_columns(maxP=50):
    ok = True
    good = 0
    for P in range(3, maxP + 1):
        if not is_prime(P):
            continue
        for b in range(2, P * 2):
            if not is_full_reptend(P, b):
                continue
            digits, _ = cyclic_data(P, b)
            C = cyclic_number(P, b)
            rows = [digits_of_number(C * n, b, P - 1) for n in range(1, P)]
            columns = [[rows[n][col] for n in range(P - 1)] for col in range(P - 1)]
            sets = [frozenset(c) for c in columns]
            if len(set(sets)) != 1:
                ok = False
                continue
            good += 1
    print(f"H9 n/P columns same digit set: {'OK' if ok else 'FAIL'} ({good} cases)")


def check_reversed_positions():
    P1, P2, base = 7, 13, 10
    nums7 = [69, 38, 16, 75, 53, 22]
    nums13 = [30, 59, 88, 27, 47, 76, 15, 44, 64, 3, 32, 61]
    ok7 = [x % 7 for x in nums7] == [6, 3, 2, 5, 4, 1]
    ok13 = [x % 13 for x in nums13] == [4, 7, 10, 1, 8, 11, 2, 5, 12, 3, 6, 9]

    def digits_frac(num, den, base, length):
        r = num % den
        out = []
        for _ in range(length):
            r *= base
            out.append(r // den)
            r %= den
        return out

    rev_ok = True
    for i, n in enumerate(range(1, P1)):
        d_n = digits_frac(n, P1, base, P1 - 1)
        d_k = digits_frac(nums7[i], P1 * P2, base, P1 - 1)
        if d_k != list(reversed(d_n)):
            rev_ok = False
    print(f"H10 reversed via 91: P=7 {'OK' if ok7 else 'FAIL'}, P=13 {'OK' if ok13 else 'FAIL'}, "
          f"digits reversed {'OK' if rev_ok else 'FAIL'}")


def collect_sequences(maxP=100):
    primes_list = [p for p in range(2, maxP + 1) if is_prime(p)]
    seq_phi = []
    seq_least = []
    seq_offsets = None
    for P in primes_list:
        roots = [b for b in range(2, P) if is_full_reptend(P, b)]
        # number of primitive roots mod P = phi(P-1)
        from math import gcd
        phi = sum(1 for i in range(1, P) if gcd(i, P) == 1)
        seq_phi.append(phi)
        seq_least.append(min(roots) if roots else None)
    digits, rems = cyclic_data(7, 10)
    rem_index = {r: i for i, r in enumerate(rems)}
    seq_offsets = [rem_index[n] for n in range(1, 7)]
    print("\nOEIS candidates:")
    print(f"  phi(P) for primes 2..{maxP}: {seq_phi}")
    print(f"  least primitive root (folded full-reptend base): {seq_least}")
    print(f"  offsets n=1..6, P=7 base=10: {seq_offsets}")


if __name__ == "__main__":
    print("=" * 70)
    print("ATH research v2 (corrected remainder sequence)")
    print("=" * 70)
    check_layer_formula(100)
    check_layer_sums(100)
    check_unfolded_distinct(100)
    check_folded_used(100)
    check_offset(100)
    check_movements(100)
    check_uniqueness(200, 200)
    check_inverse_unfolded(120, 120)
    check_bins_addition(300)
    check_nP_columns(50)
    check_reversed_positions()
    collect_sequences(100)
