"""Generate numeric tables for the paper update (layer formula, offsets, entropy)."""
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


def is_full_reptend(P, b):
    if not is_prime(P) or b % P == 0:
        return False
    phi = P - 1
    if pow(b, phi, P) != 1:
        return False
    return all(pow(b, phi // q, P) != 1 for q in factorize(phi))


def cyclic_data(P, b):
    digits, rems = [], []
    rem = 1
    for _ in range(P - 1):
        digits.append((rem * b) // P)
        rems.append(rem)
        rem = (rem * b) % P
    return digits, rems


def cyclic_number(P, b):
    return (pow(b, P - 1) - 1) // P


def to_base_str(n, b):
    s = ""
    while n:
        d = n % b
        s = (str(d) if d < 10 else chr(ord('A') + d - 10)) + s
        n //= b
    return s or "0"


def shannon_entropy_bits(counts, total):
    h = 0.0
    for c in counts:
        if c > 0:
            p = c / total
            h -= p * math.log2(p)
    return h


# --- 1. Layer formula table for P = 7
print("=== 1. Layer formula: P = 7, folded base = 3 (rems = 3^i mod 7) ===")
P = 7
b_f = 3
digits_f, rems = cyclic_data(P, b_f)
print(f"folded base {b_f}: digits = {digits_f}, rems = {rems}, "
      f"C = {to_base_str(cyclic_number(P, b_f), b_f)}")
for k in range(1, 4):
    b_u = b_f + k * P
    if not is_full_reptend(P, b_u):
        continue
    digits_u, _ = cyclic_data(P, b_u)
    pred = [digits_f[i] + k * rems[i] for i in range(P - 1)]
    s_f = sum(digits_f)
    s_u = sum(digits_u)
    print(f"k={k} base={b_u}: digits_u = {digits_u} (pred {pred}), "
          f"sum = {s_u} = {s_f} + {k}*{P}*{P-1}//2 = {s_f + k*P*(P-1)//2}, "
          f"empty = {b_u - len(set(digits_u))} = b-P+1 = {b_u - P + 1}")

# --- 2. Offsets table = discrete logarithms
print("\n=== 2. Offsets = discrete logarithms (A054503) ===")
for P in [3, 5, 7, 11, 13, 17]:
    roots = [b for b in range(2, P) if is_full_reptend(P, b)]
    if not roots:
        continue
    g = min(roots)
    digits, rems = cyclic_data(P, g)
    rem_index = {r: i for i, r in enumerate(rems)}
    offsets = [rem_index[n] for n in range(1, P)]
    # discrete log: g^e = n
    dl = {}
    v = 1
    for e in range(P - 1):
        dl[v] = e
        v = (v * g) % P
    log_vals = [dl[n] for n in range(1, P)]
    print(f"P={P}: smallest primitive root g={g}, offsets n=1..{P-1} = {offsets}, "
          f"log_g(n) = {log_vals}, equal = {offsets == log_vals}")

# --- 3. Entropy folded vs unfolded
print("\n=== 3. Entropy: folded vs unfolded (bits per digit) ===")
for P in [5, 7, 11, 13, 17, 19, 23]:
    folded = [b for b in range(2, P) if is_full_reptend(P, b)]
    if not folded:
        continue
    b_f = min(folded)
    digits_f, _ = cyclic_data(P, b_f)
    cf = [0] * b_f
    for d in digits_f:
        cf[d] += 1
    hf = shannon_entropy_bits(cf, P - 1)
    b_u = b_f + P
    if not is_full_reptend(P, b_u):
        continue
    digits_u, _ = cyclic_data(P, b_u)
    cu = [0] * b_u
    for d in digits_u:
        cu[d] += 1
    hu = shannon_entropy_bits(cu, P - 1)
    print(f"P={P}: folded b={b_f} H={hf:.4f} (max {math.log2(b_f):.4f}), "
          f"unfolded b={b_u} H={hu:.4f} = log2(P-1)={math.log2(P-1):.4f}, "
          f"distinct digits = {len(set(digits_u))}")

# --- 4. Inverse problem examples
print("\n=== 4. Inverse problem (unfolded, b > P) ===")
for (P, b) in [(7, 10), (7, 17), (11, 13), (13, 15), (17, 20), (19, 21), (23, 28)]:
    if not is_full_reptend(P, b):
        continue
    C = cyclic_number(P, b)
    nd = len(to_base_str(C, b))
    ok1 = C % (b - 1) == 0
    ok2 = (C * P + 1) % b == 0
    ok3 = nd == P - 1
    print(f"P={P}, b={b}: C={C} (base-{b}: {to_base_str(C, b)}), "
          f"C%(b-1)=0: {ok1}, (C*P+1)%b=0: {ok2}, ndigits=P-1: {ok3}")

# --- 5. First few cyclic numbers for paper
print("\n=== 5. Cyclic numbers for full reptend primes in base 10 (A001913) ===")
cnt = 0
for P in range(3, 200):
    if is_full_reptend(P, 10):
        C = cyclic_number(P, 10)
        print(f"P={P}: C = {C}  ({P-1} digits)")
        cnt += 1
        if cnt >= 12:
            break

# --- 6. empty positions sequence
print("\n=== 6. empty positions for first unfolded base = smallest_primitive_root + 1 ===")
seq = []
for P in [p for p in range(3, 80) if is_prime(p)]:
    roots = [b for b in range(2, P) if is_full_reptend(P, b)]
    if not roots:
        continue
    b_f = min(roots)
    b_u = b_f + P
    if not is_full_reptend(P, b_u):
        continue
    digits_u, _ = cyclic_data(P, b_u)
    seq.append(b_u - len(set(digits_u)))
print(seq)
