"""
Own checks while the 30 survey subagents work (2026-08-13).

C1: S39 generalization to composite bases b = s^2 * b0 (b0 prime, b0 == 1 mod 4):
    no P with ord_P(b) = (P-1)/d for odd d with b0 | d.
C2: safe primes (P = 2q+1, q prime) among full reptend champions base 10.
C3: sign of digit permutation (unfolded period, b > P) via Zolotarev
    (sign of permutation r -> b*r mod P = (b/P)); check sign of DIGIT permutation.
C4: Artin-Mertens partial sums: sum 1/P over FR[10] vs A * ln ln x.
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
    for d in range(2, int(n**0.5) + 1):
        if n % d == 0:
            return False
    return True

def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(sieve[i*i::i]))
        i += 1
    return [i for i in range(3, n + 1) if sieve[i]]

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

def order_exact(b, P, T):
    ordv = T
    for q in factorize(T):
        while ordv % q == 0 and pow(b, ordv // q, P) == 1:
            ordv //= q
    return ordv

def check_C1():
    print("=" * 70)
    print("C1: S39 for composite b = s^2 * b0, b0 prime == 1 mod 4, b0 | d (odd)")
    print("=" * 70)
    LIM = 200000
    Ps = primes_upto(LIM)
    cases = [(4, 5), (9, 5), (16, 5), (25, 13), (36, 5), (49, 5), (100, 13),
             (4, 13), (9, 13), (8, 5), (20, 5), (45, 5), (50, 13)]
    for (b, d) in cases:
        # d must be odd multiple of b0
        b0 = None
        for p in factorize(b):
            if p % 4 == 1:
                b0 = p
        if b0 is None:
            print(f"  b={b}: no prime factor 1 mod 4, skip")
            continue
        dd = d
        if dd % 2 == 0:
            dd *= 2  # keep odd: ensure odd
        if dd % 2 == 0:
            dd += b0 * (dd % 2)
        # ensure dd odd and b0 | dd
        if dd % 2 == 0:
            dd += b0
        hits = []
        for P in Ps:
            if (P - 1) % dd != 0:
                continue
            T = (P - 1) // dd
            if pow(b, T, P) != 1:
                continue
            if order_exact(b, P, T) == T:
                hits.append(P)
        print(f"  b={b} (b0={b0}), d={dd}: hits={len(hits)} {hits[:5]}")

def check_C2():
    print("=" * 70)
    print("C2: safe primes among FR[10] and champions")
    print("=" * 70)
    LIM = 100000
    Ps = primes_upto(LIM)
    fr10 = [P for P in Ps if order_mod(P, 10) == P - 1]
    safe = [P for P in Ps if (P - 1) // 2 in Ps]
    fr_safe = [P for P in fr10 if (P - 1) // 2 in set(Ps)]
    print(f"  primes <= {LIM}: {len(Ps)}; safe primes: {len(safe)} "
          f"({len(safe)/len(Ps):.4f})")
    print(f"  FR[10]: {len(fr10)}; FR & safe: {len(fr_safe)} "
          f"({len(fr_safe)/len(fr10):.4f})")
    print(f"  among safe primes, FR[10] share: {len(fr_safe)/len(safe):.4f} "
          f"(expect Artin ~0.3739)")
    # champions: primes with max number of FR bases among 2..101
    print("  top-10 champions by #FR bases in 2..101 (from data):")
    cnt = Counter()
    for P in Ps:
        c = sum(1 for b in range(2, 102) if order_mod(P, b) == P - 1)
        if c > 0:
            cnt[P] = c
    top = cnt.most_common(10)
    for P, c in top:
        q = (P - 1) // 2
        print(f"    P={P} bases={c} P-1=2*{q} qprime={is_prime(q)}")

def check_C3():
    print("=" * 70)
    print("C3: sign of unfolded digit permutation via Zolotarev")
    print("=" * 70)
    # sign of permutation r -> b*r mod P on {1..P-1} = (b/P) [Zolotarev]
    # check digit permutation sign for unfolded b > P (digits are all distinct)
    def sign_of_perm(seq):
        # seq is a permutation of [0..T-1]; compute inversion parity
        inv = 0
        n = len(seq)
        for i in range(n):
            for j in range(i + 1, n):
                if seq[i] > seq[j]:
                    inv += 1
        return 1 if inv % 2 == 0 else -1
    rows = []
    for P in primes_upto(97):
        for b in range(P + 1, 2 * P + 1):
            if order_mod(P, b) != P - 1:
                continue
            T = P - 1
            digits = []
            r = 1
            for _ in range(T):
                digits.append((b * r) // P)
                r = (b * r) % P
            # rank of digits among {0..b-1} to permutation of {0..T-1}
            vals = sorted(set(digits))
            perm = [vals.index(d) for d in digits]
            s = sign_of_perm(perm)
            leg = 1 if pow(b, (P - 1) // 2, P) == 1 else -1
            rows.append((P, b, s, leg))
    agree = sum(1 for _, _, s, l in rows if s == l)
    print(f"  pairs checked: {len(rows)}; sign(digit perm) == (b/P): "
          f"{agree}, NOT: {len(rows) - agree}")
    notagree = [(P, b, s, l) for P, b, s, l in rows if s != l]
    print("  mismatches (P, b, sign, legendre):", notagree[:10])
    # hypothesis: sign relates to (b/P) * (something with digits ordering)
    # Check: sign of RANKED digit permutation for folded full reptend bases
    # (not a permutation of distinct values though - use positions instead)
    print("  for reference: examples (P, b, sign, (b/P)):")
    for item in rows[:6]:
        print("   ", item)

def check_C4():
    print("=" * 70)
    print("C4: Artin-Mertens: sum_{P FR[10]} 1/P vs A * ln ln x")
    print("=" * 70)
    A = 0.37395581361920228805472805434626641513999569339987
    LIM = 1000000
    Ps = primes_upto(LIM)
    fr = [P for P in Ps if order_mod(P, 10) == P - 1]
    s = sum(1.0 / P for P in fr)
    lln = math.log(math.log(LIM))
    print(f"  LIM={LIM}: FR count = {len(fr)}")
    print(f"  sum 1/P = {s:.6f}, A*ln ln x = {A*lln:.6f}, ratio = {s/(A*lln):.6f}")
    # compare with Mertens constant M
    total = sum(1.0 / P for P in Ps)
    M = 0.2614972128476427837554268386086958590516
    print(f"  sum 1/P all = {total:.6f}, ln ln x + M = {lln + M:.6f}")

if __name__ == "__main__":
    check_C1()
    check_C2()
    check_C3()
    check_C4()
