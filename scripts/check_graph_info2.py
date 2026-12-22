"""
Follow-up checks (2026-08-13):

G14 (T20 candidate): if q*b = P-1 or q*b = P+1 (q integer, b primitive root),
then folded digit spectrum is UNIFORM with multiplicity q:
  digit_j count = q for all j in 0..b-1.
Proof sketch: d_i = floor(b*r/P), r in 1..P-1.
  q*b = P-1: b*r/P = (r - r/P)/q -> floor = floor(r/q) (since 0 < r/P < 1).
  q*b = P+1: b*r/P = (r + r/P)/q -> floor = floor(r/q) (since 0 < r/P < 1).
  floor(r/q) takes each value 0..b-1 exactly q times over r = 1..P-1.

G15: coverage hypothesis: for full reptend P (T = P-1) and k with b^k <= P-1,
does the period of 1/P cover ALL b^k possible k-grams (at least once)?
  k-gram at position i = floor(b^k * r_i / P) (as b-ary number).

G16: runs normalization: runs / (T/2) over folded periods, plus comparison
with a random +/- sequence of same length (same number of + and -).

G17: de Bruijn coverage for full reptend with b^k <= P-1: unique count too.
"""
import math
import random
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
    T = P - 1
    digits = []
    r = 1
    for _ in range(T):
        digits.append((b * r) // P)
        r = (b * r) % P
    return digits

def check_G14(Ps):
    print("=" * 70)
    print("G14: b*q = P+-1 => uniform spectrum with multiplicity q")
    print("=" * 70)
    ok = 0
    bad = 0
    examples = []
    for P in Ps:
        for b in range(2, P):
            if order_mod(P, b) != P - 1:
                continue
            q = None
            if (P - 1) % b == 0:
                q = (P - 1) // b
            elif (P + 1) % b == 0:
                q = (P + 1) // b
            if q is None:
                continue
            digits = period_digits(P, b)
            cnt = Counter(digits)
            uniform = all(cnt.get(j, 0) == q for j in range(b))
            if uniform:
                ok += 1
                if len(examples) < 8:
                    examples.append((P, b, q))
            else:
                bad += 1
                print(f"  NOT uniform: P={P} b={b} q={q}: {sorted(cnt.items())[:10]}")
    print(f"G14: uniform OK {ok}, BAD {bad}")
    print("  examples (P, b, q):", examples)

def check_G15(Ps):
    print("=" * 70)
    print("G15: full reptend, b^k <= P-1 => period covers all k-grams?")
    print("=" * 70)
    ok = 0
    bad = []
    for P in Ps:
        for b in range(2, min(P, 20)):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            T = P - 1
            for k in range(1, 6):
                if b ** k > T:
                    continue
                grams = set()
                for i in range(T):
                    num = 0
                    for t in range(k):
                        num = num * b + digits[(i + t) % T]
                    grams.add(num)
                if len(grams) < b ** k:
                    bad.append((P, b, k, len(grams), b ** k))
                    break
                ok += 1
    print(f"G15: (P,b,k) with full coverage OK-count {ok}, violations:")
    for item in bad[:20]:
        print("   ", item)

def check_G16(Ps):
    print("=" * 70)
    print("G16: runs normalization vs random")
    print("=" * 70)
    ratios = []
    rand_ratios = []
    random.seed(1)
    for P in Ps:
        for b in range(2, P):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            T = P - 1
            moves = [digits[(i + 1) % T] - digits[i] for i in range(T)]
            runs = 1 + sum(1 for i in range(1, T)
                           if (moves[i] > 0) != (moves[i - 1] > 0))
            ratios.append(runs / (T / 2))
            # random comparison with same T
            signs = [1] * (T // 2) + [-1] * (T - T // 2)
            random.shuffle(signs)
            r = 1 + sum(1 for i in range(1, T) if signs[i] != signs[i - 1])
            rand_ratios.append(r / (T / 2))
    if ratios:
        print(f"  mean runs/(T/2) for periods: {sum(ratios)/len(ratios):.4f}")
        print(f"  mean runs/(T/2) for random:  {sum(rand_ratios)/len(rand_ratios):.4f}")
        print(f"  n={len(ratios)} periods")

def check_G17(Ps):
    print("=" * 70)
    print("G17: full reptend de Bruijn coverage details (b^k <= P-1)")
    print("=" * 70)
    for (P, b) in [(11, 2), (13, 2), (5, 2), (3, 2), (7, 3), (7, 5), (17, 3),
                   (19, 2), (23, 2), (19, 10), (17, 10), (7, 10), (13, 10)]:
        if order_mod(P, b) != P - 1:
            print(f"  P={P} b={b}: not full reptend")
            continue
        digits = period_digits(P, b)
        T = P - 1
        line = f"  P={P} b={b} (T={T}): "
        for k in range(1, 5):
            if b ** k > T:
                line += f"k={k}: n/a  "
                continue
            grams = set()
            for i in range(T):
                num = 0
                for t in range(k):
                    num = num * b + digits[(i + t) % T]
                grams.add(num)
            line += f"k={k}: {len(grams)}/{b**k}  "
        print(line)

if __name__ == "__main__":
    Ps = primes_upto(200)
    check_G14(Ps)
    check_G15(Ps)
    check_G16(Ps)
    check_G17(Ps)
