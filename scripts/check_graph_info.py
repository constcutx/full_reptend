"""
Graph & information theory hypotheses for full reptend primes (2026-08-13).

G1: unfolded (b>P, full reptend): all adjacent digit pairs (d_i, d_{i+1}) distinct?
G2: unfolded k-grams distinct when b^k >= P(P-1)/2 (birthday heuristic)?
G3: folded: number of self-loops d_i == d_{i+1} vs b, P.
G4: folded conditional entropy H(d_{i+1} | d_i).
G5: unfolded transition entropy = log2(P-1) iff pairs distinct (H_cond = 0).
G6: fixed points of reversal involution m -> c*m^{-1} mod D: solutions m^2 == c mod D
    for const-D (111,481,777) and trivial c=1.
G7: number of runs (sign changes of Movements) vs random expectation.
G8: Midy corollary: A(T/2) = (b-1)*sum(d) - A(0) where A(k) = sum d_i d_{i+k}.
G9: folded digit-count discrepancy: max_j |count_j - (P-1)/b| vs sqrt scaling.
G10: expansion ratio (P-1)*log2(b) / (log2(P) + log2(b)).
G11: cycles of multiplication-by-b graph on (Z/D)*: #cycles = index of <b>.
G12: de Bruijn coverage: #distinct k-grams in period / b^k.
G13: Midy information: I(d_i ; d_{i+T/2}) = H(d_i) (second half determined by first).
"""
import math
from collections import Counter

def factorize(n):
    res = {}
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            res[d] = res.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        res[m] = res.get(m, 0) + 1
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

def is_prime(n):
    if n < 2: return False
    for d in range(2, int(n**0.5) + 1):
        if n % d == 0: return False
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

def period_digits(P, b):
    """Digits d_i = floor(b * r_i / P), r_i = b^i mod P, for full reptend."""
    T = P - 1
    digits = []
    r = 1
    for _ in range(T):
        digits.append((b * r) // P)
        r = (b * r) % P
    return digits

def entropy(counts):
    total = sum(counts)
    H = 0.0
    for c in counts:
        if c:
            p = c / total
            H -= p * math.log2(p)
    return H

def check_G1_G2_G5(Ps, bmax):
    print("=" * 70)
    print("G1/G2/G5: unfolded full reptend (P < b <= 2P): pair/k-gram uniqueness")
    print("=" * 70)
    stats_pairs = Counter()
    stats_tri = Counter()
    examples_dup = []
    for P in Ps:
        for b in range(P + 1, 2 * P + 1):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            T = P - 1
            pairs = [(digits[i], digits[(i + 1) % T]) for i in range(T)]
            trips = [(digits[i], digits[(i + 1) % T], digits[(i + 2) % T])
                     for i in range(T)]
            up = len(set(pairs))
            ut = len(set(trips))
            stats_pairs[(up == T)] += 1
            stats_tri[(ut == T)] += 1
            if up != T:
                examples_dup.append((P, b, T - up))
    print(f"P <= {max(Ps)}, unfolded bases: pairs unique: "
          f"{stats_pairs[True]} cases, NOT unique: {stats_pairs[False]}")
    print(f"  counterexamples (P,b,#dup): {examples_dup[:15]}")
    print(f"triples unique: {stats_tri[True]}, not: {stats_tri[False]}")

def check_G3_G4(Ps, bmax):
    print("=" * 70)
    print("G3/G4: folded full reptend (2 <= b < P): loops & conditional entropy")
    print("=" * 70)
    rows = []
    for P in Ps:
        for b in range(2, P):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            T = P - 1
            loops = sum(1 for i in range(T) if digits[i] == digits[(i + 1) % T])
            # conditional entropy H(d_{i+1} | d_i)
            trans = {}
            for i in range(T):
                trans.setdefault(digits[i], []).append(digits[(i + 1) % T])
            Hcond = sum((len(v) / T) * entropy(Counter(v).values()) for v in trans.values())
            rows.append((P, b, loops, Hcond))
    # summarize loops: for each P, average loops over folded bases
    per_P = {}
    for P, b, loops, Hcond in rows:
        per_P.setdefault(P, []).append((loops, Hcond))
    print("P: avg loops, avg Hcond (over folded full-reptend bases)")
    for P in sorted(per_P)[:20]:
        vals = per_P[P]
        al = sum(v[0] for v in vals) / len(vals)
        ah = sum(v[1] for v in vals) / len(vals)
        print(f"  P={P:3d}: bases={len(vals):2d} avg_loops={al:5.2f} avg_Hcond={ah:5.3f}")
    # loop count vs b for P=17 detail
    print("P=17 detail (b, loops, Hcond):")
    for P, b, loops, Hcond in rows:
        if P == 17:
            print(f"   b={b:2d} loops={loops} Hcond={Hcond:.4f}")

def check_G6():
    print("=" * 70)
    print("G6: reversal involution m -> c*m^{-1} mod D: fixed points m^2 == c")
    print("=" * 70)
    for (D, cs) in [(111, [58, 7, 28, 100, 1]), (481, [40, 1, 157]),
                    (777, [488, 1]), (259, [27]), (2331, [1669]), (407, [85, 381])]:
        sols = {}
        for c in set(cs):
            sols[c] = [m for m in range(1, D) if (m * m) % D == c]
        print(f"D={D}: fixed points m^2==c:")
        for c, lst in sols.items():
            print(f"   c={c}: {len(lst)} solutions: {lst[:8]}")
        # also: x^2 == 1 mod D (trivial involution fixed points)
        s1 = [m for m in range(1, D) if (m * m) % D == 1]
        print(f"   x^2==1 mod {D}: {len(s1)} solutions (expect 2^{len(factorize(D))})")

def check_G7_G8_G9(Ps, bmax):
    print("=" * 70)
    print("G7/G8/G9: runs, Midy autocorrelation identity, discrepancy")
    print("=" * 70)
    # G8: A(T/2) == (b-1)*sum(d) - A(0)
    ok8 = 0
    bad8 = []
    for P in Ps:
        for b in range(2, min(bmax, 2 * P + 1)):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            T = P - 1
            if T % 2:
                continue
            m = T // 2
            s = sum(digits)
            A0 = sum(d * d for d in digits)
            Ah = sum(digits[i] * digits[(i + m) % T] for i in range(T))
            if Ah == (b - 1) * s - A0:
                ok8 += 1
            else:
                bad8.append((P, b))
    print(f"G8 (A(T/2) = (b-1)*sum d - A(0)): OK {ok8}, BAD {len(bad8)} {bad8[:5]}")
    # G7: runs of Movements (sign changes) for folded bases
    import random
    random.seed(42)
    print("G7: runs in Movements (sign changes), folded b, vs random expectation")
    tot = 0
    dev = 0.0
    for P in Ps:
        for b in range(2, P):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            T = P - 1
            moves = [digits[(i + 1) % T] - digits[i] for i in range(T)]
            runs = 1 + sum(1 for i in range(1, T)
                           if (moves[i] > 0) != (moves[i - 1] > 0) and moves[i] != 0
                           and moves[i - 1] != 0)
            tot += 1
            dev += runs
    avg = dev / tot if tot else 0
    print(f"  avg runs over {tot} folded periods: {avg:.2f}")
    print("  (random expectation depends on sign distribution; here just the mean)")
    # G9: discrepancy
    print("G9: folded digit-count discrepancy max_j |count_j - T/b|:")
    worst = []
    for P in Ps:
        for b in range(2, P):
            if order_mod(P, b) != P - 1:
                continue
            digits = period_digits(P, b)
            T = P - 1
            cnt = Counter(digits)
            disc = max(abs(cnt.get(j, 0) - T / b) for j in range(b))
            worst.append((disc, P, b))
    worst.sort(reverse=True)
    print("  worst 10 (disc, P, b):", worst[:10])
    # scaling: for b = floor(P/2), how does disc grow with P?
    print("  scaling disc vs P for b=floor(P/2):")
    for P in [17, 47, 97, 197, 397]:
        for b in range(2, P):
            if order_mod(P, b) == P - 1 and b == P // 2:
                digits = period_digits(P, b)
                T = P - 1
                cnt = Counter(digits)
                disc = max(abs(cnt.get(j, 0) - T / b) for j in range(b))
                print(f"    P={P}: disc={disc:.2f}, sqrt(P)={math.sqrt(P):.2f}")
                break

def check_G10():
    print("=" * 70)
    print("G10: expansion ratio (P-1)*log2(b) / (log2(P)+log2(b))")
    print("=" * 70)
    for (P, b) in [(7, 10), (17, 10), (19, 10), (97, 10), (7, 3), (17, 20),
                   (983, 10), (9967, 10)]:
        ratio = (P - 1) * math.log2(b) / (math.log2(P) + math.log2(b))
        outbits = (P - 1) * math.log2(b)
        print(f"  P={P:5d} b={b:2d}: output {outbits:8.1f} bits, "
              f"input {math.log2(P) + math.log2(b):6.2f} bits, ratio {ratio:6.2f}")

def check_G11():
    print("=" * 70)
    print("G11: cycles of multiplication-by-b graph on (Z/D)*: #cycles = index")
    print("=" * 70)
    for (D, b) in [(111, 10), (481, 10), (777, 10), (407, 10), (91, 10), (259, 10),
                   (2331, 10), (49, 10), (999, 10)]:
        seen = set()
        ncycles = 0
        for x in range(1, D):
            if math.gcd(x, D) != 1 or x in seen:
                continue
            ncycles += 1
            y = x
            while y not in seen:
                seen.add(y)
                y = (y * b) % D
        phi = euler_phi(D)
        T = order_mod(D, b)
        index = phi // T
        print(f"  D={D}: #cycles={ncycles}, phi(D)={phi}, T={T}, "
              f"index phi/T={index} -> {ncycles == index}")

def check_G12(Ps):
    print("=" * 70)
    print("G12: de Bruijn coverage: #distinct k-grams / b^k")
    print("=" * 70)
    for (P, b, k) in [(7, 10, 2), (7, 10, 3), (17, 10, 2), (17, 10, 3),
                      (19, 10, 2), (7, 3, 2), (11, 2, 3), (13, 2, 3)]:
        if order_mod(P, b) != P - 1:
            continue
        digits = period_digits(P, b)
        T = P - 1
        grams = set()
        for i in range(T):
            grams.add(tuple(digits[(i + j) % T] for j in range(k)))
        print(f"  P={P} b={b}: distinct {k}-grams = {len(grams)}/{b**k} "
              f"(coverage {len(grams) / b**k:.4f})")
    # de Bruijn coverage for folded 1/17 base 10 over all k
    digits = period_digits(17, 10)
    T = 16
    print("  P=17 b=10 (folded): distinct k-grams for k=1..6:")
    for k in range(1, 7):
        grams = set()
        for i in range(T):
            grams.add(tuple(digits[(i + j) % T] for j in range(k)))
        print(f"    k={k}: {len(grams)} (max {T})")

if __name__ == "__main__":
    Ps = primes_upto(100)
    check_G1_G2_G5(Ps, 200)
    check_G3_G4(Ps, 200)
    check_G6()
    check_G7_G8_G9(Ps, 200)
    check_G10()
    check_G11()
    check_G12(Ps)
