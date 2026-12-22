"""
Checks for hypotheses from subtask reports (2026-08-13).

Check A (HZ1 / Martin Thm 8 vs reversed pairs): for base 10, D <= 6000:
  for each D with gcd(D,10)=1: compute T=ord_D(10), nontrivial reversed pairs
  (any numerators 1..D-1, coprime only), and v2-vector of prime divisors.
  Compare: does 'has pairs' <=> 'all v2(ord_p) equal'?
  Also check proper (coprime) pairs separately.

Check B (H4): does any prime P <= 10^6 have ord_P(5) = (P-1)/5 ? Same for base 3.
  Theory: ord_P(b)=(P-1)/d requires b a d-th power residue; test empirically.

Check C (HY-1 trivial const-c): D=259, 2331 — all reversed pairs trivial
  (rev = rotation) with constant c = m*m' mod D. Verify and extend family
  7*37*3^(2k).

Check D (HZ2 numerator formula): p = A*b^m + B (T=2m), Midy A+B=b^m-1 =>
  rev(p) = (b^m-1)(b^m-rev(A))? verify on proper pairs.

Output to stdout (summaries) and details to files in research/.
"""
import math, time, os

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)))
DEADLINE = 28.0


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


def euler_phi_fact(n):
    f = factorize(n)
    r = n
    for p in f:
        r -= r // p
    return r


def order_mod(n, b):
    if math.gcd(n, b) != 1:
        return 0
    phi = euler_phi_fact(n)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def v2(x):
    r = 0
    while x % 2 == 0:
        x //= 2
        r += 1
    return r


def rev_num(n, T, b=10):
    r = 0
    for _ in range(T):
        r = r * b + (n % b)
        n //= b
    return r


def has_nontrivial_pairs(D, b=10, coprime_only=False, maxT=60):
    """Returns (pairs, T) where pairs = list of (m, mp) with nontrivial rev."""
    if math.gcd(D, b) != 1:
        return [], 0
    T = order_mod(D, b)
    if T < 2 or T > maxT:
        return [], T
    R = b ** T - 1
    if R % D != 0:
        return [], T
    s = R // D
    pairs = []
    seen = set()
    for m in range(1, D):
        if m in seen:
            continue
        x = m
        while x not in seen:
            seen.add(x)
            x = (x * b) % D
        if coprime_only and math.gcd(m, D) != 1:
            continue
        p = m * s
        rv = rev_num(p, T, b)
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
        if mp >= D or mp < 1:
            continue
        if coprime_only and math.gcd(mp, D) != 1:
            continue
        pairs.append((m, mp))
    return pairs, T


def check_A():
    print("=" * 70)
    print("CHECK A: Martin Thm8 v2-condition vs existence of reversed pairs")
    print("=" * 70)
    t0 = time.time()
    any_pairs = []
    prop_pairs = []
    mismatch_v2_any = []
    mismatch_v2_prop = []
    for D in range(3, 6001):
        if math.gcd(D, 10) != 1:
            continue
        pairs_any, T = has_nontrivial_pairs(D, coprime_only=False, maxT=40)
        pairs_prop, T = has_nontrivial_pairs(D, coprime_only=True, maxT=40)
        if T > 40:
            continue
        fac = factorize(D)
        vs = [v2(order_mod(p, 10)) for p in fac]
        v2ok = len(set(vs)) <= 1
        if pairs_any:
            any_pairs.append(D)
            if not v2ok:
                mismatch_v2_any.append((D, T, fac, vs))
        if pairs_prop:
            prop_pairs.append(D)
            if not v2ok:
                mismatch_v2_prop.append((D, T, fac, vs))
        if time.time() - t0 > DEADLINE:
            print(f"DEADLINE at D={D}")
            break
    print(f"D with ANY nontrivial pairs: {len(any_pairs)}")
    print(f"  of them with v2-condition violated: {len(mismatch_v2_any)}")
    for it in mismatch_v2_any[:25]:
        print("   ", it)
    print(f"D with PROPER (coprime) nontrivial pairs: {len(prop_pairs)}")
    print(f"  of them with v2-condition violated: {len(mismatch_v2_prop)}")
    for it in mismatch_v2_prop[:25]:
        print("   ", it)
    # converse: v2-ok but no pairs?
    v2ok_nopairs = []
    t0 = time.time()
    for D in range(3, 6001):
        if math.gcd(D, 10) != 1:
            continue
        T = order_mod(D, 10)
        if T < 2 or T > 40:
            continue
        fac = factorize(D)
        vs = [v2(order_mod(p, 10)) for p in fac]
        v2ok = len(set(vs)) <= 1
        if v2ok and D not in prop_pairs and D not in any_pairs:
            v2ok_nopairs.append((D, T, fac, vs))
        if time.time() - t0 > DEADLINE:
            print(f"DEADLINE(2) at D={D}")
            break
    print(f"v2-condition OK but NO pairs: {len(v2ok_nopairs)}")
    for it in v2ok_nopairs[:25]:
        print("   ", it)


def check_B():
    print("=" * 70)
    print("CHECK B: primes P <= 10^6 with ord_P(5) = (P-1)/5 (and base 3)")
    print("=" * 70)
    LIM = 10 ** 6
    for b in (5, 3, 10):
        found = []
        t0 = time.time()
        # sieve
        n = LIM
        sieve = bytearray([1]) * (n + 1)
        sieve[0] = sieve[1] = 0
        i = 2
        while i * i <= n:
            if sieve[i]:
                sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
            i += 1
        primes = [i for i in range(3, n + 1) if sieve[i]]
        for P in primes:
            if (P - 1) % 5 != 0:
                continue
            T = (P - 1) // 5
            if pow(b, T, P) != 1:
                continue
            # refine: exact order
            ordv = T
            for q in factorize(T):
                while ordv % q == 0 and pow(b, ordv // q, P) == 1:
                    ordv //= q
            if ordv == T:
                found.append((P, T))
            if time.time() - t0 > DEADLINE:
                print(f"  DEADLINE b={b} at P={P}")
                break
        print(f"base {b}: primes P<={LIM} with ord_P(b)=(P-1)/5: {found}")
        # also count ord | (P-1)/5 (necessary condition)
        cnt = 0
        t0 = time.time()
        for P in primes:
            if (P - 1) % 5 != 0:
                continue
            if pow(b, (P - 1) // 5, P) == 1:
                cnt += 1
            if time.time() - t0 > DEADLINE:
                break
        print(f"base {b}: P with b^((P-1)/5)==1 mod P (necessary cond): {cnt}")


def check_C():
    print("=" * 70)
    print("CHECK C: trivial const-c family 259, 2331 (7*37*3^(2k))")
    print("=" * 70)
    for D in (259, 2331, 20979, 188811, 7 * 37, 3 * 7 * 37, 9 * 7 * 37, 27 * 7 * 37,
              81 * 7 * 37, 13 * 37, 11 * 37):
        if math.gcd(D, 10) != 1 or D > 300000:
            continue
        T = order_mod(D, 10)
        if T < 2 or T > 30:
            print(f"D={D}: T={T} skipped")
            continue
        R = 10 ** T - 1
        s = R // D
        pairs = []
        seen = set()
        for m in range(1, D):
            if m in seen:
                continue
            x = m
            while x not in seen:
                seen.add(x)
                x = (x * 10) % D
            if math.gcd(m, D) != 1:
                continue
            p = m * s
            rv = rev_num(p, T)
            if rv == p:
                continue
            x = p
            is_rot = False
            for _ in range(1, T):
                x = (x * 10) % R
                if x == rv:
                    is_rot = True
                    break
            if rv % s != 0:
                continue
            mp = rv // s
            if mp >= D or math.gcd(mp, D) != 1:
                continue
            pairs.append((m, mp, 'triv' if is_rot else 'cross'))
        if not pairs:
            print(f"D={D} T={T}: no pairs")
            continue
        cs = {}
        for m, mp, typ in pairs:
            c = (m * mp) % D
            cs[c] = cs.get(c, 0) + 1
        types = set(t for _, _, t in pairs)
        print(f"D={D} T={T} s={s}: pairs={len(pairs)} types={types} "
              f"#c={len(cs)} c={sorted(cs)}")


def check_D():
    print("=" * 70)
    print("CHECK D: HZ2 formula rev(p) = (b^m-1)(b^m-rev(A)), p=A*b^m+B")
    print("=" * 70)
    # pick periods: p=142857 (T=6, m=3): A=142, B=857, rev(p)=758241
    # formula: (999)(999-rev(142)) = 999*(999-241)=999*758=757242? compare
    for (p, T) in [(142857, 6), (769230, 6), (588235294117647, 16),
                   (52631578947368421, 18), (199, 3), (198, 4), (36, 3)]:
        m = T // 2
        if T % 2 == 0:
            bm = 10 ** m
            A, B = divmod(p, bm)
            revA = rev_num(A, m)
            rhs = (bm - 1) * (bm - revA)
            rv = rev_num(p, T)
            print(f"p={p} T={T}: rev={rv}, formula RHS={rhs}, match={rv == rhs}")
        else:
            print(f"p={p} T={T}: odd T, skip")


if __name__ == "__main__":
    check_A()
    check_B()
    check_C()
    check_D()
