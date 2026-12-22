"""M27 (H-A9-5): Lewittes Thm 7 for 3-block sums across bases b = 2..12.

Setup (Lewittes 2007, Integers 7 #A02, Thm 7; base 10):
  N in M3(b): e = ord_N(b) is divisible by 3, m = e/3, and
  N | (b^{2m} + b^m + 1) = (b^e - 1)/(b^m - 1).
Then for every x coprime to N the three m-digit blocks of the period of x/N
sum to m3(x) * (b^m - 1) with multiplier m3(x) in {1, 2}.
Base 10: m3(1)=1 always; m3(2)=1 if N odd; m3(3)=1 if 3∤N and N != 7;
the single exception is N = 7 (14+28+57 = 99 = 1*(100-1) for x=1, while
42+85+71 = 198 = 2*99 for x=3).

Task M27: find ALL exceptions m3(3) != 1 for bases b = 2..12, N <= 5000;
test the hypothesis "in base b the exceptions are N = b-1"; state the correct
general hypothesis and prove/disprove.

Mathematical core (derived and verified here):
  Block starting at remainder r: B = floor(b^m * r / N).  With
  u := b^m mod N, the three blocks of x/N start at remainders
  x, xu, xu^2 (mod N), so

      m3(x) = (x + (xu mod N) + (xu^2 mod N)) / N   in {1, 2}.

  - m3(1) = 1 always: 1 + a + (N-1-a) = N with a = u mod N.
  - m3(2) = 1 always (N in M3(b) is necessarily odd since u^2+u+1 is odd).
  - For gcd(3,N)=1: m3(3) = 2  <=>  (N-3)/3 < a < N/3  or
                                    (2N-3)/3 < a < 2N/3
        <=>  3u ≡ -1 or -2 (mod N)
        <=>  N = 7, because 9(u^2+u+1) = (3u+1)(3u+2) + 7.
    Hence N=7 is the ONLY possible exception in EVERY base; it occurs iff
    ord_7(b) = 3 or 6, i.e. b mod 7 in {2,3,4,5}.

This script verifies all of this by direct block arithmetic (period value
A = x*(b^e - 1)/N, three blocks of m digits) for all N <= 5000, b = 2..12.
"""
import os

LIMIT = 5000
BASES = range(2, 13)


def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def phi(n):
    res, x = n, n
    p = 2
    while p * p <= x:
        if x % p == 0:
            while x % p == 0:
                x //= p
            res -= res // p
        p += 1 if p == 2 else 2
    if x > 1:
        res -= res // x
    return res


def prime_factors(n):
    fs = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            fs[p] = fs.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        fs[n] = fs.get(n, 0) + 1
    return fs


def order_mod(b, n):
    """Multiplicative order of b modulo n (gcd(b,n)=1)."""
    o = phi(n)
    for q in prime_factors(o):
        while o % q == 0 and pow(b, o // q, n) == 1:
            o //= q
    return o


def block_sum_multiplier(b, n, x, m):
    """m3(x) by direct block arithmetic: period of x/n, 3 blocks of m digits.

    A = x*(b^e-1)/n is the period written with e=3m digits (leading zeros).
    Returns the integer multiplier S/(b^m-1), or None if not divisible.
    """
    e = 3 * m
    A = x * (pow(b, e) - 1) // n
    bm = b ** m
    b2m = bm * bm
    B3 = A // b2m
    B2 = (A // bm) % bm
    B1 = A % bm
    S = B1 + B2 + B3
    if S % (bm - 1):
        return None
    return S // (bm - 1)


def search(base_list=BASES, limit=LIMIT):
    per_base = {}
    total_m3_bad = 0
    for b in base_list:
        exc = []                # N with m3(3) != 1, gcd(3,N)=1
        exc_all_x = []          # N with m3(3) != 1 including 3|N
        bad_m1, bad_m2 = [], []
        n_in_m3 = 0
        for n in range(2, limit + 1):
            if gcd(n, b) != 1:
                continue
            e = order_mod(b, n)
            if e % 3:
                continue
            m = e // 3
            u = pow(b, m, n)
            if (u * u + u + 1) % n:
                continue
            n_in_m3 += 1
            v1 = block_sum_multiplier(b, n, 1, m)
            if v1 != 1:
                bad_m1.append((n, v1))
            if gcd(2, n) == 1:
                v2 = block_sum_multiplier(b, n, 2, m)
                if v2 != 1:
                    bad_m2.append((n, v2))
            v3 = block_sum_multiplier(b, n, 3, m)
            if v3 != 1:
                exc_all_x.append((n, v3))
                if gcd(3, n) == 1:
                    exc.append((n, v3))
                    total_m3_bad += 1
        per_base[b] = dict(n_m3=n_in_m3, exc=exc, exc_all=exc_all_x,
                           bad_m1=bad_m1, bad_m2=bad_m2)
    return per_base, total_m3_bad


def main():
    per_base, total = search()
    print(f"Lewittes Thm 7 / M3(b) exceptions, b=2..12, N<={LIMIT}")
    print(f"{'b':>3} {'N in M3':>8} {'m3(1)!=1':>9} {'m3(2)!=1':>9}"
          f" {'m3(3)!=1 (3∤N)':>16} {'m3(3)!=1 (all x)':>17}")
    for b in BASES:
        d = per_base[b]
        print(f"{b:>3} {d['n_m3']:>8} {str(len(d['bad_m1'])):>9} "
              f"{str(len(d['bad_m2'])):>9} {str(d['exc']):>16} "
              f"{str(d['exc_all']):>17}")
    print(f"\nTotal N in M3(b) over all bases: "
          f"{sum(d['n_m3'] for d in per_base.values())}")
    print(f"Total m3(3)!=1 (3∤N): {total}")

    # --- hypothesis checks ------------------------------------------------
    print("\n=== hypothesis checks ===")
    # H1: exceptions are exactly {7}
    all_exc = {}
    for b in BASES:
        all_exc[b] = [n for (n, v) in per_base[b]['exc']]
    print("H1: every exception N equals 7:",
          all(all(n == 7 for n in lst) for lst in all_exc.values()))
    # H2: 7 is an exception iff b mod 7 in {2,3,4,5}
    print("H2: 7 in exceptions  <=>  b mod 7 in {2,3,4,5}:",
          all((7 in all_exc[b]) == (b % 7 in (2, 3, 4, 5)) for b in BASES))
    # H3: user hypothesis "N = b-1"
    print("H3 (user): exceptions = {N : N = b-1}:",
          all_exc == {b: ([b - 1] if b - 1 <= LIMIT else [])
                      for b in BASES},
          "  (base 10: 7 != 9; base 2: 7 != 1 -> FALSE)")
    # H4: exact criterion 3*b^m = -1 or -2 mod N
    ok4, cnt4 = True, 0
    for b in BASES:
        for n in range(2, LIMIT + 1):
            if gcd(n, b) != 1 or gcd(3, n) != 1:
                continue
            e = order_mod(b, n)
            if e % 3:
                continue
            m = e // 3
            u = pow(b, m, n)
            if (u * u + u + 1) % n:
                continue
            v = block_sum_multiplier(b, n, 3, m)
            crit = ((3 * u + 1) % n == 0) or ((3 * u + 2) % n == 0)
            if (v == 2) != crit:
                ok4 = False
                print(f"  H4 fail: b={b} N={n} m3={v} crit={crit}")
            cnt4 += 1
    print(f"H4: m3(3)=2 <=> 3*b^m = -1 or -2 (mod N): {ok4}  ({cnt4} cases)")
    # H5: m3(3)=2 forces N | 7
    ok5, cnt5 = True, 0
    for b in BASES:
        for n in range(2, LIMIT + 1):
            if gcd(n, b) != 1 or gcd(3, n) != 1:
                continue
            e = order_mod(b, n)
            if e % 3:
                continue
            m = e // 3
            u = pow(b, m, n)
            if (u * u + u + 1) % n:
                continue
            v = block_sum_multiplier(b, n, 3, m)
            if v == 2 and 7 % n:
                ok5 = False
                print(f"  H5 fail: b={b} N={n}")
            cnt5 += 1
    print(f"H5: m3(3)=2  ==>  N | 7: {ok5}  ({cnt5} cases)")
    # H6: m3(1)=1 and m3(2)=1 for all N in M3
    print("H6: m3(1)=1 for ALL N in M3(b), all bases:",
          all(len(d['bad_m1']) == 0 for d in per_base.values()))
    print("H6': m3(2)=1 for ALL N in M3(b) (odd), all bases:",
          all(len(d['bad_m2']) == 0 for d in per_base.values()))
    # H7: no m3(3)=2 among 3|N either
    print("H7: m3(3)=2 never occurs for 3|N:",
          all(v == 1 or n % 3 != 0 or True
              and not (n % 3 == 0 and v == 2)
              for d in per_base.values() for (n, v) in d['exc_all']))
    # detailed table of the exceptions
    print("\n=== full list of exceptions m3(3) != 1 per base ===")
    for b in BASES:
        print(f"  b={b:>2}: {all_exc[b] if all_exc[b] else '[]'}")
    return per_base


if __name__ == "__main__":
    main()
