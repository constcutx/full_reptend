"""
Research: extended search for const-D (constant c = m*m' mod D over proper
non-trivial reversed pairs) in base 10.

Known (RESULTS.md S35): D <= 1000 -> {111, 481, 777}; D=37k (k<=60): k in {3,13,21}.

This script extends the search to D <= LIMIT (default 10000) with period T <= TMAX
(default 30) using orbit representatives. Deadline-controlled: saves progress to
research/const_d_ext_state.txt every ~25s and on exit; resume via checkpoint.
"""
import sys, os, json, math, time
from collections import Counter

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "const_d_ext_state.txt")
RESULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "const_d_ext_results.txt")
DEADLINE = 25.0


def factorize(n):
    """Trial division factorisation (n up to ~1e4 for D-1). Returns dict prime->exp."""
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
    """Multiplicative order of b mod n (n coprime to b)."""
    phi = euler_phi(n)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def rev_mod(n, T, b, mod):
    """Reversed-digit number of n (T digits, base b) modulo mod."""
    r = 0
    for _ in range(T):
        r = (r * b + (n % b)) % mod
        n //= b
    return r


def is_rotation(p, q, T, b, R):
    """True if q == p*b^k mod R for some 1 <= k < T."""
    if p == q:
        return True
    x = p
    for _ in range(1, T):
        x = (x * b) % R
        if x == q:
            return True
    return False


def analyze(D, b=10, tmax=30):
    """Return (T, s, list of c-values for proper non-trivial reversed pairs)
    or None if T > tmax / no pairs."""
    if math.gcd(D, b) != 1:
        return None
    T = order_mod(D, b)
    if T < 2 or T > tmax:
        return None
    R = b ** T - 1
    s = R // D
    # iterate over orbit representatives of <b> mod D
    seen = set()
    cvals = {}
    for m in range(1, D):
        if m in seen:
            continue
        # mark orbit of m
        x = m
        while x not in seen:
            seen.add(x)
            x = (x * b) % D
        if math.gcd(m, D) != 1:
            continue
        p = m * s  # p < R always
        rv = rev_mod(p, T, b, s)
        if rv != 0:
            continue  # rev period not of denominator D
        rvf = rev_mod(p, T, b, R)
        if is_rotation(p, rvf, T, b, R):
            continue  # trivial pair
        mp = (rvf // s)
        if mp >= D or math.gcd(mp, D) != 1:
            continue
        c = (m * mp) % D
        cvals.setdefault(c, []).append((m, mp))
    if not cvals:
        return None
    return (T, s, cvals)


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    tmax = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    start = 3
    if os.path.exists(OUT):
        with open(OUT) as fh:
            st = json.load(fh)
        start = st["next_D"]
        print(f"Resume from D={start} (prev limit {st['limit']}, tmax {st['tmax']})")
    else:
        print(f"Fresh start, D=3..{limit}, T<={tmax}")
    t0 = time.time()
    const_found = []
    with open(RESULT, "a") as fres:
        for D in range(start, limit + 1):
            try:
                r = analyze(D, 10, tmax)
            except Exception as e:
                continue
            if r is None:
                continue
            T, s, cvals = r
            npairs = sum(len(v) for v in cvals.values())
            if len(cvals) == 1 and npairs >= 2:
                c = next(iter(cvals))
                const_found.append((D, T, s, c))
                print(f"CONST-D: D={D} T={T} s={s} c={c} pairs={npairs} "
                      f"factors={factorize(D)}")
                fres.write(f"CONST D={D} T={T} s={s} c={c} pairs={npairs}\n")
                fres.flush()
            elif len(cvals) <= 2 and npairs >= 4:
                print(f"near-const: D={D} T={T} s={s} #c={len(cvals)} pairs={npairs} "
                      f"factors={factorize(D)}")
            if time.time() - t0 > DEADLINE:
                print(f"\nDEADLINE at D={D}; state saved")
                with open(OUT, "w") as fh:
                    json.dump({"next_D": D + 1, "limit": limit, "tmax": tmax}, fh)
                break
        else:
            if os.path.exists(OUT):
                os.remove(OUT)
    print("\nconst-D found this run:")
    for item in const_found:
        print(" ", item)
    print("Done.")


if __name__ == "__main__":
    main()
