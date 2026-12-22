"""
M24 (P9) — FR prime zeta function (base 10).

    FR(10)   = { P prime : ord_P(10) = P-1 }            (full reptend primes)
    zeta_FR(s) = sum_{P in FR(10)} P^{-s},   Re s > 1   (FR prime zeta)

    Artin constant          A   = 0.373955813619202288...
    Artin-Mertens (S65):    sum_{P in FR, P<=x} 1/P = A*ln ln x + C_A + o(1),
                            C_A(10) ~ -0.174

Asymptotics near s = 1+ (Abelian theorem, see fr_prime_zeta.md):

    zeta_FR(s) = A*ln(1/(s-1)) + C_A' + o(1),   s -> 1+,
    C_A' = C_A - A*gamma  (gamma = Euler-Mascheroni).

This script:
  * enumerates FR(10) primes up to 10^8 (sieve + spf factorisation of P-1),
  * computes partial sums S_X(s) for X = 10^6, 10^7, 10^8 and
    s in {1.1, 1.01, 1.001, 1.0001}  (as required by the task: up to 10^6),
  * adds the analytic tail  A*E_1((s-1)*ln X),
  * extrapolates s -> 1+ to obtain C_A',
  * verifies the identity C_A' = C_A - A*gamma against S65 C_A = -0.174,
  * evaluates P_FR(2) = sum P^{-2} and P_FR(3) = sum P^{-3}.
"""
import math
import time

import numpy as np

# ----------------------------------------------------------------- constants --
ARTIN_A = 0.37395581361920228805472805434626641513999569339987
GAMMA = 0.57721566490153286060651209008240243104215933593992
MERTENS_M = 0.2614972128476427837554268386086958590516
C_A_S65 = -0.174  # S65 value (computed at x = 10^6)

S_LIST = [1.1, 1.01, 1.001, 1.0001, 2.0, 3.0]
X_LIST = [10 ** 6, 10 ** 7, 10 ** 8]


# ------------------------------------------------------------- E_1 integral --
def e1(x):
    """Exponential integral E_1(x) = int_x^inf e^{-t}/t dt, x > 0.

    x < 2: series  E_1(x) = -gamma - ln x - sum_{k>=1} (-x)^k/(k*k!)
    x >= 2: continued fraction (Lentz)  E_1(x) = e^{-x} * CF(x).
    """
    if x <= 0:
        raise ValueError("E_1 needs x > 0")
    if x < 2.0:
        s = 0.0
        term = 1.0
        for k in range(1, 500):
            term *= -x / k
            add = term / k
            s += add
            if abs(add) < 1e-17 * max(1.0, abs(s)):
                break
        return -GAMMA - math.log(x) - s
    from mpmath import e1 as _mp_e1, mp
    mp.dps = 40
    return float(_mp_e1(x))


def test_e1():
    """Validate e1() against mpmath.e1."""
    from mpmath import e1 as mp_e1, mp
    mp.dps = 40
    refs = [0.1, 0.5, 1.0, 1.5, 1.9, 2.0, 2.5, 3.0, 5.0, 10.0, 13.81551055796, 18.42068074395]
    print("E_1 self-test (own vs mpmath, 40 digits):")
    worst = 0.0
    for x in refs:
        own = e1(x)
        ref = float(mp_e1(x))
        rel = abs(own - ref) / abs(ref)
        worst = max(worst, rel)
        print(f"  x={x:<16.6f}  own={own:< .15e}  mp={ref:< .15e}  rel.err={rel:.2e}")
    print(f"  worst relative error: {worst:.2e}")
    return worst


# ---------------------------------------------------------- FR(10) sieve pass --
def enumerate_fr(LIM):
    """Yield (P, log P) for full reptend primes P <= LIM in base 10."""
    # --- prime sieve ---
    sieve = bytearray([1]) * (LIM + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= LIM:
        if sieve[i]:
            sieve[i * i:: i] = bytearray(len(sieve[i * i:: i]))
        i += 1
    primes = np.flatnonzero(np.frombuffer(sieve, dtype=np.uint8)).astype(np.int64)
    del sieve

    # --- smallest prime factor table for ODD n <= LIM (uint16: spf <= 10^4) ---
    half = LIM // 2
    spf = np.zeros(half + 1, dtype=np.uint16)  # index n//2 for odd n
    for q in range(3, int(LIM ** 0.5) + 1, 2):
        if q * q > LIM:
            break
        if spf[q // 2] != 0:
            continue  # q composite
        start = (q * q) // 2
        if start > half:
            break
        sl = spf[start:: q]
        np.putmask(sl, sl == 0, q)
    return primes, spf


def is_fr(P, spf):
    """ord_P(10) == P-1  iff  10^((P-1)/q) != 1 (mod P) for every prime q | P-1."""
    m = P - 1
    if pow(10, m // 2, P) == 1:
        return False
    t = m
    while t & 1 == 0:
        t >>= 1
    while t > 1:
        q = int(spf[t >> 1])
        if q == 0:
            q = t  # large prime factor (>10^4), spf slot unused
        if pow(10, m // q, P) == 1:
            return False
        while t % q == 0:
            t //= q
    return True


def compute(LIM, snapshot_limits):
    """Single pass over primes <= LIM; partial FR sums with snapshots."""
    t0 = time.time()
    primes, spf = enumerate_fr(LIM)
    print(f"  sieve to {LIM}: {time.time()-t0:.1f}s, {len(primes)} primes")

    s_acc = [0.0 for _ in S_LIST]   # S_X(s) for FR primes
    s1 = 0.0                        # sum 1/P over FR
    s1_all = 0.0                    # sum 1/P over ALL primes (Mertens control)
    slp = 0.0                       # sum ln P / P over FR
    cnt = 0
    snaps = {}
    snap_limit = snapshot_limits[0]
    idx = 0
    P_int = int  # local

    t0 = time.time()
    for i in range(len(primes)):
        P = int(primes[i])
        if P > snap_limit:
            snaps[snap_limit] = dict(cnt=cnt, s1=s1, slp=slp, s=[x for x in s_acc])
            print(f"  snapshot X={snap_limit}: FR={cnt}, sum 1/P={s1:.10f}")
            idx += 1
            if idx < len(snapshot_limits):
                snap_limit = snapshot_limits[idx]
            else:
                snap_limit = LIM + 1
        if P == 2 or P == 5:
            s1_all += 1.0 / P
            continue
        s1_all += 1.0 / P
        if not is_fr(P, spf):
            continue
        cnt += 1
        lp = math.log(P)
        s1 += 1.0 / P
        slp += lp / P
        for k, s in enumerate(S_LIST):
            s_acc[k] += math.exp(-s * lp)
    snaps[snapshot_limits[-1]] = dict(cnt=cnt, s1=s1, slp=slp, s=[x for x in s_acc])
    print(f"  FR scan to {LIM}: {time.time()-t0:.1f}s, FR count={cnt}")
    return snaps, s1_all


# ------------------------------------------------------------ tail correction --
def tail(s, X):
    """sum_{P>X, P in FR} P^{-s} ~ A * E_1((s-1) ln X)  (main term)."""
    t = (s - 1.0) * math.log(X)
    return ARTIN_A * e1(t)


# -------------------------------------------------------------------- reports --
def extrapolate_C_A_prime(snaps, X):
    """C_A'(s;X) = S_X(s) + A*E_1((s-1)ln X) - A*ln(1/(s-1)); extrapolate s->1+."""
    eps = [s - 1.0 for s in S_LIST[:4]]
    ys = []
    sn = snaps[X]
    print(f"\n--- C_A' extrapolation at X = {X} ---")
    print(f"  s          S_X(s)           tail           A*ln(1/(s-1))   y(s) = C_A'(s;X)")
    for k in range(4):
        s = S_LIST[k]
        S = sn["s"][k]
        T = tail(s, X)
        L = ARTIN_A * math.log(1.0 / eps[k])
        y = S + T - L
        ys.append(y)
        print(f"  {s:<10} {S:< .12f}  {T:< .12f}  {L:< .12f}  {y:< .12f}")
    # model A: y = C + a*e + b*e*ln(1/e) + c*e^2   (3 params, 4 points -> lstsq)
    # model B: y = C + a*e + b*e^2 + c*e^3
    A_mat = np.array([[1.0, e, e * math.log(1.0 / e), e * e] for e in eps])
    B_mat = np.array([[1.0, e, e * e, e ** 3] for e in eps])
    yv = np.array(ys)
    ca, *_ = np.linalg.lstsq(A_mat, yv, rcond=None)[0]
    cb, *_ = np.linalg.lstsq(B_mat, yv, rcond=None)[0]
    print(f"  model A (eps, eps*ln(1/eps), eps^2): C_A' = {ca:< .12f}")
    print(f"  model B (eps, eps^2, eps^3)        : C_A' = {cb:< .12f}")
    # straight-line fit on the two smallest eps (converged regime)
    cl = np.polyfit(eps[2:], yv[2:], 1)[1]
    print(f"  linear fit, two smallest eps        : C_A' = {cl:< .12f}")
    return ys, ca, cb, cl


def main():
    print("=" * 72)
    print("M24 (P9): FR prime zeta function of base 10")
    print("=" * 72)
    test_e1()

    LIM = 10 ** 8
    snaps, s1_all = compute(LIM, X_LIST)

    # ---- report sums ----
    print("\n--- partial sums S_X(s) = sum_{P<=X, FR} P^{-s} ---")
    header = "  X        FR count   sum 1/P      sum lnP/P"
    print(header)
    for X in X_LIST:
        sn = snaps[X]
        print(f"  {X:<9} {sn['cnt']:<11} {sn['s1']:< .10f} {sn['slp']:< .6f}")
    print(f"  control: sum_{{p<=1e8}} 1/p (all primes) = {s1_all:.10f}, "
          f"ln ln 1e8 + M = {math.log(math.log(10**8)) + MERTENS_M:.10f}")

    for X in X_LIST:
        sn = snaps[X]
        print(f"\n  X={X}: FR={sn['cnt']}")
        for k, s in enumerate(S_LIST):
            print(f"    s={s:<8} S_X(s)={sn['s'][k]:< .12f}   tail={tail(s, X):< .3e}")

    # ---- C_A' ----
    all_CAp = {}
    for X in X_LIST:
        ys, ca, cb, cr = extrapolate_C_A_prime(snaps, X)
        all_CAp[X] = (ys, ca, cb, cr)

    # ---- independent C_A from F(X) = sum 1/P - A ln ln X ----
    print("\n--- Artin-Mertens C_A via F(X) - A*ln ln X ---")
    F = {}
    for X in X_LIST:
        f = snaps[X]["s1"] - ARTIN_A * math.log(math.log(X))
        F[X] = f
        print(f"  X={X:<9} F(X)-A*lnlnX = {f:< .12f}")
    # extrapolate in 1/ln X with model  C + a/lnX + b/lnX^2  (3 points exact)
    lx = np.array([math.log(X) for X in X_LIST])
    M = np.array([[1.0, 1.0 / l, 1.0 / l ** 2] for l in lx])
    cA_est = np.linalg.solve(M, np.array([F[X] for X in X_LIST]))[0]
    # also quadratic-in-1/lnX variant using only last two points (slope check)
    slope = (F[10 ** 8] - F[10 ** 7]) / (1.0 / math.log(10 ** 8) - 1.0 / math.log(10 ** 7))
    cA_lin = F[10 ** 8] - slope / math.log(10 ** 8)
    print(f"  C_A extrapolated (a/lnX + b/lnX^2 model): {cA_est:< .12f}")
    print(f"  C_A extrapolated (linear in 1/lnX, last 2): {cA_lin:< .12f}")
    print(f"  S65 reference C_A ~ {C_A_S65}")

    # ---- relation check: C_A' = C_A - A*gamma ----
    print("\n--- relation C_A' = C_A - A*gamma ---")
    A_g = ARTIN_A * GAMMA
    print(f"  A*gamma = {A_g:.12f}")
    for X in X_LIST:
        print(f"  X={X:<9} C_A'(model B)={all_CAp[X][2]:< .12f}   "
              f"C_A(X)-A*gamma={F[X]-A_g:< .12f}   diff={all_CAp[X][2]-(F[X]-A_g):+.2e}")
    print(f"  S65 check: C_A - A*gamma = {C_A_S65} - {A_g:.6f} = {C_A_S65 - A_g:.6f}")
    print(f"  (C_A' from X=1e6 should equal -0.38985... only up to r(1e6) ~ "
          f"{snaps[10**6]['s1'] - ARTIN_A*math.log(math.log(10**6)) - C_A_S65:+.2e})")

    # ---- P_FR(2), P_FR(3) ----
    print("\n--- P_FR(2), P_FR(3) ---")
    for X in X_LIST:
        sn = snaps[X]
        p2 = sn["s"][4] + tail(2.0, X)
        p3 = sn["s"][5] + tail(3.0, X)
        print(f"  X={X:<9} P_FR(2)={p2:< .12f}  P_FR(3)={p3:< .12f}")

    print("\nDONE")


if __name__ == "__main__":
    main()
