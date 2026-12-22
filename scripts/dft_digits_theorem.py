"""
M25 (P2 Q3 / P8 verification): DFT theorem for the digits of 1/P.

THEOREM (spectral / DFT formula).
  Let P be prime, gcd(b, P) = 1, T = ord_P(b), omega = exp(2*pi*i/T).
  Remainders:  r_i = b^i mod P  in [1, P-1],  i = 0..T-1  (r_T = r_0 = 1).
  Digits:      d_i = floor(b*r_i / P)  =>  b*r_i = d_i*P + r_{i+1}  (exact!).
  DFT:         X_k = sum_i d_i * omega^(-k i),   R_k = sum_i r_i * omega^(-k i).

  (1)  X_k = (b - omega^k) * R_k / P   for all k  (full AND n-th reptend).
  (2)  |X_k|^2 = |b - omega^k|^2 * |R_k|^2 / P^2.
  (3)  Midy (T even: b^(T/2) = -1 mod P):  d_i + d_{i+T/2} = b-1
       =>  X_k = R_k = 0 for all EVEN k != 0  (two independent proofs:
       Midy pairing and parity of the character).
  (4)  k = 0:  X_0 = (b-1)*R_0/P = sum of digits (T4).

Gauss-sum form (full reptend, T = P-1):
  chi_k(n) = omega^(k * log_b n)  is a Dirichlet character mod P of order
  (P-1)/gcd(P-1,k);  chi_k(-1) = (-1)^k.
  R_k = sum_{n=1}^{P-1} n * conj(chi_k(n)) = P * B_{1,conj(chi_k)}
       (first generalized Bernoulli number).
  For ODD k (chi_k odd):  R_k = -(P/(pi*i)) * tau(conj(chi_k)) * L(1, chi_k),
  where  tau(chi) = sum_a chi(a) * e^(2*pi*i*a/P)  (full Gauss sum, |tau| = sqrt(P)).
  Hence  |R_k|^2 = (P^3/pi^2) * |L(1,chi_k)|^2  and
  (5)  |X_k|^2 = (P/pi^2) * (b^2 + 1 - 2*b*cos(2*pi*k/T)) * |L(1, chi_k)|^2
       for odd k;   |X_k|^2 = 0 for even k != 0.
  For EVEN k (chi_k even):  R_k = 0  (B_{1,chi} = 0 for even chi).

Quadratic case k = T/2 = (P-1)/2,  P = 3 mod 4 (k odd):
  chi = Legendre symbol,  w = number of units of Q(sqrt(-P)) = 6 for P = 3
  (special case), w = 2 for P > 3.  Dirichlet:
  L(1,chi) = 2*pi*h(-P)/(w*sqrt(P)),  tau(chi) = i*sqrt(P):
  R_{T/2} = -2*P*h(-P)/w,  X_{T/2} = -(b+1)*2*h(-P)/w,
  |X_{T/2}|^2 = ((b+1)*2*h(-P)/w)^2.
  For P > 3 (w = 2):  R_{T/2} = -P*h(-P),  X_{T/2} = -(b+1)*h(-P).

n-th reptend (T < P-1): the same transfer formula (1)-(3) holds with
  r_i in <b>; for even k: R_k = (P/2)*sum_{n in <b>} psi_k(n) = 0
  (psi_k = character of the subgroup <b>), so Midy => all even harmonics vanish.

Numerical verification below: P <= 100 primes, bases 2..60.
Tolerances: 1e-12 for the (exact) transfer/pairing identities; 1e-8 for
the Midy zeros (CHECK 4) and the quadratic class-number identities
(CHECK 6) -- exact identities, the threshold only absorbs floating-point
noise.
"""
import cmath
import math
import time


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def order_mod(n, b):
    # n prime assumed
    if math.gcd(n, b) != 1:
        return 0
    m = n - 1
    order = m
    d = 2
    while d * d <= m:
        if m % d == 0:
            while order % d == 0 and pow(b, order // d, n) == 1:
                order //= d
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        while order % m == 0 and pow(b, order // m, n) == 1:
            order //= m
    return order


def period(P, b):
    """(remainders, digits): r_0..r_{T-1}, d_0..d_{T-1}, T = ord_P(b)."""
    T = order_mod(P, b)
    rems, digs = [], []
    r = 1
    for _ in range(T):
        rems.append(r)
        d, r = divmod(b * r, P)
        digs.append(d)
    return rems, digs, T


def dft(seq):
    T = len(seq)
    return [sum(seq[i] * cmath.exp(-2j * math.pi * k * i / T) for i in range(T))
            for k in range(T)]


def check_transfer(lim=100, bmax=60, tol=1e-12):
    """(1) and (2): X_k = (b-omega^k) R_k / P for all pairs (P, b)."""
    print("=" * 72)
    print("CHECK 1/2: DFT transfer formula X_k = (b - omega^k) R_k / P")
    print("          and |X_k|^2 = |b - omega^k|^2 |R_k|^2 / P^2")
    print("          (all primes P <= %d, bases 2..%d, gcd(b,P)=1)" % (lim, bmax))
    print("=" * 72)
    t0 = time.time()
    n_full = n_nth = 0
    maxerr1 = 0.0
    maxerr2 = 0.0
    worst1 = worst2 = None
    for P in range(2, lim + 1):
        if not is_prime(P):
            continue
        for b in range(2, bmax + 1):
            if math.gcd(b, P) != 1:
                continue
            rems, digs, T = period(P, b)
            X = dft(digs)
            R = dft(rems)
            for k in range(T):
                om = cmath.exp(2j * math.pi * k / T)
                lhs = X[k]
                rhs = (b - om) * R[k] / P
                e1 = abs(lhs - rhs) / max(1.0, abs(lhs))
                e2 = abs(abs(lhs) ** 2 - abs(b - om) ** 2 * abs(R[k]) ** 2 / P ** 2) \
                    / max(1.0, abs(lhs) ** 2)
                if e1 > maxerr1:
                    maxerr1, worst1 = e1, (P, b, k, lhs, rhs)
                if e2 > maxerr2:
                    maxerr2, worst2 = e2, (P, b, k)
                assert e1 < tol, "FAIL transfer (P,b,k)=%s err=%.3g" % ((P, b, k), e1)
                assert e2 < tol, "FAIL |X|^2 (P,b,k)=%s err=%.3g" % ((P, b, k), e2)
            if T == P - 1:
                n_full += 1
            else:
                n_nth += 1
    print("  pairs: full reptend %d, n-th reptend %d, total %d" %
          (n_full, n_nth, n_full + n_nth))
    print("  max |X_k - (b-omega^k)R_k/P| = %.3e  (tolerance 1e-12)" % maxerr1)
    print("  max ||X_k|^2 - |b-omega^k|^2|R_k|^2/P^2| = %.3e" % maxerr2)
    print("  elapsed %.2f s" % (time.time() - t0))
    return n_full, n_nth


def check_midy(lim=100, bmax=60, tol=1e-12):
    """(3): Midy pairing (T even): d_i + d_{i+T/2} = b-1 (exact integers);
    k = 0: X_0 = (b-1) R_0 / P = digit sum."""
    print()
    print("=" * 72)
    print("CHECK 3: Midy (T even)  d_i + d_{i+T/2} = b-1  (exact integer);")
    print("          X_0 = (b-1) R_0 / P = digit sum")
    print("=" * 72)
    t0 = time.time()
    nT = 0
    maxe = 0.0
    for P in range(2, lim + 1):
        if not is_prime(P):
            continue
        for b in range(2, bmax + 1):
            if math.gcd(b, P) != 1:
                continue
            rems, digs, T = period(P, b)
            X = dft(digs)
            R = dft(rems)
            # k = 0: sum of digits = (b-1)/P * sum of remainders (T4)
            e0 = abs(X[0] - (b - 1) * R[0] / P)
            assert e0 < tol
            maxe = max(maxe, e0)
            if T % 2 == 0:
                nT += 1
                # Midy pairing (exact integer identity)
                assert all(digs[i] + digs[i + T // 2] == b - 1
                           for i in range(T // 2)), "Midy pairing fails %s" % ((P, b),)
    print("  pairs with even T: %d  (all pass Midy d_i + d_{i+T/2} = b-1)" % nT)
    print("  k=0: max |X_0 - (b-1)R_0/P| = %.3e  (tolerance 1e-12)" % maxe)
    print("  elapsed %.2f s" % (time.time() - t0))


def check_midy_zeros(lim=100, bmax=60, tol=1e-8):
    """(4) Midy zeros: for T even, X_k = R_k = 0 for ALL even k != 0.
    The vanishing is an exact identity (Midy pairing / parity of the
    character); the numeric threshold is 1e-8 (not 1e-12) since the
    identity is exact and only floating-point noise has to be absorbed."""
    print()
    print("=" * 72)
    print("CHECK 4: Midy zeros  X_k = R_k = 0 for all EVEN k != 0  (T even)")
    print("          numeric threshold 1e-8 (exact identity, float noise only)")
    print("=" * 72)
    t0 = time.time()
    nT = 0
    n_zero = 0
    maxe_x = 0.0
    maxe_r = 0.0
    for P in range(2, lim + 1):
        if not is_prime(P):
            continue
        for b in range(2, bmax + 1):
            if math.gcd(b, P) != 1:
                continue
            rems, digs, T = period(P, b)
            if T % 2 != 0:
                continue
            nT += 1
            X = dft(digs)
            R = dft(rems)
            for k in range(2, T, 2):
                ex = abs(X[k]) / max(1.0, abs(X[0]))
                er = abs(R[k]) / max(1.0, abs(R[0]))
                maxe_x = max(maxe_x, ex)
                maxe_r = max(maxe_r, er)
                assert ex < tol and er < tol, \
                    "even harmonic not zero (P,b,k)=%s err=%.3g" \
                    % ((P, b, k), max(ex, er))
                n_zero += 1
    print("  pairs with even T: %d" % nT)
    print("  even harmonics checked: %d, ALL zero" % n_zero)
    print("  max |X_k|/max(1,|X_0|) = %.3e   max |R_k|/max(1,|R_0|) = %.3e"
          % (maxe_x, maxe_r))
    print("  tolerance 1e-8 (exact identity: any residual is float noise)")
    print("  elapsed %.2f s" % (time.time() - t0))


def check_permutation_identity(lim=100, bmax=60, tol=1e-8):
    """Full reptend: R_k = sum_{n=1}^{P-1} n * conj(chi_k(n)) (exact identity;
    relative error on zero harmonics is pure floating-point noise, ~1e-11,
    hence the tolerance is 1e-8, not 1e-12)."""
    print()
    print("=" * 72)
    print("CHECK 5: full reptend identity R_k = sum_{n=1}^{P-1} n*conj(chi_k(n))")
    print("          (permutation r_i <-> n = b^i, chi_k(n) = omega^{k log_b n})")
    print("=" * 72)
    t0 = time.time()
    nfull = nk = 0
    maxe = 0.0
    for P in range(2, lim + 1):
        if not is_prime(P):
            continue
        for b in range(2, bmax + 1):
            if math.gcd(b, P) != 1:
                continue
            rems, digs, T = period(P, b)
            if T != P - 1:
                continue
            nfull += 1
            R = dft(rems)
            # discrete log base b mod P
            dlog = {}
            x = 1
            for e in range(P - 1):
                dlog[x] = e
                x = x * b % P
            for k in range(T):
                omk = cmath.exp(2j * math.pi * k / T)
                S = sum(n * (omk ** dlog[n]).conjugate() for n in range(1, P))
                e = abs(R[k] - S) / max(1.0, abs(R[k]))
                maxe = max(maxe, e)
                assert e < tol
                nk += 1
    print("  full reptend pairs: %d, (P-1) harmonics each: %d identities OK" %
          (nfull, nk))
    print("  max error = %.3e  (tolerance 1e-8)" % maxe)
    print("  elapsed %.2f s" % (time.time() - t0))


def L1_logform(P, b, k):
    """L(1, chi_k) via the exact log formula (calibrated numerically):
    L(1,chi) = -conj(chi)(-1) * (tau(chi)/P) * sum_{a=1}^{P-1} conj(chi)(a)*log(1-z^a),
    z = exp(2*pi*i/P).  chi_k(-1) = (-1)^k."""
    z = cmath.exp(2j * math.pi / P)
    T = P - 1
    omk = cmath.exp(2j * math.pi * k / T)
    dlog = {}
    x = 1
    for e in range(T):
        dlog[x] = e
        x = x * b % P
    tau = sum((omk ** dlog[a]) * z ** a for a in range(1, P))
    S = sum((omk ** dlog[a]).conjugate() * cmath.log(1 - z ** a)
            for a in range(1, P))
    return -((-1) ** k) * (tau / P) * S


def check_gauss_form(lim=100, bmax=60, tol=1e-10):
    """(5) Gauss-sum form for full reptend: R_k = -(P/(pi i)) tau(chi_k^-) L(1,chi_k)
    for odd k;  |R_k|^2 = (P^3/pi^2)|L|^2;  |X_k|^2 = (P/pi^2)(b^2+1-2b cos)|L|^2.
    Also direct: R_k = -(P/(pi i)) * sum_a conj(chi_k)(a) * log(1 - z^-a)."""
    print()
    print("=" * 72)
    print("CHECK 7: Gauss-sum form (full reptend, ODD k)")
    print("  R_k = -(P/(pi i)) tau(conj(chi_k)) L(1, chi_k),  |tau| = sqrt(P)")
    print("  |R_k|^2 = (P^3/pi^2) |L(1,chi_k)|^2")
    print("  |X_k|^2 = (P/pi^2) (b^2+1-2b cos(2pi k/T)) |L(1,chi_k)|^2")
    print("  (L(1,chi_k) computed by the exact log formula, z = e^{2pi i/P})")
    print("=" * 72)
    t0 = time.time()
    n_odd = 0
    maxe_r = maxe_absr = maxe_x = 0.0
    for P in range(2, lim + 1):
        if not is_prime(P):
            continue
        for b in range(2, bmax + 1):
            if math.gcd(b, P) != 1:
                continue
            rems, digs, T = period(P, b)
            if T != P - 1:
                continue
            X = dft(digs)
            R = dft(rems)
            dlog = {}
            x = 1
            for e in range(T):
                dlog[x] = e
                x = x * b % P
            for k in range(1, T, 2):
                omk = cmath.exp(2j * math.pi * k / T)
                # Gauss sum of conj(chi_k)
                tau_c = sum((omk ** dlog[a]).conjugate()
                            * cmath.exp(2j * math.pi * a / P) for a in range(1, P))
                L = L1_logform(P, b, k)
                rhs = -(P / (1j * math.pi)) * tau_c * L
                e = abs(R[k] - rhs)
                maxe_r = max(maxe_r, e)
                assert e < 1e-8, "Gauss form fails (P,b,k)=%s err=%.3g" \
                    % ((P, b, k), e)
                # |R_k|^2 = P^3 |L|^2 / pi^2
                e = abs(abs(R[k]) ** 2 - (P ** 3 / math.pi ** 2) * abs(L) ** 2)
                maxe_absr = max(maxe_absr, e)
                assert e < 1e-6
                # |X_k|^2 explicit
                fac = b * b + 1 - 2 * b * math.cos(2 * math.pi * k / T)
                e = abs(abs(X[k]) ** 2 - (P / math.pi ** 2) * fac * abs(L) ** 2)
                maxe_x = max(maxe_x, e)
                assert e < 1e-6
                # direct log form: R_k = -(P/(pi i)) * sum_a conj(chi)(a) log(1-z^-a)
                S = sum((omk ** dlog[a]).conjugate()
                        * cmath.log(1 - cmath.exp(-2j * math.pi * a / P))
                        for a in range(1, P))
                assert abs(R[k] + (P / (1j * math.pi)) * S) < 1e-8
                n_odd += 1
    print("  odd harmonics checked: %d" % n_odd)
    print("  max |R_k - (-P/(pi i)) tau(chi_k^-) L(1,chi_k)| = %.3e" % maxe_r)
    print("  max ||R_k|^2 - P^3|L|^2/pi^2| = %.3e" % maxe_absr)
    print("  max ||X_k|^2 - (P/pi^2)(b^2+1-2b cos)|L|^2| = %.3e" % maxe_x)
    print("  elapsed %.2f s" % (time.time() - t0))


def class_number_minus_D(D):
    """h(-D) for D > 0, D = 3 mod 4, via reduced positive binary quadratic
    forms [a, b, c] of discriminant b^2 - 4ac = -D.

    Reduced conditions: |b| <= a <= c, and b >= 0 whenever |b| = a or
    a = c.  The condition b >= 0 for |b| = a removes the duplicate
    (a, -a, c) of (a, a, c) (properly equivalent, b -> b + 2a); the
    condition b >= 0 for a = c removes the duplicate (a, b, c) of
    (a, -b, c).  P = 3 is the special case: only the form (1, 1, 1),
    h(-3) = 1."""
    cnt = 0
    forms = []
    a = 1
    while a * a * 3 <= D:
        for b in range(-a, a + 1):
            t = b * b + D
            if t % (4 * a) != 0:
                continue
            c = t // (4 * a)
            if c < a:
                continue
            if b < 0 and (a == c or b == -a):
                # duplicates of (a, |b|, c): keep b >= 0 when |b| = a or a = c
                continue
            if math.gcd(math.gcd(a, b), c) != 1:
                continue
            cnt += 1
            forms.append((a, b, c))
        a += 1
    return cnt, forms


def check_quadratic(lim=100, bmax=60, tol=1e-8):
    """Quadratic case: k = T/2, P = 3 mod 4 (full reptend).

    chi = Legendre symbol mod P; w = units of Q(sqrt(-P)): w = 6 for
    P = 3 (special case), w = 2 for P > 3.  Dirichlet:
        L(1,chi) = 2 pi h(-P) / (w sqrt(P))
        <=>  sum_a a (a/P) = P B_{1,chi} = -2 P h(-P) / w
    Hence
        R_{T/2} = -2 P h(-P)/w,   X_{T/2} = -(b+1) 2 h(-P)/w,
        |X_{T/2}|^2 = ((b+1) 2 h(-P)/w)^2.
    For P > 3 (w = 2):  R_{T/2} = -P h(-P),  X_{T/2} = -(b+1) h(-P)."""
    print()
    print("=" * 72)
    print("CHECK 6: quadratic character (k = T/2, P = 3 mod 4, full reptend)")
    print("  h(-P) via REDUCED forms [a,b,c], discr = -P, |b| <= a <= c,")
    print("  b >= 0 when |b| = a or a = c  (no b = -a duplicates);")
    print("  P = 3 special: single form (1,1,1), w = 6 units in Q(sqrt(-3))")
    print("  R_{T/2} = -2 P h/w,  X_{T/2} = -(b+1) 2 h/w,  |X|^2 = ((b+1)2h/w)^2")
    print("=" * 72)
    t0 = time.time()
    nq = 0
    for P in range(3, lim + 1):
        if not is_prime(P) or P % 4 != 3:
            continue
        h, forms = class_number_minus_D(P)
        w = 6 if P == 3 else 2  # units of Q(sqrt(-P)): w = 6 only for P = 3
        for b in range(2, bmax + 1):
            if math.gcd(b, P) != 1:
                continue
            rems, digs, T = period(P, b)
            if T != P - 1:
                continue
            X = dft(digs)
            R = dft(rems)
            k = T // 2
            # Dirichlet class-number formula (independent of b):
            # sum_a a (a/P) = P B_{1,chi} = -2 P h(-P)/w  (exact integer)
            Sleg = sum(a * (1 if pow(a, (P - 1) // 2, P) == 1 else -1)
                       for a in range(1, P))
            assert Sleg == -(2 * P * h // w), \
                "class number mismatch P=%d: Sleg=%d vs -2Ph/w=%d (h=%d)" \
                % (P, Sleg, -(2 * P * h // w), h)
            assert abs(R[k] + 2 * P * h / w) < tol, \
                "R_{T/2} != -2Ph/w for P=%d b=%d (h=%d)" % (P, b, h)
            assert abs(X[k] + (b + 1) * 2 * h / w) < tol, \
                "X_{T/2} != -(b+1)2h/w for P=%d b=%d (h=%d)" % (P, b, h)
            assert abs(abs(X[k]) ** 2 - ((b + 1) * 2 * h / w) ** 2) < tol, \
                "|X_{T/2}|^2 mismatch for P=%d b=%d (h=%d)" % (P, b, h)
            nq += 1
    print("  pairs (P = 3 mod 4, full reptend, k = T/2): %d, ALL pass" % nq)
    print("  class numbers h(-P) from reduced forms: %s" %
          {P: class_number_minus_D(P)[0] for P in range(3, lim + 1)
           if is_prime(P) and P % 4 == 3})
    print("  elapsed %.2f s" % (time.time() - t0))


def check_l1_independent(P=7, b=10, N=2 * 10 ** 6):
    """Sanity: log-formula L(1,chi_k) vs direct series for a few complex characters."""
    print()
    print("=" * 72)
    print("CHECK 8: log-formula for L(1,chi_k) vs direct series (independent)")
    print("=" * 72)
    T = P - 1
    dlog = {}
    x = 1
    for e in range(T):
        dlog[x] = e
        x = x * b % P
    for k in (1, 2, 3):
        omk = cmath.exp(2j * math.pi * k / T)
        L = L1_logform(P, b, k)
        S = 0.0j
        for n in range(1, N):
            S += (omk ** dlog[n % P]) / n if n % P != 0 else 0.0j
        print("  P=%d b=%d k=%d: log-formula %s,  direct series (N=%d) %s,  |diff| = %.2e"
              % (P, b, k, L, N, S, abs(L - S)))


def example_142857():
    print()
    print("=" * 72)
    print("EXAMPLE: 1/7 in base 10  (142857)")
    print("=" * 72)
    rems, digs, T = period(7, 10)
    X = dft(digs)
    R = dft(rems)
    print("  remainders r_i :", rems)
    print("  digits     d_i :", digs)
    print("  b*r_i - d_i*P  :", [10 * r - 7 * d for r, d in zip(rems, digs)],
          " (= r_{i+1}, exact transfer)")
    for k in range(T):
        om = cmath.exp(2j * math.pi * k / T)
        L = L1_logform(7, 10, k) if k % 2 == 1 else None
        print("  k=%d: X_k = %-22s  (b-om)R_k/P = %-22s  R_k = %-22s  |L(1,chi)|=%s"
              % (k, ("%.8f%+.8fi" % (X[k].real, X[k].imag)),
                 ("%.8f%+.8fi" % (((10 - om) * R[k] / 7).real,
                                  ((10 - om) * R[k] / 7).imag)),
                 ("%.8f%+.8fi" % (R[k].real, R[k].imag)),
                 ("%.8f" % abs(L)) if L is not None else "-"))
    print("  Midy: digits pair to 9:", [d + 9 for d in digs[:3]], " -> even X_k = 0")
    print("  k=3 (quadratic): X_3 = -(b+1) h(-7) = -11 * 1 =", X[3].real)


def final_summary_base10():
    """FINAL SUMMARY (V5): quadratic case k = T/2 for P = 3 mod 4, base 10.

    For full reptends (T = P-1, i.e. 10 is a primitive root mod P):
        X_{T/2} = -(b+1) h(-P)   (w = 2 units for P > 3),
    where h(-P) is computed from reduced quadratic forms.  For P not a
    full reptend of base 10 the quadratic formula does NOT apply
    (T < P-1; X_{T/2} is not even defined when T is odd)."""
    print()
    print("=" * 72)
    print("FINAL SUMMARY (V5): X_{T/2} = -(b+1) h(-P),  P = 3 mod 4, base 10")
    print("=" * 72)
    Ps = [7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83]
    known_h = {7: 1, 11: 1, 19: 1, 23: 3, 31: 3, 43: 1, 47: 5,
               59: 3, 67: 1, 71: 7, 79: 5, 83: 3}
    b = 10
    t0 = time.time()
    n_full_pass = 0
    n_full = 0
    print("  %-4s %-5s %-6s %-8s %-8s %-14s %-10s %-14s %-8s" %
          ("P", "T", "full?", "h(-P)", "h known", "X_{T/2}", "-(b+1)h",
           "R_{T/2}", "-P*h"))
    for P in Ps:
        h, forms = class_number_minus_D(P)
        assert h == known_h[P], \
            "h(-%d) = %d from forms, but known h = %d" % (P, h, known_h[P])
        rems, digs, T = period(P, b)
        X = dft(digs)
        R = dft(rems)
        full = (T == P - 1)
        if T % 2 == 0:
            k = T // 2
            xk = X[k]
            pred = -(b + 1) * h
            if full:
                n_full += 1
                ok = (abs(xk - pred) < 1e-8 and abs(xk.imag) < 1e-8
                      and abs(R[k] + P * h) < 1e-8)
                assert ok, "X_{T/2} != -(b+1)h for P=%d" % P
                n_full_pass += 1
                print("  %-4d %-5d %-6s %-8d %-8d %-14.8f %-10d %-14.8f %-8d  PASS"
                      % (P, T, "yes", h, known_h[P], xk.real, pred,
                         R[k].real, -P * h))
            else:
                print("  %-4d %-5d %-6s %-8d %-8d %-14.8f %-10d %-14.8f %-8d  N/A"
                      % (P, T, "no", h, known_h[P], xk.real, pred,
                         R[k].real, -P * h))
        else:
            print("  %-4d %-5d %-6s %-8d %-8d %-14s %-10s %-14s %-8s  N/A"
                  % (P, T, "no", h, known_h[P], "T odd", "-", "-", "-"))
    print()
    print("  h(-P) from reduced forms (all match the known values):")
    for P in Ps:
        h, forms = class_number_minus_D(P)
        print("    h(-%d) = %d   forms: %s" % (P, h, forms))
    print()
    print("  full reptend P (10 primitive root): passed %d of %d "
          "(X_{T/2} = -(b+1)h, R_{T/2} = -Ph)" % (n_full_pass, n_full))
    not_full = [P for P in Ps if order_mod(P, b) != P - 1]
    print("  NOT full reptend (T = ord_10(P) < P-1, quadratic formula N/A): %s"
          % [(P, order_mod(P, b)) for P in not_full])
    print("  elapsed %.2f s" % (time.time() - t0))


if __name__ == "__main__":
    t_start = time.time()
    check_transfer()
    check_midy()
    check_midy_zeros()
    check_permutation_identity()
    check_quadratic()
    check_gauss_form()
    check_l1_independent()
    example_142857()
    final_summary_base10()
    print()
    print("TOTAL elapsed %.2f s" % (time.time() - t_start))
