# -*- coding: utf-8 -*-
"""
M17 / P51 formalization: phase sequence of residues s(i) = exp(2*pi*i*b^i/P)
for full reptend (P, b). Check: |S(k)|^2 for k = 0..P-1.

Theorem candidate:
    S(k) = sum_{i=0}^{P-2} exp(2*pi*i*k*b^i/P)
    S(0) = P-1  =>  |S(0)|^2 = (P-1)^2
    S(k) = -1   =>  |S(k)|^2 = 1        for k = 1..P-1

The old claim |DFT|^2 in {P, 1} is FALSE in this convention; the correct set is
{(P-1)^2, 1}: DC (k=0) is the big line (P-1)^2, all other bins are 1.

Also checked here:
 (A) multiplicative-domain autocorrelation of s:
     C(j) = sum_i s((i+j) mod T) * conj(s(i)) = -1 for j != 0 (mod T), C(0)=T.
 (B) P-point DFT of x(r) = zeta^r * [r != 0] over Z_P:
     X(1) = P-1, X(k) = -1 for k != 1  =>  |X|^2 in {(P-1)^2, 1}.
 (C) Parseval: sum_k |S(k)|^2 = P*(P-1) = P*sum_i |s(i)|^2.
 (D) cyclic autocorrelation of x over Z_P: C(0)=P-1, |C(tau)| = P-2 (tau != 0).
Pure python (cmath) + exact modular verification of the index set.
"""
import cmath
import math

PI = math.pi


def order_mod(b, P):
    """Multiplicative order of b modulo prime P."""
    r, t = 1, 0
    while True:
        t += 1
        r = (r * b) % P
        if r == 1:
            return t


def full_reptend_pairs():
    pairs = []
    for P in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]:
        for b in range(2, P):
            if order_mod(b, P) == P - 1:
                pairs.append((P, b))
                break
    return pairs


def zeta(P):
    return cmath.exp(2j * PI / P)


def check_pair(P, b, tol=1e-10, verbose=True):
    T = P - 1
    z = zeta(P)
    # residues b^i mod P (i = 0..T-1) must be exactly {1..P-1}
    rems = []
    r = 1
    for i in range(T):
        rems.append(r)
        r = (r * b) % P
    assert sorted(rems) == list(range(1, P)), "not a full reptend base!"

    # S(k) = sum_i z^(k*b^i)
    S = []
    for k in range(P):
        s = 0j
        for i in range(T):
            s += z ** ((k * rems[i]) % P)
        S.append(s)

    e_dc = abs(S[0] - (P - 1))
    e_off = max(abs(S[k] + 1) for k in range(1, P))
    e_parseval = abs(sum(abs(v) ** 2 for v in S) - P * (P - 1))

    # (A) multiplicative autocorrelation C(j), j = 0..T-1
    CA = []
    for j in range(T):
        c = 0j
        for i in range(T):
            c += z ** (((rems[(i + j) % T] - rems[i]) % P))
        CA.append(c)
    e_A0 = abs(CA[0] - T)
    e_Aoff = max(abs(CA[j] + 1) for j in range(1, T))

    # (B) P-point DFT of x(r) = z^r for r != 0, x(0) = 0
    X = []
    for k in range(P):
        x = sum(z ** ((r * (1 - k)) % P) for r in range(1, P))
        X.append(x)
    e_X1 = abs(X[1] - (P - 1))
    e_Xoff = max(abs(X[k] + 1) for k in range(P) if k != 1)

    # (D) cyclic autocorrelation of x over Z_P
    xv = [0j] + [z ** (r % P) for r in range(1, P)]  # index 0..P-1
    CD = []
    for tau in range(P):
        c = 0j
        for r in range(P):
            c += xv[r] * xv[(r + tau) % P].conjugate()
        CD.append(c)
    e_D0 = abs(CD[0] - (P - 1))
    e_Doff = max(abs(abs(CD[tau]) - (P - 2)) for tau in range(1, P))

    errors = {
        "S0": e_dc, "Soff": e_off, "Parseval": e_parseval,
        "A0": e_A0, "Aoff": e_Aoff,
        "X1": e_X1, "Xoff": e_Xoff,
        "D0": e_D0, "Doff": e_Doff,
    }
    ok = max(errors.values()) < tol
    if verbose:
        errs = "  ".join("%s=%.1e" % (k, v) for k, v in errors.items())
        print("(P,b)=(%d,%d) T=%d: S(0)=%.12f  S(1)=%+.12f%+.12fj  |S0|^2=%.6f  |S1|^2=%.6f"
              % (P, b, T, S[0].real, S[1].real, S[1].imag, abs(S[0]) ** 2, abs(S[1]) ** 2))
        print("   errors: " + errs)
    return ok, S


def main():
    pairs = full_reptend_pairs()
    print("full reptend pairs found:", pairs[:8], "...")
    five = [(7, 3), (5, 2), (11, 2), (13, 2), (17, 3)]
    print("\n=== 5 requested pairs ===")
    all_ok = True
    for P, b in five:
        ok, S = check_pair(P, b)
        all_ok &= ok
    print("\n=== extended set (first FR base for each prime P<=61) ===")
    for P, b in pairs:
        ok, S = check_pair(P, b)
        all_ok &= ok
    print("\nALL OK" if all_ok else "\nFAILURES!")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
