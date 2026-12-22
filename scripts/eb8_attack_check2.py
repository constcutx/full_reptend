#!/usr/bin/env python3
"""eb8_attack_check2.py — extended numerical verification for the EB8-1 attack.

(1) RAW T-FORM (general, both residue branches, all odd primes p >= 5):
      S2int(p) = 8p·χ_p(8)·(Γ(c₁) − Γ(c₃) − Γ(c₅) + Γ(c₇)),
      c_s = (s·8^{-1}) mod p,  Γ(c) = Σ_{r<c} χ_p(r).
    This is the *elementary* identity (CRT decomposition; derived in the report).
(2) REFLECTIONS (p ≡ 7 mod 8): γ₅ = γ₃, γ₇ = γ₁.
(3) CHAIN (p ≡ 7 mod 8):  S2int = 16p(γ₁−γ₃);  γ₁+γ₃ = 2h₁;  γ₃−γ₁ = h₂/2.
"""
import sys

BOUND = int(sys.argv[1]) if len(sys.argv) > 1 else 1000


def primes_upto(n):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i in range(2, n + 1) if sieve[i]]


def chi(p, a):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def gamma(p, b, k):
    return sum(chi(p, r) for r in range(1, k * p // b + 1))


def Gamma(p, c):  # Σ_{r<c} χ(r) — T(c)
    return sum(chi(p, r) for r in range(1, c))


def chi8(i):
    i %= 8
    return 1 if i in (1, 7) else (-1 if i in (3, 5) else 0)


def S2int(p):
    return sum(chi8(i) * chi(p, i) * i for i in range(1, 8 * p))


def h_disc(D):
    import math
    cnt = 0
    a = 1
    while a * a <= -D // 3:
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) == 0:
                c = num // (4 * a)
                if c < a:
                    continue
                if (b == -a or a == c) and b < 0:
                    continue
                if math.gcd(math.gcd(a, abs(b)), c) != 1:
                    continue
                cnt += 1
        a += 1
    return cnt


def main():
    ps = [p for p in primes_upto(BOUND) if p >= 5]
    bad_raw = []
    bad_refl = []
    bad_chain = []
    n_raw = 0
    n7 = 0
    for p in ps:
        inv8 = pow(8, -1, p)
        c = [(s * inv8) % p for s in (1, 3, 5, 7)]
        lhs = S2int(p)
        rhs = 8 * p * chi(p, 8) * (Gamma(p, c[0]) - Gamma(p, c[1]) - Gamma(p, c[2]) + Gamma(p, c[3]))
        n_raw += 1
        if lhs != rhs:
            bad_raw.append((p, lhs, rhs))
        if p % 8 == 7:
            n7 += 1
            g = [gamma(p, 8, k) for k in (1, 3, 5, 7)]
            if not (g[2] == g[1] and g[3] == g[0]):
                bad_refl.append((p, g))
            h1, h2 = h_disc(-p), h_disc(-8 * p)
            if lhs != 16 * p * (g[0] - g[1]):
                bad_chain.append(('S2int=16p(g1-g3)', p))
            if g[0] + g[1] != 2 * h1:
                bad_chain.append(('g1+g3=2h1', p, g[0] + g[1], 2 * h1))
            if g[1] - g[0] != h2 // 2 or h2 % 2:
                bad_chain.append(('g3-g1=h2/2', p, g[1] - g[0], h2))
    print('RAW T-FORM checked for %d odd primes p < %d: %s' % (n_raw, BOUND, 'OK' if not bad_raw else 'FAIL ' + str(bad_raw[:6])))
    print('p == 7 (mod 8): %d primes' % n7)
    print('REFLECTIONS g5=g3, g7=g1: %s' % ('OK' if not bad_refl else 'FAIL ' + str(bad_refl[:6])))
    print('CHAIN (S2int, g1+g3, g3-g1): %s' % ('OK' if not bad_chain else 'FAIL ' + str(bad_chain[:6])))


if __name__ == '__main__':
    main()
