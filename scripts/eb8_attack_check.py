#!/usr/bin/env python3
"""eb8_attack_check.py — numerical verification for the EB8-1 attack.

Checks, for all primes p ≡ 7 (mod 8) up to a bound (and both branches where noted):

  A) NEW IDENTITY (attack claim):   S2int(p) = 16p(γ_{8,1} − γ_{8,3})
     where S2int = Σ_{i<8p} χ₈(i)·χ_p(i)·i   (χ₈ as in mathlib ZMod.χ₈),
     equivalently B_{χψ₈} = S2int/(8p) = 2(γ₁−γ₃).
  B) weighted-sum brick:            γ_{8,1} + γ_{8,3} = 2h₁
  C) h₂ relation:                   γ_{8,3} − γ_{8,1} = h₂/2
  D) CRT/T-form:                    B_{χψ₈} = χ_p(8)·(γ₁ − γ₃ − γ₅ + γ₇)
  E) spike (both branches):         γ_{8,1} = ((5 − χ_p(8))·h₁ − h₂)/4

h₁ = h(−p), h₂ = h(−8p) via reduced-binary-form counting (exact, primitive,
|b| ≤ a ≤ c, b ≥ 0 when |b| = a or a = c).
"""
import sys

BOUND = int(sys.argv[1]) if len(sys.argv) > 1 else 500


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


def chi8_minus(i):
    """First mod-8 quadratic character: +1 at 1,7; -1 at 3,5 (mathlib ZMod.χ₈?)."""
    i %= 8
    return 1 if i in (1, 7) else (-1 if i in (3, 5) else 0)


def chi8_plus(i):
    """Second mod-8 character: +1 at 1,3; -1 at 5,7 (mathlib ZMod.χ₈'? )."""
    i %= 8
    return 1 if i in (1, 3) else (-1 if i in (5, 7) else 0)


def S2int(p, ch8):
    return sum(ch8(i) * chi(p, i) * i for i in range(1, 8 * p))


def h_disc(D):
    """Class number by counting reduced primitive forms of disc D < 0 (fundamental)."""
    if D > 0:
        raise ValueError(D)
    cnt = 0
    a = 1
    while 4 * a * a <= -D + a * a:  # b^2 <= -D/3 roughly; use b <= a and c >= a
        # we iterate a up to sqrt(-D/3)
        a += 1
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
                import math
                if math.gcd(math.gcd(a, abs(b)), c) != 1:
                    continue
                cnt += 1
        a += 1
    return cnt


def main():
    ps = [p for p in primes_upto(BOUND) if p >= 7 and p % 4 == 3]
    # which chi8 convention matches the Lean bridge B = S2int/(8p) = -h2 ?
    # test on p=23: h2 = h(-184)
    p0 = 23
    h2_23 = h_disc(-184)
    s_plus = S2int(p0, chi8_plus)
    s_minus = S2int(p0, chi8_minus)
    print('p=23: h2 = h(-184) =', h2_23, ' -h2 =', -h2_23)
    print('  S2int chi8_plus  =', s_plus, ' -> B =', s_plus / (8 * p0))
    print('  S2int chi8_minus =', s_minus, ' -> B =', s_minus / (8 * p0))

    pref = chi8_plus if abs(s_plus + 8 * p0 * h2_23) < abs(s_minus + 8 * p0 * h2_23) else chi8_minus
    print('using convention:', 'PLUS (+ at 1,3)' if pref is chi8_plus else 'MINUS (+ at 1,7)')

    fails = {'A': [], 'B': [], 'C': [], 'D': [], 'E': []}
    n7 = n3 = 0
    for p in ps:
        h1 = h_disc(-p)
        h2 = h_disc(-8 * p)
        g1 = gamma(p, 8, 1)
        g3 = gamma(p, 8, 3)
        g5 = gamma(p, 8, 5)
        g7 = gamma(p, 8, 7)
        cd = chi(p, 8)  # = chi_p(8)
        S = S2int(p, pref)
        if p % 8 == 7:
            n7 += 1
            if S != 16 * p * (g1 - g3):
                fails['A'].append((p, S, 16 * p * (g1 - g3)))
            if g1 + g3 != 2 * h1:
                fails['B'].append((p, g1 + g3, 2 * h1))
            if g3 - g1 != h2 // 2 or h2 % 2:
                fails['C'].append((p, g3 - g1, h2))
            if S != 8 * p * cd * (1 * g1 - g3 - g5 + g7):
                fails['D'].append((p, S, 8 * p * cd * (g1 - g3 - g5 + g7)))
            if 4 * g1 != (5 - cd) * h1 - h2:
                fails['E'].append((p, 4 * g1, (5 - cd) * h1 - h2))
        else:  # p % 8 == 3
            n3 += 1
            if 4 * g1 != (5 - cd) * h1 - h2:
                fails['E'].append((p, 4 * g1, (5 - cd) * h1 - h2))

    print('checked: %d primes == 7 mod 8, %d primes == 3 mod 8 (p < %d)' % (n7, n3, BOUND))
    for key in 'ABCDE':
        fl = fails[key]
        if fl:
            print('FAIL %s: %d cases; first 8: %s' % (key, len(fl), fl[:8]))
        else:
            print('OK   %s: 0 failures' % key)


if __name__ == '__main__':
    main()
