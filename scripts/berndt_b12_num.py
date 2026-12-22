#!/usr/bin/env python3
"""berndt_b12_num.py — независимая численная сверка кирпича №12 (BERNDT-LEAN-12).

Проверяет (для всех простых p ≡ 3 (mod 4), 7 ≤ p < PMAX):

  (A) ЕДИНОЕ ТОЖДЕСТВО ОБЕИХ ВЕТВЕЙ: S2int(p) = 16p·(γ_{8,1} − γ_{8,3}),
      где S2int(p) = Σ_{i<8p} χ₈(i)·χ_p(i)·i  (числовая форма B_{χψ₈});
  (B) h₂-СООТНОШЕНИЕ: 2(γ_{8,1} − γ_{8,3}) = −h₂,  h₂ = h(−8p);
  (C) B-СВЯЗЬ: S2int(p)/(8p) = 2(γ_{8,1} − γ_{8,3});
  (D) СПАЙК-8 (обе ветви): 4γ_{8,1} = (5 − χ_p(8))·h₁ − h₂,  h₁ = h(−p);
  (E) KEY-механика: решения 8m ≡ a (mod p), a = 1,3,5,7, и T = Σ ±Γ(m_a):
      3 mod 8: m = (5q+2, 7q+3, q+1, 3q+2), q = (p−3)/8, 8m = a + c·p, c = (5,7,1,3);
      7 mod 8: m = a(p+1)/8, Γ(m_a) = γ_{8,a};
      в обеих ветвях T = χ_p(8)·2(γ₁−γ₃) (3 mod 8: T = 2(γ₃−γ₁) = h₂;
      7 mod 8: T = 2(γ₁−γ₃) = −h₂).
  (F) ВИТРИНЫ p = 83, 151: суммы, h₁, h₂, γ, спайк, профили.

Числа классов h(−p), h(−8p) считаются независимо перебором приведённых
примитивных форм (не из Lean). 0 расхождений — ожидаемый результат.
"""
import math

PMAX = 2000


def chi(p, a):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def chi8(i):
    r = i % 8
    if r in (1, 7):
        return 1
    if r in (3, 5):
        return -1
    return 0


def gamma(p, b, k):
    """γ_{b,k} = Σ_{1 ≤ r ≤ kp/b} χ_p(r)."""
    n = k * p // b
    return sum(chi(p, r) for r in range(1, n + 1))


def Gamma(p, m):
    """Γ(m) = Σ_{0 ≤ r < m} χ_p(r)."""
    return sum(chi(p, r) for r in range(m))


def S2int(p):
    return sum(chi8(i) * chi(p, i) * i for i in range(8 * p))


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


def h_class(D):
    """Число классов приведённых примитивных форм дискриминанта D < 0."""
    assert D < 0
    cnt = 0
    B = int(math.isqrt((-D) // 3)) + 1
    for b in range(-B, B + 1):
        if (b * b - D) % 4:
            continue
        ac = (b * b - D) // 4
        if ac <= 0:
            continue
        for a in range(max(1, abs(b)), int(math.isqrt(ac)) + 1):
            if ac % a:
                continue
            c = ac // a
            if c < a:
                continue
            if abs(b) == a and b < 0:
                continue
            if a == c and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            cnt += 1
    return cnt


def main():
    checks = 0
    bad = []
    n3 = n7 = 0
    for p in range(7, PMAX):
        if p % 4 != 3 or not is_prime(p):
            continue
        g1 = gamma(p, 8, 1)
        g3 = gamma(p, 8, 3)
        h1 = h_class(-p)
        h2 = h_class(-8 * p)
        s2 = S2int(p)
        # (A)
        if s2 != 16 * p * (g1 - g3):
            bad.append(('A', p, s2, 16 * p * (g1 - g3)))
        # (B)
        if 2 * (g1 - g3) != -h2:
            bad.append(('B', p, 2 * (g1 - g3), -h2))
        # (C)
        if s2 != 8 * p * 2 * (g1 - g3):
            bad.append(('C', p, s2, 8 * p * 2 * (g1 - g3)))
        # (D)
        if 4 * g1 != (5 - chi(p, 8)) * h1 - h2:
            bad.append(('D', p, 4 * g1, (5 - chi(p, 8)) * h1 - h2))
        # (E)
        if p % 8 == 3:
            n3 += 1
            q = (p - 3) // 8
            ms = [5 * q + 2, 7 * q + 3, q + 1, 3 * q + 2]
            cs = [5, 7, 1, 3]
            for a, m, c in zip((1, 3, 5, 7), ms, cs):
                if 8 * m != a + c * p or not (0 <= m < p):
                    bad.append(('E1', p, a, m, c))
            T = Gamma(p, ms[0]) - Gamma(p, ms[1]) - Gamma(p, ms[2]) + Gamma(p, ms[3])
            if T != 2 * (g3 - g1) or T != h2:
                bad.append(('E2', p, T, 2 * (g3 - g1), h2))
        else:
            n7 += 1
            ms = [a * (p + 1) // 8 for a in (1, 3, 5, 7)]
            for a, m in zip((1, 3, 5, 7), ms):
                if Gamma(p, m) != gamma(p, 8, a):
                    bad.append(('E3', p, a, Gamma(p, m), gamma(p, 8, a)))
            T = Gamma(p, ms[0]) - Gamma(p, ms[1]) - Gamma(p, ms[2]) + Gamma(p, ms[3])
            if T != chi(p, 8) * 2 * (g1 - g3):
                bad.append(('E4', p, T, chi(p, 8) * 2 * (g1 - g3)))
        checks += 1

    print('Проверено простых p ≡ 3 (mod 4), 7 ≤ p < %d: %d (3 mod 8: %d; 7 mod 8: %d)'
          % (PMAX, checks, n3, n7))
    print('(A) S2int = 16p(γ₁−γ₃); (B) 2(γ₁−γ₃) = −h₂; (C) B-связь; (D) спайк обеих ветвей;')
    print('(E) KEY-механика (m_a, c, T = χ_p(8)·2(γ₁−γ₃); 3 mod 8: T = h₂).')
    print('РАСХОЖДЕНИЙ:', len(bad))
    for row in bad[:20]:
        print('  BAD', row)

    print()
    print('ВИТРИНЫ:')
    for p in (83, 151):
        g1, g3 = gamma(p, 8, 1), gamma(p, 8, 3)
        h1, h2 = h_class(-p), h_class(-8 * p)
        s1 = sum(a * chi(p, a) for a in range(p))
        print('  p=%d: S1=%d S2int=%d γ₁=%d γ₃=%d h₁=%d h₂=%d спайк %s; 4γ₁= %d, RHS=%d'
              % (p, s1, S2int(p), g1, g3, h1, h2, 'OK' if 4 * g1 == (5 - chi(p, 8)) * h1 - h2 else 'BAD',
                 4 * g1, (5 - chi(p, 8)) * h1 - h2))
    return 1 if bad else 0


if __name__ == '__main__':
    raise SystemExit(main())
