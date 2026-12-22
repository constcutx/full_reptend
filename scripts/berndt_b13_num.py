#!/usr/bin/env python3
"""berndt_b13_num.py — независимая численная сверка кирпича №13 (BERNDT-LEAN-13).

Проверяет (для всех простых p ≡ 3 (mod 4), 7 ≤ p < PMAX; точная арифметика,
числа классов — независимый перебор приведённых примитивных форм):

  (A) ПОЛНЫЙ γ-НАБОР b = 10 (№91): γ_{10,k} = V_k,
      V1 = ((3+χ₂+χ₅−χ₁₀)h₁ − (1+χ₂)h₅)/4,  V2 = ((5−χ₅)h₁ − h₅)/4,
      V3 = ((3+χ₂+χ₅−χ₁₀)h₁ + (1+χ₂)h₅)/4, V4 = ((5−χ₅)h₁ + h₅)/4
      (χ₂ = χ_p(2), χ₅ = χ_p(5), χ₁₀ = χ₂χ₅; h₁ = h(−p), h₅ = h(−5p));
  (B) EB5 1/2: γ_{5,1} = γ_{10,2} = V2, γ_{5,2} = γ_{10,4} = V4 (редукции (B4));
  (C) ТОЧКА EB10 1 (K1): γ_{10,1} = V1 (на 3 mod 8 — БЕЗ ord-гипотез!);
  (D) W-идентичность: Σ_{k<5}(9−2k)δ_k = (10−χ₁₀)h₁ (все ветви),
      и на 3 mod 8 — W = 2γ₁ + 3γ₅;
  (E) (A)-соотношение (7 mod 8): γ₁ − γ₃ = −h₅; (B)-соотношение (обe ветви):
      2(γ₂−γ₄) = −h₅;
  (F) ord-независимость: p = 11 (ord₁₁(10) = 2 — НИ Th.1, НИ Th.2) — формулы держатся;
  (G) витрины p = 43 (3 mod 8; V = (0, −2, 0, 5)) и p = 71 (7 mod 8; V = (5, 6, 9, 8)).

0 расхождений — ожидаемый результат.
"""
import math

PMAX = 2000


def chi(p, a):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def gamma(p, b, k):
    """γ_{b,k} = Σ_{1 ≤ r ≤ kp/b} χ_p(r)."""
    return sum(chi(p, r) for r in range(1, k * p // b + 1))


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


def order_of_10_mod(p):
    """Порядок 10 в (Z/pZ)^*. """
    x = 10 % p
    o = 1
    y = x
    while y != 1:
        y = (y * x) % p
        o += 1
    return o


def main():
    checks = 0
    bad = []
    n3 = n7 = 0
    eleven_ord = None
    for p in range(7, PMAX):
        if p % 4 != 3 or not is_prime(p):
            continue
        c2, c5 = chi(p, 2), chi(p, 5)
        c10 = c2 * c5
        h1 = h_class(-p)
        h5 = h_class(-5 * p)
        g1, g2, g3, g4 = (gamma(p, 10, k) for k in (1, 2, 3, 4))
        V1 = ((3 + c2 + c5 - c10) * h1 - (1 + c2) * h5) // 4
        V2 = ((5 - c5) * h1 - h5) // 4
        V3 = ((3 + c2 + c5 - c10) * h1 + (1 + c2) * h5) // 4
        V4 = ((5 - c5) * h1 + h5) // 4
        # (A) полный набор b = 10
        if (g1, g2, g3, g4) != (V1, V2, V3, V4):
            bad.append(('A', p, (g1, g2, g3, g4), (V1, V2, V3, V4)))
        # (B) EB5 1/2 (редукции (B4))
        if gamma(p, 5, 1) != V2 or gamma(p, 5, 2) != V4:
            bad.append(('B', p, gamma(p, 5, 1), gamma(p, 5, 2), V2, V4))
        # (C) K1 = EB10 1
        if g1 != V1:
            bad.append(('C', p, g1, V1))
        # (D) W-идентичность
        deltas = [g1, g2 - g1, g3 - g2, g4 - g3, gamma(p, 10, 5) - g4]
        W = sum((9 - 2 * k) * deltas[k] for k in range(5))
        if W != (10 - c10) * h1:
            bad.append(('D1', p, W, (10 - c10) * h1))
        if p % 8 == 3:
            n3 += 1
            if W != 2 * g1 + 3 * gamma(p, 10, 5):
                bad.append(('D2', p, W, 2 * g1 + 3 * gamma(p, 10, 5)))
        else:
            n7 += 1
        # (E) соотношения (A)/(B)
        if p % 8 == 7 and g1 - g3 != -h5:
            bad.append(('E1', p, g1 - g3, -h5))
        if 2 * (g2 - g4) != -h5:
            bad.append(('E2', p, 2 * (g2 - g4), -h5))
        if p == 11:
            eleven_ord = (order_of_10_mod(p), (p - 1) // 2, p - 1)
        checks += 1

    print('Проверено простых p ≡ 3 (mod 4), 7 ≤ p < %d: %d (3 mod 8: %d; 7 mod 8: %d)'
          % (PMAX, checks, n3, n7))
    print('(A) γ-набор b=10 = V1..V4; (B) EB5 1/2; (C) EB10 1; (D) W-идентичность;')
    print('(E) γ₁−γ₃ = −h₅ (7 mod 8), 2(γ₂−γ₄) = −h₅ (обе ветви).')
    print('РАСХОЖДЕНИЙ:', len(bad))
    for row in bad[:20]:
        print('  BAD', row)

    print()
    print('ПРИМЕЧАТЕЛЬНОЕ:')
    if eleven_ord is not None:
        o, half, full = eleven_ord
        print('  p=11: ord₁₁(10) = %d; статейные ветви: (p−1)/2 = %d, p−1 = %d → НИ ОДНА;'
              % (o, half, full))
        g = [gamma(11, 10, k) for k in (1, 2, 3, 4)]
        print('        γ-набор b=10 = %s (безусловно новым W-маршрутом).' % (g,))
    print('ВИТРИНЫ (чиcленно):')
    for p in (43, 71):
        c2, c5 = chi(p, 2), chi(p, 5)
        c10 = c2 * c5
        h1, h5 = h_class(-p), h_class(-5 * p)
        V = [((3 + c2 + c5 - c10) * h1 - (1 + c2) * h5) // 4,
             ((5 - c5) * h1 - h5) // 4,
             ((3 + c2 + c5 - c10) * h1 + (1 + c2) * h5) // 4,
             ((5 - c5) * h1 + h5) // 4]
        g = [gamma(p, 10, k) for k in (1, 2, 3, 4)]
        ok = 'OK' if g == V else 'BAD'
        print('  p=%d (%s): h₁=%d h₅=%d; γ=%s; V=%s [%s]'
              % (p, '3 mod 8' if p % 8 == 3 else '7 mod 8', h1, h5, g, V, ok))
    return 1 if bad else 0


if __name__ == '__main__':
    raise SystemExit(main())
