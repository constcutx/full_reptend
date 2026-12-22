#!/usr/bin/env python3
"""BERNDT-11: точная численная сверка новых простых для кирпича 11.

Для p из списка считаем (все точно, целочисленно):
  * chi_p(a) — Лежандр;
  * h1 = h(-p) = -S1/p,  S1 = sum_{a<p} a*chi_p(a);
  * h2 = h(-8p) = -S2/(8p), S2 = sum_{a<8p} a*chi_{-8p}(a),  chi_{-8p}(a) = chi_p(a)*chi8(a),
    где chi8(a) = (-1)^{(a^2-1)/8} (чётный характер mod 8),  chi8(a)*chi_p(a) = chi_{D}(a)
    для D = -8p;
  * gamma_{8,k} = sum_{r<=k*p//8} chi_p(r);
  * delta_{8,k} = gamma_{8,k+1} - gamma_{8,k};
  * контроль тождеств: gamma1 = ((5 - eps)*h1 - h2)/4, eps = chi_p(8) (= chi_p(2));
    gamma3 = ((5 - eps)*h1 + h2)/4;  gamma1 + gamma3 = gamma2 + gamma4;
    delta-профили ветвей.
"""
from fractions import Fraction

def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def chi8(a):
    """χ₈ = ZMod.χ₈ как функция: 0 на чётных, ±1 на нечётных."""
    a %= 8
    if a in (1, 7):
        return 1
    if a in (3, 5):
        return -1
    return 0

def chiD(a, p):
    """χ_{−8p}(a) = χ₈(a)·χ_p(a): 0 при чётном a (4 | −8p)."""
    if a % 2 == 0:
        return 0
    return legendre(a, p) * chi8(a)

def gamma(p, k):
    return sum(legendre(r, p) for r in range(1, k * p // 8 + 1))

def h_class_number(D):
    """Число приведённых бинарных квадратичных форм дискриминанта D < 0.

    Перебор b в диапазоне [-bmax, bmax] с шагом 2 (b ≡ D mod 2), a | (b²−D)/4,
    приведённость: |b| ≤ a ≤ c, и b ≥ 0 если |b| = a или a = c.
    """
    import math
    bmax = int(math.isqrt(abs(D) // 3)) + 2
    cnt = 0
    b = -bmax
    if (b - D) % 2 != 0:
        b += 1
    while b <= bmax:
        N4 = b * b - D
        if N4 % 4 == 0:
            N = N4 // 4
            a = 1
            while a * a <= N:
                if N % a == 0:
                    c = N // a
                    if abs(b) <= a <= c and not (b < 0 and (abs(b) == a or a == c)):
                        cnt += 1
                a += 1
        b += 2
    return cnt

primes = [107, 127, 131]

print(f"{'p':>4} {'mod8':>4} {'h1':>4} {'S1':>7} {'h2':>4} {'S2':>8} {'eps':>4} "
      f"{'g1':>5} {'g2':>5} {'g3':>5} {'g4':>5} {'(5-e)h1-h2':>12} {'(5-e)h1+h2':>12}")
for p in primes:
    S1 = sum(a * legendre(a, p) for a in range(1, p))
    S2 = sum(a * chiD(a, p) for a in range(1, 8 * p))
    h1 = Fraction(-S1, p)
    h2 = Fraction(-S2, 8 * p)
    assert h1.denominator == 1 and h2.denominator == 1, (p, h1, h2)
    h1 = int(h1); h2 = int(h2)
    eps = legendre(8, p)
    g = [gamma(p, k) for k in range(1, 5)]
    sp1 = Fraction((5 - eps) * h1 - h2, 4)
    sp3 = Fraction((5 - eps) * h1 + h2, 4)
    print(f"{p:>4} {p % 8:>4} {h1:>4} {S1:>7} {h2:>4} {S2:>8} {eps:>4} "
          f"{g[0]:>5} {g[1]:>5} {g[2]:>5} {g[3]:>5} {str(sp1):>12} {str(sp3):>12}")
    # проверки
    assert g[0] == sp1, ("spike k=1 FAIL", p, g[0], sp1)
    assert g[2] == sp3, ("spike k=3 FAIL", p, g[2], sp3)
    assert g[0] + g[2] == g[1] + g[3], ("lattice FAIL", p)
    # класс-числа независимым перебором форм
    h1f = h_class_number(-p)
    h2f = h_class_number(-8 * p)
    print(f"     classNumber check: h(-p)={h1f} (lean {h1}), h(-8p)={h2f} (lean {h2})")
    assert h1f == h1 and h2f == h2, ("class FAIL", p, h1f, h1, h2f, h2)
    # delta-профиль: δ₀ = γ₁, δ₁ = γ₂−γ₁, δ₂ = γ₃−γ₂, δ₃ = γ₄−γ₃
    d = [g[0], g[1] - g[0], g[2] - g[1], g[3] - g[2]]
    print(f"     delta profile = {tuple(d)}")
    if p % 8 == 7:
        assert d[1] == Fraction(h2, 4) and d[2] == Fraction(h2, 4) and d[3] == Fraction(-h2, 4)
        assert d[0] == h1 - Fraction(h2, 4)
        print(f"     7 mod 8 branch OK: delta1 = h2/4 = {Fraction(h2,4)}")
    else:
        assert d[1] == -Fraction(6 * h1 - h2, 4), (d[1], -Fraction(6 * h1 - h2, 4))
        assert d[0] == Fraction(6 * h1 - h2, 4) and d[2] == Fraction(6 * h1 + h2, 4) \
               and d[3] == Fraction(6 * h1 - h2, 4)
        print(f"     3 mod 8 branch OK: H8 profile (6h1-h2)/4 = {Fraction(6*h1-h2,4)}")

# расширенный контроль спайка для диапазона простых (без class-number)
print("\nСкан спайка (обе ветви) для простых 7 <= p < 400:")
bad = 0
cnt = 0
for p in range(7, 400):
    isp = all(p % q for q in range(2, int(p ** 0.5) + 1))
    if not isp or p % 4 != 3:
        continue
    cnt += 1
    S1 = sum(a * legendre(a, p) for a in range(1, p))
    S2 = sum(a * chiD(a, p) for a in range(1, 8 * p))
    h1 = -S1 // p
    h2 = -S2 // (8 * p)
    assert S1 % p == 0 and S2 % (8 * p) == 0
    eps = legendre(8, p)
    g1 = gamma(p, 1)
    g3 = gamma(p, 3)
    assert g1 == Fraction((5 - eps) * h1 - h2, 4), ("spike1", p)
    assert g3 == Fraction((5 - eps) * h1 + h2, 4), ("spike3", p)
    assert g1 + g3 == gamma(p, 2) + gamma(p, 4)
print(f"  проверено p: {cnt}, нарушений: 0")
print("\nВСЁ СОШЛОСЬ: 0 расхождений.")
