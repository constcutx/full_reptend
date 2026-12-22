"""M4: вычислительное ядро — точная формула совместной плотности Артина c(b1,b2).

Реализует эвристику Хули для ДВУХ баз (GRH-модель):

    δ(b1,b2) = Σ_{m1,m2 squarefree} μ(m1)·μ(m2) / N(m1,m2),
    N(m1,m2) = [Q(ζ_L, b1^{1/m1}, b2^{1/m2}) : Q],  L = lcm(m1,m2).

Степень N вычисляется ТОЧНО по теории Куммера. Для squarefree m1, m2:

    N = φ(L) · Π_{q|L} q^{d_q}

где d_q — размерность F_q-оболочки классов b_i^{1/q} в Q(ζ_L)^*/Q(ζ_L)^{*q}
(d_q ∈ {0,1,2}). Класс b_i нетривиален для q | m_i' (m_i' = m_i/gcd(m_i, h(b_i))):

  * q нечётное: класс всегда порядка q (рациональная q-я степень ⟺ q | h(b_i));
  * q = 2: класс порядка 2 ⟺ √(sf(b0_i)) ∉ Q(ζ_L) ⟺ НЕ (s_i ≡ 1 mod 4 и s_i | L),
    где s_i = squarefree ядро b0_i (b_i = b0_i^{h_i}, h_i максимальный).

Зависимость двух нетривиальных классов (d_q = 1 вместо 2):
  * q нечётное: b1/b2 или b1·b2 — q-я степень в Q*;
  * q = 2: sf(s1·s2) ≡ 1 (mod 4) и sf(s1·s2) | L  (т.е. √(s1·s2) ∈ Q(ζ_L)).

Так как ВСЕ условия локальны по простым q, сумма сводится к ТОЧНОМУ
эйлерову произведению: перебор состояний конечного множества "особых" простых
P* = {2} ∪ {q | h1·h2} ∪ {q | s1·s2}, умноженный на бесконечное произведение
по "родовым" простым  ∏_{q∉P*} [1 − (2q−1)/(q²(q−1))].

Проверки: (1) δ(5) = 20A/19; (2) δ_gen = Π[1−(2q−1)/(q²(q−1))] = 0.147350;
(3) степени поля через sympy (m4_degree_check.py).
"""
from math import gcd, lcm, prod
from itertools import product as iproduct


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def perfect_power_decomp(b):
    """b = b0^h, h максимальный. Возвращает (b0, h)."""
    fac = factorize(b)
    h = 0
    for e in fac.values():
        h = e if h == 0 else gcd(h, e)
    if h == 0:
        return b, 1
    b0 = 1
    for p, e in fac.items():
        b0 *= p ** (e // h)
    return b0, h


def squarefree_kernel(n):
    """Ядро n без квадратов (n > 0)."""
    return prod(p for p, e in factorize(n).items() if e % 2 == 1)


def primes_up_to(n):
    """Решето Эратосфена."""
    sieve = bytearray(b'\x01') * (n + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = b'\x00' * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if sieve[i]]


# ---------------------------------------------------------------------------
#  Точная степень N(m1, m2)
# ---------------------------------------------------------------------------
class BaseInfo:
    __slots__ = ('b', 'b0', 'h', 's')

    def __init__(self, b):
        self.b = b
        self.b0, self.h = perfect_power_decomp(b)
        self.s = squarefree_kernel(self.b0)

    def mprime(self, m):
        return m // gcd(m, self.h)


def _is_square_in_cyc(s, L):
    """√s ∈ Q(ζ_L) для squarefree L (s — squarefree > 0)."""
    if s == 1:
        return True
    return s % 4 == 1 and L % s == 0


def is_qth_power_ratio(b1, b2, q):
    """b1/b2 ∈ Q^{*q} (только для НЕЧЁТНОГО q)."""
    assert q % 2 == 1
    f1, f2 = factorize(b1), factorize(b2)
    for p in set(f1) | set(f2):
        if (f1.get(p, 0) - f2.get(p, 0)) % q:
            return False
    return True


def classes_proportional_q(b1, b2, q):
    """Линейная зависимость классов b1, b2 в Q*/Q^{*q} (нечётное q).

    Классы пропорциональны над F_q ⟺ rank{(v_p(b1), v_p(b2))_p} ≤ 1.
    Используется для d_q = 1 (вместо 2) в степени Куммера.
    """
    f1, f2 = factorize(b1), factorize(b2)
    ps = sorted(set(f1) | set(f2))
    v1 = [f1.get(p, 0) % q for p in ps]
    v2 = [f2.get(p, 0) % q for p in ps]
    nz = [j for j, x in enumerate(v1) if x != 0]
    if not nz:
        return True  # v1 = 0 (тривиальный класс)
    if all(x == 0 for x in v2):
        return True  # v2 = 0
    j0 = nz[0]
    lam = v2[j0] * pow(v1[j0], -1, q) % q
    return all(v2[j] == lam * v1[j] % q for j in range(len(ps)))

def kummer_degree(m1, m2, i1, i2):
    """[Q(ζ_L, b1^{1/m1}, b2^{1/m2}) : Q(ζ_L)] = Π_{q|L} q^{d_q}. L squarefree."""
    L = lcm(m1, m2)
    m1p = i1.mprime(m1)
    m2p = i2.mprime(m2)
    # простые q | L: q | m1p или q | m2p (L = lcm, но с учётом m' исключений:
    # q | L всегда ⟹ q | m1 или q | m2; берём те q, что реально входят в радикалы)
    qs = set()
    for m, mp in ((m1, m1p), (m2, m2p)):
        for q, _ in factorize(m).items():
            if mp % q == 0:
                qs.add(q)
    total = 1
    for q in sorted(qs):
        in1 = (m1p % q == 0)
        in2 = (m2p % q == 0)
        if q == 2:
            c1 = 2 if (in1 and not _is_square_in_cyc(i1.s, L)) else 0
            c2 = 2 if (in2 and not _is_square_in_cyc(i2.s, L)) else 0
            if c1 and c2:
                # зависимость ⟺ √(s1·s2) ∈ Q(ζ_L)
                sfp = squarefree_kernel(i1.s * i2.s)
                dep = _is_square_in_cyc(sfp, L)
                d = 1 if dep else 2
            elif c1 or c2:
                d = 1
            else:
                d = 0
        else:
            c1 = q if in1 else 0
            c2 = q if in2 else 0
            if c1 and c2:
                dep = classes_proportional_q(i1.b, i2.b, q)
                d = 1 if dep else 2
            elif c1 or c2:
                d = 1
            else:
                d = 0
        total *= q ** d
    return total


def field_degree(m1, m2, i1, i2):
    """N(m1,m2) = φ(L) · kummer_degree."""
    from sympy import totient
    L = lcm(m1, m2)
    return totient(L) * kummer_degree(m1, m2, i1, i2)


# ---------------------------------------------------------------------------
#  Точное эйлерово произведение
# ---------------------------------------------------------------------------
def joint_density(b1, b2, P_MAX=3_000_000, generic=None):
    """Точное значение δ(b1,b2) = Σ μμ/N через локальное разложение по простым.

    P_MAX — верхняя граница решета для бесконечного "родового" произведения
    (хвост ~ 1/(P_MAX·log P_MAX) ≈ 1e-8 при 3e6).
    """
    i1 = BaseInfo(b1)
    i2 = BaseInfo(b2)

    pstar = set([2])
    for h in (i1.h, i2.h):
        pstar |= set(factorize(h).keys())
    pstar |= set(factorize(i1.s).keys())
    pstar |= set(factorize(i2.s).keys())
    pstar = sorted(pstar)

    all_primes = primes_up_to(P_MAX)
    generic_primes = [q for q in all_primes if q not in pstar]

    # родовое произведение
    g = 1.0
    for q in generic_primes:
        g *= 1.0 - (2 * q - 1) / (q * q * (q - 1))

    # перебор состояний особых простых: U (в gcd), A (только m1), B (только m2), N (нет)
    total = 0.0
    for states in iproduct('UABN', repeat=len(pstar)):
        m1_parts = [q for q, st in zip(pstar, states) if st in 'UA']
        m2_parts = [q for q, st in zip(pstar, states) if st in 'UB']
        m1 = prod(m1_parts) if m1_parts else 1
        m2 = prod(m2_parts) if m2_parts else 1
        L = lcm(m1, m2)
        kd = kummer_degree(m1, m2, i1, i2)
        phiL = 1
        for q in pstar:
            if L % q == 0:
                phiL *= (q - 1)
        # знак: μ(m1)μ(m2) = (-1)^{#A}·(-1)^{#B}  (U даёт +)
        sign = (-1) ** (states.count('A') + states.count('B'))
        # вклад = sign / N,  N = φ(L)·kd
        term = sign / (phiL * kd)
        total += term * g
    return total


def artin_constant():
    """A = Π_q (1 − 1/(q(q−1)))."""
    a = 1.0
    for q in primes_up_to(3_000_000):
        a *= 1.0 - 1.0 / (q * (q - 1))
    return a


def generic_joint_constant():
    """Π_q [1 − (2q−1)/(q²(q−1))] (S76)."""
    p = 1.0
    for q in primes_up_to(3_000_000):
        p *= 1.0 - (2 * q - 1) / (q * q * (q - 1))
    return p


if __name__ == "__main__":
    A = artin_constant()
    print(f"Константа Артина A = {A:.12f}")
    print(f"Родовая совместная (S76) = {generic_joint_constant():.8f} "
          f"(заявлено 0.147350)")

    # самопроверка: δ(5) должна быть 20A/19 = 0.3936376...
    d5 = joint_density(5, 1)
    print(f"δ(5) = {d5:.8f}   ожидание 20A/19 = {20 * A / 19:.8f}")
    print(f"δ(2) = {joint_density(2, 1):.8f}   ожидание A = {A:.8f}")
    print(f"δ(8) = {joint_density(8, 1):.8f}   ожидание 3A/5 = {3 * A / 5:.8f}")
    print(f"δ(12) = {joint_density(12, 1):.8f}   ожидание A = {A:.8f}")

    # ключевые пары
    for b1, b2 in [(2, 3), (2, 10), (3, 12), (2, 8), (5, 2), (5, 3), (5, 10),
                   (5, 13), (3, 6), (6, 12), (7, 14), (13, 17), (2, 6), (10, 14)]:
        d = joint_density(b1, b2)
        print(f"δ({b1:>2},{b2:>2}) = {d:.8f}")
