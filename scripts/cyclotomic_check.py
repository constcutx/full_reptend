"""
Проверка гипотезы: группа простых q с периодом ord_q(b) = T совпадает
с простыми делителями кругового многочлена Φ_T(b) (кроме q | T,
для которых ord может быть меньше).

Φ_T(b) = Π_{d|T} (b^d − 1)^{μ(T/d)}   (μ — функция Мёбиуса).

Проверяем на малых T (значения Φ_T(b) факторизуемы через sympy).
"""
import math
import time
from sympy import mobius, divisors, factorint

LIMIT = 100000


def sieve(n):
    s = bytearray(b'\x01') * (n + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:n + 1:i] = b'\x00' * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if s[i]]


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


def period(P, b):
    if math.gcd(P, b) != 1:
        return 0
    phi = P - 1
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, P) == 1:
            order //= q
    return order


def cyclotomic_value(n, b):
    """Φ_n(b) через формулу с μ: num/den, деление точное."""
    num, den = 1, 1
    for d in divisors(n):
        mu = mobius(n // d)
        if mu == 1:
            num *= (b ** d - 1)
        elif mu == -1:
            den *= (b ** d - 1)
    assert num % den == 0, (n, b, num, den)
    return num // den


def main():
    primes = sieve(LIMIT)
    # (base, T): малые периоды full reptend с группами > 1
    checks = [(10, 6), (10, 18), (10, 22), (10, 28), (10, 46),
              (2, 4), (2, 6), (2, 12), (2, 28),
              (8, 52), (6, 60), (11, 22), (3, 78), (17, 36)]

    print(f"Гипотеза: группа(период T в базе b) = простые делители Φ_T(b) (кроме q|T)\n"
          f"Простых <= {LIMIT}: {len(primes)}\n")

    ok_all = True
    for b, T in checks:
        t0 = time.perf_counter()
        # группа: простые <= LIMIT с ord = T
        grp = sorted(q for q in primes if period(q, b) == T)
        # круговой многочлен и его разложение
        val = cyclotomic_value(T, b)
        fac = factorint(val)
        divs = sorted(fac)
        expect = [q for q in divs if T % q != 0]      # q | T исключаем
        gt_limit = [q for q in expect if q > LIMIT]
        grp_limited = [q for q in expect if q <= LIMIT]
        ok = set(grp) == set(grp_limited)
        ok_all = ok_all and ok
        fac_s = '*'.join(f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(fac.items()))
        dt = time.perf_counter() - t0
        status = "OK " if ok else "FAIL"
        print(f"{status} b={b:>2} T={T:>3}: Φ_T(b) = {fac_s}")
        print(f"     группа(ord={T}) = {grp}")
        if expect != grp_limited:
            print(f"     делители > LIMIT: {gt_limit}")
        print(f"     ({dt:.2f} с)")

    print(f"\nИтог: гипотеза {'ПОДТВЕРЖДЕНА' if ok_all else 'НЕ подтверждена'} "
          f"на {len(checks)} проверках")


if __name__ == "__main__":
    main()
