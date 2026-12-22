"""
Простые числа до LIMIT и период 1/P в десятичной системе счисления.

Период = ord_P(10) (мультипликативный порядок 10 по модулю P).
Для P=2 и P=5 дробь конечная (период 0). Компактный вывод + замер времени.
"""

import time

LIMIT = 1000  # простые до этого числа


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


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


def period_10(P):
    """Период 1/P в base 10: ord_P(10); 0 если дробь конечная (P = 2 или 5)."""
    if P == 2 or P == 5:
        return 0
    if P % 2 == 0 or P % 5 == 0:
        return 0
    phi = P - 1
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(10, order // q, P) == 1:
            order //= q
    return order


def main():
    t0 = time.perf_counter()

    primes = [p for p in range(2, LIMIT + 1) if is_prime(p)]
    t1 = time.perf_counter()

    periods = [(p, period_10(p)) for p in primes]
    t2 = time.perf_counter()

    print(f"Простых чисел до {LIMIT}: {len(primes)}")
    print(f"Время: поиск простых {t1 - t0:.4f} с | периоды {t2 - t1:.4f} с | "
          f"ИТОГО {t2 - t0:.4f} с\n")

    for p, per in periods:
        print(f"{p:>4}: {per}")


if __name__ == "__main__":
    main()
