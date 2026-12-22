"""
Аномалия b=40/90 и структура чемпиона 149.

V15.1. Для P ∈ FR[10] (base 10 full reptend): ord_P(10·k²) vs ord_P(10).
   Гипотеза A: ord_P(b·k²) = (P-1)/gcd(P-1, j + 2·log_b(k)), j = log_b(b)=1,
   т.е. для b примитивного: ord_P(b·k²) = (P-1)/gcd(P-1, 1 + 2·log_b(k)).
   Следствие: v2(ord_P(b·k²)) = v2(P-1) ВСЕГДА (1+2m нечётный).
   Следствие: доля k с сохранением FR ≈ Π_{q | P-1, q≠2} (1 - 1/q).
V15.2. Для неквадратного множителя (b·k): 1 + log_b(k) может быть чётным,
   v2 теряется, доля ≈ только P ≡ ±1 mod 8 (для k=2: 2 квадрат mod P).
V15.3. P=149: почему full reptend в 53 базах из 100? Сравнение с φ(P-1)
   (число примитивных корней) для всех P < 1000.
V15.4. Связь с PrimeScales: квадратные базы дают только чётные k
   (ord_P(b²) | (P-1)/2) — проверить для всех баз 2..101.
"""
import gmpy2
import math
import time
from collections import Counter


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
    if gmpy2.gcd(P, b) != 1:
        return 0
    phi = P - 1
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, P) == 1:
            order //= q
    return order


def v2(n):
    c = 0
    while n % 2 == 0:
        c += 1
        n //= 2
    return c


def odd_divisors_product(P):
    """Π_{q | P-1, q нечётный} (1 - 1/q)."""
    res = 1.0
    for q in factorize(P - 1):
        if q != 2:
            res *= (1 - 1.0 / q)
    return res


def sieve(n):
    s = bytearray(b'\x01') * (n + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:n + 1:i] = b'\x00' * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if s[i]]


def main():
    LIMIT = 100000
    t0 = time.perf_counter()
    primes = sieve(LIMIT)
    FR10 = [P for P in primes if P >= 7 and period(P, 10) == P - 1]
    print(f"FR[10] <= {LIMIT}: {len(FR10)}")

    # ---------------- V15.1: умножение на квадрат ----------------
    print("\nV15.1. Сохранение FR при b -> b·k² (P ∈ FR[10]):")
    print(f"{'k':>3} {'b':>6} {'FR сохр':>7} {'доля':>7}  {'ожидание Π(1-1/q)':>16}")
    for k in [2, 3, 4, 5, 6, 7, 10, 11]:
        b = 10 * k * k
        ok = sum(1 for P in FR10 if period(P, b) == P - 1)
        exp = sum(odd_divisors_product(P) for P in FR10) / len(FR10)
        print(f"{k:>3} {b:>6} {ok:>7} {ok / len(FR10):>7.3f}  {exp:>16.3f}")

    # ---------------- V15.2: умножение на неквадрат (20 = 10·2) ----------------
    print("\nV15.2. b=20=10·2 (не квадрат): доля P ≡ ±1 mod 8 в FR[10]:")
    pm18 = sum(1 for P in FR10 if P % 8 in (1, 7))
    ok20 = sum(1 for P in FR10 if period(P, 20) == P - 1)
    print(f"   P≡±1 mod 8: {pm18}/{len(FR10)} = {pm18 / len(FR10):.3f}; "
          f"FR(20) сохранено: {ok20}/{len(FR10)} = {ok20 / len(FR10):.3f}")

    # ---------------- V15.3: v2-гипотеза ----------------
    print("\nV15.3. v2(ord_P(10·k²)) == v2(P-1) для ВСЕХ P (не только FR):")
    bad = 0
    total = 0
    for P in primes:
        if P < 7 or P % 2 == 0 or P % 5 == 0:
            continue
        t10 = period(P, 10)
        if t10 == 0:
            continue
        for k in [2, 3, 5, 7]:
            t = period(P, 10 * k * k)
            if t == 0:
                continue
            total += 1
            if v2(t) != v2(P - 1):
                bad += 1
                if bad < 5:
                    print(f"   НАРУШЕНИЕ: P={P}, k={k}, v2(ord)={v2(t)} vs v2(P-1)={v2(P - 1)}")
    print(f"   проверок {total}, нарушений {bad} -> гипотеза "
          f"{'ПОДТВЕРЖДЕНА' if bad == 0 else 'ОПРОВЕРГНУТА'}")

    # ---------------- V15.4: P=149 и φ(P-1) ----------------
    print("\nV15.4. Чемпионы: число баз b ∈ [2,101] с ord_P(b) = P-1")
    print("   (примитивные корни: φ(P-1); ожидание для случайных b < P: φ(P-1)/(P-1))")
    stats = []
    for P in primes:
        if P < 7:
            continue
        nb = sum(1 for b in range(2, 102) if period(P, b) == P - 1)
        phi = P - 1
        for q in factorize(P - 1):
            phi = phi // q * (q - 1)
        stats.append((nb, P, phi))
    stats.sort(reverse=True)
    print("   Топ-10 по числу баз:")
    for nb, P, phi in stats[:10]:
        print(f"     P={P:>4}: {nb:>3} баз из 100 (φ(P-1)={phi}, доля {phi / (P - 1):.3f})")
    # 149
    for nb, P, phi in stats:
        if P == 149:
            print(f"   P=149: {nb} баз, φ(148)={phi} (доля примитивных корней {phi / 148:.3f})")
    # корреляция nb с долей φ(P-1)/(P-1)
    import statistics
    fracs = [phi / (P - 1) for _, P, phi in stats]
    nbs = [nb for nb, _, _ in stats]
    print(f"   Средняя доля φ(P-1)/(P-1): {statistics.mean(fracs):.3f}")

    print(f"\nВремя: {time.perf_counter() - t0:.2f} с")


if __name__ == "__main__":
    main()
