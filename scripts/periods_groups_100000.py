"""
Простые до LIMIT: периоды 1/P в base 10 + ГРУППЫ по периоду.

Цель: найти "родственников" full reptend простых — другие простые q
с тем же периодом T = ord_q(10), что и full reptend P (как 13 для 7:
оба имеют период 6).

Полный результат пишется в файл (чтобы не раздувать контекст чата),
на экран — только сводка + группы с размером > 1 (компактно).
"""

import time

LIMIT = 100000
OUT_FILE = "ath/research/periods_100000.txt"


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


def period_10(P):
    """ord_P(10); 0 для P=2,5 (конечная дробь)."""
    if P == 2 or P == 5:
        return 0
    phi = P - 1
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(10, order // q, P) == 1:
            order //= q
    return order


def main():
    t0 = time.perf_counter()
    primes = sieve(LIMIT)
    t1 = time.perf_counter()

    per = [(p, period_10(p)) for p in primes]
    t2 = time.perf_counter()

    # ---- сохраняем полный результат в файл ----
    with open(OUT_FILE, "w") as f:
        for p, t in per:
            f.write(f"{p} {t}\n")

    # ---- группы по периоду ----
    groups = {}
    for p, t in per:
        groups.setdefault(t, []).append(p)

    full_reptend = [p for p in primes if period_10(p) == p - 1]
    fr_periods = {p - 1 for p in full_reptend}          # периоды full reptend
    multi = {t: g for t, g in groups.items()
             if t in fr_periods and len(g) > 1}          # группы с "родственниками"
    solo = {t: g for t, g in groups.items()
            if t in fr_periods and len(g) == 1}          # full reptend без родственников

    # ---- классы k = (P-1)/T (слои PrimeScales) ----
    from collections import Counter
    khist = Counter()
    for p, t in per:
        if t == 0:
            continue
        khist[(p - 1) // t] += 1

    t3 = time.perf_counter()

    print(f"Простых до {LIMIT}: {len(primes)}")
    print(f"Время: решето {t1 - t0:.3f} с | периоды {t2 - t1:.3f} с | "
          f"группы {t3 - t2:.3f} с | ИТОГО {t3 - t0:.3f} с")
    print(f"Full reptend (k=1): {len(full_reptend)}  "
          f"(ожидание ~{len(primes) * 0.3737:.0f} по константе Артина)")
    print(f"Full reptend периодов: {len(fr_periods)}; "
          f"с родственниками: {len(multi)}; без: {len(solo)}")
    print(f"\nКлассы k=(P-1)/T (слои PrimeScales): {dict(sorted(khist.items()))}")

    print(f"\n=== Группы full reptend периодов с РОДСТВЕННИКАМИ "
          f"(T: [простые с периодом T]) — всего {len(multi)} ===")
    n_printed = 0
    for t in sorted(multi):
        g = multi[t]
        if len(g) <= 12:
            line = f"T={t:<6} ({len(g):>2}): {g}"
        else:
            line = f"T={t:<6} ({len(g):>2}): {g[:6]} ... {g[-2:]}"
        print(line)
        n_printed += 1
        if n_printed >= 400:  # защита от раздувания контекста
            print(f"... и ещё {len(multi) - 400} групп (полный список в {OUT_FILE})")
            break

    print(f"\nПолный список всех {len(primes)} периодов сохранён в {OUT_FILE}")


if __name__ == "__main__":
    main()
