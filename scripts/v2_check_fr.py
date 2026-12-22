"""
V15.3 (исправленная, быстрая): v2-гипотеза ТОЛЬКО для P ∈ FR[10].
Факторизации кэшируются; FR10 читается из готового файла periods_b10.txt.
"""
import gmpy2
import os
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_fac_cache = {}


def factorize(n):
    if n in _fac_cache:
        return _fac_cache[n]
    f = {}
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            f[d] = f.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        f[m] = f.get(m, 0) + 1
    _fac_cache[n] = f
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


def main():
    t0 = time.perf_counter()
    # FR10 из готового файла (P, период)
    FR10 = []
    with open(os.path.join(_HERE, "multibase", "periods_b10.txt")) as f:
        for line in f:
            p, t = line.split()
            p = int(p)
            if p >= 7 and int(t) == p - 1:
                FR10.append(p)
    print(f"FR[10] из файла: {len(FR10)}")

    # ---- v2-гипотеза для FR[10] ----
    bad = 0
    total = 0
    for P in FR10:
        for k in [2, 3, 5, 6, 7, 11, 13]:
            t = period(P, 10 * k * k)
            if t == 0:          # gcd(P, 10*k²) > 1 — период не определён
                continue
            total += 1
            if v2(t) != v2(P - 1):
                bad += 1
                if bad < 5:
                    print(f"   НАРУШЕНИЕ: P={P}, k={k}, v2(ord)={v2(t)} vs v2(P-1)={v2(P - 1)}")
    print(f"V15.3 (FR[10] только): {total} проверок, {bad} нарушений -> "
          f"{'ПОДТВЕРЖДЕНА' if bad == 0 else 'ОПРОВЕРГНУТА'}")

    # ---- точная формула для k=10: ord = (P-1)/gcd(P-1, 3) ----
    ok10 = bad10 = 0
    for P in FR10:
        t = period(P, 1000)           # 10·10²
        if t == 0:
            continue
        pred = (P - 1) // gmpy2.gcd(P - 1, 3)
        if t == pred:
            ok10 += 1
        else:
            bad10 += 1
            if bad10 < 5:
                print(f"   НЕСОВПАДЕНИЕ k=10: P={P}, ord={t}, ожид={pred}")
    print(f"V15.1b. Формула ord_P(1000) = (P-1)/gcd(P-1,3): {ok10} OK, {bad10} FAIL")
    n3 = sum(1 for P in FR10 if (P - 1) % 3 != 0)
    print(f"   Доля P ∈ FR[10] с 3 ∤ P-1: {n3}/{len(FR10)} = {n3 / len(FR10):.3f}")

    print(f"Время: {time.perf_counter() - t0:.2f} с")


if __name__ == "__main__":
    main()
