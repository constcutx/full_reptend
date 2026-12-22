"""
Multi-base periods (gmpy2): для баз 2..17 и простых P <= LIMIT считаем
периоды ord_P(b), full reptend (k=1), классы k=(P-1)/T (слои PrimeScales),
группы "родственников" (простые с одинаковым периодом T).

Полные данные — в ath/research/multibase/periods_b{b}.txt,
на экран — компактная сводка (таблица по базам, матрица пересечений
full reptend, гистограмма, топ групп).

gmpy2: gcd (период определён только при gcd(b,P)=1), is_prime.
"""
import gmpy2
import math
import os
import sys
import time
from collections import Counter

LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
MAX_BASE = int(sys.argv[2]) if len(sys.argv) > 2 else 17
BASES = list(range(2, MAX_BASE + 1))
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "multibase")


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
    """ord_P(b); 0 если gcd(b,P) > 1 (конечная дробь)."""
    if gmpy2.gcd(P, b) != 1:
        return 0
    phi = P - 1
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, P) == 1:
            order //= q
    return order


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.perf_counter()
    primes = sieve(LIMIT)
    t1 = time.perf_counter()

    results, fr, groups, khist = {}, {}, {}, {}
    for b in BASES:
        per = {}
        frb = set()
        for P in primes:
            t = period(P, b)
            per[P] = t
            if t == P - 1 and P >= 7:          # full reptend (P>=7)
                frb.add(P)
        results[b] = per
        fr[b] = frb
        grp = {}
        for P in primes:                      # группа = ВСЕ простые с периодом T
            t = per[P]
            if t > 0:
                grp.setdefault(t, []).append(P)
        groups[b] = grp
        kh = Counter()
        for P in primes:
            t = per[P]
            if t > 0 and P >= 7:
                kh[(P - 1) // t] += 1
        khist[b] = kh
        with open(f"{OUT_DIR}periods_b{b}.txt", "w") as f:
            for P in primes:
                f.write(f"{P} {per[P]}\n")
    t2 = time.perf_counter()

    # ---------------- сводка ----------------
    print(f"Простых <= {LIMIT}: {len(primes)} | решето {t1 - t0:.3f} с | "
          f"16 баз {t2 - t1:.3f} с | ИТОГО {t2 - t0:.3f} с\n")

    print(f"{'b':>2} {'#FR':>5} {'доля':>7} {'гр.>1':>6} {'макс':>4}  топ-3 периода (размер группы)")
    for b in BASES:
        grp = groups[b]
        fr_periods = {P - 1 for P in fr[b]}
        multi = {t: g for t, g in grp.items() if t in fr_periods and len(g) > 1}
        top = sorted(multi.items(), key=lambda kv: -len(kv[1]))[:3]
        top_s = ", ".join(f"T={t}({len(g)})" for t, g in top)
        print(f"{b:>2} {len(fr[b]):>5} {len(fr[b]) / len(primes):>7.4f} "
              f"{len(multi):>6} {max((len(g) for g in multi.values()), default=0):>4}  {top_s}")

    # ---------------- матрица пересечений FR ----------------
    if len(BASES) <= 17:
        print("\nМатрица пересечений full reptend |FR[b1] ∩ FR[b2]|:")
        print("     " + "".join(f"{b:>5}" for b in BASES))
        for b1 in BASES:
            print(f"{b1:>3}: " + "".join(f"{len(fr[b1] & fr[b2]):>5}" for b2 in BASES))
    else:
        # много баз: полная матрица в файл, на экран только пересечения с base 10
        with open(f"{OUT_DIR}intersections_{len(BASES)}bases.txt", "w") as f:
            f.write("b1\\b2 " + " ".join(map(str, BASES)) + "\n")
            for b1 in BASES:
                f.write(f"{b1} " + " ".join(str(len(fr[b1] & fr[b2])) for b2 in BASES) + "\n")
        print(f"\nМатрица пересечений {len(BASES)}x{len(BASES)} сохранена в "
              f"{OUT_DIR}intersections_{len(BASES)}bases.txt")
        print("Пересечения с base 10 (|FR[b] ∩ FR[10]|):")
        print("   " + ", ".join(f"b={b}:{len(fr[b] & fr[10])}" for b in BASES))

    # ---------------- сколько баз дают FR для каждого P ----------------
    print(f"\nГистограмма: число баз (из {len(BASES)}), в которых P full reptend:")
    cnt = Counter()
    for P in primes:
        if P < 7:
            continue
        n = sum(1 for b in BASES if P in fr[b])
        cnt[n] += 1
    print("   " + ", ".join(f"{k} баз: {cnt[k]}" for k in sorted(cnt)))
    maxb = max(cnt)
    champs = [P for P in primes if P >= 7 and sum(1 for b in BASES if P in fr[b]) == maxb]
    print(f"   P full reptend в максимальном числе баз ({maxb}): {champs[:40]}")

    # ---------------- k-классы для ключевых баз ----------------
    print("\nКлассы k=(P-1)/T для баз 2, 7, 10, 16 (k=1..8):")
    for b in [2, 7, 10, 16]:
        if b not in khist:
            continue
        kh = khist[b]
        print(f"   b={b:>2}: " + ", ".join(f"k{k}={kh[k]}" for k in range(1, 9)))

    # ---------------- сводка в файл ----------------
    with open(f"{OUT_DIR}summary.txt", "w") as f:
        f.write(f"bases={BASES} limit={LIMIT}\n")
        for b in BASES:
            f.write(f"b={b}: FR={len(fr[b])} groups>1={len([g for g in groups[b].values() if len(g) > 1])}\n")
    print(f"\nПолные данные: {OUT_DIR}periods_b*.txt ({len(BASES)} файлов), сводка: {OUT_DIR}summary.txt")


if __name__ == "__main__":
    main()
