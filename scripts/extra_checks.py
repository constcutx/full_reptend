"""
Сессия 13-14: дополнительные проверки с контролем времени.
Deadline ~28 c: каждый цикл проверяет время и прерывается, чтобы не
упираться в 60-секундный таймаут инструмента. Частичные результаты печатаются.

A. Родственники q (ord_q(10)=P-1, q≠P) делят D_rev(P)=10^m+1 (или /11),
   т.е. pow(10, m, q) == q-1. Для ВСЕХ P ∈ FR[10] <= 100000 (по файлу периодов).
C. Для d | P-1, d ∤ m (верхние делители): все q с ord_q(10)=d дают 10^m ≡ -1 (q).
B. v2-следствие для баз 2,3,5,7,11: v2(ord_P(b·k²)) == v2(P-1) для P ∈ FR[b].
D. Факторизация D_rev(P) для P ∈ FR[10], P <= 100 (sympy): все q | D_rev имеют
   ord_q(10) | P-1.
E. Статистика родственников: гистограмма числа родственников у P ∈ FR[10].
"""
import gmpy2
import os
import time
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
MB = os.path.join(HERE, "multibase")
START = time.perf_counter()
TIMEOUT = 28.0


def deadline(tag):
    if time.perf_counter() - START > TIMEOUT:
        print(f"   [TIMEOUT] прервано на этапе {tag}")
        raise TimeoutError(tag)


_fac = {}


def factorize(n):
    if n in _fac:
        return _fac[n]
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
    _fac[n] = f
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


def load_groups(b):
    g = defaultdict(list)
    per = {}
    with open(os.path.join(MB, f"periods_b{b}.txt")) as f:
        for line in f:
            p, t = line.split()
            p, t = int(p), int(t)
            per[p] = t
            if t > 0:
                g[t].append(p)
    return per, g


def main():
    try:
        per10, grp10 = load_groups(10)
        FR10 = [p for p, t in per10.items() if p >= 7 and t == p - 1]
        print(f"FR[10] <= 100000: {len(FR10)}")

        # ---- A: родственники делят D_rev ----
        n_rel = n_ok = 0
        for P in FR10:
            deadline("A")
            m = (P - 1) // 2
            for q in grp10[P - 1]:
                if q == P:
                    continue
                n_rel += 1
                if q != 11 and pow(10, m, q) == q - 1:
                    n_ok += 1
        print(f"A. Родственники (ord=P-1) | D_rev(P): {n_ok}/{n_rel}")

        # ---- C: верхние делители ----
        n_c = ok_c = 0
        for P in FR10:
            deadline("C")
            m = (P - 1) // 2
            for d in range(1, P):
                if (P - 1) % d != 0 or m % d == 0:
                    continue
                if d not in grp10:
                    continue
                for q in grp10[d]:
                    n_c += 1
                    if pow(10, m, q) == q - 1:
                        ok_c += 1
        print(f"C. q с ord=d | P-1, d∤m: 10^m ≡ -1 (q): {ok_c}/{n_c}")

        # ---- B: v2-следствие для баз 2,3,5,7,11 ----
        for b in [2, 3, 5, 7, 11]:
            per, grp = load_groups(b)
            FRb = [p for p, t in per.items() if p >= 7 and t == p - 1]
            bad = tot = 0
            for P in FRb:
                deadline(f"B b={b}")
                for k in [2, 3, 5, 7]:
                    t = period(P, b * k * k)
                    if t == 0:
                        continue
                    tot += 1
                    if v2(t) != v2(P - 1):
                        bad += 1
            print(f"B. b={b}: v2(ord_P(b·k²))==v2(P-1): {tot - bad}/{tot}")

        # ---- D: факторизация D_rev для P <= 100 ----
        from sympy import factorint
        for P in [p for p in FR10 if p <= 100]:
            deadline(f"D P={P}")
            m = (P - 1) // 2
            D = 10 ** m + 1
            if m % 2 == 1:
                D //= 11
            fac = factorint(D)
            ok = True
            details = []
            for q in sorted(fac):
                ordq = 0
                for d in range(1, P):
                    if (P - 1) % d == 0 and pow(10, d, q) == 1:
                        ordq = d
                        break
                if ordq == 0 or (P - 1) % ordq != 0:
                    ok = False
                details.append((q, ordq))
            fac_s = '*'.join(f"{q}^{e}" if e > 1 else str(q) for q, e in sorted(fac.items()))
            print(f"D. P={P}: D_rev = {fac_s}  все ord|P-1: {ok}  {details}")

        # ---- E: статистика родственников ----
        print("\nE. Гистограмма числа родственников (q <= 100000, q≠P, ord_q(10)=P-1):")
        hist = defaultdict(int)
        top = []
        for P in FR10:
            n = len(grp10[P - 1]) - 1
            hist[n] += 1
            top.append((n, P))
        print("   " + ", ".join(f"{k}:{hist[k]}" for k in sorted(hist)))
        top.sort(reverse=True)
        print("   Топ-8 P по числу родственников: "
              + ", ".join(f"P={P}({n})" for n, P in top[:8]))

    except TimeoutError as e:
        print(f"\nЗавершено по таймауту ({e}); частичные результаты выше.")
    print(f"Время: {time.perf_counter() - START:.1f} с")


if __name__ == "__main__":
    main()
