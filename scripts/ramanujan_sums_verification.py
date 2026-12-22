#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RAM-Q-VERIFY — независимая верификация сумм Рамануджана c_q(n) в связке
«DR22 / T44 / 14q / §3[2b]» (задача RAM-Q-VERIFY, 2026-09-13).

Скрипт написан С НУЛЯ (не импортирует код проекта) и перепроверяет:
  K1  Клюйвер: c_q(n) = Σ_{d|gcd(q,n)} d·μ(q/d)  vs прямая сумма Σ_{(k,q)=1} e^{2πikn/q}
      для всех q ≤ 64, n = 0..64                                   (точная арифметика / ℂ)
  K2  фон Штернек: c_q(n) = μ(q/g)·φ(q)/φ(q/g), g = gcd(q,n) — равенство с K1 (целые)
  K3  базовые: c_q(1)=μ(q); c_q(q)=φ(q); целочисленность; c_q(n+q)=c_q(n);
      c_q(−n)=c_q(n); c_q(n)=c_q(gcd(n,q)); |c_q(n)|≤φ(q); |c_q(n)|≤n
  K4  мультипликативность c_{qm}(n) = c_q(n)·c_m(n) при (q,m)=1
  K5  нулевой критерий: c_q(n) ≠ 0 ⟺ q/gcd(q,n) бесквадратно
  K6  Σ_{n=1}^{q} c_q(n) = 0 (q>1); Σ_{n=0}^{q−1} c_q(n) = 0 (q>1); Σ_{n=1}^{q} c_q(n)² = q·φ(q)
  K7  классическая δ-сумма: Σ_{q|N} c_q(n) = N·[N|n]
  K8  ортогональность Тота: Σ_{k=1..m} c_{m1}(k)c_{m2}(k) = m·φ(m1)·[m1=m2], m=lcm(m1,m2)
  K9  таблица c_q(n), q,n ≤ 16
  T44 полный рептенд: Σ_{i=0}^{p−2} e(n·b^i/p) = c_p(n); следствие |S|² ∈ {1,(p−1)²}
  DR22 q=9: DFT индикатора единиц = c_9; Σ_t c_9(t) = 0
  G2B граф Кэли на (ℤ/q,+) по U=(ℤ/q)^×: собственные значения = c_q(n);
      проверка нарушения границы Рамануджана для q ≤ 300 (как в ram_graphs_check.py)
  14q след: Tr(|S_b(a)|²) = Σ_u N_{b,a}(u)·c_T(u) для p = 7, 11 (точные счётчики N)

Вывод: на печать + файл ramanujan_sums_verification_results.txt рядом со скриптом.
"""

import cmath
import math
import os
from math import gcd

# ----------------------------------------------------------------------------
# элементарная теория чисел
# ----------------------------------------------------------------------------

NMAX = 600


def sieve_mu_phi(n):
    """Решето: μ (Мёбиус) и φ (Эйлер) до n включительно."""
    mu = [1] * (n + 1)
    phi = [0] * (n + 1)
    phi[1] = 1
    primes = []
    comp = [False] * (n + 1)
    for i in range(2, n + 1):
        if not comp[i]:
            primes.append(i)
            mu[i] = -1
            phi[i] = i - 1
        for p in primes:
            ip = i * p
            if ip > n:
                break
            comp[ip] = True
            if i % p == 0:
                mu[ip] = 0
                phi[ip] = phi[i] * p
                break
            else:
                mu[ip] = -mu[i]
                phi[ip] = phi[i] * (p - 1)
    return mu, phi


MU, PHI = sieve_mu_phi(NMAX)


def divisors(n):
    ds = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            ds.append(d)
            if d != n // d:
                ds.append(n // d)
        d += 1
    return ds


def is_squarefree(n):
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


def kluyver(q, n):
    """c_q(n) = Σ_{d | gcd(q,n)} d·μ(q/d) — формула Клюйвера (точное целое)."""
    g = gcd(q, n)
    return sum(d * MU[q // d] for d in divisors(g))


def sterneck(q, n):
    """c_q(n) = μ(q/g)·φ(q)/φ(q/g), g = gcd(q,n) — формула фон Штернека (точное целое)."""
    g = gcd(q, n)
    return MU[q // g] * (PHI[q] // PHI[q // g])


def c_direct(q, n):
    """Прямая комплексная сумма Σ_{1≤k≤q, (k,q)=1} e^{2πi k n / q}."""
    w = cmath.exp(2j * math.pi / q)
    s = 0j
    for k in range(1, q + 1):
        if gcd(k, q) == 1:
            s += w ** ((k * n) % q)
    return s


def ord_mod(b, p):
    r, t = 1, 0
    while True:
        t += 1
        r = (r * b) % p
        if r == 1:
            return t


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


def lcm(a, b):
    return a // gcd(a, b) * b


# ----------------------------------------------------------------------------
# журнал проверок
# ----------------------------------------------------------------------------

LOG = []
SUMMARY = []  # (id, имя, ok, краткий результат)


def out(s=""):
    LOG.append(s)
    print(s)


def check(cid, name, ok, detail):
    SUMMARY.append((cid, name, bool(ok), detail))
    out(f"[{cid}] {'PASS' if ok else 'FAIL'}  {name} — {detail}")


# ----------------------------------------------------------------------------
# K1. Клюйвер vs прямая комплексная сумма
# ----------------------------------------------------------------------------

def run_k1():
    out("=" * 78)
    out("K1. Клюйвер c_q(n)=Σ_{d|gcd(q,n)} d·μ(q/d)  vs  прямая сумма Σ_{(k,q)=1} e^{2πikn/q}")
    out("    (все q ≤ 64, n = 0..64; порог 1e-9; точное обнуление Im)")
    out("=" * 78)
    maxdev = 0.0
    maxim = 0.0
    maxround = 0.0
    npairs = 0
    bad = 0
    for q in range(1, 65):
        for n in range(0, 65):
            npairs += 1
            v = c_direct(q, n)
            c = kluyver(q, n)
            dev = abs(v - c)
            maxdev = max(maxdev, dev)
            maxim = max(maxim, abs(v.imag))
            maxround = max(maxround, abs(v.real - round(v.real)))
            if dev > 1e-9:
                bad += 1
    check("K1a", "совпадение (q ≤ 64, n ≤ 64)",
          bad == 0, f"пар {npairs}, расхождений {bad}, max|Δ| = {maxdev:.3e}")
    check("K1b", "целочисленность c_q(n) (мнимая часть ~0, Re ≈ round)",
          maxim < 1e-9 and maxround < 1e-9,
          f"max|Im| = {maxim:.3e}, max|Re−round| = {maxround:.3e}")


# ----------------------------------------------------------------------------
# K2. фон Штернек == Клюйвер
# ----------------------------------------------------------------------------

def run_k2():
    out("-" * 78)
    out("K2. фон Штернек c_q(n) = μ(q/g)·φ(q)/φ(q/g), g=gcd(q,n) — точное равенство K1")
    bad = 0
    npairs = 0
    for q in range(1, 129):
        for n in range(0, 129):
            npairs += 1
            if kluyver(q, n) != sterneck(q, n):
                bad += 1
    check("K2", "фон Штернек (q,n ≤ 128, целые)",
          bad == 0, f"пар {npairs}, расхождений {bad}")


# ----------------------------------------------------------------------------
# K3. базовые свойства
# ----------------------------------------------------------------------------

def run_k3():
    out("-" * 78)
    out("K3. Базовые свойства")

    # c_q(1) = μ(q)
    bad = sum(1 for q in range(1, 129) if kluyver(q, 1) != MU[q])
    check("K3a", "c_q(1) = μ(q), q ≤ 128", bad == 0, f"нарушений {bad}")

    # c_q(q) = φ(q)
    bad = sum(1 for q in range(1, 129) if kluyver(q, q) != PHI[q])
    check("K3b", "c_q(q) = φ(q), q ≤ 128", bad == 0, f"нарушений {bad}")

    # периодичность c_q(n+q) = c_q(n)
    bad = sum(1 for q in range(1, 33) for n in range(0, 65)
              if kluyver(q, n + q) != kluyver(q, n))
    check("K3c", "c_q(n+q) = c_q(n), q ≤ 32, n ≤ 64", bad == 0, f"нарушений {bad}")

    # чётность c_q(−n) = c_q(n)
    bad = sum(1 for q in range(1, 65) for n in range(0, 65)
              if kluyver(q, -n) != kluyver(q, n))
    check("K3d", "c_q(−n) = c_q(n), q ≤ 64, n ≤ 64", bad == 0, f"нарушений {bad}")

    # КЛЮЧЕВАЯ (по заданию): c_q(n) = c_q(gcd(n,q))
    bad = 0
    npairs = 0
    maxdiff_examples = []
    for q in range(1, 65):
        for n in range(0, 201):
            npairs += 1
            if kluyver(q, n) != kluyver(q, gcd(n, q)):
                bad += 1
                if len(maxdiff_examples) < 5:
                    maxdiff_examples.append((q, n))
    check("K3e", "c_q(n) = c_q(gcd(n,q)), q ≤ 64, n ≤ 200",
          bad == 0, f"пар {npairs}, нарушений {bad}" + (f", примеры {maxdiff_examples}" if bad else ""))

    # |c_q(n)| ≤ φ(q)
    bad = sum(1 for q in range(1, 129) for n in range(0, 129)
              if abs(kluyver(q, n)) > PHI[q])
    check("K3f", "|c_q(n)| ≤ φ(q), q,n ≤ 128", bad == 0, f"нарушений {bad}")

    # |c_q(n)| ≤ n при фиксированном n
    bad = sum(1 for n in range(1, 65) for q in range(1, 301)
              if abs(kluyver(q, n)) > n)
    check("K3g", "|c_q(n)| ≤ n, n ≤ 64, q ≤ 300", bad == 0, f"нарушений {bad}")


# ----------------------------------------------------------------------------
# K4. мультипликативность
# ----------------------------------------------------------------------------

def run_k4():
    out("-" * 78)
    out("K4. Мультипликативность по q: c_{qm}(n) = c_q(n)·c_m(n) при (q,m)=1")
    bad = 0
    npairs = 0
    nchecks = 0
    for q in range(1, 129):
        for m in range(1, 129):
            if q * m > 256 or gcd(q, m) != 1:
                continue
            npairs += 1
            for n in range(0, 257):
                nchecks += 1
                if kluyver(q * m, n) != kluyver(q, n) * kluyver(m, n):
                    bad += 1
    check("K4", "мультипликативность (qm ≤ 256, n ≤ 256)",
          bad == 0, f"пар (q,m) {npairs}, проверок {nchecks}, нарушений {bad}")


# ----------------------------------------------------------------------------
# K5. нулевой критерий
# ----------------------------------------------------------------------------

def run_k5():
    out("-" * 78)
    out("K5. Нулевой критерий: c_q(n) ≠ 0 ⟺ q/gcd(q,n) бесквадратно")
    bad = 0
    nonzero = 0
    npairs = 0
    for q in range(1, 129):
        for n in range(0, 129):
            npairs += 1
            g = gcd(q, n)
            crit = is_squarefree(q // g)
            val = kluyver(q, n)
            if val != 0:
                nonzero += 1
            if (val != 0) != crit:
                bad += 1
    check("K5", "критерий (q ≤ 128, n ≤ 128)",
          bad == 0, f"пар {npairs}, ненулевых {nonzero}, нарушений {bad}")


# ----------------------------------------------------------------------------
# K6. суммы по n
# ----------------------------------------------------------------------------

def run_k6():
    out("-" * 78)
    out("K6. Суммы по n: Σ_{n=1}^{q} c_q(n) = 0 (q>1); Σ_{n=0}^{q−1} c_q(n) = 0 (q>1); "
        "Σ c_q(n)² = q·φ(q)")
    bad1 = sum(1 for q in range(2, 201) if sum(kluyver(q, n) for n in range(1, q + 1)) != 0)
    check("K6a", "Σ_{n=1}^{q} c_q(n) = 0, 2 ≤ q ≤ 200", bad1 == 0, f"нарушений {bad1}")

    bad2 = sum(1 for q in range(2, 201) if sum(kluyver(q, n) for n in range(0, q)) != 0)
    check("K6b", "Σ_{n=0}^{q−1} c_q(n) = 0, 2 ≤ q ≤ 200", bad2 == 0, f"нарушений {bad2}")

    # q = 1 отдельно: Σ_{n=1}^{1} c_1(n) = 1
    check("K6c", "q = 1: c_1(1) = 1 (сумма 1, а не 0)", kluyver(1, 1) == 1,
          f"c_1(1) = {kluyver(1, 1)}")

    bad3 = sum(1 for q in range(1, 201) if sum(kluyver(q, n) ** 2 for n in range(1, q + 1)) != q * PHI[q])
    check("K6d", "Σ_{n=1}^{q} c_q(n)² = q·φ(q), q ≤ 200", bad3 == 0, f"нарушений {bad3}")


# ----------------------------------------------------------------------------
# K7. классическая δ-сумма
# ----------------------------------------------------------------------------

def run_k7():
    out("-" * 78)
    out("K7. Σ_{q|N} c_q(n) = N·[N|n] (конечная δ-функция; эквивалент (1/N)Σ = [N|n])")
    bad = 0
    npairs = 0
    for N in range(1, 65):
        for n in range(0, 65):
            npairs += 1
            s = sum(kluyver(q, n) for q in divisors(N))
            exp = N if n % N == 0 else 0
            if s != exp:
                bad += 1
    check("K7", "δ-сумма (N ≤ 64, n ≤ 64)", bad == 0, f"пар {npairs}, нарушений {bad}")


# ----------------------------------------------------------------------------
# K8. ортогональность (Тот)
# ----------------------------------------------------------------------------

def run_k8():
    out("-" * 78)
    out("K8. Ортогональность Тота: Σ_{k=1}^{m} c_{m1}(k)c_{m2}(k) = m·φ(m1)·[m1=m2], m=lcm")
    bad = 0
    npairs = 0
    for m1 in range(1, 25):
        for m2 in range(1, 25):
            npairs += 1
            m = lcm(m1, m2)
            s = sum(kluyver(m1, k) * kluyver(m2, k) for k in range(1, m + 1))
            exp = m * PHI[m1] if m1 == m2 else 0
            if s != exp:
                bad += 1
    check("K8", "ортогональность (m1,m2 ≤ 24)", bad == 0, f"пар {npairs}, нарушений {bad}")


# ----------------------------------------------------------------------------
# K9. таблица q,n ≤ 16
# ----------------------------------------------------------------------------

def run_k9():
    out("-" * 78)
    out("K9. Таблица c_q(n), q,n = 1..16 (Клюйвер, точные целые):")
    header = " q\\n " + "".join(f"{n:>5}" for n in range(1, 17))
    out("    " + header)
    rows = []
    for q in range(1, 17):
        row = "".join(f"{kluyver(q, n):>5}" for n in range(1, 17))
        rows.append(row)
        out(f"    {q:>3} {row}")
    check("K9", "таблица напечатана", True, "16×16")


# ----------------------------------------------------------------------------
# T44. полный рептенд: сумма по остаткам периода = c_p(n)
# ----------------------------------------------------------------------------

def run_t44():
    out("-" * 78)
    out("T44. Полный рептенд (p,b), p ≤ 100, ВСЕ первообразные базы: "
        "Σ_{i=0}^{p−2} e(n·b^i/p) = c_p(n); |S|² ∈ {1,(p−1)²}")
    npairs = 0
    maxdev = 0.0
    bad = 0
    bad_sq = 0
    pairs_sample = []
    for p in range(3, 101):
        if not is_prime(p):
            continue
        for b in range(2, p):
            if ord_mod(b, p) != p - 1:
                continue
            npairs += 1
            if len(pairs_sample) < 8:
                pairs_sample.append((p, b))
            w = cmath.exp(2j * math.pi / p)
            rems = []
            r = 1
            for _ in range(p - 1):
                rems.append(r)
                r = (r * b) % p
            for n in range(0, p):
                S = sum(w ** ((n * ri) % p) for ri in rems)
                dev = abs(S - kluyver(p, n))
                maxdev = max(maxdev, dev)
                if dev > 1e-9:
                    bad += 1
                mod2 = abs(S) ** 2
                if min(abs(mod2 - 1), abs(mod2 - (p - 1) ** 2)) > 1e-8:
                    bad_sq += 1
    check("T44a", f"Σ_i e(n b^i/p) = c_p(n) ({npairs} пар (p,b), p ≤ 100)",
          bad == 0, f"пар {npairs}, нарушений {bad}, max|Δ| = {maxdev:.2e}; примеры {pairs_sample}")
    check("T44b", "|S(n)|² ∈ {1,(p−1)²}", bad_sq == 0, f"нарушений {bad_sq}")


# ----------------------------------------------------------------------------
# DR22. q = 9: DFT индикатора единиц
# ----------------------------------------------------------------------------

def run_dr22():
    out("-" * 78)
    out("DR22 (q=9). DFT индикатора набора цифр 142857 = c_9; Σ_t c_9(t) = 0")
    f = [1 if gcd(n, 9) == 1 else 0 for n in range(9)]
    c9 = [kluyver(9, n) for n in range(9)]
    w = cmath.exp(2j * math.pi / 9)
    maxdev = 0.0
    for t in range(9):
        F1 = sum(f[n] * w ** ((n * t) % 9) for n in range(9))
        F2 = sum(f[n] * w ** ((-n * t) % 9) for n in range(9))
        maxdev = max(maxdev, abs(F1 - c9[t]), abs(F2 - c9[t]))
    check("DR22a", "DFT(f)(t) = c_9(t), t=0..8", maxdev < 1e-9,
          f"c_9 = {c9}, max|Δ| = {maxdev:.2e}")
    check("DR22b", "Σ_{t=0}^{8} c_9(t) = 0 (= 9·f(0))",
          sum(c9) == 0, f"Σ c_9 = {sum(c9)}")
    check("DR22c", "нули c_9: {n : c_9(n)=0} ∩ {1..8} = {1,2,4,5,7,8} = (Z/9)^×",
          all(c9[n] == 0 for n in (1, 2, 4, 5, 7, 8)) and all(c9[n] != 0 for n in (3, 6)),
          "c_9(1,2,4,5,7,8)=0; c_9(3)=c_9(6)=−3; c_9(0)=6")


# ----------------------------------------------------------------------------
# §3[2b]. граф единиц Z/q: спектр = c_q(n); граница Рамануджана
# ----------------------------------------------------------------------------

def run_g2b():
    out("-" * 78)
    out("§3[2b]. Граф Кэли на (Z/q,+), U=(Z/q)^×: λ_n = Σ_{u∈U} e^{2πi n u/q} = c_q(n); "
        "нарушения границы Рамануджана 2√(φ(q)−1)")

    # явная сверка спектра циркулянта с c_q(n)
    rows = []
    worst = 0.0
    for q in (8, 9, 15, 27):
        w = cmath.exp(2j * math.pi / q)
        maxdev = 0.0
        for n in range(q):
            lam = sum(w ** ((n * u) % q) for u in range(q) if gcd(u, q) == 1)
            maxdev = max(maxdev, abs(lam - kluyver(q, n)))
        worst = max(worst, maxdev)
        rows.append((q, PHI[q], maxdev))
    check("G2Ba", "λ_n = c_q(n) для q = 8, 9, 15, 27 (явная сверка)",
          worst < 1e-9, "; ".join(f"q={q}: d={d}, max|Δ|={e:.2e}" for q, d, e in rows))

    # нарушения границы Рамунджана: q = 3..300
    odd_viol = []
    even_viol = []
    odd_all = []
    even_all = []
    for q in range(3, 301):
        d = PHI[q]
        bound = 2.0 * math.sqrt(d - 1) if d > 1 else 0.0
        vals = [kluyver(q, n) for n in range(1, q)]
        if q % 2 == 1:
            mx = max(abs(v) for v in vals)
            if mx > bound:
                odd_viol.append(q)
            odd_all.append((mx / bound if bound else 0.0, q, mx, bound, d))
        else:
            mx = max((abs(v) for v in vals if abs(v) != d), default=0)
            if mx > bound:
                even_viol.append(q)
            even_all.append((mx / bound if bound else 0.0, q, mx, bound, d))
    check("G2Bb", "нечётные q: нарушений 65 (список начинается 27,33,39,45,…)",
          len(odd_viol) == 65 and odd_viol[:10] == [27, 33, 39, 45, 51, 57, 63, 69, 75, 81],
          f"нарушений {len(odd_viol)}, первые 10 = {odd_viol[:10]}")
    check("G2Bc", "чётные q (без учёта ±d): нарушений 53 (48,54,60,…)",
          len(even_viol) == 53 and even_viol[:6] == [48, 54, 60, 66, 72, 78],
          f"нарушений {len(even_viol)}, первые 6 = {even_viol[:6]}")

    # максимум отношения для нечётных
    odd_all.sort(reverse=True)
    r0 = odd_all[0]
    check("G2Bd", "максимум отношения нечётных: q=291, |c|=96, граница 27.641, отн. 3.473",
          r0[1] == 291 and abs(r0[0] - 3.473) < 0.002 and r0[2] == 96,
          f"worst: q={r0[1]}, d=φ={r0[4]}, max|c|={r0[2]}, граница={r0[3]:.3f}, отн.={r0[0]:.3f}")

    # q=3p демонстрация
    for q, expect in ((33, 10), (291, 96)):
        d = PHI[q]
        mx = max(abs(kluyver(q, n)) for n in range(1, q))
        check(f"G2Be-{q}", f"q=3p: max|c_q(n)| = d/2 = {expect}", mx == expect,
              f"d=φ({q})={d}, max|c|={mx}, граница 2√(d−1)={2*math.sqrt(d-1):.3f}")

    # q = 7: полный граф K7
    c7 = [kluyver(7, n) for n in range(7)]
    check("G2Bf", "q=7: c_7 = [6,−1,…,−1], |λ|max=1 ≤ 2√5 (K₇ — Рамануджан)",
          c7[0] == 6 and all(v == -1 for v in c7[1:]) and 2 * math.sqrt(5) > 1,
          f"c_7 = {c7}, 2√5 = {2*math.sqrt(5):.3f}")


# ----------------------------------------------------------------------------
# 14q. след DLP-сумм через суммы Рамануджана
# ----------------------------------------------------------------------------

def prim_root(p):
    m = p - 1
    facts = []
    mm = m
    d = 2
    while d * d <= mm:
        if mm % d == 0:
            facts.append(d)
            while mm % d == 0:
                mm //= d
        d += 1
    if mm > 1:
        facts.append(mm)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in facts):
            return g
    return None


def run_14q():
    out("-" * 78)
    out("14q (след DLP-сумм). S_b(a) = Σ_{n=1}^{T} ω_T^{b·s(n)−a(n−1)}, s(n)=log_g(n), "
        "T=p−1: проверка Tr(|S_b(a)|²) = Σ_u N_{b,a}(u)·c_T(u)")
    for p in (7, 11):
        T = p - 1
        g = prim_root(p)
        s = [0] * p
        r = 1
        for e in range(T):
            s[r] = e
            r = r * g % p
        w = cmath.exp(2j * math.pi / T)
        S = {}
        for bb in range(T):
            for aa in range(T):
                S[(bb, aa)] = sum(w ** ((bb * s[n] - aa * (n - 1)) % T) for n in range(1, p))
        units = [c for c in range(1, T) if gcd(c, T) == 1]
        maxdev = 0.0
        bad = 0
        nonint = 0
        nvals = 0
        for bb in range(T):
            for aa in range(T):
                N = [0] * T
                for n in range(1, p):
                    for m in range(1, p):
                        u = (bb * (s[n] - s[m]) - aa * (n - m)) % T
                        N[u] += 1
                rhs = sum(N[u] * kluyver(T, u) for u in range(T))
                tr = sum(abs(S[((c * bb) % T, (c * aa) % T)]) ** 2 for c in units)
                nvals += 1
                if abs(rhs - round(rhs)) > 1e-9:
                    nonint += 1
                dev = abs(tr.real - rhs)
                maxdev = max(maxdev, dev)
                if dev > 1e-6:
                    bad += 1
        check(f"14q-p{p}", f"Tr(|S_b(a)|²) = Σ_u N(u)c_T(u), p={p} (T={T})",
              bad == 0 and nonint == 0,
              f"пар (b,a) {nvals}, нарушений {bad}, max|Δ| = {maxdev:.2e}, " +
              f"нецелых следов {nonint}")

    # контрольный пример из 14q: p=11, |S_1(1)|² = (17−√5)/2
    p = 11
    T = p - 1
    g = 2  # 2 — первообразный корень mod 11
    s = [0] * p
    r = 1
    for e in range(T):
        s[r] = e
        r = r * g % p
    w = cmath.exp(2j * math.pi / T)
    v = abs(sum(w ** ((1 * s[n] - 1 * (n - 1)) % T) for n in range(1, p))) ** 2
    target = (17 - math.sqrt(5)) / 2
    check("14q-ex", "p=11: |S_1(1)|² = (17−√5)/2 (пример 14q)",
          abs(v - target) < 1e-8, f"вычислено {v.real:.6f}, (17−√5)/2 = {target:.6f}")


# ----------------------------------------------------------------------------

def main():
    out("RAM-Q-VERIFY: независимая верификация сумм Рамануджана c_q(n)")
    out("Дата: 2026-09-13. Реализация с нуля: Клюйвер/фон Штернек/прямые суммы/цепочки.")
    out("")
    run_k1()
    run_k2()
    run_k3()
    run_k4()
    run_k5()
    run_k6()
    run_k7()
    run_k8()
    run_k9()
    run_t44()
    run_dr22()
    run_g2b()
    run_14q()

    ok = sum(1 for _, _, o, _ in SUMMARY if o)
    tot = len(SUMMARY)
    out("")
    out("=" * 78)
    out(f"ИТОГ: {ok}/{tot} проверок PASS")
    fails = [s for s in SUMMARY if not s[2]]
    if fails:
        for cid, name, _, detail in fails:
            out(f"  FAIL: [{cid}] {name} — {detail}")
    else:
        out("  Все проверки пройдены (FAIL = 0).")
    out("=" * 78)

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "ramanujan_sums_verification_results.txt")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
    print(f"\nЛог записан: {path}")
    return 0 if not fails else 1


if __name__ == "__main__":
    raise SystemExit(main())
