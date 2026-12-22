#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CTF-1: Girstmair-2015 (arXiv:1501.00655, «Congruences mod 4 for the alternating
digit sum» = знакопеременная сумма НЕПОЛНЫХ ЧАСТНЫХ цепной дроби a/b)
— разбор метода и численная проверка его формул на НАШИХ данных.

Наши данные: простые p (набор 7,13,37 + все p ≡ 3 mod 4 до 1000) и базы b;
цифры периода 1/p в базе b; наш X = Σ (−1)^i d_i; h(−p); дисперсия σ².

Скрипт делает:
  E1. Theorem 1 (1)-(3) + Corollary 1 + гипотезы (1)-(3) на «наших» парах:
      (r, p) — орбита числителей r = b^i mod p (пары «наших» рациональных r/p);
      (p mod b, b) — пара «моста» Гирстмайра (s(p,b) = s(p mod b, b), BHK);
      (b, p) — пара «база/модуль».
  E2. BHK-формула 12 s(a,b) = T(a,b) + (a+a*)/b − 3 на тех же парах (точные Fraction).
  E3. χ-взвешенная сумма T: W = Σ_{r=1}^{p−1} (r/p)·T(r,p) — «цепно-дробный аналог
      нашего X». Проверка выведенной здесь формулы BHK-суммированием:
          W = 12·h² + 2h = 2h(6h+1)   (p ≡ 3 mod 4, p > 3),
          W = 0                        (p ≡ 1 mod 4),
      где h = h(−p) и S_χ = Σ χ(r) s(r,p) = h² (промежуточная проверка).
      Контроль: наш X = (χ(b) − b)·h = S_QR − S_NR (для полного периода).
  E4. Мост BHK ↔ дисперсия (наш variance-контур): σ² через дедекиндову сумму
      s(p,b) = s(p mod b, b) переписывается через T(p mod b, b) — «CF-форма»
      теоремы о дисперсии [Girstmair, Ramanujan J. 2026 / 1997]; точная проверка.
  E5. Конгруэнция mod 8 Цукермана (arXiv:1501.03544; форма Girstmair-2017):
      b·T(a,b) ≡ μ̃ + b² + 2 − a − a* (mod 8) — полный перебор b ≤ 240.
      (Закрывает «задел» из REVIEW_ALTDIGITSUM_2015.md §8.1.)

Арифметика всюду точная (int / Fraction). Запуск:
    python3 ath/research/ctf_girstmair2015.py
Результаты: ath/research/ctf_girstmair2015_results.txt (плюс краткий stdout).
"""

from fractions import Fraction
from math import gcd
import os
import random
import time

random.seed(42)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def out(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s)


# ---------------------------------------------------------------- базовая ТЧ
def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3):
        if n % q == 0:
            return n == q
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def ord_mod(b, p):
    """Порядок b по модулю простого p."""
    assert gcd(b, p) == 1
    o = p - 1
    for q in factorize(p - 1):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


# ------------------------------------------------------- цепные дроби (n odd)
def cf_odd(a, b):
    """Неполные частные a/b=[0;a1..an] в НЕЧЁТНОЙ нормализации статьи 2015."""
    x, y = a, b
    terms = []
    while y:
        q = x // y
        terms.append(q)
        x, y = y, x - q * y
    t = terms[1:]  # отбрасываем ведущий 0
    if len(t) % 2 == 0:  # нужно n нечётное
        if t[-1] >= 2:
            t[-1] -= 1
            t.append(1)
        else:
            t[-2] += 1
            t.pop()
    assert len(t) % 2 == 1 and all(q >= 1 for q in t)
    return t


def cf_TD(a, b):
    t = cf_odd(a, b)
    T = sum((1 if j % 2 == 0 else -1) * q for j, q in enumerate(t))
    return T, sum(t)


def dedekind(a, b):
    """s(a,b) точно; gcd(a,b)=1."""
    s = Fraction(0)
    for j in range(1, b):
        x = Fraction(j, b) - Fraction(1, 2)
        r = (a * j) % b
        y = Fraction(0) if r == 0 else Fraction(r, b) - Fraction(1, 2)
        s += x * y
    return s


def orbit(b, p):
    rs = []
    r = 1 % p
    for _ in range(ord_mod(b, p)):
        rs.append(r)
        r = (r * b) % p
    return rs


def digits_X(b, p):
    """Наш X = Σ_i (−1)^i d_i по полному периоду 1/p в базе b."""
    X = 0
    for i, r in enumerate(orbit(b, p)):
        d = (b * r) // p
        X += d if i % 2 == 0 else -d
    return X


def h_minus_p(p):
    """h(−p) по формуле Дирихле (p простое, p>3, p≡3 mod 4)."""
    S = sum(legendre(r, p) * r for r in range(1, p))
    assert (-S) % p == 0
    return Fraction(-S, p)


# ------------------------------------------------- E1: Theorem 1 на наших парах
CHECKS = ["T1.1", "T1.2", "T1.3", "Cor1", "Conj1", "Conj2", "Conj3"]


def check_pair(a, b):
    """Возвращает (T, D, k, {имя проверки: True/False})."""
    T, D = cf_TD(a, b)
    astar = pow(a, -1, b)
    k = (a * astar - 1) // b
    res = {}
    if a % 4 == 1 or astar % 4 == 1:
        res["T1.1"] = (T - (b - k)) % 4 == 0
    if a % 4 == 3 or astar % 4 == 3:
        res["T1.2"] = (T - (2 + k - b)) % 4 == 0
    if a % 4 == 2 or astar % 4 == 2:
        res["T1.3"] = ((b - k) % 2 == 0) and ((D - (b - k) // 2) % 2 == 0)
    if a % 2 == 1 or astar % 2 == 1:
        res["Cor1"] = (D - (b - k)) % 2 == 0
    if a % 2 == 0 and astar % 2 == 0:
        if a % 4 == 2 or astar % 4 == 2:
            res["Conj1"] = ((b - k) % 2 == 0) and ((T - (b - k) // 2) % 4 == 0)
        if a % 4 == 0 and astar % 4 == 0:
            res["Conj2"] = ((k - b) % 2 == 0) and ((T - (k - b) // 2) % 4 == 0)
            res["Conj3"] = D % 2 == 1
    return T, D, k, res


def run_E1():
    out("=" * 78)
    out("E1. Theorem 1 + Corollary 1 + гипотезы (1)-(3) на НАШИХ парах")
    out("=" * 78)
    targets = []
    for p in (7, 13, 37):
        targets.append((p, 10))
    for p in range(5, 1001):
        if p % 4 == 3 and is_prime(p):
            targets.append((p, 10))
    for p in (7, 13, 37, 43, 67, 151, 439, 883):
        for b in (2, 3, 5, 7, 11):
            if b < p and p % b != 0:
                targets.append((p, b))
    stats = {}
    fam_count = {}
    examples = []
    seen = set()
    for p, b in targets:
        if (p, b) in seen:
            continue
        seen.add((p, b))
        fams = [("orbit", (r, p)) for r in orbit(b, p)]
        ab = p % b
        if 0 < ab < b and gcd(ab, b) == 1:
            fams.append(("bridge", (ab, b)))
        if b < p:
            fams.append(("base", (b, p)))
        for fam, (a, bb) in fams:
            T, D, k, res = check_pair(a, bb)
            fam_count[fam] = fam_count.get(fam, 0) + 1
            for chk, ok in res.items():
                h, v = stats.get((fam, chk), (0, 0))
                stats[(fam, chk)] = (h + (1 if ok else 0), v + (0 if ok else 1))
                if not ok and len(examples) < 10:
                    examples.append((fam, a, bb, chk, T, D, k))
    out(f"  пар (a,b) всего: {sum(fam_count.values())}  по семьям: {fam_count}")
    out("  семья        проверка  попаданий  нарушений")
    for fam in ("orbit", "bridge", "base"):
        for chk in CHECKS:
            if (fam, chk) in stats:
                h, v = stats[(fam, chk)]
                out(f"  {fam:8s} {chk:8s} {h:10d} {v:11d}")
    out(f"  НАРУШЕНИЙ ВСЕГО: {sum(v for _, v in stats.values())}"
        f"   (примеров: {len(examples)})")
    for e in examples:
        out("    FAIL:", e)
    # витрины p=7,13,37, b=10: пары-мосты
    out("  Витрины (b=10): (p mod 10, 10) и орбиты:")
    for p in (7, 13, 37):
        ab = p % 10
        T, D, k, res = check_pair(ab, 10)
        out(f"    p={p:3d}: (a,b)=({ab},10): CF={cf_odd(ab,10)}, T={T}, D={D}, "
            f"a*={pow(ab, -1, 10)}, k={k}, проверки={res}")
        X = digits_X(10, p)
        out(f"           наш X(1/{p}, база 10) = {X}")
    return stats, examples


# ---------------------------------------------------------------- E2: BHK
def run_E2():
    out("")
    out("=" * 78)
    out("E2. BHK: 12 s(a,b) = T(a,b) + (a+a*)/b − 3 — на наших парах (точно)")
    out("=" * 78)
    cnt = bad = 0
    bad_ex = []
    for p in range(5, 1001):
        if not is_prime(p):
            continue
        if gcd(10, p) != 1:
            continue  # p = 5: база 10 не обратима
        # пара-мост (p mod 10, 10)
        a = p % 10
        if a and gcd(a, 10) == 1:
            T, _ = cf_TD(a, 10)
            ast = pow(a, -1, 10)
            lhs = dedekind(a, 10)
            rhs = (Fraction(T) + Fraction(a + ast, 10) - 3) / 12
            cnt += 1
            if lhs != rhs:
                bad += 1
                bad_ex.append((a, 10, T, lhs, rhs))
        # пара (10, p) при 10 < p, иначе (10 mod p, p)
        a2 = 10 if 10 < p else 10 % p
        if a2 and gcd(a2, p) == 1:
            T, _ = cf_TD(a2, p)
            ast = pow(a2, -1, p)
            lhs = dedekind(a2, p)
            rhs = (Fraction(T) + Fraction(a2 + ast, p) - 3) / 12
            cnt += 1
            if lhs != rhs:
                bad += 1
                bad_ex.append((a2, p, T, lhs, rhs))
        # орбита — полностью для p ≤ 60, иначе выборка 5 элементов
        rs = orbit(10, p)
        sample = rs if p <= 60 else [rs[i] for i in random.sample(range(len(rs)),
                                                                   min(5, len(rs)))]
        for r in sample:
            T, _ = cf_TD(r, p)
            ast = pow(r, -1, p)
            lhs = dedekind(r, p)
            rhs = (Fraction(T) + Fraction(r + ast, p) - 3) / 12
            cnt += 1
            if lhs != rhs:
                bad += 1
                bad_ex.append((r, p, T, lhs, rhs))
    out(f"  проверок BHK на наших парах: {cnt}; расхождений: {bad}")
    for e in bad_ex[:5]:
        out("    FAIL:", e)
    return cnt, bad


# ------------------------------------------- E3: χ-сумма T(r,p) («CF-аналог X»)
def run_E3(limit=800):
    out("")
    out("=" * 78)
    out("E3. W = Σ_r (r/p)·T(r,p): цепно-дробный χ-аналог нашего X")
    out("    Тезис (BHK-суммирование): W = 12·S_χ + 2h,  S_χ = Σχ(r)s(r,p) = h²")
    out("    ⟹ W = 2h(6h+1) при p≡3(4), W = 0 при p≡1(4)  (p>3)")
    out("=" * 78)
    rows = []
    t0 = time.time()
    for p in range(5, limit + 1):
        if not is_prime(p):
            continue
        W = 0
        for r in range(1, p):
            T, _ = cf_TD(r, p)
            W += legendre(r, p) * T
        if p % 4 == 3:
            h = h_minus_p(p)
            pred = 2 * h * (6 * h + 1)
        else:
            h = None
            pred = Fraction(0)
        rows.append((p, W, pred, W == pred, h))
    bad = [row for row in rows if not row[3]]
    n3 = sum(1 for r in rows if r[0] % 4 == 3)
    n1 = sum(1 for r in rows if r[0] % 4 == 1)
    out(f"  простых проверено: {len(rows)} (p≡3(4): {n3}, p≡1(4): {n1}); "
        f"нарушений: {len(bad)}  [{time.time()-t0:.1f} c]")
    for row in bad[:5]:
        out("    FAIL:", row)
    out("  примеры: p, W, формула, h(−p)")
    for p, W, pred, ok, h in rows:
        if p in (7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83, 103, 107):
            out(f"    p={p:4d}  W={W:8d}  формула={str(pred):>8s}  h={h}")
    # Промежуточно: S_χ = h² и W = 12 S_χ + 2h (p ≤ 200)
    out("  Промежуточная проверка S_χ = Σχ(r)s(r,p) = h² (p ≤ 200):")
    cnt = bad2 = 0
    for p in range(5, 201):
        if not is_prime(p) or p % 4 != 3:
            continue
        S = sum((legendre(r, p) * dedekind(r, p) for r in range(1, p)), Fraction(0))
        W = sum(legendre(r, p) * cf_TD(r, p)[0] for r in range(1, p))
        h = h_minus_p(p)
        cnt += 1
        if S != h * h or W != 12 * S + 2 * h:
            bad2 += 1
            out("    FAIL:", p, S, h * h, W)
    out(f"    проверено {cnt}, нарушений {bad2}")
    # Контроль нашего X: X = (χ(b) − b)h = S_QR − S_NR по всем вычетам
    out("  Контроль нашего X на полных рептендах (база 10, p<1000, p≡3(4)):")
    cnt = bad3 = 0
    for p in range(5, 1000):
        if p % 4 != 3 or not is_prime(p):
            continue
        if ord_mod(10, p) != p - 1:
            continue
        X = digits_X(10, p)
        h = h_minus_p(p)
        chi10 = legendre(10, p)
        Xf = sum(legendre(r, p) * ((10 * r) // p) for r in range(1, p))
        cnt += 1
        if X != (chi10 - 10) * h or X != -11 * h or X != Xf:
            bad3 += 1
            out("    FAIL:", p, X, h, chi10, Xf)
    out(f"    full-reptend p≡3(4): {cnt}, нарушений {bad3}")
    out("    (для них X = −11·h(−p), а W = 2h(6h+1) — общий инвариант h:")
    first = [p for p in (7, 19, 23, 31, 43, 47, 59, 67, 71)]
    for p in first:
        X = digits_X(10, p)
        h = h_minus_p(p)
        W = sum(legendre(r, p) * cf_TD(r, p)[0] for r in range(1, p))
        out(f"      p={p:3d}: h={h}, X={X:6d}, W={W:6d} = 2h(6h+1)="
            f"{2*h*(6*h+1)}")
    return rows


# ------------------------------------------------------- E4: дисперсия ↔ BHK
def run_E4(N=10000, b=10):
    out("")
    out("=" * 78)
    out("E4. Дисперсия: BHK-форма σ² через цепную дробь (p mod b)/b")
    out("    σ² = T₀(b,p) − (b−1)²h²/(p−1)²,  T₀ = 2b·s(p,b)/(p−1) + (b−1)(bp−3b+p+3)/(12(p−1))")
    out("    с s(p,b) = s(p mod b, b) и BHK: 12s = T(a,b) + (a+a*)/b − 3")
    out("=" * 78)
    cnt = bad = 0
    first = []
    for p in range(5, N + 1):
        if p % 4 != 3 or not is_prime(p):
            continue
        if ord_mod(b, p) != (p - 1) // 2:
            continue
        cnt += 1
        q = (p - 1) // 2
        rs = []
        r = 1
        for _ in range(q):
            rs.append(r)
            r = (r * b) % p
        ds = [(b * x) // p for x in rs]
        m = Fraction(sum(ds), q)
        sig = Fraction(sum((Fraction(d) - m) ** 2 for d in ds), q)
        h = h_minus_p(p)
        T0 = Fraction(2 * b) * dedekind(p, b) / (p - 1) + Fraction(
            (b - 1) * (b * p - 3 * b + p + 3), 12 * (p - 1))
        varT = T0 - Fraction((b - 1) ** 2 * h * h, (p - 1) ** 2)
        a = p % b
        Ta, Da = cf_TD(a, b)
        astar = pow(a, -1, b)
        s_cf = (Fraction(Ta) + Fraction(a + astar, b) - 3) / 12
        T0cf = Fraction(2 * b) * s_cf / (p - 1) + Fraction(
            (b - 1) * (b * p - 3 * b + p + 3), 12 * (p - 1))
        varCF = T0cf - Fraction((b - 1) ** 2 * h * h, (p - 1) ** 2)
        if not (sig == varT == varCF):
            bad += 1
            out("    FAIL:", p, sig, varT, varCF)
        if len(first) < 8:
            first.append((p, int(h), str(sig), str(s_cf), Ta))
    out(f"  p≡3(4), ord_p({b})=(p−1)/2, p<{N}: проверено {cnt}, нарушений {bad}")
    out("  витрины: p, h, σ², s(p,b) через CF, T(p mod b, b) = T(3 or 7, 10)")
    for row in first:
        out("    ", row)
    return cnt, bad


# --------------------------------------------- E5: mod-8 (Tsukerman/Girstmair)
def run_E5(B=240):
    out("")
    out("=" * 78)
    out("E5. mod-8 Цукермана: b·T ≡ μ̃ + b² + 2 − a − a* (mod 8), полный перебор b ≤ B")
    out("    μ̃ = 2−2(a/b) (b нечётно); μ̃ = 4 (b≡0(4), a≡3(4)); иначе 0")
    out("=" * 78)
    hits = bad = 0
    ex = []
    for b in range(2, B + 1):
        for a in range(1, b):
            if gcd(a, b) != 1:
                continue
            T, D = cf_TD(a, b)
            astar = pow(a, -1, b)
            k = (a * astar - 1) // b
            lhs = (b * T) % 8
            if b % 2 == 1:
                mu = 2 - 2 * jacobi(a, b)
            elif b % 4 == 0 and a % 4 == 3:
                mu = 4
            else:
                mu = 0
            rhs = (mu + b * b + 2 - a - astar) % 8
            hits += 1
            if lhs != rhs:
                bad += 1
                if len(ex) < 10:
                    ex.append((a, b, T, astar, k, lhs, rhs, mu))
    out(f"  пар gcd(a,b)=1, b≤{B}: {hits}; нарушений: {bad}")
    for e in ex:
        out("    FAIL:", e)
    return hits, bad


def main():
    t0 = time.time()
    run_E1()
    run_E2()
    run_E3()
    run_E4()
    run_E5()
    out("")
    out(f"ИТОГО время: {time.time()-t0:.1f} c")
    with open(os.path.join(HERE, "ctf_girstmair2015_results.txt"), "w",
              encoding="utf-8") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
