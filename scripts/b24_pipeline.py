#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
b24_pipeline.py — численная подготовка композитного конвейера b = 24
(случай чисел классов: поля Q(√−p), Q(√−2p), Q(√−3p), Q(√−6p);
arXiv:2606.04512, формулы (13)/(14); ср. шаблон K5p/K2p,
ath/docs/OCTAL_CONDUIT_PLAN.md, ath/research/girstmair_b24_check.md).

Что делает
----------
1. number_of_classes(D) — h(D) для мнимого дискриминанта D < 0 подсчётом
   приведённых примитивных положительно определённых бинарных квадратичных
   форм [a,b,c]: b² − 4ac = D, |b| ≤ a ≤ c; краевые случаи: при |b| = a или
   a = c требуем b ≥ 0 (стандартная редукция; b = 0 допустим).
   Валидация: h(−23)=3, h(−47)=5, h(−71)=7, h(−163)=1, h(−4)=1, h(−3)=1,
   h(−15)=2, h(−35)=2, h(−95)=8 + расширенный список проекта (из
   girstmair_b24_check.py: h(−568)=4, h(−852)=8, h(−1704)=24, ...).
2. Фундаментальные дискриминанты полей Q(√−mp), m ∈ {1,2,3,6}:
   field_disc(m·p) = −sf если −sf ≡ 1 (mod 4), иначе 4·(−sf), где sf —
   бесквадратная часть mp. Явно проверяется:
     • −6p НИКОГДА не фундаментален (−6p ≡ 2 (mod 4)) ⟹ D6 = −24p;
     • −3p фундаментален ⟺ p ≡ 1 (mod 4) (тогда D3 = −3p; при p ≡ 3 (mod 4)
       D3 = −12p), см. также определение is_fundamental_discriminant.
3. Таблицы h(−3p), h(−6p) (и h(−p), h(−2p) для сравнения) для всех простых
   p < 1000 (census p > 3; p = 2, 3 — отдельная краевая таблица).
4. Независимая сверка: формула Дирихле h(D) = −(1/|D|)·Σ_{a=1}^{|D|−1} χ_D(a)·a
   (характер Кронекера χ_D) для ВСЕХ четырёх полей всех p < 1000 —
   целочисленность S и совпадение с подсчётом форм.
5. Эмпирические закономерности:
   (a) зависимость h(−3p), h(−6p) от p mod 12 (агрегаты по классам 1,5,7,11);
   (b) делимости: genus-теория 2^{t−1} | h (t — число простых дискриминантных
       множителей); 3 | h; анализ 4p = A² + 27B² для p ≡ 1 (mod 3);
   (c) сравнение с h(−p) (в т.ч. сверка с таблицей проекта
       ath/research/hminus_table.py: KNOWN, 77 значений p ≡ 3 (mod 4) < 1000).
6. Гауссовы суммы τ(χ_{D3}), τ(χ_{D6}) на выборке p: численная проверка
   |τ|² = |D| и ориентации τ = ±i·√|D| (конвенция проекта:
   Σ_{a mod N} χ(a)·e^{2πi a/N}).

Запуск:
    python3 b24_pipeline.py [out.md]      # из ath/research/
    python3 ath/research/b24_pipeline.py [out.md]
Без аргумента печатает всё в stdout; с аргументом дополнительно пишет файл.

Только численный research-инструмент: ничего не доказывает, но валидирует
числа, на которые будут опираться конвейеры K3p/K6p (h(−3p), h(−6p)).
"""

import cmath
import importlib.util
import math
import os
import sys
import time
from math import gcd, isqrt

# ---------------------------------------------------------------------------
# 0. Утилиты: решето, факторизация, дискриминанты
# ---------------------------------------------------------------------------


def sieve_primes(n):
    """Все простые < n (решето Эратосфена, bytearray)."""
    bs = bytearray(b"\x01") * n
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * (((n - 1 - i * i) // i) + 1)
    return [i for i in range(n) if bs[i]]


def spf_sieve(n):
    """spf[m] — наименьший простой делитель m (spf[1] = 1)."""
    spf = [0] * (n + 1)
    spf[1] = 1
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i] = i
            if i * i <= n:
                for j in range(i * i, n + 1, i):
                    if spf[j] == 0:
                        spf[j] = i
    return spf


def factorize(n):
    """Разложение n на простые: dict {q: e}."""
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


def squarefree_part(n):
    """Бесквадратная часть n (n > 0)."""
    r = 1
    for q, e in factorize(n).items():
        if e % 2:
            r *= q
    return r


def is_squarefree(n):
    return all(e == 1 for e in factorize(n).values())


def is_fundamental_discriminant(D):
    """D < 0 фундаментален ⟺ D ≡ 1 (mod 4) и −D бесквадратно,
    или D = 4m с m ≡ 2,3 (mod 4) и −m бесквадратно."""
    if D >= 0:
        return False
    if D % 4 == 1:
        return is_squarefree(-D)
    if D % 4 == 0:
        m = D // 4
        if m % 4 not in (2, 3):
            return False
        return is_squarefree(-m)
    return False


def field_disc(m):
    """Фундаментальный дискриминант поля Q(√−m) (m > 0).
    Для m = mp (m ∈ {1,2,3,6}) при p > 3 работает как есть; краевые m = 4, 9, 12, 18
    автоматически приводятся к бесквадратной части (Q(√−12) = Q(√−3) и т.п.)."""
    d = -squarefree_part(m)
    return d if d % 4 == 1 else 4 * d


# ---------------------------------------------------------------------------
# 1. Число классов: приведённые формы
# ---------------------------------------------------------------------------


def number_of_classes(D):
    """h(D): число приведённых примитивных положительно определённых форм
    [a,b,c] дискриминанта D < 0: b² − 4ac = D, |b| ≤ a ≤ c; при |b| = a
    или a = c требуем b ≥ 0 (b = 0 — законный краевой случай)."""
    if D >= 0:
        raise ValueError("нужен D < 0, получено %r" % (D,))
    if D % 4 not in (0, 1):
        raise ValueError("D не дискриминант: %r" % (D,))
    N = -D
    h = 0
    a = 1
    while 3 * a * a <= N:
        for b in range(-a, a + 1):
            num = b * b + N            # = b² − D
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if b < 0 and (b == -a or a == c):
                continue               # краевой случай: b ≥ 0
            if gcd(gcd(a, abs(b)), c) != 1:
                continue               # примитивность
            h += 1
        a += 1
    return h


# ---------------------------------------------------------------------------
# 2. Символ Кронекера и характеры χ_D
# ---------------------------------------------------------------------------


def jacobi(a, n):
    """Символ Якоби (a|n), n > 0 нечётное (a — любое целое)."""
    assert n > 0 and n % 2 == 1
    a %= n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def kronecker(D, n):
    """Символ Кронекера (D|n), n ≠ 0."""
    if n == 0:
        return 1 if D in (1, -1) else 0
    if D == 0:
        return 0
    sign = 1
    if n < 0:
        n = -n
        if D < 0:
            sign = -1
    e2 = (n & -n).bit_length() - 1
    m = n >> e2
    if e2:
        if D % 2 == 0:
            return 0
        if e2 % 2 == 1 and D % 8 in (3, 5):
            sign = -sign
    f = 0
    D2 = D
    while D2 % 2 == 0:
        D2 //= 2
        f += 1
    if f % 2 == 1 and m % 8 in (3, 5):
        sign = -sign
    return sign * jacobi(D2, m)


def character_table(D, spf):
    """chi[a] = χ_D(a) = (D|a) для a = 0..|D|−1 (полная мультипликативность)."""
    N = -D
    chi = [0] * N
    chi[1] = 1
    for n in range(2, N):
        q = spf[n]
        if q == n:
            chi[n] = kronecker(D, n)
        else:
            chi[n] = chi[q] * chi[n // q]
    return chi


def dirichlet_sum(D, spf):
    """S = Σ_{a=1}^{|D|−1} χ_D(a)·a; для фундаментального D < 0:
    h(D) = −S/|D| (формула классов Дирихле)."""
    chi = character_table(D, spf)
    S = 0
    for a in range(1, -D):
        v = chi[a]
        if v:
            S += v * a
    return S


def gauss_sum(D, chi):
    """τ(χ_D) = Σ_{a mod |D|} χ_D(a)·e^{2πi a/|D|} (конвенция проекта)."""
    N = -D
    tau = 0j
    for a in range(1, N):
        v = chi[a]
        if v:
            tau += v * cmath.exp(2j * math.pi * a / N)
    return tau


# ---------------------------------------------------------------------------
# 3. Валидация number_of_classes
# ---------------------------------------------------------------------------

# значения, заданные в постановке подзадачи
TASK_KNOWN = {-23: 3, -47: 5, -71: 7, -163: 1, -4: 1, -3: 1, -15: 2,
              -35: 2, -95: 8}

# расширенный список проекта (girstmair_b24_check.py selftest)
EXT_KNOWN = {-7: 1, -8: 1, -11: 1, -19: 1, -20: 2, -24: 2, -31: 3, -39: 4,
             -40: 2, -43: 1, -52: 2, -55: 4, -56: 4, -67: 1,
             -568: 4, -852: 8, -1704: 24}


def load_hminus_known():
    """KNOWN из ath/research/hminus_table.py (таблица проекта h(−p), p ≡ 3 mod 4)."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "hminus_table.py")
    spec = importlib.util.spec_from_file_location("hminus_table_mod", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.KNOWN


# ---------------------------------------------------------------------------
# 4. main
# ---------------------------------------------------------------------------


def main():
    t0 = time.time()
    L = []

    def A(s=""):
        L.append(s)

    # ---------------- 0. шапка ----------------
    A("# b24_pipeline — численный прогон")
    A("")
    A("Дата: %s" % time.strftime("%Y-%m-%d %H:%M:%S"))
    A("Скрипт: `ath/research/b24_pipeline.py`; контекст: b = 24 class-number case")
    A("(arXiv:2606.04512 (13)/(14)), шаблон K5p/K2p (OCTAL_CONDUIT_PLAN.md).")
    A("")

    # ---------------- 1. валидация форм ----------------
    A("## 1. Валидация number_of_classes(D) (приведённые формы)")
    A("")
    bad1 = [(D, h, number_of_classes(D)) for D, h in sorted(TASK_KNOWN.items())
            if number_of_classes(D) != h]
    A("Список постановки (%d значений): %s" % (len(TASK_KNOWN),
      "ОК, все совпали" if not bad1 else "РАСХОЖДЕНИЯ: %r" % (bad1,)))
    A("")
    bad2 = [(D, h, number_of_classes(D)) for D, h in sorted(EXT_KNOWN.items())
            if number_of_classes(D) != h]
    A("Расширенный список проекта (%d значений, включая h(−568)=4, h(−852)=8, "
      "h(−1704)=24): %s" % (len(EXT_KNOWN),
      "ОК, все совпали" if not bad2 else "РАСХОЖДЕНИЯ: %r" % (bad2,)))
    A("")
    for D, h in sorted(TASK_KNOWN.items()):
        A("  - h(%d) = %d %s" % (D, number_of_classes(D),
          "✓" if number_of_classes(D) == h else "✗"))
    A("")

    # ---------------- 2. дискриминанты полей ----------------
    primes_all = sieve_primes(1000)
    ps = [p for p in primes_all if p > 3]
    maxN = 24 * max(ps) + 8
    spf = spf_sieve(maxN)

    A("## 2. Фундаментальные дискриминанты полей Q(√−mp), m ∈ {1,2,3,6}")
    A("")
    n_no_fund_3 = n_no_fund_6 = 0
    d3_kinds = {1: 0, 3: 0}
    mism_d6 = 0
    mism_fund = 0
    for p in ps:
        D3 = field_disc(3 * p)
        D6 = field_disc(6 * p)
        if p % 4 == 1:
            d3_kinds[1] += 1
            if D3 != -3 * p:
                mism_fund += 1
        else:
            d3_kinds[3] += 1
            if D3 != -12 * p:
                mism_fund += 1
        if D6 != -24 * p:
            mism_d6 += 1
        if not is_fundamental_discriminant(D3):
            n_no_fund_3 += 1
        if is_fundamental_discriminant(-6 * p) or not is_fundamental_discriminant(D6):
            n_no_fund_6 += 1
    A("Простых p, 3 < p < 1000: **%d**." % len(ps))
    A("")
    A("- −3p фундаментален ⟺ p ≡ 1 (mod 4): проверка по определению "
      "(D ≡ 1 mod 4 / D = 4m, m ≡ 2,3 mod 4):")
    A("  * p ≡ 1 (mod 4): %d простых, D3 = −3p — нарушений %d;"
      % (d3_kinds[1], mism_fund))
    A("  * p ≡ 3 (mod 4): %d простых, D3 = −12p — нарушений %d;"
      % (d3_kinds[3], mism_fund))
    A("  * is_fundamental_discriminant(D3) = False: %d случаев." % n_no_fund_3)
    A("- −6p ≡ 2 (mod 4) всегда ⟹ −6p НЕ фундаментален, D6 = −24p: нарушений %d; "
      "is_fundamental(D6) = True везде (нарушений %d)." % (mism_d6, n_no_fund_6))
    A("")
    A("Краевые p = 2, 3 (вне census формул b = 24, т.к. p ∤ 24):")
    A("")
    A("| p | Q(√−3p) | D3 | h(−3p) | Q(√−6p) | D6 | h(−6p) |")
    A("|---:|---|---:|---:|---|---:|---:|")
    for p in (2, 3):
        D3 = field_disc(3 * p)
        D6 = field_disc(6 * p)
        A("| %d | Q(√−%d) | %d | %d | Q(√−%d) | %d | %d |"
          % (p, 3 * p, D3, number_of_classes(D3), 6 * p, D6,
             number_of_classes(D6)))
    A("")

    # ---------------- 3. основной census ----------------
    rows = []
    dir_bad = []
    for p in ps:
        D1 = field_disc(p)
        D2 = field_disc(2 * p)
        D3 = field_disc(3 * p)
        D6 = field_disc(6 * p)
        h1 = number_of_classes(D1)
        h2 = number_of_classes(D2)
        h3 = number_of_classes(D3)
        h6 = number_of_classes(D6)
        for D, h in ((D1, h1), (D2, h2), (D3, h3), (D6, h6)):
            S = dirichlet_sum(D, spf)
            if S % (-D) != 0 or -S // (-D) != h:
                dir_bad.append((p, D, h, S))
        rows.append(dict(p=p, pm12=p % 12, chi2=jacobi(2, p), chi3=jacobi(3, p),
                         D1=D1, h1=h1, D2=D2, h2=h2, D3=D3, h3=h3, D6=D6, h6=h6))

    A("## 3. Таблица h(−3p), h(−6p) (и h(−p), h(−2p)) для простых 3 < p < 1000")
    A("")
    A("D1 = discr Q(√−p), D2 = discr Q(√−2p) = −8p, D3 = discr Q(√−3p), "
      "D6 = discr Q(√−6p) = −24p; χ₂ = (2/p), χ₃ = (3/p).")
    A("")
    A("| p | p%12 | χ₂ | χ₃ | D3 | h3 | D6 | h6 | D1 | h1 | D2 | h2 |")
    A("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in rows:
        A("| %d | %d | %+d | %+d | %d | %d | %d | %d | %d | %d | %d | %d |"
          % (r["p"], r["pm12"], r["chi2"], r["chi3"], r["D3"], r["h3"],
             r["D6"], r["h6"], r["D1"], r["h1"], r["D2"], r["h2"]))
    A("")
    A("Независимая сверка формулой Дирихле h(D) = −S/|D| "
      "(S = Σ χ_D(a)·a), все 4 поля, все %d p: **%s**"
      % (len(ps), "0 расхождений" if not dir_bad else "РАСХОЖДЕНИЯ: %r" % dir_bad[:5]))
    A("")

    # ---------------- 4. агрегаты по p mod 12 ----------------
    A("## 4. Зависимость от p mod 12 (классы 1, 5, 7, 11)")
    A("")
    A("| p%12 | n | mean h3 | max h3 | #4\\|h3 | #8\\|h3 | #3\\|h3 | mean h6 | "
      "max h6 | #4\\|h6 | #8\\|h6 | #3\\|h6 |")
    A("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for c in (1, 5, 7, 11):
        sel = [r for r in rows if r["pm12"] == c]
        n = len(sel)
        m3 = sum(r["h3"] for r in sel) / n
        m6 = sum(r["h6"] for r in sel) / n
        A("| %d | %d | %.2f | %d | %d | %d | %d | %.2f | %d | %d | %d | %d |"
          % (c, n, m3, max(r["h3"] for r in sel),
             sum(1 for r in sel if r["h3"] % 4 == 0),
             sum(1 for r in sel if r["h3"] % 8 == 0),
             sum(1 for r in sel if r["h3"] % 3 == 0),
             m6, max(r["h6"] for r in sel),
             sum(1 for r in sel if r["h6"] % 4 == 0),
             sum(1 for r in sel if r["h6"] % 8 == 0),
             sum(1 for r in sel if r["h6"] % 3 == 0)))
    A("")
    A("Примечание: p%12 ∈ {7,11} ⟺ p ≡ 3 (mod 4) ⟺ D3 = −12p (шаблон D = 4m, "
      "m ≡ 3 mod 4); p%12 ∈ {1,5} ⟺ p ≡ 1 (mod 4) ⟺ D3 = −3p (D ≡ 1 mod 4).")
    A("")

    # ---------------- 5. делимости ----------------
    # ---------------- 4b. расширенный контроль p < 5000 ----------------
    A("## 4b. Расширенный контроль тем же number_of_classes: 3 < p < 5000")
    A("")
    ps_big = [p for p in sieve_primes(5000) if p > 3]
    rows_big = []
    for p in ps_big:
        rows_big.append((p, p % 12,
                         number_of_classes(field_disc(3 * p)),
                         number_of_classes(field_disc(6 * p))))

    def v2(x):
        return (x & -x).bit_length() - 1

    A("| p%12 | n | h3: #v2=1 | #v2=2 | #v2≥3 | #3\\|h3 | "
      "h6: #v2=2 | #v2≥3 | #3\\|h6 |")
    A("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for c in (1, 5, 7, 11):
        sel = [r for r in rows_big if r[1] == c]
        n = len(sel)
        A("| %d | %d | %d | %d | %d | %d | %d | %d | %d |"
          % (c, n,
             sum(1 for _, _, h3, _ in sel if v2(h3) == 1),
             sum(1 for _, _, h3, _ in sel if v2(h3) == 2),
             sum(1 for _, _, h3, _ in sel if v2(h3) >= 3),
             sum(1 for _, _, h3, _ in sel if h3 % 3 == 0),
             sum(1 for _, _, _, h6 in sel if v2(h6) == 2),
             sum(1 for _, _, _, h6 in sel if v2(h6) >= 3),
             sum(1 for _, _, _, h6 in sel if h6 % 3 == 0)))
    A("")
    A("Кандидаты-закономерности (число нарушений на всех p < 5000):")
    A("")
    big_rules = [
        ("2 | h3 (всюду)", lambda c, h3, h6: h3 % 2 == 0),
        ("4 | h6 (всюду)", lambda c, h3, h6: h6 % 4 == 0),
        ("p ≡ 5 (mod 12) ⟹ v2(h3) = 1", lambda c, h3, h6: c != 5 or v2(h3) == 1),
        ("p ≡ 7 (mod 12) ⟹ v2(h3) = 2", lambda c, h3, h6: c != 7 or v2(h3) == 2),
        ("p ≡ 1 (mod 12) ⟹ 4 | h3", lambda c, h3, h6: c != 1 or h3 % 4 == 0),
        ("p ≡ 11 (mod 12) ⟹ 4 | h3", lambda c, h3, h6: c != 11 or h3 % 4 == 0),
        ("p ≡ 5 (mod 12) ⟹ v2(h6) = 2", lambda c, h3, h6: c != 5 or v2(h6) == 2),
        ("p ≡ 11 (mod 12) ⟹ 8 | h6", lambda c, h3, h6: c != 11 or h6 % 8 == 0),
    ]
    for name, pred in big_rules:
        bad = [p for (p, c, h3, h6) in rows_big if not pred(c, h3, h6)]
        A("- %s: нарушений %d%s"
          % (name, len(bad),
             (", примеры: " + ", ".join(map(str, bad[:8]))) if bad else ""))
    A("")

    A("## 5. Делимости (genus-теория и 3 | h)")
    A("")
    viol_4_h6 = [r["p"] for r in rows if r["h6"] % 4]
    viol_2_h3 = [r["p"] for r in rows if r["h3"] % 2]
    viol_4_h3_3mod4 = [r["p"] for r in rows if r["pm12"] in (7, 11) and r["h3"] % 4]
    cnt_4_h3_1mod4 = sum(1 for r in rows if r["pm12"] in (1, 5) and r["h3"] % 4 == 0)
    cnt_8_h3 = sum(1 for r in rows if r["h3"] % 8 == 0)
    cnt_16_h3 = sum(1 for r in rows if r["h3"] % 16 == 0)
    cnt_8_h6 = sum(1 for r in rows if r["h6"] % 8 == 0)
    cnt_16_h6 = sum(1 for r in rows if r["h6"] % 16 == 0)
    A("- **4 | h(−6p)** (D6 = −24p, t = 3 простых дискриминантных множителя "
      "⟹ 2^{t−1} = 4 | h): нарушений **%d**" % len(viol_4_h6))
    A("- **2 | h(−3p)**: нарушений **%d** (t = 2 при p≡1 mod4 ⟹ 2|h; t = 3 при "
      "p≡3 mod4 ⟹ 4|h)" % len(viol_2_h3))
    A("- **4 | h(−3p) при p ≡ 3 (mod 4)**: нарушений **%d**; "
      "лишние 4 | h(−3p) при p ≡ 1 (mod 4): **%d** из %d"
      % (len(viol_4_h3_3mod4), cnt_4_h3_1mod4,
         sum(1 for r in rows if r["pm12"] in (1, 5))))
    A("- #8 | h(−3p): %d / %d; #16 | h(−3p): %d" % (cnt_8_h3, len(rows), cnt_16_h3))
    A("- #8 | h(−6p): %d / %d; #16 | h(−6p): %d" % (cnt_8_h6, len(rows), cnt_16_h6))
    A("")
    p3_by_class = {c: [r["p"] for r in rows if r["pm12"] == c and r["h3"] % 3 == 0]
                   for c in (1, 5, 7, 11)}
    A("**3 | h(−3p)** по классам p mod 12:")
    A("")
    A("| p%12 | n | #3\\|h3 | p (первые 30) |")
    A("|---:|---:|---:|---|")
    for c in (1, 5, 7, 11):
        sel = [r for r in rows if r["pm12"] == c]
        lst = p3_by_class[c]
        A("| %d | %d | %d | %s |" % (c, len(sel), len(lst),
          ", ".join(map(str, lst[:30])) + (" …" if len(lst) > 30 else "")))
    A("")
    p3_by_p3 = {1: [], 2: []}
    for r in rows:
        if r["h3"] % 3 == 0:
            p3_by_p3[1 if r["p"] % 3 == 1 else 2].append(r["p"])
    A("- 3 | h(−3p) среди p ≡ 1 (mod 3): %d; среди p ≡ 2 (mod 3): %d."
      % (len(p3_by_p3[1]), len(p3_by_p3[2])))
    if p3_by_p3[2]:
        A("  p ≡ 2 (mod 3) с 3 | h3: %s" % p3_by_p3[2])
    A("")
    p6_div3 = [r["p"] for r in rows if r["h6"] % 3 == 0]
    both = [r["p"] for r in rows if r["h6"] % 3 == 0 and r["h3"] % 3 == 0]
    only6 = [r["p"] for r in rows if r["h6"] % 3 == 0 and r["h3"] % 3 != 0]
    A("- **3 | h(−6p)**: %d случаев; пересечение с 3|h3: %d; только h6: %d"
      % (len(p6_div3), len(both), len(only6)))
    A("  p с 3|h(−6p): %s" % (", ".join(map(str, p6_div3[:60]))
                              + (" …" if len(p6_div3) > 60 else "")))
    A("")

    # ---------------- 6. 4p = A^2 + 27 B^2 ----------------
    A("## 6. 3 | h(−3p) и представление 4p = A² + 27B² (p ≡ 1 mod 3)")
    A("")
    rep_rows = []
    for r in rows:
        p = r["p"]
        if p % 3 != 1:
            continue
        reps = []
        B = 1
        while 27 * B * B < 4 * p:
            A2 = 4 * p - 27 * B * B
            Ab = isqrt(A2)
            if Ab * Ab == A2:
                reps.append((Ab, B))
            B += 1
        rep_rows.append((p, r["h3"], reps))
    A("Найдено представлений 4p = A² + 27B² (A>0, B>0): "
      "всего %d p; без представления: %s"
      % (sum(1 for _, _, reps in rep_rows if reps),
         [p for p, _, reps in rep_rows if not reps]))
    A("")
    A("| p | h3 | h3 mod 3 | представления (A,B) | 3\\|B хотя бы в одном |")
    A("|---:|---:|---:|---|---|")
    for p, h3, reps in rep_rows:
        eb = any(b % 3 == 0 for _, b in reps)
        A("| %d | %d | %d | %s | %s |" % (p, h3, h3 % 3,
          ", ".join("(%d,%d)" % (a, b) for a, b in reps), "да" if eb else "нет"))
    A("")
    cnt_A_div3 = sum(1 for _, _, reps in rep_rows for a, _ in reps if a % 3 == 0)
    A("Замечание: 3|A невозможно — A² ≡ 4p ≡ 1 (mod 3) (подтверждено: "
      "%d представлений с 3|A); все A ≡ ±1 (mod 3)." % cnt_A_div3)
    A("")
    rules = [
        ("3|h3 ⟺ ∃(A,B): 3|B", lambda p, reps: any(b % 3 == 0 for _, b in reps)),
        ("3|h3 ⟺ ∀(A,B): 3|B", lambda p, reps: all(b % 3 == 0 for _, b in reps)),
        ("3|h3 ⟺ 3|B в представлении с min B",
         lambda p, reps: min(b for _, b in reps) % 3 == 0),
        ("3|h3 ⟺ ∃(A,B): 3|A", lambda p, reps: any(a % 3 == 0 for a, _ in reps)),
        ("3|h3 ⟺ A ≡ B (mod 3)",
         lambda p, reps: all((a - b) % 3 == 0 for a, b in reps)),
        ("3|h3 ⟺ 2 — кубический вычет mod p",
         lambda p, reps: pow(2, (p - 1) // 3, p) == 1),
        ("3|h3 ⟺ 3 — кубический вычет mod p",
         lambda p, reps: pow(3, (p - 1) // 3, p) == 1),
        ("3|h3 ⟺ 5 — кубический вычет mod p",
         lambda p, reps: pow(5, (p - 1) // 3, p) == 1),
    ]
    for name, pred in rules:
        ok = sum(1 for p, h3, reps in rep_rows
                 if bool(reps and pred(p, reps)) == (h3 % 3 == 0))
        mism = [(p, h3, reps) for p, h3, reps in rep_rows
                if bool(reps and pred(p, reps)) != (h3 % 3 == 0)]
        A("Правило «%s»: совпадений %d / %d; расхождения: %s"
          % (name, ok, len(rep_rows), mism[:6] if mism else "нет"))
    A("")

    # ---------------- 7. сравнение с h(-p) ----------------
    A("## 7. Сравнение с h(−p) (и h(−2p))")
    A("")
    known_hminus = load_hminus_known()
    n_known = 0
    bad_known = []
    for r in rows:
        if r["p"] in known_hminus and r["p"] < 1000:
            n_known += 1
            if known_hminus[r["p"]] != r["h1"]:
                bad_known.append((r["p"], r["h1"], known_hminus[r["p"]]))
    A("Сверка h(−p) с таблицей проекта `hminus_table.py` (KNOWN, p ≡ 3 mod 4): "
      "проверено %d значений, расхождений **%d**%s"
      % (n_known, len(bad_known), bad_known[:5] if bad_known else ""))
    A("")
    rels = [
        ("h6 = 2·h3", lambda r: r["h6"] == 2 * r["h3"]),
        ("h6 = 4·h3", lambda r: r["h6"] == 4 * r["h3"]),
        ("h6 = 4·h1", lambda r: r["h6"] == 4 * r["h1"]),
        ("h6 = 2·h2", lambda r: r["h6"] == 2 * r["h2"]),
        ("h6 = 4·h2", lambda r: r["h6"] == 4 * r["h2"]),
        ("h6 = 8·h1", lambda r: r["h6"] == 8 * r["h1"]),
        ("h3 = 2·h1", lambda r: r["h3"] == 2 * r["h1"]),
        ("h3 = h1", lambda r: r["h3"] == r["h1"]),
        ("h3 = 2·h2", lambda r: r["h3"] == 2 * r["h2"]),
        ("h3 = h2", lambda r: r["h3"] == r["h2"]),
        ("h3 > h1", lambda r: r["h3"] > r["h1"]),
        ("h6 > h3", lambda r: r["h6"] > r["h3"]),
        ("h1 | h6", lambda r: r["h6"] % r["h1"] == 0),
        ("h1 | h3", lambda r: r["h3"] % r["h1"] == 0),
        ("h3 | h6", lambda r: r["h6"] % r["h3"] == 0),
        ("h2 | h6", lambda r: r["h6"] % r["h2"] == 0),
    ]
    A("| кандидат-соотношение | выполнено | примеры p |")
    A("|---|---:|---|")
    for name, pred in rels:
        hits = [r["p"] for r in rows if pred(r)]
        A("| %s | %d / %d | %s |" % (name, len(hits), len(rows),
          ", ".join(map(str, hits[:12])) + (" …" if len(hits) > 12 else "")))
    A("")
    A("Отношения h6/h3 (целые значения), h3/h1 (целые значения):")
    from collections import Counter
    c63 = Counter(r["h6"] // r["h3"] for r in rows if r["h6"] % r["h3"] == 0)
    c31 = Counter(r["h3"] // r["h1"] for r in rows if r["h3"] % r["h1"] == 0)
    A("- h6/h3: %s" % dict(sorted(c63.items())))
    A("- h3/h1: %s" % dict(sorted(c31.items())))
    A("")

    # ---------------- 8. Гауссовы суммы ----------------
    A("## 8. Гауссовы суммы τ(χ_{D3}), τ(χ_{D6}): ориентация")
    A("")
    A("Конвенция: τ(χ) = Σ_{a mod N} χ(a)·e^{2πi a/N}, N = |D|. Ожидание: "
      "τ = ±i·√N (χ нечётный, χ² = 1); проверяем |τ|² = N и знак.")
    A("")
    A("| p | D3 | τ(χ_{D3})/(i√\\|D3\\|) | D6 | τ(χ_{D6})/(i√\\|D6\\|) |")
    A("|---:|---:|---:|---:|---:|")
    for p in (5, 7, 13, 19, 31, 71, 149, 233):
        D3 = field_disc(3 * p)
        D6 = field_disc(6 * p)
        vals = []
        for D in (D3, D6):
            chi = character_table(D, spf)
            tau = gauss_sum(D, chi)
            vals.append(tau / (1j * math.sqrt(-D)))
        A("| %d | %d | %+.6f%+.6fi | %d | %+.6f%+.6fi |"
          % (p, D3, vals[0].real, vals[0].imag, D6, vals[1].real, vals[1].imag))
    A("")

    # ---------------- 9. примеры ----------------
    A("## 9. Контрольные примеры (сверка с girstmair_b24_check.md)")
    A("")
    A("| p | p mod 4 | (h(−p), h(−2p), h(−3p), h(−6p)) | (D1,D2,D3,D6) |")
    A("|---:|---:|---|---|")
    for p in (5, 7, 19, 23, 71, 149, 233):
        r = next((r for r in rows if r["p"] == p), None)
        if r is None:
            continue
        A("| %d | %d | (%d, %d, %d, %d) | (%d,%d,%d,%d) |"
          % (p, p % 4, r["h1"], r["h2"], r["h3"], r["h6"],
             r["D1"], r["D2"], r["D3"], r["D6"]))
    A("")
    A("Проверки против данных проекта (вычислено в этом же прогоне):")
    A("")
    expects = [
        (71, "h = (h(−p),h(−2p),h(−3p),h(−6p)) = (7,4,8,24) [girstmair_b24_check.md]",
         lambda r: (r["h1"], r["h2"], r["h3"], r["h6"]) == (7, 4, 8, 24)),
        (149, "(h(−3p),h(−p),h(−2p),h(−6p)) = (14,14,6,28) [girstmair_b24_check.md]",
         lambda r: (r["h3"], r["h1"], r["h2"], r["h6"]) == (14, 14, 6, 28)),
        (233, "h(−3p) = 10 [girstmair_variance_check.md, бонус b = 15]",
         lambda r: r["h3"] == 10),
        (19, "h(−2p) = 6 [Lean: K2pFinal.classNumber_K2P_nineteen]",
         lambda r: r["h2"] == 6),
        (23, "h(−2p) = 4 [OCTAL_CONDUIT_PLAN, витрина Th.3]",
         lambda r: r["h2"] == 4),
    ]
    for p, name, pred in expects:
        r = next(r for r in rows if r["p"] == p)
        A("- p = %d: %s — **%s**" % (p, name, "OK" if pred(r) else "РАСХОЖДЕНИЕ"))
    A("")
    A("Время прогона: %.1f c" % (time.time() - t0))

    text = "\n".join(L) + "\n"
    print(text)
    if len(sys.argv) > 1:
        out = sys.argv[1]
        with open(out, "w", encoding="utf-8") as f:
            f.write(text)
        print("(записано: %s)" % out)


if __name__ == "__main__":
    main()
