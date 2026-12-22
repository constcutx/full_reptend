#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gp_beautiful.py — GP2: «красивые» разложения 1/p в геометрическую прогрессию (p < 60).

Продолжение GP1 (gp_142857_check.py). Класс разложений:

    1/p = Σ_{k≥0} A·r^k / 10^{t(k+1)}   ⟺   10^t − r = A·p,   1 ≤ r < 10^t, A ≥ 1.

Сумма ряда равна A/(10^t − r) (бесконечная геом. прогрессия со знаменателем q = r/10^t).

Скрипт:
  §1  ВСЕ решения для простых p < 60, t = 1..6: счётчики #(p,t) = ⌊(10^t−1)/p⌋,
      полный перебор r (t ≤ 5) и выборочная проверка (t = 6).
  §2  «Красивые» разложения: критерий красоты score = (число цифр A) + t + (число цифр r),
      тай-брейк — меньший r, затем меньший A; оптимум по каждому p и ТОП-15.
  §3  Специальные подмножества: r = 1 (периоды, t кратно T = ord_p(10)), r = 2
      («удвоения»), все r ≤ 9, A = 1, A = r (база p+1), A = r·p (Рамануджан–Нагель);
      карта min t для r = 1..9 — связь окна t с периодом T.
  §4  Двухпрогрессионные разложения 1/p = A1/(10^t1−r1) + A2/(10^t2−r2) для p < 30:
      лемма p | (10^t1−r1)(10^t2−r2), ограниченный перебор, лучшие примеры.
  §5  Лист ath/docs/final/wnw/visuals/vis_gp_best.png — «лестницы» лучших 6 разложений.

Запуск:  python3.14 ath/research/gp_beautiful.py   (matplotlib нужен только для §5)
"""
from __future__ import annotations

import time
from bisect import insort
from fractions import Fraction
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"
OUT_PNG = OUT_DIR / "vis_gp_best.png"
SEP = "=" * 100


def section(n, title):
    print()
    print(SEP)
    print(f"§{n}. {title}")
    print(SEP)


def primes_upto(n):
    isp = [True] * (n + 1)
    isp[0] = isp[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if isp[i]:
            for j in range(i * i, n + 1, i):
                isp[j] = False
    return [i for i, v in enumerate(isp) if v]


def ord_mod(b, p):
    """min t ≥ 1: b^t ≡ 1 (mod p); p простое, gcd(b, p) = 1."""
    x = 1 % p
    for t in range(1, p + 1):
        x = x * b % p
        if x == 1:
            return t
    raise ValueError((b, p))


def min_t_residue(p, r, tmax):
    """min t ≥ 1: 10^t ≡ r (mod p); None, если не найдено до tmax."""
    x = 1 % p
    for t in range(1, tmax + 1):
        x = x * 10 % p
        if x == r:
            return t
    return None


def dg(n):
    """число десятичных цифр."""
    return len(str(n))


def ser(p, t, r, A):
    """Запись «1/p = Σ A·r^k/10^{t(k+1)}» (с упрощениями A = 1 или r = 1)."""
    if A == 1 and r == 1:
        return f"1/{p} = Σ 1/10^{{{t}(k+1)}}"
    if A == 1:
        return f"1/{p} = Σ {r}^k/10^{{{t}(k+1)}}"
    if r == 1:
        return f"1/{p} = Σ {A}/10^{{{t}(k+1)}}"
    return f"1/{p} = Σ {A}·{r}^k/10^{{{t}(k+1)}}"


def blk(t, r, A):
    """Запись блока ряда «Σ A·r^k/10^{t(k+1)}» (без левой части)."""
    if A == 1 and r == 1:
        return f"Σ 1/10^{{{t}(k+1)}}"
    if A == 1:
        return f"Σ {r}^k/10^{{{t}(k+1)}}"
    if r == 1:
        return f"Σ {A}/10^{{{t}(k+1)}}"
    return f"Σ {A}·{r}^k/10^{{{t}(k+1)}}"


PRIMES_ALL = primes_upto(59)                       # 2, 3, 5, 7, ..., 59 (17 простых)
PRIMES15 = [p for p in PRIMES_ALL if p not in (2, 5)]   # 15 простых, p ∤ 10
TMAX = 6


# ============================================================================ §1
def sec1_counts():
    section(1, "ВСЕ решения 1/p = A/(10^t − r) ⟺ 10^t − r = p·A  (простые p < 60, t = 1..6)")

    print("Для фиксированных (p, t): A = 1..Amax, r = 10^t − p·A,  Amax = ⌊(10^t−1)/p⌋ = ⌊10^t/p⌋.")
    print("Каждое решение проверяется точной дробью: Fraction(A, 10^t−r) == Fraction(1, p).")
    print()

    counts = {}
    total = 0
    for p in PRIMES_ALL:
        cnt = [(10 ** t - 1) // p for t in range(1, TMAX + 1)]
        counts[p] = cnt
        total += sum(cnt)

    print("ЧИСЛО РЕШЕНИЙ #(p,t) = ⌊(10^t−1)/p⌋:")
    hdr = "   p  |" + "".join(f"{'t=' + str(t):>10}" for t in range(1, TMAX + 1)) + " |    сумма"
    print(hdr)
    print("  ----+" + "-" * (10 * TMAX + 1 + 9))
    for p in PRIMES_ALL:
        row = f"  {p:3d}  |" + "".join(f"{c:>10d}" for c in counts[p])
        print(row + f" | {sum(counts[p]):8d}")
    print("  ----+" + "-" * (10 * TMAX + 1 + 9))
    col = [sum(counts[p][t] for p in PRIMES_ALL) for t in range(TMAX)]
    print("  Σ    |" + "".join(f"{c:>10d}" for c in col) + f" | {total:8d}")
    print(f"  ВСЕГО решений (17 простых × t = 1..6): {total}")
    print("  (наибольший вклад — p = 2: " + f"{sum(counts[2])}, p = 3: {sum(counts[3])}, "
          f"p = 5: {sum(counts[5])})")

    # --- полный перебор r: t ≤ 5 -------------------------------------------------
    print()
    print("ПОЛНЫЙ ПЕРЕБОР r = 1..10^t−1 (проверка полноты), t ≤ 5, все p:")
    t0 = time.time()
    for p in PRIMES_ALL:
        for t in range(1, TMAX):
            base = 10 ** t
            brute = 0
            for r in range(1, base):
                if (base - r) % p == 0:
                    A = (base - r) // p
                    assert A >= 1 and base - r == p * A
                    assert Fraction(A, base - r) == Fraction(1, p)
                    brute += 1
            assert brute == counts[p][t - 1], (p, t, brute)
    print(f"  OK: для всех 17 простых, t ≤ 5 найдено ровно ⌊(10^t−1)/p⌋ решений "
          f"(время перебора {time.time() - t0:.1f} с).")

    # --- t = 6: счёт + выборочные проверки ---------------------------------------
    import random
    rng = random.Random(20260913)
    nchk = 0
    for p in PRIMES_ALL:
        base = 10 ** TMAX
        Amax = (base - 1) // p
        for _ in range(400):
            A = rng.randint(1, Amax)
            r = base - p * A
            assert 1 <= r < base
            assert Fraction(A, base - r) == Fraction(1, p)
            nchk += 1
    print(f"  t = 6: счёт по формуле ⌊(10^6−1)/p⌋; выборочно проверено {nchk} случайных пар (A, r) — все OK.")

    # --- канонические решения (r = 10^t mod p, A = ⌊10^t/p⌋) ----------------------
    print()
    print("КАНОНИЧЕСКИЕ решения (минимальный r = 10^t mod p при данном t; A = ⌊10^t/p⌋):")
    for p in PRIMES15:
        parts = []
        for t in range(1, TMAX + 1):
            base = 10 ** t
            if base <= p:
                parts.append(f"t={t}: —")
                continue
            A, r = base // p, base % p
            assert p * A + r == base and Fraction(A, base - r) == Fraction(1, p)
            parts.append(f"t={t}: (A={A}, r={r})")
        print(f"  p={p:3d}: " + " · ".join(parts))
    print("  (у p = 2, 5 тоже есть решения: 10^t − r = p·A при любом A ≤ (10^t−1)/p,")
    print("   например 1/2 = Σ 4·2^k/10^{k+1}, 1/5 = Σ 5^k/10^{k+1} — но десятичные дроби конечны.)")
    print("  Каноническое A_t = ⌊10^t/p⌋ — первые t цифр периода; r_t — остаток деления в столбик.")


# ============================================================================ §2
def sec2_beauty():
    section(2, "«КРАСИВЫЕ» разложения: score = цифры(A) + t + цифры(r); тай-брейк r, затем A")

    print("Критерий красоты (наш выбор, обсуждается в отчёте):")
    print("  score(p; t, A, r) = число цифр A + t + число цифр r;  меньше = проще запись.")
    print("  Тай-брейк: меньший r (быстрее сходимость), затем меньший A.")
    print("  Полнота: если A ≥ 1000 (4+ цифры), то score ≥ 4 + 1 + 1 = 6; но у каждого p<60")
    print("  оптимум ≤ 5 (проверяется ниже), поэтому перебора A ≤ 999 достаточно.")
    print("  ВНИМАНИЕ: чистая лексикографика (цифры A, затем t, затем r) вырождается —")
    print("  у всех p ≥ 11 побеждает A = 1, t = 2, r = 10² − p (например 1/11 = Σ 89^k/100^{k+1}),")
    print("  а член с максимальным r даёт медленную сходимость; компромисс по всем трём — ниже.")

    best = {}
    all_le5 = {}
    for p in PRIMES_ALL:
        cands = []
        le5 = []
        for t in range(1, TMAX + 1):
            base = 10 ** t
            Amax = min((base - 1) // p, 999)
            for A in range(1, Amax + 1):
                r = base - p * A
                sc = dg(A) + t + dg(r)
                cands.append((sc, r, A, t))
                if sc <= 5:
                    le5.append((sc, t, A, r))
        cands.sort()
        best[p] = cands[0]
        all_le5[p] = sorted(le5)
        assert best[p][0] <= 5, (p, best[p])

    print()
    print("ЛУЧШЕЕ по каждому простому p < 60 (score, t, A, r, q = r/10^t):")
    for p in PRIMES_ALL:
        sc, r, A, t = best[p]
        q = f"{r}/{10 ** t}"
        note = ""
        if r == 1:
            note = "r=1 — блоки повторяются"
        elif r == 2:
            note = "r=2 — удвоения!"
        elif A == r:
            note = "A=r — база p+1"
        print(f"  p={p:3d}: score={sc}  t={t}  A={A:<6d} r={r:<4d} q={q:<10s} | {ser(p, t, r, A)}"
              + (f"   [{note}]" if note else ""))
    print()
    print("Все решения со score ≤ 5 по каждому p (может быть несколько равных по красоте):")
    for p in PRIMES_ALL:
        lst = all_le5[p]
        s = " · ".join(f"(t={t}, A={A}, r={r})" for _, t, A, r in lst)
        print(f"  p={p:3d}: {s}")

    # ---------------- ТОП-15 (по простым p < 60, p ∤ 10) -------------------------
    print()
    print("ТОП-15 «красивых» разложений (по одному лучшему на каждое простое p < 60, p ∤ 10,")
    print("отсортировано по score → r → A):")
    rows = []
    for p in PRIMES15:
        sc, r, A, t = best[p]
        rows.append((sc, r, A, p, t))
    rows.sort()
    print("   #  |  p  | t |  r |      A | q = r/10^t | score | запись")
    print("  ----+-----+---+----+--------+------------+-------+-------------------------------------")
    for i, (sc, r, A, p, t) in enumerate(rows, 1):
        print(f"  {i:2d}  | {p:3d} | {t} | {r:2d} | {A:6d} | {r}/{10 ** t:<8} |   {sc}   | {ser(p, t, r, A)}")
    print()
    print("Замечание: у p = 2 и p = 5 лучшие (тем же критерием):")
    for p in (2, 5):
        sc, r, A, t = best[p]
        print(f"    p={p}: score={sc}, t={t}, A={A}, r={r} → {ser(p, t, r, A)}")

    print()
    print("Проверка топ-15 точными дробями (A/(10^t−r) == 1/p) и сравнение с альтернативами:")
    for sc, r, A, p, t in rows:
        assert Fraction(A, 10 ** t - r) == Fraction(1, p), (p, t, A, r)
    print("  все 15 — OK.")
    print("  Скорость сходимости: ошибка после K+1 членов = q^{K+1}/p, т.е. "
          "−log10 q знаков за один член ряда.")
    for sc, r, A, p, t in rows:
        import math
        print(f"    p={p:3d}: q = {r}/{10 ** t} = {r / 10 ** t:.4g}  →  "
              f"{math.log10(10 ** t / r):.3g} знака за член")

    return rows


# ============================================================================ §3
def sec3_special():
    section(3, "СПЕЦИАЛЬНЫЕ ПОДМНОЖЕСТВА и связь окна t с периодом T = ord_p(10)")

    # --- T для всех p -----------------------------------------------------------
    T = {p: ord_mod(10, p) for p in PRIMES15}
    print("Периоды T = ord_p(10) = длина периода 1/p:")
    print("  " + " · ".join(f"p={p}: T={T[p]}" for p in PRIMES15))

    # --- r = 1 (периоды; t кратно T) --------------------------------------------
    print()
    print("СЛУЧАЙ r = 1: 10^t ≡ 1 (mod p) ⟺ T | t; A = (10^t−1)/p — повтор блока-периода")
    print("(1/p = 0.(A) в обычной записи; t-значный блок повторяется буквально):")
    for p in PRIMES15:
        tt = [t for t in range(1, TMAX + 1) if T[p] <= t and t % T[p] == 0]
        if tt:
            items = ", ".join(f"t={t} (A={(10 ** t - 1) // p})" for t in tt)
            print(f"  p={p:3d} (T={T[p]:2d}): {items}")
        else:
            print(f"  p={p:3d} (T={T[p]:2d}): в окне t ≤ 6 нет (T > 6)")
    print("  Сводка: r = 1 при t ≤ 6 возможно ровно у p = 3 (T=1), 7 (6), 11 (2), 13 (6), 37 (3), 41 (5).")

    # --- r = 2 (удвоения) --------------------------------------------------------
    print()
    print("СЛУЧАЙ r = 2 («удвоения»: множитель на каждом шаге ×2): min t с 10^t ≡ 2 (mod p):")
    two = {}
    for p in PRIMES15:
        t = min_t_residue(p, 2, p - 1)
        two[p] = t
        if t and t <= TMAX:
            A = (10 ** t - 2) // p
            assert Fraction(A, 10 ** t - 2) == Fraction(1, p)
            print(f"  p={p:3d}: t={t} (≤6), A={A} → {ser(p, t, 2, A)}")
        elif t:
            print(f"  p={p:3d}: t={t} (>6, вне окна)")
        else:
            print(f"  p={p:3d}: нет (2 ∉ ⟨10⟩ mod p)")

    # --- таблица min t для r = 1..9 ---------------------------------------------
    print()
    print("КАРТА min t для малых r: строка p, столбцы r = 1..9 (в скобках — значение A = (10^t−r)/p")
    print("для t ≤ 6; «—» = не существует, «>6» = существует, но дольше окна):")
    print("   p  |  T |" + "".join(f"{'r=' + str(r):>9}" for r in range(1, 10)))
    W = 9
    for p in PRIMES15:
        cells = []
        for r in range(1, 10):
            t = T[p] if r == 1 else min_t_residue(p, r, p - 1)
            if t is None:
                s = "—"
            elif t > TMAX:
                s = ">6"
            else:
                A = (10 ** t - r) // p
                s = f"{t}({A})"
            cells.append(f"{s:>{W}}")
        print(f"  {p:3d} | {T[p]:2d} |" + "".join(cells))
    print("  Для полного рептенда (T = p−1) отображение t ↦ r_t = 10^t mod p — биекция t ↔ r:")
    print("  каждый остаток r ∈ 1..p−1 встречается ровно на одном t, t = дискретный логарифм r по базе 10.")
    print("  Полный рептенд среди p < 60: 7, 17, 19, 23, 29, 47, 59.")

    # --- все решения с r ≤ 9 (t ≤ 6) --------------------------------------------
    print()
    print("ВСЕ решения с r ≤ 9 (быстрая сходимость), p < 60, t ≤ 6:")
    small = []
    for p in PRIMES_ALL:
        for t in range(1, TMAX + 1):
            base = 10 ** t
            for r in range(1, 10):
                if (base - r) % p == 0:
                    A = (base - r) // p
                    if A >= 1:
                        assert Fraction(A, base - r) == Fraction(1, p)
                        small.append((p, t, r, A))
    perp = {}
    for (p, t, r, A) in small:
        perp.setdefault(p, []).append((t, r, A))
    for p in PRIMES_ALL:
        lst = perp.get(p, [])
        s = " · ".join(f"(t={t}, r={r}, A={A})" for t, r, A in sorted(lst))
        print(f"  p={p:3d}: {s}" if lst else f"  p={p:3d}: —")
    print(f"  ВСЕГО решений с r ≤ 9: {len(small)} (у 8 простых из GP1 было 27; здесь 17 простых).")
    print("  Среди них «одноцифровые» (A ≤ 9): "
          + ", ".join(f"1/{p} при t={t}" for (p, t, r, A) in small if A <= 9) + ".")

    # --- A = 1 ------------------------------------------------------------------
    print()
    print("СЛУЧАЙ A = 1 (ряд начинается с 1/10^t; r = 10^t − p, минимальное t с 10^t > p):")
    for p in PRIMES15:
        t = 1
        while 10 ** t <= p:
            t += 1
        r = 10 ** t - p
        assert Fraction(1, 10 ** t - r) == Fraction(1, p)
        print(f"  p={p:3d}: t={t}, r={r:<8d} → {ser(p, t, r, 1)}")
    print("  (r получается большим — ряд сходится медленно; красиво лишь в сочетании с малым t.)")

    # --- A = r (база p+1) --------------------------------------------------------
    print()
    print("СЛУЧАЙ A = r (члены ряда: (A/10^t)^{k+1}; 1/p = 0.(1) в базе p+1):")
    print("  условие 10^t − A = p·A ⟺ 10^t = (p+1)·A:")
    for p in PRIMES15 + [2, 5]:
        for t in range(1, TMAX + 1):
            base = 10 ** t
            if base % (p + 1) == 0:
                A = base // (p + 1)
                r = A
                assert base - r == p * A and Fraction(A, base - r) == Fraction(1, p)
                print(f"  p={p:3d}, t={t}: A = r = {A:<8d} → {ser(p, t, r, A)}   "
                      f"(1/{p} = 0.(1) в базе {p + 1})")
    print("  Только p+1 ∈ {4, 8, 20, 32}: p = 3 (база 4), 7 (база 8), 19 (база 20), 31 (база 32);")
    print("  остальным p+1 ∤ 10^t ни при каком t ≤ 6.")

    # --- A = r·p (Рамануджан–Нагель) ---------------------------------------------
    print()
    print("СЛУЧАЙ A = r·p (условие 10^t = r·(p²+1); именно тогда 10-адическое зеркало точно; GP1 §4):")
    for p in PRIMES_ALL:
        for t in range(1, TMAX + 1):
            base = 10 ** t
            if base % (p * p + 1) == 0:
                r = base // (p * p + 1)
                A = r * p
                assert base - r == p * A and Fraction(A, base - r) == Fraction(1, p)
                print(f"  p={p:3d}, t={t}: r={r}, A={A} → {ser(p, t, r, A)}")
    print("  Среди p < 60, t ≤ 6: (p, t, r, A) = (2, 1, 2, 4), (3, 1, 1, 3), (7, 2, 2, 14) —")
    print("  ровно три; GP1 нашёл (7, 2, 2, 14), расширение добавляет p = 2 и p = 3.")


# ============================================================================ §4
def sec4_two_blocks():
    section(4, "ДВУХПРОГРЕССИОННЫЕ: 1/p = A1/(10^t1−r1) + A2/(10^t2−r2)  (p < 30, ограниченный перебор)")

    print("Лемма. Если 1/p = A1/D1 + A2/D2 (D_i = 10^t_i − r_i, p простое), то p | D1·D2.")
    print("  Доказательство: p(A1·D2 + A2·D1) = D1·D2 (умножили на p·D1·D2) ⇒ p | D1·D2. ∎")
    print("  Следствие: в любой двухблочной записи хотя бы один знаменатель D_i = p·m делится на p,")
    print("  т.е. один из блоков сам «выровнен по p». Это позволяет упорядочить перебор:")
    print("  перебираем выровненный блок D1 = p·m и для каждого решаем задачу о втором блоке:")
    print("  1/p − A1/(p·m) = (m−A1)/(p·m) = c/d (сократили); второй блок A2/(10^t2−r2) = c/d существует")
    print("  ⟺ 10^t2 − r2 = m2·d, A2 = m2·c, m2 ≥ 1, m2·d ≤ 10^t2−1.")
    print()
    print("Границы перебора: p < 30; выровненный блок: t1 ≤ 6, r1 ≤ 999, A1 ≤ 99;")
    print("второй блок: t2 ≤ 6; в отбор идут A2 ≤ 9999, r2 ≤ 9999. Каждый найденный пример")
    print("проверяется точной суммой Fraction, и проверяется лемма p | D1·D2.")

    P2 = primes_upto(29)          # 2, 3, 5, 7, 11, 13, 17, 19, 23, 29
    A1_MAX, A2_MAX, R1_MAX, R2_MAX = 99, 9999, 999, 9999

    summary = {}
    for p in P2:
        top = []      # отсортированный список (key, seq), все пары
        nttop = []    # только нетривиальные пары (разные (t, r) у блоков)
        ctop = []     # кросс-оконные пары (t1 ≠ t2)
        recs = {}
        seq = 0
        scanned = hits = 0
        for t1 in range(1, TMAX + 1):
            base1 = 10 ** t1
            mmax = (base1 - 1) // p
            # r1 = base1 − p·m ≤ R1_MAX  ⟺  m ≥ (base1 − R1_MAX)/p
            mmin = 2 if base1 <= R1_MAX else max(2, -((R1_MAX - base1) // p))
            for m in range(mmin, mmax + 1):
                r1 = base1 - p * m
                assert 1 <= r1 < base1
                A1top = A1_MAX if A1_MAX < m - 1 else m - 1
                for A1 in range(1, A1top + 1):
                    scanned += 1
                    c0 = m - A1
                    g = gcd(c0, p * m)
                    c, d = c0 // g, p * m // g
                    for t2 in range(1, TMAX + 1):
                        base2 = 10 ** t2
                        kmax = (base2 - 1) // d
                        if kmax < 1:
                            continue
                        hits += 1
                        variants = [(c, base2 - d, "min A2")]                 # m2 = 1
                        m2b = min(kmax, max(1, A2_MAX // c))
                        if m2b != 1:
                            variants.append((m2b * c, base2 - m2b * d, "min r2"))
                        if base2 == base1 and 2 <= g <= kmax and g != m2b and g * c <= A2_MAX:
                            variants.append((g * c, r1, "тот же блок"))     # тривиальное разбиение
                        for A2, r2, tag in variants:
                            if not (1 <= r2 < base2 and A2 <= A2_MAX):
                                continue
                            D2 = base2 - r2
                            # точная (целочисленная) проверка A1/D1 + A2/D2 = 1/p:
                            if p * (A1 * D2 + A2 * (base1 - r1)) != (base1 - r1) * D2:
                                continue                                  # защита от ошибок вывода
                            key = (max(dg(A1), dg(A2)), max(t1, t2), max(dg(r1), dg(r2)),
                                   r1 + r2, A1 + A2, t2)
                            seq += 1
                            recs[seq] = (t1, A1, r1, t2, A2, r2, tag)
                            insort(top, (key, seq))
                            if len(top) > 12:
                                top.pop()
                            if (t1, r1) != (t2, r2):          # нетривиальная пара (разные окна/множители)
                                insort(nttop, (key, seq))
                                if len(nttop) > 6:
                                    nttop.pop()
                            if t1 != t2:                      # кросс-оконная пара
                                insort(ctop, (key, seq))
                                if len(ctop) > 4:
                                    ctop.pop()
        summary[p] = (scanned, hits, top, nttop, ctop, recs)
        print(f"  p={p:3d}: просканировано (t1,m,A1) = {scanned:>9d}; "
              f"решений (t1,m,A1,t2) = {hits:>9d}")

    print()
    print("КРОСС-ОКОННЫЕ примеры (t1 ≠ t2 — разные окна у блоков), по каждому p:")
    for p in P2:
        scanned, hits, top, nttop, ctop, recs = summary[p]
        print(f"  --- p={p} ---")
        if not ctop:
            print("    (нет в рамках перебора)")
        shown = set()
        n = 0
        for key, sq in ctop:
            t1, A1, r1, t2, A2, r2, tag = recs[sq]
            sig = (t1, A1, r1, t2, A2, r2)
            if sig in shown:
                continue
            shown.add(sig)
            n += 1
            if n > 3:
                break
            D1, D2 = 10 ** t1 - r1, 10 ** t2 - r2
            assert Fraction(A1, D1) + Fraction(A2, D2) == Fraction(1, p), (p, recs[sq])
            assert (D1 * D2) % p == 0
            print(f"    1/{p} = {blk(t1, r1, A1)}  +  {blk(t2, r2, A2)}   "
                  f"[{A1}/{D1} + {A2}/{D2}; key={key}]")

    print()
    print("ЛУЧШИЕ примеры по каждому p (ключ: max(цифр A1,A2), max(t1,t2), max(цифр r1,r2), затем r1+r2, A1+A2):")
    for p in P2:
        scanned, hits, top, nttop, ctop, recs = summary[p]
        print(f"  --- p={p} ---")
        shown = set()
        n = 0
        for key, sq in top:
            rec = recs[sq]
            t1, A1, r1, t2, A2, r2, tag = rec
            sig = (t1, A1, r1, t2, A2, r2)
            if sig in shown:
                continue
            shown.add(sig)
            n += 1
            if n > 3:
                break
            D1, D2 = 10 ** t1 - r1, 10 ** t2 - r2
            assert Fraction(A1, D1) + Fraction(A2, D2) == Fraction(1, p), (p, rec)
            assert (D1 * D2) % p == 0
            print(f"    1/{p} = {blk(t1, r1, A1)}  +  {blk(t2, r2, A2)}   "
                  f"[{tag}; key={key}]")
            print(f"        проверка: {A1}/{D1} + {A2}/{D2} = 1/{p}")

    print()
    print("ОТДЕЛЬНО: семейство тривиальных разбиений одного блока — 1/p = (A1+A2)/(10^t−r)")
    print("(оба блока с одинаковым знаменателем; A = A1+A2, A1, A2 ≥ 1). Примеры:")
    for p in (7, 11, 13):
        A, r = 10 ** 3 // p, 10 ** 3 % p
        assert Fraction(A, 10 ** 3 - r) == Fraction(1, p)
        A1, A2 = A - 1, 1
        print(f"  p={p}: 1/{p} = {blk(3, r, A1)} + {blk(3, r, A2)}   "
              f"({A1}/{10 ** 3 - r} + {A2}/{10 ** 3 - r} = {A}/{10 ** 3 - r})")
    print("  Такие разбиения дают бесконечно много двухблочных записей, но обе прогрессии одинаковы по форме")
    print("  (одно окно, один знаменатель); в топе ниже они помечены «тот же блок». Интереснее пары с разными (t, r).")

    print()
    print("ИТОГ §4: лучшие КРОСС-ОКОННЫЕ пары (t1 ≠ t2) среди всех p (ключ minimax по блокам):")
    agg = []
    for p in P2:
        scanned, hits, top, nttop, ctop, recs = summary[p]
        for key, sq in ctop:
            t1, A1, r1, t2, A2, r2, tag = recs[sq]
            agg.append((key, p, t1, A1, r1, t2, A2, r2))
    agg.sort()
    shown_global = set()
    n = 0
    for key, p, t1, A1, r1, t2, A2, r2 in agg:
        sig = (p, t1, A1, r1, t2, A2, r2)
        if sig in shown_global:
            continue
        shown_global.add(sig)
        n += 1
        if n > 12:
            break
        assert Fraction(A1, 10 ** t1 - r1) + Fraction(A2, 10 ** t2 - r2) == Fraction(1, p)
        print(f"    p={p:2d}: 1/{p} = {blk(t1, r1, A1)}  +  {blk(t2, r2, A2)}   "
              f"[{A1}/{10 ** t1 - r1} + {A2}/{10 ** t2 - r2}]")
    tot_sc = sum(summary[p][0] for p in P2)
    tot_h = sum(summary[p][1] for p in P2)
    print(f"  (перебор: {tot_sc} троек (t1,m,A1); решений (t1,m,A1,t2) = {tot_h}; "
          f"кросс-оконных в топ-списках: {len(agg)})")

    return summary


# ============================================================================ §5
def sec5_visual(top6):
    section(5, f"Лист {OUT_PNG.name} — лестницы лучших 6 разложений")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:                                   # pragma: no cover
        print(f"  matplotlib недоступен ({exc!r}) — лист не построен.")
        return None

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "axes.titlesize": 14,
        "axes.labelsize": 12.5,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "grid.linestyle": ":",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })

    fig = plt.figure(figsize=(16.6, 9.3))
    gs = fig.add_gridspec(2, 3, hspace=0.40, wspace=0.22,
                          left=0.05, right=0.985, top=0.87, bottom=0.10)
    fig.suptitle("GP2: «красивые» разложения 1/p = Σ A·rᵏ / 10^(t(k+1)) — лестницы частичных сумм "
                 "(ТОП-6 по score = цифры(A)+t+цифры(r))", fontsize=17, y=0.965)

    import math
    for idx, (sc, r, A, p, t) in enumerate(top6):
        q = Fraction(r, 10 ** t)
        need = (13.0 + math.log10(p)) / math.log10(1.0 / float(q))
        K = min(30, max(9, int(need) + 1))
        S, acc = [], Fraction(0)
        terms = []
        for k in range(K + 1):
            term = Fraction(A, 10 ** t) * q ** k
            terms.append(term)
            acc += term
            S.append(acc)
        err = Fraction(1, p) * q ** (K + 1)
        assert Fraction(1, p) - S[-1] == err

        ax = fig.add_subplot(gs[idx // 3, idx % 3])
        ks = list(range(K + 1))
        ys = [float(s) for s in S]
        ax.step(ks, ys, where="post", color="tab:blue", lw=2.4,
                label="Sₖ — частичная сумма")
        ax.plot(ks, ys, "o", color="tab:blue", ms=4.5, alpha=0.85)
        ax.axhline(float(Fraction(1, p)), color="tab:red", ls="--", lw=2.2,
                   label=f"1/{p} = {float(Fraction(1, p)):.6f}…")
        lo = min(ys[0], float(Fraction(1, p))) - 0.14 * abs(float(Fraction(1, p)) - ys[0]) - 1e-9
        hi = max(float(Fraction(1, p)), ys[0]) + 0.10 * abs(ys[0]) + 1e-9
        ax.set_xlim(-0.6, K + 0.6)
        ax.set_xlabel("k — номер последнего слагаемого")
        ax.set_ylabel("Sₖ" if idx % 3 == 0 else "")
        ax.set_title(f"({idx + 1}) 1/{p}:  A = {A}, r = {r}, t = {t}, score = {sc}", fontsize=13.5)
        ax.legend(loc="lower right", fontsize=10.5)
        formula = (f"q = r/10ᵗ = {r}/{10 ** t} = {float(q):.4g}\n"
                   f"10ᵗ − r = {10 ** t - r} = {p}·{A}\n"
                   f"1/{p} = {ser(p, t, r, A).split('=', 1)[1].strip()}\n"
                   f"K = {K}: ошибка {float(err):.2e}\n≈ {-math.log10(float(err)):.1f} верных знаков\n"
                   f"+{math.log10(10 ** t / r):.2f} знака за член")
        ax.text(0.03, 0.965, formula, transform=ax.transAxes, ha="left", va="top",
                fontsize=10.8, family="DejaVu Sans Mono", linespacing=1.42,
                bbox=dict(boxstyle="round,pad=0.42", fc="#f7f7f7", ec="0.75"))
        axins = ax.inset_axes([0.50, 0.315, 0.47, 0.30])
        axins.semilogy(ks, [float(Fraction(1, p) * q ** (k + 1)) for k in ks], "-s",
                       color="tab:purple", ms=3.2, lw=1.6)
        axins.set_title("|1/p − Sₖ| (лог)", fontsize=9.5, pad=2)
        axins.tick_params(labelsize=8.5)
        axins.grid(True, which="both", alpha=0.25, ls=":")

    fig.text(0.05, 0.045,
             "критерий отбора: score = число цифр A + t + число цифр r; тай-брейк — меньший r, затем меньший A. "
             "Внизу: ошибка убывает точно как qᵏ⁺¹/p.",
             fontsize=11.5, color="0.25")
    fig.text(0.05, 0.012,
             f"генератор: ath/research/gp_beautiful.py (§5) · источник отбора: ath/research/gp_beautiful_report.md · "
             f"seed не нужен (всё детерминировано).",
             fontsize=10.5, color="0.45")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=150)
    plt.close(fig)
    print(f"  сохранено: {OUT_PNG} ({OUT_PNG.stat().st_size} bytes)")
    return OUT_PNG


def sec6_summary(rows, two):
    section(6, "ИТОГ")
    total = sum((10 ** t - 1) // p for p in PRIMES_ALL for t in range(1, TMAX + 1))
    print(f"1) Полный счёт: для простых p < 60, t = 1..6 — {total} пар (A, r); "
          f"формула #(p,t) = ⌊(10^t−1)/p⌋")
    print("   сверена полным перебором r при t ≤ 5.")
    print("2) Критерий красоты score = цифры(A) + t + цифры(r): у каждого p оптимум ≤ 5:")
    for sc, r, A, p, t in rows:
        print(f"     p={p:3d}: t={t}, A={A}, r={r} → {ser(p, t, r, A)}")
    print("3) Закономерности t ↔ T (T = ord_p(10)): r = 1 ⟺ T | t; r_t = 10^t mod p T-периодично;")
    print("   ровно при t = T блоки периода повторяются буквально; «удвоения» r = 2 в окне t ≤ 6: p = 7, 31.")
    print("4) Двухпрогрессионные: лемма p | D1·D2 (один блок всегда «выровнен по p»); примеры в §4.")
    print("RESULT: GP2 выполнен — полный счёт, критерий, топ-15, специальные подмножества, двухблочные примеры.")
    return True


# ============================================================================ main
def main():
    t0 = time.time()
    print(SEP)
    print("GP2 — «красивые» разложения 1/p в геометрическую прогрессию (простые p < 60)")
    print(SEP)

    rows = sec2_beauty()
    sec1_counts()
    sec3_special()
    two = sec4_two_blocks()
    top6 = rows[:6]
    assert [r[3] for r in top6] == [3, 7, 11, 19, 47, 31], top6
    sec5_visual(top6)
    sec6_summary(rows, two)

    print()
    print(f"время работы: {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()
