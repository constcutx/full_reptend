#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rn_check.py — RAM-RN: численная проверка линии Рамануджана–Нагеля (x² + 7 = 2ⁿ).

ЧТО ПРОВЕРЯЕТСЯ (13.09.2026):
  1. ПЕРЕБОР УРАВНЕНИЯ до n ≤ N (default 64): для каждого n ∈ [0, N] берём
     m = 2ⁿ − 7 и x = isqrt(m); решение (x ≥ 0) есть ⟺ x² = m. Это ПОЛНЫЙ
     перебор по x для каждого n (не выборка; x = isqrt решает уравнение).
     Ожидание: ровно n ∈ {3,4,5,7,15}, x ∈ {1,3,5,11,181}
     (OEIS A060728 для n, A038198 для x; знаки ±x — симметрия x ↦ −x).
  2. КОНТРОЛЬНЫЙ ГРУБЫЙ ПЕРЕБОР по x ≤ XMAX (default 2·10⁵): y = x² + 7 —
     степень двойки (y & (y−1) = 0). Покрывает n ≤ ~2·log₂(XMAX); сверка с п.1.
  3. МОДУЛЬНАЯ СТРУКТУРА (необходимые условия): n ≥ 3 ⇒ x нечётно;
     n ≥ 4 ⇒ x² ≡ 9 (mod 16) ⇒ x ≡ 3 или 5 (mod 8); n = 3 ⇒ x ≡ 1 (mod 8).
  4. ПОСЛЕДОВАТЕЛЬНОСТЬ ЛЮКА s_k, t_k (K7 = ℚ(√−7), ω = (1+√−7)/2,
     ω² = ω − 2, σ(ω) = 1 − ω, ω·σ(ω) = 2):
        ω^k = A_k + B_k·ω,   s_k = 2·A_k + B_k = ω^k + σ(ω)^k,
        t_k = B_k,           t_k·(2ω − 1) = ω^k − σ(ω)^k.
     Эквивалентно рекуррентностям s_{k+2} = s_{k+1} − 2·s_k (s₀ = 2, s₁ = 1),
     t_{k+2} = t_{k+1} − 2·t_k (t₀ = 0, t₁ = 1); оба представления сверяются.
     Тождества: s_k² = s_{2k} + 2^{k+1};  s_k² + 7·t_k² = 2^{k+2};
     условие Р-Н s_{2k} = 2^{k+1} − 7 ⟺ t_k² = 1 ⟺ s_k² + 7 = 2^{k+2}.
     Проверка: решения k ∈ {1,2,3,5,13} и только они (до K).
  5. КЛАСС k ≡ 5 (mod 8) — ГЭП rnagell_lean.lean (v₂-структура, j ≤ J):
     k = 8j + 5 (j ≥ 2). Считаем s_k mod 2^BITS; v₂(s_k² + 7). Проверяем:
       • инвариант Р-Н: v₂ < k + 2 = 8j + 7 ВСЮДУ (нарушение ⇒ новое решение);
       • равенство v₂ = 6 + v₂(j − 1) (гипотеза из комментариев rnagell_lean.lean;
         для m = v₂(j−1) ≥ 8 ОПРОВЕРГНУТО, см. ath/research/rnagell_k5_check.md);
       • соседние классы: k ≡ 1 (mod 8), k ≥ 9: v₂ = 5;
         k ≡ 3 (mod 8), k ≥ 11: v₂ = 4; k ≡ 7 (mod 8), k ≥ 7: v₂ = 4
         (закрыты в Lean mod-64-аргументом rn_lucas_solve_odd_large_mod8).

НЕ ПРОВЕРЯЕТСЯ (вне рамок этой задачи, зафиксировано): обобщённые уравнения
x² + 7 = 2ⁿ·q (q нечётно), x² + D = 2ⁿ (D ≠ 7), x² + 7 = 2ⁿ·y^m —
отдельные задачи класса (Лебега–)Рамануджана–Нагеля; здесь только классическое
Р-Н x² + 7 = 2ⁿ.

МЕТОД: точная целочисленная арифметика (z = 2ⁿ − 7; math.isqrt) для п.1–4;
рекуррентность по модулю 2^BITS = 2^96 для п.5 (эмпирические v₂ ≤ ~30 ≪ 96;
v₂ — битовый трюк; выход за глубину фиксируется). Критические точки (максимум
v₂) можно перепроверить пересчётом с большим BITS или точно до k ≈ 500.

Запуск:  python3 ath/research/rn_check.py [N] [J]     (N по умолчанию 64,
         J — верхняя граница j = (k−5)/8 в п.5, по умолчанию 10⁵)
"""
import math
import sys
import time

BITS = 96
MOD = 1 << BITS

# классические решения (n, |x|); знаки: x ↦ −x
KNOWN = {3: 1, 4: 3, 5: 5, 7: 11, 15: 181}
OEIS_N = "A060728"   # n: 3, 4, 5, 7, 15
OEIS_X = "A038198"   # x: 1, 3, 5, 11, 181


def v2(x: int) -> int:
    """v₂(x) для x > 0 (число младших нулевых битов)."""
    return (x & -x).bit_length() - 1


def part1_enumerate(N: int):
    """Полный перебор x² + 7 = 2ⁿ для всех n ∈ [0, N] (x = isqrt(2ⁿ − 7))."""
    sols, noneg = [], []
    for n in range(0, N + 1):
        m = (1 << n) - 7
        if m < 0:
            noneg.append(n)
            continue
        x = math.isqrt(m)
        if x * x == m:
            sols.append((n, x))
    return sols, noneg


def part2_brute(XMAX: int):
    """Грубый перебор по x: y = x² + 7 — степень двойки."""
    sols = []
    for x in range(0, XMAX + 1):
        y = x * x + 7
        if y & (y - 1) == 0:            # y — степень двойки
            sols.append((y.bit_length() - 1, x))
    return sols


def part3_mod(N: int):
    """Модульные необходимые условия (n ≥ 3): x нечётно; для n ≥ 4 m ≡ 9 (16)."""
    ok = True
    details = []
    # (i) фактические решения n ≤ N: x нечётно; для n ≥ 4 x ≡ 3 или 5 (mod 8)
    for n, x in sorted(KNOWN.items()):
        if n > N:
            continue
        if x % 2 != 1:
            ok = False
        if n >= 4 and (x % 8) not in (3, 5):
            ok = False
        if n >= 3 and (x * x + 7) != (1 << n):
            ok = False
        details.append((n, x, x % 8, (x * x) % 16))
    # (ii) вынужденность: для нечётных r (mod 16) r² ≡ 9 (mod 16) ⟺ r ≡ 3 или 5 (mod 8)
    force_ok = all(((r * r) % 16 == 9) == (r % 8 in (3, 5))
                   for r in range(1, 16, 2))
    # (iii) для n ≥ 4: 2ⁿ − 7 ≡ 9 (mod 16) (и 2³ − 7 ≡ 1)
    mod_ok = (all(((1 << n) - 7) % 16 == 9 for n in range(4, N + 1))
              and (N < 3 or ((1 << 3) - 7) % 16 == 1))
    return ok and force_ok and mod_ok, details


def part4_lucas(K: int):
    """Точные s_k, t_k двумя способами; тождества; решения суб-теоремы Люка."""
    # (a) рекуррентности
    s, t = [2, 1], [0, 1]
    for k in range(0, K - 1):
        s.append(s[k + 1] - 2 * s[k])
        t.append(t[k + 1] - 2 * t[k])
    # (b) независимо: арифметика ω^k = A + Bω, ω² = ω − 2 (умножение в K7);
    #     s_k = ω^k + σ(ω)^k = 2A + B,  t_k = B (из двух_mul_omega_pow)
    A, B = 1, 0                       # ω⁰ = 1
    s2, t2 = [], []
    for k in range(0, K + 1):
        s2.append(2 * A + B)
        t2.append(B)
        A, B = -2 * B, A + B          # умножение на ω: (A+Bω)·ω = −2B + (A+B)ω
    same = all(s[k] == s2[k] and t[k] == t2[k] for k in range(0, K + 1))
    # тождества
    sq_ok = all(s[k] * s[k] == s[2 * k] + 2 ** (k + 1) for k in range(0, K // 2 + 1))
    norm_ok = all(s[k] * s[k] + 7 * t[k] * t[k] == 2 ** (k + 2)
                  for k in range(0, K + 1))
    cond_ok = all(((s[2 * k] == 2 ** (k + 1) - 7) == (t[k] * t[k] == 1))
                  for k in range(1, K // 2 + 1))
    sol_k = [k for k in range(1, K // 2 + 1) if s[2 * k] == 2 ** (k + 1) - 7]
    # сами решения: (k, |s_k|, n = k+2)
    sols = [(k, abs(s[k]), k + 2) for k in sol_k]
    # v₂(s_k² + 7) для k ≤ 30 (точные целые)
    v2tab = {k: v2(s[k] * s[k] + 7) for k in range(1, 31)}
    return s, t, same, sq_ok, norm_ok, cond_ok, sol_k, sols, v2tab


def part5_gap(J: int):
    """v₂(s_k²+7) по классам k mod 8; k = 8j+5, j ∈ [2, J]; инвариант Р-Н."""
    # (s_1, s_2) = (1, −3); шаг на 2 индекса: (a,b) -> (b−2a, −2a−b)
    a, b = 1, (-3) % MOD
    cls = {1: {"n": 0, "bad": 0}, 3: {"n": 0, "bad": 0},
           7: {"n": 0, "bad": 0}}
    c5 = {"n": 0, "eq_bad": 0, "rn_bad": 0, "depth": 0,
          "m_le7": 0, "m_le7_bad": 0, "m8": 0, "m8_bad": 0,
          "m9": 0, "m9_bad": 0, "val14_m9": 0}
    max_val, max_j = -1, None
    eq_bad_list, rn_bad_list = [], []
    t0 = time.time()
    k = 1
    while k <= 8 * J + 5:
        r = k % 8
        if k >= 7 and r in (1, 3, 7):
            # ожидание: r=1 (k≥9): 5; r=3 (k≥11): 4; r=7 (k≥7): 4
            exp = 5 if r == 1 else 4
            if not (r == 1 and k < 9) and not (r == 3 and k < 11):
                cls[r]["n"] += 1
                if a * a + 7 != 0:
                    if v2((a * a + 7) % MOD) != exp:
                        cls[r]["bad"] += 1
                else:
                    cls[r]["bad"] += 1
        if r == 5 and k >= 21:
            j = (k - 5) // 8
            m = v2(j - 1)
            val = v2(a * a + 7) if (a * a + 7) != 0 else BITS
            if a * a + 7 == 0 or val >= BITS - 4:
                c5["depth"] += 1
            c5["n"] += 1
            exp = 6 + m
            if m <= 7:
                c5["m_le7"] += 1
                if val != exp:
                    c5["m_le7_bad"] += 1
            elif m == 8:
                c5["m8"] += 1
                if val != exp:
                    c5["m8_bad"] += 1
            else:
                c5["m9"] += 1
                if val == 14:
                    c5["val14_m9"] += 1
                if val != exp:
                    c5["m9_bad"] += 1
            if val != exp:
                c5["eq_bad"] += 1
                if len(eq_bad_list) < 12:
                    eq_bad_list.append((j, m, val, exp))
            if val >= k + 2:                    # дало бы НОВОЕ решение Р-Н
                c5["rn_bad"] += 1
                if len(rn_bad_list) < 5:
                    rn_bad_list.append((j, k, val, k + 2))
            if val > max_val:
                max_val, max_j = val, j
        # шаг: k -> k+2
        a, b = (b - 2 * a) % MOD, (-2 * a - b) % MOD
        k += 2
    dt = time.time() - t0
    return cls, c5, max_val, max_j, eq_bad_list, rn_bad_list, dt


def part5b_mod64_period(limit: int = 400) -> bool:
    """Контроль факта Lean: s_{n+16} ≡ s_n (mod 64) при n ≥ 6."""
    s = [2, 1]
    for k in range(0, limit + 16):
        s.append(s[k + 1] - 2 * s[k])
    return all(s[n + 16] % 64 == s[n] % 64 for n in range(6, limit + 1))


def part5c_mod2N_period(maxN: int = 14, limit: int = 30000):
    """Обобщение периода: для N ≥ 6 s_{n + 16·2^(N−6)} ≡ s_n (mod 2^N), n ≥ N.

    Проверяет заявленную форму кирпича `lucas_s_mod2N_period` (план) и находит
    минимальное n0, с которого пара (s_n, s_{n+1}) повторяется с этим шагом.
    """
    ok_all, rows = True, []
    for N in range(6, maxN + 1):
        M = 1 << N
        P = 16 << (N - 6)
        s = [2 % M, 1]
        for k in range(0, limit + P):
            s.append((s[k + 1] - 2 * s[k]) % M)
        ok = all(s[n + P] == s[n] for n in range(N, limit + 1))
        n0min = None
        for n0 in range(0, N + P + 1):
            if s[n0 + P] == s[n0] and s[n0 + P + 1] == s[n0 + 1]:
                n0min = n0
                break
        ok_all = ok_all and ok
        rows.append((N, M, P, n0min, ok))
    return ok_all, rows


def main() -> int:
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    J = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 5
    XMAX = 2 * 10 ** 5
    K = 400
    print("=" * 78)
    print("RAM-RN rn_check.py — Рамануджан–Нагель: x² + 7 = 2ⁿ")
    print(f"N = {N} (перебор уравнения), J = {J} (класс k≡5 mod 8), "
          f"XMAX = {XMAX} (грубый перебор), BITS = {BITS}")
    print("=" * 78)

    # ---- 1. полный перебор уравнения ----
    sols, noneg = part1_enumerate(N)
    got = {n: x for n, x in sols}
    extra = [n for n, _ in sols if n >= 3 and n not in KNOWN]
    ok1 = (all(got.get(n) == x for n, x in KNOWN.items() if n <= N)
           and not extra and all(n < 3 for n in noneg))
    print("\n[1] Перебор x² + 7 = 2ⁿ, n = 0..N  (x = isqrt(2ⁿ−7)):")
    print(f"    решений при n ≥ 3: {sols}")
    print(f"    n с 2ⁿ−7 < 0 (нет решений): {noneg if noneg else '—'}")
    print(f"    ожидалось (OEIS {OEIS_N}/{OEIS_X}): "
          f"{sorted((n, x) for n, x in KNOWN.items() if n <= N)}")
    verdict1 = "OK — ровно пять классических решений (при N ≥ 15), лишних нет" \
        if ok1 else "ОШИБКА"
    print(f"    вердикт: {verdict1}")

    # ---- 2. грубый перебор по x ----
    sols2 = part2_brute(XMAX)
    ok2 = all((n, x) in sols for n, x in sols2) and \
          all(any(xx == xx2 for _, xx2 in sols2) for n, xx in KNOWN.items()
              if xx <= XMAX)
    print(f"\n[2] Грубый перебор x ≤ {XMAX}: найдено {[(n, x) for n, x in sols2]}")
    print(f"    сверка с п.1 (все найденные покрыты, все малые решения видны): "
          f"{'OK' if ok2 else 'ОШИБКА'}")

    # ---- 3. модульная структура ----
    ok3, det3 = part3_mod(N)
    print(f"\n[3] Модульные необходимые условия (n ≥ 3): "
          f"{'OK' if ok3 else 'ОШИБКА'}; (n, x, x mod 8, x² mod 16) для решений: "
          f"{det3}")

    # ---- 4. Люка ----
    s, t, same, sq_ok, norm_ok, cond_ok, sol_k, sols_l, v2tab = part4_lucas(K)
    ok4 = same and sq_ok and norm_ok and cond_ok and sol_k == [1, 2, 3, 5, 13]
    print(f"\n[4] Люка s_k, t_k (k ≤ {K}):")
    print(f"    два независимых представления совпали: {same}")
    print(f"    s_k² = s_2k + 2^(k+1): {sq_ok};  s_k² + 7t_k² = 2^(k+2): {norm_ok};")
    print(f"    s_2k = 2^(k+1)−7 ⟺ t_k² = 1: {cond_ok}")
    print(f"    решения (k, |s_k|, n=k+2): {sols_l}")
    print(f"    вердикт: {'OK' if ok4 else 'ОШИБКА'} (ожидалось k ∈ {{1,2,3,5,13}})")
    vt = ", ".join(f"{k}:{v2tab[k]}" for k in range(1, 21))
    print(f"    v₂(s_k²+7), k=1..20 (точно): {vt}")
    print(f"    контроль решений: v₂ = k+2 для k=1,3,5,13: "
          f"{ {k: v2tab[k] == k + 2 for k in (1, 3, 5, 13)} }")

    # ---- 5. класс k ≡ 5 (mod 8) ----
    cls, c5, max_val, max_j, eq_bad, rn_bad, dt = part5_gap(J)
    per_ok = all(c["bad"] == 0 for c in cls.values())
    ok5 = per_ok and c5["rn_bad"] == 0 and c5["depth"] == 0
    print(f"\n[5] Класс k ≡ 5 (mod 8), k = 8j+5, j = 2..{J} (k до {8*J+5}, "
          f"{dt:.2f} c):")
    print(f"    инвариант Р-Н (v₂ < k+2, иначе НОВОЕ решение): нарушений "
          f"{c5['rn_bad']} {rn_bad if rn_bad else ''}")
    print(f"    max v₂ = {max_val} (j = {max_j}); выход за глубину: {c5['depth']}")
    print(f"    равенство v₂ = 6+v₂(j−1): нарушений {c5['eq_bad']} из {c5['n']} "
          f"({100.0*c5['eq_bad']/max(1, c5['n']):.3f}%)")
    print(f"      m=v₂(j−1) ≤ 7: {c5['m_le7']} проверено, нарушений "
          f"{c5['m_le7_bad']}")
    print(f"      m = 8:         {c5['m8']} проверено, нарушений {c5['m8_bad']}")
    print(f"      m ≥ 9:         {c5['m9']} проверено, нарушений {c5['m9_bad']}; "
          f"из них v₂ = 14 ровно: {c5['val14_m9']}")
    print(f"    первые нарушения равенства (j, m, v₂_факт, ожидалось 6+m): "
          f"{eq_bad if eq_bad else '—'}")
    print(f"    соседние классы (k≥порог): "
          f"r=1: {cls[1]['n']} проверок, нарушений v₂=5 → {cls[1]['bad']}; "
          f"r=3: {cls[3]['n']}, нарушений v₂=4 → {cls[3]['bad']}; "
          f"r=7: {cls[7]['n']}, нарушений v₂=4 → {cls[7]['bad']}")
    per64 = part5b_mod64_period()
    print(f"    контроль: s_(n+16) ≡ s_n (mod 64) при n ≥ 6: {per64}")
    per2N, rows2N = part5c_mod2N_period()
    print(f"    обобщение: s_(n+16·2^(N−6)) ≡ s_n (mod 2^N) при n ≥ N, "
          f"N = 6..14: {per2N}")
    print(f"      (N, M, шаг P, min n0 пары, ok): "
          f"{[(N, M, P, n0) for N, M, P, n0, _ in rows2N]}")

    print("\n" + "=" * 78)
    total_ok = ok1 and ok2 and ok3 and ok4 and ok5 and per64 and per2N
    print(f"ИТОГ: {'ВСЕ КРИТИЧЕСКИЕ ПРОВЕРКИ OK' if total_ok else 'ЕСТЬ ОШИБКИ'} "
          f"(перебор n≤{N}: 5 решений; Р-Н-инвариант k≡5: 0 нарушений; "
          f"гипотеза равенства опровергнута при m≥8 — см. п.5)")
    print("Замечание: обобщённые уравнения x²+7 = 2ⁿ·q (q нечётно) и x²+D=2ⁿ "
          "(D≠7) НЕ проверялись — вне рамок задачи.")
    return 0 if total_ok else 1


if __name__ == "__main__":
    sys.exit(main())
