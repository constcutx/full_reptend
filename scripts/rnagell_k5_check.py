#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rnagell_k5_check.py — эмпирическая проверка 2-адической (LTE) структуры
Рамануджана–Нагеля: класс k ≡ 5 (mod 8) последовательности Люка s_k.

ИСТОЧНИК ГИПОТЕЗЫ: ath/lean/rnagell_lean.lean, комментарии к остатку
`rn_lucas_solve_odd_large` / `rn_lucas_solve_odd_large_mod5`
(строки ~2344-2366 и ~2757-2766); в ath/docs/theorems.md остаток
зафиксирован как «Рамануджана–Нагеля: остаток k ≡ 5 (mod 8) (RESEARCH)»
(строка 482), строка 445 — контекст Теоремы R (Люка-базис).

ОПРЕДЕЛЕНИЕ (Rnagell.lucas_s, rnagell_lean.lean):
  s : ℕ → ℤ,  s_0 = 2, s_1 = 1, s_{k+2} = s_{k+1} − 2·s_k.
  Эквивалентно: ω = (1+√−7)/2, σ(ω) = 1−ω, ω·σ(ω) = 2, и
  s_k = ω^k + σ(ω)^k (след), t_k·√−7 = ω^k − σ(ω)^k;
  s = 2, 1, −3, −5, 1, 11, 9, −13, −31, −5, 57, 67, −47, −181 (k = 0..13).
  Тождества: s_k² = s_{2k} + 2^{k+1};  s_k² + 7·t_k² = 2^{k+2};
  условие Р-Н s_{2k} = 2^{k+1} − 7 ⟺ s_k² + 7 = 2^{k+2} ⟺ t_k² = 1.
  Известные решения Р-Н: k ∈ {1,2,3,5,13}, x = ±s_k ∈ {±1,±3,±5,±11,±181}.

ГИПОТЕЗА ИЗ КОММЕНТАРИЯ (численная v₂-картина, нечётные k ≥ 1):
  k ≡ 1 (mod 8), k ≥  9: v₂(s_k²+7) = 5    (k = 1: 3)
  k ≡ 3 (mod 8), k ≥ 11: v₂(s_k²+7) = 4    (k = 3: 5)
  k ≡ 7 (mod 8), k ≥  7: v₂(s_k²+7) = 4
  k ≡ 5 (mod 8): k = 5 → 7; k = 13 → 15 (решения Р-Н);
  k = 8j+5, j ≥ 2 (k ≥ 21):  v₂(s_k²+7) = 6 + v₂(j−1)
     [эквивалентно 6 + v₂((k−13)/8)]; «v₂ < k+2 ⟹ противоречие с
     s_k²+7 = 2^{k+2}» — это недостающий шаг `rn_lucas_solve_odd_large_mod5`.
  Сопутствующая форма в комментарии: v₂(s_{8j+5}²+7 − 64(j−1)) ≥ 7 + v₂(j−1).

МЕТОД: рекуррентность по модулю 2^96 (BITS); v₂(x) = (x & −x).bit_length()−1.
Ожидаемые v₂ ≤ 6 + log₂(j−1) + запас ≪ 96; значения v₂ ≥ 90 фиксируются
как выход за битовую глубину (аномалия). Критические точки дополнительно
сверялись матричной экспонентой mod 2^256/2^300 (см. отчёт).

Запуск:  python3 rnagell_k5_check.py [J]     (J — верхняя граница j, default 10^6)
"""
import sys
import time

BITS = 96
MOD = 1 << BITS


def v2(x: int) -> int:
    """v₂(x) для x > 0 (битовый трюк)."""
    return (x & -x).bit_length() - 1


def main() -> None:
    J = int(sys.argv[1]) if len(sys.argv) > 1 else 10**6
    if J < 2:
        print("J должно быть ≥ 2")
        return
    k_max = 8 * J + 5
    t0 = time.time()

    total = 0            # проверено j ≥ 2 (k = 8j+5)
    # --- разбиение по m = v₂(j−1) ---
    cnt = {"m<=7": 0, "m=8": 0, "m>=9": 0}
    bad = {"m<=7": 0, "m=8": 0, "m>=9": 0}      # нарушений РАВЕНСТВА val = 6+m
    bad_list = []
    distr = {"m<=7": {}, "m=8": {}, "m>=9": {}}  # val -> count
    rn_goal_bad = 0     # нарушений ЦЕЛИ Р-Н: val >= k+2 (val = k+2 дало бы решение!)
    rn_goal_bad_list = []
    depth_warn = 0
    max_val = 0
    max_j = None

    a, b = 1, (-3) % MOD                        # (s_1, s_2)
    # для сверки малых решений считаем s_k целочисленно до k = 30
    ss = [2, 1]
    while len(ss) <= 30:
        ss.append(ss[-1] - 2 * ss[-2])

    for k in range(1, k_max + 1, 2):            # k нечётные от 1 до 8J+5
        if k % 8 == 5 and k >= 21:              # k = 8j+5, j ≥ 2
            val = v2(a * a + 7)
            j = (k - 5) // 8
            t = j - 1
            m = v2(t)
            exp = 6 + m
            total += 1
            key = "m<=7" if m <= 7 else ("m=8" if m == 8 else "m>=9")
            cnt[key] += 1
            distr[key][val] = distr[key].get(val, 0) + 1
            if val != exp:
                bad[key] += 1
                if len(bad_list) < 15:
                    bad_list.append((j, m, val, exp))
            if val >= k + 2:                    # потенциальное НОВОЕ решение Р-Н
                rn_goal_bad += 1
                if len(rn_goal_bad_list) < 5:
                    rn_goal_bad_list.append((j, val, k + 2))
            if val >= BITS - 6:
                depth_warn += 1
            if val > max_val:
                max_val, max_j = val, j
        # шаг на 2 индекса
        c = (b - 2 * a) % MOD
        d = (c - 2 * b) % MOD
        a, b = c, d

    dt = time.time() - t0
    # контроль малых решений (целочисленно): k = 1,3,5,13 + класс r=1,3,7
    ctrl = {k: v2(ss[k] * ss[k] + 7) for k in (1, 3, 5, 7, 9, 11, 13, 21, 29)}
    sol_chk = all(ctrl[k] == k + 2 for k in (1, 3, 5, 13))

    print(f"J = {J}, k_max = 8J+5 = {k_max}, BITS = {BITS}, время {dt:.2f} c")
    print(f"проверено j (2..J), k=8j+5: {total}")
    print(f"контроль v2(s_k^2+7): {ctrl}; решения Р-Н v2=k+2: {sol_chk}")
    print(f"max v2 = {max_val} при j = {max_j} (k = {8*max_j+5 if max_j else '-'})")
    print(f"v2 >= {BITS-6} (выход за глубину): {depth_warn}")
    print(f"ЦЕЛЬ Р-Н (v2 >= k+2, дало бы решение): нарушений {rn_goal_bad}")
    if rn_goal_bad_list:
        print("   ", rn_goal_bad_list)
    print("равенство v2 = 6+v2(j-1) по классам m = v2(j-1):")
    for key in ("m<=7", "m=8", "m>=9"):
        print(f"  {key}: n={cnt[key]}, нарушений={bad[key]}, "
              f"distr val->count: {dict(sorted(distr[key].items()))}")
    print("первые нарушения равенства (j, m, v2_факт, 6+m):")
    for r in bad_list:
        print("   ", r)
    eq_bad = sum(bad.values())
    print(f"ИТОГ: нарушений равенства {eq_bad} из {total} "
          f"({100.0*eq_bad/total:.3f}%); "
          f"равенство v2(s_{{8j+5}}^2+7)=6+v2(j-1) "
          f"{'ПОДТВЕРЖДЕНО (m<=7)' if bad['m<=7']==0 else 'ОПРОВЕРГНУТО (m<=7)'}"
          f"; уточнение: m=8 -> 14+w(u)>=15, m>=9 -> 14 (застревание)")


if __name__ == "__main__":
    main()
