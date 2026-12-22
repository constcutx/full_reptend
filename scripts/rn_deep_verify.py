#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rn_deep_verify.py - RN-DEEP: сертификационная проверка линии
Рамануджана-Нагеля и 2-адический анализ гэпа k = 5 (mod 8).

ЧАСТЬ A. Уравнение x^2 + 7 = 2^n: полный перебор n = 3..N (default 128) точной
арифметикой (x = isqrt(2^n - 7)); контрольный грубый перебор по x; ожидание -
ровно пять решений (n,x) = (3,1),(4,3),(5,5),(7,11),(15,181), лишних нет.

ЧАСТЬ B. Класс k = 5 (mod 8): k = 8j+5, j = 2..J (default J = 10^6;
расширенно 2*10^6). Рекуррентность s_{k+2} = s_{k+1} - 2 s_k по модулю 2^BITS
(BITS = 128):
  * инвариант РН: v2(s_k^2+7) < k+2 (иначе - НОВОЕ решение РН);
  * v2(j-1): распределение, равенство v2 = 6 + v2(j-1) и его нарушения;
  * "застревание": m = v2(j-1) >= 8 - точные значения и хвост;
  * крайние точки: max v2, критические j.

ЧАСТЬ C. НОВОЕ (2-адическое объяснение "застревания", rn_gap_attack):
  a in Z_2 - 2-адический корень X^2 - X + 2 с a = 11 (mod 16), u = 2a - 1
  (u^2 = -7). Проверяются:
    * s_k = a^k + (1-a)^k (mod 2^BITS) для k <= 200 (точное целое vs 2-адич.);
    * v2(a - 91) = 13 (т.е. a = 91 mod 2^13, a != 91 mod 2^14);
    * разложение beta_k := a^k + u = a^13 (a^{k-13} - 1) + (a - 91);
    * формула e_k := v2(a^k + u):
        m13 = v2(k-13) <= 10  =>  e_k = 2 + m13,
        m13 = 11              =>  e_k = 13 + v2((a^{k-13}-1)/2^13 + (a-91)/2^13),
        m13 >= 12             =>  e_k = 13;
    * связь с целочисленным v2: val = e_k + 1, если e_k + 1 != k+1; если же
      e_k + 1 = k+1, то val >= k+2 - это ровно "новое решение" РН (часть D).

ЧАСТЬ D. "Нет слабины": v2(s_k^2+7) >= k+2 <=> t_k = +-1 (норма-тождество
s_k^2 + 7 t_k^2 = 2^{k+2}); проверка на точных целых при k <= 200.

Запуск: python3 ath/research/rn_deep_verify.py [N] [J] [BITS]
"""
import math
import sys
import time

BITS_DEFAULT = 128


def v2(x: int) -> int:
    """v2(x) для x > 0 (число младших нулевых битов)."""
    return (x & -x).bit_length() - 1


def part_a_enumerate(N: int):
    """A: полный перебор x^2 + 7 = 2^n, n = 0..N."""
    sols, neg = [], []
    for n in range(0, N + 1):
        m = (1 << n) - 7
        if m < 0:
            neg.append(n)
            continue
        x = math.isqrt(m)
        if x * x == m:
            sols.append((n, x))
    return sols, neg


def part_a_brute(XMAX: int):
    """A: грубый перебор по x: x^2 + 7 - степень двойки."""
    out = []
    for x in range(0, XMAX + 1):
        y = x * x + 7
        if y & (y - 1) == 0:
            out.append((y.bit_length() - 1, x))
    return out


def part_d_exact(K: int):
    """D: точные s_k, t_k (big int) и проверка эквивалентностей."""
    s = [2, 1]
    t = [0, 1]
    for k in range(0, K):
        s.append(s[k + 1] - 2 * s[k])
        t.append(t[k + 1] - 2 * t[k])
    norm_ok = all(s[k] * s[k] + 7 * t[k] * t[k] == 2 ** (k + 2)
                  for k in range(0, K + 1))
    equiv_ok = True
    v2tab = {}
    for k in range(1, K // 2 + 1):
        val = v2(s[k] * s[k] + 7)
        v2tab[k] = val
        if (val >= k + 2) != (abs(t[k]) == 1):
            equiv_ok = False
    return s, t, norm_ok, equiv_ok, v2tab


def part_b_gap(J: int, BITS: int):
    """B: v2(s_k^2+7) для k = 8j+5, j = 2..J, по модулю 2^BITS."""
    MOD = 1 << BITS
    a, b = 1, (-3) % MOD          # (s_1, s_2)
    k = 1
    stats = {
        "n": 0, "rn_bad": 0,
        "eq_ok": 0, "eq_bad": 0,
        "m_le7": 0, "m_le7_ok": 0, "m8": 0, "m8_ok": 0, "m9": 0,
        "m9_val": {}, "m8_w": {}, "depth": 0,
    }
    eq_bad_list, rn_bad_list = [], []
    max_val, max_j = -1, None
    min_val, min_j = 10 ** 9, None
    t0 = time.time()
    cls = {1: {"n": 0, "bad": 0}, 3: {"n": 0, "bad": 0}, 7: {"n": 0, "bad": 0}}
    while k <= 8 * J + 5:
        r = k % 8
        if k >= 21 and r == 5:
            j = (k - 5) // 8
            val = v2(a * a + 7) if (a * a + 7) != 0 else BITS
            if (a * a + 7) == 0 or val >= BITS - 4:
                stats["depth"] += 1
            stats["n"] += 1
            m = v2(j - 1)
            exp = 6 + m
            if val == exp:
                stats["eq_ok"] += 1
            else:
                stats["eq_bad"] += 1
                if len(eq_bad_list) < 10:
                    eq_bad_list.append((j, m, val, exp))
            if m <= 7:
                stats["m_le7"] += 1
                if val == exp:
                    stats["m_le7_ok"] += 1
            elif m == 8:
                stats["m8"] += 1
                u = (j - 1) >> 8
                w = val - 14
                stats["m8_w"][w] = stats["m8_w"].get(w, 0) + 1
                if val == exp:
                    stats["m8_ok"] += 1
            else:
                stats["m9"] += 1
                stats["m9_val"][val] = stats["m9_val"].get(val, 0) + 1
            if val >= k + 2:
                stats["rn_bad"] += 1
                if len(rn_bad_list) < 5:
                    rn_bad_list.append((j, k, val, k + 2))
            if val > max_val:
                max_val, max_j = val, j
            if val < min_val:
                min_val, min_j = val, j
        elif r in (1, 3, 7) and k >= 9:
            exp = 5 if r == 1 else 4
            if a * a + 7 != 0:
                cls[r]["n"] += 1
                if v2((a * a + 7) % MOD) != exp:
                    cls[r]["bad"] += 1
        a, b = (b - 2 * a) % MOD, (-2 * a - b) % MOD
        k += 2
    dt = time.time() - t0
    return (stats, cls, max_val, max_j, min_val, min_j,
            eq_bad_list, rn_bad_list, dt)


def newton_root_a(bits: int):
    """a in [0, 2^bits): a^2 - a + 2 = 0 (mod 2^bits), a = 11 (mod 16).

    Ньютон в Z_2: g(a) = a^2 - a + 2, g'(a) = 2a - 1 - нечётно (обратимо);
    старт a = 11 (g = 112 = 2^4 * 7, корень mod 16), удвоение точности."""
    a = 11
    m = 4
    while m < bits:
        mod = 1 << (2 * m)
        g = (a * a - a + 2) % mod
        inv = pow((2 * a - 1) % mod, -1, mod)
        a = (a - g * inv) % mod
        m *= 2
    a %= (1 << bits)
    assert (a * a - a + 2) % (1 << bits) == 0
    assert a % 16 == 11
    return a


def part_c_2adic(J: int, BITS: int):
    """C: 2-адическое объяснение застревания.

    a - корень X^2 - X + 2 = 0 в Z_2, a = 11 (mod 16); u = 2a - 1 (u^2 = -7);
    delta = a - 91, v2(delta) = 13. Ключевое разложение:
      a^k + u = a^13 (a^{k-13} - 1) + delta = a^13 [(a^{k-13} - 1) + delta*a^{-13}].
    Пишем Y := delta * a^{-13} (v2(Y) = 13, Y/2^13 - нечётно). Тогда:
      m13 = v2(k-13) <= 10  =>  e_k = v2(a^k + u) = 2 + m13;
      m13 = 11              =>  e_k = 13 + v2((a^{k-13}-1)/2^13 + Y/2^13);
      m13 >= 12             =>  e_k = 13.
    Плюс контроль: v2(a^k - u) = 1 и val = v2(s_k^2+7) = e_k + 1 вне резонанса
    (e_k + 1 = k+1 - это ровно случай s_k^2+7 = 2^{k+2}; решения k = 5, 13)."""
    bits2 = 400
    MOD2 = 1 << bits2
    a = newton_root_a(bits2)
    r = 2 * a - 1
    assert (r * r + 7) % MOD2 == 0
    u = r
    delta = a - 91
    v_delta = v2(delta) if delta % MOD2 != 0 else bits2
    s = [2, 1]
    for k in range(0, 300):
        s.append(s[k + 1] - 2 * s[k])
    b = 1 - a
    modtest = 1 << 250
    s_match = all((pow(a, k, modtest) + pow(b, k, modtest) - s[k]) % modtest == 0
                  for k in range(0, 201))
    delta_id = all(
        (pow(a, k, MOD2) + u
         - (pow(a, 13, MOD2) * (pow(a, k - 13, MOD2) - 1) + delta)) % MOD2 == 0
        for k in [21, 29, 37, 45, 53, 61, 69, 509, 1021, 2045])
    MOD_r = 1 << BITS
    a_r = a % MOD_r
    u_r = u % MOD_r
    inv_a13 = pow(pow(a_r, 13, MOD_r), -1, MOD_r)
    Y = ((delta % MOD_r) * inv_a13) % MOD_r      # delta * a^{-13} mod 2^BITS
    Y13 = Y >> 13                                 # Y / 2^13 mod 2^(BITS-13)
    pred_ok, pred_bad = 0, []
    val_ok, val_bad = 0, []
    diff_bad = []
    e_max, e_max_j = -1, None
    m8w = {}
    aa, bb = 1, (MOD_r - 3) % MOD_r
    k = 1
    while k <= 8 * J + 5:
        if k >= 21 and k % 8 == 5:
            j = (k - 5) // 8
            val = v2(aa * aa + 7) if (aa * aa + 7) % MOD_r != 0 else BITS
            m13 = v2(k - 13)
            beta = (pow(a_r, k, MOD_r) + u_r) % MOD_r
            e = v2(beta) if beta != 0 else BITS
            diff = (pow(a_r, k, MOD_r) - u_r) % MOD_r
            if diff != 0 and v2(diff) != 1 and len(diff_bad) < 5:
                diff_bad.append((j, k, v2(diff)))
            if e > e_max:
                e_max, e_max_j = e, j
            if m13 <= 10:
                pred = 2 + m13
            elif m13 == 11:
                x = (pow(a_r, k - 13, MOD_r) - 1) % MOD_r
                w = v2(((x >> 13) + Y13) % (1 << (BITS - 13)))
                pred = 13 + w
                m8w[w] = m8w.get(w, 0) + 1
            else:
                pred = 13
            if e == pred:
                pred_ok += 1
            elif len(pred_bad) < 10:
                pred_bad.append((j, k, m13, e, pred))
            if e + 1 != k + 1:
                if val == e + 1:
                    val_ok += 1
                elif len(val_bad) < 10:
                    val_bad.append((j, k, val, e))
        aa, bb = (bb - 2 * aa) % MOD_r, (-2 * aa - bb) % MOD_r
        k += 2
    return {
        "a_mod16": a % 16, "a_mod32": a % 32,
        "a_mod2_13": a % (1 << 13), "a_mod2_14": a % (1 << 14),
        "v_delta": v_delta,
        "delta_odd": (delta >> v_delta) % 2 if v_delta < bits2 else None,
        "s_match": s_match, "delta_id": delta_id,
        "pred_ok": pred_ok, "pred_bad": pred_bad,
        "val_ok": val_ok, "val_bad": val_bad, "diff_bad": diff_bad,
        "e_max": e_max, "e_max_j": e_max_j, "m8w": m8w,
    }


def main() -> int:
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 128
    J = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 6
    BITS = int(sys.argv[3]) if len(sys.argv) > 3 else BITS_DEFAULT
    print("=" * 78)
    print(f"RN-DEEP rn_deep_verify.py | N = {N} | J = {J:,} | BITS = {BITS}")
    print("=" * 78)

    t0 = time.time()
    sols, neg = part_a_enumerate(N)
    known = {3: 1, 4: 3, 5: 5, 7: 11, 15: 181}
    got = dict(sols)
    ok1 = (all(got.get(n) == x for n, x in known.items())
           and len(sols) == 5 and neg == [0, 1, 2])
    print(f"\n[A] x^2+7 = 2^n, n = 0..{N}: решения {sols}; 2^n-7<0 при n in {neg}")
    print(f"    ожидание (A060728/A038198): {sorted(known.items())};"
          f" ровно 5, лишних нет: {ok1}")

    XMAX = 2 * 10 ** 5
    sb = part_a_brute(XMAX)
    ok2 = sorted(sb) == sorted((n, x) for n, x in known.items() if x <= XMAX)
    print(f"[A] грубый перебор x <= {XMAX}: {sorted(sb)}; сверка: {ok2}")

    s, t, norm_ok, equiv_ok, v2tab = part_d_exact(200)
    print(f"[D] норма-тождество s_k^2+7t_k^2 = 2^(k+2) при k <= 200: {norm_ok}")
    print(f"[D] v2(s_k^2+7) >= k+2 <=> |t_k| = 1 при k <= 100: {equiv_ok}")
    print(f"[D] t_k = +-1 при k <= 100:"
          f" {[k for k in range(1, 101) if abs(t[k]) == 1]}")

    print(f"\n[B] класс k = 8j+5, j <= {J:,} (k <= {8*J+5:,}), BITS = {BITS} ...")
    (stats, cls, max_val, max_j, min_val, min_j,
     eq_bad_list, rn_bad_list, dt) = part_b_gap(J, BITS)
    print(f"    время {dt:.2f} c; проверено j: {stats['n']:,}")
    print(f"    инвариант РН (v2 < k+2): нарушений {stats['rn_bad']} {rn_bad_list}")
    print(f"    max v2 = {max_val} (j = {max_j},"
          f" k = {8*max_j+5 if max_j else '-'}); min v2 = {min_val} (j = {min_j})")
    print(f"    выход за битовую глубину: {stats['depth']}")
    print(f"    равенство v2 = 6+v2(j-1): ok {stats['eq_ok']:,},"
          f" нарушений {stats['eq_bad']:,}")
    print(f"      m = v2(j-1) <= 7: {stats['m_le7']:,}"
          f" (ok {stats['m_le7_ok']:,})")
    print(f"      m = 8:          {stats['m8']:,} (ok {stats['m8_ok']:,});"
          f" w = v2-14: {dict(sorted(stats['m8_w'].items()))}")
    print(f"      m >= 9:          {stats['m9']:,};"
          f" значения val: {dict(sorted(stats['m9_val'].items()))}")
    print(f"    первые нарушения равенства: {eq_bad_list}")
    print(f"    соседние классы: r=1: {cls[1]['n']:,} проверок,"
          f" нарушений v2=5: {cls[1]['bad']};"
          f" r=3: {cls[3]['n']:,}, нарушений v2=4: {cls[3]['bad']};"
          f" r=7: {cls[7]['n']:,}, нарушений v2=4: {cls[7]['bad']}")

    print("\n[C] 2-адический анализ (a = 11 mod 16, u = 2a-1, delta = a-91) ...")
    tc0 = time.time()
    c = part_c_2adic(J, BITS)
    print(f"    a mod 16 = {c['a_mod16']}, a mod 32 = {c['a_mod32']},"
          f" a mod 2^13 = {c['a_mod2_13']}, a mod 2^14 = {c['a_mod2_14']}")
    print(f"    v2(a - 91) = {c['v_delta']}; delta/2^v2 нечётно: {c['delta_odd']}")
    print(f"    s_k = a^k + b^k (mod 2^250) при k <= 200: {c['s_match']}")
    print(f"    beta_k = a^13(a^(k-13)-1) + delta: {c['delta_id']}")
    print(f"    формула e_k = v2(a^k+u): ok {c['pred_ok']:,}"
          f"{'; расхождения ' + str(c['pred_bad']) if c['pred_bad'] else ''}")
    print(f"    v2(a^k - u) = 1: нарушения {len(c['diff_bad'])} {c['diff_bad']}")
    print(f"    val = e_k + 1 вне резонанса: ok {c['val_ok']:,}"
          f"{'; расхождения ' + str(c['val_bad']) if c['val_bad'] else ''}")
    print(f"    e_max = {c['e_max']} (j = {c['e_max_j']});"
          f" при m13 = 11: распределение w = e-13:"
          f" {dict(sorted(c['m8w'].items()))}")
    print(f"    (время C: {time.time()-tc0:.2f} c)")

    total = (ok1 and ok2 and norm_ok and equiv_ok
             and stats["rn_bad"] == 0 and stats["depth"] == 0)
    print("\n" + "=" * 78)
    print(f"ИТОГ: {'ВСЕ ПРОВЕРКИ OK' if total else 'ЕСТЬ ОШИБКИ'}")
    print(f"(полное время {time.time()-t0:.1f} c)")
    return 0 if total else 1


if __name__ == "__main__":
    sys.exit(main())
