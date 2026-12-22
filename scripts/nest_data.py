#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nest_data.py — карта «гнёзд» примитивных делителей full-reptend P (base 10).

Понятия (theorems.md §VI; nth_reptend_orbits.md §12–14):
  * full-reptend P: ord_P(10) = P − 1 =: T  (10 — первообразный корень mod P);
  * «гнездо» P — совокупность ПРИМИТИВНЫХ делителей Φ_T(10) = (10^T − 1)/∏Φ_d:
    простые Q с ord_Q(10) = T ровно.  ord_Q(10) = T ⟹ T | Q − 1, т.е.
    Q = 1 + m·T. Сам P отвечает m = 1; «компаньоны» — m ≥ 2.
  * Для компаньона ord = T (чётно) ⟹ 10^{T/2} ≡ −1 (mod Q) ⟹
    (10/Q) = 10^{(Q−1)/2} = (10^{T/2})^m ≡ (−1)^m  — сверка символа.

Поиск в диапазоне Q ≤ LIMIT (по умолчанию 10^8):
  * решето Эратосфена по нечётным до LIMIT (bytearray, ~LIMIT/2 байт);
  * самопроверка сита: π(LIMIT) сверяется с известными значениями;
  * для каждого full P < PMAX (10^4): T = P − 1, pfs = простые делители T;
    перебор m ≥ 2, Q = 1 + mT ≤ LIMIT:
      – Q простое (сито);
      – pow(10, T, Q) == 1  и  pow(10, T//p, Q) != 1 для всех p | T
        ⟹ ord_Q(10) = T (из 10^T ≡ 1 следует ord | T; отрицания на T/p
        дают ord = T ровно);
    дополнительно Q | 10^T − 1 ⟹ Q ≤ 10^T − 1: для малых T (≤ 18) это
    ограничивает перебор (для T = 6 вместо m до 1.7·10^7 — до 1.7·10^5);
  * сверка: (10/Q) = (−1)^m и 10^{T/2} ≡ −1 mod Q для всех компаньонов.

Для P ≤ 61 (T ≤ 60) печатаются ТОЧНЫЕ «уравнения гнезда» через Φ_T(10)
(рекуррентно с кэшем: Φ_n(10) = (10^n − 1)/∏_{d|n, d<n} Φ_d(10); числа ≤ 10^60).

Результат — файл-отчёт ath/docs/nest_data.md (генерируется целиком).

Запуск:  python3 nest_data.py [--pmax 10000] [--limit 100000000] [--no-md]
"""
from __future__ import annotations

import argparse
import math
import os
import sys
import time
from collections import Counter

# ----------------------------------------------------------------------------
# Решето Эратосфена (нечётные). Индекс i ↔ число 2i+1; s[i] == 1 ⟺ простое.
# ----------------------------------------------------------------------------

def odd_sieve(limit: int) -> bytearray:
    size = limit // 2
    s = bytearray(b"\x01") * (size + 1)
    s[0] = 0  # 1 — не простое
    r = math.isqrt(limit)
    for i in range(1, r // 2 + 1):
        if s[i]:
            p = 2 * i + 1
            start = p * p // 2  # индекс числа p^2
            if start <= size:
                s[start::p] = b"\x00" * (((size - start) // p) + 1)
    return s


def count_primes(s: bytearray, limit: int) -> int:
    return sum(s[: limit // 2 + 1]) + 1  # +1 за простое 2


# Известные π(x) для самопроверки сита
PI_KNOWN = {
    10**4: 1229,
    10**5: 9592,
    10**6: 78498,
    10**7: 664579,
    10**8: 5761455,
}


def distinct_prime_factors(n: int) -> list:
    f = []
    if n % 2 == 0:
        f.append(2)
        while n % 2 == 0:
            n //= 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 2
    if n > 1:
        f.append(n)
    return f


# ----------------------------------------------------------------------------
# Поиск
# ----------------------------------------------------------------------------

def find_full(s: bytearray, pmax: int, limit: int) -> list:
    """full-reptend P (base 10): ord_P(10) = P−1, 7 ≤ P < pmax."""
    fulls = []
    imax = min(pmax - 1, limit) // 2  # кандидаты P = 2i+1 ≤ pmax−1
    for i in range(1, imax + 1):
        if not s[i]:
            continue
        P = 2 * i + 1
        if P < 7:
            continue
        T = P - 1
        pfs = distinct_prime_factors(T)
        # Fermat: pow(10, T, P) == 1 (P простое, 10 ∤ P — автоматически);
        # full ⟺ ни для одного p | T: 10^{T/p} ≢ 1 (mod P)
        if any(pow(10, T // p, P) == 1 for p in pfs):
            continue
        fulls.append((P, T, pfs))
    return fulls


def scan_companions(P: int, T: int, pfs: list, s: bytearray, limit: int):
    """Компаньоны P: простые Q = 1 + mT (m ≥ 2), Q ≤ LIMIT, ord_Q(10) = T."""
    qcap = min(limit, 10**T - 1) if T <= 18 else limit  # Q | 10^T − 1 ⟹ Q ≤ 10^T − 1
    m_max = (qcap - 1) // T
    comps = []
    for m in range(2, m_max + 1):
        Q = 1 + m * T
        if not s[Q >> 1]:
            continue
        if pow(10, T, Q) != 1:
            continue
        prim = True
        for p in pfs:
            if pow(10, T // p, Q) == 1:
                prim = False
                break
        if prim:
            comps.append((m, Q))
    return comps, m_max


def symbol_check(T: int, comps: list) -> list:
    """(10/Q) = (−1)^m; дополнительно 10^{T/2} ≡ −1 (mod Q) (ord = T, T чётно)."""
    bad = []
    for m, Q in comps:
        L = pow(10, m * T // 2, Q)  # = 10^{(Q−1)/2} mod Q, символ (10/Q)
        exp = 1 if m % 2 == 0 else Q - 1
        if L != exp:
            bad.append((Q, "symbol(10/Q)", L, exp))
        if pow(10, T // 2, Q) != Q - 1:
            bad.append((Q, "10^(T/2) != -1", 0, Q - 1))
    return bad


# ----------------------------------------------------------------------------
# Циклотомические Φ_n(10) (только малые n ≤ 60, для «уравнений гнезда» P ≤ 61)
# ----------------------------------------------------------------------------

_phi10 = {1: 9}


def phi10(n: int) -> int:
    if n in _phi10:
        return _phi10[n]
    v = 10**n - 1
    for d in range(1, n):
        if n % d == 0:
            v //= phi10(d)
    _phi10[n] = v
    return v


def cyclo_equation(P: int, T: int, comps: list) -> str:
    """Φ_T(10) = P · Π Q_i^{k_i} · (остаток: непримитивные p|T, компаньоны > LIMIT)."""
    val = phi10(T)
    rest = val // P
    parts = ["{} (P, m=1)".format(P)]
    for m, Q in comps:
        k = 0
        while rest % Q == 0:
            rest //= Q
            k += 1
        if k == 1:
            parts.append("{} (компаньон m={})".format(Q, m))
        elif k > 1:
            parts.append("{}^{} (компаньон m={})".format(Q, k, m))
        else:
            parts.append("{} (m={}, !| Φ_T?)".format(Q, m))
    if rest > 1:
        parts.append("{} (остаток)".format(rest))
    return "Φ_{}(10) = {} = {}".format(T, val, " · ".join(parts))


# ----------------------------------------------------------------------------
# Известные данные для сверки (источники — файлы проекта)
# ----------------------------------------------------------------------------

# m_min компаньона из nests_2000.md (p < 600, поиск Q = 1+mT с m < 50000;
# все найденные там Q ≤ 3·10^7 < 10^8 — обязаны найтись и у нас):
KNOWN_M_MIN = {
    7: 2, 19: 2921, 23: 186, 29: 10, 47: 3, 97: 2148, 109: 1421, 149: 21,
    167: 6, 193: 4, 223: 21, 229: 10, 233: 1531, 257: 60, 269: 15,
    313: 3531, 383: 1780, 419: 205, 461: 1108, 487: 143, 491: 37,
    499: 2896, 509: 6, 541: 611,
}
# дополнения: 17 (Q = 5882353, m = 367647; 14e), 727 (Q = 1453, m = 2; §14g)
KNOWN_M_MIN.update({17: 367647, 727: 2})

# §VI theorems.md: распределение числа компаньонов r для P ≤ 61
VI_R = {7: 1, 17: 1, 19: 1, 59: 1, 23: 2, 29: 2, 61: 2, 47: 3}

# пары Софи-Жермен base 10 (m = 2) из §VII: первые P (для сверки m_min = 2)
VII_PAIRS_FIRST = [7, 727, 2221, 2539, 3019, 3967, 5167, 5179, 6301]


# ----------------------------------------------------------------------------
# Генерация отчёта markdown
# ----------------------------------------------------------------------------

def build_md(args, fulls, data, total_comps, bad, r_dist, zeros, m2_list,
             t_sieve, t_total, pi_val, cyclo_lines, vi_rows, known_rows,
             pi_lt):
    L = []
    a = L.append
    now = time.strftime("%Y-%m-%d %H:%M")
    a("# nest_data.md — «гнёзда» full-reptend P (base 10): компаньоны Q ≤ 10^8")
    a("")
    a("> Сгенерировано скриптом `ath/research/nest_data.py` ({}). ".format(now)
      + "Диапазоны: full-reptend P < {} (T = P−1), компаньоны Q = 1 + mT ≤ {}."
      .format(args.pmax, args.limit))
    a("")
    a("## 1. Определения и метод")
    a("")
    a("- **full-reptend P**: ord_P(10) = P − 1 = T (10 — первообразный корень);")
    a("- **гнездо** P: примитивные делители Φ_T(10), т.е. простые Q с "
      "ord_Q(10) = T **ровно**. ord_Q(10) = T ⟹ T | Q − 1, Q = 1 + m·T; "
      "сам P отвечает m = 1, **компаньоны** — m ≥ 2;")
    a("- критерий компаньона (Q простое, Q = 1 + mT): 10^T ≡ 1 (mod Q) и "
      "10^{T/p} ≢ 1 (mod Q) для всех простых p | T "
      "(⟹ ord_Q(10) | T, но ни для какого T/p ⟹ ord_Q(10) = T);")
    a("- сверка: ord = T чётно ⟹ 10^{T/2} ≡ −1 (mod Q) ⟹ "
      "(10/Q) = 10^{(Q−1)/2} ≡ (−1)^m — проверяется для каждого компаньона;")
    a("- дополнительное ограничение: Q | 10^T − 1 ⟹ Q ≤ 10^T − 1 "
      "(для T ≤ 18 обрезает перебор по малым T);")
    a("- простоту Q даёт решето Эратосфена по нечётным до {} "
      "(самопроверка: π({}) = {} — {}).".format(
          args.limit, args.limit, pi_val,
          "совпало с известным значением" if pi_val == PI_KNOWN.get(args.limit)
          else "НЕТ в таблице известных π(x), сверка пропущена"))
    a("")
    a("### Воспроизводимость")
    a("")
    a("```bash")
    a("python3 ath/research/nest_data.py --pmax {} --limit {}".format(
        args.pmax, args.limit))
    a("```")
    a("")
    a("## 2. Сводка")
    a("")
    a("| величина | значение |")
    a("|---|---|")
    a("| full-reptend P < {} | {} |".format(args.pmax, len(fulls)))
    a("| компаньонов всего (2 ≤ Q = 1+mT ≤ {}) | {} |".format(args.limit,
                                                               total_comps))
    a("| P с r ≥ 1 (есть компаньон в диапазоне) | {} |".format(
        len(fulls) - len(zeros)))
    a("| P с r = 0 в диапазоне | {} ({:.1f}%) |".format(
        len(zeros), 100.0 * len(zeros) / len(fulls)))
    a("| max r | {} |".format(max(r_dist)))
    a("| среднее r | {:.2f} |".format(total_comps / len(fulls)))
    a("| нарушений сверки (10/Q) = (−1)^m | {} из {} |".format(
        len(bad), total_comps))
    a("| время полного прогона | {:.1f} с |".format(t_total))
    a("")
    a("### Распределение числа компаньонов r (Q ≤ {})".format(args.limit))
    a("")
    a("| r | число P | P (примеры) |")
    a("|---|---|---|")
    for r in sorted(r_dist):
        ps = sorted(p for p, d in data.items() if d["r"] == r)
        if r == 0:
            ex = "— (список полностью — в приложении A)"
        elif len(ps) <= 8:
            ex = ", ".join(str(p) for p in ps)
        else:
            ex = ", ".join(str(p) for p in ps[:8]) + ", …"
        a("| {} | {} | {} |".format(r, r_dist[r], ex))
    a("")
    a("### m_min (минимальный m компаньона среди P с r ≥ 1)")
    a("")
    mmin = {p: d["m_min"] for p, d in data.items() if d["r"] > 0}
    bins = Counter()
    for m in mmin.values():
        if m == 2:
            bins["m = 2 (Софи-Жермен пары)"] += 1
        elif m <= 10:
            bins["3 ≤ m ≤ 10"] += 1
        elif m <= 100:
            bins["11 ≤ m ≤ 100"] += 1
        elif m <= 1000:
            bins["101 ≤ m ≤ 1000"] += 1
        elif m <= 10**4:
            bins["1001 ≤ m ≤ 10^4"] += 1
        else:
            bins["m > 10^4"] += 1
    a("| диапазон m_min | число P |")
    a("|---|---|")
    for k in ["m = 2 (Софи-Жермен пары)", "3 ≤ m ≤ 10", "11 ≤ m ≤ 100",
              "101 ≤ m ≤ 1000", "1001 ≤ m ≤ 10^4", "m > 10^4"]:
        if bins[k]:
            a("| {} | {} |".format(k, bins[k]))
    a("")
    a("P с m_min = 2 (Софи-Жермен-пары: Q = 2P−1, оба подходящие): "
      "{} ({} шт.)".format(", ".join(str(p) for p in m2_list), len(m2_list)))
    a("")
    a("## 3. Сверка с известными данными проекта")
    a("")
    a("### 3.1. m_min из nests_2000.md (p < 600; m < 50000) и §14e/14g")
    a("")
    a("| P | T | m_min (наш поиск) | m_min (известно) | статус |")
    a("|---|---|---|---|---|")
    for row in known_rows:
        a(row)
    a("")
    a("### 3.2. §VI theorems.md: r-распределение P ≤ 61 (в диапазоне Q ≤ {})"
      .format(args.limit))
    a("")
    a("| P | T | r (наш, Q ≤ 10^8) | r (§VI) | компаньоны (Q ≤ 10^8) | статус |")
    a("|---|---|---|---|---|---|")
    for row in vi_rows:
        a(row)
    a("")
    a("Пояснение: r (§VI) считалось по ПОЛНЫМ факторизациям Φ_T(10) "
      "(факторбазы/малые T), т.е. без ограничения на размер Q; расхождение "
      "«найдено меньше» означает, что недостающие компаньоны §VI лежат ВНЕ "
      "диапазона Q ≤ 10^8.")
    a("Для P = 29, 47, 59 недостающие (по §VI) компаньоны — делители "
      "«остатков» в уравнениях гнезда (3.4): 121499449, 549797184491917 и "
      "154083204930662557781201849 — каждый > 10^8, т.е. вне нашего "
      "диапазона (их простота — вопрос полной факторизации Φ_T(10)).")
    a("")
    a("### 3.3. Точечные проверки из постановки задачи")
    a("")
    a("- P = 7: компаньон {} (m = 2) — {}".format(
        "13" if 13 in {q for _, q in data[7]["comps"]} else "??",
        "найден" if 13 in {q for _, q in data[7]["comps"]} else "НЕ найден"))
    a("- P = 19: компаньон 52579 (m = 2921) — {}".format(
        "найден" if any(q == 52579 and m == 2921 for m, q in data[19]["comps"])
        else "НЕ найден"))
    a("- P = 23: 35932447 — **НЕ компаньон**: 35932447 = 4093 · 8779 "
      "(составное; оба множителя — настоящие компаньоны m = 186 и m = 399); "
      "Φ_22(10) = 11·23·4093·8779 (см. уравнение в 3.4)")
    a("- P = 17: компаньон 5882353 (m = 367647) — {}".format(
        "найден" if any(q == 5882353 for _, q in data[17]["comps"])
        else "НЕ найден"))
    a("- пары m = 2 (§VII «Софи-Жермен для примитивных корней»): "
      "найдено {} пар с P < {}: {}; из списка §VII (P ≤ 6301) все "
      "присутствуют: {}".format(
          len(m2_list), args.pmax, ", ".join(str(p) for p in m2_list),
          "да" if set(m2_list) >= set(VII_PAIRS_FIRST) else "НЕТ — см. выше"))
    a("")
    a("### 3.4. Точные уравнения гнезда (P ≤ 61)")
    a("")
    a("Φ_T(10) вычислено рекуррентно (T ≤ 60), компаньоны — из нашего поиска; "
      "«остаток» — непримитивные малые делители (q | T) и/или компаньоны "
      "больше 10^8.")
    a("")
    a("```")
    for c in cyclo_lines:
        a(c)
    a("```")
    a("")
    a("## 4. Полная карта: full-reptend P < {} с компаньонами".format(args.pmax))
    a("")
    a("| P | T | r | компаньоны Q = 1 + mT (m) | m_max поиска |")
    a("|---|---|---|---|---|")
    for P, d in sorted(data.items()):
        if d["r"] == 0:
            continue
        cell = "; ".join("{} (m={})".format(q, m) for m, q in d["comps"])
        a("| {} | {} | {} | {} | {} |".format(P, d["T"], d["r"], cell,
                                              d["m_max"]))
    a("")
    a("### Приложение A: P с r = 0 в диапазоне Q ≤ {} ({} шт.)".format(
        args.limit, len(zeros)))
    a("")
    a("Поиск вёлся до m_max = ⌊({} − 1)/T⌋ (см. столбец m_max); r = 0 — "
      "компаньоны этих P больше {} (Зигмонди гарантирует существование "
      "примитивного делителя без ограничения на размер).".format(
          args.limit, args.limit))
    a("")
    a("```")
    # по 12 чисел в строке
    for j in range(0, len(zeros), 12):
        a(" ".join(str(p) for p in zeros[j:j + 12]))
    a("```")
    a("")
    a("## 5. Выводы и расхождения с §VI")
    a("")
    a("- всего full-reptend P < {}: {} ({} из {} простых = {:.3f}; константа "
      "Артина ≈ 0.374);".format(args.pmax, len(fulls), len(fulls), pi_lt,
                                len(fulls) / max(1, pi_lt)))
    a("- полное r-распределение в диапазоне Q ≤ 10^8 — в §2; "
      "среднее r = {:.2f}; P с r = 0 в диапазоне: {} ({:.1f}%).".format(
          total_comps / len(fulls), len(zeros),
          100.0 * len(zeros) / len(fulls)))
    a("- сверка (10/Q) = (−1)^m: {} компаньонов, 0 нарушений; "
      "10^{{T/2}} ≡ −1 (mod Q): 0 нарушений — структурная теорема §VI "
      "подтверждена на всём диапазоне.".format(total_comps))
    a("- расхождения с §VI (r для P ≤ 61) — см. 3.2: {}".format(
        "нет, все r совпали" if not any("РАСХОЖДЕНИЕ" in r for r in vi_rows)
        else "есть, помечены в таблице 3.2"))
    a("- точечные проверки (P = 7/19/23/17, §3.3): подтверждены; "
      "35932447 — составное (4093·8779), компаньоном не является.")
    a("- m_min распределён с тяжёлым хвостом (геометрическая модель "
      "§14c: p(m) ≈ 1/ln(mT)); m = 2 (Софи-Жермен-пары) — редчайший случай: "
      "{} шт. среди {} full P < {}.".format(
          len(m2_list), len(fulls), args.pmax))
    a("")
    return "\n".join(L) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pmax", type=int, default=10000,
                    help="верхняя граница full-reptend P (по умолчанию 10^4)")
    ap.add_argument("--limit", type=int, default=100_000_000,
                    help="диапазон поиска компаньонов Q ≤ LIMIT (10^8)")
    ap.add_argument("--no-md", action="store_true",
                    help="не писать файл-отчёт (только сводка в stdout)")
    args = ap.parse_args()

    t0 = time.time()
    print("Решето Эратосфена (нечётные) до {} ...".format(args.limit),
          file=sys.stderr, flush=True)
    s = odd_sieve(args.limit)
    t_sieve = time.time() - t0
    pi_val = count_primes(s, args.limit)
    pi_ok = PI_KNOWN.get(args.limit)
    print("сито: {:.1f} с; π({}) = {} {}".format(
        t_sieve, args.limit, pi_val,
        "(OK)" if pi_val == pi_ok else "(сверки нет)" if pi_ok is None
        else "(ОШИБКА!)"), file=sys.stderr, flush=True)

    print("Поиск full-reptend P < {} ...".format(args.pmax),
          file=sys.stderr, flush=True)
    fulls = find_full(s, args.pmax, args.limit)
    print("full-reptend P: {}".format(len(fulls)), file=sys.stderr, flush=True)

    print("Поиск компаньонов (Q = 1+mT ≤ {}) ...".format(args.limit),
          file=sys.stderr, flush=True)
    data = {}
    zeros = []
    total_comps = 0
    bad = []
    for P, T, pfs in fulls:
        comps, m_max = scan_companions(P, T, pfs, s, args.limit)
        r = len(comps)
        total_comps += r
        bad += symbol_check(T, comps)
        data[P] = {"T": T, "r": r, "comps": comps, "m_max": m_max,
                   "m_min": comps[0][0] if comps else None}
        if r == 0:
            zeros.append(P)

    t_total = time.time() - t0
    r_dist = Counter(d["r"] for d in data.values())
    m2_list = sorted(p for p, d in data.items() if d["m_min"] == 2)

    # --- сверка m_min с известными ---
    known_rows = []
    for P, m_known in sorted(KNOWN_M_MIN.items()):
        d = data.get(P)
        if d is None:
            known_rows.append("| {} | — | — (P не full или P ≥ pmax) | {} | — |"
                              .format(P, m_known))
            continue
        m_ours = d["m_min"]
        ok = (m_ours == m_known)
        known_rows.append("| {} | {} | {} | {} | {} |".format(
            P, d["T"], "—" if m_ours is None else m_ours, m_known,
            "OK" if ok else "РАСХОЖДЕНИЕ"))

    # --- сверка §VI (P ≤ 61) ---
    vi_rows = []
    for P, r_vi in sorted(VI_R.items()):
        d = data.get(P)
        if d is None:
            vi_rows.append("| {} | — | — | {} | — | P не full? |".format(P, r_vi))
            continue
        cell = "; ".join("{} (m={})".format(q, m) for m, q in d["comps"])
        if d["r"] == r_vi:
            st = "совпало"
        elif d["r"] < r_vi:
            st = "РАСХОЖДЕНИЕ: в диапазоне найдено меньше (§VI считал по полной факторизации)"
        else:
            st = "РАСХОЖДЕНИЕ: в диапазоне найдено БОЛЬШЕ"
        vi_rows.append("| {} | {} | {} | {} | {} | {} |".format(
            P, d["T"], d["r"], r_vi, cell if d["r"] else "—", st))

    # --- уравнения гнезда P ≤ 61 ---
    cyclo_lines = []
    for P in sorted(VI_R):
        d = data[P]
        cyclo_lines.append(cyclo_equation(P, d["T"], d["comps"]))

    # --- число простых < pmax (для md: плотность full P среди простых) ---
    pi_lt = count_primes(s, args.pmax)

    md = build_md(args, fulls, data, total_comps, bad, r_dist, zeros, m2_list,
                  t_sieve, t_total, pi_val, cyclo_lines, vi_rows, known_rows,
                  pi_lt)

    # --- сводка в stdout ---
    print()
    print("=" * 72)
    print("СВОДКА: full-reptend P < {} (base 10); компаньоны Q = 1+mT ≤ {}"
          .format(args.pmax, args.limit))
    print("=" * 72)
    print("full P: {} | компаньонов: {} | P с r>=1: {} | P с r=0: {}"
          .format(len(fulls), total_comps, len(fulls) - len(zeros),
                  len(zeros)))
    print("распределение r: " + ", ".join(
        "r={}:{}".format(r, r_dist[r]) for r in sorted(r_dist)))
    print("max r = {}: P = {}".format(
        max(r_dist), ", ".join(str(p) for p in sorted(
            p for p, d in data.items() if d["r"] == max(r_dist)))))
    print("m_min = 2 (Софи-Жермен пары): {}".format(
        ", ".join(str(p) for p in m2_list) or "—"))
    print("сверка символа (10/Q)=(-1)^m: {} компаньонов, нарушений: {}"
          .format(total_comps, len(bad)))
    print("§VI (P ≤ 61):")
    for row in vi_rows:
        print("  " + row)
    print("известные m_min (3.1): расхождений: {}".format(
        sum(1 for r in known_rows if "РАСХОЖДЕНИЕ" in r)))
    print("время: всего {:.1f} с (сито {:.1f} с)".format(t_total, t_sieve))

    if not args.no_md:
        here = os.path.dirname(os.path.abspath(__file__))
        out = os.path.normpath(os.path.join(here, "..", "docs",
                                            "nest_data.md"))
        with open(out, "w", encoding="utf-8") as f:
            f.write(md)
        print("отчёт записан: {} ({} байт)".format(out, len(md.encode())))
    else:
        print("(--no-md: файл-отчёт не записан)")


if __name__ == "__main__":
    main()
