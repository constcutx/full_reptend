#!/usr/bin/env python3
"""prime_net_mechanism.py — проверка МЕХАНИЗМА «сети простых» (22.12.2026).

Часть A. Подстроки периода и floor(j·b^k/P).
  Для пар (P,b), P простое <= 40000, b=2..30, T=ord_P(b)<=200:
    * проверяем ПОБИЧНО: значение k-цифрового циклического блока, начинающегося в позиции i,
      равно floor(r_i·b^k/P), где r_i = b^i mod P (k<=min(L,T), L=6);
    * проверяем равенство множеств {блоки длины k} = {floor(j·b^k/P): j∈H},
      H = {b^i mod P: i=0..T-1} (для k<=6 — на всех парах; для k<=T — на парах с T<=24);
    * сравниваем с перебором ВСЕХ j=1..P-1: равенство множеств тогда и только тогда, когда
      T=P-1 (b — первообразный корень mod P); иначе появляются лишние значения/простые.
      Исчерпывающе — на парах с P<=300; отдельно — показательные примеры.

Часть B. Простые множители вращений и делители b^T-1.
  Для всех пар (P,b) с T<=12 (именно при T<=12 primes_closure берёт factors вращений):
    * проверяем R_i = r_i·(b^T-1)/P (вращение как число);
    * проверяем разложение множества простых множителей вращений:
          primes(rotations) = primes(Q) ∪ primes(H),  Q=(b^T-1)/P, H={b^i mod P};
    * классифицируем каждый простой q: делит ли q число b^T-1 (циклотомический, d=ord_q(b))
      или пришёл только из множителя j∈H (<P);
    * таблица по циклотомическим d | T; примеры (P=7,b=10), (P=7,b=2), (P=3,b=8 — P|Q).

Запуск: python3 math/research/prime_net_mechanism.py
Результат: math/research/prime_net_mechanism.json (+ печать).
"""
from __future__ import annotations

import json
import os
import time
from collections import Counter, defaultdict

from sympy import isprime, primerange

import prime_net_core as core
from primes_closure import neighbours as ref_neighbours  # эталон для сверки (не используется в цикле)

HERE = os.path.dirname(os.path.abspath(__file__))
N = 40000
BMAX = 30
LMAX = 6
TMAX = 200


def divisors(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def digits_and_rems(P: int, b: int, T: int):
    """Цифры периода 1/P длины T и остатки r_i=b^i mod P (r_0=1)."""
    d = []
    r = 1
    rems = [1 % P]  # r_0; для P>1 это 1 (P простое >=2, кроме P=2: 1%2=1)
    for _ in range(T):
        r *= b
        d.append(r // P)
        r %= P
        rems.append(r)
    # rems[i] для i=0..T-1 — остаток перед i-й цифрой: r_i = b^i mod P
    return d, rems[:T]


# ============================ ЧАСТЬ A =======================================
def part_a(primes_lim: list[int]):
    t0 = time.time()
    universe = []
    for P in primes_lim:
        for b in range(2, BMAX + 1):
            if b % P == 0:
                continue
            T = core.order_mod(b, P)
            if 0 < T <= TMAX:
                universe.append((P, b, T))

    per_block_checks = 0
    per_block_mismatch = 0
    set_checks = 0
    set_mismatch = 0
    code_sub_checks = 0
    code_sub_mismatch = 0
    full_checks = 0
    full_mismatch = 0
    pow_cache = {b: [1] + [b ** k for k in range(1, LMAX + 1)] for b in range(2, BMAX + 1)}
    full_pairs = 0
    pair_data = []

    for P, b, T in universe:
        d, rems = digits_and_rems(P, b, T)
        H = sorted(set(rems))
        if T == P - 1:
            full_pairs += 1
        K = min(LMAX, T)
        pw = pow_cache[b]
        for k in range(1, K + 1):
            blocks_all = []
            blocks_code = []
            for i in range(T):
                n = 0
                if d[i] != 0:
                    for j in range(k):
                        n = n * b + d[(i + j) % T]
                    blocks_code.append(n)
                # блок с ведущим нулём (для проверки тождества floor)
                m = 0
                for j in range(k):
                    m = m * b + d[(i + j) % T]
                blocks_all.append(m)
                exp = (rems[i] * pw[k]) // P
                per_block_checks += 1
                if m != exp:
                    per_block_mismatch += 1
            s_all = set(blocks_all)
            s_h = {(j * pw[k]) // P for j in H}
            set_checks += 1
            if s_all != s_h:
                set_mismatch += 1
            # то, что реально берёт код: старт с ненулевой цифры
            s_code = set(blocks_code)
            s_code_floor = {(j * pw[k]) // P for j in H
                            if (j * pw[k]) // P >= b ** (k - 1)}  # старшая цифра != 0
            code_sub_checks += 1
            if s_code != s_code_floor:
                code_sub_mismatch += 1
        # полная проверка k<=T на коротких периодах
        if T <= 24:
            pows = [1]
            for k in range(1, T + 1):
                pows.append(pows[-1] * b)
            for k in range(1, T + 1):
                for i in range(T):
                    m = 0
                    for j in range(k):
                        m = m * b + d[(i + j) % T]
                    exp = (rems[i] * pows[k]) // P
                    full_checks += 1
                    if m != exp:
                        full_mismatch += 1

    # --- перебор ВСЕХ j=1..P-1 для малых P (P<=300): когда совпадает? ---
    allj_pairs = 0
    allj_equal = 0
    allj_equal_where_full = 0
    allj_nonfull_pairs = 0
    allj_extra_pairs = 0
    allj_extra_prime_examples = []
    allj_extra_prime_pairs = 0
    for P, b, T in universe:
        if P > 300:
            continue
        allj_pairs += 1
        d, rems = digits_and_rems(P, b, T)
        H = set(rems)
        K = min(LMAX, T)
        pair_equal = True
        pair_extra = False
        pair_extra_prime = False
        for k in range(1, K + 1):
            bk = b ** k
            S = set()
            for i in range(T):
                m = 0
                for j in range(k):
                    m = m * b + d[(i + j) % T]
                S.add(m)
            A = {(j * bk) // P for j in range(1, P)}
            if A != S:
                pair_equal = False
                pair_extra = True
                extra = A - S
                for v in sorted(extra):
                    if v >= 2 and isprime(v):
                        pair_extra_prime = True
                        if len(allj_extra_prime_examples) < 12:
                            allj_extra_prime_examples.append(
                                {"P": P, "b": b, "T": T, "k": k, "extra_prime": int(v),
                                 "in_H": int(v) in {(jj * bk) // P for jj in H},
                                 "digits": "".join(map(str, d))})
                        break
        if pair_equal:
            allj_equal += 1
            if T == P - 1:
                allj_equal_where_full += 1
        else:
            allj_nonfull_pairs += 1
            if T == P - 1:
                # теоретически невозможно
                pass
        if pair_extra:
            allj_extra_pairs += 1
        if pair_extra_prime:
            allj_extra_prime_pairs += 1

    # --- показательные примеры ---
    examples = []
    for (P, b) in [(7, 10), (7, 2), (13, 10), (17, 10), (3, 8), (19, 10)]:
        if b % P == 0:
            continue
        T = core.order_mod(b, P)
        if T == 0 or T > TMAX:
            continue
        d, rems = digits_and_rems(P, b, T)
        H = sorted(set(rems))
        ex = {"P": P, "b": b, "T": T, "full_reptend": (T == P - 1), "digits": "".join(map(str, d)),
              "H": H, "H_size": len(H)}
        # k=2 (или 1, если T<2)
        k = min(2, T)
        bk = b ** k
        S = set()
        for i in range(T):
            m = 0
            for j in range(k):
                m = m * b + d[(i + j) % T]
            S.add(m)
        A = {(j * bk) // P for j in range(1, P)}
        ex.update({"k": k, "S": sorted(S), "A": sorted(A),
                   "S_eq_A": S == A, "A_minus_S": sorted(A - S)[:20],
                   "extra_primes": sorted(v for v in (A - S) if v >= 2 and isprime(v))[:10],
                   "extra_prime_count": sum(1 for v in (A - S) if v >= 2 and isprime(v))})
        examples.append(ex)

    res = {
        "universe_pairs": len(universe),
        "full_reptend_pairs_T_eq_P_minus_1": full_pairs,
        "per_block_checks": per_block_checks, "per_block_mismatch": per_block_mismatch,
        "set_checks_all_j_in_H": set_checks, "set_mismatch_all_j_in_H": set_mismatch,
        "code_substring_checks": code_sub_checks, "code_substring_mismatch": code_sub_mismatch,
        "full_k_le_T_checks_T_le_24": full_checks, "full_k_le_T_mismatch": full_mismatch,
        "allj_macro": {
            "P_limit": 300, "pairs": allj_pairs,
            "pairs_where_all_j_equals_substrings": allj_equal,
            "of_them_T_eq_P_minus_1": allj_equal_where_full,
            "pairs_nonfull": allj_nonfull_pairs,
            "pairs_with_extra_values": allj_extra_pairs,
            "pairs_with_extra_PRIME_values": allj_extra_prime_pairs,
            "extra_prime_examples": allj_extra_prime_examples,
        },
        "examples": examples,
        "time_s": round(time.time() - t0, 2),
    }
    return res


# ============================ ЧАСТЬ B =======================================
def factor_set(n: int) -> set[int]:
    return set(int(q) for q in core.factor_keys(n))


def part_b(primes_lim: list[int]):
    t0 = time.time()
    pairs = []
    for P in primes_lim:
        for b in range(2, BMAX + 1):
            if b % P == 0:
                continue
            T = core.order_mod(b, P)
            if 0 < T <= 12:
                pairs.append((P, b, T))

    mism_rot_formula = 0
    mism_factor_union = 0
    n_rot = 0
    inc_total = 0            # (pair, q) вхождений
    inc_cyc = 0              # q | b^T-1
    inc_noncyc = 0           # q только из j (q ∤ b^T-1)
    pairs_with_all_cyc = 0
    pairs_P_in_rot = 0
    pairs_P2_div = 0
    d_inc = Counter()        # минимальное d (ord_q(b)) -> число вхождений (pair,q)
    d_pairs = defaultdict(set)  # d -> set of (P,b)
    d_examples = {}          # d -> (P,b,q)
    q_noncyc_top = Counter()
    overlap_cyc_j = 0        # q циклотомический, но входит и в j
    pairs_details = []
    # примеры
    example_keys = [(7, 10), (7, 2), (3, 8)]
    examples = {}

    for P, b, T in pairs:
        bT1 = b ** T - 1
        Q = bT1 // P
        d, rems = digits_and_rems(P, b, T)
        H = rems  # r_0..r_{T-1}
        # вращения
        rots = []
        for i in range(T):
            n = 0
            for k in range(T):
                n = n * b + d[(i + k) % T]
            rots.append(n)
            n_rot += 1
            if n != rems[i] * Q:
                mism_rot_formula += 1
        qrot = set()
        for n in rots:
            qrot |= factor_set(n)
        Qfac = factor_set(Q)
        Hfac = set()
        for r in set(H):
            Hfac |= factor_set(r)
        if qrot != (Qfac | Hfac):
            mism_factor_union += 1
        bTfac = factor_set(bT1)

        # классификация
        for q in qrot:
            inc_total += 1
            if q in bTfac:  # q | b^T - 1
                inc_cyc += 1
                # минимальное d | T с pow(b,d,q)==1 (ord_q(b))
                dd = None
                for cand in divisors(T):
                    if pow(b, cand, q) == 1:
                        dd = cand
                        break
                if dd is None:
                    dd = T  # не должно случаться
                if q in Hfac:
                    overlap_cyc_j += 1
                d_inc[dd] += 1
                d_pairs[dd].add((P, b))
                d_examples.setdefault(dd, (P, b, q))
            else:
                inc_noncyc += 1
                q_noncyc_top[q] += 1
                if q not in Hfac:
                    mism_factor_union += 1  # нарушение разложения

        if all(q in bTfac for q in qrot):
            pairs_with_all_cyc += 1
        p_in = P in qrot
        p2 = (bT1 % (P * P) == 0)
        if p_in:
            pairs_P_in_rot += 1
        if p2:
            pairs_P2_div += 1
        if p_in != p2:
            # ожидаем: P входит в вращение <=> P^2 | b^T-1 (тогда P | Q)
            pass

        if (P, b) in example_keys:
            # рекурсивно Φ_d(b)
            phiv = {}

            def phi_val(nn):
                if nn in phiv:
                    return phiv[nn]
                v = b ** nn - 1
                for e in divisors(nn):
                    if e < nn:
                        v //= phi_val(e)
                phiv[nn] = v
                return v

            phis = {dd: phi_val(dd) for dd in divisors(T)}
            ex = {
                "P": P, "b": b, "T": T, "digits": "".join(map(str, d)),
                "rems_H": H, "bT1": bT1, "Q": Q,
                "bT1_factor": {int(q): int(e) for q, e in __import__("sympy").factorint(bT1).items()},
                "Q_factors": sorted(Qfac), "H_factors": sorted(Hfac),
                "rotations": rots,
                "rot_factorizations": {int(n): {int(q): int(e) for q, e in __import__("sympy").factorint(n).items()} for n in rots},
                "rotation_primes": sorted(qrot),
                "cyclotomic": {dd: {"Phi": int(phis[dd]),
                                    "factors": sorted(int(q) for q in __import__("sympy").factorint(phis[dd]).keys())}
                               for dd in divisors(T)},
                "P_in_rotations": p_in, "P2_divides_bT1": p2,
            }

            def q_class(q):
                if q not in bTfac:
                    return "non-cyclotomic (from j)"
                for cand in divisors(T):
                    if pow(b, cand, q) == 1:
                        return f"Phi_{cand}(b)"
                return "?"

            ex["classification"] = {int(q): q_class(q) for q in sorted(qrot)}
            examples[f"P={P},b={b}"] = ex
        if len(pairs_details) < 0:
            pairs_details.append((P, b, T))

    # сводка по d
    d_table = {}
    for dd in sorted(d_inc):
        d_table[dd] = {"incidences": d_inc[dd], "pairs": len(d_pairs[dd]),
                       "example": d_examples.get(dd)}
    res = {
        "pairs_T_le_12": len(pairs),
        "rotations_checked": n_rot,
        "mismatch_rotation_formula_R_eq_rQ": mism_rot_formula,
        "mismatch_factor_union": mism_factor_union,
        "incidences_pair_q": inc_total,
        "incidences_cyclotomic_q_divides_bT1": inc_cyc,
        "incidences_noncyclotomic_from_j": inc_noncyc,
        "share_cyclotomic_pct": round(100.0 * inc_cyc / max(1, inc_total), 2),
        "pairs_all_rotation_primes_cyclotomic": pairs_with_all_cyc,
        "pairs_P_in_rotations": pairs_P_in_rot,
        "pairs_P2_divides_bT1": pairs_P2_div,
        "overlap_cyc_and_j": overlap_cyc_j,
        "noncyclotomic_top_primes": q_noncyc_top.most_common(20),
        "cyclotomic_d_table": d_table,
        "examples": examples,
        "time_s": round(time.time() - t0, 2),
    }
    return res


def main():
    primes_lim = list(primerange(2, N + 1))
    print(f"prime_net_mechanism: N={N}, b<= {BMAX}, L={LMAX}, Tmax={TMAX}")
    print("\n=== ЧАСТЬ A: подстроки = floor(j*b^k/P) ===")
    ta = part_a(primes_lim)
    print(f"пар (P,b): {ta['universe_pairs']} (из них T=P-1: {ta['full_reptend_pairs_T_eq_P_minus_1']})")
    print(f"побичных проверок (k<=6): {ta['per_block_checks']}, расхождений: {ta['per_block_mismatch']}")
    print(f"равенство множеств {{блоки}} = {{floor(j b^k/P): j in H}}, k<=6: "
          f"{ta['set_checks_all_j_in_H']} проверок, расхождений: {ta['set_mismatch_all_j_in_H']}")
    print(f"то же для подстрок кода (ведущая цифра != 0): {ta['code_substring_checks']} проверок, "
          f"расхождений: {ta['code_substring_mismatch']}")
    print(f"полная проверка k<=T (пары с T<=24): {ta['full_k_le_T_checks_T_le_24']} проверок, "
          f"расхождений: {ta['full_k_le_T_mismatch']}")
    m = ta["allj_macro"]
    print(f"\nПеребор ВСЕХ j=1..P-1 (P<=300): пар {m['pairs']}; "
          f"совпало с подстроками: {m['pairs_where_all_j_equals_substrings']} "
          f"(из них T=P-1: {m['of_them_T_eq_P_minus_1']}); не совпало: {m['pairs_nonfull']}; "
          f"пар с лишними значениями: {m['pairs_with_extra_values']}; "
          f"пар с лишними ПРОСТЫМИ: {m['pairs_with_extra_PRIME_values']}")
    print("примеры лишних простых (j вне H):")
    for ex in m["extra_prime_examples"][:8]:
        print("  ", ex)
    print("\nПоказательные примеры (k=min(2,T)):")
    for ex in ta["examples"]:
        print(f"  P={ex['P']}, b={ex['b']}, T={ex['T']} (full={ex['full_reptend']}), digits={ex['digits']}, "
              f"H={ex['H']}; S={ex['S'][:12]}...; |S|={len(ex['S'])}, |A|={len(ex['A'])}; "
              f"S==A: {ex['S_eq_A']}; extra_primes={ex['extra_primes']} (count={ex['extra_prime_count']})")

    print("\n=== ЧАСТЬ B: factors вращений = делители b^T-1? ===")
    tb = part_b(primes_lim)
    print(f"пар с T<=12: {tb['pairs_T_le_12']}; вращений: {tb['rotations_checked']}; "
          f"расхождений R_i=r_i*(b^T-1)/P: {tb['mismatch_rotation_formula_R_eq_rQ']}; "
          f"расхождений разложения factors(rot)=factors(Q)∪factors(H): {tb['mismatch_factor_union']}")
    print(f"вхождений (пара,q): {tb['incidences_pair_q']}; циклотомических q|b^T-1: "
          f"{tb['incidences_cyclotomic_q_divides_bT1']} ({tb['share_cyclotomic_pct']}%); "
          f"не циклотомических (только из j): {tb['incidences_noncyclotomic_from_j']}")
    print(f"пар, где ВСЕ множители вращений делят b^T-1: {tb['pairs_all_rotation_primes_cyclotomic']}; "
          f"пар с P в множителях вращения: {tb['pairs_P_in_rotations']} "
          f"(пар с P^2 | b^T-1: {tb['pairs_P2_divides_bT1']})")
    print("топ нециклотомических простых (из j):", tb["noncyclotomic_top_primes"][:15])
    print("\nЦиклотомические d (q | Phi_d(b), d | T):")
    for dd, info in tb["cyclotomic_d_table"].items():
        print(f"  d={dd:2d}: вхождений {info['incidences']:4d}, пар {info['pairs']:4d}, пример {info['example']}")
    print("\nПримеры:")
    for key, ex in tb["examples"].items():
        print(f"  P={ex['P']}, b={ex['b']}, T={ex['T']}, digits={ex['digits']}, H={ex['rems_H']}")
        print(f"    b^T-1={ex['bT1']} = {ex['bT1_factor']}")
        print(f"    Q=(b^T-1)/P={ex['Q']}, Q_factors={ex['Q_factors']}, H_factors={ex['H_factors']}")
        print(f"    rotations={ex['rotations']}")
        print(f"    rotation_primes={ex['rotation_primes']}")
        print(f"    classification={ex['classification']}")
        print(f"    cyclotomic={ex['cyclotomic']}")
        print(f"    P in rotations={ex['P_in_rotations']}, P^2 | b^T-1: {ex['P2_divides_bT1']}")

    out = {"N": N, "part_a": ta, "part_b": tb}
    path = os.path.join(HERE, "prime_net_mechanism.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(f"\nJSON: {path}")


if __name__ == "__main__":
    main()
