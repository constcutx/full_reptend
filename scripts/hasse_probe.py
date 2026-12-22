#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hasse-зонд кратностей (D4-L5; продолжение d4_probe.py).
FR p (base 2), классы p ≡ 3 / 5 (mod 8): точная кратностная структура
v_f(N1) для неприводимых множителей f | h = gcd(N1, C4).

Контекст (d4_probe.md L5, theorems.md §III B, lc_squarefree.lean):
  * C4 = (x+1)(x^m+1),  m = (p−1)/2;  h = gcd(N1, C4);  δ = deg h;  LC = m+1−δ.
  * кратность f в h: e_f = min(v_f(N1), v_f(C4)) — «сверхкратности» N1
    (v_f(N1) > v_f(C4)) в h НЕ видны.
  * v_f(C4) = 2^{v2(m)}·[ord f | m_odd]: p≡3 (m нечётно): v_C4 = 1 (h
    бесквадратен); p≡5 (m = 2m′): v_C4 = 2 (h = u·v², e ∈ {1,2}).

Алгебраический инвариант кратности в F_2[x] (без полей расширений):
  f неприводим ⟹ v_f(N1) = min{ k ≥ 0 : f ∤ H_k(N1) }, где H_k — k-я
  Hasse-производная: H_k(f) = Σ C(i,k)·a_i·x^{i−k}; H_0 = id, H_1 = обычная
  производная, k!·H_k = D^k (формальная k-я производная); в char 2 k! = 0
  при k ≥ 2 ⟹ D^k ≡ 0 — «формальные производные умирают, Hasse выживают».
  Уровни:  f | H_0(N1)  ⟺  v ≥ 1
           f | H_1(N1)  ⟺  v ≥ 2   (уровень 1; gcd(N1′, h)-законы d4_probe L5)
           f | H_2(N1)  ⟺  v ≥ 3   (уровень 2: НЕ виден ни D^2 (обнулилась),
                                    ни обычной производной — «кубические»)
           f | H_k(N1)  ⟺  v ≥ k+1.

Считает для ВСЕХ исключений (δ > 0) p < LIMIT (полная перепись FR):
  * v_f(N1) делением (точно) и v_f(C4); сверка min(v, vC) = e_f и δ = Σ e·deg f;
  * верификация Hasse-критерия: (f | H_j(N1) для j < v) ∧ (f ∤ H_v(N1));
  * v-распределения по классам: p≡3 (скрытые кратные v ≥ 2; бывает ли v ≥ 3?),
    p≡5 (v-часть e=2: v ∈ {2,3,4,...}?; u-часть e=1: всегда v = 1?);
  * гипотеза: v_f(N1) ≤ v_f(C4) + 1 (превышение над C4-кратностью ≤ 1);
  * списки: p≡3 скрытые (v = 2): (p, δ, f, deg, ord, v); p≡5 кубические
    (v ≥ 3): (p, δ, f, deg, ord, v) — сравнение с d4_probe («10 шт. < 4·10^4»).

Запуск: python3 ath/research/hasse_probe.py [LIMIT]   (LIMIT = 40000 по умолчанию;
полная перепись p < 10^5 ≈ 80–90 с — для проверки гипотез на большем объёме).
"""
import sys
import time

from d4_probe import (gf2_deg, gf2_mod, gf2_gcd, gf2_mul, gf2_divmod,
                      gf2_div_exact, gf2_deriv, gf2_powmod, factor_h,
                      poly_str, bits_to_int, spf_sieve, ord_mod, divisors_of,
                      gen_first_bits)

# ---------------------------------------------------------------- Hasse / кратности


def gf2_hasse(a, k):
    """k-я Hasse-производная H_k(a) в F_2[x]: H_k = Σ_{i} C(i,k)·a_i·x^{i−k}.
    C(i,k) mod 2 = 1 ⟺ k ⊆ i (битово, Люкас) ⟹ бит i даёт вклад x^{i−k}."""
    res = 0
    b = a
    while b:
        lsb = b & -b
        i = lsb.bit_length() - 1
        if (k & ~i) == 0:
            res |= 1 << (i - k)
        b ^= lsb
    return res


def gf2_multiplicity(a, f):
    """v_f(a) = max{v : f^v | a} (точное деление). f != 0, 1."""
    if a == 0:
        return None          # ∞: не используется (N1, C4 ≠ 0)
    v = 0
    while True:
        q, r = gf2_divmod(a, f)
        if r != 0:
            return v
        a = q
        v += 1


def hasse_level_check(N1, f, v):
    """Верификация: v = min{k : f ∤ H_k(N1)}: для k < v: f | H_k; для k = v: f ∤ H_k.
    Возвращает (ok: bool, детали: str)."""
    for j in range(v + 1):
        hj = gf2_hasse(N1, j)
        dvd = gf2_mod(hj, f) == 0
        if (j < v and not dvd) or (j == v and dvd):
            return False, f"H_{j}: f|H_j = {dvd}"
    return True, ""


# ---------------------------------------------------------------- main

def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    t0 = time.time()
    print(f"# Hasse-probe (D4-L5): FR p < {limit}; v_f(N1), Hasse-уровни", flush=True)
    spf = spf_sieve(limit)

    C = {}
    for k in (3, 5):
        C[k] = dict(fr=0, exc=0, d0=0, hist={}, fac=0, fac_ok=0,
                    vhist={},            # по множителям: {v: n}
                    vpart_vhist={},      # p≡5: только e=2-множители
                    upart_vviol=0,       # p≡5: e=1-множитель с v ≠ 1
                    hidden_p=0, hidden=[], cub_p=0, cub=[], vge4=[],
                    min_viol=0, hasse_viol=0, conj_viol=0,
                    maxv=0, dsum_viol=0, examples=[])
    n_fr = 0
    n_exc = 0
    n_hidden3_30k = 0          # p≡3 скрытые при p ≤ 30000 (сверка с 9/66)
    n_exc3_30k = 0
    last_report = time.time()

    for p in range(3, limit + 1, 2):
        if spf[p] != p:
            continue
        if ord_mod(2, p, spf) != p - 1:
            continue
        n_fr += 1
        T = p - 1
        m = T >> 1
        pm = p % 8
        c = C[pm]
        c['fr'] += 1

        first, _ = gen_first_bits(p, m)
        A = bits_to_int(first)
        N1 = (1 << m) ^ ((A << 1) ^ A)
        C4 = (1 << (m + 1)) ^ (1 << m) ^ 3
        h = gf2_gcd(N1, C4)
        delta = gf2_deg(h)
        c['hist'][delta] = c['hist'].get(delta, 0) + 1
        if delta == 0:
            c['d0'] += 1
            continue
        c['exc'] += 1
        n_exc += 1
        if pm == 3 and p <= 30000:
            n_exc3_30k += 1

        fac = factor_h(h)
        base_m = m if pm == 3 else m // 2
        divs = divisors_of(base_m, spf)
        sde = 0
        p_hidden = False          # p≡3: есть f с v ≥ 2
        p_cub = False             # p≡5: есть e=2-f с v ≥ 3
        for f, e in fac:
            c['fac'] += 1
            sde += e * gf2_deg(f)
            v = gf2_multiplicity(N1, f)
            vc = gf2_multiplicity(C4, f)
            if v > c['maxv']:
                c['maxv'] = v
            c['vhist'][v] = c['vhist'].get(v, 0) + 1
            # согласованность: e_f = min(v, vc)
            if min(v, vc) != e:
                c['min_viol'] += 1
            # Hasse-критерий
            ok, det = hasse_level_check(N1, f, v)
            if not ok:
                c['hasse_viol'] += 1
            # гипотеза v ≤ vc + 1
            if v > vc + 1:
                c['conj_viol'] += 1
            # ord f
            o = None
            for d in divs:
                if gf2_powmod(2, d, f) == 1:
                    o = d
                    break
            fs = poly_str(f)
            if pm == 3:
                if v >= 2:
                    c['hidden_p'] += 1
                    p_hidden = True
                    if p <= 30000:
                        n_hidden3_30k += 1
                    if len(c['hidden']) < 40:
                        c['hidden'].append((p, delta, gf2_deg(f), o, fs, v))
            else:  # pm == 5
                if e == 2:
                    c['vpart_vhist'][v] = c['vpart_vhist'].get(v, 0) + 1
                    if v >= 3:
                        c['cub_p'] += 1
                        p_cub = True
                        if len(c['cub']) < 40:
                            c['cub'].append((p, delta, gf2_deg(f), o, fs, v))
                    if v >= 4:
                        c['vge4'].append((p, delta, gf2_deg(f), o, fs, v))
                else:  # e == 1: u-часть: обязана v = 1 (иначе e было бы 2)
                    if v != 1:
                        c['upart_vviol'] += 1
        if sde != delta:
            c['dsum_viol'] += 1
        if p_hidden and len(c['examples']) < 6:
            c['examples'].append((p, delta, fac[:3]))
        if p_cub and pm == 5 and len(C[5]['examples']) < 6 and not p_hidden:
            C[5]['examples'].append((p, delta, fac[:3]))

        if time.time() - last_report > 25:
            print(f"...p={p}: FR={n_fr} exc={n_exc} "
                  f"({time.time() - t0:.0f}s)", flush=True)
            last_report = time.time()

    el = time.time() - t0
    print(f"\n== ИТОГ Hasse-probe (LIMIT={limit}, t={el:.1f}с) ==")
    print(f"FR: {n_fr}; исключений δ>0: {n_exc}; "
          f"нарушения min(v,vC)=e: "
          f"{sum(c['min_viol'] for c in C.values())}; "
          f"δ-пересборка: {sum(c['dsum_viol'] for c in C.values())}; "
          f"Hasse-критерий: {sum(c['hasse_viol'] for c in C.values())}; "
          f"гипотеза v ≤ vC+1: {sum(c['conj_viol'] for c in C.values())}")
    for pm in (3, 5):
        c = C[pm]
        print(f"\n-- p ≡ {pm} mod 8: FR={c['fr']}, δ=0: {c['d0']}, "
              f"исключений: {c['exc']}, max v_f(N1): {c['maxv']} --")
        print(f"   δ-гистограмма: {dict(sorted(c['hist'].items()))}")
        print(f"   множителей f|h всего: {c['fac']}; "
              f"v-распределение (по множителям): {dict(sorted(c['vhist'].items()))}")
        if pm == 3:
            print(f"   СКРЫТЫЕ кратные (v_f(N1) ≥ 2, e_f=1 в h): "
                  f"p-случаев {c['hidden_p']} из {c['exc']} исключений; "
                  f"при p ≤ 30000: {n_hidden3_30k} из {n_exc3_30k} "
                  f"(сверка d4: 9 из 66)")
            print(f"   список (p, δ, deg f, ord f, f, v): {c['hidden']}")
            print(f"   примеры исключений со скрытыми (p, δ, факторизация h): "
                  f"{c['examples']}")
            nv3 = sum(cnt for vv, cnt in c['vhist'].items() if vv >= 3)
            nv4 = sum(cnt for vv, cnt in c['vhist'].items() if vv >= 4)
            if nv3:
                print(f"   ⚠ v ≥ 3 при p≡3: {nv3} факторов "
                      f"(v ≥ 4: {nv4}) (гипотеза v≤2 нарушена)")
        else:
            print(f"   u-часть (e=1): нарушений v≠1: {c['upart_vviol']}")
            print(f"   v-часть (e=2): v-распределение: "
                  f"{dict(sorted(c['vpart_vhist'].items()))} "
                  f"(гипотеза: v ∈ {2, 3})")
            print(f"   КУБИЧЕСКИЕ (v_f(N1) ≥ 3, e_f=2): p-случаев {c['cub_p']}")
            print(f"   список (p, δ, deg f, ord f, f, v): {c['cub']}")
            if c['vge4']:
                print(f"   ⚠ v ≥ 4: {len(c['vge4'])}: {c['vge4'][:10]} "
                      f"(гипотеза v≤3 нарушена)")
    # сверка с d4_probe (LIMIT=40000, DERIV_MAX=40000): кубических e=2 10 шт?
    print(f"\n(справочно: d4_probe p<4·10^4: «f³|N1 среди e=2-множителей: 10 шт.» "
          f"— сверка с кубическими выше: {C[5]['cub_p']} факторов)")


if __name__ == "__main__":
    main()
### End of file: ath/research/hasse_probe.py
