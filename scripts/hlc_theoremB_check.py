#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
HLC-THEOREMB-CHECK — независимое численное укрепление «Теоремы B» в НОВОМ окне
p ∈ [START, LIMIT) (по умолчанию [3·10^5, 3.5·10^5)) — выше всех ранее
опубликованных диапазонов e-структуры (d4_probe: p < 3·10^5; hasse_probe: p < 10^5).

Полная перепись FR p (base 2; ord_p(2) = p−1) в окне; обозначения — по
ath/docs/d4_probe.md, ath/lean/lc_quantum.lean, ath/lean/lc_squarefree.lean,
ath/docs/hasse_notes.md:
  m = (p−1)/2; A = первые m бит 1/p (длинное деление);  N1 = x^m + (1+x)·A;
  C4 = (x+1)(x^m+1);  h = gcd(N1, C4);  δ = deg h;  LC = m+1−δ;
  m′ = m/2 (только p ≡ 5 mod 8);  H_j — Hasse-производные; x^T+1, T = 2m.

Проверки (ожидается 0 нарушений; см. ath/research/hlc_theoremB.md):
  T1. δ ≠ 1 (теорема B; p ≡ 5 включён — lc_quantum.quantization).
  T2. Кратности в h: p≡3 — h бесквадратен (все e=1); p≡5 — e_f ∈ {1,2}, h = u·v².
      Дополнительно: x+1 ∤ N1 (popcount(N1) нечётен), x ∤ C4 (своб. член 1).
  T3. min-структура: e_f = min(v_f(N1), v_f(C4)) для каждого f | h; δ = Σ e·deg f.
  T4. Hasse-критерий: v_f(N1) = min{ j : f ∤ H_j(N1) } (уровни H_0..H_v).
  T5. ord(f) | m (p≡3) / | m′ (p≡5).
  T6 (p≡5). gcd(N1′, h) = v² (квадратная часть h; сверка с факторизацией h).
  T7 (выборка ~1/25). Полный gcd-маршрут: deg gcd(N, x^T+1) = (m−1) + δ.
  T8. Микрозаконы: δ=2 ⟹ h = Φ₃ ∧ 3 | m;  δ=3 ⟹ h ∈ {x³+x+1, x³+x²+1} ∧ 7 | m.

Запуск: python3 ath/research/hlc_theoremB_check.py [START] [LIMIT]
"""
import sys
import time

from d4_probe import (gf2_deg, gf2_mod, gf2_gcd, gf2_mul, gf2_deriv,
                      gf2_powmod, factor_h, poly_str, bits_to_int,
                      spf_sieve, ord_mod, divisors_of, gen_first_bits)
from hasse_probe import gf2_multiplicity, gf2_hasse


def hasse_ok(N1, f, v):
    """v_f(N1) = v ⟺ f | H_j(N1) при j < v и f ∤ H_v(N1)."""
    for j in range(v + 1):
        dvd = gf2_mod(gf2_hasse(N1, j), f) == 0
        if (j < v and not dvd) or (j == v and dvd):
            return False
    return True


def main():
    start = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 350000
    t0 = time.time()
    print(f"# HLC-THEOREMB-CHECK: окно p ∈ [{start}, {limit}); FR base 2", flush=True)
    spf = spf_sieve(limit)

    S = dict(fr=0, fr3=0, fr5=0, d0=0, exc=0, d1=0, hist={},
             maxe=0, maxv=0, maxv_case=None, maxd=0, maxd_case=None,
             min_viol=0, hasse_viol=0, ord_viol=0, e2_viol=0,
             gcdsq_viol=0, full_viol=0, full_checked=0,
             micro2_viol=0, micro3_viol=0, n1par_viol=0, c4one_viol=0,
             v_hist={}, vpart_hist={}, upart_viol=0, exc_list=[])
    last = time.time()

    for p in range(start | 1, limit, 2):
        if spf[p] != p:
            continue
        if ord_mod(2, p, spf) != p - 1:
            continue
        S['fr'] += 1
        T = p - 1
        m = T >> 1
        pm = p % 8
        S['fr3' if pm == 3 else 'fr5'] += 1

        first, _ = gen_first_bits(p, m)
        A = bits_to_int(first)
        N1 = (1 << m) ^ ((A << 1) ^ A)
        C4 = (1 << (m + 1)) ^ (1 << m) ^ 3
        h = gf2_gcd(N1, C4)
        delta = gf2_deg(h)
        S['hist'][delta] = S['hist'].get(delta, 0) + 1
        if delta > S['maxd']:
            S['maxd'], S['maxd_case'] = delta, p

        # T1: δ ≠ 1 (теорема B)
        if delta == 1:
            S['d1'] += 1
            print(f"!!! T1 VIOLATION p={p}: δ=1", flush=True)
        # T2-контроль: x+1 ∤ N1 (popcount нечётен), x ∤ C4
        if (bin(N1).count('1') & 1) != 1:
            S['n1par_viol'] += 1
            print(f"!!! x+1 | N1? p={p}", flush=True)
        if (C4 & 1) != 1:
            S['c4one_viol'] += 1

        # T7 (выборка ~1/25): полный gcd-маршрут
        if S['fr'] % 25 == 0:
            full = bytearray(first)
            for b in first:
                full.append(1 - b)
            N = bits_to_int(full)
            G = gf2_gcd(N, (1 << T) ^ 1)
            S['full_checked'] += 1
            if gf2_deg(G) != (m - 1) + delta:
                S['full_viol'] += 1
                print(f"!!! T7 full-gcd p={p}: degG={gf2_deg(G)} vs "
                      f"{m - 1 + delta}", flush=True)

        if delta == 0:
            S['d0'] += 1
            continue
        S['exc'] += 1
        if len(S['exc_list']) < 12:
            S['exc_list'].append((p, pm, delta))

        fac = factor_h(h)
        base = m if pm == 3 else m // 2
        divs = divisors_of(base, spf)
        sde = 0
        sq = 1        # квадратная часть h (произведение f^{2·⌊e/2⌋})
        for f, e in fac:
            sde += e * gf2_deg(f)
            if e > S['maxe']:
                S['maxe'] = e
            v = gf2_multiplicity(N1, f)
            vc = gf2_multiplicity(C4, f)
            if v > S['maxv']:
                S['maxv'], S['maxv_case'] = v, (p, pm, delta, poly_str(f), e, vc)
            S['v_hist'][v] = S['v_hist'].get(v, 0) + 1
            # T3: min-структура
            if min(v, vc) != e:
                S['min_viol'] += 1
                print(f"!!! T3 min p={p} f={poly_str(f)} v={v} vc={vc} e={e}",
                      flush=True)
            # T4: Hasse-критерий
            if not hasse_ok(N1, f, v):
                S['hasse_viol'] += 1
                print(f"!!! T4 hasse p={p} f={poly_str(f)} v={v}", flush=True)
            # T5: порядок f делит base
            o = None
            for d in divs:
                if gf2_powmod(2, d, f) == 1:
                    o = d
                    break
            if o is None:
                S['ord_viol'] += 1
                print(f"!!! T5 ord p={p} f={poly_str(f)} ord∤{base}", flush=True)
            # T2: e ≤ 2 (p≡5), e = 1 (p≡3)
            if pm == 3 and e != 1:
                S['e2_viol'] += 1
                print(f"!!! T2 e≠1 p≡3 p={p} f={poly_str(f)} e={e}", flush=True)
            if pm == 5 and e > 2:
                S['e2_viol'] += 1
                print(f"!!! T2 e>2 p≡5 p={p} f={poly_str(f)} e={e}", flush=True)
            if pm == 5:
                if e == 2:
                    sq = gf2_mul(sq, gf2_mul(f, f))
                    S['vpart_hist'][v] = S['vpart_hist'].get(v, 0) + 1
                elif v != 1:
                    S['upart_viol'] += 1
                    print(f"!!! u-часть v≠1 p={p} f={poly_str(f)} v={v}",
                          flush=True)
        # T3-сборка δ
        if sde != delta:
            S['min_viol'] += 1
            print(f"!!! δ-сборка p={p}: Σe·deg={sde} ≠ δ={delta}", flush=True)

        # T6 (p≡5): gcd(N1′, h) == v²
        if pm == 5:
            g1 = gf2_gcd(gf2_deriv(N1), h)
            if g1 != sq:
                S['gcdsq_viol'] += 1
                print(f"!!! T6 gcd(N1′,h)≠v² p={p}: {hex(g1)} vs {hex(sq)}",
                      flush=True)

        # T8: микрозаконы
        if delta == 2:
            if h != 0b111 or (m % 3) != 0:
                S['micro2_viol'] += 1
                print(f"!!! T8 δ=2 p={p} h={poly_str(h)} 3|m={m % 3 == 0}",
                      flush=True)
        if delta == 3:
            if h not in (0b1011, 0b1101) or (m % 7) != 0:
                S['micro3_viol'] += 1
                print(f"!!! T8 δ=3 p={p} h={poly_str(h)} 7|m={m % 7 == 0}",
                      flush=True)

        # T7 (выборка ~1/25): полный gcd-маршрут
        if S['fr'] % 25 == 0:
            full = bytearray(first)
            for b in first:
                full.append(1 - b)
            N = bits_to_int(full)
            G = gf2_gcd(N, (1 << T) ^ 1)
            S['full_checked'] += 1
            if gf2_deg(G) != (m - 1) + delta:
                S['full_viol'] += 1
                print(f"!!! T7 full-gcd p={p}: degG={gf2_deg(G)} vs "
                      f"{m - 1 + delta}", flush=True)

        if time.time() - last > 20:
            print(f"...p={p} FR={S['fr']} exc={S['exc']} "
                  f"({time.time() - t0:.0f}s)", flush=True)
            last = time.time()

    el = time.time() - t0
    print(f"\n== ИТОГ HLC-THEOREMB-CHECK: p ∈ [{start}, {limit}), t={el:.1f}с ==")
    print(f"FR: {S['fr']} (p≡3: {S['fr3']}, p≡5: {S['fr5']}); δ=0: {S['d0']}; "
          f"исключений: {S['exc']}; δ=1: {S['d1']}")
    print(f"δ-гистограмма: {dict(sorted(S['hist'].items()))}")
    print(f"max δ: {S['maxd']} @ {S['maxd_case']}; max e: {S['maxe']}; "
          f"max v_f(N1): {S['maxv']} @ {S['maxv_case']}")
    print(f"v-распределение (по множителям f|h, оба класса): "
          f"{dict(sorted(S['v_hist'].items()))}")
    print(f"p≡5, v-часть (e=2): {dict(sorted(S['vpart_hist'].items()))}; "
          f"u-часть: нарушений v≠1: {S['upart_viol']}")
    print(f"НАРУШЕНИЯ: T1 δ=1: {S['d1']}; T2 e≤2/e=1: {S['e2_viol']}; "
          f"T3 min/сборка: {S['min_viol']}; T4 Hasse: {S['hasse_viol']}; "
          f"T5 ord: {S['ord_viol']}; T6 gcd(N1′,h)=v²: {S['gcdsq_viol']}; "
          f"T7 full-gcd: {S['full_viol']}/{S['full_checked']}; "
          f"T8 микрозаконы: {S['micro2_viol']}+{S['micro3_viol']}; "
          f"x+1∤N1: {S['n1par_viol']}; x∤C4: {S['c4one_viol']}")
    print(f"первые исключения (p, mod8, δ): {S['exc_list']}")


if __name__ == "__main__":
    main()
