#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
H-LC δ-структура исключений (base 2, full-reptend p < LIMIT).

Контекст: полный прогон G5 (hlc_check_1e6.py --full, p < 10^6) дал 3294
исключения (δ > 0) из 29341 FR — лог hlc_full_progress.log содержит только
фрагменты списка исключений (первые 30, последние 10, топ-15), ПОЛНОГО списка
в логе НЕТ. Поэтому δ пересчитывается здесь на полной переписи сокращённого
диапазона p < LIMIT (по умолчанию 30000): ~1-2 мин, структура исключений
масштабируется с полным прогоном (доля δ=0 стабильна 87.7-90.1% по всем
диапазонах 10^5; первые исключения совпадают с полным прогоном).

Определения — строго по hlc_check_1e6.py (G5) / hlc_check.py (G4):
  * FR p (base 2): ord_p(2) = p−1; T = p−1 (период), m = T/2 = (p−1)/2.
  * Биты периода d_i = ⌊2·r_i/p⌋; A = Σ_{i<m} d_i x^i; N1 = x^m + (1+x)A;
    C4 = (x+1)(x^m+1); h = gcd(N1, C4) над GF(2); δ = deg h; LC = m+1−δ.
  * Граница Миди: LC ≤ (p+1)/2 = m+1; δ = (p+1)/2 − LC.
  * FR ⟹ 2 — примитивный корень ⟹ (2/p) = −1 ⟹ p ≡ 3 или 5 (mod 8):
    p ≡ 3 (mod 8) ⟹ m ≡ 1 (mod 4) — нечётно, T ≡ 2 (mod 4), x^m+1 бесквадратен;
    p ≡ 5 (mod 8) ⟹ m ≡ 2 (mod 4) — чётно, T ≡ 0 (mod 4), x^m+1 = (x^{m′}+1)².

Для каждого исключения считаются атрибуты (задача «H-LC-δ-структура»):
  (p, δ, m mod 2/4/8, T mod 4/8, класс p mod 8, p mod 16, LC, чётность LC)
и печатаются:
  A. сводка и сверки (первые исключения vs полный прогон, EXPECTED 29/163/197);
  B. δ-гистограмма по классам p mod 8 + средние δ (сравнение с полным прогоном);
  C. (а) δ-чётность × m-чётность (гипотеза «δ нечётно ⟺ m нечётно» — проверка);
  D. (б) δ mod 4 × T mod 4 (и δ mod 8 по классам);
  E. (в) граница: LC ≤ m−1 для исключений, LC = m−1 ⟺ δ = 2, LC ≠ m (δ ≠ 1);
  F. (г) первые вхождения каждого δ (min p, класс, m, LC) + counts;
  G. расщепление p mod 16 (m mod 8): δ-чётность;
  H. микро-законы: δ=2 ⟹ 3 | m; δ=3 ⟹ 7 | m; δ ≠ 1;
  I. устойчивость: доли чётных δ на p < LIMIT/2 против [LIMIT/2, LIMIT).

Логика вычислений импортируется из hlc_check_1e6.py (та же, что в полном
прогоне: gen_period + bits_to_int + gf2_gcd), так что числа бит-в-бит
воспроизводимы.

Запуск: python3 ath/research/hlc_delta_analysis.py [LIMIT]
        (LIMIT = 30000 по умолчанию; НЕ запускать с LIMIT = 10^6 — это и есть
        полный прогон ~10.8 ч)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import hlc_check_1e6 as hc          # gf2_gcd/gf2_deg/gen_period/bits_to_int/...

DEFAULT_LIMIT = 30_000

# первые 30 исключений полного прогона (из hlc_full_progress.log:1266) —
# все p ≤ 3851 < 30000: сверка «наш список начинается ровно так же»
LOG_FIRST30 = [(29, 12, 3, 5), (163, 80, 2, 3), (197, 96, 3, 5),
               (349, 171, 4, 5), (373, 182, 5, 5), (421, 207, 4, 5),
               (491, 240, 6, 3), (547, 272, 2, 3), (659, 327, 3, 3),
               (701, 348, 3, 5), (709, 351, 4, 5), (827, 408, 6, 3),
               (853, 425, 2, 5), (883, 436, 6, 3), (941, 463, 8, 5),
               (1117, 554, 5, 5), (1171, 582, 4, 3), (1499, 747, 3, 3),
               (2131, 1064, 2, 3), (2221, 1107, 4, 5), (2797, 1395, 4, 5),
               (2803, 1400, 2, 3), (2843, 1419, 3, 3), (3037, 1515, 4, 5),
               (3067, 1522, 12, 3), (3517, 1757, 2, 5), (3557, 1772, 7, 5),
               (3571, 1778, 8, 3), (3613, 1804, 3, 5), (3851, 1923, 3, 3)]


def delta_of(p):
    """δ/LC сокращённым маршрутом (как в hlc_check_1e6.main): возвращает
    (m, LC, delta, comp_ok, rT)."""
    T = p - 1
    m = T >> 1
    first, _bits, comp_ok, rT = hc.gen_period(p, m, False)
    A = hc.bits_to_int(first)
    N1 = (1 << m) ^ ((A << 1) ^ A)          # x^m + (1+x)A над GF(2)
    C4 = (1 << (m + 1)) ^ (1 << m) ^ 3      # (x+1)(x^m+1)
    h = hc.gf2_gcd(N1, C4)
    delta = hc.gf2_deg(h)
    return m, (m + 1) - delta, delta, comp_ok, rT


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_LIMIT
    if limit >= 1_000_000:
        print("!! LIMIT >= 10^6 — это ПОЛНЫЙ прогон (~10.8 ч), запрещён; "
              "используйте LIMIT < 10^6 (по умолчанию 30000)")
        return 2
    t0 = time.time()
    spf = hc.spf_sieve(limit)

    fr_cls = {3: 0, 5: 0}                  # всего FR по классам
    d0_cls = {3: 0, 5: 0}                  # δ = 0 по классам
    exc = []                               # исключения: dict по p
    mism_comp = 0
    mism_rT = 0
    exp_bad = []
    expected = {29: (12, 3), 163: (80, 2), 197: (96, 3)}   # в диапазоне < 30000

    for p in range(3, limit + 1, 2):
        if spf[p] != p:
            continue
        if hc.ord_mod(2, p, spf) != p - 1:      # не FR
            continue
        cls = p % 8
        fr_cls[cls] += 1
        m, LC, delta, comp_ok, rT = delta_of(p)
        if not comp_ok:
            mism_comp += 1
        if rT != 1:
            mism_rT += 1
        if delta == 0:
            d0_cls[cls] += 1
            continue
        T = p - 1
        exc.append(dict(p=p, cls=cls, T=T, m=m, LC=LC, delta=delta,
                        m2=m & 1, m4=m & 3, m8=m & 7, T4=T & 3, T8=T & 7,
                        LCp=LC & 1, d2=delta & 1, d4=delta & 3, p16=p & 15))
        if p in expected:
            eLC, ed = expected[p]
            if LC != eLC or delta != ed:
                exp_bad.append((p, LC, delta, eLC, ed))

    exc.sort(key=lambda r: r["p"])
    el = time.time() - t0
    n_exc = len(exc)
    n_fr = sum(fr_cls.values())
    n_d0 = sum(d0_cls.values())

    # ---------------- A. сводка и сверки ----------------
    print(f"# H-LC δ-структура исключений: ПОЛНАЯ перепись FR p < {limit} "
          f"(t={el:.1f}s)")
    print(f"FR всего: {n_fr}  (p≡3: {fr_cls[3]}, p≡5: {fr_cls[5]})")
    print(f"δ=0: {n_d0} ({100.0 * n_d0 / n_fr:.2f}%);  исключений δ>0: {n_exc} "
          f"({100.0 * n_exc / n_fr:.2f}%)  [полный прогон <1e6: 88.77% / 11.23%]")
    print(f"δ==1: {sum(1 for r in exc if r['delta'] == 1)} "
          f"(теорема B / L1: не бывает)")
    first30 = [(r["p"], r["LC"], r["delta"], r["cls"]) for r in exc[:30]]
    ok30 = (first30 == LOG_FIRST30)
    print(f"сверка первых 30 исключений с полным прогоном (лог:1266): "
          + ("OK (совпадают ровно)" if ok30 else f"НЕ СОВПАЛИ: {first30}"))
    print(f"EXPECTED (29,163,197): " + ("OK" if not exp_bad else str(exp_bad)))
    print(f"комплементарность половинок: нарушений {mism_comp}; "
          f"r_T≠1: {mism_rT}")

    # ---------------- B. δ-гистограммы по классам ----------------
    hist_cls = {}
    for r in exc:
        hist_cls[(r["cls"], r["delta"])] = hist_cls.get((r["cls"], r["delta"]), 0) + 1
    print(f"\n== B. δ-гистограмма исключений по классам p mod 8 ==")
    for cls in (3, 5):
        h = {d: hist_cls[(cls, d)] for d in sorted({d for (c, d) in hist_cls
                                                    if c == cls})}
        vs = [r["delta"] for r in exc if r["cls"] == cls]
        ne = len(vs)
        n_odd = sum(1 for v in vs if v & 1)
        print(f"p≡{cls}: исключений {ne}, среднее δ = {sum(vs) / ne:.2f}, "
              f"чётных/нечётных δ = {ne - n_odd}/{n_odd} "
              f"({100.0 * (ne - n_odd) / ne:.1f}% / {100.0 * n_odd / ne:.1f}%)")
        print(f"       гистограмма: {dict(sorted(h.items()))}")
        print(f"       [полный прогон <1e6: ср. δ p≡3 = 3.39 (n=1622), "
              f"p≡5 = 4.04 (n=1672); D4 <3e5: чётных 65.3% (p≡3), 68.3% (p≡5)]")

    # ---------------- C. (а) δ-чётность × m-чётность ----------------
    print(f"\n== C. (а) δ-чётность × m-чётность (m=(p−1)/2; m нечётно ⟺ p≡3 mod 8) ==")
    tab = {(mp, dp): 0 for mp in (0, 1) for dp in (0, 1)}
    for r in exc:
        tab[(r["m2"], r["d2"])] += 1
    print("        m чётно  m нечётно")
    print(f"δ чётно  {tab[(0, 0)]:>7} {tab[(1, 0)]:>10}")
    print(f"δ нечётно {tab[(0, 1)]:>6} {tab[(1, 1)]:>10}")
    print(f"гипотеза «δ нечётно ⟺ m нечётно»: контрпримеров "
          f"{tab[(0, 1)]} (δ нечётно при m чётном) + {tab[(1, 0)]} "
          f"(δ чётно при m нечётном) из {n_exc}")

    # ---------------- D. (б) δ mod 4 × T mod 4 ----------------
    print(f"\n== D. (б) δ mod 4 × T mod 4  (T=p−1; T≡2 mod 4 ⟺ p≡3, "
          f"T≡0 mod 4 ⟺ p≡5) ==")
    tabd = {}
    for r in exc:
        key = (r["T4"], r["d4"])
        tabd[key] = tabd.get(key, 0) + 1
    for t4 in (0, 2):
        row = [tabd.get((t4, d4), 0) for d4 in range(4)]
        tot = sum(row)
        pct = "  ".join(f"{c} ({100.0 * c / tot:.0f}%)" if tot else "0"
                        for c in row)
        print(f"T≡{t4} mod 4 (p≡{'5' if t4 == 0 else '3'} mod 8): δ mod 4 = "
              f"0/1/2/3: {pct}")
    print("δ mod 8 по классам (исключения):")
    for cls in (3, 5):
        from collections import Counter
        cnt = Counter(r["delta"] % 8 for r in exc if r["cls"] == cls)
        print(f"  p≡{cls}: {dict(sorted(cnt.items()))}")

    # ---------------- E. (в) граница ----------------
    print(f"\n== E. (в) граница: δ = (p+1)/2 − LC (Миди: LC ≤ (p+1)/2) ==")
    bad_bound = [r for r in exc if r["LC"] > r["m"]]
    eq_m1 = [r for r in exc if r["LC"] == r["m"] - 1]      # δ = 2
    lc_m = [r for r in exc if r["LC"] == r["m"]]           # δ = 1: невозможно
    lc_par = Counter((r["cls"], r["LCp"]) for r in exc)
    print(f"LC ≤ m−1 для всех исключений: нарушений {len(bad_bound)} "
          f"(LC > m невозможно: δ ≥ 1; LC == m ⟺ δ == 1: случаев {len(lc_m)})")
    print(f"LC = m−1 (δ=2, макс. LC исключения): {len(eq_m1)} из {n_exc}")
    print(f"LC-чётность по классам (LC ≡ m+1−δ mod 2 — тождество):")
    for cls in (3, 5):
        e = lc_par.get((cls, 0), 0)
        o = lc_par.get((cls, 1), 0)
        print(f"  p≡{cls}: LC чётных {e}, нечётных {o}")
    print(f"минимальный LC = {min(r['LC'] for r in exc)} "
          f"(при p={min((r['p'] for r in exc if r['LC'] == min(rr['LC'] for rr in exc)), default=0)}); "
          f"максимальный LC = {max(r['LC'] for r in exc)}")

    # ---------------- F. (г) первые вхождения δ ----------------
    print(f"\n== F. (г) первые вхождения каждого δ (min p) и counts ==")
    first_occ = {}
    for r in exc:
        first_occ.setdefault(r["delta"], r)
    cnt_all = Counter(r["delta"] for r in exc)
    print(f"{'δ':>3} {'кол-во':>6} {'первый p':>8} {'p mod 8':>7} "
          f"{'m mod 4':>7} {'LC':>6} {'m':>6}")
    for d in sorted(first_occ):
        r = first_occ[d]
        print(f"{d:>3} {cnt_all[d]:>6} {r['p']:>8} {r['cls']:>7} "
              f"{r['m4']:>7} {r['LC']:>6} {r['m']:>6}")
    maxd = max(r["delta"] for r in exc)
    rec = [r for r in exc if r["delta"] == maxd]
    print(f"максимум δ в диапазоне = {maxd}: "
          f"{[(r['p'], r['cls']) for r in rec]}")
    print(f"[полный прогон <1e6: max δ = 22 @ p=323341 (≡5); рекорды: "
          f"14@35053, 17@242173, 19@635461]")

    # ---------------- G. p mod 16 ----------------
    print(f"\n== G. p mod 16 (m mod 8): δ-чётность ==")
    for p16 in (3, 11, 5, 13):
        rs = [r for r in exc if r["p16"] == p16]
        if not rs:
            continue
        ne = len(rs)
        n_odd = sum(1 for r in rs if r["d2"])
        m8 = rs[0]["m8"]
        print(f"p≡{p16} mod 16 (m≡{m8} mod 8): {ne} исключений, "
              f"δ чётных {ne - n_odd} ({100.0 * (ne - n_odd) / ne:.1f}%), "
              f"нечётных {n_odd} ({100.0 * n_odd / ne:.1f}%)")

    # ---------------- H. микро-законы ----------------
    print(f"\n== H. микро-законы (0 нарушений ожидается) ==")
    v23 = [r["p"] for r in exc if r["delta"] == 2 and r["m"] % 3]
    v37 = [r["p"] for r in exc if r["delta"] == 3 and r["m"] % 7]
    print(f"δ=2 ⟹ 3 | m: случаев δ=2: {cnt_all[2]}, нарушений: {len(v23)} "
          f"{v23[:5]}")
    print(f"δ=3 ⟹ 7 | m: случаев δ=3: {cnt_all[3]}, нарушений: {len(v37)} "
          f"{v37[:5]}")

    # ---------------- I. устойчивость ----------------
    mid = limit // 2
    print(f"\n== I. устойчивость долей по половинам диапазона ==")
    for lo, hi in ((3, mid), (mid, limit)):
        rs = [r for r in exc if lo <= r["p"] < hi]
        if not rs:
            continue
        ne = len(rs)
        for cls in (3, 5):
            rc = [r for r in rs if r["cls"] == cls]
            if rc:
                no = sum(1 for r in rc if r["d2"])
                print(f"p ∈ [{lo},{hi}), p≡{cls}: {len(rc)} искл., "
                      f"δ нечётных {no} ({100.0 * no / len(rc):.1f}%), "
                      f"ср. δ {sum(r['delta'] for r in rc) / len(rc):.2f}")

    print(f"\nвсего исключений в p < {limit}: {n_exc}; "
          f"доля от исключений полного прогона <1e6 (3294): "
          f"{100.0 * n_exc / 3294:.1f}%")
    return 0


if __name__ == "__main__":
    sys.exit(main())
