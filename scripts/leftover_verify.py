#!/usr/bin/env python3
"""leftover_verify.py — численные проверки для «leftover»-тем реестра
ath/docs/theorems.md, разд. XI «НЕ формализованы» (пока):

  (A) ГНЁЗДА/ЗИГМОНДИ  — theorems.md §VI (строки 209–224):
      «Теорема Зигмонди (Л). Для a=10, n=T≥4 существует примитивный простой
       делитель q числа 10^T−1 (ord_q(10)=T); исключения Зигмонди не наступают.
       q ≡ 1 (mod T).»
      «Структура компаньонов… каждый примитивный делитель Φ_T(10) имеет вид
       Q = 1+m·T…»; «Размер гнезда (Ч): |G(P)| = 2..4 для P<140; распределение
       r компаньонов (P≤61): r=1: {7,17,19,59}, r=2: {23,29,61}, r=3: {47}».
      (Полная теорема Зигмонди a^n−b^n в mathlib отсутствует —
      zsigmondy_lean.lean содержит критерий + компаньоны q=1+mT.)

  (B) δ_m/ρ  — theorems.md §VIII (строки 253–263):
      «δ_m(b)-формула… плотность рептенд-классов с учётом символа (b/P)…
       для квадратных баз b=c²: m₁=0 (нет full рептендов)… Семейство b=5k²:
       плотность 39.7%.»
      «Моменты ρ (Д + Ч). Среднее ρ(P) = Σ_{d|P−1} φ(d)/d·… → константа Артина
       C_A = 0.37395… (проверено: mean ρ = 0.37412 для P≤2·10^5); медиана ρ=1/3»
      где (обозначения, строки 16–21): ρ(P) = φ(P−1)/(P−1).

  (C) СТРУКТУРА ПЕРИОДА ДЛИНЫ Px−1 — theorems.md §IXc (строки 338–345,
      «теорема пользователя 3»): Px простое, P > Px простое, T = ord_NS(P)=Px−1:
      (1) P | Φ_T(NS); (2) Миди d_{i+T/2} = NS−1−d_i; (3) движения
      Δ_{i+T/2} = −Δ_i; (4) rank(d_{i+T/2}) = T+1−rank(d_i); при T=6 точная
      формула периода [q, x, x−q−1, NS−1−q, NS−1−x, NS+q−x], q=⌊NS/P⌋,
      a=NS mod P, x=⌊NS·a/P⌋; ранг-паттерн ∈ {132645,154623} (ранги 1-based;
      применим, когда цифры периода попарно различны); вырождение
      x=2q+1 ⟺ (q=0 ∧ P = NS²−NS+1). Реестр: 264 пары, 0 нарушений.

Запуск: python3 leftover_verify.py   (нужен sympy). rc=0 при 0 нарушений.
"""
import sys
import math

import sympy
from sympy import isprime, primerange, factorint

C_ARTIN = 0.3739558136  # константа Артина

# ----------------------------------------------------------------------
# базовые средства
# ----------------------------------------------------------------------

_fac_cache = {}

def factor_cached(n):
    if n not in _fac_cache:
        _fac_cache[n] = factorint(n)
    return _fac_cache[n]

def ord_mod(b, p):
    """порядок b по модулю p (p простое, gcd(b,p)=1). 0 если gcd ≠ 1."""
    if p == 1 or math.gcd(b % p, p) != 1:
        return 0
    o = p - 1
    for q, _ in factor_cached(p - 1).items():
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o

def is_full_reptend(b, p):
    return ord_mod(b, p) == p - 1

def cyclotomic_exact(x, n):
    """Φ_n(x) — точное целое: рекурсия Φ_n(x) = (x^n−1)/Π_{d|n, d<n} Φ_d(x)."""
    divs = sorted(sympy.divisors(n))
    phi = {}
    for d in divs:
        prod = 1
        for e in sympy.divisors(d):
            if e < d:
                prod *= phi[e]
        phi[d] = (x ** d - 1) // prod
    return phi[n]

def primitive_divisors_of_cyclotomic(x, T, lim_digits=400):
    """Все простые q | Φ_T(x) с ord_q(x) = T (примитивные делители x^T−1).
    Возвращает список q (полный, если факторизация Φ_T(x) полная)."""
    Phi = cyclotomic_exact(x, T)
    out = []
    for p, e in factorint(Phi).items():
        if p > 1 and ord_mod(x, p) == T:
            out.append(p)
    return sorted(out)

def period_digits(P, NS, T):
    """цифры периода 1/P в базе NS (длинное деление): d_i = floor(NS·r_i/P),
    r_i = NS^i mod P, r_0 = 1; ровно T цифр (T = ord_NS(P))."""
    r = 1
    ds = []
    for _ in range(T):
        ds.append((NS * r) // P)
        r = (NS * r) % P
    return ds

def ranks1(ds):
    """rank(i) = 1 + # {j : d_j < d_i} (1-based «какой по счёту наименьший»);
    None если есть равные цифры (ранг неоднозначен)."""
    n = len(ds)
    if len(set(ds)) != n:
        return None
    rk = []
    for i in range(n):
        rk.append(1 + sum(1 for j in range(n) if ds[j] < ds[i]))
    return rk

# ======================================================================
# ЧАСТЬ A. Гнёзда / Зигмонди (b = 10), theorems.md §VI
# ======================================================================

def part_a(limit_T=120, m_max=1000000, fact_timeout=20):
    print('=' * 74)
    print('A. ГНЁЗДА/ЗИГМОНДИ (b=10), theorems.md §VI — примитивные делители 10^T−1')
    print('=' * 74)
    viol = 0

    # A1: свидетели существования примитивного делителя 10^T−1, T=4..limit_T
    # (теорема Зигмонди в реестре — (Л), классическая; численно даём
    #  свидетелей q=1+m·T, m=(q−1)/T: «q ≡ 1 (mod T)» автоматически).
    # Метод 1: перебор m (q=1+mT, isprime, затем ord_q(10)=T) до первого q.
    # Метод 2 (для непокрытых T ≤ 80): факторизация Φ_T(10) с таймаутом.
    print(f'A1. Примитивные делители 10^T−1 для T = 4..{limit_T}:')
    first = {}
    for T in range(4, limit_T + 1):
        found = None
        for m in range(1, m_max + 1):
            q = 1 + m * T
            if isprime(q) and ord_mod(10, q) == T:
                found = q
                break
        first[T] = found
    todo = [T for T in range(4, limit_T + 1) if first[T] is None]

    def _with_timeout(sec, fn, *a):
        def _h(s, f):
            raise TimeoutError
        import signal
        old = signal.signal(signal.SIGALRM, _h)
        signal.alarm(sec)
        try:
            return fn(*a)
        finally:
            signal.alarm(0)
            signal.signal(signal.SIGALRM, old)

    for T in todo:
        if T > 80:
            continue
        try:
            qs = _with_timeout(fact_timeout,
                               primitive_divisors_of_cyclotomic, 10, T)
        except TimeoutError:
            qs = []
        if qs:
            first[T] = qs[0]
    covered = [T for T in range(4, limit_T + 1) if first[T] is not None]
    still = [T for T in range(4, limit_T + 1) if first[T] is None]
    print(f'    покрыто свидетелями T: {covered}')
    if still:
        print(f'    НЕ покрыто (нужна ECM/Каннингем-факторизация Φ_T(10)): {still}')
    for T in (4, 6, 10, 17, 24, 47, 60, 101):
        q = first.get(T)
        s = f'    T={T:3d}: q={q}'
        if q is not None:
            s += f'  (q ≡ 1 mod T: {q % T == 1})'
        print(s)
    print('    (численные свидетели — иллюстрация критерия §2 zsigmondy_lean;')
    print('     «все T» — утверждение Зигмонди (Л), не выводится перебором)')

    # A2: «Размер гнезда (Ч): |G(P)| = 2..4 для P<140; распределение r
    #     компаньонов (P≤61): r=1: {7,17,19,59}, r=2: {23,29,61}, r=3: {47}»
    #     G(P) = примитивные делители Φ_{P−1}(10), включая сам P (P full);
    #     deg Φ_{P−1} = φ(P−1) ≤ 48 ⟹ числа ≤ 49 знаков, факторизация быстрая.
    fulls = [p for p in primerange(7, 140) if is_full_reptend(10, p)]
    expect_r = {7: 1, 17: 1, 19: 1, 23: 2, 29: 2, 47: 3, 59: 1, 61: 2}
    print(f'\nA2. Full-reptend P < 140 (b=10): {fulls}')
    for P in fulls:
        T = P - 1
        G = primitive_divisors_of_cyclotomic(10, T)
        comps = [q for q in G if q != P]
        r = len(comps)
        gsize = len(G)
        bad = ''
        if P <= 61 and expect_r.get(P) != r:
            bad += '  <-- НЕ СОВПАДАЕТ с реестром r=' + str(expect_r.get(P))
            viol += 1
        if not (2 <= gsize <= 4):
            bad += '  <-- |G(P)| вне [2,4]'
            viol += 1
        print(f'    P={P:3d}: T={T:3d}, |G(P)|={gsize}, компаньонов r={r}, '
              f'Q={comps}{bad}')

    # A3: «гнездо §VI» для full P: P | Φ_{P−1}(10) (P — примитивный делитель)
    phi_bad = 0
    for P in fulls:
        if cyclotomic_exact(10, P - 1) % P != 0:
            phi_bad += 1
            viol += 1
    print(f'\nA3. P | Φ_{{P−1}}(10) для всех full P<140: '
          f'{"OK (0 нарушений)" if phi_bad == 0 else str(phi_bad) + " НАРУШЕНИЙ"}')
    return viol

# ======================================================================
# ЧАСТЬ B. δ_m/ρ: моменты ρ §VIII + квадратные базы (b=c²: m₁=0)
# ======================================================================

def part_b(p_lim=10000):
    print()
    print('=' * 74)
    print('B. δ_m/ρ (theorems.md §VIII) — ρ(P)=φ(P−1)/(P−1), квадратные базы')
    print('=' * 74)
    viol = 0
    primes = list(primerange(3, p_lim))  # нечётные p < p_lim
    rhos = []
    for p in primes:
        n = p - 1
        rhos.append(sympy.totient(n) / n)
    mean_r = sum(rhos) / len(rhos)
    srt = sorted(rhos)
    med = srt[len(srt) // 2] if len(srt) % 2 else (
        srt[len(srt)//2-1] + srt[len(srt)//2]) / 2
    third = sum(1 for r in rhos if abs(r - 1/3) < 1e-9)
    div3 = sum(1 for p in primes if p % 3 == 1)  # 3 | p−1 ⟺ p ≡ 1 (mod 3)
    print(f'B1. Нечётные простые p < {p_lim}: {len(primes)} шт.')
    print(f'    mean ρ = {mean_r:.6f}   (реестр p≤2·10^5: 0.37412;'
          f' C_A = {C_ARTIN:.6f} ≈ 0.37395)')
    print(f'    медиана ρ = {med:.6f}   (реестр: медиана = 1/3)')
    print(f'    ρ = 1/3 ровно у {third} из {len(rhos)}; '
          f'p ≡ 1 (mod 3) [3 | p−1]: {div3} ({100.0*div3/len(primes):.1f}%)')
    rmin, rmax = min(rhos), max(rhos)
    print(f'    ρ: min={rmin:.6f} (p={primes[rhos.index(rmin)]}), '
          f'max={rmax:.6f} (p={primes[rhos.index(rmax)]}); ρ < 1 для всех p ≥ 3')
    if not (0.30 < mean_r < 0.45):
        print('    ВНИМАНИЕ: mean ρ вне коридора [0.30, 0.45]')
        viol += 1

    # B2: квадратные базы b = c²: «m₁ = 0 (нет full рептендов)» — строки 256–257.
    print('\nB2. Квадратные базы b=c²: full-рептендов нет (theorems.md: «m₁=0»)')
    for c in (2, 3, 5, 7, 10):
        b = c * c
        fr = [p for p in primes if p > b and p % b != 0 and is_full_reptend(b, p)]
        print(f'    b={c}²={b:3d}: full p < {p_lim}: {len(fr)}'
              f'  -> {"OK" if not fr else "НАРУШЕНИЕ"}')
        if fr:
            viol += 1

    # B3: эмпирическая доля full-рептендов по базам (контекст «δ_m(b)-формулы»)
    print('\nB3. Доля full-рептендов p (нечётные p < 10000, p ∤ b):')
    for b in (2, 3, 5, 10, 20, 45, 80):
        cnt = tot = 0
        for p in primes:
            if p % b == 0:
                continue
            tot += 1
            if is_full_reptend(b, p):
                cnt += 1
        print(f'    b={b:4d}: {cnt/tot:.4f} ({cnt}/{tot})')
    return viol

# ======================================================================
# ЧАСТЬ C. Структура периода длины Px−1 (theorems.md §IXc, пользователь 3)
# ======================================================================

def part_c(P_max=600, NS_max=120):
    print()
    print('=' * 74)
    print('C. Структура периода длины T = Px−1 (theorems.md §IXc, строки 338–345)')
    print('=' * 74)
    viol = 0
    pairs = []
    ns_total = 0
    for P in primerange(11, P_max + 1):
        for NS in range(2, NS_max + 1):
            if math.gcd(NS, P) != 1:
                continue
            ns_total += 1
            T = ord_mod(NS, P)
            if T == 0 or T + 1 >= P:      # нужно Px = T+1 простое и Px < P
                continue
            if not isprime(T + 1):
                continue
            pairs.append((T + 1, P, NS, T))
    print(f'C0. Перебор: P простые до {P_max}, базы NS ≤ {NS_max}: '
          f'{ns_total} пар (gcd=1); пар с T=ord_NS(P)=Px−1 (Px простое < P): '
          f'{len(pairs)}')

    n_phi = n_midy = n_moves = n_rank = 0
    n_dup = n_degen = 0
    t6_info = []
    for (Px, P, NS, T) in pairs:
        ds = period_digits(P, NS, T)
        m = T // 2
        # (1) P | Φ_T(NS)
        if cyclotomic_exact(NS, T) % P != 0:
            n_phi += 1
            viol += 1
        # (2) Миди: d_{i+m} = NS−1−d_i (i = 0..m−1)
        if not all(ds[i + m] == NS - 1 - ds[i] for i in range(m)):
            n_midy += 1
            viol += 1
        # (3) движения Δ_i := d_{(i+1) mod T} − d_i: Δ_{(i+m) mod T} = −Δ_i
        if not all(ds[((i + m) % T + 1) % T] - ds[(i + m) % T]
                   == -(ds[(i + 1) % T] - ds[i]) for i in range(T)):
            n_moves += 1
            viol += 1
        # (4) ранги (когда цифры попарно различны): rk_{(i+m)%T} = T+1−rk_i
        rk = ranks1(ds)
        if rk is not None:
            if not all(rk[(i + m) % T] == T + 1 - rk[i] for i in range(T)):
                n_rank += 1
                viol += 1
        else:
            n_dup += 1
        # T = 6 (Px = 7): точная формула, ранг-паттерн, вырождение
        if T == 6:
            q6 = NS // P
            x6 = (NS * (NS % P)) // P
            formula = [q6, x6, x6 - q6 - 1, NS - 1 - q6, NS - 1 - x6,
                       NS + q6 - x6]
            ok6 = list(ds) == formula
            rk6 = ranks1(ds)
            if rk6 is not None:
                pat_ok = rk6 in ([1, 3, 2, 6, 4, 5], [1, 5, 4, 6, 2, 3])
                # «критерий при q=0: x vs (NS−1)/2»
                if q6 == 0:
                    want = [1, 3, 2, 6, 4, 5] if 2 * x6 < NS - 1 \
                        else [1, 5, 4, 6, 2, 3]
                    crit_ok = (rk6 == want)
                else:
                    crit_ok = True
            else:
                pat_ok = True
                crit_ok = True
            # вырождение: x=2q+1 ⟺ (q=0 ∧ P = NS²−NS+1)
            degen = (q6 == 0 and P == NS * NS - NS + 1)
            if x6 == 2 * q6 + 1 and not degen:
                deg_ok = False
            elif x6 != 2 * q6 + 1 and degen:
                deg_ok = False
            else:
                deg_ok = True
            if not (ok6 and pat_ok and crit_ok and deg_ok):
                viol += 1
                print(f'    НАРУШЕНИЕ T=6: (Px,P,NS)=({Px},{P},{NS}) '
                      f'ds={ds} formula={formula} rk6={rk6}')
            if degen:
                n_degen += 1
            t6_info.append((P, NS, rk6))
    print(f'C1. Нарушений: (1) P | Φ_T(NS): {n_phi}; '
          f'(2) Миди d_{{i+T/2}}=NS−1−d_i: {n_midy};')
    print(f'    (3) движения Δ_{{i+T/2}}=−Δ_i (цикл.): {n_moves}; '
          f'(4) rank-комплемент: {n_rank}.')
    print(f'    Пар с дубликатами цифр (ранг-паттерн неприменим): {n_dup} '
          f'(из них T=6-вырожденных x=2q+1: {n_degen})')
    r6 = [rk for (_, _, rk) in t6_info if rk is not None]
    from collections import Counter
    print(f'C2. Пар с T=6 (Px=7): {len(t6_info)}; '
          f'ранг-паттерны невырожденных: {dict(Counter(tuple(r) for r in r6))}')
    return viol


if __name__ == '__main__':
    va = part_a()
    vb = part_b()
    vc = part_c()
    print()
    print('=' * 74)
    print(f'ИТОГ: нарушений A={va}, B={vb}, C={vc}, всего {va + vb + vc}')
    rc = 0 if va + vb + vc == 0 else 1
    print('rc =', rc)
    sys.exit(rc)
