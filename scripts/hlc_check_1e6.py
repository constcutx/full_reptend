#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
G5 (расширение G4, см. ath/docs/hlc_check.md): проверка H-LC гипотезы
(δ = 0 ⟺ минимальный многочлен периода = (x+1)(x^m+1) — LFSR с 4 отводами
{0,1,m,m+1}) для full-reptend простых p < 10^6 (base 2).

Определения — строго по G4 (ath/research/hlc_check.py) и ath/docs/theorems.md §III:
  * FR p (base 2): ord_p(2) = p−1; T = p−1, m = (p−1)/2.
  * Биты периода: d_i = ⌊2·r_i/p⌋, r_i = 2^i mod p; комплементарность половинок
    (Миди, b=2, верна для всех FR, т.к. 2^m ≡ (2/p) = −1): d_{i+m} = 1 − d_i.
  * N = G0·N1, G0 = (x^m+1)/(x+1), N1 = x^m + (1+x)·A, A = Σ_{i<m} d_i x^i;
    δ = deg gcd(N1, C4), C4 = (x+1)(x^m+1), LC = m+1−δ;
    M = (x^T+1)/gcd(N, x^T+1) = C4/h, h = gcd(N1, C4) (deg h = δ): M | C4 всегда.
  * ГИПОТЕЗА H-LC: δ = 0 ⟺ M = C4 (рекурренция 4 отводов s_n = s_{n−1}+s_{n−m}+s_{n−m−1}).

Стратегия на p < 10^6 (полный перебор ВСЕХ FR до 10^6 — ~29К p со средним
периодом ~5·10^5 бит ≈ 1.5·10^10 шагов длинного деления ≈ 50+ мин — не делается;
см. оценку времени в конце вывода):
  * ВСЕ full-reptend p < SAMPLE_EDGE (по умолчанию 300000) — полный анализ;
  * в [SAMPLE_EDGE, LIMIT): каждое SAMPLE_STEP-е (по умолчанию 10) FR — 
    детерминированная выборка, репрезентативная по диапазону.
На каждом анализируемом FR:
  * длинное деление периода (полные T бит; комплементарность проверяется на
    СЫРЫХ битах попарно d_{m+j} vs 1−d_j);
  * A (первые m бит) упаковывается в int (numpy packbits, C-скорость);
  * δ/LC сокращённым маршрутом: h = gcd(N1, C4) (GF(2)-полиномы на int-масках);
  * рекурренция 4 отводов на сырых битах (циклически по периоду) — для
    p ≤ 30000 (все) и регулярных подвыборок (каждый 200-й анализируемый FR);
  * полный gcd-маршрут LC = T − deg gcd(N, x^T+1) — контроль сокращённого
    маршрута для p ≤ 30000;
  * Берлекэмп–Мэсси (LC и минимальный многочлен C_bm == C4/h) — p ≤ 1200.

Запуск: python3 ath/research/hlc_check_1e6.py [LIMIT] [SAMPLE_EDGE] [SAMPLE_STEP]
  LIMIT = 1000000 (по умолчанию), SAMPLE_EDGE = 300000, SAMPLE_STEP = 10.
Режим --full: python3 ath/research/hlc_check_1e6.py --full [LIMIT]
  ПОЛНАЯ перепись ВСЕХ FR < LIMIT (по умолчанию 1000000; выборки нет,
  SAMPLE_EDGE = LIMIT); конфигурация выборки игнорируется.
"""
import sys
import time

try:
    import numpy as _np
    HAVE_NUMPY = True
except Exception:                                   # pragma: no cover
    _np = None
    HAVE_NUMPY = False

# ---------------------------------------------------------------- GF(2)-полиномы


def gf2_deg(a):
    """Степень полинома (int: бит i = коэф. x^i)."""
    return a.bit_length() - 1


def gf2_mod(a, m):
    """Остаток a mod m в F_2[x]; m != 0."""
    dm = m.bit_length() - 1
    while True:
        da = a.bit_length() - 1
        if a == 0 or da < dm:
            return a
        a ^= m << (da - dm)


def gf2_gcd(a, b):
    """gcd в F_2[x]."""
    while b:
        a, b = b, gf2_mod(a, b)
    return a


def gf2_divmod(a, b):
    """(q, r): a = q·b + r в F_2[x], deg r < deg b; b != 0."""
    if b == 0:
        raise ZeroDivisionError
    db = b.bit_length() - 1
    q = 0
    while True:
        da = a.bit_length() - 1
        if a == 0 or da < db:
            return q, a
        shift = da - db
        q ^= 1 << shift
        a ^= b << shift


# ---------------------------------------------------------------- упаковка бит

def pack_words(words, width=30):
    """Сборка int из 30-битных слов (divide&conquer)."""
    if len(words) == 1:
        return words[0]
    mid = len(words) // 2
    lo = pack_words(words[:mid], width)
    hi = pack_words(words[mid:], width)
    return lo | (hi << (width * mid))


def bits_to_int(ba):
    """int с битом i = байт ba[i] (байты 0/1). numpy-packbits (C-скорость);
    fallback — 30-битные слова (как в G4)."""
    if HAVE_NUMPY:
        a = _np.frombuffer(ba, dtype=_np.uint8)
        pk = _np.packbits(a, bitorder="little")
        return int.from_bytes(pk.tobytes(), "little")
    n = len(ba)
    words = []
    for start in range(0, n, 30):
        w = 0
        for k in range(start, min(start + 30, n)):
            w |= ba[k] << (k - start)
        words.append(w)
    return pack_words(words, 30)


# ---------------------------------------------------------------- арифметика

def spf_sieve(limit):
    """Решето наименьших простых делителей до limit (включительно)."""
    spf = list(range(limit + 1))
    if limit >= 1:
        spf[1] = 1
    for i in range(2, int(limit ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def distinct_factors(n, spf):
    """Различные простые делители n."""
    fs = []
    while n > 1:
        q = spf[n]
        fs.append(q)
        while n % q == 0:
            n //= q
    return fs


def ord_mod(a, n, spf):
    """ord_n(a); n нечётно, gcd(a,n)=1."""
    phi = n - 1
    order = phi
    for q in distinct_factors(phi, spf):
        while order % q == 0 and pow(a, order // q, n) == 1:
            order //= q
    return order


def gen_period(p, m, store_full):
    """Биты периода 1/p в base 2: d_i = ⌊2·r_i/p⌋, r_{i+1} = 2·r_i mod p,
    r_0 = 1; T = 2m (p — full reptend). Первые m бит возвращаются всегда
    (bytearray 0/1); если store_full — возвращаются все T бит.
    Комплементарность половинок d_{m+j} = 1−d_j проверяется на СЫРЫХ битах.
    Возвращает (first, bits, comp_ok, rT): rT — остаток после T шагов (=1)."""
    half = (p + 1) >> 1            # floor(2r/p) = 1 ⟺ r ≥ ceil(p/2)
    first = bytearray(m)
    bits = bytearray(2 * m) if store_full else None
    r = 1
    if bits is None:
        for i in range(m):
            if r >= half:
                first[i] = 1
            r += r
            if r >= p:
                r -= p
    else:
        for i in range(m):
            if r >= half:
                first[i] = 1
                bits[i] = 1
            r += r
            if r >= p:
                r -= p
    comp_ok = True
    if bits is None:
        for j in range(m):
            if (r >= half) == first[j]:      # d_{m+j} == d_j: нарушение
                comp_ok = False
            r += r
            if r >= p:
                r -= p
    else:
        for j in range(m):
            d = r >= half
            if d == first[j]:
                comp_ok = False
            if d:
                bits[m + j] = 1
            r += r
            if r >= p:
                r -= p
    return first, bits, comp_ok, r


def taps_rec_ok(bits, T, m):
    """Рекурренция 4 отводов НА СЫРЫХ БИТАХ периода: s_n = s_{n−1} + s_{n−m} +
    s_{n−m−1} для всех n ≥ m+1, циклически по периоду (T подряд идущих n)."""
    ext = bits + bits[:m + 1]      # длина T+m+1, хватает индексов до T+m
    for n in range(m + 1, T + m + 1):
        if ext[n] ^ ext[n - 1] ^ ext[n - m] ^ ext[n - m - 1]:
            return False
    return True


# ---------------------------------------------------------------- Берлекэмп-Мэсси

def bm_minpoly(seq):
    """Берлекэмп–Мэсси над GF(2). Возвращает (L, C_int):
    L — линейная сложность; C_int — минимальный связывающий многочлен
    (C[0]=1, рекурренция s_n = Σ_{i∈taps} s_{n−i})."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    for n in range(len(seq)):
        d = seq[n]
        for i in range(1, L + 1):
            if i < len(C):
                d ^= C[i] & seq[n - i]
        if d == 1:
            T = C[:]
            need = len(B) + m
            if len(C) < need:
                C += [0] * (need - len(C))
            for j in range(len(B)):
                C[m + j] ^= B[j]
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                m = 1
            else:
                m += 1
        else:
            m += 1
    while len(C) > 1 and C[-1] == 0:            # обрезать хвостовые нули
        C.pop()
    assert len(C) == L + 1 and C[0] == 1, "BM: инвариант полинома нарушен"
    c_int = 0
    for i, c in enumerate(C):
        if c:
            c_int |= 1 << i
    return L, c_int


# ---------------------------------------------------------------- параметры

DEFAULT_LIMIT = 1_000_000
DEFAULT_EDGE = 300_000          # p < EDGE — анализ ВСЕХ FR (полная перепись)
DEFAULT_STEP = 10               # в [EDGE, LIMIT) — каждое STEP-е FR
FULL_GCD_MAX = 30_000           # контроль полным gcd-маршрутом (+тапы) для p ≤ …
BM_MAX = 1200                   # контроль Берлекэмпом–Мэсси для p ≤ …
TAP_STRIDE = 200                # регулярные подвыборки тап-проверки (среди
                                # анализируемых FR: каждый TAP_STRIDE-й)
# эталон G4 (p < 10^5): FR 3603; δ-гистограмма
G4_HIST_1E5 = {0: 3161, 2: 144, 3: 105, 4: 97, 5: 23, 6: 45, 7: 4, 8: 13,
               9: 5, 10: 3, 12: 2, 14: 1}
# ожидаемые (по CODE1_report §3.6 / G4) значения (LC, δ)
EXPECTED = {29: (12, 3), 163: (80, 2), 197: (96, 3), 35053: (17513, 14)}


# ---------------------------------------------------------------- main

def main():
    full = "--full" in sys.argv
    pos = [a for a in sys.argv[1:] if a != "--full"]
    limit = int(pos[0]) if pos else DEFAULT_LIMIT
    edge = int(pos[1]) if len(pos) > 1 else DEFAULT_EDGE
    step = int(pos[2]) if len(pos) > 2 else DEFAULT_STEP
    if full:
        edge = limit            # --full: ПОЛНАЯ перепись всех FR < LIMIT
    assert edge <= limit, "SAMPLE_EDGE должен быть ≤ LIMIT"
    t0 = time.time()
    mode = ("ПОЛНЫЙ прогон ВСЕХ FR (--full, выборки нет)"
            if full else f"ВСЕ FR p < {edge}; в [{edge}, {limit}) — каждое "
                         f"{step}-е FR")
    print(f"# G5 H-LC check 1e6: base 2, p < {limit}; {mode}; полный "
          f"gcd-маршрут p <= {FULL_GCD_MAX}; BM p <= {BM_MAX}; numpy={HAVE_NUMPY}",
          flush=True)

    spf = spf_sieve(limit)
    t1 = time.time()

    n_primes = 0                # нечётные простые 3..limit
    cnt_fr = 0                  # всего FR
    cnt_nonfr_evenT = 0
    cnt_nonfr_oddT = 0
    sumT_all = 0                # Σ(p−1) по ВСЕМ FR (для оценки полного прогона)
    cnt_fr_1e5 = 0              # FR p < 100000 (сверка с G4)
    hist_1e5 = {}               # δ-гистограмма p < 100000 (сверка с G4)

    analyzed = 0                # сколько FR реально разобрано
    sumT_an = 0
    gen_sec = 0.0
    idx_lo = 0                  # номер FR среди p < edge (1-based)
    idx_hi = 0                  # номер FR среди p >= edge (1-based)

    # гистограммы δ
    hist_all = {}
    hist_census = {}            # p < edge (полная перепись)
    hist_sampled = {}           # p >= edge (выборка 1/step)
    d0_all = 0
    d0_census = 0
    d0_sampled = 0
    # исключения
    exc_all = []                # все (p, LC, δ, p mod 8) — их ~12% от analyzed
    delta_mod8 = {3: [], 5: []}
    # по диапазонам 10^5
    buckets = {}                # p//100000 -> dict
    # счётчики нарушений (ожидаются 0)
    mism_comp = 0
    mism_taps = 0
    mism_full = 0
    mism_bm_lc = 0
    mism_bm_c = 0
    full_checked = 0
    bm_checked = 0
    taps_checked = 0
    exp_bad = []
    exp_seen = set()            # какие p из EXPECTED встретились в прогоне
    exp_checked = 0             # сколько из EXPECTED реально проверено
    n_delta1 = 0                # δ == 1 (по теореме B не бывает)

    last_report = time.time()
    for p in range(3, limit + 1, 2):
        if spf[p] != p:
            continue
        n_primes += 1
        ordv = ord_mod(2, p, spf)
        if ordv != p - 1:                       # не FR
            if ordv & 1:
                cnt_nonfr_oddT += 1
            else:
                cnt_nonfr_evenT += 1
            continue
        cnt_fr += 1
        sumT_all += p - 1
        b = buckets.setdefault(p // 100000,
                               dict(fr=0, an=0, d0=0, exc=0,
                                    maxd=(-1, 0, 0)))
        b['fr'] += 1
        if p < 100000:
            cnt_fr_1e5 += 1
        if p < edge or full:
            idx_lo += 1
            sampled = True
        else:
            idx_hi += 1
            sampled = (idx_hi % step == 0)
        if not sampled:
            continue

        analyzed += 1
        T = p - 1
        m = T >> 1
        sumT_an += T
        need_full = (p <= FULL_GCD_MAX) or (p <= BM_MAX) \
            or (p < edge and idx_lo % TAP_STRIDE == 0) \
            or (p >= edge and idx_hi % TAP_STRIDE == 0)
        g0 = time.time()
        first, bits, comp_ok, rT = gen_period(p, m, need_full)
        gen_sec += time.time() - g0
        if rT != 1:
            print(f"!! p={p}: период не замкнулся r_T={rT}", flush=True)
        if not comp_ok:
            mism_comp += 1

        A = bits_to_int(first)
        N1 = (1 << m) ^ ((A << 1) ^ A)
        C4 = (1 << (m + 1)) ^ (1 << m) ^ 3
        h = gf2_gcd(N1, C4)
        delta = gf2_deg(h)
        LC = m + 1 - delta

        hist_all[delta] = hist_all.get(delta, 0) + 1
        if p < edge:
            hist_census[delta] = hist_census.get(delta, 0) + 1
            if delta == 0:
                d0_census += 1
        else:
            hist_sampled[delta] = hist_sampled.get(delta, 0) + 1
            if delta == 0:
                d0_sampled += 1
        if delta == 0:
            d0_all += 1
        else:
            if delta == 1:
                n_delta1 += 1
            exc_all.append((p, LC, delta, p % 8))
            if p % 8 in delta_mod8:
                delta_mod8[p % 8].append(delta)
        if p < 100000:
            hist_1e5[delta] = hist_1e5.get(delta, 0) + 1

        bk = p // 100000
        b = buckets[bk]
        b['an'] += 1
        if delta == 0:
            b['d0'] += 1
        else:
            b['exc'] += 1
            if delta > b['maxd'][0]:
                b['maxd'] = (delta, p, LC)

        if p in EXPECTED:
            exp_checked += 1
            exp_seen.add(p)
            eLC, ed = EXPECTED[p]
            if LC != eLC or delta != ed:
                exp_bad.append((p, LC, delta, eLC, ed))

        # ---- контроли ----
        if p <= FULL_GCD_MAX:                   # полный gcd-маршрут + тапы
            N = bits_to_int(bits)
            XT1 = (1 << T) ^ 1
            g1 = gf2_gcd(N, XT1)
            LC_full = T - gf2_deg(g1)
            full_checked += 1
            if LC_full != LC:
                mism_full += 1
            taps_checked += 1
            if not taps_rec_ok(bits, T, m):
                mism_taps += 1
        elif need_full:                          # только тапы (подвыборка)
            taps_checked += 1
            if not taps_rec_ok(bits, T, m):
                mism_taps += 1
        if p <= BM_MAX:
            seq = bits + bits[:16]
            L_bm, C_bm = bm_minpoly(seq)
            bm_checked += 1
            if L_bm != LC:
                mism_bm_lc += 1
            q, rr = gf2_divmod(C4, h)
            if rr != 0 or C_bm != q:
                mism_bm_c += 1

        if time.time() - last_report > 30:
            el = time.time() - t0
            rate = sumT_an / gen_sec if gen_sec > 0 else 0.0
            eta = (sumT_all - sumT_an) / rate if rate > 0 else 0.0
            print(f"...p={p}: primes={n_primes} FR={cnt_fr} "
                  f"an={analyzed} d0={d0_all} exc={analyzed - d0_all} "
                  f"rate={rate:.0f} it/s ETA={eta:.0f}s ({el:.0f}s)",
                  flush=True)
            last_report = time.time()

    el = time.time() - t0
    rate = sumT_an / gen_sec if gen_sec > 0 else 0.0
    full_est = (sumT_all - sumT_an) / rate if rate > 0 else float('nan')
    print(f"\n== ИТОГ G5 (t={el:.1f}с; sieve {t1 - t0:.1f}с; gen-циклы "
          f"{sumT_an / gen_sec / 1e6:.2f} Mbit/s ≈ {1e9 / rate:.0f} нс/бит) ==")
    print(f"нечётных простых 3..{limit}: {n_primes}")
    print(f"full reptend (ord_p(2)=p−1): {cnt_fr} "
          f"({100.0 * cnt_fr / n_primes:.2f}% от простых; Артин 37.4%)")
    print(f"не-FR: чётный T: {cnt_nonfr_evenT}, нечётный T: {cnt_nonfr_oddT}")
    if limit >= 100000:
        s = ("СВЕРКА G4 (p<1e5): FR=3603 -> "
             + ("OK" if cnt_fr_1e5 == 3603 else f"НЕ СОШЛОСЬ ({cnt_fr_1e5})")
             + "; hist=" + ("OK" if hist_1e5 == G4_HIST_1E5
                            else f"НЕ СОШЛОСЬ {dict(sorted(hist_1e5.items()))}"))
        print(s)
    else:
        print(f"(диапазон < 1e5: сверка с G4 не применима, LIMIT={limit})")
    sample_desc = ("ПОЛНАЯ перепись всех FR (--full)"
                   if full else f"полная перепись p<{edge} + 1/{step} "
                                f"в [{edge},{limit})")
    print(f"\nпроанализировано FR: {analyzed} (ΣT={sumT_an} бит периода); "
          f"выборка: {sample_desc}")
    n_census = sum(hist_census.values())
    n_sampled = sum(hist_sampled.values())
    print(f"перепись p<{edge}: FR={n_census}, δ=0: {d0_census} "
          f"({100.0 * d0_census / n_census:.2f}%), исключений: {n_census - d0_census}")
    if n_sampled:
        print(f"выборка [{edge},{limit}) (1/{step}): FR={n_sampled} (оценка полных "
              f"FR в диапазоне: ~{step * n_sampled}), δ=0: {d0_sampled} "
              f"({100.0 * d0_sampled / n_sampled:.2f}%), исключений: "
              f"{n_sampled - d0_sampled}")
    print(f"итого по выборке+переписи: FR={analyzed}, δ=0: {d0_all} "
          f"({100.0 * d0_all / analyzed:.2f}%), исключений: "
          f"{analyzed - d0_all} ({100.0 * (analyzed - d0_all) / analyzed:.2f}%)")

    print(f"\nδ-гистограмма (перепись p<{edge}, n={n_census}): "
          f"{dict(sorted(hist_census.items()))}")
    if n_sampled:
        print(f"δ-гистограмма (выборка [{edge},{limit}), n={n_sampled}): "
              f"{dict(sorted(hist_sampled.items()))}")
    print(f"δ-гистограмма (все анализированные, n={analyzed}): "
          f"{dict(sorted(hist_all.items()))}")
    if hist_1e5:
        print(f"δ-гистограмма p<1e5 (сверка с G4, n={sum(hist_1e5.values())}): "
              f"{dict(sorted(hist_1e5.items()))}")
    print(f"δ == 1: {n_delta1} (теорема B: не бывает)")

    # исключения: первые, последние, топ по δ
    exc_first = exc_all[:30]
    exc_last = exc_all[-10:]
    top = sorted(exc_all, key=lambda e: (-e[2], e[0]))[:15]
    print(f"\nпервые исключения (p, LC, δ, p mod 8): {exc_first}")
    print(f"последние исключения: {exc_last}")
    print(f"топ по δ (p, LC, δ, p mod 8): {top}")
    maxd = max(e[2] for e in exc_all) if exc_all else 0
    print(f"максимум δ = {maxd} (всего исключений: {len(exc_all)})")
    if rate > 0 and analyzed < cnt_fr:
        print(f"оценка ПОЛНОГО прогона всех {cnt_fr} FR < {limit} по измеренной "
              f"скорости gen ({rate / 1e6:.2f} Mbit/s): "
              f"≈ {sumT_all / rate / 60:.0f} мин только длинное деление "
              f"(+gcd/упаковка/контроли ~5-15%; полный прогон здесь НЕ делался — "
              f"выборка репрезентативна)")
    if delta_mod8:
        for k in sorted(delta_mod8):
            v = delta_mod8[k]
            if v:
                print(f"среднее δ по p≡{k} mod 8 (исключения, все "
                      f"анализированные): {sum(v) / len(v):.2f} (n={len(v)})")
    missing = sorted(set(EXPECTED) - exp_seen)
    if exp_checked and not exp_bad:
        print(f"ожидаемые (LC,δ): {exp_checked}/{len(EXPECTED)} проверенных OK"
              + (f" (вне диапазона прогона: {missing})" if missing else ""))
    elif exp_bad:
        print(f"ОЖИДАЕМЫЕ (LC,δ) НЕ СОШЛИСЬ: {exp_bad}")

    # таблица по диапазонам 10^5
    print(f"\nпо диапазонам 10^5 (fr=все FR в диапазоне; an=проанализировано; "
          f"d0/exc — по проанализированным; maxδ — с p):")
    print(f"{'диапазон p':<14} {'FR всего':>8} {'FR an':>7} {'δ=0':>7} "
          f"{'δ=0%':>7} {'искл':>6} {'max δ (p)':>13} {'охват':>7}")
    for bk in sorted(buckets):
        b = buckets[bk]
        lo_p = max(3, bk * 100000)
        hi_p = (bk + 1) * 100000 - 1
        lab = f"{lo_p}..{hi_p}"
        an = b['an']
        pct = 100.0 * b['d0'] / an if an else 0.0
        mx = b['maxd']
        md = f"{mx[0]}@{mx[1]}" if mx[0] > 0 else "—"
        full = "100%" if hi_p < edge else f"1/{step}"
        print(f"{lab:<14} {b['fr']:>8} {an:>7} {b['d0']:>7} {pct:>6.2f}% "
              f"{b['exc']:>6} {md:>13} {full:>7}")

    print(f"\n--- независимые проверки (нарушений ожидается 0) ---")
    print(f"комплементарность половинок d_{{i+m}}=1−d_i (сырые биты): "
          f"нарушений {mism_comp} из {analyzed}")
    print(f"рекурренция 4 отводов на сырых битах (циклически): нарушений "
          f"{mism_taps} (проверено {taps_checked})")
    print(f"полный gcd-маршрут LC=T−deg gcd(N,x^T+1) vs сокращённый: "
          f"сверено {full_checked}, расхождений {mism_full}")
    print(f"Берлекэмп-Мэсси LC: сверено {bm_checked}, расхождений {mism_bm_lc}")
    print(f"BM минимальный многочлен C_bm == C4/h (h=gcd(N1,C4)): сверено "
          f"{bm_checked}, расхождений {mism_bm_c}")
    print(f"\nH-LC (δ=0 ⟺ M=C4=(x+1)(x^m+1)): M=C4/h, deg h=δ по построению; "
          f"0 нарушений ⟹ δ=0 ⟺ M=C4 на всех {analyzed} анализированных FR "
          f"без контрпримеров.")


if __name__ == "__main__":
    main()
