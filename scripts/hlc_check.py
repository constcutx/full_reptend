# -*- coding: utf-8 -*-
"""
G4 (ROADMAP_MULTIMACHINE.md): проверка H-LC гипотезы (δ = 0 ⟺ 4-отвода)
на больших данных (base 2, простые p < LIMIT, p ≠ 2).

Определения — строго по ath/docs/theorems.md §III и ath/docs/CODE1_report.md §3.6:
  * Full reptend p (base 2): ord_p(2) = p−1;  T = p−1 (период 1/p), m = (p−1)/2.
  * Биты периода 1/p:  d_i = floor(2·r_i/p),  r_i ≡ 2^i (mod p),  r_0 = 1.
    N(x) = Σ d_i·x^i ∈ F_2[x]  (в коде — int: бит i = коэффициент x^i).
  * Производящая функция D(x) = N(x)/(1+x^T) над F_2 ⟹
    LC = T − deg gcd(N(x), 1+x^T)  (формула CODE1_report §3.6, сверена с BM).
  * δ = (p+1)/2 − LC  — «дефект» линейной сложности (bound: LC ≤ (p+1)/2).
  * Комплементарность половинок (Миди, b=2, T чётно): d_{i+m} = 1 − d_i,
    m = T/2, 2^m ≡ −1 (mod p) ⟹  G0(x) := (x^m+1)/(x+1) = 1+x+…+x^{m−1} | N(x);
    тогда N = G0·N1, N1 = x^m + (1+x)·A, A = Σ_{i<m} d_i·x^i, и
    gcd(N, x^{2m}+1) = G0·gcd(N1, C4),  C4(x) = (x+1)(x^m+1) = 1+x+x^m+x^{m+1},
    откуда LC = m+1 − deg gcd(N1, C4),  δ = deg gcd(N1, C4).
  * Минимальный (связывающий) многочлен периода M = (x^T+1)/gcd(N, x^T+1)
    = C4/h, h = gcd(N1, C4); всегда M | C4 (рекурренция 4 отводов выполняется).
  * ГИПОТЕЗА H-LC: δ = 0 ⟺ M = (x+1)(x^m+1) — LFSR с 4 отводами {0,1,m,m+1},
    рекурренция s_n = s_{n−1} + s_{n−m} + s_{n−m−1}.

Скрипт по каждому full-reptend p: строит период длинным делением, проверяет
комплементарность половинок НА СЫРЫХ БИТАХ, проверяет рекурренцию 4 отводов
на сырых битах (циклически по периоду), считает δ/LC сокращённым маршрутом
(gcd(N1, C4)); для p ≤ FULL_MAX — полный gcd-маршрут LC = T − deg gcd(N, x^T+1);
для p ≤ BM_MAX — независимый Берлекэмп–Мэсси (LC и минимальный многочлен C_bm,
сверяется с C4/h). Для не-FR p с чётным T — вспомогательная статистика
δ' = T/2+1−LC (универсальная лемма theorems.md §III, вне формулировки H-LC:
H-LC в доках сформулирована для full reptend). p с нечётным T — только счёт
(нет середины периода m; H-LC/δ не определены).

Запуск: python3 ath/research/hlc_check.py [LIMIT] [AUX_MAX]
  LIMIT   — верхняя граница p (по умолчанию 100000)
  AUX_MAX — верхняя граница вспомогательного скана не-FR (по умолчанию = LIMIT)
"""
import sys
import time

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


def pack_words(words, width=30):
    """Сборка int из 30-битных слов (divide&conquer)."""
    if len(words) == 1:
        return words[0]
    mid = len(words) // 2
    lo = pack_words(words[:mid], width)
    hi = pack_words(words[mid:], width)
    return lo | (hi << (width * mid))


def bits_to_int(bits, n=None):
    """int с битом i = bits[i] (bits: list/bytearray 0/1). n — число бит."""
    if n is None:
        n = len(bits)
    words = []
    for start in range(0, n, 30):
        w = 0
        for k in range(start, min(start + 30, n)):
            w |= bits[k] << (k - start)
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


def gen_period_bits(p, T):
    """Биты периода 1/p в base 2 (длинное деление): d_i = floor(2·r_i/p),
    r_i = 2^i mod p, r_0 = 1. Возвращает (bits, last_r), r_T = 1."""
    half = (p + 1) // 2          # floor(2r/p)=1 ⟺ r ≥ ceil(p/2)
    bits = [0] * T
    r = 1
    for i in range(T):
        if r >= half:
            bits[i] = 1
            r = (r << 1) % p
        else:
            r = (r << 1) % p
    return bits, r


def taps_rec_ok(bits, T, m):
    """Рекурренция 4 отводов НА СЫРЫХ БИТАХ периода (буквально по определению
    H-LC): s_n = s_{n−1} + s_{n−m} + s_{n−m−1} для всех n ≥ m+1, циклически
    по периоду (проверяем T подряд идущих n на периодическом продолжении)."""
    ext = bits + bits[:m + 1]    # длина T+m+1, хватает индексов до T+m
    for n in range(m + 1, T + m + 1):
        if ext[n] ^ ext[n - 1] ^ ext[n - m] ^ ext[n - m - 1]:
            return False
    return True


# ---------------------------------------------------------------- Berlekamp-Massey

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
    while len(C) > 1 and C[-1] == 0:      # обрезать хвостовые нули
        C.pop()
    assert len(C) == L + 1 and C[0] == 1, "BM: инвариант полинома нарушен"
    c_int = 0
    for i, c in enumerate(C):
        if c:
            c_int |= 1 << i
    return L, c_int


# ---------------------------------------------------------------- ядро анализа

def analyze_full_reptend(p, spf, do_full=False, do_bm=False):
    """Полный разбор full-reptend p (base 2). Возвращает dict статистики."""
    T = p - 1
    m = T // 2
    bits, last_r = gen_period_bits(p, T)
    assert last_r == 1, f"p={p}: период не замкнулся (r_T={last_r})"
    A = bits_to_int(bits, m)                    # первые m бит
    A2 = bits_to_int(bits[m:], m)               # вторые m бит
    mask_m = (1 << m) - 1
    comp_ok = (A2 == (mask_m ^ A))              # Миди-комплемент на сырых битах
    # сокращённый маршрут: N = G0·N1,  N1 = x^m + (1+x)·A;  C4 = (x+1)(x^m+1)
    N1 = (1 << m) ^ ((A << 1) ^ A)
    C4 = (1 << (m + 1)) ^ (1 << m) ^ 3
    h = gf2_gcd(N1, C4)                         # δ = deg h
    delta = gf2_deg(h)
    LC = m + 1 - delta
    res = dict(p=p, T=T, m=m, delta=delta, LC=LC, comp_ok=comp_ok,
               taps_rec=taps_rec_ok(bits, T, m))
    if do_full or do_bm:
        N = bits_to_int(bits, T)
    if do_full:
        XT1 = (1 << T) ^ 1
        g1 = gf2_gcd(N, XT1)
        LC_full = T - gf2_deg(g1)
        delta_full = m + 1 - LC_full
        res.update(LC_full=LC_full, delta_full=delta_full)
    if do_bm:
        seq = bits + bits[:16]                  # ≥ 2L символов (2L = T+2)
        L_bm, C_bm = bm_minpoly(seq)
        # M = (x^T+1)/gcd(N, x^T+1) = C4/h  (h = gcd(N1, C4), deg h = δ)
        q, r = gf2_divmod(C4, h)
        assert r == 0, f"p={p}: C4 не делится на h"
        res.update(LC_bm=L_bm, C_bm=C_bm, C_exp=q)
    return res


def analyze_evenT(p, ordv, spf):
    """Не-FR p с чётным T (вспомогательно): δ' = T/2+1−LC, m = T/2."""
    T = ordv
    m = T // 2
    bits, last_r = gen_period_bits(p, T)
    assert last_r == 1
    A = bits_to_int(bits, m)
    A2 = bits_to_int(bits[m:], m)
    mask_m = (1 << m) - 1
    comp_ok = (A2 == (mask_m ^ A))
    N1 = (1 << m) ^ ((A << 1) ^ A)
    C4 = (1 << (m + 1)) ^ (1 << m) ^ 3
    delta = gf2_deg(gf2_gcd(N1, C4))
    return dict(p=p, T=T, m=m, delta=delta, LC=m + 1 - delta,
                comp_ok=comp_ok, taps_rec=taps_rec_ok(bits, T, m))


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    aux_max = int(sys.argv[2]) if len(sys.argv) > 2 else limit
    FULL_MAX = 3000      # полный gcd-маршрут (контроль сокращённого)
    BM_MAX = 1200        # контроль Берлекэмпом–Мэсси (+ минимальный многочлен)
    t0 = time.time()
    print(f"# H-LC check: base 2, p < {limit}; full-gcd p <= {FULL_MAX};"
          f" BM p <= {BM_MAX}; aux (не-FR, чётный T) p <= {aux_max}",
          flush=True)

    spf = spf_sieve(limit)

    n_primes = 0
    cnt_fr = 0
    cnt_oddT = 0
    cnt_evenT_nonfr = 0
    cnt_evenT_nonfr_aux = 0
    fr_d0 = 0
    hist = {}
    exc = []                       # первые исключения (δ>0)
    exc_last = []
    delta_mod8 = {3: [], 5: []}
    # счётчики НЕЗАВИСИМЫХ проверок (ожидаются 0 нарушений)
    mism_comp = 0                  # комплементарность половинок (сырые биты)
    mism_taprec = 0                # рекурренция 4 отводов (сырые биты)
    mism_reduced_full = 0          # сокращённый маршрут vs полный gcd
    mism_bm_lc = 0                 # LC по gcd vs LC по BM
    mism_bm_minpoly = 0            # C_bm vs C4/h (минимальный многочлен)
    bm_checked = 0
    full_checked = 0
    aux_hist = {}
    aux_d0 = 0
    aux_mism_comp = 0
    aux_mism_taprec = 0
    # ожидаемые (по CODE1_report §3.6) значения LC исключений
    expected = {29: 12, 163: 80, 197: 96}
    exp_bad = []

    last_report = time.time()
    for p in range(3, limit + 1, 2):
        if spf[p] != p:
            continue
        n_primes += 1
        ordv = ord_mod(2, p, spf)
        if ordv == p - 1:                       # full reptend
            cnt_fr += 1
            r = analyze_full_reptend(p, spf, do_full=(p <= FULL_MAX),
                                     do_bm=(p <= BM_MAX))
            delta = r['delta']
            hist[delta] = hist.get(delta, 0) + 1
            if delta == 0:
                fr_d0 += 1
            else:
                if len(exc) < 30:
                    exc.append((p, r['LC'], delta, p % 8))
                exc_last.append((p, r['LC'], delta, p % 8))
                if len(exc_last) > 10:
                    exc_last.pop(0)
                if p % 8 in delta_mod8:
                    delta_mod8[p % 8].append(delta)
            if not r['comp_ok']:
                mism_comp += 1
            if not r['taps_rec']:
                mism_taprec += 1
            if p in expected and r['LC'] != expected[p]:
                exp_bad.append((p, r['LC'], expected[p]))
            if 'LC_full' in r:
                full_checked += 1
                if r['LC_full'] != r['LC']:
                    mism_reduced_full += 1
            if 'LC_bm' in r:
                bm_checked += 1
                if r['LC_bm'] != r['LC']:
                    mism_bm_lc += 1
                if r['C_bm'] != r['C_exp']:
                    mism_bm_minpoly += 1
        elif ordv % 2 == 1:                     # нечётный T: вне скоупа H-LC
            cnt_oddT += 1
        else:                                   # чётный T, не-FR
            cnt_evenT_nonfr += 1
            if p <= aux_max:
                cnt_evenT_nonfr_aux += 1
                ra = analyze_evenT(p, ordv, spf)
                aux_hist[ra['delta']] = aux_hist.get(ra['delta'], 0) + 1
                if ra['delta'] == 0:
                    aux_d0 += 1
                if not ra['comp_ok']:
                    aux_mism_comp += 1
                if not ra['taps_rec']:
                    aux_mism_taprec += 1
        if time.time() - last_report > 15:
            print(f"...p={p}: primes={n_primes} fr={cnt_fr} "
                  f"d0={fr_d0} exc={cnt_fr - fr_d0} "
                  f"oddT={cnt_oddT} evenT_nonfr={cnt_evenT_nonfr} "
                  f"({time.time() - t0:.0f}s)", flush=True)
            last_report = time.time()

    el = time.time() - t0
    print(f"\n== ИТОГ (t={el:.1f}s) ==")
    print(f"простых (3..{limit}, нечётных): {n_primes}")
    print(f"full reptend (ord_p(2)=p−1): {cnt_fr};  δ=0: {fr_d0} "
          f"({100.0 * fr_d0 / cnt_fr:.2f}%);  исключений δ>0: {cnt_fr - fr_d0} "
          f"({100.0 * (cnt_fr - fr_d0) / cnt_fr:.2f}%)")
    print(f"не-FR: нечётный T (вне скоупа H-LC): {cnt_oddT}; "
          f"чётный T: {cnt_evenT_nonfr} (aux-скан p<={aux_max}: "
          f"{cnt_evenT_nonfr_aux})")
    print(f"\nδ-гистограмма (FR): {dict(sorted(hist.items()))}")
    if delta_mod8:
        for k in sorted(delta_mod8):
            v = delta_mod8[k]
            if v:
                print(f"среднее δ по p≡{k} mod 8 (только исключения): "
                      f"{sum(v) / len(v):.2f} (n={len(v)})")
    print(f"\nпервые исключения (p, LC, δ, p mod 8): {exc}")
    print(f"последние исключения: {exc_last}")
    if expected and not exp_bad:
        print(f"ожидаемые LC (29:12, 163:80, 197:96): "
              f"{len(expected) - len(exp_bad)}/{len(expected)} OK")
    elif exp_bad:
        print(f"ОЖИДАЕМЫЕ LC НЕ СОШЛИСЬ: {exp_bad}")
    print(f"\n--- независимые проверки (нарушений ожидается 0) ---")
    print(f"комплементарность половинок (d_{{i+m}}=1−d_i, сырые биты): "
          f"нарушений {mism_comp}")
    print(f"рекурренция 4 отводов на сырых битах периода "
          f"(s_n=s_{{n−1}}+s_{{n−m}}+s_{{n−m−1}}, циклически): нарушений "
          f"{mism_taprec}")
    print(f"полный gcd-маршрут (LC=T−deg gcd(N,x^T+1)): сверено {full_checked}, "
          f"расхождений {mism_reduced_full}")
    print(f"Берлекэмп-Мэсси LC: сверено {bm_checked}, расхождений "
          f"{mism_bm_lc}")
    print(f"BM минимальный многочлен C_bm == C4/h (h=gcd(N1,C4), deg h=δ): "
          f"сверено {bm_checked}, расхождений {mism_bm_minpoly}")
    print(f"\nФормальная эквивалентность H-LC (δ=0 ⟺ M=C4=(x+1)(x^m+1)): "
          f"M = C4/h и deg h = δ по построению; при 0 нарушениях рекурренции "
          f"M | C4, поэтому δ=0 ⟺ M=C4 — подтверждается на всех {cnt_fr} FR "
          f"без контрпримеров.")
    if cnt_evenT_nonfr_aux:
        print(f"\nAUX (не-FR, чётный T, p<={aux_max}): n={cnt_evenT_nonfr_aux}, "
              f"δ'=0: {aux_d0} ({100.0 * aux_d0 / cnt_evenT_nonfr_aux:.1f}%), "
              f"нарушений комплементарности: {aux_mism_comp}, рекурренции: "
              f"{aux_mism_taprec}, δ'-гистограмма: "
              f"{dict(sorted(aux_hist.items()))}")


# ---------------------------------------------------------------- примеры (--examples)

def poly_str(f):
    """Человекочитаемая запись полинома над F_2."""
    if f == 0:
        return '0'
    if f == 1:
        return '1'
    terms = []
    for i in range(f.bit_length() - 1, -1, -1):
        if (f >> i) & 1:
            terms.append('1' if i == 0 else ('x' if i == 1 else 'x^%d' % i))
    return '+'.join(terms)


def irreducibles(maxdeg):
    """Все монические неприводимые полиномы F_2[x] степеней 1..maxdeg."""
    irr = []
    for d in range(1, maxdeg + 1):
        for mid in range(1 << (d - 1)):
            f = (1 << d) | 1 | (mid << 1)
            ok = True
            for g in irr:
                if gf2_deg(g) * 2 > d:
                    continue
                if gf2_mod(f, g) == 0:
                    ok = False
                    break
            if ok:
                irr.append(f)
    return irr


def factor_poly(f, maxdeg=None):
    """Разложение f на неприводимые (с кратностями); maxdeg ограничивает
    перебор делителей (по умолчанию = deg f)."""
    if f == 0:
        return []
    if maxdeg is None:
        maxdeg = gf2_deg(f)
    out = []
    rest = f
    for g in irreducibles(maxdeg):
        if gf2_deg(g) > gf2_deg(rest):
            break
        e = 0
        while True:
            q, r = gf2_divmod(rest, g)
            if r != 0:
                break
            rest = q
            e += 1
            if rest == 1:
                break
        if e:
            out.append((g, e))
        if rest == 1:
            break
    return out


def run_examples():
    primes = [11, 19, 29, 163, 197, 349, 373, 541, 3067, 35053]
    spf = spf_sieve(max(primes))
    print("Примеры (все p — full reptend base 2):")
    print(f"{'p':>6} {'T':>6} {'m':>6} {'δ':>3} {'LC':>6}  M=(x+1)(x^m+1)/h, "
          f"h=gcd(N1,C4) = … | рекурренция | комплемент")
    for p in primes:
        T = p - 1
        m = T // 2
        assert ord_mod(2, p, spf) == T
        bits, _ = gen_period_bits(p, T)
        A = bits_to_int(bits, m)
        N1 = (1 << m) ^ ((A << 1) ^ A)
        C4 = (1 << (m + 1)) ^ (1 << m) ^ 3
        h = gf2_gcd(N1, C4)
        delta = gf2_deg(h)
        LC = m + 1 - delta
        q, r = gf2_divmod(C4, h)
        assert r == 0
        if h == 1:
            h_str = "1"
        else:
            parts = ["(%s)%s" % (poly_str(g), '^%d' % e if e > 1 else '')
                     for g, e in factor_poly(h)]
            h_str = '*'.join(parts)
        degM = gf2_deg(q)
        assert degM == LC
        print(f"{p:>6} {T:>6} {m:>6} {delta:>3} {LC:>6}  h = {h_str} | "
              f"M=C4/h, deg M = {degM} = LC | rec={taps_rec_ok(bits, T, m)} "
              f"comp={bits_to_int(bits[m:], m) == ((1 << m) - 1) ^ A}")


if __name__ == "__main__":
    if '--examples' in sys.argv[1:]:
        run_examples()
    else:
        main()
