#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
D4-разведка: структура δ = deg gcd(N1, C4) для full-reptend p (base 2);
фокус — класс p ≡ 5 (mod 8) (открытый пробел Lean D4: «δ ≠ 1», теорема B
theorems.md §III; v2(m)=1 ⟹ кратные корни x^m+1 ⟹ Hasse/производные-угол).

Каркас (по ath/docs/hlc_check.md, hlc_check_1e6.md, theorems.md §III):
  FR p: ord_p(2) = p−1, T = p−1, m = T/2; биты d_i = ⌊2·r_i/p⌋, r_i = 2^i mod p;
  N1 = x^m + (1+x)·A, A = Σ_{i<m} d_i·x^i;  C4 = (x+1)(x^m+1);
  h = gcd(N1, C4), δ = deg h, LC = m+1−δ;  M = C4/h — минимальный многочлен.
  FR (base 2) ⟹ (2/p) = −1 ⟹ p ≡ 3 или 5 (mod 8):
    p ≡ 3: m нечётно ⟹ x^m+1 бесквадратен над F_2 ⟹ h бесквадратен (все e_i = 1);
    p ≡ 5: v2(m) = 1, m = 2m', m' = (p−1)/4 нечётно ⟹ x^m+1 = (x^{m'}+1)²
        ⟹ h = u·v², кратности e_i ∈ {1,2};
  кратный множитель: f² | h (f неприводим, f ≠ x+1) ⟺ f² | N1 ⟺ f | gcd(N1, N1')
  (формальная производная; в char 2 — первый уровень Hasse-производных).
  Универсально: N1(1) = 1^m + (1+1)·A(1) = 1 над F_2 ⟹ x+1 ∤ N1 ⟹ δ ≠ 1;
  δ = 0 бывает (88.9%) ⟹ «δ ≥ 2» НЕ верно как безусловное утверждение;
  корректно: δ ∈ {0} ∪ [2, …] (δ ≥ 2 ДЛЯ ИСКЛЮЧЕНИЙ).

Считает (полная перепись всех FR p < LIMIT):
  * (p mod 8, δ, LC), гистограммы δ и δ mod 2 по классам p ≡ 3/5 mod 8;
  * для каждого исключения (δ > 0): полная факторизация h над F_2
    (неприводимые f + кратности e), порядок ord(f) каждого множителя,
    проверки законов: e_i = 1 (p≡3), e_i ≤ 2 (p≡5), ord(f) | m' / m,
    h = Π f^e, δ = Σ e·deg f;
  * производные-проверки (p ≤ DERIV_MAX): gcd(N1', h) == «квадратная часть v»
    для p≡5, == 1 для p≡3;
  * спец-списки: все δ=2-случаи (структура h = x²+x+1?), нечётные δ при p≡5,
    случаи с квадратной частью v ≠ 1, первые исключения (сверка с G4),
    топ по δ с полными профайлами h.

Запуск: python3 ath/research/d4_probe.py [LIMIT] [DERIV_MAX]
  (LIMIT = 100000 по умолчанию — полная перепись G4 (FR 3603);
   DERIV_MAX = 30000 по умолчанию).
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
    """Степень полинома (int: бит i = коэфф. x^i)."""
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


def gf2_mul(a, b):
    """Произведение в F_2[x] (малые полиномы)."""
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
    return r


def gf2_divmod(a, b):
    """(q, r): a = q·b + r, deg r < deg b; b != 0."""
    db = b.bit_length() - 1
    q = 0
    while True:
        da = a.bit_length() - 1
        if a == 0 or da < db:
            return q, a
        sh = da - db
        q ^= 1 << sh
        a ^= b << sh


def gf2_div_exact(a, b):
    """a/b нацело (assert)."""
    q, r = gf2_divmod(a, b)
    assert r == 0, "gf2_div_exact: не делится"
    return q


def gf2_deriv(a):
    """Формальная производная в F_2[x]: коэфф. при x^{i-1} += c_i для нечётных i."""
    d = 0
    b = a
    while b:
        lsb = b & -b
        i = lsb.bit_length() - 1
        if i & 1:
            d |= 1 << (i - 1)
        b ^= lsb
    return d


def gf2_sqrt(a):
    """Квадратный корень: a = u(x)^2 ⟹ u (биты чётных позиций)."""
    u = 0
    j = 0
    while a:
        if a & 1:
            u |= 1 << j
        a >>= 2
        j += 1
    return u


def gf2_powmod(base, e, m):
    """base^e mod m в F_2[x] (base, m — int-маски)."""
    r = 1
    b = base
    while e:
        if e & 1:
            r = gf2_mod(gf2_mul(r, b), m)
        b = gf2_mod(gf2_mul(b, b), m)
        e >>= 1
    return r


# ---------------------------------------------------------------- неприводимые

_IRR = {}


def _primes_of(n):
    ps = []
    q = 2
    d = n
    while q * q <= d:
        if d % q == 0:
            ps.append(q)
            while d % q == 0:
                d //= q
        q += 1
    if d > 1:
        ps.append(d)
    return ps


def _is_irreducible(f, d):
    """f — монический deg d, константа 1: неприводим над F_2?"""
    if d == 1:
        return True
    pows = [2]                      # pows[k] = x^{2^k} mod f
    v = 2
    for _ in range(1, d + 1):
        v = gf2_mod(gf2_mul(v, v), f)
        pows.append(v)
    if pows[d] != 2:                # x^{2^d} ≢ x (mod f): есть меньший deg-делитель
        return False
    for q in _primes_of(d):
        if gf2_gcd(f, pows[d // q] ^ 2) != 1:
            return False
    return True


def _ensure_irr(maxd):
    """Список всех неприводимых монических deg ≤ maxd (с константой 1)."""
    for d in range(1, maxd + 1):
        if d in _IRR:
            continue
        lst = []
        for mid in range(1 << (d - 1)):
            f = (1 << d) | (mid << 1) | 1
            if _is_irreducible(f, d):
                lst.append(f)
        _IRR[d] = lst


def factor_squarefree(g):
    """g бесквадратен: список неприводимых делителей (по одному разу).
    Distinct-degree + equal-degree перебором (deg g ≤ ~18)."""
    res = []
    rem = g
    d = 1
    while rem != 1:
        dr = gf2_deg(rem)
        if dr < 2 * d:              # все множители ≥ deg d, deg rem < 2d ⟹ rem неприводим
            res.append(rem)
            break
        v = 2                       # x^{2^d} mod rem
        for _ in range(d):
            v = gf2_mod(gf2_mul(v, v), rem)
        fd = gf2_gcd(rem, v ^ 2)    # произведение неприводимых deg d, делящих rem
        if fd == 1:
            d += 1
            continue
        if gf2_deg(fd) == d:
            res.append(fd)
        else:                       # deg fd = k·d, k ≥ 2 ⟹ d ≤ deg/2: перебор
            _ensure_irr(d)
            for f in _IRR[d]:
                if gf2_mod(fd, f) == 0:
                    res.append(f)
        rem = gf2_div_exact(rem, fd)
    return res


def factor_h(h):
    """Полная факторизация h над F_2: list[(f, e)] (неприводимые, кратности).
    char-2 схема: a = s²·v (v бесквадратен), gcd(a, a') = s² при a' ≠ 0."""
    cnt = {}
    stack = [(h, 1)]
    while stack:
        a, mult = stack.pop()
        if a == 1:
            continue
        hp = gf2_deriv(a)
        if hp == 0:                 # a — квадрат
            stack.append((gf2_sqrt(a), mult * 2))
            continue
        s2 = gf2_gcd(a, hp)         # = s²
        v = gf2_div_exact(a, s2)    # бесквадратен
        for f in factor_squarefree(v):
            cnt[f] = cnt.get(f, 0) + mult
        stack.append((gf2_sqrt(s2), mult * 2))
    return sorted([(f, e) for f, e in cnt.items()],
                  key=lambda t: (gf2_deg(t[0]), t[0]))


def poly_str(f):
    """Человекочитаемая строка полинома, напр. 'x^3+x+1'."""
    if f == 1:
        return "1"
    terms = []
    d = gf2_deg(f)
    for i in range(d, -1, -1):
        if (f >> i) & 1:
            if i == 0:
                terms.append("1")
            elif i == 1:
                terms.append("x")
            else:
                terms.append(f"x^{i}")
    return "+".join(terms)


# ---------------------------------------------------------------- упаковка бит


def bits_to_int(ba):
    """int с битом i = байт ba[i] (0/1); numpy-packbits, fallback — слова."""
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

    def pack(ws, width=30):
        if len(ws) == 1:
            return ws[0]
        mid = len(ws) // 2
        return pack(ws[:mid], width) | (pack(ws[mid:], width) << (width * mid))
    return pack(words)


# ---------------------------------------------------------------- арифметика / период


def spf_sieve(limit):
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
    fs = []
    while n > 1:
        q = spf[n]
        fs.append(q)
        while n % q == 0:
            n //= q
    return fs


def divisors_of(n, spf):
    """Все делители n (n ≥ 1), отсортированы."""
    divs = [1]
    m = n
    while m > 1:
        q = spf[m]
        cnt = 0
        while m % q == 0:
            m //= q
            cnt += 1
        divs = [d * (q ** k) for d in divs for k in range(cnt + 1)]
    return sorted(divs)


def ord_mod(a, n, spf):
    phi = n - 1
    order = phi
    for q in distinct_factors(phi, spf):
        while order % q == 0 and pow(a, order // q, n) == 1:
            order //= q
    return order


def gen_first_bits(p, m):
    """Первые m бит периода 1/p (base 2): d_i = ⌊2r_i/p⌋; возвращает
    (bytearray, r_m) — остаток после m шагов (для FR 2^m ≡ −1 (mod p))."""
    half = (p + 1) >> 1
    first = bytearray(m)
    r = 1
    for i in range(m):
        if r >= half:
            first[i] = 1
        r += r
        if r >= p:
            r -= p
    return first, r


# ---------------------------------------------------------------- main

def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    deriv_max = int(sys.argv[2]) if len(sys.argv) > 2 else 30000
    t0 = time.time()
    print(f"# D4-probe: base 2, полная перепись FR p < {limit}; "
          f"deriv-проверки p <= {deriv_max}; numpy={HAVE_NUMPY}", flush=True)
    spf = spf_sieve(limit)

    # классы p mod 8 ∈ {3, 5} (других FR base 2 нет)
    CLS = {}
    for k in (3, 5):
        CLS[k] = dict(fr=0, d0=0, exc=0, hist={}, par={0: 0, 1: 0},
                      sumd=0, d2=[], odd=[], odd3=[], v_ne1=0, maxe=0,
                      sq_viol=0, ord_viol=0,
                      dv_viol=0, dv_ok=0, dv_eq=0, n1p0=0, cubic=0,
                      dv_mism=0, hidden=0, hidden_ex=[], prof=[])
    hist_all = {}
    d0_all = 0
    exc_all = []
    n_primes = 0
    n_fr = 0
    n_delta1 = 0
    deriv_checked = 0
    deriv_viol = 0
    mul_viol = 0
    first20 = []
    last_report = time.time()

    for p in range(3, limit + 1, 2):
        if spf[p] != p:
            continue
        n_primes += 1
        if ord_mod(2, p, spf) != p - 1:
            continue
        n_fr += 1
        T = p - 1
        m = T >> 1
        pm = p % 8
        c = CLS[pm]
        c['fr'] += 1

        first, rT = gen_first_bits(p, m)
        if rT != p - 1 and rT != 1:     # FR: 2^m ≡ −1 (mod p) = p−1
            pass
        A = bits_to_int(first)
        N1 = (1 << m) ^ ((A << 1) ^ A)
        C4 = (1 << (m + 1)) ^ (1 << m) ^ 3
        h = gf2_gcd(N1, C4)
        delta = gf2_deg(h)
        LC = m + 1 - delta

        hist_all[delta] = hist_all.get(delta, 0) + 1
        c['hist'][delta] = c['hist'].get(delta, 0) + 1
        if delta == 0:
            d0_all += 1
            c['d0'] += 1
            continue
        c['exc'] += 1
        c['par'][delta & 1] += 1
        c['sumd'] += delta
        if delta == 1:
            n_delta1 += 1
        exc_all.append((p, LC, delta, pm))
        if len(first20) < 20:
            first20.append((p, LC, delta, pm))

        # ---------- структура h для исключений ----------
        fac = factor_h(h)
        pro = 1
        for f, e in fac:
            fe = 1
            for _ in range(e):
                fe = gf2_mul(fe, f)
            pro = gf2_mul(pro, fe)
        if pro != h:
            mul_viol += 1
        sde = sum(e * gf2_deg(f) for f, e in fac)
        if sde != delta:
            mul_viol += 1

        # порядки: ord(f) | m (p≡3) или | m' = m//2 (p≡5)
        base_m = m if pm == 3 else m // 2
        divs = divisors_of(base_m, spf)
        vpoly = 1                      # «квадратная часть»: Π f (e=2)
        ords = []
        for f, e in fac:
            if e > c['maxe']:
                c['maxe'] = e
            if e == 2:
                vpoly = gf2_mul(vpoly, f)
            if e > 1 and pm == 3:
                c['sq_viol'] += 1      # p≡3: e_i = 1 обязателен (бесквадратность)
            if e > 2 and pm == 5:
                c['sq_viol'] += 1      # p≡5: e_i ≤ 2 (кратность f в C4 = 2)
            o = None
            for d in divs:             # минимальный d | base_m с f | x^d + 1
                if gf2_powmod(2, d, f) == 1:
                    o = d
                    break
            if o is None:
                c['ord_viol'] += 1
            ords.append(o)
        if pm == 5 and vpoly != 1:
            c['v_ne1'] += 1

        # ---------- производная-проверка (кратные корни N1) ----------
        # char 2: f² | N1 ⟺ f | N1' (формальная производная; f ≠ x). Кратность
        # множителя f в h = min(кратность в N1, кратность в C4), где кратность
        # в C4 = 2^{v2(m)}·[ord f | нечётную часть m] (для f ≠ x+1).
        # Следствия: (а) e_f ≤ 2^{v2(m)} (для FR: 1 при p≡3, 2 при p≡5);
        # (б) «квадратная часть» h (e=2, только p≡5) обязана делить gcd(N1', h);
        # (в) обратное НЕ обязательно: f | gcd(N1', h) с e_f = 1 возможен
        # (кратный корень N1 «скрыт» из h, если f входит в C4 в 1-й степени).
        if p <= deriv_max:
            N1p = gf2_deriv(N1)
            g = gf2_gcd(N1p, h)
            deriv_checked += 1
            c['dv_ok'] += 1
            if gf2_mod(g, vpoly) != 0:      # vpoly обязана делить g
                c['dv_viol'] += 1
                deriv_viol += 1
            if pm == 5:
                v2 = gf2_mul(vpoly, vpoly)  # char 2: (f²w)′ = f²w′ ⟹ e=2-множитель
                                            # даёт f² | N1′ ⟹ ожидаем g = v²
                if N1p == 0:                # N1 — квадрат ⟹ gcd(0,h) = h
                    c['n1p0'] += 1
                    if g != vpoly:
                        c['dv_eq'] += 1
                elif g != v2:               # ожидание: g = v² (v=1 ⟹ g=1)
                    c['dv_eq'] += 1
                # статистика сверхкратностей (k = mult_{N1}(f) >= 3) среди
                # e=2-множителей — для Hasse-раздела (обычная производная их
                # не различает; k>=3 ⟺ f | Hasse-2-уровень)
                cub = 0
                for f, e in fac:
                    if e == 2:
                        f3 = gf2_mul(gf2_mul(f, f), f)
                        if gf2_mod(N1, f3) == 0:
                            cub += 1
                c['cubic'] += cub
            if pm == 3 and g != 1:          # «скрытые кратные» при p≡3
                c['hidden'] += 1
                if len(c['hidden_ex']) < 8:
                    c['hidden_ex'].append((p, delta,
                                           poly_str(g) if gf2_deg(g) < 80
                                           else f"deg{gf2_deg(g)}"))

        # ---------- спец-списки / профайлы ----------
        if delta == 2:
            c['d2'].append((p, m, LC, m % 3 == 0, pm))
        if (delta & 1):
            (c['odd'] if pm == 5 else c['odd3']).append((p, delta, LC))
        fstr = " · ".join(
            f"({poly_str(f)})^e{e}" + (f"(ord{o})" if o else "")
            for (f, e), o in zip(fac, ords))
        c['prof'].append((p, LC, delta, pm, fstr, sde))

        if time.time() - last_report > 20:
            el = time.time() - t0
            print(f"...p={p}: FR={n_fr} d0={d0_all} exc={len(exc_all)} "
                  f"({el:.0f}s)", flush=True)
            last_report = time.time()

    el = time.time() - t0
    print(f"\n== ИТОГ D4-probe (LIMIT={limit}, t={el:.1f}с) ==")
    print(f"нечётных простых 3..{limit}: {n_primes}; FR: {n_fr} "
          f"({100.0 * n_fr / n_primes:.2f}%); FR δ=0: {d0_all} "
          f"({100.0 * d0_all / n_fr:.2f}%); исключений: {len(exc_all)}; "
          f"δ=1: {n_delta1}")
    print(f"первые исключения (p, LC, δ, p mod 8): {first20}")
    top = sorted(exc_all, key=lambda e: (-e[2], e[0]))[:12]
    print(f"топ по δ (p, LC, δ, pm): {top}")
    print(f"δ-гистограмма (все): {dict(sorted(hist_all.items()))}")
    if limit == 100000:
        g4 = {0: 3161, 2: 144, 3: 105, 4: 97, 5: 23, 6: 45, 7: 4, 8: 13,
              9: 5, 10: 3, 12: 2, 14: 1}
        print(f"сверка с G4 (p<1e5): " +
              ("OK" if hist_all == g4 else f"НЕ OK: {dict(sorted(hist_all.items()))}"))
    print(f"\nнарушения: пересборка h/δ: {mul_viol}; e-законов: "
          f"{sum(c['sq_viol'] for c in CLS.values())}; ord-законов: "
          f"{sum(c['ord_viol'] for c in CLS.values())}; deriv: "
          f"{deriv_viol}/{deriv_checked}")
    print(f"\n-- по классам p mod 8 --")
    print(f"\n-- по классам p mod 8 --")
    for k in (3, 5):
        c = CLS[k]
        pr = 100.0 * c['fr'] / n_fr if n_fr else 0.0
        avg = c['sumd'] / c['exc'] if c['exc'] else 0.0
        nev = c['par'][1]
        print(f"p ≡ {k} mod 8: FR={c['fr']} ({pr:.1f}%), δ=0: {c['d0']} "
              f"({100.0 * c['d0'] / c['fr']:.2f}%), исключений: {c['exc']}, "
              f"среднее δ: {avg:.2f}, чётных δ: {c['par'][0]}, "
              f"НЕчётных δ: {nev}, max e: {c['maxe']}")
        print(f"   δ-гистограмма: {dict(sorted(c['hist'].items()))}")
        if k == 5:
            print(f"   v≠1 (квадратная часть есть): {c['v_ne1']} из {c['exc']}")
            print(f"   нечётные δ (p, δ, LC), первые 25: {c['odd'][:25]}"
                  f"{'  …' if len(c['odd']) > 25 else ''}  всего: {len(c['odd'])}")
        else:
            print(f"   нечётные δ (p, δ, LC), первые 25: {c['odd3'][:25]}"
                  f"{'  …' if len(c['odd3']) > 25 else ''}  всего: {len(c['odd3'])}")
        if c['hidden']:
            print(f"   «скрытые кратные» (p≡3: f²|N1, e_f=1 в h): "
                  f"{c['hidden']} из {c['exc']}; примеры (p, δ, g): "
                  f"{c['hidden_ex']}")
        if c['dv_eq']:
            print(f"   НЕРАВЕНСТВО gcd(N1',h) != v² при p≡5: {c['dv_eq']} "
                  f"(N1'=0: {c['n1p0']}; e=2-множителей с f³|N1: {c['cubic']})")
        if c['d2']:
            print(f"   δ=2 случаи (p, m, LC, 3|m, pm): {c['d2']}")
    print(f"\n-- профайлы первых исключений (p, LC, δ, pm, h-факторизация) --")
    shown = set()
    for p in (29, 163, 197, 349, 373, 421, 491, 547, 659, 701, 853, 941,
              1117, 3067, 35053):
        for prof in CLS[3]['prof'] + CLS[5]['prof']:
            if prof[0] == p:
                print(f"  {prof}")
                shown.add(p)
    print(f"-- профайлы топ-δ --")
    tseen = set()
    for prof in sorted(CLS[3]['prof'] + CLS[5]['prof'],
                       key=lambda q: (-q[2], q[0]))[:10]:
        if prof[0] in shown:
            continue
        print(f"  {prof}")


if __name__ == "__main__":
    main()
