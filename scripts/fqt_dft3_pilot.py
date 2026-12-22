#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fqt_dft3_pilot.py — «DFT-3-аналог» в функциональных полях F_q[T]: пилотный эксперимент.

Контекст (Shiomi, arXiv:2406.01067; Finite Fields Appl. 103 (2025) 102585):
  P ∈ F_q[T] — унитарный неприводимый, d = deg P; G — первообразный корень
  mod P, deg G ≥ d; разложение 1/P = Σ_{k≥1} H_k/G^k в K_∞ = F_q((1/T)),
  deg H_k < deg G; r = (q^d − 1)/(q − 1). Thm 1.2:
      h_L = Σ_{k=1}^r (−1)^k deg H_k                         (d чётно),
      h_L = (−η_G) Σ_{k=1}^r (−1)^k ε_k                      (d нечётно),
  где ε_k — квадратичный характер старшего коэффициента H_k, η_G — для δ(G).

Пилот проверяет численно (ТОЛЬКО эксперименты, без «теории от себя»):
  A. базовые тождества цифр: период n = q^d−1; H_{k+r} = c·H_k (c ∈ F_q^×);
     H_k ≠ 0; Σ_{k≤n} H_k = 0; Σ_{k≤n} (−1)^k H_k = 0;
  B. Thm 1.2 (обе ветви) на ВСЕХ унитарных неприводимых P для q=3,5, d=2,3,4,
     с НЕЗАВИСИМОЙ проверкой h_L (подсчёт точек кривой y² = ±P(T), род ≤ 1);
  C. «сдвиговую лемму» и замену базы:
       (i)  умножение числителя на G — сдвиг цифр (тождество для G_k);
       (ii) база G^s (литеральная степень): блочная (интерлив) формула цифр;
       (iii) редуцированный представитель G' ≡ G^s (mod P), deg G' = d;
       (iv) база степени d+1;
  D. «полупериодные» суммы: префикс k ≤ r/2, чётные/нечётные k, подгруппа
     ⟨−G²⟩, полный период n и его половина; сравнение с h_L/2, h_L^± и т.п.;
  E. Фурье-структуру deg-последовательности по Z/r (частоты ζ ≠ ±1).

Запуск:  python3.10 ath/research/fqt_dft3_pilot.py
"""

import cmath
import math
import sys
import time
from collections import Counter
from itertools import product

T0 = time.time()


def log(msg):
    print(msg, flush=True)


# ============================================================
# 0. Полиномиальная арифметика над F_q (q простое: 3, 5)
# ============================================================
def trim(a, q):
    a = [c % q for c in a]
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def pdeg(a):
    return len(a) - 1


def plead(a, q):
    return a[-1] % q if a else 0


def padd(a, b, q):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                 for i in range(n)], q)


def pneg(a, q):
    return trim([-c for c in a], q)


def psub(a, b, q):
    return padd(a, pneg(b, q), q)


def pscl(c, a, q):
    return trim([c * x for x in a], q)


def pmul(a, b, q):
    if not a or not b:
        return ()
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return trim(res, q)


def pdivmod(a, b, q):
    """Деление с остатком (b ≠ 0): a = Q*b + R, deg R < deg b."""
    a = trim(list(a), q)
    b = trim(list(b), q)
    if not b:
        raise ZeroDivisionError("pdivmod by zero")
    inv = pow(b[-1], -1, q)
    rem = list(a)
    Q = [0] * (max(len(a) - len(b), 0) + 1)
    while rem and len(rem) >= len(b):
        shift = len(rem) - len(b)
        coef = (rem[-1] * inv) % q
        Q[shift] = coef
        for i, bi in enumerate(b):
            rem[shift + i] = (rem[shift + i] - coef * bi) % q
        rem = list(trim(rem, q))
    return trim(Q, q), tuple(rem)


def pmod(a, b, q):
    return pdivmod(a, b, q)[1]


def pgcd(a, b, q):
    a, b = trim(list(a), q), trim(list(b), q)
    while b:
        a, b = b, pmod(a, b, q)
    return a


def peval(f, t, q):
    v = 0
    for c in reversed(f):
        v = (v * t + c) % q
    return v


def legendre(a, q):
    a %= q
    if a == 0:
        return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1


def monic_polys_deg(q, m):
    for low in product(range(q), repeat=m):
        yield tuple(low) + (1,)


def is_irreducible(f, q):
    n = pdeg(f)
    if n <= 0:
        return False
    if n == 1:
        return True
    for m in range(1, n // 2 + 1):
        for g in monic_polys_deg(q, m):
            if pmod(f, g, q) == ():
                return False
    return True


def monic_irreducibles(q, d):
    return [f for f in monic_polys_deg(q, d) if is_irreducible(f, q)]


def fmt_poly(f):
    if not f:
        return "0"
    parts = []
    for i, c in enumerate(f):
        if c == 0:
            continue
        if i == 0:
            parts.append(str(c))
        elif i == 1:
            parts.append(("" if c == 1 else str(c)) + "T")
        else:
            parts.append(("" if c == 1 else str(c)) + "T^" + str(i))
    return "+".join(parts) if parts else "0"


# ============================================================
# 1. Кольцо F_q[T]/P: умножение, степени, порядок, первообразные
# ============================================================
def qmul(a, b, P, q):
    if not a or not b:
        return ()
    return pmod(pmul(a, b, q), P, q)


def qpow(a, e, P, q):
    res = (1,)
    base = a
    while e:
        if e & 1:
            res = qmul(res, base, P, q)
        base = qmul(base, base, P, q)
        e >>= 1
    return res


def factorize(n):
    fs = []
    x = n
    p = 2
    while p * p <= x:
        if x % p == 0:
            fs.append(p)
            while x % p == 0:
                x //= p
        p += 1 if p == 2 else 2
    if x > 1:
        fs.append(x)
    return fs


def element_order(a, P, q, n, nfac):
    o = n
    for p in nfac:
        while o % p == 0 and qpow(a, o // p, P, q) == (1,):
            o //= p
    return o


def first_primitive_residues(P, q, n, nfac, limit):
    d = pdeg(P)
    out = []
    for v in range(1, q ** d):
        res = trim([(v // (q ** i)) % q for i in range(d)], q)
        if not res:
            continue
        if element_order(res, P, q, n, nfac) == n:
            out.append(res)
            if len(out) >= limit:
                break
    return out


# ============================================================
# 2. Цифры разложения 1/P = Σ H_k/G^k
# ============================================================
def digit_sequence(P, G, q, count):
    """(Gm, Hs): Gm[k] = G^k mod P (канонич. представитель, deg < deg P);
    Hs[k] = (G·Gm[k−1] − Gm[k])/P  (k ≥ 1), Hs[0] = ().
    Требуется deg G ≥ deg P (иначе H_k могут обнуляться)."""
    Gmod = pmod(G, P, q)
    Gm = [()] * (count + 1)
    Hs = [()] * (count + 1)
    Gm[0] = (1,)
    for k in range(1, count + 1):
        Gm[k] = qmul(Gm[k - 1], Gmod, P, q)
        diff = psub(pmul(G, Gm[k - 1], q), Gm[k], q)
        Q, R = pdivmod(diff, P, q)
        if R:
            raise AssertionError("digit recursion remainder != 0 (k=%d)" % k)
        Hs[k] = Q
    return Gm, Hs


def eps_lead(H, q):
    """Квадратичный характер старшего коэффициента (0 при H = 0)."""
    if not H:
        return 0
    return legendre(plead(H, q), q)


# ============================================================
# 3. h_L: число классов дивизоров L = K(√((−1)^d P)), род ≤ 1
# ============================================================
def curve_point_count(q, f):
    """#C(F_q) для y² = f(T) (f без кратных корней), включая точки на бесконечности."""
    m = pdeg(f)
    cnt = sum(1 + legendre(peval(f, t, q), q) for t in range(q))
    if m % 2 == 1:
        cnt += 1                    # одна точка на бесконечности (ramified)
    elif legendre(plead(f, q), q) == 1:
        cnt += 2                    # две F_q-рациональные точки, если lc — квадрат
    return cnt


def class_number_hL(q, P):
    """Число классов дивизоров степени 0 поля L = K(√((−1)^d P))."""
    d = pdeg(P)
    g = (d - 1) // 2 if d % 2 == 1 else d // 2 - 1
    if g == 0:
        return 1
    f = P if d % 2 == 0 else pneg(P, q)
    return curve_point_count(q, f)


# ============================================================
# 4. Самопроверка на примерах 3.1 и 3.3 статьи Shiomi
# ============================================================
def self_test():
    q = 3
    P = (1, 0, 1)                       # T^2 + 1
    G = (2, 1, 1)                       # T^2 + T + 2
    Gm, Hs = digit_sequence(P, G, q, 20)
    exp = [(1,), (2, 1), (2, 2), (0, 2)]
    assert Hs[1:5] == exp, ("Ex3.1 digits", Hs[1:5], exp)
    assert Gm[4] == (2,), ("Ex3.1 c=G^4", Gm[4])
    assert sum((1 if k % 2 == 0 else -1) * pdeg(Hs[k])
               for k in range(1, 5)) == 1
    assert class_number_hL(3, P) == 1

    P = (2, 2, 0, 1)                    # T^3 + 2T + 2
    G = (2, 1, 0, 1)                    # T^3 + T + 2
    Gm, Hs = digit_sequence(P, G, q, 26)
    exp = [(1,), (0, 2), (2, 0, 1), (2, 2), (2, 1, 1), (0, 2, 2), (0, 2, 1),
           (1, 1, 1), (0, 0, 2), (1, 2), (2, 2, 1), (1, 2, 1), (1, 0, 1)]
    assert Hs[1:14] == exp, ("Ex3.3 digits", Hs[1:14], exp)
    assert Gm[13] == (2,), ("Ex3.3 c=G^13", Gm[13])
    Seps = sum((1 if k % 2 == 0 else -1) * eps_lead(Hs[k], q)
               for k in range(1, 14))
    assert Seps == -7, ("Ex3.3 eps-sum", Seps)
    assert class_number_hL(3, P) == 7
    log("self-test OK: примеры 3.1 и 3.3 Shiomi воспроизведены (цифры, c = G^r, "
        "Σ(−1)^k deg H_k = 1, Σ(−1)^k ε_k = −7, h_L = 1 и 7).")


# ============================================================
# 5. ФАЗА 1: проверка Thm 1.2 на всех P
# ============================================================
CASES = [(3, 2), (3, 3), (3, 4), (5, 2), (5, 3), (5, 4)]


def phase1():
    log("")
    log("=" * 78)
    log("ФАЗА 1. Thm 1.2 Shiomi: все унитарные неприводимые P (q=3,5; d=2,3,4)")
    log("=" * 78)
    summary = {}
    for (q, d) in CASES:
        n = q ** d - 1
        nfac = factorize(n)
        r = n // (q - 1)
        Ps = monic_irreducibles(q, d)
        cnt = dict(nP=len(Ps), thm=0, shift=0, per=0, vanish=0, nonz=0,
                   ginv=0, ginv_tot=0, etasign=0, etasign_tot=0)
        hvals = Counter()
        sample_lines = []
        for idx, P in enumerate(Ps):
            hL = class_number_hL(q, P)
            hvals[hL] += 1
            prims = first_primitive_residues(P, q, n, nfac, 2)
            G1 = padd(prims[0], P, q)
            count = n + max(r, 8)
            Gm, Hs = digit_sequence(P, G1, q, count)

            c = Gm[r]
            c_ok = (len(c) <= 1)
            shift_ok = c_ok and all(
                Hs[k + r] == pscl(c[0], Hs[k], q) for k in range(1, r + 1))
            per_ok = all(Hs[k + n] == Hs[k] for k in range(1, 9))
            nonz = all(Hs[k] != () for k in range(1, n + 1))

            Ssum = ()
            Salt = ()
            for k in range(1, n + 1):
                Ssum = padd(Ssum, Hs[k], q)
                if k % 2 == 1:
                    Salt = psub(Salt, Hs[k], q)
                else:
                    Salt = padd(Salt, Hs[k], q)
            vanish_ok = (Ssum == () and Salt == ())

            Sdeg = sum((1 if k % 2 == 0 else -1) * pdeg(Hs[k])
                       for k in range(1, r + 1))
            Seps = sum((1 if k % 2 == 0 else -1) * eps_lead(Hs[k], q)
                       for k in range(1, r + 1))
            etaG = 1 if legendre(plead(G1, q), q) == 1 else -1
            if d % 2 == 0:
                thm_ok = (Sdeg == hL)
            else:
                thm_ok = (hL == (-etaG) * Seps)

            cnt["thm"] += int(thm_ok)
            cnt["shift"] += int(shift_ok)
            cnt["per"] += int(per_ok)
            cnt["vanish"] += int(vanish_ok)
            cnt["nonz"] += int(nonz)

            if idx < 6:
                if len(prims) >= 2:
                    G2 = padd(prims[1], P, q)
                    _, Hs2 = digit_sequence(P, G2, q, r + 1)
                    S2deg = sum((1 if k % 2 == 0 else -1) * pdeg(Hs2[k])
                                for k in range(1, r + 1))
                    S2eps = sum((1 if k % 2 == 0 else -1) * eps_lead(Hs2[k], q)
                                for k in range(1, r + 1))
                    etaG2 = 1 if legendre(plead(G2, q), q) == 1 else -1
                    cnt["ginv_tot"] += 1
                    if d % 2 == 0:
                        cnt["ginv"] += int(S2deg == hL)
                    else:
                        cnt["ginv"] += int(hL == (-etaG2) * S2eps)
                if d % 2 == 1:
                    # G3 = res + 2P: тот же (первообразный) класс, deg = d,
                    # δ(G3) = 2 — не квадрат, т.е. η_G = −1.
                    # NB: 2·(res+P) НЕ годится — при 2 | n элемент 2·res может
                    # иметь порядок n/2 (не первообразный), и Thm 1.2 неприменим.
                    G3 = padd(prims[0], pscl(2, P, q), q)
                    _, Hs3 = digit_sequence(P, G3, q, r + 1)
                    S3eps = sum((1 if k % 2 == 0 else -1) * eps_lead(Hs3[k], q)
                                for k in range(1, r + 1))
                    etaG3 = 1 if legendre(plead(G3, q), q) == 1 else -1
                    prim3 = (element_order(pmod(G3, P, q), P, q, n, nfac) == n)
                    cnt["etasign_tot"] += 1
                    cnt["etasign"] += int(prim3 and hL == (-etaG3) * S3eps)

            if idx < 4 or idx == len(Ps) - 1:
                sample_lines.append(
                    "  P=%-12s hL=%-3d Sdeg=%-4d Seps=%-4d c=%-2s %s %s %s"
                    % (fmt_poly(P), hL, Sdeg, Seps, fmt_poly(c),
                       "thm-OK" if thm_ok else "THM-FAIL",
                       "r-shift-OK" if shift_ok else "SHIFT-FAIL",
                       "van-OK" if vanish_ok else "VAN-FAIL"))

        log("--- q=%d d=%d: P-штук %d, r=%d, n=%d ---" % (q, d, len(Ps), r, n))
        for line in sample_lines:
            log(line)
        log("  ИТОГО q=%d d=%d: Thm %d/%d | H_{k+r}=cH_k %d/%d | H_{k+n}=H_k %d/%d"
            " | ΣH=Σ(−1)^kH=0 %d/%d | H_k≠0 %d/%d"
            % (q, d, cnt["thm"], cnt["nP"], cnt["shift"], cnt["nP"],
               cnt["per"], cnt["nP"], cnt["vanish"], cnt["nP"],
               cnt["nonz"], cnt["nP"]))
        log("    вторая база: %d/%d | η_G=−1 (G=res+2P, первообразная): %d/%d"
            % (cnt["ginv"], cnt["ginv_tot"], cnt["etasign"], cnt["etasign_tot"]))
        log("    распределение h_L: %s" % dict(sorted(hvals.items())))
        summary[(q, d)] = cnt
    return summary


# ============================================================
# 6. ФАЗА 2: сдвиг, блочная база, редуцированный представитель, deg=d+1
# ============================================================
PHASE2_CASES = [(3, 2), (3, 3), (3, 4), (5, 2), (5, 3)]


def phase2():
    log("")
    log("=" * 78)
    log("ФАЗА 2. Замена базы G: сдвиг числителя, база G^s, G'≡G^s (mod P), deg=d+1")
    log("=" * 78)
    for (q, d) in PHASE2_CASES:
        n = q ** d - 1
        nfac = factorize(n)
        r = n // (q - 1)
        Ps = monic_irreducibles(q, d)
        P = Ps[0]
        prims = first_primitive_residues(P, q, n, nfac, 1)
        G = padd(prims[0], P, q)
        count = n + max(r, 8)
        Gm, Hs = digit_sequence(P, G, q, count)
        hL = class_number_hL(q, P)
        log("--- q=%d d=%d P=%s hL=%d r=%d n=%d G=%s ---"
            % (q, d, fmt_poly(P), hL, r, n, fmt_poly(G)))

        # (i) сдвиг: G_k = G^k − P·Σ_{j≤k} H_j G^{k−j}, т.е. G/P = H_1 + H_2/G + ...
        K = min(count, 2 * r + 4)
        S_acc = ()
        Gpow = (1,)
        ident_ok = True
        for k in range(1, K + 1):
            Gpow = pmul(Gpow, G, q)
            S_acc = padd(pmul(G, S_acc, q), Hs[k], q)
            if psub(Gpow, pmul(P, S_acc, q), q) != Gm[k]:
                ident_ok = False
                break
        log("  (i) сдвиг числителя на G (G_k identity, k≤%d): %s"
            % (K, "OK" if ident_ok else "FAIL"))

        # (ii) база G^s (литеральная степень): блочная формула
        #      H'^{(s)}_m = Σ_{i=1}^s G^{s−i} H_{s(m−1)+i}
        for s in (2, 3):
            Gs = (1,)
            for _ in range(s):
                Gs = pmul(Gs, G, q)
            M = count // s
            _, Hsb = digit_sequence(P, Gs, q, M)
            blk_ok = True
            for m in range(1, M + 1):
                acc = ()
                for i in range(1, s + 1):
                    acc = padd(pmul(acc, G, q), Hs[s * (m - 1) + i], q)
                if acc != Hsb[m]:
                    blk_ok = False
                    break
            log("  (ii) база G^%d (литеральная): блочная формула m≤%d: %s"
                % (s, M, "OK" if blk_ok else "FAIL"))

        # (iii) редуцированный представитель G' ≡ G^s (mod P), deg G' = d
        s = 3
        while math.gcd(s, n) != 1:
            s += 2
        res_s = qpow(pmod(G, P, q), s, P, q)
        Gp = padd(res_s, P, q)
        _, Hsp = digit_sequence(P, Gp, q, count)
        Sp = sum((1 if k % 2 == 0 else -1) * pdeg(Hsp[k])
                 for k in range(1, r + 1))
        Seps_p = sum((1 if k % 2 == 0 else -1) * eps_lead(Hsp[k], q)
                     for k in range(1, r + 1))
        etaGp = 1 if legendre(plead(Gp, q), q) == 1 else -1
        ok_p = (Sp == hL) if d % 2 == 0 else (hL == (-etaGp) * Seps_p)
        Gs = (1,)
        for _ in range(s):
            Gs = pmul(Gs, G, q)
        Ms = count // s
        _, Hsblk = digit_sequence(P, Gs, q, Ms)
        show = "; ".join("%d: G'=%s | G^s=%s"
                         % (k, fmt_poly(Hsp[k]),
                            fmt_poly(Hsblk[k]) if k <= Ms else "-")
                         for k in range(1, min(3, Ms) + 1))
        log("  (iii) G' ≡ G^%d (mod P), deg G'=%d (первообразный, gcd(s,n)=1):"
            " Thm %s" % (s, pdeg(Gp), "OK" if ok_p else "FAIL"))
        log("        первые цифры [k: база G' | база G^s литеральная]: %s" % show)

        # (iv) база степени d+1
        G21 = padd(prims[0], pmul(P, (0, 1), q), q)
        _, Hs21 = digit_sequence(P, G21, q, count)
        maxdeg = max(pdeg(Hs21[k]) for k in range(1, n + 1))
        nonz21 = all(Hs21[k] != () for k in range(1, n + 1))
        S21 = sum((1 if k % 2 == 0 else -1) * pdeg(Hs21[k])
                  for k in range(1, r + 1))
        Seps21 = sum((1 if k % 2 == 0 else -1) * eps_lead(Hs21[k], q)
                     for k in range(1, r + 1))
        eta21 = 1 if legendre(plead(G21, q), q) == 1 else -1
        ok21 = (S21 == hL) if d % 2 == 0 else (hL == (-eta21) * Seps21)
        log("  (iv) база deg=%d: Thm %s; maxdeg H_k = %d (< %d); H_k≠0: %s"
            % (d + 1, "OK" if ok21 else "FAIL", maxdeg, pdeg(G21), nonz21))


# ============================================================
# 7. ФАЗА 3: полупериодные суммы и Фурье-структура
# ============================================================
def observables(q, P, G, n, r):
    count = n + max(r, 8)
    Gm, Hs = digit_sequence(P, G, q, count)
    degs = [pdeg(Hs[k]) for k in range(1, count + 1)]
    eps = [eps_lead(Hs[k], q) for k in range(1, count + 1)]
    sgn = [(1 if k % 2 == 0 else -1) for k in range(1, count + 1)]

    Sdeg = sum(sgn[k - 1] * degs[k - 1] for k in range(1, r + 1))
    Seps = sum(sgn[k - 1] * eps[k - 1] for k in range(1, r + 1))
    Tot = sum(degs[:r])
    Odd = sum(degs[k - 1] for k in range(1, r + 1) if k % 2 == 1)
    Even = sum(degs[k - 1] for k in range(1, r + 1) if k % 2 == 0)
    h1 = r // 2
    Half1deg = sum(sgn[k - 1] * degs[k - 1] for k in range(1, h1 + 1))
    Half1eps = sum(sgn[k - 1] * eps[k - 1] for k in range(1, h1 + 1))
    hn = n // 2
    HalfNdeg = sum(sgn[k - 1] * degs[k - 1] for k in range(1, hn + 1))
    HalfNeps = sum(sgn[k - 1] * eps[k - 1] for k in range(1, hn + 1))
    SdegN = sum(sgn[k - 1] * degs[k - 1] for k in range(1, n + 1))
    SepsN = sum(sgn[k - 1] * eps[k - 1] for k in range(1, n + 1))
    blocks = [sum(sgn[k - 1] * degs[k - 1]
                  for k in range(j * r + 1, (j + 1) * r + 1))
              for j in range(q - 1)]
    e0 = (n // 2 + 2) % n            # экспонента −G² в R_P^× (G ↔ 1)
    g0 = math.gcd(e0, n)
    sub = []
    for a in range(g0):
        sub.append((a,
                    sum(degs[k - 1] for k in range(1, r + 1) if k % g0 == a),
                    sum(sgn[k - 1] * degs[k - 1]
                        for k in range(1, r + 1) if k % g0 == a)))
    return dict(Sdeg=Sdeg, Seps=Seps, Tot=Tot, Odd=Odd, Even=Even,
                Half1deg=Half1deg, Half1eps=Half1eps,
                HalfNdeg=HalfNdeg, HalfNeps=HalfNeps,
                SdegN=SdegN, SepsN=SepsN, blocks=blocks, g0=g0, sub=sub,
                degs=degs, eps=eps)


def phase3():
    log("")
    log("=" * 78)
    log("ФАЗА 3. «Полупериодные» суммы, блоки F_q^×, подгруппа ⟨−G²⟩, Фурье")
    log("=" * 78)
    for (q, d) in CASES:
        n = q ** d - 1
        nfac = factorize(n)
        r = n // (q - 1)
        Ps = monic_irreducibles(q, d)
        npick = 2 if d == 4 else 3
        for P in Ps[:npick]:
            hL = class_number_hL(q, P)
            prims = first_primitive_residues(P, q, n, nfac, 2)
            obs_list = []
            for pres in prims:
                G = padd(pres, P, q)
                obs_list.append((G, observables(q, P, G, n, r)))
            G1, o1 = obs_list[0]
            log("--- q=%d d=%d P=%s hL=%d r=%d (r mod 2 = %d) n=%d ---"
                % (q, d, fmt_poly(P), hL, r, r % 2, n))
            for (G, o) in obs_list:
                log("  G=%s: Sdeg_r=%d Seps_r=%d | Tot=%d Odd=%d Even=%d | "
                    "Half(r//2=%d): Sdeg=%d Seps=%d | Half(n//2=%d): Sdeg=%d "
                    "Seps=%d | 2*Half1deg−Sdeg_r=%d | blocks=%s | g0=%d"
                    % (fmt_poly(G), o["Sdeg"], o["Seps"], o["Tot"], o["Odd"],
                       o["Even"], r // 2, o["Half1deg"], o["Half1eps"],
                       n // 2, o["HalfNdeg"], o["HalfNeps"],
                       2 * o["Half1deg"] - o["Sdeg"], o["blocks"], o["g0"]))
                log("    полный период n: Sdeg=%d Seps=%d | "
                    "2*Half1eps−Seps_r=%d"
                    % (o["SdegN"], o["SepsN"], 2 * o["Half1eps"] - o["Seps"]))
                if o["g0"] > 1:
                    log("    подгруппа ⟨−G²⟩ (k ≡ a mod %d): %s"
                        % (o["g0"], ", ".join("a=%d: Σdeg=%d, Σ(−1)^kdeg=%d"
                                              % t for t in o["sub"])))
            # сравнение полусумм для двух баз
            if len(obs_list) >= 2:
                o1, o2 = obs_list[0][1], obs_list[1][1]
                log("    [Δ между базами] Half1deg: %d vs %d | HalfNdeg: %d vs %d"
                    % (o1["Half1deg"], o2["Half1deg"],
                       o1["HalfNdeg"], o2["HalfNdeg"]))
    # Фурье-структура deg-последовательности по Z/r (примеры)
    log("")
    log("--- Фурье deg-последовательности по Z/r: |Σ_{k=0}^{r−1} d_{k+1}·ζ^{jk}| ---")
    for (q, d) in [(3, 2), (3, 3), (5, 2), (5, 3)]:
        n = q ** d - 1
        nfac = factorize(n)
        r = n // (q - 1)
        Ps = monic_irreducibles(q, d)
        P = Ps[0]
        prims = first_primitive_residues(P, q, n, nfac, 1)
        G = padd(prims[0], P, q)
        o = observables(q, P, G, n, r)
        degs = o["degs"][:r]
        vals = []
        for j in range(r):
            z = sum(degs[k] * cmath.exp(2j * cmath.pi * j * k / r)
                    for k in range(r))
            vals.append(z)
        interesting = [(j, vals[j]) for j in range(1, r)
                       if abs(vals[j]) > 1e-7]
        log("q=%d d=%d P=%s r=%d: |freq(j)|>0: %d из %d; j=0: %.3f; "
            "j=r/2: %.3f"
            % (q, d, fmt_poly(P), r, len(interesting), r - 1,
               abs(vals[0]), abs(vals[r // 2]) if r % 2 == 0 else float("nan")))
        for (j, v) in interesting[:6]:
            log("      j=%d: %s" % (j, ("%.3f%+.3fi" % (v.real, v.imag))
                                    if abs(v.imag) > 1e-7 else "%.3f" % v.real))
        if r % 2 == 0:
            log("      j=r/2=%d: %.3f (≈ −h_L?)" % (r // 2, vals[r // 2].real))


# ============================================================
# 8. ФАЗА 4: полиномиальные полусуммы и скан полусумм по всем базам
# ============================================================
def phase4():
    log("")
    log("=" * 78)
    log("ФАЗА 4. Полиномиальные суммы по окну r; скан полусумм по многим базам G")
    log("=" * 78)
    for (q, d) in CASES:
        n = q ** d - 1
        nfac = factorize(n)
        r = n // (q - 1)
        Ps = monic_irreducibles(q, d)
        P = Ps[0]
        hL = class_number_hL(q, P)
        prims_all = first_primitive_residues(P, q, n, nfac, 10 ** 9)
        G = padd(prims_all[0], P, q)
        _, Hs = digit_sequence(P, G, q, n + max(r, 8))
        Wsum = ()
        Walt = ()
        W2 = ()
        Weven = ()
        Wodd = ()
        for k in range(1, r + 1):
            Wsum = padd(Wsum, Hs[k], q)
            if k % 2 == 1:
                Walt = psub(Walt, Hs[k], q)
                Wodd = padd(Wodd, Hs[k], q)
            else:
                Walt = padd(Walt, Hs[k], q)
                Weven = padd(Weven, Hs[k], q)
            if k <= r // 2:
                if k % 2 == 1:
                    W2 = psub(W2, Hs[k], q)
                else:
                    W2 = padd(W2, Hs[k], q)

        def pdesc(f):
            if not f:
                return "0"
            return "%s (deg=%d)" % (fmt_poly(f), pdeg(f))

        log("--- q=%d d=%d P=%s hL=%d r=%d ---" % (q, d, fmt_poly(P), hL, r))
        log("  (a) Σ_{k≤r} H_k = %s" % pdesc(Wsum))
        log("      Σ_{k≤r} (−1)^k H_k = %s" % pdesc(Walt))
        log("      Σ_{k≤r/2} (−1)^k H_k = %s" % pdesc(W2))
        log("      Σ_{k≤r, k чётн.} H_k = %s | Σ_{k≤r, k нечётн.} H_k = %s"
            % (pdesc(Weven), pdesc(Wodd)))
        vals = []
        for pres in prims_all:
            Gx = padd(pres, P, q)
            o = observables(q, P, Gx, n, r)
            vals.append((o["Half1deg"], o["Half1eps"], o["Sdeg"], o["Seps"]))
        log("  (b) G-скан (%d первообразных баз, G=res+P):" % len(vals))
        log("      Half1deg (k≤r//2): множество %s"
            % sorted(set(v[0] for v in vals)))
        log("      Half1eps: множество %s" % sorted(set(v[1] for v in vals)))
        log("      Sdeg_r: множество %s (hL=%d)" % (sorted(set(v[2] for v in vals)), hL))
        log("      Seps_r: множество %s" % sorted(set(v[3] for v in vals)))
        mh = sum(v[0] for v in vals) / len(vals)
        me = sum(v[1] for v in vals) / len(vals)
        log("      средние по всем базам: Half1deg=%.3f (hL/2=%.1f), "
            "Half1eps=%.3f" % (mh, hL / 2.0, me))


# ============================================================
# 9. ФАЗА 5: вариант (iii) — база G~ = −G² (подгруппа ⟨−G²⟩)
# ============================================================
def phase5():
    log("")
    log("=" * 78)
    log("ФАЗА 5. Вариант (iii): база G~ = −G² (элемент подгруппы ⟨−G²⟩, "
        "не обязательно первообразный)")
    log("=" * 78)
    for (q, d) in CASES:
        n = q ** d - 1
        nfac = factorize(n)
        Ps = monic_irreducibles(q, d)
        P = Ps[0]
        hL = class_number_hL(q, P)
        g = first_primitive_residues(P, q, n, nfac, 1)[0]
        G2res = qmul(qmul(g, g, P, q), (q - 1,), P, q)     # −g² mod P
        Gt = padd(G2res, P, q)
        T = element_order(G2res, P, q, n, nfac)
        _, Hs = digit_sequence(P, Gt, q, T + 2)
        per_ok = all(Hs[k + T] == Hs[k] for k in range(1, 3))
        Sdeg = sum((1 if k % 2 == 0 else -1) * pdeg(Hs[k])
                   for k in range(1, T + 1))
        Ssum = sum(pdeg(Hs[k]) for k in range(1, T + 1))
        Seps = sum((1 if k % 2 == 0 else -1) * eps_lead(Hs[k], q)
                   for k in range(1, T + 1))
        extra = ""
        if T % (q - 1) == 0:
            T2 = T // (q - 1)
            Sdeg2 = sum((1 if k % 2 == 0 else -1) * pdeg(Hs[k])
                        for k in range(1, T2 + 1))
            Seps2 = sum((1 if k % 2 == 0 else -1) * eps_lead(Hs[k], q)
                        for k in range(1, T2 + 1))
            extra = " | T2=T/(q-1)=%d: Sdeg=%d Seps=%d" % (T2, Sdeg2, Seps2)
        log("q=%d d=%d P=%s hL=%d | T=ord(−G²)=%d (n/T=%d), период T: %s"
            % (q, d, fmt_poly(P), hL, T, n // T, per_ok))
        log("   окно T: Sdeg=%d Ssum=%d Seps=%d%s" % (Sdeg, Ssum, Seps, extra))


# ============================================================
# main
# ============================================================
def main():
    args = set(sys.argv[1:])
    log("fqt_dft3_pilot.py: python %s, время старта %.1f c"
        % (sys.version.split()[0], time.time() - T0))
    self_test()
    if "--no-p1" not in args:
        phase1()
    if "--no-p2" not in args:
        phase2()
    if "--no-p3" not in args:
        phase3()
    if "--no-p4" not in args:
        phase4()
    if "--no-p5" not in args:
        phase5()
    log("")
    log("ГОТОВО, время %.1f c" % (time.time() - T0))


if __name__ == "__main__":
    main()
