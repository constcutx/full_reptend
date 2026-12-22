#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_unified.py — УНИФИЦИРОВАННАЯ ФОРМУЛА для знакопеременной суммы цифр периода.

ГИПОТЕЗА (решает открытый вопрос 14f из number_theory.md):
  Пусть p — простое, b — база, T = ord_p(b), X_{T/2} = Σ_{i=0}^{T−1} d_i·(−1)^i
  (d_i — цифры периода 1/p, d_0 — первая цифра).

  (a) FULL: b = g^a, a нечётно (b — квадратичный невычет). Тогда (−1)^i = (r_i/p)
      и X_{T/2} = (b − (b/p))·B₁,χ, где B₁,χ = (1/p)Σ χ(a)a = −h(−p) для p≡3 mod 4.
      Итого: X = −(b+1)·h(−p).  [известно: Girstmair (5) / Dirichlet]

  (b) HALF: b = g^a, a ≡ 2 (mod 4) (b — квадрат, но НЕ биквадрат). Тогда
      T = (p−1)/2 ≡ 2 (mod 4) возможно, и (−1)^i = ψ(r_i) для биквадратичного
      характера ψ (ψ(g) = i). НОВАЯ ФОРМУЛА:
          X_{T/2} = (b − ψ(b))·Re(B₁,ψ) = (b+1)·Re(B₁,ψ),
      т.к. ψ(b) = i^a = −1.  Для b=10: X = 11·Re(B₁,ψ) — объясняет наблюдения 14f
      (X/11 = −1,−1,+1,−3,−3,+1,−5,+5,+5 — значения Re(B₁,ψ)!). НОВИЗНА.

  (c) Дополнительно: |B₁,ψ|² = Re² + Im² = h(−4p) для p ≡ 5 mod 8 (ψ нечётна);
      Re(B₁,ψ) ∈ Z (нечётное?); Im(B₁,ψ) ∈ Z или иррационально — выяснить.

  (d) k=4, p≡5 mod 8 (T нечётно): val_j = T − 2S_j/9, классы g^{2j}⟨b⟩, j=0,1.
      Вывод из Girstmair-структуры: val_0 − val_1 = −2·Re(B₁,ψ), Σval = 0
      ⟹ val_0 = −Re(B₁,ψ);  S_0 − S_1 = 9·Re(B₁,ψ). ПРОВЕРИТЬ численно.

Проверки: все простые p < 1000; базы b = 10 (+ несколько общих баз).
"""
import sys

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d*d <= n:
        if n % d == 0: return False
        d += 2
    return True

def legendre_sym(a, p):
    r = pow(a % p, (p-1)//2, p)
    return 0 if r == 0 else (1 if r == 1 else -1)

def prim_root(p):
    m = p - 1
    facts = []
    mm = m
    d = 2
    while d*d <= mm:
        if mm % d == 0:
            facts.append(d)
            while mm % d == 0: mm //= d
        d += 1
    if mm > 1: facts.append(mm)
    for g in range(2, p):
        if all(pow(g, (p-1)//q, p) != 1 for q in facts):
            return g
    return None

def h_neg_p(p):
    """p ≡ 3 mod 4: h(Q(√−p)) = −(1/p)Σ (a/p)·a  (Дирихле)."""
    s = sum(legendre_sym(a, p)*a for a in range(1, p))
    return -s // p

def h_neg_4p(p):
    """p ≡ 1 mod 4: h(Q(√−p)), D = −4p фундаментален; χ_D(a) = (−1)^((a−1)/2)·(a/p)."""
    s = 0
    for a in range(1, 4*p):
        if a % 2 == 0: continue
        sgn = 1 if ((a-1)//2) % 2 == 0 else -1
        s += sgn * legendre_sym(a, p) * a
    return -s // (4*p)

def ord_p(b, p):
    if b % p == 0:
        return None
    r = b % p
    t = 1
    while r != 1:
        r = r * b % p
        t += 1
    return t

def digits(b, p, T, n0=1):
    r = n0 % p
    out = []
    for _ in range(T):
        out.append((b*r)//p)
        r = (b*r) % p
    return out

def char_data(p, g):
    """log_g, и B₁,ψ для ψ(g^e) = i^e: re, im; ψ(x) = i^{log%4}."""
    logg = [0]*p
    r = 1
    for e in range(p-1):
        logg[r] = e
        r = r*g % p
    re = im = 0
    for a in range(1, p):
        m = logg[a] % 4
        if m == 0: re += a
        elif m == 1: im += a
        elif m == 2: re -= a
        else: im -= a
    return logg, re/p, im/p

def x_alt(ds):
    return sum(d*(-1)**i for i, d in enumerate(ds))

def report_full(p_list, b):
    bad = tot = 0
    for p in p_list:
        T = ord_p(b, p)
        if T != p-1 or p % 4 != 3: continue
        X = x_alt(digits(b, p, T))
        h = h_neg_p(p)
        tot += 1
        if X != -(b+1)*h:
            bad += 1
            print(f"    FAIL b={b} p={p}: X={X} vs −(b+1)h={-(b+1)*h}")
    print(f"  [full p≡3 mod4, b={b}] X = −(b+1)h(−p): {tot-bad}/{tot} OK")

def report_full_p1mod4(p_list, b):
    bad = tot = 0
    for p in p_list:
        T = ord_p(b, p)
        if T != p-1 or p % 4 != 1: continue
        X = x_alt(digits(b, p, T))
        tot += 1
        if X != 0:
            bad += 1
            print(f"    FAIL b={b} p={p}: X={X} != 0")
    print(f"  [full p≡1 mod4, b={b}] X = 0 (Миди): {tot-bad}/{tot} OK")

def main():
    LIM = 1000
    primes = [p for p in range(5, LIM) if is_prime(p)]
    b = 10
    print("=== 1. FULL case, base 10 ===")
    report_full(primes, b)
    report_full_p1mod4(primes, b)

    print("\n=== 2. HALF case, base 10, p ≡ 5 mod 8: X = (b+1)·Re(B₁,ψ) — НОВАЯ ФОРМУЛА ===")
    bad = tot = 0
    psi_bad = 0
    re_int_bad = 0
    norm_eq = norm_ne = 0
    re_parity = {"odd": 0, "even": 0, "nonint": 0}
    rows = []
    for p in primes:
        if p % 8 != 5: continue
        T = ord_p(b, p)
        if T != (p-1)//2: continue   # half
        g = prim_root(p)
        logg, re, im = char_data(p, g)
        # ψ(b) = i^{log_g b mod 4}; ожидаем ≡ 2 mod 4 (= −1)
        if logg[b % p] % 4 != 2:
            psi_bad += 1
            print(f"    ψ(b)≠−1: p={p}, log={logg[b % p]}")
        X = x_alt(digits(b, p, T))
        tot += 1
        if X != (b+1)*re:
            bad += 1
            print(f"    FAIL p={p}: X={X}, (b+1)Re(B)={11*re:.6f}")
        # Re(B) целое?
        if abs(re - round(re)) > 1e-9:
            re_int_bad += 1
            re_parity["nonint"] += 1
        else:
            re_parity["odd" if round(re) % 2 else "even"] += 1
        # |B|² vs h(−4p)
        h4 = h_neg_4p(p)
        nb = re*re + im*im
        if abs(nb - h4) < 1e-9:
            norm_eq += 1
        else:
            norm_ne += 1
            print(f"    |B|²≠h(−4p): p={p}: |B|²={nb:.6f}, h(−4p)={h4}")
        rows.append((p, X, re, im, nb, h4))
    print(f"  X = (b+1)Re(B₁,ψ): {tot-bad}/{tot} OK; ψ(b)=−1: {tot-psi_bad}/{tot}; "
          f"Re∈Z: {tot-re_int_bad}/{tot} (чётность: {re_parity}); |B|²=h(−4p): {norm_eq}/{norm_eq+norm_ne}")
    print("\n  Таблица (p, X, Re, Im, |B|², h(−4p)):")
    for r in rows:
        print(f"    p={r[0]:4d}  X={r[1]:5d}  Re={r[2]:+.4f}  Im={r[3]:+.4f}  |B|²={r[4]:.4f}  h(−4p)={r[5]}")

    print("\n=== 3. k=4, base 10, p ≡ 5 mod 8: val и Re(B₁,ψ) ===")
    bad_v = tot_v = 0
    for p in primes:
        if p % 8 != 5: continue
        T = ord_p(b, p)
        if T != (p-1)//4: continue
        g = prim_root(p)
        logg, re, im = char_data(p, g)
        S0 = sum(digits(b, p, T, 1))
        n1 = (g*g) % p
        S1 = sum(digits(b, p, T, n1))
        v0 = T - 2*S0/9
        v1 = T - 2*S1/9
        tot_v += 1
        ok = (abs(v0 + v1) < 1e-9) and (abs(v0 + re) < 1e-9) and (abs(S0 - S1 - 9*re) < 1e-9)
        if not ok:
            bad_v += 1
            print(f"    FAIL p={p}: val=({v0},{v1}), Re(B)={re}, S0−S1={S0-S1} vs 9Re={9*re}")
        else:
            print(f"    p={p:4d} T={T:3d} S=({S0},{S1}) val=({v0:+.1f},{v1:+.1f}) Re(B)={re:+.4f} "
                  f"|B|²={re*re+im*im:.4f} h(−4p)={h_neg_4p(p)}  OK")
    print(f"  [k=4] val_0=−val_1=−Re(B₁,ψ), S₀−S₁=9Re: {tot_v-bad_v}/{tot_v} OK")

    print("\n=== 4. Общие базы (b=2,3,7,13): full и half ===")
    for bb in (2, 3, 7, 13):
        # full p≡3 mod4
        bad_f = tot_f = 0
        for p in primes:
            T = ord_p(bb, p)
            if T != p-1 or p % 4 != 3: continue
            X = x_alt(digits(bb, p, T))
            h = h_neg_p(p)
            tot_f += 1
            if X != -(bb+1)*h: bad_f += 1
        # half: b = g^a, a ≡ 2 mod 4 (T ≡ 2 mod 4); биквадратичный характер существует ТОЛЬКО при p ≡ 1 mod 4
        bad_h = tot_h = 0
        for p in primes:
            if p % 4 != 1: continue
            T = ord_p(bb, p)
            if T != (p-1)//2: continue
            g = prim_root(p)
            logg, re, im = char_data(p, g)
            a = logg[bb % p]
            if a % 4 != 2: continue
            X = x_alt(digits(bb, p, T))
            tot_h += 1
            if X != (bb+1)*re: bad_h += 1
        print(f"  b={bb}: full X=−(b+1)h: {tot_f-bad_f}/{tot_f} OK;  half X=(b+1)Re(B₁,ψ): {tot_h-bad_h}/{tot_h} OK")

if __name__ == "__main__":
    main()
