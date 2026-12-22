#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x_alt_mass.py — МАССОВАЯ ПРОВЕРКА общей теоремы X_{T/2} (вещественная форма).

ТЕОРЕМА (T ≡ 2 mod 4, ψ = ψ_{2k}(g) = ω_{2k}, тогда ψ(b) = −1 автоматически):
    X_{T/2} = ((b+1)/k)·Σ_{j=0}^{k−1} B₁,ψ^{1+2j}   (комплексная сумма вещественна)
Вещественная редукция:
    k чётно:  X_{T/2} = (2(b+1)/k)·Σ_{j=0}^{k/2−1} Re(B₁,ψ_{2k}^{1+2j})
    k нечётно: X_{T/2} = ((b+1)/k)·(2·Σ_{j=0}^{(k−3)/2} Re(B₁,ψ_{2k}^{1+2j}) − h(−p))
    (т.к. ψ^k = χ₂ — символ Лежандра при k нечётном, B₁,χ₂ = −h(−p) для p≡3 mod 4).
Плюс Миди-телескоп: T ≡ 0 mod 4 ⟹ X = 0.

Скан: базы 2..16, p < 10^4, все k ≤ 12 с T ≡ 2 mod 4.
"""
import math, cmath
import gmpy2

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

def prim_root(p):
    m = p - 1; facts = []; mm = m; d = 2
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

def legendre(a, p):
    return int(gmpy2.jacobi(int(a), int(p)))

def h_neg_p(p):
    s = sum(legendre(a, p)*a for a in range(1, p))
    return -s // p

def char_B(p, g, order, mult):
    S = [0]*order
    r = 1
    for e in range(p-1):
        S[e % order] += r
        r = r*g % p
    om = cmath.exp(2j*math.pi/order)
    return sum(S[m]*om**(mult*m) for m in range(order)) / p

def x_alt(b, p, T, n0=1):
    r = n0 % p
    s = 0
    for i in range(T):
        s += ((b*r)//p) * (1 if i % 2 == 0 else -1)
        r = (b*r) % p
    return s

def main():
    LIM = 10000
    stats = {"telescope": 0, "telescope_bad": 0, "formula": 0, "formula_bad": 0,
             "re_form": 0, "re_bad": 0}
    h_cache = {}
    for p in range(7, LIM):
        if not gmpy2.is_prime(p): continue
        g = prim_root(p)
        for b in range(2, 17):
            if b % p == 0: continue
            T = ord_p(b, p)
            if T is None: continue
            k = (p-1)//T
            if k > 12: continue
            if T % 2 != 0: continue
            X = x_alt(b, p, T)
            if T % 4 == 0:
                stats["telescope"] += 1
                if X != 0:
                    stats["telescope_bad"] += 1
                    print(f"  FAIL tele p={p} b={b} k={k}: X={X}")
            else:
                # ψ(b) = −1 (проверка), общая вещественная форма
                order = 2*k
                Bs = [char_B(p, g, order, (1+2*j) % order) for j in range(k)]
                tot = sum(Bs)
                pred = (b+1)*tot.real/k
                stats["formula"] += 1
                if abs(X - pred) > 1e-6:
                    stats["formula_bad"] += 1
                    if stats["formula_bad"] <= 10:
                        print(f"  FAIL form p={p} b={b} k={k}: X={X}, pred={pred:.6f}")
                # вещественная редукция
                if k % 2 == 0:
                    re_sum = sum(Bs[j].real for j in range(k//2))
                    pred2 = 2*(b+1)*re_sum/k
                else:
                    re_sum = sum(Bs[j].real for j in range((k-1)//2))
                    if p % 4 == 3:
                        h = h_cache.get(p)
                        if h is None:
                            h = h_neg_p(p)
                            h_cache[p] = h
                        pred2 = (b+1)*(2*re_sum - h)/k
                    else:
                        pred2 = (b+1)*(2*re_sum)/k
                stats["re_form"] += 1
                if abs(X - pred2) > 1e-6:
                    stats["re_bad"] += 1
                    if stats["re_bad"] <= 10:
                        print(f"  FAIL re p={p} b={b} k={k}: X={X}, pred2={pred2:.6f}")
    print("ИТОГИ (базы 2..16, p < 10000):")
    print(f"  Миди-телескоп (T≡0 mod 4 ⟹ X=0): {stats['telescope']-stats['telescope_bad']}/{stats['telescope']}")
    print(f"  Общая формула (T≡2 mod 4): {stats['formula']-stats['formula_bad']}/{stats['formula']}")
    print(f"  Вещественная редукция: {stats['re_form']-stats['re_bad']}/{stats['re_form']}")

if __name__ == "__main__":
    main()
