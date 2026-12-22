#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nests_poisson.py — п.4: m-МНОЖЕСТВА ГНЁЗД ПОДЧИНЯЮТСЯ ПУАССОНУ.
Модель: для full p (база 10), T = p−1, q = 1+mT простое ⟹ ord_q(10) | T;
P(ord = T ровно) = φ(T)/(q−1) = φ(T)/(mT) (эвристика равномерного индекса).
⟹ интенсивность λ(p, M) = Σ_{m=1}^{M} φ(T)/(mT·ln(1+mT))
(локальные множители малых простых опущены — проверяем грубую модель).
Проверка: (1) Σ c(p) vs Σ λ(p); (2) распределение c(p) по λ-бинам ~ Пуассон.
"""
import gmpy2

M_LIM = 20000

def ord_p(b, p):
    if b % p == 0: return None
    r = b % p; t = 1
    while r != 1:
        r = r*b % p; t += 1
    return t

def factor(n):
    f = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: f.append(n)
    return f

def phi(n):
    r = n
    for q in factor(n):
        r = r//q*(q-1)
    return r

def expected_lambda(p, M=M_LIM):
    """λ(p) = Σ_{m=2}^{M} 1/(m·ln(1+mT)) — локальные множители СОКРАЩАЮТСЯ:
    P(q=1+mT prime) ≈ (T/φ(T))/ln(q) (q взаимно просто с ℓ|T автоматически),
    P(ord=T | prime) = φ(T)/(q−1) ⟹ произведение не зависит от φ(T).
    m=1 исключён (Q = p — сам p, не компаньон)."""
    import math
    T = p - 1
    lam = 0.0
    for m in range(2, M+1):
        lam += 1.0/(m*math.log(1+m*T))
    return lam

def count_companions(p, M=M_LIM):
    T = p - 1
    qdivs = factor(T)
    cnt = 0
    for m in range(2, M+1):
        Q = 1 + m*T
        if not gmpy2.is_prime(Q):
            continue
        if pow(10, T, Q) != 1:
            continue
        if all(pow(10, T//q, Q) != 1 for q in qdivs):
            cnt += 1
    return cnt

def main():
    print(f"п.4: m-множества гнёзд vs Пуассон-модель λ = Σ 1/(m·ln(1+mT)), m ≤ {M_LIM}")
    print(f"{'p':>5} {'T':>6} {'φ/T':>6} {'λ(модель)':>10} {'c(факт)':>8} {'m-множество (если c≤3)'}")
    data = []
    for p in range(7, 2000):
        if not gmpy2.is_prime(p):
            continue
        T = ord_p(10, p)
        if T != p-1:
            continue
        lam = expected_lambda(p)
        cnt = count_companions(p)
        data.append((p, T, lam, cnt))
    n = len(data)
    sum_lam = sum(d[2] for d in data)
    sum_cnt = sum(d[3] for d in data)
    print(f"\nВсего full p < 2000: {n}")
    print(f"Σλ (модель) = {sum_lam:.2f};  Σc (факт) = {sum_cnt} — отношение {sum_cnt/sum_lam:.3f}")
    # распределение факта vs Пуассон(λ) по бинам
    import math
    bins = [(0, 0.35), (0.35, 0.7), (0.7, 1.2), (1.2, 2.0), (2.0, 10)]
    print("\nРаспределение c по λ-бинам (факт vs Пуассон-предсказание):")
    for lo, hi in bins:
        grp = [d for d in data if lo <= d[2] < hi]
        if not grp:
            continue
        mean_lam = sum(d[2] for d in grp)/len(grp)
        c_avg = sum(d[3] for d in grp)/len(grp)
        p0_poisson = math.exp(-mean_lam)
        p0_fact = sum(1 for d in grp if d[3] == 0)/len(grp)
        print(f"  λ ∈ [{lo},{hi}): n={len(grp)}, mean λ={mean_lam:.2f}, mean c={c_avg:.2f}, "
              f"P(c=0): факт {p0_fact:.2f} vs Пуассон {p0_poisson:.2f}")
    # примеры строк
    print("\nПримеры (первые 20 по возрастанию p):")
    for p, T, lam, cnt in data[:20]:
        ms = []
        if cnt <= 3:
            for m in range(1, M_LIM+1):
                Q = 1+m*T
                if gmpy2.is_prime(Q) and pow(10, T, Q) == 1 and \
                   all(pow(10, T//q, Q) != 1 for q in factor(T)):
                    ms.append(m)
        print(f"{p:>5} {T:>6} {phi(T)/T:>6.2f} {lam:>10.2f} {cnt:>8}   {ms if ms else '(пусто)'}")

if __name__ == "__main__":
    main()
