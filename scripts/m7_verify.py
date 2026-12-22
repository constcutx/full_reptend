# -*- coding: utf-8 -*-
"""
Независимая верификация const-D: {111, 481, 777, 11817, 13837, 13947, 41841}.
Полный перебор ВСЕХ единиц (без орбитных сокращений) + проверка теоретического
утверждения: f(w) ≡ 0 mod q1 (q1=239, ord_q1(10)=7) ⟹ w — 7-значный repdigit.
"""
import math

TARGETS = [111, 481, 777, 11817, 13837, 13947, 41841]


def factorize(n):
    res = []
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            res.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        res.append(m)
    return res


def ord_mod(n, b=10):
    phi = n
    for p in factorize(n):
        phi -= phi // p
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def rev_num(n, T, b=10):
    r = 0
    for _ in range(T):
        r = r * b + (n % b)
        n //= b
    return r


def check(D):
    T = ord_mod(D)
    R = 10 ** T - 1
    s = R // D
    pdiv = factorize(D)
    pairs = {}   # (m, mp) -> 'triv'/'cross'
    cs = {}
    for m in range(1, D):
        if math.gcd(m, D) != 1:
            continue
        p = m * s
        rv = rev_num(p, T)
        if rv % s != 0:
            continue
        mp = rv // s
        if mp <= 0 or mp >= D or math.gcd(mp, D) != 1:
            continue
        # тривиальность: mp в орбите m?
        triv = False
        x = m
        for _ in range(T):
            if x == mp:
                triv = True
                break
            x = (x * 10) % D
        pairs[(m, mp)] = 'triv' if triv else 'cross'
        if not triv:
            c = (m * mp) % D
            cs.setdefault(c, []).append((m, mp))
    cross = {k: v for k, v in pairs.items() if v == 'cross'}
    print(f"D={D}: T={T} s={s} fac={factorize(D)} #units-in-M={len(pairs)} "
          f"cross={len(cross)} c-values={sorted(cs)}")
    for c, lst in sorted(cs.items()):
        print(f"   c={c}: {lst[:8]}")
    return cs


print("=== 1. Верификация const-D полным перебором ===")
for D in TARGETS:
    cs = check(D)

print()
print("=== 2. Тест: f(w) % 239 == 0 ⟹ w repdigit (T=7) ===")
bad = []
for w in range(1, 10 ** 7):
    rv = rev_num(w, 7)
    if rv % 239 == 0:
        d0 = w % 10
        if not all((w // (10 ** k)) % 10 == d0 for k in range(7)):
            bad.append(w)
            if len(bad) > 5:
                break
print("non-repdigit w with f(w)≡0 mod 239:", bad[:6],
      "— count truncated" if bad else "NONE (гипотеза верна для всех w<10^7)")

print()
print("=== 3. Проверка 13947/41841: какие m дают пары ===")
for D in (13947, 41841):
    T = ord_mod(D)
    R = 10 ** T - 1
    s = R // D
    hits = []
    for m in range(1, D):
        if math.gcd(m, D) != 1:
            continue
        p = m * s
        rv = rev_num(p, T)
        if rv % s == 0:
            mp = rv // s
            if mp < D and math.gcd(mp, D) == 1:
                hits.append((m, mp, p, rv))
    print(f"D={D} T={T} s={s}: {len(hits)} пар; первые:")
    for h in hits[:10]:
        print("   ", h)
