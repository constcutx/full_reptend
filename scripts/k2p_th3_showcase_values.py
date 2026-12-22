#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""K2P-TH3-LEAN: независимый пересчёт витрин p = 7, 23, 31 для ath/lean/k2p_th3.lean.

Считает (точная арифметика, 0 зависимостей):
  * h1 = h(-p)      — перебором приведённых форм (как в k2p_th3_check.py);
  * h2 = h(-2p) = h(-8p) — двумя способами: (a) число классов, (b) -S2/(8p),
    S2 = sum_{1<=a<8p} a * chi8(a) * chi_p(a)  (без a=8p, ср. K2pFinal.Ssum),
    chi8 = символ Кронекера (a/8): +1 при a ≡ 1,7 (mod 8), -1 при a ≡ 3,5 (mod 8);
  * delta_k = sum_{kp/8 < r <= (k+1)p/8} chi_p(r)  (k = 0..3);
  * gamma_1 = sum_{1<=r<=p/8} chi_p(r);
  * проверка форм остатка: delta_1 = h2/4  <=>  gamma_1 = h1 - h2/4  <=>  delta_0 = h1 - h2/4.

Вывод: ath/research/tables_out/k2p_th3_showcase_values.txt
Запуск: python3 ath/research/k2p_th3_showcase_values.py
"""
from fractions import Fraction

OUT = []


def p_(*args):
    s = " ".join(str(a) for a in args)
    print(s)
    OUT.append(s)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True


def class_number(D):
    """h(D), D<0, D ≡ 0,1 (mod 4): число приведённых положительных форм."""
    assert D < 0 and D % 4 in (0, 1), D
    cnt = 0
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            cnt += 1
        a += 1
    return cnt


def chi(p, r):
    r %= p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1


def chi8(a):
    """Символ Кронекера (a/8) — характер mod 8: +1 (a≡1,7), -1 (a≡3,5), 0 (чёт)."""
    r = a % 8
    if r == 1 or r == 7:
        return 1
    if r == 3 or r == 5:
        return -1
    return 0


def delta(p, k):
    """delta_{8,k} = сум_{kp/8 < r <= (k+1)p/8} chi_p(r), p ≡ 3 (mod 4)."""
    lo = k * p // 8
    hi = (k + 1) * p // 8
    return sum(chi(p, r) for r in range(lo + 1, hi + 1))


def gamma1(p):
    """gamma_{8,1} = сум_{1 <= r <= p/8} chi_p(r)."""
    return sum(chi(p, r) for r in range(1, p // 8 + 1))


def S2(p):
    """S2 = sum_{a=1}^{8p-1} a * chi8(a) * chi_p(a)  (ядро K2p)."""
    return sum(a * chi8(a) * chi(p, a) for a in range(1, 8 * p))


SHOW = (7, 23, 31)

p_("=" * 78)
p_("K2P-TH3-LEAN: витрины p = 7, 23, 31 (независимый пересчёт)")
p_("=" * 78)

for p in SHOW:
    assert is_prime(p) and p % 8 == 7, p
    h1 = class_number(-p)
    h2 = class_number(-8 * p)          # дискриминант поля Q(√-2p); h(-2p) = h(-8p)
    s2 = S2(p)
    h2_s = Fraction(-s2, 8 * p)        # -S2/(8p)
    d = [delta(p, k) for k in range(4)]  # (d0, d1, d2, d3)
    g1 = gamma1(p)
    h2f = Fraction(h2)
    ok_scale = Fraction(d[1]) == h2f / 4
    ok_g1 = Fraction(g1) == h1 - h2f / 4
    ok_d0 = Fraction(d[0]) == h1 - h2f / 4
    p_(f"p = {p}:  h1 = {h1},  h2 = {h2} (= {h2_s} = -S2/(8p), S2 = {s2})")
    p_(f"   delta = ({d[0]}, {d[1]}, {d[2]}, {d[3]})    gamma1 = {g1}")
    p_(f"   Th.3: delta0={h1}-{h2}/4={Fraction(h1) - h2f / 4},  "
       f"delta1=delta2={h2f / 4},  delta3={-h2f / 4}")
    p_(f"   MOVE: delta2=delta1? {d[2] == d[1]};   delta3=-delta1? {d[3] == -d[1]}")
    p_(f"   скаляр: delta1=h2/4? {ok_scale};  gamma1=h1-h2/4? {ok_g1};  "
       f"delta0=h1-h2/4? {ok_d0}")
    assert h2_s == h2 and ok_scale and ok_g1 and ok_d0 and d[2] == d[1] and d[3] == -d[1]
    p_("")

p_("ИТОГ: все три витрины сошлись; значения переносятся в k2p_th3.lean.")

with open("ath/research/tables_out/k2p_th3_showcase_values.txt", "w",
          encoding="utf-8") as f:
    f.write("\n".join(OUT) + "\n")
print("saved: ath/research/tables_out/k2p_th3_showcase_values.txt")
