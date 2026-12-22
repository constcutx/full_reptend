#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
freq_pilot_compute.py — данные для FREQ-PILOT (ath/lean/freq_pilot.lean).

Пилотная формализация частот цифр 1/p в базе b (K. Girstmair,
arXiv:2606.04512, формулы (7)–(10); разбор — freq_7_10_recon.md).

Считает и печатает (для витрин p = 7, 11, 13 (+ p = 17) и баз b = 10 и
полупериодных баз (7,2), (11,3), (13,4), (17,2)):

  * m = ord_p(b) — длина периода, признак полупериода m = (p−1)/2;
  * слово цифр (c_1..c_m) — длинное деление: c_j = ⌊b·r_{j−1}/p⌋,
    r_j = b·r_{j−1} mod p, r_0 = 1;
  * частоты тремя способами:
      freq_pos   — по позициям: #{j : c_j = k};
      freq_int   — по остаткам (формула (2) статьи): #{j : r_j ∈ I_k},
                   I_k = {r : k·p < b·r < (k+1)·p}, j = 0..m−1;
      ncount     — #(Q ∩ I_k) (для полупериодного случая = freq, статья §2);
  * квартальные окна: qtr_pos — первые ⌊m/4⌋ позиций; qtr_res —
    остатки r ≤ p/4; печатаются частоты цифр в этих окнах;
  * контрольные суммы Σ_k freq = m и совпадения freq_pos = freq_int,
    freq_pos = ncount (в полупериодных случаях).

Запуск:  python3 freq_pilot_compute.py
"""
import sys
from math import gcd


def mult_order(b, p):
    x, o = b % p, 1
    while x != 1:
        x = x * b % p
        o += 1
    return o


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def long_division(p, b, m):
    """(r_0..r_{m−1}, c_1..c_m): r_0 = 1, r_j = b·r_{j−1} mod p, c_j = ⌊b·r_{j−1}/p⌋."""
    rs, cs = [], []
    r = 1 % p
    for _ in range(m):
        rs.append(r)
        cs.append((b * r) // p)
        r = (b * r) % p
    assert r == 1, (p, b, m)  # период замкнулся
    return rs, cs


def in_interval(p, b, k, r):
    return k * p < b * r < (k + 1) * p


def analyse(p, b):
    m = mult_order(b, p)
    rs, cs = long_division(p, b, m)
    half = (m == (p - 1) // 2)

    freq_pos = [cs.count(k) for k in range(b)]
    freq_int = [sum(1 for r in rs if in_interval(p, b, k, r)) for k in range(b)]
    ncount = [sum(1 for r in range(1, p)
                   if in_interval(p, b, k, r) and legendre(r, p) == 1)
              for k in range(b)]

    nq_pos = m // 4
    qtr_pos = [cs[:nq_pos].count(k) for k in range(b)]
    nq_res = sum(1 for r in rs if 4 * r <= p)
    qtr_res = [sum(1 for r in rs if 4 * r <= p and in_interval(p, b, k, r))
               for k in range(b)]

    ok_sum = (sum(freq_pos) == m)
    ok_int = (freq_pos == freq_int)
    ok_nc = (not half) or (freq_pos == ncount)
    return dict(p=p, b=b, m=m, half=half, word=cs, rs=rs,
                freq_pos=freq_pos, freq_int=freq_int, ncount=ncount,
                nq_pos=nq_pos, qtr_pos=qtr_pos, nq_res=nq_res, qtr_res=qtr_res,
                ok_sum=ok_sum, ok_int=ok_int, ok_nc=ok_nc)


def show(d):
    p, b = d["p"], d["b"]
    print("=" * 78)
    print("p = %d, b = %d: m = ord_p(b) = %d; полупериод (m = (p−1)/2): %s"
          % (p, b, d["m"], d["half"]))
    print("  слово цифр c_1..c_m : %s" % "".join(map(str, d["word"])))
    print("  остатки r_0..r_{m−1}: %s" % d["rs"])
    print("  freq_pos  (по позициям) : %s  Σ = %d %s"
          % (d["freq_pos"], sum(d["freq_pos"]), "OK" if d["ok_sum"] else "FAIL"))
    print("  freq_int  (по I_k)      : %s  %s"
          % (d["freq_int"], "OK" if d["ok_int"] else "FAIL"))
    print("  ncount    (#(Q∩I_k))    : %s  %s"
          % (d["ncount"], "OK" if d["ok_nc"] else "FAIL"))
    print("  квартал по позициям j<%d: %s" % (d["nq_pos"], d["qtr_pos"]))
    print("  квартал по остаткам 4r≤p (размер %d): %s" % (d["nq_res"], d["qtr_res"]))


def main():
    cases = [(7, 10), (11, 10), (13, 10), (7, 2), (11, 3), (13, 4), (17, 2)]
    allok = True
    for (p, b) in cases:
        d = analyse(p, b)
        show(d)
        allok &= d["ok_sum"] and d["ok_int"] and d["ok_nc"]
    print("=" * 78)
    print("ИТОГ:", "все контроли OK" if allok else "ЕСТЬ РАСХОЖДЕНИЯ")
    print()
    print("Для Lean-витрин (posFreq p b N k, N = m):")
    for (p, b) in cases:
        d = analyse(p, b)
        vals = ", ".join("k=%d:%d" % (k, v) for k, v in enumerate(d["freq_pos"]) if v)
        print("  posFreq %2d %2d %2d : %s" % (p, b, d["m"], vals))
    print()
    print("Полупериодные пары: posFreq p b m k = ncount p b k (для всех k):")
    for (p, b) in [(7, 2), (11, 3), (13, 4), (17, 2)]:
        d = analyse(p, b)
        print("  (%d,%d): %s" % (p, b, d["ncount"]))


if __name__ == "__main__":
    sys.exit(main())
