#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DELTA-TRY: численное расширение податливых δ/γ-тождеств (точная арифметика).

Проверки (все p ≡ 3 mod 4, 7 ≤ p < 2000):
  * P1: γ_{p/2} = (2 − χ(2))·h(−p)            [полупериодная классика Дирихле]
  * γ_{10,5} = γ_{8,4} = γ_{p/2}               [обе сетки дают полуинтервал]
  * P2: γ_{8,2} = 0 (p≡3 mod 8) / h(−p) (p≡7 mod 8)  [четверть-сумма]
  * регрессия: H8-формула (общий b=8 аналог Lemma 2) и Lemma 2 (b=10).

Запуск: python3 ath/research/octal_delta_advance.py
Результат: stdout + ath/research/tables_out/octal_delta_advance_results.txt
"""
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from octal_delta_data import (is_prime, class_number, chi, gamma, delta,    # noqa: E402
                              lemma2_b10)

HERE = os.path.dirname(os.path.abspath(__file__))


def main(P=2000):
    ps = [p for p in range(7, P) if is_prime(p) and p % 4 == 3]
    cnt = dict(ghalf=0, g105=0, g84=0, g82_0=0, g82_h1=0, tot3=0, tot7=0,
               h8=0, lemma2=0)
    bad = []
    for p in ps:
        h1 = class_number(-p)
        c2 = chi(p, 2)
        gp2 = gamma(p, 2, 1)
        # P1
        if gp2 == (2 - c2) * h1:
            cnt['ghalf'] += 1
        else:
            bad.append(('P1', p, gp2, (2 - c2) * h1))
        # reindex
        if gamma(p, 10, 5) == gp2 and gamma(p, 8, 4) == gp2:
            cnt['g105'] += 1
            cnt['g84'] += 1
        else:
            bad.append(('reindex', p))
        # P2
        g82 = gamma(p, 8, 2)
        if p % 8 == 3:
            cnt['tot3'] += 1
            if g82 == 0:
                cnt['g82_0'] += 1
            else:
                bad.append(('P2_3mod8', p, g82))
        else:
            cnt['tot7'] += 1
            if g82 == h1:
                cnt['g82_h1'] += 1
            else:
                bad.append(('P2_7mod8', p, g82, h1))
        # регрессия H8 / Lemma 2
        h5 = class_number(-5 * p)
        h8 = class_number(-8 * p)
        d8 = [delta(p, 8, k) for k in range(4)]
        if c2 == 1:
            exp8 = [Fraction(4 * h1 - h8, 4), Fraction(h8, 4), Fraction(h8, 4),
                    Fraction(-h8, 4)]
        else:
            exp8 = [Fraction(6 * h1 - h8, 4), Fraction(-6 * h1 + h8, 4),
                    Fraction(6 * h1 + h8, 4), Fraction(6 * h1 - h8, 4)]
        if [Fraction(x) for x in d8] == exp8:
            cnt['h8'] += 1
        else:
            bad.append(('H8', p))
        L2, _, _ = lemma2_b10(p)
        if [Fraction(x) for x in [delta(p, 10, k) for k in range(5)]] == L2:
            cnt['lemma2'] += 1
        else:
            bad.append(('L2', p))

    out = [
        "DELTA-TRY: расширение численных данных (точная арифметика, без эвристик)",
        f"p ≡ 3 (mod 4), 7 ≤ p < {P}: {len(ps)} простых",
        f"P1  γ_{{p/2}} = (2 − χ(2))·h(−p):                     {cnt['ghalf']}/{len(ps)}",
        f"γ_{{10,5}} = γ_{{8,4}} = γ_{{p/2}} (переиндексация):      {cnt['g105']}, {cnt['g84']}/{len(ps)}",
        f"P2  γ_{{8,2}} = 0 (p≡3 mod 8):                        {cnt['g82_0']}/{cnt['tot3']}",
        f"P2  γ_{{8,2}} = h(−p) (p≡7 mod 8):                    {cnt['g82_h1']}/{cnt['tot7']}",
        f"регрессия: H8-формула (b=8, все p≡3 mod 4):          {cnt['h8']}/{len(ps)}",
        f"регрессия: Lemma 2 (b=10, Th 8.1 Берндта):           {cnt['lemma2']}/{len(ps)}",
        f"РАСХОЖДЕНИЙ: {len(bad)}",
    ]
    if bad:
        out.append(f"контрпримеры (первые): {bad[:20]}")
    txt = "\n".join(out)
    print(txt)
    dest = os.path.join(HERE, 'tables_out', 'octal_delta_advance_results.txt')
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    with open(dest, 'w') as f:
        f.write(txt + "\n")
    print(f"[saved] {dest}")


if __name__ == '__main__':
    main()
