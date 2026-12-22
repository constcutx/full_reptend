#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DELTA-ADV2: численное расширение СЛЕДУЮЩИХ податливых δ-тождеств (после P1/P2).

Гипотезы (все p ≡ 3 mod 4 простые, точная арифметика):

  (M) «MOVE-лемма» (reindex r ↦ p−2r: чётные ↔ удвоение, нечётные ↔ отражение):
      S(a,c) := Σ_{ap/b < r ≤ cp/b} χ(r)  (b чётно, a<c<b, a,c чётны)
      S(a,c) = χ(2)·[ S(a/2,c/2) − S((b−c)/2,(b−a)/2) ].
  (B8) δ_{8,3} = −δ_{8,1}  (все p ≡ 3 mod 4);
       p≡3 mod 8: δ_{8,0} = −δ_{8,1} (= δ_{8,3}) и γ_{8,2}=0  [P2];
       p≡7 mod 8: δ_{8,2} = δ_{8,1} и γ_{8,2}=h(−p)          [P2].
  (B10-3) p≡3 mod 8: δ_{10,2} = −δ_{10,1} (⟺ γ_{10,3}=γ_{10,1});
                      δ_{10,4} = 2δ_{10,0} + δ_{10,1};
                      γ_{10,1} = ((1−χ(10))/2)·h(−p).
  (B10-7) p≡7 mod 8: δ_{10,1} + δ_{10,4} = 0;  δ_{10,1} − δ_{10,2} = 2δ_{10,3}.

Регрессии: P1, P2, H8, Lemma 2, MOVE на всех чётных парах b=8,10.

Запуск: python3 ath/research/octal_delta_advance2.py [P]
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from octal_delta_data import (is_prime, class_number, chi, gamma, delta,  # noqa: E402
                              lemma2_b10)

HERE = os.path.dirname(os.path.abspath(__file__))


def S(p, b, a, c):
    """Σ_{ap/b < r ≤ cp/b} χ_p(r)."""
    return gamma(p, b, c) - gamma(p, b, a)


def main(P=2000):
    ps = [p for p in range(7, P) if is_prime(p) and p % 4 == 3]
    cnt = {}
    tot = {}
    bad = []

    def chk(key, ok, info=None):
        tot[key] = tot.get(key, 0) + 1
        if ok:
            cnt[key] = cnt.get(key, 0) + 1
        else:
            bad.append((key, info if info is not None else '?'))

    for p in ps:
        h1 = class_number(-p)
        h5 = class_number(-5 * p)
        h8 = class_number(-8 * p)
        c2, c5, c10 = chi(p, 2), chi(p, 5), chi(p, 10)
        d8 = [delta(p, 8, k) for k in range(4)]
        d10 = [delta(p, 10, k) for k in range(5)]
        g8 = [gamma(p, 8, k) for k in range(5)]
        g10 = [gamma(p, 10, k) for k in range(6)]

        # --- (M) MOVE на всех чётных парах ---
        mv_ok = True
        for b in (8, 10):
            for a in range(0, b, 2):
                for c in range(a + 2, b, 2):
                    lhs = S(p, b, a, c)
                    rhs = c2 * (S(p, b, a // 2, c // 2) - S(p, b, (b - c) // 2, (b - a) // 2))
                    if lhs != rhs:
                        mv_ok = False
                        bad.append(('move', p, b, a, c, lhs, rhs))
        chk('move_all', mv_ok, p)

        # --- регрессии ---
        chk('P1', g10[5] == (2 - c2) * h1, (p, g10[5], h1))
        L2, _, _ = lemma2_b10(p)
        chk('Lemma2', [__import__('fractions').Fraction(x) for x in d10] == L2, p)
        if c2 == 1:
            exp8 = [4 * h1 - h8, h8, h8, -h8]
            chk('H8', all(4 * d8[k] == exp8[k] for k in range(4)), p)
        else:
            exp8 = [6 * h1 - h8, -6 * h1 + h8, 6 * h1 + h8, 6 * h1 - h8]
            chk('H8', all(4 * d8[k] == exp8[k] for k in range(4)), p)

        # --- (B8) b = 8 ---
        chk('d8_3=-d8_1', d8[3] == -d8[1], (p, d8))
        if p % 8 == 3:
            chk('g8_2=0', g8[2] == 0, (p, g8[2]))
            chk('d8_0=-d8_1', d8[0] == -d8[1], (p, d8))
            chk('d8_0=d8_3', d8[0] == d8[3], (p, d8))
            chk('d8_3=2d0+d1', d8[3] == 2 * d8[0] + d8[1], (p, d8))
        else:
            chk('g8_2=h1', g8[2] == h1, (p, g8[2], h1))
            chk('d8_2=d8_1', d8[2] == d8[1], (p, d8))
            chk('g8_2=g8_4', g8[2] == g8[4], (p, g8))

        # --- (B10) b = 10 ---
        if p % 8 == 3:
            chk('d10_2=-d10_1', d10[2] == -d10[1], (p, d10))
            chk('d10_4=2d0+d1', d10[4] == 2 * d10[0] + d10[1], (p, d10))
            chk('g10_3=g10_1', g10[3] == g10[1], (p, g10))
            chk('g10_1=(1-χ10)/2 h1', g10[1] == ((1 - c10) // 2) * h1, (p, g10[1], h1, c10))
        else:
            chk('d10_1+d10_4=0', d10[1] + d10[4] == 0, (p, d10))
            chk('d10_1-d10_2-2d10_3=0', d10[1] - d10[2] - 2 * d10[3] == 0, (p, d10))
            chk('g10_1=h1-h5/2', 2 * g10[1] == 2 * h1 - h5, (p, g10[1], h1, h5))

    out = [
        "DELTA-ADV2: расширение численных данных (точная арифметика)",
        f"p ≡ 3 (mod 4), 7 ≤ p < {P}: {len(ps)} простых "
        f"(3 mod 8: {sum(1 for p in ps if p % 8 == 3)}, 7 mod 8: {sum(1 for p in ps if p % 8 == 7)})",
    ]
    for key in tot:
        mark = "OK " if cnt.get(key, 0) == tot[key] else "!! "
        out.append(f"{mark}{key}: {cnt.get(key, 0)}/{tot[key]}")
    out.append(f"РАСХОЖДЕНИЙ (не считая счётчиков): {len(bad)}")
    if bad:
        out.append(f"первые: {bad[:10]}")
    txt = "\n".join(out)
    print(txt)
    dest = os.path.join(HERE, 'tables_out', 'octal_delta_advance2_results.txt')
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    with open(dest, 'w') as f:
        f.write(txt + "\n")
    print(f"[saved] {dest}")


if __name__ == '__main__':
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    main(P)
