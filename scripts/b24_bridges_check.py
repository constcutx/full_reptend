#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
b24_bridges_check.py — независимая численная сверка мостов B_{χψ} = −h
b=24-пакета (к файлу ath/lean/b24_bridges.lean; arXiv:2606.04512, (13)/(14)).

Проверяет (точная арифметика целых; суммы — целые):
  1) B_{χψ₂₄⁺} = (1/(24p))·Σ_{k<24p} k·χ_p(k)·ψ₂₄⁺(k) = −h(−24p)  [главный мост файла]
     и факторизацию Кронекера χ_{−24p}(k) = χ_p(k)·ψ₂₄⁺(k) для всех k;
  2) B_{χψ₁₂⁺} = −h(−12p) и χ_{−12p}(k) = χ_p(k)·χ₁₂(k)  [цель goal_psi12_bridge]
     (для p ≡ 3 mod 4; h(−3p) = h(−12p));
  3) множители (10) mod 24: B_{χ·1} = (1−χ(2))(1−χ(3))·(−h(−p)),
     B_{χ·ψ̂₈} = (1+χ(3))·(−h(−2p))  [цели goal_principal_bridge / goal_psi8lift_bridge];
  4) витрины файла: p = 7, 11, 19 → B_{χψ₂₄⁺} = −4, −8, −8;
  5) специальное значение S6(p) = Σ_{k<24p} χ_{−24p}(k)·k (витрина K6p).

Запуск: python3 ath/research/b24_bridges_check.py        (из корня проекта)
"""

import sys

sys.path.insert(0, 'ath/research')
from b24_pipeline import number_of_classes, kronecker  # noqa: E402


def legp(p, k):
    r = k % p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1


def chi4(k):
    if k % 2 == 0:
        return 0
    return 1 if k % 4 == 1 else -1


def leg3(k):
    r = k % 3
    return 0 if r == 0 else (1 if r == 1 else -1)


def psi8m(k):
    """ψ₈⁻ = χ₈' = (−2/·)."""
    if k % 2 == 0:
        return 0
    return 1 if k % 8 in (1, 3) else -1


def chi8(k):
    """ψ₈⁺ = χ₈ = (2/·)."""
    if k % 2 == 0:
        return 0
    return 1 if k % 8 in (1, 7) else -1


def psi24plus(k):
    return leg3(k) * psi8m(k)


def chi12(k):
    return chi4(k) * leg3(k)


def Bsum(p, mod, psi):
    return sum(k * legp(p, k) * psi(k) for k in range(1, mod * p)) // (mod * p)


def main():
    print('b24_bridges_check — независимая сверка мостов B_{{χψ}} = −h (b = 24)')
    print('=' * 72)
    fails = 0
    tot = 0

    for p in (7, 11, 19, 43, 71, 139, 211, 331):
        h24 = number_of_classes(-24 * p)
        b24 = Bsum(p, 24, psi24plus)
        ok24 = (b24 == -h24)
        kron24 = all(kronecker(-24 * p, k) == legp(p, k) * psi24plus(k)
                     for k in range(1, 24 * p))
        h12 = number_of_classes(-12 * p)
        b12 = Bsum(p, 12, chi12)
        ok12 = (b12 == -h12)
        kron12 = all(kronecker(-12 * p, k) == legp(p, k) * chi12(k)
                     for k in range(1, 12 * p))
        x2, x3 = legp(p, 2), legp(p, 3)
        h1 = number_of_classes(-p)
        b0 = Bsum(p, 24, lambda k: 0 if k % 2 == 0 or k % 3 == 0 else 1)
        ok0 = (b0 == (1 - x2) * (1 - x3) * (-h1))
        h2 = number_of_classes(-8 * p)
        b8 = Bsum(p, 24, lambda k: 0 if k % 2 == 0 or k % 3 == 0 else chi8(k))
        ok8 = (b8 == (1 + x3) * (-h2))
        tot += 6
        fails += (not ok24) + (not kron24) + (not ok12) + (not kron12) + (not ok0) + (not ok8)
        print(f'p={p:4d}: B24={b24:6d} (=-h(-24p)={-h24:6d}) {ok24} | Kron24 {kron24} | '
              f'B12={b12:5d} (=-h(-12p)={-h12:5d}) {ok12} | Kron12 {kron12} | '
              f'B0={b0:5d} {ok0} | B8lift={b8:5d} {ok8}')

    print('-' * 72)
    shows = {7: -4, 11: -8, 19: -8}
    for p, val in shows.items():
        got = Bsum(p, 24, psi24plus)
        tot += 1
        fails += (got != val)
        print(f'витрина p={p:3d}: B_{{χψ₂₄⁺}} = {got:4d} (ожидание {val:4d}) {got == val}')

    p = 71
    S6 = sum(kronecker(-24 * p, k) * k for k in range(1, 24 * p))
    tot += 1
    fails += (S6 != -40896)
    print(f'S6(71) = Σ_{{k<1704}} χ_{{−1704}}(k)·k = {S6} (ядро Lean: −40896) {S6 == -40896}')

    print('-' * 72)
    print(f'итого проверок: {tot}, расхождений: {fails}')
    print('ВСЁ СОГЛАСОВАНО' if fails == 0 else 'ЕСТЬ РАСХОЖДЕНИЯ!')
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
