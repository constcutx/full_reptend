#!/usr/bin/env python3
"""berndt_bridge4_check.py — численная сверка кирпича BERNDT-LEAN-4.

Проверяет (точной целочисленной арифметикой) два класс-числовых моста:

    B_{χψ₈} = (1/(8p))·Σ_{k=1}^{8p−1} k·(k/p)·χ₈(k)  =  −h(−8p)   (p ≡ 3 mod 4),
    B_{χψ₅} = (1/(5p))·Σ_{k=1}^{5p−1} k·(k/p)·(k/5)  =  −h(−5p)   (p ≡ 3 mod 4),

где h(D) — число классов приведённых примитивных положительных бинарных
квадратичных форм дискриминанта D < 0 (для фундаментальных D = −8p, −5p
совпадает с числом классов мнимого квадратичного поля; в Lean-форме —
`K2pFinal.hMinus2P` = −S2/(8p), `K5pFinal.hMinus5P` = −S5/(5p)).

Запуск:  python3 berndt_bridge4_check.py
Вывод:   таблица витрин p = 3, 7, 19, 31, 67 + тотальная проверка p < 500.
Сверка с Lean: ath/lean/berndt_pilot4.lean (§4, витрины BchiPsi8_*, BchiPsi5_*).
"""
from math import gcd
from sympy import isprime


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def chi8(k: int) -> int:
    """χ₈(k) = (2/k) для нечётных k, 0 для чётных."""
    k %= 8
    if k % 2 == 0:
        return 0
    return 1 if k in (1, 7) else -1


def h_forms(D: int) -> int:
    """Число приведённых примитивных положительных форм дискриминанта D < 0."""
    assert D < 0
    cnt = 0
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if c < a or abs(b) > a:
                continue
            if gcd(gcd(a, abs(b)), c) != 1:
                continue
            if (a == c or abs(b) == a) and b < 0:
                continue
            cnt += 1
        a += 1
    return cnt


def B8(p: int) -> int:
    return sum(k * legendre(k, p) * chi8(k) for k in range(1, 8 * p)) // (8 * p)


def B5(p: int) -> int:
    return sum(k * legendre(k, p) * legendre(k, 5) for k in range(1, 5 * p)) // (5 * p)


def main() -> None:
    print("=== BERNDT-LEAN-4: мосты B_{chi psi8} = -h(-2p), B_{chi psi5} = -h(-5p) ===")
    print()
    print("ВИТРИНЫ (совпадают с безусловными Lean-теоремами berndt_pilot4.lean §4):")
    print(f"{'p':>4} {'B8(p)':>7} {'h(-8p)':>7} {'B5(p)':>7} {'h(-5p)':>7}")
    for p in (3, 7, 19, 31, 67):
        assert isprime(p) and p % 4 == 3
        h8, h5 = h_forms(-8 * p), h_forms(-5 * p)
        b8, b5 = B8(p), B5(p)
        assert b8 == -h8 and b5 == -h5, (p, b8, h8, b5, h5)
        print(f"{p:>4} {b8:>7} {h8:>7} {b5:>7} {h5:>7}")
    print()
    nprimes = 0
    bad = []
    for p in range(3, 500):
        if not isprime(p) or p % 4 != 3:
            continue
        nprimes += 1
        h8, h5 = h_forms(-8 * p), h_forms(-5 * p)
        if B8(p) != -h8 or B5(p) != -h5:
            bad.append(p)
    print(f"Тотальная проверка: простых p ≡ 3 (mod 4), p < 500: {nprimes}; "
          f"расхождений: {len(bad)} {bad}")
    if not bad:
        print("ОК: оба моста выполняются точно (класс-числовая часть h — перебор форм).")


if __name__ == "__main__":
    main()
