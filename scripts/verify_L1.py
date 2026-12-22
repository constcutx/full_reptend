#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_L1.py — Численная проверка формулы Дирихле для специального значения

    L(1, χ_{−p}) = π · h(−p) / √p        (p ≡ 3 (mod 4), p ≥ 7)

для p ∈ {7, 11, 19, 23, 43, 67}.

Контекст (проект ath/): в ath/lean/analytic_special.lean доказывается
`specialValue_K11_of_factorization` / `specialValue_K23_three_of_factorization`:
L(1, χ_p) = π·classNumber(K_p)/√p при гипотезе факторизации ζ_K = ζ·L(χ_p)
(χ_p = (quadraticChar (ZMod p)) — символ Лежандра: χ(a) = (a/p) для единиц,
0 для a ≡ 0 (mod p)). Здесь тот же характер проверяется ЧИСЛЕННО.

Значения h(−p) взяты из ath/docs/witness_tables.md §7.5 (независимый пересчёт
приведёнными бинарными квадратичными формами; witness-файлы: p7/p19 (h=1),
witness_more (11/43/67: h=1), p23/hminus (23: h=3)).

Характер: χ(n) = (n mod p / p) — символ Лежандра, χ(n) = 0 при p | n.
Ряд L(1,χ) = Σ_{n≥1} χ(n)/n сходится условно (χ — нечётный примитивный
характер mod p, Σ_{a=1}^{p} χ(a) = 0).

Три НЕЗАВИСИМЫХ метода:

  A) Дигамма-формула (Гурвиц):  для примитивного χ mod p
        L(1,χ) = −(1/p) · Σ_{a=1}^{p−1} χ(a)·ψ(a/p),      ψ = digamma,
     (из L(s,χ) = p^{−s} Σ_a χ(a) ζ(s, a/p) и ζ(1,x) = −ψ(x)).
     mpmath.digamma, 60 значащих цифр.

  B) Частичные суммы по блокам периода (БЕЗ mpmath, только float64):
     группируем n = bp + a, a = 1..p−1, b = 0..K−1 (члены с p | n нулевые):
        S_K = Σ_{b=0}^{K−1} Σ_{a=1}^{p−1} χ(a)/(bp + a).
     Хвост: раскладывая 1/(bp+a) = Σ_{j≥0} (−1)^j a^j/(bp)^{j+1} и используя
     S_0 := Σ χ(a) = 0 (полный период), получаем для блока b
        g(b) = Σ_a χ(a)/(bp+a) = −S_1/(bp)² + O(S_2/(bp)³),
     S_j := Σ_{a=1}^{p−1} χ(a)·a^j,  |S_j| ≤ p^{j+1}/(j+1).
     Поэтому остаток  Σ_{b≥K} g(b) ≈ −(S_1/p²)·Σ_{b≥K} b^{−2}, а
     |остаток − поправка| ≤ (1/3)·Σ_{b≥K} b^{−3} + … ≈ 1/(6K²) + …
     (Σ_{b≥K} b^{−2} = 1/K + 1/(2K²) + 1/(6K³) + 1/(30K⁵) + … по Эйлеру–Маклорену).

  C) Классическая котангенс-формула Дирихле (БЕЗ mpmath): для нечётного χ,
     χ(p−a) = −χ(a) (p ≡ 3 (mod 4)), ψ(a/p) − ψ(1−a/p) = −π·ctg(πa/p), откуда
        L(1,χ) = (π/p) · Σ_{a=1}^{(p−1)/2} χ(a)·ctg(πa/p).

Сверка: |L(1,χ) − π·h/√p| должно быть ≪ 1e−4; ожидаем ~1e−9..1e−12.

Запуск:  python3 verify_L1.py   (mpmath не обязателен: методы B и C — stdlib)
"""
import math
import sys
import time

# h(-p) из witness_tables.md §7.5 (witness-файлы p7/p19: h=1; witness_more
# для 11/43/67: h=1; witness_p23/hminus для 23: h=3).
H_MINUS = {7: 1, 11: 1, 19: 1, 23: 3, 43: 1, 67: 1}
PRIMES = [7, 11, 19, 23, 43, 67]

try:
    import mpmath as _mp

    HAS_MP = True
    MP_VERSION = _mp.__version__
except Exception as _e:  # mpmath отсутствует — метод A пропускается
    HAS_MP = False
    MP_VERSION = "нет"
    _mp = None


def legendre_char(p):
    """χ(a) = (a/p) — символ Лежандра для a = 0..p−1 (χ(0) = 0).

    Считается через малую теорему Ферма: a^((p−1)/2) ≡ (a/p) (mod p).
    Для p ≡ 3 (mod 4) это ровно ±1 для всех a ≢ 0 (mod p).
    """
    chi = [0] * p
    for a in range(1, p):
        r = pow(a, (p - 1) // 2, p)
        chi[a] = 1 if r == 1 else -1
    # Самопроверки характера
    # (1) χ(a) = 1 ровно на квадратичных вычетах
    residues = {(x * x) % p for x in range(1, (p - 1) // 2 + 1)}
    assert {a for a in range(1, p) if chi[a] == 1} == residues, p
    # (2) полный период даёт ноль
    assert sum(chi[1:]) == 0, p
    # (3) χ(−1) = (−1/p) = −1  (p ≡ 3 mod 4) — χ нечётный
    assert chi[p - 1] == -1, p
    return chi


def method_digamma(p, chi, dps=60):
    """Метод A: L(1,χ) = −(1/p)·Σ_{a=1}^{p−1} χ(a)·ψ(a/p), ψ = mpmath.digamma.

    Считается с dps значащими цифрами, наружу отдаётся float (для сравнения
    с эталоном πh/√p в double достаточно; точность метода ~1e-15).
    """
    _mp.mp.dps = dps
    s = _mp.mpf(0)
    for a in range(1, p):
        s += chi[a] * _mp.digamma(_mp.mpf(a) / p)
    return float(-s / p)


def method_partial_blocks(p, chi, n_total=2_000_000):
    """Метод B: Σ по блокам периода b = 0..K−1 + аналитическая поправка хвоста.

    Возвращает (значение, K, |поправка|, оценка_остатка_после_поправки).
    """
    K = max(1, n_total // p)
    s = 0.0
    for b in range(K):
        base = b * p
        for a in range(1, p):
            s += chi[a] / (base + a)
    # S_1 = Σ χ(a)·a  (целое);  S_0 = 0 гарантирует, что ведущий член хвоста
    # блока ∼ 1/b², а не 1/b.
    S1 = sum(chi[a] * a for a in range(1, p))
    # Σ_{b≥K} b^{−2} по Эйлеру–Маклорену (остаток формулы ∼ 1/(30K⁵))
    ztail = 1.0 / K + 1.0 / (2.0 * K * K) + 1.0 / (6.0 * K ** 3) + 1.0 / (30.0 * K ** 5)
    corr = -(S1 / (p * p)) * ztail
    # Оценка остатка после поправки: (1/3)·Σ_{b≥K} b^{−3} ≈ 1/(6K²) (+ члены j≥3 пренебрежимы)
    tail_est = 1.0 / (6.0 * K * K)
    return s + corr, K, abs(corr), tail_est


def method_cotangent(p, chi):
    """Метод C: L(1,χ) = (π/p)·Σ_{a=1}^{(p−1)/2} χ(a)·ctg(πa/p) (только stdlib)."""
    s = 0.0
    half = (p - 1) // 2
    for a in range(1, half + 1):
        s += chi[a] / math.tan(math.pi * a / p)
    return math.pi / p * s


def target(p, h):
    """π·h/√p — эталон (формула Дирихле, которую проверяем)."""
    return math.pi * h / math.sqrt(p)


def fmt(x):
    return f"{x:.12f}"


def main():
    t_start = time.perf_counter()
    print("verify_L1.py — L(1, chi_{-p}) = pi*h(-p)/sqrt(p),  p = 7,11,19,23,43,67")
    print(f"python: {sys.version.split()[0]}, mpmath: {MP_VERSION}\n")

    header = ("p  h  эталон pi*h/sqrt(p)   A:digamma            "
              "B:блоки+хвост        C:котангенс")
    print(header)
    print("-" * len(header))

    all_ok = True
    rows = []
    for p in PRIMES:
        h = H_MINUS[p]
        chi = legendre_char(p)
        tgt = target(p, h)
        tA = tB = tC = float("nan")
        t0 = time.perf_counter()
        if HAS_MP:
            valA = method_digamma(p, chi)
            tA = time.perf_counter() - t0
        else:
            valA = float("nan")
        t0 = time.perf_counter()
        valB, K, corr_abs, tail_est = method_partial_blocks(p, chi)
        tB = time.perf_counter() - t0
        t0 = time.perf_counter()
        valC = method_cotangent(p, chi)
        tC = time.perf_counter() - t0

        lineA = fmt(valA) if HAS_MP else " " * 12 + "(mpmath нет)"
        dA = abs(valA - tgt) if HAS_MP else float("nan")
        dB = abs(valB - tgt)
        dC = abs(valC - tgt)
        # независимость: A vs B vs C
        dAB = abs(valA - valB) if HAS_MP else float("nan")
        dBC = abs(valB - valC)

        ok = (dB < 1e-4) and (dC < 1e-4) and ((dAB < 1e-6) if HAS_MP else True)
        all_ok = all_ok and ok

        print(f"{p:2d}  {h}  {tgt:18.10f}  {lineA}  {valB:17.10f}  {valC:17.10f}")
        rows.append((p, h, tgt, valA, valB, valC, dA, dB, dC, dAB, dBC, K, corr_abs, tail_est, ok))

    print("-" * len(header))
    print("\nРазности |L(1,chi) − pi*h/sqrt(p)| (порог 1e-4):")
    print(" p   |A−эталон|     |B−эталон|     |C−эталон|     |A−B| (независимость)")
    for (p, h, tgt, valA, valB, valC, dA, dB, dC, dAB, dBC, K, ca, te, ok) in rows:
        sA = f"{dA:.3e}" if HAS_MP else "     (нет)   "
        if HAS_MP:
            print(f"{p:2d}   {sA}   {dB:.3e}   {dC:.3e}   {dAB:.3e}")
        else:
            print(f"{p:2d}   {sA}   {dB:.3e}   {dC:.3e}")

    print("\nМетод B (частичные суммы): блоков K, |поправка хвоста|, оценка остатка:")
    for (p, h, tgt, valA, valB, valC, dA, dB, dC, dAB, dBC, K, ca, te, ok) in rows:
        print(f"  p={p:2d}: K={K:7d}, |corr|={ca:.3e}, остаток≲{te:.2e}  ->  "
              f"B: {valB:.12f}")

    print("\nНезависимость методов (|A−B|, |B−C|):")
    for (p, h, tgt, valA, valB, valC, dA, dB, dC, dAB, dBC, K, ca, te, ok) in rows:
        sAB = f"{dAB:.3e}" if HAS_MP else "     (нет)   "
        print(f"  p={p:2d}: |A−B| = {sAB}, |B−C| = {dBC:.3e}")

    # Обратная сверка: h_impl = L·sqrt(p)/pi  (должно быть близко к целому h)
    print("\nОбратная сверка h_impl = L(1,chi)*sqrt(p)/pi (метод B):")
    for (p, h, tgt, valA, valB, valC, dA, dB, dC, dAB, dBC, K, ca, te, ok) in rows:
        h_impl = valB * math.sqrt(p) / math.pi
        print(f"  p={p:2d}: h(-p)={h}, h_impl={h_impl:.9f}, |h_impl−h|={abs(h_impl-h):.2e}")

    t_total = time.perf_counter() - t_start
    verdict = "ПОДТВЕРЖДЕНО" if all_ok else "НЕ ПОДТВЕРЖДЕНО"
    n_viol = sum(0 if r[-1] else 1 for r in rows)
    print(f"\nИТОГ: {verdict}: max |L(1,chi) − pi*h/sqrt(p)| < 1e-4 для всех p "
          f"({n_viol} нарушений из {len(rows)})")
    print(f"Полное время: {t_total:.2f} c")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
