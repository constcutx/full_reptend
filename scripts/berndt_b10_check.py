#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""berndt_b10_check.py — независимая численная сверка кирпича BERNDT-10.

Проверяет для новых простых p = 43, 47, 59, 71 (p ≡ 3 mod 4, p ≥ 7):
  1) числа классов h(−p), h(−8p) = h(−2p), h(−5p)  (перебор приведённых форм);
  2) целочисленные суммы Дирихле, фигурирующие в Lean-выкладках:
        S1(p) = Σ_{a<p} (a/p)·a               (h(−p)  = −S1/p)
        S2(p) = Σ_{a<8p} χ₈(a)·(a/p)·a        (h(−8p) = −S2/(8p))
        S5(p) = Σ_{a<5p} (a/5)·(a/p)·a        (h(−5p) = −S5/(5p))
  3) значения характеров χ_p(2), χ_p(5), χ_p(8), χ_p(10) (символ Лежандра);
  4) значения γ_{b,k}(p) прямым суммированием Σ_{r=1..kp/b} χ_p(r);
  5) B-числа обеих баз:
        B_χ = −h1,  B_{χψ₀^(5)} = (1−χ(5))B_χ,  B_{χψ₅} = −h5,
        B_{χψ₀^(8)} = (1−χ(2))B_χ,             B_{χψ₈} = −h2,
        B_{χψ₀^(10)} = (1−χ(2))(1−χ(5))B_χ,    B_{χψ₅^(10)} = (1+χ(2))·B_{χψ₅};
  6) E-блок (B1) SUZ'95 Eq.(6) в шести точках:
        γ_{b,k} = −B_χ + (χ(b)/φ(b))·Σ_{ψ∈X_b⁺} ψ̄(kp)·B_{χψ},  (b,k)=1
     (b = 5: k = 1,2; b = 8: k = 1,3; b = 10: k = 1,3; φ = 4);
  7) порядки ord_p(10) и ord_p(8) (для честной пометки ветвей Th.1/Th.2/Th.3).

Числа классов — перебором приведённых положительных определённых бинарных
квадратичных форм (a,b,c), b²−4ac = D, |b| ≤ a ≤ c, b ≥ 0 при a = c или a = |b|.
"""
import sys
from math import isqrt

# ---------------------------------------------------------------- классы
def h_neg(D: int) -> int:
    """h(D) для отрицательного D через перебор приведённых форм."""
    assert D < 0
    cnt = 0
    amax = isqrt(-D // 3) + 1
    for a in range(1, amax + 1):
        for b in range(-a + 1, a + 1):
            num = b * b - D
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if (a == c or a == abs(b)) and b < 0:
                continue
            cnt += 1
    return cnt

def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def gamma(p: int, b: int, k: int) -> int:
    """γ_{b,k} = Σ_{r=1..⌊kp/b⌋} χ_p(r) (как в GiriFreq.gamma)."""
    return sum(legendre(r, p) for r in range(1, k * p // b + 1))

def chi8(n: int) -> int:
    """χ₈(n) — характер Кронекера mod 8 в точке n."""
    n %= 8
    return 1 if n in (1, 7) else (-1 if n in (3, 5) else 0)

def chi5lift10(n: int) -> int:
    """ψ₅^(10)(n): лифт ψ₅ на ZMod 10 (0 на неединицах)."""
    n %= 10
    if n % 2 == 0:
        return 0
    return legendre(n, 5)

def order(a: int, p: int) -> int:
    x = 1
    for k in range(1, p + 1):
        x = x * a % p
        if x == 1:
            return k
    raise AssertionError("не найден порядок")

def check_p(p: int) -> list[str]:
    out = []
    h1 = h_neg(-p)
    h2 = h_neg(-8 * p)
    h5 = h_neg(-5 * p)
    # целочисленные суммы Дирихле (сверка констант Lean `decide`)
    S1 = sum(a * legendre(a, p) for a in range(p))
    S2 = sum(chi8(a) * legendre(a, p) * a for a in range(8 * p))
    S5 = sum(legendre(a, 5) * legendre(a, p) * a for a in range(5 * p))
    assert S1 == -p * h1, (p, S1, h1)
    assert S2 == -8 * p * h2, (p, S2, h2)
    assert S5 == -5 * p * h5, (p, S5, h5)
    c2, c5 = legendre(2, p), legendre(5, p)
    c8, c10 = c2, c2 * c5
    # B-числа
    Bchi = -h1
    B0_5 = (1 - c5) * Bchi
    B_5 = -h5
    B0_8 = (1 - c2) * Bchi
    B_8 = -h2
    B0_10 = (1 - c2) * (1 - c5) * Bchi
    B_5_10 = (1 + c2) * B_5     # (1 − χ(2)·ψ₅(2)), ψ₅(2) = −1
    out.append(f"p = {p}: h1 = h(−{p}) = {h1}, h2 = h(−{8*p}) = {h2}, "
               f"h5 = h(−{5*p}) = {h5}")
    out.append(f"  S1 = {S1} (=−{p}·{h1}), S2 = {S2} (=−{8*p}·{h2}), "
               f"S5 = {S5} (=−{5*p}·{h5})")
    out.append(f"  ord_p(10) = {order(10, p)} (p−1 = {p-1}), ord_p(8) = {order(8, p)}, "
               f"p % 8 = {p % 8}")
    out.append(f"  χ(2) = {c2}, χ(5) = {c5}, χ(8) = {c8}, χ(10) = {c10}")
    out.append(f"  B_χ = {Bchi}, B0^(5) = {B0_5}, B_ψ5 = {B_5}, "
               f"B0^(8) = {B0_8}, B_ψ8 = {B_8}, "
               f"B0^(10) = {B0_10}, B_ψ5^(10) = {B_5_10}")
    # E-блок по шести точкам
    checks = [
        (5, 1, 4, [(1, B0_5), (legendre(1 * p % 5, 5), B_5)]),
        (5, 2, 4, [(1, B0_5), (legendre(2 * p % 5, 5), B_5)]),
        (8, 1, 4, [(1, B0_8), (chi8(1 * p), B_8)]),
        (8, 3, 4, [(1, B0_8), (chi8(3 * p), B_8)]),
        (10, 1, 4, [(1, B0_10), (chi5lift10(1 * p), B_5_10)]),
        (10, 3, 4, [(1, B0_10), (chi5lift10(3 * p), B_5_10)]),
    ]
    for (b, k, phi, terms) in checks:
        lhs = gamma(p, b, k)
        rhs = -Bchi + (legendre(b, p) * sum(psibar * Bnum for psibar, Bnum in terms)) // phi
        ok = (lhs == rhs)
        parts = " + ".join(f"{psibar}·({Bnum})" for psibar, Bnum in terms)
        out.append(f"  ({b},{k}): γ = {lhs}, RHS = {rhs}  [{'OK' if ok else 'MISMATCH!'}]"
                   f"   сумма: {parts}")
        if not ok:
            out.append("  !!! РАСХОЖДЕНИЕ E-БЛОКА !!!")
    # δ-векторы (для сверки витрин)
    d10 = [gamma(p, 10, k + 1) - gamma(p, 10, k) for k in range(5)]
    d8 = [gamma(p, 8, k + 1) - gamma(p, 8, k) for k in range(4)]
    out.append(f"  δ₁₀ = {d10}, δ₈ = {d8}")
    return out

def main() -> int:
    bad = 0
    allout = []
    # контроль на известных значениях (ср. отчёты кирпичей 2–9)
    for D, hv in ((-56, 4), (-35, 2), (-95, 8), (-152, 6), (-248, 8), (-335, 18),
                  (-115, 2), (-55, 4)):
        assert h_neg(D) == hv, f"контроль h({D}) = {h_neg(D)} != {hv}"
    for p in (43, 47, 59, 71):
        lines = check_p(p)
        allout += lines
        for ln in lines:
            if "MISMATCH" in ln or "РАСХОЖ" in ln:
                bad += 1
    print("\n".join(allout))
    print(f"\nИТОГ: проверок E-блока = 24, расхождений = {bad}")
    print("Сверка констант Lean: S1/S2/S5 совпали с −p·h1, −8p·h2, −5p·h5 "
          "(assert'ы выше).")
    return 1 if bad else 0

if __name__ == "__main__":
    sys.exit(main())
