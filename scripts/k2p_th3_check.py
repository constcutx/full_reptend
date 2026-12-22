#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""K2P-TH3 — численная проверка δ-остатка Th.3 (Girstmair arXiv:2510.07873v4, b=8, p ≡ 7 mod 8).

Точная арифметика (Fraction), 0 зависимостей. Проверяет для простых p < 2000:

  A. Th.3 (статья): δ₀ = h₁ − h₂/4, δ₁ = δ₂ = h₂/4, δ₃ = −h₂/4
     (h₁ = h(−p), h₂ = h(−2p) = h(−8p)).
  B. Наши безусловные кирпичи: γ₂ = h₁ (P2, octal_quarter2), γ₄ = h₁ (P1, octal_quarter),
     δ₂ = δ₁ и δ₃ = −δ₁ (MOVE, octal_adv2).
  C. Редукция до ОДНОГО скаляра (gamma_bridge `th3_delta_goal_iff`):
     профиль Th.3 ⟺ δ₁ = h₂/4 ⟺ γ₁ = h₁ − h₂/4 ⟺ δ₀ = h₁ − h₂/4.
  D. K2p-форма числа классов: h₂ = −S2/(8p), S2 = Σ_{a<8p} a·χ_{−8p}(a)
     (безусловная 🏆 main_theorem_K2p; S2 считается независимо здесь).
  E. Интерфейс SUZ'95 (6) для b=8, k=1,3 (маршрут будущего снятия Берндт-входа):
     γ_{8,k} = −B_χ + (χ(8)/4)·[B_{χψ₀} + ψ(kp)·B_{χψ₈}],
     B_χ = −h₁, B_{χψ₀} = (1−χ(2))·B_χ, B_{χψ₈} = −h₂, ψ = χ₈ (чётный примитивный mod 8).
  F. Бонус-ветвь p ≡ 3 mod 8 (H8): δ₀ = −δ₁, δ₂ = 3h₁ − δ₀ (adv2); скаляр δ₀ = (6h₁−h₂)/4.

Вывод: ath/research/tables_out/k2p_th3_check_results.txt
Запуск: python3 ath/research/k2p_th3_check.py
"""
from fractions import Fraction
import io
import sys

OUT = []


def p_(*args):
    s = " ".join(str(a) for a in args)
    print(s)
    OUT.append(s)


# ------------------------------------------------------------------
# утилиты (совместимы с octal_delta_data.py / berndt_interval_check.py)
# ------------------------------------------------------------------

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


def gamma(p, b, k):
    N = k * p // b
    return sum(chi(p, r) for r in range(1, N + 1))


def delta(p, b, k):
    return gamma(p, b, k + 1) - gamma(p, b, k)


def ord_mod(b, p):
    x = b % p
    if x == 0:
        return 0
    o, y = 1, x
    while y != 1:
        y = (y * x) % p
        o += 1
    return o


def chi_neg8(a):
    """χ_{−8}(a) = (−8|a) для НЕЧЁТНЫХ a: +1 при a ≡ 1,3 (mod 8), −1 при 5,7.

    ВНИМАНИЕ (грабли): НЕ участвует в χ_{−8p}! См. chi_neg8p."""
    if a % 2 == 0:
        return 0
    return 1 if a % 8 in (1, 3) else -1


def chi_neg8p(p, a):
    """χ_{−8p}(a) = χ₈(a)·χ_p(a) (a взаимно просто с 8p; иначе 0).

    Конвенция сверена с Lean `K2pFinal.chi2pM = pull χ₈C ⊗ pull chiP`
    (`ZMod.χ₈` = +1 при a ≡ 1,7; −1 при 3,5 mod 8). НЕ «χ_{−8}·χ_p»:
    χ_{−8} = (−8|·) даёт другую функцию (для p=7: Σ a·χ_{−8}(a)χ_p(a) = 0
    против правильного S2 = −224)."""
    return chi(p, a) * psi8(a)


def psi8(a):
    """χ₈(a) = (2|a): +1 при a ≡ 1,7 (mod 8), −1 при 3,5, 0 при чётных."""
    if a % 2 == 0:
        return 0
    return 1 if a % 8 in (1, 7) else -1


def psi8_neg(a):
    """χ_{−8}(a) (для теста альтернативной конвенции ψ)."""
    return chi_neg8(a)


def Bchi(p):
    """B_χ = (1/p)·Σ_{j=1}^{p−1} j·χ_p(j)."""
    return Fraction(sum(j * chi(p, j) for j in range(1, p)), p)


def BchiPsi_fun(p, psi):
    """B_{χψ} = (1/(8p))·Σ_{j=1}^{8p−1} j·χ_p(j)·ψ(j) (ψ — функция mod 8)."""
    return Fraction(sum(j * chi(p, j) * psi(j) for j in range(1, 8 * p)), 8 * p)


def S2(p):
    """S2 = Σ_{a=1}^{8p−1} a·χ_{−8p}(a) (форма Дирихле для h(−2p))."""
    return sum(a * chi_neg8p(p, a) for a in range(1, 8 * p))


# ------------------------------------------------------------------
# прогон
# ------------------------------------------------------------------

def main():
    LIM = 2000
    primes7 = [p for p in range(3, LIM) if is_prime(p) and p % 8 == 7]
    primes3 = [p for p in range(3, LIM) if is_prime(p) and p % 8 == 3]

    p_("=" * 78)
    p_("K2P-TH3: численная проверка δ-остатка Th.3 (b=8, p ≡ 7 mod 8, p < %d)" % LIM)
    p_("=" * 78)
    p_("Простых p ≡ 7 (mod 8), p < %d: %d" % (LIM, len(primes7)))
    p_("Простых p ≡ 3 (mod 8), p < %d: %d" % (LIM, len(primes3)))
    p_("")

    # ---------------- A. Th.3 напрямую (+ подсчёт ветви ord) ----------------
    statA = [0, 0]
    ord_branch = [0, 0]          # [всего, из них ord_p(8)=(p−1)/2]
    ord_fail = []
    for p in primes7:
        h1, h2 = class_number(-p), class_number(-8 * p)
        d = [delta(p, 8, k) for k in range(4)]
        ok = (d[0] == Fraction(4 * h1 - h2, 4) and d[1] == Fraction(h2, 4)
              and d[2] == Fraction(h2, 4) and d[3] == Fraction(-h2, 4))
        statA[0] += ok
        statA[1] += 1
        o = ord_mod(8, p)
        ord_branch[0] += (o == (p - 1) // 2)
        ord_branch[1] += 1
        if o != (p - 1) // 2:
            ord_fail.append((p, o, (p - 1) // 2))
    p_("A. Th.3 формулы δ₀=h₁−h₂/4, δ₁=δ₂=h₂/4, δ₃=−h₂/4:")
    p_("   все p ≡ 7 (mod 8)                 : %d/%d" % (statA[0], statA[1]))
    p_("   точный домен Th.3 (ord_p(8)=(p−1)/2): %d/%d" % (ord_branch[0], ord_branch[1]))
    p_("   вне домена Th.3 (формула ВСЁ РАВНО верна — H8-расширение): %d простых"
       % len(ord_fail))
    if ord_fail:
        p_("     первые: " + "; ".join("p=%d (ord=%d, нужно %d)" % t for t in ord_fail[:5])
          + ("; …" if len(ord_fail) > 5 else ""))
    p_("")

    # ---------------- B. наши кирпичи ----------------
    statB = {"g2": [0, 0], "g4": [0, 0], "d21": [0, 0], "d31": [0, 0], "g1+g3=g2+g4": [0, 0]}
    for p in primes7:
        h1 = class_number(-p)
        g = [gamma(p, 8, k) for k in range(5)]
        d = [delta(p, 8, k) for k in range(4)]
        statB["g2"][0] += (g[2] == h1); statB["g2"][1] += 1
        statB["g4"][0] += (g[4] == h1); statB["g4"][1] += 1
        statB["d21"][0] += (d[2] == d[1]); statB["d21"][1] += 1
        statB["d31"][0] += (d[3] == -d[1]); statB["d31"][1] += 1
        statB["g1+g3=g2+g4"][0] += (g[1] + g[3] == g[2] + g[4]); statB["g1+g3=g2+g4"][1] += 1
    p_("B. Наши безусловные кирпичи (Lean):")
    p_("   γ₂ = h₁ (P2)          : %d/%d" % tuple(statB["g2"]))
    p_("   γ₄ = h₁ (P1)          : %d/%d" % tuple(statB["g4"]))
    p_("   δ₂ = δ₁ (MOVE)        : %d/%d" % tuple(statB["d21"]))
    p_("   δ₃ = −δ₁ (MOVE)       : %d/%d" % tuple(statB["d31"]))
    p_("   γ₁+γ₃ = γ₂+γ₄ (след.) : %d/%d" % tuple(statB["g1+g3=g2+g4"]))
    p_("")

    # ---------------- C. редукция до одного скаляра ----------------
    statC = {"scalar": [0, 0], "iff_g1": [0, 0], "iff_d0": [0, 0], "recon": [0, 0]}
    for p in primes7:
        h1, h2 = class_number(-p), class_number(-8 * p)
        g = [gamma(p, 8, k) for k in range(5)]
        d = [delta(p, 8, k) for k in range(4)]
        s = Fraction(h2, 4)
        # профиль (эквивалентен) ⟺ скаляр δ₁ = h₂/4
        statC["scalar"][0] += (d[1] == s); statC["scalar"][1] += 1
        # эквивалентные формы
        statC["iff_g1"][0] += ((d[1] == s) == (g[1] == h1 - s))
        statC["iff_g1"][1] += 1
        statC["iff_d0"][0] += ((d[1] == s) == (d[0] == h1 - s))
        statC["iff_d0"][1] += 1
        # реконструкция всего вектора из s и наших кирпичей
        statC["recon"][0] += (d == [h1 - s, s, s, -s])
        statC["recon"][1] += 1
    p_("C. Редукция Th.3 → ОДИН скаляр (gamma_bridge th3_delta_goal_iff):")
    p_("   скаляр δ₁ = h₂/4                     : %d/%d" % tuple(statC["scalar"]))
    p_("   (δ₁ = h₂/4) ⟺ (γ₁ = h₁ − h₂/4)       : %d/%d" % tuple(statC["iff_g1"]))
    p_("   (δ₁ = h₂/4) ⟺ (δ₀ = h₁ − h₂/4)       : %d/%d" % tuple(statC["iff_d0"]))
    p_("   реконструкция (δ₀,δ₁,δ₂,δ₃)=(h₁−s,s,s,−s): %d/%d" % tuple(statC["recon"]))
    p_("")

    # ---------------- D. K2p-форма h₂ = −S2/(8p) ----------------
    statD = [0, 0]
    s2_examples = []
    for p in primes7:
        h2 = class_number(-8 * p)
        S = S2(p)
        ok = (S == -h2 * 8 * p)
        statD[0] += ok; statD[1] += 1
        if p <= 31:
            s2_examples.append((p, S, h2))
    p_("D. K2p (🏆 main_theorem_K2p): h₂ = −S2/(8p):")
    p_("   совпало %d/%d (S2 считался независимо от чисел классов)" % tuple(statD))
    p_("   примеры (p, S2, h₂ = −S2/(8p)): " +
       "; ".join("(%d, %d, %d)" % t for t in s2_examples))
    p_("")

    # ---------------- E. SUZ'95 (6) интерфейс для b=8 ----------------
    # B_χ = −h₁; B_{χψ₀} = (1−χ(2))·B_χ; B_{χψ₈} = −h₂; ψ=χ₈ (конвенция проверяется)
    statE = {"Bchi": [0, 0], "B0": [0, 0], "B8": [0, 0],
             "g1_chi8": [0, 0], "g3_chi8": [0, 0], "g1_neg8": [0, 0]}
    for p in primes7:
        h1, h2 = class_number(-p), class_number(-8 * p)
        Bc = Bchi(p)
        B0 = BchiPsi_fun(p, lambda j: 1 if j % 2 == 1 else 0)
        B8 = BchiPsi_fun(p, psi8)
        ch2 = chi(p, 2)                    # = +1 (p ≡ 7 mod 8)
        statE["Bchi"][0] += (Bc == -h1); statE["Bchi"][1] += 1
        statE["B0"][0] += (B0 == (1 - ch2) * Bc); statE["B0"][1] += 1
        statE["B8"][0] += (B8 == -h2); statE["B8"][1] += 1
        # формула γ_{8,k} = −B_χ + (χ(8)/4)·[B_{χψ₀} + ψ(kp)·B_{χψ₈}]
        for k, key in ((1, "g1_chi8"), (3, "g3_chi8")):
            pred = -Bc + Fraction(ch2, 4) * (B0 + psi8(k * p) * B8)
            statE[key][0] += (pred == gamma(p, 8, k)); statE[key][1] += 1
        pred_neg = -Bc + Fraction(ch2, 4) * (B0 + psi8_neg(k * p) * B8)
        statE["g1_neg8"][0] += (pred_neg == gamma(p, 8, 1)); statE["g1_neg8"][1] += 1
    p_("E. Интерфейс SUZ'95 (6) / Берндт Th 7.1, b=8 (маршрут снятия входа):")
    p_("   B_χ = −h₁                    : %d/%d" % tuple(statE["Bchi"]))
    p_("   B_{χψ₀} = (1−χ(2))·B_χ      : %d/%d" % tuple(statE["B0"]))
    p_("   B_{χψ₈} = −h₂ (ψ=χ₈)        : %d/%d" % tuple(statE["B8"]))
    p_("   γ_{8,1} (χ₈-конвенция)      : %d/%d" % tuple(statE["g1_chi8"]))
    p_("   γ_{8,3} (χ₈-конвенция)      : %d/%d" % tuple(statE["g3_chi8"]))
    p_("   γ_{8,1} (χ_{−8}-конвенция)  : %d/%d  (контроль конвенции)"
       % tuple(statE["g1_neg8"]))
    p_("")

    # ---------------- F. бонус: H8-ветвь p ≡ 3 mod 8 ----------------
    statF = {"d0=-d1": [0, 0], "d2": [0, 0], "scalar": [0, 0], "B": [0, 0]}
    for p in primes3:
        if p == 3:          # исключение домена (H8 ложна при p=3; домен p ≥ 11)
            continue
        h1, h2 = class_number(-p), class_number(-8 * p)
        d = [delta(p, 8, k) for k in range(4)]
        statF["d0=-d1"][0] += (d[0] == -d[1]); statF["d0=-d1"][1] += 1
        statF["d2"][0] += (d[2] == 3 * h1 - d[0]); statF["d2"][1] += 1
        statF["scalar"][0] += (d[0] == Fraction(6 * h1 - h2, 4)); statF["scalar"][1] += 1
        # B-интерфейс, k=1: χ(2)=−1, B_{χψ₀} = −2h₁, ψ=χ₈, χ₈(p)=−1
        Bc = Bchi(p)
        B0 = BchiPsi_fun(p, lambda j: 1 if j % 2 == 1 else 0)
        B8 = BchiPsi_fun(p, psi8)
        ch2 = chi(p, 2)
        pred = -Bc + Fraction(ch2, 4) * (B0 + psi8(p) * B8)
        statF["B"][0] += (pred == gamma(p, 8, 1)); statF["B"][1] += 1
    p_("F. Бонус — ветвь H8 (p ≡ 3 mod 8, в статье отсутствует; домен p ≥ 11):")
    p_("   δ₀ = −δ₁                     : %d/%d" % tuple(statF["d0=-d1"]))
    p_("   δ₂ = 3h₁ − δ₀                : %d/%d" % tuple(statF["d2"]))
    p_("   скаляр δ₀ = (6h₁−h₂)/4       : %d/%d" % tuple(statF["scalar"]))
    p_("   γ_{8,1} через SUZ'95 (6)     : %d/%d" % tuple(statF["B"]))
    p_("")
    p_("ИТОГ: остаток Th.3 = 1 скаляр δ₁ = Σ_{(p/8,p/4]} χ = h(−2p)/4;")
    p_("      эквивалентно γ₁ = Σ_{(0,p/8]} χ = h(−p) − h(−2p)/4;")
    p_("      всё остальное закрыто нашими кирпичами (P1/P2/MOVE/gamma_bridge).")

    with io.open("ath/research/tables_out/k2p_th3_check_results.txt", "w",
                 encoding="utf-8") as f:
        f.write("\n".join(OUT) + "\n")
    print("\n[save] ath/research/tables_out/k2p_th3_check_results.txt")


if __name__ == "__main__":
    main()
