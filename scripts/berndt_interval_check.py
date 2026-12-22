#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DELTA-BERNDT: численные проверки интервальных сумм Лежандра по Берндту.

Проверяем (точная арифметика, целые/дроби; 0 зависимостей):
  * Lemma 2 Гирстмайра = специализация Th 8.1 Берндта 1976 (b=10): δ_k через h(-p), h(-5p)
    для ВСЕХ p ≡ 3 (mod 4);
  * Th.1 (ord_p(10)=(p−1)/2) и Th.2 (ord_p(10)=p−1) — обе ветви p mod 8;
  * b=8: Th.3 (p≡7 mod 8) и общая H8-формула (обе ветви) через h(-p), h(-2p);
  * выбранный конкретный δ через Берндта: δ_{10,1} = 3h(-p)/2 − h(-5p)/4
    в ветви Th.1, p ≡ 3 (mod 8);
  * перепроверка «податливых» входов: γ_{10,1}=0, γ_{8,2}=0/h1, γ_{b,b/2}=(2−χ(2))h1;
  * диагностика B-интерфейса SUZ'95 (6): γ_{b,k} = −B_χ + (χ(b)/φ(b))Σ_ψ ψ̄(−kp)B_{χψ}.

Вывод: ath/research/tables_out/berndt_interval_check_results.txt
Запуск: python3 ath/research/berndt_interval_check.py
"""
from fractions import Fraction

# ------------------------------------------------------------------
# утилиты (совместимы с octal_delta_data.py)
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


# ------------------------------------------------------------------
# формулы статьи (специализации Берндта)
# ------------------------------------------------------------------

def lemma2_b10(p):
    """Lemma 2 = спец. Th 8.1 (b=10): δ_k через h(-p), h(-5p), все p≡3 mod 4."""
    h1, h5 = class_number(-p), class_number(-5 * p)
    c2, c5, c10 = chi(p, 2), chi(p, 5), chi(p, 10)
    return [
        Fraction((3 + c2 + c5 - c10) * h1 - (1 + c2) * h5, 4),
        Fraction((2 - c2) * (1 - c5) * h1 + c2 * h5, 4),
        Fraction((2 - c2) * (c5 - 1) * h1 + (2 + c2) * h5, 4),
        Fraction((2 - c2) * (1 - c5) * h1 - c2 * h5, 4),
        Fraction((3 - 4 * c2 + c5) * h1 - h5, 4),
    ]


def h8_b8(p):
    """H8 (наша общая форма Th 7.1, численно 618/618 до 1e4): δ_k^{(8)} через h(-p), h(-8p)."""
    h1, h2 = class_number(-p), class_number(-8 * p)
    if chi(p, 2) == 1:   # p ≡ 7 mod 8
        return [Fraction(4 * h1 - h2, 4), Fraction(h2, 4), Fraction(h2, 4), Fraction(-h2, 4)]
    # p ≡ 3 mod 8
    return [Fraction(6 * h1 - h2, 4), Fraction(-6 * h1 + h2, 4),
            Fraction(6 * h1 + h2, 4), Fraction(6 * h1 - h2, 4)]


# ------------------------------------------------------------------
# B-интерфейс SUZ'95 (6) — диагностика
# ------------------------------------------------------------------

def chars_mod_10():
    """X_10 = {psi0, psi5sq (even, quadratic), psi5i, psi5i_bar (odd)}."""
    def unit(n):
        return n % 10 in (1, 3, 7, 9)
    def psi0(n):
        return 1 if unit(n) else 0
    def psi5sq(n):   # (n|5), чётный
        if not unit(n):
            return 0
        return {1: 1, 3: -1, 7: -1, 9: 1}[(n % 10)]
    def psi5i(n):    # psi(3)=i : нечётный
        if not unit(n):
            return 0
        return {1: 1, 3: 1j, 7: -1j, 9: -1}[n % 10]
    return [("psi0", psi0, True), ("psi5sq", psi5sq, True),
            ("psi5i", psi5i, False), ("psi5ibar", lambda n: psi5i(n).conjugate(), False)]


def Bval(p, b, psi):
    """B_{chi psi} = (1/(bp)) * sum_{j=1}^{bp-1} j * chi_p(j) * psi(j)  (комплексно)."""
    s = 0
    for j in range(1, b * p):
        c = chi(p, j)
        if c:
            s += j * c * psi(j)
    return s / (b * p)


def chars_mod_5():
    """X_5 = {psi0, psi5sq}; оба чётные; psi5sq(n) = (n|5)."""
    def unit(n):
        return n % 5 != 0
    def psi0(n):
        return 1 if unit(n) else 0
    def psi5sq(n):
        if not unit(n):
            return 0
        return {1: 1, 2: -1, 3: -1, 4: 1}[n % 5]
    return [("psi0", psi0, True), ("psi5sq", psi5sq, True)]


def Bval_b(p, b, psi):
    """B_{chi psi} для базы b (комплексно; точное целое/рациональное, если значения рациональны)."""
    s = 0
    for j in range(1, b * p):
        c = chi(p, j)
        if c:
            s += j * c * psi(j)
    return s / (b * p)


def g_formula(p, b, chars, k):
    """Правая часть (8): -B_chi + (chi(b)/phi(b)) * Sum_{psi in X_b^+} conj(psi)(k p) B_{chi psi}."""
    Bchi = Fraction(-class_number(-p), 1)
    phi = {5: 4, 10: 4}[b]
    S = 0
    for nm, f, ev in chars:
        if ev:
            S += f(k * p).conjugate() * Bval_b(p, b, f)
    return -Bchi + (chi(p, b) / phi) * S


def chars_mod_8():
    """X_8^+ = {psi0, psi8}; psi8(n) = 1 при n≡±1, −1 при n≡±3 (mod 8)."""
    def psi0(n):
        return 1 if n % 2 else 0
    def psi8(n):
        if n % 2 == 0:
            return 0
        return {1: 1, 3: -1, 5: -1, 7: 1}[n % 8]
    return [("psi0", psi0, True), ("psi8", psi8, True)]


def diagnostic_b8(p_list):
    """b=8: B[psi8] = −h(−8p) (класс-числовой мост); (8) для k=1,3 (взаимно просты с 8)."""
    lines = []
    lines.append("## Диагностика B-интерфейса для b=8")
    chars8 = chars_mod_8()
    for p in p_list:
        g8 = [gamma(p, 8, k) for k in range(5)]
        B0 = Bval_b(p, 8, chars8[0][1])
        B8 = Bval_b(p, 8, chars8[1][1])
        h1, h2 = class_number(-p), class_number(-8 * p)
        phi = 4
        pred = {}
        for k in (1, 3):
            S = chars8[0][1](k * p) * B0 + chars8[1][1](k * p) * B8
            pred[k] = Fraction(h1, 1) + (chi(p, 8) / phi) * S   # -B_chi = +h1
        ok = all(pred[k] == g8[k] for k in (1, 3))
        lines.append(f"p={p} (mod8={p%8}): B8[psi8]={B8} = -h2={-h2}? {B8 == -h2}; "
                     f"B8[psi0]={B0}; (8) для k=1,3: {'OK' if ok else 'FAIL'}")
    lines.append("")
    return lines


def diagnostic_b_interface(p_list):
    """Проверка B-интерфейса (8) с учётом редукции (6) при (b,k)>1.

    (8) применяется только при (b,k)=1; иначе gamma_{b,k} = gamma_{b/d,k/d}, d=(b,k):
    gamma_{10,2}=gamma_{5,1}, gamma_{10,4}=gamma_{5,2}, gamma_{10,5}=gamma_{2,1}=(2-chi(2))h1.
    """
    lines = []
    lines.append("## Диагностика B-интерфейса SUZ'95 (6) для b=10, b=5")
    lines.append("gamma_{b,k} =? -B_chi + (chi(b)/phi(b)) * Sum_{psi in X_b^+} conj(psi)(k p) B_{chi psi}   [(b,k)=1]")
    lines.append("иначе: gamma_{b,k} = gamma_{b/d,k/d}, d=(b,k)   (редукция (6))")
    chars10, chars5 = chars_mod_10(), chars_mod_5()
    for p in p_list:
        g10 = [gamma(p, 10, k) for k in range(6)]
        g5 = [gamma(p, 5, k) for k in range(6)]
        lines.append(f"p={p}: gamma10(1..5)={g10[1:6]};  gamma5(1,2)={g5[1:3]}")
        # b=5: прямое сравнение (все k=1,2,3,4 взаимно просты с 5)
        ok5 = all(g5[k] == g_formula(p, 5, chars5, k) for k in (1, 2, 3, 4))
        lines.append(f"   b=5: (8) напрямую для k=1..4: {'OK' if ok5 else 'FAIL'}"
                     + ("" if ok5 else f" (pred={[g_formula(p,5,chars5,k) for k in (1,2,3,4)]})"))
        # b=10 с редукцией
        pred = {1: g_formula(p, 10, chars10, 1), 3: g_formula(p, 10, chars10, 3),
                2: g_formula(p, 5, chars5, 1), 4: g_formula(p, 5, chars5, 2),
                5: (2 - chi(p, 2)) * class_number(-p)}
        ok10 = all(g10[k] == pred[k] for k in (1, 2, 3, 4, 5))
        lines.append(f"   b=10: (8) для k=1,3 + редукция для k=2,4,5: {'OK' if ok10 else 'FAIL'}"
                     + ("" if ok10 else f" (pred={[pred[k] for k in (1,2,3,4,5)]})"))
        lines.append(f"   B_chi={Fraction(-class_number(-p),1)}; "
                     f"B10[psi5sq]={Bval_b(p,10,chars10[1][1])}; B5[psi5sq]={Bval_b(p,5,chars5[1][1])}")
    lines.append("")
    return lines


# ------------------------------------------------------------------
# основной прогон
# ------------------------------------------------------------------

def main():
    P_MAX = 2000
    lines = []
    lines.append("BERNDT-INTERVAL CHECK (DELTA-BERNDT)  p < %d, p ≡ 3 mod 4" % P_MAX)
    lines.append("")

    primes = [p for p in range(7, P_MAX) if is_prime(p) and p % 4 == 3]
    stat = {
        "lemma2": [0, 0],            # [ok, total] все p≡3 mod 4
        "th1": 0, "th2": 0, "th3": 0,
        "h8_3": [0, 0], "h8_7": [0, 0],
        "d1_b10_th1_3mod8": [0, 0],  # δ_{10,1} = 3h1/2 − h5/4
        "d1_b8_7mod8": [0, 0],       # δ_{8,1} = h2/4
        "g10_1_zero": [0, 0],        # γ_{10,1}=0 в Th.1, 3 mod 8
        "g10_5_class": 0, "g8_4_class": 0,
        "g8_2_zero": [0, 0], "g8_2_h1": [0, 0],
    }
    problems = []
    table = ["p,mod8,ord10,h1,h5,h8,d10_1_target,d10_1_actual,check"]
    for p in primes:
        h1, h5 = class_number(-p), class_number(-5 * p)
        h8 = class_number(-8 * p)
        c2 = chi(p, 2)
        d10 = [Fraction(delta(p, 10, k)) for k in range(5)]
        d8 = [Fraction(delta(p, 8, k)) for k in range(4)]
        g10 = [gamma(p, 10, k) for k in range(6)]
        g8 = [gamma(p, 8, k) for k in range(5)]
        o10 = ord_mod(10, p)

        # (1) Lemma 2 — все p ≡ 3 mod 4
        stat["lemma2"][1] += 1
        if d10 == lemma2_b10(p):
            stat["lemma2"][0] += 1
        else:
            problems.append(f"Lemma2 FAIL p={p}")
        # (2) Th.1 / Th.2
        if o10 == (p - 1) // 2:
            stat["th1"] += 1
        if o10 == p - 1:
            stat["th2"] += 1
        # (3) b=8: H8 и Th.3
        if c2 == 1:
            stat["h8_7"][1] += 1
            if d8 == h8_b8(p):
                stat["h8_7"][0] += 1
                stat["th3"] += 1
            else:
                problems.append(f"H8(7mod8) FAIL p={p}")
        else:
            stat["h8_3"][1] += 1
            if d8 == h8_b8(p):
                stat["h8_3"][0] += 1
            else:
                problems.append(f"H8(3mod8) FAIL p={p}")
        # (4) конкретный δ: δ_{10,1} = 3h1/2 − h5/4 в Th.1, 3 mod 8
        if p % 8 == 3 and o10 == (p - 1) // 2:
            stat["d1_b10_th1_3mod8"][1] += 1
            target = Fraction(3 * h1, 2) - Fraction(h5, 4)
            ok = (d10[1] == target)
            if ok:
                stat["d1_b10_th1_3mod8"][0] += 1
            else:
                problems.append(f"delta_10_1 FAIL p={p}: {d10[1]} vs {target}")
            table.append(f"{p},{p%8},{o10},{h1},{h5},{h8},{target},{d10[1]},{ok}")
        # δ_{8,1} = h2/4 при p ≡ 7 mod 8
        if p % 8 == 7:
            stat["d1_b8_7mod8"][1] += 1
            if d8[1] == Fraction(h8, 4):
                stat["d1_b8_7mod8"][0] += 1
            else:
                problems.append(f"delta_8_1 FAIL p={p}")
        # (5) податливые входы
        if p % 8 == 3 and o10 == (p - 1) // 2:
            stat["g10_1_zero"][1] += 1
            if g10[1] == 0:
                stat["g10_1_zero"][0] += 1
        if g10[5] == (2 - c2) * h1:
            stat["g10_5_class"] += 1
        if g8[4] == (2 - c2) * h1:
            stat["g8_4_class"] += 1
        if p % 8 == 3:
            stat["g8_2_zero"][1] += 1
            if g8[2] == 0:
                stat["g8_2_zero"][0] += 1
        if p % 8 == 7:
            stat["g8_2_h1"][1] += 1
            if g8[2] == h1:
                stat["g8_2_h1"][0] += 1

    n = len(primes)
    lines.append(f"простых p ≡ 3 mod 4, p < {P_MAX}: {n}")
    lines.append(f"Lemma 2 (Th 8.1, b=10; все p≡3 mod 4):        {stat['lemma2'][0]}/{stat['lemma2'][1]}")
    lines.append(f"Th.1 (ord10=(p−1)/2): {stat['th1']};  Th.2 (ord10=p−1): {stat['th2']}")
    lines.append(f"H8 b=8 (p≡7 mod 8):                          {stat['h8_7'][0]}/{stat['h8_7'][1]}  (=Th.3)")
    lines.append(f"H8 b=8 (p≡3 mod 8, новая ветвь):             {stat['h8_3'][0]}/{stat['h8_3'][1]}")
    lines.append(f"δ_{{10,1}} = 3h₁/2 − h₅/4 (Th.1, 3 mod 8):     {stat['d1_b10_th1_3mod8'][0]}/{stat['d1_b10_th1_3mod8'][1]}")
    lines.append(f"δ_{{8,1}} = h₂/4 (p ≡ 7 mod 8):                {stat['d1_b8_7mod8'][0]}/{stat['d1_b8_7mod8'][1]}")
    lines.append(f"γ_{{10,1}} = 0 (Th.1, 3 mod 8):                {stat['g10_1_zero'][0]}/{stat['g10_1_zero'][1]}")
    lines.append(f"γ_{{10,5}} = (2−χ(2))h₁ (все p≡3 mod 4):       {stat['g10_5_class']}/{n}")
    lines.append(f"γ_{{8,4}} = (2−χ(2))h₁ (все p≡3 mod 4):        {stat['g8_4_class']}/{n}")
    lines.append(f"γ_{{8,2}} = 0 (p≡3 mod 8):                    {stat['g8_2_zero'][0]}/{stat['g8_2_zero'][1]}")
    lines.append(f"γ_{{8,2}} = h₁ (p≡7 mod 8):                   {stat['g8_2_h1'][0]}/{stat['g8_2_h1'][1]}")
    lines.append("")
    if problems:
        lines.append("РАСХОЖДЕНИЯ:")
        lines.extend("  " + s for s in problems)
    else:
        lines.append("расхождений формул нет (0)")
    lines.append("")
    lines.extend(diagnostic_b_interface([67, 71, 79]))
    lines.extend(diagnostic_b8([7, 23, 31, 47, 67, 71, 79, 83, 103, 127]))

    out = "\n".join(lines) + "\n"
    import os
    os.makedirs("ath/research/tables_out", exist_ok=True)
    with open("ath/research/tables_out/berndt_interval_check_results.txt", "w") as f:
        f.write(out)
    with open("ath/research/tables_out/berndt_delta10_d1_table.csv", "w") as f:
        f.write("\n".join(table) + "\n")
    print(out)


if __name__ == "__main__":
    main()
