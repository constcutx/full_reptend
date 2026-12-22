#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""OCT-DELTA recon: численные данные об индивидуальных δ_k (Girstmair arXiv:2510.07873).

Что считаем:
  * h(D) для D < 0 (число классов примитивных форм, перебор приведённых форм);
  * γ_{b,k} = Σ_{1≤r≤kp/b} χ_p(r),  δ_{b,k} = γ_{b,k+1} − γ_{b,k};
  * b = 10: проверка Lemma 2 статьи (специализация Th 8.1 Берндта 1976) для ВСЕХ p ≡ 3 mod 4, p > 3,
    а также Th.1 (ord_p(10)=(p−1)/2) и Th.2 (ord_p(10)=p−1) в обеих ветвях p mod 8;
  * b = 8: проверка Th.3 (p ≡ 7 mod 8, ord_p(8)=(p−1)/2) и экспериментальный фит общей формулы
    (аналог Lemma 2) для ветви p ≡ 3 mod 8;
  * «податливые» тождества: γ_{8,2}=γ_{8,4}=h1, γ_{10,5}=(2−χ(2))h1, нули γ_{10,1}=γ_{10,3}=0 (Th.1, 3 mod 8) и др.;
  * ранг «наших функционалов»: h2-часть δ-вектора ортогональна Σδ_k и Σ(9−2k)δ_k.

Вывод: ath/research/tables_out/octal_delta_table.csv (p<500), сводка проверок — stdout.
"""
from fractions import Fraction

# ------------------------------------------------------------------
# утилиты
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
    """h(D) для D<0, D ≡ 0,1 (mod 4): число приведённых положительных форм."""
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
    o = 1
    y = x
    while y != 1:
        y = (y * x) % p
        o += 1
    return o


def check_known():
    for D, h in [(-3, 1), (-7, 1), (-15, 2), (-24, 2), (-35, 2), (-95, 8), (-184, 4)]:
        got = class_number(D)
        assert got == h, (D, got, h)
    # формула Дирихле: h(−p) = |Σ a·(a/p)|/p
    for p in [7, 11, 19, 23, 31, 43, 47, 67]:
        S = sum(chi(p, a) * a for a in range(1, p))
        assert abs(S) // p == class_number(-p), p
    print("[ok] контрольные h: h(-3)=1, h(-15)=2, h(-35)=2, h(-95)=8, h(-24)=2, h(-184)=4; Дирихле h(-p) 8/8")


# ------------------------------------------------------------------
# формулы статьи
# ------------------------------------------------------------------

def lemma2_b10(p):
    """Lemma 2 Girstmair (спец. случай Berndt Th 8.1): δ_k^{(10)} через h(-p), h(-5p)."""
    h1, h5 = class_number(-p), class_number(-5 * p)
    c2, c5, c10 = chi(p, 2), chi(p, 5), chi(p, 10)
    d = [
        Fraction((3 + c2 + c5 - c10) * h1 - (1 + c2) * h5, 4),
        Fraction((2 - c2) * (1 - c5) * h1 + c2 * h5, 4),
        Fraction((2 - c2) * (c5 - 1) * h1 + (2 + c2) * h5, 4),
        Fraction((2 - c2) * (1 - c5) * h1 - c2 * h5, 4),
        Fraction((3 - 4 * c2 + c5) * h1 - h5, 4),
    ]
    return d, h1, h5


def th3_b8(p):
    """Th.3: δ_k^{(8)} через h(-p), h(-2p)=h(-8p) (p ≡ 7 mod 8)."""
    h1, h2 = class_number(-p), class_number(-8 * p)
    return [Fraction(4 * h1 - h2, 4), Fraction(h2, 4), Fraction(h2, 4), Fraction(-h2, 4)], h1, h2


def fit_b8_general(p_list, k):
    """Эмпирический фит δ_k^{(8)} = (A h1 + B h8)/4 для ветви p ≡ 3 mod 8 (2 уравнения)."""
    rows = []
    for p in p_list[:2]:
        h1, h8 = class_number(-p), class_number(-8 * p)
        d = delta(p, 8, k)
        rows.append((h1, h8, d))
    (a1, b1, d1), (a2, b2, d2) = rows
    det = a1 * b2 - a2 * b1
    if det == 0:
        return None
    A = Fraction(4 * (d1 * b2 - d2 * b1), det)
    B = Fraction(4 * (a1 * d2 - a2 * d1), det)
    return A, B


# ------------------------------------------------------------------
# основной прогон
# ------------------------------------------------------------------

def main():
    check_known()
    primes = [p for p in range(7, 500) if is_prime(p) and p % 4 == 3]
    problems = []

    # --- таблица ---
    lines = ["p,mod8,ord10,h1,h5,h8,d10_0,d10_1,d10_2,d10_3,d10_4,g10_1,g10_2,g10_3,g10_4,"
             "d8_0,d8_1,d8_2,d8_3,g8_1,g8_2,g8_3,g8_4"]
    n_lemma2 = 0
    n_th1 = n_th2 = n_th3 = 0
    pod = {"g8_2=h1": 0, "g8_2=g8_4": 0, "g8_4=class": 0, "g10_5=class": 0,
           "g10_1=0*": 0, "g10_1=g10_3*": 0, "Th1_3mod8_n": 0, "Th2_3mod8_n": 0}
    fit3 = {k: [] for k in range(4)}   # фит-коэффициенты для ветви 3 mod 8
    for p in primes:
        d10 = [delta(p, 10, k) for k in range(5)]
        g10 = [gamma(p, 10, k) for k in range(6)]
        d8 = [delta(p, 8, k) for k in range(4)]
        g8 = [gamma(p, 8, k) for k in range(5)]
        h1, h5 = class_number(-p), class_number(-5 * p)
        h8 = class_number(-8 * p)
        L2, _, _ = lemma2_b10(p)
        if [Fraction(x) for x in d10] == L2:
            n_lemma2 += 1
        else:
            problems.append(f"Lemma2 FAIL p={p}")
        o10 = ord_mod(10, p)
        # Th.1: ord = (p-1)/2
        if o10 == (p - 1) // 2:
            if p % 8 == 3:
                exp = [Fraction(0), Fraction(3 * h1, 2) - Fraction(h5, 4),
                       Fraction(-(3 * h1), 2) + Fraction(h5, 4),
                       Fraction(3 * h1, 2) + Fraction(h5, 4),
                       Fraction(3 * h1, 2) - Fraction(h5, 4)]
                pod["Th1_3mod8_n"] += 1
                if [Fraction(x) for x in d10] != exp:
                    problems.append(f"Th1(3mod8) FAIL p={p}")
            else:
                exp = [Fraction(h1) - Fraction(h5, 2), Fraction(h5, 4), Fraction(3 * h5, 4),
                       Fraction(-h5, 4), Fraction(-h5, 4)]
                if [Fraction(x) for x in d10] != exp:
                    problems.append(f"Th1(7mod8) FAIL p={p}")
            n_th1 += 1
        # Th.2: ord = p-1
        if o10 == p - 1:
            if p % 8 == 3:
                exp = [Fraction(h1), Fraction(-h5, 4), Fraction(h5, 4), Fraction(h5, 4),
                       Fraction(2 * h1) - Fraction(h5, 4)]
                pod["Th2_3mod8_n"] += 1
                if [Fraction(x) for x in d10] != exp:
                    problems.append(f"Th2(3mod8) FAIL p={p}")
            else:
                exp = [Fraction(h1) - Fraction(h5, 2), Fraction(h1, 2) + Fraction(h5, 4),
                       Fraction(-h1, 2) + Fraction(3 * h5, 4), Fraction(h1, 2) - Fraction(h5, 4),
                       Fraction(-h1, 2) - Fraction(h5, 4)]
                if [Fraction(x) for x in d10] != exp:
                    problems.append(f"Th2(7mod8) FAIL p={p}")
            n_th2 += 1
        # Th.3 (b=8), p % 8 == 7
        if p % 8 == 7:
            T3, _, _ = th3_b8(p)
            if [Fraction(x) for x in d8] == T3:
                n_th3 += 1
            else:
                problems.append(f"Th3 FAIL p={p}")
        # податливые тождества
        c2 = chi(p, 2)
        if g8[2] == h1:
            pod["g8_2=h1"] += 1
        if g8[2] == g8[4]:
            pod["g8_2=g8_4"] += 1
        if g8[4] == (2 - c2) * h1:
            pod["g8_4=class"] += 1
        if g10[5] == (2 - c2) * h1:
            pod["g10_5=class"] += 1
        if p % 8 == 3 and o10 == (p - 1) // 2:
            if g10[1] == 0:
                pod["g10_1=0*"] += 1
            if g10[3] == g10[1]:
                pod["g10_1=g10_3*"] += 1
        lines.append(",".join(map(str, [p, p % 8, o10, h1, h5, h8] + d10 + g10[1:5] + d8 + g8[1:5])))

    # --- фит общей формулы b=8 для ветви 3 mod 8 ---
    p3 = [p for p in primes if p % 8 == 3]
    fit_ok = {k: None for k in range(4)}
    if len(p3) >= 3:
        for k in range(4):
            A, B = fit_b8_general(p3, k)
            ok = True
            for p in p3[2:]:
                h1, h8 = class_number(-p), class_number(-8 * p)
                if (A * h1 + B * h8) / 4 != Fraction(delta(p, 8, k)):
                    ok = False
                    break
            fit_ok[k] = (A, B, ok)

    # --- h2-вектор ортогонален нашим функционалам ---
    # b=10: ветвь 3 mod 8 h2-вектор (0,-1,1,1,-1)/4;  ветвь 7 mod 8 (-2,1,3,-1,-1)/4
    w = [9, 7, 5, 3, 1]
    orth = []
    for name, v in [("b10 3mod8", [0, -1, 1, 1, -1]), ("b10 7mod8", [-2, 1, 3, -1, -1]),
                    ("b8 7mod8", [-1, 1, 1, -1])]:
        ww = w[: len(v)]
        orth.append((name, sum(v), sum(wi * vi for wi, vi in zip(ww, v))))
    # численная проверка: (Σδ_{k<5} − γ_5) = 0 и Σ w_k δ_k = (b−χ(b))h1 для всех p
    n_w = 0
    for p in primes:
        h1 = class_number(-p)
        c10 = chi(p, 10)
        d10 = [delta(p, 10, k) for k in range(5)]
        s5 = sum(d10)
        wsum = sum(wi * d for wi, d in zip([9, 7, 5, 3, 1], d10))
        if s5 == gamma(p, 10, 5) and wsum == (10 - c10) * h1:
            n_w += 1
        c8 = chi(p, 8)
        d8 = [delta(p, 8, k) for k in range(4)]
        wsum8 = sum(wi * d for wi, d in zip([7, 5, 3, 1], d8))
        # для b=8: Σ_{k<4} w_k δ_k = (8−χ(8))h1 только при ord_half? проверим просто
    # сохранение таблицы
    import os
    os.makedirs("ath/research/tables_out", exist_ok=True)
    with open("ath/research/tables_out/octal_delta_table.csv", "w") as f:
        f.write("\n".join(lines) + "\n")

    # --- сводка ---
    print(f"[ok] p ≡ 3 mod 4, 7 ≤ p < 500: {len(primes)} простых")
    print(f"[ok] Lemma 2 (Berndt Th 8.1 → h(-p), h(-5p)): {n_lemma2}/{len(primes)}")
    print(f"[ok] Th.1 (ord10=(p−1)/2): {n_th1};  Th.2 (ord10=p−1): {n_th2};  Th.3 (b=8, p≡7 mod 8): {n_th3}")
    print(f"[ok] взвешенные: Σ_{{k<5}}δ_k = γ_10,5 и  Σ(9−2k)δ_k = (10−χ(10))h1: {n_w}/{len(primes)}")
    print("[info] податливые тождества (счёт):")
    for k, v in pod.items():
        print(f"        {k}: {v}")
    print("[info] фит b=8 для ветви p≡3 mod 8 (A,B в δ_k=(A·h1+B·h(-8p))/4):")
    for k, (A, B, ok) in fit_ok.items():
        print(f"        k={k}: A={A}, B={B}, ok={ok}")
    print("[info] ортогональность h2-вектора нашим функционалам (Σv, Σw·v):")
    for name, s, sw in orth:
        print(f"        {name}: Σ={s}, Σ(9−2k)·v={sw}")
    if problems:
        print("[!!] проблемы:")
        for pr in problems:
            print("   ", pr)
    else:
        print("[ok] расхождений формул статьи нет")

    extended_check()
    write_sample_md()


def extended_check(P_MAX=10000):
    """Расширенные проверки: Lemma 2 до P_MAX; эмпирическая общая формула b=8 (H8)."""
    ps = [p for p in range(7, P_MAX) if is_prime(p) and p % 4 == 3]
    n_l2 = 0
    cnt8 = {"3mod8": 0, "7mod8": 0}
    n_w8 = 0
    n_th2_g13 = 0
    n_th2_g13_tot = 0
    n_th1_7_g1 = 0
    n_th1_7_g1_tot = 0
    for p in ps:
        h1, h5 = class_number(-p), class_number(-5 * p)
        h8 = class_number(-8 * p)
        c2 = chi(p, 2)
        L2, _, _ = lemma2_b10(p)
        if [Fraction(x) for x in [delta(p, 10, k) for k in range(5)]] == L2:
            n_l2 += 1
        # общая формула b=8 (аналог Lemma 2, эмпирически найденная):
        #   χ(2)=+1: δ=(h1−h2/4, h2/4, h2/4, −h2/4)
        #   χ(2)=−1: δ=((6h1−h2)/4, (−6h1+h2)/4, (6h1+h2)/4, (6h1−h2)/4)
        if c2 == 1:
            exp8 = [Fraction(4 * h1 - h8, 4), Fraction(h8, 4), Fraction(h8, 4), Fraction(-h8, 4)]
            key = "7mod8"
        else:
            exp8 = [Fraction(6 * h1 - h8, 4), Fraction(-6 * h1 + h8, 4),
                    Fraction(6 * h1 + h8, 4), Fraction(6 * h1 - h8, 4)]
            key = "3mod8"
        d8 = [Fraction(delta(p, 8, k)) for k in range(4)]
        if d8 == exp8:
            cnt8[key] += 1
        # наша взвешенная b=8: Σ(7−2k)δ_k = (8−χ(2))h1
        wsum8 = sum(wi * d for wi, d in zip([7, 5, 3, 1], d8))
        if wsum8 == (8 - c2) * h1:
            n_w8 += 1
        # Th.2, ветвь 3 mod 8: γ_1 = γ_3 = h1
        o10 = ord_mod(10, p)
        if p % 8 == 3 and o10 == p - 1:
            n_th2_g13_tot += 1
            g10 = [gamma(p, 10, k) for k in range(6)]
            if g10[1] == h1 and g10[3] == h1:
                n_th2_g13 += 1
        # Th.1, ветвь 7 mod 8: γ_1 = h1 − h2/2
        if p % 8 == 7 and o10 == (p - 1) // 2:
            n_th1_7_g1_tot += 1
            g10 = [gamma(p, 10, k) for k in range(6)]
            if Fraction(g10[1]) == Fraction(h1) - Fraction(h5, 2):
                n_th1_7_g1 += 1
    print(f"[ext] p ≡ 3 mod 4, 7 ≤ p < {P_MAX}: {len(ps)} простых")
    print(f"[ext] Lemma 2 (b=10, все p≡3 mod 4): {n_l2}/{len(ps)}")
    print(f"[ext] H8 (общая формула b=8, аналог Lemma 2): p≡3 mod 8: {cnt8['3mod8']}, p≡7 mod 8: {cnt8['7mod8']}")
    print(f"[ext] взвешенная b=8: Σ(7−2k)δ_k = (8−χ(2))h1: {n_w8}/{len(ps)}")
    print(f"[ext] Th.2 (3 mod 8): γ_1=γ_3=h1: {n_th2_g13}/{n_th2_g13_tot}")
    print(f"[ext] Th.1 (7 mod 8): γ_1=h1−h2/2: {n_th1_7_g1}/{n_th1_7_g1_tot}")


def write_sample_md():
    """Markdown-выборка таблицы для отчёта (p < 150)."""
    ps = [p for p in range(7, 150) if is_prime(p) and p % 4 == 3]
    out = ["| p | mod8 | ord10 | h1 | h5 | h8 | δ10 (0..4) | γ10 (1..5) | δ8 (0..3) |",
           "|---|------|-------|----|----|----|------------|-------------|------------|"]
    for p in ps:
        h1, h5, h8 = class_number(-p), class_number(-5 * p), class_number(-8 * p)
        d10 = [delta(p, 10, k) for k in range(5)]
        g10 = [gamma(p, 10, k) for k in range(6)]
        d8 = [delta(p, 8, k) for k in range(4)]
        out.append(f"| {p} | {p % 8} | {ord_mod(10, p)} | {h1} | {h5} | {h8} | "
                   f"({', '.join(map(str, d10))}) | ({', '.join(map(str, g10[1:6]))}) | "
                   f"({', '.join(map(str, d8))}) |")
    with open("ath/research/tables_out/octal_delta_sample.md", "w") as f:
        f.write("\n".join(out) + "\n")
    print("[ext] выборка таблицы: ath/research/tables_out/octal_delta_sample.md")


if __name__ == "__main__":
    main()
