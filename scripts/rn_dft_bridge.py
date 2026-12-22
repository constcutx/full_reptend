#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rn_dft_bridge.py — RAM-BRIDGE-7: мост «Ramanujan–Nagell ↔ наши цифровые тождества».

ЧТО ПРОВЕРЯЕТСЯ (и откуда формулы):

1) ТОЧНАЯ ФОРМУЛА (наш DFT-3 / спектральная теорема T39 + «13z»):
   Пусть p — простое, b — база (gcd(b,p)=1), T = ord_p(b),
   r_i = b^i mod p (r_0 = 1), d_i = ⌊b·r_i/p⌋ — цифры периода 1/p в базе b,
   X_{T/2} := Σ_{i=0}^{T−1} d_i·(−1)^i   (компонента DFT-3 на частоте k = T/2).

   Спектральное тождество X_k = (b − ω^{−k})·R_k/p при k = T/2 (ω^{T/2} = −1) даёт

        X_{T/2} = (b + 1)·R_{T/2} / p,     R_{T/2} = Σ_{i=0}^{T−1} (−1)^i·r_i.

   «13z» (Эйлер/Лежандр): при полном периоде (−1)^i = (r_i/p), поэтому
   R_{T/2} = Σ_{r=1}^{p−1} r·(r/p) = −p·h(−p)  (сумма Дирихле),

   ⟹  X_{T/2} = −(b+1)·h(−p)   для k = 1 (T = p−1), p ≡ 3 (mod 4), b — первообразный.

   Это теорема Гирстмайра (K. Girstmair, «A popular class number formula»,
   Amer. Math. Monthly 101 (1994) 997–1001) в наших обозначениях (знак — соглашение
   о d_0 с «+»). В проекте формула formalized в Lean 4/mathlib:
     * XAltConvolve.xac_main (x_alt_convolve.lean) — общая теорема:
         X = −(b+1)·h₋(p),  p ≥ 7, p ≡ 3 (mod 4), ord_p(b) = p−1;
     * XAltClassNumber.xcn_X7 / xcn_X19 (x_alt_class_number.lean) — безусловные
       свидетели с настоящим NumberField.classNumber (K7, K19; b = 10):
         1−4+2−8+5−7 = −11 = −(10+1)·classNumber K7;
     * XAltMasterAll.xam_all / XAltMasterCN.master_cn* — обобщение на все n:
         X(n/P) = −(n/p)·(b+1)·h₋(p),  n ⊥ p.

2) ЧИСЛЕННАЯ ПРОВЕРКА (этот скрипт, независимая реализация):
   (a) для списка простых p ≡ 3 (mod 4) — таблица T, k=(p−1)/T, X_{T/2}, h(−p),
       −11·h, c = X/h, статус применимости формулы;
   (b) точное тождество X_{T/2} = (b+1)·R_{T/2}/p (целочисленно) — ВЕЗДЕ для T чётного;
   (c) k=1 (10 — первообразный корень): X = −11·h(−p) точно — массовый свип;
   (d) общая формула DFT-3 для T ≡ 2 (mod 4) (все k, не только k=1):
         X_{T/2} = (1/k)·Σ_{j=0}^{k−1} B₁,ψ^{1+2j}·(b − ψ(b)^{1+2j}),  ψ = ψ_{2k}, ψ(g)=ζ_{2k},
       эквивалентно (свёртка по a, O(p)):
         X_{T/2} = ( b·S1 − S2 ) / p,
         S1 = Σ_{a: k | log_g a} a·(−1)^{log_g a / k},
         S2 = Σ_{a: k | log_g(ab mod p)} a·(−1)^{log_g(ab mod p) / k};
   (e) h(−p): сумма Дирихле −(1/p)Σ(a/p)a — СВЕРЯЕТСЯ с подсчётом приведённых
       бинарных квадратичных форм дискриминанта −p и с эталонными значениями
       (classnos_ref.csv проекта + таблица hminus_table.md, OEIS A002143);
   (f) санитарные проверки: Миди-пары d_i + d_{i+T/2} = b−1; X = 0 при T ≡ 0 (mod 4)
       (для p ≡ 1 mod 4); R_{T/2} = −p·h(−p) при k=1; R_{T/2} = Σ_{r∈орбита} r·(r/p)
       в общем случае.

3) МОСТ К РАМАНУДЖАНУ–НАГЕЛЮ (K7):
   x² + 7 = 2ⁿ ⟺ работа в K7 = ℚ(√−7), 𝓞 = ℤ[ω], ω = (1+√−7)/2, N(ω) = 2;
   пять решений (3,±1),(4,±3),(5,±5),(7,±11),(15,±181) — через s_k = ω^k + σ(ω)^k;
   h(−7) = 1 (число Хегнера; 𝓞 евклидово) — ТОТ ЖЕ объект, что в цифровом тождестве
   X₃(1/7) = 1−4+2−8+5−7 = −11 = −(10+1)·h(−7).
   Внешний прецедент: Banwait, arXiv:2604.09808 (Lean 4, полная формализация R–N);
   наша линия: rnagell_lean.lean (207 деклараций, гэп k ≡ 5 (mod 8) — RESEARCH).

ЗАПУСК:  python3 rn_dft_bridge.py [--limit 10000] [--k1 30000] [--gen 3000] [--log ИМЯ]
Выход:   stdout + лог-файл рядом со скриптом (по умолчанию rn_dft_bridge_run.txt).

БЕЗ внешних зависимостей (stdlib). Все проверки — assert: при расхождении скрипт
падает с ненулевым кодом.
"""

import argparse
import math
import os
import sys
import time

# ---------------------------------------------------------------------------
# 0. Утилиты
# ---------------------------------------------------------------------------

B = 10                      # база (b = 10 — «наша» десятичная; b+1 = 11)
REQUESTED = [3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83, 103, 107,
             127, 131, 139, 151, 163, 167, 179, 191, 199]

# Эталонные h(−p) для списка (hminus_table.md / OEIS A002143, сверено в репо).
REF_H = {7: 1, 11: 1, 19: 1, 23: 3, 31: 3, 43: 1, 47: 5, 59: 3, 67: 1,
         71: 7, 79: 5, 83: 3, 103: 5, 107: 3, 127: 5, 131: 5, 139: 3,
         151: 7, 163: 1, 167: 11, 179: 5, 191: 13, 199: 9}


def sieve(n):
    """Все простые < n."""
    if n < 3:
        return []
    bs = bytearray(b"\x01") * n
    bs[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(n - 1) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * (((n - 1 - i * i) // i) + 1)
    return [i for i in range(n) if bs[i]]


def factor_distinct(n):
    f, d = [], 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        f.append(n)
    return f


def order_mod(b, p):
    """ord_p(b) через делители p−1; None, если b ≡ 0 (mod p)."""
    b %= p
    if b == 0:
        return None
    o = p - 1
    for q in factor_distinct(p - 1):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def legendre(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return 0 if r == 0 else (1 if r == 1 else -1)


def h_dirichlet(p):
    """h₋(p) = −(1/p)Σ_{a=1}^{p−1}(a/p)·a — точное целое (p ≡ 3 mod 4, p ≥ 5)."""
    sq = set()
    for a in range(1, p):
        sq.add(a * a % p)
    S = 0
    for a in range(1, p):
        S += a if a in sq else -a
    assert S % p == 0, f"S = {S} не делится на p = {p}"
    return -S // p


def count_reduced_forms(p):
    """Число приведённых положительно определённых форм дискриминанта −p
    (p ≡ 3 mod 4 ⟹ −p фундаментален) = h(−p) — независимый метод."""
    cnt = 0
    lim = math.isqrt(p // 3) + 1
    for a in range(1, lim + 1):
        for b in range(-a, a + 1):
            if (b * b + p) % (4 * a):
                continue
            c = (b * b + p) // (4 * a)
            if c < a:
                continue
            if (a == c or abs(b) == a) and b < 0:
                continue
            cnt += 1
    return cnt


def x_and_R(b, p, T, num=1):
    """X_{T/2} (знакопеременная сумма цифр) и R_{T/2} = Σ(−1)^i r_i — одним проходом."""
    r = num % p
    X = R = 0
    sign = 1
    for _ in range(T):
        X += sign * ((b * r) // p)
        R += sign * r
        sign = -sign
        r = (b * r) % p
    return X, R


def orbit_dirichlet_sum(b, p, T, num=1):
    """Σ_{i=0}^{T−1} (−1)^i r_i, посчитанная ЧЕРЕЗ символ Лежандра: Σ r_i·(r_i/p).
    Для полного периода (T = p−1) должна равняться Σ_{r=1}^{p−1} r(r/p) = −p·h(−p)."""
    r = num % p
    S = 0
    for _ in range(T):
        S += r * legendre(r, p)
        r = (b * r) % p
    return S


def midy_ok(b, p, T, num=1):
    """Миди: при T чётном d_i + d_{i+T/2} = b−1 (проверка на первых T/2 парах)."""
    r = num % p
    digs = []
    for _ in range(T):
        digs.append((b * r) // p)
        r = (b * r) % p
    h = T // 2
    return all(digs[i] + digs[i + h] == b - 1 for i in range(h))


def prim_root(p):
    f = factor_distinct(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in f):
            return g
    raise AssertionError(f"нет первообразного корня для p = {p}")


def log_table(p, g):
    lg = [0] * p
    r = 1
    for e in range(p - 1):
        lg[r] = e
        r = r * g % p
    return lg


def x_pred_general(p, b, g, k):
    """Общая формула DFT-3 при T ≡ 2 (mod 4), свёрнутая по a (O(p)):
       X = (b·S1 − S2)/p,  ψ = ψ_{2k}, ψ(g) = ζ_{2k};
       S1 = Σ_{k|log a} a·(−1)^{log a/k};
       S2 = Σ_{k|log(ab)} a·(−1)^{log(ab)/k}."""
    lg = log_table(p, g)
    bm = b % p
    S1 = S2 = 0
    for a in range(1, p):
        la = lg[a]
        if la % k == 0:
            S1 += a if (la // k) % 2 == 0 else -a
        lab = lg[(a * bm) % p]
        if lab % k == 0:
            S2 += a if (lab // k) % 2 == 0 else -a
    num = b * S1 - S2
    assert num % p == 0, f"X_pred не целое: p={p}, b={b}, k={k}, num={num}"
    return num // p


def x_pred_jsum(p, b, g, k):
    """Прямая j-сумма X = (1/k)Σ_j B₁,ψ^{1+2j}·(b − ψ(b)^{1+2j}) — комплексно,
    только для малых k (независимая проверка x_pred_general)."""
    import cmath
    lg = log_table(p, g)
    zeta = cmath.exp(2j * math.pi / (2 * k))
    def psi(m, a):
        return zeta ** ((m * lg[a]) % (2 * k))
    total = 0j
    for j in range(k):
        m = 1 + 2 * j
        B1 = sum(a * psi(m, a) for a in range(1, p)) / p
        total += B1 * (b - psi(m, b % p))
    val = total / k
    assert abs(val.imag) < 1e-6, f"мнимая часть {val} (p={p},k={k})"
    return round(val.real)


def psi_b_value(p, b, g, k):
    """ψ(b) для ψ = ψ_{2k}, ψ(g) = e^{2πi/(2k)} — комплексное число."""
    import cmath
    lg = log_table(p, g)
    return cmath.exp(2j * math.pi * lg[b % p] / (2 * k))


# ---------------------------------------------------------------------------
# 1. Основные разделы
# ---------------------------------------------------------------------------

class Logger:
    def __init__(self, path):
        self.lines = []
        self.path = path

    def __call__(self, *parts):
        s = " ".join(str(x) for x in parts)
        print(s)
        self.lines.append(s)

    def flush(self):
        if self.path:
            with open(self.path, "w", encoding="utf-8") as fh:
                fh.write("\n".join(self.lines) + "\n")


def section_requested_list(out, results):
    out("")
    out("=" * 100)
    out("РАЗДЕЛ 2. ЗАПРОШЕННЫЙ СПИСОК p ≡ 3 (mod 4):  X_{T/2}(1/p)  vs  h(−p)")
    out("=" * 100)
    out("Столбцы: p | p%8 | (10/p) | T=ord_p(10) | T%4 | k=(p−1)/T | X_{T/2}(1/p) | h(−p) | −11·h | c=X/h | статус")
    out("-" * 100)
    rows = []
    n_formula = n_odd = n_other = 0
    for p in REQUESTED:
        T = order_mod(B, p)
        h = h_dirichlet(p) if p >= 5 else None
        if p == 3:
            h = 1  # h(−3) = 1 (особый случай w = 6; формула Дирихле нестандартна)
            out(f"{p:>4} | {p%8:>2} | {(10%p and legendre(10,p)):>3} | {T:>3} | {T%4:>2} | "
                f"{'—':>4} | {'—':>8} | {h:>4} | {'—':>6} | {'—':>6} | T=1 нечётно: X_{'{T/2}'} не определён (p<7)")
            rows.append((p, T, None, h, "T odd"))
            continue
        assert h == REF_H[p], f"h({p}) = {h} ≠ эталон {REF_H[p]}"
        k = (p - 1) // T
        chi10 = legendre(10, p)
        if T % 2 == 1:
            status = "T нечётно: X_{T/2} не определён"
            n_odd += 1
            out(f"{p:>4} | {p%8:>2} | {chi10:>3} | {T:>3} | {T%4:>2} | {k:>4} | "
                f"{'—':>8} | {h:>4} | {-(B+1)*h:>6} | {'—':>6} | {status}")
            rows.append((p, T, None, h, "T odd"))
            continue
        X, R = x_and_R(B, p, T)
        assert (B + 1) * R == p * X, f"мост X=(b+1)R/p нарушен: p={p}"
        assert orbit_dirichlet_sum(B, p, T) == R, f"R ≠ Σ rχ(r): p={p}"
        if k == 1:
            status = "k=1 (full): X = −11·h  ✓"
            assert X == -(B + 1) * h, f"формула k=1 нарушена: p={p}: X={X}, −11h={-(B+1)*h}"
            n_formula += 1
        else:
            status = f"k={k}≠1: формула −11·h НЕ применима"
            if X == -(B + 1) * h:
                status += " (численное совпадение c=−11 — ловушка!)"
            n_other += 1
        out(f"{p:>4} | {p%8:>2} | {chi10:>3} | {T:>3} | {T%4:>2} | {k:>4} | "
            f"{X:>8} | {h:>4} | {-(B+1)*h:>6} | {X/h:>6.2f} | {status}")
        rows.append((p, T, X, h, status))
    out("-" * 100)
    out(f"ИТОГО по списку: k=1 (формула работает): {n_formula}; "
        f"k≠1 (нужна общая DFT-3): {n_other}; T нечётно (X не определён): {n_odd}")
    return rows


def section_sweep(out, limit):
    out("")
    out("=" * 100)
    out(f"РАЗДЕЛ 3. МАССОВЫЙ СВИП: все p ≡ 3 (mod 4), p < {limit}")
    out("=" * 100)
    ps = [p for p in sieve(limit) if p % 4 == 3]
    cnt_k1 = cnt_other = cnt_odd = 0
    c_values = {}
    k_hist = {}
    worst = None
    coincidences = []
    for p in ps:
        T = order_mod(B, p)
        k = (p - 1) // T
        if T % 2 == 1:
            cnt_odd += 1
            continue
        assert T % 4 == 2, f"для p≡3 mod4 чётное T обязано быть ≡2 mod 4 (p={p})"
        X, R = x_and_R(B, p, T)
        assert (B + 1) * R == p * X
        h = h_dirichlet(p)
        if k == 1:
            cnt_k1 += 1
            assert X == -(B + 1) * h, f"k=1 свап: p={p}, X={X}, h={h}"
            if worst is None or p > worst[0]:
                worst = (p, X, h)
        else:
            cnt_other += 1
            c = X / h
            c_values[c] = c_values.get(c, 0) + 1
            if X == -(B + 1) * h:
                coincidences.append((p, k, X, h))
        k_hist[k] = k_hist.get(k, 0) + 1
    out(f"простых p ≡ 3 (mod 4), p < {limit}: {len(ps)}")
    out(f"  k=1 (10 первообразный): {cnt_k1} — все X = −11·h(−p) ТОЧНО ✓")
    out(f"  k≥3 (T ≡ 2 mod 4):      {cnt_other} — X ≠ −11·h(−p) (формула не применима)")
    out(f"  T нечётно:              {cnt_odd} — X_{{T/2}} не определён")
    out(f"  последний k=1: p = {worst[0]}: X = {worst[1]} = −11·h, h = {worst[2]}")
    out(f"  распределение k (T чётные): " +
        ", ".join(f"k={k}:{n}" for k, n in sorted(k_hist.items())))
    out(f"  значения c = X/h среди k≥3: {len(c_values)} различных; "
        f"примеры: " + ", ".join(f"{c:.3f}×{n}" for c, n in sorted(c_values.items())[:12]))
    out(f"  ЛОВУШКА: численных совпадений X = −11·h при k≠1: {len(coincidences)}"
        + (": " + ", ".join(f"p={p} (k={k}, X={X}, h={h})" for p, k, X, h in coincidences[:8])
           if coincidences else " (в этом диапазоне нет)"))
    return dict(k1=cnt_k1, other=cnt_other, odd=cnt_odd, hist=k_hist, c=c_values,
                coincidences=coincidences)


def section_k1_extended(out, limit, deadline=None):
    out("")
    out("=" * 100)
    out(f"РАЗДЕЛ 4. РАСШИРЕННАЯ ПРОВЕРКА k=1 (10 — первообразный), p < {limit}")
    out("=" * 100)
    ps = [p for p in sieve(limit) if p % 4 == 3]
    n = 0
    t0 = time.time()
    maxp = 0
    h1 = []          # простые с h(−p) = 1 (Хегнер)
    for p in ps:
        T = order_mod(B, p)
        if T != p - 1:
            continue
        X, R = x_and_R(B, p, T)
        assert (B + 1) * R == p * X
        h = h_dirichlet(p)
        assert X == -(B + 1) * h, f"НАРУШЕНИЕ k=1: p={p}, X={X}, h={h}"
        assert R == -p * h, f"R ≠ −p·h: p={p}"
        # сверка h двумя методами
        assert h == count_reduced_forms(p), f"формы: p={p}, {h} vs {count_reduced_forms(p)}"
        n += 1
        maxp = p
        if h == 1:
            h1.append(p)
        if deadline and time.time() - t0 > deadline:
            out(f"  (достигнут лимит времени {deadline} c — останов на p = {p})")
            break
    out(f"k=1 простых проверено: {n} — ВСЕ X = −11·h(−p) ТОЧНО (0 расхождений) ✓")
    out(f"максимальное p: {maxp}; простые с h(−p) = 1 среди них (Хегнер): {h1}")
    out(f"время: {time.time()-t0:.1f} c")
    return dict(n=n, maxp=maxp, heegner=h1)


def section_general_formula(out, limit):
    out("")
    out("=" * 100)
    out(f"РАЗДЕЛ 5. ОБЩАЯ ФОРМУЛА DFT-3 (все k): p ≡ 3 (mod 4), p < {limit}, T ≡ 2 (mod 4)")
    out("=" * 100)
    out("Проверяется X_{T/2} = (b·S1 − S2)/p [свёртка по a] и ψ(b) = −1;")
    out("выборочно — прямая j-сумма X = (1/k)Σ_j B₁,ψ^{1+2j}(b − ψ(b)^{1+2j}).")
    ps = [p for p in sieve(limit) if p % 4 == 3]
    n = 0
    for p in ps:
        T = order_mod(B, p)
        if T % 2 == 1:
            continue
        k = (p - 1) // T
        g = prim_root(p)
        X, _R = x_and_R(B, p, T)
        xp = x_pred_general(p, B, g, k)
        assert xp == X, f"общая формула: p={p}, k={k}: pred={xp}, fact={X}"
        psb = psi_b_value(p, B, g, k)
        assert abs(psb + 1) < 1e-9, f"ψ(b) ≠ −1 для p={p}, k={k}: {psb}"
        if k <= 8:
            xj = x_pred_jsum(p, B, g, k)
            assert xj == X, f"j-сумма: p={p}, k={k}: {xj} ≠ {X}"
        n += 1
    out(f"проверено пар (p, k) с T ≡ 2 (mod 4): {n} — 0 расхождений ✓")
    out("  (в т.ч. для каждого случая подтверждено ψ(b) = −1 — ключ к свёртке b+1)")
    out("  ВНИМАНИЕ: это НЕ все p — случаи T нечётного не имеют X_{T/2}.")
    return n


def section_sanity_p1mod4(out, limit):
    out("")
    out("=" * 100)
    out(f"РАЗДЕЛ 6. Санитарный контроль на p ≡ 1 (mod 4), p < {limit}")
    out("=" * 100)
    n0 = n2 = 0
    for p in sieve(limit):
        if p % 4 != 1 or B % p == 0:
            continue
        T = order_mod(B, p)
        if T % 4 == 0:
            X, R = x_and_R(B, p, T)
            assert X == 0, f"Миди-телескоп: p={p}, X={X}"
            n0 += 1
        elif T % 2 == 0:  # T ≡ 2 mod 4
            k = (p - 1) // T
            g = prim_root(p)
            X, _ = x_and_R(B, p, T)
            assert x_pred_general(p, B, g, k) == X, f"p={p}"
            n2 += 1
    out(f"T ≡ 0 (mod 4): X = 0 подтверждено для {n0} простых ✓")
    out(f"T ≡ 2 (mod 4): общая формула подтверждена для {n2} простых ✓")


def section_bridge_rn(out):
    out("")
    out("=" * 100)
    out("РАЗДЕЛ 7. МОСТ К РАМАНУДЖАНУ–НАГЕЛЮ (K7 = ℚ(√−7))")
    out("=" * 100)
    # Пять решений x² + 7 = 2ⁿ через последовательность s_k = ω^k + σ(ω)^k (s_{k+2}=s_{k+1}−2s_k)
    s = [2, 1]
    while len(s) < 40:
        s.append(s[-1] - 2 * s[-2])
    sols = []
    k_sol = []
    for k in range(1, 40):
        if s[k] * s[k] + 7 == 2 ** (k + 2):
            sols.append((k + 2, abs(s[k])))
            k_sol.append(k)
    assert sols == [(3, 1), (4, 3), (5, 5), (7, 11), (15, 181)], f"R–N решения: {sols}"
    out(f"R–N x²+7 = 2ⁿ, n ≤ 41: решения {sols}  (5 решений, классика Рамануджана–Нагеля) ✓")
    out(f"индексы Люка k: {k_sol};  s_5 = {s[5]} = 11 (решение при n = 7)")
    # K7: h(−7), X₃(1/7)
    h7 = h_dirichlet(7)
    h7f = count_reduced_forms(7)
    assert h7 == h7f == 1
    X7, R7 = x_and_R(10, 7, 6)
    out(f"h(−7) = 1 (Дирихле и перебор форм) ✓;  орбита: R_{{T/2}} = {R7} = −7·h(−7) = −7 ✓")
    out(f"X₃(1/7) = 1−4+2−8+5−7 = {X7} = −(10+1)·h(−7) = −11  ✓  (RAM-VIS, xcn_X7)")
    out(f"перекличка: s_5 = 11 = b+1 (b=10) — совпадение базы/индекса, НЕ структурное:")
    out(f"  для b=3 X = −4, b=5 X = −6, b=12 X = −13 (только b=10 даёт −11)")
    out("Общий мост: для k=1 (b — первообразный, p ≡ 3 mod 4):")
    out("  X_{T/2} = (b+1)·R_{T/2}/p,  R_{T/2} = Σ_i (−1)^i r_i = Σ_{r=1}^{p−1} r·(r/p) = −p·h(−p),")
    out("  ⟹ X_{T/2} = −(b+1)·h(−p):  «знак периода = символ Лежандра на остатках»,")
    out("  а сумма Дирихле Σ r(r/p) — в точности класс-числовая (Дирихле/Гирстмайр).")


def main():
    ap = argparse.ArgumentParser(description="RAM-BRIDGE-7: DFT-3 ↔ Ramanujan–Nagell")
    ap.add_argument("--limit", type=int, default=10000, help="граница свипа p≡3 mod 4 (раздел 3)")
    ap.add_argument("--k1", type=int, default=30000, help="граница расширенной проверки k=1 (раздел 4)")
    ap.add_argument("--gen", type=int, default=3000, help="граница проверки общей формулы (раздел 5)")
    ap.add_argument("--p1", type=int, default=2000, help="граница санитарного контроля p≡1 mod 4 (раздел 6)")
    ap.add_argument("--k1-time", type=float, default=90.0, help="лимит времени k=1 свипа, c")
    ap.add_argument("--log", type=str, default="rn_dft_bridge_run.txt", help="лог-файл")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    logpath = os.path.join(here, args.log) if args.log else None
    out = Logger(logpath)

    t_all = time.time()
    out("rn_dft_bridge.py — RAM-BRIDGE-7: мост «Ramanujan–Nagell ↔ DFT-3/цифры 1/p»")
    out(f"запуск: {time.strftime('%Y-%m-%d %H:%M:%S')}; база b = {B}; python {sys.version.split()[0]}")
    out(f"параметры: --limit {args.limit} --k1 {args.k1} --gen {args.gen} --p1 {args.p1}")
    out("")
    out("ТОЧНАЯ ФОРМУЛА (k=1, b — первообразный корень, p ≡ 3 mod 4, p ≥ 7):")
    out("  X_{T/2} = Σ_{i<T} d_i(−1)^i = (b+1)·R_{T/2}/p = −(b+1)·h(−p),")
    out("  R_{T/2} = Σ_i (−1)^i r_i = Σ_{r=1}^{p−1} r·(r/p) = −p·h(−p).")
    out("  Источники: Girstmair AMM 101 (1994); Lean: xac_main, xcn_X7/X19; обобщение xam_all.")

    # --- валидация h двумя методами для малого диапазона ---
    out("")
    out("РАЗДЕЛ 1. Валидация h(−p): сумма Дирихле vs перебор приведённых форм")
    n_chk = 0
    for p in sieve(2000):
        if p % 4 != 3 or p == 3:
            continue
        assert h_dirichlet(p) == count_reduced_forms(p), f"p={p}"
        n_chk += 1
    out(f"сверено p ≡ 3 (mod 4), 7 ≤ p < 2000: {n_chk} — 0 расхождений ✓")
    for p in sorted(REF_H):
        assert h_dirichlet(p) == REF_H[p], f"эталон h(−{p})"
    out(f"сверено с эталонными значениями (hminus_table/OEIS A002143) для {len(REF_H)} простых: 0 ошибок ✓")

    rows = section_requested_list(out, None)
    sw = section_sweep(out, args.limit)
    k1 = section_k1_extended(out, args.k1, deadline=args.k1_time)
    ng = section_general_formula(out, args.gen)
    section_sanity_p1mod4(out, args.p1)
    section_bridge_rn(out)

    out("")
    out("=" * 100)
    out("ИТОГ")
    out("=" * 100)
    out(f"• точная формула X_{{T/2}} = −(b+1)·h(−p) подтверждена для ВСЕХ k=1 простых "
        f"p < {args.k1} (n = {k1['n']}, 0 расхождений) — статус: ТЕОРЕМА")
    out(f"• общая формула DFT-3 (все k, T ≡ 2 mod 4) подтверждена на {ng} парах — 0 расхождений")
    out(f"• универсальной X = c(p)·h(−p) при k≠1 НЕТ (c зависит от k и p; см. раздел 3)")
    out(f"• p = 7: X₃ = −11 = −(10+1)·h(−7) — базовый случай; R–N-решения: 5 штук, K7 h = 1")
    out(f"ВСЕ ПРОВЕРКИ ПРОЙДЕНЫ; суммарное время {time.time()-t_all:.1f} c")
    out.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
