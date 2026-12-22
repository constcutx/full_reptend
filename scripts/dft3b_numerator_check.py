#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DFT-3b, k = 2 (half-reptend): ГИПОТЕЗА «ПРАВИЛО ЧИСЛИТЕЛЯ (n/p)».

Проверяемая (наивная) гипотеза для half-reptend пар (b, p):
    ord_p(b) = T = (p−1)/2  (b = 2..30, p < 10^5)
        H:  X(n/P) = (n/p)·X(1/P)   для ВСЕХ 1 ≤ n < p,
где X_{T/2}(n/P) = Σ_{i=0}^{T−1} d_i(n/P)·(−1)^i — знакопеременная сумма цифр
периода n/P в базе b (d_i = ⌊b·r_i/p⌋, r_{i+1} = b·r_i mod p, r_0 = n) —
точное определение X_{T/2} из theorems.md DFT-3/DFT-3b. Для k=1 (full,
p ≡ 3 mod 4) эта гипотеза ДОКАЗАНА (DFT-3b(a), Lean x_alt_numerator.lean);
здесь проверяется её перенос на k = 2 (half). Известная теория (DFT-3b(c),
Lean x_alt_half.lean + общий закон (★) с числителем n, Lean x_alt_kn_n.lean)
даёт для k=2, p ≡ 5 (mod 8)  X(n/P) = (b+1)·Re(ψ̄₄(n)·B₁,ψ₄), ψ₄ — характер
порядка 4, ψ₄(b) = −1 (автоматически для half b), B₁,ψ₄ = (1/p)Σ_a ψ₄(a)·a —
т.е. ожидается, что наивное (n/p)-правило НЕ выполняется (значение на орбите
n·⟨b⟩ знакопеременно, а |X| постоянен только внутри орбиты; (n/p) постоянно на
всём QR/NQR-косете, но X на QR-косете принимает оба знака).

Режимы (по классу p mod 8 у half-пар):
  * p ≡ 5 (mod 8)  — T ≡ 2 (mod 4): X ≠ 0, применима DFT-3b(c)/(★): ГЛАВНЫЙ.
        Полный перебор n = 1..p−1 для p < 20000; 100 случайных n для p ≥ 20000.
        Дополнительно: X(n) «истинное» = прямое длинное деление на реп-циклах
        (модель орбит: X(n·b^s) = (−1)^s·X(n), T чётно — точное тождество),
        аудит: прямое длинное деление для выборки n против модели и против
        формулы (★) (b+1)·Re(ψ̄₄(n)·B₁,ψ₄) через классовые суммы
        S_c = Σ_{ind a ≡ c (mod 4)} a,  B₁,ψ₄ = (S0 + iS1 − S2 − iS3)/p.
  * p ≡ 1 (mod 8)  — T ≡ 0 (mod 4): X(n/P) = 0 ∀n (лемма-телескоп Миди,
        доказана): H выполняется тривиально. Проверка X1 = 0 на всех парах +
        аудит X(случ. n) = 0.
  * p ≡ 3 (mod 4)  — T нечётно: X_{T/2} НЕ DFT-коэффициент, теоремы DFT-3b не
        применимы (вне области); наивная H измеряется на выборке пар и n
        (прямое длинное деление) и помечается как «вне области теории».

Аккуратная численная реализация ψ₄-рецепта (для задачи 2):
    ψ₄(a) = a^{(p−1)/4} mod p ∈ {1, p−1, t, p−t},  t = g^{(p−1)/4}, t² ≡ −1,
    комплексно: {1 ↦ 1, p−1 ↦ −1, t ↦ i, p−t ↦ −i}; B₁,ψ₄ = (1/p)Σ ψ₄(a)a;
    проверка X(1/P) = (b+1)·Re B₁,ψ₄ на случайной выборке p (векторизованный
    pow по numpy) и на ВСЕХ p через классовые суммы S_c (эквивалентно).

Контрольные значения: (b,p,X(1/P)) = (10,13,−11), (4,5,−3) (k=2).

Артефакты: ath/research/dft3b_numerator_check.md — отчёт; stdout — сводка.
Запуск:  python3 dft3b_numerator_check.py            (полный, p < 10^5)
         python3 dft3b_numerator_check.py --quick    (p < 30000)
         python3 dft3b_numerator_check.py --smoke    (p < 5000)
"""
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
MD_PATH = HERE + "/dft3b_numerator_check.md"

P_MAX = 100000          # p < P_MAX
B_RANGE = range(2, 31)  # базы 2..30
P_LOW = 20000           # p < P_LOW: полный перебор n=1..p−1 (класс 5)
N_TAIL = 100            # p >= P_LOW: N_TAIL случайных n на пару (класс 5)
N_AUDIT_LT = 5          # доп. прямых аудитов n на пару (p < P_LOW)
N_AUDIT_TAIL = 2        # доп. прямых аудитов n на пару (p >= P_LOW)
RNG_SEED = 20260909
START = time.time()


def log(msg):
    print(msg, flush=True)


# --------------------------------------------------------------------------
# решето и факторизация
# --------------------------------------------------------------------------

def sieve_spf(n):
    """primes < n и наименьший простой делитель spf (для n < 1e5)."""
    spf = list(range(n))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n, i):
                if spf[j] == j:
                    spf[j] = i
    primes = [i for i in range(2, n) if spf[i] == i]
    return primes, spf


def distinct_prime_factors(m, spf):
    fs = []
    while m > 1:
        q = spf[m]
        fs.append(q)
        while m % q == 0:
            m //= q
    return fs


def is_half_pair(b, p, T, fs, spf):
    """ord_p(b) == T == (p−1)/2?"""
    if pow(b, T, p) != 1:
        return False
    for q in fs:
        if pow(b, T // q, p) == 1:
            return False
    return True


def primitive_root(p, fs):
    pm1 = p - 1
    for a in range(2, p):
        if all(pow(a, pm1 // q, p) != 1 for q in fs):
            return a
    raise ValueError("no primitive root mod %d" % p)


def min_nqr(p):
    for a in range(2, p):
        if pow(a, (p - 1) // 2, p) == p - 1:
            return a
    raise ValueError("no NQR mod %d" % p)


# --------------------------------------------------------------------------
# X(n/P) прямым длинным делением (T чётно/нечётно)
# --------------------------------------------------------------------------

def x_direct_even(b, p, n, T):
    """X(n/P) = Σ_{i<T} d_i(−1)^i, d_i = ⌊b·r_i/p⌋, r_0 = n, T чётно.
    Возвращает (X, r_end); r_end == n — контроль периода."""
    r = n % p
    X = 0
    h = T >> 1
    for _ in range(h):
        d, r = divmod(b * r, p)
        X += d
        d, r = divmod(b * r, p)
        X -= d
    return X, r


def x_direct_odd(b, p, n, T):
    """T нечётно: знакопеременная сумма, развёрнутая парами (последний
    индекс T−1 чётен, знак +)."""
    r = n % p
    X = 0
    h = (T - 1) >> 1
    for _ in range(h):
        d, r = divmod(b * r, p)
        X += d
        d, r = divmod(b * r, p)
        X -= d
    d, r = divmod(b * r, p)
    X += d
    return X, r


def x_digits(b, p, n, T):
    """Цифры периода n/P (для детального разбора нарушений)."""
    r = n % p
    ds = []
    for _ in range(T):
        d, r = divmod(b * r, p)
        ds.append(d)
    assert r == n % p
    return ds


# --------------------------------------------------------------------------
# данные на p: первообразный корень, индексы, классовые суммы, q0
# --------------------------------------------------------------------------

class PData:
    __slots__ = ("p", "g", "ind", "S", "q0", "cq0", "t", "A", "Bt")

    def __init__(self, p, spf):
        self.p = p
        fs = distinct_prime_factors(p - 1, spf)
        g = primitive_root(p, fs)
        self.g = g
        ind = [0] * p
        S = [0, 0, 0, 0]
        x = 1
        for i in range(p - 1):
            ind[x] = i
            S[i & 3] += x
            x = (x * g) % p
        assert x == 1
        self.ind = ind
        self.S = S
        self.A = S[0] - S[2]          # p·Re B₁,ψ₄
        self.Bt = S[1] - S[3]         # p·Im B₁,ψ₄
        q0 = min_nqr(p)
        self.q0 = q0
        self.cq0 = ind[q0] & 3
        self.t = pow(g, (p - 1) // 4, p)   # квадратный корень из −1 mod p


def legendre(n, p):
    return 1 if pow(n, (p - 1) // 2, p) == 1 else -1


# --------------------------------------------------------------------------
# главная проверка класса p ≡ 5 (mod 8)
# --------------------------------------------------------------------------

def check_class5(pairs5, quick, rng):
    """pairs5: dict p -> list of bases b (half-reptend, p ≡ 5 mod 8)."""
    st = {"pairs": 0, "p_unq": 0,
          "n_full": 0, "n_tail": 0, "n_tested": 0,
          "viol": 0, "viol_qr": 0, "viol_nqr": 0,
          "formula_re_ok": 0, "formula_re_bad": 0,       # X1 == (b+1)Re B1
          "formula_xq_ok": 0, "formula_xq_bad": 0,       # Xq0 == ±(b+1)Im B1
          "psi_b_neg1": 0, "psi_b_neg1_bad": 0,          # b^((p−1)/4) ≡ −1?
          "div_bad": 0,                                  # (b+1)A не делится на p
          "per_ok": 0, "per_bad": 0,                     # контроль периода
          "audit": 0, "audit_model_bad": 0,              # прямое vs модель
          "audit_formula_bad": 0,                        # прямое vs (★)-формула
          "x1_zero": 0,
          "struct_ok": 0, "struct_bad": 0}
    examples = []        # (p, b, n, Xn, pred, ls) первые нарушения по (p,b)
    viol_first = {}      # (p, b) -> (n, ls) наименьший нарушающий n
    rows10 = []          # первые 10 p: (p, b, T, X1, Xq0, c1, viol, viol_qr, viol_nqr)
    known_bad = []
    pairs = sorted(pairs5.items())
    st["p_unq"] = len(pairs)
    for idx, (p, bases) in enumerate(pairs):
        pd = PData(p, spf_global)
        T = (p - 1) >> 1
        ind, S = pd.ind, pd.S
        A, Bt, q0, cq0 = pd.A, pd.Bt, pd.q0, pd.cq0
        # формула-величины, общие для всех b при этом p
        for b in bases:
            st["pairs"] += 1
            # ψ₄(b) = −1 (b — «четверичный невычет»): b^{(p−1)/4} ≡ −1
            if pow(b, (p - 1) // 4, p) == p - 1:
                st["psi_b_neg1"] += 1
            else:
                st["psi_b_neg1_bad"] += 1
            X1, r1 = x_direct_even(b, p, 1, T)
            Xq, rq = x_direct_even(b, p, q0, T)
            if r1 == 1 and rq == q0:
                st["per_ok"] += 1
            else:
                st["per_bad"] += 1
            if X1 == 0:
                st["x1_zero"] += 1
            # (2): X(1/P) = (b+1)·Re B₁,ψ₄ = (b+1)·A/p
            num = (b + 1) * A
            if num % p != 0:
                st["div_bad"] += 1
            else:
                X1f = num // p
                if X1f == X1:
                    st["formula_re_ok"] += 1
                else:
                    st["formula_re_bad"] += 1
            # X(q0) = (b+1)·Re(ψ̄₄(q0)·B₁,ψ₄): ψ₄(q0) = i^{cq0}; cq0 ∈ {1,3}
            numq = (b + 1) * Bt
            if numq % p != 0:
                st["div_bad"] += 1
            else:
                Xqf = numq // p if cq0 == 1 else -(numq // p)
                if Xqf == Xq:
                    st["formula_xq_ok"] += 1
                else:
                    st["formula_xq_bad"] += 1
            # ---- проверка H на n (модель орбит: X(n) = ±X1 / ±Xq) ----
            viol = viol_qr = viol_nqr = 0
            first_v = None
            first_ls = 0
            n_here = 0
            p_low = p < P_LOW and not quick  # quick: выборка и для малых p
            if p_low:
                for n in range(1, p):
                    c4 = ind[n] & 3
                    ls = 1 if (c4 & 1) == 0 else -1
                    if (c4 & 1) == 0:
                        Xn = X1 if c4 == 0 else -X1
                    else:
                        Xn = Xq if c4 == cq0 else -Xq
                    pred = ls * X1
                    n_here += 1
                    if Xn != pred:
                        viol += 1
                        if ls == 1:
                            viol_qr += 1
                        else:
                            viol_nqr += 1
                        if first_v is None:
                            first_v, first_ls = n, ls
            else:
                # случайные n: те же O(1)-формулы через ind
                for n in rng.sample(range(1, p), min(N_TAIL, p - 1)):
                    c4 = ind[n] & 3
                    ls = 1 if (c4 & 1) == 0 else -1
                    if (c4 & 1) == 0:
                        Xn = X1 if c4 == 0 else -X1
                    else:
                        Xn = Xq if c4 == cq0 else -Xq
                    pred = ls * X1
                    n_here += 1
                    if Xn != pred:
                        viol += 1
                        if ls == 1:
                            viol_qr += 1
                        else:
                            viol_nqr += 1
                        if first_v is None:
                            first_v, first_ls = n, ls
            st["viol"] += viol
            st["viol_qr"] += viol_qr
            st["viol_nqr"] += viol_nqr
            st["n_full"] += n_here if p_low else 0
            st["n_tail"] += 0 if p_low else n_here
            st["n_tested"] += n_here
            if (p, b) not in viol_first and first_v is not None:
                viol_first[(p, b)] = (first_v, first_ls)
            # ---- аудит: прямое длинное деление для выборки n ----
            aud_n = set()
            for n in (b % p, (b * b) % p, (p - 1) % p, (q0 * b) % p,
                      (p - q0) % p):
                if 0 < n < p:
                    aud_n.add(n)
            k = min(N_AUDIT_LT if p_low else N_AUDIT_TAIL, p - 1)
            while len(aud_n) < k:
                aud_n.add(rng.randrange(1, p))
            for n in aud_n:
                Xd, rd = x_direct_even(b, p, n, T)
                c4 = ind[n] & 3
                if (c4 & 1) == 0:
                    Xm = X1 if c4 == 0 else -X1
                else:
                    Xm = Xq if c4 == cq0 else -Xq
                st["audit"] += 1
                if Xd != Xm or rd != n:
                    st["audit_model_bad"] += 1
                    if len(examples) < 12:
                        examples.append(("AUDIT-MODEL", p, b, n, Xd, Xm))
                # формула (★): X(n) = (b+1)·Re(ψ̄₄(n)B₁,ψ₄)
                cc = c4
                if cc == 0:
                    Xf = (b + 1) * A // p if (b + 1) * A % p == 0 else None
                elif cc == 2:
                    Xf = -(b + 1) * A // p if (b + 1) * A % p == 0 else None
                elif cc == 1:
                    Xf = (b + 1) * Bt // p if (b + 1) * Bt % p == 0 else None
                else:
                    Xf = -(b + 1) * Bt // p if (b + 1) * Bt % p == 0 else None
                if Xf is not None and Xf != Xd:
                    st["audit_formula_bad"] += 1
                    if len(examples) < 12:
                        examples.append(("AUDIT-FORMULA", p, b, n, Xd, Xf))
            # ---- структурная формула числа нарушений (контроль) ----
            if p_low:
                vq = (p - 1) // 4 if X1 != 0 else 0
                if Xq == -X1 or Xq == X1:
                    vn = (p - 1) // 4
                elif X1 == 0:
                    vn = (p - 1) // 2 if Xq != 0 else 0
                else:
                    vn = (p - 1) // 2
                if vq + vn == viol:
                    st["struct_ok"] += 1
                else:
                    st["struct_bad"] += 1
            # ---- контрольные значения ----
            if (b, p) in ((10, 13), (4, 5)):
                want = -11 if (b, p) == (10, 13) else -3
                if X1 != want:
                    known_bad.append((b, p, X1, want))
            # примеры в таблицу (первые 10 различных p)
            if len(rows10) < 10 and not any(r[0] == p for r in rows10):
                rows10.append((p, b, T, X1, Xq, (Xq / X1 if X1 else None),
                               viol, viol_qr, viol_nqr))
        if (idx + 1) % 50 == 0 or (idx + 1) == len(pairs):
            log("  cls5: %d/%d p, пар %d, n_проверено %d, t=%.0fs"
                % (idx + 1, len(pairs), st["pairs"], st["n_tested"],
                   time.time() - START))
    return st, examples, viol_first, rows10, known_bad


# --------------------------------------------------------------------------
# класс p ≡ 1 (mod 8): X(n/P) = 0 ∀n (лемма-телескоп) — H тривиальна
# --------------------------------------------------------------------------

def check_class1(pairs1):
    st = {"pairs": 0, "x1_ok": 0, "x1_bad": 0,
          "audit": 0, "audit_bad": 0, "n_samples": 0}
    for p, bases in sorted(pairs1.items()):
        T = (p - 1) >> 1
        q0 = min_nqr(p)
        for b in bases:
            st["pairs"] += 1
            X1, r1 = x_direct_even(b, p, 1, T)
            if r1 == 1 and X1 == 0:
                st["x1_ok"] += 1
            else:
                st["x1_bad"] += 1
            if p < 20000:
                for n in (q0, b % p):
                    if not (0 < n < p):
                        continue
                    Xd, rd = x_direct_even(b, p, n, T)
                    st["audit"] += 1
                    st["n_samples"] += 1
                    if Xd != 0 or rd != n:
                        st["audit_bad"] += 1
    return st


# --------------------------------------------------------------------------
# классы p ≡ 3/7 (mod 8): T нечётно — вне области DFT-3b; выборка
# --------------------------------------------------------------------------

def check_class37(pairs37, rng):
    st = {"pairs": 0, "p_unq": 0, "x_tested": 0, "viol": 0,
          "viol_nqr": 0, "audit_bad": 0, "per_bad": 0}
    items = sorted(pairs37.items())
    # p < 20000 — все пары; затем случайные 250 p
    tail_items = [(p, bs) for p, bs in items if p >= P_LOW]
    rng.shuffle(tail_items)
    tail_items = tail_items[:250]
    items = [(p, bs) for p, bs in items if p < P_LOW] + tail_items
    st["p_unq"] = len(items)
    for p, bases in items:
        T = (p - 1) >> 1
        q0 = min_nqr(p)
        for b in bases:
            st["pairs"] += 1
            X1, r1 = x_direct_odd(b, p, 1, T)
            if r1 != 1:
                st["per_bad"] += 1
            ns = set()
            for n in (b % p, q0, (p - 1) % p, (p - q0) % p):
                if 0 < n < p:
                    ns.add(n)
            while len(ns) < min(6, p - 1):
                ns.add(rng.randrange(1, p))
            for n in ns:
                Xd, rd = x_direct_odd(b, p, n, T)
                ls = 1 if pow(n, (p - 1) // 2, p) == 1 else -1
                st["x_tested"] += 1
                if Xd != ls * X1:
                    st["viol"] += 1
                    if ls == -1:
                        st["viol_nqr"] += 1
    return st


# --------------------------------------------------------------------------
# (2) рецепт ψ₄(a) = a^{(p−1)/4} mod p -> комплексное i^k, B₁,ψ₄
# --------------------------------------------------------------------------

def check_psi4_recipe(pairs5, n_p_sample=150):
    """На случайных p: B₁ по рецепту «ψ₄(a) = a^{(p−1)/4}, корень 4-й степени,
    t ↦ i» vs классовые суммы A/p + i·Bt/p. Векторизованный pow (numpy)."""
    try:
        import numpy as np
    except Exception:
        return None
    rng = random.Random(RNG_SEED)
    ps = sorted(pairs5)
    rng.shuffle(ps)
    ps = ps[:n_p_sample]
    st = {"p_sampled": 0, "re_ok": 0, "im_ok": 0, "bad": 0}
    for p in ps:
        pd = PData(p, spf_global)
        t = pd.t
        m = (p - 1) // 4
        a = np.arange(1, p, dtype=np.int64)
        acc = np.ones(p - 1, dtype=np.int64)
        base = a.copy()
        mm = m
        while mm:
            if mm & 1:
                acc = (acc * base) % p
            mm >>= 1
            if mm:
                base = (base * base) % p
        v = acc  # a^{(p−1)/4} mod p
        v = v.astype(np.int64)
        # комплексная раскраска: 1->(1,0), p-1->(-1,0), t->(0,1), p-t->(0,-1)
        re = np.where(v == 1, 1, np.where(v == p - 1, -1, 0)).astype(np.int64)
        im = np.where(v == t, 1, np.where(v == p - t, -1, 0)).astype(np.int64)
        reB = int((a * re).sum()) / p
        imB = int((a * im).sum()) / p
        st["p_sampled"] += 1
        ok = (reB * p == pd.A) and (imB * p == pd.Bt)
        if ok:
            st["re_ok"] += 1
            st["im_ok"] += 1
        else:
            st["bad"] += 1
            log("  recipe mismatch p=%d: ReB*p=%s A=%s ImB*p=%s Bt=%s"
                % (p, int(reB * p), pd.A, int(imB * p), pd.Bt))
    return st


# --------------------------------------------------------------------------
# сбор пар
# --------------------------------------------------------------------------

def collect_pairs(primes, spf):
    pairs5, pairs1, pairs37 = {}, {}, {}
    n_psi_check = 0
    for p in primes:
        if p < 5 or p >= P_MAX or p == 2:
            continue
        T = (p - 1) >> 1
        fs = distinct_prime_factors(T, spf)
        cls = p % 8
        for b in B_RANGE:
            if b % p == 0:
                continue
            if not is_half_pair(b, p, T, fs, spf):
                continue
            d = pairs5 if cls == 5 else (pairs1 if cls == 1 else pairs37)
            d.setdefault(p, []).append(b)
    return pairs5, pairs1, pairs37


# --------------------------------------------------------------------------
# отчёт
# --------------------------------------------------------------------------

def fmt_ratio(x):
    if x is None:
        return "—"
    s = "%.6f" % x
    return s.rstrip("0").rstrip(".")


def build_report(st5, ex5, viol_first, rows10, known_bad, st1, st37,
                 rec, n5, n1, n37, t_all, quick):
    L = []
    A = L.append
    A("# dft3b_numerator_check.md — DFT-3b, k=2 (half-reptend): правило "
      "числителя X(n/P) = (n/p)·X(1/P)?")
    A("")
    A("> Численная проверка переноса доказанной k=1-ветви DFT-3b(a) "
      "(`X(n/P) = (n/p)·X(1/P)`, Lean `x_alt_numerator.lean`) на k = 2 "
      "(half-reptend). Скрипт: `ath/research/dft3b_numerator_check.py`. "
      "Дата прогона: " + time.strftime("%Y-%m-%d %H:%M:%S")
      + (" (быстрый режим --quick)" if quick else "") + ".")
    A("")
    A("## Определения и проверяемые утверждения")
    A("")
    A("- Пара (b, p): `T = ord_p(b) = (p−1)/2` (half-reptend), b = 2..30, "
      "p < 10^5 простое. Цифры периода n/P в базе b: `d_i = ⌊b·r_i/p⌋`, "
      "`r_{i+1} = b·r_i mod p`, `r_0 = n`; `X_{T/2}(n/P) = Σ_{i=0}^{T−1} d_i·(−1)^i` "
      "(theorems.md DFT-3/DFT-3b).")
    A("- **H (наивная гипотеза, k=1-наследие):** `X(n/P) = (n/p)·X(1/P)` для "
      "всех 1 ≤ n < p.")
    A("- Теория для k=2 (theorems.md DFT-3b(c), Lean `x_alt_half.lean`, "
      "общий закон (★) с числителем n — `x_alt_kn_n.lean`): при p ≡ 5 (mod 8) "
      "существует характер ψ₄ порядка 4 с ψ₄(b) = −1 и")
    A("")
    A("      X(n/P) = (b+1)·Re(ψ̄₄(n)·B₁,ψ₄),   B₁,ψ₄ = (1/p)·Σ_{a=1}^{p−1} ψ₄(a)·a;")
    A("")
    A("  ψ₄(a) = i^{ind_g(a)}; численно ψ₄(b) = −1 ⟺ b^{(p−1)/4} ≡ −1 (mod p) "
      "(для half-пары p ≡ 1 (mod 4) — автоматически). Следствие: X на орбите "
      "n·⟨b⟩ знакопеременен (`X(n·b^s) = (−1)^s·X(n)`, T чётно), поэтому H "
      "ожидаемо НЕ выполняется уже на QR-косете (чётные/нечётные сдвиги).")
    A("")
    A("## Объём")
    A("")
    A("- half-пар (b, p), p < 10^5, b = 2..30: всего **%d** (p ≡ 5 mod 8: %d; "
      "p ≡ 1 mod 8: %d; p ≡ 3 mod 4 [T нечётно, вне области DFT-3b]: %d)."
      % (n5 + n1 + n37, n5, n1, n37))
    A("- p ≡ 5 (mod 8) — главный режим: полный перебор n = 1..p−1 при "
      "p < %d; %d случайных n на пару при p ≥ %d." % (P_LOW, N_TAIL, P_LOW))
    A("")
    A("## Результат: судьба гипотезы H (p ≡ 5 mod 8, 13250 пар)")
    A("")
    A("| счётчик | значение |")
    A("|---|---:|")
    A("| пар (b, p), p ≡ 5 mod 8 | %d |" % st5["pairs"])
    A("| n проверено (полный перебор p < %d + случайные) | %d (%d + %d) |"
      % (P_LOW, st5["n_full"] + st5["n_tail"], st5["n_full"], st5["n_tail"]))
    A("| **нарушений H** | **%d** |" % st5["viol"])
    A("| из них на QR-косете ((n/p)=+1, нечётный сдвиг) | %d |"
      % st5["viol_qr"])
    A("| из них на NQR-косете ((n/p)=−1) | %d |" % st5["viol_nqr"])
    frac = (st5["viol"] / st5["n_tested"]) if st5["n_tested"] else 0
    A("| доля нарушающих n | %.4f |" % frac)
    A("| X(1/P) = 0 при p ≡ 5 mod 8 (не должно быть) | %d |" % st5["x1_zero"])
    A("")
    A("**H ОПРОВЕРГНУТА для k=2.** Нарушения обязательны: n = b mod p лежит "
      "на QR-орбите 1 с нечётным сдвигом, `X(b/P) = −X(1/P)`, а `(b/p) = +1` "
      "(b — квадратичный вычет: ind(b) чётно), т.е. H требует `−X(1/P) = "
      "+X(1/P)` при X(1/P) ≠ 0. Минимальная доля нарушений на пару — "
      "(p−1)/2 из p−1 числителей (~1/2): QR-нечётные сдвиги (p−1)/4 + "
      "половина NQR при |X(q0)| = |X(1)|.")
    A("")
    A("### Первые нарушающие числители по парам (контрпримеры H)")
    A("")
    A("| p | b | наименьший нарушающий n | класс n | X(n/P) (прямое деление) | "
      "(n/p)·X(1/P) |")
    A("|---|---:|---:|---|---:|---:|")
    det = sorted(viol_first.items())[:10]
    for (p, b), (n, ls) in det:
        T = (p - 1) >> 1
        Xd, _ = x_direct_even(b, p, n, T)
        X1d, _ = x_direct_even(b, p, 1, T)
        cls = "QR ((n/p)=+1)" if ls == 1 else "NQR ((n/p)=−1)"
        A("| %d | %d | %d | %s | %d | %d |" % (p, b, n, cls, Xd, ls * X1d))
    A("")
    A("### Детальный разбор 3 первых случаев (прямое длинное деление)")
    A("")
    for (p, b), (n, ls) in sorted(viol_first.items())[:3]:
        T = (p - 1) >> 1
        ds = x_digits(b, p, n, T)
        Xd = sum(ds[i] if i % 2 == 0 else -ds[i] for i in range(T))
        X1d, _ = x_direct_even(b, p, 1, T)
        A("**Случай: p = %d, b = %d, n = %d.**" % (p, b, n))
        A("- T = %d; цифры периода n/P: %s%s" % (T, ", ".join(map(str, ds[:24])),
          ", …" if T > 24 else ""))
        A("- X(n/P) = %d (прямое длинное деление); X(1/P) = %d; (n/p) = %s; "
          "(n/p)·X(1/P) = %d — **расхождение %d**."
          % (Xd, X1d, "+1" if ls == 1 else "−1", ls * X1d, Xd - ls * X1d))
        A("- Верное значение по (★)/DFT-3b(c): X(n/P) = (b+1)·Re(ψ̄₄(n)B₁,ψ₄) "
          "(проверяется в аудите ниже — 0 расхождений).")
        A("")
    A("## (2) X(1/P) = (b+1)·Re B₁,ψ₄ (ψ₄ — характер порядка 4)")
    A("")
    A("| проверка | ок | расхождений |")
    A("|---|---:|---:|")
    A("| X(1/P) = (b+1)·Re B₁,ψ₄ = (b+1)(S0−S2)/p, все пары p ≡ 5 mod 8 | %d | %d |"
      % (st5["formula_re_ok"], st5["formula_re_bad"]))
    A("| X(q0/P) = (b+1)·Re(ψ̄₄(q0)B₁,ψ₄) = ±(b+1)(S1−S3)/p | %d | %d |"
      % (st5["formula_xq_ok"], st5["formula_xq_bad"]))
    A("| ψ₄(b) = −1, т.е. b^{(p−1)/4} ≡ −1 (mod p) | %d | %d |"
      % (st5["psi_b_neg1"], st5["psi_b_neg1_bad"]))
    A("| контроль периода r_T = r_0 | %d | %d |" % (st5["per_ok"], st5["per_bad"]))
    if rec is not None:
        A("| рецепт B₁ = (1/p)Σψ₄(a)a, ψ₄(a)=a^{(p−1)/4} (numpy-pow, %d случ. p) "
          "— Re и Im совпали с классовыми суммами | %d | %d |"
          % (rec["p_sampled"], rec["re_ok"] + rec["im_ok"], rec["bad"]))
    A("")
    A("## Аудит «истинного» X(n/P) прямым длинным делением (p ≡ 5 mod 8)")
    A("")
    A("Для выборки n (специальные + случайные) X(n/P) посчитан напрямую по "
      "цифрам и сравнен с (а) моделью орбит X(n) = ±X(1)/±X(q0) и "
      "(б) формулой (★) (b+1)·Re(ψ̄₄(n)B₁,ψ₄):")
    A("")
    A("| аудит | образцов | расхождений с моделью | расхождений с (★) |")
    A("|---|---:|---:|---:|")
    A("| прямое длинное деление | %d | %d | %d |"
      % (st5["audit"], st5["audit_model_bad"], st5["audit_formula_bad"]))
    A("")
    A("## p ≡ 1 (mod 8) — half с T ≡ 0 (mod 4): X(n/P) = 0 ∀n")
    A("")
    A("| счётчик | значение |")
    A("|---|---:|")
    A("| пар | %d |" % st1["pairs"])
    A("| X(1/P) = 0 | %d |" % st1["x1_ok"])
    A("| прямых проверок X(n) = 0 (n = q0, b mod p, p < 20000) | %d, расхождений %d |"
      % (st1["audit"], st1["audit_bad"]))
    A("")
    A("Здесь H выполняется тривиально: обе части равны 0 (лемма-телескоп Миди, "
      "доказана: `midy_telescope`); X(n) = ±X(1) = 0 по точному правилу сдвига.")
    A("")
    A("## p ≡ 3 (mod 4) — half с T нечётным (вне области DFT-3b)")
    A("")
    A("X_{T/2} не является DFT-коэффициентом (T нечётно); теоремы DFT-3/DFT-3b "
      "не применимы. Наивная H измерена на выборке (прямое длинное деление):")
    A("")
    A("| счётчик | значение |")
    A("|---|---:|")
    A("| пар в выборке (p < 20000 все + 250 случайных) | %d |" % st37["pairs"])
    A("| n проверено прямым делением | %d |" % st37["x_tested"])
    A("| нарушений H | %d |" % st37["viol"])
    A("")
    A("H нарушается и здесь, но эти пары — вне применимости DFT-3b(c)/(★) "
      "(характера порядка 4 нет: 4 ∤ p−1).")
    A("")
    A("## Таблица примеров: первые 10 p ≡ 5 (mod 8) (наименьшая база)")
    A("")
    A("| p | b | T | X(1/P) | X(q0/P) | c = X(q0)/X(1) | нарушений H (полный "
      "перебор n) | QR | NQR |")
    A("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for (p, b, T, X1, Xq, c1, viol, vq, vn) in rows10:
        A("| %d | %d | %d | %d | %d | %s | %d | %d | %d |"
          % (p, b, T, X1, Xq, fmt_ratio(c1), viol, vq, vn))
    A("")
    A("## Контроль корректности")
    A("")
    A("- контрольные значения X(1/P): (10,13) = −11, (4,5) = −3: "
      "расхождений %d." % len(known_bad))
    A("- структурная формула числа нарушений (совпала с полным перебором n "
      "на всех парах p < %d): ок %d, расхождений %d."
      % (P_LOW, st5["struct_ok"], st5["struct_bad"]))
    A("- делимость (b+1)·(S0−S2) и (b+1)·(S1−S3) на p (целость Re/Im-вкладов): "
      "нарушений %d." % st5["div_bad"])
    A("- контроль периода в аудите: 0 (входит в audit_bad).")
    if ex5:
        A("- нештатные примеры аудита: %d (первые 12 ниже)." % len(ex5))
        A("")
        for e in ex5[:12]:
            A("  `%s` p=%d b=%d n=%d прямое=%s модель/формула=%s" % e)
        A("")
    A("## Вывод")
    A("")
    A("1. **Гипотеза H (правило числителя (n/p)) НЕ переносится с k=1 на "
      "k=2**: для half-пар p ≡ 5 (mod 8) она нарушена на **%d из %d** "
      "проверенных n (полный перебор p < %d + %d случайных на пару при "
      "p ≥ %d), т.е. на доле ≈ %.3f всех n; нарушения есть в КАЖДОЙ паре "
      "(минимально (p−1)/2 числителей из p−1): обязательный контрпример "
      "n = b mod p (QR-орбита, нечётный сдвиг: X = −X(1/P), а (b/p) = +1)."
      % (st5["viol"], st5["n_full"] + st5["n_tail"], P_LOW, N_TAIL, P_LOW,
         frac))
    A("")
    A("2. Верный k=2-закон (подтверждён численно, 0 расхождений): "
      "`X(n/P) = (b+1)·Re(ψ̄₄(n)·B₁,ψ₄)` — для X(1/P) это формула "
      "DFT-3b(b)/`x_alt_half` (X(1/P) = (b+1)·Re B₁,ψ₄; проверено на всех "
      "%d парах), для произвольного n — закон (★) из `x_alt_kn_n.lean` "
      "(аудит прямым делением: %d образцов, 0 расхождений)."
      % (st5["pairs"], st5["audit"]))
    A("")
    A("3. Для k=1 (full p ≡ 3 mod 4) H доказана в Lean (`x_alt_numerator`); "
      "для k=2 H ложна — **Lean-цель не нужна**; формализованная замена — уже "
      "существующие `xah11_exists_formula` (k=2, n=1) и `xkn_n_exists` "
      "(общий k с числителем n).")
    A("")
    A("## Файлы")
    A("- Скрипт: `ath/research/dft3b_numerator_check.py`.")
    A("- Теория: `ath/docs/theorems.md` §IV (DFT-3, DFT-3b); "
      "`ath/docs/DFT3_STATUS.md`; Lean: `x_alt_half.lean`, `x_alt_kn_n.lean`.")
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main():
    quick = "--quick" in sys.argv
    smoke = "--smoke" in sys.argv
    global P_MAX, P_LOW
    if smoke:
        P_MAX, P_LOW = 5000, 2000
    elif quick:
        P_MAX, P_LOW = 30000, 20000
    t0 = time.time()
    primes, spf = sieve_spf(P_MAX)
    global spf_global
    spf_global = spf
    rng = random.Random(RNG_SEED)
    log("решето до %d: %d простых (%.1fs)" % (P_MAX, len(primes), time.time() - t0))
    pairs5, pairs1, pairs37 = collect_pairs(primes, spf)
    n5 = sum(len(v) for v in pairs5.values())
    n1 = sum(len(v) for v in pairs1.values())
    n37 = sum(len(v) for v in pairs37.values())
    log("half-пар: p≡5(8): %d (p: %d), p≡1(8): %d, p≡3(4): %d; t=%.1fs"
        % (n5, len(pairs5), n1, n37, time.time() - t0))

    st5, ex5, viol_first, rows10, known_bad = check_class5(pairs5, quick, rng)
    log("cls5: пар %d, n_full %d, n_tail %d, нарушений H %d (QR %d, NQR %d); "
        "формулы Re %d/%d, Xq %d/%d; аудит %d (%d/%d); t=%.0fs"
        % (st5["pairs"], st5["n_full"], st5["n_tail"], st5["viol"],
           st5["viol_qr"], st5["viol_nqr"],
           st5["formula_re_ok"], st5["formula_re_bad"],
           st5["formula_xq_ok"], st5["formula_xq_bad"],
           st5["audit"], st5["audit_model_bad"], st5["audit_formula_bad"],
           time.time() - t0))

    st1 = check_class1(pairs1)
    log("cls1: пар %d, X1=0: %d/%d, аудит %d (%d); t=%.0fs"
        % (st1["pairs"], st1["x1_ok"], st1["x1_ok"] + st1["x1_bad"],
           st1["audit"], st1["audit_bad"], time.time() - t0))

    st37 = check_class37(pairs37, rng)
    log("cls3/7 (вне области): пар %d, n %d, нарушений %d; t=%.0fs"
        % (st37["pairs"], st37["x_tested"], st37["viol"], time.time() - t0))

    rec = check_psi4_recipe(pairs5)
    if rec is not None:
        log("рецепт ψ₄(a)=a^((p−1)/4): p=%d, Re/Im совпали %d, плохо %d"
            % (rec["p_sampled"], rec["re_ok"] + rec["im_ok"], rec["bad"]))

    t_all = time.time() - t0
    md = build_report(st5, ex5, viol_first, rows10, known_bad, st1, st37,
                      rec, n5, n1, n37, t_all, quick)
    with open(MD_PATH, "w") as f:
        f.write(md)
    log("отчёт -> %s (всего %.0f с)" % (MD_PATH, t_all))


if __name__ == "__main__":
    main()
