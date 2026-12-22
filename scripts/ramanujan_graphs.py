#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RAM-GRAPHS — разведка моста «Ramanujan-графы <-> наши DFT / графы Кэли».

Продолжение RAM-MAP (§3): сильная связь «Ramanujan graphs» доводится до
работающего моста. Содержание:

  [1] LPS. Почему буквальная комбинация p = q = 5 (d = 6, |PGL(2,5)| = 120)
      невозможна; два законных выхода:
        X^{13,5} (p=13, q=5 => PGL(2,5), 120 вершин, d = 14, порог 2*sqrt(13));
        X^{5,13} (p=5,  q=13 => PGL(2,13), 2184 вершин, d = 6, порог 2*sqrt(5)).
      Полные спектры (numpy.linalg.eigvalsh), топ-5 нетривиальных |lambda|.

  [2] Наши циркулянты на Z/p (p = 17, 19, 31, 61): S = {10, 10^{-1}} и
      S = {10^k, 10^{-k}, k = 1,2,3}. Литеральный (направленный) и
      симметризованный варианты; ДПФ индикатора S = спектр графа Кэли
      (проверка FFT); сравнение с 2*sqrt(d-1) = 2 (d=2) и 2*sqrt(5) (d=6).

  [3] Пэли q = 17, 29: полный спектр; точный мост «спектр Пэли = ДПФ нашего
      QR-окна» (суммы Гаусса): lambda_j = X_j(chi/2) - 1/2 = (chi(j)*sqrt(q)-1)/2;
      SFM двух кодирований: центрированный chi/2 (SFM = 1) и строгий
      0/1-индикатор (SFM = (q-1)/(q^2+1)); сканирование всех q < 10^4.

  [4] T38-RDS => Ramanujan (НОВОЕ). Симметризация решётки S = {(i, b^i)}
      в G = Z_{P-1} x Z_P: 2D-ДПФ плоско, |S_hat|^2 in {0, 1, P, (P-1)^2};
      граф Кэли на T = S u (-S) имеет d = |T| = 2(P-1) - |S n (-S)| и
      max |lambda| <= 2*sqrt(P) <= 2*sqrt(d-1) — явное (плотное) семейство
      Ramanujan-графов из нашей теоремы RDS <-> FR. Кросс-чек полными
      матрицами смежности для P = 7, 17, 19.

  [5] SFM (GM/AM мощностей) vs Рамануджан (l_inf-граница): формальное
      сравнение понятий на одном наборе окон/графов (числа).

Запуск: python3 ath/research/ramanujan_graphs.py
Пишет рядом ramanujan_graphs_results.txt.
"""
import math
import os
import platform
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def out(s=""):
    print(s, flush=True)
    OUT.append(str(s))


# ---------------------------------------------------------------- arithmetic
def factorize(n):
    res = {}
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            res[d] = res.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        res[m] = res.get(m, 0) + 1
    return res


def euler_phi(n):
    r = n
    for p in factorize(n):
        r -= r // p
    return r


def order_mod(n, b):
    if math.gcd(n, b) != 1:
        return 0
    phi = euler_phi(n)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def mobius(n):
    f = factorize(n)
    if any(e > 1 for e in f.values()):
        return 0
    return (-1) ** len(f)


def divisors(n):
    ds = [1]
    for p, e in factorize(n).items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def ramanujan_c(q, n):
    """Сумма Рамануджана c_q(n) (фон Штернек)."""
    return sum(d * mobius(q // d) for d in divisors(math.gcd(q, n)))


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


# ---------------------------------------------------------------- windows/DFT
def sfm(vals):
    """SFM канона wnw: GM/AM мощностей по k != 0; нуль => 0.0."""
    X = np.fft.fft(np.asarray(vals, dtype=float))
    P = np.abs(X[1:]) ** 2
    if np.any(P <= 0.0):
        return 0.0
    return float(np.exp(np.mean(np.log(P))) / np.mean(P))


def ptm(vals):
    X = np.abs(np.fft.fft(np.asarray(vals, dtype=float)))[1:]
    return float(X.max() / X.mean())


def circulant_max_nontriv(p, S):
    """|lambda|max по k != 0 циркулянта на Z/p со связным множеством S."""
    row = np.zeros(p)
    for s in S:
        row[s % p] += 1.0
    lam = np.abs(np.fft.fft(row))
    return float(lam[1:].max()), lam


def symmetrize(p, S):
    T = set()
    for s in S:
        T.add(s % p)
        T.add((-s) % p)
    T.discard(0)
    return sorted(T)


# ---------------------------------------------------------------- LPS (matrices)
def sqrt_m1(q):
    for i in range(1, q):
        if i * i % q == q - 1:
            return i
    raise ValueError("no sqrt(-1) mod %d" % q)


def reps_four_squares(p):
    """Решения a0^2+...+a3^2 = p, a0 > 0 нечётное, a1..a3 чётные."""
    reps = []
    r = math.isqrt(p)
    evens = [v for v in range(-r, r + 1) if v % 2 == 0]
    for a1 in evens:
        for a2 in evens:
            for a3 in evens:
                s = p - a1 * a1 - a2 * a2 - a3 * a3
                if s <= 0:
                    continue
                a0 = math.isqrt(s)
                if a0 * a0 == s and a0 % 2 == 1:
                    reps.append((a0, a1, a2, a3))
    return reps


def mat_mul(M, N, q):
    a, b, c, d = M
    e, f, g, h = N
    return ((a * e + b * g) % q, (a * f + b * h) % q,
            (c * e + d * g) % q, (c * f + d * h) % q)


def mat_norm(M, q):
    a, b, c, d = (x % q for x in M)
    for v in (a, b, c, d):
        if v:
            inv = pow(v, q - 2, q)
            return ((a * inv) % q, (b * inv) % q, (c * inv) % q, (d * inv) % q)
    raise ValueError("zero matrix")


def lps_generators(p, q):
    i = sqrt_m1(q)
    gens = set()
    for (a0, a1, a2, a3) in reps_four_squares(p):
        M = ((a0 + i * a1) % q, (a2 + i * a3) % q,
             (-a2 + i * a3) % q, (a0 - i * a1) % q)
        gens.add(mat_norm(M, q))
    return sorted(gens)


def build_group(gens, q):
    idm = (1, 0, 0, 1)
    idx = {idm: 0}
    order = [idm]
    head = 0
    while head < len(order):
        g = order[head]
        head += 1
        for s in gens:
            h = mat_norm(mat_mul(g, s, q), q)
            if h not in idx:
                idx[h] = len(order)
                order.append(h)
    return order, idx


def lps_build(p, q):
    """Полный граф X^{p,q}: adjacency + вспомогательные данные."""
    reps = reps_four_squares(p)
    gens = lps_generators(p, q)
    order, idx = build_group(gens, q)
    N = len(order)
    d = len(gens)
    A = np.zeros((N, N))
    perms = {}
    for s in gens:
        pr = np.empty(N, dtype=np.int64)
        for x in range(N):
            pr[x] = idx[mat_norm(mat_mul(order[x], s, q), q)]
        perms[s] = pr
        A[np.arange(N), pr] += 1.0
    return dict(reps=reps, gens=gens, order=order, idx=idx, A=A,
                perms=perms, N=N, d=d)


def spectrum_report(A, d, label):
    ev = np.linalg.eigvalsh(A)
    N = A.shape[0]
    trivial_mask = np.abs(np.abs(ev) - d) < 1e-7
    nontr = ev[~trivial_mask]
    lam2 = float(np.max(np.abs(nontr))) if nontr.size else 0.0
    bound = 2.0 * math.sqrt(d - 1)
    order = np.argsort(-np.abs(nontr))
    top5 = nontr[order[:5]]
    vals, cnts = np.unique(np.round(ev, 7), return_counts=True)
    out("  %s: N = %d, d = %d; спектр (значение x кратность):" % (label, N, d))
    out("    " + ", ".join("%+.4f x%d" % (v, m) for v, m in zip(vals, cnts)))
    out("    нетривиальных собств. значений: %d; top-5 по |lambda|: %s"
        % (nontr.size, ", ".join("%+.6f" % t for t in top5)))
    out("    max нетрив. |lambda| = %.10f; 2*sqrt(d-1) = %.10f; "
        "отношение = %.6f; Рамануджан: %s"
        % (lam2, bound, lam2 / bound, "ДА" if lam2 <= bound + 1e-7 else "НЕТ"))
    out("    контроль: sum lambda = %.3e (ожидание 0); sum lambda^2 = %.6f "
        "(ожидание N*d = %d)" % (float(ev.sum()), float((ev ** 2).sum()), N * d))
    assert abs(float((ev ** 2).sum()) - N * d) < 1e-5 * N * d
    assert abs(float(ev.sum())) < 1e-5 * N
    return ev, lam2, bound


# ================================================================ [1] LPS
out("=" * 78)
out("RAM-GRAPHS: Ramanujan-графы <-> наши DFT / графы Кэли (численная разведка)")
out("env: python %s, numpy %s" % (platform.python_version(), np.__version__))
out("=" * 78)
out()
out("=" * 78)
out("[1] LPS: p=q=5 невозможен; канонические X^{13,5} (120 вершин) и X^{5,13} (2184)")
out("=" * 78)

# --- 1a: буквальный p = q = 5
out("  1a. Буквальная комбинация задания p = 5, q = 5 (d = p+1 = 6, |PGL(2,5)| = 120):")
p0, q0 = 5, 5
reps0 = reps_four_squares(p0)
i0 = sqrt_m1(q0)  # i^2 = -1 mod 5: 2^2 = 4 = -1
dets = []
for (a0, a1, a2, a3) in reps0:
    M = ((a0 + i0 * a1) % q0, (a2 + i0 * a3) % q0,
         (-a2 + i0 * a3) % q0, (a0 - i0 * a1) % q0)
    dets.append((M[0] * M[3] - M[1] * M[2]) % q0)
out("      решений a0^2+...+a3^2 = 5 (a0>0 неч., ост. чётные): %d = p+1" % len(reps0))
out("      det(M) mod q для всех решений: %s (= p mod q = 0)"
    % sorted(set(dets)))
out("      => все генераторы вырождены mod q (det = 0), в GL(2,5) их нет,")
out("      нормировка скаляром det не меняет (0 * unit^2 = 0) => PGL(2,5)-граф")
out("      по рецепту LPS при p = q построить НЕЛЬЗЯ.")
out("      Два законных выхода с сохранением одной из сторон задания:")
out("        X^{13,5}:  p = 13 (вместо 5)  => PGL(2,5): 120 вершин, d = 14;")
out("        X^{5,13}:  q = 13 (вместо 5)  => PGL(2,13): 2184 вершины, d = 6.")
assert len(reps0) == p0 + 1 and set(dets) == {0}
out()

# --- 1b: X^{13,5} (PGL(2,5) = S5, 120 вершин, d = 14)
out("  1b. X^{13,5}: p = 13, q = 5 (13 не квадратичный вычет mod 5 => PGL(2,5)).")
B135 = lps_build(13, 5)
assert B135["N"] == 5 * (5 * 5 - 1) == 120
assert B135["d"] == 14
A135 = B135["A"]
assert np.abs(A135 - A135.T).max() < 0.5
out("      |<S>| = %d = |PGL(2,5)|; генераторов %d = p+1; степень d = %d; "
    "матрица симметрична" % (B135["N"], B135["d"], B135["d"]))
ev135, lam135, bound135 = spectrum_report(A135, 14, "X^{13,5}")
out()

# --- 1c: X^{5,13} (PGL(2,13), 2184 вершины, d = 6)
out("  1c. X^{5,13}: p = 5, q = 13 (5 не квадратичный вычет mod 13 => PGL(2,13)).")
B513 = lps_build(5, 13)
assert B513["N"] == 13 * (13 * 13 - 1) == 2184
assert B513["d"] == 6
A513 = B513["A"]
assert np.abs(A513 - A513.T).max() < 0.5
out("      |<S>| = %d = |PGL(2,13)|; генераторов %d = p+1; степень d = %d; "
    "матрица симметрична" % (B513["N"], B513["d"], B513["d"]))
out("      полный спектр 2184x2184 (numpy.linalg.eigvalsh):")
ev513, lam513, bound513 = spectrum_report(A513, 6, "X^{5,13}")
out()

# ================================================================ [2] наши циркулянты
out("=" * 78)
out("[2] Наши циркулянты на Z/p: S = {10, 10^{-1}} и S = {10^k, 10^{-k}, k=1,2,3}")
out("    Спектр абелева графа Кэли = ДПФ индикатора S: lambda_j = sum_s w^{js}.")
out("=" * 78)

PS = [17, 19, 31, 61]

out("  2a. S = {10, 10^{-1}} mod p (d = 2):")
out("      Литеральный S не замкнут по отрицанию (10^{-1} != -10 mod p), т.е. как")
out("      ОРИЕНТИРОВАННЫЙ циркулянт; |lambda_j| = 2|cos(pi*(10-10^{-1})*j/p)|.")
out("      Формальная граница Рамануджана d = 2: 2*sqrt(d-1) = 2.")
rows2a = []
for p in PS:
    a_inv = pow(10, -1, p)
    S = [10 % p, a_inv]
    lam_max_dir, lam_full = circulant_max_nontriv(p, S)
    lam_exact = 2.0 * math.cos(math.pi / p)  # gcd(10-10^{-1}, p) = 1 => max при j: k = +-1
    assert abs(lam_max_dir - lam_exact) < 1e-9
    Ss = symmetrize(p, S)
    lam_max_sym, _ = circulant_max_nontriv(p, Ss)
    bound_sym = 2.0 * math.sqrt(len(Ss) - 1)
    rows2a.append((p, a_inv, lam_max_dir, len(Ss), lam_max_sym, bound_sym))
    out("      p=%2d: 10^{-1}=%2d; направл.: max|lambda| = 2cos(pi/p) = %.6f < 2 "
        "(отнош. %.6f);" % (p, a_inv, lam_max_dir, lam_max_dir / 2.0))
    out("             симметризация S u (-S) = %s, d = %d: max|lambda| = %.6f, "
        "2sqrt(d-1) = %.6f, отн. = %.6f, Рамануджан: %s"
        % (Ss, len(Ss), lam_max_sym, bound_sym, lam_max_sym / bound_sym,
           "ДА" if lam_max_sym <= bound_sym + 1e-9 else "НЕТ"))
out("      Ответ на вопрос «границы»: при нечётном p максимум |lambda| = 2cos(pi/p)")
out("      строго МЕНЬШЕ 2 и стремится к 2 при p -> oo; |lambda| = 2 не достигается")
out("      (нужно j с 10j ≡ 0, т.е. j = 0). Зазор (2 - 2cos(pi/p)) ~ (pi/p)^2 -> 0,")
out("      т.е. формально «Рамануджан», но вырожденный экспандер (нормированный")
out("      зазор (d - lambda_2)/d ~ (pi/p)^2/2).")
out("      Для НЕОРИЕНТИРОВАННОГО графа нужна симметризация по отрицанию:")
out("      d = 4 (все четыре элемента различны), порог 2*sqrt(3) = 3.4641;")
for r in rows2a:
    out("        p=%2d: отн. = %.6f (%s)" % (r[0], r[4] / r[5],
                                           "ДА" if r[4] <= r[5] + 1e-9 else "НЕТ"))
out()

out("  2b. S = {10^k, 10^{-k}, k = 1,2,3} (d = 6): сравнение с 2*sqrt(5) = %.4f"
    % (2 * math.sqrt(5)))
out("      (i) литеральное 6-элементное множество (замкнуто по обращению);")
out("      (ii) симметризация по отрицанию T = +-{...} (НЕориентированный граф).")
rows2b = []
for p in PS:
    S = []
    for k in (1, 2, 3):
        S.append(pow(10, k, p))
        S.append(pow(10, -k, p))
    S = sorted(set(S))
    lam_max_dir, _ = circulant_max_nontriv(p, S)
    T = symmetrize(p, S)
    lam_max_sym, _ = circulant_max_nontriv(p, T)
    bound_sym = 2.0 * math.sqrt(len(T) - 1)
    rows2b.append((p, lam_max_dir, len(T), lam_max_sym, bound_sym))
    out("      p=%2d: |S| = %d, max|lambda| (лит.) = %.6f, отн. к 2sqrt5 = %.4f (%s)"
        % (p, len(S), lam_max_dir, lam_max_dir / (2 * math.sqrt(5)),
           "ДА" if lam_max_dir <= 2 * math.sqrt(5) + 1e-9 else "НЕТ"))
    out("             T = +-S: |T| = %d, max|lambda| = %.6f, 2sqrt(|T|-1) = %.6f, "
        "отн. = %.4f (%s)"
        % (len(T), lam_max_sym, bound_sym, lam_max_sym / bound_sym,
           "ДА" if lam_max_sym <= bound_sym + 1e-9 else "НЕТ"))
# масс-скан: как ведут себя «степенные» множества при росте p
bad_lit = []
bad_sym = []
worst_lit = (0.0, None)
worst_sym = (0.0, None)
cnt_s = 0
for p in primes_upto(5000):
    if p < 17:
        continue
    cnt_s += 1
    S = sorted({pow(10, k, p) for k in (1, 2, 3)} |
               {pow(10, -k, p) for k in (1, 2, 3)})
    lmax_lit, _ = circulant_max_nontriv(p, S)
    r_lit = lmax_lit / (2 * math.sqrt(5))
    if r_lit > 1.0 + 1e-12:
        bad_lit.append((p, r_lit))
    if r_lit > worst_lit[0]:
        worst_lit = (r_lit, p)
    T = symmetrize(p, S)
    lmax_sym, _ = circulant_max_nontriv(p, T)
    r_sym = lmax_sym / (2 * math.sqrt(len(T) - 1))
    if r_sym > 1.0 + 1e-12:
        bad_sym.append((p, r_sym))
    if r_sym > worst_sym[0]:
        worst_sym = (r_sym, p)
out("      СКАН p < 5000 (простых p >= 17: %d):" % cnt_s)
out("        литеральное d=6 (сравнение с 2sqrt5): нарушений %d; max отн. = "
    "%.4f (p=%d); первые: %s"
    % (len(bad_lit), worst_lit[0], worst_lit[1],
       [(p, round(r, 3)) for p, r in bad_lit[:8]]))
out("        симметризация T = +-S (d = 12; сравнение с 2sqrt11): нарушений %d; "
    "max отн. = %.4f (p=%d); первые: %s"
    % (len(bad_sym), worst_sym[0], worst_sym[1],
       [(p, round(r, 3)) for p, r in bad_sym[:8]]))
out("      ВЫВОД: на малых p (17,19) «степенные» множества формально проходят")
out("      границу, но запаса нет, и уже p=29 (симм.) / p=47 (лит.) дают нарушения;")
out("      масс-скан p < 5000: 646/663 (лит.) и 652/663 (симм.) вне границы, рост")
out("      отношения до 1.34/1.80 — равномерной границы (семейства) НЕТ:")
out("      у степеней 10 нет разностной структуры, в отличие от QR-разностного")
out("      множества Пэли (см. [3]) и RDS-решётки (см. [4]).")
out()

# --- 2c: явная сверка «ДПФ индикатора = спектр» (наши DFT-инструменты)
out("  2c. Явная сверка: собственные значения матрицы циркулянта == FFT(индикатор S)")
p_check = 17
S_check = [10, pow(10, -1, 17)]
row = np.zeros(p_check)
for s in S_check:
    row[s % p_check] += 1.0
A_c = np.zeros((p_check, p_check))
for i in range(p_check):
    for j in range(p_check):
        A_c[i, j] = row[(j - i) % p_check]
# ориентированный циркулянт не симметричен: общий eig, сравнение МОДУЛЕЙ (сорт.)
ev_c2 = np.linalg.eigvals(A_c)
lam_fft = np.fft.fft(row)
dev = float(np.max(np.abs(np.sort(np.abs(ev_c2)) - np.sort(np.abs(lam_fft)))))
out("      p=17, S={10,10^{-1}}: max| |eig(A)| - |FFT(1_S)| | = %.2e (сверка ДПФ)" % dev)
assert dev < 1e-9
# симметричный случай: eigvalsh + вещественность FFT
T_check = symmetrize(17, S_check)
row2 = np.zeros(17)
for s in T_check:
    row2[s] += 1.0
A_s = np.zeros((17, 17))
for i in range(17):
    for j in range(17):
        A_s[i, j] = row2[(j - i) % 17]
ev_s = np.linalg.eigvalsh(A_s)
lam_s = np.sort(np.fft.fft(row2).real)
dev2 = float(np.max(np.abs(ev_s - lam_s)))
out("      симметризация d=4: max|eigvalsh(A) - Re FFT(1_T)| = %.2e" % dev2)
assert dev2 < 1e-9
out("      => «наш DFT» буквально равен спектру графа Кэли на абелевой группе;")
out("      вопрос «Рамануджан?» = вопрос о sup-норме нетривиальных коэффициентов Фурье.")
out()

# ================================================================ [3] Пэли
out("=" * 78)
out("[3] Пэли q = 17, 29: точный мост «спектр Пэли = ДПФ нашего QR-окна»")
out("=" * 78)


def paley_adj(q):
    qr = sorted({(x * x) % q for x in range(1, q)})
    A = np.zeros((q, q))
    for x in range(q):
        for s in qr:
            A[x, (x + s) % q] = 1.0
    return A, set(qr)


for q in (17, 29):
    A, qr = paley_adj(q)
    d = (q - 1) // 2
    r1 = (math.sqrt(q) - 1) / 2
    r2 = (-math.sqrt(q) - 1) / 2
    ev = np.linalg.eigvalsh(A)
    model = np.array([d] + [r1] * ((q - 1) // 2) + [r2] * ((q - 1) // 2))
    dev = float(np.max(np.abs(np.sort(ev) - np.sort(model))))
    # мост: lambda_j = DFT(1_QR)_j = DFT(chi/2)_j - 1/2 = (chi(j)*sqrt(q)-1)/2
    chi = np.array([legendre(n, q) for n in range(q)])
    X_half = np.fft.fft(chi / 2.0)
    lam_qr = np.fft.fft(np.array([1.0 if (n in qr) else 0.0 for n in range(q)]))
    dev_bridge = float(np.max(np.abs(lam_qr[1:] - (X_half[1:] - 0.5))))
    dev_flat = float(np.max(np.abs(np.abs(X_half[1:]) - math.sqrt(q) / 2)))
    bound = 2.0 * math.sqrt(d - 1)
    ratio = abs(r2) / bound
    task_bound = math.sqrt(q - 5) if q >= 5 else float("nan")
    out("  q=%2d: d=(q-1)/2=%d; спектр = {%d} u {(-1+-sqrt(q))/2 = %+.6f / %+.6f, "
        "кратность %d}; откл. numpy = %.2e"
        % (q, d, d, r1, r2, (q - 1) // 2, dev))
    out("        max нетрив. |lambda| = %.6f; 2sqrt(d-1) = %.6f; отн. = %.6f "
        "=> Рамануджан: ДА" % (abs(r2), bound, ratio))
    out("        тестовая граница задания 2sqrt((q-5)/4) = %.6f: %s"
        % (task_bound, "ДА" if abs(r2) <= task_bound + 1e-12 else "НЕТ"))
    out("        мост: max|DFT(1_QR) - (DFT(chi/2) - 1/2)| = %.2e; "
        "max| |DFT(chi/2)| - sqrt(q)/2 | = %.2e (плоское QR-окно)"
        % (dev_bridge, dev_flat))
    out("        SFM: центрированное chi/2 = %.6f (ровно 1); строгий 0/1-индикатор = "
        "%.6f = (q-1)/(q+1) = %.6f; PTM: %.4f / %.4f"
        % (sfm(chi / 2.0), sfm([1.0 if n in qr else 0.0 for n in range(q)]),
           (q - 1) / (q + 1.0),
           1.0, ptm([1.0 if n in qr else 0.0 for n in range(q)])))
    assert dev < 1e-9 and dev_bridge < 1e-9 and dev_flat < 1e-9
    assert abs(sfm(chi / 2.0) - 1.0) < 1e-9
    assert abs(sfm([1.0 if n in qr else 0.0 for n in range(q)]) -
               (q - 1) / (q + 1.0)) < 1e-9

# скан всех простых q = 1 mod 4, q < 10^4
cnt = 0
worst = (0.0, None)
bad_task = []
for q in primes_upto(10000):
    if q % 4 != 1:
        continue
    cnt += 1
    d = (q - 1) // 2
    lam = (math.sqrt(q) + 1) / 2
    ratio = lam / (2 * math.sqrt(d - 1))
    if ratio > worst[0]:
        worst = (ratio, q)
    tb = math.sqrt(q - 5)
    if lam > tb + 1e-12:
        bad_task.append(q)
out("  Скан q = 1 (mod 4), q < 10^4: %d простых; max отношения = %.6f (q=%d);"
    % (cnt, worst[0], worst[1]))
out("    асимптотика отношения -> 1/(2*sqrt(2)) = %.6f; тестовая граница sqrt(q-5)"
    % (1 / (2 * math.sqrt(2))))
out("    нарушена только для q = %s (где она слабее границы Рамануджана)."
    % (bad_task if bad_task else "нет"))
assert worst[0] < 1.0
out()

# ================================================================ [4] T38-RDS
out("=" * 78)
out("[4] T38-RDS => Ramanujan (новое): симметризация решётки S={(i, b^i)}")
out("    в G = Z_{P-1} x Z_P; 2D-ДПФ плоско; T = S u (-S); спектр = 2Re S_hat.")
out("=" * 78)

full_reptend = [P for P in primes_upto(200) if order_mod(P, 10) == P - 1]
out("  Full-reptend P (base 10) до 200: %s" % full_reptend)
out()
out("  P | T | |S|-1 % |Shat|^2 values (counts) | |ov| | d=|T| | lam_max | "
    "bound* | 2sqrt(d-1) | отн. | Рамануджан")
rows4 = []
detail = {}
for P in full_reptend:
    m = P - 1
    b = 10 % P
    S = [(i, pow(b, i, P)) for i in range(m)]
    om1 = np.exp(2j * np.pi / m)
    om2 = np.exp(2j * np.pi / P)
    us = np.arange(m)
    vs = np.arange(P)
    Shat = np.zeros((m, P), dtype=complex)
    for (i, s) in S:
        Shat += np.outer(om1 ** (us * i), om2 ** (vs * s))
    mod2 = np.round(np.abs(Shat) ** 2, 6)
    vals, cnts = np.unique(mod2, return_counts=True)
    valmap = {v: int(c) for v, c in zip(vals, cnts)}
    exp_counts = {0.0: P - 2, 1.0: P - 1, float(P): (P - 2) * (P - 1),
                  float((P - 1) ** 2): 1}
    for v, c in exp_counts.items():
        assert valmap.get(round(v, 6), 0) == c, (P, v, valmap)
    # симметризация T = S u (-S). При P = 1 (mod 4) ровно два элемента
    # пересекаются (s = -s'), и сумма Shat + conj(Shat) считает их дважды:
    # lambda_T = 2*Re(Shat) - sum_{s in ov} Re chi(s), |ov| in {0, 2}.
    Sset = set(S)
    ov = [(i, s) for (i, s) in S if (((-i) % m, (-s) % P) in Sset)]
    T = set()
    for (i, s) in S:
        T.add((i % m, s))
        T.add(((-i) % m, (-s) % P))
    T.discard((0, 0))
    d = len(T)
    assert d == 2 * (P - 1) - len(ov)
    lam = 2.0 * Shat.real.copy()
    for (i, s) in ov:
        lam -= np.outer(om1 ** (us * i), om2 ** (vs * s)).real
    assert np.allclose(lam, lam.real)
    lam_flat = lam.reshape(-1)
    # нетривиальные характеры: все, кроме (0,0)
    lam_nt = np.delete(lam_flat, 0)
    lam_max = float(np.max(np.abs(lam_nt)))
    # |lambda| <= 2*sqrt(P) + |ov| (запас: |2Re Shat| <= 2sqrt(P))
    bound_rig = 2.0 * math.sqrt(P) + len(ov)
    bound = 2.0 * math.sqrt(d - 1)
    ok = lam_max <= bound + 1e-9
    assert bound_rig <= bound + 1e-9, (P, bound_rig, bound)
    rows4.append((P, d, lam_max, bound_rig, bound, lam_max / bound, ok))
    detail[P] = (S, T, lam, Shat)
    out("  %3d | %2d | %-22s | %4d | %4d | %.6f | %.6f | %.6f | %.4f | %s"
        % (P, m, str({k: v for k, v in sorted(valmap.items())}), len(ov), d,
           lam_max, bound_rig, bound, lam_max / bound, "ДА" if ok else "НЕТ"))
    assert ok
# точные проверки для контрольных P
for P in (7, 17, 19):
    m = P - 1
    S, T, lam, Shat = detail[P]
    assert np.allclose(Shat[0, 1:], -1.0, atol=1e-9)   # u=0, v!=0
    assert np.allclose(Shat[1:, 0], 0.0, atol=1e-9)    # v=0, u!=0
    for (u, v) in [(0, 1), (0, 2), (1, 1), (3, 2)]:
        if u < m and v < P:
            direct = sum(np.exp(2j * np.pi * (u * i / m + v * s / P))
                         for (i, s) in T)
            assert abs(direct - lam[u, v]) < 1e-9
out("  Контроль: S_hat(0,v) = -1 при v != 0 (полная группа F_P^* => сумма по всем")
out("  ненулевым остаткам), S_hat(u,0) = 0 при u != 0; lambda сверены с прямой")
out("  суммой характеров по T для P=7,17,19 (поправка на ov учтена).")
out()
# кросс-чек полной матрицей смежности (P = 7, 17, 19)
out("  Кросс-чек спектра полной матрицей смежности (N = P(P-1) = 42, 272, 342):")
for P in (7, 17, 19):
    m = P - 1
    S, T, lam, Shat = detail[P]
    verts = [(i, s) for i in range(m) for s in range(P)]
    idx = {v: k for k, v in enumerate(verts)}
    N = len(verts)
    A = np.zeros((N, N))
    for (i, s) in verts:
        x = idx[(i, s)]
        for (di, ds) in T:
            A[x, idx[((i + di) % m, (s + ds) % P)]] += 1.0
    assert int(A.sum(axis=1)[0]) == len(T)
    assert np.abs(A - A.T).max() < 0.5
    ev = np.linalg.eigvalsh(A)
    dev = float(np.max(np.abs(np.sort(ev) - np.sort(lam.reshape(-1)))))
    evs = np.sort(ev)[::-1]
    lam2 = float(evs[1])
    gap = (len(T) - lam2) / len(T)
    out("    P=%2d: N = %3d, d = %2d, max|eig - 2Re(Shat)| = %.2e; "
        "lambda_2 = %.6f; норм. зазор (d-lambda_2)/d = %.4f"
        % (P, N, len(T), dev, lam2, gap))
    assert dev < 1e-7
out()
out("  ВЫВОД [4]: T = S u (-S) даёт связный d-регулярный граф Кэли на абелевой")
out("  (циклической) группе Z_{P-1} x Z_P, спектр = 2Re 2D-ДПФ (с поправкой")
out("  -sum Re chi(s) по ov при P = 1 mod 4). По T38 |S_hat|^2 in {0,1,P,(P-1)^2},")
out("  значит max нетрив. |lambda| <= 2sqrt(P) + |ov| <= 2sqrt(P) + 2")
out("  <= 2sqrt(d-1) при P >= 17 (d = 2(P-1) - |ov| >= 2P-4; при P = 3 mod 4")
out("  поправки нет и годится P >= 3) — РАМАНУДЖАН для всех full-reptend P")
out("  (проверено численно все P < 200). Это явное плотное семейство")
out("  (d ~ 2P, N ~ P^2, т.е. d ~ 2sqrt(N)); отношение lambda_max/граница ~ 0.71")
out("  (запас ~sqrt(2)); кросс-чек полными матрицами: P = 7, 17, 19.")
out()

# ================================================================ [5] SFM vs Ramanujan
out("=" * 78)
out("[5] SFM (GM/AM мощностей, канон wnw) vs Рамануджан (l_inf-граница)")
out("=" * 78)
out("  Формально: для абелева графа Кэли спектр = ДПФ индикатора S (тождество, [2c]).")
out("  Рамануджан: max_{chi != 1} |DFT(1_S)(chi)| <= 2sqrt(d-1) — это l_inf-условие")
out("  на НЕТРИВИАЛЬНЫЕ коэффициенты Фурье с абсолютной шкалой 2sqrt(d-1).")
out("  SFM: GM/AM по |DFT(w)_k|^2 (k != 0) — масштабно-инвариантная «типичная»")
out("  ровность спектра окна w. Совпадение понятий — только в точке разностных")
out("  множеств (все нетривиальные |DFT| = const => SFM = 1 на неотрицательных,")
out("  спектр графа автоматом «плоский»).")
out()
out("  Числовые метрики (p = 97, если не оговорено):")
chi97 = np.array([legendre(n, 97) for n in range(97)])
qr97 = [1.0 if legendre(n, 97) == 1 else 0.0 for n in range(97)]
rng = np.random.default_rng(20260913)
perm97 = rng.permutation(97).astype(float)
perm97 = 2.0 * perm97 / 96.0 - 1.0
saw97 = np.arange(97, dtype=float)
unf = np.array([math.floor(103 * ((pow(103, i, 101)) % 101) / 101.0) % 103
                for i in range(100)], dtype=float)  # unfolded digits 1/101, b=103
unf = unf - unf.mean()

catalog = [
    ("chi/2 (центр. QR, длина p)", chi97 / 2.0, "Пэли-граф (носитель QR)"),
    ("chi (Лежандр, длина p)", chi97, "нет прямого графа"),
    ("строгий QR-индикатор 0/1", np.array(qr97), "Пэли-граф (тот же!)"),
    ("случайная перестановка [−1,1]", perm97, "случайное S (если симметр.)"),
    ("пила 0..N−1", saw97, "нет"),
    ("unfolded-цифры 1/101 (b=103)", unf, "нет"),
]
for name, w, graph in catalog:
    out("    %-34s SFM = %.6f; PTM = %.6f;  [%s]" % (name, sfm(w), ptm(w), graph))
# число «пары» окон/графов: строгий индикатор и chi/2 — один и тот же граф
out("    Замечание: chi/2 и строгий 0/1-индикатор дают ОДИН граф (Пэли), но")
out("    SFM = 1 против SFM = (p-1)/(p+1) (0.8889 при p=17): SFM зависит от")
out("    кодирования (сдвига на 1/2: DFT(0/1) = DFT(chi/2) - 1/2), а свойство")
out("    Рамануджана — от НОСИТЕЛЯ (графа) и не зависит. Расхождение понятий.")
out()
out("  А/Граф-метрики Рамануджана для тех же объектов (p = 97):")
d97 = 48
bound97 = 2 * math.sqrt(d97 - 1)
out("    Пэли p=97: max|lambda| = (sqrt(97)+1)/2 = %.6f; граница = %.6f; "
    "отн. = %.6f (асимптотика 1/(2sqrt2) = %.6f)"
    % ((math.sqrt(97) + 1) / 2, bound97, ((math.sqrt(97) + 1) / 2) / bound97,
       1 / (2 * math.sqrt(2))))
# случайные симметричные S
out("    Случайные симметричные S (по 20 seed'ов):")
for p in (97, 101, 211):
    for d in (6, 12):
        ratios = []
        for seed in range(20):
            r2 = np.random.default_rng(seed)
            half = []
            while len(half) < d // 2:
                a = int(r2.integers(1, p))
                if a not in half and (p - a) not in half:
                    half.append(a)
            S = set()
            for a in half:
                S.add(a)
                S.add(p - a)
            lmax, _ = circulant_max_nontriv(p, sorted(S))
            ratios.append(lmax / (2 * math.sqrt(len(S) - 1)))
        out("      p=%3d, d=%2d: среднее отн. = %.4f (min %.4f, max %.4f) — %s"
            % (p, d, float(np.mean(ratios)), float(np.min(ratios)),
               float(np.max(ratios)),
               "Рамануджан в среднем НЕТ" if np.mean(ratios) > 1 else "проходит"))
out()
out("  Итоговая таблица соответствий (см. отчёт):")
out("    DFT абелева Кэли  <->  спектр графа          — ТОЖДЕСТВО;")
out("    разностное множество <-> плоский |DFT| = sqrt(k-lambda)  — ТЕОРЕМА;")
out("    Рамануджан = l_inf-граница на нетрив. Фурье; SFM = GM/AM (типичная ровность);")
out("    связь: DS => оба свойства одновременно; обратное неверно.")

# ================================================================ [6] сводка
out()
out("=" * 78)
out("[6] СВОДКА RAM-GRAPHS")
out("=" * 78)
out("  LPS X^{13,5}: d=14, N=120, max нетрив. |lambda| = %.6f <= 2sqrt13 = %.6f "
    "(отн. %.4f)" % (lam135, bound135, lam135 / bound135))
out("  LPS X^{5,13}: d=6, N=2184, max нетрив. |lambda| = %.6f <= 2sqrt5 = %.6f "
    "(отн. %.4f; top-5 = +-4.249721)" % (lam513, bound513, lam513 / bound513))
out("  S={10,10^{-1}} (p=17,19,31,61): направленный max|lambda| = 2cos(pi/p) < 2;")
out("    симметризация d=4: отн. 0.965, 0.960 (p=17,19; ДА), 1.012, 1.129 (p=31,61; НЕТ).")
out("  S={10^k,10^{-k}} d=6 — см. [2b]: «степенные» множества НЕ семейство Рамануджана")
out("    (масс-скан p<5000: 646/663 (лит.) и 652/663 (симм.) вне границы);")
out("    Paley QR — ДА для всех 609 простых q<10^4 (отн. <= 0.809017 при q=5).")
out("  НОВОЕ [4]: T38-RDS-решётка после симметризации даёт явное Ramanujan-семейство")
out("    (d ~ 2P, N ~ P^2, lambda_max <= 2sqrt(P), отн. ~ 0.707).")
out("  SFM vs Рамануджан: аналогия — через тождество DFT=спектр и разностные")
out("    множества; различие — l_inf vs GM/AM, зависимость SFM от кодирования,")
out("    вырожденность наших периодов/циклов как экспандеров.")

with open(os.path.join(_HERE, "ramanujan_graphs_results.txt"), "w",
          encoding="utf-8") as f:
    f.write("\n".join(OUT) + "\n")
print("\n[written] ath/research/ramanujan_graphs_results.txt")
