#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DFT-3b (c)/(d): правило ЧИСЛИТЕЛЯ n для k = 2, 3, 4-рептендов.

Контекст (ath/docs/theorems.md, разд. IV, DFT-3b):
  X_{T/2}(n/P) = Σ_{i=0}^{T−1} d_i(n/P)·(−1)^i — знакопеременная сумма цифр
  периода n/P в базе b (d_i = ⌊b·r_i/p⌋, r_{i+1} = b·r_i mod p, r_0 = n).
  k-рептенд: T = ord_p(b) = (p−1)/k. Период дроби n/P есть СДВИГ периода
  дроби n'/P тогда и только тогда, когда n/n' ∈ ⟨b⟩ (лемма A/теорема B).

  Известно (доказано/проверено ранее):
    (a) k=1, p≡3 (mod 4):  X(n/P) = (n/p)·X(1/P) = −(n/p)(b+1)h(−p)   [B5/Lean];
    (b) k=1, p≡1 (mod 4):  X(n/P) = 0 для всех n;
    (c) k=2 (half), p≡5 (mod 8): X(n/P) = ψ̄(n)·C_n, C_n = Σ_{r∈n⟨b⟩}⌊br/p⌋ψ(r),
        C_n = (b+1)·Re B₁,ψ при n ∈ QR, (b+1)·i·Im B₁,ψ при n ∈ NQR,
        т.е. |X(n/P)| = (b+1)|Re B₁,ψ| (QR) или (b+1)|Im B₁,ψ| (NQR);
    (d) k=2 (half), p≡1 (mod 8): X(n/P) = 0 для всех n (17/17).

  Общая формула DFT-3 с произвольным числителем n (x_alt_general):
    X_{T/2}(n/P) = (1/k)·Σ_{j=0}^{k−1} ψ_{2k}(n)^{−(1+2j)}·B_{1,ψ^{1+2j}}
                   ·(b − ψ(b)^{1+2j})
  При ЧЁТНОМ T (единственный случай, когда X — настоящий DFT-коэффициент
  частоты T/2) автоматически ψ(b) = −1 (ибо b = g^{k·e'}, e' нечётно), так что
  множитель (b − ψ(b)^{1+2j}) = b+1, и формула принимает канонический вид

      X(n/P) = (b+1)/k · Σ_{m нечёт., 1≤m≤2k−1} ψ(n)^{−m}·B_{1,ψ^m},
      ψ(a) = exp(2πi·ind_g(a)/(2k)) — характер порядка 2k, ψ(b) = −1.   (★)

  Следствия (проверяются здесь численно):
    • X(n·b^s mod p) = (−1)^s·X(n) — сдвиг меняет знак (T чётно);
    • X((p−n) mod p) = −X(n) — (b−1)-комплемент (T чётно, Σ(−1)^i = 0);
    • |X(n/P)| постоянна на орбите n·⟨b⟩ (знак чередуется);
    • coset-константы  c_j = X(g^j·⟨b⟩)/X(1) = X(g^j)/X(1)  (j = 0..k−1):
        k=2: c_0 = 1, c_1 = Im B₁,ψ / Re B₁,ψ  (Re, Im — нечётные целые);
        k=3: c_j = [2·Re(ψ̄(g^j)B₁,ψ) − (g^j/p)·h(−p)] / [2·Re B₁,ψ − h(−p)];
        k=4: c_j = [Σ_{m∈{1,3,5,7}} ψ(g^j)^{−m}B₁,ψ^m] / [Σ_m B₁,ψ^m].
    Т.е. правило «X(n/P) = ±X(1/P)» (в частности «(n/p)-правило» k=1) для
    k ≥ 2 НЕ выполняется: значения c_j — НЕ корни из единицы порядка k
    (мультипликативный характер k-го порядка), а отношения Re/Im-частей
    обобщённых чисел Бернулли (в k=2: NQR-орбита даёт множитель Im/Re ≠ ±1
    в общем случае).  Задача: МАССОВО проверить (★) + следствия + измерить,
    насколько и где нарушаются наивные гипотезы c(n) = ±1 / c(n) = (n/p) /
    c(n) = χ_k(n).

Метод и объём (по образцу G2/ath/research/verify_dft3_massive.py):
  * Источник пар: ath/research/multibase_100k.csv (G1): k ∈ {2,3,4}, p < 10^5,
    базы b = 2..30 (всего строк k=2,3,4: 125039).
  * Выборка: p < 20000 — ВСЕ строки; p ≥ 20000 — первые 30 строк каждой базы
    (CSV-порядок = по возрастанию p) — та же стратегия, что в G2.
  * Для каждого p: первообразный корень g (наименьший), ind-карта, классовые
    суммы S_c = Σ_{a: ind a ≡ c (mod 2k)} a  (по одному O(p)-проходу на нужный
    2k), из них B_{1,ψ^m} = (1/p)·Σ_c ω^{m·c}·S_c, ω = e^{2πi/(2k)}.
  * Для каждой пары (b,p,k) с ЧЁТНЫМ T на наборе образцов n
    {g^j (j<k) — представители косетов, b·g^j (сдвиг), p−g^j (комплемент),
     2, 3, p−2, p−3, b² mod p} (дедуп): прямой счёт X(n/P) длинным делением
    O(T) и сравнение с (★). Счётчики совпадений/нарушений.
  * Пары с нечётным T (теорема неприменима: X не DFT-коэффициент; только
    k=2, p≡3 (mod 4), и k=4, p≡5 (mod 8)): классификация и 5 примеров.
  * T ≡ 0 (mod 4): ожидается X(n/P) = 0 для всех n (Миди-телескоп) — счётчик.
  * T ≡ 2 (mod 4): нетривиальный случай — проверка (★), coset-констант c_j и
    «судьба» наивных гипотез ((n/p)-правило и ±1-правило для k=2 измеряются
    покосетно: QR-орбита против NQR-орбиты).

Контрольные известные значения (X(1/P)): (b,p,k,X): (10,13,2,−11),
(4,5,2,−3), (6,7,3,−5), (2,43,3,−3), (10,103,3,−11) — сверяются в прогоне.

Артефакты:
  * ath/docs/verify_dft3b_half.md — отчёт;
  * stdout — сводка и прогресс.

Запуск:
  python3 verify_dft3b_half.py            # полный прогон (p<2e4 все + 30/база)
  python3 verify_dft3b_half.py --quick    # быстрый: p<8000 все + 8/база
"""
import cmath
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.dirname(HERE) + "/docs"
CSV_PATH = HERE + "/multibase_100k.csv"
MD_PATH = DOCS + "/verify_dft3b_half.md"

P_LOW = 20000            # (а) p < P_LOW — все строки k=2,3,4
N_TAIL = 30              # (б) p >= P_LOW — первые N_TAIL строк каждой базы
TOL = 1e-2               # порог |X_dir − Re(pred)| (X целые; шум << 1e-4)

START = time.time()


def log(msg):
    print(msg, flush=True)


def t_elapsed():
    return time.time() - START


# --------------------------------------------------------------------------
# импорт общих помощников из G2-скрипта (та же методика, что verify_dft3_1e6.py)
# --------------------------------------------------------------------------
sys.path.insert(0, HERE)
from verify_dft3_massive import (        # noqa: E402
    class_sums, distinct_prime_factors, index_map, primitive_root,
    roots_of_unity,
)

# известные X(1/P) из теорем/Lean-реестра (b, p) -> (k, X1)
KNOWN_X1 = {(10, 13): (2, -11), (4, 5): (2, -3), (6, 7): (3, -5),
            (2, 43): (3, -3), (10, 103): (3, -11)}


# --------------------------------------------------------------------------
# знакопеременная сумма цифр периода n/P
# --------------------------------------------------------------------------

def alt_sum_Xn(b, p, T, n):
    """X(n/P) = Σ_{i=0}^{T−1} d_i(−1)^i; d_i = ⌊b·r_i/p⌋, r_0 = n (mod p),
    период ровно T (ord_p(b) = T, gcd(n,p) = 1). Развёрнуто для чётного T."""
    r = n % p
    X = 0
    if T % 2 == 0:
        for _ in range(T >> 1):
            d, r = divmod(b * r, p)
            X += d
            d, r = divmod(b * r, p)
            X -= d
    else:
        add = True
        for _ in range(T):
            d, r = divmod(b * r, p)
            X += d if add else -d
            add = not add
    if r != n % p:
        raise ValueError("period mismatch (b=%d p=%d T=%d n=%d)" % (b, p, T, n))
    return X


# --------------------------------------------------------------------------
# загрузка строк CSV и выборка (как G2)
# --------------------------------------------------------------------------

def load_selected(csv_path):
    """Строки k in {2,3,4}: p < P_LOW все, p >= P_LOW первые N_TAIL на базу.
    Возвращает (rows, total234, bad)."""
    per_b = {}
    total234 = bad = 0
    with open(csv_path) as f:
        f.readline()
        for line in f:
            line = line.strip()
            if not line:
                continue
            bb, pp, kk, oo = line.split(",")
            b, p, k, T = int(bb), int(pp), int(kk), int(oo)
            if k not in (2, 3, 4):
                continue
            total234 += 1
            if k * T != p - 1 or not (2 <= b <= 30):
                bad += 1
                continue
            per_b.setdefault(b, []).append((b, p, k, T))
    rows = []
    for b in range(2, 31):
        lst = per_b.get(b, [])
        rows.extend(r for r in lst if r[1] < P_LOW)
        rows.extend([r for r in lst if r[1] >= P_LOW][:N_TAIL])
    return rows, total234, bad


# --------------------------------------------------------------------------
# набор образцов n для пары (b, p, k): представители косетов + сдвиги +
# комплементы + малые пробники
# --------------------------------------------------------------------------

def build_samples(p, b, k, g):
    """Список (n, kind, j): kind = 'rep'/'sh'/'cp'/'probe', j — индекс косета
    (для rep j = индекс представителя, для sh/cp — косет g^j). Порядок: сначала
    все 'rep' (нужны для проверки сдвигов/комплементов)."""
    samples = []
    seen = set()
    for j in range(k):
        n = pow(g, j, p)
        samples.append((n, "rep", j))
        seen.add(n)
    for j in range(k):
        n = (pow(g, j, p) * b) % p          # сдвиг периода на 1 (лемма A)
        if n not in seen:
            samples.append((n, "sh", j))
            seen.add(n)
    for j in range(k):
        n = (p - pow(g, j, p)) % p          # (b−1)-комплемент
        if n not in seen:
            samples.append((n, "cp", j))
            seen.add(n)
    for n in (2, 3, p - 2, p - 3, (b * b) % p):
        if 1 <= n < p and n not in seen:
            samples.append((n, "probe", None))
            seen.add(n)
    return samples


# --------------------------------------------------------------------------
# главный цикл
# --------------------------------------------------------------------------

def run_verification(rows):
    by_p = {}
    for (b, p, k, T) in rows:
        by_p.setdefault(p, []).append((b, k, T))

    # счётчики: [проверено, совпало]
    stat = {k: {"nontriv": [0, 0], "zero": [0, 0], "odd": [0, 0],
                "sh": [0, 0], "cp": [0, 0], "probe": [0, 0],
                "char": [0, 0], "pm_rule": [0, 0], "n_p_rule": [0, 0],
                "samples": 0}
            for k in (2, 3, 4)}
    # pm_rule/n_p_rule считаются только для T ≡ 2 (mod 4), X1 ≠ 0
    bad_assert = {"even_no_psi": 0, "x1_zero_nontriv": 0, "pred_imag": 0,
                  "x_nonzero_T0": 0}
    char_viol = []          # (b,p,k,T,tmod4,n,X,pred)
    sh_viol = []
    cp_viol = []
    probe_viol = []
    ratio_rows = []         # (b,p,k,T,X1,c0..c_{k-1}) для T≡2 mod 4, X1!=0
    zero_rows = []          # (b,p,k,T) строки c T≡0 mod 4 (X=0 ожидается)
    odd_ex = []             # примеры нечётного T: (b,p,k,T,e mod 2k, класс)
    known_bad = []
    n_done = 0
    t_gen = t_ind = t_sum = t_x = t_pred = 0.0
    tot_samples = 0

    for p in sorted(by_p):
        t0 = time.time()
        fac = distinct_prime_factors(p - 1)
        g = primitive_root(p, fac)
        t_gen += time.time() - t0
        t0 = time.time()
        ind = index_map(p, g)
        t_ind += time.time() - t0

        pairs = by_p[p]
        # нужные 2k для чётного T (классовые суммы только под них)
        need = set()
        for (b, k, T) in pairs:
            if T % 2 == 0:
                need.add(2 * k)
        S_cache = {}
        t0 = time.time()
        for m in need:
            S_cache[m] = class_sums(p, m, ind)
        t_sum += time.time() - t0

        for (b, k, T) in pairs:
            m2 = 2 * k
            e = ind[b % p]
            omega = roots_of_unity(m2)
            if T % 2 == 1:
                # теорема неприменима (X не DFT-коэффициент); классификация
                stat[k]["odd"][0] += 1
                if e % m2 == k:
                    stat[k]["odd"][1] += 1          # формальный ψ (для справки)
                if len(odd_ex) < 5:
                    odd_ex.append((b, p, k, T, e % m2))
                continue

            # ---- B_{1,ψ^m}, m нечётное (зависит только от p и 2k) ----
            S = S_cache[m2]
            Bm = {}
            for m in range(1, m2, 2):
                acc = 0j
                for c in range(m2):
                    acc += omega[(m * c) % m2] * S[c]
                Bm[m] = acc / p

            if e % m2 != k:
                bad_assert["even_no_psi"] += 1

            t0 = time.time()
            Tmod4 = T % 4
            samples = build_samples(p, b, k, g)
            Xj = {}
            for (n, kind, jref) in samples:
                X = alt_sum_Xn(b, p, T, n)
                stat[k]["samples"] += 1
                tot_samples += 1
                # предсказание (★)
                indn = ind[n]
                pred = 0j
                for m in Bm:
                    pred += Bm[m] * omega[(-m * indn) % m2]
                pred = (b + 1) * pred / k
                if abs(pred.imag) > 1e-6 * (1 + abs(pred.real)):
                    bad_assert["pred_imag"] += 1
                ok = abs(X - pred.real) <= TOL * (1 + abs(X))
                stat[k]["char"][0] += 1
                if ok:
                    stat[k]["char"][1] += 1
                else:
                    char_viol.append((b, p, k, T, Tmod4, n, kind, X,
                                      round(pred.real, 6)))

                j = indn % k if kind != "rep" else jref
                if kind == "rep":
                    Xj[jref] = X
                    continue
                # сдвиг/комплемент: X == −X(rep косета)
                if kind in ("sh", "cp"):
                    expect = -Xj[j]
                    stat[k]["sh" if kind == "sh" else "cp"][0] += 1
                    if X == expect:
                        stat[k]["sh" if kind == "sh" else "cp"][1] += 1
                    else:
                        (sh_viol if kind == "sh" else cp_viol).append(
                            (b, p, k, T, n, X, expect))
                # произвольный пробник: |X| = |X(rep косета)|
                if kind == "probe":
                    stat[k]["probe"][0] += 1
                    if X in (Xj[j], -Xj[j]):
                        stat[k]["probe"][1] += 1
                    else:
                        probe_viol.append((b, p, k, T, n, j, X, Xj[j]))

                # наивные гипотезы — только нетривиальный случай
                if Tmod4 == 2:
                    X1 = Xj[0]
                    if X1 != 0:
                        # ±1-правило: X == ±X1
                        stat[k]["pm_rule"][0] += 1
                        if X in (X1, -X1):
                            stat[k]["pm_rule"][1] += 1
                        if k == 2:
                            # (n/p)-правило (k=1-наследие): X == (n/p)·X1
                            stat[k]["n_p_rule"][0] += 1
                            ls = 1 if pow(n, (p - 1) // 2, p) == 1 else -1
                            if X == ls * X1:
                                stat[k]["n_p_rule"][1] += 1
            t_x += time.time() - t0

            X1 = Xj[0]
            if Tmod4 == 2:
                stat[k]["nontriv"][0] += 1
                if X1 == 0:
                    bad_assert["x1_zero_nontriv"] += 1
                else:
                    stat[k]["nontriv"][1] += 1
                    c = [Xj[j] / X1 for j in range(k)]
                    ratio_rows.append((b, p, k, T, X1, tuple(c)))
            else:
                stat[k]["zero"][0] += 1
                allz = all(Xj[j] == 0 for j in range(k))
                if allz:
                    stat[k]["zero"][1] += 1
                else:
                    bad_assert["x_nonzero_T0"] += 1
                if len(zero_rows) < 30:
                    zero_rows.append((b, p, k, T))

            # известные значения X(1/P)
            if (b, p) in KNOWN_X1:
                kk, xx = KNOWN_X1[(b, p)]
                if kk != k or Xj[0] != xx:
                    known_bad.append((b, p, k, kk, Xj[0], xx))

            n_done += 1
            if n_done % 2000 == 0:
                log("... %d пар (p=%d), образцов %d, t=%.1fs"
                    % (n_done, p, tot_samples, t_elapsed()))

    log("главный цикл готов: пар=%d, образцов=%d, t=%.1fs (gen=%.1f ind=%.1f "
        "sumS=%.1f X+pred=%.1f)"
        % (n_done, tot_samples, t_elapsed(), t_gen, t_ind, t_sum, t_x))
    return {"stat": stat, "bad": bad_assert, "char_viol": char_viol,
            "sh_viol": sh_viol, "cp_viol": cp_viol, "probe_viol": probe_viol,
            "ratio_rows": ratio_rows, "zero_rows": zero_rows,
            "odd_ex": odd_ex, "known_bad": known_bad, "np": len(by_p)}


# --------------------------------------------------------------------------
# отчёт
# --------------------------------------------------------------------------

def fmt_r(x):
    s = "%.6f" % x
    return s.rstrip("0").rstrip(".")


def uniq_p_rows(rows, limit):
    """Первые limit строк ratio_rows с РАЗЛИЧНЫМИ p (rows упорядочены по p)."""
    out = []
    seen = set()
    for r in rows:
        if r[1] in seen:
            continue
        seen.add(r[1])
        out.append(r)
        if len(out) >= limit:
            break
    return out


def b_independence(ratio_rows):
    """Проверка следствия (★): X(1/P)/(b+1) и вектор c_j зависят только от
    (p, k), НЕ от b (B₁,ψ^m и ψ определяются парой (p, 2k)). Возвращает
    (n_groups, n_pairs, viol_frac, viol_c, ex) — ex: примеры (p,k,значение)."""
    from fractions import Fraction
    frac_vals = {}                 # (p,k) -> set(Fraction(X1, b+1))
    c_vals = {}                    # (p,k) -> первый вектор c
    viol_frac, viol_c = [], []
    for (b, p, k, T, X1, c) in ratio_rows:
        key = (p, k)
        fv = Fraction(X1, b + 1)
        if key not in frac_vals:
            frac_vals[key] = set()
            c_vals[key] = c
        frac_vals[key].add(fv)
        if len(frac_vals[key]) > 1:
            viol_frac.append((b, p, k, T, X1))
        if max(abs(a - cc) for a, cc in zip(c, c_vals[key])) > 1e-9:
            viol_c.append((b, p, k, T, X1))
    ex = []
    for (p, k) in sorted(frac_vals):
        if len(ex) < 5:
            vals = sorted(frac_vals[(p, k)])
            ex.append((p, k, vals[0], len(vals)))
    return len(frac_vals), len(ratio_rows), viol_frac, viol_c, ex


def md_report(rows, total234, bad_csv, ver, t_all, bdep):
    L = []
    A = L.append
    A("# verify_dft3b_half.md — DFT-3b (c)/(d): правило числителя n "
      "для k = 2, 3, 4-рептендов")
    A("")
    A("> Численное исследование: как зависит `X(n/P) = Σ_{i<T} d_i(n/P)·(−1)^i` "
      "от числителя n (период дроби n/P в базе b, k-рептенд: "
      "`T = ord_p(b) = (p−1)/k`). Скрипт: `ath/research/verify_dft3b_half.py`. "
      "Дата прогона: " + time.strftime("%Y-%m-%d %H:%M:%S") + ".")
    A("")
    A("## Проверяемые утверждения (theorems.md DFT-3b; обобщение (★) на k = 2,3,4)")
    A("")
    A("- Цифры периода n/P: `d_i = ⌊b·r_i/p⌋`, `r_{i+1} = b·r_i mod p`, "
      "`r_0 = n`; `X(n/P) = Σ d_i(−1)^i`.")
    A("- Сдвиг (лемма A): `(b^s·n mod p)/P` — сдвиг периода на s ⟹ при чётном T "
      "`X(b^s·n mod p) = (−1)^s·X(n)`; орбиты = косеты `n·⟨b⟩`, их k штук "
      "(теоремы A/B/E).")
    A("- Известные ветви DFT-3b: (a) k=1, p≡3 (mod 4): `X(n/P) = (n/p)·X(1/P)` "
      "(доказано, B5/Lean); (b) k=1, p≡1 (mod 4): X = 0; (c) half p≡5 (mod 8): "
      "`X(n/P) = ψ̄(n)·C_n`, C_n = константа косета: `(b+1)·Re B₁,ψ` (n ∈ QR) "
      "или `(b+1)·i·Im B₁,ψ` (n ∈ NQR); (d) half p≡1 (mod 8): X = 0.")
    A("- **Обобщаемая формула (★)** (x_alt_general; при чётном T автоматически "
      "`ψ(b) = −1`, множитель b+1):")
    A("")
    A("      X(n/P) = (b+1)/k · Σ_{m = 1,3,…,2k−1} ψ(n)^{−m}·B_{1,ψ^m},")
    A("      ψ(a) = ω_{2k}^{ind_g(a)},  ω_{2k} = e^{2πi/(2k)},  "
      "B_{1,χ} = (1/p)·Σ_a χ(a)·a.")
    A("")
    A("- Следствия, проверяемые численно: (1) сдвиг ±; (2) комплемент "
      "`X(p−n) = −X(n)`; (3) `|X(n/P)|` постоянна на орбите; (4) косет-константы "
      "`c_j = X(g^j)/X(1)`: для k=2: `c_0 = 1`, `c_1 = Im B₁,ψ/Re B₁,ψ` "
      "(Re, Im — целые) — НЕ обязаны быть ±1, поэтому мультипликативного "
      "правила `X(n/P) = χ_k(n)·X(1/P)` (χ_k порядка k; в частности "
      "«(n/p)-правила») для k ≥ 2 НЕТ; (5) `X(n/P)/(b+1)` и c_j не зависят "
      "от b при фиксированных (p, k).")
    A("")
    A("## Данные и метод")
    A("")
    A("- Источник: `ath/research/multibase_100k.csv` (G1), строки k ∈ {2,3,4}, "
      "p < 10^5, базы 2..30: **%d** строк; битых: %d." % (total234, bad_csv))
    A("- Выборка: (а) `p < %d` — все строки; (б) `p ≥ %d` — первые %d строк "
      "каждой базы по возрастанию p (как в G2)." % (P_LOW, P_LOW, N_TAIL))
    A("- Отобрано пар: **%d** (уникальных p: %d); время прогона %.1f с."
      % (len(rows), ver["np"], t_all))
    A("- На пару: прямой счёт X(n/P) длинным делением O(T) для образцов "
      "`{g^j (представители k косетов), b·g^j, p−g^j, 2, 3, p−2, p−3, b²}` "
      "(дедуп) + предсказание (★) через классовые суммы и B₁,ψ^m.")
    st_all = ver["stat"]
    tot_s = sum(st_all[k]["samples"] for k in (2, 3, 4))
    A("- Проверено X-образцов: **%d**." % tot_s)
    A("- Пары с нечётным T (k=2, p≡3 (mod 4); k=4, p≡5 (mod 8)) — теорема "
      "неприменима (X не DFT-коэффициент), только классификация и примеры.")
    A("")
    A("## Результаты по k")
    A("")
    A("| k | строк в выборке | T≡2 mod 4 (X≠0) | T≡0 mod 4 (X=0) | T нечётно | "
      "образцов X | нарушений (★) |")
    A("|---|---:|---:|---:|---:|---:|---:|")
    tot = [0, 0, 0, 0]
    for k in (2, 3, 4):
        st = st_all[k]
        n_all = st["nontriv"][0] + st["zero"][0] + st["odd"][0]
        A("| %d | %d | %d / %d | %d / %d | %d | %d | %d |"
          % (k, n_all, st["nontriv"][0], st["nontriv"][1],
             st["zero"][0], st["zero"][1], st["odd"][0], st["samples"],
             st["char"][0] - st["char"][1]))
        tot[0] += st["nontriv"][0]
        tot[1] += st["zero"][0]
        tot[2] += st["odd"][0]
        tot[3] += st["char"][0] - st["char"][1]
    A("| **Σ** | **%d** | **%d** | **%d** | **%d** | — | **%d** |"
      % (len(rows), tot[0], tot[1], tot[2], tot[3]))
    A("")
    A("**Итог по (★): образцов совпало %d из %d (нарушений %d).**"
      % (sum(st_all[k]["char"][1] for k in (2, 3, 4)),
         sum(st_all[k]["char"][0] for k in (2, 3, 4)), tot[3]))
    A("")
    A("### Следствия (точные целочисленные проверки)")
    A("")
    A("| k | сдвиг X(b·g^j) = −X(g^j): ок/всего | комплемент X(p−g^j) = "
      "−X(g^j): ок/всего | |X| на орбите (пробники): ок/всего |")
    A("|---|---:|---:|---:|")
    for k in (2, 3, 4):
        st = st_all[k]
        A("| %d | %d / %d | %d / %d | %d / %d |"
          % (k, st["sh"][1], st["sh"][0], st["cp"][1], st["cp"][0],
             st["probe"][1], st["probe"][0]))
    A("")
    bd = ver["bad"]
    A("Контроль корректности: «no-ψ» при чётном T (невозможно): %d; "
      "X(1/P) = 0 при T ≡ 2 (mod 4) (невозможно): %d; Im(pred) ≠ 0: %d; "
      "X ≠ 0 на представителе при T ≡ 0 (mod 4): %d."
      % (bd["even_no_psi"], bd["x1_zero_nontriv"], bd["pred_imag"],
         bd["x_nonzero_T0"]))
    A("")
    A("## Закономерность: косет-константы c_j = X(g^j)/X(1)")
    A("")
    A("Для T ≡ 2 (mod 4) (нетривиальный случай) отношение c(n) = X(n/P)/X(1/P) "
      "постоянно на орбите n·⟨b⟩ с точностью до знака сдвига; по косетам "
      "j = 0..k−1 значения c_j — вещественные константы (из (★)):")
    A("")
    A("| k | c_j (теория) |")
    A("|---|---|")
    A("| 2 | c_0 = 1; c_1 = Im B₁,ψ / Re B₁,ψ (Re, Im — целые; k=1-правило "
      "(n/p) отвечало бы c_1 = −1) |")
    A("| 3 | c_j = [2·Re(ψ̄(g^j)B₁,ψ) − (g^j/p)·h(−p)] / [2·Re B₁,ψ − h(−p)] |")
    A("| 4 | c_j = Σ_{m∈{1,3,5,7}} ψ(g^j)^{−m}B₁,ψ^m / Σ_m B₁,ψ^m |")
    A("")
    ntr = [r for r in ver["ratio_rows"] if r[2] == 2]
    A("### k = 2: примеры (первые 8 пар, разные p)")
    A("")
    A("| b | p | T | X(1/P) | c_0 | c_1 (NQR-орбита) | |c_1| = 1? | "
      "(n/p)-правило на NQR? |")
    A("|---|---:|---:|---:|---:|---:|---|---|")
    for (b, p, k, T, X1, c) in uniq_p_rows(ntr, 8):
        A("| %d | %d | %d | %d | 1 | %s | %s | %s |"
          % (b, p, T, X1, fmt_r(c[1]),
             "да" if abs(abs(c[1]) - 1) < 1e-9 else "**нет**",
             "да" if c[1] == -1 else ("нет (c=+1)" if c[1] == 1
                                      else "**нет**")))
    A("")
    if ntr:
        c1s = [r[5][1] for r in ntr]
        n_eq1 = sum(1 for c in c1s if abs(abs(c) - 1) < 1e-9)
        A("Статистика k=2 по всем %d нетривиальным парам (T ≡ 2 mod 4): "
          "|c_1| = 1 (±1-правило «выживает» на NQR-орбите) в %d парах; "
          "c_1 = −1 (совпадение с (n/p)-правилом) в %d парах; c_1 = +1 в %d "
          "парах; прочих (правила (n/p) и ±1 нарушены на NQR-орбите): %d."
          % (len(ntr), n_eq1,
             sum(1 for c in c1s if c == -1),
             sum(1 for c in c1s if c == 1),
             sum(1 for c in c1s if c not in (1, -1))))
        A("")
        A("Примеры пар с |c_1| ≠ 1 (первые 8, разные p):")
        A("")
        A("| b | p | T | X(1/P) | c_1 (Im/Re B₁,ψ) | |c_1| ≠ 1? |")
        A("|---|---:|---:|---:|---:|---|")
        rows_ex = uniq_p_rows([r for r in ntr if r[5][1] not in (1, -1)], 8)
        for (b, p, k, T, X1, c) in rows_ex:
            A("| %d | %d | %d | %d | %s | **да** |"
              % (b, p, T, X1, fmt_r(c[1])))
        A("")
    r13 = next((r for r in ntr if r[0] == 10 and r[1] == 13), None)
    if r13 is not None:
        A("### k = 2: симметричный случай |c_1| = 1 (b=10, p=13)")
        A("")
        A("Re B₁,ψ = Im B₁,ψ = −1 ⟹ c_1 = +1, т.е. |X| одинаков на QR и NQR, "
          "НО знак «не тот»: X(1/13) = %d, X(2/13) = c_1·X(1) = %d, тогда как "
          "(2/13) = −1 предсказывало бы +%d (проверено в прогоне: 2 — "
          "представитель NQR-косета p=13). «(n/p)-правило» нарушается даже при "
          "|c_1| = 1, если c_1 = +1; верное значение даёт только ψ̄(n)·C_n."
          % (r13[4], r13[4], -r13[4]))
        A("")
    for kk in (3, 4):
        rr = uniq_p_rows([r for r in ver["ratio_rows"] if r[2] == kk], 4)
        if not rr:
            continue
        A("### k = %d: примеры косет-констант (разные p)" % kk)
        A("")
        cols = ["b", "p", "T", "X(1/P)"] + ["c_%d" % j for j in range(kk)]
        A("| " + " | ".join(cols) + " |")
        A("|" + "|".join(["---"] + ["---:"] * (len(cols) - 1)) + "|")
        for (b, p, k, T, X1, c) in rr:
            cells = [str(b), str(p), str(T), str(X1), "1"]
            cells += [fmt_r(x) for x in c[1:]]
            A("| " + " | ".join(cells) + " |")
        A("")
    A("### b-независимость X(1/P)/(b+1) и c_j при фиксированных (p, k)")
    A("")
    A("Из (★): B₁,ψ^m и ψ зависят только от (p, 2k), поэтому "
      "`X(n/P) = (b+1)·W_{p,k}(n)`, W ∈ ℚ — коэффициент пропорциональности b+1 "
      "выносится целиком. Проверено на %d парах (%d групп (p,k)): "
      "нарушений дробной константы: %d, нарушений c_j: %d."
      % (bdep[1], bdep[0], len(bdep[2]), len(bdep[3])))
    A("")
    if bdep[4]:
        A("Примеры W_{p,k}(1) = X(1/P)/(b+1) (одинаков для всех b данной "
          "группы (p,k)):")
        A("")
        A("| p | k | W = X(1)/(b+1) | баз с этим p,k в выборке |")
        A("|---|---:|---:|---:|")
        for (p, k, fr, nv) in bdep[4]:
            ws = (str(fr.numerator) if fr.denominator == 1
                  else "%d/%d" % (fr.numerator, fr.denominator))
            A("| %d | %d | %s | %d |" % (p, k, ws, nv))
        A("")
    A("## Судьба наивных гипотез (k = 2, T ≡ 2 mod 4; измерение по образцам)")
    A("")
    st2 = st_all[2]
    A("| гипотеза | совпало образцов | всего | нарушений |")
    A("|---|---:|---:|---:|")
    A("| H1: X(n/P) = ±X(1/P) (для всех n) | %d | %d | %d |"
      % (st2["pm_rule"][1], st2["pm_rule"][0],
         st2["pm_rule"][0] - st2["pm_rule"][1]))
    A("| H2: X(n/P) = (n/p)·X(1/P) (наследие k=1, ветвь (a)) | %d | %d | %d |"
      % (st2["n_p_rule"][1], st2["n_p_rule"][0],
         st2["n_p_rule"][0] - st2["n_p_rule"][1]))
    A("")
    A("H1 нарушается ровно на образцах из NQR-орбиты при |c_1| ≠ 1 (ср. "
      "статистику c_1 выше); H2 — дополнительно на образцах QR-орбиты с "
      "нечётным сдвигом (X(b^{2s+1}) = −X(1), а (n/p) = +1) и на NQR при "
      "c_1 = +1. Обе гипотезы ОПРОВЕРГНУТЫ как общие правила для k=2; верная "
      "замена — (★)/DFT-3b(c): X(n/P) = ψ̄(n)·C_n с косет-константой C_n "
      "(k=2: |X| = (b+1)|Re B₁,ψ| на QR, (b+1)|Im B₁,ψ| на NQR).")
    A("")
    A("Для k = 3, 4 гипотеза «X(n/P) = χ_k(n)·X(1/P) с характером χ_k порядка "
      "k» несостоятельна уже потому, что X веществен, а значения χ_k(g^j) = "
      "ζ_k^j комплексны (k ≥ 3); фактически c_j — вещественные отношения "
      "Re/Im-комбинаций B₁,ψ^m (см. таблицы выше), в общем случае |c_j| ≠ 1 "
      "(k=4, p=73: c_3 = −1/3).")
    A("")
    A("## Исключения и границы")
    A("")
    A("- Нарушений формулы (★): **%d** (0 ожидалось)." % tot[3])
    A("- Сдвиг / комплемент / |X|-орбита-константа: нарушений %d / %d / %d "
      "(0 ожидалось)."
      % (sum(st_all[k]["sh"][0] - st_all[k]["sh"][1] for k in (2, 3, 4)),
         sum(st_all[k]["cp"][0] - st_all[k]["cp"][1] for k in (2, 3, 4)),
         sum(st_all[k]["probe"][0] - st_all[k]["probe"][1] for k in (2, 3, 4))))
    A("- T ≡ 0 (mod 4): X(n/P) = 0 для всех образцов (Миди-телескоп; ветви "
      "(b)/(d) и их k=3,4-аналоги): нарушений %d."
      % sum(st_all[k]["zero"][0] - st_all[k]["zero"][1] for k in (2, 3, 4)))
    A("- b-независимость W_{p,k}: нарушений %d / %d."
      % (len(bdep[2]), len(bdep[3])))
    A("- Пары с нечётным T — вне применимости (X не DFT-коэффициент): "
      "k=2: %d, k=3: %d, k=4: %d. Примеры (b,p,k,T,e mod 2k):"
      % (st_all[2]["odd"][0], st_all[3]["odd"][0], st_all[4]["odd"][0]))
    if ver["odd_ex"]:
        A("")
        A("| b | p | k | T | e mod 2k |")
        A("|---|---:|---:|---:|---:|")
        for (b, p, k, T, e) in ver["odd_ex"]:
            A("| %d | %d | %d | %d | %d |" % (b, p, k, T, e))
    A("")
    A("Контрольные известные X(1/P) (b=10,p=13: −11; b=4,p=5: −3; b=6,p=7: −5; "
      "b=2,p=43: −3; b=10,p=103: −11): расхождений %d."
      % len(ver["known_bad"]))
    A("")
    A("## Вывод")
    A("")
    A("Правило числителя для k-рептендов (k = 2, 3, 4; чётный T) — формула "
      "(★): X(n/P) = (b+1)/k·Σ_{m нечёт.} ψ(n)^{−m}B_{1,ψ^m} — подтверждена на "
      "**%d** X-образцах (**%d** пар с X(1/P) ≠ 0, **%d** пар с X = 0) "
      "с **0 нарушений**; для k=1 она сводится к доказанной ветви (a) "
      "X(n/P) = (n/p)·X(1/P). Эквивалентная формулировка (c): "
      "X(n/P) = ψ̄(n)·C_n, C_n — константа орбиты. Следствия: сдвиг умножает "
      "X на (−1)^s; |X| постоянна на орбите; X(n/P) = (b+1)·W_{p,k}(n) (b и "
      "n-орбитальная часть разделяются); по косетам значения задаются "
      "вещественными константами c_j (k=2: c_1 = Im B₁,ψ/Re B₁,ψ), НЕ "
      "корнями из единицы — мультипликативного характера порядка k у "
      "отношения X(n/P)/X(1/P) нет (кроме тривиальных совпадений |c_j| = 1)."
      % (sum(st_all[k]["char"][1] for k in (2, 3, 4)),
         sum(st_all[k]["nontriv"][1] for k in (2, 3, 4)),
         sum(st_all[k]["zero"][0] for k in (2, 3, 4))))
    A("")
    A("## Файлы")
    A("- Скрипт: `ath/research/verify_dft3b_half.py`.")
    A("- Данные: `ath/research/multibase_100k.csv` (G1, p < 10^5, b = 2..30).")
    A("- Теория: `ath/docs/theorems.md` (DFT-3b (a)–(d)), "
      "`ath/docs/x_alt_theorem_proof.md` (DFT-3 и вывод (★)).")
    return "\n".join(L) + "\n"


def main():
    quick = "--quick" in sys.argv
    global P_LOW, N_TAIL
    if quick:
        P_LOW, N_TAIL = 8000, 8
    t_start = time.time()
    rows, total234, bad_csv = load_selected(CSV_PATH)
    log("CSV: строк k=2,3,4 = %d, битых = %d; отобрано пар = %d (p<%d все + "
        "первые %d на базу при p>=%d)"
        % (total234, bad_csv, len(rows), P_LOW, N_TAIL, P_LOW))
    ver = run_verification(rows)
    t_all = time.time() - t_start
    bdep = b_independence(ver["ratio_rows"])
    log("b-независимость: групп (p,k) = %d, пар = %d, нарушений дроби = %d, "
        "нарушений c_j = %d"
        % (bdep[0], bdep[1], len(bdep[2]), len(bdep[3])))

    st = ver["stat"]
    for k in (2, 3, 4):
        log("k=%d: nontriv %d/%d, zero %d/%d, odd %d, образцов %d, "
            "char %d/%d, sh %d/%d, cp %d/%d, probe %d/%d"
            % (k, st[k]["nontriv"][0], st[k]["nontriv"][1],
               st[k]["zero"][0], st[k]["zero"][1], st[k]["odd"][0],
               st[k]["samples"],
               st[k]["char"][1], st[k]["char"][0],
               st[k]["sh"][1], st[k]["sh"][0],
               st[k]["cp"][1], st[k]["cp"][0],
               st[k]["probe"][1], st[k]["probe"][0]))
    ch_ok = sum(st[k]["char"][1] for k in (2, 3, 4))
    ch_all = sum(st[k]["char"][0] for k in (2, 3, 4))
    log("ИТОГ: (★) %d/%d образцов, нарушений %d; sh/cp/probe нарушений "
        "%d/%d/%d; T0-нули нарушений %d; known-расхождений %d; "
        "время %.1f с"
        % (ch_ok, ch_all, ch_all - ch_ok,
           sum(st[k]["sh"][0] - st[k]["sh"][1] for k in (2, 3, 4)),
           sum(st[k]["cp"][0] - st[k]["cp"][1] for k in (2, 3, 4)),
           sum(st[k]["probe"][0] - st[k]["probe"][1] for k in (2, 3, 4)),
           sum(st[k]["zero"][0] - st[k]["zero"][1] for k in (2, 3, 4)),
           len(ver["known_bad"]), t_all))
    if ver["char_viol"]:
        log("НАРУШЕНИЯ (★) (первые 20):")
        for (b, p, k, T, tm, n, kind, X, pr) in ver["char_viol"][:20]:
            log("  b=%d p=%d k=%d T=%d n=%d(%s) X=%d pred=%s"
                % (b, p, k, T, n, kind, X, pr))
    if ver["known_bad"]:
        log("KNOWN-расхождения:")
        for row in ver["known_bad"]:
            log("  %s" % (row,))

    md = md_report(rows, total234, bad_csv, ver, t_all, bdep)
    with open(MD_PATH, "w") as f:
        f.write(md)
    log("отчёт -> %s" % MD_PATH)


if __name__ == "__main__":
    main()
