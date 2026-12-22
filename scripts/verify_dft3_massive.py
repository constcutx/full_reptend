#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
G2 (ath/docs/ROADMAP_MULTIMACHINE.md): массовая численная верификация DFT-3 для
k = 2, 3, 4 — расширение прогона 64007: p < 10^5, базы b = 2..30.

Источник пар: ath/research/multibase_100k.csv (G1: b,p,k,ord для p < 10^5,
b = 2..30; ord_p(b) = (p-1)/k). Здесь ПЕРЕИСПОЛЬЗУЮТСЯ только строки k in {2,3,4}.

Проверяемая теорема (theorems.md DFT-3; x_alt_theorem_proof.md), T = ord_p(b),
k = (p-1)/T:
    X_{T/2} = (1/k) * sum_{j=0}^{k-1} B_{1,psi^{1+2j}} * (b - psi(b)^{1+2j}),
где (точные определения из x_alt_theorem_proof.md):
    X_{T/2} = sum_{i=0}^{T-1} d_i (-1)^i,   d_i = floor(b*r_i/p) - цифры периода
              1/p в базе b, r_i = b^i mod p (r_0 = 1) — «деление в столбик»;
    B_{1,chi} = (1/p) * sum_{a=1}^{p-1} chi(a) * a  (первое обобщённое число
              Бернулли);
    psi — мультипликативный характер порядка 2k: psi(g) = exp(2*pi*i*s/(2k)),
              g — первообразный корень mod p, b = g^e;
    условие psi(b) = -1: s in [1, 2k-1], gcd(s, 2k) = 1, s*e == k (mod 2k).

Применимость (доказано в x_alt_theorem_proof.md):
  * T ≡ 2 (mod 4) — нетривиальный случай: X_{T/2} = RHS (свёртка Гирстмайра +
    Лемма 3 «знак = характер», psi(b) = -1);
  * T ≡ 0 (mod 4) — X = 0 (Миди-телескоп) и RHS = 0 (характеры psi^{1+2j} чётны
    при T ≡ 0 mod 4, B_{1,chi} = 0) — формула даёт 0 = 0;
  * T нечётно — теорема НЕ применима: 2k не делит p-1, характера порядка 2k не
    существует, X_{T/2} не является DFT-коэффициентом. Такие пары (возможны при
    k=2: p ≡ 3 (mod 4); k=4: p=5, b ≡ 1 (mod 5); k=2: p=3, b ≡ 1 (mod 3))
    анализируются отдельно:
      - e ≡ 0 (mod 2k): характера с psi(b) = -1 не существует — пометка «no-ψ»
        (эквивалентно b in <g^{2k}>, возможно только при T нечётном);
      - e ≡ k (mod 2k): формальный ψ есть, но формула проверяться НЕ должна
        (ожидаемо не сходится — это граница применимости, не нарушение).

Стратегия объёма (задание G2, полный перебор ~125K строк x O(p) слишком дорог):
  (a) p < 20000: ВСЕ пары (b, p) c k in {2,3,4} (в порядке CSV);
  (b) p >= 20000: для каждой базы b первые 30 пар в порядке CSV (по p).
Эффективность: дискретные логарифмы строятся один раз на p (кэш по p), а суммы
B_{1,psi^m} считаются через целые классовые суммы
    S_c = sum_{a: ind[a] == c (mod 2k)} a,  B_{1,psi^m} = (1/p) sum_c omega^{s*m*c} S_c,
omega = exp(2*pi*i/(2k)) — только O(k*2k) комплексных операций на пару.

Артефакты:
  * ath/docs/verify_dft3_k234.md — отчёт (этот же текст пишется в файл при --md).
  * stdout — сводка.
"""
import cmath
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.dirname(HERE) + "/docs"
CSV_PATH = HERE + "/multibase_100k.csv"
MD_PATH = DOCS + "/verify_dft3_k234.md"

P_LOW = 20000          # стратегия (a): p < P_LOW — все пары
N_TAIL = 30            # стратегия (b): p >= P_LOW — первые N_TAIL пар на базу
TOL = 1e-6             # порог совпадения |X - RHS| < TOL

START = time.time()


def log(msg):
    print(msg, flush=True)


def t_elapsed():
    return time.time() - START


# --------------------------------------------------------------------------
# элементарная теория чисел
# --------------------------------------------------------------------------

def distinct_prime_factors(n):
    """Различные простые делители n (n <= 1e5 -> перебор до sqrt(n))."""
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        fs.append(n)
    return fs


def primitive_root(p, fac):
    """Наименьший примитивный корень mod p (fac — простые делители p-1)."""
    pm1 = p - 1
    for a in range(2, p):
        ok = True
        for q in fac:
            if pow(a, pm1 // q, p) == 1:
                ok = False
                break
        if ok:
            return a
    raise ValueError("no primitive root mod %d" % p)


def index_map(p, g):
    """ind[x] = i : g^i == x (mod p), i in [0, p-2]. O(p)."""
    ind = [0] * p
    x = 1
    for i in range(p - 1):
        ind[x] = i
        x = (x * g) % p
    if x != 1:
        raise ValueError("g is not a generator mod %d" % p)
    return ind


def class_sums(p, m, ind):
    """S[c] = sum_{a=1}^{p-1, ind[a] == c (mod m)} a, c = 0..m-1. O(p)."""
    S = [0] * m
    for a in range(1, p):
        S[ind[a] % m] += a
    return S


def alt_sum_X(b, p, T):
    """X = sum_{i=0}^{T-1} d_i (-1)^i — цифры 1/p в базе b делением в столбик."""
    r = 1
    X = 0
    add = True
    for _ in range(T):
        d, r = divmod(b * r, p)   # d = floor(b*r_i/p), r = r_{i+1}
        if add:
            X += d
        else:
            X -= d
        add = not add
    if r != 1:
        raise ValueError("period mismatch (b=%d p=%d T=%d)" % (b, p, T))
    return X


def find_s(e, k):
    """s in [1, 2k-1], gcd(s, 2k) = 1: s*e == k (mod 2k) -> psi(b) = -1."""
    m = 2 * k
    for s in range(1, m):
        if math.gcd(s, m) == 1 and (s * e) % m == k:
            return s
    return None


def roots_of_unity(m):
    """roots[t] = exp(2*pi*i*t/m), t = 0..m-1."""
    return [cmath.exp(2j * cmath.pi * t / m) for t in range(m)]


def rhs_dft3(b, p, k, e, S, roots):
    """Правая часть DFT-3 c psi(b) = -1 (s найдено):
    RHS = (1/k) * sum_{j=0}^{k-1} B_{1,psi^{1+2j}} * (b - psi(b)^{1+2j})."""
    m = 2 * k
    s = find_s(e, k)
    if s is None:
        return None, None
    psi_b = roots[(s * e) % m]            # = -1 по построению s
    if abs(psi_b + 1) > 1e-9:
        raise ValueError("psi(b) != -1 (b=%d p=%d k=%d e=%d s=%d)"
                         % (b, p, k, e, s))
    acc = 0j
    for j in range(k):
        ex = 1 + 2 * j                    # показатель характера psi^ex
        B = 0j
        for c in range(m):
            B += roots[(s * ex * c) % m] * S[c]
        B /= p
        acc += B * (b - psi_b ** ex)
    return acc / k, s


# --------------------------------------------------------------------------
# загрузка и отбор пар
# --------------------------------------------------------------------------

def load_selected(csv_path):
    """Строки k in {2,3,4} в CSV-порядке, целостность k*ord == p-1; затем
    стратегия (a)/(b): p < P_LOW все, p >= P_LOW первые N_TAIL на базу."""
    per_b = {}
    bad = 0
    total234 = 0
    with open(csv_path) as f:
        f.readline()                       # заголовок b,p,k,ord
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(",")
            b, p, k, T = int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3])
            if k not in (2, 3, 4):
                continue
            total234 += 1
            if k * T != p - 1 or not (2 <= b <= 30):
                bad += 1
                continue
            per_b.setdefault(b, []).append((b, p, k, T))
    sel = []
    for b in range(2, 31):
        lst = per_b.get(b, [])
        low = [r for r in lst if r[1] < P_LOW]
        high = [r for r in lst if r[1] >= P_LOW][:N_TAIL]
        sel.extend(low)
        sel.extend(high)
    return sel, total234, bad


def group_by_p(sel):
    by_p = {}
    for (b, p, k, T) in sel:
        by_p.setdefault(p, []).append((b, k, T))
    return by_p


# --------------------------------------------------------------------------
# основной прогон
# --------------------------------------------------------------------------

def run_verification(sel):
    by_p = group_by_p(sel)
    np_ = len(by_p)

    # статистика
    stat = {k: {"T2": [0, 0], "T0": [0, 0], "odd": [0, 0], "no_psi": 0}
            for k in (2, 3, 4)}            # T2/T0: [проверено, совпало];
                                           # odd: [кол-во, случайных совпадений]
    bad_assert = {"even_no_psi": 0, "t0_x_nonzero": 0, "rhs_imag": 0}
    mismatches = []                        # T даже, |X - RHS| >= TOL
    ex_psi = []                            # примеры T-нечётных c формальным ψ
    ex_nopsi = []                          # примеры no-ψ (T нечётное)
    tot_T = 0
    n_pairs_done = 0
    t_gen = t_ind = t_sum = t_x = t_rhs = 0.0

    for pi, p in enumerate(sorted(by_p)):
        t0 = time.time()
        fac = distinct_prime_factors(p - 1)
        g = primitive_root(p, fac)
        t_gen += time.time() - t0

        t0 = time.time()
        ind = index_map(p, g)
        t_ind += time.time() - t0

        pairs = by_p[p]
        # нужные классовые суммы: только для (k), где есть пара с psi(b) = -1
        need_m = set()
        emods = {}                          # (b,k) -> e mod 2k
        for (b, k, T) in pairs:
            e = ind[b % p]
            emods[(b, k)] = e
            if e % (2 * k) == k:
                need_m.add(2 * k)
        S_cache = {}
        t0 = time.time()
        for m in need_m:
            S_cache[m] = class_sums(p, m, ind)
        t_sum += time.time() - t0

        for (b, k, T) in pairs:
            tot_T += T
            e = emods[(b, k)]
            m = 2 * k
            psi_ok = (e % m == k)
            Tmod4 = T % 4

            t0 = time.time()
            X = alt_sum_X(b, p, T)
            t_x += time.time() - t0

            if not psi_ok:
                # no-psi: e == 0 (mod 2k) -> psi(b) = 1 для всех порядков 2k
                if T % 2 == 0:
                    bad_assert["even_no_psi"] += 1
                stat[k]["no_psi"] += 1
                if len(ex_nopsi) < 12:
                    ex_nopsi.append((b, p, k, T, X))
                continue

            if T % 2 == 1:
                # T нечётно: формальный ψ есть, теорема неприменима.
                # RHS считаем для ВСЕХ таких пар (дёшево) — статистика: сколько
                # дали бы «случайное» совпадение (ожидается 0).
                t0 = time.time()
                RHS, s = rhs_dft3(b, p, k, e, S_cache[m], roots_of_unity(m))
                t_rhs += time.time() - t0
                if abs(RHS.imag) > 1e-6:
                    bad_assert["rhs_imag"] += 1
                stat[k]["odd"][0] += 1
                diff = abs(complex(X, 0) - RHS)
                if diff < TOL:
                    stat[k]["odd"][1] += 1
                if len(ex_psi) < 12:
                    ex_psi.append((b, p, k, T, X, RHS, s, diff))
                continue

            # T чётно: теорема применима (T2 — нетривиально, T0 — 0=0)
            t0 = time.time()
            RHS, s = rhs_dft3(b, p, k, e, S_cache[m], roots_of_unity(m))
            t_rhs += time.time() - t0
            if abs(RHS.imag) > 1e-6:
                bad_assert["rhs_imag"] += 1
            if Tmod4 == 0:
                key = "T0"
                if X != 0:
                    bad_assert["t0_x_nonzero"] += 1
            else:
                key = "T2"
            ok = abs(complex(X, 0) - RHS) < TOL
            stat[k][key][0] += 1
            if ok:
                stat[k][key][1] += 1
            else:
                mismatches.append((b, p, k, T, Tmod4, X, RHS, s))

            n_pairs_done += 1
            if n_pairs_done % 2000 == 0:
                log("... %d пар обработано (p=%d), t=%.1fs"
                    % (n_pairs_done, p, t_elapsed()))

    log("главный цикл готов: пар=%d, sumT=%d, t=%.1fs (gen=%.1f ind=%.1f "
        "sumS=%.1f X=%.1f rhs=%.1f)" % (n_pairs_done, tot_T, t_elapsed(),
        t_gen, t_ind, t_sum, t_x, t_rhs))
    return stat, mismatches, ex_psi, ex_nopsi, bad_assert, np_


# --------------------------------------------------------------------------
# отчёт
# --------------------------------------------------------------------------

def md_report(sel, stat, mismatches, ex_psi, ex_nopsi, bad_assert, n_p, t_all,
              total234, bad_csv):
    L = []
    A = L.append
    A("# verify_dft3_k234.md — массовая численная проверка DFT-3 для k = 2, 3, 4")
    A("")
    A("> Задача **G2** из `ath/docs/ROADMAP_MULTIMACHINE.md` (расширение прогона "
      "64007: p < 10^5, базы b = 2..30). Скрипт: "
      "`ath/research/verify_dft3_massive.py`. Дата прогона: "
      + time.strftime("%Y-%m-%d %H:%M:%S") + ".")
    A("")
    A("## Проверяемая теорема (DFT-3; точные определения из "
      "`ath/docs/x_alt_theorem_proof.md`)")
    A("")
    A("- k-рептенд: простое p, `T = ord_p(b) = (p−1)/k`; период `1/p` в базе b: "
      "`d_i = ⌊b·r_i/p⌋`, `r_i ≡ b^i (mod p)`, `r_0 = 1`.")
    A("- `X_{T/2} = Σ_{i=0}^{T−1} d_i·(−1)^i` — знакопеременная сумма цифр "
      "периода (DFT-коэффициент на частоте T/2 при чётном T).")
    A("- `B_{1,χ} = (1/p)·Σ_{a=1}^{p−1} χ(a)·a` — первое обобщённое число "
      "Бернулли.")
    A("- ψ — мультипликативный характер порядка 2k: `ψ(g) = ω_{2k}^s`, "
      "`ω_{2k} = e^{2πi/(2k)}`, g — первообразный корень mod p, `b = g^e`; "
      "условие `ψ(b) = −1` ⟺ `∃s ∈ [1,2k−1]: gcd(s,2k)=1, s·e ≡ k (mod 2k)`.")
    A("- Формула: **`X_{T/2} = (1/k)·Σ_{j=0}^{k−1} B_{1,ψ^{1+2j}}·"
      "(b − ψ(b)^{1+2j})`**; при `ψ(b) = −1` множитель `(b − ψ(b)^{1+2j}) = b+1`.")
    A("- Применимость: `T ≡ 2 (mod 4)` — нетривиальный случай; "
      "`T ≡ 0 (mod 4)` — X = 0 (Миди-телескоп) и RHS = 0 (характеры чётны, "
      "B₁,χ = 0); `T` нечётно — теорема НЕ применима (см. §Анализ).")
    A("")
    A("## Объём и стратегия")
    A("")
    A("- Источник: `ath/research/multibase_100k.csv` (G1), строки `k ∈ {2,3,4}`: "
      "**%d**; целостность `k·ord == p−1` нарушена: %d." % (total234, bad_csv))
    A("- (а) `p < %d`: все пары; (б) `p ≥ %d`: первые %d пар каждой базы "
      "(CSV-порядок = по возрастанию p)." % (P_LOW, P_LOW, N_TAIL))
    A("- Проверено пар: **%d** (уникальных p: %d); суммарная длина периодов "
      "ΣT = %d; время прогона: %.1f с." % (len(sel), n_p, sum(r[3] for r in sel),
                                           t_all))
    A("")
    A("## Результаты по k (пары с чётным T — теорема применима)")
    A("")
    A("| k | всего пар в выборке | из них чётный T (теорема) | T ≡ 2 mod 4: "
      "проверено/совпало | T ≡ 0 mod 4: проверено/совпало | T нечётно + ψ | "
      "no-ψ | нарушений |")
    A("|---|---:|---:|---:|---:|---:|---:|---:|")
    tot = [0, 0]
    viol = 0
    for k in (2, 3, 4):
        st = stat[k]
        n_all = sum(st[x][0] for x in ("T2", "T0"))
        ok_all = sum(st[x][1] for x in ("T2", "T0"))
        tot[0] += n_all
        tot[1] += ok_all
        v = n_all - ok_all
        viol += v
        A("| %d | %d | %d | %d / %d | %d / %d | %d | %d | %d |"
          % (k, n_all + st["odd"][0] + st["no_psi"], n_all,
             st["T2"][0], st["T2"][1], st["T0"][0], st["T0"][1],
             st["odd"][0], st["no_psi"], v))
    A("| **Σ** | **%d** | **%d** | — | — | — | — | **%d** |"
      % (len(sel), tot[0], viol))
    A("")
    A("**Итог: %d / %d пар с чётным T совпали с формулой DFT-3; нарушений: %d.**"
      % (tot[1], tot[0], viol))
    A("")
    if mismatches:
        A("### Несовпадения при чётном T (требуют разбора!)")
        A("")
        A("| b | p | k | T | T mod 4 | X | RHS | s |")
        A("|---|---:|---:|---:|---:|---:|---:|---:|")
        for (b, p, k, T, tm4, X, RHS, s) in mismatches[:50]:
            A("| %d | %d | %d | %d | %d | %d | %s | %s |"
              % (b, p, k, T, tm4, X, RHS, s))
        A("")
    A("## Анализ «no-ψ» и нечётных T (граница применимости, НЕ нарушения)")
    A("")
    A("`e = ind[b]` кратно k (ord(b) = T), поэтому `e mod 2k ∈ {0, k}`:")
    A("- `e ≡ k (mod 2k)` — характер ψ порядка 2k с ψ(b) = −1 существует;")
    A("- `e ≡ 0 (mod 2k)` — ψ(b) = 1 для всех порядков 2k: **«no-ψ»**. "
      "Доказано: при чётном T всегда `e ≡ k (mod 2k)` (из `b^{T/2} ≡ −1`), "
      "так что «no-ψ» возможны ТОЛЬКО при T нечётном — и подтверждено прогоном "
      "(случаев no-ψ при чётном T: %d)." % bad_assert["even_no_psi"])
    A("- T нечётно ⟹ `2k ∤ p−1`: характера порядка 2k mod p не существует, "
      "`X_{T/2}` не является DFT-коэффициентом — теорема не применима. "
      "Формальный RHS (если ψ «есть») НЕ обязан равняться X; прогон это "
      "подтверждает: см. примеры ниже.")
    A("")
    A("| k | пар с T нечётным и ψ (формально): всего / «совпало» | "
      "пар «no-ψ» (T нечётное) |")
    A("|---|---:|---:|")
    for k in (2, 3, 4):
        st = stat[k]
        A("| %d | %d / %d | %d |" % (k, st["odd"][0], st["odd"][1],
                                     st["no_psi"]))
    A("")
    A("«Совпало» для T-нечётных = |X − RHS| < 1e-6 при ФОРМАЛЬНОМ ψ — ожидается "
      "0 (подтверждает: условие чётности T в теореме существенно). «no-ψ» при "
      "T нечётном зависит от выбора представителя дискретного логарифма "
      "(e + (p−1) меняет e mod 2k на k, т.к. p−1 = kT ≡ k (mod 2k) при T "
      "нечётном) — инвариантного смысла не имеет; при T чётном (p−1 ≡ 0 "
      "(mod 2k)) ψ существует всегда и однозначно.")
    if ex_psi:
        A("Примеры T-нечётных пар с ФОРМАЛЬНЫМ ψ (разбор: несовпадение "
          "ожидаемо — вне условий теоремы, X_{T/2} не DFT-коэффициент; "
          "первые до 12):")
        A("")
        A("| b | p | k | T | X | RHS (формальный) | s | |X−RHS| |")
        A("|---|---:|---:|---:|---:|---:|---:|---:|")
        for (b, p, k, T, X, RHS, s, diff) in ex_psi:
            A("| %d | %d | %d | %d | %d | %.6f | %d | %.6f |"
              % (b, p, k, T, X, RHS.real, s, diff))
        A("")
    if ex_nopsi:
        A("Примеры «no-ψ» (T нечётно, e ≡ 0 (mod 2k): ψ(b) = 1 для всех ψ "
          "порядка 2k — RHS не определён; первые до 12):")
        A("")
        A("| b | p | k | T | X |")
        A("|---|---:|---:|---:|---:|")
        for (b, p, k, T, X) in ex_nopsi:
            A("| %d | %d | %d | %d | %d |" % (b, p, k, T, X))
        A("")
    A("Контрольные проверки корректности вычислений:")
    A("- X = 0 для всех пар c T ≡ 0 (mod 4) (Миди-телескоп): нарушений %d."
      % bad_assert["t0_x_nonzero"])
    A("- «no-ψ» при чётном T (невозможно теоретически): %d."
      % bad_assert["even_no_psi"])
    A("- RHS вещественна (|Im| > 1e-6): нарушений %d во всех парах с ψ "
      "(сопряжённые пары ψ^{1+2j} и ψ^{−1−2j})." % bad_assert["rhs_imag"])
    A("")
    A("## Файлы")
    A("- Скрипт: `ath/research/verify_dft3_massive.py`.")
    A("- Данные: `ath/research/multibase_100k.csv` (G1).")
    A("- Теория: `ath/docs/theorems.md` (DFT-3), `ath/docs/x_alt_theorem_proof.md`.")
    return "\n".join(L) + "\n"


def main():
    t_start = time.time()
    sel, total234, bad_csv = load_selected(CSV_PATH)
    log("CSV: строк k=2,3,4 = %d, битых = %d; отобрано пар = %d (p<%d все + "
        "первые %d на базу при p>=%d)"
        % (total234, bad_csv, len(sel), P_LOW, N_TAIL, P_LOW))

    stat, mismatches, ex_psi, ex_nopsi, bad_assert, n_p = run_verification(sel)
    t_all = time.time() - t_start

    # сводка в stdout
    for k in (2, 3, 4):
        st = stat[k]
        log("k=%d: T2 %d/%d, T0 %d/%d, T-odd(psi) %d (совп. %d), no-psi %d"
            % (k, st["T2"][0], st["T2"][1], st["T0"][0], st["T0"][1],
               st["odd"][0], st["odd"][1], st["no_psi"]))
    n_even = sum(stat[k][x][0] for k in (2, 3, 4) for x in ("T2", "T0"))
    ok_even = sum(stat[k][x][1] for k in (2, 3, 4) for x in ("T2", "T0"))
    log("ИТОГ: чётное T: %d/%d совпало, нарушений %d; no-psi при чётном T: %d; "
        "X!=0 при T0: %d; |Im RHS|>1e-6: %d"
        % (ok_even, n_even, n_even - ok_even, bad_assert["even_no_psi"],
           bad_assert["t0_x_nonzero"], bad_assert["rhs_imag"]))
    if mismatches:
        log("НЕСОВПАДЕНИЯ (T чётно):")
        for (b, p, k, T, tm4, X, RHS, s) in mismatches[:30]:
            log("  b=%d p=%d k=%d T=%d Tmod4=%d X=%d RHS=%s s=%s"
                % (b, p, k, T, tm4, X, RHS, s))
    log("время всего: %.1f с" % t_all)

    # отчёт в ath/docs
    md = md_report(sel, stat, mismatches, ex_psi, ex_nopsi, bad_assert, n_p,
                   t_all, total234, bad_csv)
    with open(MD_PATH, "w") as f:
        f.write(md)
    log("отчёт -> %s" % MD_PATH)


if __name__ == "__main__":
    main()
