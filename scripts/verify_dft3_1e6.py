#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
G2-расширение до 10^6: массовая численная верификация DFT-3 для k = 2, 3, 4,
простые p < 10^6, базы b = 2..30.

Отличие от ath/research/verify_dft3_massive.py (G2, p < 10^5, пары из готового
CSV): здесь ord_p(b) ВЫЧИСЛЯЕТСЯ заново для всех 30 x 78498 пар (алгоритм как в
ath/research/multibase_100k.py: решето Эратосфена + spf-решето до 10^6, ord
через делители p-1 и pow), затем для ord = (p-1)/k, k in {2,3,4}, пары
проверяются по формуле DFT-3.

Проверяемая теорема (theorems.md DFT-3; x_alt_theorem_proof.md), T = ord_p(b),
k = (p-1)/T:
    X_{T/2} = (1/k) * sum_{j=0}^{k-1} B_{1,psi^{1+2j}} * (b - psi(b)^{1+2j}),
где X_{T/2} = sum_{i=0}^{T-1} d_i (-1)^i — знакопеременная сумма цифр периода
1/p в базе b (d_i = floor(b*r_i/p), r_i = b^i mod p), B_{1,chi} — первое
обобщённое число Бернулли, psi — характер порядка 2k с psi(b) = -1
(psi(g) = omega_{2k}^s, s*e == k (mod 2k), b = g^e, g — первообразный корень).

Применимость (доказано в x_alt_theorem_proof.md):
  * T чётно — формула применима; T == 2 (mod 4) — нетривиальный случай;
    T == 0 (mod 4) — X = 0 (Миди-телескоп) и RHS = 0 (характеры чётны);
  * T нечётно — теорема НЕ применима (2k не делит p-1, X_{T/2} не является
    DFT-коэффициентом). Такие пары классифицируются (формальный psi:
    e mod 2k == k; «no-psi»: e mod 2k == 0), полный X для них НЕ считается
    (вывод по p < 10^5 уже сделан в G2: 0 совпадений из 9266 формальных RHS,
    см. ath/docs/verify_dft3_k234.md); для первых 12 примеров каждой категории
    X и формальный RHS приводятся в отчёте.

Стратегия объёма (задание):
  (a) p < 200000: ВСЕ пары (b, p) с k in {2,3,4};
  (b) p >= 200000: первые 10 пар каждой базы (по возрастанию p, детерминированно).
Внутри того же прогона воспроизводится выборка G2 (p < 20000 все + первые 30
пар каждой базы при 20000 <= p < 10^5) — контроль: на ней обязано получиться
12867 / 12867 совпавших пар с чётным T (как в ath/docs/verify_dft3_k234.md).
Пары G2-выборки — подмножество основной (p < 2*10^5 все), поэтому X/RHS
считаются один раз, а статистики накапливаются для обеих выборок.

Эффективность:
  * ord-фаза: ~2.35M пар; spf-факторизация p-1 кэшируется (~10 с);
  * X-фаза: чётный T — развёрнутый знакопеременный цикл (две цифры за
    итерацию, без ветвления на чётность), ~105 ns/шаг;
  * классовые суммы: S_4 выводится из S_8 (S_4[c] = S_8[c] + S_8[c+4]),
    число O(p)-проходов на p <= 2 (m = 8 и/или m = 6).

Контроль корректности ord-фазы: для p < 10^5 ВСЕ строки (b, p, k, ord),
k in {1..4}, сравниваются с ath/research/multibase_100k.csv (G1) — ожидается
ровное совпадение всех 212946 строк и счётчиков (b, k).

Артефакты:
  * ath/docs/verify_dft3_1e6.md — отчёт (только при --full);
  * stdout — прогресс и сводка.

Запуск:
  python3 ath/research/verify_dft3_1e6.py --full     # полный прогон p < 10^6
  python3 ath/research/verify_dft3_1e6.py --smoke    # быстрый тест p < 20000
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# математика DFT-3 переиспользуется из G2-скрипта (verify_dft3_massive.py):
from verify_dft3_massive import (      # noqa: E402
    alt_sum_X, class_sums, index_map, primitive_root,
    rhs_dft3, roots_of_unity,
)

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.dirname(HERE) + "/docs"
CSV_PATH = HERE + "/multibase_100k.csv"       # G1-данные p < 10^5 (контроль ord)
MD_PATH = DOCS + "/verify_dft3_1e6.md"

LIMIT = 10 ** 6             # p < 10^6; pi(10^6) = 78498
NP_EXPECT = 78498
P_LOW = 200000              # стратегия (a): p < P_LOW — все пары
N_TAIL = 10                 # стратегия (b): p >= P_LOW — первые N_TAIL на базу
G2_LOW = 20000              # контроль G2: p < 20000 все
G2_TAIL = 30                # [20000, 10^5): первые G2_TAIL на базу
G2_EXPECT_EVEN = 12867      # G2-отчёт: пар с чётным T в выборке G2 (T2+T0)
TOL = 1e-6                  # порог совпадения |X - RHS| < TOL

START = time.time()


def log(msg):
    print(msg, flush=True)


def t_elapsed():
    return time.time() - START


# --------------------------------------------------------------------------
# решето / spf / порядок (алгоритм multibase_100k.py)
# --------------------------------------------------------------------------

def sieve(n):
    """Простые p, 3 <= p < n."""
    s = bytearray(b"\x01") * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:n + 1:i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(3, n) if s[i]]


def spf_sieve(n):
    """Наименьший простой делитель каждого i <= n."""
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


class OrdComputer:
    """ord_p(b): spf-факторизация p-1 кэшируется (p <= 10^6)."""

    def __init__(self, limit):
        self.spf = spf_sieve(limit)
        self.fac_cache = {}

    def distinct_factors(self, n):
        f = self.fac_cache.get(n)
        if f is None:
            fs = []
            x = n
            spf = self.spf
            while x > 1:
                q = spf[x]
                fs.append(q)
                while x % q == 0:
                    x //= q
            f = tuple(fs)
            self.fac_cache[n] = f
        return f

    def order(self, b, p):
        o = p - 1
        for q in self.distinct_factors(p - 1):
            while o % q == 0 and pow(b, o // q, p) == 1:
                o //= q
        return o


# --------------------------------------------------------------------------
# X-сумма: развёрнутая версия для чётного T (две цифры за итерацию)
# --------------------------------------------------------------------------

def alt_sum_X_even(b, p, T):
    """X = sum_{i=0}^{T-1} d_i (-1)^i, T чётно."""
    r = 1
    X = 0
    for _ in range(T >> 1):
        d, r = divmod(b * r, p)
        X += d
        d, r = divmod(b * r, p)
        X -= d
    if r != 1:
        raise ValueError("period mismatch (b=%d p=%d T=%d)" % (b, p, T))
    return X


# --------------------------------------------------------------------------
# фаза 1: ord по всем (b, p), отбор k in {2,3,4}, контроль против G1-CSV
# --------------------------------------------------------------------------

def ord_phase(oc, primes, p_low, n_tail, limit, csv_path):
    """Сканирует все пары (b, p) c gcd = 1. Возвращает:
      rows_sel: [(b, p, k, T, g2f)] — p < p_low все, затем первые n_tail на базу
                c p >= p_low (по возрастанию p);
      cnt_k:    {k: count} по всем p < limit, k = 1..4;
      val_bad, val_mine, csv_byk, n_csv, csv_missing — контроль vs G1-CSV."""
    cmp_lim = min(100000, limit)       # окно контроля: p < cmp_lim
    # ---- загрузка G1-CSV: {(b,p): (k,ord)} и счётчики (b,k) ----
    csv_rows = {}
    csv_byk = {}
    with open(csv_path) as f:
        f.readline()
        for line in f:
            line = line.strip()
            if not line:
                continue
            bb, pp, kk, oo = line.split(",")
            b, p, k, o = int(bb), int(pp), int(kk), int(oo)
            csv_rows[(b, p)] = (k, o)
            if p < cmp_lim:
                csv_byk[(b, k)] = csv_byk.get((b, k), 0) + 1
    n_csv = len(csv_rows)

    n_pairs = 0
    cnt_k = {1: 0, 2: 0, 3: 0, 4: 0}
    val_mine = {}                      # (b, k) -> count, p < cmp_lim
    val_bad = []                       # расхождения с CSV
    rows_sel = []                      # отобранные (b, p, k, T, g2f)
    seen = set()                       # (b, p) c k in {1..4}, p < cmp_lim

    for b in range(2, 31):
        n_high = 0                     # первые n_tail строк c p >= p_low
        g2_seen = 0                    # первые G2_TAIL строк c G2_LOW<=p<1e5
        rows_b = []
        rows_h = []
        for p in primes:
            if b % p == 0:
                continue
            n_pairs += 1
            o = oc.order(b, p)
            k = (p - 1) // o
            if k > 4 or k * o != p - 1:
                continue               # k >= 5 — не классифицируется
            cnt_k[k] += 1

            # ---- контроль против G1-CSV (p < cmp_lim) ----
            if p < cmp_lim:
                seen.add((b, p))
                val_mine[(b, k)] = val_mine.get((b, k), 0) + 1
                got = csv_rows.get((b, p))
                if got is None or got != (k, o):
                    if len(val_bad) < 20:
                        val_bad.append((b, p, k, o, got))

            # ---- отбор для X-фазы (k in {2,3,4}) ----
            if k not in (2, 3, 4):
                continue
            # флаг g2f: строка входит в контрольную выборку G2 (p < 10^5:
            # все p < 20000 + первые G2_TAIL при 20000 <= p < 10^5)
            g2f = 0
            if p < 100000:
                if p < G2_LOW:
                    g2f = 1
                elif g2_seen < G2_TAIL:
                    g2_seen += 1
                    g2f = 1
            if p < p_low:
                rows_b.append((b, p, k, o, g2f))
            elif n_high < n_tail:
                n_high += 1
                rows_h.append((b, p, k, o, g2f))
        rows_sel.extend(rows_b)
        rows_sel.extend(rows_h)

    csv_missing = sum(1 for key in csv_rows if key not in seen)
    return (rows_sel, cnt_k, val_bad, val_mine, csv_byk, n_csv, csv_missing,
            n_pairs)


# --------------------------------------------------------------------------
# фаза 2: X-проверка DFT-3
# --------------------------------------------------------------------------

def class_sums_for(p, need_m, ind):
    """S[c] для нужных m in {4,6,8}; S_4 выводится из S_8 (<= 2 прохода O(p)).
    Возвращает {m: S}."""
    S = {}
    if 8 in need_m:
        S8 = class_sums(p, 8, ind)
        S[8] = S8
        if 4 in need_m:
            S[4] = [S8[c] + S8[c + 4] for c in range(4)]
        if 6 in need_m:
            S[6] = class_sums(p, 6, ind)
    elif 4 in need_m:
        S[4] = class_sums(p, 4, ind)
        if 6 in need_m:
            S[6] = class_sums(p, 6, ind)
    elif 6 in need_m:
        S[6] = class_sums(p, 6, ind)
    return S


def verify_phase(rows_sel, oc):
    """Главный цикл DFT-3. Возвращает словарь результатов (см. main)."""
    by_p = {}
    for (b, p, k, T, g2f) in rows_sel:
        by_p.setdefault(p, []).append((b, k, T, g2f))
    np_ = len(by_p)

    # [проверено, совпало]
    stat = {k: {"T2": [0, 0], "T0": [0, 0], "oddpsi": [0, 0], "nopsi": [0, 0]}
            for k in (2, 3, 4)}
    g2stat = {k: {"T2": [0, 0], "T0": [0, 0]} for k in (2, 3, 4)}
    bad_assert = {"even_no_psi": 0, "t0_x_nonzero": 0, "rhs_imag": 0}
    mismatches = []                    # T чётно, |X - RHS| >= TOL
    ex_opsi = []                       # первые 12 odd-ψ примеров (глобально)
    ex_nopsi = []                      # первые 12 no-ψ примеров (глобально)
    roots_cache = {4: roots_of_unity(4), 6: roots_of_unity(6),
                   8: roots_of_unity(8)}

    sumT_even = sumT_odd = 0
    t_gen = t_ind = t_sum = t_x = t_rhs = 0.0
    t_last = time.time()
    sumT_even_total = sum(T for (_, _, _, T, _) in rows_sel if T % 2 == 0)

    for p in sorted(by_p):
        pairs = by_p[p]
        t0 = time.time()
        fac = oc.distinct_factors(p - 1)
        g = primitive_root(p, fac)
        t_gen += time.time() - t0

        t0 = time.time()
        ind = index_map(p, g)
        t_ind += time.time() - t0

        # ---- проход 1: классификация, need_m, список работ ----
        need_m = set()
        todo_even = []                 # (b, k, T, g2f)
        todo_odd_ex = []               # примеры: (b,k,T) для odd-ψ / (b,k,T,0)
        for (b, k, T, g2f) in pairs:
            m = 2 * k
            e_mod = ind[b % p] % m
            if T % 2 == 1:
                if e_mod == k:                    # формальный ψ есть
                    stat[k]["oddpsi"][0] += 1
                    if len(ex_opsi) < 12:
                        need_m.add(m)
                        ex_opsi.append((b, p, k, T))
                        todo_odd_ex.append((b, k, T))
                else:                             # e_mod == 0: no-ψ
                    stat[k]["nopsi"][0] += 1
                    if len(ex_nopsi) < 12:
                        ex_nopsi.append((b, p, k, T))
                        todo_odd_ex.append((b, k, T, 0))
                sumT_odd += T
            else:
                if e_mod != k:                    # невозможно теоретически
                    bad_assert["even_no_psi"] += 1
                need_m.add(m)
                todo_even.append((b, k, T, g2f))
                sumT_even += T

        # ---- классовые суммы (<= 2 прохода O(p)) ----
        t0 = time.time()
        S_all = class_sums_for(p, need_m, ind)
        t_sum += time.time() - t0

        # ---- проход 2: X + RHS для чётных пар ----
        for (b, k, T, g2f) in todo_even:
            m = 2 * k
            t0 = time.time()
            X = alt_sum_X_even(b, p, T)
            t_x += time.time() - t0

            t0 = time.time()
            RHS, s = rhs_dft3(b, p, k, ind[b % p], S_all[m], roots_cache[m])
            t_rhs += time.time() - t0
            if abs(RHS.imag) > 1e-6:
                bad_assert["rhs_imag"] += 1
            if T % 4 == 0:
                key = "T0"
                if X != 0:
                    bad_assert["t0_x_nonzero"] += 1
            else:
                key = "T2"
            ok = abs(complex(X, 0) - RHS) < TOL
            stat[k][key][0] += 1
            if g2f:
                g2stat[k][key][0] += 1
            if ok:
                stat[k][key][1] += 1
                if g2f:
                    g2stat[k][key][1] += 1
            else:
                mismatches.append((b, p, k, T, T % 4, X, RHS, s))

        # ---- примеры odd/no-ψ: X, формальный RHS для odd-ψ ----
        for item in todo_odd_ex:
            if len(item) == 3:
                b, k, T = item
                is_psi = True
            else:
                b, k, T, _ = item
                is_psi = False
            t0 = time.time()
            X = alt_sum_X(b, p, T)                # G2-версия (T любое)
            t_x += time.time() - t0
            if is_psi:
                m = 2 * k
                t0 = time.time()
                RHS, s = rhs_dft3(b, p, k, ind[b % p], S_all[m], roots_cache[m])
                t_rhs += time.time() - t0
                diff = abs(complex(X, 0) - RHS)
                for i in range(len(ex_opsi)):     # stub -> полная запись
                    if ex_opsi[i][:4] == (b, p, k, T):
                        ex_opsi[i] = (b, p, k, T, X, RHS, s, diff)
                        break
            else:
                for i in range(len(ex_nopsi)):    # stub -> полная запись
                    if ex_nopsi[i][:4] == (b, p, k, T):
                        ex_nopsi[i] = (b, p, k, T, X)
                        break

        if time.time() - t_last > 30 and sumT_even_total > 0:
            t_last = time.time()
            frac = sumT_even / sumT_even_total
            log("... p=%d: чётный T обработан на %.1f%% (ΣT), ΣT=%.2e/%.2e, "
                "t=%.0fs (ind=%.0f sumS=%.0f X=%.0f rhs=%.0f), ETA~%.0fs"
                % (p, 100.0 * frac, sumT_even, sumT_even_total,
                   t_elapsed(), t_ind, t_sum, t_x, t_rhs,
                   t_elapsed() / frac - t_elapsed()))

    return {"np": np_, "stat": stat, "g2stat": g2stat, "bad": bad_assert,
            "mismatches": mismatches, "ex_opsi": ex_opsi, "ex_nopsi": ex_nopsi,
            "sumT_even": sumT_even, "sumT_odd": sumT_odd,
            "times": (t_gen, t_ind, t_sum, t_x, t_rhs)}


# --------------------------------------------------------------------------
# отчёт
# --------------------------------------------------------------------------

def md_report(cnt_k, val, ver, ord_time, n_pairs):
    A = []
    ap = A.append
    ap("# verify_dft3_1e6.md — DFT-3, k = 2, 3, 4: массовая проверка p < 10^6, "
       "базы b = 2..30")
    ap("")
    ap("> Расширение **G2-1e6** (задание G2 из `ath/docs/ROADMAP_MULTIMACHINE.md`; "
       "базовый отчёт p < 10^5: `ath/docs/verify_dft3_k234.md`). Скрипт: "
       "`ath/research/verify_dft3_1e6.py`. Дата прогона: "
       + time.strftime("%Y-%m-%d %H:%M:%S") + ".")
    ap("")
    ap("## Проверяемая теорема (DFT-3; определения из "
       "`ath/docs/x_alt_theorem_proof.md`)")
    ap("")
    ap("- k-рептенд: простое p, `T = ord_p(b) = (p−1)/k`; период `1/p` в базе b: "
       "`d_i = ⌊b·r_i/p⌋`, `r_i ≡ b^i (mod p)`, `r_0 = 1`.")
    ap("- `X_{T/2} = Σ_{i=0}^{T−1} d_i·(−1)^i`; `B_{1,χ} = (1/p)·Σ_{a=1}^{p−1} χ(a)·a`.")
    ap("- ψ — характер порядка 2k, `ψ(g) = ω_{2k}^s`, g — первообразный корень, "
       "`b = g^e`; `ψ(b) = −1` ⟺ `s·e ≡ k (mod 2k)`, `gcd(s, 2k) = 1`.")
    ap("- Формула: **`X_{T/2} = (1/k)·Σ_{j=0}^{k−1} B_{1,ψ^{1+2j}}·"
       "(b − ψ(b)^{1+2j})`**.")
    ap("- Применимость: T чётно — формула применима (`T ≡ 2 (mod 4)` — "
       "нетривиально; `T ≡ 0 (mod 4)` — 0 = 0); T нечётно — НЕ применима "
       "(см. §Анализ).")
    ap("")
    ap("## Метод и объём")
    ap("")
    ap("- `ord_p(b)` вычислен заново для всех пар (b, p): базы b = 2..30, "
       "простые `3 ≤ p < 10^6`, `gcd(b,p) = 1` (π(10^6) = 78498; простых ≥ 3: "
       "78497) — всего **%d** пар; метод G1: решето spf до 10^6, "
       "факторизация p−1, деление порядка на простые `q | p−1` пока "
       "`b^(ord/q) ≡ 1 (mod p)`; время ord-фазы %.1f с."
       % (n_pairs, ord_time))
    ap("- Классифицировано `k = (p−1)/ord ∈ {1,2,3,4}` по всем p < 10^6: "
       "k=1: **%d**, k=2: **%d**, k=3: **%d**, k=4: **%d** (Σ k=2..4: %d)."
       % (cnt_k[1], cnt_k[2], cnt_k[3], cnt_k[4],
          cnt_k[2] + cnt_k[3] + cnt_k[4]))
    ap("- **Контроль ord-фазы vs G1** (`multibase_100k.csv`, p < 10^5, "
       "%d строк k1..k4): построчное совпадение (b, p, k, ord) — расхождений "
       "**%d**; строк CSV, не воспроизведённых расчётом: **%d**."
       % (val["n_csv"], len(val["bad"]), val["missing"]))
    ap("- Стратегия X-проверки: (а) `p < %d` — все пары; (б) `p ≥ %d` — первые "
       "%d пар каждой базы по возрастанию p (детерминированно)."
       % (P_LOW, P_LOW, N_TAIL))
    ap("- Отобрано пар: **%d** (уникальных p: %d); чётный T: %d (ΣT = %.3e), "
       "нечётный T: %d (ΣT = %.3e; полный X не считается — теорема "
       "неприменима, только классификация и примеры)."
       % (len(ver["rows"]), ver["np"], ver["n_even"], ver["sumT_even"],
          ver["n_odd"], ver["sumT_odd"]))
    ap("- Время X-фазы: %.1f с (из них: первообразные корни %.0f, index_map "
       "%.0f, классовые суммы %.0f, X-циклы %.0f, RHS %.0f)."
       % (ver["t_total"], ver["times"][0], ver["times"][1], ver["times"][2],
          ver["times"][3], ver["times"][4]))
    ap("")
    ap("## Результаты по k (пары с чётным T — теорема применима)")
    ap("")
    ap("| k | всего пар | чётный T (теорема) | T ≡ 2 mod 4: проверено/совпало | "
       "T ≡ 0 mod 4: проверено/совпало | T нечётно + ψ | no-ψ | нарушений |")
    ap("|---|---:|---:|---:|---:|---:|---:|---:|")
    tot = [0, 0]
    viol = 0
    for k in (2, 3, 4):
        st = ver["stat"][k]
        n_all = st["T2"][0] + st["T0"][0]
        ok_all = st["T2"][1] + st["T0"][1]
        tot[0] += n_all
        tot[1] += ok_all
        v = n_all - ok_all
        viol += v
        ap("| %d | %d | %d | %d / %d | %d / %d | %d | %d | %d |"
           % (k, n_all + st["oddpsi"][0] + st["nopsi"][0], n_all,
              st["T2"][0], st["T2"][1], st["T0"][0], st["T0"][1],
              st["oddpsi"][0], st["nopsi"][0], v))
    ap("| **Σ** | **%d** | **%d** | — | — | — | — | **%d** |"
       % (len(ver["rows"]), tot[0], viol))
    ap("")
    ap("**Итог: %d / %d пар с чётным T совпали с формулой DFT-3; нарушений: %d.**"
       % (tot[1], tot[0], viol))
    ap("")
    if ver["mismatches"]:
        ap("### Несовпадения при чётном T (требуют разбора!)")
        ap("")
        ap("| b | p | k | T | T mod 4 | X | RHS | s |")
        ap("|---|---:|---:|---:|---:|---:|---:|---:|")
        for (b, p, k, T, tm4, X, RHS, s) in ver["mismatches"][:50]:
            ap("| %d | %d | %d | %d | %d | %d | %s | %s |"
               % (b, p, k, T, tm4, X, RHS, s))
        ap("")
    ap("## Контроль G2 (p < 10^5): воспроизведение выборки и результата G2")
    ap("")
    ap("Выборка G2 (`verify_dft3_massive.py`): p < 20000 — все пары, "
       "20000 ≤ p < 10^5 — первые 30 пар каждой базы. В этом прогоне её пары "
       "— подмножество основной выборки (p < 2·10^5 — все), X/RHS считались "
       "один раз.")
    ap("")
    ap("| k | чётный T: проверено/совпало (этот прогон) | G2-отчёт "
       "(verify_dft3_k234.md) |")
    ap("|---|---:|---:|")
    for k in (2, 3, 4):
        g2 = ver["g2stat"][k]
        ap("| %d | %d / %d | %d / %d |"
           % (k, g2["T2"][0] + g2["T0"][0], g2["T2"][1] + g2["T0"][1],
              ver["g2exp_k"][k][0], ver["g2exp_k"][k][1]))
    ap("")
    gt = ver["g2_tot"]
    ok_g2 = (gt[0] == G2_EXPECT_EVEN and gt[1] == G2_EXPECT_EVEN)
    ap("**Контроль: %d / %d пар с чётным T на выборке G2 (ожидание: "
       "%d / %d из verify_dft3_k234.md) — %s.**"
       % (gt[1], gt[0], G2_EXPECT_EVEN, G2_EXPECT_EVEN,
          "ПОДТВЕРЖДЁН" if ok_g2 else "НЕ СОВПАЛ!"))
    ap("")
    ap("## Анализ «no-ψ» и нечётных T (граница применимости, НЕ нарушения)")
    ap("")
    ap("`e = ind[b]` кратно k (ord(b) = T), поэтому `e mod 2k ∈ {0, k}`:")
    ap("- `e ≡ k (mod 2k)` — характер ψ порядка 2k с ψ(b) = −1 существует;")
    ap("- `e ≡ 0 (mod 2k)` — **«no-ψ»**: ψ(b) = 1 для всех ψ порядка 2k. "
       "При чётном T всегда `e ≡ k (mod 2k)` (из `b^{T/2} ≡ −1`) — «no-ψ» "
       "возможны только при T нечётном (подтверждено: случаев no-ψ при чётном "
       "T: %d)." % ver["bad"]["even_no_psi"])
    ap("- T нечётно ⟹ `2k ∤ p−1`: характера порядка 2k mod p не существует, "
       "`X_{T/2}` не является DFT-коэффициентом — теорема не применима. "
       "Полный X для таких пар не считался (статистический вывод по p < 10^5 "
       "уже сделан в `verify_dft3_k234.md`: формальный RHS совпал с X в 0 из "
       "9266 случаев); здесь — счётчики и первые 12 примеров.")
    ap("")
    ap("| k | пар с T нечётным и формальным ψ | пар «no-ψ» (T нечётное) |")
    ap("|---|---:|---:|")
    for k in (2, 3, 4):
        st = ver["stat"][k]
        ap("| %d | %d | %d |" % (k, st["oddpsi"][0], st["nopsi"][0]))
    ap("")
    if ver["ex_opsi"]:
        ap("Примеры T-нечётных пар с формальным ψ (X и формальный RHS; "
           "несовпадение ожидаемо — вне условий теоремы; первые 12):")
        ap("")
        ap("| b | p | k | T | X | RHS (формальный) | s | |X−RHS| |")
        ap("|---|---:|---:|---:|---:|---:|---:|---:|")
        for (b, p, k, T, X, RHS, s, diff) in ver["ex_opsi"]:
            ap("| %d | %d | %d | %d | %d | %.6f | %d | %.6f |"
               % (b, p, k, T, X, RHS.real, s, diff))
        ap("")
    if ver["ex_nopsi"]:
        ap("Примеры «no-ψ» (T нечётно, e ≡ 0 (mod 2k), RHS не определён; "
           "первые 12):")
        ap("")
        ap("| b | p | k | T | X |")
        ap("|---|---:|---:|---:|---:|")
        for (b, p, k, T, X) in ver["ex_nopsi"]:
            ap("| %d | %d | %d | %d | %d |" % (b, p, k, T, X))
        ap("")
    ap("Контрольные проверки корректности вычислений:")
    ap("- X = 0 для всех пар c T ≡ 0 (mod 4) (Миди-телескоп): нарушений %d."
       % ver["bad"]["t0_x_nonzero"])
    ap("- «no-ψ» при чётном T (невозможно теоретически): %d."
       % ver["bad"]["even_no_psi"])
    ap("- RHS вещественна (|Im| > 1e-6): нарушений %d."
       % ver["bad"]["rhs_imag"])
    ap("")
    ap("## Файлы")
    ap("- Скрипт: `ath/research/verify_dft3_1e6.py`.")
    ap("- Контроль ord: `ath/research/multibase_100k.csv` (G1, p < 10^5).")
    ap("- Базовый отчёт G2: `ath/docs/verify_dft3_k234.md` (p < 10^5).")
    ap("- Теория: `ath/docs/theorems.md` (DFT-3), `ath/docs/x_alt_theorem_proof.md`.")
    return "\n".join(A) + "\n"


def main(full):
    t_start = time.time()
    limit = LIMIT if full else 20000
    p_low = P_LOW if full else 8000
    n_tail = N_TAIL if full else 3

    # ---------- решето + spf ----------
    t0 = time.time()
    primes = sieve(limit)
    log("решето: простых p<%d: %d (%.2f с)"
        % (limit, len(primes), time.time() - t0))
    oc = OrdComputer(limit)

    # ---------- ord-фаза ----------
    t1 = time.time()
    (rows_sel, cnt_k, val_bad, val_mine, csv_byk, n_csv, csv_missing,
     n_pairs) = ord_phase(oc, primes, p_low, n_tail, limit, CSV_PATH)
    ord_time = time.time() - t1
    log("ord-фаза: %d пар; классифицировано k1..4: %s; отобрано строк: %d "
        "(%.1f с)" % (n_pairs, [cnt_k[k] for k in (1, 2, 3, 4)],
                      len(rows_sel), ord_time))

    # ---------- контроль vs G1-CSV ----------
    mism_k = sorted(set(list(csv_byk) + list(val_mine)))
    mism_k = [(k, csv_byk.get(k, 0), val_mine.get(k, 0))
              for k in mism_k if csv_byk.get(k, 0) != val_mine.get(k, 0)]
    log("контроль G1-CSV (p<10^5): строк в CSV %d; расхождений (b,p,k,ord): %d; "
        "не встречено мной: %d; расхождений счётчиков (b,k): %s"
        % (n_csv, len(val_bad), csv_missing, mism_k[:10] or "нет"))
    if val_bad:
        for row in val_bad:
            log("  CSV-mismatch: %s" % (row,))
    if csv_missing:
        log("  ВНИМАНИЕ: %d строк CSV не воспроизведены ord-фазой!"
            % csv_missing)

    # ---------- X-проверка ----------
    t2 = time.time()
    ver = verify_phase(rows_sel, oc)
    ver["t_total"] = time.time() - t2
    ver["rows"] = rows_sel
    st_all = ver["stat"]
    ver["n_even"] = sum(st_all[k]["T2"][0] + st_all[k]["T0"][0]
                        for k in (2, 3, 4))
    ver["n_odd"] = sum(st_all[k]["oddpsi"][0] + st_all[k]["nopsi"][0]
                       for k in (2, 3, 4))
    g2_tot = [0, 0]
    for k in (2, 3, 4):
        gs = ver["g2stat"][k]
        g2_tot[0] += gs["T2"][0] + gs["T0"][0]
        g2_tot[1] += gs["T2"][1] + gs["T0"][1]
    ver["g2_tot"] = g2_tot
    # ожидания из G2-отчёта: T2+T0, [проверено, совпало]
    ver["g2exp_k"] = {2: [6473, 6473], 3: [4606, 4606], 4: [1788, 1788]}

    log("X-фаза: чётный T: %d пар, ΣT=%.3e; несовпадений: %d; no-ψ при чётном "
        "T: %d; X!=0 при T0: %d; |Im RHS|>1e-6: %d (%.1f с)"
        % (ver["n_even"], ver["sumT_even"], len(ver["mismatches"]),
           ver["bad"]["even_no_psi"], ver["bad"]["t0_x_nonzero"],
           ver["bad"]["rhs_imag"], ver["t_total"]))
    for k in (2, 3, 4):
        st = ver["stat"][k]
        log("k=%d: T2 %d/%d, T0 %d/%d, odd-ψ %d, no-ψ %d"
            % (k, st["T2"][0], st["T2"][1], st["T0"][0], st["T0"][1],
               st["oddpsi"][0], st["nopsi"][0]))
    log("контроль G2 (p<1e5, выборка G2): чётный T %d/%d (ожидание %d/%d)"
        % (g2_tot[0], g2_tot[1], G2_EXPECT_EVEN, G2_EXPECT_EVEN))
    if ver["mismatches"]:
        log("НЕСОВПАДЕНИЯ (T чётно):")
        for (b, p, k, T, tm4, X, RHS, s) in ver["mismatches"][:30]:
            log("  b=%d p=%d k=%d T=%d Tmod4=%d X=%d RHS=%s s=%s"
                % (b, p, k, T, tm4, X, RHS, s))
    log("время всего: %.1f с" % (time.time() - t_start))

    if full:
        val = {"bad": val_bad, "missing": csv_missing, "n_csv": n_csv}
        md = md_report(cnt_k, val, ver, ord_time, n_pairs)
        with open(MD_PATH, "w") as f:
            f.write(md)
        log("отчёт -> %s" % MD_PATH)
    else:
        log("SMOKE-прогон: отчёт не пишется")


if __name__ == "__main__":
    full = "--full" in sys.argv
    smoke = "--smoke" in sys.argv
    if full and smoke:
        sys.exit("укажите один режим: --full или --smoke")
    main(full)
