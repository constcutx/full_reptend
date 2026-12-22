#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
B1 (wnw): КАТАЛОГ ВСЕХ ПЛОСКИХ ОКОН МАЛЫХ ДЛИН N = 5..9 (ПОЛНЫЙ ПЕРЕБОР ПЕРЕСТАНОВОК).

Конвенции (совместимы с wnw_fclass_n8.py / wnw_spectra_research.py / E1–E5):
  окно: x = (x_0..x_{N-1}) — перестановка значений 0..N-1;
  нормировка в [-1,1]: w_n = 2*x_n/(N-1) - 1; центрирование w -= mean(w) (тождественно:
  Σ x_n = N(N-1)/2  ⇒  Σ w_n = 0);
  DFT: X_k = Σ_n w_n e^{-2πikn/N} (np.fft.fft); метрики — по k = 1..N-1 (DC исключён;
  у перестановочных окон X_0 = 0 тождественно);
  ПЛОСКОСТЬ: max_k |X_k| − min_k |X_k| < 1e-9 (k ≠ 0).

ТОЧНАЯ ЛЕММА (заменяет ДПФ-перебор точной целочисленной проверкой; используется как
независимый сертификат к каждому прогону):
    flat(k≠0)  ⟺  r_d = Σ_n w_n w_{n+d} = const (d ≠ 0)
               ⟺  T_d = Σ_n x_n x_{n+d} = const (d = 1..⌊N/2⌋),   T_d ∈ ℤ, T_{N−d} = T_d.
    Обязательное значение:  T_d = τ = N(3N²−7N+2)/12,  при этом |X_k|² = c² = N²(N+1)/(3(N−1)²).
    Вывод: r_d = (4T_d − N(N−1)²)/(N−1)² и Σ_d r_d = (Σ w)² = 0 ⇒ ρ = −r_0/(N−1),
    r_0 = N(N+1)/(3(N−1)) — всё фиксировано свойствами перестановки.
  НЕОБХОДИМОЕ УСЛОВИЕ: τ ∈ ℤ. Для N = 5, 7, 9 τ = 35/2, 175/3, 273/2 ∉ ℤ ⇒ плоских окон
  НЕТ строго (без перебора); для N = 6, 8 (τ = 34, 92) ниже сделан полный перебор (0 окон).

СИММЕТРИИ. Точные инварианты |X_k| (k ≠ 0): сдвиг индексов (n → n+s), реверс (n → −n),
  комплемент значений (x → N−1−x, т.е. w → −w). ВНИМАНИЕ: add-c (x → (x+c) mod N) НЕ
  является инвариантом (E3/window_ops_invariants_report.md, Л5: X'_k = X_k − (2N/(N−1))·(DFT u_c)_k,
  u_c = 1{x_n ≥ N−c}); поэтому число классов даётся для группы ⟨сдвиг, реверс, комплемент⟩.
  Для пустых множеств отличие от расширенной группы ⟨…, add⟩ вакуумно (0 = 0); замыкание
  множеств «ближайших» окон по каждому генератору проверяется численно и печатается.

Запуск: python3 ath/research/wnw_flat_smallN.py   (только numpy; N=9: 362880 перестановок)
"""
import time
from fractions import Fraction
from itertools import chain, permutations
from math import factorial

import numpy as np

T0 = time.time()
LINES = []


def out(s=""):
    print(s)
    LINES.append(str(s))


# ------------------------------------------------------------------ точные формулы
def tau_frac(N):
    """Обязательное значение T_d при плоском спектре (k≠0)."""
    return Fraction(N * (3 * N * N - 7 * N + 2), 12)


def c2_frac(N):
    """Обязательное значение |X_k|² при плоском спектре (k≠0)."""
    return Fraction(N * N * (N + 1), 3 * (N - 1) ** 2)


def r0_frac(N):
    """r_0 = Σ w_n² для перестановочного окна."""
    return Fraction(N * (N + 1), 3 * (N - 1))


def frac_str(fr):
    fr = Fraction(fr)
    return str(fr.numerator) if fr.denominator == 1 else f"{fr.numerator}/{fr.denominator}"


# ------------------------------------------------------------------ перебор
def enumerate_windows(N):
    """Полный перебор N! перестановок; возвращает массивы и обе проверки плоскости."""
    t0 = time.time()
    arr = np.fromiter(chain.from_iterable(permutations(range(N))),
                      dtype=np.int16, count=factorial(N) * N).reshape(-1, N)
    M = len(arr)
    assert M == factorial(N), (N, M)

    w = 2.0 * arr.astype(np.float64) / (N - 1) - 1.0
    w -= w.mean(axis=1, keepdims=True)          # тождественно (Σx — свойство перестановки)
    X = np.fft.fft(w, axis=1)
    A = np.abs(X[:, 1:])                        # k = 1..N-1
    spread = A.max(axis=1) - A.min(axis=1)
    flat_f = spread < 1e-9                      # критерий постановки (численный)

    arr64 = arr.astype(np.int64)
    D = N // 2
    T = np.empty((M, D), dtype=np.int64)
    for d in range(1, D + 1):
        T[:, d - 1] = np.einsum('ij,ij->i', arr64, np.roll(arr64, -d, axis=1))
    flat_x = (T == T[:, :1]).all(axis=1)        # точный критерий (целые T_d)

    dt = time.time() - t0
    return dict(N=N, M=M, arr=arr, w=w, A=A, spread=spread,
                flat_f=flat_f, flat_x=flat_x, T=T, dt=dt)


# ------------------------------------------------------------------ симметрии
def group_transforms(N, extended=False):
    """Список (P, e, c): y_n = (e * x[P[n]] + c) mod N.
    extended=False: ⟨сдвиг, реверс, комплемент⟩ (порядок 4N);
    extended=True:  ⟨сдвиг, реверс, комплемент, add⟩ = D_N(pos) × D_N(val) (порядок 4N²)."""
    tf = []
    idx = np.arange(N)
    for r in (1, -1):
        for s in range(N):
            P = (s + r * idx) % N
            if extended:
                for e in (1, -1):
                    for c in range(N):
                        tf.append((P, e, c))
            else:
                tf.append((P, 1, 0))            # позиционная симметрия
                tf.append((P, -1, N - 1))       # + комплемент значений
    return tf


def canon_codes(S, N, tf, powN):
    """Канонический код (min по группе) для каждой строки; коды в базе N однозначны."""
    S64 = S.astype(np.int64)
    best = None
    for (P, e, c) in tf:
        t = (e * S64[:, P] + c) % N
        codes = t @ powN
        best = codes if best is None else np.minimum(best, codes)
    return best


def orbit_reps(S, N, tf, powN):
    """Представители орбит (наименьший position-code в классе) и размеры орбит (внутри S)."""
    S64 = S.astype(np.int64)
    rowcodes = S64 @ powN
    ccodes = canon_codes(S, N, tf, powN)
    order = np.argsort(rowcodes, kind='stable')
    uniq, first, counts = np.unique(ccodes[order], return_index=True, return_counts=True)
    return S[order[first]], counts


def closure_fraction(S, N, op, powN):
    """Доля строк S, образ которых при операции op снова лежит в S (по base-N кодам)."""
    S64 = S.astype(np.int64)
    codes = np.sort(S64 @ powN)
    img = op(S)
    imcodes = img.astype(np.int64) @ powN
    return float(np.isin(imcodes, codes).mean())


# ------------------------------------------------------------------ печать
def flist(a, nd=3):
    return "[" + ", ".join(f"{v:.{nd}f}" for v in np.asarray(a, dtype=float)) + "]"


def ilist(a):
    return "[" + ", ".join(str(int(v)) for v in a) + "]"


def spectrum_of_row(x, N):
    w = 2.0 * np.asarray(x, dtype=float) / (N - 1) - 1.0
    w -= w.mean()
    return w, np.abs(np.fft.fft(w))


# ------------------------------------------------------------------ main
def main():
    out("=" * 100)
    out("B1 (wnw): каталог плоских окон малых длин N = 5..9 — полный перебор перестановок")
    out(f"numpy {np.__version__}; w = 2x/(N-1) − 1; X = fft(w); плоскость: разброс |X_k| < 1e-9 (k≠0)")
    out("=" * 100)

    # ---------------- §1 точные условия
    out()
    out("§1. Точные необходимые условия (лемма; до всякого перебора)")
    out("    flat(k≠0) ⟺ T_d = Σ x_n·x_{n+d} ≡ τ (d=1..⌊N/2⌋),  τ = N(3N²−7N+2)/12,  |X_k|² = c² = N²(N+1)/(3(N−1)²)")
    out(f"    {'N':>2} {'τ':>10} {'τ ∈ ℤ?':>8} {'c² = |X_k|² (при flat)':>22} {'c = |X_k|':>10} {'r_0 = Σw²':>12}")
    for N in range(2, 10):
        tau, c2, r0 = tau_frac(N), c2_frac(N), r0_frac(N)
        integ = "да" if tau.denominator == 1 else "НЕТ"
        cval = float(c2) ** 0.5
        out(f"    {N:>2} {frac_str(tau):>10} {integ:>8} {frac_str(c2):>22} {cval:>10.6f} {frac_str(r0):>12}")
    out("    Целочисленность τ — необходимое условие; среди N=2..9 выполнена только при N = 2, 3, 6, 8.")
    out("    Для N = 5, 7, 9 плоских окон нет уже по нецелому τ (перебор ниже это подтверждает).")

    # ---------------- §2 полный перебор
    out()
    out("§2. Полный перебор перестановок: N = 2..9 (фокус: 5..9)")
    hdr = (f"    {'N':>2} {'N!':>9} {'|FLAT| ДПФ(<1e-9)':>16} {'|FLAT| точный(целые)':>20} "
           f"{'совпадение':>10} {'min разброс':>12} {'медиана разброс':>15} {'t, с':>7}")
    out(hdr)
    results = {}
    for N in range(2, 10):
        r = enumerate_windows(N)
        results[N] = r
        ag = bool((r['flat_f'] == r['flat_x']).all())
        out(f"    {N:>2} {factorial(N):>9} {int(r['flat_f'].sum()):>16} {int(r['flat_x'].sum()):>20} "
            f"{str(ag):>10} {r['spread'].min():>12.6f} {np.median(r['spread']):>15.6f} {r['dt']:>7.1f}")
        # сертификат: если точный критерий нашёл окна — общее значение T_d равно τ
        if r['flat_x'].any():
            common = np.unique(r['T'][r['flat_x'], 0])
            tau = tau_frac(N)
            ok = (len(common) == 1) and (Fraction(int(common[0])) == tau)
            out(f"          точные flat-окна: T_d = {list(common)}; τ = {frac_str(tau)}; T_d = τ: {ok}")
    out("    (Для N = 6, 8 с целым τ перебор тоже даёт 0 — это не следствие интегральности.)")

    # ---------------- §2b точный дефицит (целые числа)
    out()
    out("§2b. Точный дефицит (целочисленно, без плавающей точки):")
    out("     d(x) = max_d |12·T_d − 12·τ| ∈ ℤ≥0;  min_x d(x) = k  ⇒  min_x max_d |T_d − τ| = k/12.")
    out(f"     {'N':>2} {'12·τ':>8} {'min d':>7} {'окон-аргминов':>14} {'min разброс |X| (ПФ)':>20} "
        f"{'аргмины совпали':>16}")
    for N in range(2, 10):
        r = results[N]
        T12 = N * (3 * N * N - 7 * N + 2)
        Dmax = np.abs(12 * r['T'] - T12).max(axis=1)
        dmin = int(Dmax.min())
        cnt = int((Dmax == dmin).sum())
        idx_d = np.nonzero(Dmax == dmin)[0]
        idx_s = np.nonzero(r['spread'] <= r['spread'].min() + 1e-12)[0]
        same = bool(np.array_equal(idx_d, idx_s))
        out(f"     {N:>2} {T12:>8} {dmin:>7} {cnt:>14} {r['spread'].min():>20.12f} {str(same):>16}")

    # ---------------- §3 структура и примеры
    out()
    out("§3. Структура: плоские окна и ближайшие окна (примеры)")
    for N in range(2, 10):
        r = results[N]
        arr, spread, A = r['arr'], r['spread'], r['A']
        powN = (N ** np.arange(N)).astype(np.int64)
        tf_true = group_transforms(N, extended=False)
        out()
        out(f"  --- N = {N} ---")
        if r['flat_x'].any():
            F = arr[r['flat_x']]
            reps, counts = orbit_reps(F, N, tf_true, powN)
            out(f"    ПЛОСКИХ ОКОН: {len(F)}  (классов по ⟨сдвиг,реверс,комплемент⟩: {len(reps)}; "
                f"размеры орбит: {sorted(counts.tolist())})")
            show = min(len(reps), 6)
            for x in reps[:show]:
                w, Xa = spectrum_of_row(x, N)
                out(f"      x = {ilist(x)}")
                out(f"        w = {flist(w, 3)};  |X_k| (k=1..N−1) = {flist(Xa[1:], 6)};  разброс = "
                    f"{float(np.abs(Xa[1:]).max() - np.abs(Xa[1:]).min()):.2e}")
            if len(reps) > show:
                out(f"      ... ещё {len(reps) - show} классов (см. отчет)")
        else:
            s_min = float(spread.min())
            idx1 = np.nonzero(spread <= s_min + 1e-12)[0]
            out(f"    ПЛОСКИХ ОКОН: 0.  Ближайшие: min разброс = {s_min:.12f}; окон на нём: {len(idx1)}")
            S1 = arr[idx1]
            reps1, counts1 = orbit_reps(S1, N, tf_true, powN)
            out(f"      классов (сдвиг/реверс/комплемент): {len(reps1)}; размеры орбит: "
                f"{sorted(counts1.tolist())[:12]}{'...' if len(counts1) > 12 else ''}")
            # замыкание множества ближайших
            ops = {
                'сдвиг-1': lambda S: np.roll(S, -1, axis=1),
                'реверс': lambda S: S[:, ::-1],
                'комплемент': lambda S: N - 1 - S,
                'add-1': lambda S: (S + 1) % N,
                'add-2': lambda S: (S + 2) % N,
            }
            cl = ", ".join(f"{k}={closure_fraction(S1, N, f, powN):.3f}" for k, f in ops.items())
            out(f"      замыкание argmin-множества: {cl}")
            show = min(len(reps1), 6)
            for x in reps1[:show]:
                w, Xa = spectrum_of_row(x, N)
                out(f"      x = {ilist(x)}")
                out(f"        |X| = {flist(Xa[1:], 6)};  разброс = "
                    f"{float(np.abs(Xa[1:]).max() - np.abs(Xa[1:]).min()):.12f}")
            # явные примеры: члены орбиты класса-лидера (5-8 окон)
            lead = reps1[0].astype(np.int64)
            members = []
            for (P, e, c) in tf_true:
                y = tuple(int(v) for v in (e * lead[P] + c) % N)
                if y not in members:
                    members.append(y)
            out("      примеры окон класса-лидера (элементы орбиты):")
            for y in members[:8]:
                out(f"        x = {ilist(y)}")
            # второй уровень (если классов мало)
            if len(reps1) < 5:
                rest = spread[spread > s_min + 1e-12]
                if rest.size:
                    s2 = float(rest.min())
                    idx2 = np.nonzero(np.abs(spread - s2) <= 1e-12)[0]
                    S2 = arr[idx2]
                    reps2, counts2 = orbit_reps(S2, N, tf_true, powN)
                    out(f"      второй уровень: разброс = {s2:.12f}; окон: {len(idx2)}; "
                        f"классов: {len(reps2)}")
                    for x in reps2[:max(0, 5 - len(reps1))]:
                        w, Xa = spectrum_of_row(x, N)
                        out(f"      x = {ilist(x)}")
                        out(f"        |X| = {flist(Xa[1:], 6)};  разброс = "
                            f"{float(np.abs(Xa[1:]).max() - np.abs(Xa[1:]).min()):.12f}")

    # ---------------- §4 add-c: инвариант или нет
    out()
    out("§4. Контроль: add-c НЕ является спектральным инвариантом (мотивировка выбора группы классов)")
    for N in range(5, 10):
        r = results[N]
        spread = r['spread']
        idx = int(np.argmin(spread))
        x = r['arr'][idx]
        w0, X0 = spectrum_of_row(x, N)
        a0 = np.abs(X0[1:])
        out(f"  N = {N}: окно x = {ilist(x)} (ближайшее, разброс {spread[idx]:.6f})")
        ops = [
            ('сдвиг-1 (инвариант)', np.roll(x, -1)),
            ('реверс (инвариант)', x[::-1]),
            ('комплемент (инвариант)', N - 1 - x),
            ('add-1 (НЕ инвариант)', (x + 1) % N),
            ('add-2 (НЕ инвариант)', (x + 2) % N),
        ]
        for name, y in ops:
            _, X1 = spectrum_of_row(y, N)
            a1 = np.abs(X1[1:])
            d = float(np.max(np.abs(a1 - a0)))
            flag = "OK" if d < 1e-9 else "ИЗМЕНЯЕТ"
            out(f"      {name:>24}: max_k | |X'_k| − |X_k| | = {d:.3e}  [{flag}]")

    # ---------------- §5 сводка
    out()
    out("§5. СВОДКА (числа из этого прогона)")
    out(f"    {'N':>2} {'N!':>9} {'flat сырых':>10} {'классов':>8} {'τ ∈ ℤ':>7} {'min разброс':>12} {'вывод':>34}")
    conclusions = {
        2: "1 тривиальный класс (только k=1)", 3: "1 тривиальный класс (k=1,2 сопряжены)",
        4: "нет (τ ∉ ℤ)", 5: "нет (τ ∉ ℤ)", 6: "нет (полный перебор)",
        7: "нет (τ ∉ ℤ)", 8: "нет (полный перебор)", 9: "нет (τ ∉ ℤ)",
    }
    for N in range(2, 10):
        r = results[N]
        cnt = int(r['flat_x'].sum())
        if cnt:
            powN = (N ** np.arange(N)).astype(np.int64)
            reps, _ = orbit_reps(r['arr'][r['flat_x']], N, group_transforms(N), powN)
            ncl = len(reps)
        else:
            ncl = 0
        out(f"    {N:>2} {factorial(N):>9} {cnt:>10} {ncl:>8} "
            f"{'да' if tau_frac(N).denominator == 1 else 'нет':>7} {r['spread'].min():>12.6f} "
            f"{conclusions[N]:>34}")

    # кросс-проверка с wnw_fclass_n8.py (N=8: 0 окон; argmin-класс C: 64 окна,
    # НО в fclass метрика — разброс |X|²: (56+4√2)/49; у нас в §2/§3 — разброс |X|)
    r8 = results[8]
    idx8 = np.nonzero(r8['spread'] <= r8['spread'].min() + 1e-12)[0]
    sq8 = r8['A'][idx8] ** 2
    spread_sq = sq8.max(axis=1) - sq8.min(axis=1)
    uniq_sq = np.unique(np.round(spread_sq, 12))
    sexact = (56 + 4 * np.sqrt(2)) / 49
    out()
    out("    Кросс-проверка с wnw_fclass_n8.py: N=8 — плоских 0 (совпадает);")
    out(f"      argmin-окон: {len(idx8)} (в fclass: 64); разброс |X| = {float(r8['spread'].min()):.12f}")
    out(f"      разброс |X|² (метрика fclass): различных значений {len(uniq_sq)}: "
        f"{uniq_sq[0]:.15f} vs (56+4√2)/49 = {sexact:.15f}; |Δ| = {abs(uniq_sq[0] - sexact):.2e}")
    out(f"      max|X|² = {sq8.max():.12f} vs (200+4√2)/49 = {(200 + 4 * np.sqrt(2)) / 49:.12f}; "
        f"min|X|² = {sq8.min():.12f} vs 144/49 = {144 / 49:.12f}")
    # N=3: разброс плоских окон должен быть машинным нулём
    r3 = results[3]
    out(f"    N=3 (контроль): плоских {int(r3['flat_x'].sum())}; max разброс среди них = "
        f"{r3['spread'][r3['flat_x']].max():.2e}")

    out()
    out(f"Время прогона: {time.time() - T0:.1f} с; numpy {np.__version__}.")


if __name__ == "__main__":
    main()
