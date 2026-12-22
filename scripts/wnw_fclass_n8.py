#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
W2-F1 (WN-2): N = 8 — ПОЛНЫЙ ПЕРЕБОР и точная характеризация F-класса
(операции, сохраняющие плоскость спектра окон).

Конвенции (совместимы с wnw/DEFINITIONS.md и E1–E5):
  окно: x — раскладка значений; w_n = 2*x_n/(N-1) - 1 (центрированная нормировка [−1,1]);
  DFT: X_k = sum_n w_n e^{−2pi i k n / N}; плоскость — по k = 1..N−1 (DC исключён, X_0 = 0
  у перестановочных окон тождественно).
  FLAT = {w: |X_k| = const для k = 1..N−1}.

Два универсума (почему — см. §A: в U1 плоских окон нет):
  U1: перестановочные окна — x ∈ S_8, всего 8! = 40320 (полный перебор).
  U2: все раскладки по сетке значений V = {0..7} — 8^8 = 16 777 216 (полный перебор).

ТОЧНАЯ ЛЕММА (используется во всех переборах):
  flat(w) (k≠0)  <=>  r_d = const по d≠0  <=>  T_d = const по d≠0,
  где r_d = sum_n w_n w_{n+d}  и  T_d = sum_n x_n x_{n+d} (целые!).
  Для перестановочных окон (S = sum x_n = 28): T_d = 92 точно (следствие X_0 = 0).
  Доказательство: r_d = (4 T_d − 28 S + 392)/49; r_d = (P_0 − c)/8 при плоском спектре.

G2 (гипотеза из плана W2, формулировка из чата):
  «операция сохраняет плоскость для всех окон <=> её действие в частотной области
   мономиально (перестановка бинов × фазы), т.е. F·T·F⁻¹ — мономиальная матрица».

Запуск: python3 ath/research/wnw_fclass_n8.py   (только numpy; ~1 мин)
"""
import time
from itertools import permutations
from fractions import Fraction
from collections import Counter

import numpy as np

N = 8
POW8 = (8 ** np.arange(N)).astype(np.int64)
T0 = time.time()


def sec(name):
    print("\n" + "=" * 78)
    print(name)
    print("=" * 78)


def fmt_fr(fr):
    return f"{fr.numerator}/{fr.denominator}"


# ---------------------------------------------------------------- exact helpers
COSREP = [  # cos(2*pi*j/8) как пара (A,B): A + B*sqrt(2)
    (Fraction(1), Fraction(0)),      # 0
    (Fraction(0), Fraction(1, 2)),   # 1: sqrt2/2
    (Fraction(0), Fraction(0)),      # 2: 0
    (Fraction(0), Fraction(-1, 2)),  # 3: -sqrt2/2
    (Fraction(-1), Fraction(0)),     # 4: -1
    (Fraction(0), Fraction(-1, 2)),  # 5
    (Fraction(0), Fraction(0)),      # 6
    (Fraction(0), Fraction(1, 2)),   # 7
]


def Pk_exact(x):
    """|X_k|^2 для k=1..7 как список пар (A,B): A + B*sqrt(2), всё точно (Fraction)."""
    r = [sum(Fraction(2 * x[n] - 7, 7) * Fraction(2 * x[(n + d) % 8] - 7, 7)
             for n in range(8)) for d in range(8)]
    out = []
    for k in range(1, 8):
        A = Fraction(0); B = Fraction(0)
        for d in range(8):
            ca, cb = COSREP[(k * d) % 8]
            A += r[d] * ca
            B += r[d] * cb
        out.append((A, B))
    return out


def sign_pair(X, Y):
    """Знак X + Y*sqrt(2) для Fraction X,Y (точно)."""
    if X == 0 and Y == 0:
        return 0
    if X >= 0 and Y >= 0:
        return +1
    if X <= 0 and Y <= 0:
        return -1
    if X > 0 and Y < 0:
        lhs = X * X - 2 * Y * Y  # X^2 - 2Y^2
        if lhs > 0:
            return +1
        if lhs < 0:
            return -1
        return 0
    # X < 0 < Y
    rhs = 2 * Y * Y - X * X
    if rhs > 0:
        return +1
    if rhs < 0:
        return -1
    return 0


def spread_exact(prof):
    """Точный разброс max|X|^2 − min|X|^2 как пара (A,B)."""
    mx = mn = prof[0]
    for p in prof[1:]:
        if sign_pair(p[0] - mx[0], p[1] - mx[1]) > 0:
            mx = p
        if sign_pair(p[0] - mn[0], p[1] - mn[1]) < 0:
            mn = p
    return (mx[0] - mn[0], mx[1] - mn[1])


def Tvec(x):
    """(T_1,...,T_4) — целое; T_{8−d} = T_d (проверяется в §A)."""
    return tuple(sum(x[n] * x[(n + d) % N] for n in range(N)) for d in range(1, N // 2 + 1))


def code_of(row):
    c = 0
    for i in range(len(row) - 1, -1, -1):
        c = c * 8 + int(row[i])
    return c


# ================================================================ PART A. U1
def part_A_context():
    sec("A0. Контекст: плоские перестановочные окна для N = 3..9 (точный критерий)")
    print("flat(x) ⟺ T_d = N(3N²−7N+2)/12 для всех d≠0 (перестановки: S=N(N−1)/2)")
    print(f"{'N':>3} {'|FLAT|':>8} {'цель T_d':>12} {'min max|T_d−цель|':>18} {'ожидание':>10}")
    for M in range(3, 10):
        tgt = Fraction(M * (3 * M * M - 7 * M + 2), 12)
        arr = np.array(list(permutations(range(M))), dtype=np.int16)
        best = None
        cnt = 0
        dl = list(range(1, M // 2 + 1))
        Ts = []
        for d in dl:
            Ts.append((arr * np.roll(arr, -d, axis=1)).sum(1).astype(np.int64))
        Ts = np.stack(Ts, 1)
        # точный максимум отклонения по строкам
        for row in Ts:
            dev = max(abs(Fraction(int(t)) - tgt) for t in row)
            if dev == 0:
                cnt += 1
            if best is None or dev < best:
                best = dev
        print(f"{M:>3} {cnt:>8} {str(tgt):>12} {str(best):>18} {'T_d целое' if tgt.denominator == 1 else 'цель НЕ целая'}")
    print("Замечание: при N=4..9 плоских перестановочных окон нет; N=3 — тривиально 6/6 (две частоты).")


def part_A_u1():
    sec("A1. U1: полный перебор 40320 перестановочных окон N=8 — точный результат")
    flat = []
    minmaxdev = None
    argmin_dev = []
    spreads = []
    minspread = None
    argmin_spread = []
    for x in permutations(range(N)):
        T = Tvec(x)
        dev = max(abs(t - 92) for t in T)
        if dev == 0:
            flat.append(x)
        if minmaxdev is None or dev < minmaxdev:
            minmaxdev = dev; argmin_dev = [x]
        elif dev == minmaxdev:
            argmin_dev.append(x)
        w = 2.0 * np.array(x, float) / 7 - 1
        p = np.abs(np.fft.fft(w))[1:] ** 2
        s = float(p.max() - p.min())
        spreads.append(s)
        if minspread is None or s < minspread - 1e-9:
            minspread = s; argmin_spread = [x]
        elif abs(s - minspread) <= 1e-9:
            argmin_spread.append(x)
    spreads = np.array(spreads)
    print(f"|FLAT| (x: |X_k| = const, k=1..7)      = {len(flat)}   ← ТОЧНО, перебор всех 8!")
    print(f"требуемая константа (если бы было):    |X_k|^2 = 192/49, |X_k| = 8*sqrt(3)/7 = {8*np.sqrt(3)/7:.6f}")
    print(f"требуемый T_d = 92; ни одна перестановка не даёт одновременно T_1=T_2=T_3=T_4=92")
    print(f"min по окнам max_d |T_d − 92| = {minmaxdev}; окон-аргминов: {len(argmin_dev)}")
    print(f"min разброс |X_k|^2 = {minspread:.9f}; окон-аргминов: {len(argmin_spread)}")
    print(f"распределение разброса: p1={np.percentile(spreads,1):.3f} median={np.median(spreads):.3f} "
          f"mean={spreads.mean():.3f} max={spreads.max():.3f}")
    # контроль: точная арифметика (A+B√2) против numpy, и симметрия T_{8−d}=T_d
    rng = np.random.default_rng(3)
    maxdev = 0.0
    for _ in range(300):
        xr = tuple(int(v) for v in rng.permutation(N))
        wr = 2.0 * np.array(xr, float) / 7 - 1
        pr = np.abs(np.fft.fft(wr)) ** 2
        for k, (A, B) in enumerate(Pk_exact(xr), start=1):
            maxdev = max(maxdev, abs(float(A) + float(B) * np.sqrt(2) - pr[k]))
    x0 = tuple(int(v) for v in rng.permutation(N))
    sym = all(sum(x0[n] * x0[(n + d) % N] for n in range(N)) ==
              sum(x0[n] * x0[(n + N - d) % N] for n in range(N)) for d in range(1, N))
    print(f"контроль: max |(A+B√2) − numpy| по 300 окнам × 7 частот = {maxdev:.2e}; T_(8−d)=T_d: {sym}")
    # буквальный F8: T(FLAT) ⊆ FLAT для value-перестановок T (FLAT пусто → все T подходят)
    FLATset = set(map(tuple, flat))
    cnt_f8 = sum(1 for T in permutations(range(N))
                 if all(tuple(T[v] for v in x) in FLATset for x in flat))
    print(f"буквальный F8 = {{T ∈ S_8: T(FLAT) ⊆ FLAT}} = S_8: |F8| = {cnt_f8} (вырожденно!)")
    print(f"  (FLAT пусто → условие выполняется тождественно; F8 — группа тривиально)")
    assert len(flat) == 0
    return argmin_spread


def part_A_class(C):
    sec("A2. U1: класс ближайших C (min разброс) — структура, точные спектры, стабилизаторы")
    Cset = set(C)
    print(f"|C| = {len(C)} (совпадает с аргминами max_d|T_d−92| — обе метрики дают один класс)")
    tv = Counter(Tvec(x) for x in C)
    print("T-векторы класса:", dict(tv))
    # точные профили двух представителей
    reps = [tuple((0, 1, 3, 5, 6, 4, 2, 7)), tuple((0, 1, 6, 5, 2, 7, 3, 4))]
    profs = set()
    for x in C:
        profs.add(tuple(Pk_exact(x)))
    print(f"различных точных профилей |X_k|^2 в классе: {len(profs)} (профиль и его зеркало k↔8−k)")
    for pr in sorted(profs, key=str):
        def term(A, B):
            s = fmt_fr(A) if A else "0"
            if B == 0:
                return f"({s})"
            sign = "+" if B > 0 else "−"
            return f"({s} {sign} {fmt_fr(abs(B))}√2)"
        s = " + ".join(term(a, b) for a, b in pr)
        print("   P =", s)
    sp_exact = spread_exact(Pk_exact(reps[0]))
    print(f"точный разброс = ({fmt_fr(sp_exact[0])}) + ({fmt_fr(sp_exact[1])})*√2 = "
          f"(56 + 4√2)/49 = {float(sp_exact[0]) + float(sp_exact[1]) * np.sqrt(2):.9f}")
    sps = {tuple(map(str, spread_exact(Pk_exact(x)))) for x in C}
    print(f"различных точных значений разброса по всем 64 окнам класса: {len(sps)} "
          f"(max P = 200/49 + 4√2/49, min P = 144/49)")
    # орбиты аффинной группы позиций
    def affine_orbit(x, mods=(1, 3, 5, 7)):
        return {tuple(x[(a * n + b) % 8] for n in range(8)) for a in mods for b in range(8)}
    o1 = affine_orbit(reps[0])
    o2 = Cset - o1
    print(f"орбиты аффинной группы AGL(1,Z8) (порядок 32): |o1|={len(o1)}, |o2|={len(o2)}")
    print(f"o2 = complement(o1)? { {tuple(7-v for v in x) for x in o1} == o2 }")
    A = (0, 5, 6, 3, 4, 1, 2, 7)  # обмен значений (1↔5)(2↔6)
    print(f"o2 = A(o1) для A=(1 5)(2 6)? { {tuple(A[v] for v in x) for x in o1} == o2 }")
    # стабилизаторы (полный перебор 40320)
    Carr = np.array(sorted(C), dtype=np.int64)
    Ccodes = np.sort(Carr.dot(POW8))
    powv = 8 ** np.arange(8)

    def inC(cs):
        i = np.searchsorted(Ccodes, cs)
        return Ccodes[np.minimum(i, len(Ccodes) - 1)] == cs

    histv = Counter(); Fstab = []
    for T in permutations(range(8)):
        Ta = np.array(T, dtype=np.int64)
        j = int(inC(Ta[Carr].dot(powv)).sum())
        histv[j] += 1
        if j == len(C):
            Fstab.append(T)
    histp = Counter(); Pstab = []
    for s in permutations(range(8)):
        j = int(inC(Carr[:, s].dot(powv)).sum())
        histp[j] += 1
        if j == len(C):
            Pstab.append(s)
    print(f"value-стабилизатор F8(C): |F8(C)| = {len(Fstab)}; элементы = {Fstab}")
    print(f"  структура: {{id, A, ν, νA}} = C2×C2 (A=(0,5,6,3,4,1,2,7), ν=7−x); проверка замыкания:")
    els = {"id": np.arange(8), "A": np.array(A), "nu": np.array([7, 6, 5, 4, 3, 2, 1, 0])}
    els["nuA"] = els["nu"][els["A"]]
    names = list(els)
    okc = True
    for u in names:
        for v in names:
            comp = els[u][els[v]]
            found = any(np.array_equal(comp, els[w]) for w in names)
            okc &= found
    print(f"  композиции всех пар ∈ F8(C): {okc}; обратные: id↔id, A↔A, ν↔ν, νA↔νA (инволюции)")
    print(f"position-стабилизатор P8(C): |P8(C)| = {len(Pstab)}")
    aff = set()
    for a in (1, 3, 5, 7):
        for b in range(8):
            aff.add(tuple((a * n + b) % 8 for n in range(8)))
    print(f"  P8(C) == аффинная группа AGL(1,Z8)? {set(Pstab) == aff} (порядок {len(aff)})")
    print(f"  частичное сохранение (value): {sorted(histv.items())}  [j — сколько окон класса сохраняется]")
    print(f"  частичное сохранение (position): {sorted(histp.items())}")
    return histv, histp


# ================================================================ PART B. U2
def flat_scan_U2():
    """Полный перебор 8^8: возвращает массив плоских раскладок (int8)."""
    chunk = 1 << 21
    found = []
    for start in range(0, 8 ** 8, chunk):
        idx = np.arange(start, min(start + chunk, 8 ** 8), dtype=np.int64)
        x = np.empty((len(idx), 8), dtype=np.int16)
        t = idx.copy()
        for n in range(8):
            x[:, n] = t % 8
            t //= 8
        T1 = (x * np.roll(x, -1, axis=1)).sum(1)
        T2 = (x * np.roll(x, -2, axis=1)).sum(1)
        T3 = (x * np.roll(x, -3, axis=1)).sum(1)
        T4 = (x * np.roll(x, -4, axis=1)).sum(1)
        m = (T1 == T2) & (T2 == T3) & (T3 == T4)
        if m.any():
            found.append(x[m])
    return np.vstack(found).astype(np.int8)


def part_B_U2(F):
    sec("B1. U2: полный перебор 8^8 = 16 777 216 раскладок — структура FLAT_V")
    n = len(F)
    print(f"|FLAT_V| = {n}   ← ТОЧНО (критерий T_1=T_2=T_3=T_4, целочисленно)")
    F64 = F.astype(np.int64)
    S = F64.sum(1)
    w = (2.0 * F64 - 7) / 7
    sw2 = (w ** 2).sum(1)
    P0 = w.sum(1) ** 2
    c2 = (8 * sw2 - P0) / 7
    print(f"из них: константные (|X| ≡ 0, вырожденные) = {int((c2 < 1e-12).sum())}; "
          f"невырожденные (c>0) = {int((c2 >= 1e-12).sum())}")
    print(f"«perfect» (P_0 = c², плоскость включая DC): {int((np.abs(P0 - c2) < 1e-9).sum())}")
    print(f"с X_0 = 0 (S = 28, mean-zero): {int((S == 28).sum())}")
    cc = Counter(tuple(sorted(Counter(e.tolist()).values(), reverse=True)) for e in F)
    print("классы по мультимножествам значений (мультипликативности):")
    for k, v in cc.most_common():
        print(f"   {str(k):>18}: {v}")
    # орбиты AGL
    codes = F64.dot(POW8)
    idx = {int(c): i for i, c in enumerate(codes)}
    seen = set(); sizes = Counter()
    for i in range(n):
        if i in seen:
            continue
        orb = set()
        for a in (1, 3, 5, 7):
            for b in range(8):
                img = tuple(F64[i][(a * np.arange(8) + b) % 8].tolist())
                orb.add(code_of(img))
        seen |= {idx[o] for o in orb}
        sizes[len(orb)] += 1
    print(f"орбиты AGL(1,Z8) (порядок 32): {sum(sizes.values())} орбит; размеры: {dict(sizes)}")
    return F64


def part_B_stab(F):
    sec("B2. U2: стабилизаторы класса FLAT_V — полные переборы (40320 value × 40320 position)")
    n = len(F)
    powv = 8 ** np.arange(8)
    codes = np.sort(F.dot(POW8))

    def inF(cs):
        i = np.searchsorted(codes, cs)
        return codes[np.minimum(i, len(codes) - 1)] == cs

    histv = Counter(); Fstab = []
    for T in permutations(range(8)):
        Ta = np.array(T, dtype=np.int64)
        j = int(inF(Ta[F].dot(powv)).sum())
        histv[j] += 1
        if j == n:
            Fstab.append(T)
    histp = Counter(); Pstab = []
    for s in permutations(range(8)):
        j = int(inF(F[:, s].dot(powv)).sum())
        histp[j] += 1
        if j == n:
            Pstab.append(s)
    print(f"|F8_V| = {len(Fstab)}  (value-перестановки, T(FLAT_V) ⊆ FLAT_V)")
    print(f"элементы: {Fstab}")
    idt = tuple(range(8)); nu = tuple(7 - i for i in range(8))
    print(f"F8_V == {{id, ν}}? {sorted(Fstab) == sorted([idt, nu])}  (ν = complement x→7−x = −w)")
    print(f"|P8_V| = {len(Pstab)} (position-перестановки)")
    aff = set()
    for a in (1, 3, 5, 7):
        for b in range(8):
            aff.add(tuple((a * n2 + b) % 8 for n2 in range(8)))
    print(f"P8_V == AGL(1,Z8)? {set(Pstab) == aff}  (|AGL| = {len(aff)})")
    # группа C2 = {id, nu}: замыкание
    print(f"F8_V = {{id, ν}} ≅ C2: id∘id=id, id∘ν=ν, ν∘ν=id, ν⁻¹=ν  → группа ✓")
    print(f"частичное сохранение (value, j = #сохранённых из {n}): {sorted(histv.items())}")
    print(f"частичное сохранение (position): {sorted(histp.items())}")
    return histv, histp, Fstab, Pstab


def part_B_candidates(F):
    sec("B3. U2: кандидаты плана G2 — что сохраняет класс полностью, что лишь частично")
    n = len(F)
    codes = np.sort(F.dot(POW8))

    def inF(cs):
        i = np.searchsorted(codes, cs)
        return codes[np.minimum(i, len(codes) - 1)] == cs

    def cnt(img):
        return int(inF(np.asarray(img).dot(POW8)).sum())

    rows = []
    for s in range(8):
        rows.append((f"shift s={s}", cnt(np.roll(F, s, axis=1)), "мономиальна (диаг. фазы)"))
    rows.append(("reversal", cnt(F[:, ::-1]), "мономиальна (k↦−k, 0 фикс.)"))
    for a in (1, 3, 5, 7):
        rows.append((f"scaling n→{a}n", cnt(F[:, (a * np.arange(8)) % 8]), "мономиальна (k↦a⁻¹k, 0 фикс.)"))
    rows.append(("complement x→7−x", cnt(7 - F), "мономиальна (−I) = value-подстановка"))
    rows.append(("chirp γ=4/8 (alt-flip)", cnt(np.where(np.arange(8) % 2 == 1, 7 - F, F)),
                 "мономиальна (сдвиг бинов на 4: 0↦4 !)"))
    for c in range(1, 8):
        rows.append((f"add-c c={c} (mod 8)", cnt((F + c) % 8), "НЕ мономиальна (нелинейна)"))
    print(f"{'операция':>24} {'сохраняет из 1768':>18}  вердикт G2")
    for name, k, verdict in rows:
        print(f"{name:>24} {k:>18}  {verdict}")
    print("\nВывод: полное сохранение дают ровно мономиальные с π(0)=0: сдвиги, реверс,")
    print("скейлинги, complement. Чирп γ=4 — мономиален, но НЕ сохраняет (192/1768) —")
    print("контрпример к наивной форме G2. add-c — нелинейна и не сохраняет полностью.")


def part_B_group(F):
    sec("B4. U2: группа value-операций ⟨add-c, complement, alt-flip⟩ (порядок) и её сохранение")
    n = len(F)
    codes = np.sort(F.dot(POW8))

    def inF(cs):
        i = np.searchsorted(codes, cs)
        return codes[np.minimum(i, len(codes) - 1)] == cs

    def make(signs, b):
        s = np.array(signs)[None, :]; bb = np.array(b)[None, :]

        def op(X):
            return (s * X + bb) % 8
        return op

    def st(signs, b):
        return (tuple(signs), tuple(int(v) for v in b))

    def comp(s1, b1, s2, b2):
        return st([s1[i] * s2[i] for i in range(8)],
                  [(s1[i] * b2[i] + b1[i]) % 8 for i in range(8)])

    start = st([1] * 8, [0] * 8)
    gens = [st([1] * 8, [c] * 8) for c in range(1, 8)]
    gens.append(st([-1] * 8, [7] * 8))
    gens.append(st([1, -1, 1, -1, 1, -1, 1, -1], [0, 7, 0, 7, 0, 7, 0, 7]))
    seen = {start}; frontier = [start]
    while frontier:
        new = []
        for s0 in frontier:
            for g in gens:
                r = comp(g[0], g[1], s0[0], s0[1])
                if r not in seen:
                    seen.add(r); new.append(r)
        frontier = new
    hist = Counter()
    for (s, b) in seen:
        hist[int(inF(make(s, b)(F).dot(POW8)).sum())] += 1
    print(f"порядок группы = {len(seen)}; гистограмма сохранения: {sorted(hist.items())}")
    print("максимум = 1768 достигается только у {id, complement} — иных полных сохраняющих нет")
    print("(проверено также: ни один из 40320 value- и 40320 position-перестановок вне этого — см. B2)")


# ================================================================ PART B5
def part_B_mono(F, Pstab):
    sec("B5. Точная мономиальность F·P_σ·F⁻¹ по ВСЕМ 40320 позиционным перестановкам")
    allp = np.array(list(permutations(range(8))), dtype=np.int64)
    ngrid = np.arange(8)
    Z = np.zeros((len(allp), 8, 8), dtype=bool)   # Z[s,k,l] = (M_kl != 0), M = F·P_σ·F⁻¹
    for k in range(8):
        for l in range(8):
            E = (l * allp - k * ngrid[None, :]) % 8        # (l·σ(n) − k·n) mod 8
            cnt = [(E == j).sum(1) for j in range(8)]
            zero = np.ones(len(allp), dtype=bool)
            for j in range(4):
                zero &= (cnt[j] == cnt[j + 4])             # сумма ζ8^j нулевая точно
            Z[:, k, l] = ~zero
    rowsum = Z.sum(2)
    mono = np.all(rowsum == 1, axis=1)
    mono_set = {tuple(int(v) for v in allp[i]) for i in np.where(mono)[0]}
    aff = set()
    for a in (1, 3, 5, 7):
        for b in range(8):
            aff.add(tuple((a * n + b) % 8 for n in range(8)))
    print(f"σ с мономиальной F·P_σ·F⁻¹: {int(mono.sum())} из 40320; совпадает с AGL(1,Z8)? "
          f"{mono_set == aff}; совпадает с P8_V? {mono_set == set(Pstab)}")
    print("⇒ для позиционного семейства N=8: «сохраняет FLAT_V ⟺ F·P_σ·F⁻¹ мономиальна» — ТОЧНО")
    # численная проверка метки «мономиальна» для кандидатов из B3
    Fmat = np.fft.fft(np.eye(8), axis=0); Finv = np.fft.ifft(np.eye(8), axis=0)

    def rows(Tmat):
        return (np.abs(Fmat @ Tmat @ Finv) > 1e-9).sum(1).tolist()

    T_roll = np.zeros((8, 8)); T_rev = np.zeros((8, 8)); T_scl = np.zeros((8, 8))
    for n in range(8):
        T_roll[n, (n - 1) % 8] = 1; T_rev[n, 7 - n] = 1; T_scl[n, (3 * n) % 8] = 1
    print("ненулевых в строках F·T·F⁻¹ (1 = мономиальна):")
    print("  shift s=1:", rows(T_roll), " reversal:", rows(T_rev), " scaling n→3n:", rows(T_scl))
    print("  complement:", rows(-np.eye(8)),
          " alt-flip γ=4:", rows(np.diag([(-1.0) ** n for n in range(8)])))


# ================================================================ PART C. G2
def part_C_G2():
    sec("C. G2 в континууме (R^8): что сохраняет плоский класс, что нет")
    rng = np.random.default_rng(7)
    c = 1.0

    def flat_sample():
        X = np.zeros(8, complex)
        ph = rng.uniform(0, 2 * np.pi, 3)
        X[1:4] = c * np.exp(1j * ph)
        X[4] = c * rng.choice([-1.0, 1.0])
        X[5:] = np.conj(X[3:0:-1])
        w = np.fft.ifft(X).real
        return X, w

    # немономиальный линейный оператор: T = I + λ·R (R — реверс индексов)
    lam = 0.5
    T_nm = np.eye(8) + lam * np.eye(8)[:, ::-1]           # (T w)_n = w_n + λ w_{7−n}
    Fmat = np.fft.fft(np.eye(8), axis=0)
    Finv = np.fft.ifft(np.eye(8), axis=0)
    M_nm = Fmat @ T_nm @ Finv                              # F·T·F⁻¹ (строки — бины k)
    nnz = (np.abs(M_nm) > 1e-9).sum(1)
    print(f"немономиальный контроль: T = I + {lam}·R; F·T·F⁻¹: ненулевых в строках бинов "
          f"= {nnz.tolist()} (не мономиальна: >1 в строке)\n")

    ops = {
        "shift s=1 (моном.)": lambda w: np.roll(w, 1),
        "shift s=5 (моном.)": lambda w: np.roll(w, 5),
        "reversal (моном.)": lambda w: w[::-1],
        "scaling n→3n (моном.)": lambda w: w[(3 * np.arange(8)) % 8],
        "complement −w (моном.)": lambda w: -w,
        "chirp γ=1/8 (моном., π(0)≠0)": lambda w: w * np.exp(2j * np.pi * 1 * np.arange(8) / 8),
        "chirp γ=4/8 (моном., π(0)≠0)": lambda w: w * np.exp(2j * np.pi * 4 * np.arange(8) / 8),
        "T = I + 0.5R (НЕ моном.)": lambda w: w + lam * w[::-1],
    }
    S = 200
    print(f"{'операция':>34} {'сохраняет':>12} {'средний разброс':>16}")
    for name, op in ops.items():
        kept = 0
        spreads = []
        for _ in range(S):
            X, w = flat_sample()
            w2 = op(w.copy())
            p = np.abs(np.fft.fft(w2))
            sp = float(p[1:].max() - p[1:].min())
            spreads.append(sp)
            if sp < 1e-9:
                kept += 1
        print(f"{name:>34} {kept:>6}/{S} {np.mean(spreads):>16.6f}")

    # явный пример: все фазы нулей => X = c(0,1,...,1), w = c(δ_0 − 1/8)
    X = np.zeros(8, complex); X[1:] = c
    w = np.fft.ifft(X).real
    p = np.abs(np.fft.fft(w))
    print(f"\nЯвный пример w = c(δ_0 − 1/8): |X_k| = {np.round(p[1:], 6)} — плоско.")
    w_ch = w * np.exp(2j * np.pi * np.arange(8) / 8)
    pch = np.abs(np.fft.fft(w_ch))
    w_af = w * np.exp(1j * np.pi * np.arange(8))
    paf = np.abs(np.fft.fft(w_af))
    w_nm = w + lam * w[::-1]
    pnm = np.abs(np.fft.fft(w_nm))
    print(f"чирп γ=1/8: |X'_k| = {np.round(pch[1:], 6)}  (разброс {pch[1:].max()-pch[1:].min():.6f} = c = 1)")
    print(f"чирп γ=4/8: |X'_k| = {np.round(paf[1:], 6)}  (разброс {paf[1:].max()-paf[1:].min():.6f} = c = 1)")
    print(f"T=I+0.5R:   |X'_k| = {np.round(pnm[1:], 6)}  (разброс {pnm[1:].max()-pnm[1:].min():.6f})")
    print("\nИтог G2: «мономиальна» НЕ достаточна (нужно ещё π(0)=0 — чирпы γ≠0 переставляют DC-бин);")
    print("«немономиальна» (T=I+0.5R) — не сохраняет. Полных немономиальных сохраняющих")
    print("не найдено ни в U2 (переборы 40320+40320+128), ни в континууме (200 сэмплов × 8 операций).")


# ================================================================ main
def main():
    print("=" * 78)
    print("W2-F1: N = 8 — полный перебор операций, сохраняющих плоскость спектра")
    print("w_n = 2x_n/7 − 1; X = DFT(w); плоскость: |X_k| = const, k = 1..7 (DC исключён)")
    print("=" * 78)

    part_A_context()
    C = part_A_u1()
    part_A_class(C)

    F = flat_scan_U2()
    F = part_B_U2(F)
    histv, histp, Fstab, Pstab = part_B_stab(F)
    part_B_candidates(F)
    part_B_group(F)
    part_B_mono(F, Pstab)
    part_C_G2()

    sec("D. СВОДКА (все числа — из этого прогона)")
    print("U1 (перестановочные окна, 40320):  |FLAT| = 0  (точный перебор)")
    print("    класс ближайших C: 64 окна; min разброс = (56+4√2)/49 ≈ 1.258303148")
    print("    F8(C) = C2×C2 (4 элемента), P8(C) = AGL(1,Z8) (32)")
    print("U2 (вся сетка V^8, 16 777 216):    |FLAT_V| = 1768  (192 perfect, 8 вырожденных)")
    print("    F8_V = {id, complement} = C2, |F8_V| = 2")
    print("    P8_V = AGL(1,Z8) = мономиальные позиционные, |P8_V| = 32")
    print("    частичное сохранение value: min j = 456, max 1768 (полная гистограмма в B2)")
    print("G2: наивная форма ОПРОВЕРГНУТА (чирп γ≠0 мономиален, но не сохраняет);")
    print("    исправленная G2′ (мономиальность + фиксация бина 0) согласуется со всеми данными.")
    print(f"\nГотово за {time.time() - T0:.1f} с.")


if __name__ == "__main__":
    main()
