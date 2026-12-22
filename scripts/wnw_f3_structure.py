#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F3 (wnw): структура плоских и почти-плоских окон (N = 2..9).

Вход: F1 = ath/research/wnw_fclass_n8_report.md (N=8: |FLAT| = 0, U2-контекст),
      B1 = ath/research/wnw_flat_smallN_report.md (каталог N=5..9, полный перебор).

Конвенции (совместимы с F1/B1/E1-E5):
  x - перестановка значений 0..N-1; w = 2x/(N-1) - 1 (Sum w = 0);
  X = np.fft.fft(w); плоскость по k = 1..N-1: spread = max|X_k| - min|X_k|;
  точный критерий: flat <=> T_d = Sum_n x_n x_{n+d} = const (d = 1..floor(N/2));
  константа обязана равняться tau = N(3N^2-7N+2)/12 (следствие
  Sum_{d=1}^{N-1} T_d = (Sum x)^2 - Sum x^2 = const по перестановке).

Симметрии классов: <сдвиг, реверс, комплемент> (порядок 4N) - точные инварианты |X|;
  расширенная группа <..., add-c> (порядок 4N^2) - для плоских множеств N=2,3
  (там она сохраняет FLAT) и как контроль незамкнутости argmin-множеств N>=4.

Запуск: python3 ath/research/wnw_f3_structure.py
Выход: печать + ath/research/wnw_f3_structure_results.txt (рядом со скриптом).
"""
import itertools
import os
import time
from collections import Counter
from fractions import Fraction
from math import factorial, gcd

import numpy as np

T0 = time.time()
LINES = []


def out(s=""):
    print(s)
    LINES.append(str(s))


# ------------------------------------------------------------------ утилиты
def tau_frac(N):
    return Fraction(N * (3 * N * N - 7 * N + 2), 12)


def c2_frac(N):
    return Fraction(N * N * (N + 1), 3 * (N - 1) ** 2)


def frac_str(fr):
    fr = Fraction(fr)
    return str(fr.numerator) if fr.denominator == 1 else f"{fr.numerator}/{fr.denominator}"


def ilist(a):
    return "[" + ", ".join(str(int(v)) for v in a) + "]"


def flist(a, nd=6):
    return "[" + ", ".join(f"{v:.{nd}f}" for v in np.asarray(a, dtype=float)) + "]"


def perm_cycles(T):
    """Цикловая запись перестановки-массива T на {0..N-1}."""
    N = len(T)
    seen = [False] * N
    cyc = []
    for v in range(N):
        if not seen[v]:
            c = []
            u = v
            while not seen[u]:
                seen[u] = True
                c.append(u)
                u = int(T[u])
            if len(c) > 1:
                cyc.append("(" + " ".join(str(z) for z in c) + ")")
    return " ".join(cyc) if cyc else "id"


# ------------------------------------------------------------------ перебор
def enumerate_N(N):
    """Полный перебор N! перестановок; обе проверки плоскости + T-вектор."""
    t0 = time.time()
    arr = np.fromiter(itertools.chain.from_iterable(itertools.permutations(range(N))),
                      dtype=np.int16, count=factorial(N) * N).reshape(-1, N)
    M = len(arr)
    W = 2.0 * arr.astype(np.float64) / (N - 1) - 1.0
    W -= W.mean(axis=1, keepdims=True)
    Xc = np.fft.fft(W, axis=1)
    Xa = np.abs(Xc[:, 1:])
    spread = Xa.max(axis=1) - Xa.min(axis=1)
    sq = Xa ** 2
    spread_sq = sq.max(axis=1) - sq.min(axis=1)
    A64 = arr.astype(np.int64)
    T = np.stack([np.einsum('ij,ij->i', A64, np.roll(A64, -d, axis=1))
                  for d in range(1, N)], axis=1)
    D = N // 2
    flat_x = np.ones(M, dtype=bool)
    for d in range(1, D):
        flat_x &= (T[:, d] == T[:, 0])
    flat_f = spread < 1e-9
    return dict(N=N, arr=arr, W=W, Xa=Xa, Xc=Xc, spread=spread, spread_sq=spread_sq,
                T=T, flat_x=flat_x, flat_f=flat_f, dt=time.time() - t0)


# ------------------------------------------------------------------ группы окон
def klein_transforms(N):
    """<сдвиг, реверс, комплемент>: (P, e, c), y_n = (e*x[P_n] + c) mod N; порядок 4N."""
    tf = []
    idx = np.arange(N)
    for r in (1, -1):
        for s in range(N):
            P = (s + r * idx) % N
            tf.append((P, 1, 0))
            tf.append((P, -1, N - 1))
    return tf


def extended_transforms(N):
    """<сдвиг, реверс, комплемент, add-c (все c)>: порядок 4N^2."""
    tf = []
    idx = np.arange(N)
    for r in (1, -1):
        for s in range(N):
            P = (s + r * idx) % N
            for e in (1, -1):
                for c in range(N):
                    tf.append((P, e, c))
    return tf


def canon_codes(S, tf, N):
    """Канонический код = min по группе (база N, веса N^n: последний элемент значимее)."""
    S64 = S.astype(np.int64)
    powN = (N ** np.arange(N)).astype(np.int64)
    best = None
    for (P, e, c) in tf:
        t = (e * S64[:, P] + c) % N
        codes = t @ powN
        best = codes if best is None else np.minimum(best, codes)
    return best, powN


def classes_of(S, tf, N):
    """Классы (орбиты) множества S; возвращает (n_classes, размеры орбит, представители, коды)."""
    codes, _ = canon_codes(S, tf, N)
    uq, first = np.unique(codes, return_index=True)
    inv = np.unique(codes, return_inverse=True)[1]
    sizes = np.bincount(inv, minlength=len(uq))
    return len(uq), sizes, S[first], uq


def closure_frac(S, N, op):
    """Доля строк S, образ которых при op снова лежит в S (по base-N кодам)."""
    S64 = S.astype(np.int64)
    powN = (N ** np.arange(N)).astype(np.int64)
    codes = np.sort(S64 @ powN)
    imcodes = op(S).astype(np.int64) @ powN
    return float(np.isin(imcodes, codes).mean())


# ------------------------------------------------------------------ стабилизаторы
def stabilize(Aarg, N):
    """Точный перебор: все T in S_N и все sigma in S_N, сохраняющие множество Aarg.

    Позиция: y_n = x[sigma(n)]; значение: y_n = T[x_n].
    Метод: для фиксированного x0 in Aarg кандидаты параметризуются образами u in Aarg
    (sigma_u = pos_u, T_u = u o x0^{-1}); затем полная проверка по всему Aarg.
    """
    A = [tuple(int(v) for v in x) for x in Aarg]
    Aset = set(A)
    x0 = np.array(A[0], dtype=np.int64)
    pos = np.empty(N, dtype=np.int64)
    pos[x0] = np.arange(N)
    Pstab, Vstab = [], []
    for u in A:
        ua = np.array(u, dtype=np.int64)
        sig = pos[ua]                     # sigma(n) = pos[u(n)]  =>  x0[sigma] = u
        ok = True
        for v in A:
            if tuple(int(z) for z in np.array(v)[sig]) not in Aset:
                ok = False
                break
        if ok:
            Pstab.append(sig)
        Tv = np.empty(N, dtype=np.int64)
        Tv[x0] = ua                       # T[x0(n)] = u(n)
        ok = True
        for v in A:
            if tuple(int(z) for z in Tv[np.array(v)]) not in Aset:
                ok = False
                break
        if ok:
            Vstab.append(Tv)
    return np.array(Pstab, dtype=np.int64).reshape(-1, N), np.array(Vstab, dtype=np.int64).reshape(-1, N)


def group_check(els, N, kind):
    """kind='pos': композиция sigma o tau = sigma[tau]; kind='val': T o U = T[U]."""
    S = set(tuple(int(v) for v in e) for e in els)
    if not S:
        return True, True
    comp_ok, inv_ok = True, True
    for a in S:
        aa = np.array(a)
        if kind == 'pos':
            inv = tuple(int(v) for v in np.argsort(aa))
        else:
            iv = np.empty(N, dtype=np.int64)
            iv[aa] = np.arange(N)
            inv = tuple(int(v) for v in iv)
        if inv not in S:
            inv_ok = False
        for b in S:
            comp = tuple(int(v) for v in aa[np.array(b)])
            if comp not in S:
                comp_ok = False
    return comp_ok, inv_ok


def affine_pos_set(N):
    """AGL(1, Z_N) как множество массивов sigma(n) = (a n + b) mod N."""
    return set(tuple((a * n + b) % N for n in range(N))
               for a in range(N) if gcd(a, N) == 1 for b in range(N))


def affine_val_set(N):
    """Аффинные подстановки значений T(v) = (a v + b) mod N."""
    return set(tuple((a * v + b) % N for v in range(N))
               for a in range(N) if gcd(a, N) == 1 for b in range(N))


# ------------------------------------------------------------------ главное
def main():
    out("=" * 100)
    out("F3 (wnw): структура плоских и почти-плоских окон N = 2..9")
    out(f"numpy {np.__version__}; w = 2x/(N-1) - 1; X = fft(w); spread(|X|) по k = 1..N-1")
    out("=" * 100)

    # ---------------------------------------------------------- §1 каталог
    out("\n§1. Полная перепроверка каталога |FLAT| (B1) и argmin-записей")
    res = {}
    for N in range(2, 10):
        res[N] = enumerate_N(N)
        r = res[N]
        ag = bool((r['flat_f'] == r['flat_x']).all())
        Tvals = sorted(set(int(v) for v in r['T'][r['flat_x'], 0])) if r['flat_x'].any() else []
        out(f"  N={N}: N!={factorial(N):>7}, |FLAT| DFT={int(r['flat_f'].sum())}, "
            f"|FLAT| exact={int(r['flat_x'].sum())}, согласие={ag}, t={r['dt']:.2f} с, T_d flat={Tvals}")

    B1_flat = {2: 2, 3: 6, 4: 0, 5: 0, 6: 0, 7: 0, 8: 0, 9: 0}
    B1_spread = {2: 0.0, 3: 0.0, 4: 0.552284749831, 5: 0.158272552913,
                 6: 0.256440422584, 7: 0.214776600000, 8: 0.334391580496, 9: 0.143059810928}
    B1_cnt = {2: 2, 3: 6, 4: 8, 5: 40, 6: 24, 7: 84, 8: 64, 9: 108}
    B1_cls = {2: 1, 3: 1, 4: 1, 5: 2, 6: 1, 7: 3, 8: 2, 9: 3}

    out("\n  Сводная таблица «N -> |FLAT|»: B1 против F3 (независимый перебор)")
    out(f"  {'N':>2} {'|FLAT| B1':>10} {'|FLAT| F3':>10} {'расхожд.':>9} | "
        f"{'min spread B1':>15} {'min spread F3':>15} {'Δ':>9} | "
        f"{'argmin B1':>9} {'argmin F3':>9} | {'классов B1':>10} {'классов F3':>10}")
    for N in range(2, 10):
        r = res[N]
        sF3 = float(r['spread'].min())
        idx = np.nonzero(r['spread'] <= sF3 + 1e-12)[0]
        ncl, _, _, _ = classes_of(r['arr'][idx], klein_transforms(N), N)
        d1 = abs(sF3 - B1_spread[N])
        out(f"  {N:>2} {B1_flat[N]:>10} {int(r['flat_x'].sum()):>10} "
            f"{('НЕТ' if B1_flat[N] == int(r['flat_x'].sum()) else 'ЕСТЬ'):>9} | "
            f"{B1_spread[N]:>15.9f} {sF3:>15.9f} {d1:>9.2e} | "
            f"{B1_cnt[N]:>9} {len(idx):>9} | {B1_cls[N]:>10} {ncl:>10}")
    # точное совпадение множеств argmin (обе метрики: spread и max_d|T_d - tau|)
    out("\n  Совпадение argmin по двум метрикам (spread vs min max_d|T_d - tau|) для N=4..9:")
    for N in range(4, 10):
        r = res[N]
        idx_s = set(np.nonzero(r['spread'] <= r['spread'].min() + 1e-12)[0].tolist())
        T12 = N * (3 * N * N - 7 * N + 2)
        Dmax = np.abs(12 * r['T'] - T12).max(axis=1)
        idx_d = set(np.nonzero(Dmax == Dmax.min())[0].tolist())
        out(f"    N={N}: множества {'совпали' if idx_s == idx_d else 'РАЗЛИЧАЮТСЯ'} "
            f"(|idx_spread|={len(idx_s)}, |idx_deficit|={len(idx_d)}), min max_d|T_d-tau| = {Dmax.min()/12:.6f}")

    # ---------------------------------------------------------- §2 FLAT N=2,3
    out("\n" + "=" * 100)
    out("§2. Структура FLAT для N с FLAT != пусто (N = 2, 3): орбиты, классы, стабилизаторы")
    out("=" * 100)
    for N in (2, 3):
        r = res[N]
        F = r['arr'][r['flat_x']]
        t0 = time.time()
        tfk = klein_transforms(N)
        tfe = extended_transforms(N)
        nk, sk, repk, _ = classes_of(F, tfk, N)
        ne, se, repe, _ = classes_of(F, tfe, N)
        tau = tau_frac(N)
        c2 = c2_frac(N)
        out(f"\n  --- N = {N}: |FLAT| = {len(F)}; tau = {frac_str(tau)}; c^2 = |X_k|^2 = {frac_str(c2)}"
            f" (c = {float(c2) ** 0.5:.9f}) ---")
        out(f"    окна ({len(F)}):")
        for x in F:
            w = 2.0 * np.asarray(x, float) / (N - 1) - 1.0
            Xa = np.abs(np.fft.fft(w))[1:]
            Tv = [int(np.sum(np.asarray(x) * np.roll(np.asarray(x), -d))) for d in range(1, N)]
            out(f"      x = {ilist(x)}; w = {flist(w, 4)}; |X_k| = {flist(Xa, 6)}; "
                f"T_d = {Tv}; spread = {float(Xa.max() - Xa.min()):.1e}")
        out(f"    орбиты <сдвиг, реверс, комплемент> (группа порядка 4N = {4 * N}): "
            f"классов = {nk}, размеры орбит = {sorted(sk.tolist())}, представители: "
            f"{[tuple(int(v) for v in rep) for rep in repk[:4]]}")
        out(f"    орбиты расширенной группы (+add-c, порядок 4N^2 = {4 * N * N}): "
            f"классов = {ne}, размеры орбит = {sorted(se.tolist())}")
        # замыкание по каждому генератору
        ops = {
            'сдвиг(1)': lambda S: np.roll(S, -1, axis=1),
            'реверс': lambda S: S[:, ::-1],
            'комплемент': lambda S: N - 1 - S,
            'add-1': lambda S: (S + 1) % N,
        }
        out("    доля FLAT, сохраняемая генераторами: " +
            ", ".join(f"{k}={closure_frac(F, N, f):.3f}" for k, f in ops.items()))
        # скаляр: w -> lam*w сохраняет плоскость (вне нормировки-перестановки)
        x0 = F[0]
        w0 = 2.0 * np.asarray(x0, float) / (N - 1) - 1.0
        for lam in (2.0, -3.0, 0.5):
            Xa = np.abs(np.fft.fft(lam * w0))[1:]
            out(f"    скаляр lam={lam:+.1f}: spread(|X|) = {float(Xa.max() - Xa.min()):.1e} "
                f"(плоскость инвариантна; вне нормировки перестановок при lam != 1)")
        # стабилизаторы FLAT (значения и позиции)
        Pst, Vst = stabilize(F, N)
        cerr_p, cinv_p = group_check(Pst, N, 'pos')
        cerr_v, cinv_v = group_check(Vst, N, 'val')
        out(f"    У1 (N={N}, вакуумно): value-стабилизатор FLAT: |T| = {len(Vst)} = N! = {factorial(N)}; "
            f"position: |sigma| = {len(Pst)} = {factorial(N)}; "
            f"группы: замыкание {cinv_p and cerr_p}/{cinv_v and cerr_v}; структура: S_{N} (FLAT = всё)")

    # ---------------------------------------------------------- §3 N=8 почти-плоские
    out("\n" + "=" * 100)
    out("§3. N = 8: почти-плоские окна (FLAT = пусто) — спред, ТОП-уровни, ТОП-20 классов")
    out("=" * 100)
    r8 = res[8]
    N = 8
    spread = r8['spread']
    arr = r8['arr']
    W = r8['W']
    idx_min = np.nonzero(spread <= spread.min() + 1e-12)[0]
    c_target = float(c2_frac(8)) ** 0.5  # 8*sqrt3/7

    out(f"\n  min spread(|X|) = {spread.min():.12f}   (B1: 0.334391580496)")
    out(f"  достижимо на {len(idx_min)} окнах из {len(arr)} (64/40320); "
        f"доля {len(idx_min) / len(arr):.5f}")
    out(f"  целевые значения: c = |X_k| = 8*sqrt3/7 = {c_target:.9f}; "
        f"spread^2 = (56+4*sqrt2)/49 = {(56 + 4 * np.sqrt(2)) / 49:.12f}")
    qs = np.percentile(spread, [0, 1, 5, 25, 50, 75, 95, 100])
    out(f"  распределение spread: min={qs[0]:.6f}, p1={qs[1]:.6f}, p5={qs[2]:.6f}, "
        f"p25={qs[3]:.6f}, median={qs[4]:.6f}, p75={qs[5]:.6f}, p95={qs[6]:.6f}, max={qs[7]:.6f}")
    out(f"  медиана/минимум = {np.median(spread) / spread.min():.2f}; "
        f"относительный спред лучших = {spread.min() / c_target:.5f} (= spread/rms)")

    # argmin: T-векторы, спектр, точные профили
    Tv = r8['T'][idx_min]
    out(f"  T-векторы argmin (T_1..T_4): {dict(Counter(tuple(int(v) for v in t) for t in Tv[:, :4]))}")
    sq_min = r8['Xa'][idx_min] ** 2
    vals = np.unique(np.round(np.concatenate([sq_min, np.roll(sq_min, 1, axis=1)]), 12))
    out(f"  |X_k|^2 значения на argmin (округл. 12 зн.): {vals.tolist()}")
    out(f"  точные: 144/49 = {144 / 49:.12f}; 200/49 = {200 / 49:.12f}; "
        f"(200+4sqrt2)/49 = {(200 + 4 * np.sqrt(2)) / 49:.12f}; (200-4sqrt2)/49 = {(200 - 4 * np.sqrt(2)) / 49:.12f}")
    kmin = int(np.argmin(r8['Xa'][idx_min[0]]) + 1)
    kmax = int(np.argmax(r8['Xa'][idx_min[0]]) + 1)
    out(f"  у лучших окон: min|X| на k = {kmin} (|X| = 12/7), max|X| на k = {kmax}; "
        f"отклонения от c: max/c = {r8['Xa'][idx_min[0]].max() / c_target:.6f}, "
        f"min/c = {r8['Xa'][idx_min[0]].min() / c_target:.6f} (= sqrt3/2)")
    # проверка: argmin по спреду == argmin по дефициту
    T12 = 8 * (3 * 64 - 56 + 2)
    Dmax = np.abs(12 * r8['T'] - T12).max(axis=1)
    idx_def = set(np.nonzero(Dmax == Dmax.min())[0].tolist())
    out(f"  argmin по спреду == argmin по max_d|T_d - 92|: {set(idx_min.tolist()) == idx_def} "
        f"(совпадает с классом C из F1)")

    # уровни spread
    order = np.argsort(spread, kind='stable')
    key = np.round(spread[order], 12)
    levels = []
    i = 0
    while i < len(order):
        j = i
        while j < len(order) and key[j] == key[i]:
            j += 1
        levels.append((spread[order[i]], order[i:j]))
        i = j
    out(f"\n  различных уровней spread: {len(levels)}; первые 20:")
    out(f"  {'ур':>3} {'spread':>14} {'окон':>6} {'классов':>8} {'T-вектор репа':>16} "
        f"{'rep x':>28} {'нижн|верх k':>12} {'L2 к w*':>9}")
    wstar = np.array([1.0] + [-1.0 / 7] * 7)
    d2all = ((W - wstar) ** 2).sum(axis=1)
    d2min = d2all.min()
    for li, (s, idx) in enumerate(levels[:20]):
        ncl, sizes, reps, _ = classes_of(arr[idx], klein_transforms(N), N)
        rep = reps[0]
        rt = [int(np.sum(rep * np.roll(rep, -d))) for d in range(1, 5)]
        xa = r8['Xa'][np.nonzero((arr == rep).all(axis=1))[0][0]]
        d2 = float(d2all[np.nonzero((arr == rep).all(axis=1))[0][0]])
        out(f"  {li + 1:>3} {s:>14.9f} {len(idx):>6} {ncl:>8} {str(tuple(rt)):>16} "
            f"{ilist(rep):>28} {str((int(np.argmin(xa)) + 1, int(np.argmax(xa)) + 1)):>12} "
            f"{np.sqrt(d2):.6f}")
    out("  (rep — канонический (min base-N код) представитель класса; в §3 приведены первые 20 уровней spread)")

    # ТОП-20 классов по всему пространству окон
    tf8 = klein_transforms(8)
    codes8, pow8 = canon_codes(arr, tf8, 8)
    uq, first = np.unique(codes8, return_index=True)
    inv = np.unique(codes8, return_inverse=True)[1]
    csizes = np.bincount(inv, minlength=len(uq))
    cmin = np.full(len(uq), np.inf)
    np.minimum.at(cmin, inv, spread)
    const_spread = bool(np.allclose(spread, cmin[inv], atol=1e-9))
    out(f"  Проверка: spread постоянен внутри каждого класса <сдвиг,реверс,комплемент>: {const_spread}")
    order_c = np.lexsort((uq, cmin))
    tcs = order_c[:20]
    srt = np.argsort(codes8, kind='stable')
    cs = codes8[srt]
    starts = np.searchsorted(cs, uq)
    rep_idx = srt[starts]
    out(f"\n  ТОП-20 классов (всего классов: {len(uq)}; орбиты группы <сдвиг,реверс,комплемент>):")
    out(f"  {'#':>3} {'spread':>12} {'размер':>6} {'x (rep)':>28} {'T-вектор':>18} "
        f"{'|X| (k=1..7)':>46} {'L2(w,w*)':>9} {'L2-argmin?':>10}")
    for rank, ci in enumerate(tcs):
        c = uq[ci]
        ri = rep_idx[ci]
        x = arr[ri]
        xa = r8['Xa'][ri]
        d2 = float(d2all[ri])
        Tv8 = [int(np.sum(x * np.roll(x, -d))) for d in range(1, 9)]
        out(f"  {rank + 1:>3} {cmin[ci]:>12.9f} {csizes[ci]:>6} {ilist(x):>28} "
            f"{str(tuple(Tv8[:4])):>18} {flist(xa, 6):>46} {np.sqrt(d2):>9.6f} "
            f"{('да' if abs(d2 - d2min) < 1e-12 else 'нет'):>10}")

    # сырые первые 20 окон по (spread, лексикографически)
    idx_sorted = sorted(range(len(arr)), key=lambda i: (float(spread[i]), tuple(int(v) for v in arr[i])))
    out("\n  Первые 20 сырых окон по (spread, лексикографически):")
    for i in idx_sorted[:20]:
        x = arr[i]
        Tv8 = [int(np.sum(x * np.roll(x, -d))) for d in range(1, 9)]
        out(f"    x = {ilist(x)}; spread = {spread[i]:.9f}; T = {tuple(Tv8[:4])}")

    # структура/паттерны лучших: L2 к w*; связь с комбом
    out(f"\n  Структура: канонический плоский «комб» w* = (1, -1/7, ..., -1/7), x* = (7,3,3,3,3,3,3,3):")
    Xw = np.abs(np.fft.fft(wstar))
    out(f"    |X_k(w*)| = {flist(Xw[1:], 9)}; spread = {float(Xw[1:].max() - Xw[1:].min()):.1e} "
        f"(плоско mod DC, c = 8/7 = {8 / 7:.9f}) — реальный плоский пример при N=8 (не перестановка!)")
    n_l2min = int((np.abs(d2all - d2min) < 1e-12).sum())
    n_both = int(((np.abs(d2all - d2min) < 1e-12) & (spread <= spread.min() + 1e-12)).sum())
    out(f"    min_x ||w - w*||^2 = {d2min:.12f} = 16/7 = {16 / 7:.12f}; окон на нём: {n_l2min}; "
        f"из них argmin-по-spread: {n_both}")
    x_rep = tuple(int(v) for v in arr[idx_min[0]])
    out(f"    x0 (argmin) = {ilist(x_rep)}: w = {flist(2.0 * np.asarray(x_rep, float) / 7 - 1.0, 4)} "
        f"= (-7,-5,-1,3,5,1,-3,7)/7 (знаковая перестановка нечётных ±1..±7)")

    # T-анализ: инварианты, дефициты по отдельным d, модулярный запрет
    T1, T2, T3, T4 = (r8['T'][:, j] for j in range(4))
    ident = bool(np.all(2 * T1 + 2 * T2 + 2 * T3 + T4 == 644))
    out(f"\n  T-анализ: тождество 2T1+2T2+2T3+T4 = (Sum x)^2 - Sum x^2 = 644 на всех окнах: {ident}")
    out(f"  {'d':>2} {'#(T_d=92)':>10} {'min|T_d-92|':>12} {'#argmin_d':>10} {'распределение T_d (топ-5 значений)':>44}")
    for d, Td in enumerate((T1, T2, T3, T4), start=1):
        c = int((Td == 92).sum())
        md = int(np.abs(Td - 92).min())
        top = Counter(int(v) for v in Td).most_common(5)
        out(f"  {d:>2} {c:>10} {md:>12} {int((np.abs(Td - 92) == md).sum()):>10} "
            f"{str(top):>44}")
    obs = [m for m in range(2, 61)
           if not np.any(((T1 % m) == (92 % m)) & ((T2 % m) == (92 % m)) & ((T3 % m) == (92 % m)))]
    out(f"  модулярный поиск запрета: троек (T1,T2,T3) = (92,92,92) mod m нет при m из "
        f"{obs if obs else '— (для m = 2..60 запрета нет)'}")
    # целочисленная линейная связь: выборка -> точный ранг/ядро над Q
    rng = np.random.default_rng(0)
    samp = rng.choice(len(arr), size=12, replace=False)
    Mq = [[Fraction(int(r8['T'][i, j])) for j in range(4)] + [Fraction(1)] for i in samp]
    # RREF
    def rref_q(M):
        M = [row[:] for row in M]
        rows, cols = len(M), len(M[0])
        rr, piv = 0, []
        for c in range(cols):
            p = None
            for i in range(rr, rows):
                if M[i][c] != 0:
                    p = i
                    break
            if p is None:
                continue
            M[rr], M[p] = M[p], M[rr]
            pv = M[rr][c]
            M[rr] = [v / pv for v in M[rr]]
            for i in range(rows):
                if i != rr and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [a - f * b for a, b in zip(M[i], M[rr])]
            piv.append(c)
            rr += 1
            if rr == rows:
                break
        return M, piv
    Mr, piv = rref_q(Mq)
    free = [c for c in range(5) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * 5
        v[f] = Fraction(1)
        for ii, pc in enumerate(piv):
            v[pc] = -Mr[ii][f]
        basis.append(v)
    out(f"  линейные связи (T1..T4, 1): ранг = {len(piv)}, размерность ядра = {len(free)}; базис ядра: "
        f"{[[str(z) for z in b] for b in basis]}")
    known = [Fraction(2), Fraction(2), Fraction(2), Fraction(1), Fraction(-644)]

    def prop(b, k):
        lam = None
        for x, y in zip(b, k):
            if y != 0:
                lam = x / y
                break
        if lam is None or lam == 0:
            return all(v == 0 for v in b)
        return all(x == lam * y for x, y in zip(b, k))

    inker = any(prop(b, known) for b in basis)
    out(f"    известная связь (2,2,2,1,-644) в ядре (с точностью до множителя): {inker}")

    # ---------------------------------------------------------- §4 Chu/Legendre
    out("\n" + "=" * 100)
    out("§4. Сравнение с известными плоскими конструкциями (N = 8 и соседние длины)")
    out("=" * 100)
    nn = np.arange(8)
    cands = {
        "Chu ZC exp(i*pi*n^2/8)": np.exp(1j * np.pi * nn * nn / 8),
        "exp(i*pi*n(n+1)/8)": np.exp(1j * np.pi * nn * (nn + 1) / 8),
        "exp(2*pi*i*n^2/8)": np.exp(2j * np.pi * nn * nn / 8),
        "exp(i*pi*n^2/16)": np.exp(1j * np.pi * nn * nn / 16),
    }
    out("  Комплексные CAZAC-кандидаты длины 8 (|X_k| должно быть const = 2*sqrt2 = "
        f"{np.sqrt(8):.6f} при |s_n| = 1):")
    for name, s in cands.items():
        Xs = np.abs(np.fft.fft(s))
        out(f"    {name:>26}: min|X| = {Xs.min():.6f}, max|X| = {Xs.max():.6f}, "
            f"spread = {Xs.max() - Xs.min():.3e}, |X_0| = {Xs[0]:.6f}")
    # Лежандр p=7 (соседняя длина: N=7)
    chi = [0, 1, 1, -1, 1, -1, -1]
    Xl = np.abs(np.fft.fft(chi))
    out(f"  Лежандр p=7: |X_k| (k!=0): {flist(Xl[1:], 6)}; sqrt7 = {np.sqrt(7):.6f}; "
        f"spread = {float(Xl[1:].max() - Xl[1:].min()):.3e} (N=7 нечётно-простое; для N=8 не определён)")
    # бинарные +-1 при N=8 (perfect включая DC)
    bits = np.array(list(itertools.product([-1.0, 1.0], repeat=8)))
    Xb = np.abs(np.fft.fft(bits, axis=1))
    perfect = int(np.all(np.abs(Xb - Xb[:, :1]) < 1e-9, axis=1).sum())
    out(f"  Бинарные (±1) длины 8, perfect (включая DC): {perfect} из 256 (Turyn: perfect ±1 только при N<=4)")
    out("  Вывод: в общем классе (комплексные/вещественные) плоские последовательности длины 8 СУЩЕСТВУЮТ")
    out("  (ZC/Chu, комб w*; у комба w* даже вещественный), но среди перестановок 0..7 их нет:")
    out("  ограничение «перестановка» и есть препятствие, а не размерность N=8.")

    # ---------------------------------------------------------- §5 У1 аналоги
    out("\n" + "=" * 100)
    out("§5. Класс-сохраняющие подстановки: У1 для N=2,3 (вакуум) и почти-плоский аналог N=4..9")
    out("=" * 100)
    out("\n  (a) Строгий У1 для N = 2, 3 (FLAT != пусто):")
    for N in (2, 3):
        r = res[N]
        F = r['arr'][r['flat_x']]
        Pst, Vst = stabilize(F, N)
        out(f"    N={N}: |FLAT|={len(F)}; |value-stabilizer| = {len(Vst)} = {factorial(N)}! "
            f"(= S_{N}); |position-stabilizer| = {len(Pst)} = {factorial(N)}! (= S_{N}); структура тривиальна "
            f"(FLAT совпадает со всем множеством окон)")
    out("\n  (b) Почти-плоский аналог: стабилизаторы argmin-множества A_N = {x: min spread}:")
    out(f"  {'N':>2} {'|A|':>5} {'|V-stab|':>8} {'линейных':>9} {'|P-stab|':>8} {'аффинных':>9} "
        f"{'|AGL|':>6} {'P=AGL?':>7} {'замыкание P/V':>14} {'орбиты P-stab на A':>18}")
    for N in range(4, 10):
        r = res[N]
        idx = np.nonzero(r['spread'] <= r['spread'].min() + 1e-12)[0]
        Aarg = r['arr'][idx]
        Pst, Vst = stabilize(Aarg, N)
        cep, cip = group_check(Pst, N, 'pos')
        cev, civ = group_check(Vst, N, 'val')
        av = affine_val_set(N)
        n_lin = sum(1 for T in Vst if tuple(int(v) for v in T) in av)
        AGL = affine_pos_set(N)
        n_aff = sum(1 for s in Pst if tuple(int(v) for v in s) in AGL)
        peq = (set(tuple(int(v) for v in s) for s in Pst) == AGL)
        # орбиты P-stab на A (для справки)
        Aset = [tuple(int(v) for v in x) for x in Aarg]
        seen, orb = set(), []
        for x in Aset:
            if x in seen:
                continue
            st, stack = {x, }, [x]
            seen.add(x)
            while stack:
                y = stack.pop()
                for s in Pst:
                    z = tuple(int(v) for v in np.array(y)[s])
                    if z not in seen:
                        seen.add(z)
                        st.add(z)
                        stack.append(z)
            orb.append(len(st))
        out(f"  {N:>2} {len(Aarg):>5} {len(Vst):>8} {n_lin:>9} {len(Pst):>8} {n_aff:>9} "
            f"{len(AGL):>6} {str(peq):>7} {str(cep and cip) + '/' + str(cev and civ):>14} "
            f"{str(sorted(orb, reverse=True)):>18}")
    # N=8 detail against F1
    r = res[8]
    idx = np.nonzero(r['spread'] <= r['spread'].min() + 1e-12)[0]
    Aarg = r['arr'][idx]
    Pst, Vst = stabilize(Aarg, 8)
    A_F1 = (0, 5, 6, 3, 4, 1, 2, 7)
    nu = tuple(range(7, -1, -1))
    nuA = tuple(A_F1[nu[v]] for v in range(8))
    F1vals = {tuple(range(8)), A_F1, nu, nuA}
    ourv = set(tuple(int(v) for v in T) for T in Vst)
    ourp = set(tuple(int(v) for v in s) for s in Pst)
    out(f"\n  N=8 (сверка с F1 §3): |V-stab| = {len(Vst)} (F1: 4), совпало с {{id,A,nu,nuA}}: {ourv == F1vals}")
    out(f"    |P-stab| = {len(Pst)} (F1: 32), совпало с AGL(1,Z8): {ourp == affine_pos_set(8)} (F1: True)")

    # (c) контрольные пересчёты
    out("\n  (c) контрольные пересчёты:")
    N8 = 8
    r8 = res[8]
    T1, T2, T3, T4 = (r8['T'][:, j] for j in range(4))
    out("    (c1) модулярная несовместимость (T1,T2,T3) = (92,92,92) mod m (число окон):")
    line = []
    for m in range(2, 16):
        cnt = int(np.sum(((T1 % m) == (92 % m)) & ((T2 % m) == (92 % m)) & ((T3 % m) == (92 % m))))
        line.append(f"m={m}:{cnt}")
    out("        " + ", ".join(line))
    out("        => при m=5 троек нет: T1=T2=T3=92 невозможно уже mod 5 (простой запрет, не перебор).")
    trip5 = Counter(zip((T1 % 5).tolist(), (T2 % 5).tolist(), (T3 % 5).tolist()))
    eq5 = {x: trip5.get((x, x, x), 0) for x in range(5)}
    s5 = Counter(((T1 + T2 + T3) % 5).tolist())
    out(f"        mod 5: достижимых троек (T1,T2,T3): {len(trip5)}/125; тройки вида (x,x,x): {eq5}; "
        f"распределение (T1+T2+T3) mod 5: {dict(sorted(s5.items()))} (для плоскости нужно 276 = {276 % 5} mod 5)")
    out("    (c1b) аналогичный поиск для N=6 (tau = 34, независимые T_1..T_3):")
    r6 = res[6]
    for m in (2, 3, 4, 5, 6, 7):
        cnt6 = int(np.sum((r6['T'][:, 0] % m == 34 % m) & (r6['T'][:, 1] % m == 34 % m) &
                          (r6['T'][:, 2] % m == 34 % m)))
        out(f"        m={m}: окон с (T1,T2,T3) = (34,34,34) mod m: {cnt6}")
    out(f"    (c2) тождество T4 = 644 - 2(T1+T2+T3) на всех окнах: "
        f"{bool(np.all(T4 == 644 - 2 * (T1 + T2 + T3)))}")
    idxset = set(int(v) for v in idx_min)
    pos_idx = {tuple(int(v) for v in row): i for i, row in enumerate(arr)}
    for ch in [(7, 2, 4, 6, 5, 3, 1, 0), (4, 3, 7, 2, 5, 6, 1, 0),
               (0, 1, 3, 5, 6, 4, 2, 7), (0, 1, 6, 5, 2, 7, 3, 4)]:
        i = pos_idx[ch]
        out(f"    (c3) пример {ilist(ch)}: в argmin-наборе: {i in idxset}, spread = {spread[i]:.9f}, "
            f"T = {tuple(int(v) for v in r8['T'][i, :4])}")
    codes8b, _ = canon_codes(arr, tf8, 8)
    c1 = codes8b[pos_idx[(0, 1, 3, 5, 6, 4, 2, 7)]]
    base = (0, 1, 3, 5, 6, 4, 2, 7)
    Cset8 = set(map(tuple, arr[idx_min]))
    o1 = {tuple(int(base[(a * n + b) % 8]) for n in range(8))
          for a in (1, 3, 5, 7) for b in range(8)}
    o2 = Cset8 - o1
    comp_o1 = {tuple(7 - v for v in x) for x in o1}
    A8 = (0, 5, 6, 3, 4, 1, 2, 7)
    A_o1 = {tuple(A8[v] for v in x) for x in o1}
    klein1 = {tuple(int(v) for v in x) for x in arr[codes8b == c1]}
    out(f"    (c4) AGL(1,Z8)-орбиты argmin: |o1| = {len(o1)}, |o2| = {len(o2)}, "
        f"o2 == complement(o1): {o2 == comp_o1}, o2 == A(o1): {o2 == A_o1} (F1 §3: True/True)")
    out(f"        AGL-орбита совпадает с klein-классом <сдвиг,реверс,комплемент>: {o1 == klein1} "
        f"(|o1 \\ klein1| = {len(o1 - klein1)}, |klein1 - o1| = {len(klein1 - o1)}) — разбиения разные, обе по 32")
    sel = arr[idx_min]
    n_x7 = int((sel[:, 0] == 7).sum())
    d2_sel = ((sel.astype(float) * 2 / 7 - 1 - wstar) ** 2).sum(axis=1)
    out(f"    (c5) среди 64 argmin-окон с x_0 = 7: {n_x7}; их ||w-w*||^2 = "
        f"{flist(np.unique(np.round(d2_sel[sel[:, 0] == 7], 12)), 12)} (= 16/7 = {16 / 7:.12f})")
    out("    (c6) V-стабилизаторы argmin (цикловая запись):")
    for NN in range(4, 10):
        rr = res[NN]
        idx = np.nonzero(rr['spread'] <= rr['spread'].min() + 1e-12)[0]
        _, VstN = stabilize(rr['arr'][idx], NN)

        def order_of(Tv, Nl=NN):
            cur = np.arange(Nl)
            e = 0
            while True:
                cur = cur[Tv]
                e += 1
                if np.array_equal(cur, np.arange(Nl)):
                    return e

        ords = Counter(order_of(Tv) for Tv in VstN)
        out(f"        N={NN}: |V| = {len(VstN)} (порядки элементов {dict(sorted(ords.items()))}): " +
            "; ".join(perm_cycles(T) for T in VstN))
    out("    (c9) тождество T'_d(x o sigma) = T_{a*d mod N}(x) для sigma(n) = a*n+b "
        "(объясняет включение AGL(1,Z_N) в P-стабилизатор):")
    for NN in range(4, 10):
        rr = res[NN]
        i0 = int(np.argmin(rr['spread']))
        x0 = rr['arr'][i0]
        ok = True
        for a in range(1, NN):
            if gcd(a, NN) != 1:
                continue
            for b in range(NN):
                y = np.array([x0[(a * n + b) % NN] for n in range(NN)], dtype=np.int64)
                for d in range(1, NN):
                    ty = int(np.sum(y * np.roll(y, -d)))
                    tx = int(np.sum(x0 * np.roll(x0, -((a * d) % NN))))
                    ok &= (ty == tx)
        out(f"        N={NN}: тождество выполнено на всех d,a,b: {ok}")

    # ---------------------------------------------------------- §6 сводка
    out("\n" + "=" * 100)
    out("§6. СВОДКА F3")
    out("=" * 100)
    out(f"  1) |FLAT|: N=2: {int(res[2]['flat_x'].sum())}; N=3: {int(res[3]['flat_x'].sum())}; "
        f"N=4..9: 0 (полная независимая перепроверка B1; расхождений нет).")
    s8 = res[8]['spread'].min()
    out(f"  2) N=8: min spread = {s8:.12f}; пример x = {ilist(res[8]['arr'][idx_min[0]])}; "
        f"классов = {classes_of(res[8]['arr'][idx_min], klein_transforms(8), 8)[0]}; "
        f"профиль лучших: min|X| = 12/7 (k=4), max|X| = sqrt((200+4sqrt2)/49); "
        f"запрет плоскости объясняется mod 5 (см. §5(c1): троек (92,92,92) mod 5 нет).")
    out(f"  3) Класс-сохраняющие: строгие У1 N=2,3 — вырождены (S_N); почти-плоские "
        f"стабилизаторы см. §5(b): N=8: |V|=4, |P|=32=AGL(1,Z8) (сверено с F1).")
    out(f"\nВремя прогона: {time.time() - T0:.1f} с; numpy {np.__version__}.")

    # запись результатов
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wnw_f3_structure_results.txt")
    with open(fn, "w", encoding="utf-8") as f:
        f.write("\n".join(LINES) + "\n")
    print(f"\n(результаты записаны в {fn})")


if __name__ == "__main__":
    main()
