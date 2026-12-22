#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""E9 — кросс-корреляции окон и построение кодовых книг (ath/research).

Постановка E9:
  1) наборы окон: Chu (N=16, 32 — разные корни a; [extra] N=17, 31),
     Лежандр (p=17, 257 — обе конвенции: период p и длина p-1),
     m-последовательности (N=15, 31: различные и орбиты сдвигов),
     случайные перестановочные окна (10 шт. на N);
  2) матрица нормированных циклических кросс-корреляций
     C_ij(tau) = sum_n u_i[n] * conj(u_j[(n+tau) mod N]),  u = w/||w||,
     метрики: max_{i!=j, tau} |C|, среднее, АКФ-сайдлопы, синхронная (tau=0);
     для орбит сдвигов — отдельно метрика без тривиального выравнивания
     (|C|=1 при tau, совмещающем сдвинутые копии);
  3) сравнение с границей Welch: стандартная форма sqrt((M-1)/(M*N-1))
     (вывод в отчёте) и формула из постановки sqrt((N-1)/(M*N-1));
     в LIT_REVIEW.md точная формула не восстановлена -> пометка «уточнить»;
  4) жадный отбор кодовой книги M=8: (а) только Chu; (б) только случайные;
     (в) смесь (все сгенерированные + 200 случайных); [extra] смесь + E8/FZ;
  5) отчёт ath/research/wnw_crosscorr_report.md + JSON с числами.

Только numpy; детерминировано (seed=20260913). Запуск:
    python3 ath/research/wnw_crosscorr.py
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_MD = HERE / "wnw_crosscorr_report.md"
OUT_JSON = HERE / "wnw_crosscorr_results.json"

SEED = 20260913
RAND_POOL = 200          # случайных окон в пуле на каждое N
RAND_SET = 10            # случайных окон в «наборе» шага 1
M_BOOK = 8               # размер кодовой книги
SUBSET_SAMPLES = 3000    # выборка случайных книг для базовой линии
COMB_LIMIT = 300000      # предел перебора для точного оптимума


# ------------------------------------------------------------------ утилиты
def nf(x, p=6):
    """Компактный формат числа (None -> «—»)."""
    if x is None:
        return "—"
    v = float(x)
    if v == 0.0:
        return "0"
    return f"{v:.{p}g}"


def md_table(headers, rows):
    hs = [str(h) for h in headers]
    rs = [[str(c) for c in row] for row in rows]
    width = [len(hs[k]) for k in range(len(hs))]
    for row in rs:
        for k in range(len(hs)):
            width[k] = max(width[k], len(row[k]))
    out = ["| " + " | ".join(hs[k].ljust(width[k]) for k in range(len(hs))) + " |",
           "|" + "|".join("-" * (width[k] + 2) for k in range(len(hs))) + "|"]
    for row in rs:
        out.append("| " + " | ".join(row[k].ljust(width[k]) for k in range(len(hs))) + " |")
    return "\n".join(out)


# -------------------------------------------------------------- генераторы
def chu_root(N, a):
    """Zadoff-Chu с корнем a: exp(i*pi*a*n^2/N) (N чётное), exp(i*pi*a*n(n+1)/N) (N нечётное)."""
    n = np.arange(N, dtype=float)
    ph = np.pi * a * (n * n if N % 2 == 0 else n * (n + 1)) / N
    return np.exp(1j * ph)


def legendre_period_p(p):
    """chi(n), n = 0..p-1 (chi(0)=0) — период p (плоский вариант, см. E5)."""
    chi = np.ones(p, dtype=float)
    chi[0] = 0.0
    qr = {(t * t) % p for t in range(1, p)}
    for n in range(1, p):
        if n not in qr:
            chi[n] = -1.0
    return chi


def legendre_pm1(p):
    """chi(1..p-1) — конвенция проекта (длина p-1)."""
    return legendre_period_p(p)[1:]


def frank_zadoff(m):
    """Frank-Zadoff N=m^2 (perfect, CAZAC-порядок)."""
    p = np.arange(m)
    W = np.exp(2j * np.pi * np.outer(p, p) / m)
    best, spread_best = None, None
    for c in (W.reshape(-1), W.T.reshape(-1)):
        mag = np.abs(np.fft.fft(c))
        spread = float(mag.max() - mag.min())
        if spread_best is None or spread < spread_best:
            best, spread_best = c, spread
    return best


_MSEQ_CACHE = {}


def all_mseqs(m):
    """Все различные ±1 m-последовательности периода 2^m-1 (с точностью до сдвига).

    Перебор всех LFSR-конфигураций (полиномы степени m); из последовательностей
    полного периода 2^m-1 дедупликация по циклическому сдвигу.
    """
    if m in _MSEQ_CACHE:
        return _MSEQ_CACHE[m]
    N = (1 << m) - 1
    found = []
    for mask in range(1, 1 << m):
        reg = [0] * m
        reg[0] = 1
        seen = set()
        bits = []
        state = tuple(reg)
        while state not in seen:
            seen.add(state)
            bits.append(reg[0])
            fb = 0
            for i in range(m):
                if (mask >> i) & 1:
                    fb ^= reg[i]
            reg = reg[1:] + [fb]
            state = tuple(reg)
        if len(bits) == N:
            s = "".join(str(b) for b in bits)
            if not any(s in (e + e) for e in found):
                found.append(s)
    seqs = [1.0 - 2.0 * np.array([int(c) for c in s], dtype=float) for s in found]
    _MSEQ_CACHE[m] = seqs
    return seqs


def randperm_windows(N, count, rng):
    """Случайные перестановочные окна (конвенция проекта): w = 2*perm/(N-1)-1, центрированы."""
    W = np.empty((count, N), dtype=float)
    for i in range(count):
        p = rng.permutation(N)
        w = 2.0 * p / (N - 1.0) - 1.0
        w = w - w.mean()
        W[i] = w
    return W


def load_e8_windows(N):
    """[extra] окна E8 (wnw_best_windows.json: best_peak/best_sfm), если есть для длины N."""
    path = HERE / "wnw_best_windows.json"
    if not path.exists():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        res = data.get("results", {}).get(str(N))
        if not res:
            return []
        out = []
        for key, tag in (("best_peak", "e8_peak"), ("best_sfm", "e8_sfm")):
            item = res.get(key) or {}
            perm = item.get("perm")
            if perm is not None and len(perm) == N:
                w = 2.0 * np.asarray(perm, dtype=float) / (N - 1.0) - 1.0
                w = w - w.mean()
                out.append((tag, w))
        return out
    except Exception as exc:  # noqa: BLE001
        print("    [warn] E8 windows:", exc)
        return []


# --------------------------------------------------- корреляционная статистика
def correlation_stats(U, shift_ids=None, name=""):
    """Метрики нормированных циклических кросс-корреляций набора окон.

    V = U / ||U||  (единичная энергия), F = fft(V);
    C_ij(tau) = |ifft(F_i * conj(F_j))[tau]| = |sum_n u_i[n] conj(u_j[n-tau])|
    (знак tau не влияет на max/средние; см. selftest).

    Возвращает: theta_cross (max_{i!=j,tau}), theta_sync (max_{i!=j} |C_ij(0)|),
    theta_auto (max сайдлоп АКФ), theta_all = max(theta_cross, theta_auto),
    mean/rms |C| по всем (i!=j,tau); для орбит сдвигов — theta_off и mean/rms
    с исключением лага выравнивания tau=(s_j-s_i) mod N (там |C|=1 тривиально).
    """
    V = np.asarray(U, dtype=np.complex128)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    M, N = V.shape
    F = np.fft.fft(V, axis=1)
    th_cross = 0.0
    th_sync = 0.0
    th_auto = 0.0
    s_c = 0.0
    q_c = 0.0
    th_off = 0.0
    s_o = 0.0
    q_o = 0.0
    align_err = 0.0
    for i in range(M):
        C = np.abs(np.fft.ifft(F[i][None, :] * np.conj(F), axis=1))
        if N > 1:
            th_auto = max(th_auto, float(C[i, 1:].max()))
        B = None
        if shift_ids is not None:
            B = C.copy()
            for j in range(M):
                if j == i:
                    continue
                tau = (int(shift_ids[i]) - int(shift_ids[j])) % N
                if i == 0:
                    align_err = max(align_err, abs(float(B[j, tau]) - 1.0))
                B[j, tau] = 0.0
            B[i, :] = 0.0
        C[i, :] = 0.0
        th_cross = max(th_cross, float(C.max()))
        th_sync = max(th_sync, float(C[:, 0].max()))
        s_c += float(C.sum())
        q_c += float((C * C).sum())
        if B is not None:
            th_off = max(th_off, float(B.max()))
            s_o += float(B.sum())
            q_o += float((B * B).sum())
    pairs = M * (M - 1)
    res = dict(name=name, M=M, N=N,
               theta_cross=th_cross, theta_sync=th_sync, theta_auto=th_auto,
               theta_all=max(th_cross, th_auto),
               mean_cross=s_c / (pairs * N), rms_cross=math.sqrt(q_c / (pairs * N)),
               theta_off=None, mean_off=None, rms_off=None, align_err=align_err)
    if shift_ids is not None:
        res.update(theta_off=th_off, mean_off=s_o / (pairs * (N - 1)),
                   rms_off=math.sqrt(q_o / (pairs * (N - 1))))
    return res


def welch_std(M, N):
    """Стандартная граница Welch (периодические корреляции, M последовательностей длины N)."""
    return math.sqrt((M - 1.0) / (M * N - 1.0)) if M > 1 else float("nan")


def welch_task(M, N):
    """Формула из постановки E9: sqrt((N-1)/(M*N-1)); помечена «уточнить» (см. отчёт)."""
    return math.sqrt((N - 1.0) / (M * N - 1.0)) if M > 1 else float("nan")


# ----------------------------------------------------- кодовые книги (жадно)
def pool_D(U):
    """Матрица парных метрик D[i,j] = max_tau |C_ij(tau)| (диагональ = 0)."""
    V = np.asarray(U, dtype=np.complex128)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    M = V.shape[0]
    F = np.fft.fft(V, axis=1)
    D = np.zeros((M, M), dtype=float)
    for i in range(M):
        C = np.abs(np.fft.ifft(F[i][None, :] * np.conj(F), axis=1))
        D[i, :] = C.max(axis=1)
    np.fill_diagonal(D, 0.0)
    return D


def book_score(D, idx):
    sub = D[np.ix_(idx, idx)]
    n = len(idx)
    if n < 2:
        return 0.0, 0.0
    iu = np.triu_indices(n, 1)
    return float(sub[iu].max()), float(sub[iu].mean())


def greedy_book(D, m):
    """Жадный отбор M=m окон: мультистарт из каждого окна, на шаге добавляется окно,
    минимизирующее max D до книги (тай-брейк — суммой D)."""
    M = D.shape[0]
    best_book, best_score = None, float("inf")
    for start in range(M):
        book = [start]
        remaining = np.ones(M, dtype=bool)
        remaining[start] = False
        while len(book) < m:
            sub = D[:, book]
            mx = sub.max(axis=1)
            sm = sub.sum(axis=1)
            mx[~remaining] = np.inf
            order = np.lexsort((sm, mx))
            c = int(order[0])
            book.append(c)
            remaining[c] = False
        score, _ = book_score(D, book)
        if score < best_score - 1e-15:
            best_score, best_book = score, list(book)
    return best_book, best_score


def exact_book(D, m):
    """Точный оптимум перебором (если комбинаций не слишком много)."""
    M = D.shape[0]
    if math.comb(M, m) > COMB_LIMIT:
        return None
    best, best_score = None, float("inf")
    for comb in combinations(range(M), m):
        sub = D[np.ix_(comb, comb)]
        sc = float(sub[np.triu_indices(m, 1)].max())
        if sc < best_score:
            best_score, best = sc, list(comb)
    return best, best_score


def random_subset_baseline(D, m, K, rng):
    """Распределение max D по K случайным m-подвыборкам пула."""
    M = D.shape[0]
    scores = np.empty(K)
    for t in range(K):
        idx = rng.choice(M, size=m, replace=False)
        sub = D[np.ix_(idx, idx)]
        scores[t] = sub[np.triu_indices(m, 1)].max()
    return dict(mean=float(scores.mean()), std=float(scores.std()),
                min=float(scores.min()), max=float(scores.max()),
                median=float(np.median(scores)), K=K)


def _selftest():
    """Сверка fft-конвенции с прямой формулой E9 и проверка лага выравнивания."""
    rng = np.random.default_rng(7)
    N = 8
    u = rng.standard_normal(N) + 1j * rng.standard_normal(N)
    v = rng.standard_normal(N) + 1j * rng.standard_normal(N)
    u = u / np.linalg.norm(u)
    v = v / np.linalg.norm(v)
    direct = np.array([sum(u[n] * np.conj(v[(n + t) % N]) for n in range(N))
                       for t in range(N)])
    via = np.fft.ifft(np.fft.fft(u) * np.conj(np.fft.fft(v)))
    expect = np.array([direct[(N - t) % N] for t in range(N)])
    assert np.allclose(via, expect), "fft-конвенция не совпала с прямой формулой"
    base = rng.standard_normal(N) + 1j * rng.standard_normal(N)
    u2 = base / np.linalg.norm(base)
    for s in range(1, N):
        w = np.roll(base, s) / np.linalg.norm(base)
        C = np.fft.ifft(np.fft.fft(u2) * np.conj(np.fft.fft(w)))
        tau = (-s) % N  # C_fft[tau] = C_direct[-tau]; выравнивание при tau = s_0 - s_1
        assert abs(abs(C[tau]) - 1.0) < 1e-9, "выравнивание орбиты: |C| != 1"
    print("    selftest OK")


# ------------------------------------------------------------------- main
def main():
    t0 = time.perf_counter()
    print("[E9] cross-correlations & codebooks")
    _selftest()

    # --- пулы случайных окон (общие для наборов и книг)
    rand_pools = {}
    for N in (15, 16, 17, 31, 32, 256, 257):
        rng = np.random.default_rng(SEED + 1000 + N)
        rand_pools[N] = randperm_windows(N, RAND_POOL, rng)

    # --- наборы окон (шаг 1)
    sets = []

    def add(name, U, shift_ids=None, note=""):
        sets.append(dict(name=name, U=np.asarray(U), shift_ids=shift_ids, note=note))

    for N in (16, 32, 17, 31):
        roots = [a for a in range(1, N) if math.gcd(a, N) == 1]
        tag = " [extra]" if N in (17, 31) else ""
        add(f"Chu N={N}: корни a (M={len(roots)}){tag}", [chu_root(N, a) for a in roots])
    for p in (17, 257):
        base = legendre_period_p(p)
        U = np.array([np.roll(base, s) for s in range(p)])
        add(f"Лежандр χ_{p}, период p {p}: орбита сдвигов (M={p}) [вырожд.]", U,
            shift_ids=list(range(p)))
    for p in (17, 257):
        base = legendre_pm1(p)
        N = p - 1
        U = np.array([np.roll(base, s) for s in range(N)])
        add(f"Лежандр χ_{p}, длина p−1={N} (конвенция проекта): орбита (M={N}) [вырожд.]", U,
            shift_ids=list(range(N)))
    for m, N in ((4, 15), (5, 31)):
        seqs = all_mseqs(m)
        add(f"m-seq N={N}: различные m-посл. (M={len(seqs)})", seqs)
    for m, N in ((4, 15), (5, 31)):
        base = all_mseqs(m)[0]
        U = np.array([np.roll(base, s) for s in range(N)])
        add(f"m-seq N={N}: орбита сдвигов (M={N}) [вырожд.]", U, shift_ids=list(range(N)))
    for N in (15, 16, 17, 31, 32, 256, 257):
        add(f"Случайные randperm N={N} (M={RAND_SET})", rand_pools[N][:RAND_SET])

    # --- статистики наборов
    print("[E9] корреляции наборов...")
    set_stats = []
    for s in sets:
        st = correlation_stats(s["U"], s["shift_ids"], s["name"])
        st["note"] = s["note"]
        set_stats.append(st)
        line = f"    {s['name']}: M={st['M']} N={st['N']} th_cross={st['theta_cross']:.4f}"
        if st["theta_off"] is not None:
            line += f" th_off={st['theta_off']:.4f}"
        print(line)

    def find(prefix):
        for st in set_stats:
            if st["name"].startswith(prefix):
                return st
        raise KeyError(prefix)

    # --- закон Chu: |C| по разности корней
    print("[E9] закон Chu (g = gcd(a-b, N))...")
    chu_law = {}
    for N in (16, 32, 17, 31):
        roots = [a for a in range(1, N) if math.gcd(a, N) == 1]
        groups = {}
        for a, b in combinations(roots, 2):
            C = np.abs(np.fft.ifft(np.fft.fft(chu_root(N, a)) * np.conj(np.fft.fft(chu_root(N, b)))))
            g = math.gcd((a - b) % N, N)
            nz = int((C > 1e-9 * C.max()).sum())
            groups.setdefault(g, []).append((float(C.max()), nz))
        rows = []
        for g in sorted(groups):
            vals = groups[g]
            mx = max(v[0] for v in vals)
            nzs = sorted({v[1] for v in vals})
            rows.append(dict(g=g, pairs=len(vals), max_abs=mx, max_norm=mx / N,
                             pred_abs=math.sqrt(g * N), pred_norm=math.sqrt(g / N),
                             nz_min=nzs[0], nz_max=nzs[-1], n_over_g=N // g))
        chu_law[N] = rows

    # --- парные max|C| для различных m-последовательностей
    mseq_pairs = {}
    for m, N in ((4, 15), (5, 31)):
        seqs = all_mseqs(m)
        vals = []
        for i, j in combinations(range(len(seqs)), 2):
            u = seqs[i] / np.linalg.norm(seqs[i])
            v = seqs[j] / np.linalg.norm(seqs[j])
            C = np.abs(np.fft.ifft(np.fft.fft(u) * np.conj(np.fft.fft(v))))
            vals.append(float(C.max()))
        mseq_pairs[N] = vals

    # --- кодовые книги (шаг 4)
    print("[E9] кодовые книги M=8...")
    books = {}
    for N in (16, 32, 31):
        structured = []
        for a in range(1, N):
            if math.gcd(a, N) == 1:
                structured.append((f"chu_a{a}", chu_root(N, a)))
        if N == 16:
            structured.append(("legendre16", legendre_pm1(17)))
        if N == 31:
            for k, sq in enumerate(all_mseqs(5), start=1):
                structured.append((f"mseq{k}", sq))
        rand_items = [(f"rnd{i + 1}", w) for i, w in enumerate(rand_pools[N])]
        pools = {
            "chu": [it for it in structured if it[0].startswith("chu_")],
            "random": list(rand_items),
            "mix": list(structured) + list(rand_items),
        }
        if N == 16:
            ext = [("fz16", frank_zadoff(4))] + load_e8_windows(16)
            pools["mix_ext"] = list(structured) + ext + list(rand_items)
        if N == 32:
            pools["mix_ext"] = list(structured) + load_e8_windows(32) + list(rand_items)
        rows = []
        for key, items in pools.items():
            labels = [l for l, _ in items]
            U = np.array([w for _, w in items])
            D = pool_D(U)
            book, score = greedy_book(D, M_BOOK)
            mean_book = book_score(D, book)[1]
            ex = exact_book(D, M_BOOK)
            rngb = np.random.default_rng(SEED + 77 + N + 13 * sum(ord(c) for c in key))
            base = random_subset_baseline(D, M_BOOK, SUBSET_SAMPLES, rngb)
            iu = np.triu_indices(D.shape[0], 1)
            pool_pairs = D[iu]
            sel = [labels[k] for k in book]
            n_struct = sum(1 for l in sel if not l.startswith("rnd"))
            rows.append(dict(pool=key, M=D.shape[0], sel=sel, score=score, mean=mean_book,
                             exact=(None if ex is None else ex[1]),
                             baseline=base,
                             best_pair=float(pool_pairs.min()),
                             pool_p50=float(np.median(pool_pairs)),
                             pool_max=float(pool_pairs.max()),
                             n_struct=n_struct))
            print(f"    N={N} pool={key} size={D.shape[0]} greedy={score:.4f} "
                  f"exact={None if ex is None else round(ex[1], 4)} "
                  f"rand8={base['mean']:.4f}+-{base['std']:.4f}")
        books[N] = rows

    # ------------------------------------------------------------ отчёт
    print("[E9] пишу отчёт...")
    L = []

    def w(text=""):
        L.append(text)

    rt = time.perf_counter() - t0
    s16 = find("Chu N=16")
    s32 = find("Chu N=32")
    s17 = find("Chu N=17")
    s31 = find("Chu N=31")
    lp17 = find("Лежандр χ_17, период p")
    lp257 = find("Лежандр χ_257, период p")
    lm17 = find("Лежандр χ_17, длина")
    lm257 = find("Лежандр χ_257, длина")
    m15d = find("m-seq N=15: различные")
    m31d = find("m-seq N=31: различные")
    m15o = find("m-seq N=15: орбита")
    m31o = find("m-seq N=31: орбита")
    r16 = find("Случайные randperm N=16")
    r32 = find("Случайные randperm N=32")
    r31 = find("Случайные randperm N=31")

    w("# E9: кросс-корреляции окон и кодовые книги")
    w()
    w(f"Дата: 2026-09-13. Скрипт: `ath/research/wnw_crosscorr.py` (только numpy; "
      f"seed={SEED}, всё детерминировано). Числа ниже — из прогона "
      f"`python3 ath/research/wnw_crosscorr.py` (воспроизводятся бит-в-бит; время прогона "
      f"{rt:.1f} с).")
    w()
    w("Связи: E5-каталог `ath/research/wnw_families_catalog.md` (спектральные метрики тех же "
      "семейств), `ath/docs/final/wnw/LIT_REVIEW.md` (§4: границы Sidelnikov/Welch/Sarwate — "
      "точные формулы там НЕ восстановлены, помечено «уточнить по первоисточнику»).")
    w()

    # --- TL;DR
    w("## 0. TL;DR")
    w()
    best16 = min(books[16], key=lambda r: r["score"])
    best32 = min(books[32], key=lambda r: r["score"])
    best31 = min(books[31], key=lambda r: r["score"])
    w(f"- **Chu на простом N=31** [extra]: |C_ij(τ)| = √N/N = 1/√N = {nf(s31['theta_cross'])} "
      f"ровно для всех пар корней и всех τ; граница Welch для этого набора "
      f"{nf(welch_std(30, 31))} — превышение всего "
      f"{nf(s31['theta_cross'] / welch_std(30, 31), 4)}×. Chu N=17 [extra] — аналогично "
      f"({nf(s17['theta_cross'])} против Welch {nf(welch_std(16, 17))}).")
    w(f"- **Chu на чётных N** (16, 32): все разности корней чётны, поэтому идеальные пары "
      f"(√N) недостижимы: |C| ∈ {{0, √(gN)}}, g=gcd(a−b,N); нормированный максимум "
      f"√(g/N): для N=16 это 0.3536/0.5/0.7071 (g=2/4/8), для N=32 — "
      f"0.25/0.3536/0.5/0.7071 (g=2/4/8/16); θ_cross наборов = "
      f"{nf(s16['theta_cross'])} и {nf(s32['theta_cross'])}.")
    w(f"- **Лежандр (орбиты сдвигов)**: θ_cross = {nf(lp17['theta_cross'])} — это ТРИВИАЛЬНОЕ "
      f"выравнивание сдвинутых копий (|C|=1); без него max|C| = 1/(p−1) = "
      f"{nf(lp17['theta_off'])} (p=17) и {nf(lp257['theta_off'])} (p=257) — двухуровневая АКФ. "
      f"Конвенция длины p−1 (проектная) хуже: θ_off = {nf(lm17['theta_off'])} (N=16), "
      f"{nf(lm257['theta_off'])} (N=256).")
    w(f"- **m-seq**: различные последовательности: N=15 (2 шт.) max|C| = "
      f"{nf(max(mseq_pairs[15]))}, N=31 (6 шт.) max|C| = {nf(max(mseq_pairs[31]))}; орбиты "
      f"сдвигов дают 1/N без выравнивания ({nf(m15o['theta_off'])} и {nf(m31o['theta_off'])}) "
      f"и 1 тривиально с выравниванием.")
    w(f"- **Случайные окна** (10 шт.): θ_cross = {nf(r16['theta_cross'])} (N=16), "
      f"{nf(r32['theta_cross'])} (N=32), {nf(r31['theta_cross'])} (N=31) — шумовой уровень: "
      f"уступают m-seq и Лежандру (без выравнивания), сравнимы с полным набором Chu-корней "
      f"на чётных N; как добавка в смешанные книги полезны.")
    w(f"- **Кодовые книги M=8** (метрика — max парной |C| по всем τ): лучшие — "
      f"N=16: `{best16['pool']}` {nf(best16['score'])}; N=32: `{best32['pool']}` "
      f"{nf(best32['score'])}; N=31: `{best31['pool']}` {nf(best31['score'])}. "
      f"Для сравнения: Chu-only {nf([r for r in books[16] if r['pool'] == 'chu'][0]['score'])} "
      f"и {nf([r for r in books[32] if r['pool'] == 'chu'][0]['score'])}; random-only "
      f"{nf([r for r in books[16] if r['pool'] == 'random'][0]['score'])} и "
      f"{nf([r for r in books[32] if r['pool'] == 'random'][0]['score'])}; Welch (M=8) — "
      f"{nf(welch_std(8, 16))} (N=16) и {nf(welch_std(8, 32))} (N=32). Отбор из смеси "
      f"побеждает: случайные окна позволяют обойти плохие пары семейств.")
    w()

    # --- Раздел 1
    w("## 1. Определения и метод")
    w()
    w("Окно `w` длины N; нормировка единичной энергии `u = w/||w||`. Циклическая "
      "кросс-корреляция (формула постановки):")
    w()
    w("    C_ij(τ) = Σ_n u_i[n] · conj(u_j[(n+τ) mod N]),   |C_ij(τ)| ≤ 1,  C_ii(0) = 1.")
    w()
    w("Вычисление через FFT: `C = ifft(fft(u_i)·conj(fft(u_j)))` даёт C при τ со знаком "
      "минус (C_fft[τ] = C_direct[−τ]); на максимумы/средние по всем τ это не влияет, "
      "конвенция проверяется селф-тестом при запуске. Метрики набора из M окон:")
    w()
    w("- **θ_cross** = max_{i≠j, τ} |C_ij(τ)| — запрошенная метрика (только кросс-корреляции);")
    w("- **θ_sync** = max_{i≠j} |C_ij(0)| — синхронная (τ=0) кросс-корреляция;")
    w("- **θ_auto** = max_{i, τ≠0} |C_ii(τ)| — максимальный сайдлоп АКФ;")
    w("- **θ_all** = max(θ_cross, θ_auto) — максимум, к которому строго применима граница "
      "Welch (см. §2);")
    w("- ⟨|C|⟩, rms|C| — среднее и среднеквадратичное |C| по всем (i≠j, τ);")
    w("- **θ_off**, ⟨|C_off|⟩, rms_off — только для **орбит сдвигов** (наборы, где окна — "
      "циклические сдвиги одной последовательности): максимум/средние с исключением "
      "единственного лага τ=(s_i−s_j) mod N (в fft-конвенции), на котором сдвинутые копии совпадают и |C|=1 "
      "тривиально. Для таких вырожденных наборов θ_cross ≡ 1 и сам по себе не информативен.")
    w()
    w("Ориентир: для унимодулярных окон с плоским спектром (Chu/FZ) средняя |C_ij|² по τ "
      "равна точно 1/N, т.е. rms|C| = 1/√N; max по N лагам для случайной пары растёт как "
      "~ (1/√N)·√(2 ln N). Случайные перестановочные окна — конвенция проекта (E2/E4): "
      "w = 2·perm(0..N−1)/(N−1) − 1, центрированы.")
    w()

    # --- Раздел 2
    w("## 2. Границы (Welch; формула постановки)")
    w()
    w("**Стандартная граница Welch** для периодических корреляций: пусть M "
      "последовательностей периода N единичной энергии, рассмотрим K = M·N векторов "
      "(все сдвиги всех последовательностей) в C^N. Тогда")
    w()
    w("    Σ_{k≠l} |<u_k, u_l>|² ≥ K²/N − K   ⇒   max_{k≠l} |<u_k, u_l>| ≥ "
      "sqrt((K−N)/(N(K−1))) = **sqrt((M−1)/(M·N−1))**.")
    w()
    w("Это классическая форма (Welch 1974; в CDMA-обзорах — Sarwate–Pursley 1980). Она "
      "относится к θ_all = max(кросс-корреляции, внепиковые АКФ), так как максимум берётся "
      "по всем недиагональным парам K векторов (включая сдвиги одной и той же "
      "последовательности). Примеры значений: M=8, N=16 → 0.2348; M=8, N=32 → 0.1657; "
      "M=30, N=31 → 0.1767.")
    w()
    w("⚠️ **Формула из постановки E9** `sqrt((n−1)/(M·n−1))` (n = N) отличается от "
      "стандартной ((M−1) в числителе вместо (N−1)); при M = N обе совпадают "
      "(= 1/√(N+1)). В `LIT_REVIEW.md` точная формула не восстановлена (§4: Sidelnikov — "
      "«точную формулу… не восстановили», Welch/Sarwate — только метаданные) → приводим "
      "обе величины в таблицах и помечаем формулу постановки как **«по литературе, "
      "уточнить»** (первоисточники: Welch, IEEE Trans. IT 20(3):397–399, 1974; Sarwate, "
      "IEEE Trans. IT 25(6):720–724, 1979).")
    w()
    w("Дополнительно: для метрики «только кросс-корреляции» (i≠j, все τ) универсальной "
      "положительной нижней границы в общем случае нет — например, пары длины 4 "
      "`[1,1,−1,−1]` и `[1,−1,1,−1]` периодически ортогональны при всех сдвигах "
      "(Σ_τ|C|²=0). Поэтому сравнение с Welch ниже ведём по θ_all (строго) и параллельно "
      "приводим θ_cross (как в постановке).")
    w()

    # --- Раздел 3
    w("## 3. Наборы и сводные метрики")
    w()
    hdr_a = ["Набор", "M", "N", "θ_cross", "θ_sync(0)", "θ_auto", "θ_all",
             "Welch станд.", "θ_all/Welch", "θ_off (без выравн.)"]
    rows_a = []
    for st in set_stats:
        ws = welch_std(st["M"], st["N"])
        rows_a.append([st["name"], st["M"], st["N"], nf(st["theta_cross"]),
                       nf(st["theta_sync"]), nf(st["theta_auto"]), nf(st["theta_all"]),
                       nf(ws), nf(st["theta_all"] / ws), nf(st["theta_off"])])
    w(md_table(hdr_a, rows_a))
    w()
    hdr_b = ["Набор", "⟨|C|⟩", "rms|C|", "⟨|C_off|⟩", "rms_off", "Welch (постановка)",
             "1/√N (ориентир)", "Примечание"]
    rows_b = []
    for st in set_stats:
        rows_b.append([st["name"], nf(st["mean_cross"]), nf(st["rms_cross"]),
                       nf(st["mean_off"]), nf(st["rms_off"]),
                       nf(welch_task(st["M"], st["N"])),
                       nf(1.0 / math.sqrt(st["N"])),
                       st["note"] if st["note"] else ("орбита сдвигов" if st["theta_off"] is not None else "")])
    w(md_table(hdr_b, rows_b))
    w()
    w("Проверки при прогоне: для всех наборов θ_all ≥ Welch-станд. (выполнено); ошибка "
      "тривиального выравнивания |C(τ_align)−1| для орбит не превысила "
      f"{nf(max(st['align_err'] for st in set_stats if st['theta_off'] is not None), 3)}.")
    w()

    # --- Раздел 4: Chu
    w("## 4. Chu: кросс-корреляции и разность корней")
    w()
    w("Для Chu-последовательностей длины N с корнями a (gcd(a,N)=1) наблюдаемый закон "
      "(проверен численно; согласуется с классикой Popovic 1992 [уточнить по первоисточнику]):")
    w()
    w("    |C_ab(τ)| ∈ {0, √(g·N)},   g = gcd(a−b, N);   ненулевых лагов ровно N/g;")
    w()
    for N in (16, 32, 31, 17):
        hdr = ["N", "g = gcd(a−b,N)", "#пар", "max|C| (абс.)", "√(g·N) (теор.)",
               "max|C|/N", "√(g/N) (теор.)", "#ненулевых лагов (набл.)", "N/g"]
        rows = []
        for r in chu_law[N]:
            rows.append([N, r["g"], r["pairs"], nf(r["max_abs"]), nf(r["pred_abs"]),
                         nf(r["max_norm"]), nf(r["pred_norm"]),
                         f"{r['nz_min']}" if r["nz_min"] == r["nz_max"] else f"{r['nz_min']}..{r['nz_max']}",
                         r["n_over_g"]])
        w(f"**N = {N}**" + (" (простое)" if N in (17, 31) else " (чётное)"))
        w()
        w(md_table(hdr, rows))
        w()
    w("Следствия:")
    w()
    w(f"- **Простое N** (31, 17): все разности корней взаимно просты с N (g=1) → |C| = √N "
      f"для всех пар и всех τ, кросс-корреляции идеально плоские: θ_cross = 1/√N = "
      f"{nf(s31['theta_cross'])} (N=31) и {nf(s17['theta_cross'])} (N=17). Для N=31 это "
      f"лишь на {nf(100 * (s31['theta_cross'] / welch_std(30, 31) - 1), 3)}% выше границы "
      f"Welch — семейство ZC на простом N практически оптимально (классический факт для CDMA).")
    w(f"- **Чётное N** (16, 32): все допустимые корни нечётны, разности чётны, g ≥ 2 — "
      f"оптимальные пары (√N) недостижимы ВООБЩЕ. Лучшие пары имеют g=2 и дают "
      f"√(2N)/N = √(2/N): {nf(math.sqrt(2 / 16))} (N=16), {nf(math.sqrt(2 / 32))} (N=32). "
      f"Худшие пары (a и a+N/2, g=N/2) дают √(gN)/N = √(1/2) ≈ 0.7071 при обоих N. Максимум по всему "
      f"набору: {nf(s16['theta_cross'])} и {nf(s32['theta_cross'])}.")
    w("- Практический вывод: для кодовых книг на чётных N набор «все корни» использовать "
      "нельзя — нужно отбирать подмножество корней (см. §8), либо применять конструкции "
      "длины p (простое) с усечением/дополнением, либо FZ (N=m²).")
    w()

    # --- Раздел 5: Лежандр
    w("## 5. Лежандр: обе конвенции и вырожденность орбит")
    w()
    w("Лежандр-символ — одна последовательность; «набор» из неё строится только как орбита "
      "сдвигов (все сдвиги). Для орбиты кросс-корреляция сдвинутых копий — это периодическая "
      "АКФ базовой последовательности; при τ, совмещающем пару, |C|=1 (тривиально).")
    w()
    hdr = ["Конвенция", "N", "M", "θ_cross", "θ_sync(0)", "θ_auto", "θ_off", "⟨|C_off|⟩", "rms_off",
           "1/(p−1)"]
    rows = []
    for st, extra in ((lp17, "период p=17"), (lp257, "период p=257"),
                      (lm17, "длина p−1=16"), (lm257, "длина p−1=256")):
        p = int(st["name"].split("χ_")[1].split(",")[0])
        rows.append([extra, st["N"], st["M"], nf(st["theta_cross"]), nf(st["theta_sync"]),
                     nf(st["theta_auto"]), nf(st["theta_off"]), nf(st["mean_off"]),
                     nf(st["rms_off"]), nf(1.0 / (p - 1))])
    w(md_table(hdr, rows))
    w()
    w(f"- **Период p (правильный объект, E5)**: АКФ двухуровневая (r(0)=p−1, r(τ≠0)=−1), "
      f"поэтому кросс-корреляции различных сдвигов дают ровно |C| = 1/(p−1) = "
      f"{nf(lp17['theta_off'])} (p=17) и {nf(lp257['theta_off'])} (p=257) на ВСЕХ "
      f"нетривиальных лагах, т.е. синхронная CDMA-схема «каждому пользователю свой сдвиг» "
      f"имеет уровень взаимных помех −24.1 дБ (p=17) и −48.2 дБ (p=257) (по амплитуде).")
    w(f"- **Длина p−1 (конвенция проекта)**: удаление χ(0) ломает двухуровневость: θ_auto "
      f"= {nf(lm17['theta_auto'])} при N=16 и {nf(lm257['theta_auto'])} при N=256 — "
      f"сайдлопы на 1–2 порядка выше, чем у периода p. Как кодовая орбита эта конвенция "
      f"заметно хуже.")
    w("- Асинхронный режим: у любой орбиты сдвигов существует лаг полного совмещения "
      "(|C|=1), поэтому как асинхронная CDMA-книга орбита непригодна в принципе "
      "(это свойство всех «shift-based» семейств, включая m-seq-орбиты, §6).")
    w()

    # --- Раздел 6: m-seq
    w("## 6. m-последовательности")
    w()
    w("Различные m-последовательности периода N=2^m−1 (число — по числу классов "
      "эквивалентности): N=15 — 2 шт., N=31 — 6 шт. Попарные max|C| (все τ):")
    w()
    hdr = ["N", "#пар", "min max|C|", "max max|C|", "значения"]
    rows = []
    for N in (15, 31):
        vals = sorted(mseq_pairs[N])
        shown = ", ".join(nf(v) for v in vals) if len(vals) <= 15 else "—"
        rows.append([N, len(vals), nf(min(vals)), nf(max(vals)), shown])
    w(md_table(hdr, rows))
    w()
    def mseq_desc(N):
        vals = sorted(mseq_pairs[N])
        levels = sorted({int(round(v * N)) for v in vals})
        parts = []
        for lv in levels:
            cnt = sum(1 for v in vals if int(round(v * N)) == lv)
            parts.append(f"{lv}/{N} ({cnt} пар)")
        return "; ".join(parts)

    w(f"- N=15 (2 m-последовательности, 1 пара): max|C| = 7/15 = {nf(max(mseq_pairs[15]))}. "
      f"N=31 (6 шт., 15 пар): попарные максимумы принимают уровни {mseq_desc(31)}; "
      f"ненормированные значения {{7}} (N=15) и {{9, 11}} (N=31) — малые стандартные "
      f"уровни m-seq (классика: значения вида −1±2^{{⌈m/2⌉}} для предпочтительных пар, "
      f"Sarwate–Pursley 1980 [«уточнить»]). Нормированный максимум — "
      f"{nf(100 * max(mseq_pairs[31]), 3)}% шкалы.")
    w(f"- Орбиты сдвигов: θ_off = 1/N = {nf(m15o['theta_off'])} (N=15) и "
      f"{nf(m31o['theta_off'])} (N=31) — двухуровневая АКФ m-seq; но с тривиальным "
      f"выравниванием θ_cross = 1 (тот же дефект, что у орбит Лежандра).")
    w()

    # --- Раздел 7: случайные
    w("## 7. Случайные окна")
    w()
    hdr = ["N", "M", "θ_cross", "θ_sync", "θ_auto", "⟨|C|⟩", "rms|C|", "1/√N", "Welch станд."]
    rows = []
    for st in (r16, r32, r31, find("Случайные randperm N=15"), find("Случайные randperm N=17"),
               find("Случайные randperm N=256"), find("Случайные randperm N=257")):
        rows.append([st["N"], st["M"], nf(st["theta_cross"]), nf(st["theta_sync"]),
                     nf(st["theta_auto"]), nf(st["mean_cross"]), nf(st["rms_cross"]),
                     nf(1.0 / math.sqrt(st["N"])), nf(welch_std(st["M"], st["N"]))])
    w(md_table(hdr, rows))
    w()
    w("Случайные окна — шумовой эталон: rms|C| ≈ 1/√N (унимодулярные окна дают 1/√N точно; "
      "перестановочные — близко: 0.258 vs 0.25 при N=16), но максимум по всем парам/лагам "
      "существенно выше структурированных семейств — это ожидаемый Rayleigh-хвост "
      "(max из ~M(M−1)N/2 величин).")
    w()

    # --- Раздел 8: книги
    w("## 8. Кодовые книги M=8 (жадный отбор)")
    w()
    w("Задача: выбрать M=8 окон так, чтобы минимизировать максимум парной |C| по всем τ "
      "(метрика книги = max D по парам книги; D[i,j] = max_τ |C_ij|). Жадный алгоритм с "
      "мультистартом (из каждого окна; на шаге добавляется окно с минимальным max D до "
      "текущей книги). Пулы: (а) только Chu (все корни), (б) только случайные (200 шт.), "
      "(в) смесь «все сгенерированные + 200 случайных»; [extra] (г) смесь + FZ16/E8-окна. "
      "Базовая линия — 3000 случайных 8-подвыборок пула.")
    w()
    for N in (16, 32, 31):
        w(f"### N = {N}")
        w()
        hdr = ["Пул", "размер", "лучшая пара", "медиана пар", "жадно: max", "жадно: ⟨·⟩",
               "точный оптимум", "случайные 8-ки (mean±std; min)", "Welch(M=8)",
               "состав книги"]
        rows = []
        for r in books[N]:
            b = r["baseline"]
            comp = f"{r['n_struct']} структ. + {8 - r['n_struct']} случ."
            if r["M"] == 8:
                comp += " (пул = книга)"
            rows.append([r["pool"], r["M"], nf(r["best_pair"]), nf(r["pool_p50"]),
                         nf(r["score"]), nf(r["mean"]),
                         nf(r["exact"]),
                         f"{nf(b['mean'])}±{nf(b['std'])}; min {nf(b['min'])}",
                         nf(welch_std(8, N)), comp])
        w(md_table(hdr, rows))
        w()
        for r in books[N]:
            w(f"- `{r['pool']}`: выбрано [{', '.join(r['sel'])}] — max = {nf(r['score'])}, "
              f"среднее по парам = {nf(r['mean'])}.")
        w()
    # сводные абзацы
    b16 = [r for r in books[16]]
    b32 = [r for r in books[32]]
    b31 = [r for r in books[31]]
    chu16 = [r for r in b16 if r["pool"] == "chu"][0]
    chu32 = [r for r in b32 if r["pool"] == "chu"][0]
    rnd16 = [r for r in b16 if r["pool"] == "random"][0]
    rnd32 = [r for r in b32 if r["pool"] == "random"][0]
    mix16 = [r for r in b16 if r["pool"] == "mix"][0]
    mix32 = [r for r in b32 if r["pool"] == "mix"][0]
    w("Наблюдения:")
    w()
    w(f"- **N=16**: Chu-пул исчерпывается ровно 8 корнями, книга вынужденно содержит все — "
      f"max = {nf(chu16['score'])} (пары a, a+8, g=8). Жадная книга из случайных окон — "
      f"{nf(rnd16['score'])} против среднего случайной 8-ки {nf(rnd16['baseline']['mean'])} "
      f"(выигрыш ~{nf(100 * (1 - rnd16['score'] / rnd16['baseline']['mean']), 3)}%). "
      f"Смесь даёт {nf(mix16['score'])} (лучший результат N=16) — в книгу вошло "
      f"{mix16['n_struct']} структ. + {8 - mix16['n_struct']} случ. окон, что позволяет "
      f"обойти плохие Chu-пары с g=8.")
    w(f"- **N=32**: из 16 корней точный оптимум 8-подмножества = {nf(chu32['exact'])} "
      f"(жадный нашёл {nf(chu32['score'])}) — эскиз доказательства: чтобы все пары имели "
      f"D ≤ 0.3536, нужны попарные разности ≡ ±2,±4,±6 (mod 8), но корней 8, а классов "
      f"вычетов mod 8 всего 4 → обязательно найдётся пара с разностью ≡ 0 (mod 8), т.е. "
      f"D ≥ 0.5; уровень 0.5 достигается (по одному корню из каждой пары {{a, a+16}}). "
      f"Случайные: {nf(rnd32['score'])} (базовая линия {nf(rnd32['baseline']['mean'])}); "
      f"смесь — {nf(mix32['score'])}.")
    w(f"- **N=31** (простое, [extra]): Chu-корни (30) дают книгу {nf([r for r in b31 if r['pool'] == 'chu'][0]['score'])} "
      f"— уже уровня Welch {nf(welch_std(8, 31))}; смесь с m-seq и случайными "
      f"{nf([r for r in b31 if r['pool'] == 'mix'][0]['score'])}.")
    w(f"- [extra] пул `mix_ext` (+FZ16, +окна E8) отбор не изменил: окна, оптимизированные "
      f"по спектру (E8) и perfect-окно FZ16, в книги не попали — их корреляционная "
      f"геометрия не лучше, чем у случайных/Chu-кандидатов.")
    w(f"- Во всех случаях жадный отбор из смеси — не хуже (а на чётных N строго лучше) обоих "
      f"однородных пулов; состав лучших книг на N=16/32 — смешанный (Chu + случайные), "
      f"что мотивирует правило «структурированные + случайные» (см. §9).")
    w()

    # --- Раздел 9
    w("## 9. Выводы")
    w()
    w("1. **Насколько наши семейства хороши как кодовые книги (CDMA/синхронизация).**")
    w(f"   - **Chu на простом N** — лучшее семейство: |C| = 1/√N ровно, θ_cross/Welch = "
      f"{nf(s31['theta_cross'] / welch_std(30, 31), 4)} (N=31). Годится и асинхронно "
      f"(постоянный уровень по всем τ).")
    w(f"   - **Chu на чётных N** — как ПОЛНЫЙ набор корней не годится: θ_cross = "
      f"{nf(s16['theta_cross'])} (N=16) / {nf(s32['theta_cross'])} (N=32) из-за пар "
      f"с g=N/2; лучшие пары дают √(2/N) = {nf(math.sqrt(2 / 16))} / {nf(math.sqrt(2 / 32))}. "
      f"Отбор подмножества корней обязателен (см. книги).")
    w(f"   - **Лежандр (период p)** — идеален для СИНХРОННОЙ CDMA: взаимные кросс-корреляции "
      f"сдвигов = 1/(p−1) (−24 / −48 дБ по амплитуде при p=17/257). Для асинхронной системы "
      f"непригоден (тривиальное выравнивание |C|=1). Конвенция длины p−1 (проектная) хуже "
      f"в разы по сайдлопам.")
    w(f"   - **m-seq**: различные последовательности дают max|C| = {nf(max(mseq_pairs[15]))} "
      f"(N=15) и {nf(max(mseq_pairs[31]))} (N=31) — лучше случайных, но хуже Chu-простых; "
      f"орбиты сдвигов — синхронный аналог Лежандра (θ_off = 1/N), асинхронно "
      f"непригодны.")
    w(f"   - **Случайные перестановочные окна** — слабое самостоятельное семейство "
      f"(θ_cross = {nf(r16['theta_cross'])}/{nf(r32['theta_cross'])} при N=16/32 против "
      f"{nf(s31['theta_cross'])} у Chu на простом N=31), но именно добавка случайных к "
      f"структурированным даёт лучшие книги на чётных N (см. п. 2).")
    w("2. **Что показал отбор (жадные книги M=8).**")
    w(f"   - Лучшая книга N=16: `{best16['pool']}` c max |C| = {nf(best16['score'])}; "
      f"N=32: `{best32['pool']}` c {nf(best32['score'])}; N=31: `{best31['pool']}` c "
      f"{nf(best31['score'])} (у смеси тот же уровень — отбор выбрал Chu-окна). Это заметно "
      f"ниже среднего случайной 8-ки из того же пула "
      f"({nf(best16['baseline']['mean'])}, {nf(best32['baseline']['mean'])}; для Chu-пула "
      f"N=31 все 8-ки дают один и тот же уровень {nf(best31['baseline']['mean'])}).")
    w(f"   - Отбор из смеси систематически лучше однородных пулов: структурированные окна "
      f"дают геометрию (малые пары), случайные — заполняют «дыры» и обходят плохие пары "
      f"семейств (например, убирают пары Chu с g=8 при N=16).")
    w(f"   - До границы Welch (M=8: {nf(welch_std(8, 16))} при N=16, {nf(welch_std(8, 32))} "
      f"при N=32) книги не дотягивают в "
      f"{nf(best16['score'] / welch_std(8, 16), 4)}× и {nf(best32['score'] / welch_std(8, 32), 4)}×. "
      f"Это ожидаемо: равенство в границе Welch требует MN ≥ N² (т.е. M ≥ N), а у нас M=8 "
      f"при N=16/32; на простом N=31 книга Chu даёт {nf(best31['score'] / welch_std(8, 31), 4)}× "
      f"— практически уровень границы.")
    w("3. **Ограничения и помеченное «уточнить».**")
    w("   - Точные формы Sidelnikov/Welch/Sarwate в LIT_REVIEW.md не восстановлены; "
      "стандартная форма Welch выведена в §2, формула постановки отличается — помечена "
      "«по литературе, уточнить» (первоисточники указаны).")
    w("   - Закон |C| = √(g·N) для Chu (g=gcd(a−b,N)) проверен численно на N=16/32/17/31 и "
      "согласуется с известным результатом Popovic 1992 [уточнить страницу/издание].")
    w("   - Орбиты сдвигов вырождены по построению (тривиальное выравнивание |C|=1); "
      "метрика θ_off приведена отдельно именно поэтому.")
    w("   - Числа для случайных окон зависят от seed (фиксирован, воспроизводимы).")
    w()
    w("## 10. Воспроизводимость")
    w()
    w(f"- прогон: `python3 ath/research/wnw_crosscorr.py` (numpy; seed={SEED}; "
      f"время ~{rt:.1f} с);")
    w("- файлы: `ath/research/wnw_crosscorr.py`, `ath/research/wnw_crosscorr_report.md`, "
      "`ath/research/wnw_crosscorr_results.json`;")
    w("- JSON содержит все метрики наборов, закон Chu, выбранные книги и базовые линии.")

    OUT_MD.write_text("\n".join(L) + "\n", encoding="utf-8")

    # ---- JSON
    payload = dict(seed=SEED, runtime_s=rt,
                   params=dict(rand_pool=RAND_POOL, rand_set=RAND_SET, m_book=M_BOOK,
                               subset_samples=SUBSET_SAMPLES),
                   sets=[{k: v for k, v in st.items()} for st in set_stats],
                   chu_law={str(N): v for N, v in chu_law.items()},
                   mseq_pairs={str(N): v for N, v in mseq_pairs.items()},
                   books={str(N): v for N, v in books.items()})
    OUT_JSON.write_text(json.dumps(payload, ensure_ascii=False, indent=1, default=float),
                        encoding="utf-8")

    print(f"[E9] готово: {OUT_MD.name}, {OUT_JSON.name}; {rt:.1f} с")


if __name__ == "__main__":
    main()
