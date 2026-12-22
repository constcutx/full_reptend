#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""binary_runs.py — серии (runs) в бинарных периодах 1/P для простых P ∈ F_2, P < LIMIT.

F_2 = {простые P : ord_P(2) = P−1} (2 — примитивный корень mod P) ⟹ период 1/P в базе 2
имеет длину N = P−1. Биты периода берём в канонической записи как в binary_cyclic_research.py:
    C = (2^(P−1) − 1) / P,   s = bin(C)[2:].rjust(N, '0')   (ведущие нули включены).
Серия — максимальный блок одинаковых бит в s.

Следствия теорем T1/T2 (проверяются численно на всех P):
  T1: #единиц = #нулей = N/2;
  T2: s[i+h] = NOT s[i], h = N/2 (вторая половина — побитовый комплемент первой);
  ⟹ мультимножества длин 1-серий и 0-серий совпадают (max1 == max0, hist1 == hist0);
  ⟹ позонно runs(B) == runs(A) при B = NOT(A);
  «зеркальность» runs(B) == reversed(runs(A)) НЕ обязана выполняться — проверяется отдельно.
Замечание: s[0]='0', s[-1]='1' ⟹ замыкание периода не склеивает серии: линейная статистика
совпадает с циклической (проверяется счётчиком no_wrap).

Модели сравнения:
  M1 — iid fair coin (N бит);
  M2 — «комплементарные половины» s = A·NOT(A), A — iid (h бит) — модель, учитывающая T2;
  M3 — точная выборка равномерно сбалансированной строки (#единиц = N/2), подвыборка P;
  формула A (Пуассон-кламп): E[max run] ≈ Σ_{k≥1} [1 − exp(−N·2^(−k−1))].

Запуск: python3 ath/research/binary_runs.py [LIMIT=100000] [K_MC=40] [SEED=12345]
"""
import math
import random
import statistics as st
import sys
import time
from collections import Counter
from math import log2

import numpy as np


def spf_upto(n):
    """Наименьший простой делитель всех чисел до n (решето)."""
    spf = list(range(n + 1))
    if n >= 0:
        spf[0] = 0
    if n >= 1:
        spf[1] = 1
    i = 2
    while i * i <= n:
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def factorize_spf(n, spf):
    f = {}
    while n > 1:
        q = spf[n]
        c = 0
        while n % q == 0:
            n //= q
            c += 1
        f[q] = c
    return f


def order_of(b, p, fac):
    """ord_p(b) сведением порядка p−1 делением на простые делители."""
    o = p - 1
    for q in fac:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def max_run_ones(x):
    """Длина максимальной серии единиц в двоичной записи x (0 при x == 0)."""
    r = 0
    while x:
        x &= x >> 1
        r += 1
    return r


def runs_of_int(x, n):
    """(max1, max0, cnt1, cnt0) серий в n-битной строке x (x < 2^n)."""
    mask = (1 << n) - 1
    notx = mask ^ x
    max1 = max_run_ones(x)
    max0 = max_run_ones(notx)
    cnt1 = (x & ~(x >> 1)).bit_count()
    cnt0 = (notx & ((x >> 1) | (1 << (n - 1)))).bit_count()
    return max1, max0, cnt1, cnt0


def bits_u8(x, n):
    """n-битная строка x (со старшими нулями) как numpy-массив uint8, от старшего бита."""
    nb = (n + 7) // 8
    full = np.unpackbits(np.frombuffer(x.to_bytes(nb, "big"), dtype=np.uint8))
    return full[8 * nb - n:]


def run_lengths(arr):
    """(длины серий, значения бит в начале каждой серии) для массива бит."""
    if arr.size == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.uint8)
    d = np.flatnonzero(arr[1:] != arr[:-1])
    starts = np.concatenate((np.zeros(1, dtype=np.int64), d + 1))
    lengths = np.diff(np.concatenate((starts, np.array([arr.size], dtype=np.int64))))
    return lengths, arr[starts]


def formula_A(N):
    """E[max run] ≈ Σ_{k≥1} [1 − exp(−N·2^(−k−1))] (Пуассон-кламп, iid fair coin)."""
    s = 0.0
    k = 1
    while True:
        lam = N * 2.0 ** (-k - 1)
        s += 1.0 - math.exp(-lam)
        if lam < 1e-12:
            break
        k += 1
    return s


def main():
    LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    K_MC = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 12345
    t0 = time.time()
    spf = spf_upto(LIMIT)
    primes = [p for p in range(3, LIMIT) if spf[p] == p]
    facs = {p: factorize_spf(p - 1, spf) for p in primes}
    F2 = [p for p in primes if order_of(2, p, facs[p]) == p - 1]
    t_prep = time.time() - t0
    print("=== 0. КОНТЕКСТ ===")
    print(f"LIMIT = {LIMIT}: нечётных простых {len(primes)}; |F_2| = {len(F2)} (2 — примитивный корень mod P)")
    print(f"период у P из F_2: длина N = P−1 (ведущие нули включены); подготовка {t_prep:.2f} с")
    print()

    # ---------- скан всех периодов ----------
    rows = []
    good = Counter()
    pal_ps = []
    examples = []
    t1 = time.time()
    for p in F2:
        N = p - 1
        h = N // 2
        C = ((1 << N) - 1) // p
        mask = (1 << N) - 1
        m1, m0, c1, c0 = runs_of_int(C, N)
        ones = C.bit_count()
        A = C >> h
        B = C & ((1 << h) - 1)
        good["ones_h"] += (ones == h)
        good["comp"] += (A + B == (1 << h) - 1)
        good["m1m0"] += (m1 == m0)
        good["c1c0"] += (c1 == c0)
        good["no_wrap"] += (N - C.bit_length() >= 1) and (C % 2 == 1)
        arr = bits_u8(C, N)
        good["elemcomp"] += bool(np.array_equal(arr[h:], 1 - arr[:h]))
        lf, vf = run_lengths(arr)
        h1 = np.sort(lf[vf == 1])
        h0 = np.sort(lf[vf == 0])
        good["hist"] += (h1.size == h0.size) and bool(np.array_equal(h1, h0))
        la, va = run_lengths(arr[:h])
        lb, vb = run_lengths(arr[h:])
        good["seqeq"] += (la.size == lb.size) and bool(np.array_equal(la, lb)) \
            and bool(np.array_equal(va, 1 - vb.astype(np.int64)))
        pal = bool(np.array_equal(la, la[::-1]))
        if pal:
            pal_ps.append(p)
        good["cross"] += (int(lf.max()) == m1 and int(lf[vf == 0].max()) == m0
                          and int(lf.size) == c1 + c0 and int((vf == 1).sum()) == c1
                          and int((vf == 0).sum()) == c0)
        # --- гипотеза-теорема: max_run == floor(log2 P) ---
        k = p.bit_length() - 1
        good["max_eq_floor"] += (m1 == k)
        good["neg1"] += (pow(2, h, p) == p - 1)
        good["construct"] += bool(arr[h:h + k].all()) and bool(arr[h - 1] == 0) \
            and bool(h + k >= N or arr[h + k] == 0)
        good["R_N2"] += (2 * int(lf.size) == N)
        good["R_N2p1"] += (2 * int(lf.size) == N + 2)
        good["R_mod8"] += (int(lf.size) == h + (1 if p % 8 == 3 else 0))
        # формула длин 1-серий: локальные максимумы r_i (чётные, > P/2); δ = P − r_i (нечётное, 1..h);
        # число 1-серий длины v = #{δ нечётное: P/2^(v+1) < δ <= P/2^v}; v = 1..k.
        len1 = np.bincount(lf[vf == 1])
        exp_cnt = np.zeros(len1.size, dtype=np.int64)
        for v in range(1, len1.size):
            hi_ = min(h, p // (1 << v))
            lo_ = min(h, p // (1 << (v + 1)))
            exp_cnt[v] = (hi_ + 1) // 2 - (lo_ + 1) // 2
        good["lens_formula"] += bool(np.array_equal(len1, exp_cnt))
        rows.append(dict(p=p, N=N, h=h, m1=m1, m0=m0, R=int(lf.size), R1=int((vf == 1).sum()),
                         R0=int((vf == 0).sum()), ones=ones, lead=N - C.bit_length(),
                         l2p=log2(p), l2N=log2(N)))
        if len(examples) < 8:
            examples.append((p, bin(C)[2:].rjust(N, "0"),
                             list(map(int, la)), list(map(int, lb))))
    t_scan = time.time() - t1
    n = len(rows)

    print("=== 1. СТРУКТУРНЫЕ ПРОВЕРКИ (следствия T1/T2 и канонической записи) ===")
    print(f"P проверено: {n}")
    print(f"  T1  #единиц == N/2:                              {good['ones_h']}/{n}")
    print(f"  T2  вторая половина == NOT(первой), побитово:    {good['comp']}/{n}")
    print(f"      то же поэлементно (numpy):                   {good['elemcomp']}/{n}")
    print(f"  следствие  max1 == max0:                         {good['m1m0']}/{n}")
    print(f"  следствие  #1-серий == #0-серий:                 {good['c1c0']}/{n}")
    print(f"  следствие  мультимножества длин 1/0-серий равны: {good['hist']}/{n}")
    print(f"  следствие  runs(B) == runs(A) позонно:           {good['seqeq']}/{n}")
    print(f"  сверка int-метрик и numpy-разложения:            {good['cross']}/{n}")
    print(f"  s[0]=='0' и s[-1]=='1' (нет склейки цикла):      {good['no_wrap']}/{n}")
    print(f"  ТЕОРЕМА max_run == floor(log2 P):                {good['max_eq_floor']}/{n}")
    print(f"    2^h ≡ −1 (mod P), h=(P−1)/2:                  {good['neg1']}/{n}")
    print(f"    явная серия длины floor(log2 P) в позиции h:  {good['construct']}/{n}")
    print(f"  R = N/2: {good['R_N2']}/{n};  R = N/2 + 1: {good['R_N2p1']}/{n}")
    print(f"  ТЕОРЕМА R = h + [P≡3 mod 8], h=(P−1)/2:       {good['R_mod8']}/{n}")
    print(f"  формула длин 1-серий через δ=P−r_i:             {good['lens_formula']}/{n}")
    print(f"  «зеркальность» runs(B) == reversed(runs(A)):     {len(pal_ps)}/{n}")
    if pal_ps:
        print(f"    P с палиндромным пробегом половин: {pal_ps[:12]}")
    print()

    # ---------- 2. статистика серий ----------
    mvals = [r["m1"] for r in rows]
    l2N = [r["l2N"] for r in rows]
    dN = [mvals[i] - l2N[i] for i in range(n)]
    Rs = [r["R"] for r in rows]
    RN = [r["R"] / r["N"] for r in rows]
    meanruns = [r["N"] / r["R"] for r in rows]
    imax = max(range(n), key=lambda i: rows[i]["m1"])
    imin = min(range(n), key=lambda i: rows[i]["m1"])
    print("=== 2. СТАТИСТИКА СЕРИЙ (все P ∈ F_2) ===")
    print(f"max_run (= max1 = max0): mean = {st.mean(mvals):.4f}; sd = {st.pstdev(mvals):.4f}; "
          f"median = {st.median(mvals):.1f}; min = {mvals[imin]} (P={rows[imin]['p']}); "
          f"max = {mvals[imax]} (P={rows[imax]['p']})")
    print(f"N: {rows[0]['N']}..{rows[-1]['N']}; log2(N): mean = {st.mean(l2N):.4f}; "
          f"эмпирика − log2(N): mean = {st.mean(dN):+.4f} ± {st.pstdev(dN):.4f}")
    print(f"число серий R: mean = {st.mean(Rs):.2f} (ср. N/2 = {st.mean([r['N'] for r in rows]) / 2:.2f}); "
          f"mean R/N = {st.mean(RN):.4f}; R − N/2: min = {min(r['R'] - r['N'] / 2 for r in rows):.1f}, "
          f"max = {max(r['R'] - r['N'] / 2 for r in rows):.1f}")
    print(f"средняя длина серии (N/R): mean = {st.mean(meanruns):.4f}; "
          f"min = {min(meanruns):.4f}; max = {max(meanruns):.4f}")
    print(f"ведущих нулей (падинг): mean = {st.mean([r['lead'] for r in rows]):.2f}; "
          f"max = {max(r['lead'] for r in rows)}")
    print("распределение max_run (число P / доля):")
    cnt = Counter(mvals)
    for v in range(min(mvals), max(mvals) + 1):
        c = cnt.get(v, 0)
        print(f"  {v:3d}: {c:5d}  ({c / n * 100:5.2f}%)")
    print()

    print("по децилям N (10 групп, по возрастанию N):")
    order = sorted(range(n), key=lambda i: rows[i]["N"])
    print(f"{'#':>2}  {'N range':>15}  {'cnt':>4}  {'mean N':>8}  {'mean log2N':>10}  {'mean max_run':>12}  {'Δ':>7}")
    for g in range(10):
        idx = order[g * n // 10:(g + 1) * n // 10]
        if not idx:
            continue
        pl = [rows[i] for i in idx]
        mm = st.mean([r["m1"] for r in pl])
        ll = st.mean([r["l2N"] for r in pl])
        print(f"{g:>2}  {pl[0]['N']:>6}..{pl[-1]['N']:<7}  {len(idx):>4}  "
              f"{st.mean([r['N'] for r in pl]):>8.0f}  {ll:>10.4f}  {mm:>12.4f}  {mm - ll:>+7.4f}")
    print()

    # ---------- 3. MC-модели ----------
    print("=== 3. СРАВНЕНИЕ С МОДЕЛЬЮ СЛУЧАЙНОЙ СТРОКИ ===")
    rng = random.Random(SEED)
    t2 = time.time()
    d1, d2 = [], []
    mc1m, mc2m, mcR2 = [], [], []
    samp1, samp2 = [], []
    for r in rows:
        N, h = r["N"], r["h"]
        maskh = (1 << h) - 1
        s1 = s2 = sR = 0
        v1 = v2 = 0
        for k in range(K_MC):
            x = rng.getrandbits(N)
            v1 = max_run_ones(x)
            s1 += v1
            y = rng.getrandbits(h)
            s = (y << h) | (maskh ^ y)
            v2, _, q1, q0 = runs_of_int(s, N)
            s2 += v2
            sR += q1 + q0
            if k == 0:
                samp1.append(v1)
                samp2.append(v2)
        mc1m.append(s1 / K_MC)
        mc2m.append(s2 / K_MC)
        mcR2.append(sR / K_MC)
        d1.append(r["m1"] - mc1m[-1])
        d2.append(r["m1"] - mc2m[-1])
    t_mc = time.time() - t2
    print(f"MC: K = {K_MC} трайлов на каждое P, seed = {SEED}, время {t_mc:.1f} с")
    print(f"эмпирика:                  mean max_run = {st.mean(mvals):.4f};  sd = {st.pstdev(mvals):.4f}")
    print(f"M1 (iid):                  mean = {st.mean(mc1m):.4f};  mean(эмп − M1) = {st.mean(d1):+.4f} ± {st.pstdev(d1):.4f}")
    print(f"M2 (компл. половины):      mean = {st.mean(mc2m):.4f};  mean(эмп − M2) = {st.mean(d2):+.4f} ± {st.pstdev(d2):.4f}")
    for name, d in (("M1", d1), ("M2", d2)):
        print(f"  {name}: доли |эмп − M| ≤ 1: {sum(abs(x) <= 1 for x in d) / n:.4f}; "
              f"≤ 2: {sum(abs(x) <= 2 for x in d) / n:.4f}; ≤ 3: {sum(abs(x) <= 3 for x in d) / n:.4f}")
    print(f"число серий R: эмпирика mean = {st.mean(Rs):.2f}; M2 mean = {st.mean(mcR2):.2f}")
    fa = [formula_A(r["N"]) for r in rows]
    print(f"формула A (Пуассон-кламп): mean = {st.mean(fa):.4f}; "
          f"mean(эмп − A) = {st.mean([mvals[i] - fa[i] for i in range(n)]):+.4f}; "
          f"mean(M1 − A) = {st.mean([mc1m[i] - fa[i] for i in range(n)]):+.4f}")

    rngn = np.random.default_rng(SEED)
    K3, nsub = 40, 40
    idxs = sorted(set(int(round(i * (n - 1) / (nsub - 1))) for i in range(nsub)))
    d3 = []
    for i in idxs:
        r = rows[i]
        N, h = r["N"], r["h"]
        tot = 0
        for _ in range(K3):
            b = np.zeros(N, dtype=np.int8)
            b[rngn.permutation(N)[:h]] = 1
            lf3, vf3 = run_lengths(b)
            tot += int(lf3[vf3 == 1].max())  # та же статистика: макс. серия ЕДИНИЦ
        d3.append(r["m1"] - tot / K3)
    print(f"M3 (точно сбалансированная строка, равномерно; подвыборка {len(idxs)} P × K={K3}): "
          f"mean(эмп − M3) = {st.mean(d3):+.4f} ± {st.pstdev(d3):.4f}")
    print()

    print("распределение max_run: эмпирика vs MC (1-й трайл на то же P):")
    ce, c1h, c2h = Counter(mvals), Counter(samp1), Counter(samp2)
    lo = min(min(ce), min(c1h), min(c2h))
    hi = max(max(ce), max(c1h), max(c2h))
    print(f"{'run':>4} {'эмп':>6} {'%':>6} {'M1':>6} {'M2':>6}")
    for v in range(lo, hi + 1):
        print(f"{v:>4} {ce.get(v, 0):>6} {ce.get(v, 0) / n * 100:>6.2f} {c1h.get(v, 0):>6} {c2h.get(v, 0):>6}")

    def chi2(e, m):
        vals = set(e) | set(m)
        return sum((e.get(v, 0) - m.get(v, 0)) ** 2 / (e.get(v, 0) + m.get(v, 0))
                   for v in vals if e.get(v, 0) + m.get(v, 0) > 0)

    print(f"χ²(эмп vs M1) = {chi2(ce, c1h):.1f}; χ²(эмп vs M2) = {chi2(ce, c2h):.1f} "
          f"(грубо, bins ≈ {hi - lo + 1})")
    print("по децилям N: эмпирика vs MC-средние:")
    print(f"{'#':>2}  {'N range':>15}  {'cnt':>4}  {'mean log2N':>10}  {'mean эмп':>9}  "
          f"{'mean M1':>8}  {'mean M2':>8}  {'Δ1':>7}  {'Δ2':>7}")
    for g in range(10):
        idx = order[g * n // 10:(g + 1) * n // 10]
        if not idx:
            continue
        e = st.mean(mvals[i] for i in idx)
        a = st.mean(mc1m[i] for i in idx)
        b = st.mean(mc2m[i] for i in idx)
        ll = st.mean(rows[i]["l2N"] for i in idx)
        print(f"{g:>2}  {rows[idx[0]]['N']:>6}..{rows[idx[-1]]['N']:<7}  {len(idx):>4}  {ll:>10.4f}  "
              f"{e:>9.4f}  {a:>8.4f}  {b:>8.4f}  {e - a:>+7.4f}  {e - b:>+7.4f}")
    print()

    # ---------- 4. половины ----------
    print("=== 4. ПОЛОВИНЫ ПЕРИОДА: комплементарность и «зеркальность» ===")
    print(f"T2 (B = NOT A) побитово: {good['comp']}/{n};  runs(B) == runs(A) позонно: {good['seqeq']}/{n}")
    print(f"строгая «зеркальность» runs(B) == reversed(runs(A)): {len(pal_ps)}/{n} "
          f"(совпадение: {len(pal_ps) / n * 100:.3f}%)")
    print("Вывод: комплементарность даёт ПОЗИЦИОННОЕ совпадение пробегов (не зеркальное):")
    print("       длины серий B равны длинам серий A на тех же позициях, биты инвертированы.")
    print("примеры (первые 8 P):")
    for (p, s, la, lb) in examples:
        print(f"  P={p}: s = {s}")
        print(f"       runs(A) = {la}")
        print(f"       runs(B) = {lb}")
    print()

    # ---------- 5. порог max_run >= 2*log2(P) ----------
    print("=== 5. АНОМАЛЬНО ДЛИННЫЕ СЕРИИ: порог max_run ≥ 2·log2(P) ===")
    hits = [r for r in rows if r["m1"] >= 2 * r["l2p"]]
    print(f"P с max_run ≥ 2·log2(P): {len(hits)}")
    print("  — и не может быть: по теореме max_run = floor(log2 P) < 2·log2(P) для всех P ≥ 2.")
    print(f"  контроль: max_run == floor(log2 P): {good['max_eq_floor']}/{n}")
    for r in hits[:30]:
        print(f"  P={r['p']}: max_run={r['m1']}, 2log2P={2 * r['l2p']:.2f}")
    maxcap = max(r["m1"] + (2 * r["l2p"] - r["m1"]) for r in rows)
    print("свип множителя c (число P с max_run ≥ c·log2(P)):")
    for c in (0.8, 0.9, 1.0, 1.1, 1.2, 1.25, 1.3, 1.4, 1.5, 1.75, 2.0):
        k = sum(1 for r in rows if r["m1"] >= c * r["l2p"])
        print(f"  c={c:>4.2f}: {k:>5d}")
    rq = sorted(r["m1"] / r["l2p"] for r in rows)
    print(f"распределение ratio = max_run/log2(P): min = {rq[0]:.3f}; q25 = {rq[n // 4]:.3f}; "
          f"median = {rq[n // 2]:.3f}; q75 = {rq[3 * n // 4]:.3f}; max = {rq[-1]:.3f}")
    ratios = sorted((r["m1"] / r["l2p"] for r in rows), reverse=True)
    c30 = ratios[29] if n >= 30 else ratios[-1]
    hits30 = sorted([r for r in rows if r["m1"] >= c30 * r["l2p"]], key=lambda r: r["p"])
    print(f"максимальный множитель c с ≥30 совпадениями: c ≈ {c30:.3f} "
          f"(всего совпадений {len(hits30)})")
    print("первые 30 таких P (по возрастанию P):")
    for r in hits30[:30]:
        print(f"  P={r['p']:>6}  N={r['N']:>6}  max_run={r['m1']:>3}  log2P={r['l2p']:>6.3f}  "
              f"ratio={r['m1'] / r['l2p']:.3f}")
    print()
    print("top-30 по абсолютной величине max_run (P, N, max_run, log2P, ratio=max_run/log2P):")
    top = sorted(rows, key=lambda r: (-r["m1"], r["p"]))[:30]
    for r in top:
        print(f"  P={r['p']:>6}  N={r['N']:>6}  max_run={r['m1']:>3}  log2P={r['l2p']:>6.3f}  "
              f"ratio={r['m1'] / r['l2p']:.3f}")
    print()

    # ---------- 6. сводные таблицы ----------
    print("=== 6. СВОДНАЯ ТАБЛИЦА: первые 30 P ∈ F_2 ===")
    print(f"{'P':>4} {'N':>5} {'max1':>4} {'max0':>4} {'R':>5} {'R1':>5} {'R0':>5} "
          f"{'N/R':>5} {'lead':>4} {'2log2P':>7} {'m1/2l2P':>8}")
    for r in rows[:30]:
        print(f"{r['p']:>4} {r['N']:>5} {r['m1']:>4} {r['m0']:>4} {r['R']:>5} {r['R1']:>5} "
              f"{r['R0']:>5} {r['N'] / r['R']:>5.2f} {r['lead']:>4} {2 * r['l2p']:>7.2f} "
              f"{r['m1'] / (2 * r['l2p']):>8.3f}")
    print()

    t_all = time.time() - t0
    print("=== 7. ИТОГ ===")
    print(f"SUMMARY: |F2|={n}; mean_max_run={st.mean(mvals):.4f}; sd={st.pstdev(mvals):.4f}; "
          f"max_max_run={mvals[imax]} (P={rows[imax]['p']}); min_max_run={mvals[imin]} (P={rows[imin]['p']}); "
          f"mean(maxrun−log2N)={st.mean(dN):+.4f}; mean(эмп−M1)={st.mean(d1):+.4f}; "
          f"mean(эмп−M2)={st.mean(d2):+.4f}; comp={good['comp']}/{n}; seqeq={good['seqeq']}/{n}; "
          f"palindrome={len(pal_ps)}/{n}; hits_2log2P={len(hits)}")
    print(f"ВРЕМЯ ПОЛНОЕ: {t_all:.1f} с (подготовка {t_prep:.1f}, скан {t_scan:.1f}, MC {t_mc:.1f})")
    print("RESULT: завершено")


if __name__ == "__main__":
    main()
