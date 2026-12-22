#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
orbit_pairs_deep.py — Q3P-PAIRS: углублённое исследование стыковочных пар
циклических чисел (продолжение темы nth_reptend_orbits, §8/§11).

Пара (P, Q): P простое, P full reptend base 10 (ord_P(10) = P-1),
Q = 2P-1 простое и ord_Q(10) = P-1 (Q — 2-й рептенд с тем же периодом T = P-1).
Эквивалентно: PQ | 10^{(P-1)/2} + 1, т.е. P и Q делят Phi_{P-1}(10).

Фазы:
  A. Решето простых (numpy) до 2*limit и SPF (smallest prime factor) до limit.
  B. Скан P <= limit: полный рептенд P, Q=2P-1 простое, ord_Q(10)=P-1.
     Слои: candidates (Q простое) -> full -> repunit (10^T=1 mod Q) -> pair.
  C. Верификация: Q | Phi_T(10) (точно для T<=5000 + эквивалентность),
     формы Q = a^2+16b^2, a^2+64b^2, биквадратичные характеры 2 и 10 mod Q.
  D. Критерий совпадения сдвигов (орбита 1/Q base 10 vs 1/P в базе r):
     fixed r = 10^{-1} mod P; free r = rho1+1 <= 10 (необх. из s=1), r — primitive root.
  E. Эвристика: послойные плотности по декадам, подгонка N ~ A*X/ln^2 X, экстраполяция.

Запуск:
  python3 ath/research/orbit_pairs_deep.py --limit 10000000

Выходы (в ath/research/):
  orbit_pairs_deep_pairs.tsv     — все пары + поля верификации
  orbit_pairs_deep_results.txt   — таблицы, времена, проверки
  orbit_pairs_deep_metrics.json  — сводные метрики (для отчёта)
"""
import argparse
import json
import os
import sys
import time
from math import isqrt, log

import numpy as np

ARTIN = 0.3739558136192023   # константа Артина (плотность full reptend)
C2 = 0.6601618158468696      # twin-prime constant; 2*C2 для цепей (p, 2p-1)


# ----------------------------------------------------------------------------
# решето и факторизация
# ----------------------------------------------------------------------------
def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool)
    s[0:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def spf_array(n):
    spf = np.zeros(n + 1, dtype=np.int32)
    for i in range(2, isqrt(n) + 1):
        if spf[i] == 0:
            sl = spf[i * i::i]
            sl[sl == 0] = i
    return spf


def distinct_primes(n, spf):
    r = []
    while n > 1:
        p = int(spf[n])
        if p == 0:
            p = n
        r.append(p)
        while n % p == 0:
            n //= p
    return r


def full_factor(n, spf):
    r = {}
    while n > 1:
        p = int(spf[n])
        if p == 0:
            p = n
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        r[p] = e
    return r


def divisors_from_factor(fac):
    ds = [1]
    for p, e in fac.items():
        nd = []
        pe = 1
        for _ in range(e + 1):
            for d in ds:
                nd.append(d * pe)
            pe *= p
        ds = nd
    return sorted(ds)


def mobius_from_factor(n, spf):
    fac = full_factor(n, spf)
    if any(e > 1 for e in fac.values()):
        return 0
    return -1 if len(fac) % 2 else 1


# ----------------------------------------------------------------------------
# Фаза B: скан
# ----------------------------------------------------------------------------
def scan(limit, verbose=True):
    t0 = time.time()
    S = sieve_bool(2 * limit)
    t_sieve = time.time() - t0
    spf = spf_array(limit)
    t_spf = time.time() - t0 - t_sieve
    sb = S.tobytes()
    primes = [int(p) for p in np.nonzero(S[:limit + 1])[0] if p >= 7]
    t_primes = time.time() - t0 - t_sieve - t_spf

    cand = 0          # P: Q=2P-1 простое
    full_all = 0      # full reptend среди ВСЕХ простых P<=limit
    full_cand = 0     # full среди candidates
    rep_cand = 0      # + 10^(P-1) = 1 (mod Q): Q | repunit, ord_Q | T
    rep_full_cand = 0 # + full (пересечение rep ∧ full среди candidates)
    q_full_cand = 0   # + Q full reptend (ord_Q = Q-1 = 2T)
    sum_phi_full = 0.0      # Σ φ(T)/T по full-candidates
    sum_phi_repfull = 0.0   # Σ φ(T)/T по rep∧full
    sum_phi_pairs = 0.0     # Σ φ(T)/T по парам
    pairs = []        # (P, T, qs)
    double_full = []  # пары, где и Q full reptend
    dec = {}          # декада -> dict counters

    def bucket(x):
        d = int(log(x, 10))
        if d not in dec:
            dec[d] = dict(cand=0, full=0, rep=0, pairs=0)
        return dec[d]

    t_scan0 = time.time()
    n = len(primes)
    for idx, P in enumerate(primes):
        T = P - 1
        qs = distinct_primes(T, spf)
        phi_ratio = 1.0
        for q in qs:
            phi_ratio *= 1.0 - 1.0 / q
        full = True
        for q in qs:
            if pow(10, T // q, P) == 1:
                full = False
                break
        if full:
            full_all += 1
        Q = 2 * P - 1
        if not sb[Q]:
            continue
        b = bucket(P)
        cand += 1
        b['cand'] += 1
        if full:
            full_cand += 1
            b['full'] += 1
            sum_phi_full += phi_ratio
        if pow(10, T, Q) != 1:
            continue
        rep_cand += 1
        b['rep'] += 1
        if full:
            rep_full_cand += 1
            sum_phi_repfull += phi_ratio
        if pow(10, T, Q) == Q - 1:
            q_full_cand += 1
        if full:
            ok = True
            for q in qs:
                if pow(10, T // q, Q) == 1:
                    ok = False
                    break
            if ok:
                pairs.append((P, T, qs))
                b['pairs'] += 1
                sum_phi_pairs += phi_ratio
                if pow(10, T, Q) == Q - 1:
                    double_full.append(P)
        if verbose and (idx + 1) % 200000 == 0:
            print(f"  scan: {idx+1}/{n} primes, pairs={len(pairs)}, "
                  f"t={time.time()-t_scan0:.1f}s", flush=True)
    t_scan = time.time() - t_scan0
    return dict(S=S, spf=spf, primes=primes, cand=cand, full_all=full_all,
                full_cand=full_cand, rep_cand=rep_cand,
                rep_full_cand=rep_full_cand,
                sum_phi_full=sum_phi_full, sum_phi_repfull=sum_phi_repfull,
                sum_phi_pairs=sum_phi_pairs,
                q_full_cand=q_full_cand, pairs=pairs, double_full=double_full,
                dec=dec, t_sieve=t_sieve, t_spf=t_spf, t_primes=t_primes,
                t_scan=t_scan, t_total=time.time() - t0)


# ----------------------------------------------------------------------------
# Фаза C: верификация пары
# ----------------------------------------------------------------------------
def solve_rep(Q, k):
    """Q = a^2 + k*b^2 (k=16 или 64); -> (a,b) или None."""
    bmax = isqrt(Q // k)
    for b in range(0, bmax + 1):
        r = Q - k * b * b
        a = isqrt(r)
        if a * a == r:
            return (a, b)
    return None


def phi_T_mod_Q_is_zero(T, Q, spf):
    """Точная проверка Q | Phi_T(10) через произведение по делителям T."""
    fac = full_factor(T, spf)
    divs = divisors_from_factor(fac)
    num = 1
    den = 1
    for d in divs:
        mu = mobius_from_factor(T // d, spf)
        if mu == 1:
            num *= 10 ** d - 1
        elif mu == -1:
            den *= 10 ** d - 1
    return (num // den) % Q == 0


# ----------------------------------------------------------------------------
# Фаза D: критерий совпадения сдвигов
# ----------------------------------------------------------------------------
def qr_count_less(x, Q, cap=300000):
    """#{1 <= y < x : (y/Q)=+1} (для простого Q), полным перебором."""
    if x <= 1:
        return 0
    if x > cap:
        raise RuntimeError(f"qr_count_less: x={x} > cap={cap}")
    half = (Q - 1) // 2
    c = 0
    for y in range(1, x):
        if pow(y, half, Q) == 1:
            c += 1
    return c


def shift_arrays_full(P, Q, base, bQ=10):
    """Полные массивы (для T <= 1e5):
       ranksQ[s] = ранг bQ^s mod Q среди QR(Q) (0-based, по возрастанию);
       seqP[s]   = base^s mod P  (множество = {1..T}, т.к. P full);
       match ⟺ ranksQ[s] == seqP[s]-1 для всех s.
       Возвращает (ok, ranksQ, seqP, shiftsQ), где shiftsQ[r] = s для r-го
       по возрастанию элемента QR (это и есть «сдвиги орбиты-1», sorted)."""
    T = P - 1
    seqQ = []
    cur = 1
    for _ in range(T):
        seqQ.append(cur)
        cur = cur * bQ % Q
    order = sorted(seqQ)
    rankmap = {v: i for i, v in enumerate(order)}
    ranksQ = [rankmap[v] for v in seqQ]
    seqP = []
    cur = 1
    for _ in range(T):
        seqP.append(cur)
        cur = cur * base % P
    ok = all(ranksQ[s] == seqP[s] - 1 for s in range(T))
    shiftsQ = [0] * T
    for s, v in enumerate(seqQ):
        shiftsQ[rankmap[v]] = s
    return ok, ranksQ, seqP, shiftsQ


def is_primitive_root(r, P, qs):
    for q in qs:
        if pow(r, (P - 1) // q, P) == 1:
            return False
    return True


def shift_test_incremental(P, Q, qs, base, bQ=10):
    """Инкрементальная проверка ranksQ[s] == base^s mod P - 1, s=0,1,2,...
       С ранним обрывом при первом несовпадении. Возвращает (first_bad, s_checked);
       first_bad = -1 означает полное совпадение (все T позиций).
       base=None -> база задаётся как можно меньшая (см. free_base_test)."""
    T = P - 1
    x = 1
    for s in range(T):
        if s > 0:
            x = x * bQ % Q
        target = pow(base, s, P) - 1
        # rank < x всегда; быстрый отсев
        if target >= max(x, 1):
            return s, s + 1
        if target == 0:
            rk = 0 if x > 1 else 0
            # rank(x)=0 требует ни одного QR < x; проверим честно (x<=10 обычно)
        rk = qr_count_less(x, Q)
        if rk != target:
            return s, s + 1
    return -1, T


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--limit', type=int, default=10 ** 7)
    ap.add_argument('--outdir', default=None)
    ap.add_argument('--quiet', action='store_true')
    args = ap.parse_args()
    verbose = not args.quiet
    outdir = args.outdir or os.path.dirname(os.path.abspath(__file__))
    limit = args.limit

    print(f"=== orbit_pairs_deep: limit={limit} ===", flush=True)
    res = scan(limit, verbose=verbose)
    pairs = res['pairs']
    print(f"scan done: pairs={len(pairs)} cand={res['cand']} "
          f"full_cand={res['full_cand']} rep_cand={res['rep_cand']} "
          f"t_scan={res['t_scan']:.1f}s", flush=True)

    spf = res['spf']
    S = res['S']

    # ---- Фаза C+D по каждой паре -----------------------------------------
    rows = []
    tC0 = time.time()
    fixed_hist = {}
    free_hist = {}
    free_reasons = {}
    for (P, T, qs) in pairs:
        Q = 2 * P - 1
        v2 = (T & -T).bit_length() - 1
        rep16 = solve_rep(Q, 16) if Q % 16 in (1, 9) else None
        rep64 = solve_rep(Q, 64) if Q % 16 in (1, 9) else None
        quartic2 = (pow(2, (Q - 1) // 4, Q) == 1) if Q % 4 == 1 else None
        quartic10 = (pow(10, (Q - 1) // 4, Q) == 1) if Q % 4 == 1 else None
        # критерий сдвигов: fixed база 10^{-1} mod P
        b_inv = pow(10, -1, P)
        fb_fixed, ns_fixed = shift_test_incremental(P, Q, qs, b_inv)
        # free база: r = rho1+1, необходимо r<=10 и primitive root
        rho1 = qr_count_less(10, Q)
        r_cand = rho1 + 1
        reason = ''
        if not (2 <= r_cand <= 10):
            reason = f'r={r_cand} вне 2..10'
            fb_free = 1  # несовпадение уже на s=1
            ns_free = 1
        elif not is_primitive_root(r_cand, P, qs):
            reason = f'r={r_cand} не primitive root'
            fb_free = 1
            ns_free = 1
        else:
            fb_free, ns_free = shift_test_incremental(P, Q, qs, r_cand)
            if fb_free == -1:
                reason = f'MATCH r={r_cand}'
        fixed_hist[fb_fixed] = fixed_hist.get(fb_fixed, 0) + 1
        free_hist[fb_free] = free_hist.get(fb_free, 0) + 1
        free_reasons[reason] = free_reasons.get(reason, 0) + 1
        # точная проверка Phi_T(10) для малых T
        phi_ok = None
        if T <= 5000:
            phi_ok = phi_T_mod_Q_is_zero(T, Q, spf)
        # full reptend Q ?
        q_full = (pow(10, T, Q) == Q - 1)
        rows.append(dict(P=P, Q=Q, T=T, v2=v2, P8=P % 8, Q16=Q % 16,
                         Q40=Q % 40, q5=Q % 5,
                         rep16=(rep16 or ('',)), rep64=(rep64 or ('',)),
                         quartic2=int(bool(quartic2)), quartic10=int(bool(quartic10)),
                         phi_ok=phi_ok, q_full=int(q_full),
                         rho1=rho1, r_cand=r_cand,
                         fixed_bad=fb_fixed, free_bad=fb_free))
    tCD = time.time() - tC0

    # ---- сводки C ----------------------------------------------------------
    n = len(rows)
    rep16_ok = sum(1 for r in rows if r['rep16'] != ('',))
    rep64_ok = sum(1 for r in rows if r['rep64'] != ('',))
    quartic10_ok = sum(1 for r in rows if r['quartic10'] == 1)
    quartic2_ok = sum(1 for r in rows if r['quartic2'] == 1)
    v2_dist = {}
    p8_dist = {}
    q16_dist = {}
    q40_dist = {}
    for r in rows:
        v2_dist[r['v2']] = v2_dist.get(r['v2'], 0) + 1
        p8_dist[r['P8']] = p8_dist.get(r['P8'], 0) + 1
        q16_dist[r['Q16']] = q16_dist.get(r['Q16'], 0) + 1
        q40_dist[r['Q40']] = q40_dist.get(r['Q40'], 0) + 1
    rep16_by_q16 = {}
    for r in rows:
        k = r['Q16']
        rep16_by_q16.setdefault(k, [0, 0])
        rep16_by_q16[k][1] += 1
        if r['rep16'] != ('',):
            rep16_by_q16[k][0] += 1

    # ---- (7,13) полные массивы --------------------------------------------
    ex = None
    if n and rows[0]['P'] == 7:
        P0, Q0 = 7, 13
        ok5, ranks5, seq5, shifts5 = shift_arrays_full(P0, Q0, 5, bQ=10)
        ok10, ranks10, seq10, shifts10 = shift_arrays_full(P0, Q0, 10, bQ=10)
        ex = dict(P=P0, Q=Q0,
                  base5_ok=bool(ok5), ranks_base5=ranks5, seq_base5=seq5,
                  shifts_sorted=shifts5,
                  base10_ok=bool(ok10), ranks_base10=ranks10, seq_base10=seq10)

    # ---- Фаза E: метрики по декадам и подгонка ----------------------------
    decades = sorted(res['dec'].keys())
    dec_rows = []
    cum_cand = cum_full = cum_rep = cum_pairs = 0
    for d in decades:
        c = res['dec'][d]
        cum_cand += c['cand']
        cum_full += c['full']
        cum_rep += c['rep']
        cum_pairs += c['pairs']
        X = 10 ** (d + 1)
        dec_rows.append(dict(decade=f"10^{d}..10^{d+1}", X=X,
                             cand=c['cand'], full=c['full'], rep=c['rep'],
                             pairs=c['pairs'],
                             cum_cand=cum_cand, cum_full=cum_full,
                             cum_rep=cum_rep, cum_pairs=cum_pairs,
                             ratio_pairs_cand=(c['pairs'] / c['cand']) if c['cand'] else None,
                             ratio_full_cand=(c['full'] / c['cand']) if c['cand'] else None,
                             ratio_rep_cand=(c['rep'] / c['cand']) if c['cand'] else None))

    X = limit
    lnX = log(X)

    def li2(x):
        """∫_2^x dt/ln^2 t (асимптотика с поправками)."""
        if x < 10:
            return 0.0
        l = log(x)
        return x / l ** 2 * (1 + 2 / l + 6 / l ** 2 + 24 / l ** 3)

    A_fit = cum_pairs / li2(X) if cum_pairs else None
    A_cand = cum_cand / li2(X) if cum_cand else None
    A_full = res['full_all'] / (X / lnX) if res['full_all'] else None   # ~ ARTIN
    pred = {}
    for XX in (10 ** 8, 10 ** 9, 10 ** 10):
        if A_fit:
            pred[f"pairs_{XX}"] = A_fit * li2(XX)
        if A_cand:
            pred[f"cand_{XX}"] = A_cand * li2(XX)

    metrics = dict(limit=limit, n_pairs=n, n_cand=res['cand'],
                   n_full_all=res['full_all'], n_full_cand=res['full_cand'],
                   n_rep_cand=res['rep_cand'], n_q_full_cand=res['q_full_cand'],
                   n_rep_full_cand=res['rep_full_cand'],
                   mean_phi_full=res['sum_phi_full'] / max(res['full_cand'], 1),
                   mean_phi_repfull=res['sum_phi_repfull'] / max(res['rep_full_cand'], 1),
                   mean_phi_pairs=res['sum_phi_pairs'] / max(len(res['pairs']), 1),
                   double_full=res['double_full'],
                   t_sieve=res['t_sieve'], t_spf=res['t_spf'],
                   t_primes=res['t_primes'], t_scan=res['t_scan'],
                   t_verify=tCD, t_total=res['t_total'] + tCD,
                   rep16_ok=rep16_ok, rep64_ok=rep64_ok,
                   quartic10_ok=quartic10_ok, quartic2_ok=quartic2_ok,
                   v2_dist=v2_dist, p8_dist=p8_dist, q16_dist=q16_dist,
                   q40_dist=q40_dist, rep16_by_q16=rep16_by_q16,
                   fixed_hist=fixed_hist, free_hist=free_hist,
                   free_reasons_short=dict(sorted(free_reasons.items(),
                                                  key=lambda kv: -kv[1])[:10]),
                   A_fit_pairs=A_fit, A_fit_cand=A_cand, A_fit_full=A_full,
                   extrapolation=pred,
                   artin=ARTIN, two_C2=2 * C2,
                   first_pairs=[r['P'] for r in rows[:20]],
                   exam_7_13=ex)

    # ---- запись outputs ----------------------------------------------------
    tsv = os.path.join(outdir, 'orbit_pairs_deep_pairs.tsv')
    with open(tsv, 'w') as f:
        f.write("P\tQ\tT\tv2T\tP%8\tQ%16\tQ%40\trep16_a\trep16_b\t"
                "rep64_a\trep64_b\tquartic2\tquartic10\tphi_ok\tq_full\t"
                "rho1\tr_cand\tfixed_bad\tfree_bad\n")
        for r in rows:
            a16, b16 = (r['rep16'] if r['rep16'] != ('',) else ('', ''))
            a64, b64 = (r['rep64'] if r['rep64'] != ('',) else ('', ''))
            f.write(f"{r['P']}\t{r['Q']}\t{r['T']}\t{r['v2']}\t{r['P8']}\t"
                    f"{r['Q16']}\t{r['Q40']}\t{a16}\t{b16}\t{a64}\t{b64}\t"
                    f"{r['quartic2']}\t{r['quartic10']}\t{r['phi_ok']}\t"
                    f"{r['q_full']}\t{r['rho1']}\t{r['r_cand']}\t"
                    f"{r['fixed_bad']}\t{r['free_bad']}\n")

    jf = os.path.join(outdir, 'orbit_pairs_deep_metrics.json')
    with open(jf, 'w') as f:
        json.dump(metrics, f, indent=1, default=str)

    rf = os.path.join(outdir, 'orbit_pairs_deep_results.txt')
    with open(rf, 'w') as f:
        w = f.write
        w("=" * 78 + "\n")
        w(f"ORBIT_PAIRS_DEEP — стыковочные пары (P full reptend b=10, Q=2P-1, ord_Q(10)=P-1)\n")
        w(f"limit = {limit}; machine: 12 cores; python {sys.version.split()[0]}\n")
        w("=" * 78 + "\n\n")
        w("--- ВРЕМЕНА (сек) ---\n")
        w(f"sieve(2*limit)   : {res['t_sieve']:.2f}\n")
        w(f"spf(limit)       : {res['t_spf']:.2f}\n")
        w(f"primes extract   : {res['t_primes']:.2f}\n")
        w(f"scan loop        : {res['t_scan']:.2f}\n")
        w(f"verify C+D       : {tCD:.2f}\n")
        w(f"TOTAL            : {res['t_total'] + tCD:.2f}\n\n")
        w("--- СЛОИ ---\n")
        w(f"primes P<=limit            : {len(res['primes'])}\n")
        w(f"full reptend P (все простые): {res['full_all']} "
          f"(доля {res['full_all']/len(res['primes']):.4f}; Artin {ARTIN:.4f})\n")
        w(f"candidates (Q=2P-1 prime)  : {res['cand']}\n")
        w(f"  full среди candidates    : {res['full_cand']} "
          f"({res['full_cand']/res['cand']:.4f})\n")
        w(f"  10^(P-1)=1 mod Q (repunit): {res['rep_cand']} "
          f"({res['rep_cand']/res['cand']:.4f})\n")
        w(f"  repunit ∧ full           : {res['rep_full_cand']} "
          f"({res['rep_full_cand']/res['cand']:.4f})\n")
        w(f"  Q full reptend (ord=2T)  : {res['q_full_cand']}\n")
        w(f"ПАРЫ (full ∧ ord_Q=T)      : {n} "
          f"({n/res['cand']:.4f} от candidates)\n")
        w(f"двойные full (P и Q full)  : {len(res['double_full'])} "
          f"первые {res['double_full'][:15]}\n\n")
        w("--- ПО ДЕКАДАМ ---\n")
        w(f"{'декада':>18} {'cand':>6} {'full':>6} {'rep':>6} {'pairs':>6} "
          f"{'p/cand':>8} {'f/cand':>8} {'cum_pairs':>9}\n")
        for d in dec_rows:
            w(f"{d['decade']:>18} {d['cand']:6d} {d['full']:6d} {d['rep']:6d} "
              f"{d['pairs']:6d} {d['ratio_pairs_cand']:8.4f} "
              f"{d['ratio_full_cand']:8.4f} {d['cum_pairs']:9d}\n")
        w("\n--- ВСЕ ПАРЫ (первые 60) ---\n")
        for r in rows[:60]:
            w(f"P={r['P']:>9} Q={r['Q']:>9} T={r['T']:>7} v2={r['v2']} "
              f"P%8={r['P8']} Q%16={r['Q16']} rep16={r['rep16']} "
              f"phi_ok={r['phi_ok']} fixed_bad={r['fixed_bad']} "
              f"free_bad={r['free_bad']}\n")
        if n > 60:
            w(f"... всего {n} пар (полный список — orbit_pairs_deep_pairs.tsv)\n")
        w("\n--- последние 10 пар ---\n")
        for r in rows[-10:]:
            w(f"P={r['P']:>9} Q={r['Q']:>9} T={r['T']:>7} v2={r['v2']} "
              f"P%8={r['P8']} Q%16={r['Q16']}\n")
        w("\n--- РАСПРЕДЕЛЕНИЯ ---\n")
        w(f"v2(P-1): {dict(sorted(v2_dist.items()))}\n")
        w(f"P mod 8 : {dict(sorted(p8_dist.items()))}\n")
        w(f"Q mod 16: {dict(sorted(q16_dist.items()))}\n")
        w(f"Q mod 40: {dict(sorted(q40_dist.items()))}\n")
        w(f"rep16 (Q=a^2+16b^2): {rep16_ok}/{n}\n")
        w(f"rep64 (Q=a^2+64b^2): {rep64_ok}/{n}\n")
        w(f"2 — биквадрат mod Q: {quartic2_ok}/{n}\n")
        w(f"10 — биквадрат mod Q: {quartic10_ok}/{n} (ожидание: 0 — 10^{T/2}=-1!)\n")
        w(f"rep16 по Q mod 16 : {rep16_by_q16}\n")
        w("\n--- КРИТЕРИЙ СДВИГОВ ---\n")
        w(f"fixed r=10^(-1) mod P: гистограмма first_bad (s; -1 = полное совпадение):\n")
        w(f"  {dict(sorted(fixed_hist.items()))}\n")
        w(f"free r=r1+1<=10, primitive root: first_bad:\n")
        w(f"  {dict(sorted(free_hist.items()))}\n")
        w("причины (free):\n")
        for kk, vv in sorted(free_reasons.items(), key=lambda kv: -kv[1])[:12]:
            w(f"  {vv:>6}  {kk}\n")
        if ex:
            w("\n--- ПРИМЕР (7,13) ---\n")
            w(f"база 5 (=10^(-1) mod 7): ranks base5 = {ex['ranks_base5']}\n")
            w(f"                        seq base5   = {ex['seq_base5']}\n")
            w(f"OK(rank==seq-1) = {ex['base5_ok']}\n")
            w(f"система сдвигов (sorted) = {ex['shifts_sorted']}\n")
            w(f"база 10: ranks = {ex['ranks_base10']}, OK = {ex['base10_ok']}\n")
        w("\n--- ЭВРИСТИКА ---\n")
        w(f"cum_pairs={cum_pairs}; A_fit (pairs ~ A*li2(X)) = {A_fit:.4f}\n")
        w(f"A_fit для candidates ~ A*li2(X) = {A_cand:.4f} "
          f"(теор. 2C2 = {2*C2:.4f})\n")
        w(f"A_fit для full reptend ~ A*X/lnX = {A_full:.4f} "
          f"(теор. Artin = {ARTIN:.4f})\n")
        w(f"экстраполяция (pairs = A_fit*li2, cand = A_cand*li2): {pred}\n")
        w(f"разложение плотности: pairs/cand={n/res['cand']:.4f}; "
          f"full/cand={res['full_cand']/res['cand']:.4f}; "
          f"rep/cand={res['rep_cand']/res['cand']:.4f}; "
          f"pairs/(rep∧full)={n/max(res['rep_full_cand'],1):.4f}; "
          f"pairs/full_cand={n/res['full_cand']:.4f}\n")
        w(f"модель P(ord точный | rep∧full) = E[φ(T)/T]: "
          f"факт={n/max(res['rep_full_cand'],1):.4f}; "
          f"среднее φ(T)/T: по rep∧full={res['sum_phi_repfull']/max(res['rep_full_cand'],1):.4f}, "
          f"по full={res['sum_phi_full']/max(res['full_cand'],1):.4f}, "
          f"по парам={res['sum_phi_pairs']/max(n,1):.4f}\n")
    print(f"written: {tsv}\n         {jf}\n         {rf}", flush=True)
    # краткая сводка в stdout
    print(f"SUMMARY: pairs={n}, cand={res['cand']}, full_all={res['full_all']}, "
          f"rep16={rep16_ok}/{n}, quartic10={quartic10_ok}/{n}, "
          f"fixed_hist={dict(sorted(fixed_hist.items()))}, "
          f"free_hist={dict(sorted(free_hist.items()))}")


if __name__ == '__main__':
    main()
