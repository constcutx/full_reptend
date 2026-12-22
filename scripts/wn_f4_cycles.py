#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
WN-F4 extra — расширенная окрестность (swap + 3-цикл) для N=16/32.

Зачем: чистый swap-поиск (wn_f4_search.py) упирается в устойчивые локальные оптимумы
(N=16: спред 0.170474 / SFM 0.999504; N=32: 0.152002 / 0.999759). 3-циклы — чётные
перестановки, недостижимые одним swap; добавление их в окрестность меняет ландшафт.

Методы:
  * mixed steepest descent: за итерацию — полный обход свопов + обход 3-циклов
    (полный для N=16, сэмплированный для N=32); применяется лучший ход;
  * mixed SA (Metropolis, геом. охлаждение) со смесью свопов и 3-циклов от лучших окон.

Артефакты: wn_f4_cycles_results.json (+ обновлённые wn_f4_best_N*.npy, если рекорд побит).
Запуск: python3 ath/research/wn_f4_cycles.py [--smoke]
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wn_f4_search as W   # noqa: E402

SEED0 = 20260913


def build_cycles(N: int, rng, sample: int | None = None):
    """Все (или сэмпл) тройки и оба направления: строки (i,j,k) = new[i]=old[j], new[j]=old[k], new[k]=old[i]."""
    tot = N * (N - 1) * (N - 2) // 6
    if sample is None or sample >= tot:
        comb = np.array(list(itertools.combinations(range(N), 3)), dtype=np.int64)
    else:
        comb = np.stack([np.sort(rng.choice(N, 3, replace=False)) for _ in range(sample)])
    cyc = np.concatenate([comb, comb[:, [0, 2, 1]]], axis=0)
    return cyc


def score_arr(A2, goal):
    if goal == 'sfm':
        return -np.exp(np.mean(np.log(np.maximum(A2, 1e-300)), axis=1)) / np.mean(A2, axis=1)
    if goal == 'spread':
        A = np.sqrt(A2)
        return A.max(axis=1) - A.min(axis=1)
    return A2.max(axis=1)


def cycle_delta(st, cyc):
    P, w = st['P'], st['w']
    i, j, k = cyc[:, 0], cyc[:, 1], cyc[:, 2]
    ai = w[j] - w[i]
    aj = w[k] - w[j]
    ak = w[i] - w[k]
    return ai[:, None] * P[i] + aj[:, None] * P[j] + ak[:, None] * P[k]


def do_cycle(st, i: int, j: int, k: int):
    wi, wj, wk = st['w'][i], st['w'][j], st['w'][k]
    st['X'] = st['X'] + (wj - wi) * st['P'][i] + (wk - wj) * st['P'][j] + (wi - wk) * st['P'][k]
    st['x'][i], st['x'][j], st['x'][k] = st['x'][j], st['x'][k], st['x'][i]
    st['w'][i], st['w'][j], st['w'][k] = wj, wk, wi


def steepest_mixed(st, goal, max_iter, cyc, deadline=None, tol=1e-12, chunk=3000):
    N = st['N']
    I, J = np.triu_indices(N, 1)
    for _ in range(max_iter):
        if deadline is not None and time.monotonic() > deadline:
            break
        # swap-кандидаты
        c = st['w'][I] - st['w'][J]
        dP = st['P'][J] - st['P'][I]
        Xc = st['X'][None, :] + c[:, None] * dP
        A2 = Xc[:, 1:].real ** 2 + Xc[:, 1:].imag ** 2
        s_sw = score_arr(A2, goal)
        ksw = int(np.argmin(s_sw))
        # 3-цикл-кандидаты
        best_s, best_i = None, None
        for a in range(0, len(cyc), chunk):
            sub = cyc[a:a + chunk]
            Xc2 = st['X'][None, :] + cycle_delta(st, sub)
            A2c = Xc2[:, 1:].real ** 2 + Xc2[:, 1:].imag ** 2
            sc = score_arr(A2c, goal)
            k2 = int(np.argmin(sc))
            if best_s is None or sc[k2] < best_s:
                best_s, best_i = float(sc[k2]), a + k2
        cur = W.score_from_X(st['X'], goal)
        if s_sw[ksw] <= best_s and s_sw[ksw] < cur - tol:
            W.do_swap(st, int(I[ksw]), int(J[ksw]))
        elif best_s < cur - tol:
            i, j, k = cyc[best_i]
            do_cycle(st, int(i), int(j), int(k))
        else:
            break
    W.resync(st)
    return st


def anneal_mixed(st, goal, steps, cyc_small, rng, deadline=None, resync_every=2000):
    """Metropolis: 50% своп / 50% 3-цикл; cyc_small — предсэмплированный список троек."""
    N = st['N']
    s0 = W.score_from_X(st['X'], goal)
    meds = []
    for _ in range(150):
        s = None
        if rng.random() < 0.5:
            i, j = (int(v) for v in rng.integers(0, N, 2))
            if i == j:
                continue
            s = W.score_from_X(W.cand_X(st, i, j), goal)
        else:
            row = cyc_small[int(rng.integers(0, len(cyc_small)))]
            dX = cycle_delta(st, row[None, :])
            s = W.score_from_X(st['X'] + dX[0], goal)
        if s is not None:
            meds.append(abs(s - s0))
    med = float(np.median(meds)) if meds else 1.0
    med = max(med, 1e-12)
    T0, Tend = 2.0 * med, 0.02 * med
    alpha = (Tend / T0) ** (1.0 / max(steps - 1, 1))
    T = T0
    cur = s0
    best_s, best_x = cur, st['x'].copy()
    for t in range(steps):
        if deadline is not None and (t & 1023) == 0 and time.monotonic() > deadline:
            break
        if rng.random() < 0.5:
            i, j = (int(v) for v in rng.integers(0, N, 2))
            if i == j:
                T *= alpha
                continue
            s = W.score_from_X(W.cand_X(st, i, j), goal)
            if s - cur <= 0 or rng.random() < math.exp(-(s - cur) / max(T, 1e-300)):
                W.do_swap(st, i, j)
                cur = s
        else:
            row = cyc_small[int(rng.integers(0, len(cyc_small)))]
            i, j, k = int(row[0]), int(row[1]), int(row[2])
            dX = cycle_delta(st, row[None, :])
            s = W.score_from_X(st['X'] + dX[0], goal)
            if s - cur <= 0 or rng.random() < math.exp(-(s - cur) / max(T, 1e-300)):
                do_cycle(st, i, j, k)
                cur = s
        if cur < best_s:
            best_s, best_x = cur, st['x'].copy()
        T *= alpha
        if (t + 1) % resync_every == 0:
            W.resync(st)
            cur = W.score_from_X(st['X'], goal)
    return best_x, best_s


def load_prev_tops(N: int, size=25):
    tops = {'sfm': W.TopList(size, False), 'spread': W.TopList(size, True), 'peak': W.TopList(size, True)}
    p = HERE / 'wn_f4_results.json'
    if p.exists():
        with open(p, encoding='utf-8') as f:
            res = json.load(f)
        st = res.get(f'N{N}', {}).get('search', {}).get('tops', {})
        for g in tops:
            if st.get(g):
                tops[g].load(st[g])
    # страховка: npy-файлы
    for g, name in (('sfm', f'wn_f4_best_N{N}_sfm.npy'), ('spread', f'wn_f4_best_N{N}_spread.npy'),
                    ('peak', f'wn_f4_best_N{N}_peak.npy')):
        q = HERE / name
        if q.exists():
            x = np.load(q)
            if len(x) == N:
                m = W.metrics_perm(x)
                tops[g].offer(x, m['sfm'] if g == 'sfm' else (m['spread'] if g == 'spread' else m['max']), f'npy/{g}')
    return tops


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--smoke', action='store_true')
    ap.add_argument('--seed', type=int, default=SEED0)
    ap.add_argument('--minutes', type=float, default=45.0)
    ap.add_argument('--log', type=str, default=str(HERE / 'wn_f4_cycles_run.txt'))
    args = ap.parse_args()
    log = W.Log(Path(args.log))
    log(f'WN-F4 cycles start: smoke={args.smoke}, seed={args.seed}')
    rng = np.random.default_rng(args.seed + 777)
    t_start = time.monotonic()
    gdead = t_start + args.minutes * 60.0
    res_path = HERE / 'wn_f4_cycles_results.json'
    results = {'seed': args.seed, 'smoke': args.smoke, 'times': {}}
    for N in (16, 32):
        cfg = dict(mixed_restarts=60000, mixed_iters=80, cyc_sample=None,
                   sa_runs=60, sa_steps=20000, cyc_sa=2000)
        if N == 32:
            cfg.update(mixed_restarts=3000, mixed_iters=60, cyc_sample=1500,
                       sa_runs=20, sa_steps=20000, cyc_sa=1500)
        if args.smoke:
            cfg.update(mixed_restarts=200 if N == 16 else 60, mixed_iters=20, cyc_sample=None if N == 16 else 300,
                       sa_runs=2, sa_steps=2000, cyc_sa=200)
        log(f'\n==== N={N}: {cfg}')
        tops = load_prev_tops(N)
        warm = [it['x'] for it in tops['sfm'].items[:5]] + [it['x'] for it in tops['spread'].items[:5]]
        cyc = build_cycles(N, rng, cfg['cyc_sample'])
        log(f'3-циклов в окрестности: {len(cyc)} (N={N})')

        def sink(x, tag):
            m = W.metrics_perm(x)
            tops['sfm'].offer(x, m['sfm'], tag)
            tops['spread'].offer(x, m['spread'], tag)
            tops['peak'].offer(x, m['max'], tag)
            return m

        def bs():
            s = tops['sfm'].items[0]['metrics'] if tops['sfm'].items else {}
            sp = tops['spread'].items[0]['metrics'] if tops['spread'].items else {}
            pk = tops['peak'].items[0]['metrics'] if tops['peak'].items else {}
            return (f"sfm={s.get('sfm', float('nan')):.8f} spread={sp.get('spread', float('nan')):.6f} "
                    f"({sp.get('sfm', float('nan')):.8f}) peak={pk.get('max', float('nan')):.6f}")

        init = {'sfm': tops['sfm'].items[0]['score'] if tops['sfm'].items else None,
                'spread': tops['spread'].items[0]['score'] if tops['spread'].items else None,
                'peak': tops['peak'].items[0]['score'] if tops['peak'].items else None}
        log(f'стартовые рекорды: {bs()}')

        # --- mixed steepest
        t0 = time.monotonic()
        goals = ['sfm', 'spread'] * 4 + ['peak']
        for r in range(cfg['mixed_restarts']):
            if time.monotonic() > min(gdead, t0 + 900):
                log(f'mixed SD: deadline at {r}/{cfg["mixed_restarts"]}')
                break
            if r < len(warm) and r % 3 != 2:
                x0 = warm[r]
            elif r % 4 == 3 and tops['sfm'].items:
                src = (tops['spread'].items[0]['x'] if goals[r % len(goals)] != 'sfm'
                       and tops['spread'].items else tops['sfm'].items[0]['x'])
                x0 = np.array(src, dtype=np.int64)
                for _ in range(int(rng.integers(1, 5))):
                    a, b = (int(v) for v in rng.integers(0, N, 2))
                    if a != b:
                        x0[a], x0[b] = x0[b], x0[a]
            else:
                x0 = rng.permutation(N)
            st = W.make_state(x0)
            steepest_mixed(st, goals[r % len(goals)], cfg['mixed_iters'], cyc,
                           deadline=min(gdead, t0 + 900))
            sink(st['x'].copy(), f'mixsd/{goals[r % len(goals)]}/{r}')
            if (r + 1) % 1000 == 0:
                log(f'mixed SD {r + 1}/{cfg["mixed_restarts"]}: {bs()}')
        dt = time.monotonic() - t0
        log(f'mixed SD done: {dt:.1f}s; {bs()}')
        results.setdefault(f'N{N}', {})['mixed_sd'] = {'seconds': dt, 'bests': bs()}

        # --- mixed SA от лучших
        t0 = time.monotonic()
        seeds = [it['x'] for it in tops['sfm'].items[:4]] + [it['x'] for it in tops['spread'].items[:4]]
        cyc_small = cyc[:cfg['cyc_sa']] if len(cyc) > cfg['cyc_sa'] else cyc
        for r in range(cfg['sa_runs']):
            if time.monotonic() > min(gdead, t0 + 600):
                break
            x0 = seeds[r % len(seeds)]
            goal = 'sfm' if r % 2 == 0 else 'spread'
            st = W.make_state(x0)
            bx, bsc = anneal_mixed(st, goal, cfg['sa_steps'], cyc_small, rng,
                                   deadline=min(gdead, t0 + 600))
            sink(bx, f'mixsa/{goal}/{r}')
            if (r + 1) % 10 == 0:
                log(f'mixed SA {r + 1}/{cfg["sa_runs"]}: {bs()}')
        dt = time.monotonic() - t0
        log(f'mixed SA done: {dt:.1f}s; {bs()}')
        results[f'N{N}']['mixed_sa'] = {'seconds': dt, 'bests': bs()}

        # итог N
        out = {'tops': {g: tops[g].dump() for g in tops},
               'init': init, 'final': bs()}
        improved = {}
        for g, key in (('sfm', 'sfm'), ('spread', 'spread'), ('peak', 'max')):
            if tops[g].items:
                cur = tops[g].items[0]['metrics'][key]
                improved[g] = None if init[g] is None else (
                    (cur > init[g]) if g == 'sfm' else (cur < init[g]))
        out['improved'] = improved
        results[f'N{N}']['summary'] = out
        for g in tops:
            if tops[g].items:
                np.save(HERE / f'wn_f4_best_N{N}_{g}.npy', np.array(tops[g].items[0]['x'], dtype=np.int64))
        log(f'N={N} итог: {bs()}; улучшения: {improved}')

    results['times']['total'] = time.monotonic() - t_start
    with open(res_path, 'w', encoding='utf-8') as f:
        json.dump(W.jf(results), f, ensure_ascii=False, indent=1)
    # слияние с основными артефактами основного скрипта (если рекорды побиты)
    main_res = HERE / 'wn_f4_results.json'
    if main_res.exists():
        try:
            with open(main_res, encoding='utf-8') as f:
                res = json.load(f)
            for N in (16, 32):
                for g in ('sfm', 'spread', 'peak'):
                    merged = W.TopList(25, g != 'sfm')
                    merged.load(res.get(f'N{N}', {}).get('search', {}).get('tops', {}).get(g, []))
                    merged.load(results[f'N{N}']['summary']['tops'].get(g, []))
                    node = res.setdefault(f'N{N}', {}).setdefault('search', {}).setdefault('tops', {})
                    node[g] = merged.dump()
                    if merged.items:
                        np.save(HERE / f'wn_f4_best_N{N}_{g}.npy', np.array(merged.items[0]['x'], dtype=np.int64))
                res.setdefault(f'N{N}', {})['cycles'] = results[f'N{N}']['summary']
            res['cycles_file'] = res_path.name
            with open(main_res, 'w', encoding='utf-8') as f:
                json.dump(W.jf(res), f, ensure_ascii=False, indent=1)
            best = {f'N{N}': res[ f'N{N}' ]['search']['tops'] for N in (16, 32)}
            with open(HERE / 'wn_f4_best_windows.json', 'w', encoding='utf-8') as f:
                json.dump(W.jf(best), f, ensure_ascii=False, indent=1)
            log('основные артефакты обновлены (wn_f4_results.json, wn_f4_best_windows.json)')
        except Exception as e:
            log(f'слияние не удалось: {e}')
    log('артефакты: wn_f4_cycles_results.json (+ wn_f4_best_N*.npy)')
    log.close()


if __name__ == '__main__':
    main()
