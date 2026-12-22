#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
WN-F4 extra — углублённый поиск по целочисленному критерию плоскости:
D(x) = max_d |s*T_d - target|, где T_d = sum_n x_n x_{n+d} (d=1..N-1).

N=16: tau = 877.333... = 10528/12, s=12, target=10528.
N=32: tau = 7600 (целое!), s=1, target=7600. D=0 <=> точная плоскость.

Больше рестартов, чем в основном прогоне (там 3000/4000). Пишет wn_f4_int_extra.json.
Запуск: python3 ath/research/wn_f4_int_extra.py [--smoke]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wn_f4_search as W   # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--smoke', action='store_true')
    ap.add_argument('--minutes', type=float, default=20.0)
    ap.add_argument('--log', type=str, default=str(HERE / 'wn_f4_int_extra_run.txt'))
    ap.add_argument('--seed', type=int, default=20260913)
    args = ap.parse_args()
    log = W.Log(Path(args.log))
    log('WN-F4 int-extra start')
    rng = np.random.default_rng(args.seed + 4242)
    res = {'seed': args.seed, 'times': {}}
    t_all = time.monotonic()
    for N in (16, 32):
        cfg = dict(restarts=40000, iters=250) if N == 16 else dict(restarts=20000, iters=400)
        if args.smoke:
            cfg = dict(restarts=200, iters=60)
        scale, target = (12, 10528) if N == 16 else (1, 7600)
        log(f'N={N}: scale={scale} target={target} restarts={cfg["restarts"]}')
        top = W.TopList(20, True)
        t0 = time.monotonic()
        # тёплые старты: лучшие окна из основного прогона + npy
        warm = []
        p = HERE / 'wn_f4_results.json'
        if p.exists():
            with open(p, encoding='utf-8') as f:
                main = json.load(f)
            for g in ('sfm', 'spread', 'peak'):
                for it in main.get(f'N{N}', {}).get('search', {}).get('tops', {}).get(g, [])[:5]:
                    warm.append(np.array(it['x'], dtype=np.int64))
            it0 = main.get(f'N{N}', {}).get('integer', {}).get('top', [])
            warm += [np.array(it['x'], dtype=np.int64) for it in it0[:5]]
        for r in range(cfg['restarts']):
            if time.monotonic() > min(t_all + args.minutes * 60, t0 + args.minutes * 60):
                log(f'deadline at {r}/{cfg["restarts"]}')
                break
            if r < len(warm):
                x0 = warm[r]
            elif r % 5 == 3 and top.items:
                x0 = np.array(top.items[0]['x'], dtype=np.int64)
                for _ in range(int(rng.integers(1, 5))):
                    a, b = (int(v) for v in rng.integers(0, N, 2))
                    if a != b:
                        x0[a], x0[b] = x0[b], x0[a]
            else:
                x0 = rng.permutation(N)
            bx, bD, T = W.integer_sd(x0, N, scale, target, cfg['iters'])
            top.offer(bx, float(bD), f'int/{r}')
            if (r + 1) % 2000 == 0:
                log(f'  {r + 1}/{cfg["restarts"]}: best D={top.items[0]["score"]:.0f}')
        dt = time.monotonic() - t0
        bx = np.array(top.items[0]['x'], dtype=np.int64)
        T = W.integer_T(bx, N)
        res[f'N{N}'] = {
            'scale': scale, 'target': target, 'restarts': cfg['restarts'], 'iters': cfg['iters'],
            'best_D': float(top.items[0]['score']), 'top': top.dump(),
            'best_T': [int(v) for v in T],
            'best_deficits': [abs(int(scale * v) - target) for v in T],
            'best_metrics': W.metrics_perm(bx),
            'seconds': dt,
        }
        log(f'N={N} done {dt:.1f}s: best D={res[f"N{N}"]["best_D"]:.0f} '
            f'(max|T-tau|={res[f"N{N}"]["best_D"] / scale:.3f})')
    res['times']['total'] = time.monotonic() - t_all
    with open(HERE / 'wn_f4_int_extra.json', 'w', encoding='utf-8') as f:
        json.dump(W.jf(res), f, ensure_ascii=False, indent=1)
    log(f'артефакт: wn_f4_int_extra.json; total {res["times"]["total"]:.1f}s')
    log.close()


if __name__ == '__main__':
    main()
