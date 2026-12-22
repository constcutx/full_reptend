#!/usr/bin/env python3
"""prime_net_timing.py — честное время «с нуля» для конфигураций N=40000 (22.12.2026).

В отличие от prime_net_exp.py (где raw-данные и кэш факторизации переиспользуются между
конфигурациями), здесь КАЖДАЯ конфигурация запускается в чистом состоянии:
  * кэши factorint сбрасываются;
  * raw_bases(P) считается только для её Bmax=B, Lmax=L, Tmax=Tmax;
  * BFS — ровно как в primes_closure.py (старт {7}, фильтр q<=N).
Также проверяется, что покрытие совпадает с prime_net_exp_grid.json.

Запуск: python3 math/research/prime_net_timing.py
Результат: math/research/prime_net_timing.json
"""
from __future__ import annotations

import json
import os
import time
from itertools import product

from sympy import primerange

import prime_net_core as core

HERE = os.path.dirname(os.path.abspath(__file__))
N = 40000


def reset_caches():
    core._FAC_N.clear()
    core._FAC_PM1.clear()


def run_cold(B: int, L: int, Tmax: int, start: set[int], max_steps: int = 20):
    reset_caches()
    primes = list(primerange(2, N + 1))
    pset = set(primes)
    raw_cache: dict[int, list] = {}
    raw_time = 0.0

    def get_raw(P):
        nonlocal raw_time
        raw = raw_cache.get(P)
        if raw is None:
            t0 = time.perf_counter()
            raw = core.raw_bases(P, Bmax=B, Lmax=L, Tmax=Tmax, N=N)
            raw_time += time.perf_counter() - t0
            raw_cache[P] = raw
        return raw

    seen = set(start)
    frontier = set(start)
    steps = []
    t_all = time.perf_counter()
    while frontier and len(steps) < max_steps:
        ts = time.perf_counter()
        new = set()
        for P in sorted(frontier):
            nb = core.neighbours_cfg(get_raw(P), B, L, Tmax)
            new |= nb - seen
        new &= pset
        seen |= new
        frontier = new
        steps.append({"step": len(steps) + 1, "new": len(new), "covered": len(seen & pset),
                      "time_s": round(time.perf_counter() - ts, 3)})
        if not new:
            break
    total_time = time.perf_counter() - t_all
    return {
        "B": B, "L": L, "Tmax": Tmax, "covered": len(seen & pset), "pct": round(100.0 * len(seen & pset) / len(primes), 2),
        "num_steps": len(steps), "steps": steps, "time_s": round(total_time, 3),
        "raw_time_s": round(raw_time, 3), "bfs_time_s": round(total_time - raw_time, 3),
        "raw_primes": len(raw_cache), "orphans_count": len(pset - seen),
    }


def main():
    grid_path = os.path.join(HERE, "prime_net_exp_grid.json")
    grid = None
    if os.path.exists(grid_path):
        with open(grid_path, encoding="utf-8") as f:
            grid = json.load(f)
    combos = [(B, L, Tmax) for Tmax in (120, 200) for B in (20, 30) for L in (5, 6)]
    out = []
    print(f"prime_net_timing: N={N}, старт={{7}}, КАЖДАЯ конфигурация с чистых кэшей")
    print("B  L  Tmax | covered  pct   | steps | time_s  raw_s  bfs_s | orphans")
    print("-" * 74)
    for B, L, Tmax in combos:
        r = run_cold(B, L, Tmax, {7})
        if grid is not None:
            g = [x for x in grid["results"] if (x["B"], x["L"], x["Tmax"]) == (B, L, Tmax)]
            if g:
                r["matches_grid"] = (g[0]["covered"] == r["covered"])
        out.append(r)
        print(f"{B:2d} {L:2d} {Tmax:4d} | {r['covered']:5d}  {r['pct']:5.1f}% | {r['num_steps']:5d} | "
              f"{r['time_s']:6.2f} {r['raw_time_s']:6.2f} {r['bfs_time_s']:5.2f} | {r['orphans_count']:4d}"
              + ("" if grid is None else f"  match={r.get('matches_grid')}"))
    full = [r for r in out if r["covered"] == 4203]
    best = min(full, key=lambda r: r["time_s"]) if full else max(out, key=lambda r: r["covered"])
    print(f"\nЛУЧШАЯ по времени среди 100%-покрывающих: B={best['B']}, L={best['L']}, Tmax={best['Tmax']} "
          f"({best['time_s']} c; покрыто {best['covered']}/4203)")
    best_any = min(out, key=lambda r: r["time_s"])
    print(f"Самая быстрая вообще: B={best_any['B']}, L={best_any['L']}, Tmax={best_any['Tmax']} "
          f"({best_any['time_s']} c; покрыто {best_any['covered']}/4203)")
    path = os.path.join(HERE, "prime_net_timing.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"N": N, "results": out,
                   "best_full": {"B": best["B"], "L": best["L"], "Tmax": best["Tmax"]}}, f,
                  ensure_ascii=False, indent=1)
    print(f"JSON: {path}")


if __name__ == "__main__":
    main()
