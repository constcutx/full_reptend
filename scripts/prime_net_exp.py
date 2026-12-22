#!/usr/bin/env python3
"""prime_net_exp.py — расширенные эксперименты «сети простых» (22.12.2026).

Задача 1-2,5: N=40000, сетка конфигураций (Tmax ∈ {120,200}) × (B ∈ {20,30}) × (L ∈ {5,6}),
старт {7}; для каждой конфигурации — время (сек), покрытие по шагам, число и первые 30 «сирот».

Запуск:
    python3 math/research/prime_net_exp.py                # вся сетка, N=40000
    python3 math/research/prime_net_exp.py 40000 8        # N и число конфигураций (по умолчанию 8)
Результат: math/research/prime_net_exp_grid.json (+ печать таблиц).
"""
from __future__ import annotations

import json
import os
import sys
import time
from itertools import product

from sympy import primerange

import prime_net_core as core

HERE = os.path.dirname(os.path.abspath(__file__))


def run_bfs(B: int, L: int, Tmax: int, N: int, start: set[int], max_steps: int = 20):
    """BFS из start по соседям (B,L,Tmax); сырые данные кэшируются в пределах запуска."""
    primes = list(primerange(2, N + 1))
    pset = set(primes)
    raw_cache: dict[int, list] = {}
    raw_time = 0.0

    def get_raw(P: int):
        nonlocal raw_time
        raw = raw_cache.get(P)
        if raw is None:
            t0 = time.perf_counter()
            raw = core.raw_bases(P, Bmax=30, Lmax=6, Tmax=200, N=N)
            raw_time += time.perf_counter() - t0
            raw_cache[P] = raw
        return raw

    seen = set(start)
    frontier = set(start)
    step = 0
    steps = []
    t0 = time.perf_counter()
    while frontier and step < max_steps:
        step += 1
        ts = time.perf_counter()
        new = set()
        for P in sorted(frontier):
            raw = get_raw(P)
            nb = core.neighbours_cfg(raw, B, L, Tmax)
            new |= nb - seen
        new &= pset
        seen |= new
        frontier = new
        steps.append({
            "step": step,
            "new": len(new),
            "total": len(seen),
            "covered": len(seen & pset),
            "pct": round(100.0 * len(seen & pset) / len(pset), 2),
            "time_s": round(time.perf_counter() - ts, 3),
        })
        if not new:
            break
    total_time = time.perf_counter() - t0
    orphans = sorted(pset - seen)
    return {
        "B": B, "L": L, "Tmax": Tmax, "N": N, "start": sorted(start),
        "total_primes": len(primes),
        "covered": len(seen & pset),
        "pct": round(100.0 * len(seen & pset) / len(primes), 2),
        "num_steps": len(steps),
        "steps": steps,
        "time_s": round(total_time, 3),
        "raw_time_s": round(raw_time, 3),
        "raw_primes": len(raw_cache),
        "orphans_count": len(orphans),
        "orphans_first30": orphans[:30],
        "orphans": orphans,
    }


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    ncfg = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    combos = [(B, L, Tmax) for Tmax in (120, 200) for B in (20, 30) for L in (5, 6)]
    # «максимальная» конфигурация первой (для наглядности), затем остальные
    combos.sort(key=lambda x: (-(x[0] * x[1] * x[2])))
    if ncfg < len(combos):
        combos = combos[:ncfg]
    results = []
    print(f"prime_net_exp: N={N}, конфигураций={len(combos)}, старт={{7}}")
    header = ("B  L  Tmax | covered/total   pct  | steps | time_s raw_s rawP | orphans")
    print(header)
    print("-" * len(header))
    for B, L, Tmax in combos:
        r = run_bfs(B, L, Tmax, N, {7})
        results.append(r)
        print(f"{B:2d} {L:2d} {Tmax:4d} | {r['covered']:5d}/{r['total_primes']:<5d} {r['pct']:5.1f}% | "
              f"{r['num_steps']:5d} | {r['time_s']:6.2f} {r['raw_time_s']:5.2f} {r['raw_primes']:4d} | "
              f"{r['orphans_count']:5d}  {r['orphans_first30'][:12]}")
    best = max(results, key=lambda r: (r["covered"], -r["time_s"]))
    print(f"\nЛУЧШАЯ: B={best['B']}, L={best['L']}, Tmax={best['Tmax']}: "
          f"покрыто {best['covered']}/{best['total_primes']} ({best['pct']}%), "
          f"сирот {best['orphans_count']}, время {best['time_s']} c")
    print("\nПокрытие по шагам для лучшей конфигурации:")
    for s in best["steps"]:
        print(f"  шаг {s['step']:2d}: новых {s['new']:4d}; всего {s['total']:4d}; "
              f"покрыто {s['covered']:4d} ({s['pct']:5.1f}%); {s['time_s']:6.2f} c")
    out = {"N": N, "results": results,
           "best": {"B": best["B"], "L": best["L"], "Tmax": best["Tmax"]}}
    path = os.path.join(HERE, "prime_net_exp_grid.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(f"\nJSON: {path}")


if __name__ == "__main__":
    main()
