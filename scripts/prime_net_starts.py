#!/usr/bin/env python3
"""prime_net_starts.py — сравнение стартов {2},{3},{5},{7} (22.12.2026).

Конфигурация — лучшая по времени среди 100%-покрывающих при N=40000:
B=20, L=6, Tmax=200 (см. prime_net_timing.json). Каждый старт — с чистых кэшей.

Запуск: python3 math/research/prime_net_starts.py
Результат: math/research/prime_net_starts.json
"""
from __future__ import annotations

import json
import os
import time

from sympy import primerange

import prime_net_core as core

HERE = os.path.dirname(os.path.abspath(__file__))
N = 40000
B, L, Tmax = 20, 6, 200


def run_cold(start: set[int], max_steps: int = 20):
    core._FAC_N.clear()
    core._FAC_PM1.clear()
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
                      "pct": round(100.0 * len(seen & pset) / len(primes), 2),
                      "time_s": round(time.perf_counter() - ts, 3)})
        if not new:
            break
    total_time = time.perf_counter() - t_all
    orphans = sorted(pset - seen)
    # соседи первого шага — для наглядности, почему старт «сильный/слабый»
    first_nb = sorted(core.neighbours_cfg(get_raw(sorted(start)[0]), B, L, Tmax) - start)
    return {
        "start": sorted(start), "covered": len(seen & pset),
        "pct": round(100.0 * len(seen & pset) / len(primes), 2),
        "num_steps": len(steps), "steps": steps, "time_s": round(total_time, 3),
        "raw_time_s": round(raw_time, 3), "orphans_count": len(orphans),
        "orphans_first30": orphans[:30], "first_step_neighbours_count": len(first_nb),
        "first_step_neighbours": first_nb[:60],
    }


def main():
    print(f"prime_net_starts: N={N}, конфигурация B={B}, L={L}, Tmax={Tmax}")
    out = []
    for s in [{2}, {3}, {5}, {7}]:
        r = run_cold(s)
        out.append(r)
        print(f"\nстарт {r['start']}: покрыто {r['covered']}/{r['start'] and 4203} ({r['pct']}%), "
              f"сирот {r['orphans_count']}, шагов {r['num_steps']}, время {r['time_s']} c "
              f"(raw {r['raw_time_s']} c)")
        print(f"  соседей на шаге 0: {r['first_step_neighbours_count']}; "
              f"первые: {r['first_step_neighbours'][:25]}")
        print("  шаги: " + "; ".join(f"{x['step']}:+{x['new']}={x['covered']}" for x in r["steps"]))
        if r["orphans_count"]:
            print(f"  сироты (первые 30): {r['orphans_first30']}")
    print("\nСводка: " + " | ".join(f"{r['start']}: {r['covered']}/4203 ({r['pct']}%), {r['time_s']}c" for r in out))
    path = os.path.join(HERE, "prime_net_starts.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"N": N, "B": B, "L": L, "Tmax": Tmax, "results": out}, f,
                  ensure_ascii=False, indent=1)
    print(f"JSON: {path}")


if __name__ == "__main__":
    main()
