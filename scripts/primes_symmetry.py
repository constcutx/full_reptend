#!/usr/bin/env python3
"""primes_symmetry.py — проверка СИММЕТРИИ связей между простыми (22.12.2026).

Связь P → q: q появляется в группе простых P (neighbours: digits/substr/factors/rotations)
по базам b=2..B (L, Tmax — как в primes_closure.py).

Вопрос: симметрична ли связь (P→q ⇒ q→P)?
Печатает: число рёбер, долю симметричных, примеры асимметрии; отдельно — без «тривиальных»
маленьких q (2,3,5,7) и отдельно для «сильных» типов связи (subcyclic/substrings — без factors,
которые по построению делители b^T−1).

Запуск: python3 math/research/primes_symmetry.py [N=500] [B=20] [L=5] [Tmax=60]
"""
from __future__ import annotations

import sys
from collections import defaultdict
from sympy import isprime, factorint, primerange

from primes_closure import period_digits, order_mod


def neighbours_typed(P: int, B: int, L: int, Tmax: int):
    """-> dict q -> set of kinds ('digit','sub','subfactor','rotfactor')."""
    kinds: dict[int, set[str]] = defaultdict(set)
    for b in range(2, B + 1):
        if b % P == 0:
            continue
        d = period_digits(P, b)
        T = len(d)
        if T == 0 or T > Tmax:
            continue
        for x in d:
            if x >= 2 and isprime(x):
                kinds[int(x)].add("digit")
        for i in range(T):
            if d[i] == 0:
                continue
            n = 0
            for j in range(i, min(T, i + L)):
                n = n * b + d[j]
                if n < 2:
                    continue
                if isprime(n):
                    kinds[int(n)].add("sub")
                else:
                    for q in factorint(n):
                        if q != n:
                            kinds[int(q)].add("subfactor")
        if T <= 12:
            for i in range(T):
                n = 0
                for k in range(T):
                    n = n * b + d[(i + k) % T]
                if n > 1:
                    for q in factorint(n):
                        kinds[int(q)].add("rotfactor")
    return kinds


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    B = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    L = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    Tmax = int(sys.argv[4]) if len(sys.argv) > 4 else 60

    ps = list(primerange(2, N + 1))
    print(f"primes_symmetry: N={N} ({len(ps)} простых), B={B}, L={L}, Tmax={Tmax}")

    nb: dict[int, dict[int, set[str]]] = {}
    for P in ps:
        nb[P] = neighbours_typed(P, B, L, Tmax)

    edges = {(P, q) for P in ps for q in nb[P] if q in set(ps)}
    sym = {(P, q) for (P, q) in edges if (q, P) in edges}
    print(f"\nВСЕ связи (внутри ps): {len(edges)}; симметричных пар: {len(sym)} "
          f"({len(sym)/max(1,len(edges)):.1%})")

    # без тривиальных q (2,3,5,7)
    triv = {2, 3, 5, 7}
    e2 = {(P, q) for (P, q) in edges if q not in triv}
    s2 = {(P, q) for (P, q) in e2 if (q, P) in edges}
    print(f"без тривиальных q∈{{2,3,5,7}}: {len(e2)}; симметричных {len(s2)} ({len(s2)/max(1,len(e2)):.1%})")

    # только «сильные» (sub / subfactor), без digit и rotfactor
    e3 = {(P, q) for P in ps for q in nb[P] if q in set(ps) and (nb[P][q] & {"sub", "subfactor"})}
    s3 = {(P, q) for (P, q) in e3 if (q, P) in edges}
    print(f"только sub/subfactor: {len(e3)}; из них обратная связь есть: {len(s3)} ({len(s3)/max(1,len(e3)):.1%})")

    # примеры асимметрии (без тривиальных)
    asym = sorted(e2 - s2)
    print(f"\nпримеры асимметрии (P→q, q→P нет): {len(asym)}")
    for (P, q) in asym[:40]:
        print(f"  {P} → {q}  kinds={sorted(nb[P][q])}   (обратно: {'есть' if (q, P) in edges else 'нет'})")

    # симметричные примеры
    print("\nпримеры симметричных (без тривиальных):")
    for (P, q) in sorted(s2)[:30]:
        print(f"  {P} ↔ {q}  kinds(P→q)={sorted(nb[P][q])} kinds(q→P)={sorted(nb[q][P])}")

    # степень вершин: сколько связей
    deg = defaultdict(int)
    for (P, q) in edges:
        deg[P] += 1
    top = sorted(deg.items(), key=lambda kv: -kv[1])[:15]
    print("\nтоп по числу исходящих связей:", top)


if __name__ == "__main__":
    main()
