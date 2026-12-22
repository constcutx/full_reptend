#!/usr/bin/env python3
"""prime_net_graph.py — ядро «сети простых» (prime_net): типизированный орграф P → q.

Связь P → q (q — простое) по базам b = 2..B, если период 1/P в базе b
(T = ord_P(b) ≤ Tmax) даёт q каким-либо из способов:

  digit       — q есть цифра периода (q < b);
  sub2        — q есть ПРОСТАЯ ПОДСТРОКА длины 2..L (значение подстроки = q);
  subfactor1  — q есть простой множитель СОСТАВНОЙ цифры периода (4,6,8,9…; q < b);
  subfactor2  — q есть простой множитель составной подстроки длины 2..L;
  rotfactor   — q есть простой множитель вращения полного периода
                (только для T ≤ rot_tmax = 12, как в primes_symmetry.py).

Соответствие со старыми видами (primes_symmetry.neighbours_typed):
  старый 'sub'      = digit ∪ sub2        (простая подстрока длины 1..L, включая цифру)
  старый 'subfactor'= subfactor1 ∪ subfactor2
  старый 'digit'    = digit
  старый 'rotfactor'= rotfactor

Почему разделены sub1/sub2: вопрос задачи 2 — «исключить digit-переходы, когда q —
просто цифра периода (b > q)». Всё, что получено из подстроки длины 1 (digit,
subfactor1), — это «цифровые» переходы (q < b); всё из подстрок длины ≥ 2 или из
вращений — «нетривиальные».

Публичный API:
  build_graph(N, B, L, Tmax, rot_tmax=12)  -> dict (см. ниже), кэш в .agent_cache/prime_net/
  neighbours_typed_v2(P, B, L, Tmax)       -> {q: set(kinds)} для одной вершины
  edges(G, pred)                            -> {(P,q): set(kinds)}
  предикаты видов: has_sub, has_sub2, has_subfactor, has_len1_only, has_nontrivial

Запуск (сводка): python3 math/research/prime_net_graph.py [N=300] [B=20] [L=5] [Tmax=200]
"""
from __future__ import annotations

import math
import os
import pickle
import sys
from collections import defaultdict

from sympy import isprime, primerange

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from primes_closure import period_digits, order_mod  # noqa: E402

ROT_TMAX = 12                                  # вращения считаются при T ≤ ROT_TMAX
KINDS = ("digit", "sub2", "subfactor1", "subfactor2", "rotfactor")
LEN1_KINDS = frozenset({"digit", "subfactor1"})       # «цифровые» (q < b)
NONTRIV_KINDS = frozenset({"sub2", "subfactor2", "rotfactor"})
CACHE_DIR = os.path.abspath(os.path.join(_HERE, "..", "..", ".agent_cache", "prime_net"))


# ----------------------------------------------------------------------------- факторизация
class SmallFactorizer:
    """Разложение n ≤ max_n на простые множители пробными делениями (простые до sqrt(max_n))."""

    def __init__(self, max_n: int):
        lim = int(math.isqrt(max_n)) + 2
        sieve = bytearray(b"\x01") * (lim + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, int(lim ** 0.5) + 1):
            if sieve[i]:
                sieve[i * i::i] = bytes(len(range(i * i, lim + 1, i)))
        self.primes = [i for i in range(2, lim + 1) if sieve[i]]
        self.cache: dict[int, tuple[int, ...]] = {}

    def __call__(self, n: int):
        v = self.cache.get(n)
        if v is not None:
            return v
        m = n
        out = []
        for p in self.primes:
            if p * p > m:
                break
            if m % p == 0:
                out.append(p)
                while m % p == 0:
                    m //= p
        if m > 1:
            out.append(m)
        v = tuple(out)
        self.cache[n] = v
        return v


# ----------------------------------------------------------------------------- вид периода
def add_period(kinds: dict, d: list, b: int, L: int, fac: SmallFactorizer,
               rot_primes: list, rot_tmax: int = ROT_TMAX) -> None:
    """Добавить в kinds[q] виды связи для периода d (цифры 1/P в базе b)."""
    T = len(d)
    # 1) простые цифры периода (q < b)
    for x in d:
        if x >= 2 and isprime(x):
            kinds[int(x)].add("digit")
    # 2) подстроки длины 1..L (без ведущего нуля)
    for i in range(T):
        if d[i] == 0:
            continue
        n = 0
        for j in range(i, min(T, i + L)):
            n = n * b + d[j]
            ln = j - i + 1
            if n < 2:
                continue
            if isprime(n):
                kinds[int(n)].add("digit" if ln == 1 else "sub2")
            else:
                for q in fac(n):
                    kinds[int(q)].add("subfactor1" if ln == 1 else "subfactor2")
    # 3) вращения полного периода (T ≤ rot_tmax): проверяем делимость на простые ≤ N
    if T <= rot_tmax:
        for i in range(T):
            n = 0
            for k in range(T):
                n = n * b + d[(i + k) % T]
            if n > 1:
                for q in rot_primes:
                    if n % q == 0:
                        kinds[q].add("rotfactor")


def neighbours_typed_v2(P: int, B: int, L: int, Tmax: int, rot_tmax: int = ROT_TMAX,
                        N: int | None = None, fac: SmallFactorizer | None = None) -> dict:
    """Типизированные соседи одной вершины P: {q: set(kinds)}.

    N — верхняя граница для q (по умолчанию без ограничения, кроме rot-простых ≤ N).
    """
    if fac is None:
        fac = SmallFactorizer(max(B ** L, 16))
    rot_primes = [int(p) for p in primerange(2, (N if N else 10 ** 6) + 1)] if N else []
    kinds: dict[int, set] = defaultdict(set)
    for b in range(2, B + 1):
        if b % P == 0:
            continue
        d = period_digits(P, b)
        T = len(d)
        if T == 0 or T > Tmax:
            continue
        add_period(kinds, d, b, L, fac, rot_primes, rot_tmax)
    return {int(q): set(k) for q, k in kinds.items() if (N is None or q <= N)}


# ----------------------------------------------------------------------------- граф
def build_graph(N: int = 300, B: int = 20, L: int = 5, Tmax: int = 200,
                rot_tmax: int = ROT_TMAX, use_cache: bool = True) -> dict:
    """Орграф P → q на простых ≤ N по базам 2..B.

    Возвращает dict:
      params : (N,B,L,Tmax,rot_tmax)
      primes : [простые ≤ N]
      kinds  : {P: {q: tuple(sorted(kinds))}}
      bases  : {P: [(b, T), ...]}     — использованные базы (b % P != 0, T ≤ Tmax)
      skipped: {P: [(b, T), ...]}     — базы, выброшенные из-за T > Tmax
    """
    key = f"graph_N{N}_B{B}_L{L}_T{Tmax}_R{rot_tmax}.pkl"
    path = os.path.join(CACHE_DIR, key)
    if use_cache and os.path.isfile(path):
        with open(path, "rb") as fh:
            return pickle.load(fh)

    ps = [int(p) for p in primerange(2, N + 1)]
    fac = SmallFactorizer(max(B ** L, 16))
    kinds, bases, skipped = {}, {}, {}
    for P in ps:
        k: dict[int, set] = defaultdict(set)
        bl, sk = [], []
        for b in range(2, B + 1):
            if b % P == 0:
                continue
            T = order_mod(b, P)
            if T == 0:
                continue
            if T > Tmax:
                sk.append((b, T))
                continue
            d = period_digits(P, b)
            bl.append((b, T))
            add_period(k, d, b, L, fac, ps, rot_tmax)
        kinds[P] = {int(q): tuple(sorted(v)) for q, v in k.items() if q <= N}
        bases[P] = bl
        skipped[P] = sk

    G = {
        "params": {"N": N, "B": B, "L": L, "Tmax": Tmax, "rot_tmax": rot_tmax},
        "primes": ps,
        "kinds": kinds,
        "bases": bases,
        "skipped": skipped,
    }
    os.makedirs(CACHE_DIR, exist_ok=True)
    with open(path, "wb") as fh:
        pickle.dump(G, fh)
    return G


# ----------------------------------------------------------------------------- виды/рёбра
def has_sub(k) -> bool:          # старый вид 'sub' (простая подстрока любой длины)
    return "digit" in k or "sub2" in k


def has_sub2(k) -> bool:         # простая подстрока длины ≥ 2
    return "sub2" in k


def has_subfactor(k) -> bool:    # старый вид 'subfactor'
    return "subfactor1" in k or "subfactor2" in k


def has_subfactor2(k) -> bool:   # множитель подстроки длины ≥ 2
    return "subfactor2" in k


def has_rotfactor(k) -> bool:
    return "rotfactor" in k


def has_len1(k) -> bool:         # есть «цифровое» объяснение (q < b)
    return bool(k & LEN1_KINDS)


def has_nontrivial(k) -> bool:   # есть объяснение НЕ из подстроки длины 1
    return bool(k & NONTRIV_KINDS)


def edges(G: dict, pred=None) -> dict:
    """-> {(P,q): set(kinds)} (только q из ps, т.е. q ≤ N)."""
    out = {}
    for P in G["primes"]:
        for q, k in G["kinds"][P].items():
            ks = set(k)
            if pred is None or pred(ks):
                out[(P, q)] = ks
    return out


def _main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    B = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    L = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    Tmax = int(sys.argv[4]) if len(sys.argv) > 4 else 200
    G = build_graph(N, B, L, Tmax)
    ps = G["primes"]
    E = edges(G)
    used = sum(len(v) for v in G["bases"].values())
    skip = sum(len(v) for v in G["skipped"].values())
    print(f"prime_net_graph: N={N} ({len(ps)} простых), B={B}, L={L}, Tmax={Tmax}")
    print(f"  пар (P,b): {len(ps)*(B-1)}, использовано {used}, пропущено T>Tmax: {skip}")
    print(f"  типизированных рёбер (P,q): {len(E)}; вершин: {len(ps)}")
    from collections import Counter
    c = Counter()
    for k in E.values():
        c.update(k)
    print("  рёбер с видом:", dict(sorted(c.items())))
    print(f"  кэш: {CACHE_DIR}")


if __name__ == "__main__":
    _main()
