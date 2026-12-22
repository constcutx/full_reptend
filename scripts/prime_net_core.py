#!/usr/bin/env python3
"""prime_net_core.py — общее ядро расширенных экспериментов «сети простых» (22.12.2026).

Содержит:
  * order_mod / period_digits (совместимые с primes_closure.py, но с кэшем факторизации P-1);
  * RawData: «сырые» соседи P по всем базам b=2..Bmax, разложенные по длине подстроки (1..Lmax)
    и по T, — чтобы одну и ту же работу переиспользовать для конфигураций
    (B, L, Tmax) без повторного factorint;
  * neighbours_cfg(P, raw, B, L, Tmax) — соседи ровно по правилам primes_closure.neighbours
    (digits + substrings/factors длины <= L + factors вращений при T <= 12), отфильтрованные <= N.

ВАЖНО: фильтрация q <= N выполняется сразу (для покрытия нужны только простые <= N);
на семантику BFS это не влияет, т.к. primes_closure.main тоже отбрасывает q > N.
"""
from __future__ import annotations

from sympy import isprime, factorint

# --- кэши факторизации (общие на процесс) -----------------------------------
_FAC_PM1: dict[int, tuple[int, ...]] = {}     # P-1 -> простые делители
_FAC_N: dict[int, tuple[int, ...]] = {}       # n -> простые делители (для подстрок)
_FAC_N_CAP = 800_000


def factor_keys(n: int) -> tuple[int, ...]:
    """Простые делители n (кэш с ограничением размера)."""
    r = _FAC_N.get(n)
    if r is None:
        r = tuple(int(q) for q in factorint(n).keys())
        if len(_FAC_N) < _FAC_N_CAP:
            _FAC_N[n] = r
    return r


def _pm1_keys(P: int) -> tuple[int, ...]:
    r = _FAC_PM1.get(P)
    if r is None:
        r = tuple(int(q) for q in factorint(P - 1).keys())
        _FAC_PM1[P] = r
    return r


def order_mod(a: int, P: int) -> int:
    """ord_P(a); 0 если a % P == 0 (P простое). Совпадает с primes_closure.order_mod."""
    a %= P
    if a == 0:
        return 0
    o = P - 1
    for q in _pm1_keys(P):
        while o % q == 0 and pow(a, o // q, P) == 1:
            o //= q
    return o


def period_digits_T(P: int, b: int, T: int) -> list[int]:
    """Цифры периода 1/P в базе b длины T = ord_P(b) (T передаётся, чтобы не считать дважды)."""
    r = 1
    d = []
    for _ in range(T):
        r *= b
        d.append(r // P)
        r %= P
    return d


def period_digits(P: int, b: int) -> list[int]:
    T = order_mod(b, P)
    if T == 0:
        return []
    return period_digits_T(P, b, T)


# --- сырые данные по P ------------------------------------------------------
# Формат элемента raw(P): dict с ключами
#   'bases': list of tuples (b, T, digits_set, sub_list, rot_set)
#       digits_set — простые цифры периода (отфильтрованы <= N);
#       sub_list[k] (k=1..Lmax) — простые значения/простые множители подстрок длины k (<= N);
#       rot_set — простые множители всех вращений (только если T <= 12; <= N).
# При N=None фильтрация не делается (нужна для механизмных проверок).


def raw_bases(P: int, Bmax: int = 30, Lmax: int = 6, Tmax: int = 200, N: int | None = None):
    """Сырые соседи P по базам b=2..Bmax. Возвращает список кортежей (b, T, digits, sub_list, rot)."""
    out = []
    for b in range(2, Bmax + 1):
        if b % P == 0:
            continue
        T = order_mod(b, P)
        if T == 0 or T > Tmax:
            continue
        d = period_digits_T(P, b, T)
        # digits
        digits = set()
        for x in d:
            if x >= 2 and isprime(x) and (N is None or x <= N):
                digits.add(int(x))
        # substrings length 1..min(Lmax,T) + factors
        sub = [set() for _ in range(Lmax + 1)]
        for i in range(T):
            if d[i] == 0:
                continue
            n = 0
            for j in range(i, min(T, i + Lmax)):
                n = n * b + d[j]
                k = j - i + 1
                if n < 2:
                    continue
                if isprime(n):
                    if N is None or n <= N:
                        sub[k].add(int(n))
                else:
                    for q in factor_keys(n):
                        if N is None or q <= N:
                            sub[k].add(int(q))
        # rotations (full period numbers) — как в primes_closure: только T <= 12
        rot = set()
        if T <= 12:
            for i in range(T):
                n = 0
                for k in range(T):
                    n = n * b + d[(i + k) % T]
                if n > 1:
                    for q in factor_keys(n):
                        if N is None or q <= N:
                            rot.add(int(q))
        out.append((b, T, digits, sub, rot))
    return out


def neighbours_cfg(raw, B: int, L: int, Tmax: int) -> set[int]:
    """Соседи по конфигурации (B, L, Tmax) из заранее посчитанных raw-данных."""
    res: set[int] = set()
    for b, T, digits, sub, rot in raw:
        if b > B or T > Tmax:
            continue
        res |= digits
        for k in range(1, min(L, len(sub) - 1) + 1):
            res |= sub[k]
        res |= rot
    return res


def neighbours_direct(P: int, B: int, L: int, Tmax: int, N: int | None = None) -> set[int]:
    """Прямой пересчёт соседей (для проверок/механизма)."""
    return neighbours_cfg(raw_bases(P, Bmax=B, Lmax=L, Tmax=Tmax, N=N), B, L, Tmax)
