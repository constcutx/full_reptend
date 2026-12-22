#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Бенчмарк скорости pow(b, p-1, p^2) для p ~ 1e8 (WEIF-2, подготовка).

Сравниваем: builtin pow vs gmpy2.powmod; порядок вложенности циклов.
Не создаёт тяжёлых артефактов, только печатает тайминги.
"""
import time
import numpy as np

try:
    import gmpy2
    HAVE_GMPY2 = True
except ImportError:
    HAVE_GMPY2 = False


def seg_primes(a, b):
    """Простые в [a, b) маленьким сегментным решетом (для теста)."""
    base = int(b ** 0.5) + 1
    s = np.ones(base + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(base ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    bp = np.nonzero(s)[0].tolist()
    s2 = np.ones(b - a, dtype=bool)
    for q in bp:
        st = max(q * q, ((a + q - 1) // q) * q)
        if st < b:
            s2[st - a::q] = False
    return (np.nonzero(s2)[0] + a).tolist()


def bench(name, fn, ps, bases):
    t0 = time.time()
    n = 0
    hits = []
    for b in bases:
        for p in ps:
            if p % b:
                n += 1
                if fn(b, p, p * p) == 1:
                    hits.append((b, p))
    dt = time.time() - t0
    print(f"{name}: {n} проверок за {dt:.3f} c -> {n / dt / 1e6:.2f} M проверок/c "
          f"({dt / n * 1e6:.2f} мкс/проверка), попаданий {len(hits)}")
    return n / dt


def main():
    print("gmpy2:", HAVE_GMPY2)
    ps = seg_primes(10 ** 8 - 500_000, 10 ** 8)
    print(f"простых в сегменте: {len(ps)} (макс p = {max(ps)})")
    ps_small = ps[::5]  # ~ 7-8k простых, без степеней 2
    bases = [2, 3, 5, 6, 7, 10, 11, 12, 13, 14, 18, 20, 22, 23]
    print(f"тест на {len(ps_small)} простых x {len(bases)} баз")
    b1 = bench("builtin pow      ", pow, ps_small, bases)
    if HAVE_GMPY2:
        b2 = bench("gmpy2.powmod     ", lambda b, p, p2: int(gmpy2.powmod(b, p - 1, p2)),
                   ps_small, bases)
        print(f"ускорение gmpy2/builtin: {b2 / b1:.2f}x")
    # оценка полного прогона
    npri = 13 * 5_100_000 + 5_761_455 * 1  # 14 баз (вкл. контроль b=2) до 1e8, грубо
    nother = 15 * 1_200_000
    tot = npri + nother
    print(f"оценка проверок: priority+control ~{npri / 1e6:.1f}M, остальные ~{nother / 1e6:.1f}M, "
          f"итого ~{tot / 1e6:.1f}M")
    print(f"оценка времени 1 процесса: ~{tot / b1 / 3600:.2f} ч "
          f"(при 12 процессах: ~{tot / b1 / 12:.1f} c)")


if __name__ == "__main__":
    main()
