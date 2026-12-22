#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F6 (wnw): чирп-семейство w_n = exp(2*pi*i*(a*n^2 + b*n)/N) и его классификация.

Постановка F6:
  1) N in {7, 11, 13, 16, 31}: для каких a спектр плоский (|X_k| = sqrt(N) для всех k),
     зависимость от gcd(a,N); для чётного N=16 — что происходит, найти условие;
  2) b (0,1, выборочно другие): подтвердить, что влияет только фазой (сдвиг спектра);
  3) связь с Chu (E2: exp(i*pi*n^2/N)) и канонической формулой Zadoff-Chu;
     таблицы "N, a, gcd -> |X| min/max/mean";
  4) для плоских случаев: PSLR периодической автокорреляции (проверка идеальности);
  5) прочие N и полная классификация.

ТОЧНАЯ ТЕОРИЯ (ниже проверяется численно; всё — элементарные суммы Гаусса):

  X_k = sum_{n=0}^{N-1} w_n e^{-2*pi*i*n*k/N};
  R[m] = sum_n w_{n+m} conj(w_n) — периодическая автокорреляция (индексы mod N).

  (T1) R[m] = N * exp(2*pi*i*(a*m^2+b*m)/N), если N | 2*a*m, иначе R[m] = 0.
       Вывод: w_{n+m} conj(w_n) = exp(2*pi*i*(2a*m*n + a*m^2 + b*m)/N); сумма по n
       есть N*[N | 2a*m] (полная геометрическая сумма).

  (T2) Следствие (плоскость). |X|^2 = DFT(R); плоский спектр <=> R[m] = 0 при m != 0
       <=> не существует m in [1, N-1] c N | 2*a*m <=> gcd(2a, N) = 1.
       Для нечётного N: gcd(2a,N) = gcd(a,N), т.е. perfect <=> gcd(a,N) = 1.
       Для чётного N: gcd(2a,N) чётно >= 2 => ПЛОСКОГО СПЕКТРА НЕТ НИ ПРИ КАКИХ a, b.

  (T3) Полная структура ("комб"). Обозначим g = gcd(2a, N) (случай a=0: g = N),
       h = N/g, alpha = a*h mod g. Тогда
           |X_k|^2 = N * G_k,  G_k = sum_{j=0}^{g-1} exp(2*pi*i*(alpha*j^2 + (b-k)*j)/g),
       при этом g | 2*alpha (т.к. g | 2a и g | N => g | 2*a*h), поэтому
           alpha = 0 (g нечётно; всегда для нечётного N)  =>  |X_k| = sqrt(N*g), k == b (mod g);
           alpha = g/2 (g чётно)                          =>  |X_k| = sqrt(N*g), k == b + g/2 (mod g);
       вне указанного класса вычетов |X_k| = 0. Число ненулевых бинов = N/g,
       высота всех ненулевых |X_k| одинакова и равна sqrt(N*g).

  (T4) b — только сдвиг: |X_k(a,b)| = |X_{(k-b) mod N}(a,0)|; значение b не меняет
       ни мультимножество модулей, ни flatness, ни PSLR.

  (T5) PSLR = max_{m != 0} |R[m]| / R[0]: R[0] = N, |R[m]| = N на m, кратных h = N/g.
       При g = 1 ненулевых сайдлобов нет (PSLR ~ 1e-16, машинный нуль);
       при g > 1 сайдлоб m = h даёт ровно PSLR = 1.

  СВЯЗЬ С CHU. chirp(u,N) := exp(i*pi*u*n^2/N) (соглашение проекта, DEFINITIONS_W2):
       |X_k| = sqrt(N) для всех k  <=>  (u*N чётно) и gcd(u,N) = 1.
       F6-семейство с w = exp(2*pi*i*a*n^2/N) = chirp(2a, N) — подсемейство ЧЁТНЫХ u = 2a,
       поэтому для чётного N (g = gcd(u,N) >= 2) perfect невозможен.
       Каноническая нечётная Zadoff-Chu exp(i*pi*u*n*(n+1)/N) при нечётном N совпадает
       с F6(a=b=u*2^{-1} mod N) (n(n+1)/2 = (n^2+n)/2 mod N, 2 обратимо mod N).
       Буквальная форма E2 exp(i*pi*n^2/N) (u=1) — НЕ плоская при нечётном N (нет
       N-периодичности) и плоская при чётном N; это разные стороны критерия (T5-chirp).

Запуск:  python3 ath/research/wnw_chirp_family.py            # всё
         python3 ath/research/wnw_chirp_family.py <часть>    # crit | struct | classes | tables
                                                             # | b | chu | even | pslr
"""

import math
import sys

import numpy as np

MAIN_N = [7, 11, 13, 16, 31]
EXTRA_N = [4, 6, 8, 9, 10, 12, 15, 21, 25, 27, 32, 33, 35, 49, 64]
CROSS_N = sorted(set(MAIN_N) | set(EXTRA_N) | set(range(2, 33)))

TOL = 1e-9           # относительный порог нуля
ALT_TOL = 1e-8       # порог "структура верна"


# --------------------------------------------------------------- утилиты
def w_chirp(N, a, b):
    """w_n = exp(2*pi*i*(a*n^2 + b*n)/N), n = 0..N-1."""
    n = np.arange(N)
    return np.exp(2j * np.pi * ((a * n * n + b * n) % N) / N)


def spec_mag(N, a, b):
    return np.abs(np.fft.fft(w_chirp(N, a, b)))


def g_comb(N, a):
    """g = gcd(2a, N) (gcd(0,N) = N — вырожденный случай чистого тона)."""
    return math.gcd(2 * a, N)


def alpha_comb(N, a):
    g = g_comb(N, a)
    h = N // g
    return (a * h) % g, g, h


def pred_mag(N, a, b):
    """Теоретический |X_k| (T3): sqrt(N*g) на классе вычетов, иначе 0."""
    g = g_comb(N, a)
    alpha = (a * (N // g)) % g
    off = (b if alpha == 0 else b + g // 2) % g
    k = np.arange(N)
    return np.where(k % g == off, math.sqrt(N * g), 0.0)


def is_flat(X, N):
    return float(X.max() - X.min()) < TOL * max(1.0, math.sqrt(N))


def fmt(x, nd=6):
    v = float(x)
    if v != v:
        return "n/a"
    return f"{v:.{nd}g}"


def barrier(title):
    print()
    print("=" * 100)
    print(title)
    print("=" * 100)


# --------------------------------------------------------------- части
def part_crit(Ns):
    barrier("[F6-A] Критерий плоскости: |X_k| = sqrt(N) для всех k  <=>  g = gcd(2a,N) = 1")
    print("    (нечётное N: равносильно gcd(a,N)=1; чётное N: g чётно => никогда)")
    bad = []
    worst_flat = 0.0
    spread_nonflat = float("inf")
    nflat = nnon = 0
    for N in Ns:
        for a in range(N):
            for b in (0, 1):
                X = spec_mag(N, a, b)
                pred = (g_comb(N, a) == 1)
                flat = is_flat(X, N)
                if flat != pred:
                    bad.append((N, a, b, bool(flat), pred))
                if pred:
                    nflat += 1
                    worst_flat = max(worst_flat, float(np.max(np.abs(X - math.sqrt(N)))))
                else:
                    nnon += 1
                    spread_nonflat = min(spread_nonflat, float(X.max() - X.min()))
    print(f"    набор N: {Ns}")
    print(f"    проверено (N, a, b): {nflat + nnon};  расхождений 'факт vs предикат': {len(bad)}")
    for row in bad[:10]:
        print(f"        BAD: N={row[0]} a={row[1]} b={row[2]} flat={row[3]} pred={row[4]}")
    print(f"    плоские случаи: max_k | |X_k| - sqrt(N) | = {worst_flat:.2e}  (n = {nflat})")
    print(f"    не-плоские:     min (max|X| - min|X|)   = {spread_nonflat:.6g}  (n = {nnon})")
    eq_bad = [(N, a) for N in Ns if N % 2 == 1 for a in range(N)
              if (math.gcd(2 * a, N) == 1) != (math.gcd(a, N) == 1)]
    print(f"    нечётные N: эквивалентность gcd(2a,N)=1 <=> gcd(a,N)=1: нарушений = {len(eq_bad)}")


def part_struct(Ns):
    barrier("[F6-B] Полная структура комба: g = gcd(2a,N), h = N/g, alpha = a*h mod g in {0, g/2}")
    print("    |X_k|^2 = N * G_k,  G_k = sum_{j=0}^{g-1} exp(2*pi*i*(alpha*j^2 + (b-k)*j)/g);")
    print("    alpha = 0   =>  |X_k| = sqrt(N*g) при k == b (mod g), иначе 0;")
    print("    alpha = g/2 =>  |X_k| = sqrt(N*g) при k == b + g/2 (mod g), иначе 0.")
    worst_pred = 0.0
    worst_form = 0.0
    bad = []
    ncases = 0
    for N in Ns:
        for a in range(N):
            for b in (0, 1):
                ncases += 1
                X = spec_mag(N, a, b)
                dev = float(np.max(np.abs(X - pred_mag(N, a, b))))
                worst_pred = max(worst_pred, dev)
                if dev > ALT_TOL:
                    bad.append((N, a, b, dev))
                g = g_comb(N, a)
                alpha = (a * (N // g)) % g
                j = np.arange(g)
                k = np.arange(N)
                G = np.exp(2j * np.pi * alpha * j * j / g)[None, :] * \
                    np.exp(2j * np.pi * ((b - k)[:, None] * j[None, :]) / g)
                G = G.sum(axis=1)
                worst_form = max(worst_form, float(np.max(np.abs(np.abs(X) ** 2 - N * G))))
    print(f"    проверено (N, a, b): {ncases}  (N in {Ns})")
    print(f"    max | |X_k| - модель |         = {worst_pred:.2e}  (нарушений > 1e-8: {len(bad)})")
    print(f"    max | |X_k|^2 - N*G_k |        = {worst_form:.2e}")
    bad2 = []
    for N in range(1, 300):
        for a in range(N):
            g = g_comb(N, a)
            alpha = (a * (N // g)) % g
            if (2 * alpha) % g != 0:
                bad2.append((N, a))
    print(f"    лемма g | 2*alpha (N <= 299, все a): нарушений = {len(bad2)}")


def print_table(N, b=0):
    print()
    print(f"    N = {N}:  w_n = exp(2*pi*i*(a*n^2 + {b}*n)/N)")
    hdr = ("    {:>4} {:>7} {:>3} {:>5} {:>5} {:>10} {:>10} {:>10} {:>9} {:>5} {:>11} {:>9}  {}"
           .format("a", "gcd(a,N)", "g", "alpha", "#bin", "min|X|", "max|X|", "mean|X|",
                   "|X_0|", "zero", "PSLR", "dev", "вердикт"))
    print(hdr)
    for a in range(N):
        X = spec_mag(N, a, b)
        g = g_comb(N, a)
        alpha = (a * (N // g)) % g
        nb = N // g
        H = math.sqrt(N * g)
        dev = float(np.max(np.abs(X - pred_mag(N, a, b))))
        zeros = int((X < TOL * max(1.0, float(X.max()))).sum())
        p = pslr_val(N, a, b)
        if g == 1:
            verdict = "FLAT: |X| = sqrt(N)"
        else:
            verdict = f"comb: {nb} bins x {fmt(H)}"
            if alpha != 0:
                verdict += f" (offset b+{g // 2})"
        print("    {:>4} {:>7} {:>3} {:>5} {:>5} {:>10} {:>10} {:>10} {:>9} {:>5} {:>11.3e} {:>9.2e}  {}"
              .format(a, math.gcd(a, N), g, alpha, nb, fmt(X.min()), fmt(X.max()),
                      fmt(X.mean()), fmt(X[0]), zeros, p, dev, verdict))
    flat_as = [a for a in range(N) if g_comb(N, a) == 1]
    if len(flat_as) > 24:
        print(f"    итог: плоских a = {len(flat_as)} ({flat_as[0]}..{flat_as[-1]}, все взаимно простые с N); "
              f"не-плоских: {N - len(flat_as)}")
    else:
        print(f"    итог: плоские a = {flat_as}; не-плоские a = "
              f"{[a for a in range(N) if g_comb(N, a) != 1]}")


def pslr_val(N, a, b):
    """PSLR периодической автокорреляции R[m] = sum_n w_{n+m} conj(w_n)."""
    X = spec_mag(N, a, b)
    R = np.fft.ifft(np.abs(X) ** 2)          # комплексна в общем случае (a=0, b!=0)
    if N <= 1:
        return 0.0
    return float(np.max(np.abs(R[1:])) / abs(R[0]))


def part_classes():
    barrier("[F6-C] Сводные классы для составных N (репродукция таблиц отчёта)")
    print("    (а) Нечётные составные: d = gcd(a,N) -> (#a, N/d бинов, sqrt(N*d)); проверка модели по всем a:")
    for N in [9, 15, 21, 25, 27, 33, 35, 45]:
        cls = {}
        worst = 0.0
        for a in range(N):
            worst = max(worst, float(np.max(np.abs(spec_mag(N, a, 0) - pred_mag(N, a, 0)))))
            cls.setdefault(math.gcd(a, N), []).append(a)
        parts = "; ".join(f"d={d}: {len(xs)} -> {N // d} bins x {fmt(math.sqrt(N * d))}"
                          for d, xs in sorted(cls.items()))
        nflat = sum(1 for a in range(1, N) if math.gcd(a, N) == 1)
        print(f"      N={N:>3}: {parts} | плоских a = {nflat} = phi({N}) | dev <= {worst:.1e}")
    print("    (б) Чётные N <= 128, все a: проверка структуры (носитель-класс, высота sqrt(N*g), нули вне):")
    bad = []
    for N in range(2, 129, 2):
        for a in range(N):
            if float(np.max(np.abs(spec_mag(N, a, 0) - pred_mag(N, a, 0)))) > ALT_TOL:
                bad.append((N, a))
    nflat_even = sum(1 for N in range(2, 129, 2) for a in range(N) if g_comb(N, a) == 1)
    print(f"      нарушений модели: {len(bad)};  плоских (g=1) среди чётных: {nflat_even} (ожидалось 0)")
    print("      примеры классов g = gcd(2a,N) -> (#бинов x высота):")
    for N in [6, 10, 12, 20, 24, 30]:
        cls = {}
        for a in range(N):
            cls.setdefault(g_comb(N, a), []).append(a)
        parts = "; ".join(f"g={g}: {N // g} x {fmt(math.sqrt(N * g))}" for g in sorted(cls))
        print(f"      N={N:>3}: {parts}")


def part_b(Ns):
    barrier("[F6-D] Роль b: только сдвиг, |X_k(a,b)| = |X_{(k-b) mod N}(a,0)|")
    worst = 0.0
    bad = []
    tot = 0
    for N in Ns:
        for a in range(N):
            X0 = spec_mag(N, a, 0)
            for b in range(N):
                tot += 1
                dev = float(np.max(np.abs(spec_mag(N, a, b) - np.roll(X0, b))))
                worst = max(worst, dev)
                if dev > ALT_TOL:
                    bad.append((N, a, b, dev))
    print(f"    проверено (N, a, b): {tot} (b = 0..N-1), N in {Ns};")
    print(f"    max | |X_k(a,b)| - |X_{{(k-b) mod N}}(a,0)| | = {worst:.2e}; нарушений = {len(bad)}")
    print()
    print("    Примеры (|X_k|, первые 8 бинов) — виден циклический сдвиг:")
    for (N, a) in [(7, 1), (11, 4), (13, 2), (16, 1)]:
        print(f"      N={N}, a={a}:")
        for b in (0, 1, 2, 3):
            X = spec_mag(N, a, b)
            tail = " ..." if N > 8 else ""
            print(f"        b={b}: " + " ".join(f"{v:7.4f}" for v in X[:8]) + tail)
    # инвариантность теоретической модели
    badc = []
    for N in Ns:
        for a in range(N):
            P0 = pred_mag(N, a, 0)
            for b in range(N):
                d = float(np.max(np.abs(pred_mag(N, a, b) - np.roll(P0, b))))
                if d > 1e-12:
                    badc.append((N, a, b))
    print(f"    та же инвариантность для модели T3: нарушений = {len(badc)}")


def part_chu():
    barrier("[F6-E] Chu: chirp(u,N) = exp(i*pi*u*n^2/N); F6 = подсемейство чётных u = 2a")
    bad = []
    ncase = 0
    for N in range(2, 49):
        for u in range(0, 4 * N + 1):
            ncase += 1
            X = np.abs(np.fft.fft(np.exp(1j * np.pi * u * np.arange(N) ** 2 / N)))
            flat = is_flat(X, N)
            pred = (u * N % 2 == 0) and (math.gcd(u, N) == 1)
            if flat != pred:
                bad.append((N, u, bool(flat), pred))
    print("    Критерий (суммы Гаусса): chirp(u,N) плоская <=> (u*N чётно) и gcd(u,N)=1.")
    print(f"    проверено (N <= 48, u = 0..4N): {ncase}; нарушений = {len(bad)}")
    for r in bad[:8]:
        print("      BAD:", r)
    print()
    print("    Буквальная форма E2: exp(i*pi*n^2/N) (u=1) для N из набора F6:")
    print("      {:>5} {:>12} {:>12} {:>12} {:>8}".format("N", "min|X|", "max|X|", "|X_0|", "flat"))
    for N in MAIN_N:
        X = np.abs(np.fft.fft(np.exp(1j * np.pi * np.arange(N) ** 2 / N)))
        print("      {:>5} {:>12.6f} {:>12.6f} {:>12.6f} {:>8}".format(
            N, X.min(), X.max(), X[0], str(is_flat(X, N))))
    print()
    print("    Каноническая Zadoff-Chu exp(i*pi*u*n*(n+1)/N) при нечётном N:")
    print("    тождество: = F6(a=b=u*2^{-1} mod N); здесь n(n+1)/2 = (n^2+n)/2 mod N.")
    print("      {:>5} {:>4} {:>6} {:>18} {:>14} {:>14}".format(
        "N", "u", "a=b", "min..max |X|", "dev от sqrt(N)", "dev тождества"))
    for N in [7, 11, 13, 31]:
        for u in (1, 2, 3, 5):
            if math.gcd(u, N) != 1:
                continue
            a = (u * pow(2, -1, N)) % N
            n = np.arange(N)
            w1 = np.exp(1j * np.pi * u * n * (n + 1) / N)
            w2 = np.exp(2j * np.pi * ((a * n * n + a * n) % N) / N)
            X = np.abs(np.fft.fft(w1))
            dev = float(np.max(np.abs(X - math.sqrt(N))))
            dev_id = float(np.max(np.abs(w1 - w2)))
            print("      {:>5} {:>4} {:>6} {:>18} {:>14.2e} {:>14.2e}".format(
                N, u, a, f"{fmt(X.min())} .. {fmt(X.max())}", dev, dev_id))
    print()
    print("    Четыре случая чётности u и N (примеры):")
    print("      {:>4} {:>4} {:>10} {:>10} {:>8}  {:>24}  {}".format(
        "N", "u", "u*N чётн", "gcd(u,N)", "flat", "min..max |X|", "комментарий"))
    cases = [(7, 2, "F6: a=1, gcd(a,N)=1"), (9, 6, "F6: a=3, gcd(a,N)=3"),
             (7, 1, "не N-периодична"), (9, 3, "не N-периодична"),
             (8, 2, "u чётно, g=gcd(u,N)=2"), (12, 2, "u чётно, g=gcd(u,N)=2"),
             (8, 1, "литеральная Chu: gcd=1"), (8, 3, "литеральная Chu: gcd=1"),
             (6, 3, "литеральная Chu: gcd=3")]
    for (N, u, comment) in cases:
        X = np.abs(np.fft.fft(np.exp(1j * np.pi * u * np.arange(N) ** 2 / N)))
        uc = "да" if u * N % 2 == 0 else "нет"
        print("      {:>4} {:>4} {:>10} {:>10} {:>8}  {:>24}  {}".format(
            N, u, uc, math.gcd(u, N), str(is_flat(X, N)),
            f"{X.min():.4f}..{X.max():.4f}", comment))


def part_even():
    barrier("[F6-F] Чётные N: плоского спектра нет; классификация по g = gcd(2a,N)")
    N = 16
    print(f"    N = {N} = 2^4, полная классификация по v2(a) (b-сдвиг опущен, b=0):")
    print("      {:>8} {:>18} {:>4} {:>6} {:>6} {:>10} {:>10}  {}".format(
        "v2(a)", "примеры a", "g", "alpha", "#bin", "высота", "offset", "структура носителя"))
    groups = {}
    for a in range(N):
        key = -1 if a == 0 else ((a & -a).bit_length() - 1)
        groups.setdefault(key, []).append(a)
    for key in sorted(groups):
        xs = groups[key]
        a0 = xs[0]
        g = g_comb(N, a0)
        alpha = (a0 * (N // g)) % g
        off = 0 if alpha == 0 else g // 2
        if key == -1:
            v2s = "a=0"
            note = "чистый тон (одна линия)"
        elif alpha == 0:
            v2s = f"v2={key}"
            note = f"k == b (mod {g})"
        else:
            v2s = f"v2={key}"
            note = f"k == b+{off} (mod {g})"
        exs = "{" + ",".join(str(v) for v in xs) + "}" if len(xs) <= 6 else \
            "{" + ",".join(str(v) for v in xs[:3]) + ",...," + str(xs[-1]) + "}"
        print("      {:>8} {:>18} {:>4} {:>6} {:>6} {:>10} {:>10}  {}".format(
            v2s, exs, g, alpha, N // g, fmt(math.sqrt(N * g)), off, note))
    bad = [a for a in range(N) if is_flat(spec_mag(N, a, 0), N)]
    print(f"    плоских a при N=16: {bad} (ожидалось [] — чётное N)")
    print()
    print("    Степени двойки N=2^e: классы a (a != 0) по v2(a) = f; g = gcd(2a,N):")
    print("      {:>4} {:>3}   {}".format("N", "e", "f: g, число бинов N/g, высота sqrt(N*g)"))
    for Nd in (8, 16, 32, 64):
        e = Nd.bit_length() - 1
        parts = []
        for f in range(0, e):
            g = 2 ** (f + 1) if f <= e - 2 else Nd
            parts.append(f"f={f}: g={g}, {Nd // g} bins, H={fmt(math.sqrt(Nd * g))}")
        print("      {:>4} {:>3}   a=0: g={}, 1 bin, H={};  {}".format(
            Nd, e, Nd, Nd, "; ".join(parts)))
    print()
    mx = max(int((spec_mag(N, a, 0) > TOL * math.sqrt(N)).sum()) for a in range(N))
    print(f"    N=16: максимум ненулевых бинов по всем a = {mx} = N/2 (достигается при g=2, a нечётных)")
    print("    => для чётного N спектр всегда 'комб' с дырами; |X| in {0, sqrt(N*g)}, g чётно.")


def part_pslr():
    barrier("[F6-G] PSLR периодической автокорреляции: 0 (машинный) <=> flat; иначе ровно 1")
    worst = 0.0
    for N in CROSS_N:
        for a in range(N):
            for b in (0, 1):
                X = spec_mag(N, a, b)
                R = np.fft.ifft(np.abs(X) ** 2)
                m = np.arange(N)
                Rf = np.where((2 * a * m) % N == 0,
                              N * np.exp(2j * np.pi * ((a * m * m + b * m) % N) / N), 0.0)
                worst = max(worst, float(np.max(np.abs(R - Rf))))
    print(f"    тождество R[m] (T1): max отклонения численного R от формулы = {worst:.2e} (N in {CROSS_N})")
    fpl, npl = [], []
    for N in CROSS_N:
        for a in range(N):
            p = pslr_val(N, a, 0)
            (fpl if g_comb(N, a) == 1 else npl).append(p)
    print(f"    плоские   (g=1): n = {len(fpl):>4}, max PSLR = {max(fpl):.2e}")
    print(f"    не-плоские     : n = {len(npl):>4}, min PSLR = {min(npl):.15g}, max PSLR = {max(npl):.15g}")
    print("    Примеры плоских:")
    for (N, a) in [(7, 1), (11, 3), (13, 5), (31, 1)]:
        print(f"      N={N:>2}, a={a}: PSLR = {pslr_val(N, a, 0):.2e}")
    print("    Примеры не-плоских:")
    for (N, a) in [(7, 0), (9, 3), (16, 1), (16, 8), (31, 0)]:
        print(f"      N={N:>2}, a={a}: PSLR = {pslr_val(N, a, 0):.15g}, g = {g_comb(N, a)}")


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("crit", "all"):
        part_crit(CROSS_N)
    if which in ("struct", "all"):
        part_struct(CROSS_N)
    if which in ("classes", "all"):
        part_classes()
    if which in ("tables", "all"):
        for N in MAIN_N:
            print_table(N, 0)
    if which in ("b", "all"):
        part_b(MAIN_N + [9, 15])
    if which in ("chu", "all"):
        part_chu()
    if which in ("even", "all"):
        part_even()
    if which in ("pslr", "all"):
        part_pslr()


if __name__ == "__main__":
    main()
