#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E5 (wnw): КАТАЛОГ СЕМЕЙСТВ ПЛОСКОСПЕКТРАЛЬНЫХ ПОСЛЕДОВАТЕЛЬНОСТЕЙ МАЛЫХ ДЛИН.

Семейства (N — длина последовательности = длина ДПФ):
  1) m-последовательности ±1: N = 2^m - 1 (m = 3..6 -> 7, 15, 31, 63);
     примитивные трёхчлены x^m + x^a + 1 (LFSR Фибоначчи);
     проверяем r(0) = N, r(tau) = -1 (tau != 0), |X_k|^2 = N+1 (k != 0).
  2) Лежандр ±1 (chi(n), n = 1..p-1):
     (a) «период p»: chi(0) = 0 — заявлено |X_k| = sqrt(p) (k != 0), X_0 = 0;
     (b) «длина N = p-1» (буквальная формулировка постановки) — проверяем численно.
  3) QR-индикатор 0/1 (те же p):
     (a) литеральный: w_n = 1[chi(n) = +1], n = 1..p-1, w_0 = 0;
     (b) нормированный (1 + chi)/2, центрирование -> chi/2: заявлено |X_k| = sqrt(p)/2.
  4) Chu: (a) литеральная форма exp(i*pi*n^2/N);
     (b) стандартная Zadoff-Chu: n^2 для чётных N, n(n+1) для нечётных;
     (c) вспомогательно exp(2*pi*i*n^2/N) (для нечётных N).
  5) Frank-Zadoff: N = m^2 (4, 9, 16, 25), s_{km+l} = exp(2*pi*i*k*l/m).
  6) Контроли: «пила» (градиент) 2n/(N-1) - 1 и случайная перестановка (5 seeds).

Метрики (X = np.fft.fft(w); все — по k = 1..N-1, DC отдельно):
  min/max/mean |X_k|; SFM = exp(mean log|X_k|^2) / mean|X_k|^2
  (= 1 <=> const |X|; = 0 при нуле среди |X_k|);
  PSLR = max_{tau!=0} |r(tau)| / r(0), r = ifft(|X|^2) — периодическая АКФ;
  max|X|/mean|X| (peak-to-mean); |X_0|.

Запуск: python3 ath/research/wnw_families_catalog.py
Только numpy; всё детерминировано (seeds фиксированы).
"""
import math

import numpy as np

SEEDS = (101, 102, 103, 104, 105)
MASTER_N = (4, 5, 7, 8, 9, 11, 13, 15, 16, 25, 27, 31, 32, 63)
MSEQ_M = (3, 4, 5, 6)
LEG_P = (5, 7, 11, 13, 31)
LEG_P_EXTRA = (17,)                      # [extra]: N = 16 — перемычка с осн. списком
CHU_N = (4, 5, 7, 8, 11, 13, 16, 25, 27, 31, 32)
FZ_M = (2, 3, 4, 5)


def fm(x, nd=5):
    if x is None:
        return "n/a"
    x = float(x)
    if math.isnan(x):
        return "n/a"
    return f"{x:.{nd}g}"


def metrics(w, tol_rel=1e-9):
    """Метрики спектра последовательности w по k = 1..N-1 (DC — отдельно)."""
    w = np.asarray(w)
    if not np.iscomplexobj(w):
        w = w.astype(float)
    X = np.fft.fft(w)
    a = np.abs(X)
    an = a[1:]
    M = float(a.max())
    tol = tol_rel * max(1.0, M)
    zeros = int((an < tol).sum())
    if zeros:
        sfm = 0.0
    else:
        p2 = an ** 2
        sfm = float(np.exp(np.mean(np.log(p2))) / np.mean(p2))
    r = np.fft.ifft(np.abs(X) ** 2).real
    r0 = float(r[0])
    return dict(mn=float(an.min()), mx=float(an.max()), mean=float(an.mean()),
                sfm=sfm, pslr=float(np.abs(r[1:]).max() / r0),
                ptm=float(an.max() / an.mean()), dc=float(a[0]),
                zeros=zeros, nfreq=int(an.size), r0=r0)


# ------------------------------------------------------------------ семейства
def primitive_trinomial(m):
    """Наименьший a: x^m + x^a + 1 примитивен (первый возврат LFSR = 2^m - 1)."""
    N = (1 << m) - 1
    for a in range(1, m):
        state = 1
        taps = (1 << 0) | (1 << a)
        period = None
        for t in range(1, N + 1):
            fb = bin(state & taps).count("1") & 1
            state = (state >> 1) | (fb << (m - 1))
            if state == 1:
                period = t
                break
        if period == N:
            return a
    return None


def mseq(m):
    """±1 m-последовательность длины N = 2^m - 1; +1 <=> бит 0."""
    a = primitive_trinomial(m)
    if a is None:
        raise RuntimeError(f"нет примитивного трёхчлена для m={m}")
    N = (1 << m) - 1
    state = 1
    taps = (1 << 0) | (1 << a)
    bits = []
    for _ in range(N):
        bits.append(state & 1)
        fb = bin(state & taps).count("1") & 1
        state = (state >> 1) | (fb << (m - 1))
    return np.array([1.0 - 2.0 * b for b in bits]), a


def legendre_chi(p):
    """Символ Лежандра chi(n), n = 0..p-1 (chi(0) = 0, значения ±1)."""
    ch = np.zeros(p)
    for n in range(1, p):
        ch[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return ch


def qr_strict(p):
    """Литеральный 0/1 индикатор QR: w_n = 1[chi(n)=+1] (n=1..p-1), w_0 = 0."""
    ch = legendre_chi(p)
    w = (ch == 1).astype(float)
    w[0] = 0.0
    return w


def qr_full_centered(p):
    """(1 + chi)/2 с центрированием -> chi/2 (нулевая средняя)."""
    return legendre_chi(p) / 2.0


def chu_lit(N):
    n = np.arange(N)
    return np.exp(1j * np.pi * n * n / N)


def chu_std(N):
    """Стандартная Zadoff-Chu: n^2 при чётном N; n(n+1) при нечётном."""
    n = np.arange(N)
    if N % 2 == 0:
        return np.exp(1j * np.pi * n * n / N)
    return np.exp(1j * np.pi * n * (n + 1) / N)


def chu_2pi(N):
    n = np.arange(N)
    return np.exp(2j * np.pi * n * n / N)


def chu_nn1(N):
    n = np.arange(N)
    return np.exp(1j * np.pi * n * (n + 1) / N)


def frank_zadoff(m):
    """N = m^2, s_{km+l} = exp(2*pi*i*k*l/m), k,l = 0..m-1."""
    N = m * m
    w = np.empty(N, dtype=complex)
    for k in range(m):
        for l in range(m):
            w[k * m + l] = np.exp(2j * np.pi * k * l / m)
    return w


def sawtooth(N):
    if N == 1:
        return np.ones(1)
    return 2.0 * np.arange(N) / (N - 1) - 1.0


def randperm(N, seed):
    rng = np.random.default_rng(seed)
    return 2.0 * rng.permutation(N) / (N - 1) - 1.0


# ------------------------------------------------------------------ печать
def fmt_sd(m, key):
    return f"{fm(m[key])}±{fm(m['sd_' + key], 2)}"


def print_table(title, rows, sd_keys=()):
    print(f"\n#### {title}\n")
    print("| Семейство | N | Параметры | min\\|X\\| | max\\|X\\| | mean\\|X\\| | SFM | PSLR | "
          "max/mean | \\|X_0\\| | Примечание |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for fam, N, par, m, note in rows:
        sfm = fmt_sd(m, "sfm") if "sd_sfm" in m else fm(m["sfm"])
        pslr = fmt_sd(m, "pslr") if "sd_pslr" in m else fm(m["pslr"])
        print(f"| {fam} | {N} | {par} | {fm(m['mn'])} | {fm(m['mx'])} | {fm(m['mean'])} | "
              f"{sfm} | {pslr} | {fm(m['ptm'])} | {fm(m['dc'])} | {note} |")


def dev_all(w, target):
    a = np.abs(np.fft.fft(np.asarray(w)))
    return float(np.max(np.abs(a - target)))


def dev_nonzero(w, target):
    a = np.abs(np.fft.fft(np.asarray(w)))[1:]
    return float(np.max(np.abs(a - target)))


def main():
    print("=" * 100)
    print("E5: КАТАЛОГ СЕМЕЙСТВ ПЛОСКОСПЕКТРАЛЬНЫХ ПОСЛЕДОВАТЕЛЬНОСТЕЙ МАЛЫХ ДЛИН")
    print("=" * 100)

    # ---------------------------------------------------------------- каталог
    rows_mseq, rows_legqr, rows_chufz, rows_ctrl = [], [], [], []

    for m in MSEQ_M:
        w, a = mseq(m)
        N = (1 << m) - 1
        rows_mseq.append((f"m-последовательность (±1)", N, f"m={m}, x^{m}+x^{a}+1",
                          metrics(w), "точно: const √(N+1) при k≠0"))

    for p in LEG_P + LEG_P_EXTRA:
        tag = " [extra]" if p in LEG_P_EXTRA else ""
        rows_legqr.append((f"Лежандр χ (±1), период p{tag}", p, f"p={p}",
                           metrics(legendre_chi(p)), "точно: const √p при k≠0; X_0=0"))
        note_qs = ("константа √(p+1)/2 (не √p/2)" if p % 4 == 3
                   else "2 значения (√p∓1)/2")
        rows_legqr.append((f"QR 0/1 литеральный{tag}", p, f"p={p}, w_0=0",
                           metrics(qr_strict(p)), note_qs))
        rows_legqr.append((f"QR центрированный χ/2{tag}", p, f"p={p}",
                           metrics(qr_full_centered(p)), "точно: const √p/2 при k≠0"))

    for N in CHU_N:
        note_lit = ("чётное N: литеральная форма точна" if N % 2 == 0
                    else "НЕ плоская (буквальная форма)")
        rows_chufz.append((f"Chu, литеральная e^(iπn²/N)", N, f"N={N}",
                           metrics(chu_lit(N)), note_lit))
        par_std = f"N={N}" if N % 2 == 0 else f"N={N}, πn(n+1)/N"
        rows_chufz.append((f"Chu, стандартная Zadoff–Chu", N, par_std,
                           metrics(chu_std(N)), "точно: const √N (все k)"))

    for m in FZ_M:
        N = m * m
        rows_chufz.append((f"Frank–Zadoff", N, f"m={m}", metrics(frank_zadoff(m)),
                           "точно: const √N (все k); r(τ≠0)=0"))

    for N in MASTER_N:
        rows_ctrl.append((f"пила (градиент)", N, "2n/(N−1)−1",
                          metrics(sawtooth(N)), "контроль (заведомо не плоская)"))
    for N in MASTER_N:
        ms = [metrics(randperm(N, s)) for s in SEEDS]
        agg = {}
        for key in ("mn", "mx", "mean", "sfm", "pslr", "ptm", "dc"):
            vals = np.array([mm[key] for mm in ms], float)
            agg[key] = float(vals.mean())
            agg["sd_" + key] = float(vals.std())
        rows_ctrl.append((f"случайная перестановка", N, f"5 seeds {SEEDS}", agg,
                          "шумовой эталон e^(−γ)≈0.5615"))

    print("\n## 2. КАТАЛОГ: таблицы «семейство × N × метрики»")
    print_table("m-последовательности (±1), N = 2^m−1", rows_mseq)
    print_table("Лежандр и QR-индикатор (простые p; [extra] p=17)", rows_legqr)
    print_table("Chu и Frank–Zadoff (комплексные)", rows_chufz)
    print_table("Контроли (вещественные окна)", rows_ctrl, sd_keys=("sfm", "pslr"))

    # ---------------------------------------------------------------- проверки
    print("\n## 3. Проверка заявленных формул")
    print("\n### 3.1. m-последовательности: r(0)=N, r(τ)=−1, |X_k|²=N+1 (k≠0)\n")
    print("| m | N | полином | #(+1) | #(−1) | r(0) | max\\|r(τ)+1\\| | "
          "max\\|\\|X_k\\|²−(N+1)\\| | \\|X_0\\| | PSLR | 1/N |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for m in MSEQ_M:
        w, a = mseq(m)
        N = (1 << m) - 1
        X = np.fft.fft(w)
        r = np.fft.ifft(np.abs(X) ** 2).real
        met = metrics(w)
        print(f"| {m} | {N} | x^{m}+x^{a}+1 | {int((w > 0).sum())} | {int((w < 0).sum())} | "
              f"{fm(met['r0'])} | {fm(np.max(np.abs(r[1:] + 1.0)), 2)} | "
              f"{fm(np.max(np.abs(np.abs(X[1:]) ** 2 - (N + 1))), 2)} | {fm(met['dc'])} | "
              f"{fm(met['pslr'])} | {fm(1.0 / N)} |")

    print("\n### 3.2. Лежандр ±1\n")
    print("(a) период p (χ(0)=0) — заявлено |X_k| = √p (k≠0):\n")
    print("| p | max\\|\\|X_k\\|−√p\\| (k≠0) | \\|X_0\\| | SFM | PSLR | 1/(p−1) |")
    print("|---|---|---|---|---|---|")
    for p in LEG_P + LEG_P_EXTRA:
        tag = " [extra]" if p in LEG_P_EXTRA else ""
        met = metrics(legendre_chi(p))
        print(f"| {p}{tag} | {fm(dev_nonzero(legendre_chi(p), math.sqrt(p)), 2)} | "
              f"{fm(met['dc'], 2)} | {fm(met['sfm'])} | {fm(met['pslr'])} | {fm(1.0 / (p - 1))} |")
    print("\n(b) длина N = p−1 (буквальная формулировка) — заявлено |X_k| = √p:\n")
    print("| p | N=p−1 | min\\|X\\| | max\\|X\\| | mean\\|X\\| | max\\|\\|X_k\\|−√p\\| | "
          "нулей (k≠0) | SFM | max/mean |")
    print("|---|---|---|---|---|---|---|---|---|")
    for p in LEG_P + LEG_P_EXTRA:
        tag = " [extra]" if p in LEG_P_EXTRA else ""
        w = legendre_chi(p)[1:]
        met = metrics(w)
        print(f"| {p}{tag} | {p - 1} | {fm(met['mn'])} | {fm(met['mx'])} | {fm(met['mean'])} | "
              f"{fm(dev_nonzero(w, math.sqrt(p)), 3)} | {met['zeros']} | {fm(met['sfm'])} | "
              f"{fm(met['ptm'])} |")

    print("\n### 3.3. QR-индикатор 0/1\n")
    print("(a) литеральный (w_0=0), точное тождество |X_k| = |χ(−k)τ−1|/2:\n")
    print("| p | p mod 4 | min\\|X\\| | max\\|X\\| | предсказание (формула) | "
          "max откл. от предсказания | \\|X_0\\| |")
    print("|---|---|---|---|---|---|---|")
    for p in LEG_P + LEG_P_EXTRA:
        tag = " [extra]" if p in LEG_P_EXTRA else ""
        ch = legendre_chi(p)
        tau = np.sum(ch * np.exp(2j * np.pi * np.arange(p) / p))
        pred = np.abs(ch[::-1][:p - 1] * tau - 1.0) / 2.0
        a = np.abs(np.fft.fft(qr_strict(p)))[1:]
        note = f"константа √(p+1)/2={fm(math.sqrt(p + 1) / 2)}" if p % 4 == 3 \
            else f"2 значения (√p∓1)/2 = {fm((math.sqrt(p) - 1) / 2)}, {fm((math.sqrt(p) + 1) / 2)}"
        print(f"| {p}{tag} | {p % 4} | {fm(a.min())} | {fm(a.max())} | {note} | "
              f"{fm(np.max(np.abs(a - pred)), 2)} | {fm(np.abs(np.fft.fft(qr_strict(p)))[0], 3)} |")
    print("\n(b) центрированный χ/2 — заявлено |X_k| = √p/2 (k≠0):\n")
    print("| p | max\\|\\|X_k\\|−√p/2\\| (k≠0) | SFM | PSLR | max/mean | \\|X_0\\| |")
    print("|---|---|---|---|---|---|")
    for p in LEG_P + LEG_P_EXTRA:
        tag = " [extra]" if p in LEG_P_EXTRA else ""
        met = metrics(qr_full_centered(p))
        print(f"| {p}{tag} | {fm(dev_nonzero(qr_full_centered(p), math.sqrt(p) / 2), 2)} | "
              f"{fm(met['sfm'])} | {fm(met['pslr'])} | {fm(met['ptm'])} | {fm(met['dc'], 2)} |")

    print("\n### 3.4. Chu (комплексные унимодулярные)\n")
    print("(a) литеральная e^(iπn²/N) — заявлено |X_k| = √N (все k):\n")
    print("| N | чётность | min\\|X\\| | max\\|X\\| | max\\|\\|X_k\\|−√N\\| (все k) | SFM |")
    print("|---|---|---|---|---|---|")
    for N in CHU_N:
        met = metrics(chu_lit(N))
        print(f"| {N} | {'чёт' if N % 2 == 0 else 'нечёт'} | {fm(met['mn'])} | {fm(met['mx'])} | "
              f"{fm(dev_all(chu_lit(N), math.sqrt(N)), 3)} | {fm(met['sfm'])} |")
    print("\n(b) стандартная Zadoff–Chu (n² / n(n+1)):\n")
    print("| N | форма | max\\|\\|X_k\\|−√N\\| (все k) | SFM | PSLR | max/mean |")
    print("|---|---|---|---|---|---|")
    for N in CHU_N:
        met = metrics(chu_std(N))
        form = "n²" if N % 2 == 0 else "n(n+1)"
        print(f"| {N} | {form} | {fm(dev_all(chu_std(N), math.sqrt(N)), 2)} | {fm(met['sfm'])} | "
              f"{fm(met['pslr'], 2)} | {fm(met['ptm'], 3)} |")
    print("\n(c) вспомогательно — три формы для нечётных N (dev = max||X_k|−√N| по всем k):\n")
    print("| N | πn²/N (литеральная) | 2πn²/N | πn(n+1)/N | √N |")
    print("|---|---|---|---|---|")
    for N in [n for n in CHU_N if n % 2 == 1]:
        print(f"| {N} | {fm(dev_all(chu_lit(N), math.sqrt(N)), 3)} | "
              f"{fm(dev_all(chu_2pi(N), math.sqrt(N)), 2)} | "
              f"{fm(dev_all(chu_nn1(N), math.sqrt(N)), 2)} | {fm(math.sqrt(N))} |")
    print("\n(d) чётные N: форма n(n+1) — контроль (не плоская):\n")
    print("| N | min\\|X\\| | max\\|X\\| | SFM |")
    print("|---|---|---|---|")
    for N in [n for n in CHU_N if n % 2 == 0]:
        met = metrics(chu_nn1(N))
        print(f"| {N} | {fm(met['mn'])} | {fm(met['mx'])} | {fm(met['sfm'])} |")

    print("\n### 3.5. Frank–Zadoff (N = m²)\n")
    print("| m | N | max\\|\\|X_k\\|−√N\\| (все k) | max\\|r(τ≠0)\\| | PSLR | SFM |")
    print("|---|---|---|---|---|---|")
    for m in FZ_M:
        w = frank_zadoff(m)
        N = m * m
        X = np.fft.fft(w)
        r = np.fft.ifft(np.abs(X) ** 2).real
        met = metrics(w)
        print(f"| {m} | {N} | {fm(dev_all(w, math.sqrt(N)), 2)} | {fm(np.abs(r[1:]).max(), 2)} | "
              f"{fm(met['pslr'], 2)} | {fm(met['sfm'])} |")

    print("\n### 3.6. Контроли — сводка\n")
    print("| N | пила: SFM | пила: max/mean | пила: PSLR | rnd: SFM (mean±sd) | "
          "rnd: PSLR (mean±sd) | rnd: max/mean |")
    print("|---|---|---|---|---|---|---|")
    for N in MASTER_N:
        ms = metrics(sawtooth(N))
        rms = [metrics(randperm(N, s)) for s in SEEDS]
        sfm = np.array([x["sfm"] for x in rms])
        pslr = np.array([x["pslr"] for x in rms])
        ptm = np.array([x["ptm"] for x in rms])
        print(f"| {N} | {fm(ms['sfm'])} | {fm(ms['ptm'])} | {fm(ms['pslr'])} | "
              f"{fm(sfm.mean())}±{fm(sfm.std(), 2)} | {fm(pslr.mean())}±{fm(pslr.std(), 2)} | "
              f"{fm(ptm.mean())} |")

    # ---------------------------------------------------------------- сводка
    print("\n## 4. Сводка: точная плоскость vs «почти» (сортировка по max|X|/min|X|)\n")
    allrows = rows_mseq + rows_legqr + rows_chufz
    tab = []
    for fam, N, par, m, note in allrows:
        ratio = m["mx"] / m["mn"] if m["mn"] > 0 else float("inf")
        tab.append((ratio, fam, N, m))
    tab.sort(key=lambda t: t[0])
    n_flat = 0
    print("| Семейство | N | max/min | SFM | вердикт |")
    print("|---|---|---|---|---|")
    for ratio, fam, N, m in tab:
        flat = ratio <= 1 + 1e-9
        n_flat += int(flat)
        verdict = "точная плоскость (k≠0)" if flat else "не плоско"
        print(f"| {fam} | {N} | {fm(ratio, 4)} | {fm(m['sfm'])} | {verdict} |")
    print(f"\nИТОГО строк с точной плоскостью (max/min = 1): {n_flat} из {len(tab)}")


if __name__ == "__main__":
    main()
