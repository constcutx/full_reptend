#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F7 (wnw): УСТОЙЧИВОСТЬ ПЛОСКОСТНОСТИ — деградация спектра под возмущениями окна.

Постановка (F7, волна W2 «F-алгебра»):
  окна:  Chu (N = 16, 32);  Лежандр χ (p = 257);  m-последовательность (N = 255);
         случайная перестановка (N = 256) — контроль.
  Возмущение: случайные перестановки k пар ЗНАЧЕНИЙ (своп двух позиций), k = 1, 2, 4,…
  Режимы:
    G  — глобальный своп: (i, j) равномерно среди всех пар i ≠ j;
    A  — локальный своп соседей: (i, i+1);
    B4 — локальный сдвиг: циклический сдвиг блока длины 4;
    B16— то же для блока длины 16.
  Метрики (X = FFT(w); SFM — по k ≠ 0, как в каноне WN-1/WN-2):
    sfm  = exp(mean log|X_k|²) / mean |X_k|²  (0 при точном нуле);
    maxn = max_k |X_k| / √N  (по всем k, включая DC);
    pslr = max_{τ≠0} |r(τ)| / r(0),  r = ifft(|X|²) — периодическая АКФ.
  Усреднение: R = 200 реализаций (траектории вложенные: при k-м свопе состояние то же,
  что и при k−1, продолженное новым свопом). «Насыщение» — полная рандомизация:
  R_SAT = 5000 равномерных случайных раскладов ТОГО ЖЕ мультимножества значений
  (предел случайного окна).
  «Полураспад» k_½: минимальное k, где D(k) = (m(k) − m₀)/(m_нас − m₀) ≥ 0.5
  (интерполяция в log₂ k); k_90 — аналогично для 0.9.

КОНВЕНЦИИ/ОГОВОРКИ:
  * «Лежандр χ (p=257, N=256)» из постановки неоднозначно: каноническое ПЛОСКОЕ окно
    Лежандра — это χ(n) на всём периоде p (N = p = 257), |X_k| = √p (k ≠ 0), X_0 = 0
    (класс 𝒞₀). Буквальная длина p−1 = 256 НЕ плоская: χ(1..256) имеет структурные нули
    |X_0| = |X_128| = 0 (SFM = 0), а χ(0..255) даёт SFM ≈ 0.559 (уровень случайного окна).
    В основном эксперименте используется канон (N = 257); буквальные варианты N = 256
    измерены отдельно (§6) как контроль интерпретации.
  * m-последовательность N = 255: примитивный многочлен находится перебором (у deg 8 нет
    примитивного трёхчлена); |X_k| = √(N+1) = 16 (k ≠ 0), X_0 = ±1.
  * Своп РАВНЫХ значений — no-op; для ±1-окон это ~половина актов (учитывается процессом).

Только numpy; все seed'ы фиксированы. Запуск: python3 ath/research/wnw_perturbation.py
Полный вывод дублируется в ath/research/wnw_perturbation_results.txt.
"""
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_TXT = HERE / "wnw_perturbation_results.txt"
LINES = []


def out(s=""):
    print(s)
    LINES.append(str(s))


def fm(x, nd=4):
    if x is None:
        return "n/a"
    x = float(x)
    if math.isnan(x):
        return "n/a"
    return f"{x:.{nd}g}"


# ------------------------------------------------------------------ параметры
R = 200                 # реализаций на точку k
R_SAT = 5000            # сэмплов для «насыщения» (полная рандомизация)
MASTER_SEED = 20260913
GAMMA = 0.5772156649015329

K16 = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096)
K32 = K16 + (8192, 16384)
KB = K32 + (32768, 65536)
KL = KB + (131072, 262144)


# ------------------------------------------------------------------ окна
def chu(N):
    """Zadoff-Chu чётной длины: w_n = exp(i*pi*n^2/N); |X_k| = √N для всех k."""
    n = np.arange(N)
    return np.exp(1j * np.pi * n * n / N)


def legendre_chi(p):
    """χ(n), n = 0..p-1 (χ(0) = 0, значения ±1)."""
    ch = np.zeros(p)
    for n in range(1, p):
        ch[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return ch


def primitive_poly(m):
    """Наименьшая по маске taps (мл. коэффициенты, x^0 всегда) примитивная
    характеристика LFSR степени m (период 2^m − 1)."""
    N = (1 << m) - 1
    for mask in range(1, 1 << m):
        taps = mask | 1
        state = 1
        period = None
        for t in range(1, N + 1):
            fb = bin(state & taps).count("1") & 1
            state = (state >> 1) | (fb << (m - 1))
            if state == 1:
                period = t
                break
        if period == N:
            return taps
    return None


def mseq(m):
    N = (1 << m) - 1
    taps = primitive_poly(m)
    state = 1
    bits = []
    for _ in range(N):
        bits.append(state & 1)
        fb = bin(state & taps).count("1") & 1
        state = (state >> 1) | (fb << (m - 1))
    return np.array([1.0 - 2.0 * b for b in bits]), taps


def randperm_window(N, seed):
    rng = np.random.default_rng(seed)
    x = rng.permutation(N).astype(float)
    return 2.0 * x / (N - 1) - 1.0


# ------------------------------------------------------------------ метрики
def metrics_batch(W):
    """W: (R, N) — окна (вещественные или комплексные). Возвращает dict массивов (R,)."""
    W = np.asarray(W)
    if W.ndim == 1:
        W = W[None, :]
    Rr, N = W.shape
    X = np.fft.fft(W, axis=1)
    A = np.abs(X)
    mx = A.max(axis=1)
    an = A[:, 1:]
    p2 = an ** 2
    meanp2 = p2.mean(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        logp2 = np.log(p2)
    tol = 1e-9 * np.maximum(mx, 1e-300)
    haszero = (an <= tol[:, None]).any(axis=1)
    sfm = np.where(haszero, 0.0, np.exp(logp2.mean(axis=1)) / meanp2)
    r = np.fft.ifft(A ** 2, axis=1).real                 # r(τ), r(0) = Σ|w|²
    side = np.abs(r[:, 1:]).max(axis=1)
    pslr = side / np.maximum(r[:, 0], 1e-300)
    maxn = mx / np.sqrt(N)
    return dict(maxn=maxn, sfm=sfm, pslr=pslr)


# ------------------------------------------------------------------ траектории свопов
def apply_ops(perm, mode, rng, rows):
    Rr, N = perm.shape
    if mode == "G":
        i = rng.integers(0, N, size=Rr)
        j = rng.integers(0, N - 1, size=Rr)
        j += (j >= i)                                    # j != i равномерно
        a = perm[rows, i].copy()
        perm[rows, i] = perm[rows, j]
        perm[rows, j] = a
    elif mode == "A":
        i = rng.integers(0, N - 1, size=Rr)
        a = perm[rows, i].copy()
        perm[rows, i] = perm[rows, i + 1]
        perm[rows, i + 1] = a
    elif mode in ("B4", "B16"):
        L = 4 if mode == "B4" else 16
        i = rng.integers(0, N - L + 1, size=Rr)
        cols = i[:, None] + np.arange(L)[None, :]
        blk = perm[rows[:, None], cols]
        perm[rows[:, None], cols] = np.roll(blk, 1, axis=1)   # сдвиг вправо на 1 в блоке
    else:
        raise ValueError(mode)


def run_trajectory(w0, mode, k_list, seed, Rr=R):
    """Вложенная траектория: 200 реализаций, Rr цепочек; замеры на узлах k_list.
    Возвращает (res, diag1): res[k] = metrics_batch, diag1 = E|ΔX|² (k≠0) после 1 свопа."""
    rng = np.random.default_rng(seed)
    N = len(w0)
    perm = np.tile(np.arange(N), (Rr, 1))
    rows = np.arange(Rr)
    res = {0: metrics_batch(np.broadcast_to(w0, (Rr, N)))}
    diag1 = None
    kset = set(k_list)
    for step in range(1, k_list[-1] + 1):
        apply_ops(perm, mode, rng, rows)
        if step == 1:
            X0 = np.fft.fft(w0[perm], axis=1)
            d = X0 - np.fft.fft(w0)[None, :]
            diag1 = float((np.abs(d[:, 1:]) ** 2).mean())
        if step in kset:
            res[step] = metrics_batch(w0[perm])
    return res, diag1


def saturation(w0, seed, Rr=R_SAT):
    rng = np.random.default_rng(seed)
    N = len(w0)
    perm = np.array([rng.permutation(N) for _ in range(Rr)])
    return metrics_batch(w0[perm])


def crossing(k_list, vals, v0, vsat, frac):
    """k, где D = (m(k) − v0)/(vsat − v0) достигает frac (log₂-интерполяция).
    При D(k₁) ≥ frac — виртуальная точка (k = 0.5, D = 0)."""
    tot = vsat - v0
    if abs(tot) < 1e-9 * max(1.0, abs(v0), abs(vsat)):
        return None
    D = (np.asarray(vals, float) - v0) / tot
    ks = np.asarray(k_list, float)
    if D[0] >= frac:
        t = (frac - 0.0) / D[0]
        return float(np.exp(math.log(0.5) + t * (math.log(ks[0]) - math.log(0.5))))
    for q in range(1, len(ks)):
        if D[q] >= frac:
            d0, d1 = D[q - 1], D[q]
            t = (frac - d0) / (d1 - d0) if d1 > d0 else 0.0
            return float(np.exp(math.log(ks[q - 1]) + t * (math.log(ks[q]) - math.log(ks[q - 1]))))
    return None


# ==================================================================
def main():
    t_start = time.time()
    out("=" * 92)
    out("F7 (wnw): УСТОЙЧИВОСТЬ ПЛОСКОСТНОСТИ — деградация спектра под возмущениями окна")
    out(f"numpy {np.__version__}; R = {R} реализаций; R_SAT = {R_SAT}; seed = {MASTER_SEED}")
    out("Возмущение: k случайных транспозиций значений; режимы G (глобальные свопы пары),")
    out("A (соседние свопы), B4/B16 (циклический сдвиг случайного блока длины 4/16).")
    out("=" * 92)

    # ---------------- [0] окна
    leg257 = legendre_chi(257)
    ms255, taps8 = mseq(8)
    rp256 = randperm_window(256, MASTER_SEED)

    fam_main = [
        dict(key="Chu16", title="Chu N=16 (комплексное CAZAC, perfect)",
             w0=chu(16), modes=[("G", K16), ("A", K16), ("B4", K16)],
             note="|X_k| = 4 = √N (все k)"),
        dict(key="Chu32", title="Chu N=32 (комплексное CAZAC, perfect)",
             w0=chu(32), modes=[("G", K32), ("A", K32), ("B4", K32), ("B16", K32)],
             note="|X_k| = √32 (все k)"),
        dict(key="Leg257", title="Лежандр χ, период p=257 (𝒞₀)",
             w0=leg257, modes=[("G", KB), ("A", KL), ("B4", KL), ("B16", KL)],
             note="|X_k| = √257 (k ≠ 0), X_0 = 0; PSLR = 1/256"),
        dict(key="MS255", title="m-последовательность N=255 (±1, 𝒞₀)",
             w0=ms255, modes=[("G", KB), ("A", KL), ("B4", KL), ("B16", KL)],
             note=f"|X_k| = √(N+1) = 16 (k ≠ 0); PSLR = 1/255; taps = {bin(taps8)}"),
        dict(key="RP256", title="случайная перестановка N=256 (контроль)",
             w0=rp256, modes=[("G", KB), ("A", KL), ("B4", KL), ("B16", KL)],
             note="w = 2·perm(256)/255 − 1; окно уже случайное"),
    ]
    fam_var = [
        dict(key="Leg256_lit", title="χ(1..256) — буквальная длина p−1 = 256",
             w0=leg257[1:], modes=[("G", KB)],
             note="структурные нули k=0 и k=128: SFM = 0"),
        dict(key="Leg256_b", title="χ(0..255) — «период 257 без последнего»",
             w0=leg257[:256], modes=[("G", KB)],
             note="нулей нет, но SFM ≈ 0.559 (уже уровень случайного окна)"),
    ]

    out()
    out("[0] ОКНА И БАЗОВЫЕ МЕТРИКИ (k = 0; для каждого — своё окно)")
    out("| семья | описание | N | max|X|/√N | SFM | PSLR | примечание |")
    out("|---|---|---|---|---|---|---|")
    for fam in fam_main:
        m = metrics_batch(fam["w0"])
        out(f"| {fam['key']} | {fam['title']} | {len(fam['w0'])} | "
            f"{fm(m['maxn'].mean())} | {fm(m['sfm'].mean(), 6)} | {fm(m['pslr'].mean(), 4)} | "
            f"{fam['note']} |")
    for fam in fam_var:
        m = metrics_batch(fam["w0"])
        out(f"| {fam['key']} | {fam['title']} | {len(fam['w0'])} | "
            f"{fm(m['maxn'].mean())} | {fm(m['sfm'].mean(), 6)} | {fm(m['pslr'].mean(), 4)} | "
            f"{fam['note']} |")

    # ---------------- [1] насыщение
    out()
    out("[1] НАСЫЩЕНИЕ — полная рандомизация мультимножества значений "
        f"(R_SAT = {R_SAT} случайных раскладов)")
    out("| семья | N | max|X|/√N | SFM | PSLR |")
    out("|---|---|---|---|---|")
    sat = {}
    for fam in fam_main + fam_var:
        s = saturation(fam["w0"], MASTER_SEED + 7000 + len(sat))
        sat[fam["key"]] = s
        out(f"| {fam['key']} | {len(fam['w0'])} | {fm(s['maxn'].mean())} ± {fm(s['maxn'].std(), 2)} | "
            f"{fm(s['sfm'].mean(), 5)} ± {fm(s['sfm'].std(), 2)} | "
            f"{fm(s['pslr'].mean(), 4)} |")
    out(f"Ориентиры: идеальный комплексный белый шум — SFM → e^(−γ) = {math.exp(-GAMMA):.5f}; "
        f"для ±1-окон max|X|/√N ≈ √(ln N) (Gumbel): √(ln 256) = {math.sqrt(math.log(256)):.3f}, "
        f"√(ln 255) = {math.sqrt(math.log(255)):.3f}.")

    # ---------------- траектории
    results = {}   # key -> mode -> dict(res=..., diag1=..., fam=...)
    for fi, fam in enumerate(fam_main + fam_var):
        for mi, (mode, k_list) in enumerate(fam["modes"]):
            seed = MASTER_SEED + 1000 + 100 * fi + mi
            res, diag1 = run_trajectory(fam["w0"], mode, k_list, seed)
            results.setdefault(fam["key"], {})[mode] = dict(res=res, diag1=diag1, k_list=k_list)

    # ---------------- [2] кривые
    out()
    out("[2] КРИВЫЕ ДЕГРАДАЦИИ (mean ± std по 200 реализациям; P99 = доля с SFM ≥ 0.99)")
    mode_name = {"G": "глобальные свопы (i,j)", "A": "соседние свопы (i,i+1)",
                 "B4": "сдвиг блока 4", "B16": "сдвиг блока 16"}
    for fam in fam_main:
        out()
        out(f"### {fam['key']}: {fam['title']} — {fam['note']}")
        for mode, k_list in fam["modes"]:
            res = results[fam["key"]][mode]["res"]
            out(f"--- режим {mode}: {mode_name[mode]} ---")
            out("| k | max\\|X\\|/√N | SFM | PSLR | P99 |")
            out("|---|---|---|---|---|")
            for k in (0,) + tuple(k_list):
                m = res[k]
                p99 = float((m["sfm"] >= 0.99).mean())
                out(f"| {k if k else '0'} | {fm(m['maxn'].mean())} ± {fm(m['maxn'].std(), 2)} | "
                    f"{fm(m['sfm'].mean(), 5)} ± {fm(m['sfm'].std(), 2)} | "
                    f"{fm(m['pslr'].mean(), 4)} ± {fm(m['pslr'].std(), 2)} | {p99:.3f} |")
    for fam in fam_var:
        out()
        out(f"### {fam['key']} (контроль интерпретации): {fam['title']} — {fam['note']}")
        for mode, k_list in fam["modes"]:
            res = results[fam["key"]][mode]["res"]
            out(f"--- режим {mode}: {mode_name[mode]} ---")
            out("| k | max\\|X\\|/√N | SFM | PSLR | P99 |")
            out("|---|---|---|---|---|")
            for k in (0,) + tuple(k_list):
                m = res[k]
                p99 = float((m["sfm"] >= 0.99).mean())
                out(f"| {k if k else '0'} | {fm(m['maxn'].mean())} ± {fm(m['maxn'].std(), 2)} | "
                    f"{fm(m['sfm'].mean(), 5)} ± {fm(m['sfm'].std(), 2)} | "
                    f"{fm(m['pslr'].mean(), 4)} ± {fm(m['pslr'].std(), 2)} | {p99:.3f} |")

    # ---------------- [3] первый своп
    out()
    out("[3] УДАР ПЕРВОГО СВОПА (k = 1): прирост max/√N и SFM, доли; "
        "D1 = доля пути до случайного уровня")
    out("| семья | режим | max\\|X\\|/√N (k=1) | SFM (k=1) | P(SFM ≥ 0.99) | P(SFM ≤ 0.80) | "
        "D1(SFM) | D1(max) | E\\|ΔX\\|² (k≠0) |")
    out("|---|---|---|---|---|---|---|---|---|")
    for fam in fam_main:
        s = sat[fam["key"]]
        for mode, k_list in fam["modes"]:
            res = results[fam["key"]][mode]["res"]
            d1 = results[fam["key"]][mode]["diag1"]
            m0, m1 = res[0], res[1]
            v0s, v1s = m0["sfm"].mean(), m1["sfm"].mean()
            v0m, v1m = m0["maxn"].mean(), m1["maxn"].mean()
            D1s = (v1s - v0s) / (s["sfm"].mean() - v0s)
            D1m = (v1m - v0m) / (s["maxn"].mean() - v0m)
            out(f"| {fam['key']} | {mode} | {fm(v1m)} ± {fm(m1['maxn'].std(), 2)} | "
                f"{fm(v1s, 5)} ± {fm(m1['sfm'].std(), 2)} | {float((m1['sfm'] >= 0.99).mean()):.3f} | "
                f"{float((m1['sfm'] <= 0.80).mean()):.3f} | {fm(D1s)} | {fm(D1m)} | {fm(d1)} |")

    # ---------------- [4] полураспад
    out()
    out("[4] СВОДКА «ПОЛУРАСПАДА» ПЛОСКОСТНОСТИ (log₂-интерполяция; k_½ и k_90)")
    out("| семья | режим | k½(SFM) | k½(max) | k½(PSLR) | k90(SFM) | k90(max) | "
        "k(SFM≤1.02·sat) |")
    out("|---|---|---|---|---|---|---|---|")
    for fam in fam_main:
        s = sat[fam["key"]]
        for mode, k_list in fam["modes"]:
            res = results[fam["key"]][mode]["res"]
            ks = list(k_list)
            mean = {key: [res[k][key].mean() for k in (0,) + tuple(k_list)]
                    for key in ("maxn", "sfm", "pslr")}
            kk = {}
            for frac, tag in ((0.5, "h"), (0.9, "90")):
                for key in ("maxn", "sfm", "pslr"):
                    kk[(tag, key)] = crossing(ks, mean[key][1:], mean[key][0],
                                              s[key].mean(), frac)
            # k, где SFM выходит на 2 % от разрыва до насыщения
            gap = s["sfm"].mean() - mean["sfm"][0]
            thr = s["sfm"].mean() - 0.02 * gap if gap < 0 else None
            k_sat = None
            if thr is not None:
                for q, k in enumerate(ks):
                    if mean["sfm"][q + 1] <= thr:
                        k_sat = k
                        break
            out(f"| {fam['key']} | {mode} | {fm(kk[('h','sfm')], 3)} | {fm(kk[('h','maxn')], 3)} | "
                f"{fm(kk[('h','pslr')], 3)} | {fm(kk[('90','sfm')], 3)} | {fm(kk[('90','maxn')], 3)} | "
                f"{k_sat if k_sat else '> ' + str(ks[-1])} |")

    # ---------------- [5] локальные vs глобальные
    out()
    out("[5] ЛОКАЛЬНЫЕ СДВИГИ vs ГЛОБАЛЬНЫЕ СВОПЫ: отношения k_½(SFM) и k90(SFM)")
    out("| семья | k½(G) | k½(A) | A/G | k½(B4) | B4/G | k½(B16) | B16/G | "
        "(A/G по k90) |")
    out("|---|---|---|---|---|---|---|---|---|")
    for fam in fam_main:
        s = sat[fam["key"]]
        vals = {}
        for mode, k_list in fam["modes"]:
            res = results[fam["key"]][mode]["res"]
            mean = [res[k]["sfm"].mean() for k in (0,) + tuple(k_list)]
            vals[mode] = dict(
                h=crossing(list(k_list), mean[1:], mean[0], s["sfm"].mean(), 0.5),
                k9=crossing(list(k_list), mean[1:], mean[0], s["sfm"].mean(), 0.9))
        g = vals["G"]["h"]
        ratio = lambda x: "n/a" if (x is None or g is None) else f"{x / g:.2f}"
        r90 = ("n/a" if (vals["A"]["k9"] is None or vals["G"]["k9"] is None)
               else f"{vals['A']['k9'] / vals['G']['k9']:.2f}")
        out(f"| {fam['key']} | {fm(g, 3)} | {fm(vals['A']['h'], 3)} | {ratio(vals['A']['h'])} | "
            f"{fm(vals.get('B4', {}).get('h'), 3)} | {ratio(vals.get('B4', {}).get('h'))} | "
            f"{fm(vals.get('B16', {}).get('h'), 3)} | {ratio(vals.get('B16', {}).get('h'))} | {r90} |")
    out("Для справки: сдвиг блока L эквивалентен L−1 соседним транспозициям; "
        "«стоимость» свопа сдвига: B4 ≈ 3, B16 ≈ 15." )

    # ---------------- [6] диагноз Лежандра (N=256 буквально)
    out()
    out("[6] КОНТРОЛЬ ИНТЕРПРЕТАЦИИ «Лежандр χ (p=257, N=256)»")
    for fam in [fam_main[2]] + fam_var:
        w = fam["w0"]
        X = np.abs(np.fft.fft(w))
        an = X[1:]
        nz = int((an <= 1e-9 * X.max()).sum())
        out(f"  {fam['key']:>11}: N = {len(w)}, |X_0| = {X[0]:.4g}, "
            f"min|X_k| (k≠0) = {an.min():.4g}, max|X_k| = {an.max():.4g}, "
            f"нулевых частот k≠0: {nz}; SFM = {fm(metrics_batch(w)['sfm'].mean(), 6)}")
    out("Вывод: плоское окно Лежандра — период p = 257 (N = 257, класс 𝒞₀), а не длина 256:")
    out("выбрасывание одной точки rsp. разрушает плоскость (SFM = 0 или ≈ 0.56).")

    # ---------------- [7] ASCII-профили
    out()
    out("[7] ASCII-ПРОФИЛИ SFM (режим G = 'g', режим A = 'a'; по столбцам — k = 2^j)")
    js = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
    for fam in fam_main:
        out(f"### {fam['key']}")
        ks_show = [2 ** j for j in js]
        for mode, k_list in fam["modes"]:
            if mode not in ("G", "A", "B4", "B16"):
                continue
            res = results[fam["key"]][mode]["res"]
            row = []
            for k in ks_show:
                if k in res:
                    row.append(f"{res[k]['sfm'].mean():.2f}")
                else:
                    row.append(" -- ")
            out(f"  {mode:>3} | " + " ".join(row))
        out("       k= " + " ".join(f"{k:>4d}" for k in ks_show))

    # ---------------- [8] шкалирование k_½ по N
    out()
    out("[8] ШКАЛИРОВАНИЕ k_½ (режим G): доля k_½/N для плоских семейств разных N")
    out("| семейство | N | k½(SFM) | k½(max) | k½/N | k90(SFM) | k90/N | D1(SFM) |")
    out("|---|---|---|---|---|---|---|---|")
    kg = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024)
    probe = []
    for p in (31, 61, 127, 257):
        probe.append((f"Лежандр χ(p={p})", legendre_chi(p)))
    for mm in (4, 5, 6, 7, 8):
        probe.append((f"m-seq (m={mm})", mseq(mm)[0]))
    probe.append(("Chu N=16", chu(16)))
    probe.append(("Chu N=32", chu(32)))
    fracs = []
    for label, w0 in probe:
        N = len(w0)
        s = saturation(w0, MASTER_SEED + 9000 + N, Rr=2000)
        res, _ = run_trajectory(w0, "G", kg, MASTER_SEED + 9100 + N, Rr=R)
        mean = [res[k]["sfm"].mean() for k in (0,) + kg]
        mmv = [res[k]["maxn"].mean() for k in (0,) + kg]
        h = crossing(list(kg), mean[1:], mean[0], s["sfm"].mean(), 0.5)
        h9 = crossing(list(kg), mean[1:], mean[0], s["sfm"].mean(), 0.9)
        hm = crossing(list(kg), mmv[1:], mmv[0], s["maxn"].mean(), 0.5)
        D1 = (mean[1] - mean[0]) / (s["sfm"].mean() - mean[0])
        if h:
            fracs.append(h / N)
        out(f"| {label} | {N} | {fm(h,3)} | {fm(hm,3)} | {fm(h/N,3) if h else 'n/a'} | {fm(h9,3)} | "
            f"{fm(h9/N,3) if h9 else 'n/a'} | {fm(D1,3)} |")
    if fracs:
        out(f"Закон: k_½ ≈ {np.mean(fracs):.3f}·N (разброс {min(fracs):.3f}…{max(fracs):.3f}), "
            f"т.е. ≈ {np.mean(fracs)*100:.1f} % свопов от N; k90 ≈ "
            f"{np.mean([f for f in fracs])*3.4:.2f}·N (грубо).")
    out("Примечание: каждый своп трогает 2 позиции; доля ЗАТРОНУТЫХ позиций при k_½ ≈ 2·k_½/N.")

    # ---------------- итог
    t_total = time.time() - t_start
    out()
    out(f"[9] ВРЕМЯ: {t_total:.1f} с; файл результатов: {OUT_TXT.name}")
    out("=" * 92)

    OUT_TXT.write_text("\n".join(LINES) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
