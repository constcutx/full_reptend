#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E3 — спектральные инварианты операций над перестановочными окнами (N = 256).

ПОСТАНОВКА
----------
База: 10 случайных перестановок x значений 0..255, rng = np.random.default_rng(s), s = 1..10.
Окно: w_n = 2*x_n/(N-1) - 1  (нормировка проекта, ср. ath/research/wnw_spectra_research.py);
       для перестановки mean(w) = 0 ТОЧНО, центрирование w <- w - mean(w) не меняет вектор,
       но выполняется явно (требование постановки: DFT с центрированием среднего).
DFT:  X_k = sum_{n=0}^{N-1} w_n * exp(-2*pi*i*k*n/N)   (np.fft.fft; знак экспоненты минус).

ОПЕРАЦИИ (действуют на значения x; каждая — биекция множества {0..255}):
  add-c       x -> (x + c) mod 256,  c = 1, 37, 128
  complement  x -> 255 - x
  reverse     x_n -> x_{N-1-n}          (обращение порядка индексов)
  shift-s     x_n -> x_{(n-s) mod N}    (np.roll(x, s): циклический сдвиг вправо; s = 1, 17)
  xor-c       x -> x XOR c,  c = 1, 0x0F, 0x55
  rol-k       циклический сдвиг 8 бит значения влево, k = 1, 4;  swap-nibbles (= rol 4)
  identity    контроль

МЕТРИКИ (по k = 1..N-1, DC исключён из сравнения |X|):
  rel_dev   = max_k | |X'_k| - |X_k| | / mean_k |X_k|   — главная метрика отклонения спектров;
  flatness  = exp(mean log|X_k|^2) / mean|X_k|^2;
  Corr      = corr(|X'_k|, |X_k|);
  dDC       = X'_0 - X_0 для НЕцентрированного DFT (для центрированного DC = 0 тождественно);
  energy    = max относительное отклонение sum|X_k|^2 (Парсеваль).

ФАЗОВЫЕ ПРОВЕРКИ (порог 1e-9):
  shift-s     X'_k = z^{k*s} X_k,  z = exp(-2*pi*i/N);
  reverse     X'_k = exp(+2*pi*i*k/N) * conj(X_k)  [точная форма; наивная conj(X_k) — тоже считаем];
  complement  X'_k = -X_k;
  add-c       X'_k = X_k - (512/255) * DFT(1{x >= 256-c})_k   (k != 0);
  identity    X'_k = X_k.
КОНТРОЛЬ: add-c БЕЗ mod (значения выходят из диапазона) — проверка «меняется только DC»:
  k != 0 не меняются, dDC = c*N (в сырых единицах значений).

Только numpy; все числа воспроизводимы одним запуском:
  python3 ath/research/window_ops_invariants.py
"""
import numpy as np

N = 256
SEEDS = list(range(1, 11))
K = np.arange(N)
PHASE_TOL = 1e-9

# ------------------------------------------------------------------ измерения
def window(x):
    """Нормировка значений 0..255 к [-1,1] (как в wnw_spectra)."""
    return 2.0 * np.asarray(x, dtype=float) / (N - 1) - 1.0


def dft_centered(w):
    """DFT с центрированием среднего: X_k = sum w_n e^{-2 pi i k n / N}."""
    w = w - w.mean()
    return np.fft.fft(w)


def flatness(X):
    """Плоскостность по k = 1..N-1 (DC = 0 исключён)."""
    a = np.abs(X[1:]) ** 2
    return float(np.exp(np.mean(np.log(a))) / np.mean(a))


def mag_mean(X):
    return float(np.mean(np.abs(X[1:])))


def rel_mag_dev(X2, X0):
    """max_k | |X'_k| - |X_k| | / mean_k |X_k|, k = 1..N-1."""
    return float(np.max(np.abs(np.abs(X2[1:]) - np.abs(X0[1:]))) / mag_mean(X0))


def rel_complex_dev(X2, pred, X0):
    """max_k |X'_k - pred_k| / mean_k |X_k| по всем k."""
    return float(np.max(np.abs(X2 - pred)) / mag_mean(X0))


def rol(v, k):
    k %= 8
    return ((np.asarray(v, dtype=np.int64) << k) | (np.asarray(v, dtype=np.int64) >> (8 - k))) & 0xFF


def pearson(a, b):
    a = a - a.mean()
    b = b - b.mean()
    return float(np.dot(a, b) / np.sqrt(np.dot(a, a) * np.dot(b, b)))


# ------------------------------------------------------------------ операции
def make_ops():
    """(label, category, param, func) — func: int-массив x -> int-массив x'."""
    base = [
        ("identity", "identity", None, lambda x: x.copy()),
        ("add c=1", "add", 1, lambda x: (x + 1) % 256),
        ("add c=37", "add", 37, lambda x: (x + 37) % 256),
        ("add c=128", "add", 128, lambda x: (x + 128) % 256),
        ("complement", "complement", None, lambda x: 255 - x),
        ("reverse", "reverse", None, lambda x: x[::-1].copy()),
        ("shift s=1", "shift", 1, lambda x: np.roll(x, 1)),
        ("shift s=17", "shift", 17, lambda x: np.roll(x, 17)),
        ("xor c=1", "xor", 1, lambda x: x ^ 1),
        ("xor c=0x0F", "xor", 15, lambda x: x ^ 15),
        ("xor c=0x55", "xor", 85, lambda x: x ^ 85),
        ("rol 1", "rol", 1, lambda x: rol(x, 1)),
        ("rol 4", "rol", 4, lambda x: rol(x, 4)),
        ("swap nibbles", "swapnib", None, lambda x: ((x & 0x0F) << 4) | (x >> 4)),
    ]
    return base


def phase_predict(category, param, X0, x0):
    """Теоретическое предсказание X' (комплексное) либо None."""
    if category == "identity":
        return X0.copy()
    if category == "complement":
        return -X0
    if category == "reverse":
        return np.exp(+2j * np.pi * K / N) * np.conj(X0)
    if category == "shift":
        return np.exp(-2j * np.pi * K * param / N) * X0
    if category == "add":
        c = param
        u = (x0 >= 256 - c).astype(float)
        U = np.fft.fft(u)
        pred = X0 - (512.0 / 255.0) * U
        pred[0] = X0[0]  # k=0: DC не меняется (компенсация переносов) — формула для k != 0
        return pred
    return None


def main():
    print("# ===== E3: инварианты операций над окнами, N=%d =====" % N)
    print("numpy:", np.__version__, "| seeds:", SEEDS, "(default_rng) | окно: 2x/%d - 1, центрирование" % (N - 1))

    ops = make_ops()

    # ------------------------------------------------------------------ прогон
    per_seed = []          # список словарей {op_label: metrics}
    base_metrics = []      # (mean|X|, max|X|, min|X|, flatness, peak/mean)
    phase_dev = {lab: [] for lab, _, _, _ in ops}          # точная формула
    phase_dev_naive = {"reverse": []}                       # наивная conj(X) — отдельно
    nowrap = {c: {"k_dev": [], "ddc": []} for c in (1, 37, 128)}
    equiv = {"add128==xor128": True, "complement==xor255": True, "swap==rol4": True,
             "sum(x')==sum(x) — все операции": True, "число переносов == c у add-c": True}

    for s in SEEDS:
        rng = np.random.default_rng(s)
        x0 = rng.permutation(N).astype(np.int64)
        w0 = window(x0)
        X0 = dft_centered(w0)
        base_metrics.append((mag_mean(X0), float(np.max(np.abs(X0[1:]))),
                             float(np.min(np.abs(X0[1:]))), flatness(X0),
                             float(np.max(np.abs(X0[1:]))) / mag_mean(X0)))

        row = {}
        for label, cat, param, fn in ops:
            x2 = fn(x0)
            assert np.array_equal(np.sort(x2), np.arange(N)), label       # биекция значений
            w2 = window(x2)
            X2 = dft_centered(w2)
            dX = np.abs(X2[1:] - X0[1:])                                  # комплексная поправка
            d = {
                "rel": rel_mag_dev(X2, X0),
                "flat0": flatness(X0),
                "flat2": flatness(X2),
                "mr": mag_mean(X2) / mag_mean(X0),
                "corr": pearson(np.abs(X2[1:]), np.abs(X0[1:])),
                "dDC": float(w2.sum() - w0.sum()),                        # нецентр. DC (sum w)
                "energy": abs(np.sum(np.abs(X2) ** 2) - np.sum(np.abs(X0) ** 2)) / np.sum(np.abs(X0) ** 2),
                "mx2": float(np.max(np.abs(X2[1:]))),
                "wmean": abs(float(w2.mean())),
                "dx_min": float(dX.min()),
                "dx_max": float(dX.max()),
            }
            pred = phase_predict(cat, param, X0, x0)
            if pred is not None:
                phase_dev[label].append(rel_complex_dev(X2, pred, X0))
            if label == "reverse":
                phase_dev_naive["reverse"].append(rel_complex_dev(X2, np.conj(X0), X0))
            row[label] = d
            equiv["sum(x')==sum(x) — все операции"] &= bool(int(x2.sum()) == int(x0.sum()))
            if cat == "add":
                equiv["число переносов == c у add-c"] &= bool(int((x0 >= 256 - param).sum()) == param)
        per_seed.append(row)

        # контроль: add-c БЕЗ mod — k != 0 не меняются, dDC = c*N (сырые единицы значений)
        for c in (1, 37, 128):
            y = window(x0 + c)          # без mod: значения до 383
            Yraw = np.fft.fft(y)        # НЕцентрированный DFT
            X0raw = np.fft.fft(w0)      # = X0, т.к. w0 уже центрировано
            kd = float(np.max(np.abs(Yraw[1:] - X0raw[1:])) / mag_mean(X0))
            ddc = float((y.sum() - w0.sum()) * 255.0 / 2.0)   # обратно в сырые единицы значений
            nowrap[c]["k_dev"].append(kd)
            nowrap[c]["ddc"].append(ddc)

        # тождества операций
        equiv["add128==xor128"] &= bool(np.array_equal((x0 + 128) % 256, x0 ^ 128))
        equiv["complement==xor255"] &= bool(np.array_equal(255 - x0, x0 ^ 255))
        equiv["swap==rol4"] &= bool(np.array_equal(((x0 & 0x0F) << 4) | (x0 >> 4), rol(x0, 4)))

    # ------------------------------------------------------------------ сводки
    print("\n## 1. Базовые случайные окна (identity): 10 перестановок\n")
    hdr = "seed   mean|X|   max|X|   min|X|   flatness  peak/mean"
    print(hdr)
    for s, bm in zip(SEEDS, base_metrics):
        print("%4d  %8.4f  %8.3f  %8.4f  %9.6f  %8.4f" % (s, bm[0], bm[1], bm[2], bm[3], bm[4]))
    arr = np.array(base_metrics)
    print("mean   %8.4f  %8.3f  %8.4f  %9.6f  %8.4f" % tuple(arr.mean(axis=0)))
    print("std    %8.4f  %8.3f  %8.4f  %9.6f  %8.4f" % tuple(arr.std(axis=0)))

    def agg(label, key):
        return np.array([row[label][key] for row in per_seed])

    print("\n## 2. Главная таблица: отклонение спектров |X| (k = 1..255), flatness (k=1..255)\n")
    print("               rel_dev             flatness                          |X'|          corr(|X'|,|X|)")
    print("op             mean     max      flat2  ratio mean [min..max] up/10  ratio    mean    min    max   dDC(max) energy")
    labels = [lab for lab, _, _, _ in ops]
    for label in labels:
        rd = agg(label, "rel")
        f2 = agg(label, "flat2")
        fr = f2 / agg(label, "flat0")
        up = int(np.sum(f2 > agg(label, "flat0")))
        mr = agg(label, "mr")
        cr = agg(label, "corr")
        dd = np.abs(agg(label, "dDC")).max()
        en = agg(label, "energy").max()
        print("%-14s %.3e %.3e  %7.5f  %8.6f [%.6f..%.6f] %2d/10 %8.5f %8.5f %.4f %.4f  %.2e %.2e"
              % (label, rd.mean(), rd.max(), f2.mean(), fr.mean(), fr.min(), fr.max(), up,
                 mr.mean(), cr.mean(), cr.min(), cr.max(), dd, en))

    print("\n## 3. Точные фазовые/комплексные соотношения (откл. = max|X'-pred|/mean|X|, порог 1e-9)\n")
    for label, cat, param, _ in ops:
        devs = np.array(phase_dev[label])
        if len(devs):
            ok = "PASS" if devs.max() < PHASE_TOL else "FAIL"
            pred_txt = {"identity": "X'_k = X_k",
                        "complement": "X'_k = -X_k",
                        "reverse": "X'_k = e^{+2pi i k/N} conj(X_k)",
                        "shift": "X'_k = z^{k s} X_k, z=exp(-2pi i/N)",
                        "add": "X'_k = X_k - (512/255) DFT(u_c)_k (k!=0)"}[cat]
            print("%-14s %-40s dev max=%.3e mean=%.3e  %s" % (label, pred_txt, devs.max(), devs.mean(), ok))
    dn = np.array(phase_dev_naive["reverse"])
    print("%-14s %-40s dev max=%.3e mean=%.3e  (наивная форма; ломается линейным фазовым множителем)"
          % ("reverse", "X'_k = conj(X_k) [НАИВНАЯ]", dn.max(), dn.mean()))

    print("\n## 4. Контроль: add-c БЕЗ mod (только DC меняется)\n")
    for c in (1, 37, 128):
        kd = np.array(nowrap[c]["k_dev"])
        dd = np.array(nowrap[c]["ddc"])
        print("c=%3d : max_k!=0 |X'-X|/mean|X| = %.3e (max %.3e),  dDC = c*N = %.6f (факт %.6f)"
              % (c, kd.mean(), kd.max(), c * N, dd.mean()))

    print("\n## 5. Тождества операций (проверено на всех 10 перестановках)\n")
    for k, v in equiv.items():
        print("%-20s : %s" % (k, "да" if v else "НЕТ"))

    print("\n## 6. Дополнительно: |X| и комплексная поправка |X'-X| (в единицах mean|X|)\n")
    print("   (для identity/complement/reverse/shift поправка |X'-X| не показательна — там знак/фазовый")
    print("    множитель; точное соотношение для них в §3; ниже прочерк)\n")
    cat_of = {lab: cat for lab, cat, _, _ in ops}
    print("op             mean|X'|   max|X'|   |X'|/base   |X'-X|: min .. max (средние по seed)")
    for label in labels:
        mr = agg(label, "mr")
        mx2 = agg(label, "mx2")
        if cat_of[label] in ("identity", "complement", "reverse", "shift"):
            print("%-14s %8.4f  %8.3f  %9.5f   —  (см. §3)" % (label, (mr * arr.mean(axis=0)[0]).mean(),
                                                               mx2.mean(), mr.mean()))
        else:
            dmin = agg(label, "dx_min").mean() / arr.mean(axis=0)[0]
            dmax = agg(label, "dx_max").mean() / arr.mean(axis=0)[0]
            print("%-14s %8.4f  %8.3f  %9.5f   %.3e .. %.3e" % (label, (mr * arr.mean(axis=0)[0]).mean(),
                                                                mx2.mean(), mr.mean(), dmin, dmax))

    print("\n## 7. Число seed, где rel_dev > 1e-9 (не-инвариантность/шум)\n")
    for label in labels:
        rd = agg(label, "rel")
        cnt = int((rd > PHASE_TOL).sum())
        print("%-14s : %2d/10   (min rel_dev = %.3e)" % (label, cnt, rd.min()))


if __name__ == "__main__":
    main()
