#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E2 («wnw»): ТОЧНЫЕ ПЛОСКОСПЕКТРАЛЬНЫЕ КОНСТРУКЦИИ + РАЗВЁРНУТЫЕ (UNFOLDED) ЦИФРЫ 1/p.

Часть A — численная проверка аналитических предсказаний (все ошибки печатаются явно):
  A1. Окно Лежандра: w_n = chi(n), n = 1..p-1 (chi(0)=0), X_k = sum chi(n) e^{-2pi i k n / p}.
      Теория (суммы Гаусса): X_k = chi(-k) * tau, |tau| = sqrt(p)  =>  |X_k| = sqrt(p), k=1..p-1.
  A2. Индикатор QR: w_n = 1 при chi(n)=+1 (n=1..p-1), иначе 0.
      Точное тождество: X_k = (chi(-k)*tau - 1)/2   (т.к. sum_{n=1}^{p-1} zeta^{-kn} = -1).
      При p = 3 mod 4 это |X_k| = sqrt(p+1)/2 (константа), НЕ sqrt(p)/2.
      Нормировка (1+chi)/2 на всём Z_p (w_0 = 1/2) даёт ровно |X_k| = sqrt(p)/2.
      [extra] p = 1013 = 1 mod 4: демонстрация двух значений strict-варианта.
  A3. Chu (комплексное унимодулярное окно). ПРОВЕРЯЮТСЯ ТРИ ФОРМЫ (n = 0..p-1):
      (a) w_n = exp(i*pi*n^2/p)      — буквальная форма задания: НЕ flat при нечётном p;
      (b) w_n = exp(i*pi*n*(n+1)/p)  — стандартная нечётная Zadoff-Chu: |X_k| = sqrt(p) для всех k;
      (c) w_n = exp(2*pi*i*n^2/p)    — множитель u=2 (эквивалент полной суммы Гаусса mod p): тоже flat.
      Форма (a) отвечает квадратичной форме mod 2p (полуцелый сдвиг) и плоской не является.
  A4. U-окна (унимодулярные |w_n| = 1; вещественные => w_n = ±1):
      полный перебор всех знаковых последовательностей N <= 16:
      perfect (|X_k| = const, все k, вкл. DC) только N=1 (тривиально) и N=4;
      это согласуется с классикой (Turyn: нет perfect бинарных при N > 4).
      Доп.: полный перебор {±1,0} при N <= 12; фазовый синтез вещественных
      perfect с произвольными амплитудами (показывает: ограничение — на унимодулярность,
      а не на вещественность).

Часть B — развёрнутые цифры 1/p (соглашение проекта, см. dft_digits_theorem.py,
gz1_costas_verify.py, verify_hypotheses.py, window_theorem.py):
      r_0 = 1, r_{i+1} = b*r_i mod p, d_i = floor(b*r_i / p), период T = ord_p(b);
      «unfolded» = b > p; «полная база» = b mod p — первообразный корень (T = p-1).
  B1. Буквальные базы задания b in {p+1, 2p, 10p}: b ≡ 1 (mod p) => ord = 1;
      b ≡ 0 (mod p) => r_1 = 0. T = p-1 НЕ достигается, цифры периода НЕ различны.
      (Таблица цифр по остаткам r -> floor(b*r/p) при этом инъективна: d = r, 2r, 10r.)
  B2. Исправленные развёрнутые базы b = g + m*p (g — наименьший первообразный корень,
      m in {1,2,10}): T = p-1, все цифры различны; метрики спектра (нулевая средняя);
      проверка теоремы M25 X_k = (b - omega^k) R_k / p и нулей Миди (чётные k).
  B3. Сравнение: (а) 20 случайных перестановок длины p-1 из [0, b-1];
      (б) 20 случайных перемешиваний того же мультимножества цифр.
      Метрики: min/max/mean |X_k|, flatness = exp(mean log|X|^2)/mean(|X|^2),
      peak-to-mean, число точных нулей |X_k| (порог 1e-9 * max|X|), flatness по нечётным k.

Запуск:  python3 ath/research/flat_windows_exact.py
Вывод дублируется в ath/research/flat_windows_exact_results.txt.
"""
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_TXT = HERE / "flat_windows_exact_results.txt"
LINES = []


def out(s=""):
    print(s)
    LINES.append(str(s))


# ------------------------------------------------------------------ утилиты NT
def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factorize(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        f.append(n)
    return f


def order_mod(b, p):
    b %= p
    if b == 0:
        return 0
    o = p - 1
    for q in factorize(p - 1):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def smallest_prim_root(p):
    for g in range(2, p):
        if order_mod(g, p) == p - 1:
            return g
    return None


def legendre_array(p):
    chi = np.zeros(p)
    for n in range(1, p):
        chi[n] = 1.0 if pow(n, (p - 1) // 2, p) == 1 else -1.0
    return chi


def gauss_tau(p, chi):
    """tau = sum_{n mod p} chi(n) e^{2 pi i n / p}."""
    return np.sum(chi * np.exp(2j * np.pi * np.arange(p) / p))


# ------------------------------------------------------------------ формат/метрики
def fm(x, nd=6):
    if x is None:
        return "n/a"
    x = float(x)
    if math.isnan(x):
        return "n/a"
    return f"{x:.{nd}g}"


def spec_metrics(x, tol_rel=1e-9):
    """Метрики спектра по k=1..N-1 для сигнала x (нулевая средняя)."""
    x = np.asarray(x, dtype=float).copy()
    x -= x.mean()
    N = len(x)
    X = np.fft.fft(x)
    a = np.abs(X)
    an = a[1:]
    nf = len(an)
    M = float(a.max())
    tol = tol_rel * max(1.0, M)
    if M <= 1e-300:
        return dict(min=0.0, max=0.0, mean=0.0, flat=float("nan"), ptm=float("nan"),
                    zeros=nf, nfreq=nf, flat_odd=float("nan"), min_odd=0.0,
                    max_odd=0.0, mean_odd=0.0, zero_signal=True)
    zeros = int((an < tol).sum())
    mean_abs = float(an.mean())
    p2 = an ** 2
    flat = 0.0 if zeros else float(np.exp(np.mean(np.log(p2))) / np.mean(p2))
    odd = an[0::2]                      # k = 1,3,5,... (индекс i: k=i+1)
    if odd.size and int((odd < tol).sum()) == 0:
        flat_odd = float(np.exp(np.mean(np.log(odd ** 2))) / np.mean(odd ** 2))
    else:
        flat_odd = 0.0
    return dict(min=float(an.min()), max=float(an.max()), mean=mean_abs,
                flat=flat, ptm=float(an.max() / mean_abs) if mean_abs else float("nan"),
                zeros=zeros, nfreq=nf, flat_odd=flat_odd,
                min_odd=float(odd.min()) if odd.size else 0.0,
                max_odd=float(odd.max()) if odd.size else 0.0,
                mean_odd=float(odd.mean()) if odd.size else 0.0,
                zero_signal=False)


def mstr(m):
    if m.get("zero_signal"):
        return "СИГНАЛ ≡ 0 (все |X| = 0) — метрики не определены"
    return (f"min={fm(m['min'],5)} max={fm(m['max'],5)} mean={fm(m['mean'],5)} "
            f"flat={fm(m['flat'],5)} ptm={fm(m['ptm'],5)} zeros={m['zeros']}/{m['nfreq']}")


def agg_rows(rows):
    keys = list(rows[0].keys())
    res = {}
    for key in keys:
        vals = np.array([r[key] for r in rows], dtype=float)
        res[key] = (float(vals.mean()), float(vals.std()))
    return res


# ------------------------------------------------------------------ Часть A
def part_A1(primes):
    out()
    out("=" * 100)
    out("[A1] Окно Лежандра w_n = chi(n), n = 1..p-1 (chi(0)=0); X_k = sum chi(n) exp(-2pi i k n/p)")
    out("     Теория (Гаусс): X_k = chi(-k)*tau, |tau| = sqrt(p)  =>  |X_k| = sqrt(p), k = 1..p-1.")
    out(f"     {'p':>6} {'min|X|':>14} {'max|X|':>14} {'mean|X|':>14} {'sqrt(p)':>13} "
        f"{'max dev|X|':>11} {'max|X_k-chi(-k)tau|':>19} {'||tau|-sqrt(p)|':>16} {'|X_0|':>10}")
    worst = 0.0
    for p in primes:
        chi = legendre_array(p)
        X = np.fft.fft(chi)
        a = np.abs(X)[1:]
        tau = gauss_tau(p, chi)
        ck = chi[::-1][:p - 1]                       # chi(-k), k = 1..p-1
        dev_ident = float(np.max(np.abs(X[1:] - ck * tau)))
        dev = float(np.max(np.abs(a - math.sqrt(p))))
        worst = max(worst, dev)
        out(f"     {p:>6} {a.min():>14.6f} {a.max():>14.6f} {a.mean():>14.6f} {math.sqrt(p):>13.6f} "
            f"{dev:>11.2e} {dev_ident:>19.2e} {abs(abs(tau) - math.sqrt(p)):>16.2e} {abs(X[0]):>10.2e}")
    out(f"     ВЫВОД A1: |X_k| = sqrt(p) подтверждено; худшее отклонение = {worst:.2e}")
    out("     (X_0 = sum chi(n) = 0 — тождественно; DC-бин нулевой.)")


def part_A2(primes, extra_prime=1013):
    out()
    out("=" * 100)
    out("[A2] Индикатор QR: w_n = 1 при chi(n)=+1, иначе 0 (n = 1..p-1; w_0 = 0).")
    out("     Точное тождество: X_k = (chi(-k)*tau - 1)/2  (т.к. sum_{n=1}^{p-1} zeta^{-kn} = -1).")
    out("     p = 3 (mod 4): |X_k| = sqrt(p+1)/2 (константа!), но НЕ sqrt(p)/2.")
    out("     Нормировка (1+chi(n))/2 на всём Z_p (w_0 = 1/2): ровно |X_k| = sqrt(p)/2.")
    plist = list(primes)
    if extra_prime and is_prime(extra_prime) and extra_prime not in plist:
        plist.append(extra_prime)
    for p in plist:
        chi = legendre_array(p)
        tau = gauss_tau(p, chi)
        ck = chi[::-1][:p - 1]
        wq = (chi == 1).astype(float)
        Xq = np.fft.fft(wq)
        aq = np.abs(Xq)[1:]
        predq = np.abs(ck * tau - 1.0) / 2.0
        wf = (1.0 + chi) / 2.0
        Xf = np.fft.fft(wf)
        af = np.abs(Xf)[1:]
        predf = np.abs(ck * tau) / 2.0
        tag = "  [extra: p=1 mod 4]" if p == extra_prime else ""
        out()
        out(f"     p = {p} (p mod 4 = {p % 4}){tag}")
        out(f"       strict:  min={aq.min():.6f} max={aq.max():.6f} mean={aq.mean():.6f} "
            f"spread={aq.max() - aq.min():.2e}")
        out(f"         dev от точной формулы |chi(-k)tau-1|/2 : {np.max(np.abs(aq - predq)):.2e}")
        out(f"         dev от sqrt(p)/2                     : {np.max(np.abs(aq - math.sqrt(p) / 2)):.2e}")
        out(f"         dev от sqrt(p+1)/2                   : {np.max(np.abs(aq - math.sqrt(p + 1) / 2)):.2e}")
        out(f"         предсказанный диапазон |X_k| (pred)  : [{predq.min():.6f}, {predq.max():.6f}]; |X_0| = {(p - 1) / 2}")
        out(f"       full:    min={af.min():.6f} max={af.max():.6f} mean={af.mean():.6f} "
            f"spread={af.max() - af.min():.2e}")
        out(f"         dev от sqrt(p)/2                     : {np.max(np.abs(af - math.sqrt(p) / 2)):.2e}")
        out(f"         dev от точной формулы |chi(-k)tau|/2 : {np.max(np.abs(af - predf)):.2e}; |X_0| = {p / 2}")
    out()
    out("     ВЫВОД A2: буквальное окно (n=1..p-1) даёт при p≡3 mod 4 КОНСТАНТУ sqrt(p+1)/2")
    out("     (плоский спектр, но другой масштаб: относительное отличие от sqrt(p)/2 ~ 1/(2p));")
    out("     в точности sqrt(p)/2 получается в нормировке (1+chi)/2 (с весом 1/2 при n=0).")
    out("     При p≡1 mod 4 буквальный вариант ДВУХЗНАЧЕН: |X_k| in {(sqrt(p)-1)/2, (sqrt(p)+1)/2}.")


def part_A3(primes):
    out()
    out("=" * 100)
    out("[A3] Chu (комплексное унимодулярное окно). Проверяются три формы (n = 0..p-1):")
    out("     (a) exp(i*pi*n^2/p)     — буквальная форма задания;")
    out("     (b) exp(i*pi*n*(n+1)/p) — стандартная нечётная Zadoff-Chu;")
    out("     (c) exp(2*pi*i*n^2/p)   — вариант с чётным множителем u=2.")
    out("     Теория: правильная форма даёт |X_k| = sqrt(p) для всех k (полная квадратичная")
    out("     сумма Гаусса по mod p); форма (a) — полуцелый сдвиг (mod 2p), плоскость теряется.")
    for p in primes:
        n = np.arange(p)
        variants = [
            ("(a) pi*n^2/p", np.exp(1j * np.pi * n * n / p)),
            ("(b) pi*n(n+1)/p", np.exp(1j * np.pi * n * (n + 1) / p)),
            ("(c) 2pi*n^2/p", np.exp(2j * np.pi * n * n / p)),
        ]
        for name, w in variants:
            a = np.abs(np.fft.fft(w))
            out(f"     p={p:>5} {name:>16}: min={a.min():.6f} max={a.max():.6f} "
                f"mean={a.mean():.6f} max dev от sqrt(p) = {np.max(np.abs(a - math.sqrt(p))):.2e}; "
                f"|X_0| = {a[0]:.6f}")
    out("     ВЫВОД A3: |X_k| = sqrt(p) ПОДТВЕРЖДЕНО для форм (b) и (c) (откл. ~1e-12..1e-10);")
    out("     буквальная форма (a) НЕ плоская (min|X| = 1, max ≈ 1.34*sqrt(p)) — уточнение постановки.")


def canon(seq):
    n = len(seq)
    best = None
    for sign in (1, -1):
        a = [sign * v for v in seq]
        for sh in range(n):
            b = a[sh:] + a[:sh]
            for c in (b, b[::-1]):
                t = tuple(c)
                if best is None or t < best:
                    best = t
    return best


def part_A4():
    out()
    out("=" * 100)
    out("[A4] U-окна: вещественные унимодулярные (|w_n| = 1 <=> w_n = ±1).")
    out("     Perfect <=> |X_k| = const (все k, включая DC) <=> нулевые сайд-лопы автокорреляции.")
    tol = 1e-9

    out("     (а) Полный перебор всех 2^N знаковых последовательностей, N <= 16:")
    for N in range(1, 17):
        idx_all = np.arange(1 << N)
        S = (((idx_all[:, None] >> np.arange(N)) & 1) * 2.0 - 1.0)
        W = np.exp(-2j * np.pi * np.outer(np.arange(N), np.arange(N)) / N)
        a = np.abs(S @ W)
        spread = a.max(axis=1) - a.min(axis=1)
        ok = spread < tol * np.maximum(1.0, a.max(axis=1))
        idx = np.nonzero(ok)[0]
        if len(idx):
            classes = {}
            for i in idx:
                classes.setdefault(canon(S[i]), []).append(i)
            ex = ", ".join("".join("+" if v > 0 else "-" for v in c) for c in list(classes)[:3])
            note = " — тривиальный δ-импульс" if N == 1 else ""
            out(f"        N={N:>2}: perfect = {len(idx):>5} ({len(classes)} класс(а) эквивалентности; "
                f"пример: {ex}){note}")
        else:
            out(f"        N={N:>2}: perfect = 0")
    w4 = np.array([1.0, 1.0, 1.0, -1.0])
    a4 = np.abs(np.fft.fft(w4))
    out(f"     Явный пример (класс N=4): w = [1,1,1,-1] -> |X| = "
        f"{np.array2string(a4, precision=6)} (spread = {a4.max() - a4.min():.0e})")
    out("     Классика (Turyn 1968): perfect бинарных (±1) последовательностей при N > 4 нет;")
    out("     перебор N <= 16 это подтверждает: нетривиальный случай ровно один — N=4.")

    out("     (б) Полный перебор {±1,0} (плоский спектр; носитель = число ненулевых):")
    for N in range(1, 13):
        total = 3 ** N
        W = np.exp(-2j * np.pi * np.outer(np.arange(N), np.arange(N)) / N)
        hist = {}
        examples = {}
        for s0 in range(0, total, 100000):
            idx = np.arange(s0, min(s0 + 100000, total), dtype=np.int64)
            digs = (idx[:, None] // (3 ** np.arange(N))[None, :]) % 3
            S = digs.astype(float) - 1.0
            a = np.abs(S @ W)
            spread = a.max(axis=1) - a.min(axis=1)
            supp = (np.abs(S) > 0.5).sum(axis=1)
            ok = (spread < tol * np.maximum(1.0, a.max(axis=1))) & (supp > 0)
            for i in np.nonzero(ok)[0]:
                k = int(supp[i])
                hist[k] = hist.get(k, 0) + 1
                if k not in examples:
                    examples[k] = "".join("+" if v > 0.5 else "-" if v < -0.5 else "0"
                                          for v in S[i])
        cnt = sum(hist.values())
        hs = ", ".join(f"носитель {k}: {v}" for k, v in sorted(hist.items()))
        out(f"        N={N:>2}: perfect (ненулевых) = {cnt:>5}  ({hs})")
        nontriv = "; ".join(f"{examples[k]}" for k in sorted(examples) if k > 1)
        if nontriv:
            out(f"              примеры с носителем > 1: {nontriv}")

    out("     (в) Дополнение: вещественные perfect БЕЗ требования унимодулярности (мы проверяем,")
    out("         что ограничение относится именно к |w_n| = 1, а не к вещественности).")
    w3 = np.array([1.0, 1.0, -0.5])
    a3 = np.abs(np.fft.fft(w3))
    out(f"        N=3, w=[1,1,-0.5]: |X| = {np.array2string(a3, precision=8)}  "
        f"spread = {a3.max() - a3.min():.1e}")
    for N in (3, 5, 8, 16):
        w, dev = phase_real_perfect_example(N, seed=100 + N)
        if w is None:
            out(f"        N={N:>2}: фазовый синтез не нашёл вариант без нулевых отсчётов")
        else:
            extra = ""
            if N <= 8:
                extra = "; w = " + np.array2string(w, precision=4, max_line_width=250)
            out(f"        N={N:>2}: фазовый синтез: все w_n != 0 (min|w| = {np.abs(w).min():.3f}), "
                f"max dev |X_k| = {dev:.2e}{extra}")
    out("     ВЫВОД A4: nontrivial perfect ±1 — только N=4 ({+++-} и эквивалентные);")
    out("     для произвольных вещественных амплитуд perfect существуют для всех N >= 3 (фазовый синтез);")
    out("     комплексные унимодулярные perfect = Chu (A3).")


def phase_real_perfect_example(N, seed):
    """Вещественное окно с |X_k| = const: X_k = e^{i phi_k}, phi_{N-k} = -phi_k."""
    rng = np.random.default_rng(seed)
    for _ in range(200):
        phi = np.zeros(N)
        for k in range(1, N // 2 + 1):
            if 2 * k == N:
                phi[k] = math.pi if rng.random() < 0.5 else 0.0
            else:
                val = rng.uniform(0.0, 2 * math.pi)
                phi[k] = val
                phi[N - k] = -val
        w = np.fft.ifft(np.exp(1j * phi)).real
        if np.abs(w).min() > 1e-6:
            a = np.abs(np.fft.fft(w))
            return w, float(a.max() - a.min())
    return None, None


# ------------------------------------------------------------------ Часть B
def long_division_digits(p, b):
    """d_i = floor(b*r_i/p), r_{i+1} = b*r_i mod p. -> (ds, start, T)."""
    seen = {}
    ds = []
    r = 1
    while r not in seen:
        seen[r] = len(ds)
        d, r = divmod(b * r, p)
        ds.append(d)
    return ds, seen[r], len(ds) - seen[r]


def digits_of_length(ds, start, T, L):
    """Первые L цифр (период продлевается циклически)."""
    res = list(ds)
    while len(res) < L:
        res.append(ds[start + (len(res) - start) % T])
    return res[:L]


def part_B(ps=(13, 101, 251), n_real=20):
    out()
    out("=" * 100)
    out("[B] РАЗВЁРНУТЫЕ (UNFOLDED) ЦИФРЫ 1/p: d_i = floor(b*r_i/p), r_0 = 1, r_{i+1} = b*r_i mod p.")
    out("    Конвенция проекта: 'unfolded' = b > p; полная база = b mod p первообразный корень (T = p-1).")
    for p in ps:
        assert is_prime(p)
        g = smallest_prim_root(p)
        out()
        out("-" * 100)
        out(f"[B] p = {p}: наименьший первообразный корень g = {g}")
        out("  (1) БУКВАЛЬНЫЕ БАЗЫ ЗАДАНИЯ b ∈ {p+1, 2p, 10p} — все имеют ord_p(b) = 1!")
        for b in (p + 1, 2 * p, 10 * p):
            ds, start, T = long_division_digits(p, b)
            digits = digits_of_length(ds, start, T, p - 1)
            table = {(b * r) // p for r in range(1, p)}
            m = spec_metrics(digits)
            out(f"    b = {b:>6} (b mod p = {b % p}, ord = {order_mod(b, p)}, период T = {T}):")
            out(f"        различных цифр в первых p-1 = {len(set(digits))}/{p - 1}  "
                f"(НЕ все различны); таблица по остаткам r -> floor(b*r/p): "
                f"{len(table)} различных значений из {p - 1} (инъекция!)")
            out(f"        первые цифры: {digits[:10]}{'...' if len(digits) > 10 else ''}")
            out(f"        спектр: {mstr(m)}")
        out("  (2) ИСПРАВЛЕННЫЕ РАЗВЁРНУТЫЕ БАЗЫ b = g + m*p (m = 1, 2, 10): b mod p = g, ord = p-1:")
        for m_ in (1, 2, 10):
            b = g + m_ * p
            ds, start, T = long_division_digits(p, b)
            digits = digits_of_length(ds, start, T, p - 1)
            if len(ds) != p - 1 or T != p - 1:
                out(f"    b = {b}: ВНИМАНИЕ: T = {T} != p-1 — пропуск")
                continue
            d = np.array(digits, float)
            rseq = np.array([pow(b, i, p) for i in range(len(digits))], float)
            X = np.fft.fft(d)
            R = np.fft.fft(rseq)
            om = np.exp(2j * np.pi / len(d))
            kk = np.arange(len(d))
            dev25 = float(np.max(np.abs(X - (b - om ** kk) * R / p)))
            half = len(d) // 2
            dev_midy = float(np.max(np.abs(d[:half] + d[half:] - (b - 1))))
            a = np.abs(X)
            tol = 1e-9 * max(1.0, a.max())
            zeros_even = int((a[2::2] < tol).sum())
            m = spec_metrics(digits)
            out(f"    b = {b:>6} (m = {m_}): T = {len(digits)} = p-1; различных цифр {len(set(digits))}/{p - 1}; "
                f"цифры ∈ [{min(digits)}, {max(digits)}], нуля нет: {0 not in digits}")
            out(f"        спектр: {mstr(m)}; flat по нечётным k = {fm(m['flat_odd'], 5)}; "
                f"mean|X| по нечётным k = {fm(m['mean_odd'], 5)}")
            out(f"        M25: max|X_k - (b-ω^k)R_k/p| = {dev25:.2e}; "
                f"Миди d_i+d_(i+T/2) ≡ b-1: dev = {dev_midy:.2e}; "
                f"нулей на чётных k: {zeros_even}/{len(a[2::2])}")
            # --- сравнение с ансамблями
            rng = np.random.default_rng(20200913 + p * 10000 + b)
            rp = agg_rows([spec_metrics(rng.choice(b, size=p - 1, replace=False)) for _ in range(n_real)])
            rng2 = np.random.default_rng(20200913 + p * 10000 + b + 1)
            rows_sh = []
            for _ in range(n_real):
                sh = d.copy()
                rng2.shuffle(sh)
                rows_sh.append(spec_metrics(sh))
            shm = agg_rows(rows_sh)
            out(f"        random perm [0,{b - 1}]: mean|X| = {fm(rp['mean'][0], 5)} ± {fm(rp['mean'][1], 2)}; "
                f"min|X| = {fm(rp['min'][0], 4)}; max|X| = {fm(rp['max'][0], 5)}; "
                f"flat = {fm(rp['flat'][0], 4)} ± {fm(rp['flat'][1], 2)}; zeros = {rp['zeros'][0]:.0f}")
            out(f"        shuffle тех же цифр:  mean|X| = {fm(shm['mean'][0], 5)}; "
                f"min|X| = {fm(shm['min'][0], 4)}; max|X| = {fm(shm['max'][0], 5)}; "
                f"flat = {fm(shm['flat'][0], 4)} ± {fm(shm['flat'][1], 2)}")
    out()
    out("  ВЫВОД B1: буквальные базы {p+1, 2p, 10p} ВЫРОЖДЕНЫ (T = 1): 'все цифры различны' НЕВЕРНО;")
    out("  'окно-подобная' структура выполняется лишь для таблицы по остаткам (d = r, 2r, 10r — инъекция).")
    out("  ВЫВОД B2: корректные развёрнутые базы b = g + m*p дают T = p-1 и p-1 различных цифр,")
    out("  НО спектр цифровой последовательности НЕ белошумный: нули Миди на всех чётных k")
    out("  (flatness = 0), тогда как случайные перестановки и перемешивания тех же цифр дают flatness ~ e^{-gamma}.")


def main():
    out("=" * 100)
    out("E2 (wnw): ТОЧНЫЕ ПЛОСКОСПЕКТРАЛЬНЫЕ КОНСТРУКЦИИ + UNFOLDED-ЦИФРЫ РЕПТЕНДОВ")
    out(f"numpy {np.__version__}; полный вывод дублируется в {OUT_TXT.name}")
    out("=" * 100)
    primesA = [251, 1019, 4099]
    for p in primesA:
        assert is_prime(p), f"{p} не простое"
    part_A1(primesA)
    part_A2(primesA)
    part_A3(primesA)
    part_A4()
    part_B()
    OUT_TXT.write_text("\n".join(LINES) + "\n", encoding="utf-8")
    print(f"\n[saved] {OUT_TXT}")


if __name__ == "__main__":
    main()
