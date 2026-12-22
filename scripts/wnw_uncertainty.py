#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E8 (WnW): дискретный принцип неопределённости Донoho-Старка (Donoho-Stark)
и плоский спектр — численные проверки.

Соглашения (как в ath/docs/final/wnw/DEFINITIONS.md направления WnW):
  * окно w длины N; X = np.fft.fft(w) — ДПФ в минус-конвенции;
  * supp(w) = {n : w_n != 0}   (в скрипте — порог rtol*max|w|, rtol = 1e-12);
  * supp(X) = {k : |X_k| != 0} (аналогично); «значимый» носитель
    M(eps) = #{k : |X_k| > eps * max_k |X_k|}, eps = 1e-3 по умолчанию.

Теорема (Donoho-Stark 1989, циклический случай; см. также Matusiak-Ozaydin-
Przebinda и K. T. Smith 1990): для ненулевого w

        |supp w| * |supp X| >= N.

Равенство достигается (с точностью до сдвига/модуляции/множителя) ровно на
индикаторах подгрупп Z_N (гребёнках).

Количественная версия (элементарное следствие, доказательство — в заметке):
для любого B, |B| = M, доля спектральной энергии в B не превосходит m*M/N,
где m = |supp w|. Значит, чтобы удержать долю (1-eta) энергии, нужно
M >= (1-eta)*N/m. Скрипт считает M_eta (минимальное число бинов, удерживающих
>= 1-eta энергии).

Лемма о плоских окнах (наш элементарный вывод; заметка UNCERTAINTY.md):
если |X_k| = c > 0 при k = 1..N-1 и X_0 = d, причём d^2 != c^2 (в частности,
центрированное окно d = 0), то всякий ненулевой вычет tau есть разность двух
точек носителя: A - A = Z_N, откуда m(m-1)+1 >= N, т.е. m >~ sqrt(N).
При d^2 = c^2 («perfect», включая DC) ограничение не действует (пример: delta).

Только numpy; все seeds фиксированы, вывод детерминирован.
"""
import numpy as np
from itertools import combinations, product

SEEDS = list(range(10))
RTOL = 1e-12
EPS = 1e-3
GAMMA = 0.5772156649015329


# ------------------------- утилиты -------------------------

def dft(w):
    return np.fft.fft(np.asarray(w, dtype=complex))


def supp_time(w, rtol=RTOL):
    a = np.abs(np.asarray(w, dtype=complex))
    mx = float(a.max()) if a.size else 0.0
    if mx == 0.0:
        return 0
    return int(np.sum(a > rtol * mx))


def supp_freq(X, eps=None, rtol=None):
    a = np.abs(np.asarray(X))
    mx = float(a.max()) if a.size else 0.0
    if mx == 0.0:
        return 0
    th = rtol * mx if rtol is not None else (EPS if eps is None else eps) * mx
    return int(np.sum(a > th))


def topM_energy(X, eta=0.01):
    """Минимальное M: сумма M наибольших P_k >= (1-eta)*суммы всех P_k."""
    p = np.abs(np.asarray(X)) ** 2
    tot = float(p.sum())
    if tot == 0.0:
        return 0
    order = np.argsort(p)[::-1]
    c = np.cumsum(p[order])
    m = int(np.searchsorted(c, (1.0 - eta) * tot) + 1)
    return min(m, p.size)


def flatness(X):
    a = np.abs(np.asarray(X))[1:]
    p2 = a * a
    if p2.size == 0:
        return float('nan')
    if np.any(p2 == 0.0):
        return 0.0 if np.any(p2 > 0.0) else float('nan')
    return float(np.exp(np.mean(np.log(p2))) / np.mean(p2))


def max_zero_run(X, rtol=RTOL):
    """Максимальная длина циклической серии нулей в спектре (порог rtol*max)."""
    a = np.abs(np.asarray(X))
    mx = float(a.max())
    if mx == 0.0:
        return 0
    z = a <= rtol * mx
    if not np.any(z):
        return 0
    if np.all(z):
        return len(a)
    d = np.concatenate([z, z])
    best = cur = 0
    for v in d:
        cur = cur + 1 if v else 0
        best = max(best, cur)
    return min(best, len(a))


def make_w(perm):
    p = np.asarray(perm, dtype=float)
    n = len(p)
    if n == 1:
        return np.ones(1)
    return 2.0 * p / (n - 1.0) - 1.0


def fmt(x, nd=4):
    if isinstance(x, float) and np.isnan(x):
        return 'n/a'
    return f"{x:.{nd}g}"


# ------------------------- конкретные семейства -------------------------

def legendre_vec(p):
    chi = np.zeros(p)
    for i in range(1, p):
        chi[i] = 1.0 if pow(i, (p - 1) // 2, p) == 1 else -1.0
    return chi


def qr_strict(p):
    return (legendre_vec(p) > 0).astype(float)


def chu_window(N, u=1):
    n = np.arange(N)
    return np.exp(1j * np.pi * u * n * (n + 1) / N)


def legendre_perm_b(p):
    """Точная копия Legendre-perm B из E1 (окно длины p-1)."""
    chi = legendre_vec(p)
    chi1 = chi[1:]
    ip = np.where(chi1 > 0)[0]
    im = np.where(chi1 < 0)[0]
    npos, nneg = len(ip), len(im)
    xa = np.empty(p - 1, int)
    xa[ip] = np.arange(npos)
    xa[im] = npos + np.arange(nneg)
    xb = xa.copy()
    xb[im] = (p - 2) - (xa[im] - npos)
    return make_w(xb)


def mseq(m):
    """m-последовательность длины 2^m-1 со значениями +-1."""
    N = (1 << m) - 1
    for mask in range(3, 1 << m, 2):
        state = 1
        seen = set()
        bits = []
        ok = True
        for _ in range(N):
            if state in seen:
                ok = False
                break
            seen.add(state)
            bits.append(state & 1)
            fb = bin(state & mask).count('1') & 1
            state = (state >> 1) | (fb << (m - 1))
        if ok and len(bits) == N and state == 1:
            return N, (1.0 - 2.0 * np.array(bits)), mask
    return None, None, None


def nyquist_pair(N):
    w = np.zeros(N)
    w[0] = 1.0
    w[N // 2] = -1.0
    return w


def comb(N, d):
    return (np.arange(N) % d == 0).astype(float)


def sparse_random(N, m, seed):
    rng = np.random.default_rng(seed)
    sup = rng.choice(N, size=m, replace=False)
    w = np.zeros(N)
    w[sup] = rng.standard_normal(m)
    return w


# ------------------------- строки таблиц -------------------------

def row(name, w):
    w = np.asarray(w, dtype=complex)
    N = len(w)
    X = dft(w)
    a = np.abs(X)
    m = supp_time(w)
    M0 = supp_freq(X, rtol=RTOL)
    Me = supp_freq(X, eps=EPS)
    M10 = supp_freq(X, eps=0.1)
    return {
        'name': name, 'N': N, 'm': m, 'M0': M0, 'Me': Me, 'M10': M10,
        'slack0': m * M0 / N, 'slacke': m * Me / N,
        'flat': flatness(X), 'x0': float(a[0]),
        'cmax': float(a[1:].max()) if N > 1 else float('nan'),
        'X': X, 'w': w,
    }


def print_table(rows, title):
    print(f"\n### {title}")
    print("| окно | N | m | M0 | Me(1e-3) | M(0.1) | m*M0/N | m*Me/N | flat | |X0| | max|Xk|,k!=0 |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['name']} | {r['N']} | {r['m']} | {r['M0']} | {r['Me']} | {r['M10']} | "
              f"{fmt(r['slack0'], 5)} | {fmt(r['slacke'], 5)} | {fmt(r['flat'], 4)} | "
              f"{fmt(r['x0'], 4)} | {fmt(r['cmax'], 4)} |")


def print_random_perm_agg(N):
    print(f"\n### Случайные перестановки, N={N}: агрегат по 10 seeds")
    print("| метрика | mean | std | min | max |")
    print("|---|---|---|---|---|")
    keys = [('m', 'm'), ('M0', 'M0'), ('Me', 'Me(1e-3)'), ('slack0', 'm*M0/N'),
            ('slacke', 'm*Me/N'), ('flat', 'flat')]
    data = []
    for s in SEEDS:
        rng = np.random.default_rng(1000 + s)
        r = row(f"seed{s}", make_w(rng.permutation(N)))
        data.append(r)
    for k, name in keys:
        vals = np.array([r[k] for r in data], float)
        print(f"| {name} | {vals.mean():.4g} | {vals.std():.2g} | {vals.min():.4g} | {vals.max():.4g} |")
    return data


# ------------------------- количественная версия -------------------------

def quantitative_table(N=256):
    print(f"\n### C. Количественная версия (N={N}): сколько бинов удерживают (1-eta) энергии")
    print("теория: доля энергии в ЛЮБЫХ M бинах <= m*M/N  =>  M_eta >= (1-eta)*N/m.")
    print("| окно | m | M_eta(1e-2) | m*M_eta/N | M_eta(1e-3) | m*M_eta/N | порог (1-eta) |")
    print("|---|---|---|---|---|---|---|")
    for m in (1, 2, 4, 8, 16, 32, 64, 128):
        v1, v2, s1, s2 = [], [], [], []
        for s in range(5):
            w = sparse_random(N, m, 777 + 100 * m + s)
            X = dft(w)
            M1 = topM_energy(X, 0.01)
            M2 = topM_energy(X, 0.001)
            v1.append(M1)
            v2.append(M2)
            s1.append(m * M1 / N)
            s2.append(m * M2 / N)
        print(f"| разреж. случ. m={m} (5 seeds) | {m} | {np.mean(v1):.4g} | {np.mean(s1):.4g} | "
              f"{np.mean(v2):.4g} | {np.mean(s2):.4g} | 0.99 / 0.999 |")
    # экстремальные (насыщающие) случаи
    for d in (4, 16, 64):
        w = comb(N, d)
        X = dft(w)
        M1 = topM_energy(X, 0.01)
        M2 = topM_energy(X, 0.001)
        print(f"| гребёнка d={d} (m={N // d}) | {N // d} | {M1} | {N // d * M1 / N:.4g} | "
              f"{M2} | {N // d * M2 / N:.4g} | 0.99 / 0.999 |")
    e0 = np.zeros(N)
    e0[0] = 1.0
    X = dft(e0)
    M1 = topM_energy(X, 0.01)
    M2 = topM_energy(X, 0.001)
    print(f"| δ (m=1, плоский |X|) | 1 | {M1} | {M1 / N:.4g} | {M2} | {M2 / N:.4g} | 0.99 / 0.999 |")
    w = nyquist_pair(N)
    X = dft(w)
    M1 = topM_energy(X, 0.01)
    M2 = topM_energy(X, 0.001)
    print(f"| Nyquist пара (m=2) | 2 | {M1} | {2 * M1 / N:.4g} | {M2} | {2 * M2 / N:.4g} | 0.99 / 0.999 |")


# ------------------------- плоские окна: режимы и покрытие -------------------------

def profile_flat(name, w):
    w = np.asarray(w, dtype=complex)
    N = len(w)
    X = dft(w)
    a = np.abs(X)
    c = float(a[1:].max()) if N > 1 else float('nan')
    d0 = float(a[0])
    dev = float(np.max(np.abs(a[1:] - c)) / c) if c > 0 else float('nan')
    A = np.where(np.abs(w) > RTOL * np.abs(w).max())[0]
    m = len(A)
    D = set()
    for x in A:
        for y in A:
            D.add((int(x) - int(y)) % N)
    perfect = abs(d0 * d0 - c * c) <= 1e-9 * (c * c)
    print(f"| {name} | {N} | {m} | {fmt(c)} | {fmt(d0)} | {'да' if perfect else 'нет'} | "
          f"{m * (m - 1) + 1} | {len(D)} | {'да' if len(D) == N else 'нет'} | {fmt(dev, 3)} |")


def residual_flat(v, support, N):
    w = np.zeros(N)
    w[support] = v
    a2 = np.abs(dft(w)) ** 2
    K = N // 2
    r = a2[2:K + 1] - a2[1]
    return r / a2[1] if a2[1] > 0 else r * np.inf


def search_flat_real(N, m, seed=0, tries=2, iters=60):
    """Поиск вещественного центрированного окна (sum=0) с носителем support,
    у которого |X_1| = ... = |X_{N//2}|. Возвращает список решений."""
    K = N // 2
    neq = K - 1
    if neq <= 0:
        # N = 3: независимых частот всего одна пара (k=1,2), для вещественного
        # окна |X_1| = |X_2| автоматически; годится любое центрированное окно.
        sols = []
        for support in combinations(range(N), m):
            sup = np.array(support)
            v = np.zeros(m)
            v[0] = 1.0
            if m > 1:
                v[1] = -1.0
            v = v / np.linalg.norm(v)
            sols.append((sup.copy(), v.copy()))
        return sols
    rng = np.random.default_rng(seed)
    sols = []
    for support in combinations(range(N), m):
        sup = np.array(support)
        q, _ = np.linalg.qr(np.ones((m, 1)), mode='complete')
        B = q[:, 1:]
        for _ in range(tries):
            v = B @ rng.standard_normal(m - 1)
            v -= v.mean()
            nv = np.linalg.norm(v)
            if nv == 0:
                continue
            v /= nv
            for _ in range(iters):
                r = residual_flat(v, sup, N)
                if np.max(np.abs(r)) < 1e-12:
                    break
                J = np.zeros((neq, m))
                h = 1e-7
                for j in range(m):
                    vp = v.copy()
                    vp[j] += h
                    J[:, j] = (residual_flat(vp, sup, N) - r) / h
                JB = J @ B
                dth, *_ = np.linalg.lstsq(JB, -r, rcond=None)
                step = B @ dth
                sn = np.linalg.norm(step)
                if sn > 1.0:
                    step *= 1.0 / sn
                v = v + step
                v -= v.mean()
                nv = np.linalg.norm(v)
                if nv == 0:
                    break
                v /= nv
            if np.max(np.abs(residual_flat(v, sup, N))) < 1e-10:
                sols.append((sup.copy(), v.copy()))
                break
    return sols


# ------------------------- main -------------------------

def main():
    print("=" * 100)
    print("E8: дискретный принцип неопределённости Донoho-Старка и плоский спектр (WnW)")
    print("w длины N, X = fft(w);  UP: |supp w| * |supp X| >= N  (Donoho-Stark 1989).")
    print("M0: порог 1e-12*max|X| (точный носитель);  Me: порог 1e-3*max|X|;  M(0.1): 0.1*max|X|.")
    print("=" * 100)

    N = 256
    n = np.arange(N)
    e0 = np.zeros(N)
    e0[0] = 1.0

    # --- Таблица A: N = 256 ---
    rowsA = []
    rowsA.append(row("δ (w=e0)", e0))
    rowsA.append(row("константа w≡1", np.ones(N)))
    rowsA.append(row("пила сырая x_n=n", n.astype(float)))
    rowsA.append(row("пила центр. 2n/(N-1)-1", 2.0 * n / (N - 1) - 1.0))
    for d in (2, 4, 8, 16, 32, 64, 128, 256):
        rowsA.append(row(f"гребёнка d={d}: w=1{{n≡0 mod {d}}}", comb(N, d)))
    rowsA.append(row("Nyquist пара w=δ0-δ128", nyquist_pair(N)))
    for m in (2, 4, 8, 16, 32, 64, 128):
        rowsA.append(row(f"разреж. случ. m={m}", sparse_random(N, m, 20260913 + m)))
    rng = np.random.default_rng(1000)
    rowsA.append(row("случ. перестановка seed1000", make_w(rng.permutation(N))))
    print_table(rowsA, "A. N=256: δ, константа, пила, гребёнки, Nyquist, разреженные, перестановка")
    print_random_perm_agg(N)

    # --- Таблица B: точные эталоны 251/250/255 ---
    rowsB = []
    rowsB.append(row("Лежандр χ (N=251)", legendre_vec(251)))
    rowsB.append(row("QR-индикатор строгий (N=251)", qr_strict(251)))
    rowsB.append(row("Chu e^{iπn(n+1)/N} (N=251)", chu_window(251)))
    rowsB.append(row("Legendre-perm B (N=250)", legendre_perm_b(251)))
    Nm, s255, mask = mseq(8)
    rowsB.append(row(f"m-последовательность (N={Nm}, маска {mask})", s255))
    print_table(rowsB, "B. Точные эталоны: Лежандр, QR, Chu, Legendre-perm B, m-последовательность")

    # --- Секция «четыре семьи из задания» ---
    print("\n### D. Четыре семьи из задания: точка (m, M) и неравенство m*M >= N")
    print("| семья | N | m | Me(1e-3) | m*Me | m*Me/N >= 1? | flat |")
    print("|---|---|---|---|---|---|---|")
    chosen = [r for r in rowsA + rowsB if r['name'].startswith(('Лежандр', 'Chu', 'пила', 'случ. перестановка'))]
    for r in chosen:
        ok = 'да' if r['slacke'] >= 1.0 else 'НЕТ'
        print(f"| {r['name']} | {r['N']} | {r['m']} | {r['Me']} | {r['m'] * r['Me']} | "
              f"{fmt(r['slacke'], 5)} ({ok}) | {fmt(r['flat'], 4)} |")

    # --- Гипербола: сортировка по slack ---
    all_rows = rowsA + rowsB
    srt = sorted(all_rows, key=lambda r: r['slack0'])
    print("\n### E. Гипербола m*M0/N: отсортировано (ближайшие к равенству сверху)")
    print("| окно | N | m | M0 | m*M0/N | комментарий |")
    print("|---|---|---|---|---|---|")
    for r in srt[:14]:
        note = ''
        if abs(r['slack0'] - 1.0) < 1e-9:
            note = 'равенство (индикатор подгруппы / модуляция)'
        print(f"| {r['name']} | {r['N']} | {r['m']} | {r['M0']} | {fmt(r['slack0'], 6)} | {note} |")
    print("| ... | | | | | |")
    for r in srt[-4:]:
        print(f"| {r['name']} | {r['N']} | {r['m']} | {r['M0']} | {fmt(r['slack0'], 6)} | далеко от гиперболы |")

    # --- Серия нулей (лемма Донoho-Старка: нет m подряд идущих нулей) ---
    print("\n### F. Лемма о сериях нулей: в спектре нет m подряд идущих нулей (m = |supp w|)")
    print("| окно | m | max серия нулей | m-1 | проверка |")
    print("|---|---|---|---|---|")
    for r in all_rows:
        zr = max_zero_run(r['X'])
        if zr == 0:
            continue  # нет точных нулей — лемма тривиальна, не печатаем все
        status = 'да' if zr <= r['m'] - 1 else 'НЕТ'
        print(f"| {r['name']} | {r['m']} | {zr} | {r['m'] - 1} | {status} |")

    # --- C: количественная версия ---
    quantitative_table(256)

    # --- G: плоские окна: режимы и разностное покрытие ---
    print("\n### G. Плоские окна: режим d^2 vs c^2 и разностное покрытие носителя")
    print("r(τ) = (d^2-c^2)/N при τ≠0 (d=|X_0|, c=max_{k≠0}|X_k|). Если d^2≠c^2,")
    print("каждый ненулевой τ — разность двух точек носителя: A-A = Z_N, m(m-1)+1 >= N.")
    print("Если d^2=c^2 («perfect»), ограничение не действует (δ, Chu, m-посл.).")
    print("| окно | N | m | c | |X0| | d^2=c^2? | m(m-1)+1 | |A-A| | покрытие Z_N | max откл. от плоскости |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    profile_flat("Лежандр χ (p=251)", legendre_vec(251))
    profile_flat("QR-индикатор (p=251)", qr_strict(251))
    profile_flat("Chu (N=251)", chu_window(251))
    if Nm is not None:
        profile_flat(f"m-посл. (N={Nm})", s255)
    a4 = (np.sqrt(3.0) - 1.0) / 2.0
    c4 = -(1.0 + np.sqrt(3.0)) / 2.0
    profile_flat("центр. плоское N=4 (3 отвода)", np.array([a4, 1.0, c4, 0.0]))
    profile_flat("центр. плоское N=3 (2 отвода)", np.array([1.0, -1.0, 0.0]))
    e0s = np.zeros(251)
    e0s[0] = 1.0
    profile_flat("δ (N=251)", e0s)

    print(f"\n- N=4 конструкция: w = (a,1,c,0), a=(√3-1)/2={a4:.6f}, c=-(1+√3)/2={c4:.6f};")
    X4 = np.abs(dft(np.array([a4, 1.0, c4, 0.0])))
    print(f"  |X| = {np.round(X4, 12).tolist()} (все три ненулевые частоты равны 2)")

    # --- тернарный перебор: perfect-последовательности с нулями ---
    print("\n### H. Тернарный перебор {0,±1}: существуют ли плоские (perfect) окна с нулями?")
    for Nt in (7, 8):
        sols = []
        for vals in product((-1.0, 0.0, 1.0), repeat=Nt):
            w = np.array(vals)
            if not np.any(w):
                continue
            X = np.abs(dft(w))
            if float(X.max() - X.min()) <= 1e-8 * float(X.max()):
                sols.append(w.copy())
        if sols:
            ms = [int(np.sum(np.abs(w) > 0)) for w in sols]
            hist = {k: ms.count(k) for k in sorted(set(ms))}
            nontriv = [w for w in sols if int(np.sum(np.abs(w) > 0)) >= 2]
            print(f"- N={Nt}: найдено {len(sols)} (0,±1)-решений с плоским |X|; "
                  f"распределение m: {hist}")
            if nontriv:
                wmin = min(nontriv, key=lambda w: int(np.sum(np.abs(w) > 0)))
                prof = row(f"пример N={Nt}", wmin)
                print(f"  нетривиальный пример (m={prof['m']} < N={Nt}): {wmin.astype(int).tolist()}; "
                      f"M0={prof['M0']}, m*M0/N={fmt(prof['slack0'], 4)}, |X0|={fmt(prof['x0'], 4)}, "
                      f"c={fmt(prof['cmax'], 4)}")
        else:
            print(f"- N={Nt}: решений {{0,±1}} с плоским |X| не найдено")

    # --- I: мини-поиск минимального носителя ---
    print("\n### I. Мини-поиск: минимальный носитель ВЕЩЕСТВЕННОГО центрированного плоского окна")
    print("нижняя граница леммы: m >= ceil((1+sqrt(4N-3))/2); поиск Гаусса-Ньютона по носителям.")
    for Nx in (3, 4, 5, 6, 7, 8, 9):
        m_lo = int(np.ceil((1.0 + np.sqrt(4 * Nx - 3)) / 2.0))
        K = Nx // 2
        m_hi = max(m_lo, K + 1)
        found = None
        where = None
        for m in range(m_lo, m_hi + 1):
            sols = search_flat_real(Nx, m, seed=42, tries=2, iters=60)
            if sols:
                found = m
                where = sols[0]
                break
        if found is None:
            print(f"- N={Nx}: граница m>={m_lo}; решения при m<={m_hi} не найдены (поиск не исчерпывающий)")
        else:
            sup, v = where
            X = np.abs(dft(np.zeros(Nx) + 0))  # placeholder, ниже пересчёт
            w = np.zeros(Nx)
            w[sup] = v
            X = np.abs(dft(w))
            c = float(X[1:].max())
            dev = float(np.max(np.abs(X[1:] - c)) / c)
            print(f"- N={Nx}: граница m>={m_lo}; НАЙДЕНО m={found} (m(m-1)+1={found * (found - 1) + 1} >= {Nx}); "
                  f"support={sup.tolist()}; v={np.round(v, 6).tolist()}; откл.={dev:.1e}")

    # --- Итоговая проверка ---
    print("\n### J. Итоговая проверка неравенства")
    bad = [r for r in all_rows if r['slack0'] < 1.0 - 1e-9]
    print(f"проверено окон: {len(all_rows)}; нарушений m*M0 >= N: {len(bad)}")
    mn = min(all_rows, key=lambda r: r['slack0'])
    print(f"минимум m*M0/N = {fmt(mn['slack0'], 6)} у «{mn['name']}» (равенство: гребёнки/δ/константа/Nyquist)")
    mx = max(all_rows, key=lambda r: r['slack0'])
    print(f"максимум m*M0/N = {fmt(mx['slack0'], 6)} у «{mx['name']}»")


if __name__ == '__main__':
    main()
