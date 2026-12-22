#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
W2-F5 — композиции окон: свёртка / произведение / сумма и плоскость спектра.

ПРОВЕРЯЕМЫЕ DFT-ТОЖДЕСТВА (минус-конвенция np.fft / WN-1 §2, DEFINITIONS.md):
  (T1) свёртка:      F(w ∗ v)_k = Fw_k · Fv_k,   (w∗v)_n = Σ_j w_j v_{(n−j) mod N};
  (T2) произведение: F(w · v)_k = (Fw ∗ Fv)_k / N;
  (T3) сумма:        F(w + v)_k = Fw_k + Fv_k.

СЛЕДСТВИЯ ДЛЯ ПЛОСКОСТИ (SFM = 1 ⟺ |X_k| ≡ const, k ≠ 0):
  (C1) |F(w∗v)| = |Fw|·|Fv| поточечно ⇒ свёртка ДВУХ плоских окон плоская
       (|F| ≡ cd); свёртка плоского с произвольным сохраняет ФОРМУ спектра второго
       (при |Fw| ≡ c: SFM(w∗v) = SFM(v)); свёртка не «лечит» не-плоскость.
  (C2) произведение: спектр = свёртка спектров / N — плоскость в общем случае
       разрушается (исключения вырожденные: δ, тон-множитель, λ-масштаб).
  (C3) сумма: F = сумма спектров; сохранение — только при согласованных фазах
       (w + λw; w + const — сдвиг только DC; w + 0); типично — флуктуации,
       у сдвинутой копии — точные нули ⇒ SFM = 0.

СЕТКИ И ОКНА:
  N ∈ {16, 32, 64}: Chu = e^{iπn²/N} (плоское, комплексное), Rand (перестановка
      x ↦ 2x/(N−1) − 1, фиксированные seed), Saw = 2n/(N−1) − 1, δ = e_0, 1 = const;
  p ∈ {17, 31, 61} (простые; «Лежандр, где N подходит»): Leg = χ(n) (плоское, √p),
      Chu = e^{iπn(n+1)/p} (нечётная форма, плоское), Rand, Saw.

МЕТРИКИ: max|X_k|, разброс (max−min)/mean по |X_k|, SFM (k = 1..N−1, канон WN-1 §3.2:
нулевой бин — по относительному порогу 1e−10 — даёт SFM = 0; все нули ⇒ н/д).

Вывод — markdown-таблицы в stdout; отчёт: ath/research/wnw_compositions_report.md.
Воспроизведение:  python3 ath/research/wnw_compositions.py   (только numpy).
"""

import numpy as np

GAMMA = 0.5772156649015329
E_GAMMA = float(np.exp(-GAMMA))              # 0.56146 — эталон белого шума
E_2GAMMA = float(np.exp(-2.0 * GAMMA))       # 0.31515 — свёртка двух независимых белых
SEED0 = 20260913
ZERO_REL = 1e-10


# ----------------------------------------------------------------- метрики
def fmt(x, p=4):
    if x is None:
        return 'н/д'
    try:
        f = float(x)
    except (TypeError, ValueError):
        return str(x)
    if np.isnan(f):
        return 'н/д'
    if f == 0.0:
        return '0'
    return f'{f:.{p}g}'


def sfm_from_mag(mag):
    """SFM по канону WN-1 §3.2 (k = 1..N−1) для массива амплитуд |X_k|.

    Вырожденные случаи: max = 0 → н/д (0/0); min ≤ ZERO_REL·max (численный нуль) → 0.
    """
    a = np.asarray(mag, dtype=float)[1:]
    if a.size == 0:
        return float('nan')
    amax = float(a.max())
    if amax == 0.0:
        return float('nan')
    if float(a.min()) <= ZERO_REL * amax:
        return 0.0
    P = a ** 2
    return float(np.exp(np.mean(np.log(P))) / np.mean(P))


def flatness(X):
    return sfm_from_mag(np.abs(X))


def stats(w):
    """Метрики окна: max/min/mean|X_k| (k≠0), разброс, SFM, |X_0|, число нуль-бинов."""
    X = np.fft.fft(np.asarray(w))
    a = np.abs(X[1:])
    out = dict(max_abs=float('nan'), min_abs=float('nan'), mean_abs=float('nan'),
               scat=float('nan'), sfm=float('nan'), x0=float(abs(X[0])), nzeros=0,
               dc_only=False)
    if a.size == 0:
        return out
    amax = float(a.max()); amin = float(a.min()); amean = float(a.mean())
    out['max_abs'], out['min_abs'], out['mean_abs'] = amax, amin, amean
    amax_all = float(np.max(np.abs(X)))
    # «спектр — только DC»: ненулевые частоты на уровне машинного нуля
    if amax_all > 0.0 and amax <= 1e-12 * amax_all:
        out['dc_only'] = True
        out['nzeros'] = int(a.size)
        return out
    if amax > 0.0 and amean > 0.0:
        out['scat'] = (amax - amin) / amean
        out['nzeros'] = int((a <= ZERO_REL * amax).sum())
    out['sfm'] = sfm_from_mag(np.abs(X))
    return out


# ----------------------------------------------------------------- операции
def cconv(w, v):
    """Циклическая свёртка: (w∗v)_n = Σ_j w_j v_{(n−j) mod N}."""
    return np.fft.ifft(np.fft.fft(np.asarray(w)) * np.fft.fft(np.asarray(v)))


def cconv_direct(w, v):
    """Прямая O(N²) свёртка — контроль конвенции."""
    N = len(w)
    out = np.empty(N, dtype=complex)
    for n in range(N):
        s = 0.0 + 0.0j
        for j in range(N):
            s += w[j] * v[(n - j) % N]
        out[n] = s
    return out


def relmax(a, b, floor=1.0):
    """max|a−b| / max(max|b|, floor) — относительное отклонение с абсолютным полом.

    Пол floor = 1.0 не даёт вырожденным парам (обе величины ~1e−16) давать
    «отклонение 1.0» на численном шуме: в таких случаях отклонение честно
    измеряется в абсолютной шкале (результат ~1e−16 при входах O(1)).
    """
    a = np.asarray(a); b = np.asarray(b)
    den = max(float(np.max(np.abs(b))), floor)
    return float(np.max(np.abs(a - b)) / den)


# ----------------------------------------------------------------- окна
def perm_window(x):
    x = np.asarray(x, dtype=float)
    N = len(x)
    return 2.0 * x / (N - 1) - 1.0


def legendre_vec(p):
    chi = np.zeros(p)
    for i in range(1, p):
        chi[i] = 1.0 if pow(i, (p - 1) // 2, p) == 1 else -1.0
    return chi


def delta(N):
    d = np.zeros(N)
    d[0] = 1.0
    return d


def windows_even(N):
    n = np.arange(N)
    rng = np.random.default_rng(SEED0)
    return {
        'Chu': np.exp(1j * np.pi * n ** 2 / N),
        'Rand': perm_window(rng.permutation(N)),
        'Rand2': perm_window(rng.permutation(N)),
        'Saw': 2.0 * n / (N - 1) - 1.0,
        'δ': delta(N),
        '1': np.ones(N),
    }


def windows_prime(p):
    n = np.arange(p)
    rng = np.random.default_rng(SEED0 + 1)
    return {
        'Leg': legendre_vec(p),
        'Chu': np.exp(1j * np.pi * n * (n + 1) / p),
        'Rand': perm_window(rng.permutation(p)),
        'Rand2': perm_window(rng.permutation(p)),
        'Saw': 2.0 * n / (p - 1) - 1.0,
        'δ': delta(p),
        '1': np.ones(p),
    }


PAIRS_EVEN = [('Chu', 'Chu'), ('Chu', 'Rand'), ('Chu', 'Rand2'), ('Chu', 'Saw'),
              ('Chu', 'δ'), ('Rand', 'Rand'), ('Rand', 'Rand2'), ('Rand', 'Saw'),
              ('Rand', 'δ'), ('Saw', 'Saw'), ('Saw', 'δ'), ('δ', 'δ')]

PAIRS_PRIME = [('Leg', 'Leg'), ('Leg', 'Chu'), ('Leg', 'Rand'), ('Leg', 'Saw'),
               ('Leg', 'δ'), ('Chu', 'Chu'), ('Chu', 'Rand'), ('Chu', 'Saw'),
               ('Rand', 'Rand'), ('Rand', 'Rand2'), ('Rand', 'Saw'), ('Saw', 'Saw')]


# ----------------------------------------------------------------- пара
def pair_row(W, wn, vn):
    w, v = np.asarray(W[wn]), np.asarray(W[vn])
    N = len(w)
    Xw, Xv = np.fft.fft(w), np.fft.fft(v)
    conv, prod, summ = cconv(w, v), w * v, w + v
    Xc, Xp, Xs = np.fft.fft(conv), np.fft.fft(prod), np.fft.fft(summ)
    sw, sv = stats(w), stats(v)
    sc, sp, ssu = stats(conv), stats(prod), stats(summ)
    pred_mag = np.abs(Xw) * np.abs(Xv)
    chk = dict(T1=relmax(Xc, Xw * Xv), T1mag=relmax(np.abs(Xc), pred_mag),
               T2=relmax(Xp, cconv(Xw, Xv) / N), T3=relmax(Xs, Xw + Xv),
               pred_sfm=sfm_from_mag(pred_mag), flat_transfer=None, sfm_eq_v=None)
    if sw['scat'] <= 1e-9:                       # w — плоское ⇒ |F(conv)| = c|Fv|
        chk['flat_transfer'] = relmax(np.abs(Xc)[1:], pred_mag[1:])
        if not (np.isnan(sc['sfm']) or np.isnan(sv['sfm'])):
            chk['sfm_eq_v'] = abs(sc['sfm'] - sv['sfm'])
    return dict(wn=wn, vn=vn, N=N, sw=sw, sv=sv, sc=sc, sp=sp, ssu=ssu, chk=chk)


def conv_note(r):
    sc = r['sc']
    if np.isnan(sc['sfm']):
        return 'вырожд.: все k≠0 — нули'
    if sc['scat'] <= 1e-9:
        return 'ПЛОСКИЙ'
    eq = r['chk']['sfm_eq_v']
    if eq is not None and eq <= 1e-9:
        return '= SFM(v) (перенос формы)'
    if abs(sc['sfm'] - r['chk']['pred_sfm']) <= 1e-9:
        return '= SFM(|Fw||Fv|)'
    if sc['sfm'] == 0.0:
        return 'нуль-бины: SFM = 0'
    return '—'


def print_pair_tables(N, W, pairs):
    rows = [pair_row(W, a, b) for a, b in pairs]
    print(f"\n#### Парные композиции, N = {N}\n")
    print("**SFM** (k = 1..N−1):\n")
    print("| w | v | SFM(w) | SFM(v) | SFM(w∗v) | SFM предск. (|Fw||Fv|) | SFM(w·v) | SFM(w+v) | эффект свёртки |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['wn']} | {r['vn']} | {fmt(r['sw']['sfm'])} | {fmt(r['sv']['sfm'])} | "
              f"{fmt(r['sc']['sfm'])} | {fmt(r['chk']['pred_sfm'])} | {fmt(r['sp']['sfm'])} | "
              f"{fmt(r['ssu']['sfm'])} | {conv_note(r)} |")
    print("\n**Разброс (max−min)/mean по |X_k|:**\n")
    print("| w | v | разброс(w) | разброс(v) | разброс(w∗v) | разброс(w·v) | разброс(w+v) |")
    print("|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['wn']} | {r['vn']} | {fmt(r['sw']['scat'])} | {fmt(r['sv']['scat'])} | "
              f"{fmt(r['sc']['scat'])} | {fmt(r['sp']['scat'])} | {fmt(r['ssu']['scat'])} |")
    print("\n**max|X_k|:**\n")
    print("| w | v | max(w∗v) | max(w·v) | max(w+v) |")
    print("|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['wn']} | {r['vn']} | {fmt(r['sc']['max_abs'])} | "
              f"{fmt(r['sp']['max_abs'])} | {fmt(r['ssu']['max_abs'])} |")


# ----------------------------------------------------------------- спец-операции
def spec_ops(N, W, names):
    n = np.arange(N)
    tone = np.exp(2j * np.pi * n / N)
    print(f"\n#### Спец-операции, N = {N}\n")
    print("| окно | операция | SFM | разброс | max\\|X\\| | проверка / примечание |")
    print("|---|---|---|---|---|---|")

    def mstr(st):
        if st.get('dc_only') or st['max_abs'] < 1e-9:
            return '≈0'
        return fmt(st['max_abs'])

    for name in names:
        w = np.asarray(W[name])
        Xw = np.fft.fft(w)
        st0 = stats(w)
        print(f"| {name} | identity | {fmt(st0['sfm'])} | {fmt(st0['scat'])} | "
              f"{mstr(st0)} | базовая строка |")
        # w ∗ δ — тождество
        res = cconv(w, W['δ'])
        st = stats(res)
        dev = relmax(np.fft.fft(res), Xw)
        print(f"| {name} | w∗δ | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | "
              f"тождество: max|F−F_w|/max|F_w| = {fmt(dev)} |")
        # w ∗ 1 — DC-коллапс
        S = complex(np.sum(w))
        total = float(np.sum(np.abs(w)))
        res = cconv(w, W['1'])
        st = stats(res)
        cerr = float(np.max(np.abs(res - S)))
        annih = abs(S) <= 1e-12 * total
        note = f"(w∗1)_n ≡ S_w = {S.real:.4g}{S.imag:+.4g}j; const-err {fmt(cerr)}; спектр — только DC"
        if annih:
            note += '; S_w = 0 (машинно) ⇒ нулевое окно — аннигиляция'
            st = dict(st); st.update(sfm=float('nan'), scat=float('nan'), max_abs=0.0)
        print(f"| {name} | w∗1 | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | {note} |")
        # w + 1 — сдвиг только DC
        res = w + W['1']
        st = stats(res)
        dev = relmax(np.fft.fft(res)[1:], Xw[1:])
        print(f"| {name} | w+1 | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | "
              f"инвариант k≠0: dev = {fmt(dev)}; X_0 += N |")
        # w + i·w — согласованная фаза (масштаб)
        res = w + 1j * w
        st = stats(res)
        print(f"| {name} | w+i·w | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | "
              f"= (1+i)·w — масштаб; SFM совпадает с базовой |")
        # w · tone — сдвиг частот
        res = w * tone
        st = stats(res)
        dev = relmax(np.fft.fft(res), np.roll(Xw, 1))
        note = f"X′_k = X_(k−1): dev = {fmt(dev)}"
        if st['nzeros'] > 0 and st['sfm'] == 0.0:
            note += f"; нуль-бинов {st['nzeros']} (наследие X_0 = 0)"
        print(f"| {name} | w·tone | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | {note} |")
        # w · conj(w)
        res = w * np.conj(w)
        st = stats(res)
        note = '= |w_n|²'
        if st.get('dc_only'):
            note += '; константа ⇒ в спектре только DC'
        print(f"| {name} | w·conj(w) | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | {note} |")
        # w + roll(w,1)
        res = w + np.roll(w, 1)
        st = stats(res)
        note = 'нуль-бины: SFM = 0' if (st['nzeros'] > 0 and st['sfm'] == 0.0) else '—'
        print(f"| {name} | w+roll(w,1) | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | "
              f"нуль-бинов: {st['nzeros']}; {note} |")
        # w ∗ roll(w,1)
        res = cconv(w, np.roll(w, 1))
        st = stats(res)
        print(f"| {name} | w∗roll(w,1) | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | "
              f"для плоского w: |F| = |Fw|² = const |")
        # w · roll(w,1)
        res = w * np.roll(w, 1)
        st = stats(res)
        print(f"| {name} | w·roll(w,1) | {fmt(st['sfm'])} | {fmt(st['scat'])} | {mstr(st)} | — |")


# ----------------------------------------------------------------- ансамбль
def ensemble(N, nseeds=12):
    keys = ['rand', 'conv_indep', 'conv_self', 'prod', 'sum']
    data = {k: [] for k in keys}
    for s in range(1, nseeds + 1):
        rng = np.random.default_rng(1000 + s)
        w = perm_window(rng.permutation(N))
        v = perm_window(rng.permutation(N))
        data['rand'].append(flatness(np.fft.fft(w)))
        data['conv_indep'].append(flatness(np.fft.fft(cconv(w, v))))
        data['conv_self'].append(flatness(np.fft.fft(cconv(w, w))))
        data['prod'].append(flatness(np.fft.fft(w * v)))
        data['sum'].append(flatness(np.fft.fft(w + v)))
    pred = {'rand': E_GAMMA, 'conv_indep': E_2GAMMA, 'conv_self': E_2GAMMA / 2.0,
            'prod': float('nan'), 'sum': float('nan')}
    names = {'rand': 'Rand (база)', 'conv_indep': 'Rand∗Rand2 (независ.)',
             'conv_self': 'Rand∗Rand (самосвёртка)', 'prod': 'Rand·Rand2', 'sum': 'Rand+Rand2'}
    print(f"\n#### Ансамбль случайных перестановок, N = {N}, seeds 1001..{1000 + nseeds}\n")
    print("| композиция | mean SFM | std | предсказание | mean/предск. |")
    print("|---|---|---|---|---|")
    for k in keys:
        vals = np.array(data[k], float)
        pr = pred[k]
        ratio = '—' if np.isnan(pr) else fmt(vals.mean() / pr)
        print(f"| {names[k]} | {fmt(vals.mean())} | {fmt(vals.std(), 3)} | {fmt(pr) if not np.isnan(pr) else '—'} | {ratio} |")
    return data


# ----------------------------------------------------------------- main
def main():
    print("# W2-F5: композиции окон — свёртка / произведение / сумма")
    print(f"numpy {np.__version__} | seed0 = {SEED0} | ZERO_REL = {ZERO_REL:g}")
    print(f"ориентиры: e^-γ = {E_GAMMA:.6f}, e^-2γ = {E_2GAMMA:.6f}, e^-2γ/2 = {E_2GAMMA / 2:.6f}")

    grids = ([(N, windows_even(N), PAIRS_EVEN) for N in (16, 32, 64)]
             + [(p, windows_prime(p), PAIRS_PRIME) for p in (17, 31, 61)])

    # ---------------- §1: тождества
    T1 = T1m = T2 = T3 = 0.0
    sfm_pred_dev = 0.0
    sfm_v_dev = 0.0
    n_flat_pairs = n_flat_conv = 0
    for N, W, pairs in grids:
        for a, b in pairs:
            r = pair_row(W, a, b)
            T1 = max(T1, r['chk']['T1'])
            T1m = max(T1m, r['chk']['T1mag'])
            T2 = max(T2, r['chk']['T2'])
            T3 = max(T3, r['chk']['T3'])
            if not (np.isnan(r['sc']['sfm']) or np.isnan(r['chk']['pred_sfm'])):
                sfm_pred_dev = max(sfm_pred_dev, abs(r['sc']['sfm'] - r['chk']['pred_sfm']))
            if r['chk']['sfm_eq_v'] is not None:
                sfm_v_dev = max(sfm_v_dev, r['chk']['sfm_eq_v'])
            both_flat = (r['sw']['scat'] <= 1e-9) and (r['sv']['scat'] <= 1e-9)
            if both_flat:
                n_flat_pairs += 1
                if r['sc']['scat'] <= 1e-9:
                    n_flat_conv += 1
    W16 = windows_even(16)
    dev_direct = relmax(cconv(W16['Rand'], W16['Rand2']),
                        cconv_direct(W16['Rand'], W16['Rand2']))
    print("\n## §1. Точность DFT-тождеств (максимум по всем сеткам и парам)\n")
    print("| тождество | max относительное отклонение |")
    print("|---|---|")
    print(f"| T1: F(w∗v) = Fw·Fv (комплексно) | {T1:.2e} |")
    print(f"| T1m: &#124;F(w∗v)&#124; = &#124;Fw&#124;·&#124;Fv&#124; | {T1m:.2e} |")
    print(f"| T2: F(w·v) = (Fw∗Fv)/N | {T2:.2e} |")
    print(f"| T3: F(w+v) = Fw + Fv | {T3:.2e} |")
    print(f"| (w∗v) прямой O(N²) vs БПФ (N=16, Rand,Rand2) | {dev_direct:.2e} |")
    print(f"| max &#124;SFM(w∗v) − SFM(&#124;Fw&#124;·&#124;Fv&#124;)&#124; | {sfm_pred_dev:.2e} |")
    print(f"| max &#124;SFM(w∗v) − SFM(v)&#124; при плоском w | {sfm_v_dev:.2e} |")
    print(f"| пар с обоими плоскими окнами: {n_flat_pairs}; из них свёртка плоская: {n_flat_conv} | — |")

    # ---------------- §2: парные таблицы
    print("\n## §2. Парные композиции: SFM / разброс / max|X|")
    for N, W, pairs in grids:
        print_pair_tables(N, W, pairs)

    # ---------------- §3: спец-операции
    print("\n## §3. Спец-операции: δ, const, тон, сдвиг")
    spec_ops(64, windows_even(64), ['Chu', 'Rand', 'Saw'])
    spec_ops(16, windows_even(16), ['Chu', 'Rand'])
    spec_ops(61, windows_prime(61), ['Leg', 'Chu'])

    # ---------------- §3b: фазовая согласованность Leg + δ
    print("\n#### Дополнительный контроль: Leg + δ — сумма с согласованными фазами\n")
    print("| p | p mod 4 | arg τ(χ) | SFM(Leg+δ) | разброс | min..max \\|X\\| | профиль |")
    print("|---|---|---|---|---|---|---|")
    for p in (7, 11, 13, 17, 19, 23, 31, 43, 47, 61):
        W = windows_prime(p)
        win = W['Leg'] + W['δ']
        st = stats(win)
        tau_ph = float(np.angle(np.fft.fft(W['Leg'])[1]))
        prof = '√(p+1)' if p % 4 == 3 else 'два значения √p±1'
        print(f"| {p} | {p % 4} | {tau_ph:+.5f} | {fmt(st['sfm'])} | {fmt(st['scat'])} | "
              f"{fmt(st['min_abs'])}..{fmt(st['max_abs'])} | {prof} |")

    # ---------------- §4: ансамбль
    print("\n## §4. Ансамбль: количественная проверка предсказаний")
    ensemble(64, 20)
    ensemble(16, 12)


if __name__ == '__main__':
    main()
