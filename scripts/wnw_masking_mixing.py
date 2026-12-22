#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
W2-M1 — модельное «маскирование» данных: скорость выхода на белость.
(эксперимент направления WnW/White-Noise Windows, задача W2-M1)

АБСТРАКТНАЯ МОДЕЛЬ (без реального алгоритма)
--------------------------------------------
Данные x (длина M = 100000, значения 0..255) обрабатываются итерациями t = 1..20:

    x_i <- mat_t[ x_i XOR key_t(i mod 512) ],

где mat_t — перестановка 0..255 (S-бокс), обновляемая каждый шаг по правилам-кандидатам:

    (а) static    — одна фиксированная случайная перестановка (не обновляется);
    (б) rotate    — сдвиг списка (rotate) + дополнение: mat_t[x] = 255 - mat_{t-1}[(x-1) mod 256];
    (в) rand      — свежая случайная перестановка на каждом шаге (верхняя граница, «идеальные окна»);
    (г) affine    — mat_t[x] = (a_t*x + b_t) mod 256, a_t = 2*(t mod 128)+1, b_t = (17t) mod 256
                    (a_t нечётно => биекция; «дёшево, детерминированно»);
    (д) rolnot    — композиция ролов/нотов (реконструкция по анонсу W2-G1, сами результаты G1
                    в дереве отсутствуют): mat_t[x] = NOT(ROL^{k_t}(mat_{t-1}[x])), k_t = (3t) mod 8.

Ключевое «окно» key_t(j), j = i mod 512 (окно длины 512, применяется циклически); расписания:
    S1 «fixed-white»   — одно белое окно (iid U{0..255}, 512 байт), НЕ меняется (модель многоразовой маски);
    S2 «fresh-white»   — свежее белое окно на каждой итерации (модель одноразовой маски);
    S3 «counter-cheap» — дешёвое детерминированное окно key_t(j) = (j + t) mod 256 (без RNG).

ДАННЫЕ
------
    DS-const  — все байты 0x41 (низкоэнтропийные);
    DS-struct — частично структурированные: псевдотекст (буквы с частотами английского; iid,
                зафиксированный seed) + паттерны: рампа (i mod 251), повтор 12-байтового паттерна,
                нули, 0x41-заливка.

МЕТРИКИ (по итерациям t = 1..20)
--------------------------------
    H1          — энтропия символа (по всему потоку, бит);
    chi2_M      — статистика и p-value равномерности значений по всему потоку (256 бинов);
    chi2_W      — то же по первому окну 4096 байт (операционная «белость окна»);
    SFM4096     — проекция плоскостности: SFM спектра окна 4096 (DC исключён; если есть нулевой бин, SFM:=0,
                  канон wnw/DEFINITIONS.md §3.2); для одной реализации «белого шума» SFM ~ e^{-gamma};
    SFM512      — SFM спектра шаблона (первые 512 байт);
    ac_max      — максимум |r(tau)/r(0)| по tau = 1..64 для окна 4096 (автокорреляция);
    rho512      — r(512)/r(0) (лаг, равный длине окна: индикатор остаточной периодичности).

КРИТЕРИИ «ПРАКТИЧЕСКИ БЕЛОГО» (число итераций до белости)
---------------------------------------------------------
    Критерий M (буквально из постановки): chi2_M: p > 0.01 И SFM4096 в [e^{-gamma}*(1-0.1), e^{-gamma}*(1+0.1)].
    Критерий W (оконный, операционный):   chi2_W: p > 0.01 И тот же SFM-интервал.
    Модель ТОЧЕЧНАЯ, ключ зависит только от (i mod 512) => для константных данных поток имеет
    ТОЧНЫЙ период 512 (см. §1 отчёта) — критерий M+SFM там недостижим в принципе; это главный
    честный вывод, а не дефект прогона.

Все числа воспроизводимы одним запуском (только numpy; seeds зафиксированы):
    python3 ath/research/wnw_masking_mixing.py
"""
import numpy as np
from math import erfc, sqrt

M = 100_000
WIN = 512
TMAX = 20
GAMMA = 0.5772156649015329
E_GAMMA = np.exp(-GAMMA)                 # 0.56146...
SFM_LO = E_GAMMA * 0.9
SFM_HI = E_GAMMA * 1.1
P_THR = 0.01
SEEDS = (20260913, 20260914, 20260915)   # [0] — основной прогон для траекторий; все — для t*
SEED = SEEDS[0]

MECH_NAMES = ['(а) static', '(б) rotate', '(в) rand', '(г) affine', '(д) rolnot']
SCHED_NAMES = ['S1 fixed-white', 'S2 fresh-white', 'S3 counter-cheap']
DS_NAMES = ['DS-const', 'DS-struct']


# ------------------------------------------------------------------ метрики
def H1(x):
    p = np.bincount(x, minlength=256) / len(x)
    v = float(-np.sum(p * np.log2(p + 1e-12)))
    return 0.0 if abs(v) < 1e-12 else v


def chi2_p(counts):
    """chi2 + p-value (Wilson-Hilferty)."""
    n = counts.sum()
    e = n / len(counts)
    df = len(counts) - 1
    chi = float(((counts - e) ** 2 / e).sum())
    z = ((chi / df) ** (1.0 / 3.0) - (1 - 2.0 / (9 * df))) / sqrt(2.0 / (9 * df))
    return chi, float(0.5 * erfc(z / sqrt(2.0)))


def sfm_window(x):
    """SFM канона wnw: DC исключён; нулевой бин => 0.0."""
    X = np.abs(np.fft.fft(x.astype(float))) ** 2
    X = X[1:]
    if X.min() <= 0:
        return 0.0
    return float(np.exp(np.mean(np.log(X))) / np.mean(X))


def acf_stats(x):
    """нормированная автокорреляция окна: max|rho| по лагам 1..64 и rho(512)."""
    x = x.astype(float) - x.mean()
    ac = np.fft.ifft(np.abs(np.fft.fft(x)) ** 2).real
    ac /= ac[0]
    amax = float(np.max(np.abs(ac[1:65])))
    rho512 = float(ac[512]) if len(ac) > 512 else float('nan')
    return amax, rho512


# ------------------------------------------------------------------ данные
def make_datasets():
    rng = np.random.default_rng(11)
    # псевдотекст: буквы+пробел с частотами английского (iid, без периодов)
    letters = np.frombuffer(b' etaoinshrdlucmfwypvbgkjqxz', dtype=np.uint8)
    freq = np.array([18.0, 10.2, 7.5, 6.9, 6.5, 6.2, 5.7, 5.7, 4.9, 4.0, 3.8, 3.4, 3.3,
                     2.8, 2.4, 2.4, 2.3, 2.2, 2.0, 2.0, 1.9, 1.5, 1.3, 1.0, 0.8, 0.5, 0.1])
    freq = freq / freq.sum()
    n_text = M
    ds_struct = rng.choice(letters, size=n_text, p=freq).copy()
    ds_struct[0:3000] = (np.arange(3000) % 251).astype(np.uint8)                    # рампа mod 251
    ds_struct[3000:6000] = np.tile(np.frombuffer(b'$WnW-mask-12', dtype=np.uint8), 250)[:3000]  # период 12
    ds_struct[6000:8000] = 0x00                                                     # нули
    ds_struct[8000:10000] = 0x41                                                    # 0x41
    ds_const = np.full(M, 0x41, np.uint8)
    return ds_const, ds_struct


# ------------------------------------------------------------------ механизмы
def make_updater(name):
    if name == '(а) static':
        return lambda mat, t: mat
    if name == '(б) rotate':
        return lambda mat, t: (255 - np.roll(mat, 1)).astype(np.uint8)
    if name == '(в) rand':
        raise ValueError('rand обновляется через rng, см. run()')
    if name == '(г) affine':
        def f(mat, t):
            a = 2 * (t % 128) + 1
            b = (17 * t) % 256
            return ((a * np.arange(256) + b) % 256).astype(np.uint8)
        return f
    if name == '(д) rolnot':
        def f(mat, t):
            k = (3 * t) % 8
            v = ((mat.astype(np.int64) << k) | (mat.astype(np.int64) >> (8 - k))) & 0xFF
            return (v ^ 0xFF).astype(np.uint8)
        return f
    raise ValueError(name)


def key_window(sched, rng, t):
    """key_t(i mod 512) — 512-байтовое окно."""
    j = np.arange(M) % WIN
    if sched == 'S1 fixed-white':
        return key_window._cache[j]
    if sched == 'S2 fresh-white':
        return rng.integers(0, 256, WIN).astype(np.uint8)[j]
    if sched == 'S3 counter-cheap':
        return ((j + t) % 256).astype(np.uint8)
    raise ValueError(sched)


def run(sched, data, mech, seed, tmax=TMAX):
    """Прогон одной пары (расписание, данные, механизм); список словарей по t."""
    rng = np.random.default_rng(seed)
    key_window._cache = rng.integers(0, 256, WIN).astype(np.uint8)   # S1: белое окно (фикс.)
    mat = rng.permutation(256).astype(np.uint8)
    upd = None if mech == '(в) rand' else make_updater(mech)
    x = data.copy()
    rows = []
    for t in range(1, tmax + 1):
        if mech == '(в) rand':
            mat = rng.permutation(256).astype(np.uint8)
        else:
            mat = upd(mat, t)
        k = key_window(sched, rng, t)
        x = mat[(x ^ k).astype(np.int64)].astype(np.uint8)
        w = x[:4096]
        chiM, pM = chi2_p(np.bincount(x, minlength=256))
        chiW, pW = chi2_p(np.bincount(w, minlength=256))
        s4096 = sfm_window(w)
        s512 = sfm_window(x[:512])
        amax, r512 = acf_stats(w)
        okM = (pM > P_THR) and (SFM_LO <= s4096 <= SFM_HI)
        okW = (pW > P_THR) and (SFM_LO <= s4096 <= SFM_HI)
        rows.append(dict(t=t, H1=H1(x), chiM=chiM, pM=pM, chiW=chiW, pW=pW,
                         sfm4096=s4096, sfm512=s512, acmax=amax, rho512=r512,
                         okM=okM, okW=okW))
    return rows


def tstar(rows, key):
    for r in rows:
        if r[key]:
            return r['t']
    return None


def med_tstars(sched, data, mech):
    """t* по критериям M и W (медиана по 3 seeds) + доля белых итераций."""
    listM, listW, fracM, fracW = [], [], [], []
    for sd in SEEDS:
        rows = run(sched, data, mech, sd)
        listM.append(tstar(rows, 'okM'))
        listW.append(tstar(rows, 'okW'))
        fracM.append(sum(r['okM'] for r in rows) / TMAX)
        fracW.append(sum(r['okW'] for r in rows) / TMAX)

    def med(v):
        vals = [q for q in v if q is not None]
        return int(np.median(vals)) if vals else None
    return (med(listM), med(listW),
            float(np.mean(fracM)), float(np.mean(fracW)), listM, listW)


def fmt_t(q):
    return '—' if q is None else str(q)


# ------------------------------------------------------------------ печать
def print_traj(title, sched, data, mechs, ts):
    print('\n' + title)
    print('  мех        ' + ' | '.join('t=%-2d  H1   pM     pW     SFM4096  SFM512  ac64   rho512' % t for t in ts))
    for mech in mechs:
        rows = run(sched, data, mech, SEED)
        cells = []
        for r in rows:
            if r['t'] in ts:
                cells.append('%5.2f %.1g %6.1g %7.3f %7.3f %6.3f %6.3f'
                             % (r['H1'], r['pM'], r['pW'], r['sfm4096'], r['sfm512'], r['acmax'], r['rho512']))
        print('  %-9s ' % mech + ' | '.join(cells))


def main():
    print('# ===== W2-M1: модельное маскирование, скорость выхода на белость =====')
    print('numpy %s | M=%d, окно=%d, t=1..%d | seeds=%s | e^-gamma=%.5f, SFM-коридор=[%.3f, %.3f]'
          % (np.__version__, M, WIN, TMAX, str(SEEDS), E_GAMMA, SFM_LO, SFM_HI))
    ds_const, ds_struct = make_datasets()

    # ------------------------------------------------------------ §1 структура
    print('\n## §1. Структурные проверки (модель точечная, ключ по i mod %d)' % WIN)
    # 1a: константные данные => точный период 512 (проверка на самом «жёстком» S2)
    for mech in ['(а) static', '(в) rand']:
        rows = run('S2 fresh-white', ds_const, mech, SEED)
        x = ds_const.copy()
        rng = np.random.default_rng(SEED)
        _ = rng.integers(0, 256, WIN)
        mat = rng.permutation(256).astype(np.uint8)
        upd = None if mech == '(в) rand' else make_updater(mech)
        k_err = []
        for t in range(1, 6):
            if mech == '(в) rand':
                mat = rng.permutation(256).astype(np.uint8)
            else:
                mat = upd(mat, t)
            k = rng.integers(0, 256, WIN).astype(np.uint8)[np.arange(M) % WIN]
            x = mat[(x ^ k).astype(np.int64)].astype(np.uint8)
            same = int(np.sum(x[:M - WIN] == x[WIN:]))
            k_err.append((t, same))
        print('  период-512, S2, %-9s: доля совпадений x[i]==x[i+512] по t=1..5: %s'
              % (mech, ['%d/%d' % (s, M - WIN) for _, s in k_err]))
    # 1b: SFM любого 4096-окна при точном периоде < 4096 = 0 (комб спектра)
    x = ds_const.copy()
    rng = np.random.default_rng(SEED)
    mat = rng.permutation(256).astype(np.uint8)
    k = ((np.arange(M) % WIN + 1) % 256).astype(np.uint8)     # S3, t=1
    x = mat[(x ^ k).astype(np.int64)].astype(np.uint8)
    nz = int((np.abs(np.fft.fft(x[:4096].astype(float)))[1:] == 0).sum())
    per = 256 if int((x[:M - 256] == x[256:]).all()) else WIN
    print('  DS-const, t=1, S3: SFM(4096)=%.3f (нулевых бинов: %d/4095; факт. период=%d) — «комб»'
          % (sfm_window(x[:4096]), nz, per))

    # ------------------------------------------------------------ §2 t*
    print('\n## §2. Итерации до «практически белого» (медиана по 3 seeds; доля белых t из 20)')
    print('  расписание       данные      механизм     t*_M  доляM   t*_W  доляW')
    tstar_tab = {}
    for sched in SCHED_NAMES:
        for ds_name, ds in zip(DS_NAMES, (ds_const, ds_struct)):
            for mech in MECH_NAMES:
                tm, tw, fm, fw, lm, lw = med_tstars(sched, ds, mech)
                tstar_tab[(sched, ds_name, mech)] = (tm, tw, fm, fw, lm, lw)
                print('  %-16s %-11s %-12s %-5s %5.2f  %-5s %5.2f'
                      % (sched, ds_name, mech, fmt_t(tm), fm, fmt_t(tw), fw))

    # ------------------------------------------------------------ §3 траектории
    print('\n## §3. Траектории метрик (основной seed=%d)' % SEED)
    print_traj('### DS-struct, S3 counter-cheap (дешёвое окно): все механизмы',
               'S3 counter-cheap', ds_struct, MECH_NAMES, [1, 2, 3, 4, 5, 6, 10, 20])
    print_traj('### DS-const, S2 fresh-white (одноразовое белое окно): ключевые механизмы',
               'S2 fresh-white', ds_const, ['(а) static', '(в) rand'], [1, 2, 3, 4, 5, 6, 10, 20])
    print_traj('### DS-const, S3 counter-cheap: «равномерность без плоскости»',
               'S3 counter-cheap', ds_const, ['(а) static', '(г) affine'], [1, 2, 3, 4, 5, 6, 10, 20])
    print_traj('### DS-struct, S1 fixed-white (многоразовое окно): эффект повторного использования',
               'S1 fixed-white', ds_struct, ['(а) static', '(в) rand'], [1, 2, 3, 4, 5, 6, 10, 20])
    print_traj('### DS-struct, S2 fresh-white: одноразовое окно',
               'S2 fresh-white', ds_struct, ['(а) static', '(г) affine'], [1, 2, 3, 4, 5, 6, 10, 20])

    # ------------------------------------------------------------ §4 базовая линия
    print('\n## §4. Базовая линия данных (t=0)')
    for ds_name, ds in zip(DS_NAMES, (ds_const, ds_struct)):
        cM, pM = chi2_p(np.bincount(ds, minlength=256))
        cW, pW = chi2_p(np.bincount(ds[:4096], minlength=256))
        print('  %-11s H1=%.3f  chi2_M p=%.1g  chi2_W p=%.1g  SFM4096=%.3f  SFM512=%.3f'
              % (ds_name, H1(ds), pM, pW, sfm_window(ds[:4096]), sfm_window(ds[:512])))

    # ------------------------------------------------------------ §5 2-цикл affine
    print('\n## §5. Аномалия механизма (г) affine: наблюдаемый 2-цикл метрик')
    rows = run('S3 counter-cheap', ds_const, '(г) affine', SEED)
    print('  DS-const/S3, (г): H1(t) = ' + ', '.join('%.2f' % r['H1'] for r in rows[:10]))
    rows = run('S3 counter-cheap', ds_const, '(а) static', SEED)
    print('  DS-const/S3, (а): H1(t) = ' + ', '.join('%.2f' % r['H1'] for r in rows[:10]))

    # ------------------------------------------------------------ §6 число состояний S-бокса
    print('\n## §6. Число различных накопленных S-боксов за t=1..20 (старт с id)')
    ident = np.arange(256, dtype=np.uint8)
    for mech in ['(б) rotate', '(г) affine', '(д) rolnot']:
        if mech == '(в) rand':
            continue
        upd = make_updater(mech)
        mat = ident.copy()
        seen = set()
        for t in range(1, TMAX + 1):
            mat = upd(mat, t)
            seen.add(mat.tobytes())
        print('  %-9s различных S-боксов: %d из 20' % (mech, len(seen)))

    # ------------------------------------------------------------ §7 стоимость
    print('\n## §7. Стоимость механизмов (аналитически; S-бокс — таблица 256 байт)')
    print('  мех        оп/байт  оп/байт    накладные/итерацию   доля при M=1e5   состояний S-бокса')
    print('             (табл.)  (без табл.) (оп обновления)')
    for mech, ops_t, ops_d, ovh, ovh_n, st in [
            ('(а) static', 2, 2, 0, 0, '1'),
            ('(б) rotate', 2, 2, 512, 512, '512 (дрейф +1/шаг)'),
            ('(в) rand', 2, 2, '>=512 + RNG', 512, 'свежий на шаге'),
            ('(г) affine', 2, 4, 768, 768, 'наблюдаемый 2-цикл метрик'),
            ('(д) rolnot', 2, '3-4', 512, 512, '<=16 (группа <rol, not>)')]:
        print('  %-10s %7s  %-10s %-20s %10.3f%%   %s'
              % (mech, ops_t, ops_d, str(ovh), 100.0 * ovh_n / (2 * M), st))


if __name__ == '__main__':
    main()
