#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RW / «reptend windows»: спектр цифр периода 1/p в развёрнутой форме (b > p).

Модель (проектные соглашения, совместимо с dft_digits_theorem.py / flat_windows_exact.py):
    r_0 = 1,  r_{i+1} = (b*r_i) mod p,  d_i = floor(b*r_i / p),  i = 0..T-1, T = ord_p(b).
Для b > p, gcd(b,p)=1: записав b = q*p + c (q >= 1, 1 <= c < p),
    d(r) = floor(b*r/p) = q*r + floor(c*r/p)  —  строго возрастает по r на {1..p-1},
поэтому на множестве остатков отображение r -> d(r) инъективно; так как r_i при gcd=1
пробегает подгруппу <b> (все различны на периоде), цифры одного периода попарно различны.
При T = p-1 (b — первообразный корень) цифр ровно p-1, все различны, 0 не встречается.

Спектр (центрированные цифры c_i = d_i - mean(d); центрирование меняет только k=0):
    X_k = sum_i c_i e^{-2*pi*i*k*i/T},  k = 0..T-1;   X_0 = 0.
Метрики: по k = 1..T-1 («all») и по нечётным k («odd»):
    mean/min/max |X|; SFM = exp(mean log|X|^2)/mean(|X|^2) (при нулях -> 0);
    PTM = max|X|/mean|X|; PSLR по автокорреляции r(m) = ifft(|X|^2):
    side_rel = max_{m!=0}|r(m)|/r(0); PSLR = 1/side_rel (peak-to-sidelobe, линейно);
    KS — расстояние до Rayleigh-модели с согласованным E|X|^2 (как в wnw_spectra).

Структура (Midy; T чётно — все p нечётны): r_{i+T/2} = p - r_i  =>  c_{i+T/2} = -c_i
    => X_k = 0 для всех чётных k != 0: половина ненулевых гармоник обнулена точно;
    остаются нечётные: X_{2m+1} = DFT_{T/2} от 2*c_i*e^{-2*pi*i*i/T}.

Связь с DFT-3 (проект, M25): X_k = (b - omega^k) * R_k / p,  omega = e^{2*pi*i/T},
    R_k = sum_i r_i e^{-2*pi*i*k*i/T} — спектр ОСТАТКОВ; проверяется численно (для b > p тоже).
    R_k = p * B_{1, conj(chi_k)}; для нечётных k |R_k|^2 = (p^3/pi^2) |L(1,chi_k)|^2
    (гауссовы суммы) =>  |X_k| = (|b - omega^k| * sqrt(p)/pi) * |L(1,chi_k)|,  k нечётно.
    Точный спектр цифр тем самым сведён к значениям L(1, chi_k) (открытый вопрос проекта).

Ансамбли-эталоны (200 реализаций, фиксированные seed'ы):
  ENS  — случайная выборка без повторов T значений из {0..b-1};
  SHUF — случайное перемешивание того же мультимножества цифр (изолирует эффект порядка).
"""
import math
from math import gcd

import numpy as np

PRIMES = [7, 13, 31, 101, 251, 1009]
CS = [1.01, 2.0, 3.0, 10.0, 50.0]
N_ENS = 200
SEED_BASE = 20260913
ZTHR_REL = 1e-8          # порог «точного нуля» |X_k| < ZTHR_REL * max|X|


# --------------------------------------------------------------------------
# модулярная арифметика
# --------------------------------------------------------------------------
def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def order_mod(p, b):
    if gcd(p, b) != 1:
        return 0
    o = p - 1
    for q in factorize(p - 1):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def start_b(p, c):
    """Стартовая база задания: ceil(c*p); для c=1.01 — p+2 (как в постановке)."""
    if abs(c - 1.01) < 1e-9:
        return p + 2
    return int(math.ceil(c * p))


def walk_to_full_period(p, start):
    """naive: минимальное b >= start c gcd(b,p)=1; chosen: минимальное b c gcd=1 и ord=p-1."""
    b = start
    while gcd(b, p) != 1:
        b += 1
    naive = b
    while not (gcd(b, p) == 1 and order_mod(p, b) == p - 1):
        b += 1
    return naive, b


def reptend(p, b):
    T = order_mod(p, b)
    rems, digs = [], []
    r = 1
    for _ in range(T):
        rems.append(r)
        d, r = divmod(b * r, p)
        digs.append(d)
    assert r == 1
    return rems, digs, T


# --------------------------------------------------------------------------
# метрики
# --------------------------------------------------------------------------
def ks_rayleigh(a):
    a = np.sort(np.asarray(a, float))
    n = len(a)
    mu = float((a ** 2).mean())
    s = math.sqrt(mu / 2.0)
    F = 1.0 - np.exp(-a ** 2 / (2.0 * s * s))
    i = np.arange(1, n + 1)
    return max(float(np.max(i / n - F)), float(np.max(F - (i - 1) / n)))


def metrics(digs):
    x = np.asarray(digs, dtype=float)
    T = len(x)
    c = x - x.mean()
    X = np.fft.fft(c)                      # X_k = sum c_i e^{-2*pi*i*k*i/T}
    A = np.abs(X)
    zthr = ZTHR_REL * A.max()
    out = {}
    for name, idx in (("all", np.arange(1, T)), ("odd", np.arange(1, T, 2))):
        a = A[idx]
        zeros = int((a < zthr).sum())
        p2 = a * a
        sfm = 0.0 if zeros else float(np.exp(np.mean(np.log(p2))) / np.mean(p2))
        out[name + "_mean"] = float(a.mean())
        out[name + "_min"] = float(a.min())
        out[name + "_max"] = float(a.max())
        out[name + "_sfm"] = sfm
        out[name + "_ptm"] = float(a.max() / a.mean())
        out[name + "_zeros"] = zeros
        out[name + "_msq"] = float(p2.mean())
        out[name + "_ks"] = ks_rayleigh(a) if not zeros else float("nan")
    r = np.fft.ifft(A ** 2).real           # r(m) = sum_i c_i c_{i+m mod T}
    side = float(np.abs(r[1:]).max())
    out["side_abs"] = side
    out["side_rel"] = side / float(r[0])
    out["pslr"] = float(r[0]) / side if side > 0 else float("inf")
    out["V"] = float((c ** 2).sum())       # Parseval: sum_{k!=0}|X_k|^2 = T*V
    return out


def ensemble_subset(T, b, n=N_ENS, seed0=0):
    rows = []
    for s in range(n):
        rng = np.random.default_rng(seed0 + s)
        rows.append(metrics(rng.choice(b, size=T, replace=False)))
    return rows


def ensemble_shuffle(digs, n=N_ENS, seed0=0):
    rows = []
    digs = np.asarray(digs, float)
    for s in range(n):
        rng = np.random.default_rng(seed0 + s)
        rows.append(metrics(rng.permutation(digs)))
    return rows


def agg(rows, key):
    v = np.array([r[key] for r in rows], float)
    return float(v.mean()), float(v.std())


def fm(x, nd=4):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "n/a"
    return f"{x:.{nd}g}"


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    print("=" * 100)
    print("RW: reptend windows — спектр цифр периода 1/p в развёрнутой форме (b > p)")
    print(f"primes={PRIMES}  c={CS}  ensemble={N_ENS}")
    print("=" * 100)

    # ---------- 1. Аудит выбора баз ----------
    print("\n## 1. Аудит баз: старт, naive (gcd=1), chosen (gcd=1, ord=p-1), цифры")
    print("| p | c | start | naive b0 | ord(b0) | chosen b | Δ | T | цифр разл. | min d | max d | Σd=(b-1)(p-1)/2 |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    configs = []
    for p in PRIMES:
        for ci, c in enumerate(CS):
            start = start_b(p, c)
            naive, b = walk_to_full_period(p, start)
            rems, digs, T = reptend(p, b)
            assert T == p - 1
            distinct = len(set(digs)) == len(digs) == p - 1
            sum_ok = sum(digs) == (b - 1) * (p - 1) // 2
            # инъективность r -> floor(b*r/p) на всём 1..p-1
            dmap = [(b * r) // p for r in range(1, p)]
            assert all(dmap[i] < dmap[i + 1] for i in range(p - 2))
            assert min(digs) >= 1 and 0 not in digs
            configs.append(dict(p=p, c=c, ci=ci, start=start, naive=naive,
                                ord_naive=order_mod(p, naive), b=b, T=T,
                                rems=rems, digs=digs))
            print(f"| {p} | {c} | {start} | {naive} | {order_mod(p, naive)} | {b} | "
                  f"{b - start} | {T} | {distinct} | {min(digs)} | {max(digs)} | {sum_ok} |")

    # ---------- 2. Численные проверки DFT-3 / Миди ----------
    print("\n## 2. Проверки: трансфер DFT-3, нули Миди, антисимметрия (все 30 конфигураций)")
    maxerr_tr = 0.0
    maxeven = 0.0
    maxeven_abs = 0.0
    maxasym = 0.0
    maxrlag = 0.0
    for cfg in configs:
        p, b, T = cfg["p"], cfg["b"], cfg["T"]
        digs = np.asarray(cfg["digs"], float)
        rems = np.asarray(cfg["rems"], float)
        c = digs - digs.mean()
        X = np.fft.fft(c)
        R = np.fft.fft(rems - rems.mean())
        om = np.exp(2j * np.pi * np.arange(T) / T)
        err = np.abs(X - (b - om) * R / p).max() / np.abs(X).max()
        maxerr_tr = max(maxerr_tr, float(err))
        ev = np.abs(X[2::2])
        maxeven = max(maxeven, float(ev.max() / np.abs(X).max()))
        maxeven_abs = max(maxeven_abs, float(ev.max()))
        asym = np.abs(c[: T // 2] + c[T // 2:]).max()
        maxasym = max(maxasym, float(asym))
        # автокорреляция: r(T/2) = sum c_i c_{i+T/2} = -sum c_i^2 = -r(0) (точно)
        r = np.fft.ifft(np.abs(X) ** 2).real
        maxrlag = max(maxrlag, float(abs(r[T // 2] + r[0]) / r[0]))
    print(f"- макс. отн. невязка переноса X_k=(b-omega^k)R_k/p: {fm(maxerr_tr,3)}")
    print(f"- макс. отн. |X_k| на чётных k (нули Миди):        {maxeven:.3e} (абс. {maxeven_abs:.3e})")
    print(f"- макс. |c_i + c_(i+T/2)| (антисимметрия):          {maxasym:.3e}")
    print(f"- макс. отн. |r(T/2)+r(0)|/r(0) (пик на полпериода): {maxrlag:.3e}  => side_rel=1, PSLR=1")

    # ---------- 3. Метрики: reptend vs ансамбли ----------
    print("\n## 3. Метрики по всем конфигурациям (rep; ENS=выборка без повторов; SHUF=перемешивание цифр)")
    print("Формат: значение_rep | ENS mean±std | SHUF (где нужно). Все метрики — по k=1..T-1 (all) и нечётным k (odd).")
    results = {}
    for cfg in configs:
        p, c, b, T = cfg["p"], cfg["c"], cfg["b"], cfg["T"]
        seed0 = SEED_BASE + 100003 * p + 7919 * cfg["ci"] * 100
        mrep = metrics(cfg["digs"])
        msub = ensemble_subset(T, b, seed0=seed0)
        msh = ensemble_shuffle(cfg["digs"], seed0=seed0 + 500000)
        results[(p, c)] = dict(mrep=mrep, msub=msub, msh=msh)

        def a(key):
            return agg(msub, key)

        def sh(key):
            return agg(msh, key)

        ratio = mrep["odd_mean"] / a("all_mean")[0]
        pred = math.sqrt(2.0 * mrep["V"] / a("V")[0])
        print(f"\n### p={p}, c={c}: b={b}, T={T}, цифры [{min(cfg['digs'])},{max(cfg['digs'])}]")
        print(f"  REP all: mean={fm(mrep['all_mean'])} min={fm(mrep['all_min'])} max={fm(mrep['all_max'])} "
              f"SFM={fm(mrep['all_sfm'])} PTM={fm(mrep['all_ptm'])} side_rel={fm(mrep['side_rel'])} "
              f"PSLR={fm(mrep['pslr'])} zeros={mrep['all_zeros']}/{T - 1}")
        print(f"  REP odd: mean={fm(mrep['odd_mean'])} min={fm(mrep['odd_min'])} max={fm(mrep['odd_max'])} "
              f"SFM={fm(mrep['odd_sfm'])} PTM={fm(mrep['odd_ptm'])} KS={fm(mrep['odd_ks'],3)}")
        print(f"  ENS all: mean={fm(a('all_mean')[0])}±{fm(a('all_mean')[1],2)} "
              f"min={fm(a('all_min')[0])}±{fm(a('all_min')[1],2)} max={fm(a('all_max')[0])}±{fm(a('all_max')[1],2)} "
              f"SFM={fm(a('all_sfm')[0])}±{fm(a('all_sfm')[1],2)} PTM={fm(a('all_ptm')[0])} side_rel={fm(a('side_rel')[0])} "
              f"PSLR={fm(agg(msub,'pslr')[0])}")
        print(f"  ENS odd: mean={fm(a('odd_mean')[0])}±{fm(a('odd_mean')[1],2)} "
              f"min={fm(a('odd_min')[0])}±{fm(a('odd_min')[1],2)} max={fm(a('odd_max')[0])}±{fm(a('odd_max')[1],2)} "
              f"SFM={fm(a('odd_sfm')[0])}±{fm(a('odd_sfm')[1],2)} KS={fm(a('odd_ks')[0],3)}")
        print(f"  SHUF all/odd SFM: {fm(sh('all_sfm')[0])}±{fm(sh('all_sfm')[1],2)} / "
              f"{fm(sh('odd_sfm')[0])}±{fm(sh('odd_sfm')[1],2)}; V_rep={fm(mrep['V'])} V_ens={fm(a('V')[0])}")
        print(f"  Z: all_SFM={fm((mrep['all_sfm']-a('all_sfm')[0])/a('all_sfm')[1],3)} "
              f"all_mean={fm((mrep['all_mean']-a('all_mean')[0])/a('all_mean')[1],3)} "
              f"odd_SFM={fm((mrep['odd_sfm']-a('odd_sfm')[0])/a('odd_sfm')[1],3)} "
              f"odd_mean={fm((mrep['odd_mean']-a('odd_mean')[0])/a('odd_mean')[1],3)} "
              f"odd_max={fm((mrep['odd_max']-a('odd_max')[0])/a('odd_max')[1],3)} "
              f"odd_min={fm((mrep['odd_min']-a('odd_min')[0])/a('odd_min')[1],3)} "
              f"side_rel={fm((mrep['side_rel']-a('side_rel')[0])/a('side_rel')[1],3)}; "
              f"ratio odd_mean/ENS_all_mean={fm(ratio,3)} (предикт sqrt(2V_rep/V_ens)={fm(pred,3)}); "
              f"ratio odd_mean/ENS_odd_mean={fm(mrep['odd_mean']/a('odd_mean')[0],3)}")

    # ---------- 4. Сводка масштабирования по c ----------
    print("\n## 4. Масштабирование по c (сводка по p): отклонение rep от ENS")
    print("| c | mean z(odd_SFM) | mean z(odd_mean) | mean z(all_SFM) | mean ratio odd_mean | mean ratio V | диапазон SFM_odd rep | SFM_odd ENS |")
    print("|---|---|---|---|---|---|---|---|")
    for c in CS:
        zsf, zsm, zas, rt, rv = [], [], [], [], []
        sfr, sfe = [], []
        for p in PRIMES:
            r = results[(p, c)]
            mr = r["mrep"]
            a_sfm = agg(r["msub"], "odd_sfm")
            a_mean = agg(r["msub"], "odd_mean")
            a_asm = agg(r["msub"], "all_sfm")
            aV = agg(r["msub"], "V")
            zsf.append((mr["odd_sfm"] - a_sfm[0]) / a_sfm[1])
            zsm.append((mr["odd_mean"] - a_mean[0]) / a_mean[1])
            zas.append((mr["all_sfm"] - a_asm[0]) / a_asm[1])
            rt.append(mr["odd_mean"] / agg(r["msub"], "all_mean")[0])
            rv.append(mr["V"] / aV[0])
            sfr.append(mr["odd_sfm"])
            sfe.append(a_sfm[0])
        print(f"| {c} | {np.mean(zsf):+.2f} | {np.mean(zsm):+.2f} | {np.mean(zas):+.2f} | "
              f"{np.mean(rt):.3f} | {np.mean(rv):.3f} | {min(sfr):.3f}..{max(sfr):.3f} | "
              f"{min(sfe):.3f}..{max(sfe):.3f} |")

    # ---------- 5. Аналитические ориентиры для ENS ----------
    print("\n## 5. Аналитические ориентиры ENS: E|X_k|^2 = T*sigma_b^2*b/(b-1), mean|X|~sqrt(pi/4*E)")
    print("| p | c | b | E|X|^2 (модель) | mean|X| модель | mean|X| ENS (набл.) | отношение |")
    print("|---|---|---|---|---|---|---|")
    for cfg in configs:
        p, c, b, T = cfg["p"], cfg["c"], cfg["b"], cfg["T"]
        if c not in (1.01, 10.0) or p not in (101, 1009):
            continue
        sig2 = (b * b - 1.0) / 12.0
        emsq = T * sig2 * b / (b - 1.0)
        emean = math.sqrt(math.pi / 4.0 * emsq)
        obs = agg(results[(p, c)]["msub"], "all_mean")[0]
        print(f"| {p} | {c} | {b} | {fm(emsq)} | {fm(emean)} | {fm(obs)} | {fm(obs / emean,4)} |")

    # ---------- 6. Контраст b <= p: p=13, b=10 ----------
    print("\n## 6. Контраст (b <= p): 1/13 в базе 10 (T=6 < p-1)")
    rems, digs, T = reptend(13, 10)
    print(f"- остатки: {rems}")
    print(f"- цифры периода (T={T}): {digs}; различных в периоде: {len(set(digs))}")
    print(f"- окно i=0..p-2 (12 цифр): {(digs * 3)[:12]}; различных: {len(set((digs * 3)[:12]))} — повторяются по периоду")
    m = metrics(digs)
    msh = ensemble_shuffle(digs, seed0=SEED_BASE + 13)
    sub = ensemble_subset(T, 10, seed0=SEED_BASE + 13)
    print(f"- REP  all: mean={fm(m['all_mean'])} min={fm(m['all_min'])} max={fm(m['all_max'])} "
          f"SFM={fm(m['all_sfm'])} PTM={fm(m['all_ptm'])} side_rel={fm(m['side_rel'])} zeros={m['all_zeros']}/{T-1}")
    print(f"- REP  odd: mean={fm(m['odd_mean'])} min={fm(m['odd_min'])} max={fm(m['odd_max'])} SFM={fm(m['odd_sfm'])}")
    print(f"- SHUF all SFM={fm(agg(msh,'all_sfm')[0])}±{fm(agg(msh,'all_sfm')[1],2)}; "
          f"ENS(min) SFM={fm(agg(sub,'all_sfm')[0])}")
    print(f"- примечание: even-k нули Миди сохраняются (T чётно); цифры периода случайно оказались различны,")

    # поиск примера b <= p, где цифры периода ПОВТОРЯЮТСЯ
    print("\n## 6b. Скан b <= p: примеры повторов цифр в периоде")
    found = []
    for p in PRIMES:
        for b in range(2, p):
            if gcd(b, p) != 1:
                continue
            rems, digs, T = reptend(p, b)
            if len(set(digs)) < len(digs):
                found.append((p, b, T, digs[:12]))
                break
    for p, b, T, dd in found:
        print(f"- p={p}, b={b}: T={T}, цифры {dd}... (повторы: различных {len(set(dd))} из {len(dd)})")

    print("\n## 6c. b > p, но ord(b) < p-1: цифры различаются в периоде, но НЕ в окне длины p-1")
    print("| p | b | b mod p | ord | первые цифры окна p-1 (12) | различных |")
    print("|---|---|---|---|---|---|")
    for p in (7, 13, 31, 101, 251, 1009):
        cnt = 0
        for b in list(range(p + 2, p + 8)) + [2 * p + 1]:
            if gcd(b, p) != 1:
                continue
            orr = order_mod(p, b)
            if orr >= p - 1 or cnt >= 2:
                continue
            r = 1
            seq = []
            for _ in range(p - 1):
                d, r = divmod(b * r, p)
                seq.append(d)
            print(f"| {p} | {b} | {b % p} | {orr} | {seq[:12]}... | {len(set(seq))} из {p-1} |")
            cnt += 1

    print("\nГотово.")


if __name__ == "__main__":
    main()
