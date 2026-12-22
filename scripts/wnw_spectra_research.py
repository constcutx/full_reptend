#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Численный пилот «Окна белого шума»: спектры перестановочных окон.

Окно длины N — перестановка x чисел 0..N-1, нормированная к [-1,1]:
    w = 2*x/(N-1) - 1   (N >= 2);   N = 1 — дельта-импульс w = [1].

Метрики (по k = 1..N-1, т.е. без DC; X = np.fft.fft(w)):
  mean/min/max |X_k|;
  спектральная плоскостность flatness = exp(mean(log|X_k|^2)) / mean(|X_k|^2);
  peak-to-mean = max|X| / mean|X|;
  периодическая автокорреляция r(m) = ifft(|X|^2) (r(0) = sum w^2),
  sidelobe abs = max_{m!=0} |r(m)|, sidelobe rel = sidelobe abs / r(0).

Аналитические ориентиры:
  ансамбль случайных перестановок: sigma^2 = (N+1)/(3(N-1)),
      E|X_k|^2 = sigma^2 * N^2/(N-1)  (k != 0; следствие Cov(w_n,w_m) = -sigma^2/(N-1));
  Rayleigh-модель: mean|X| = sqrt(pi*mu/4), mu = E|X|^2,
      std|X| = sqrt(mu/2)*sqrt(2-pi/2), E[max|X|] ~ sqrt(mu/2)*sqrt(2 ln M);
  для идеального комплексного белого шума flatness -> exp(-gamma) = 0.56146.

Только numpy; все числа воспроизводятся (seeds фиксированы).
"""
import numpy as np

SEEDS = list(range(10))
GAMMA = 0.5772156649015329


def make_w(p):
    """Нормировка перестановки к [-1,1]; N=1 -> дельта."""
    p = np.asarray(p)
    n = len(p)
    if n == 1:
        return np.ones(1)
    return 2.0 * p.astype(float) / (n - 1) - 1.0


def is_perm(p):
    p = np.asarray(p)
    return np.array_equal(np.sort(p), np.arange(len(p)))


def legendre_vec(p):
    """Символы Лежандра chi(n), n = 0..p-1: {0, +1, -1}."""
    chi = np.zeros(p)
    for i in range(1, p):
        chi[i] = 1.0 if pow(i, (p - 1) // 2, p) == 1 else -1.0
    return chi


def rev_bits(x, bits):
    r = 0
    for _ in range(bits):
        r = (r << 1) | (x & 1)
        x >>= 1
    return r


def metrics(w):
    n = len(w)
    X = np.fft.fft(w)
    a = np.abs(X)
    d = dict(n=n)
    if n == 1:
        d.update(mean_abs=np.nan, max_abs=np.nan, min_abs=np.nan, flat=np.nan,
                 ptm=np.nan, side_rel=np.nan, side_abs=np.nan, mean_sq=np.nan,
                 sigma=0.0, nd=1)
        return d
    an = a[1:]
    p2 = an ** 2
    zeros = int((an == 0).sum())
    flat = 0.0 if zeros else float(np.exp(np.mean(np.log(p2))) / np.mean(p2))
    ac = np.fft.ifft(np.abs(X) ** 2).real       # r(m) = sum_n w_n w_{n+m mod N}
    side = np.abs(ac[1:])
    d.update(mean_abs=float(an.mean()), max_abs=float(an.max()),
             min_abs=float(an.min()), flat=flat,
             ptm=float(an.max() / an.mean()),
             side_abs=float(side.max()), side_rel=float(side.max() / ac[0]),
             mean_sq=float(p2.mean()), sigma=float(w.std()),
             nd=int(len(np.unique(np.round(w, 10)))))
    return d


def fm(x, nd=4):
    x = float(x)
    if np.isnan(x):
        return "n/a"
    return f"{x:.{nd}g}"


def build_entries(N):
    """Детерминированные семейства для данного N: список (label, w, note)."""
    E = []
    x = np.arange(N)

    def add_perm(label, p, note=""):
        p = np.asarray(p)
        if not is_perm(p):
            extra = f"НЕ перестановка: различных значений {len(np.unique(p))}"
            note = f"{note}; {extra}" if note else extra
        E.append((label, make_w(p), note))

    def add_seq(label, w, note=""):
        E.append((label, np.asarray(w, float), note))

    add_perm("identity (sorted) = пила", x)
    add_perm("reversed", N - 1 - x)
    if N > 1 and (N & (N - 1)) == 0:
        m = int(np.log2(N))
        sh = m // 2
        add_perm(f"bit-reversal (m={m})", [rev_bits(i, m) for i in range(N)])
        add_perm(f"x ^ (x>>{sh})", x ^ (x >> sh))
        add_perm(f"x ^ (x<<{sh})", x ^ ((x << sh) & (N - 1)))
    if N > 1:
        c = (x * x) % N
        note = "" if is_perm(c) else "n^2 mod N не биекция"
        add_perm("chirp n^2 mod N", c, note)
    if N == 16:
        add_perm("mul-7 mod 16 [extra]", (7 * x) % N)
    if N == 251:
        chi = legendre_vec(N)
        add_seq("Лежандр chi(n), значения {-1,0,+1}", chi,
                "не перестановка; проверяем |X_k| = sqrt(251)")
        chi1 = chi[1:]
        ip = np.where(chi1 > 0)[0]
        im = np.where(chi1 < 0)[0]
        npos = len(ip)
        nneg = len(im)
        xa = np.empty(N - 1, int)
        xa[ip] = np.arange(npos)
        xa[im] = npos + np.arange(nneg)
        add_perm("Legendre-perm A: классы блоками [0..124 | 125..249]", xa)
        xb = xa.copy()
        xb[im] = (N - 2) - (xa[im] - npos)          # класс -1 в обратном порядке
        add_perm("Legendre-perm B: класс chi=-1 в обратном порядке", xb)
        xc = np.empty(N - 1, int)
        xc[ip] = 2 * np.arange(npos)
        xc[im] = 2 * np.arange(nneg) + 1
        add_perm("Legendre-perm C: чередование классов", xc)
        g = None
        for cand in range(2, N):
            if len({pow(cand, i, N) for i in range(N - 1)}) == N - 1:
                g = cand
                break
        pv = np.array([pow(g, i, N) for i in range(N - 1)])
        add_perm(f"Welch/Costas g^n mod 251 (g={g}) [extra]", np.argsort(np.argsort(pv)))
        add_perm("mul-2 mod 251 [extra]", (2 * x) % N)
    if N == 256:
        add_perm("mul-37 mod 256 [extra]", (37 * x) % N)
    return E


def random_perms(N):
    ms, ws = [], []
    for s in SEEDS:
        rng = np.random.default_rng(1000 + s)
        w = make_w(rng.permutation(N))
        ws.append(w)
        ms.append(metrics(w))
    return ws, ms


def ks_rayleigh(an):
    """KS-расстояние |X_k| (k!=0) до Rayleigh с согласованным E|X|^2."""
    an = np.sort(np.asarray(an, float))
    n = len(an)
    mu = float((an ** 2).mean())
    s = np.sqrt(mu / 2)
    F = 1.0 - np.exp(-an ** 2 / (2 * s * s))
    i = np.arange(1, n + 1)
    return max(float(np.max(i / n - F)), float(np.max(F - (i - 1) / n)))


def print_main_table(N):
    print(f"\n#### N = {N}: детерминированные окна")
    print("| Окно | разл. знач. | mean \\|X\\| | max \\|X\\| | min \\|X\\| | flatness | max/mean | sidelobe abs | sidelobe rel |")
    print("|---|---|---|---|---|---|---|---|---|")
    for label, w, note in build_entries(N):
        d = metrics(w)
        lab = label + (f" — {note}" if note else "")
        print(f"| {lab} | {d['nd']} | {fm(d['mean_abs'])} | {fm(d['max_abs'])} | "
              f"{fm(d['min_abs'])} | {fm(d['flat'])} | {fm(d['ptm'])} | "
              f"{fm(d['side_abs'])} | {fm(d['side_rel'])} |")


def print_random_agg(N, ms):
    print(f"\n#### N = {N}: случайные перестановки (10 seed, rng=default_rng(1000+s)), статистика метрик")
    print("| метрика | mean | std | min | max |")
    print("|---|---|---|---|---|")
    keys = [("mean_abs", "mean \\|X\\|"), ("max_abs", "max \\|X\\|"),
            ("min_abs", "min \\|X\\|"), ("flat", "flatness"),
            ("ptm", "max/mean"), ("side_abs", "sidelobe abs"),
            ("side_rel", "sidelobe rel"), ("mean_sq", "mean \\|X\\|^2")]
    for k, name in keys:
        vals = np.array([m[k] for m in ms], float)
        print(f"| {name} | {vals.mean():.4g} | {vals.std():.2g} | {vals.min():.4g} | {vals.max():.4g} |")


def print_rayleigh(N, ws, ms):
    print(f"\n#### N = {N}: случайные перестановки vs Rayleigh-модель")
    sigma2 = (N + 1) / (3 * (N - 1))
    mu_model = sigma2 * N * N / (N - 1)
    obs_sigma2 = float(np.mean([m["sigma"] ** 2 for m in ms]))
    obs_mu = float(np.mean([m["mean_sq"] for m in ms]))
    print(f"sigma^2 = (N+1)/(3(N-1)) = {sigma2:.6g} | наблюд. mean sigma_w^2 = {obs_sigma2:.6g}")
    print(f"E|X|^2 = sigma^2*N^2/(N-1) = {mu_model:.6g} | наблюд. mean mean|X|^2 = {obs_mu:.6g}")
    print("| seed | mean \\|X\\| | sigma_w*sqrt(pi*N/4) | ratio | sqrt(mu*pi/4) | std\\|X\\|/Rayleigh | KS | max \\|X\\| | sqrt(mu/2)*sqrt(2lnM) | max-ratio |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    ratios, kss, maxr = [], [], []
    for s, w, m in zip(SEEDS, ws, ms):
        an = np.abs(np.fft.fft(w))[1:]
        mu = float((an ** 2).mean())
        sR = np.sqrt(mu / 2)
        model1 = m["sigma"] * np.sqrt(np.pi * N / 4)
        model2 = np.sqrt(mu * np.pi / 4)
        rayl_std = sR * np.sqrt(2 - np.pi / 2)
        ks = ks_rayleigh(an)
        emax = sR * np.sqrt(2 * np.log(len(an)))
        ratios.append(m["mean_abs"] / model1)
        kss.append(ks)
        maxr.append(m["max_abs"] / emax)
        print(f"| {s} | {m['mean_abs']:.4g} | {model1:.4g} | {m['mean_abs'] / model1:.4f} | "
              f"{model2:.4g} | {an.std() / rayl_std:.4f} | {ks:.3f} | {m['max_abs']:.4g} | "
              f"{emax:.4g} | {m['max_abs'] / emax:.3f} |")
    print(f"итог: mean|X| / [sigma_w*sqrt(pi*N/4)] = {np.mean(ratios):.4f} (std {np.std(ratios):.2g}); "
          f"mean KS = {np.mean(kss):.3f}; mean max|X| / Rayleigh-extreme = {np.mean(maxr):.3f}")
    print(f"ориентиры: exp(-gamma) = {np.exp(-GAMMA):.5f} — flatness идеального комплексного белого шума")


def print_iid_control(N=256):
    print(f"\n#### N = {N}: контроль — iid uniform[-1,1] (не перестановка), 10 seed")
    ms, kss = [], []
    for s in SEEDS:
        rng = np.random.default_rng(5000 + s)
        w = rng.uniform(-1, 1, size=N)
        ms.append(metrics(w))
        kss.append(ks_rayleigh(np.abs(np.fft.fft(w))[1:]))
    for k, name in [("mean_abs", "mean \\|X\\|"), ("flat", "flatness"), ("ptm", "max/mean"),
                    ("side_rel", "sidelobe rel"), ("mean_sq", "mean \\|X\\|^2")]:
        vals = np.array([m[k] for m in ms], float)
        print(f"- {name}: {vals.mean():.4g} ± {vals.std():.2g}")
    print(f"- KS to Rayleigh: {np.mean(kss):.3f}; sigma_w = 1/sqrt(3) = {1 / np.sqrt(3):.5f}; "
          f"E|X|^2 = N/3 = {N / 3:.4f}; sigma_w*sqrt(pi*N/4) = "
          f"{(1 / np.sqrt(3)) * np.sqrt(np.pi * N / 4):.4f}")


def main():
    print("=" * 90)
    print("WnW pilot: спектры перестановочных окон w = 2x/(N-1)-1 (x — перестановка 0..N-1)")
    print("Метрики по k = 1..N-1 (без DC). flatness = exp(mean log|X|^2) / mean|X|^2.")
    print("=" * 90)

    print("\n#### N = 1 (дельта-импульс, частный случай)")
    print("w = [1]; X_0 = 1; ненулевых частот нет; flatness/sidelobe не определены.")

    for N in (16, 251, 256):
        print_main_table(N)
        ws, ms = random_perms(N)
        print_random_agg(N, ms)
        print_rayleigh(N, ws, ms)

    print_iid_control(256)

    chi = legendre_vec(251)
    m = metrics(chi)
    a = np.abs(np.fft.fft(chi))
    dev = float(np.max(np.abs(a[1:] - np.sqrt(251))))
    print("\n#### Контрольная проверка Лежандра (N=251)")
    print(f"max_(k!=0) | |X_k| - sqrt(251) | = {dev:.3g}; sqrt(251) = {np.sqrt(251):.6f}; "
          f"|X_0| = |sum chi| = {a[0]:.3g}")
    print(f"flatness(chi) = {m['flat']:.6g}; max/mean = {m['ptm']:.6g}; "
          f"sidelobe abs = {m['side_abs']:.6g} (все r(m)=-1, m!=0), sidelobe rel = {m['side_rel']:.6g}")
    print(f"r(0) = {251 - 1} = N-1; |r(m)|/r(0) = 1/(N-1) = {1 / 250:.6f}")

    print("\n#### Сводные ориентиры")
    N = 256
    sigma2 = (N + 1) / (3 * (N - 1))
    mu = sigma2 * N * N / (N - 1)
    print(f"N=256: sigma_w = {np.sqrt(sigma2):.6f}; sigma_w*sqrt(pi*N/4) = "
          f"{np.sqrt(sigma2) * np.sqrt(np.pi * N / 4):.4f}; sqrt(mu*pi/4) = {np.sqrt(mu * np.pi / 4):.4f}")
    print(f"теоретическое значение flatness для комплексного белого шума: exp(-gamma) = {np.exp(-GAMMA):.5f}")


if __name__ == "__main__":
    main()
