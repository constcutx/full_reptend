#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E6 — «Невидимые подпространства» (WnW): сигналы с нулевым спектром на заданных частотах.

Постановка. w ∈ ℝ^N; ДПФ в минус-конвенции канона `wnw/DEFINITIONS.md` §2.1:
    X_k(w) = Σ_{n=0}^{N−1} w_n · e^{−2πikn/N}      (np.fft.fft).
Для K ⊆ {1, …, N−1} определяется линейное подпространство
    V_K = { w ∈ ℝ^N : X_k(w) = 0  для всех k ∈ K }.

Теория (ℝ-случай; conj-симметрия X_{N−k} = conj(X_k), канон §2.2).
1) Определим U = K ∪ (N−K) mod N (N−K = {N−k mod N : k ∈ K}).
   Для вещественного w условие X_k = 0 при k ∉ {0, N/2} равносильно паре
   вещественных условий Re X_k = 0 и Im X_k = 0, а из симметрии X_{N−k} = conj X_k
   те же два условия накрывают и бину N−k. Самосопряжённая бина k = N/2 (N чётно)
   даёт ровно одно вещественное условие, и U содержит её один раз.
   Итого число независимых вещественных условий = |U|, значит
       dim_ℝ V_K = N − |K ∪ (N−K)|.                                   [Л1]
2) V_K = ( span_ℝ{ Re e_k, Im e_k : k ∈ K } )^⊥, где e_k(n) = e^{+2πikn/N};
   V_K — ортогональное дополнение подпространства вещественных гармоник на K.
3) Эквивалентно: спектр w сосредоточен вне U. Явный ортонормированный базис:
   DC (при K ⊆ {1..N−1}), Nyquist (−1)^n (если N чётно и N/2 ∉ U), и пары
   cos(2πkn/N)/sin(2πkn/N) для k = 1..N//2, k ∉ U (для чётного N бина k = N/2 не даёт sin-пары).
4) Над ℂ: dim_ℂ {w ∈ ℂ^N : X_k = 0, k∈K} = N − |K| (уравнения независимы).

Канон WnW: окна центрированные (X_0 = 0) ⇒ если положить V_K^cent = V_K ∩ {X_0 = 0},
то dim = N − |U| − 1 (выкидывается DC-вектор).

Числовые проверки (все детерминированы; только numpy):
  • rank/SVD вещественной матрицы условий (2|K| × N из Re/Im) — [Л1];
  • независимое построение гармонического базиса → dim и ортогональность;
  • примеры невидимых сигналов, их спектральные «маски»;
  • проектор P_K на V_K: идемпотентность, циркулянтность, ядро-фильтр;
  • режекторный КИХ-фильтр (комб) с нулями на K: мин. порядок |U|, образ = V_K;
  • демо маскировки: спрятанный сигнал не меняет бины K (до машинной точности),
    цена — энергия в остальных бинах; ёмкость = dim V_K.

Прогон: python3 ath/research/wnw_invisible_subspaces.py   (numpy 1.26.4)
"""
import numpy as np

SEED_A = 20260913
SEED_B = 20260914
TOL = 1e-9


# --------------------------------------------------------------------------
# Определения и базовые объекты
# --------------------------------------------------------------------------
def active_set(N, K):
    """U = K ∪ (N−K) mod N — частоты, реально затронутые условиями (устойчиво к k>N/2)."""
    S = set()
    for k in K:
        S.add(int(k) % N)
        S.add((-int(k)) % N)
    return sorted(S)


def dim_formula(N, K):
    """dim_ℝ V_K = N − |K ∪ (N−K)|."""
    return N - len(active_set(N, K))


def real_constraints(N, K):
    """Вещественная матрица условий A (2|K| × N): строки Re и Im от e^{−2πikn/N}."""
    n = np.arange(N)
    rows = []
    for k in K:
        w = 2.0 * np.pi * k / N
        rows.append(np.cos(w * n))   # Re X_k = Σ w_n cos(...)
        rows.append(np.sin(w * n))   # Im X_k = −Σ w_n sin(...)  (знак строки не важен)
    if not rows:
        return np.zeros((0, N))
    return np.vstack(rows)


def complex_constraints(N, K):
    """Комплексная матрица условий (|K| × N): строки e^{−2πikn/N}."""
    n = np.arange(N)
    if not K:
        return np.zeros((0, N), dtype=complex)
    return np.exp(-2j * np.pi * np.outer(np.asarray(K, int), n) / N)


def svd_decomp(A, tol=TOL):
    """SVD: rank, сингулярные числа, ортонормированный базис всего пространства (V)."""
    if A.size == 0:
        n = A.shape[1] if A.ndim == 2 else 1
        dt = complex if np.iscomplexobj(A) else float
        return 0, np.zeros(0), np.eye(n, dtype=dt)
    _, s, Vt = np.linalg.svd(A, full_matrices=True)
    smax = float(s[0]) if s.size else 0.0
    r = int((s > tol * max(smax, 1.0)).sum())
    return r, s, Vt.T


def harmonic_basis(N, K):
    """Ортонормированный «гармонический» базис V_K: DC [+ Nyquist] + cos/sin-пары вне U."""
    U = set(active_set(N, K))
    n = np.arange(N)
    B = []
    if 0 not in U:
        B.append(np.ones(N) / np.sqrt(N))
    if N % 2 == 0 and (N // 2) not in U:
        B.append(((-1.0) ** n) / np.sqrt(N))
    for k in range(1, N // 2 + 1):          # k = 1..N//2, для чётного N исключая сам Nyquist
        if k == N // 2 and N % 2 == 0:
            continue
        if k not in U:
            B.append(np.cos(2 * np.pi * k * n / N) * np.sqrt(2.0 / N))
            B.append(np.sin(2 * np.pi * k * n / N) * np.sqrt(2.0 / N))
    return np.array(B) if B else np.zeros((0, N))


def zeros_on_K(w, N, K):
    """max_{k∈K} |X_k(w)|."""
    if not K:
        return 0.0
    X = np.fft.fft(w)
    return float(np.max(np.abs(X[np.asarray(K, int)])))


def spectral_mask(w, N, rel=1e-9):
    """Бины с |X_k| > rel·max|X| — «маска» носителя спектра."""
    X = np.abs(np.fft.fft(w))
    m = X.max()
    if m == 0:
        return []
    return [int(k) for k in np.where(X > rel * m)[0]]


def fmt_mask(mask, short=14):
    if not mask:
        return "{}"
    if len(mask) <= short:
        return "{" + ",".join(str(k) for k in mask) + "}"
    return "{" + ",".join(str(k) for k in mask[:short]) + ",...} (" + str(len(mask)) + " бинов)"


def fmt_list(K, short=20):
    K = sorted(int(k) for k in K)
    if len(K) <= short:
        return "{" + ",".join(str(k) for k in K) + "}"
    return "{" + ",".join(str(k) for k in K[:6]) + ",...," + str(K[-1]) + "} (" + str(len(K)) + ")"


def rand25(N, seed):
    """Случайные 25% частот из {1..N−1} (детерминированно)."""
    t = max(1, int(round(0.25 * (N - 1))))
    rng = np.random.default_rng(seed)
    return sorted(rng.choice(np.arange(1, N), size=t, replace=False).tolist())


# --------------------------------------------------------------------------
# Анализ одного (N, K)
# --------------------------------------------------------------------------
def analyze(N, K, tol=TOL):
    """Сводные числа: формулы, ранги, размерности, согласие базисов."""
    U = active_set(N, K)
    d_f = dim_formula(N, K)
    A = real_constraints(N, K)
    r, s, V = svd_decomp(A, tol)
    d_svd = N - r
    B = harmonic_basis(N, K)
    d_b = B.shape[0]
    # условия на гармоническом базисе: A·b ≈ 0
    zero_err = float(np.max(np.abs(A @ B.T))) if (A.size and B.size) else 0.0
    # ортонормированность базиса
    orth_err = float(np.max(np.abs(B @ B.T - np.eye(d_b)))) if d_b else 0.0
    # сверка подпространств SVD и гармонического базиса (обе проекции)
    resid = 0.0
    if d_svd and d_b:
        Qb = B.T                       # N × d_b
        Psvd = Qb @ Qb.T               # ортопроектор на гармонический базис
        Vnull = V[:, r:]               # базис V_K из SVD
        resid = max(resid, float(np.max(np.abs(Psvd @ Vnull - Vnull))))
        Qn = Vnull @ Vnull.T
        resid = max(resid, float(np.max(np.abs(Qn @ Qb - Qb))))
        resid = max(resid, float(np.max(np.abs(Qb - Psvd @ Qb))))
    # комплексная размерность (контроль): rank A_ℂ = |K| ⇒ dim = N − |K|
    Ac = complex_constraints(N, K)
    rc, _, _ = svd_decomp(Ac, tol)
    d_c = N - rc
    return dict(N=N, K=sorted(K), U=U, nK=len(K), nU=len(U), d_f=d_f, rank=r,
                d_svd=d_svd, d_b=d_b, zero_err=zero_err, orth_err=orth_err,
                resid=resid, rc=rc, d_c=d_c, ok=(d_f == d_svd == d_b))


def print_dim_table(N, cases):
    print(f"\n#### N = {N}: ранг и размерность V_K = {{w : X_k(w)=0, k∈K}}")
    print("| K | \\|K\\| | \\|U\\| = \\|K∪(N−K)\\| | dim (формула) | rank A | dim (SVD) | dim (базис) | max\\|A·B\\| | орто-ошибка | resid | dimℂ=N−\\|K\\| | OK |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for lab, K in cases:
        a = analyze(N, K)
        print(f"| {lab} | {a['nK']} | {a['nU']} | {a['d_f']} | {a['rank']} | {a['d_svd']} | "
              f"{a['d_b']} | {a['zero_err']:.2e} | {a['orth_err']:.2e} | {a['resid']:.2e} | "
              f"{a['d_c']} | {'OK' if a['ok'] else 'FAIL'} |")
    return all(analyze(N, K)['ok'] for _, K in cases)


def examples_for(N, K, seed=0):
    """Примеры элементов V_K (нормированные): (имя, вектор)."""
    U = set(active_set(N, K))
    n = np.arange(N)
    ex = []
    ex.append(("DC (константа)", np.ones(N) / np.sqrt(N)))
    ks = [k for k in range(1, N // 2 + 1) if k not in U and not (N % 2 == 0 and k == N // 2)]
    if ks:
        k0 = ks[0]
        ex.append((f"cos(2π·{k0}n/N)", np.cos(2 * np.pi * k0 * n / N) * np.sqrt(2.0 / N)))
        ex.append((f"sin(2π·{k0}n/N)", np.sin(2 * np.pi * k0 * n / N) * np.sqrt(2.0 / N)))
    if N % 2 == 0 and (N // 2) not in U:
        ex.append(("Nyquist (−1)^n", ((-1.0) ** n) / np.sqrt(N)))
    B = harmonic_basis(N, K)
    if B.shape[0]:
        rng = np.random.default_rng(seed)
        v = rng.standard_normal(B.shape[0]) @ B
        v = v / np.linalg.norm(v)
        ex.append((f"случайная комбинация (seed {seed})", v))
    return ex


def print_examples(N, K, seed=0, title=None):
    U = active_set(N, K)
    if title:
        print(f"\n#### {title}")
    print(f"N={N}, K={fmt_list(K)}, U={{...}}={fmt_list(U)}: dim = {dim_formula(N,K)}. "
          f"Примеры (нормированы на ‖w‖=1):")
    print("| пример | max_{k∈K}\\|X_k\\| | max_k\\|X_k\\| | маска supp(X) | w_0..w_7 |")
    print("|---|---|---|---|---|")
    for name, w in examples_for(N, K, seed):
        X = np.abs(np.fft.fft(w))
        zk = zeros_on_K(w, N, K)
        mask = spectral_mask(w, N)
        vals = ", ".join(f"{v:+.3f}" for v in w[:8])
        print(f"| {name} | {zk:.2e} | {X.max():.4f} | {fmt_mask(mask)} | {vals} |")


def print_basis(N, K):
    B = harmonic_basis(N, K)
    U = set(active_set(N, K))
    labels = []
    n = np.arange(N)
    if 0 not in U:
        labels.append("DC: 1/√N")
    if N % 2 == 0 and (N // 2) not in U:
        labels.append("Nyquist: (−1)^n/√N")
    for k in range(1, N // 2 + 1):
        if N % 2 == 0 and k == N // 2:
            continue
        if k not in U:
            labels.append(f"cos_{k}·√(2/N)")
            labels.append(f"sin_{k}·√(2/N)")
    print(f"\n#### Базис V_K: N={N}, K={fmt_list(K)} — dim = {B.shape[0]}")
    print(f"Состав: {'; '.join(labels)}")
    print("Первые 3 вектора (первые 12 отсчётов):")
    for i in range(min(3, B.shape[0])):
        v = ", ".join(f"{x:+.4f}" for x in B[i][:12])
        print(f"  b{i} = [{v}, ...]")
    print(f"Проверка: max‖A·Bᵀ‖ = {np.max(np.abs(real_constraints(N, K) @ B.T)):.2e}; "
          f"‖B·Bᵀ − I‖_max = {np.max(np.abs(B @ B.T - np.eye(B.shape[0]))):.2e}")


def projector_report(N, K):
    """Проектор P на V_K: идемпотентность, циркулянтность, спектр ядра."""
    A = real_constraints(N, K)
    r, s, V = svd_decomp(A)
    Qe = V[:, :r]                       # базис образа A (гармоники на U)
    P = np.eye(N) - Qe @ Qe.T
    idem = float(np.max(np.abs(P @ P - P)))
    g = P[:, 0]
    # циркулянтность: P[i, j] == g[(i−j) mod N]
    C = np.array([[g[(i - j) % N] for j in range(N)] for i in range(N)])
    circ = float(np.max(np.abs(P - C)))
    G = np.fft.fft(g)
    U = active_set(N, K)
    gK = float(np.max(np.abs(G[U]))) if U else 0.0
    comp = [k for k in range(N) if k not in U]
    gC = float(np.max(np.abs(G[comp] - 1.0))) if comp else 0.0
    return dict(N=N, K=K, d=N - r, idem=idem, circ=circ, gK=gK, gC=gC, g=g)


def print_projector(N, K):
    p = projector_report(N, K)
    print(f"P_K (N={N}, K={fmt_list(K)}): dim={p['d']}; ‖P²−P‖_max = {p['idem']:.2e}; "
          f"циркулянтность ‖P−C(g)‖ = {p['circ']:.2e}; "
          f"|ĝ_k| на K = {p['gK']:.2e}; |ĝ_k−1| вне K = {p['gC']:.2e}")
    return p


def comb_coeffs(N, K):
    """Реальный КИХ-комб c(z) с нулями на U: ∏(1 − 2cos(2πk/N)z⁻¹ + z⁻²), (1+z⁻¹) для N/2."""
    U = active_set(N, K)
    c = np.array([1.0])
    for m in U:
        if m == 0:
            continue
        if m > N // 2:
            continue                     # пара уже учтена при m' = N−m
        if N % 2 == 0 and m == N // 2:
            c = np.convolve(c, [1.0, 1.0])
        else:
            c = np.convolve(c, [1.0, -2.0 * np.cos(2 * np.pi * m / N), 1.0])
    return c, U


def print_comb(N, K, show_gain=False):
    c, U = comb_coeffs(N, K)
    C = np.fft.fft(c, N)
    zeros = float(np.max(np.abs(C[U]))) if U else 0.0
    rng = np.random.default_rng(1)
    x = rng.standard_normal(N)
    y = np.fft.ifft(np.fft.fft(x) * C).real
    img = zeros_on_K(y, N, K)
    print(f"КИХ-комб (N={N}, K={fmt_list(K)}): порядок = {len(c)-1} (=|U|={len(U)}); "
          f"c = [{', '.join(f'{v:+.6f}' for v in c)}]")
    print(f"  max|C_k| на K = {zeros:.2e}; образ фильтра: max|X_k(y)| на K = {img:.2e} "
          f"(случайный x, ‖x‖={np.linalg.norm(x):.3f})")
    if show_gain:
        gain = ", ".join(f"{k}:{abs(C[k]):.3f}" for k in range(N))
        print(f"  |C_k| по k=0..N−1: {gain}")
    return dict(c=c, zeros=zeros, img=img)


def masking_report(N, K, rho=0.1, seed=7, host="perm"):
    """Спрятанный сигнал h ∈ V_K: бины K не меняются; цена — энергия вне K."""
    n = np.arange(N)
    if host == "perm":
        rng0 = np.random.default_rng(11)
        xp = rng0.permutation(N)
        w_host = 2.0 * xp / (N - 1) - 1.0
    else:
        w_host = 2.0 * n / (N - 1) - 1.0
    B = harmonic_basis(N, K)
    rng = np.random.default_rng(seed)
    h = rng.standard_normal(B.shape[0]) @ B
    h = h / np.linalg.norm(h)
    eps = rho * np.linalg.norm(w_host)
    x = w_host + eps * h
    XH = np.fft.fft(w_host)
    dX = np.fft.fft(x) - XH
    U = active_set(N, K)
    allowed = [k for k in range(N) if k not in U]
    d = dim_formula(N, K)
    lhs = float(np.max(np.abs(dX[U]))) if U else 0.0
    scale = eps * np.sqrt(N)
    total = float(np.sum(np.abs(dX) ** 2))
    per_bin = total / len(allowed)
    med_host = float(np.median(np.abs(XH[allowed])))
    return dict(N=N, K=K, dim=d, rho=rho, lhs=lhs, rel=lhs / scale, total=total,
                parseval=N * eps ** 2, per_bin=per_bin, med_host=med_host,
                ratio=np.sqrt(per_bin) / med_host, dim_cent=d - 1,
                host_norm=float(np.linalg.norm(w_host)), eps=eps)


def print_masking(N, K, rho=0.1):
    m = masking_report(N, K, rho=rho)
    print(f"\nМаскировка N={N}, K={fmt_list(K)} (хост — случайное перестановочное окно, ρ={rho}):")
    print(f"  dim V_K = {m['dim']} (ёмкость: {m['dim']} вещественных чисел/блок; rate = {m['dim']/N:.4f} осей/отсчёт)")
    print(f"  ‖h‖=1, ε={m['eps']:.6f} (‖εh‖ = ρ·‖w_host‖, ‖w_host‖={m['host_norm']:.4f})")
    print(f"  max_{{k∈K}} |ΔX_k| = {m['lhs']:.2e}  (отн. масштаба ε√N: {m['rel']:.2e}) — бины K не изменились")
    print(f"  Парсеваль: Σ|ΔX|² = {m['total']:.6f}; N·ε² = {m['parseval']:.6f} (вся энергия — вне K)")
    print(f"  СК-амплитуда на невидимый бин: {np.sqrt(m['per_bin']):.4f} = {20*np.log10(m['ratio']):+.1f} дБ от медианы |X_host|")
    print(f"  в каноне WnW (X_0=0): dim_cent = {m['dim_cent']}")
    return m


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    np.set_printoptions(precision=6, suppress=True)
    print("=" * 100)
    print("E6 — НЕВИДИМЫЕ ПОДПРОСТРАНСТВА: V_K = {w ∈ ℝ^N : X_k(w)=0 ∀k∈K}")
    print(f"numpy {np.__version__}; seeds A={SEED_A}, B={SEED_B}; ДПФ — минус-конвенция канона WnW §2.1")
    print("=" * 100)
    ok_all = True

    # ---- §1. Ранг и размерность -------------------------------------------------
    print("\n\n### §1. Ранг и размерность (проверка формулы dim = N − |K ∪ (N−K)|)")
    for N in (16, 32, 64):
        cases = [
            ("K={1}", [1]),
            ("K={1,2}", [1, 2]),
            (f"K={{1..{N//2}}}", list(range(1, N // 2 + 1))),
            (f"K={{N/2}}", [N // 2]),
            (f"25% A (seed {SEED_A})", rand25(N, SEED_A)),
            (f"25% B (seed {SEED_B})", rand25(N, SEED_B)),
        ]
        if N == 16:
            cases.insert(0, ("K=∅ (контроль)", []))
        ok_all &= print_dim_table(N, cases)

    # ---- §2. Примеры и маски ----------------------------------------------------
    print("\n\n### §2. Примеры элементов V_K и их спектральные «маски»")
    print_examples(16, [1], seed=16, title="N=16, K={1}: базовые примеры")
    print_examples(16, [1, 2], seed=17)
    print_examples(64, [1], seed=64, title="N=64, K={1}: базовые примеры")
    print_examples(64, rand25(64, SEED_A), seed=642,
                   title=f"N=64, случайные 25% (seed {SEED_A})")

    # ---- §3. Базис и проектор ----------------------------------------------------
    print("\n\n### §3. Базис V_K и оператор проектирования")
    print_basis(16, [1])
    print_basis(16, [1, 2])
    print("Проекторы P_K (N, K): проверки")
    for N, K in [(16, [1]), (16, [1, 2]), (32, [5, 6]), (64, [1]), (64, rand25(64, SEED_A))]:
        print_projector(N, K)
    print("Явная проверка V_K = (span_ℝ{Re e_k, Im e_k : k∈K})^⊥ (e_k(n) = e^{+2πikn/N}):")
    for N, K in [(16, [1]), (16, [1, 2]), (64, rand25(64, SEED_A))]:
        A = real_constraints(N, K)
        r, s, V = svd_decomp(A)
        P = np.eye(N) - V[:, :r] @ V[:, :r].T
        n = np.arange(N)
        U = active_set(N, K)
        errK = max(float(np.linalg.norm(P @ np.exp(2j * np.pi * k * n / N)))
                   for k in U)
        comp = [k for k in range(N) if k not in U]
        errC = max(float(np.linalg.norm(P @ np.exp(2j * np.pi * k * n / N)
                                        - np.exp(2j * np.pi * k * n / N)))
                   for k in comp)
        print(f"  N={N}, K={fmt_list(K)}: max_{{k∈U}} ‖P e_k‖ = {errK:.2e}; "
              f"max_{{k∉U}} ‖P e_k − e_k‖ = {errC:.2e}")

    # ---- §4. Режекторные (notch) КИХ-фильтры ------------------------------------
    print("\n\n### §4. Связь с режекторными (notch) фильтрами ЦОС: комб-фильтр с нулями на K")
    print_comb(16, [1], show_gain=True)
    print_comb(16, [1, 2], show_gain=True)
    print_comb(64, [1])
    print_comb(32, [4, 12])
    # минимальность порядка: порядок 1 для пары {1, N−1} невозможен над ℝ
    a = -np.exp(2j * np.pi / 16)
    print(f"\nМинимальность порядка: реальный фильтр [1, a] (нуль в k=1) требует "
          f"a = −e^{{2πi/16}} = {a.real:+.6f}{a.imag:+.6f}i ∉ ℝ — порядок 1 невозможен;")
    print(f"  квадратичный фактор [1, −2cos(2π/16), 1] — минимальный (порядок |U|=2). "
          f"Для Nyquist-бины a = 1 ∈ ℝ ⇒ порядок 1 = |U|.")

    # ---- §5. Маскировка ----------------------------------------------------------
    print("\n\n### §5. Приложение: скрытый сигнал, не меняющий бины K (маскировка)")
    print_masking(64, [1], rho=0.1)
    print_masking(64, [1, 2], rho=0.1)
    print_masking(64, rand25(64, SEED_A), rho=0.1)
    print_masking(16, [1], rho=0.1)
    # контроль «выброса»: сравнение с утечкой наивного спрятанного сигнала
    N, K = 64, [1]
    B = harmonic_basis(N, K)
    rng = np.random.default_rng(5)
    v_bad = rng.standard_normal(N)
    v_bad = v_bad / np.linalg.norm(v_bad)   # не из V_K
    leak = zeros_on_K(v_bad, N, K)
    print(f"\nКонтроль: случайный вектор вне V_K (N={N}): max|X_k| на K = {leak:.3f} — утечка полная.")

    # ---- §6. Особые K -------------------------------------------------------------
    print("\n\n### §6. Особые случаи: K = 'всё, кроме одного', K = {1..N/2} и т.п.")
    print("| N | K | dim формула | dim SVD | комментарий |")
    print("|---|---|---|---|---|")
    for N in (16, 32, 64):
        for lab, K, com in [
            (f"K={{1..{N//2}}}", list(range(1, N // 2 + 1)), "остаются только константы (DC)"),
            (f"K={{1..{N//2 - 1}}}", list(range(1, N // 2)), "DC + Nyquist (dim 2): Nyquist не тронут, его пара — он сам"),
            (f"K={{1..{N-1}}}", list(range(1, N)), "только константы"),
            (f"всё, кроме j=3", [k for k in range(1, N) if k != 3], "только константы (j ≠ N/2 → X_j=0 из симметрии)"),
            (f"всё, кроме j=N/2={N//2}", [k for k in range(1, N) if k != N // 2],
             "DC + Nyquist (dim 2)"),
            (f"K={{N−1}}", [N - 1], f"то же V_K, что K={{1}}: |U|=2, dim=N−2={N-2}"),
        ]:
            a = analyze(N, K)
            ok_all &= a['ok']
            print(f"| {N} | {lab} | {a['d_f']} | {a['d_svd']} | {com} |")

    print("\n\n### §7. ИТОГ")
    print(f"Все проверки (формула = SVD = базис): {'OK' if ok_all else 'FAIL'}")
    print("Формулы: dim_ℝ V_K = N − |K ∪ (N−K)|; dim_ℂ = N − |K|; dim(центр.) = N − |U| − 1.")
    print("Базис: DC + Nyquist + cos/sin-пары разрешённых частот; P_K — циркулянт (ядро ĝ = 1_{k∉U});")
    print("комб-фильтр ∏(1 − 2cos(2πk/N)z⁻¹ + z⁻²) порядка |U| имеет образ V_K.")


if __name__ == "__main__":
    main()
