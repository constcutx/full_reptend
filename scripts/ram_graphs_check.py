#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RAM-GRAPHS — численная часть RAM-MAP: Ramanujan-графы vs наши объекты.

Проверки:
  [1] VIS14-граф: Кэли на мультипликативной группе (Z/p)*, S = {10, 10^{-1}}:
      спектр = объединение (p-1)/T циклов длины T = ord_p(10); lambda_2 = 2cos(2*pi/T);
      сверка формулы с numpy-спектром для p = 7, 13.
  [2] Семейство "коротких геометрических прогрессий": циклическая группа Z/T
      (модель H = <10> c (Z/p)*, p = 193, T = 192, full reptend), связное множество
      S_m = {+-10^i, i < m}, степень d = min(2m, T):
      lambda_max = 2 max_{j чётных} |sin(pi*j*m/T)/sin(pi*j/T)| — квадратичного закона
      (типа 2*sqrt(d-1)) НЕТ; сравнение с границей Рамануджана; сверка с FFT (наши DFT).
  [3] Пэли-граф (разностное множество QR) на (Z/p,+): lambda = (-1 +- sqrt(p))/2;
      проверка границы Рамануджана для всех простых p < 10^4, p = 1 mod 4;
      прямая сверка спектра (numpy) для p = 29, 97; DFT QR-индикатора = сумма Гаусса.
  [4] LPS X^{13,5} (p=13, q=5, PGL(2,5), d = 14): 120 вершин, полный спектр (numpy);
      ЛЮБОПЫТНОСТЬ: граф двудольный (p не QR mod q), поэтому |lambda| = d = 14
      исключается по определению; max нетривиального |lambda| сравнить с 2*sqrt(13).
  [5] LPS X^{5,13} (p=5, q=13, PGL(2,13), d = 6): 2184 вершины; степенной метод на
      ортогональном дополнении к 1 и det-характеру; max нетривиального |lambda| <= 2*sqrt(5).

Запуск: python3 ath/research/ram_graphs_check.py
Пишет рядом ram_graphs_check_results.txt.
"""
import math
import numpy as np

OUT = []


def out(s=""):
    print(s, flush=True)
    OUT.append(str(s))


# ---------------------------------------------------------------- arithmetic
def factorize(n):
    res = {}
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            res[d] = res.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        res[m] = res.get(m, 0) + 1
    return res


def euler_phi(n):
    r = n
    for p in factorize(n):
        r -= r // p
    return r


def order_mod(n, b):
    if math.gcd(n, b) != 1:
        return 0
    phi = euler_phi(n)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


# ================================================================ [1] VIS14
out("=" * 78)
out("[1] VIS14: граф Кэли на мультипликативной группе (Z/p)*, S = {10, 10^{-1}}")
out("    спектр = объединение (p-1)/T циклов длины T = ord_p(10); проверка формулы")
out("=" * 78)


def mult_cayley_adj(p, b=10):
    verts = list(range(1, p))
    idx = {x: i for i, x in enumerate(verts)}
    A = np.zeros((len(verts), len(verts)))
    for x in verts:
        y = (x * b) % p
        A[idx[x], idx[y]] = 1.0
        A[idx[y], idx[x]] = 1.0
    return A


rows1 = []
for p in [7, 11, 13, 17, 19, 23, 29, 31, 97, 193]:
    T = order_mod(p, 10)
    comps = (p - 1) // T
    assert comps * T == p - 1
    if T > 2:
        lam2 = 2 * math.cos(2 * math.pi / T)
    elif T == 2:
        lam2 = 1.0  # 10 = -1: паросочетание x--(-x), спектр +-1
    else:
        lam2 = float("nan")  # p=3: петли
    rows1.append((p, T, comps, lam2))
    out(f"  p={p:4d}: T=ord_p(10)={T:3d}, компонент (циклов)={comps:3d}, "
        f"d=2, lambda_2=2cos(2pi/T)={lam2:.6f}, запас до 2sqrt(d-1)=2: {2-lam2:.6f}, "
        f"нормированный зазор (d-lambda_2)/d = {1-lam2/2:.2e}")

for p in [7, 13]:
    A = mult_cayley_adj(p)
    ev = np.linalg.eigvalsh(A)
    T = order_mod(p, 10)
    comps = (p - 1) // T
    expected = []
    for k in range(T):
        expected += [2 * math.cos(2 * math.pi * k / T)] * comps
    expected = np.sort(np.array(expected))
    dev = float(np.max(np.abs(ev - expected)))
    out(f"  numpy-сверка p={p}: max|спектр A - формула 2cos(2pi k/T)| = {dev:.2e} "
        f"(спектр C_T, кратность {comps})")
    assert dev < 1e-12

# ================================================================ [2] S_m
out()
out("=" * 78)
out("[2] 'Короткие геометрические прогрессии': циклическая Z/T (H = <10> c (Z/p)*,")
out("    p=193, T=192, full reptend), S_m = {+-10^i: i<m}, d = min(2m, T)")
out("    lambda_max = 2*max_{j чётных} |sin(pi*j*m/T)/sin(pi*j/T)|;  граница = 2sqrt(d-1)")
out("=" * 78)
T193 = 192
assert order_mod(193, 10) == T193 and is_prime(193)


def seg_lam_max(m, T=T193):
    best = 0.0
    for j in range(2, T, 2):
        v = abs(math.sin(math.pi * j * m / T) / math.sin(math.pi * j / T))
        best = max(best, v)
    return 2.0 * best


def seg_d(m, T=T193):
    return min(2 * m, T)


bad = []
for m in [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 80, 88, 92, 95, 96]:
    d = seg_d(m)
    lam = seg_lam_max(m)
    bound = 2 * math.sqrt(d - 1)
    ok = lam <= bound + 1e-9
    if not ok:
        bad.append(m)
    out(f"  m={m:3d}: d={d:3d}, lambda_max={lam:8.4f}, 2sqrt(d-1)={bound:8.4f}, "
        f"lam/граница={lam/bound:6.3f}, Рамануджан={'ДА' if ok else 'НЕТ'}")

# сверка формулы с FFT (наши DFT-инструменты): спектр циркулянта = FFT индикатора
for m_check in [8, 24, 48]:
    c = np.zeros(T193)
    for i in range(m_check):
        c[i % T193] += 1.0
        c[(i + T193 // 2) % T193] += 1.0
    ev_fft = np.sort(np.abs(np.fft.fft(c)))
    lam_fft = ev_fft[-2]  # последний = d (k=0); предпоследний = max нетривиальный
    lam_formula = seg_lam_max(m_check)
    assert abs(lam_fft - lam_formula) < 1e-8, (m_check, lam_fft, lam_formula)
    out(f"  сверка FFT (наши DFT): m={m_check}: max|DFT|= {lam_fft:.6f} == формула "
        f"{lam_formula:.6f} (d={seg_d(m_check)})")

out(f"  НАРУШЕНИЯ границы: m = {bad} (первые {len(bad)} из рассмотренных)")
out("  ВЫВОД: геометрическая прогрессия (интервал в dlog-порядке) даёт lambda_max ~ d,")
out("  без квадратичного сокращения; Рамануджан нарушается для малых m и восстанавливается")
out("  лишь у порога m ~ T/2, когда S_m становится почти всей группой (нетривиальной части")
out("  спектра почти не остаётся). Сравнить с [3]: разностное множество QR даёт sqrt(p).")

# ================================================================ [2b] c_q
out()
out("=" * 78)
out("[2b] НАШИ суммы Рамануджана как спектр: граф Кэли на Z/q с генераторами U=(Z/q)^x:")
out("     lambda_n = sum_{u in U} e^{2pi i n u/q} = c_q(n)  (литеральный мост c_q <-> графы)")
out("     d = phi(q), граница Рамануджана 2sqrt(d-1); чётные q двудольны (lambda=-d)")
out("=" * 78)


def mobius(n):
    f = factorize(n)
    if any(e > 1 for e in f.values()):
        return 0
    return (-1) ** len(f)


def divisors(n):
    ds = [1]
    for p, e in factorize(n).items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def ramanujan_c(q, n):
    g = math.gcd(q, n)
    return sum(d * mobius(q // d) for d in divisors(g))


bad_odd = []
bad_even = []
worst = (0.0, None)
for q in range(3, 301):
    d = euler_phi(q)
    vals = [ramanujan_c(q, n) for n in range(1, q)]
    mx = max(abs(v) for v in vals)
    bipartite = (q % 2 == 0)
    base = mx
    if bipartite and mx == d:
        base = max(abs(v) for v in vals if abs(v) != d)
    bound = 2 * math.sqrt(d - 1)
    r = base / bound
    if r > 1:
        (bad_even if bipartite else bad_odd).append((q, d, base, r))
    if r > worst[0]:
        worst = (r, (q, d, base, bound))
out(f"  проверено q = 3..300: нарушения (нечётные q): {len(bad_odd)} "
    f"{[b[0] for b in bad_odd[:10]]}")
out(f"  нарушения с учётом двудольности (чётные q): {len(bad_even)} "
    f"{[b[0] for b in bad_even[:10]]}")
out(f"  максимум отношения: q={worst[1][0]}, phi={worst[1][1]}, max|c|={worst[1][2]}, "
    f"граница={worst[1][3]:.3f}, отн.={worst[0]:.3f}")
for pp in [11, 101, 1021]:
    q = 3 * pp
    d = euler_phi(q)
    mx = max(abs(ramanujan_c(q, n)) for n in range(1, q))
    out(f"  пример q=3*{pp}={q}: d=phi={d}, max|c_q(n)|={mx} (=d/2), "
        f"граница={2*math.sqrt(d-1):.3f} => "
        f"{'НЕТ' if mx > 2*math.sqrt(d-1) else 'ДА'}")
p0 = 7
assert ramanujan_c(p0, 0) == p0 - 1
assert all(ramanujan_c(p0, n) == -1 for n in range(1, p0))
out("  контроль: q=7: c_7 = [6,-1,-1,-1,-1,-1,-1] — полный граф K_7 (Рамануджан) ok")
for q in [8, 9, 15, 27]:
    row = np.zeros(q)
    for u in range(1, q):
        if math.gcd(u, q) == 1:
            row[u] = 1.0
    A_c = np.array([[row[(j - i) % q] for j in range(q)] for i in range(q)])
    ev = np.linalg.eigvalsh(A_c)
    cvals = np.sort(np.array([ramanujan_c(q, n) for n in range(q)], dtype=float))
    dev = float(np.max(np.abs(ev - cvals)))
    out(f"  явная сверка q={q}: max|eig(циркулянт 1_U) - c_q(n)| = {dev:.2e} "
        f"(степени {int(A_c.sum(axis=1)[0])})")
    assert dev < 1e-9
out("  ВЫВОД: граф по ВСЕМ единицам даёт спектр ровно c_q(n), но он НЕ Рамануджан в общем")
out("  случае (q=3p: |c|=d/2 >> 2sqrt(d-1)); c_q — спектр «единичного» графа, но не")
out("  экспандер. Близость к Рамануджану — свойство РАЗНОСТНЫХ множеств (Пэли), а не единиц.")


# ================================================================ [3] Paley
out()
out("=" * 78)
out("[3] Пэли-граф (разностное множество QR = our 12d/T38) на (Z/p,+):")
out("    lambda = (-1 +- sqrt(p))/2,  d=(p-1)/2,  граница 2sqrt(d-1)")
out("=" * 78)
pal = []
for p in primes_upto(10000):
    if p % 4 != 1:
        continue
    d = (p - 1) // 2
    lam = (math.sqrt(p) + 1) / 2
    bound = 2 * math.sqrt(d - 1)
    pal.append((p, lam, bound, lam / bound))
worst = max(pal, key=lambda r: r[3])
best = min(pal, key=lambda r: r[3])
out(f"  проверено простых p = 1 (mod 4), p < 10^4: {len(pal)}")
out(f"  max отношения lambda/граница: p={worst[0]}, lam={worst[1]:.4f}, "
    f"граница={worst[2]:.4f}, отн.={worst[3]:.4f}")
out(f"  min отношения: p={best[0]}, отн.={best[3]:.4f}  (все < 1 => ВСЕ Пэли Рамануджана)")
assert all(r[3] < 1.0 for r in pal)


def paley_spectrum(p):
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p))
    for x in range(p):
        for y in range(p):
            if x != y and (y - x) % p in qr:
                A[x, y] = 1.0
    return np.linalg.eigvalsh(A), qr


for p in [29, 97]:
    ev, qr = paley_spectrum(p)
    r1 = (-1 + math.sqrt(p)) / 2
    r2 = (-1 - math.sqrt(p)) / 2
    d = (p - 1) // 2
    f = (p - 1) // 2
    model = sorted([d] + [r1] * f + [r2] * f)
    dev = float(np.max(np.abs(ev - np.array(model))))
    out(f"  numpy p={p}: спектр = {{k={d}, (-1+-sqrt({p}))/2 (кратность {f})}}; "
        f"max отклонение = {dev:.2e}")
    # DFT индикатора QR = сумма Гаусса: sum_{s in QR} z^{ks} = (-1 + chi(k) G)/2
    G = np.sum([np.exp(2j * np.pi * s / p) for s in qr])  # k=1
    out(f"    сумма Гаусса по QR (k=1): {G.real:.6f}+{G.imag:.6f}i ~ (sqrt(p)-1)/2 = "
        f"{(math.sqrt(p)-1)/2:.6f}")
    assert abs(G.real - (math.sqrt(p) - 1) / 2) < 1e-9 and abs(G.imag) < 1e-9
    assert dev < 1e-9

# ================================================================ [4] LPS X^{13,5}
out()
out("=" * 78)
out("[4] LPS X^{13,5}: p=13, q=5 (p не QR mod q) => PGL(2,5), 120 вершин, d=p+1=14")
out("=" * 78)


def sqrt_m1(q):
    for i in range(1, q):
        if i * i % q == q - 1:
            return i
    raise ValueError


def reps_four_squares(p):
    reps = []
    r = math.isqrt(p)
    evens = [v for v in range(-r, r + 1) if v % 2 == 0]
    for a1 in evens:
        for a2 in evens:
            for a3 in evens:
                s = p - a1 * a1 - a2 * a2 - a3 * a3
                if s <= 0:
                    continue
                a0 = math.isqrt(s)
                if a0 * a0 == s and a0 % 2 == 1:
                    reps.append((a0, a1, a2, a3))
    return reps


def mat_mul(M, N, q):
    a, b, c, d = M
    e, f, g, h = N
    return ((a * e + b * g) % q, (a * f + b * h) % q,
            (c * e + d * g) % q, (c * f + d * h) % q)


def mat_norm(M, q):
    a, b, c, d = (x % q for x in M)
    for v in (a, b, c, d):
        if v:
            inv = pow(v, q - 2, q)
            return ((a * inv) % q, (b * inv) % q, (c * inv) % q, (d * inv) % q)
    raise ValueError("zero matrix")


def lps_generators(p, q):
    i = sqrt_m1(q)
    gens = set()
    for (a0, a1, a2, a3) in reps_four_squares(p):
        M = ((a0 + i * a1) % q, (a2 + i * a3) % q,
             (-a2 + i * a3) % q, (a0 - i * a1) % q)
        gens.add(mat_norm(M, q))
    return sorted(gens)


def build_group(gens, q):
    idm = (1, 0, 0, 1)
    idx = {idm: 0}
    order = [idm]
    head = 0
    while head < len(order):
        g = order[head]
        head += 1
        for s in gens:
            h = mat_norm(mat_mul(g, s, q), q)
            if h not in idx:
                idx[h] = len(order)
                order.append(h)
    return order, idx


def lps_report(p, q, full_spectrum=True):
    reps = reps_four_squares(p)
    gens = lps_generators(p, q)
    out(f"  p={p}, q={q}: решений a0^2+a1^2+a2^2+a3^2={p} (a0>0 неч., ост. чёт.): "
        f"{len(reps)} = p+1? {len(reps) == p + 1}; различных генераторов в PGL(2,{q}): "
        f"{len(gens)}")
    invs_ok = all(mat_norm((s[3], (-s[1]) % q, (-s[2]) % q, s[0]), q) in set(gens)
                  for s in gens)
    out(f"  S = S^-1 (неориентированность): {invs_ok}")
    order, idx = build_group(gens, q)
    N = len(order)
    d = len(gens)
    out(f"  |<S>| = {N}; ожидание |PGL(2,{q})| = q(q^2-1) = {q*(q*q-1)}; "
        f"совпало: {N == q * (q * q - 1)}; степень d = {d}")
    # матрица смежности
    A = np.zeros((N, N))
    perms = {}
    for s in gens:
        pr = np.empty(N, dtype=np.int64)
        for x in range(N):
            pr[x] = idx[mat_norm(mat_mul(order[x], s, q), q)]
        perms[s] = pr
        A[np.arange(N), pr] += 1.0
    sym = bool(np.abs(A - A.T).max() < 0.5)
    out(f"  матрица смежности симметрична: {sym}; строки-степени = {int(A.sum(axis=1).min())}"
        f"..{int(A.sum(axis=1).max())}")
    # двудольность: 2-раскраска BFS
    color = -np.ones(N, dtype=np.int64)
    color[0] = 0
    stack = [0]
    bip = True
    while stack:
        x = stack.pop()
        for s in gens:
            y = perms[s][x]
            if color[y] < 0:
                color[y] = 1 - color[x]
                stack.append(int(y))
            elif color[y] == color[x]:
                bip = False
    out(f"  двудольный: {bip} (частей: {int((color == 0).sum())} / "
        f"{int((color == 1).sum())})")
    bound = 2 * math.sqrt(d - 1)
    if full_spectrum:
        ev = np.linalg.eigvalsh(A)
        trivial_pos = float(ev[-1])
        trivial_neg = float(ev[0])
        nontriv = ev[np.abs(np.abs(ev) - d) > 1e-8]
        lam2 = float(np.max(np.abs(nontriv))) if nontriv.size else 0.0
        out(f"  спектр: lambda_max = {trivial_pos:.6f} (= d), lambda_min = {trivial_neg:.6f}"
            f" (= -d); из них |lambda|=d: {(np.abs(np.abs(ev)-d) < 1e-8).sum()} шт.")
        vals, cnts = np.unique(np.round(ev, 9), return_counts=True)
        table = ", ".join(f"{v:+.6f} x{m}" for v, m in zip(vals, cnts))
        out(f"  спектр (значение x кратность): {table}")
        s2 = float(np.sum(ev ** 2))
        out(f"  контроль: sum lambda^2 = {s2:.6f} (N*d = {N*d}); sum lambda = "
            f"{float(np.sum(ev)):.2e}")
        out(f"  max нетривиального |lambda| = {lam2:.10f}; граница 2sqrt(d-1) = "
            f"{bound:.10f}; Рамануджан: {lam2 <= bound + 1e-9}")
        return lam2, bound
    else:
        # степенной метод: ортогональное дополнение к 1 и к det-характеру (двудольность)
        v1 = np.ones(N) / math.sqrt(N)
        v2 = np.ones(N) / math.sqrt(N) if not bip else (
            1.0 - 2.0 * color) / math.sqrt(N)

        def matvec(v):
            r = np.zeros(N)
            for s in gens:
                r += v[perms[s]]
            return r

        def proj(u):
            u = u - (u @ v1) * v1
            u = u - (u @ v2) * v2
            return u

        # (a) степенной метод на A^2 в ортогональном дополнении к 1 и det-характеру
        rng = np.random.default_rng(1)
        w = proj(rng.standard_normal(N))
        w /= np.linalg.norm(w)
        prev = None
        for it in range(60000):
            w = proj(matvec(matvec(w)))
            nrm = np.linalg.norm(w)
            w /= nrm
            val = float(w @ matvec(matvec(w)))
            if prev is not None and abs(val - prev) < 1e-13:
                break
            prev = val
        lam = math.sqrt(max(val, 0.0))
        out(f"  степенной метод (итераций {it+1}): lambda^2 = {val:.10f}, "
            f"max нетривиального |lambda| = {lam:.10f}; граница 2sqrt(d-1) = "
            f"{bound:.10f}; Рамануджан: {lam <= bound + 1e-7}")

        # (b) Lanczos на спроецированном операторе (кросс-чек, 30 шагов,
        #     полная реортогонализация) — топ алгебраических Ritz-значений
        def lanczos_ritz(k=30, seed=7):
            rng2 = np.random.default_rng(seed)
            q = proj(rng2.standard_normal(N))
            q /= np.linalg.norm(q)
            Q = []
            alpha = []
            beta = []
            q_prev = None
            for i in range(k):
                Q.append(q)
                z = proj(matvec(q))
                a = float(q @ z)
                z = z - a * q
                if q_prev is not None:
                    z = z - beta[-1] * q_prev
                for u in Q:
                    z = z - (z @ u) * u
                alpha.append(a)
                bn = float(np.linalg.norm(z))
                beta.append(bn)
                if bn < 1e-12:
                    break
                q_prev = q
                q = z / bn
            m = len(alpha)
            off = beta[:-1]
            T = np.diag(alpha) + np.diag(off, 1) + np.diag(off, -1)
            return np.linalg.eigvalsh(T)

        ritz = lanczos_ritz()
        top = [float(x) for x in ritz[::-1][:6]]
        out(f"  Lanczos (k=30, проекция): топ-6 алгебраических Ritz = "
            f"{['%.8f' % t for t in top]}")
        lam_lan = top[0]
        out(f"  кросс-чек: max нетривиального |lambda| (Lanczos) = {lam_lan:.10f} "
            f"vs степенной {lam:.10f}; разность {abs(lam_lan-lam):.2e}")
        assert abs(lam_lan - lam) < 1e-6
        return lam, bound


lam2_135, b_135 = lps_report(13, 5, full_spectrum=True)
out()
out("=" * 78)
out("[5] LPS X^{5,13}: p=5, q=13 (p не QR mod q) => PGL(2,13), 2184 вершины, d=6")
out("=" * 78)
lam2_513, b_513 = lps_report(5, 13, full_spectrum=False)

# ================================================================ [6] итог
out()
out("=" * 78)
out("[6] СВОДКА RAM-GRAPHS")
out("=" * 78)
out(f"  X^13,5: max нетрив. |lambda| = {lam2_135:.6f} <= 2sqrt13 = {b_135:.6f}  "
    f"(разница {b_135-lam2_135:.2e})")
out(f"  X^5,13: max нетрив. |lambda| = {lam2_513:.6f} <= 2sqrt5  = {b_513:.6f}  "
    f"(разница {b_513-lam2_513:.2e})")
out("  Paley: все p<10^4 (p=1 mod 4) удовлетворяют границе (max отношение < 1).")
out("  Геометрические прогрессии S_m: граница НАРУШАЕТСЯ при малых m; FFT-сверка ок.")
out("  c_q-граф (единицы Z/q): спектр = c_q(n), но Рамануджан НАРУШАЕТСЯ (нечётные q),")
out("    напр. q=3*1021: |c|=d/2 >> 2sqrt(d-1); c_q — не экспандер.")
out("  VIS14-граф {10,10^{-1}}: объединение циклов, спектр 2cos(2pi k/T) — Рамануджан")
out("  лишь вырожденно (d=2), нормированный зазор ~ (2pi/T)^2 -> 0.")

with open("ath/research/ram_graphs_check_results.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(OUT) + "\n")
print("\n[written] ath/research/ram_graphs_check_results.txt")
