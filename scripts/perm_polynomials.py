#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
W13 -- Перестановочные полиномы/функции над Z/256 (mod 2^8): математическая разведка.

Метрики для f: Z/256 -> Z/256:
  * perm   -- биективность (injective == surjective на конечном множестве);
  * maxDDT -- max_{a!=0, b} #{x : f(x+a) - f(x) == b (mod 256)};
  * maxLAT -- max_{(u,v)!=(0,0)} |sum_x (-1)^{par(u&x) + par(v&f(x))}|;
  * NLmin  -- 128 - maxLAT/2 (нелинейность худшей компоненты b.f);
  * deg    -- макс. ANF-степень ненулевой компоненты b.f (булев 8-битный вход).

Дополнительно:
  * критерий Лауша-Нёбауэра/Райвеста: f --- перестановка Z/2^n (n>=2)
    <=> (A) a1 нечётно; (B) сумма a_i по нечётным i>=3 чётна; (C) сумма a_i (i>=1) нечётна;
    проверяется исчерпывающе для n=2,3,4 и случайно для n=8;
  * 5 случайных перестановок (baseline);
  * поиск лучших полиномов (малый maxDDT) в классах x+2h(x) и общих малой степени;
  * исчерпывающий минимум maxDDT по ВСЕМ перестановкам Z/q для q=4..9;
  * минимум maxDDT в классе x+2h(x) для Z/8, Z/16, Z/32 (полный перебор коэффициентов).

Запуск: python3 ath/research/perm_polynomials.py
Seed: 20260913 (numpy default_rng). Время ~30-60 c.
"""
import itertools
import sys
import time

import numpy as np

t0 = time.time()
N = 256
X = np.arange(N)
PAR = np.array([bin(i).count("1") & 1 for i in range(N)], dtype=np.int8)
POPC = np.array([bin(i).count("1") for i in range(N)], dtype=np.int64)
HMAT = (1 - 2 * PAR[np.bitwise_and(X[:, None], X[None, :])]).astype(np.int32)
rng = np.random.default_rng(20260913)


def log(*args):
    print(*args, flush=True)


# ---------------------------------------------------------------- базовые метрики
def vals(fn, n=N):
    return np.fromiter((int(fn(x)) % n for x in range(n)), dtype=np.int64, count=n)


def poly_vals(coeffs, n=N):
    xs = np.arange(n, dtype=np.int64)
    res = np.zeros(n, dtype=np.int64)
    xp = np.ones(n, dtype=np.int64)
    for c in coeffs:
        res = (res + (int(c) % n) * xp) % n
        xp = (xp * xs) % n
    return res


def distinct(v, n=N):
    return int(np.unique(v).size)


def ddt_matrix(v, n=N):
    m = np.zeros((n, n), dtype=np.int32)
    ar = np.arange(n)
    for a in range(1, n):
        d = (v[(ar + a) % n] - v) % n
        m[a] = np.bincount(d, minlength=n)
    return m


def ddt_max_fast(v, n=N):
    ar = np.arange(n)
    best, ba, bb = 0, 0, 0
    for a in range(1, n):
        d = (v[(ar + a) % n] - v) % n
        c = np.bincount(d, minlength=n)
        m = int(c.max())
        if m > best:
            best, ba, bb = m, a, int(c.argmax())
    return best, ba, bb


def lat_matrix(v, n=N):
    S = (1 - 2 * PAR[np.bitwise_and(X[:, None], v[None, :])]).astype(np.int32)
    return HMAT @ S.T


def full_stats(v, n=N):
    m = ddt_matrix(v, n)
    sub = m[1:]
    fl = int(np.argmax(sub))
    a, b = divmod(fl, n)
    rowmax = sub.max(axis=1)
    L = lat_matrix(v, n)
    A = np.abs(L.astype(np.int64))
    A[0, 0] = 0
    fl2 = int(np.argmax(A))
    u, w = divmod(fl2, n)
    mx = int(A.ravel()[fl2])
    return dict(maxddt=int(sub.ravel()[fl]), ddt_a=a + 1, ddt_b=b,
                rowmax_min=int(rowmax.min()), rowmax_max=int(rowmax.max()),
                n_ge8=int((sub >= 8).sum()), n_ge16=int((sub >= 16).sum()),
                maxlat=mx, lat_u=u, lat_v=w, nl_min=128 - mx // 2)


def mobius(t):
    a = t.reshape([2] * 8).astype(np.uint8).copy()
    for i in range(8):
        s0 = [slice(None)] * 8
        s1 = [slice(None)] * 8
        s0[i] = 0
        s1[i] = 1
        a[tuple(s1)] ^= a[tuple(s0)]
    return a.ravel()


def degree_stats(v):
    q = PAR[np.bitwise_and(X[:, None], v[None, :])].astype(np.uint8)
    best, best_b = 0, 0
    for b in range(1, 256):
        anf = mobius(q[b])
        d = int(POPC[anf.astype(bool)].max()) if anf.any() else 0
        if d > best:
            best, best_b = d, b
    outbit = []
    for i in range(8):
        anf = mobius(((v >> i) & 1).astype(np.uint8))
        outbit.append(int(POPC[anf.astype(bool)].max()) if anf.any() else 0)
    return best, best_b, outbit


def poly_str(coeffs, n=N):
    terms = []
    for i, c in enumerate(coeffs):
        c = int(c) % n
        if c == 0:
            continue
        if i == 0:
            terms.append(f"{c}")
        elif i == 1:
            terms.append(f"{c}x")
        else:
            terms.append(f"{c}x^{i}")
    return " + ".join(terms) if terms else "0"


TOP = []  # лучшие биекции: dict(name, group, maxddt, maxlat, ...)


def add_top(name, group, st):
    TOP.append(dict(name=name, group=group, **st))


def criterion_ok(coeffs):
    a1 = coeffs[1] if len(coeffs) > 1 else 0
    s_odd3 = sum(coeffs[i] for i in range(3, len(coeffs), 2))
    s_all = sum(coeffs[i] for i in range(1, len(coeffs)))
    return (a1 % 2 == 1) and (s_odd3 % 2 == 0) and (s_all % 2 == 1)


log("=" * 78)
log("W13: перестановочные полиномы/функции над Z/256 (mod 2^8)")
log(f"python {sys.version.split()[0]}, numpy {np.__version__}, seed=20260913")
log("=" * 78)

# ---------------------------------------------------------------- 0. sanity
log("\n=== 0. Sanity-проверки реализации ===")
v_id = vals(lambda x: x)
st_id = full_stats(v_id)
log(f"identity: maxDDT={st_id['maxddt']} (a,b=({st_id['ddt_a']},{st_id['ddt_b']})), "
    f"maxLAT={st_id['maxlat']} (u,v=({st_id['lat_u']},{st_id['lat_v']}))  [ожидается 256]")
v_sh = vals(lambda x: x + 1)
st_sh = full_stats(v_sh)
log(f"x+1:      maxDDT={st_sh['maxddt']}, maxLAT={st_sh['maxlat']}  [ожидается 256]")
l1 = lat_matrix(v_id)
log(f"HMAT@HMAT.T = 256*I: {bool(np.array_equal(HMAT @ HMAT.T, 256 * np.eye(N, dtype=np.int32)))}")
log(f"identity LAT == 256*I: {bool(np.array_equal(l1 - np.diag(np.diag(l1)), np.zeros_like(l1)))}")
vr = rng.permutation(N).astype(np.int64)
m_fast = ddt_max_fast(vr)
m_mat = ddt_matrix(vr)
log(f"DDT fast vs matrix (random perm): fast={m_fast[:2]}, matrix={int(m_mat[1:].max())}, "
    f"row sums (a>=1) OK: {bool(np.all(m_mat[1:].sum(axis=1) == N))}")

# ---------------------------------------------------------------- 1. семейства
FAM = []  # (group, name, v, note)


def add_fn(group, name, fn, note=""):
    FAM.append((group, name, vals(fn), note))


def add_c(group, name, coeffs, note=""):
    FAM.append((group, name, poly_vals(coeffs), note))


# A. аффинные x -> a*x+b, a нечётно
for a in (1, 3, 5, 7, 15, 17, 85, 127, 129, 171, 255):
    add_fn("A affine", f"x -> {a}x", lambda x, a=a: a * x)
for a, b in ((3, 1), (5, 128), (127, 1), (255, 1), (17, 128)):
    add_fn("A affine", f"x -> {a}x + {b}", lambda x, a=a, b=b: a * x + b)
for a in (2, 4, 6, 10, 128, 254):
    add_fn("A affine", f"x -> {a}x (a даже)", lambda x, a=a: a * x)

# B. степени x^k
for k in list(range(1, 17)) + [31, 33, 63, 127, 129, 255]:
    add_fn("B power", f"x -> x^{k}", lambda x, k=k: pow(x, k, N))

# C. суммы/биномы/триномы
add_fn("C sums", "x -> x^3 + x", lambda x: pow(x, 3, N) + x)
add_fn("C sums", "x -> x^5 + x", lambda x: pow(x, 5, N) + x)
add_fn("C sums", "x -> x^7 + x", lambda x: pow(x, 7, N) + x)
add_fn("C sums", "x -> x^3 + x^2 + 1", lambda x: pow(x, 3, N) + x * x + 1)
add_fn("C sums", "x -> x^3 + x^2 + x + 1", lambda x: pow(x, 3, N) + x * x + x + 1)
add_fn("C sums", "x -> x^5 + x^4 + x + 1", lambda x: pow(x, 5, N) + pow(x, 4, N) + x + 1)
for c in (0, 1, 3, 7, 128, 255):
    add_fn("C sums", f"x -> x^3 + {c}", lambda x, c=c: pow(x, 3, N) + c)
for k in (1, 2, 3, 4):
    e = (1 << k) + 1
    add_fn("C sums", f"x -> x^{e} (=2^{k}+1)", lambda x, e=e: pow(x, e, N))
add_fn("C sums", "x -> x^2 + x", lambda x: x * x + x)
add_fn("C sums", "x -> x^2 + 2x", lambda x: x * x + 2 * x)
add_fn("C sums", "x -> x^3 + 2x", lambda x: pow(x, 3, N) + 2 * x)
add_fn("C sums", "x -> x + x^2 + x^3", lambda x: x + x * x + pow(x, 3, N))
add_fn("C sums", "x -> x + x^3 + x^5", lambda x: x + pow(x, 3, N) + pow(x, 5, N))
add_fn("C sums", "x -> x + x^5 + x^9", lambda x: x + pow(x, 5, N) + pow(x, 9, N))
add_fn("C sums", "x -> x + 3x^3 + 3x^5", lambda x: x + 3 * pow(x, 3, N) + 3 * pow(x, 5, N))
add_fn("C sums", "x -> x + 127x^3 + 127x^5", lambda x: x + 127 * pow(x, 3, N) + 127 * pow(x, 5, N))
add_fn("C sums", "x -> x + 255x^3 + 255x^5", lambda x: x + 255 * pow(x, 3, N) + 255 * pow(x, 5, N))
add_fn("C sums", "x -> x + x^3 + x^5 + x^7 + x^9",
       lambda x: x + pow(x, 3, N) + pow(x, 5, N) + pow(x, 7, N) + pow(x, 9, N))
add_fn("C sums", "x -> x + x^3 + x^5 + x^11 + x^13",
       lambda x: x + pow(x, 3, N) + pow(x, 5, N) + pow(x, 11, N) + pow(x, 13, N))
add_fn("C sums", "x -> x + x^2 + x^3 + x^4", lambda x: x + x * x + pow(x, 3, N) + pow(x, 4, N))
add_fn("C sums", "x -> x + x^3 + x^4 + x^5", lambda x: x + pow(x, 3, N) + pow(x, 4, N) + pow(x, 5, N))

# D. сдвиговые: x + (x << s) == (1+2^s) x
add_fn("D shift", "x + (x<<1)", lambda x: x + ((x << 1) & 0xFF))
add_fn("D shift", "x + (x<<2)", lambda x: x + ((x << 2) & 0xFF))
add_fn("D shift", "x + (x<<3)", lambda x: x + ((x << 3) & 0xFF))
add_fn("D shift", "x + (x<<1) + (x<<2)", lambda x: x + ((x << 1) & 0xFF) + ((x << 2) & 0xFF))
add_fn("D shift", "x + (x<<1) + (x<<4)", lambda x: x + ((x << 1) & 0xFF) + ((x << 4) & 0xFF))
add_fn("D shift", "x + (x<<1) + (x<<2) + (x<<3)",
       lambda x: x + ((x << 1) & 0xFF) + ((x << 2) & 0xFF) + ((x << 3) & 0xFF))
add_fn("D shift", "(x<<1) + (x<<3)", lambda x: ((x << 1) & 0xFF) + ((x << 3) & 0xFF))

# E. класс Райвеста x + 2h(x)
for k in range(1, 8):
    c = 1 << k
    add_c("E x+2h", f"x + {c}x^2", [0, 1, c])
    add_c("E x+2h", f"x + {c}x^3", [0, 1, 0, c])
add_c("E x+2h", "x + 2x^2 + 4x^3", [0, 1, 2, 4])
add_c("E x+2h", "x + 2x^2 + 2x^3", [0, 1, 2, 2])
add_c("E x+2h", "x + 2x^2 + 2x^4", [0, 1, 2, 0, 2])
add_c("E x+2h", "x + 2x^2 + 2x^6", [0, 1, 2, 0, 0, 0, 2])
add_c("E x+2h", "x + 2x^2 + 2x^4 + 2x^6", [0, 1, 2, 0, 2, 0, 2])
add_c("E x+2h", "x + 6x^2", [0, 1, 6])
add_c("E x+2h", "x + 2x^2 + 2x^3 + 2x^4 + 2x^5", [0, 1, 2, 2, 2, 2])

log("\n=== 1. Семейства: биективность и метрики (Z/256) ===")
log(f"{'group':10s} {'name':36s} {'perm':4s} {'dist':4s} {'maxDDT':>6s} {'(a,b)':>10s} "
    f"{'maxLAT':>6s} {'(u,v)':>10s} {'NLmin':>5s}")
n_perm_fam = 0
for group, name, v, note in FAM:
    d = distinct(v)
    if d == N:
        n_perm_fam += 1
        st = full_stats(v)
        add_top(name, group, st)
        log(f"{group:10s} {name:36s} {'yes':4s} {d:4d} {st['maxddt']:6d} "
            f"({st['ddt_a']:3d},{st['ddt_b']:3d}) {st['maxlat']:6d} "
            f"({st['lat_u']:3d},{st['lat_v']:3d}) {st['nl_min']:5d}")
    else:
        log(f"{group:10s} {name:36s} {'no':4s} {d:4d} {'-':>6s} {'-':>10s} {'-':>6s} {'-':>10s} {'-':>5s}")
log(f"[перестановок среди семейств: {n_perm_fam} из {len(FAM)} функций]")

# ---------------------------------------------------------------- 2. свип по аффинным
log("\n=== 2. Аффинные x -> a*x + b: полный свип ===")
dd_odd, ll_odd = [], []
for a in range(1, 256, 2):
    v = (a * X) % 256
    m = ddt_max_fast(v)[0]
    L = lat_matrix(v)
    A = np.abs(L.astype(np.int64))
    A[0, 0] = 0
    dd_odd.append(m)
    ll_odd.append(int(A.max()))
dd_even_bad = 0
for a in range(2, 256, 2):
    if distinct((a * X) % 256) < 256:
        dd_even_bad += 1
ll_odd = np.array(ll_odd)
log(f"a нечётное (128 шт.): maxDDT={{ min={min(dd_odd)}, max={max(dd_odd)} }}  "
    f"(теоретически 256 для всех: спайк DDT[a0][a*a0]=256)")
log(f"a нечётное: maxLAT = {{ min={int(ll_odd.min())}, median={int(np.median(ll_odd))}, "
    f"max={int(ll_odd.max())} }}; доля maxLAT=256: {int((ll_odd == 256).sum())}/128")
log(f"a чётное: не-перестановок {dd_even_bad}/127 (все чётные a не биективны)")
i_best = int(np.argmin(ll_odd))
log(f"наименьший maxLAT среди a нечётных: a={2*i_best+1}, maxLAT={int(ll_odd.min())}")

# ---------------------------------------------------------------- 3. степени x^k
log("\n=== 3. x -> x^k: биективность ===")
log(f"{'k':>4s} {'perm':>5s} {'dist':>5s}   заметка")
for k in list(range(1, 13)) + [15, 17, 31, 33, 255]:
    v = np.array([pow(x, k, N) for x in range(N)], dtype=np.int64)
    d = distinct(v)
    note = "identity" if k == 1 else ("OK" if d == N else "не инъекция: f(0)=f(2^7)=0 и др.")
    log(f"{k:4d} {('yes' if d == N else 'no'):>5s} {d:5d}   {note}")

# ---------------------------------------------------------------- 4. случайные перестановки
log("\n=== 4. Случайные перестановки Z/256 (baseline, 5 шт.) ===")
rand_stats = []
log(f"{'#':>2s} {'maxDDT':>6s} {'cntA':>5s} {'maxLAT':>6s} {'NLmin':>5s}")
for i in range(5):
    v = rng.permutation(N).astype(np.int64)
    st = full_stats(v)
    rand_stats.append(st)
    log(f"{i+1:2d} {st['maxddt']:6d} {st['n_ge8']:5d} {st['maxlat']:6d} {st['nl_min']:5d}")
log(f"средние: maxDDT={np.mean([s['maxddt'] for s in rand_stats]):.1f}, "
    f"maxLAT={np.mean([s['maxlat'] for s in rand_stats]):.1f}")
log("теория для случайной перестановки: maxDDT ~ 8 (пары (a,b): 255^2=65025, "
    "Пуассон(1): E[#>=8]~0.59, E[#>=7]~4.7);")
log("maxLAT ~ 16*sqrt(2 ln 65535) ~ 75 (полунормаль, sigma=sqrt(256)=16).")

# ---------------------------------------------------------------- 5a. поиск: случайные x+2h
log("\n=== 5a. Случайные полиномы x + 2h(x), deg h <= 6 (400 шт.) ===")
best_random = []
for i in range(400):
    c = rng.integers(0, 256, size=5)
    coeffs = [0, 1, 2 * int(c[0]), 2 * int(c[1]), 2 * int(c[2]), 2 * int(c[3]), 2 * int(c[4])]
    v = poly_vals(coeffs)
    if distinct(v) != N:
        log(f"  !! НЕ перестановка (нарушение критерия): {poly_str(coeffs)}")
        continue
    st = full_stats(v)
    name = "x+2h: " + poly_str(coeffs)
    add_top(name, "5a rand x+2h", st)
    best_random.append((st["maxddt"], st["maxlat"], name))
    if (i + 1) % 100 == 0:
        log(f"  ... {i+1}/400, текущий min maxDDT={min(b[0] for b in best_random)}")
best_random.sort()
log("  топ-10 по (maxDDT, maxLAT):")
for m, l, nm in best_random[:10]:
    log(f"    maxDDT={m:3d} maxLAT={l:3d}  {nm}")

# ---------------------------------------------------------------- 5b. поиск: сетки малой степени
log("\n=== 5b. Сетки x + 2x^2 + 2c*x^3 (c=0..127) и x + 2c*x^2 (c=0..127) ===")


def scan_coeffs(gen, label):
    best = None
    allres = []
    for nm, coeffs in gen:
        v = poly_vals(coeffs)
        assert distinct(v) == N, nm
        m = ddt_max_fast(v)[0]
        allres.append((m, nm, coeffs))
        if best is None or m < best[0]:
            best = (m, nm, coeffs)
    allres.sort()
    log(f"  {label}: min maxDDT={best[0]} у {best[1]}")
    log(f"    топ-5: " + "; ".join(f"{m} [{nm}]" for m, nm, _ in allres[:5]))
    return allres


scan_coeffs(((f"x + 2x^2 + {2*c}x^3", [0, 1, 2, 2 * c]) for c in range(128)),
            "family A: x+2x^2+2c x^3")
scan_coeffs(((f"x + {2*c}x^2", [0, 1, 2 * c]) for c in range(128)),
            "family B: x+2c x^2")
scan_coeffs(((f"x + {2*c}x^2 + {2*d}x^3", [0, 1, 2 * c, 2 * d])
             for c in range(16) for d in range(16)),
            "family C: x+2c x^2+2d x^3 (c,d<16)")

# ---------------------------------------------------------------- 5c. случайные PP общего вида
log("\n=== 5c. Случайные PP общего вида (критерий (A,B,C)), deg <= 5, 300 шт. ===")
best_general = []
tries = 0
cnt = 0
while cnt < 300 and tries < 4000:
    tries += 1
    coeffs = [int(rng.integers(0, 256)) for _ in range(6)]
    coeffs[1] |= 1  # ensure odd linear term
    if not criterion_ok(coeffs):
        continue
    v = poly_vals(coeffs)
    if distinct(v) != N:
        log(f"  !! критерий сказал perm, а функция не биективна: {poly_str(coeffs)}")
        continue
    cnt += 1
    st = full_stats(v)
    nm = "PP: " + poly_str(coeffs)
    add_top(nm, "5c rand general", st)
    best_general.append((st["maxddt"], st["maxlat"], nm))
best_general.sort()
log(f"  сгенерировано {cnt} (из {tries} попыток), все биективны: да")
log("  топ-10 по (maxDDT, maxLAT):")
for m, l, nm in best_general[:10]:
    log(f"    maxDDT={m:3d} maxLAT={l:3d}  {nm}")

# ---------------------------------------------------------------- 5d. локальный поиск в x+2h
log("\n=== 5d. Локальный поиск (спуск) в классе x+2h(x), deg h <= 6 ===")


def build_poly2h(c):
    xs = np.arange(N, dtype=np.int64)
    h = np.zeros(N, dtype=np.int64)
    for i, ci in enumerate(c, start=2):
        h += (int(ci) % 128) * (xs ** i)
    return (xs + 2 * (h % 128)) % 256


def local_search_poly2h(iters=1200, restarts=3, seed=7):
    r = np.random.default_rng(seed)
    best = None
    for rs in range(restarts):
        c = r.integers(0, 128, size=5)
        v = build_poly2h(c)
        cur = ddt_max_fast(v)[0]
        for _ in range(iters):
            c2 = c.copy()
            i = int(r.integers(0, 5))
            c2[i] = int(r.integers(0, 128))
            v2 = build_poly2h(c2)
            m2 = ddt_max_fast(v2)[0]
            if m2 <= cur:
                c, v, cur = c2, v2, m2
        log(f"  restart {rs+1}: лучший maxDDT={cur}")
        if best is None or cur < best[0]:
            best = (cur, c.copy(), v)
    return best


bcur, bc, bv = local_search_poly2h()
st = full_stats(bv)
coeffs_b = [0, 1] + [2 * int(x) for x in bc]
log(f"  ИТОГ локального поиска: maxDDT={st['maxddt']}, maxLAT={st['maxlat']}, NLmin={st['nl_min']}")
log(f"  полином: {poly_str(coeffs_b)}")
add_top("localsearch: " + poly_str(coeffs_b), "5d local x+2h", st)

# ---------------------------------------------------------------- 5e. hill-climb по всем перестановкам
log("\n=== 5e. Hill-climb по всем перестановкам Z/256 (не только полиномы), 2500 свопов ===")


def hill_climb_perm(n=N, iters=2500, seed=11):
    r = np.random.default_rng(seed)
    v = r.permutation(n).astype(np.int64)
    cur = ddt_max_fast(v)[0]
    best = (cur, v.copy())
    for _ in range(iters):
        i, j = (int(x) for x in r.integers(0, n, 2))
        if i == j:
            continue
        v2 = v.copy()
        v2[i], v2[j] = v2[j], v2[i]
        m2 = ddt_max_fast(v2)[0]
        if m2 <= cur:
            v, cur = v2, m2
            if cur < best[0]:
                best = (cur, v.copy())
    return best


hc_val, hc_v = hill_climb_perm()
hc_st = full_stats(hc_v)
log(f"  лучший maxDDT={hc_st['maxddt']}, maxLAT={hc_st['maxlat']} "
    f"(перестановка, не полином)")

# ---------------------------------------------------------------- 6. критерий
log("\n=== 6. Критерий (A,B,C): f(x)=sum a_i x^i --- перестановка Z/2^n (n>=2) ===")
log("  (A) a1 нечётно; (B) sum_{i>=3, i нечёт} a_i чётна; (C) sum_{i>=1} a_i нечётна")
log("  <- подъём по 2^k: условия k=0 (C) и f'(x) нечётна при x=0,1 (A,B)")


def criterion_exhaustive(n, deg):
    q = 1 << n
    coeffs = np.array(list(itertools.product(range(q), repeat=deg + 1)), dtype=np.int64)
    powm = np.stack([np.array([pow(int(x), i, q) for x in range(q)], dtype=np.int64)
                     for i in range(deg + 1)])
    V = (coeffs @ powm) % q
    Vs = np.sort(V, axis=1)
    perm = np.all(np.diff(Vs, axis=1) != 0, axis=1)
    a1 = coeffs[:, 1] % 2
    s_odd3 = coeffs[:, 3::2].sum(axis=1) % 2
    s_all = coeffs[:, 1:].sum(axis=1) % 2
    crit = (a1 == 1) & (s_odd3 == 0) & (s_all == 1)
    mism = int((perm != crit).sum())
    return len(coeffs), int(perm.sum()), int(crit.sum()), mism


for n, deg in ((2, 4), (3, 4), (4, 3)):
    tot, p1, p2, mism = criterion_exhaustive(n, deg)
    log(f"  Z/2^{n}, deg<={deg}: полиномов={tot}, перестановок={p1}, "
        f"критерий говорит perm: {p2}, расхождений={mism}")
mism8 = 0
for _ in range(500):
    coeffs = [int(rng.integers(0, 256)) for _ in range(6)]
    v = poly_vals(coeffs)
    p = distinct(v) == N
    c = criterion_ok(coeffs)
    if p != c:
        mism8 += 1
log(f"  Z/2^8, 500 случайных deg<=5: расхождений={mism8}")
log("  Следствие: x+2h(x) (h любой) --- всегда PP; x^k (k>=2), x^3+c, x^(2^k+1), "
    "x^3+x --- никогда; x+x^3+x^5 --- PP.")

# ---------------------------------------------------------------- 7. топ и степени
log("\n=== 7. Топ-20 по (maxDDT, maxLAT) среди всех оценённых биекций ===")
TOP.sort(key=lambda r: (r["maxddt"], r["maxlat"]))
log(f"{'#':>2s} {'maxDDT':>6s} {'maxLAT':>6s} {'NLmin':>5s}  {'name'}")
seen = set()
shown = 0
for r in TOP:
    key = (r["name"], r["maxddt"], r["maxlat"])
    if key in seen:
        continue
    seen.add(key)
    shown += 1
    log(f"{shown:2d} {r['maxddt']:6d} {r['maxlat']:6d} {r['nl_min']:5d}  [{r['group']}] {r['name']}")
    if shown >= 20:
        break

log("\n=== 8. Алгебраическая степень (ANF) для выбранных биекций ===")
sel = ["x -> 1x", "x + 2x^2", "x + 2x^3", "x + 4x^2", "x + x^3 + x^5",
       "x + 2x^2 + 4x^3", "x + 6x^2"]
sel += [r["name"] for r in TOP[:3]]
done = set()
for group, name, v, note in FAM:
    if name in sel and name not in done:
        done.add(name)
        deg, bmask, outbit = degree_stats(v)
        log(f"  {name:36s}: max deg(b.f)={deg} (b={bmask}), deg по битам выхода={outbit}")
for r in TOP[:3]:
    if r["name"] in done:
        continue
    done.add(r["name"])
    key = (r["name"])
    match = [e for e in FAM if e[1] == r["name"]]
    if match:
        deg, bmask, outbit = degree_stats(match[0][2])
        log(f"  {r['name']:36s}: max deg(b.f)={deg} (b={bmask}), deg по битам выхода={outbit}")

# ---------------------------------------------------------------- 9. исчерпывающий минимум q=4..9
log("\n=== 9. Исчерпывающий минимум maxDDT по ВСЕМ перестановкам Z/q (q=4..9) ===")


def exact_min_maxddt(q, chunk=20000):
    ar = np.arange(q)
    hist = {}
    best = q + 1
    example = None
    it = itertools.permutations(range(q))
    while True:
        block = list(itertools.islice(it, chunk))
        if not block:
            break
        P = np.array(block, dtype=np.int64)
        mx = np.zeros(len(block), dtype=np.int64)
        for a in range(1, q):
            d = (P[:, (ar + a) % q] - P) % q
            off = np.repeat(np.arange(len(block)) * q, q)
            idx = off + d.ravel()
            cnt = np.bincount(idx, minlength=len(block) * q).reshape(len(block), q)
            mx = np.maximum(mx, cnt.max(axis=1))
        for val in np.unique(mx):
            hist[int(val)] = hist.get(int(val), 0) + int((mx == val).sum())
        m = int(mx.min())
        if m < best:
            best = m
            example = [int(t) for t in P[mx == m][0]]
    return best, hist, example


for q in (4, 5, 6, 7, 8, 9):
    b, h, ex = exact_min_maxddt(q)
    log(f"  Z/{q}: min maxDDT = {b}; число перестановок с минимумом = {h.get(b, 0)}; "
        f"пример f=[{','.join(map(str, ex[:min(q, 16)]))}]")
    log(f"       гистограмма maxDDT: {dict(sorted(h.items()))}")

# ---------------------------------------------------------------- 10. min в классе x+2h для малых q
log("\n=== 10. Минимум maxDDT в классе x+2h (deg<=4, всё mod q) для q=8,16,32 ===")


def min_poly2h_small(q):
    cmod = q // 2
    best = None
    arg = None
    for c2 in range(cmod):
        for c3 in range(cmod):
            for c4 in range(cmod):
                xs = np.arange(q, dtype=np.int64)
                h = (c2 * xs ** 2 + c3 * xs ** 3 + c4 * xs ** 4) % cmod
                v = (xs + 2 * h) % q
                m = ddt_max_fast(v, q)[0]
                if best is None or m < best:
                    best = m
                    arg = (c2, c3, c4)
    return best, arg


for q in (8, 16, 32):
    b, arg = min_poly2h_small(q)
    log(f"  Z/{q}: min maxDDT (x+2h, deg<=4) = {b}; argmin (c2,c3,c4)={arg}")

# ---------------------------------------------------------------- 11. структурные метрики
log("\n=== 11. Структурные метрики: где именно теряется нелинейность ===")


def struct_stats(v, n=N):
    m = ddt_matrix(v, n)
    sub = m[1:]
    full = int(sub.max())
    spikes = int((sub == n).sum())
    uv = np.unique(sub)
    second = int(uv[-2]) if len(uv) > 1 else 0
    restr = int(np.delete(sub, n // 2 - 1, axis=0).max())
    A = np.abs(lat_matrix(v, n).astype(np.int64))
    A[0, 0] = 0
    fullL = int(A.max())
    linv = int((A.max(axis=0) == n).sum())
    B = A.copy()
    B[:, 0] = 0
    B[:, 1] = 0
    restrL = int(B.max())
    return dict(full_ddt=full, spikes=spikes, second_ddt=second, restr_ddt=restr,
                full_lat=fullL, lin_components=linv, restr_lat=restrL)


log(f"{'name':36s} {'DDT':>4s} {'#spike':>6s} {'2ndDDT':>6s} {'max_a!=128':>10s} "
    f"{'LAT':>4s} {'#lin':>5s} {'LAT(v>=2)':>9s}")
rep = [("identity x", vals(lambda x: x)),
       ("x -> 3x", vals(lambda x: 3 * x)),
       ("x + 2x^2", poly_vals([0, 1, 2])),
       ("x + 2x^3", poly_vals([0, 1, 0, 2])),
       ("x + 4x^2", poly_vals([0, 1, 4])),
       ("x + 2x^2 + 2x^3", poly_vals([0, 1, 2, 2])),
       ("x + 2x^2 + 2x^4 + 2x^6", poly_vals([0, 1, 2, 0, 2, 0, 2])),
       ("x + x^3 + x^5", poly_vals([0, 1, 0, 1, 0, 1])),
       ("x + x^5 + x^9", poly_vals([0, 1, 0, 0, 0, 1, 0, 0, 0, 1])),
       ("localsearch x+2h", poly_vals([0, 1, 36, 188, 130, 8])),
       ("hill-climb perm (не полином)", hc_v),
       ("random perm (пример)", rng.permutation(N).astype(np.int64))]
for nm, v in rep:
    st = struct_stats(v)
    log(f"{nm:36s} {st['full_ddt']:4d} {st['spikes']:6d} {st['second_ddt']:6d} "
        f"{st['restr_ddt']:10d} {st['full_lat']:4d} {st['lin_components']:5d} {st['restr_lat']:9d}")

log("\n  Распределение структурных метрик по 300 случайным PP (deg<=5):")
structs = []
cnt = 0
while cnt < 300:
    coeffs = [int(rng.integers(0, 256)) for _ in range(6)]
    coeffs[1] |= 1
    if not criterion_ok(coeffs):
        continue
    v = poly_vals(coeffs)
    if distinct(v) != N:
        continue
    cnt += 1
    structs.append((struct_stats(v), coeffs))
for key in ("spikes", "second_ddt", "restr_ddt", "lin_components", "restr_lat"):
    arr = [s[0][key] for s in structs]
    log(f"    {key:14s}: min={min(arr):4d} median={int(np.median(arr)):4d} max={max(arr):4d}")
structs.sort(key=lambda t: (t[0]["spikes"], t[0]["restr_lat"], t[0]["second_ddt"]))
log("  Топ-8 'наименее вырожденных' PP (#spikes, затем LAT(v>=2), затем 2ndDDT):")
for st, c in structs[:8]:
    log(f"    #spikes={st['spikes']:3d} 2ndDDT={st['second_ddt']:3d} max_a!=128={st['restr_ddt']:3d} "
        f"LAT(v>=2)={st['restr_lat']:3d} #lin={st['lin_components']:2d}  {poly_str(c)}")

# ---------------------------------------------------------------- 12. Z/4, Z/8: структура
log("\n=== 12. Z/4 и Z/8: полиномиальные PP vs все перестановки ===")


def enum_poly_maps(q):
    ncoef = q  # степень <= q-1 достаточно (x^{k+q} == x^{k+q/2} mod q)
    powm = np.stack([np.array([pow(int(x), i, q) for x in range(q)], dtype=np.int64)
                     for i in range(ncoef)])
    base = q ** np.arange(q, dtype=np.int64)
    M = q ** ncoef
    chunk = 1 << 18
    uniq = np.zeros(0, dtype=np.int64)
    for start in range(0, M, chunk):
        size = min(chunk, M - start)
        idx = np.arange(start, start + size, dtype=np.int64)
        coeffs = np.empty((size, ncoef), dtype=np.int64)
        t = idx.copy()
        for i in range(ncoef):
            coeffs[:, i] = t % q
            t //= q
        V = (coeffs @ powm) % q
        code = V @ base
        uniq = np.unique(np.concatenate([uniq, np.unique(code)]))
    return uniq


def decode_codes(codes, q):
    base = q ** np.arange(q, dtype=np.int64)
    return (codes[:, None] // base[None, :]) % q


def enum_compatible(q):
    vals = [0] * q
    out = []

    def rec(x):
        if x == q:
            out.append(tuple(vals))
            return
        for r in range(q):
            ok = True
            for k in range(1, q.bit_length()):
                m = 1 << k
                for y in range(x):
                    if (y - x) % m == 0 and (r - vals[y]) % m != 0:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                vals[x] = r
                rec(x + 1)

    rec(0)
    return np.array(out, dtype=np.int64)


def compat_flags(P, q):
    ok = np.ones(len(P), dtype=bool)
    for k in range(1, q.bit_length()):
        m = 1 << k
        ok &= np.all(((P[:, m:] - P[:, :-m]) % m) == 0, axis=1)
    return ok


for q in (4, 8):
    codes = enum_poly_maps(q)
    maps = decode_codes(codes, q)
    S = np.sort(maps, axis=1)
    isp = np.all(np.diff(S, axis=1) != 0, axis=1)
    pp_maps = maps[isp]
    mm = [ddt_max_fast(row, q)[0] for row in pp_maps]
    log(f"  Z/{q}: полиномиальных функций = {len(codes)}; из них перестановок = {len(pp_maps)}; "
        f"maxDDT(P)=q у {sum(1 for x in mm if x == q)}/{len(mm)}")
    comp = enum_compatible(q)
    comp_codes = comp @ (q ** np.arange(q, dtype=np.int64))
    poly_set = set(codes.tolist())
    n_in = sum(1 for c in comp_codes.tolist() if c in poly_set)
    Sc = np.sort(comp, axis=1)
    ispc = np.all(np.diff(Sc, axis=1) != 0, axis=1)
    mmc = [ddt_max_fast(row, q)[0] for row in comp[ispc]]
    log(f"        совместимых функций = {len(comp)} (из них перестановок {int(ispc.sum())}); "
        f"совместимых, лежащих в полиномиальных = {n_in}")
    log(f"        maxDDT совместимых перестановок = q у {sum(1 for x in mmc if x == q)}/"
        f"{len(mmc)}")
    allp = np.array(list(itertools.permutations(range(q))), dtype=np.int64)
    ar = np.arange(q)
    mx = np.zeros(len(allp), dtype=np.int64)
    for a in range(1, q):
        d = (allp[:, (ar + a) % q] - allp) % q
        off = np.repeat(np.arange(len(allp)) * q, q)
        cnt = np.bincount(off + d.ravel(), minlength=len(allp) * q).reshape(len(allp), q)
        mx = np.maximum(mx, cnt.max(axis=1))
    cf = compat_flags(allp, q)
    log(f"        всех перестановок = {len(allp)}; maxDDT=q у {int((mx == q).sum())}; "
        f"совместимых = {int(cf.sum())}; "
        f"maxDDT=q ровно у совместимых: {bool(np.array_equal(mx == q, cf))}")

# ---------------------------------------------------------------- 13. усиленный поиск
log("\n=== 13. Поиск перестановок Z/256 с малым maxDDT (plateau-aware hill-climb) ===")


def ddt_fast2(v, n=N):
    ar = np.arange(n)
    best, cnt = 0, 0
    for a in range(1, n):
        d = (v[(ar + a) % n] - v) % n
        c = np.bincount(d, minlength=n)
        m = int(c.max())
        if m > best:
            best, cnt = m, int((c == m).sum())
        elif m == best:
            cnt += int((c == m).sum())
    return best, cnt


def climb2(n=N, iters=4000, seed=11):
    r = np.random.default_rng(seed)
    v = r.permutation(n).astype(np.int64)
    cur = ddt_fast2(v)
    best = (cur, v.copy())
    for _ in range(iters):
        i, j = (int(x) for x in r.integers(0, n, 2))
        if i == j:
            continue
        v2 = v.copy()
        v2[i], v2[j] = v2[j], v2[i]
        m2 = ddt_fast2(v2)
        if m2 <= cur:
            v, cur = v2, m2
            if cur < best[0]:
                best = (cur, v.copy())
    return best


for sd in (11, 23):
    bc, bv2 = climb2(seed=sd)
    st = full_stats(bv2)
    log(f"  seed={sd}: best maxDDT={bc[0]} (пар на maxDDT: {bc[1]}), maxLAT={st['maxlat']}, "
        f"NLmin={st['nl_min']}")
    log(f"    f(0..15)={list(bv2[:16])}")

log(f"\nГотово за {time.time() - t0:.1f} c.")
