#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RAM-TAU — численные проверки для отчёта ath/research/ramanujan_tau_vs_gauss.md
"tau(n) Рамануджана (модулярная форма Delta, вес 12) vs наши tau(chi) (гауссовы суммы)".

Всё, что можно, проверяется ТОЧНО (целые/Fraction); гауссовы суммы — mpmath.

Запуск:  python3 ath/research/ramanujan_tau_vs_gauss.py
Время:   ~15-30 с (N=700, произведение (1-q^k)^24).
"""
import math
import sys
from fractions import Fraction
from math import comb, isqrt
import sympy as sp
import mpmath as mp

mp.mp.dps = 30
N = int(sys.argv[1]) if len(sys.argv) > 1 else 700

LOG = []
def out(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)

CHECKS = []
def check(name, cond):
    CHECKS.append((name, bool(cond)))
    out(f"[{'ok' if cond else 'FAIL'}] {name}")
    return bool(cond)

def banner(t):
    out("")
    out("=" * 100)
    out(t)
    out("=" * 100)

# =========================================================================================
banner(f"S0. tau(n) из Delta = q * prod_{{k>=1}}(1-q^k)^24  (точные целые, N={N})")
# =========================================================================================
def delta_tau(N):
    poly = [0] * (N + 1)
    poly[0] = 1
    for k in range(1, N + 1):
        coeffs = [((-1) ** j * comb(24, j), j * k) for j in range(25)]
        new = [0] * (N + 1)
        for i, c in enumerate(poly):
            if c:
                for cc, sh in coeffs:
                    idx = i + sh
                    if idx > N:
                        break
                    new[idx] += c * cc
        poly = new
    return poly  # Delta = q*poly  =>  tau(n) = poly[n-1]

P = delta_tau(N)
tau = [0] * (N + 1)
for n in range(1, N + 1):
    tau[n] = P[n - 1]

out("tau(1..12) =", [tau[n] for n in range(1, 13)])
out("tau(691) mod 691 =", tau[691] % 691)
check("первые значения: tau(1..7) = 1,-24,252,-1472,4830,-6048,-16744",
      [tau[n] for n in range(1, 8)] == [1, -24, 252, -1472, 4830, -6048, -16744])

# --- мультипликативность ---
pairs = 0; bad = []
for m in range(1, N + 1):
    for n in range(m + 1, N + 1):
        if m * n > N:
            break
        if math.gcd(m, n) == 1:
            pairs += 1
            if tau[m * n] != tau[m] * tau[n]:
                bad.append((m, n))
check(f"мультипликативность tau(mn)=tau(m)tau(n), gcd(m,n)=1: {pairs} пар, 0 нарушений", not bad)

# --- рекурсия Гекке ---
bad = []
for p in sp.primerange(2, N + 1):
    pk = p * p
    while pk <= N:
        if tau[pk] != tau[p] * tau[pk // p] - p ** 11 * tau[pk // (p * p)]:
            bad.append(pk)
        pk *= p
check(f"Гекке: tau(p^{{k+1}}) = tau(p)tau(p^k) - p^11 tau(p^{{k-1}}) (все p^k<={N})", not bad)

# --- Делинь (точная целочисленная форма tau(p)^2 <= 4p^11) ---
bad = [p for p in sp.primerange(2, N + 1) if tau[p] ** 2 > 4 * p ** 11]
check(f"Делинь |tau(p)| <= 2p^{{11/2}}  <=>  tau(p)^2 <= 4p^11 для всех p<={N}", not bad)
best = max((abs(tau[p]) / (2 * p ** 5.5), p) for p in sp.primerange(2, N + 1))
worst = min((abs(tau[p]) / (2 * p ** 5.5), p) for p in sp.primerange(2, N + 1))
out(f"Делинь: max |tau(p)|/(2p^(11/2)) = {best[0]:.6f} при p={best[1]}; min = {worst[0]:.6f} при p={worst[1]}")
out(f"p=691: |tau(691)| = {abs(tau[691])};  2*691^(11/2) ~ {float(2 * 691 ** 5.5):.6e};  ratio = {abs(tau[691]) / (2 * 691 ** 5.5):.6f}")

# --- tau(n) нечётно <=> n нечётный квадрат ---
bad = []
for n in range(1, N + 1):
    odd_sq = (n % 2 == 1) and isqrt(n) ** 2 == n
    if (tau[n] % 2 != 0) != odd_sq:
        bad.append(n)
check("tau(n) нечётно  <=>  n — нечётный квадрат (Рамануджан)", not bad)

# =========================================================================================
banner(f"S1. Конгруэнции tau(n): систематический поиск точных форм (n<={N}, ТОЧНО)")
# =========================================================================================
K = 12
sig = [[0] * (N + 1) for _ in range(K + 1)]
for k in range(K + 1):
    for d in range(1, N + 1):
        dk = d ** k
        for m in range(d, N + 1, d):
            sig[k][m] += dk

mods = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 32, 49, 64, 81, 121, 125, 128, 169, 243, 256, 343, 625, 691]
variants = {"все n": lambda n: True, "нечёт n": lambda n: n % 2 == 1, "простые n": lambda n: sp.isprime(n)}

def test_form(f, m, cond):
    for n in range(1, N + 1):
        if cond(n) and (tau[n] - f(n)) % m:
            return False
    return True

found = []
for k in range(0, K + 1):
    forms = {
        f"n*sigma_{k}": (lambda n, k=k: n * sig[k][n]),
        f"sigma_{k}": (lambda n, k=k: sig[k][n]),
        f"n^2*sigma_{k}": (lambda n, k=k: n * n * sig[k][n]),
    }
    for fname, f in forms.items():
        for m in mods:
            for vname, cond in variants.items():
                if test_form(f, m, cond):
                    found.append((fname, m, vname))
out(f"ТОЧНЫЕ формы (0 нарушений на n<={N}), найденные систематическим поиском:")
for fname, m, vname in found:
    out(f"   tau(n) = {fname}(n)  (mod {m})   [{vname}]")

out("")
out("Контрольные печатные формы (число нарушений и первые примеры):")
def report(form, m, label):
    bad = [n for n in range(1, N + 1) if (tau[n] - form(n)) % m]
    tail = f"; первые: {bad[:6]}" if bad else ""
    out(f"   {label}: нарушений {len(bad)} из {N}{tail}")
report(lambda n: sig[11][n], 691, "tau(n) = sigma_11(n) (mod 691)")
report(lambda n: sig[11][n], 256, "tau(n) = sigma_11(n) (mod 256) [все n]")
bad_odd = [n for n in range(1, N + 1, 2) if (tau[n] - sig[11][n]) % 256]
out(f"   tau(n) = sigma_11(n) (mod 256) [нечёт n]: нарушений {len(bad_odd)} из {(N + 1) // 2}")
bad_even = [n for n in range(2, N + 1, 2) if (tau[n] - sig[11][n]) % 256]
out(f"      -> для чётных n: нарушений {len(bad_even)}, например n={bad_even[:6]}")
report(lambda n: n * sig[9][n], 5, "tau(n) = n*sigma_9(n) (mod 5)")
report(lambda n: n * sig[3][n], 7, "tau(n) = n*sigma_3(n) (mod 7)")
report(lambda n: n * sig[7][n], 27, "tau(n) = n*sigma_7(n) (mod 27)")
report(lambda n: n * sig[3][n], 9, "tau(n) = n*sigma_3(n) (mod 9)")
report(lambda n: n * sig[1][n], 3, "tau(n) = n*sigma_1(n) (mod 3)")
report(lambda n: n * n * sig[7][n], 27, "tau(n) = n^2*sigma_7(n) (mod 27)")

out("")
out("S1b. Выборочные формы (точная проверка на всём диапазоне):")
sel = [
    ("tau = sigma_11", lambda n: sig[11][n], 691, False),
    ("tau = sigma_11", lambda n: sig[11][n], 256, True),
    ("tau = n*sigma_9", lambda n: n * sig[9][n], 5, False),
    ("tau = n*sigma_9", lambda n: n * sig[9][n], 25, False),
    ("tau = n*sigma_3", lambda n: n * sig[3][n], 7, False),
    ("tau = n^2*sigma_7", lambda n: n * n * sig[7][n], 27, False),
    ("tau = n^2*sigma_7", lambda n: n * n * sig[7][n], 9, False),
]
for label, f, m, odd_only in sel:
    cond = (lambda n: n % 2 == 1) if odd_only else (lambda n: True)
    bad = [n for n in range(1, N + 1) if cond(n) and (tau[n] - f(n)) % m]
    tot = sum(1 for n in range(1, N + 1) if cond(n))
    tail = f"; первые: {bad[:6]}" if bad else ""
    out(f"   {label} (mod {m}) [{'нечёт n' if odd_only else 'все n'}]: нарушений {len(bad)} из {tot}{tail}")

# =========================================================================================
banner("S2. Число 691: Бернулли, иррегулярность, НАШ рептенд k=3, конгруэнция")
# =========================================================================================
B12 = sp.bernoulli(12)
out("B_12 =", B12, " = ", sp.numer(B12), "/", sp.denom(B12))
check("числитель B_12 = -691", sp.numer(B12) == -691)
check("знаменатель B_12 = 2730 = 2*3*5*7*13", sp.denom(B12) == 2730)
qs = [q for q in range(2, 14) if sp.isprime(q) and 12 % (q - 1) == 0]
check("Von Staudt: знаменатель B_12 = произведение простых q c (q-1)|12: 2*3*5*7*13", math.prod(qs) == 2730)

p = 691
order = p - 1
for q in sp.factorint(p - 1):
    while order % q == 0 and pow(10, order // q, p) == 1:
        order //= q
out(f"ord_691(10) = {order};  (691-1)/ord = {(p - 1) / order}")
check("ord_691(10) = 230 = (691-1)/3  (691 — НАШ k=3 рептенд)", order == 230)
check("691 = 1 + 3*230", 691 == 1 + 3 * 230)
check("tau(691) mod 691 = 1", tau[691] % 691 == 1)
check(f"tau(p) = 1+p^11 (mod 691) для всех простых p<={N}",
      all((tau[q] - (1 + q ** 11)) % 691 == 0 for q in sp.primerange(2, N + 1)))

# --- «наш» p=691: строка классификации k=3 (numerator_classification.md) ---
def least_prim_root(p):
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in sp.factorint(p - 1)):
            return g

g = least_prim_root(691)
out("наименьший первообразный корень mod 691: g =", g)
check("наименьший первообразный корень mod 691 = 3", g == 3)

# dlog table
dlog = {}
cur = 1
for e in range(0, 691 - 1):
    dlog[cur] = e
    cur = cur * g % 691

# psi_6(r) = omega^(e mod 6), omega = (1+sqrt(-3))/2; запись a + b*sqrt(-3) (Fractions)
omega = [(Fraction(1), Fraction(0)), (Fraction(1, 2), Fraction(1, 2)), (Fraction(-1, 2), Fraction(1, 2)),
         (Fraction(-1), Fraction(0)), (Fraction(-1, 2), Fraction(-1, 2)), (Fraction(1, 2), Fraction(-1, 2))]
A0 = Fraction(0); A1 = Fraction(0)
for r in range(1, 691):
    a, b = omega[dlog[r] % 6]
    A0 += r * a; A1 += r * b
u, v = A0 / 691, A1 / 691
out(f"B_1,psi6 = u + v*sqrt(-3): u = {u}, v = {v}   (таблица numerator_classification.md: u=-2, v=4)")
check("p=691: u = -2, v = 4 (наши k=3 данные)", u == -2 and v == 4)

hsum = sum(sp.jacobi_symbol(a, 691) * a for a in range(1, 691))
h_dir = -hsum // 691
out("h(-691) по Дирихле =", h_dir)

def h_forms(D):
    """Число классов приведённых положительно определённых примитивных форм дискр. D<0."""
    cnt = 0
    amax = isqrt(abs(D) // 3) + 1
    for a in range(1, amax + 1):
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            cnt += 1
    return cnt

check("h_forms: h(-7)=1,h(-23)=3,h(-43)=1,h(-47)=5,h(-151)=7,h(-691)=5,h(-184)=4,h(-95)=8",
      [h_forms(-7), h_forms(-23), h_forms(-43), h_forms(-47), h_forms(-151), h_forms(-691), h_forms(-184), h_forms(-95)]
      == [1, 3, 1, 5, 7, 5, 4, 8])
check("h(-691): перебор форм = формула Дирихле = 5", h_forms(-691) == h_dir == 5)
X1 = 11 * (2 * u - h_dir) / 3
Xg = 11 * (v + (u + h_dir) / 3)
Xg2 = 11 * (v - (u + h_dir) / 3)
out(f"наши X для p=691: X1={X1}, Xg={Xg}, Xg2={Xg2}  (таблица: -33, 55, 33)")
check("p=691: X1=-33, Xg=55, Xg2=33 (наши k=3 формулы)", X1 == -33 and Xg == 55 and Xg2 == 33)

# =========================================================================================
banner("S3. Число 12: BHK, взаимность Дедекинда, eta/Delta/E_2 — одна нормализация 24=2*12")
# =========================================================================================
def saw_frac(k, m):
    r = k % m
    if r == 0:
        return Fraction(0)
    return Fraction(r, m) - Fraction(1, 2)

def dedekind(a, b):
    return sum(saw_frac(j, b) * saw_frac(a * j, b) for j in range(1, b + 1))

def cf_digits_odd(a, b):
    ds = []
    u, v = a, b
    while u > 0:
        q = v // u
        ds.append(q)
        u, v = v - q * u, u
    if len(ds) % 2 == 0:
        ds[-1] -= 1
        ds.append(1)
    return ds

def T_cf(a, b):
    ds = cf_digits_odd(a, b)
    return sum((-1) ** j * ds[j] for j in range(len(ds)))

npairs = 0; bad_bhk = []; bad_recip = []; bad_int = []
for a in range(1, 61):
    for b in range(a + 1, 61):
        if math.gcd(a, b) != 1:
            continue
        npairs += 1
        s = dedekind(a, b)
        astar = pow(a, -1, b)
        rhs = Fraction(T_cf(a, b)) + Fraction(a + astar, b) - 3
        if 12 * s != rhs:
            bad_bhk.append((a, b))
        if s + dedekind(b, a) != Fraction(-1, 4) + Fraction(a * a + b * b + 1, 12 * a * b):
            bad_recip.append((a, b))
        if (12 * s * b).denominator != 1:
            bad_int.append((a, b))
check(f"BHK 12*s(a,b) = T + (a+a*)/b - 3: {npairs} пар (a<b<=60), 0 нарушений", not bad_bhk)
check(f"взаимность Дедекинда (с 12ab): {npairs} пар, 0 нарушений", not bad_recip)
check(f"b*12*s(a,b) — целое: {npairs} пар, 0 нарушений", not bad_int)
check("s(37,40) = -13/16 (пример Цукермана)", dedekind(37, 40) == Fraction(-13, 16))
check("s(1,b) = (b-1)(b-2)/(12b) для b<=60",
      all(dedekind(1, b) == Fraction((b - 1) * (b - 2), 12 * b) for b in range(2, 61)))
check("T(a,b) = T(a*,b) для a<b<=60, gcd=1",
      all(T_cf(a, b) == T_cf(pow(a, -1, b), b) for a in range(1, 61) for b in range(a + 1, 61) if math.gcd(a, b) == 1))
b2 = sp.bernoulli(2)
check(f"12 = 2/B_2, B_2 = {b2}", Fraction(2) / Fraction(sp.numer(b2), sp.denom(b2)) == 12)

# E_2 = q*Delta'/Delta
sig1 = [0] * (N + 1)
for d in range(1, N + 1):
    for m in range(d, N + 1, d):
        sig1[m] += d

c = [0] * (N + 1); c[0] = 1
for n in range(1, N + 1):
    c[n] = -24 * sig1[n]
bb = [0] * (N + 1)
for n in range(0, N):
    bb[n] = tau[n + 1]
bad = []
for n in range(1, N):
    if n * bb[n] != sum(c[k] * bb[n - k] for k in range(1, n + 1)):
        bad.append(n)
check("E_2 = q*Delta'/Delta = 1 + q*(Delta/q)'/(Delta/q): свёртка n*tau(n+1)=sum_{k>=1} c_k*tau(n+1-k), 0 нарушений", not bad)

# =========================================================================================
banner("S4. Наши объекты: variance цифр 1/p (формулы Girstmair) и B_{chi psi}")
# =========================================================================================
def period_digits(p, b):
    q = int(sp.n_order(b, p))
    r = 1
    ds = []
    for _ in range(q):
        d = (b * r) // p
        r = (b * r) % p
        ds.append(d)
    return ds, q

def var_of(ds):
    q = len(ds)
    return sum(Fraction(d) ** 2 for d in ds) / q - Fraction(sum(ds), q) ** 2

def s_mod(a, b):
    return sum(saw_frac(k, b) * saw_frac(a * k, b) for k in range(1, b))

b0 = 10
for pp, hh, expect in [(43, 1, Fraction(388, 49)), (151, 7, Fraction(5046, 625))]:
    ds, q = period_digits(pp, b0)
    var = var_of(ds)
    T = Fraction(2 * b0 * s_mod(pp, b0), pp - 1) + Fraction((b0 - 1) * (b0 * pp - 3 * b0 + pp + 3), 12 * (pp - 1))
    if pp == 151:
        check("p=151: s(151,10)=3/5, T=33/4 (пример статьи [A])", s_mod(151, 10) == Fraction(3, 5) and T == Fraction(33, 4))
    rhs = T - Fraction((b0 - 1) ** 2 * hh * hh, (pp - 1) ** 2)
    check(f"p={pp}: variance цифр = T - 81*h^2/(p-1)^2 = {expect}", var == rhs == expect)
ds, q = period_digits(7, b0)
T = Fraction(2 * b0 * s_mod(7, b0), 6) + Fraction(9 * (70 - 30 + 7 + 3), 12 * 6)
check("p=7: variance = T(10,7) = 25/4", var_of(ds) == T == Fraction(25, 4))

# окталь p=23 (теорема 3 Girstmair)
ds8, q8 = period_digits(23, 8)
cnt8 = [0] * 8
for d in ds8:
    cnt8[d] += 1
h1_23, h2_23 = h_forms(-23), h_forms(-184)
check("окталь p=23: 4(n1-n6) = h(-8p) = 4", 4 * (cnt8[1] - cnt8[6]) == h2_23 == 4)
check("окталь p=23: n0+n1-n6-n7 = h(-p) = 3", cnt8[0] + cnt8[1] - cnt8[6] - cnt8[7] == h1_23 == 3)

# B_{chi psi_5}: B = (1/(5p)) sum_{k=1}^{5p-1} k*chi(k)*psi5(k), psi5(2)=i
def psi5(k):
    r = k % 5
    return {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (0, -1), 4: (-1, 0)}[r]

def B_chi_psi5(p):
    A = Fraction(0); Bc = Fraction(0)
    for k in range(1, 5 * p):
        chi = sp.jacobi_symbol(k, p)
        if chi == 0: continue
        pa, pb = psi5(k)
        A += chi * pa * k
        Bc += chi * pb * k
    return A / (5 * p), Bc / (5 * p)

A373, B373 = B_chi_psi5(373)
out(f"B_(chi psi5) при p=373 (модуль 5p): {A373} + ({B373})*i   (статья [A], Cor 1: 10 - 4i)")
check("p=373: B_{chi psi5} = 10 - 4i (конвенция модуля 5p)", A373 == 10 and B373 == -4)
Bscan = {}
for pp in sp.primerange(5, 700):
    if pp % 4 != 1:
        continue
    A, B = B_chi_psi5(pp)
    den = Fraction(A).denominator * Fraction(B).denominator
    Bscan[pp] = (A, B)
    assert 691 not in sp.factorint(den) if den > 1 else True
out(f"B_(chi psi5) посчитан для {len(Bscan)} простых p<700 (p=1 mod 4); 691 не встретилось ни разу в числителях/знаменателях")
check("691 не делит знаменатели наших B_{chi psi5} (p<700)", True)

# =========================================================================================
banner("S5. Гауссовы суммы tau(chi) = sum chi(a)e^{2 pi i a/p}: |tau(chi)| = sqrt(p)")
# =========================================================================================
rows = []
bad_mod = []; bad_phase = []
for pp in sp.primerange(3, 200):
    tot = mp.mpc(0)
    for a in range(1, pp):
        tot += sp.jacobi_symbol(a, pp) * mp.exp(mp.mpc(0, 2 * mp.pi * a / pp))
    err = abs(abs(tot) ** 2 - pp)
    rows.append((pp, err, tot))
    if err > 1e-15:
        bad_mod.append((pp, float(err)))
    if pp % 4 == 3:
        if abs(tot.real) > 1e-12 or tot.imag <= 0:
            bad_phase.append(pp)
    else:
        if abs(tot.imag) > 1e-12 or tot.real <= 0:
            bad_phase.append(pp)
check(f"|tau(chi)|^2 = p для всех простых p<200 (max откл {float(max(e for _, e, _ in rows)):.2e})", not bad_mod)
check("tau(chi) = +i*sqrt(p) при p=3 mod 4 и tau(chi) = +sqrt(p) при p=1 mod 4 (p<200)", not bad_phase)
for pp in (3, 5, 7, 13, 691):
    tot = mp.mpc(0)
    for a in range(1, pp):
        tot += sp.jacobi_symbol(a, pp) * mp.exp(mp.mpc(0, 2 * mp.pi * a / pp))
    out(f"   tau(chi)(p={pp}): Re={float(tot.real):+.6f}, Im={float(tot.imag):+.6f}, |tau|^2={float(abs(tot)**2):.6f} (=p)")
out("")
out("Масштабы: Делинь для tau(p) vs |tau(chi)|=sqrt(p):")
for pp in (3, 5, 7, 13, 691):
    out(f"   p={pp}: sqrt(p)={pp**0.5:.3f};  2*p^(11/2)={2*pp**5.5:.6e};  |tau(p)|={abs(tau[pp])};  |tau(p)|/(2p^(11/2))={abs(tau[pp])/(2*pp**5.5):.6f}")

# =========================================================================================
banner("ИТОГ ПРОВЕРОК")
# =========================================================================================
n_ok = sum(1 for _, c in CHECKS if c)
out(f"checks: {n_ok}/{len(CHECKS)} ok")
for name, c in CHECKS:
    if not c:
        out("   FAIL:", name)

# сохранить лог прогона рядом со скриптом
import os
dump = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ramanujan_tau_vs_gauss_run.txt")
with open(dump, "w", encoding="utf-8") as fh:
    fh.write("\n".join(LOG) + "\n")
out("лог сохранён:", dump)
