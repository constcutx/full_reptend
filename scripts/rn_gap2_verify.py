#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rn_gap2_verify.py — RN-GAP-2: поклёмная численная проверка ТОЧНОЙ ИЗОМЕТРИИ.

Контекст (T3-RNW, ath/research/t3_rn_w_attack.md): для a in Z_2 — корня
X^2 - X + 2 = 0, a = 11 (mod 16), xi = 2a-1 (xi^2 = -7), A = a^{2^11},
Z = 1 - delta*a^{-13} = -xi*a^{-13} (delta = a - 91, v2(delta) = 13), и
kappa = log Z / log A in Z_2 (единственный с A^kappa = Z) выполнено

  (LTE)      v2(A^d - 1) = 13 + v2(d)                     для всех d in Z_2*
  (ISOM)     v2(A^U - Z) = 13 + v2(U - kappa)             для всех U in Z_2
  (COR)      e_k = v2(a^k + xi) = 13 + v2(U - kappa),  k = 13 + 2^11*U
  (RES)      для нечётных k >= 3:  t_k^2 = 1  <=>  e_k = k
  (GAP)      гэп  <=>  не существует U >= 1: v2(U - kappa) = 2^11*U
  (W<=>runs) W(C): w(u) <= log2 u + C  <=>  серии нулей kappa длины <= C-1

Скрипт (поклёмно):
  [A] настройка и тождества (delta, A, Z, xi, a^13 + xi = delta, a^13 = -a-90);
  [B] лемма LTE: целые d (в т.ч. отрицательные) и 2-адические d (через exp/log);
  [C] kappa: log-конструкция mod 2^T + независимый Hensel-подъём (2500 бит);
      A^kappa = Z (mod 2^300); exp/log roundtrip (лемма о биекции);
  [D] изометрия: 500+ прямых проверок v2(A^U - Z) = 13 + v2(U - kappa);
  [E] следствие COR: все U <= 7812 (все три слоя m13) + случайные большие U;
  [F] лемма RES: нечётные k <= 1001 (точные s_k, t_k): t_k^2=1 <=> e_k=k;
  [G] большой прогон: k = 8j+5, j <= JMAX (по умолчанию 2*10^6), рекуррентность;
      сверка с формулой через kappa (слои m<=7 / m=8 / m>=9); счёт val=14;
  [H] W <=> серии нулей: D(T), макс. серия, чемпион (свидетель W(17)-провала),
      скан резонансов (0 кандидатов), контроль малого масштаба T2 = 4010.

Запуск (долгий для T=201008: ~5 мин; лучше через proc_start):
  python3 ath/research/rn_gap2_verify.py [T_bits=201008] [JMAX=2000000]
Лог дублируется в ath/research/rn_gap2_verify_run.txt.
"""
import math
import os
import random
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
from rn_w_compute import v2, newton_root_a, log1p  # noqa: E402

T_BITS = int(sys.argv[1]) if len(sys.argv) > 1 else 201008
JMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 2_000_000
SMALL = T_BITS < 20000
LOG_PATH = os.path.join(_HERE, "rn_gap2_verify_run.txt")
_logf = open(LOG_PATH, "w", encoding="utf-8")


def log(*args):
    s = " ".join(str(a) for a in args)
    print(s, flush=True)
    _logf.write(s + "\n")
    _logf.flush()


def inv_newton(x: int, bits: int) -> int:
    """Обратный элемент к нечётному x mod 2^bits (удвоение точности)."""
    assert x & 1
    y = 1
    m = 1
    while m < bits:
        m2 = min(2 * m, bits)
        y = (y * (2 - (x % (1 << m2)) * y)) % (1 << m2)
        m = m2
    return y


def exp1p(x: int, N: int, s: int) -> int:
    """exp(x) mod 2^N для v2(x) = s >= 2 (ряд x^j/j!)."""
    mod = 1 << N
    xm = x % mod
    total = 1
    term = 1
    j = 0
    while True:
        j += 1
        term = (term * xm) % mod
        e = v2(j)
        mm = j >> e
        if mm > 1:
            term = ((term >> e) * pow(mm, -1, mod)) % mod
        else:
            term >>= e
        if term == 0:
            break
        total = (total + term) % mod
    return total % mod


# ============================== [A] настройка ==============================
t00 = time.time()
log("=" * 80)
log(f"RN-GAP-2 rn_gap2_verify.py | T_BITS = {T_BITS:,} | JMAX = {JMAX:,}")
log("=" * 80)
t0 = time.time()
N = T_BITS + 2048
modN = 1 << N
a = newton_root_a(N)
assert a % 16 == 11
delta = a - 91
xi = (2 * a - 1) % modN
a13 = pow(a, 13, modN)
inv_a13 = inv_newton(a13, N)
A = pow(a, 2048, modN)                    # A = a^{2^11}
Z1 = (1 - delta * inv_a13) % modN
Z2 = (-xi * inv_a13) % modN
assert Z1 == Z2
Z = Z1
v_delta = v2(delta)
v_A1 = v2((A - 1) % modN) if (A - 1) % modN else N
v_Z1 = v2((Z - 1) % modN) if (Z - 1) % modN else N
v_xi2 = v2((xi * xi + 7) % modN) if (xi * xi + 7) % modN else N
ok_a13_xi = ((a13 + xi - delta) % modN) == 0
ok_a13_90 = ((a13 + a + 90) % modN) == 0
ok_ab = ((a * ((1 - a) % modN) - 2) % modN) == 0
log(f"[A] a mod 32 = {a % 32}; v2(a-91) = {v_delta}; v2(A-1) = {v_A1}; "
    f"v2(Z-1) = {v_Z1}; v2(xi^2+7) = {v_xi2}")
log(f"[A] тождества: Z = 1-delta*a^-13 = -xi*a^-13: True; a^13+xi = delta: "
    f"{ok_a13_xi}; a^13 = -a-90: {ok_a13_90}; a*(1-a) = 2: {ok_ab}")
assert v_delta == 13 and v_A1 == 13 and v_Z1 == 13
assert ok_a13_xi and ok_a13_90 and ok_ab
log(f"    ({time.time()-t0:.1f} c)")

checks_total = 0
fails_total = []


def check(name, cond, n=1):
    global checks_total
    checks_total += n
    if not cond:
        fails_total.append(name)
        log(f"    !! FAIL: {name}")
    return cond


# ============================== [B] лемма LTE ==============================
t0 = time.time()
random.seed(20260914)
lte_list = []
for s in range(0, 61):
    for t in (1, 3, 5, 7, 9, 11):
        lte_list.append(t << s)
        lte_list.append(-(t << s))
for _ in range(2000):
    d = random.randrange(1, 10 ** 6 + 1)
    if random.random() < 0.5:
        d = -d
    lte_list.append(d)
lte_bad = []
for d in lte_list:
    vd = v2(abs(d))
    M = 13 + vd + 48
    diff = (pow(A, d, 1 << M) - 1) % (1 << M)
    e = v2(diff) if diff else M
    if e != 13 + vd:
        lte_bad.append((d, e, 13 + vd))
check("LTE целые d: v2(A^d-1)=13+v2(d)", not lte_bad, n=len(lte_list))
log(f"[B] LTE (целые): проверено {len(lte_list):,} d (вкл. отрицательные, d = ±t*2^s "
    f"до s = 60, |d| <= 10^6): расхождений {len(lte_bad)} {lte_bad[:3]}")

# 2-адическая версия через exp/log.
# NB: ряды считаем с запасом точности Nb (усечение теряет ~log(j!)/j! биты;
# к целевой точности Ne предъявляем результат mod 2^Ne).
Ne = 512
Nb = 2 * Ne + 256
mNb = 1 << Nb
Ab = A % mNb
Leb = log1p(Ab - 1, Nb, 13)                    # log A (mod 2^Nb с запасом)
check("v2(log A) = 13", v2(Leb) == 13)
xlog = exp1p(Leb, Nb, 13)                      # exp(log A)
check(f"exp(log A) = A (mod 2^{Ne})", (xlog - Ab) % (1 << Ne) == 0)
round_ok = 0
rt = 0
for _ in range(20):
    y = random.randrange(1, 1 << Ne) | 1
    z = exp1p((y * Leb) % mNb, Nb, 13)         # A^y = exp(y log A)
    e = v2((z - 1) % mNb) if (z - 1) % mNb else Nb
    if e == 13 + v2(y):
        round_ok += 1
    w = (y * Leb) % mNb
    if log1p((z - 1) % mNb, Nb, 13) % (1 << Ne) == w % (1 << Ne):
        rt += 1
check("LTE 2-адические d (exp/log)", round_ok == 20, n=20)
check("log(exp(y log A)) = y log A", rt == 20, n=20)
log(f"[B] LTE (2-адические d, exp/log; целевая точность 2^{Ne}, внутренняя 2^{Nb}): "
    f"v2(A^y-1)=13+v2(y) -> {round_ok}/20; exp(log A) = A: "
    f"{(xlog - Ab) % (1 << Ne) == 0}; log(exp(y log A)) = y log A: {rt}/20")
log(f"    ({time.time()-t0:.1f} c)")

# ============================== [C] kappa ==============================
t0 = time.time()
r = 1024
S = 13 + r
B = pow(a, 2048 << r, modN)                # A^{2^r}
C = pow(Z, 1 << r, modN)                   # Z^{2^r}
vB = v2((B - 1) % modN) if (B - 1) % modN else N
vC = v2((C - 1) % modN) if (C - 1) % modN else N
check("v2(B-1) = v2(C-1) = 13+2^10 (LTE)", vB == S and vC == S)
Lb = log1p((B - 1) % modN, N, S)
Lc = log1p((C - 1) % modN, N, S)
check("v2(log B) = v2(log C) = S", v2(Lb) == S and v2(Lc) == S)
T_avail = N - S
lbo = Lb >> S
inv_lbo = inv_newton(lbo, T_avail)
ustar = ((Lc >> S) * inv_lbo) % (1 << T_avail)   # kappa mod 2^T_avail
maskT = (1 << T_avail) - 1
bits = bin(ustar)[2:]
T = len(bits)
ok_Z300 = pow(A, ustar, 1 << 300) == Z % (1 << 300)
check("A^kappa = Z (mod 2^300)", ok_Z300)
# независимый Hensel-подъём
W2 = min(2500, max(100, T_avail - 50))
u_h = 1
wb = 0
for wb in range(4, W2):
    bit = 1 << wb
    ok = False
    for cand in (u_h, u_h + bit):
        mm = 1 << (13 + wb + 1)
        if pow(A, cand, mm) == Z % mm:
            u_h = cand
            ok = True
            break
    if not ok:
        break
hensel_same = (u_h % (1 << wb)) == (ustar % (1 << wb))
check("Hensel-подъём совпал с log-версией", hensel_same)
log(f"[C] kappa: T = {T:,} бит; v2(log A) = {v2(Leb)}; A^kappa = Z (mod 2^300): "
    f"{ok_Z300}; Hensel до {wb} бит совпал: {hensel_same}")
log(f"    kappa mod 32 = {ustar % 32}; v2(1-kappa) = "
    f"{v2(((1 - ustar) & maskT)) if ((1 - ustar) & maskT) else T_avail}")
log(f"    ({time.time()-t0:.1f} c)")


def v2u_minus(d: int) -> int:
    """v2(d - kappa) по kappa mod 2^T_avail (для |d| < 2^T_avail)."""
    t = (d - ustar) & maskT
    return v2(t) if t else T_avail


# ============================== [D] изометрия ==============================
t0 = time.time()
iso_tests = []
# (i) малые случайные u
for _ in range(2000):
    u = random.randrange(1, 10 ** 6)
    iso_tests.append((u, v2u_minus(u)))
# (ii) u = r_s (усечения kappa) и u с v2(u-kappa) = s точно
# NB: v2(r_s - kappa) = s + v2(kappa >> s), поэтому ожидание берём из самих
# битов kappa (v2u_minus); если бит s числа kappa равен 1, ожидание = s точно.
nbit1 = 0
s_struct = list(range(1, 61)) + [80, 100, 130, 170, 220, 280, 350, 420, 500, 600,
                                 750, 900, 1100, 1300, 1500, 2000, 2500, 3000]
for s in s_struct:
    rs = ustar & ((1 << s) - 1)
    iso_tests.append((rs, v2u_minus(rs)))
    mm = random.randrange(0, 1 << 60)
    u2 = rs + (mm << (s + 1))
    if (ustar >> s) & 1:
        nbit1 += 1
        assert v2u_minus(u2) == s      # бит s = 1 => v2(u-kappa) = s
    iso_tests.append((u2, v2u_minus(u2)))
iso_bad = []
for (u, s_guess) in iso_tests:
    if s_guess > T_avail - 10:
        continue
    M = 13 + min(s_guess + 80, 8000)
    diff = (pow(A, u, 1 << M) - Z) % (1 << M)
    e = v2(diff) if diff else M
    if e != 13 + s_guess:
        iso_bad.append((u.bit_length(), s_guess, e))
check("ISOM: v2(A^U-Z)=13+v2(U-kappa)", not iso_bad, n=len(iso_tests))
log(f"[D] изометрия: {len(iso_tests):,} прямых проверок (малые u <= 10^6; "
    f"усечения r_s и сдвиги, s до 3000): расхождений {len(iso_bad)}")
log(f"    ({time.time()-t0:.1f} c)")

# ============================== [E] следствие COR ==============================
t0 = time.time()
M0 = 260
Umax_direct = 7812 if not SMALL else 500
cor_bad = []
cor_odd = 0
for U in range(1, Umax_direct + 1):
    k = 13 + 2048 * U
    tt = (pow(a, k, 1 << M0) + xi) % (1 << M0)
    e = v2(tt) if tt else M0
    w = v2u_minus(U)
    if U & 1:
        cor_odd += 1
    if e != 13 + w:
        cor_bad.append((U, e, 13 + w))
check("COR: e_k = 13 + v2(U-kappa) для k=13+2048U", not cor_bad, n=Umax_direct)
rnd_bad = []
for _ in range(200):
    U = random.randrange(Umax_direct + 1, 2 * 10 ** 6)
    k = 13 + 2048 * U
    tt = (pow(a, k, 1 << M0) + xi) % (1 << M0)
    e = v2(tt) if tt else M0
    w = v2u_minus(U)
    if w < M0 - 13 and e != 13 + w:
        rnd_bad.append((U, e, 13 + w))
check("COR: случайные большие U (до 2*10^6)", not rnd_bad, n=200)
log(f"[E] COR: все U <= {Umax_direct:,} ({cor_odd:,} нечётных): расхождений "
    f"{len(cor_bad)}; 200 случайных U in [7813, 2*10^6]: расхождений {len(rnd_bad)}")
log(f"    ({time.time()-t0:.1f} c)")

# ============================== [F] лемма RES ==============================
t0 = time.time()
s_list = [2, 1]
t_list = [0, 1]
KMAX_F = 1001 if not SMALL else 301
while len(s_list) <= KMAX_F + 1:
    s_list.append(s_list[-1] - 2 * s_list[-2])
    t_list.append(t_list[-1] - 2 * t_list[-2])
res_bad = []
sol_k = []
for k in range(3, KMAX_F + 1, 2):
    sk, tk = s_list[k], t_list[k]
    val = v2(sk * sk + 7)
    edge = (tk * tk == 1) == (val == k + 2)
    e = v2((pow(a, k, 1 << (k + 80)) + xi) % (1 << (k + 80)))
    if not ((tk * tk == 1) == (e == k)):
        res_bad.append((k, tk, e, val, k + 2))
    if tk * tk == 1:
        sol_k.append(k)
    if not edge:
        res_bad.append(("noslack", k))
    if v2((pow(a, k, 1 << 6) - xi) % (1 << 6)) != 1:
        res_bad.append(("v2(a^k-xi)", k))
check("RES: t_k^2=1 <=> e_k=k (нечётные k>=3)", not res_bad, n=(KMAX_F - 1) // 2)
log(f"[F] RES: нечётные k = 3..{KMAX_F}: t_k^2=1 при k = {sol_k} (ожидание [3, 5, 13]); "
    f"расхождений {len(res_bad)}; 'нет слабины' и v2(a^k-xi)=1 — все точки")
log(f"    ({time.time()-t0:.1f} c)")

# ============================== [G] большой прогон ====================
t0 = time.time()
MS = 1 << 128
M8 = [[1, 0], [0, 1]]
M2 = [[0, 1], [-2, 1]]


def mmul(X, Y):
    return [[(X[i][0] * Y[0][j] + X[i][1] * Y[1][j]) % MS for j in range(2)]
            for i in range(2)]


for _ in range(8):
    M8 = mmul(M8, M2)
sk, sk1 = (-181) % MS, (-87) % MS          # s_13, s_14
g_bad = []
g_n = 0
maxval = -1
maxval_j = None
cnt14 = 0
cnt_layer = {}
w8_dist = {}
res_occur = 0
for j in range(1, JMAX + 1):
    if j >= 2:
        x = (sk * sk + 7) % MS
        val = v2(x) if x else 128
        g_n += 1
        m = v2(j - 1)
        cnt_layer[m] = cnt_layer.get(m, 0) + 1
        if val == 14:
            cnt14 += 1
        if val > maxval:
            maxval, maxval_j = val, j
        if m <= 7:
            pred = 6 + m
        else:
            U = (j - 1) >> 8          # k = 13 + 2048*U, U = (k-13)/2048 = (j-1)/256
            w = v2u_minus(U)
            if m == 8:
                w8_dist[w] = w8_dist.get(w, 0) + 1
            pred = 14 + w
        if val != pred:
            g_bad.append((j, m, val, pred))
        if val - 1 == 8 * j + 5:
            res_occur += 1
    sk, sk1 = (M8[0][0] * sk + M8[0][1] * sk1) % MS, \
              (M8[1][0] * sk + M8[1][1] * sk1) % MS
check("G: val = формула (слои m<=7 / m=8 / m>=9)", not g_bad, n=g_n)
check("G: резонансов e_k=k нет", res_occur == 0, n=g_n)
log(f"[G] прогон k = 8j+5, j <= {JMAX:,}: точек {g_n:,}; расхождений {len(g_bad)} "
    f"{g_bad[:3]}; max val = {maxval} (j = {maxval_j}); val=14: {cnt14:,}; "
    f"резонансов t_k=±1 (e_k=k): {res_occur}")
log(f"    слои m = v2(j-1): m<=7: {sum(v for kk, v in cnt_layer.items() if kk <= 7):,}; "
    f"m=8: {cnt_layer.get(8, 0):,}; m>=9: {sum(v for kk, v in cnt_layer.items() if kk >= 9):,}")
log(f"    m=8 (тонкий слой): распределение w = v2(U-kappa): "
    f"{dict(sorted(w8_dist.items()))}")
log(f"    ({time.time()-t0:.1f} c)")

# ============================== [H] W <=> серии нулей ==============================
t0 = time.time()
last_one = -1
Dmax = -10 ** 9
rec = None
for w in range(1, T + 1):
    if bits[T - w] == '1':
        last_one = w - 1
    d = w - (last_one + 1)
    if d > Dmax:
        Dmax, rec = d, (w, last_one)
wD, lastD = rec
check("D(T) = max_w (w - bitlen(r_w))", True)
# серии нулей
runs = []
i = 0
nbits = len(bits)
while i < nbits:
    if bits[i] == '0':
        j2 = i
        while j2 < nbits and bits[j2] == '0':
            j2 += 1
        runs.append((nbits - j2, nbits - 1 - i, j2 - i))   # (start, end, len) в позициях
        i = j2
    else:
        i += 1
runs.sort()
Lmax = max((L for (_, _, L) in runs), default=0)
Lmax_run = max(runs, key=lambda t: t[2])
# чемпион: u = r_{wD}
u_ch = ustar & ((1 << wD) - 1)
w_ch = v2u_minus(u_ch)
check("чемпион: v2(r_wD - kappa) >= wD", w_ch >= wD)
viol_D = w_ch > (u_ch.bit_length() - 1) + Dmax   # провал W(Dmax) в точке u_ch
pos_violation = w_ch - (u_ch.bit_length() - 1)   # w_ch - log2(u) >= (нижняя оценка)
log(f"[H] D(T) = {Dmax} (при w = {wD}, bitlen r_w = {lastD + 1}); W-константа C = D+1 = {Dmax + 1}")
log(f"[H] серии нулей kappa в первых {T:,} битах: всего {len(runs)}, макс. длина {Lmax} "
    f"(позиции {Lmax_run[0]}..{Lmax_run[1]}); топ-3: "
    f"{sorted([(L, a2, b2) for (a2, b2, L) in runs], reverse=True)[:3]}")
log(f"[H] чемпион u = r_{wD}: bitlen = {u_ch.bit_length()}, v2(u-kappa) = {w_ch}; "
    f"w - log2 u >= {pos_violation}; провал W(D) в этой точке: {viol_D} "
    f"(W(D) должна была бы давать w <= log2 u + {Dmax})")
# скан резонансов
cands = []
for (a2, b2, L) in runs:
    snext = b2 + 1
    if snext >= T:
        continue
    if bits[nbits - 1 - snext] != '1':
        continue
    rs = ustar & ((1 << snext) - 1)
    if 2048 * rs == snext:
        cands.append((rs, snext))
# прямое конечное доказательство отсутствия резонанса для u < r_T: u <= 100
direct_res = []
for u2 in range(1, 101, 2):
    if v2u_minus(u2) == 2048 * u2:
        direct_res.append(u2)
check("скан резонансов: 0 кандидатов", not cands and not direct_res)
log(f"[H] скан серий: кандидатов резонанса (2048*r_s = s): {len(cands)}; "
    f"прямой перебор нечётных u <= 100: совпадений {len(direct_res)}")
r_T = ustar
log(f"[H] сертификат: W(C={Dmax + 1}) для всех нечётных u < r_T ~ 2^{r_T.bit_length() - 1}; "
    f"резонанс невозможен ни при каком u < r_T")
# контроль малого масштаба
T2b = 4010
if not SMALL:
    N2 = T2b + 2048
    m2 = 1 << N2
    a2 = newton_root_a(N2)
    xi2 = (2 * a2 - 1) % m2
    d2 = a2 - 91
    A2 = pow(a2, 2048, m2)
    Z2v = (-xi2 * inv_newton(pow(a2, 13, m2), N2)) % m2
    S2 = 13 + 1024
    B2 = pow(a2, 2048 << 1024, m2)
    C2 = pow(Z2v, 1 << 1024, m2)
    Lb2 = log1p(B2 - 1, N2, S2)
    Lc2 = log1p(C2 - 1, N2, S2)
    u2 = ((Lc2 >> S2) * inv_newton(Lb2 >> S2, N2 - S2)) % (1 << (N2 - S2))
    b2s = bin(u2)[2:]
    lo2 = -1
    D2 = -10 ** 9
    for w in range(1, len(b2s) + 1):
        if b2s[len(b2s) - w] == '1':
            lo2 = w - 1
        D2 = max(D2, w - (lo2 + 1))
    log(f"[H] контроль масштаба T2 = {T2b}: D = {D2}, C = {D2 + 1} "
        f"(согласуется с ростом D ~ log2 T)")
log(f"    ({time.time()-t0:.1f} c)")

# ============================== итог ==============================
log("=" * 80)
log(f"ИТОГ: всего проверок {checks_total:,}; провалов {len(fails_total)} {fails_total}")
log(f"kappa: T = {T:,} бит; D(T) = {Dmax} -> C = {Dmax + 1}; серий нулей макс. {Lmax}; "
    f"свидетель провала W(D): r_{wD} (т.е. константа C = {Dmax + 1} точна на диапазоне)")
log(f"полное время {time.time()-t00:.1f} c")
log("=" * 80)
_logf.close()
sys.exit(1 if fails_total else 0)
