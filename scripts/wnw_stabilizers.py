#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
W2-F2 — стабилизаторы и симметрии конкретных плоских окон.

Окна:
  1) Лежандр:  p = 251, w_n = chi(n), n = 1..p-1 (длина L = 250);
  2) Chu:      N = 64,  w_n = exp(i*pi*n^2/N), n = 0..N-1;
  3) m-посл.:  N = 63 (+-1),  примитивный полином x^6 + x + 1.

Для каждой пары «окно x преобразование» считаются:
  - max_k | |X'_k| - |X_k| |   (сохраняется ли модуль спектра);
  - орбиты окна под действием группы (число различных векторов);
  - регистрация, какие преобразования тривиальны (сдвиг/глобальная фаза), а какие ломают |X|.

Соглашения (совместимы с E2/E3/E5):
  DFT: X_k = sum_{n=0}^{L-1} x_n * exp(-2*pi*i*k*n/L)  («инженерный» знак, как np.fft.fft);
  все проверки численные (float64), допуск TOL = 1e-9;
  «орбита» считается как множество различных комплексных векторов (после округления до 1e-9).

Запуск:  python3 ath/research/wnw_stabilizers.py
Полный вывод = источник всех чисел отчёта wnw_stabilizers_report.md.
"""

import math

import numpy as np

TOL = 1e-9
SAY_LINES = []


def say(line=""):
    print(line)
    SAY_LINES.append(line)


_DFT_CACHE = {}


def dft(x):
    """X_k = sum_n x_n e^{-2 pi i k n / L}, L = len(x)."""
    x = np.asarray(x, dtype=complex)
    L = x.size
    if L not in _DFT_CACHE:
        n = np.arange(L, dtype=float)
        _DFT_CACHE[L] = np.exp(-2j * np.pi * np.outer(n, n) / L)
    return _DFT_CACHE[L] @ x


def maxdev(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def fmt(x):
    return f"{x:.3e}"


def header(title):
    say()
    say("=" * 79)
    say(title)
    say("=" * 79)


# =====================================================================
# ЧАСТЬ 1. ЛЕЖАНДР
# =====================================================================
header("ЧАСТЬ 1. ОКНО ЛЕЖАНДРА: p=251, w_n = chi(n), n = 1..p-1 (L = 250)")

p = 251
assert p % 4 == 3
chi = np.zeros(p, dtype=np.int64)
for n_ in range(1, p):
    chi[n_] = 1 if pow(n_, (p - 1) // 2, p) == 1 else -1
assert int(chi[1:].sum()) == 0

L = p - 1
tgrid = np.arange(1, p)              # n = t+1, значения 1..250
W = chi[1:].astype(float)            # W[t] = chi(t+1)
X = dft(W)
absX = np.abs(X)
sqp = math.sqrt(p)

say(f"numpy {np.__version__}; p = {p} (p mod 4 = {p % 4}), chi(-1) = {int(chi[p - 1]):+d}")
say(f"L = {L}; #(+1) = {int((W > 0).sum())}, #(-1) = {int((W < 0).sum())}, sum w = {int(W.sum())}")
say(f"X_0 = {X[0].real:.3e}  (sum chi = 0: DC точно нулевой)")
say(f"натуральный порядок, спектр: min|X_k| (k!=0) = {absX[1:].min():.6f}, "
    f"max|X_k| = {absX[1:].max():.6f}, mean = {absX[1:].mean():.6f}, "
    f"RMS = {np.sqrt((absX[1:] ** 2).mean()):.6f}, sqrt(p) = {sqp:.6f}")
say(f"max | |X_k| - sqrt(p) | (k!=0) = {np.max(np.abs(absX[1:] - sqp)):.6f}  "
    "<-- буквальная длина p-1 НЕ плоская (ср. E5: плоское окно — «период p»)")

# ---- 1.1 мультипликативные сдвиги n -> a*n ----
header("1.1 Мультипликативные сдвиги n -> a*n (a = 1..p-1), группа (Z/p)* = 250 элементов")
dev_pt = []
dev_abs = []
abs_orb = set()
orb = set()
perm_set = set()
n_plus = n_minus = 0
for a in range(1, p):
    W2 = chi[(a * tgrid) % p].astype(float)      # W2[t] = chi(a*(t+1))
    dev_pt.append(maxdev(W2, int(chi[a]) * W))
    Xa = dft(W2)
    dev_abs.append(maxdev(np.abs(Xa), absX))
    abs_orb.add(tuple(np.round(np.abs(Xa), 9)))
    orb.add(tuple(np.round(W2, 9)))
    perm_set.add(tuple((a * tgrid) % p))
    if int(chi[a]) == 1:
        n_plus += 1
    else:
        n_minus += 1

say(f"точечное тождество W' = chi(a) * W: max откл. = {fmt(max(dev_pt))}")
say(f"max откл. |X| по всем 250 сдвигам: {fmt(max(dev_abs))};  "
    f"#(откл. <= {TOL:g}) = {sum(d <= TOL for d in dev_abs)}/250")
say(f"ОРБИТА окна по значениям (различные векторы C^250): {len(orb)}  "
    f"[+W от {n_plus} элементов a, -W от {n_minus}]")
say(f"стабилизатор W = {{a : chi(a) = +1}} = QR: размер {n_plus} (из 250); "
    "эффективная группа (Z/p)*/QR = Z/2, индекс 2")
say(f"различных перестановок индексов n -> a*n: {len(perm_set)} (действие (Z/p)* на индексах точно)")
say(f"различных векторов |X| в орбите: {len(abs_orb)} (|X| инвариантен для всех 250 сдвигов)")

# ---- 1.2 отражение n -> p-n ----
header("1.2 Отражение n -> p-n (chi(p-n) = chi(-1)chi(n) = -chi(n), т.к. p = 3 mod 4)")
Wm = chi[(p - tgrid) % p].astype(float)
say(f"max откл. по значениям от (-W): {fmt(maxdev(Wm, -W))}")
say(f"max откл. |X|: {fmt(maxdev(np.abs(dft(Wm)), absX))}")

# ---- 1.3 циклические сдвиги и первообразный корень ----
header("1.3 Циклические сдвиги (длина 250) и умножение на первообразный корень")
dev_sh = [maxdev(np.abs(dft(np.roll(W, s))), absX) for s in range(L)]
sh_set = {tuple(np.round(np.roll(W, s), 9)) for s in range(L)}
n_neg_shift = sum(1 for s in range(L) if maxdev(np.roll(W, s), -W) <= TOL)
say(f"max откл. |X| по всем 250 сдвигам: {fmt(max(dev_sh))}  (сдвиг = фазовая модуляция спектра)")
say(f"различных сдвигов окна: {len(sh_set)}/250; сдвигов, равных -W: {n_neg_shift}")
say(f"размер орбиты под <сдвиги, мульт.сдвиги> = {len(sh_set) * (1 if n_neg_shift else 2)} векторов")

g = 2
while not all(pow(g, (p - 1) // q, p) != 1 for q in (2, 5)):
    g += 1
e, ordg = g, 1
while e != 1:
    e = e * g % p
    ordg += 1
Wg = chi[(g * tgrid) % p].astype(float)
say(f"первообразный корень g = {g} (ord = {ordg} = p-1); "
    f"n -> g*n: откл. от -W = {fmt(maxdev(Wg, -W))}, откл. |X| = {fmt(maxdev(np.abs(dft(Wg)), absX))}")

# ---- 1.4 порядок по дискретному логарифму ----
header("1.4 Порядок по dlog (t = log_g n): окно превращается в (+1,-1,+1,-1,...)")
V = np.array([chi[pow(g, t, p)] for t in range(L)], dtype=float)
alt = np.array([1.0 if t % 2 == 0 else -1.0 for t in range(L)])
XV = dft(V)
absV = np.abs(XV)
say(f"V[t] = chi(g^t): max откл. от (-1)^t = {fmt(maxdev(V, alt))}  (chi(g) = {int(chi[g]):+d})")
say(f"DFT(V): X_125 = {XV[125].real:.6f} (= 250, дельта на частоте Найквиста); "
    f"max|X_k| при k != 125 = {fmt(np.max(np.delete(absV, 125)))}")
say("т.е. в лог-порядке «циклический сдвиг» = умножение индексов на g (chi(g) = -1 = глобальный знак)")

# ---- 1.5 чирп-модуляция ----
header("1.5 Чирп-модуляция (натуральный порядок)")
chirp_rows = []
for c in (1, 2, 3):
    Wc = W * np.exp(1j * np.pi * c * (tgrid.astype(float) ** 2) / L)
    Xc = dft(Wc)
    d = maxdev(np.abs(Xc), absX)
    chirp_rows.append((f"exp(i*pi*{c}*n^2/L)", d, np.abs(Xc).min(), np.abs(Xc).max()))
    say(f"exp(i*pi*{c}*n^2/L): max откл. |X| = {d:.6f};  |X'|: min = {np.abs(Xc).min():.6f}, "
        f"max = {np.abs(Xc).max():.6f}")
for c in (1,):
    Wc = W * np.exp(2j * np.pi * c * (tgrid.astype(float) ** 2) / p)
    Xc = dft(Wc)
    d = maxdev(np.abs(Xc), absX)
    chirp_rows.append((f"exp(2*pi*i*{c}*n^2/p)", d, np.abs(Xc).min(), np.abs(Xc).max()))
    say(f"exp(2*pi*i*{c}*n^2/p): max откл. |X| = {d:.6f};  |X'|: min = {np.abs(Xc).min():.6f}, "
        f"max = {np.abs(Xc).max():.6f}")

# ---- 1.6 контроль теории: ДПФ длины p ----
header("1.6 Контроль теории: ДПФ длины p = 251 (chi(0) = 0) — классические суммы Гаусса")
Xp = dft(chi.astype(float))
say(f"|X_0| = {abs(Xp[0]):.3e};  max | |X_k| - sqrt(p) | = "
    f"{fmt(np.max(np.abs(np.abs(Xp[1:]) - sqp)))} при k = 1..250")
say("  [теория: X_k = chi(-k)*tau, |tau| = sqrt(p); именно «период p» даёт плоскость]")

n0 = np.arange(p, dtype=float)
U = chi.astype(float) * np.exp(2j * np.pi * n0 ** 2 / p)
XU = np.abs(dft(U))
say(f"чирп по полю Z/p: u_n = chi(n)*exp(2*pi*i*n^2/p): |X| min = {XU.min():.6f}, "
    f"max = {XU.max():.6f}, mean = {XU.mean():.6f} (sqrt(p) = {sqp:.6f}); плоского спектра нет")

# ---- сводка по преобразованиям Лежандра ----
say()
say("Сводка по кандидатам (Лежандр, L = 250; max откл. |X|):")
say(f"  n -> a*n (все 250 a)                : {fmt(max(dev_abs))}  СОХРАНЯЕТСЯ")
say(f"  n -> p-n                            : {fmt(maxdev(np.abs(dft(Wm)), absX))}  СОХРАНЯЕТСЯ")
say(f"  циклический сдвиг (все 250)         : {fmt(max(dev_sh))}  СОХРАНЯЕТСЯ")
for name, d, _, _ in chirp_rows:
    say(f"  чирп {name:<24}: {d:.6f}  ЛОМАЕТСЯ")

# =====================================================================
# ЧАСТЬ 2. CHU
# =====================================================================
header("ЧАСТЬ 2. CHU: N = 64, w_n = exp(i*pi*n^2/N), n = 0..N-1")

N = 64
n = np.arange(N, dtype=float)
w = np.exp(1j * np.pi * n ** 2 / N)

w2x = np.exp(1j * np.pi * np.arange(2 * N, dtype=float) ** 2 / N)
say(f"|w_n| - 1: max = {fmt(maxdev(np.abs(w), np.ones(N)))};  "
    f"период 64: w_{{n+64}} = w_n (проверка на 2 периодах: {fmt(maxdev(w2x[:N], w2x[N:]))})")

S = w.sum()
Xc = dft(w)
absc = np.abs(Xc)
sqN = math.sqrt(N)
say(f"S = sum w = {S.real:+.10f} {S.imag:+.10f}i;  |S| = {abs(S):.10f};  "
    f"| |S| - sqrt(N) | = {abs(abs(S) - sqN):.2e}")
say(f"|X_k| - sqrt(N): max = {fmt(maxdev(absc, sqN * np.ones(N)))}")

pred = S * np.exp(-1j * np.pi * n ** 2 / N)
say(f"дуальность: max |X - S*exp(-i*pi*n^2/N)| = {fmt(maxdev(Xc, pred))}")
say(f"            max |X - S*conj(w)|          = {fmt(maxdev(Xc, S * np.conj(w)))}")
root127 = np.exp(1j * np.pi * 127 * n ** 2 / N)
say(f"дуальная форма = ZC с корнем -u^(-1) mod 2N = 127: max откл. = {fmt(maxdev(pred, S * root127))}")
say("  [теория: DFT(ZC_u) = S_u * ZC_{-u^(-1) mod 2N}; u=1 -> корень 127;  т.е. DFT(Chu) = Chu]")

u = 3
w3 = np.exp(1j * np.pi * u * n ** 2 / N)
S3 = w3.sum()
X3 = dft(w3)
inv3 = pow(u, -1, 2 * N)
dual3 = (-inv3) % (2 * N)
pred3 = S3 * np.exp(1j * np.pi * dual3 * n ** 2 / N)
say(f"спот-чек u=3: |S_3| = {abs(S3):.10f}; max|X_3 - S_3*ZC({dual3})| = {fmt(maxdev(X3, pred3))}; "
    f"max | |X_3| - 8 | = {fmt(maxdev(np.abs(X3), 8 * np.ones(N)))}")

header("2.1 Chu: сдвиги, модуляции, чирп, ортогональность")
dev_sh = [maxdev(np.abs(dft(np.roll(w, t))), absc) for t in range(N)]
sh_set = {tuple(np.round(np.roll(w, t), 9)) for t in range(N)}
say(f"цикл. сдвиги: max откл. |X| = {fmt(max(dev_sh))};  #различных сдвигов = {len(sh_set)}/64 "
    "(минимальный период = 64)")

id1, id2 = [], []
for f in range(N):
    id1.append(maxdev(np.roll(w, -f),
                      w * np.exp(2j * np.pi * n * f / N) * np.exp(1j * np.pi * f * f / N)))
    id2.append(maxdev(w * np.exp(2j * np.pi * n * f / N),
                      np.exp(-1j * np.pi * f * f / N) * np.roll(w, -f)))
say(f"тождество сдвиг<->модуляция: w_(n+f) = e^(i*pi*f^2/N) e^(2*pi*i*f*n/N) w_n: max = {fmt(max(id1))}")
say(f"частотная модуляция: w_n e^(2*pi*i*f*n/N) = e^(-i*pi*f^2/N) w_(n+f): max = {fmt(max(id2))}")

cross = []
for t1 in range(N):
    for t2 in range(t1 + 1, N):
        cross.append(abs(np.vdot(np.roll(w, t1), np.roll(w, t2))))
say(f"ортогональность сдвигов: max |<shift t1, shift t2>| (t1 != t2) = {fmt(max(cross))} "
    "(не нормировано; норма сдвига = N = 64)")

Rc = np.array([np.vdot(w, np.roll(w, t)) / N for t in range(N)])
say(f"периодическая АКФ: R(0) = {Rc[0].real:.10f};  max |R(tau)| (tau != 0) = "
    f"{fmt(np.max(np.abs(Rc[1:])))}")

t_test = 7
wt = np.exp(1j * np.pi * (n + t_test) ** 2 / N)
say(f"чирп n -> n+t (t = {t_test}): exp(i*pi*(n+t)^2/N) == сдвиг на {t_test}: "
    f"откл. = {fmt(maxdev(wt, np.roll(w, -t_test)))};  max | |X'| - 8 | = "
    f"{fmt(maxdev(np.abs(dft(wt)), 8 * np.ones(N)))}")
say("  т.е. «чирп n->n+t» — это ровно циклический сдвиг (плоскость сохраняется);")
say("  линейная (частотная) модуляция = сдвиг + глобальная фаза — тоже сохраняет |X|")

# =====================================================================
# ЧАСТЬ 3. M-ПОСЛЕДОВАТЕЛЬНОСТЬ
# =====================================================================
header("ЧАСТЬ 3. m-ПОСЛЕДОВАТЕЛЬНОСТЬ: N = 63 (+-1), полином x^6 + x + 1")

NM = 63


def gen_bits(low, length, init=None):
    """Биты m-последовательности для полинома x^6 + sum c_i x^i (c_i = биты low)."""
    m = 6
    if init is None:
        init = [1] + [0] * (m - 1)
    s = np.zeros(length + m, dtype=np.int64)
    s[:m] = init
    c = [(low >> i) & 1 for i in range(m)]
    for i in range(length):
        s[i + m] = sum(int(c[j]) * int(s[i + j]) for j in range(m)) % 2
    return s[:length]


def gen_seq_w(low, length):
    return 1 - 2 * gen_bits(low, length).astype(float)


def period_of(v):
    n_ = len(v)
    for T in range(1, n_):
        if np.all(v[: n_ - T] == v[T:]):
            return T
    return n_


POLY = 0b000011  # c0 = 1, c1 = 1  ->  x^6 + x + 1
s2p = gen_bits(POLY, 2 * NM)
sB = s2p[:NM]
assert np.all(s2p[NM: 2 * NM] == sB)
say(f"период = 63: True; баланс бит: #0 = {int((sB == 0).sum())}, #1 = {int((sB == 1).sum())}")
wB = 1 - 2 * sB.astype(float)
say(f"нормировка w = 1-2s: sum w = {int(wB.sum())};  #(+1) = {int((wB > 0).sum())}, "
    f"#(-1) = {int((wB < 0).sum())}")

grams = {tuple(int(x) for x in sB[(i + np.arange(6)) % NM]) for i in range(NM)}
say(f"свойство окна: различных 6-грамм = {len(grams)}/63 (все ненулевые), "
    f"нулевая 6-грамма присутствует: {(0,) * 6 in grams}")

R = np.array([np.sum(wB * np.roll(wB, t)) / NM for t in range(NM)])
say(f"АКФ: R(0) = {R[0]:.10f};  max |R(tau) + 1/63| (tau != 0) = "
    f"{fmt(np.max(np.abs(R[1:] + 1 / NM)))}")

XB = dft(wB)
absB = np.abs(XB)
say(f"спектр: |X_0| = {absB[0]:.10f};  max | |X_k| - 8 | (k != 0) = "
    f"{fmt(np.max(np.abs(absB[1:] - 8)))};  min|X_k| (k != 0) = {absB[1:].min():.10f} "
    "(теория: |X_k| = sqrt(N+1) = 8)")

dev_shB = [maxdev(np.abs(dft(np.roll(wB, t))), absB) for t in range(NM)]
shB_set = {tuple(np.round(np.roll(wB, t), 9)) for t in range(NM)}
say(f"цикл. сдвиги (фазы LFSR): #различных = {len(shB_set)}/63; "
    f"max откл. |X| = {fmt(max(dev_shB))}")

# ---- 3.1 децимации ----
header("3.1 Децимации n -> a*n, gcd(a, 63) = 1 (36 значений)")
units = [a for a in range(1, NM) if math.gcd(a, NM) == 1]
say(f"#a c gcd(a,63) = 1: {len(units)}  (phi(63) = 36)")

maxdevR_u, maxdevS_u, maxdev0_u = [], [], []
span_ok = 0
seq_set = set()
canon_of = {}
for a in units:
    v = wB[(a * np.arange(NM)) % NM]
    seq_set.add(tuple(v))
    Rv = np.array([np.sum(v * np.roll(v, t)) / NM for t in range(NM)])
    maxdevR_u.append(float(np.max(np.abs(Rv[1:] + 1 / NM))))
    Xv = dft(v)
    maxdevS_u.append(maxdev(np.abs(Xv[1:]), 8 * np.ones(NM - 1)))
    maxdev0_u.append(abs(abs(Xv[0]) - 1))
    sbv = ((1 - v) / 2).astype(int)
    gv = {tuple(int(x) for x in sbv[(i + np.arange(6)) % NM]) for i in range(NM)}
    if len(gv) == NM and (0,) * 6 not in gv:
        span_ok += 1
    canon_of[a] = min(tuple(np.roll(v, t)) for t in range(NM))

say(f"m-свойство (6-граммы) выполнено у {span_ok}/36 децимаций")
say(f"все 36: max |R(tau)+1/63| = {fmt(float(np.max(maxdevR_u)))};  "
    f"max | |X_k| - 8 | (k != 0) = {fmt(float(np.max(maxdevS_u)))};  "
    f"max | |X_0| - 1 | = {fmt(float(np.max(maxdev0_u)))}")
say(f"различных последовательностей (как векторов, без факторизации по сдвигу): {len(seq_set)}/36")
say(f"различных канонических форм (минимум по 63 сдвигам): {len(set(canon_of.values()))}")


def coset(a):
    c = set()
    x = a
    while x not in c:
        c.add(x)
        x = (2 * x) % NM
    return frozenset(c)


cosets = sorted({coset(a) for a in units}, key=lambda C: min(C))
say(f"классов эквивалентности (косеты <2> в (Z/63)*): {len(cosets)}")

v1 = wB[(1 * np.arange(NM)) % NM]
v2 = wB[(2 * np.arange(NM)) % NM]
shift12 = next(s for s in range(NM) if maxdev(np.roll(v1, -s), v2) <= TOL)
say(f"пример: v_2[n] = v_1[n + {shift12}] (max откл. {fmt(maxdev(np.roll(v1, -shift12), v2))}) "
    "— децимация на 2 внутри класса = сдвиг")

for C in cosets:
    reps = sorted(C)
    can = canon_of[reps[0]]
    same = all(canon_of[a] == can for a in reps)
    shifts_txt = []
    vr = wB[(reps[0] * np.arange(NM)) % NM]
    for a in reps:
        va = wB[(a * np.arange(NM)) % NM]
        s_ = next(s for s in range(NM) if maxdev(np.roll(vr, -s), va) <= TOL)
        shifts_txt.append(f"{a}:+{s_}")
    say(f"  косет {reps}: общий канон: {same}; сдвиги s (v_a[n] = v_{reps[0]}[n+s]): "
        f"{', '.join(shifts_txt)}")

law_ok = True
law_txt = []
for C in cosets:
    reps_c = sorted(C)
    vr = wB[(reps_c[0] * np.arange(NM)) % NM]
    Cr = None
    for a in reps_c:
        va = wB[(a * np.arange(NM)) % NM]
        s_ = next(s for s in range(NM) if maxdev(np.roll(vr, -s), va) <= TOL)
        c_ = (s_ + pow(int(a), -1, NM)) % NM
        Cr = c_ if Cr is None else Cr
        law_ok = law_ok and (c_ == Cr)
    law_txt.append(f"C({reps_c[0]}) = {Cr}")
say(f"эмпирический закон сдвигов внутри класса: s(a) = C_r - a^(-1) (mod 63) "
    f"[{'; '.join(law_txt)}]; выполнен для всех 36 децимаций: {law_ok}")

pair_ok = True
for C in cosets:
    mem = sorted(C)
    for a in mem:
        for b in mem:
            va = wB[(a * np.arange(NM)) % NM]
            vb = wB[(b * np.arange(NM)) % NM]
            s_ = (pow(int(b), -1, NM) - pow(int(a), -1, NM)) % NM
            if maxdev(np.roll(vb, -s_), va) > TOL:
                pair_ok = False
say(f"попарный закон v_a[n] = v_b[n + b^(-1) - a^(-1)] (mod 63): выполнен для всех пар: {pair_ok}")

reps = [min(C) for C in cosets]
min_mismatch = None
for i_ in range(len(reps)):
    for j_ in range(i_ + 1, len(reps)):
        vi = wB[(reps[i_] * np.arange(NM)) % NM]
        vj = wB[(reps[j_] * np.arange(NM)) % NM]
        best = min(int(np.sum(np.roll(vi, s) != vj)) for s in range(NM))
        min_mismatch = best if min_mismatch is None else min(min_mismatch, best)
say(f"разные классы не совпадают ни при каком сдвиге: минимальное число несовпадающих позиций "
    f"между классами = {min_mismatch}/63")

# ---- 3.2 примитивные полиномы ----
header("3.2 Примитивные полиномы степени 6: полный перебор (теория: phi(63)/6 = 6)")


def order_of_x(low, m=6):
    full = (1 << m) | low
    e, order = 1, 0
    while True:
        e <<= 1
        if e & (1 << m):
            e ^= full
        order += 1
        if e == 1:
            return order
        if order > (1 << m):
            return -1


def poly_str(low, m=6):
    terms = [f"x^{m}"]
    for i in range(m - 1, -1, -1):
        if (low >> i) & 1:
            terms.append("1" if i == 0 else ("x" if i == 1 else f"x^{i}"))
    return " + ".join(terms)


prim = [low for low in range(1 << 6) if (low & 1) and order_of_x(low) == NM]
say(f"найдено примитивных полиномов: {len(prim)}")
for low in prim:
    say(f"  low = {low:2d} (0b{low:06b}): {poly_str(low)}")

# ---- 3.3 соответствие косет <-> полином ----
header("3.3 Соответствие: косет децимаций <-> примитивный полином (через каноническую форму)")
canon_to_poly = {}
for low in prim:
    sb = gen_bits(low, NM)
    wl = 1 - 2 * sb.astype(float)
    key = min(tuple(np.roll(wl, t)) for t in range(NM))
    canon_to_poly[key] = low
all_ok = True
for C in cosets:
    reps_c = sorted(C)
    can = canon_of[reps_c[0]]
    low = canon_to_poly.get(can)
    if low is None:
        all_ok = False
    say(f"  косет {reps_c} <-> {poly_str(low)}" if low is not None
        else f"  косет {reps_c} <-> НЕ НАЙДЕН")
say(f"биекция 6 косетов <-> 6 примитивных полиномов: {all_ok and len(canon_to_poly) == 6}")

# ---- 3.4 некопрайм-децимации ----
header("3.4 Некопрайм-децимации (gcd(a,63) > 1): коллапс периода и спектра")
for a in (3, 7, 9, 21):
    v = wB[(a * np.arange(NM)) % NM]
    T = period_of(v)
    Rv = np.array([np.sum(v * np.roll(v, t)) / NM for t in range(NM)])
    off = float(np.max(np.abs(Rv[1:] + 1 / NM)))
    Xv = np.abs(dft(v))
    nz = int((Xv[1:] > TOL).sum())
    n8 = int((np.abs(Xv[1:] - 8) <= 1e-6).sum())
    say(f"a = {a:2d} (gcd = {math.gcd(a, NM)}): период {T} (= 63/gcd); max |R(tau)+1/63| = {off:.5f}; "
        f"|X|: min = {Xv[1:].min():.5f}, max = {Xv[1:].max():.5f}, "
        f"ненулевых бинов k != 0: {nz}/62, бинов ~8: {n8}/62")

# =====================================================================
# СВОДКА
# =====================================================================
header("СВОДКА (ключевые числа)")
say("Лежандр (L=250):  мульт.сдвиги: maxdev|X| = %s; орбита = %d (значения), стабилизатор = %d (QR), "
    "перестановок = %d" % (fmt(max(dev_abs)), len(orb), n_plus, len(perm_set)))
say("Лежандр:          n->p-n: maxdev = %s;  цикл.сдвиги: maxdev = %s;  чирп c=1: maxdev = %s"
    % (fmt(maxdev(np.abs(dft(Wm)), absX)), fmt(max(dev_sh)), f"{chirp_rows[0][1]:.6f}"))
say("Chu (N=64):       |X| = 8 точно (max откл. %s); дуальность: max откл. %s; сдвигов = %d; "
    "ортогональность = %s" % (fmt(maxdev(absc, sqN * np.ones(N))), fmt(maxdev(Xc, pred)),
                              len(sh_set), fmt(max(cross))))
say("m-seq (N=63):     |X_0| = 1, |X_k| = 8 (max откл. %s); сдвигов = %d; классов децимаций = %d; "
    "примитивных полиномов = %d" % (fmt(np.max(np.abs(absB[1:] - 8))), len(shB_set),
                                    len(cosets), len(prim)))
say("готово.")
