"""
M26 (A20 G5): Park–Miller и простые Мерсенна — проверки (1), (2), (4).

(1) 16807 = 7^5 — примитивный корень mod M = 2^31−1 (ord = 2^31−2);
    первые 20 цифр периода 1/M в базе 16807 (= первые выходы Park–Miller
    с seed 1: state=(state·16807) mod M; out = state·16807 // M).
(2) ord_10(M) = 195225786 = (M−1)/11  (M — 11-th reptend prime, k=11).
(4) T4: сумма цифр полного периода = (P−1)(b−1)/2; частичная проверка по
    первым 10^6 цифрам (ожидаемая доля N·(b−1)/2).

Все вычисления в чистом Python (числа 31-битные — достаточно).
"""
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "m26_park_miller_results.txt")
B = 16807
M = 2 ** 31 - 1  # 2147483647
T = M - 1        # 2^31 − 2 = 2147483646

lines = []
t0 = time.perf_counter()


def log(s=""):
    lines.append(s)
    print(s)


log("=== M26: Park–Miller / Мерсенн ===")
log(f"M = 2^31−1 = {M}")
log(f"T = M−1 = 2^31−2 = {T}")
log(f"B = 16807 = 7^5: {16807 == 7**5}")
log()

# ---------- (1) 16807 — примитивный корень mod M ----------
from sympy import isprime, factorint

log(f"isprime(M) = {isprime(M)}")
fac = factorint(M - 1)
log(f"факторизация M−1: {fac}")
# M−1 = 2 · 3^2 · 7 · 11 · 31 · 151 · 331
log(f"проверка: M−1 = 2·3²·7·11·31·151·331 = "
    f"{2 * 3**2 * 7 * 11 * 31 * 151 * 331}")
log()

half = (M - 1) // 2
ok = pow(B, half, M) == M - 1
log(f"(1a) B^{(M-1)/2} ≡ −1 (mod M): {ok}")
res = {}
all_ok = ok
for q in sorted(set(factorint(M - 1)) - {2}):
    exp = (M - 1) // q
    r = pow(B, exp, M)
    good = r != 1
    all_ok &= good
    res[q] = r
    log(f"(1b) B^((M-1)/{q}) = B^{exp} mod M = {r}  (≠1: {good})")
log(f"    ⟹ ord_M(16807) = {T}  — 16807 ПРИМИТИВНЫЙ КОРЕНЬ mod 2^31−1: {all_ok}")
log()

# ---------- первые выходы Park–Miller с seed 1 ----------
log("Park–Miller, seed=1: state_{n+1} = (state_n·16807) mod M;  out_n = state_n·16807 // M")
state = 1
states = []
outs = []
for n in range(20):
    out = state * B // M
    state = state * B % M
    outs.append(out)
    states.append(state)

log(f"первые 20 цифр периода 1/M в базе 16807 (out_n, n=0..19): {outs}")
log(f"первые 20 состояний (state_n, n=1..20): {states}")
# эталонные первые состояния MINSTD с seed 1 (из литературы)
ref = [16807, 282475249, 1622650073, 984943658, 1144108930, 470211272,
       101027544, 1457850878, 1458777923, 2007237709, 823564440, 1115438165,
       1784484492, 74243042, 114807987, 1137522503, 1441282327, 16531729,
       823378840, 143542612]
log(f"состояния совпадают с эталоном MINSTD (seed 1): {states == ref}")
log()

# ---------- (2) ord_10(M) = 195225786 ----------
ORD = 195225786
log("=== (2) ord_10(2^31−1) ===")
log(f"195225786 · 11 = {ORD * 11}  (M−1 = {M - 1})")
log(f"(M−1)/11 = {(M - 1) // 11}, остаток {(M - 1) % 11}")
log(f"факторизация 195225786: {factorint(ORD)}")
r = pow(10, ORD, M)
log(f"10^{ORD} ≡ 1 (mod M): {r == 1}")
ok2 = r == 1
for q in sorted(set(factorint(ORD))):
    e = ORD // q
    rr = pow(10, e, M)
    good = rr != 1
    ok2 &= good
    log(f"10^({ORD}/{q}) = 10^{e} mod M = {rr}  (≠1: {good})")
log(f"    ⟹ ord_M(10) = {ORD} ровно: {ok2};  k = (M−1)/ord = 11 → M — 11-th reptend prime (base 10)")
log()

# ---------- (4) T4: сумма цифр периода, частичная проверка ----------
log("=== (4) T4: сумма цифр полного периода ===")
S_full = (M - 1) * (B - 1) // 2
log(f"T4 предсказание: Σ всех T цифр = (P−1)(b−1)/2 = {S_full}")
log(f"средняя цифра = (b−1)/2 = {(B - 1) // 2}")

N = 10 ** 6
log(f"вычисляю сумму первых N = {N} цифр периода 1/M в базе 16807 ...")
state = 1
s = 0
dmin = B
dmax = 0
for i in range(N):
    d = state * B // M
    s += d
    if d < dmin:
        dmin = d
    if d > dmax:
        dmax = d
    state = state * B % M
expected = N * (B - 1) // 2
diff = s - expected
rel = diff / expected
sigma = (N * (B * B - 1) / 12) ** 0.5
log(f"S({N}) фактическая        = {s}")
log(f"ожидаемая доля N·(b−1)/2 = {expected}")
log(f"отклонение               = {diff}  ({rel:+.2e} относительное)")
log(f"σ (равномерная модель)   ≈ {sigma:.1f}  → отклонение = {diff / sigma:+.2f} σ")
log(f"min/max цифры            = {dmin} / {dmax}  (диапазон 0..{B - 1})")
log(f"время: {time.perf_counter() - t0:.1f} с")

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
log(f"\nрезультаты сохранены: {OUT}")
