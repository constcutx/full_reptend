#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sumpsi_x_verify.py — точная проверка и разбор «ΣψX-гипотезы» (узел sym → dft3):

    Σ_{j=0}^{k-1} ψ(g^j)·X(g^j/p)  =  (b+1)·B_{1,ψ̃},                       (ΣψX)

где p — простое, b = 10, T = ord_p(b), k = (p−1)/T, g — наименьший первообразный
корень mod p, X(n/p) = Σ_{i<T} d_i(n/p)·(−1)^i — знакопеременная сумма цифр
периода n/p (d_i — из деления b·r_i = p·d_i + r_{i+1}, r_0 = n),
ψ — характер (Z/p)^× (в тестах ψ(x) = ζ_m^{t·ind_g(x)}, m | p−1, gcd(t,m)=1),
ψ̃(x) := ψ(g^{j(x)})·(−1)^{i(x)} для x ≡ g^{j(x)}·b^{i(x)} (0≤j<k, 0≤i<T),
B_{1,ψ̃} = (1/p)·Σ_{x=1}^{p−1} ψ̃(x)·x  — обобщённое число Бернулли твиста.

Проверяется ТОЧНО (целые коэффициенты в Z[ζ_m], редукция по Φ_m(x)):
  * T чётно:   p·LHS  =  (b+1)·Σ_x ψ̃(x)·x;                     (T1)
  * T нечётно: p·LHS  =  (b+1)·Σ_x ψ̃(x)·x  −  2·Σ_j ψ(g^j)·g^j. (T2, поправка телескопа)

Сканы:
  A  p < 2000,  все делители m | p−1 (все характеры), t=1; для m ≤ 12 — все t;
  B  p < 10000, m ∈ {2, k, 2k};
  C  случайные простые до 10^6, m ∈ {2,k,2k};
  D  базы b = 2..20, p < 500, m ∈ {2,k,2k};
  E  k=1: X(1) = (b+1)·B_{1,χ} = −(b+1)·h(−p) — сверка с числом классов
     (подсчёт приведённых бинарных квадратичных форм дискриминанта −p);
  F  условие «ψ̃ — характер»: ψ(b) = −1 ⟺ (m=2d, d|k, k/d нечётно); тогда ψ̃ = ψ.

Прогон: python3 ath/research/sumpsi_x_verify.py  (пишет sumpsi_x_results.txt)
"""
import os
import math
import random
import time
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "sumpsi_x_results.txt")

LINES = []


def emit(s):
    LINES.append(s)
    print(s)


# ---------------------------------------------------------------- утилиты
def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    if n >= 0:
        sieve[0:1] = b"\x00"
    if n >= 1:
        sieve[1:2] = b"\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:: i] = b"\x00" * len(range(i * i, n + 1, i))
    return [i for i in range(n + 1) if sieve[i]]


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


def primroot(p):
    fs = list(factorize(p - 1))
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fs):
            return g
    return None


def order_mod(b, p):
    b %= p
    if b == 0:
        return 0
    T, x = 1, b
    while x != 1:
        x = x * b % p
        T += 1
    return T


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


# ------------------------------------------------- круговые полиномы
def _pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    r[i + j] += ai * bj
    return r


def _pdivmod(a, b):
    a = a[:]
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b):
        sh = len(a) - len(b)
        c = a[-1]  # b монический
        q[sh] = c
        for i, bi in enumerate(b):
            a[sh + i] -= c * bi
        while a and a[-1] == 0:
            a.pop()
    return q, a


_CYC = {}


def cyc(m):
    """Φ_m(x), коэффициенты по возрастанию степеней (монический)."""
    if m in _CYC:
        return _CYC[m]
    if m == 1:
        r = [-1, 1]
    else:
        num = [-1] + [0] * (m - 1) + [1]
        den = [1]
        for d in divisors(m):
            if d < m:
                den = _pmul(den, cyc(d))
        q, rem = _pdivmod(num, den)
        assert all(c == 0 for c in rem), (m, rem)
        r = q
    _CYC[m] = r
    return r


def reduce_zero(coeffs, m):
    """True ⟺ Σ_e c_e·ζ_m^e = 0 (точно). coeffs: {e: int}, 0≤e<m."""
    if m == 1:
        return coeffs.get(0, 0) == 0
    phi = cyc(m)
    deg = len(phi) - 1
    c = [0] * m
    for e, v in coeffs.items():
        c[e] += v
    while len(c) > deg:
        sh = len(c) - 1 - deg
        lead = c[-1]
        for i, pi in enumerate(phi):
            c[sh + i] -= lead * pi
        while c and c[-1] == 0:
            c.pop()
    return all(x == 0 for x in c)


# ------------------------------------------------- данные простого
def prime_data(p, b=10):
    T = order_mod(b, p)
    assert T > 0, p
    k = (p - 1) // T
    g = primroot(p)
    ind = [-1] * p
    x = 1
    for e in range(p - 1):
        ind[x] = e
        x = x * g % p
    # X(g^j/p) — знакопеременная сумма цифр
    Xj = []
    for j in range(k):
        r = pow(g, j, p)
        s = 0
        for i in range(T):
            d = (r * b) // p
            r = (r * b) % p
            s += d if i % 2 == 0 else -d
        Xj.append(s)
    # таблица log_b на ⟨b⟩
    logb = {}
    v = 1
    for s in range(T):
        logb[v] = s
        v = v * b % p
    cinv = [pow(g, -j, p) for j in range(k)]
    jx = [0] * p
    kap = [0] * p
    for x in range(1, p):
        j = ind[x] % k
        y = x * cinv[j] % p
        jx[x] = j
        kap[x] = 1 if logb[y] % 2 == 0 else -1
    return {"T": T, "k": k, "g": g, "ind": ind, "Xj": Xj, "jx": jx, "kap": kap}


def exact_check(p, b, m, t, D, corrected=True):
    """Точная проверка (T1) при чётном T или (T2) при нечётном T. (m,t) — характер."""
    T, k, g = D["T"], D["k"], D["g"]
    cl = {}
    for j, Xj in enumerate(D["Xj"]):
        e = (t * j) % m
        cl[e] = cl.get(e, 0) + p * Xj
    cr = {}
    for x in range(1, p):
        e = (t * D["jx"][x]) % m
        cr[e] = cr.get(e, 0) + D["kap"][x] * x
    C = {}
    for e, v in cl.items():
        C[e] = C.get(e, 0) + v
    for e, v in cr.items():
        C[e] = C.get(e, 0) - (b + 1) * v
    if T % 2 == 1 and corrected:  # поправка телескопа: +2·Σ_j ψ(g^j)·g^j
        for j in range(k):
            e = (t * j) % m
            C[e] = C.get(e, 0) + 2 * pow(g, j, p)
    return reduce_zero(C, m)


# ------------------------------------------------- числа классов (формы)
def h_neg_p(p):
    """h(−p) для p ≡ 3 mod 4: число приведённых форм (a,b,c), b²−4ac = −p."""
    import math as _m
    h = 0
    amax = _m.isqrt(p // 3) + 1
    for a in range(1, amax + 2):
        for bb in range(-a, a + 1):
            num = bb * bb + p
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if (abs(bb) == a or a == c) and bb < 0:
                continue
            h += 1
    return h


# ================================================================= СКАНЫ
t0 = time.time()
emit("=" * 78)
emit("SUMPSI-X: точная проверка Σ_j ψ(g^j)X(g^j) = (b+1)·B_{1,ψ̃}")
emit("=" * 78)
emit("")

# ---- Скан A: p < 2000, ВСЕ делители m | p−1 (все характеры), t=1 (и все t при m≤12)
PA = 2000
totA = okA = 0
oddA = okoddA = 0
psi10A = 0
by_k = {}
fail_examples = []
for p in primes_upto(PA):
    if p in (2, 5):
        continue
    D = prime_data(p)
    T, k = D["T"], D["k"]
    ms = divisors(p - 1)
    for m in ms:
        ts = [t for t in range(1, m) if gcd(t, m) == 1] if (1 < m <= 12 or p <= 500) else [1]
        for t in ts:
            totA += 1
            ok = exact_check(p, 10, m, t, D)
            okA += ok
            if T % 2 == 1:
                oddA += 1
                okoddA += ok
            if not ok and len(fail_examples) < 10:
                fail_examples.append((p, k, m, t))
            # условие ψ(b) = ψ(g^k) = ζ_m^{t·k} = −1  ⟺  t·k ≡ m/2 (mod m)
            if m % 2 == 0 and (t * k) % m == m // 2:
                psi10A += 1
    by_k[k] = by_k.get(k, 0) + 1
emit("[A] p<2000, ВСЕ характеры (все m|p−1; при p≤500 и m≤12 — все t):")
emit("    проверок: %d, ok: %d, провалов: %d" % (totA, okA, totA - okA))
emit("    из них T нечётно: %d, ok(T2-поправка): %d" % (oddA, okoddA))
emit("    случаев ψ(10)=−1 (чистая характеро-формулировка): %d" % psi10A)
emit("    различных k: %d; распределение по k: %s" %
     (len(by_k), dict(sorted(by_k.items())[:12])))
if fail_examples:
    emit("    ПРОВАЛЫ: %s" % fail_examples)
emit("")

# ---- Скан B: p < 10000, m ∈ {2,k,2k}, t=1
PB = 10000
totB = okB = oddB = okoddB = 0
kmax = 0
for p in primes_upto(PB):
    if p in (2, 5):
        continue
    D = prime_data(p)
    T, k = D["T"], D["k"]
    kmax = max(kmax, k)
    ms = sorted({2, k, 2 * k})
    for m in ms:
        if (p - 1) % m:
            continue
        totB += 1
        ok = exact_check(p, 10, m, 1, D)
        okB += ok
        if T % 2 == 1:
            oddB += 1
            okoddB += ok
emit("[B] p<10000, m ∈ {2,k,2k}: проверок %d, ok %d (T нечётно: %d/%d), max k = %d"
     % (totB, okB, okoddB, oddB, kmax))
emit("")

# ---- Скан C: случайные простые [10^5, 10^6], m ∈ {2,k,2k}
random.seed(20260914)
PC = []
while len(PC) < 25:
    cand = random.randrange(10 ** 5, 10 ** 6)
    if all(cand % q for q in range(2, 1000)):
        # тест Миллера–Рабина (детерминированные базы)
        def isp(n):
            if n < 2:
                return False
            for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
                if n % q == 0:
                    return n == q
            d, s = n - 1, 0
            while d % 2 == 0:
                d //= 2
                s += 1
            for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
                x = pow(a, d, n)
                if x in (1, n - 1):
                    continue
                for _ in range(s - 1):
                    x = x * x % n
                    if x == n - 1:
                        break
                else:
                    return False
            return True
        if isp(cand):
            PC.append(cand)
totC = okC = oddC = okoddC = 0
for p in PC:
    D = prime_data(p)
    T, k = D["T"], D["k"]
    for m in sorted({2, k, 2 * k}):
        if (p - 1) % m:
            continue
        totC += 1
        ok = exact_check(p, 10, m, 1, D)
        okC += ok
        if T % 2 == 1:
            oddC += 1
            okoddC += ok
emit("[C] 25 случайных простых до 10^6, m ∈ {2,k,2k}: проверок %d, ok %d (T нечётно: %d/%d)"
     % (totC, okC, okoddC, oddC))
emit("    примеры p: %s" % PC[:8])
emit("")

# ---- Скан D: базы b=2..20, p<500, m ∈ {2,k,2k}
totD = okD = 0
for b in range(2, 21):
    for p in primes_upto(500):
        if p == 2 or p == 5 or b % p == 0:
            continue
        D = prime_data(p, b)
        T, k = D["T"], D["k"]
        for m in sorted({2, k, 2 * k}):
            if (p - 1) % m:
                continue
            totD += 1
            okD += exact_check(p, b, m, 1, D)
emit("[D] базы b=2..20, p<500, m ∈ {2,k,2k}: проверок %d, ok %d" % (totD, okD))
emit("")

# ---- Скан E: k=1, m=2, χ=(·/p): X(1) = 11·B_{1,χ} = −11·h(−p)
totE = okE = 0
exE = []
for p in primes_upto(1000):
    if p < 7 or p % 4 != 3:
        continue
    D = prime_data(p)
    if D["k"] != 1:
        continue
    h = h_neg_p(p)
    x1 = D["Xj"][0]
    totE += 1
    good = (x1 == -11 * h)
    okE += good
    if not good:
        exE.append((p, x1, h))
emit("[E] k=1 (10 — первообразный корень), p≡3 mod 4: X(1) = −11·h(−p): %d/%d" % (okE, totE))
if exE:
    emit("    ПРОВАЛЫ: %s" % exE)
emit("")

# ---- Скан F: когда ψ̃ — (мультипликативный) характер; тогда ψ̃ = ψ
#     условие: ψ(b) = ψ(g^k) = ζ_m^{t·k} = −1 ⟺ m = 2d, d | k, k/d нечётно.
totF = okF = cnd = 0
badF = []
for p in primes_upto(1500):
    if p in (2, 5):
        continue
    D = prime_data(p)
    T, k = D["T"], D["k"]
    for m in divisors(p - 1):
        for t in range(1, m):
            if gcd(t, m) != 1:
                continue
            cond = (m % 2 == 0) and (k % (m // 2) == 0) and ((k // (m // 2)) % 2 == 1)
            totF += 1
            if cond:
                cnd += 1
                # ψ̃(x) = ψ(x) для всех x?
                same = all((t * D["jx"][x] + (m // 2) * (0 if D["kap"][x] > 0 else 1)) % m
                           == (t * D["ind"][x]) % m for x in range(1, p))
                okF += same
                if not same and len(badF) < 5:
                    badF.append((p, k, m, t))
emit("[F] условие ψ(10)=−1 ⟺ m=2d, d|k, k/d нечётно; и тогда ψ̃=ψ:")
emit("    случаев с условием: %d, из них ψ̃≡ψ: %d" % (cnd, okF))
if badF:
    emit("    ПРОВАЛЫ: %s" % badF)
emit("")

# ---- Скан G: при T нечётном «некорректированная» гипотеза падает, с поправкой — ok
totG = okGcorr = okGraw = 0
first_bad = []
for p in primes_upto(3000):
    if p in (2, 5):
        continue
    D = prime_data(p)
    if D["T"] % 2 == 0:
        continue
    for m in sorted({2, D["k"], 2 * D["k"]}):
        if (p - 1) % m:
            continue
        totG += 1
        corr = exact_check(p, 10, m, 1, D, corrected=True)
        raw = exact_check(p, 10, m, 1, D, corrected=False)
        okGcorr += corr
        okGraw += raw
        if (not raw) and len(first_bad) < 5:
            first_bad.append((p, m))
emit("[G] T нечётно, p<3000, m ∈ {2,k,2k}: с поправкой (T2) %d/%d; без поправки %d/%d"
     % (okGcorr, totG, okGraw, totG))
emit("    (примеры падения без поправки: %s)" % first_bad)
emit("")

# ---- Скан I: ключевая формула телескопа p·X(n) = (b+1)·S(n) − (1−(−1)^T)·n
def telescope_ok(p, n, b=10):
    T = order_mod(b, p)
    r = n
    S = X = 0
    for i in range(T):
        S += r if i % 2 == 0 else -r
        d = (r * b) // p
        r = (r * b) % p
        X += d if i % 2 == 0 else -d
    return p * X == (b + 1) * S - (1 - (-1) ** T) * n


totI = okI = 0
for p in primes_upto(300):
    if p in (2, 5):
        continue
    for n in range(1, p):
        totI += 1
        okI += telescope_ok(p, n)
random.seed(7)
bigs = [q for q in primes_upto(100000) if q > 99000][:3] + [1061, 541, 10007]
for p in bigs:
    ns = list(range(1, p)) if p < 2000 else random.sample(range(1, p), 100)
    for n in ns:
        totI += 1
        okI += telescope_ok(p, n)
emit("[I] телескоп p·X(n) = (b+1)S(n) − (1−(−1)^T)·n: %d/%d (все n при p<300; выборки при больших p)"
     % (okI, totI))
emit("")

# ---- Скан J: когда ψ̃ (как функция) мультипликативен
#     f(g^a) = ζ_m^{t·(a mod k)}·(−1)^{floor(a/k)}; в базисе ζ_{2m}:
#     E_a = 2t(a mod k) + m·(floor(a/k) mod 2); критерий: E_a ≡ a·E_1 (mod 2m) для всех a.
totJ = okJ = predJ = 0
mismJ = []
for p in primes_upto(600):
    if p in (2, 5):
        continue
    D = prime_data(p)
    T, k = D["T"], D["k"]
    for m in divisors(p - 1):
        for t in range(1, m):
            if gcd(t, m) != 1:
                continue
            mod = 2 * m
            E = []
            for a in range(p - 1):
                E.append((2 * t * (a % k) + m * ((a // k) % 2)) % mod)
            mult = all(E[a] == (a * E[1]) % mod for a in range(1, p - 1))
            # предсказание: k=1 — всегда; иначе T чётно и ψ(g^k)=−1 (m=2d, d|k, k/d нечётно);
            # T=1 (только p=3, k=2) — мультипликативен при ψ(g^k)=1
            pred = (k == 1) or (T % 2 == 0 and m % 2 == 0 and (t * k) % m == m // 2) \
                   or (T == 1 and (t * k) % m == 0)
            totJ += 1
            okJ += mult
            predJ += pred
            if mult != bool(pred) and len(mismJ) < 8:
                mismJ.append((p, k, T, m, t, mult, bool(pred)))
emit("[J] мультипликативность ψ̃ (p<600, все m,t): ψ̃ — характер %d/%d; "
     "критерий (k=1 или [T чётно и ψ(10)=−1]) %d/%d; расхождений: %d %s"
     % (okJ, totJ, predJ, totJ, len(mismJ), mismJ))
emit("")

# ---- Скан H: выборочные значения (комплексная арифметика, как в k_orbits.py)
import cmath
emit("[H] примеры (комплексная арифметика; LHS = Σ ψ(g^j)X(g^j)):")
for p in (7, 13, 19, 103, 127, 139, 769, 997, 53, 67, 79, 251):
    D = prime_data(p)
    T, k, g = D["T"], D["k"], D["g"]
    for m in sorted({2, k, 2 * k}):
        if (p - 1) % m:
            continue
        z = cmath.exp(2j * math.pi / m)
        lhs = sum(z ** (j % m) * D["Xj"][j] for j in range(k))
        rhs = 11 * sum(z ** (D["jx"][x] % m) * D["kap"][x] * x for x in range(1, p)) / p
        extra = 2 * sum(z ** (j % m) * pow(g, j, p) for j in range(k)) / p
        raw_ok = abs(lhs - rhs) < 1e-6
        corr_ok = abs(lhs - (rhs - extra)) < 1e-6
        tagname = ("raw %s" % ("OK" if raw_ok else "fail")) if T % 2 == 0 else \
                  ("raw %s, corrected %s" % ("OK" if raw_ok else "fail", "OK" if corr_ok else "fail"))
        emit("    p=%-4d k=%-2d T=%-3d m=%-2d: LHS=%s 11B=%s | T%%2=%d: %s"
             % (p, k, T, m, ("%.4f(%+.4fi)" % (lhs.real, lhs.imag)).rstrip("0").rstrip("."),
                ("%.4f(%+.4fi)" % (rhs.real, rhs.imag)).rstrip("0").rstrip("."),
                T % 2, tagname))
emit("")

emit("ИТОГО: A %d/%d, B %d/%d, C %d/%d, D %d/%d, E %d/%d, F %d/%d"
     % (okA, totA, okB, totB, okC, totC, okD, totD, okE, totE, okF, cnd))
emit("время: %.1f с" % (time.time() - t0))

with open(OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(LINES) + "\n")
print("[written] %s" % OUT)
