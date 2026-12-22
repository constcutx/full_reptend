#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RAM-SUM: суммы Рамануджана c_q(n) — пакет численных проверок.

c_q(n) = sum_{1<=a<=q, (a,q)=1} e^{2*pi*i*a*n/q}.

Проверяются (см. ath/research/ramanujan_sums_research.md):
  S1  три эквивалентных определения (прямое / Клюйвера / фон Штернека)
  S2  таблица c_q(n), q,n <= 32; периодичность и редукция по gcd
  S3  c_q(1) = mu(q), c_q(q) = phi(q), границы |c_q(n)| <= phi(q) и <= n
  S4  сумма по периоду = 0 (q>1); eta_q(n)=sum_{d|q} c_d(n) = q*[q|n];
      нулевой критерий: c_q(n) != 0  <=>  q/gcd(q,n) бесквадратно
  S5  мультипликативность; ортогональность (Th. Toth / Wikipedia);
      sum_n c_q(n)^2 = q*phi(q)
  S6  DFT-дуальность: DFT[1_{(n,q)=1}](k) = c_q(k), DFT[c_q](k) = q*1_{(k,q)=1}
  S7  ряды Дирихле (r=2,3), q-ряды Ламберта, циклотомический многочлен,
      тождества Брауэра-Радемахера и Когена
  S8  частичные суммы sum_{q<=Q} c_q(n)/q: точное тождество через Мертенса,
      поведение до Q=500 и скорость затухания (решето Мёбиуса до 10^6)
  S9  связь с периодами 1/p: T44 (полный рептенд), формулы Гаусса для
      подгруппы, блочные суммы цифр (Midy / Gupta-Sury), демонстрация
      r_{j+1}=10 r_j mod p vs c_p(10^j)
  S10 мост к X_alt / h(-p): sum_i (-1)^i r_i = -p*h(-p) (full reptend, p=3 mod 4)

Запуск: python3 ath/research/ramanujan_sums.py
Зависимости: sympy (опционально — S7-циклотомика); всё остальное — stdlib.
"""

import cmath
import math
import sys
from fractions import Fraction

try:
    from sympy import symbols, diff, expand, cyclotomic_poly
    HAVE_SYMPY = True
except Exception:
    HAVE_SYMPY = False

FAILS = []
NCHECKS = [0]


def check(name, ok, detail=""):
    NCHECKS[0] += 1
    if not ok:
        FAILS.append((name, detail))
        print("FAIL  %-58s %s" % (name, detail))
    else:
        print("ok    %-58s %s" % (name, detail))


def hdr(t):
    print()
    print("=" * 78)
    print(t)
    print("=" * 78)


# ----------------------------------------------------------------------------
# арифметические помощники
# ----------------------------------------------------------------------------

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


def mu(n):
    if n == 1:
        return 1
    f = factorize(n)
    if any(e > 1 for e in f.values()):
        return 0
    return -1 if len(f) % 2 else 1


def phi(n):
    r = n
    for p in factorize(n):
        r -= r // p
    return r


def divisors(n):
    ds = [1]
    for p, e in factorize(n).items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def units(q):
    return [a for a in range(1, q + 1) if math.gcd(a, q) == 1]


def is_squarefree(n):
    if n == 1:
        return True
    return all(e == 1 for e in factorize(n).values())


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def c_direct(q, n):
    """Прямое определение; возвращает (round(Re), |Im|, max|sum-round|)."""
    s = sum(cmath.exp(2j * cmath.pi * a * n / q) for a in units(q))
    return round(s.real), abs(s.imag), abs(s.real - round(s.real))


def c_div(q, n):
    """Клюйвер: c_q(n) = sum_{d | gcd(q,n)} d*mu(q/d).  Целое."""
    g = math.gcd(q, n)
    return sum(d * mu(q // d) for d in divisors(g)) if g > 0 else 0


def c_sterneck(q, n):
    """фон Штернек: c_q(n) = mu(q/g)*phi(q)/phi(q/g), g = gcd(q,n)."""
    g = math.gcd(q, n)
    return mu(q // g) * phi(q) // phi(q // g)


def order_mod(b, p):
    if math.gcd(b, p) != 1:
        return 0
    m = p - 1
    order = m
    d = 2
    m2 = m
    while d * d <= m2:
        if m2 % d == 0:
            while order % d == 0 and pow(b, order // d, p) == 1:
                order //= d
            while m2 % d == 0:
                m2 //= d
        d += 1
    if m2 > 1:
        while order % m2 == 0 and pow(b, order // m2, p) == 1:
            order //= m2
    return order


def primitive_root(p):
    for g in range(2, p):
        if order_mod(g, p) == p - 1:
            return g
    return None


def h_minus_dirichlet(p):
    """h(-p) = -(1/p) sum_{a=1}^{p-1} (a/p)*a  (p = 3 mod 4 простое)."""
    qr = bytearray(p)
    for a in range(1, (p >> 1) + 1):
        qr[(a * a) % p] = 1
    s = 0
    for a in range(1, p):
        s += a if qr[a] else -a
    return -s // p


# ----------------------------------------------------------------------------
# S1. Три определения совпадают
# ----------------------------------------------------------------------------

hdr("S1. Три определения: прямое = Клюйвер = фон Штернек (q <= 64, n = 0..q-1)")

max_imag = 0.0
max_round = 0.0
bad = []
for q in range(1, 65):
    for n in range(0, q):
        cd, im_, rd = c_direct(q, n)
        max_imag = max(max_imag, im_)
        max_round = max(max_round, rd)
        if cd != c_div(q, n) or cd != c_sterneck(q, n):
            bad.append((q, n, cd, c_div(q, n), c_sterneck(q, n)))
check("S1: все три определения совпадают", not bad,
      "пар=%d, max|Im|=%.2e, max|Re-round|=%.2e, расхождений=%d"
      % (64 * 65 // 2, max_imag, max_round, len(bad)))
if bad[:3]:
    print("      примеры расхождений:", bad[:3])

# ----------------------------------------------------------------------------
# S2. Таблица c_q(n), q,n <= 32; периодичность; редукция по gcd
# ----------------------------------------------------------------------------

hdr("S2a. Таблица c_q(n) для q = 1..32, n = 0..32 (целые, из формулы Клюйвера)")

print("  q\\n " + "".join("%6d" % n for n in range(0, 33)))
for q in range(1, 33):
    row = "".join("%6d" % c_div(q, n) for n in range(0, 33))
    print("%5d" % q + row)

bad = []
for q in range(1, 65):
    for n in range(0, 4 * q + 1):
        if c_div(q, n) != c_div(q, n % q):
            bad.append(("period", q, n))
        if c_div(q, n) != c_div(q, math.gcd(n, q)):
            bad.append(("gcd", q, n))
check("S2: c_q(n) = c_q(n mod q) = c_q(gcd(n,q))", not bad,
      "q<=64, n<=4q, нарушений=%d" % len(bad))

# проверка c_q(n) = c_q(gcd(n,q)) на «широких» n (в т.ч. n=0)
bad = [(q, n) for q in range(1, 33) for n in (0, 10 ** 6, 10 ** 6 + 7)
       if c_div(q, n) != c_div(q, math.gcd(n, q))]
check("S2: gcd-редукция при больших n (10^6)", not bad, "нарушений=%d" % len(bad))

# ----------------------------------------------------------------------------
# S3. mu/phi: c_q(1)=mu(q), c_q(q)=phi(q), границы
# ----------------------------------------------------------------------------

hdr("S3. c_q(1)=mu(q), c_q(q)=phi(q), |c_q(n)| <= phi(q), |c_q(n)| <= n")

bad_mu = [q for q in range(1, 201) if c_div(q, 1) != mu(q)]
bad_phi = [q for q in range(1, 201) if c_div(q, q) != phi(q)]
check("S3: c_q(1) = mu(q)  (q <= 200)", not bad_mu, "нарушений=%d" % len(bad_mu))
check("S3: c_q(q) = phi(q) (q <= 200)", not bad_phi, "нарушений=%d" % len(bad_phi))

bad = []
for q in range(1, 201):
    for n in range(0, q):
        if abs(c_div(q, n)) > phi(q):
            bad.append((q, n))
check("S3: |c_q(n)| <= phi(q) (q <= 200)", not bad, "нарушений=%d" % len(bad))

bad = []
for n in range(1, 101):
    for q in range(1, 501):
        if abs(c_div(q, n)) > n:
            bad.append((q, n))
check("S3: |c_q(n)| <= n при фиксированном n (n<=100, q<=500)", not bad,
      "нарушений=%d" % len(bad))

# ----------------------------------------------------------------------------
# S4. Сумма по периоду; eta; нулевой критерий
# ----------------------------------------------------------------------------

hdr("S4. sum_n c_q(n) = 0 (q>1); sum_{d|q} c_d(n) = q*[q|n]; нули")

bad = [(q, sum(c_div(q, n) for n in range(q)))
       for q in range(2, 201)
       if sum(c_div(q, n) for n in range(q)) != 0]
check("S4: sum_{n=0}^{q-1} c_q(n) = 0, q <= 200", not bad, "нарушений=%d" % len(bad))
check("S4: sum_{n=0}^{0} c_1(n) = 1", sum(c_div(1, n) for n in range(1)) == 1)

bad = []
for q in range(1, 61):
    for n in range(0, 2 * q + 1):
        eta = sum(c_div(d, n) for d in divisors(q))
        if eta != (q if n % q == 0 else 0):
            bad.append((q, n, eta))
check("S4: eta_q(n) = sum_{d|q} c_d(n) = q*[q|n]", not bad, "нарушений=%d" % len(bad))

bad = []
cnt_nonzero = 0
for q in range(1, 129):
    for n in range(0, q):
        nz = (c_div(q, n) != 0)
        pred = is_squarefree(q // math.gcd(q, n))
        if nz != pred:
            bad.append((q, n, c_div(q, n)))
        if nz:
            cnt_nonzero += 1
check("S4: c_q(n) != 0  <=>  q/gcd(q,n) бесквадратно (q<=128)",
      not bad, "ненулевых=%d, нарушений=%d" % (cnt_nonzero, len(bad)))
print("      c_q(n)=0 для n in (Z/q)^x: q=p^2 -> нулевое множество = единицы "
      "(подтверждение DR22)")

# ----------------------------------------------------------------------------
# S5. Мультипликативность и ортогональность
# ----------------------------------------------------------------------------

hdr("S5. Мультипликативность по q; ортогональность; sum c_q^2")

bad = []
for q in range(1, 17):
    for r in range(1, 17):
        if math.gcd(q, r) != 1:
            continue
        for n in range(0, 41):
            if c_div(q * r, n) != c_div(q, n) * c_div(r, n):
                bad.append((q, r, n))
check("S5: c_{qr}(n) = c_q(n) c_r(n), (q,r)=1 (q,r<=16)", not bad,
      "нарушений=%d" % len(bad))

bad = []
npairs = 0
for m1 in range(1, 25):
    for m2 in range(1, 25):
        L = m1 * m2 // math.gcd(m1, m2)
        for s in range(1, 6):
            M = L * s
            if M > 120:
                break
            npairs += 1
            acc = sum(c_div(m1, k) * c_div(m2, k) for k in range(1, M + 1))
            pred = M * phi(m1) if m1 == m2 else 0
            if acc != pred:
                bad.append((m1, m2, M, acc, pred))
check("S5: sum_{k<=M} c_{m1}(k)c_{m2}(k) = M*phi(m1)*[m1=m2], lcm | M",
      not bad, "пар=%d, нарушений=%d" % (npairs, len(bad)))

bad = []
npairs = 0
for q in range(1, 25):
    for r in range(1, 25):
        m = q * r // math.gcd(q, r)
        npairs += 1
        s = sum(c_div(q, k) * c_div(r, k) for k in range(1, m + 1))
        pred = m * phi(m) if (q == m and r == m) else 0
        if s != pred:
            bad.append((q, r, m, s, pred))
check("S5: то же через lcm(q,r) (q,r <= 24)", not bad,
      "пар=%d, нарушений=%d" % (npairs, len(bad)))

bad = [q for q in range(1, 201)
       if sum(c_div(q, n) ** 2 for n in range(q)) != q * phi(q)]
check("S5: sum_{n=0}^{q-1} c_q(n)^2 = q*phi(q) (q<=200)", not bad,
      "нарушений=%d" % len(bad))

# ----------------------------------------------------------------------------
# S6. DFT-дуальность
# ----------------------------------------------------------------------------

hdr("S6. DFT: индикатор единиц <-> c_q (точная дуальность)")

maxdev1 = 0.0
maxdev2 = 0.0
for q in range(1, 33):
    ind = [1.0 if math.gcd(n, q) == 1 else 0.0 for n in range(q)]
    for k in range(q):
        F = sum(ind[n] * cmath.exp(-2j * cmath.pi * k * n / q) for n in range(q))
        maxdev1 = max(maxdev1, abs(F - c_div(q, k)))
        G = sum(c_div(q, n) * cmath.exp(-2j * cmath.pi * k * n / q)
                for n in range(q))
        maxdev2 = max(maxdev2, abs(G - q * (1.0 if math.gcd(k, q) == 1 else 0.0)))
check("S6: DFT[1_{(n,q)=1}](k) = c_q(k), q <= 32", maxdev1 < 1e-9,
      "max откл = %.2e" % maxdev1)
check("S6: DFT[c_q](k) = q*1_{(k,q)=1}, q <= 32", maxdev2 < 1e-9,
      "max откл = %.2e" % maxdev2)

c9 = [c_div(9, n) for n in range(9)]
F9 = [sum((1.0 if math.gcd(n, 9) == 1 else 0.0)
          * cmath.exp(-2j * cmath.pi * k * n / 9) for n in range(9))
      for k in range(9)]
print("      q=9: c_9(n) =", [round(z.real) for z in F9])
print("      q=9: c_9 =", c9, "  (цифры 1/7: нули c_9 на {1,2,4,5,7,8}, -3 на {3,6})")

# ----------------------------------------------------------------------------
# S7. Ряды Дирихле, q-ряды, циклотомика, Брауэр-Радемахер, Коген
# ----------------------------------------------------------------------------

hdr("S7a. Ряд Дирихле: sum_{q<=Q} c_q(n)/q^r = sum_{d|n} d^{1-r} A_r(Q/d)")

QMAX = 10 ** 5
MU = [0] * (QMAX + 1)
MU[1] = 1
sieve_comp = bytearray(QMAX + 1)
primes = []
for i in range(2, QMAX + 1):
    if not sieve_comp[i]:
        primes.append(i)
        MU[i] = -1
    for p in primes:
        if i * p > QMAX:
            break
        sieve_comp[i * p] = 1
        if i % p == 0:
            MU[i * p] = 0
            break
        MU[i * p] = -MU[i]

for r in (2, 3):
    A = [0.0] * (QMAX + 1)
    for m in range(1, QMAX + 1):
        A[m] = A[m - 1] + MU[m] / m ** r
    zeta_r = sum(1.0 / m ** r for m in range(1, 10 ** 6))
    maxdev = 0.0
    for n in range(1, 13):
        s = sum(c_div(q, n) / q ** r for q in range(1, QMAX + 1))
        rhs_ident = sum(d ** (1 - r) * A[QMAX // d] for d in divisors(n))
        maxdev = max(maxdev, abs(s - rhs_ident))
        rhs_lim = sum(d ** (1 - r) for d in divisors(n)) / zeta_r
        maxdev = max(maxdev, abs(s - rhs_lim))
    check("S7: r=%d: тождество и предел sigma_{1-r}(n)/zeta(r), Q=10^5" % r,
          maxdev < 1e-4, "max откл = %.2e" % maxdev)

hdr("S7b. q-ряды Рамануджана (Ламберт): sum_q c_q(n) x^q/(1-x^q) = sum_{d|n} d x^d")

for x in (Fraction(1, 2), Fraction(1, 3), Fraction(2, 5)):
    xf = float(x)
    maxdev = 0.0
    for n in range(1, 7):
        s = sum(c_div(q, n) * xf ** q / (1 - xf ** q) for q in range(1, 401))
        rhs = sum(d * xf ** d for d in divisors(n))
        maxdev = max(maxdev, abs(s - rhs))
    check("S7: Ламберт x=%s, n<=6" % x, maxdev < 1e-9,
          "max откл = %.2e" % maxdev)

hdr("S7c. Циклотомический многочлен: sum_n c_q(n) x^{n-1} = Phi_q'(x) prod_{d|q,d<q} Phi_d(x)")

if HAVE_SYMPY:
    x = symbols("x")
    bad = []
    for q in range(1, 37):
        lhs = sum(c_div(q, n) * x ** (n - 1) for n in range(1, q + 1))
        rhs = diff(cyclotomic_poly(q, x), x)
        for d in divisors(q):
            if d != q:
                rhs *= cyclotomic_poly(d, x)
        if expand(lhs - rhs) != 0:
            bad.append(q)
    check("S7: циклотомическое тождество, q <= 36", not bad,
          "нарушений=%d" % len(bad))
else:
    print("sympy НЕ доступен: пропуск S7c")

hdr("S7d. Брауэр-Радемахер и Коген")

bad = []
for n in range(1, 31):
    for k in range(1, 31):
        lhs = sum(Fraction(d, phi(d)) * mu(n // d)
                  for d in divisors(n) if math.gcd(d, k) == 1)
        rhs = Fraction(mu(n) * c_div(n, k), phi(n))
        if lhs != rhs:
            bad.append((n, k))
check("S7: Brauer-Rademacher (n,k <= 30)", not bad, "нарушений=%d" % len(bad))

bad = []
for n in range(1, 31):
    for a in range(0, n + 1):
        lhs = sum(c_div(n, k - a) for k in range(1, n + 1)
                  if math.gcd(k, n) == 1)
        if lhs != mu(n) * c_div(n, a):
            bad.append((n, a))
check("S7: Коген: sum_{k in units} c_n(k-a) = mu(n) c_n(a) (n<=30)", not bad,
      "нарушений=%d" % len(bad))

# ----------------------------------------------------------------------------
# S8. Частичные суммы sum_{q<=Q} c_q(n)/q
# ----------------------------------------------------------------------------

hdr("S8a. Точное тождество: S_n(Q) = sum_{q<=Q} c_q(n)/q = sum_{d|n} M(Q/d), "
    "M(t)=sum_{m<=t} mu(m)/m")

Q500 = 500
Mfrac = [Fraction(0)] * (Q500 + 1)
for m in range(1, Q500 + 1):
    Mfrac[m] = Mfrac[m - 1] + Fraction(MU[m] if m < len(MU) else mu(m), m)

bad = []
for n in range(1, 6):
    acc = Fraction(0)
    for Q in range(1, Q500 + 1):
        acc += Fraction(c_div(Q, n), Q)
        rhs = sum(Mfrac[Q // d] for d in divisors(n))
        if acc != rhs:
            bad.append((n, Q, acc, rhs))
check("S8: S_n(Q) = sum_{d|n} M(Q/d), n<=5, Q<=500 (точно, дроби)", not bad,
      "нарушений=%d" % len(bad))

hdr("S8b. S_n(Q) = sum_{q<=Q} c_q(n)/q при Q = 1..500 (n = 1..5)")

QS = [1, 2, 3, 5, 10, 20, 50, 100, 200, 500]
Sfloat = {n: [] for n in range(1, 6)}
for n in range(1, 6):
    acc = 0.0
    for Q in range(1, Q500 + 1):
        acc += c_div(Q, n) / Q
        Sfloat[n].append(acc)
print("   Q:      " + "".join("%10d" % Q for Q in QS))
for n in range(1, 6):
    print("  n=%d:  " % n + "".join("%10.5f" % Sfloat[n][Q - 1] for Q in QS))

for n in range(1, 6):
    mx = max(abs(v) for v in Sfloat[n])
    arg = max(range(1, Q500 + 1), key=lambda Q: abs(Sfloat[n][Q - 1]))
    print("  n=%d: max|S_n(Q)| = %.5f при Q=%d ; S_n(500) = %.5f"
          % (n, mx, arg, Sfloat[n][-1]))
check("S8: |S_n(500)| < 0.06 для n=1..5 (затухание к 0)",
      all(abs(Sfloat[n][-1]) < 0.06 for n in range(1, 6)),
      "S_n(500) = " + ", ".join("%.5f" % Sfloat[n][-1] for n in range(1, 6)))

hdr("S8c. Скорость затухания: M(t) = sum_{m<=t} mu(m)/m (решето 10^6)")

Nsiev = 10 ** 6
MU2 = [0] * (Nsiev + 1)
MU2[1] = 1
comp = bytearray(Nsiev + 1)
prs = []
for i in range(2, Nsiev + 1):
    if not comp[i]:
        prs.append(i)
        MU2[i] = -1
    for p in prs:
        if i * p > Nsiev:
            break
        comp[i * p] = 1
        if i % p == 0:
            MU2[i * p] = 0
            break
        MU2[i * p] = -MU2[i]

acc = 0.0
marks = {10 ** k: None for k in range(1, 7)}
for m in range(1, Nsiev + 1):
    acc += MU2[m] / m
    if m in marks:
        marks[m] = acc
print("  M(t) при t = 10^k:")
for k in range(1, 7):
    print("    10^%d : %+.6f" % (k, marks[10 ** k]))
check("S8: M(10^6) по модулю < 0.01 (медленная сходимость к 0, PNT)",
      abs(marks[10 ** 6]) < 0.01, "M(10^6) = %+.6f" % marks[10 ** 6])

# ----------------------------------------------------------------------------
# S9. Периоды 1/p
# ----------------------------------------------------------------------------

hdr("S9a. T44: полный рептенд, sum_{i=0}^{p-2} e(n b^i/p) = c_p(n)")

maxdev = 0.0
npairs = 0
for p in [q for q in range(3, 201) if is_prime(q)]:
    for b in range(2, 13):
        if order_mod(b, p) != p - 1:
            continue
        npairs += 1
        T = p - 1
        rem = []
        r = 1
        for _ in range(T):
            rem.append(r)
            r = r * b % p
        for n in range(0, p):
            s = sum(cmath.exp(2j * cmath.pi * n * x / p) for x in rem)
            maxdev = max(maxdev, abs(s - c_div(p, n)))
check("S9: T44 для всех (p,b), p<=200, ord_p(b)=p-1", npairs > 0 and maxdev < 1e-8,
      "пар=%d, max откл = %.2e" % (npairs, maxdev))

hdr("S9b. r_{j+1} = 10 r_j mod p  vs  c_p(10^j):  p=7 (full reptend)")

p, b = 7, 10
T = order_mod(b, p)
r = 1 % p
print("   j |   r_j | c_7(r_j) | c_9(r_j) | цифра d_j = floor(10 r_j / 7)")
digits7 = []
for j in range(T):
    r10 = (b * r)
    d = r10 // p
    digits7.append(d)
    print("  %2d | %5d | %8d | %8d | %d" % (j, r, c_div(p, r), c_div(9, r), d))
    r = r10 % p
check("S9: c_7(10^j) = -1 для всех j (full reptend: нет информации о цифрах)",
      all(c_div(p, (10 ** j % p)) == -1 for j in range(T)),
      "c_7(1)=%d -> все -1 (n != 0 mod 7)" % c_div(p, 1))
print("  цифры 1/7:", digits7, " c_9(digit) =", [c_div(9, d) for d in digits7])

hdr("S9c. Подгрупповые суммы (n-й рептенд): \u03b7(n) = (1/m) sum_j conj(chi_j(n)) tau(chi_j)")

maxdev = 0.0
npairs = 0
for p in [q for q in range(5, 101) if is_prime(q)]:
    g = primitive_root(p)
    L = {}
    v = 1
    for i in range(p - 1):
        L[v] = i
        v = v * g % p
    for b in range(2, 11):
        T = order_mod(b, p)
        if T <= 1 or T == p - 1 or T % 2 == 1:
            continue
        npairs += 1
        m = (p - 1) // T
        rem = []
        r = 1
        for _ in range(T):
            rem.append(r)
            r = r * b % p
        for n in range(1, p):
            eta = sum(cmath.exp(2j * cmath.pi * n * x / p) for x in rem)
            s = 0j
            for j in range(m):
                tau = sum(cmath.exp(2j * cmath.pi * j * L[a] / m)
                          * cmath.exp(2j * cmath.pi * a / p)
                          for a in range(1, p))
                s += cmath.exp(-2j * cmath.pi * j * L[n] / m) * tau
            s /= m
            maxdev = max(maxdev, abs(eta - s))
check("S9: формула Гаусса для подгруппы (p<=100, T чётное, T<p-1)",
      npairs > 0 and maxdev < 1e-7, "пар=%d, max откл = %.2e" % (npairs, maxdev))

hdr("S9d. Midy/Gupta-Sury: блочные суммы цифр = s(p,l) = r(10^d-1), s(p,l)=rp")

bad = []
nchk = 0
for p in [q for q in range(7, 101) if is_prime(q) and q != 2 and q != 5]:
    T = order_mod(10, p)
    digs = []
    r = 1
    for _ in range(T):
        r *= 10
        digs.append(r // p)
        r %= p
    for l in divisors(T):
        if l == 1:
            continue
        d = T // l
        blocks = [int("".join(str(x) for x in digs[i * d:(i + 1) * d]))
                  for i in range(l)]
        s = sum(int("".join(str(x) for x in digs[i * d:(i + 1) * d]))
                for i in range(l))
        nchk += 1
        if s % (10 ** d - 1) != 0:
            bad.append((p, l, "not multiple"))
            continue
        rr = s // (10 ** d - 1)
        # независимо: s(p,l) = сумма элементов подгруппы порядка l
        G = sorted({pow(10, i * d, p) for i in range(l)})
        if sum(G) != rr * p:
            bad.append((p, l, s, rr, sum(G)))
check("S9: Gupta-Sury/Midy: сумма блоков = r(10^d-1), s(p,l)=rp (p<=100)",
      not bad, "проверок=%d, нарушений=%d" % (nchk, len(bad)))

hdr("S9e. Цифры 1/p и c_9: набор цифр vs нули c_9 (DR22-механизм)")
for p in (7, 17, 19):
    T = order_mod(10, p)
    if T != p - 1:
        continue
    digs = []
    r = 1
    for _ in range(T):
        r *= 10
        digs.append(r // p)
        r %= p
    zeros = sum(1 for d in digs if c_div(9, d) == 0)
    print("  p=%2d: цифр=%2d, из них c_9(d)=0: %2d, ненулевых c_9: %2d, набор цифр=%s"
          % (p, len(digs), zeros, len(digs) - zeros, sorted(set(digs))))

# ----------------------------------------------------------------------------
# S10. Мост к X_alt / h(-p): sum_i (-1)^i r_i = -p h(-p)
# ----------------------------------------------------------------------------

hdr("S10. X_alt: sum_i (-1)^i r_i = -p*h(-p) и X_alt = -(b+1)h(-p) "
    "(full reptend b=10, p=3 mod 4)")

rows = []
bad = []
for p in [q for q in range(7, 1001) if is_prime(q) and q % 4 == 3]:
    if order_mod(10, p) != p - 1:
        continue
    T = p - 1
    rem = []
    r = 1
    for _ in range(T):
        rem.append(r)
        r = 10 * r % p
    A = sum((-1) ** i * rem[i] for i in range(T))       # sum (-1)^i r_i
    X = sum((10 * rem[i] // p) * (-1) ** i for i in range(T))  # X_alt
    h = h_minus_dirichlet(p)
    rows.append((p, A, X, h))
    if A != -p * h:
        bad.append((p, "A", A, h))
    if X != -(10 + 1) * h:
        bad.append((p, "X", X, h))
    # X = (b+1)/p * A
    if (10 + 1) * A != p * X:
        bad.append((p, "XA", A, X))
check("S10: A = -p h(-p), X_alt = -(b+1) h(-p), X = (b+1)A/p (p<1000)",
      not bad, "простых=%d, нарушений=%d" % (len(rows), len(bad)))
for p, A, X, h in rows[:8]:
    print("  p=%3d: sum(-1)^i r_i = %+7d, X_alt = %+6d, -p*h(-p) = %+7d, h(-p)=%d"
          % (p, A, X, -p * h, h))

# ----------------------------------------------------------------------------
# Итог
# ----------------------------------------------------------------------------

hdr("ИТОГ")
print("Проверок: %d; провалено: %d" % (NCHECKS[0], len(FAILS)))
for name, det in FAILS:
    print("  FAIL:", name, det)
if not FAILS:
    print("ВСЕ ПРОВЕРКИ ПРОШЛИ.")
sys.exit(0 if not FAILS else 1)
