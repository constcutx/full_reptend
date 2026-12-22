#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
murty_thangadurai_check.py
==========================
Численная проверка теорем Murty–Thangadurai (MT) и сверка с нашими
machine-checked результатами (ath/lean).

Источник: M. Ram Murty, R. Thangadurai, «The class number of Q(sqrt(-p)) and
digits of 1/p», Proc. Amer. Math. Soc. 139 (2011), no. 4, 1277-1289,
S 0002-9939(2010)10560-9 (конвертированный текст: ath/docs/papers/thanga5.txt).

Обозначения (как в статье): p — простое, r | (p-1), g — основание с
ord_p(g) = (p-1)/r, d := (p-1)/r,
  1/p = sum_{k>=1} x_k / g^k,   0 <= x_k <= g-1   (цифры g-ичного разложения),
  chi — характер mod p порядка r,  B_{1,chi} = (1/p) sum_{k=1}^{p-1} chi(k) k,
  h_(p) = -(1/p) sum_{a=1}^{p-1} (a/p) a   (= h(-p) при p == 3 mod 4).

Главные утверждения MT (точные формулировки — в murty_thangadurai_check.md):
  * Lemma 1:  x_k = (g * g_{k-1} - g_k)/p,  g_k == g^k (mod p), 1 <= g_k < p.
  * Thm 1 (chi нечётного порядка r):
      sum_{i=1}^{d} x_i = ((g-1)/2)*d + ((g-1)/r) * sum_{chi^r=1, chi odd} B_{1,chi}.
  * Cor 1 (g = 3):  -sum_{chi^r=1, chi odd} B_{1,chi} = (r/2) sum_{i=1}^{d} (1 - x_i).
  * Cor 2 (r = 2, ord_p(g) = (p-1)/2):
      sum_{i=1}^{(p-1)/2} x_i = ((g-1)/2)*((p-1)/2 - h(-p))   [= Girstmair, Satz 11].
  * Thm 2 / Thm 3 (equidistribution подгрупп H_n c (Z/n Z)^*):
      |H_n|/sqrt(n) -> inf  (или |H_n| > n^eps по Бургену) влечёт set-
      equidistributed {h/n : h in H_n} относительно меры Лебега.
  * Cor 3 (условный критерий через L(1-m, chi)), §5 (моменты sum x_i^2,
      суммы Вороного sum chi(k){k/p}{g k/p}).

ЭКВИВАЛЕНТНАЯ ЭЛЕМЕНТАРНАЯ ФОРМА Thm 1 (наш разбор, используется в P1):
      sum_{i=1}^{d} x_i = (g-1) * (sum_{k in K} k) / p,   K = <g> = r-е степени,
  т.к. sum_{chi^r=1, chi odd} B_{1,chi} = (r/p) sum_{k in K} k - (p-1)/2 (проверка P2).

Численные проверки этого файла:
  P0  h_(p) (сумма Дирихле) vs наша таблица ath/research/hminus_table.md
      (154 простых p == 3 mod 4, p < 2000) + контроль приведёнными формами;
  P1  Thm 1 (общий r, эквивалентная форма), Cor 2 (r = 2) и чётный случай
      (средняя цифра (g-1)/2): все p < 2000;
  P2  sum_{chi^r=1, chi odd} B_{1,chi} = (r/p) sum_{k in K} k - (p-1)/2
      (явные комплексные характеры, прямое суммирование B_{1,chi} по определению);
  P3  Girstmair (введение MT) / наша Lean-теорема xac_main: полный период
      (ord_p(g) = p-1, p == 3 mod 4):  sum_i (-1)^i d_i = -(g+1) h_(p)  (+ Миди);
  P4  Thm 2/3: точное тождество  (1/|H|) sum_{h in H} B_m(h/n)
        = (1/(phi(n) n^{m-1})) sum_{chi in H^} B_{m,chi}   (m = 1,2,3);
  P5  Thm 2/3: количественная скорость  |mean B_m| <= C(m) sqrt(n)/|H|
      (эмпирическая константа) и KS-расстояние равномерности для H = QR.

Запуск:  python3 ath/research/murty_thangadurai_check.py
"""
import cmath
import math
import time
from pathlib import Path

T_START = time.time()
HERE = Path(__file__).resolve().parent


def log(msg=""):
    print(msg, flush=True)


def stamp():
    return "[%6.1f s]" % (time.time() - T_START)


# ======================================================================
# 0. УТИЛИТЫ
# ======================================================================
def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    if n >= 0:
        sieve[0] = 0
    if n >= 1:
        sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i:n + 1:i] = bytearray((n - i * i) // i + 1)
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def euler_phi(n):
    res = n
    for q in factorize(n):
        res = res // q * (q - 1)
    return res


def order_of(a, n, fac=None, gorder=None):
    """Порядок a в (Z/nZ)^*; gorder — порядок группы (по умолчанию gorder = n),
    fac — факторизация gorder (по умолчанию — factorize(gorder))."""
    if gorder is None:
        gorder = n
    if fac is None:
        fac = factorize(gorder)
    o = gorder
    for q in fac:
        while o % q == 0 and pow(a, o // q, n) == 1:
            o //= q
    return o


def primitive_root(p, fac=None):
    if fac is None:
        fac = factorize(p - 1)
    for g in range(2, p):
        if order_of(g, p, fac, p - 1) == p - 1:
            return g
    return None


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def h_minus(p):
    """h(-p) = -(1/p) sum_{a=1}^{p-1} (a/p) a   (p == 3 mod 4, p >= 7)."""
    s = sum(a * legendre(a, p) for a in range(1, p))
    assert s % p == 0, "p = %d: sum = %d" % (p, s)
    return -s // p


def class_number_forms(D):
    """Независимый алгоритм: число приведённых форм дискриминанта D < 0."""
    nD = -D
    h = 0
    a = 1
    while 3 * a * a <= nD:
        for b in range(-a, a + 1):
            if (b * b + nD) % (4 * a) == 0:
                c = (b * b + nD) // (4 * a)
                if c >= a and math.gcd(math.gcd(a, b), c) == 1:
                    if not (b < 0 and (abs(b) == a or a == c)):
                        h += 1
        a += 1
    return h


def digit_sum(p, g, d):
    """sum_{i=1}^{d} x_i — цифры периода 1/p по основанию g (d = ord_p(g))."""
    r = 1
    s = 0
    for _ in range(d):
        t = g * r
        x = t // p
        s += x
        r = t - x * p
    assert r == 1, "период не замкнулся: p=%d g=%d d=%d" % (p, g, d)
    return s


def period_digits(p, g, d):
    r = 1
    ds = []
    for _ in range(d):
        t = g * r
        x = t // p
        ds.append(x)
        r = t - x * p
    assert r == 1
    return ds


def subgroup_by_generator(p, g, d):
    K = []
    x = 1
    for _ in range(d):
        K.append(x)
        x = x * g % p
    return K


def parse_hminus_table(path):
    """| p | h |  из ath/research/hminus_table.md."""
    ref = {}
    pth = Path(path)
    if not pth.exists():
        return ref
    for line in pth.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        # строки основной таблицы: | p | h | p mod 8 | L1 | delta | ok |
        if len(cells) != 6 or cells[5] not in ("✓", "ok"):
            continue
        try:
            p, h = int(cells[0]), int(cells[1])
            int(cells[2])
        except ValueError:
            continue
        ref[p] = h
    return ref


# Бернулли-полиномы B_m(x), m = 1, 2, 3 (в статье B_1(x) = x - 1/2)
BERN = {
    1: lambda x: x - 0.5,
    2: lambda x: x * x - x + 1.0 / 6.0,
    3: lambda x: x ** 3 - 1.5 * x * x + 0.5 * x,
}


# ======================================================================
# P0. h_(p): сумма Дирихле vs наша таблица
# ======================================================================
def check_P0(limit=2000):
    log("=" * 74)
    log("P0. h_(p) = -(1/p) sum (a/p) a  vs наша таблица hminus_table.md")
    log("=" * 74)
    ref = parse_hminus_table(HERE / "hminus_table.md")
    ps = [p for p in primes_upto(limit - 1) if p % 4 == 3 and p >= 7]
    mismatch = []
    for p in ps:
        h = h_minus(p)
        if p in ref and ref[p] != h:
            mismatch.append((p, h, ref[p]))
    # независимый контроль: приведённые формы (для p < 500)
    form_bad = []
    ns = 0
    for p in ps:
        if p < 500:
            ns += 1
            if class_number_forms(-p) != h_minus(p):
                form_bad.append(p)
    log("  простых p == 3 mod 4,  7 <= p < %d: %d" % (limit, len(ps)))
    log("  значений в нашей таблице hminus_table.md: %d" % len(ref))
    log("  расхождений с таблицей: %d %s" % (len(mismatch), mismatch[:5]))
    log("  контроль приведёнными формами (p < 500, %d шт): расхождений %d %s"
        % (ns, len(form_bad), form_bad[:5]))
    log("  max h_(p) при p < %d: %d (p = %d)"
        % (limit, max(h_minus(p) for p in ps), max(ps, key=h_minus)))
    log("  %s" % stamp())
    return len(ps), len(mismatch), len(form_bad)


# ======================================================================
# P1. Theorem 1 (общий r) + Cor 2 + чётный случай (средняя цифра)
# ======================================================================
def check_P1(limit=2000, d_all=100, sample=30, cor2_all=True):
    log()
    log("=" * 74)
    log("P1. MT Theorem 1:  sum_{i=1}^{d} x_i = (g-1)*(sum_{k in K} k)/p,  K = <g>")
    log("    (эквивалентная форма; r = (p-1)/d, d = ord_p(g), g: 2..p-1)")
    log("    + Cor 2 (r = 2): sum = ((g-1)/2)((p-1)/2 - h)  [Girstmair Satz 11]")
    log("    + чётный случай (chi чётны, d чётно): средняя цифра = (g-1)/2")
    log("=" * 74)
    primes = primes_upto(limit - 1)
    n_gen = 0          # проверок общей формы (d может быть любым)
    bad_gen = []
    n_cor2 = 0
    bad_cor2 = []
    n_even = 0
    bad_even = []
    n_odd = 0          # случаев нечётного chi (d нечётно) — собственно Thm 1
    n_p = 0
    n_g3 = 0           # случаев, где тестировался g = 3 (для Cor 1)
    n_g3_ok = 0
    examples = []
    for p in primes:
        n_p += 1
        h = h_minus(p) if p % 4 == 3 and p >= 7 else None
        fac = factorize(p - 1)
        by_order = {}
        for g in range(2, p):
            o = order_of(g, p, fac, p - 1)
            by_order.setdefault(o, []).append(g)
        for d in sorted(by_order):
            if d < 3:
                continue
            gs = by_order[d]
            is_cor2 = (h is not None and d == (p - 1) // 2 and d % 2 == 1)
            if d <= d_all or (cor2_all and is_cor2):
                sel = gs
            else:
                sel = gs[:sample]
            K = subgroup_by_generator(p, gs[0], d)
            assert len(set(K)) == d
            sumK = sum(K)
            # r-е степени = <g> = K: контроль
            r = (p - 1) // d
            assert set(pow(a, r, p) for a in range(1, p)) == set(K)
            for g in sel:
                S = digit_sum(p, g, d)
                n_gen += 1
                # общая (телескопическая) форма: S = (g-1) sumK / p
                if S * p != (g - 1) * sumK:
                    bad_gen.append((p, d, g, S, (g - 1) * sumK // p))
                if d % 2 == 1:
                    n_odd += 1
                else:
                    n_even += 1
                    if 2 * S != (g - 1) * d:
                        bad_even.append((p, d, g, S))
                if g == 3:
                    n_g3 += 1
                    # Cor 1: -sum B = (r/2)(d - S),  -sum B = (p-1)/2 - r sumK/p
                    if 2 * ((p - 1) // 2 - (r * sumK) // p) == r * (d - S):
                        n_g3_ok += 1
                if is_cor2:
                    n_cor2 += 1
                    if 2 * S != (g - 1) * (d - h):
                        bad_cor2.append((p, g, S, h))
                    if len(examples) < 6:
                        examples.append((p, d, g, S, sumK, h,
                                         ((g - 1) * (d - h)) // 2))
    log("  простых p < %d: %d;  проверок общей формы (p, d, g): %d" %
        (limit, n_p, n_gen))
    log("    из них d нечётно (chi нечётны; собственно Thm 1): %d" % n_odd)
    log("    d чётно (chi чётны; средняя цифра): %d" % n_even)
    log("  нарушений общей формы: %d %s" % (len(bad_gen), bad_gen[:4]))
    log("  нарушений чётного случая (средняя цифра (g-1)/2): %d %s"
        % (len(bad_even), bad_even[:4]))
    log("  Cor 2 (r = 2, ord_p(g) = (p-1)/2): проверок %d, нарушений %d %s"
        % (n_cor2, len(bad_cor2), bad_cor2[:4]))
    log("  случаи g = 3 (Cor 1): %d, перепроверок Cor 1: %d" % (n_g3, n_g3_ok))
    log("  примеры (p, d, g, S, sum_K, h, ((g-1)/2)(d-h)):")
    for row in examples:
        log("    p=%-5d d=%-4d g=%-3d S=%-6d sum_K=%-8d h=%-3d rhs=%-6d"
            % row)
    log("  %s" % stamp())
    return dict(n_gen=n_gen, bad=len(bad_gen), n_cor2=n_cor2,
                bad_cor2=len(bad_cor2), n_even=n_even, bad_even=len(bad_even),
                n_odd=n_odd, n_g3=n_g3, n_g3_ok=n_g3_ok)


# ======================================================================
# P2. Тождество для обобщённых чисел Бернулли (прямое определение)
# ======================================================================
def check_P2(limit=300):
    log()
    log("=" * 74)
    log("P2. sum_{chi^r=1, chi odd} B_{1,chi} = (r/p) sum_{k in K} k - (p-1)/2")
    log("    (chi порядка r строится по первообразному корню; B_{1,chi}")
    log("     суммируется по определению (1/p) sum chi(k) k);")
    log("    + мост Thm1 -> Thm2 (m=1): mean_{h in H} B_1(h/p) =")
    log("      (sum_{chi in H^, chi odd} B_{1,chi})/(p-1),  H = r-е степени")
    log("=" * 74)
    n_odd = 0
    n_bridge = 0
    n_even = 0
    worst = 0.0
    worst_case = None
    bad = []
    for p in primes_upto(limit - 1):
        if p < 5:
            continue
        fac = factorize(p - 1)
        g0 = primitive_root(p, fac)
        # таблица дискретных логарифмов
        ind = {}
        x = 1
        for i in range(p - 1):
            ind[x] = i
            x = x * g0 % p
        for r in sorted(q for q in range(2, p - 1) if (p - 1) % q == 0):
            d = (p - 1) // r
            if d < 2:
                continue
            K = [a for a in range(1, p) if ind[a] % r == 0]
            assert len(K) == d
            sumK = sum(K)
            mean1 = sum(k / p - 0.5 for k in K) / d      # mean B_1 по H
            if d % 2 == 1:
                # все характеры порядка r нечётны -> сумма по нечётным i
                chi = [0.0 + 0.0j] * p
                for a in range(1, p):
                    chi[a] = cmath.exp(2j * math.pi * (ind[a] % r) / r)
                assert abs(chi[p - 1] + 1.0) < 1e-9, (p, r)   # chi(-1) = -1
                Bsum = 0.0 + 0.0j
                for k in range(1, p):
                    s = 0.0 + 0.0j
                    for i in range(1, r, 2):
                        s += chi[k] ** i
                    Bsum += k * s / p
                target = r * sumK / p - (p - 1) / 2.0
                err = abs(Bsum - target)
                if err > worst:
                    worst, worst_case = err, (p, r, Bsum, target)
                if err > 1e-7 or abs(Bsum.imag) > 1e-7:
                    bad.append((p, r, Bsum, target))
                n_odd += 1
                if abs(mean1 - Bsum.real / (p - 1)) > 1e-9:
                    bad.append(("bridge", p, r, mean1, Bsum.real / (p - 1)))
                n_bridge += 1
            else:
                # все характеры порядка r чётны: sum_{chi odd} B = 0
                if abs(mean1) > 1e-12:
                    bad.append(("even", p, r, mean1))
                n_even += 1
    log("  проверок тождества Бернулли (p < %d, d нечётно): %d" % (limit, n_odd))
    log("  проверок моста Thm1 -> Thm2 (m=1): %d (+ %d чётных случаев: mean = 0)"
        % (n_bridge, n_even))
    log("  нарушений: %d %s" % (len(bad), bad[:3]))
    log("  max |sum B_{1,chi} - ((r/p) sum_K k - (p-1)/2)| = %.3e" % worst)
    if worst_case:
        p, r, B, t = worst_case
        log("    (худший случай p=%d, r=%d: %.10f vs %.10f)" % (p, r, B.real, t))
    log("  %s" % stamp())
    return n_odd, len(bad), worst


# ======================================================================
# P3. Girstmair (введение MT) / наша Lean-теорема xac_main: полный период
# ======================================================================
def check_P3(limit=2000, all_below=500, sample=12):
    log()
    log("=" * 74)
    log("P3. Полный период (g — первообразный корень, p == 3 mod 4, p >= 7):")
    log("    X := sum_i (-1)^i d_i = -(g+1) h_(p)   [Girstmair AMM 1994;")
    log("    = наша Lean-теорема XAltConvolve.xac_main / GirstmairDemo.gd_general]")
    log("    + Миди: d_{i+m} + d_i = g-1,  m = (p-1)/2")
    log("=" * 74)
    n = 0
    bad = []
    midy_bad = 0
    bad_digit_sum = 0
    np_ = 0
    examples = []
    for p in [q for q in primes_upto(limit - 1) if q % 4 == 3 and q >= 7]:
        np_ += 1
        h = h_minus(p)
        fac = factorize(p - 1)
        roots = [g for g in range(2, p) if order_of(g, p, fac, p - 1) == p - 1]
        if p > all_below and len(roots) > sample:
            roots = roots[:sample]
        for g in roots:
            ds = period_digits(p, g, p - 1)
            if sum(ds) != (g - 1) * (p - 1) // 2:
                bad_digit_sum += 1
            X = sum((-1) ** i * ds[i] for i in range(p - 1))
            if abs(X + (g + 1) * h) > 1e-9:
                bad.append((p, g, X, -(g + 1) * h))
            m = (p - 1) // 2
            if not all(ds[m + i] + ds[i] == g - 1 for i in range(m)):
                midy_bad += 1
            n += 1
            if len(examples) < 6:
                examples.append((p, g, X, h))
    log("  простых p == 3 mod 4, p < %d: %d" % (limit, np_))
    log("  проверок (p, g): %d;  нарушений X = -(g+1)h: %d %s"
        % (n, len(bad), bad[:4]))
    log("  нарушений суммы всех цифр периода ((g-1)(p-1)/2): %d"
        % bad_digit_sum)
    log("  нарушений Миди: %d" % midy_bad)
    log("  примеры (p, g, X, h_(p)):")
    for p, g, X, h in examples:
        log("    p=%-5d g=%-3d X=%-6d h_(p)=%-4d -(g+1)h=%-6d"
            % (p, g, X, h, -(g + 1) * h))
    log("  %s" % stamp())
    return n, len(bad), midy_bad, bad_digit_sum


# ======================================================================
# P4. Theorem 2/3: точное тождество Бернулли-моментов
# ======================================================================
def check_P4(prime_limit=160, powers=(9, 25, 27, 49, 121)):
    log()
    log("=" * 74)
    log("P4. MT Thm 2/3, точное тождество (ядро доказательства):")
    log("    (1/|H|) sum_{h in H} B_m(h/n) = (1/(phi(n) n^{m-1})) sum_{chi in H^} B_{m,chi},")
    log("    B_{m,chi} = n^{m-1} sum_a chi(a) B_m(a/n),   m = 1,2,3")
    log("=" * 74)
    n_ok = 0
    n_bad = []
    worst = 0.0
    # --- (a) простые n = p (характеры через дискретный логарифм) ---
    for p in [q for q in primes_upto(prime_limit - 1) if q >= 5]:
        g0 = primitive_root(p)
        ind = {}
        x = 1
        for i in range(p - 1):
            ind[x] = i
            x = x * g0 % p
        for r in sorted(q for q in range(2, p) if (p - 1) % q == 0):
            d = (p - 1) // r
            if d < 2:
                continue
            H = [a for a in range(1, p) if ind[a] % r == 0]   # r-е степени
            assert len(H) == d
            # H^ = {chi_j : j = m*d, m = 0..r-1}
            for m in (1, 2, 3):
                lhs = sum(BERN[m](h / p) for h in H) / d
                rhs = 0.0 + 0.0j
                for mm in range(r):
                    j = mm * d
                    s = 0.0 + 0.0j
                    for a in range(1, p):
                        s += cmath.exp(2j * math.pi * j * ind[a] / (p - 1)) \
                            * BERN[m](a / p)
                    rhs += s
                rhs /= (p - 1)
                err = abs(lhs - rhs)
                worst = max(worst, err)
                if err > 1e-8:
                    n_bad.append((p, r, m, lhs, rhs))
                else:
                    n_ok += 1
    # --- (b) нечётные степени простых n = q^k (циклическая группа единиц) ---
    n_pow = 0
    for n in powers:
        # первообразный корень mod n
        phi = euler_phi(n)
        g0 = None
        for a in range(2, n):
            if math.gcd(a, n) == 1 and order_of(a, n, None, phi) == phi:
                g0 = a
                break
        if g0 is None:
            log("  [пропуск] mod %d группа единиц не циклическая" % n)
            continue
        ind = {}
        x = 1
        for i in range(phi):
            ind[x] = i
            x = x * g0 % n
        units = sorted(ind)
        for r in sorted(q for q in range(2, phi + 1) if phi % q == 0):
            d = phi // r
            if d < 2:
                continue
            H = [a for a in units if ind[a] % r == 0]
            assert len(H) == d
            for m in (1, 2, 3):
                lhs = sum(BERN[m](h / n) for h in H) / d
                rhs = 0.0 + 0.0j
                for mm in range(r):
                    j = mm * d
                    s = 0.0 + 0.0j
                    for a in units:
                        s += cmath.exp(2j * math.pi * j * ind[a] / phi) \
                            * BERN[m](a / n)
                    rhs += s
                rhs /= phi
                err = abs(lhs - rhs)
                worst = max(worst, err)
                if err > 1e-8:
                    n_bad.append((n, r, m, lhs, rhs))
                else:
                    n_ok += 1
                n_pow += 1
    log("  проверок тождества (простые n <= %d + степени %s): %d (из них"
        % (prime_limit, list(powers), n_ok + len(n_bad)))
    log("    для n = q^k: %d)" % n_pow)
    log("  нарушений: %d %s" % (len(n_bad), n_bad[:3]))
    log("  max |LHS - RHS| = %.3e (порог 1e-8)" % worst)
    log("  %s" % stamp())
    return n_ok + len(n_bad), len(n_bad), worst


# ======================================================================
# P5. Thm 2/3: количественная скорость + KS-равномерность
# ======================================================================
def ks_distance(H, n):
    Hs = sorted(H)
    d = len(Hs)
    D = 0.0
    for k, h in enumerate(Hs):
        D = max(D, abs((k + 1) / d - h / n), abs(k / d - h / n))
    return D


def check_P5(limit=2000, ks_limits=(100, 1000, 10000, 100000, 1000000)):
    log()
    log("=" * 74)
    log("P5. MT Thm 2/3: скорость  |mean B_m| <= C(m) sqrt(n)/|H|  и KS-расстояние")
    log("=" * 74)
    # --- (a) H = QR, p == 3 mod 4: mean B_1 = -h_(p)/(p-1) (точное тождество) ---
    n_qr = 0
    bad_qr = []
    for p in [q for q in primes_upto(limit - 1) if q % 4 == 3 and q >= 7]:
        h = h_minus(p)
        H = [a for a in range(1, p) if legendre(a, p) == 1]
        mean1 = sum(x / p - 0.5 for x in H) / len(H)
        n_qr += 1
        if abs(mean1 + h / (p - 1)) > 1e-12:
            bad_qr.append((p, mean1, -h / (p - 1)))
    log("  (a) H = QR, p == 3 mod 4, p < %d: mean B_1 = -h_(p)/(p-1) —"
        % limit)
    log("      проверок %d, нарушений %d %s" % (n_qr, len(bad_qr), bad_qr[:3]))

    # --- (b) эмпирическая константа C(m): max |mean|*|H|/sqrt(p) ---
    cmax = {1: 0.0, 2: 0.0, 3: 0.0}
    cmax_case = {}
    n_cases = 0
    n_small = 0
    for p in [q for q in primes_upto(limit - 1) if q % 4 == 3 and q >= 7]:
        fac = factorize(p - 1)
        for r in sorted(q for q in range(2, p) if (p - 1) % q == 0):
            d = (p - 1) // r
            if d < 2:
                continue
            K = subgroup_by_generator(p, pow(primitive_root(p, fac), r, p), d)
            if (p - 1) % r == 0:
                assert len(set(K)) == d
            if d < 2 * math.sqrt(p):
                n_small += 1
                continue
            n_cases += 1
            for m in (1, 2, 3):
                mean = abs(sum(BERN[m](k / p) for k in K) / d)
                val = mean * d / math.sqrt(p)
                if val > cmax[m]:
                    cmax[m] = val
                    cmax_case[m] = (p, r, d, mean)
    log("  (b) все подгруппы H (индекса r), |H| = d >= 2*sqrt(p), p < %d:" % limit)
    log("      случаев %d (отброшено как малые |H| < 2 sqrt(p): %d)"
        % (n_cases, n_small))
    for m in (1, 2, 3):
        log("      C(%d) >= max |mean B_%d|*|H|/sqrt(p) = %.4f   %s"
            % (m, m, cmax[m], cmax_case.get(m)))

    # --- (c) KS-расстояние равномерности {h/n} для H = QR при росте p ---
    log("  (c) KS-расстояние D({h/p : h in H}) для H = QR (|H| ~ p/2):")
    log("      %-9s %-9s %-12s %-9s %-9s %-9s %-9s"
        % ("p", "p mod 4", "|H|", "D_KS", "D_KS*sqrt(p)", "mean B_2", "mean B_3"))
    for lim in ks_limits:
        for cls in (1, 3):
            p = 0
            cand = lim - 1
            while cand > 3:
                if cand % 4 == cls and all(cand % f for f in range(2, int(cand ** 0.5) + 1)):
                    p = cand
                    break
                cand -= 1
            if p == 0:
                continue
            g0 = primitive_root(p)
            q = pow(g0, 2, p)
            H = subgroup_by_generator(p, q, (p - 1) // 2)
            assert len(set(H)) == (p - 1) // 2
            D = ks_distance(H, p)
            mean2 = sum(BERN[2](h / p) for h in H) / len(H)
            mean3 = sum(BERN[3](h / p) for h in H) / len(H)
            log("      %-9d %-9d %-12d %-9.2e %-9.3f %-+9.2e %-+9.2e"
                % (p, cls, len(H), D, D * math.sqrt(p), mean2, mean3))
    log("  %s" % stamp())
    return n_qr, len(bad_qr)


# ======================================================================
def check_P6(ps=(10007, 100003, 1000003), n_g=3):
    log()
    log("=" * 74)
    log("P6. Крупные p (контроль, что тождества — не артефакт малых p):")
    log("    Cor 2 (r = 2, ord_p(g) = (p-1)/2) и полный период X = -(g+1)h_(p)")
    log("=" * 74)
    n1 = 0
    bad1 = []
    n2 = 0
    bad2 = []
    for p in ps:
        if p % 4 != 3:
            continue
        if not all(p % f for f in range(2, int(p ** 0.5) + 1)):
            continue
        h = h_minus(p)
        fac = factorize(p - 1)
        d = (p - 1) // 2
        sumK = sum(a for a in range(1, p) if legendre(a, p) == 1)
        gs = []
        for g in range(2, p):
            if order_of(g, p, fac, p - 1) == d:
                gs.append(g)
                if len(gs) >= n_g:
                    break
        for g in gs:
            S = digit_sum(p, g, d)
            n1 += 1
            if 2 * S != (g - 1) * (d - h) or S * p != (g - 1) * sumK:
                bad1.append((p, g, S, h))
        g1 = primitive_root(p, fac)
        ds = period_digits(p, g1, p - 1)
        X = sum((-1) ** i * ds[i] for i in range(p - 1))
        n2 += 1
        if X != -(g1 + 1) * h:
            bad2.append((p, g1, X, h))
        log("  p = %-8d h = %-4d  Cor 2: g = %-8s  X(g=%d) = %d = -(g+1)h"
            % (p, h, str(gs), g1, X))
    log("  Cor 2: проверок %d, нарушений %d %s" % (n1, len(bad1), bad1[:3]))
    log("  полный период: проверок %d, нарушений %d %s" % (n2, len(bad2), bad2[:3]))
    log("  %s" % stamp())
    return n1 + n2, len(bad1) + len(bad2)


def main():
    log("#" * 74)
    log("# murty_thangadurai_check.py — проверка Murty–Thangadurai (Proc. AMS 139(4), 2011)")
    log("#" * 74)
    p0 = check_P0(2000)
    p1 = check_P1(2000)
    p2 = check_P2(300)
    p3 = check_P3(2000)
    p4 = check_P4()
    p5 = check_P5()
    p6 = check_P6()
    log()
    log("#" * 74)
    log("# ИТОГ")
    log("#" * 74)
    log("P0: p == 3 mod 4, p < 2000: %d; расхождений с таблицей %d; форм %d"
        % p0)
    log("P1: общая форма: %d проверок, %d нарушений; Cor 2: %d проверок,"
        " %d нарушений" % (p1["n_gen"], p1["bad"], p1["n_cor2"], p1["bad_cor2"]))
    log("    чётный случай (средняя цифра): %d проверок, %d нарушений;"
        " d нечётно: %d" % (p1["n_even"], p1["bad_even"], p1["n_odd"]))
    log("P2: бернулли-тождество: %d проверок, %d нарушений, max err %.2e" % p2)
    log("P3: полный период: %d проверок, %d нарушений, Миди %d, сумма цифр %d"
        % p3)
    log("P4: тождество моментов: %d проверок, %d нарушений, max err %.2e" % p4)
    log("P5: mean B_1(QR) = -h/(p-1): %d проверок, %d нарушений" % p5)
    log("P6: крупные p: %d проверок, %d нарушений" % p6)
    log("#" * 74)
    log("Готово за %.1f s" % (time.time() - T_START))


if __name__ == "__main__":
    main()
