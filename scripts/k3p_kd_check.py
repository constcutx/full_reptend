#!/usr/bin/env python3
# k3p_kd_check.py - независимая численная сверка ath/lean/k3p_kd.lean
# (K3p = Q(sqrt(-3p)), D = -12p = 4*(-3p)).
#
# Блоки:
# 1) ветвь 2 (НОВАЯ vs k6p): 3p нечётно, 4 | 3p-1, (X-1)^2 = X^2+1 mod 2,
#    единственный двойной корень x = 1 полинома X^2 + 3p mod 2;
# 2) разветвления 3 и p: единственный двойной корень 0 (3|3p, p|3p);
# 3) split/inert q вне {2,3,p}: 2 корня при chi=1, 0 корней при chi=-1;
#    корни ровно {+x, -x}; калибр chi = jacobi(-12p, q) = chi4(q)*(q/3)*(q/p);
# 4) РЕШЁТОЧНЫЕ (HNF) проверки форм: ветвь 2: L<(4,0),(-2,2),(-4s,-2)> == 2Z^2,
#    s=(3p-1)/4 (p2 = (2,omega-1)); ветвь 3: <(9,0),(0,3),(-3p,0)> == 3Z^2
#    (p3 = (3,omega)); ветвь p: <(p^2,0),(0,p),(-3p,0)> == pZ^2 (p_p = (p,omega));
#    split q (корень x): <(q^2,0),(-qx,q),(qx,q),(-3p-x^2,0)> == qZ^2 (p+*p-=(q));
# 5) инерция: Z[omega]/q без делителей нуля (q <= 29) на правдоподобных случаях;
# 6) индексы [Z^2:(q,omega-a)] = q (норма простого над q).
#
# Координаты: x + y*omega <-> (x, y); omega^2 = -3p (базис (1,omega)).


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _egcd(a, b):
    # a, b >= 0; возвращает (g, x, y): x*a + y*b = g = gcd(a,b)
    if b == 0:
        return (a, 1, 0)
    g, x, y = _egcd(b, a % b)
    return (g, y, x - (a // b) * y)


def egcd(a, b):
    if a == 0 and b == 0:
        return (0, 0, 0)
    g, x, y = _egcd(abs(a), abs(b))
    if a < 0:
        x = -x
    if b < 0:
        y = -y
    return (g, x, y)


def lattice_hnf(gens):
    # HNF базис (h11, h12, h22) решётки, порождённой векторами (x, y).
    acc = None
    for (vx, vy) in gens:
        if vy == 0:
            continue
        if acc is None:
            acc = (vx, vy)
            continue
        ax, ay = acc
        g, s, t = egcd(ay, vy)
        assert g > 0 and s * ay + t * vy == g
        acc = (s * ax + t * vx, g)
    if acc is None:
        h11 = 0
        for (vx, vy) in gens:
            h11 = __import__('math').gcd(h11, abs(vx))
        return (h11, 0, 0)
    a, h22 = acc
    xs = []
    for (vx, vy) in gens:
        if vy == 0:
            xs.append(vx)
        else:
            k = vy // h22
            assert k * h22 == vy
            xs.append(vx - k * a)
    h11 = 0
    for x in xs:
        h11 = __import__('math').gcd(h11, abs(x))
    return (h11, a % h22, h22)


def in_lattice(h, w):
    h11, h12, h22 = h
    wx, wy = w
    if h22 == 0:
        return wy == 0 and h11 != 0 and wx % h11 == 0
    if wy % h22 != 0:
        return False
    v = wy // h22
    return (wx - v * h12) % h11 == 0


def eq_lattice(h, q, gens):
    # L == q*Z^2: (qZ^2 <= L) и (L <= qZ^2)
    ok = in_lattice(h, (q, 0)) and in_lattice(h, (0, q))
    for (gx, gy) in gens:
        ok = ok and (gx % q == 0) and (gy % q == 0)
    return ok and h[0] * h[2] == q * q


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def primes_upto(n, cond=None):
    return [p for p in range(2, n + 1) if is_prime(p) and (cond is None or cond(p))]


def roots_mod_q(p, q):
    c = (3 * p) % q
    return [x for x in range(q) if (x * x + c) % q == 0]


# самопроверка решёточного кода на известном примере
assert lattice_hnf([(2, 0), (-1, 1)])[0:3] == (2, 0, 1)
assert eq_lattice(lattice_hnf([(4, 0), (0, 4)]), 4, [(4, 0), (0, 4)])
assert not eq_lattice(lattice_hnf([(4, 0), (0, 2)]), 4, [(4, 0), (0, 2)])

P_LIST = primes_upto(400, lambda p: p % 4 == 3)
Q_LIST = primes_upto(150)

n1 = n2 = n3 = n4 = n46 = n5 = n6 = 0
bad = []

# ---- блок 1: ветвь 2 ----
for p in P_LIST:
    if (3 * p) % 2 != 1:
        bad.append(('branch2-odd', p))
    if (3 * p - 1) % 4 != 0:
        bad.append(('branch2-div4', p))
    r = roots_mod_q(p, 2)
    if r != [1]:
        bad.append(('branch2-roots', p, r))
    for x in (0, 1):
        if ((x - 1) ** 2 - (x * x + 1)) % 2 != 0:
            bad.append(('branch2-poly', p, x))
    n1 += 1

# ---- блок 2: разветвления 3 и p ----
for p in P_LIST:
    r3 = roots_mod_q(p, 3)
    if r3 != [0]:
        bad.append(('ram3', p, r3))
    rp = roots_mod_q(p, p)
    if rp != [0]:
        bad.append(('ramp', p, rp))
    n2 += 2

# ---- блок 3: split/inert + калибр характера ----
for p in P_LIST:
    for q in Q_LIST:
        if q in (2, 3, p):
            continue
        chi = jacobi(-12 * p, q)
        r = roots_mod_q(p, q)
        if chi == 1:
            if len(r) != 2:
                bad.append(('split', p, q, r))
            else:
                x0 = min(r)
                if sorted(r) != sorted([x0, (q - x0) % q]):
                    bad.append(('split-roots', p, q, r))
            n3 += 1
        elif chi == -1:
            if r:
                bad.append(('inert', p, q, r))
            n3 += 1
        else:
            bad.append(('chi0', p, q))
        chi4 = 1 if q % 4 == 1 else -1
        prod = chi4 * jacobi(q, 3) * jacobi(q, p)
        if prod != chi:
            bad.append(('calib', p, q, chi, prod))
        n6 += 1

# ---- блок 4: решёточные формы (p != 3: конвейер исключает p = 3) ----
# контроль исключения: при p = 3 ветвь 3 даёт L = 9Z + 3Zw != 3Z^2
# (3*O != p^2: Z[sqrt(-9)] не максимальный порядок) ----
h3c = lattice_hnf([(9, 0), (0, 3), (-9, 0)])
assert h3c[0:3] == (9, 0, 3) and not eq_lattice(h3c, 3, [(9, 0), (0, 3), (-9, 0)])
print('  контроль p = 3 (исключён): ветвь 3 даёт', h3c[0:3], '!= (3,0,3) - OK')

for p in primes_upto(150, lambda p: p % 4 == 3 and p != 3):
    s = (3 * p - 1) // 4
    # ветвь 2: p2 = (2, omega-1), p2^2 = (4,0),(-2,2),(-4s,-2)
    gens2 = [(4, 0), (-2, 2), (-4 * s, -2)]
    h2 = lattice_hnf(gens2)
    if not eq_lattice(h2, 2, gens2) or h2[0:3] != (2, 0, 2):
        bad.append(('lat-branch2', p, h2))
    # индекс (норма) p2 = 2
    hidx = lattice_hnf([(2, 0), (-1, 1)])
    if hidx[0:3] != (2, 0, 1):
        bad.append(('idx-p2', p, hidx))
    # ветвь 3: p3 = (3, omega), p3^2 = (9,0),(0,3),(-3p,0)
    gens3 = [(9, 0), (0, 3), (-3 * p, 0)]
    h3 = lattice_hnf(gens3)
    if not eq_lattice(h3, 3, gens3) or h3[0:3] != (3, 0, 3):
        bad.append(('lat-branch3', p, h3))
    # ветвь p: p_p = (p, omega), p_p^2 = (p^2,0),(0,p),(-3p,0)
    gensp = [(p * p, 0), (0, p), (-3 * p, 0)]
    hp = lattice_hnf(gensp)
    if not eq_lattice(hp, p, gensp) or hp[0:3] != (p, 0, p):
        bad.append(('lat-branchp', p, hp))
    n4 += 3

# split-формы: q*O = p+ * p- (q вне {2,3,p}, корень x)
for p in P_LIST:
    for q in Q_LIST:
        if q in (2, 3, p):
            continue
        if jacobi(-12 * p, q) != 1:
            continue
        x = min(roots_mod_q(p, q))
        gens = [(q * q, 0), (-q * x, q), (q * x, q), (-3 * p - x * x, 0)]
        h = lattice_hnf(gens)
        if not eq_lattice(h, q, gens) or h[0:3] != (q, 0, q):
            bad.append(('lat-split', p, q, x, h))
        n46 += 1

# ---- блок 5: инерция => Z[omega]/q без делителей нуля ----
for p in primes_upto(120, lambda p: p % 4 == 3 and p != 3):
    for q in primes_upto(29):
        if q in (2, 3, p):
            continue
        if jacobi(-12 * p, q) != -1:
            continue
        elems = [(a, b) for a in range(q) for b in range(q) if (a, b) != (0, 0)]
        domain = True
        for (a, b) in elems:
            for (c, d) in elems:
                ax = (a * c - 3 * p * b * d) % q
                bx = (a * d + b * c) % q
                if ax == 0 and bx == 0:
                    domain = False
                    break
            if not domain:
                break
        if not domain:
            bad.append(('inert-domain', p, q))
        n5 += 1

print('блоки:')
print('  1) ветвь 2 (3p odd, 4 | 3p-1, корень 1, (X-1)^2 = X^2+1 mod 2):', n1)
print('  2) разветвления 3/p (единственный двойной корень 0):', n2)
print('  3) split/inert q вне {2,3,p} (2 корня +/-x / 0 корней):', n3)
print('  4) решёточные формы ветвь 2/3/p (p^2 == q*Z^2):', n4)
print('  4b) split-формы p+*p- == q*Z^2:', n46)
print('  5) инерция: Z[omega]/q без делителей нуля (q <= 29):', n5)
print('  6) калибр chi == jacobi(-12p, q):', n6)
print('расхождений:', len(bad))
if bad:
    for b in bad[:20]:
        print('  BAD:', b)
    raise SystemExit(1)
print('ВСЁ СОГЛАСОВАНО')
