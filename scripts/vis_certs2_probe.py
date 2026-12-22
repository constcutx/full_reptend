#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""vis_certs2_probe.py — числовая разведка для листа vis_certs2 (14.09.2026).

Независимые перепроверки всех чисел, которые войдут в ассерты vis_certs.py (v2).
Запуск: python3 ath/research/vis_certs2_probe.py
"""
import math

def is_square(n):
    if n < 0:
        return False, 0
    r = math.isqrt(n)
    return r * r == n, r

def kron(a, n):
    """Символ Кронекера (a/n), n != 0."""
    if n == 0:
        return 1 if a in (1, -1) else 0
    a %= n
    out = 1
    if n < 0:
        n = -n
        if a < 0:
            out = -out
    # n > 0 теперь
    while True:
        if a == 0:
            return out if n == 1 else 0
        if n == 1:
            return out
        t = 0
        while a % 2 == 0:
            a //= 2
            t += 1
        if t % 2 == 1:
            r = n % 8
            if r in (3, 5):
                out = -out
        # квадратичная взаимность
        if a % 4 == 3 and n % 4 == 3:
            out = -out
        a, n = n % a, a
        # a > 0 теперь (n % a < a)

def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def h_neg(D):
    """h(-D): число приведённых положительных форм b^2-4ac=-D."""
    n = 0
    a = 1
    while 3 * a * a <= D:
        for b in range(-a + 1, a + 1):
            if (b * b + D) % (4 * a) == 0 and (b * b + D) // (4 * a) >= a:
                n += 1
        a += 1
    return n

print("=" * 70)
print("1) K6p: S6(p), h(-24p)")

def chi24p(a, p):
    """χ_{-24p}(a) = χ_4 * χ_8 * χ_3 * χ_p (произведение характеров)."""
    if a % 2 == 0:
        return 0
    x4 = 1 if a % 4 == 1 else -1
    x8 = 1 if a % 8 in (1, 7) else -1
    x3 = 0 if a % 3 == 0 else (1 if a % 3 == 1 else -1)
    xp = legendre(a, p)
    return x4 * x8 * x3 * xp

for p in (7, 11, 19, 23, 71):
    D = 24 * p
    S6 = sum(chi24p(a, p) * a for a in range(D))
    h = h_neg(D)
    ok = (S6 == -D * h)
    print(f"p={p:3d} S6={S6:8d}  h(-{D})={h}  -S6/(24p)={-S6//D}  ok={ok}")

print("=" * 70)
print("2) RDS: P=17 (b=3), P=7 (b=3)")
for P, b in ((17, 3), (7, 3)):
    S = [(i, pow(b, i, P)) for i in range(P - 1)]
    negS = set(((-i) % (P - 1), (-r) % P) for i, r in S)
    ov = sorted(set(S) & negS)
    d = len(S) + len(negS) - len(ov)
    print(f"P={P}: |S|={len(S)} ov={ov} |ov|={len(ov)} d={d}")
print("2√17+2 <=", 2 * math.sqrt(17) + 2, "2√29 =", 2 * math.sqrt(29))
print("2√7  <=", 2 * math.sqrt(7), " 2√11 =", 2 * math.sqrt(11))

print("=" * 70)
print("3) V13: 9-симметрия")
N = 999999
def per_digits(D, n, T=6):
    out = set()
    r = n % D
    for _ in range(T):
        out.add((10 * r) // D)
        r = (10 * r) % D
    return out
def nine_sym(S):
    return all(9 - d in S for d in S)
divs = sorted(d for d in range(1, N + 1) if N % d == 0)
print("divisors:", len(divs))
good, bad, wit = [], [], {1: 0, 2: 0, 4: 0, 16: 0}
for D in divs:
    if D == 1:
        continue
    symall = all(nine_sym(per_digits(D, n)) for n in range(1, D) if math.gcd(n, D) == 1)
    if symall:
        good.append(D)
    else:
        bad.append(D)
        for n in (1, 2, 4, 16):
            if math.gcd(n, D) == 1 and not nine_sym(per_digits(D, n)):
                wit[n] += 1
                break
print("good:", good)
print("bad:", len(bad), "witnesses:", wit)
print("digits 7/1:", sorted(per_digits(7, 1)), "13/1:", sorted(per_digits(13, 1)))
print("111/1:", sorted(per_digits(111, 1)), "111/2:", sorted(per_digits(111, 2)))
print("111 | 1001?", 1001 % 111 == 0)

print("=" * 70)
print("4) CF log2(3/2)")
CONV = [(7,12),(24,41),(31,53),(179,306),(389,665),(9126,15601),
        (18641,31867),(46408,79335),(65049,111202),(111457,190537)]
def lower(p, q): return 2 ** (p + q) < 3 ** q
for i, (p, q) in enumerate(CONV):
    L = lower(p, q)
    print(f"c{i+4}: {p}/{q} {'LOW' if L else 'UP '}")
# реккурсия
print("rec5:", 3*7+3, 3*12+5, "rec6:", 24+7, 41+12)
print("det:", 7*41-24*12, 24*53-31*41, 31*306-179*53, 179*665-389*306,
      389*15601-9126*665, 9126*31867-18641*15601, 18641*79335-46408*31867,
      46408*111202-65049*79335, 65049*190537-111457*111202)
import mpmath as mp
mp.mp.dps = 60
x = mp.log(3) / mp.log(2) - 1
print("log2(3/2) =", x)
# проверка CF-разложения
y = x
a = []
for _ in range(15):
    ai = int(mp.floor(y))
    a.append(ai)
    y = 1 / (y - ai)
print("CF:", a)

print("=" * 70)
print("5) Costas / de Bruijn")
import itertools
def costas(pi):
    n = len(pi)
    if sorted(pi) != list(range(n)):
        return False
    for h in range(1, n):
        seen = set()
        for i in range(n - h):
            v = pi[i + h] - pi[i]
            if v in seen:
                return False
            seen.add(v)
    return True
for n in (4, 5):
    arr = [c for c in itertools.product(range(n), repeat=n) if costas(c)]
    # D4-классы
    def canon(pi):
        n = len(pi)
        def tr(pi):
            inv = [0]*n
            for i,v in enumerate(pi): inv[v] = i
            return tuple(inv)
        def fv(pi): return tuple(n-1-v for v in pi)
        def fh(pi): return tuple(pi[n-1-i] for i in range(n))
        ops = [pi]
        base = set()
        cur = [pi]
        for _ in range(3):
            cur = [tr(p) for p in cur] + [fv(p) for p in cur] + [fh(p) for p in cur]
        opset = set([pi, tr(pi), fv(pi), fh(pi)])
        # замкнутая группа из 8
        for f in [lambda p: pi, tr, fv, fh]:
            pass
        # просто: замыкание операторов
        import copy
        s = {pi}
        frontier = {pi}
        while frontier:
            new = set()
            for p in frontier:
                for f in (tr, fv, fh):
                    q = f(p)
                    if q not in s:
                        s.add(q); new.add(q)
            frontier = new
        def enc(p):
            e = 0
            for v in p: e = e * (n + 1) + v
            return e
        return min(enc(p) for p in s)
    cls = {canon(c) for c in arr}
    print(f"n={n}: count={len(arr)} classes={len(cls)}")

def windows(l, k):
    n = len(l)
    return {tuple(l[(i + j) % n] for j in range(k)) for i in range(n)}
def is_db(l, k):
    return len(l) == 2 ** k and len(windows(l, k)) == 2 ** k
b21 = [0, 1]; b22 = [0, 0, 1, 1]; b23 = [0, 0, 0, 1, 0, 1, 1, 1]
print("B21,B22,B23 db:", is_db(b21,1), is_db(b22,2), is_db(b23,3))
def bin_period(P):
    r = 1; out = []
    for _ in range(P):
        r2 = (2 * r) % P
        b = 1 if 2 * r >= P else 0
        out.append(b)
        r = r2
        if r2 == 1:
            return out, True
        if r2 == 0:
            return out, False
    return out, False
print("1/3:", bin_period(3), "1/5:", bin_period(5), "1/7:", bin_period(7))
print("1/11:", bin_period(11), "prefix8:", bin_period(11)[0][:8])
print("1/17:", bin_period(17))
cnt = 0
for P in range(1, 32):
    per, term = bin_period(P)
    if term and per in (b21, b22):
        cnt += 1
        print("P matches:", P)
# costas counts per OEIS: 12, 40
# k=1,2 unique
print("2k=2^k solutions:", [k for k in range(0, 30) if 2*k == 2**k or k==0])

print("=" * 70)
print("6) Pell L=2")
def pell_pairs(limit):
    out = []
    for y in range(1, limit):
        v = 2 * y * y - 1
        ok, x = is_square(v)
        if ok:
            out.append((x, y))
    return out
print("Pell x^2+1=2y^2, y<10000:", pell_pairs(10000))
for (x, y, b, k, r) in [(7,5,10,1,2),(41,29,58,1,2),(41,29,232,4,32),
                        (239,169,338,1,2),(239,169,2704,8,128),(239,169,3380,10,200),
                        (1393,985,1970,1,2)]:
    ok = (b*b == r*(x*x+1)) and (b == 2*k*y) and (r == 2*k*k)
    print(f"({x},{y}) k={k} b={b} r={r} ok={ok}")
print("counterexamples:", 26**2 == 26*(5**2+1), 65**2 == 13*(18**2+1), 7850**2 == 314*(443**2+1))
print("admissible: 7->1, 41->4, 239->10, 1393->26:",
      sum(1 for k in range(1, 100) if 2*k*k < 7) == 1,
      sum(1 for k in range(1, 100) if 2*k*k < 41) == 4,
      sum(1 for k in range(1, 100) if 2*k*k < 239) == 10,
      sum(1 for k in range(1, 200) if 2*k*k < 1393) == 26)

print("=" * 70)
print("7) Berndt b=8")
def gamma(p, b, k):
    return sum(legendre(r, p) for r in range(1, k * p // b + 1))
for p in (7, 11, 19, 23, 31):
    g = [gamma(p, 8, k) for k in (1, 2, 3, 4)]
    d = [g[i+1] - g[i] for i in range(3)]
    d = [g[0] - 0] + d if False else [g[0], g[1]-g[0], g[2]-g[1], g[3]-g[2]]
    print(f"p={p}: h1={h_neg(p)} h2={h_neg(8*p)} gamma={g} delta={d}")
# sum7
for p in (7, 23, 31):
    g = [gamma(p, 8, k) for k in (1, 2, 3, 4)]
    d = [g[0], g[1]-g[0], g[2]-g[1], g[3]-g[2]]
    print(f"p={p}: sum(7-2k)delta =", sum((7-2*k)*d[k] for k in range(4)), "7h1 =", 7*h_neg(p))
# universal check
def primes_upto(n):
    sieve = [True]*(n+1); sieve[0]=sieve[1]=False
    for i in range(2,int(n**0.5)+1):
        if sieve[i]:
            for j in range(i*i,n+1,i): sieve[j]=False
    return [i for i,v in enumerate(sieve) if v]
cnt3 = cnt7 = ok3 = ok7 = 0
for p in primes_upto(2000):
    if p < 7: continue
    g = [gamma(p, 8, k) for k in (1, 2, 3, 4)]
    h1, h2 = h_neg(p), h_neg(8*p)
    if p % 8 == 3:
        cnt3 += 1
        target = ((6*h1-h2)/4, 0, (6*h1+h2)/4, 3*h1) if p != 3 else None
        ok3 += (all(abs(g[i] - target[i]) < 1e-9 for i in range(4)) if target else 0)
    elif p % 8 == 7:
        cnt7 += 1
        target = (h1 - h2/4, h1, h1 + h2/4, h1)
        ok7 += all(abs(g[i] - target[i]) < 1e-9 for i in range(4))
print(f"branch 3 mod 8: {ok3}/{cnt3}; branch 7 mod 8: {ok7}/{cnt7}")

print("=" * 70)
print("8) LPS")
print("N=", 13*(13**2-1), "half=", 13*(13**2-1)//2, "d=", 5+1)
print("GL=", (13**2-1)*(13**2-13), "center=12, PGL=", (13**2-1)*(13**2-13)//12)
print("PGL(2,5)=", (5**2-1)*(5**2-5)//4)
print("5 nonresidue mod 13:", 5 not in {x*x % 13 for x in range(1,13)})
quads = [q for q in itertools.product(range(-2,3),repeat=4)
         if q[0]>0 and q[0]%2==1 and all(x%2==0 for x in q[1:])
         and sum(x*x for x in q)==5]
print("jacobi quads for 5:", len(quads), quads)
lm = 4.2497208491
print("lambda/2sqrt5 =", lm/(2*math.sqrt(5)), "<=?", lm <= 2*math.sqrt(5))
print("4 <= 2sqrt13:", 4 <= 2*math.sqrt(13))

print("=" * 70)
print("9) REALQ-L")
for p in (5, 13, 17, 29, 37, 41, 53, 61):
    sp = mp.sqrt(p)
    best = None
    for y in range(1, 3000):
        for sgn in (-4, 4):
            v = p*y*y + sgn
            ok, x = is_square(v)
            if ok and x > 0:
                if best is None or x + y*sp < best[0]:
                    best = (x + y*sp, x, y, sgn)
    _, x, y, sgn = best
    eps = (x + y*sp)/2
    L = 2*1*mp.log(eps)/sp
    h_impl = L*sp/(2*mp.log(eps))
    print(f"p={p}: eps=({x}+{y}√{p})/2 norm_eq={sgn} ln eps={mp.log(eps)} L={L} h_impl={mp.nstr(h_impl, 25)}")

print("=" * 70)
print("10) r2 check")
def r2_brute(n):
    c = 0
    for x in range(-math.isqrt(n), math.isqrt(n)+1):
        for y in range(-math.isqrt(n), math.isqrt(n)+1):
            if x*x + y*y == n:
                c += 1
    return c
def jac(n):
    ds = [d for d in range(1, n+1) if n % d == 0]
    return 4*(sum(1 for d in ds if d%4==1) - sum(1 for d in ds if d%4==3))
bad = [n for n in range(1, 101) if r2_brute(n) != jac(n)]
print("r2==jacobi mismatches 1..100:", bad)
print("r2(5)=", r2_brute(5), "r2(25)=", r2_brute(25), "r2(65)=", r2_brute(65))
p4 = [p for p in primes_upto(200) if p%4==1]
print("primes 1 mod 4 <200:", p4)
print("all r2=8:", all(r2_brute(p)==8 for p in p4))
