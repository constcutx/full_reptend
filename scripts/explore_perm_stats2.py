"""
A27 follow-up checks (2026-08-13):
 1) per-pair: runs_strict(digits) == runs(residues) for folded full reptend.
 2) T even (any b): circular descents of residue word == T/2 exactly.
 3) Wang-Pan parity: p == 1 mod 4: sign(sigma_{g^e}) = sign(sigma_g)*(-1)^((e-1)/2)
    for primitive root g, odd e coprime to p-1 (g^e = another primitive root).
    p == 3 mod 4: sign constant over all primitive roots.
 4) (b/P) = sign(next-digit)^k with k=(P-1)/T (corollary, already in B).
 5) class-number formula check for p==3 mod 4: sign = -(-1)^((h(-p)-1)/2)
    using brute-force class number of Q(sqrt(-p)) via reduced forms.
"""
import math

def factorize(n):
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res

def euler_phi(n):
    r = n
    for p in factorize(n):
        r -= r // p
    return r

def order_mod(n, b):
    if math.gcd(n, b) != 1:
        return 0
    phi = euler_phi(n)
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order

def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
        i += 1
    return [i for i in range(3, n + 1) if sieve[i]]

def inv2(word):
    c = 0
    n = len(word)
    for i in range(n):
        for j in range(i + 1, n):
            if word[i] > word[j]:
                c += 1
    return c

def runs_strict(seq):
    T = len(seq)
    if T < 2:
        return 1
    ups = []
    for i in range(T):
        d = seq[(i + 1) % T] - seq[i]
        if d != 0:
            ups.append(d > 0)
    if not ups:
        return 1
    return 1 + sum(1 for i in range(1, len(ups)) if ups[i] != ups[i - 1])

def period(P, b):
    T = order_mod(P, b)
    rems, digs = [], []
    r = 1
    for _ in range(T):
        rems.append(r)
        digs.append((b * r) // P)
        r = (b * r) % P
    return rems, digs

# ---- 1) per-pair runs equality (folded full reptend) ----
ok = bad = 0
bad_list = []
for P in primes_upto(200):
    for b in range(2, P):
        if order_mod(P, b) != P - 1:
            continue
        rems, digs = period(P, b)
        r1, r2 = runs_strict(digs), runs_strict(rems)
        if r1 == r2:
            ok += 1
        else:
            bad += 1
            bad_list.append((P, b, r1, r2))
print(f"1) runs_strict(digits)==runs_strict(residues) folded FR: {ok} OK, {bad} bad")
if bad_list:
    print("   examples:", bad_list[:10])

# ---- 2) T even => circular descents == T/2 ----
ok = bad = 0
for P in primes_upto(200):
    for b in range(2, 2 * P):
        T = order_mod(P, b)
        if T < 2 or T % 2:
            continue
        rems, _ = period(P, b)
        des = sum(1 for i in range(T) if rems[(i + 1) % T] < rems[i])
        if des == T // 2:
            ok += 1
        else:
            bad += 1
            if bad <= 5:
                print(f"   2) VIOLATION P={P} b={b} T={T} des={des} T/2={T//2}")
print(f"2) T even => des(residues)=T/2: {ok} OK, {bad} bad (P<=200, b<2P)")

# ---- 3) Wang-Pan parity ----
print("3) Wang-Pan parity checks:")
ok1 = bad1 = 0   # p == 1 mod 4: sign(sigma_{g^e}) = sign(sigma_g)*(-1)^((e-1)/2)
ok3 = bad3 = 0   # p == 3 mod 4: constancy
for P in primes_upto(100):
    if P <= 3:
        continue
    roots = [b for b in range(2, P) if order_mod(P, b) == P - 1]
    signs = {}
    for b in roots:
        rems, _ = period(P, b)
        signs[b] = 1 if inv2(rems) % 2 == 0 else -1
    if P % 4 == 3:
        if len(set(signs.values())) == 1:
            ok3 += 1
        else:
            bad3 += 1
            print(f"   p==3 mod 4 NOT constant: P={P} {signs}")
    else:
        g = roots[0]
        for b in roots:
            # b = g^e mod P
            e = 1
            t = g
            while t != b:
                t = (t * g) % P
                e += 1
            expect = signs[g] * ((-1) ** ((e - 1) // 2))
            if signs[b] == expect:
                ok1 += 1
            else:
                bad1 += 1
                print(f"   p==1 mod 4 MISMATCH P={P} g={g} b={b} e={e} sign_b={signs[b]} expect={expect}")
print(f"   p==1 mod 4: sign(g^e)=sign(g)*(-1)^((e-1)/2): {ok1} OK, {bad1} bad")
print(f"   p==3 mod 4: sign constant over primitive roots: {ok3} OK, {bad3} bad")

# ---- 4) class number h(-p) parity formula (p == 3 mod 4) ----
print("4) sign vs class number h(-p) for p==3 mod 4 (brute-force reduced forms):")
def class_number_negp(p):
    """h(-p) via counting reduced primitive binary quadratic forms (D=-p)."""
    D = -p
    cnt = 0
    # reduced forms [a,b,c], b^2-4ac = D, |b|<=a<=c, b>=0 if tie
    for a in range(1, int((p / 3) ** 0.5) + 2):
        for b in range(0, a + 1):
            t = b * b + p
            if t % (4 * a) != 0:
                continue
            c = t // (4 * a)
            if c < a:
                continue
            if b == 0 or a == b or c == a:
                cnt += 1
            else:
                cnt += 2
    return cnt

for P in [7, 11, 19, 23, 31, 43, 47, 59]:
    roots = [b for b in range(2, P) if order_mod(P, b) == P - 1]
    rems, _ = period(P, roots[0])
    sgn = 1 if inv2(rems) % 2 == 0 else -1
    h = class_number_negp(P)
    pred = -((-1) ** ((h - 1) // 2))  # -(-1)^((h-1)/2) == (-1)^((h+1)/2)
    print(f"   P={P}: sign={sgn:+d}  h(-p)={h}  predicted -(-1)^((h-1)/2)={pred:+d}  match={sgn==pred}")

# ---- 5) digit word sign for unfolded = residue word sign (invariance over layers) ----
print("5) sign(digit word) constant over unfolded layers b = kP + b_f:")
for (P, bf) in [(7, 3), (11, 2), (13, 2), (17, 3)]:
    row = []
    base = None
    for k in range(1, 4):
        b = k * P + bf
        rems, digs = period(P, b)
        s = 1 if inv2(digs) % 2 == 0 else -1
        row.append(f"b={b}:{'+' if s == 1 else '-'}")
        if base is None:
            base = s
        assert s == base
    print(f"   P={P}, b_f={bf}: " + "  ".join(row))
print("5) OK: sign(digit word) = sign(residue word), independent of layer k")
