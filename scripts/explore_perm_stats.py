"""
A27: Permutation statistics of digit/residue permutations (2026-08-13).
Read-only exploration; writes report to ath/research/perm_stats_report.txt.

Sections:
 A) Zolotarev check: sign(x -> b*x mod P) == Legendre(b,P) for all b in 1..P-1.
 B) Cycle structure of x -> b*x mod P: k cycles of length T, sign = (-1)^{k(T-1)}.
 C) Sign of the power word (1, b, b^2, ..., b^{T-1}) mod P  (residue word).
    - full reptend: compare with Wang-Pan result (class number parity),
      check dependence on b for P == 1 mod 4 vs P == 3 mod 4.
    - n-th reptend: look for pattern.
 D) Unfolded digit word (b > P): check inv(digits) == inv(residues) exactly.
 E) Next-digit map on unfolded digits: cycle structure and sign = (-1)^{T-1}.
 F) G16 decomposition: runs of folded digit sequence (boolean, like G16),
    runs with ties contracted (strict), runs of residue word (Welch perm),
    expected runs of random permutation (2T-1)/3, expected runs of random
    +- sequence T/2, plus random-word-with-multiset baseline.
 G) Descents / inversions / major index of unfolded digit permutation
    (== residue word statistics); compare with Eulerian/Mahonian means.
 H) Lehmer code / rank of unfolded digit permutation (compressed to 1..T).
"""
import math, random
from collections import Counter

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

def legendre(a, p):
    if a % p == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def inv_count(word):
    """inversion count of a sequence of distinct ints"""
    return sum(1 for i in range(len(word)) for j in range(i + 1, len(word))
               if word[i] > word[j])

def runs_bool(seq):
    """runs of sign-changes in differences; ties (0) treated as non-positive (G16)"""
    T = len(seq)
    if T < 2:
        return 1
    moves = [seq[(i + 1) % T] - seq[i] for i in range(T)]
    return 1 + sum(1 for i in range(1, T) if (moves[i] > 0) != (moves[i - 1] > 0))

def runs_strict(seq):
    """runs of monotonicity ignoring equalities (contract ties); circular"""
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

def descents(seq):
    T = len(seq)
    return sum(1 for i in range(T) if seq[(i + 1) % T] < seq[i])

def major_index(seq):
    T = len(seq)
    return sum(i for i in range(T) if seq[(i + 1) % T] < seq[i])

def lehmer(word):
    """Lehmer code (relative to the compressed ranking of the word values)"""
    vals = sorted(set(word))
    rk = {v: i for i, v in enumerate(vals)}
    comp = [rk[v] for v in word]
    n = len(comp)
    return [sum(1 for j in range(i + 1, n) if comp[j] < comp[i])
            for i in range(n)]

def factoradic_rank(word):
    """lexicographic rank among permutations of the compressed set"""
    code = lehmer(word)
    n = len(code)
    fact = [1] * (n + 1)
    for i in range(2, n + 1):
        fact[i] = fact[i - 1] * i
    r = 0
    for i, c in enumerate(code):
        r += c * fact[n - 1 - i]
    return r

def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
        i += 1
    return [i for i in range(3, n + 1) if sieve[i]]

def period(P, b):
    """residue word and digit word for 1/P in base b, period T"""
    T = order_mod(P, b)
    rems, digs = [], []
    r = 1
    for _ in range(T):
        rems.append(r)
        digs.append((b * r) // P)
        r = (b * r) % P
    return rems, digs

out = []
def W(s):
    out.append(s)

# ---------- A) Zolotarev ----------
W("=== A) Zolotarev: sign(x->b*x mod P) == Legendre(b,P) ===")
ok, bad = 0, 0
for P in primes_upto(60):
    for b in range(1, P):
        perm = [(b * x) % P for x in range(P)]
        sgn = 1
        for i in range(P):
            for j in range(i + 1, P):
                if perm[i] > perm[j]:
                    sgn = -sgn
        if sgn != legendre(b, P):
            bad += 1
            W(f"  MISMATCH P={P} b={b} sign={sgn} leg={legendre(b,P)}")
        else:
            ok += 1
W(f"  A: {ok} OK, {bad} mismatches (P<=60, all b)")

# ---------- B) cycle structure ----------
W("=== B) cycle structure x->b*x mod P ===")
ok, bad = 0, 0
for P in primes_upto(60):
    for b in range(1, P):
        T = order_mod(P, b)
        k = (P - 1) // T
        sgn = (-1) ** (k * (T - 1))
        if sgn != legendre(b, P):
            bad += 1
            W(f"  B MISMATCH P={P} b={b} T={T} k={k} sign={sgn} leg={legendre(b,P)}")
        else:
            ok += 1
W(f"  B: {ok} OK, {bad} mismatches. (k cycles of length T, sign=(-1)^{{k(T-1)}}=(b/P))")

# ---------- C) sign of power word ----------
W("=== C) sign of residue power word (1,b,b^2,...,b^{T-1}) mod P ===")
fr_table = []   # (P, b, T, inv mod 2, sign)
for P in primes_upto(60):
    frs = [b for b in range(2, P) if order_mod(P, b) == P - 1]
    signs = {}
    for b in range(2, P):
        T = order_mod(P, b)
        if T < 1:
            continue
        rems, _ = period(P, b)
        sgn = 1 if inv_count(rems) % 2 == 0 else -1
        signs[b] = sgn
        if b in frs:
            fr_table.append((P, b, T, inv_count(rems) % 2, sgn))
    # summarize full reptend signs
    frs_signs = {b: signs[b] for b in frs}
    W(f"  P={P}: full reptend bases {frs} signs {frs_signs} | #even={sum(1 for b in frs if signs[b]==1)}, #odd={sum(1 for b in frs if signs[b]==-1)}")

# ---------- D) unfolded digit word: inv equality ----------
W("=== D) unfolded (b>P): inv(digit word) == inv(residue word) ===")
ok, bad = 0, 0
for P in primes_upto(60):
    for b in range(P + 1, 3 * P + 1):
        if order_mod(P, b) == 0:
            continue
        rems, digs = period(P, b)
        if len(set(digs)) != len(digs):
            bad += 1
            W(f"  D NOT DISTINCT P={P} b={b}")
            continue
        if inv_count(digs) != inv_count(rems):
            bad += 1
            W(f"  D INV MISMATCH P={P} b={b}")
        else:
            ok += 1
W(f"  D: {ok} OK, {bad} bad (P<=60, P<b<=3P)")

# ---------- E) next-digit map ----------
W("=== E) next-digit map on unfolded digits: single T-cycle, sign (-1)^(T-1) ===")
ok, bad = 0, 0
for P in primes_upto(60):
    for b in range(P + 1, 3 * P + 1):
        if order_mod(P, b) == 0:
            continue
        rems, digs = period(P, b)
        if len(set(digs)) != len(digs):
            continue
        T = len(digs)
        nxt = {digs[i]: digs[(i + 1) % T] for i in range(T)}
        # find cycle structure of next-map
        seen = set()
        clens = []
        for d in digs:
            if d in seen:
                continue
            cur, ln = d, 0
            while cur not in seen:
                seen.add(cur)
                cur = nxt[cur]
                ln += 1
            clens.append(ln)
        sgn = 1
        for L in clens:
            sgn *= (-1) ** (L - 1)
        expect = (-1) ** (T - 1)
        if sgn == expect and clens == [T]:
            ok += 1
        else:
            bad += 1
            W(f"  E MISMATCH P={P} b={b} cycle_lens={clens} sign={sgn} expect={expect}")
W(f"  E: {ok} OK, {bad} bad")

# ---------- F) G16 decomposition ----------
W("=== F) G16 runs decomposition (folded full reptend) ===")
rb_list, rrand_list, rperm_list, rst_list, res_list = [], [], [], [], []
random.seed(12345)
for P in primes_upto(200):
    for b in range(2, P):
        if order_mod(P, b) != P - 1:
            continue
        rems, digs = period(P, b)
        T = P - 1
        rb = runs_bool(digs)
        rst = runs_strict(digs)
        rres = runs_strict(rems)
        rb_list.append(rb / (T / 2))
        rperm_list.append(((2 * T - 1) / 3) / (T / 2))
        rst_list.append(rst / (T / 2))
        res_list.append(rres / (T / 2))
        # random +- sequence of length T (same as G16)
        signs = [1] * (T // 2) + [-1] * (T - T // 2)
        random.shuffle(signs)
        r = 1 + sum(1 for i in range(1, T) if signs[i] != signs[i - 1])
        rrand_list.append(r / (T / 2))
m = lambda L: sum(L) / len(L)
W(f"  F1 runs_bool(digits)/(T/2)   : {m(rb_list):.4f}  (G16 reported 1.351)")
W(f"  F2 random +-/(T/2)          : {m(rrand_list):.4f}  (G16 reported 1.018)")
W(f"  F3 (2T-1)/3 theory/(T/2)    : {m(rperm_list):.4f}  (random permutation mean)")
W(f"  F4 runs_strict(digits)/(T/2): {m(rst_list):.4f}  (ties contracted)")
W(f"  F5 runs(residues)/(T/2)     : {m(res_list):.4f}  (Welch permutation)")
W(f"  n={len(rb_list)} periods")

# F6: random word with same digit multiset
W("=== F6) baseline: random arrangement of the digit multiset ===")
base_list = []
random.seed(777)
cnt = 0
for P in primes_upto(60):
    for b in range(2, P):
        if order_mod(P, b) != P - 1:
            continue
        rems, digs = period(P, b)
        T = P - 1
        dcopy = digs[:]
        random.shuffle(dcopy)
        base_list.append(runs_bool(dcopy) / (T / 2))
        cnt += 1
W(f"  F6 runs_bool(random multiset)/(T/2): {m(base_list):.4f}  (n={cnt})")

# F7: how many digit-descents are suppressed relative to residue descents?
W("=== F7) digit descents vs residue descents (folded) ===")
sup_list, des_d_list, des_r_list = [], [], []
for P in primes_upto(60):
    for b in range(2, P):
        if order_mod(P, b) != P - 1:
            continue
        rems, digs = period(P, b)
        T = P - 1
        dr = sum(1 for i in range(T) if rems[(i + 1) % T] < rems[i])
        dd = sum(1 for i in range(T) if digs[(i + 1) % T] < digs[i])
        sup = sum(1 for i in range(T)
                  if rems[(i + 1) % T] < rems[i] and digs[(i + 1) % T] == digs[i])
        sup_list.append(sup / T)
        des_d_list.append(dd / T)
        des_r_list.append(dr / T)
W(f"  F7: mean desc_d/T={m(des_d_list):.4f}, desc_r/T={m(des_r_list):.4f}, suppressed/T={m(sup_list):.4f} (random perm: 0.5)")

# ---------- G) statistics of unfolded digit permutation ----------
W("=== G) unfolded digit permutation statistics (b>P, full reptend) ===")
inv_n, des_n, maj_n = [], [], []
for P in primes_upto(100):
    for b in range(P + 1, 2 * P + 1):
        if order_mod(P, b) != P - 1:
            continue
        rems, digs = period(P, b)
        T = P - 1
        inv_n.append(inv_count(digs) / (T * (T - 1) / 2))
        des_n.append(descents(digs) / T)
        maj_n.append(major_index(digs) / (T * (T - 1) / 2))
W(f"  G: n={len(inv_n)}; mean inv/{{n choose 2}}={m(inv_n):.4f} (random: 0.5); "
  f"des/T={m(des_n):.4f} (random: 0.5); maj/T(T-1)={m(maj_n):.4f} (random: 0.5)")

# ---------- H) Lehmer code / rank examples ----------
W("=== H) Lehmer code and factoradic rank examples (unfolded digits) ===")
for (P, b) in [(7, 10), (7, 12), (17, 20), (17, 22), (13, 15), (19, 21), (11, 13), (23, 28)]:
    if order_mod(P, b) != P - 1:
        continue
    rems, digs = period(P, b)
    W(f"  P={P} b={b}: digits={digs}")
    W(f"      inv={inv_count(digs)} sign={'+' if inv_count(digs)%2==0 else '-'} "
      f"(b/P)={legendre(b,P)} des={descents(digs)} maj={major_index(digs)}")
    W(f"      Lehmer={lehmer(digs)}  factoradic rank={factoradic_rank(digs)}")

# ---------- C2) full reptend sign summary vs P mod 4 ----------
W("=== C2) full reptend power-word sign: dependence on P mod 4 ===")
for res in [1, 3]:
    cnt_odd = cnt_even = 0
    tot = 0
    for (P, b, T, inv2, sgn) in fr_table:
        if P % 4 != res:
            continue
        tot += 1
        if sgn == 1:
            cnt_even += 1
        else:
            cnt_odd += 1
    W(f"  P mod 4 = {res}: {tot} (P,b) pairs, even-sign {cnt_even}, odd-sign {cnt_odd}")

# ---------- C3) power word sign examples ----------
W("=== C3) examples: residue power word sign ===")
for P in [7, 11, 13, 17, 19, 23, 29, 31]:
    row = []
    for b in range(2, P):
        T = order_mod(P, b)
        if T == 0:
            continue
        rems, _ = period(P, b)
        sgn = 1 if inv_count(rems) % 2 == 0 else -1
        row.append(f"b={b}(T={T}):{'+' if sgn==1 else '-'}")
    W(f"  P={P}: " + "  ".join(row))

report = "\n".join(out)
with open("ath/research/perm_stats_report.txt", "w") as f:
    f.write(report)
print(report)
