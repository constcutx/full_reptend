"""
V16: sign of the digital (Welch residue) permutation for P == 1 mod 4 (2026-08-13).
Companion of A27 / S61 (Wang-Pan parity for P == 3 mod 4).

Setup: P odd prime, b a full base (primitive root) mod P. The digital word of 1/P
in base b is the residue word sigma_b = (b^0, b^1, ..., b^{P-2}) mod P, a permutation
of {1..P-1} (Welch permutation). sign(sigma_b) = (-1)^{#inversions}.

Known (A27/S61, Wang-Pan arXiv:1810.11642, 8/8):
  P == 3 mod 4 : sign constant over all full bases, = (-1)^((h(-P)+1)/2).
  P == 1 mod 4 : half/half, sign(sigma_{g^e}) = sign(sigma_g) * (-1)^((e-1)/2)   (190/190).

LEMMA (Zolotarev for the EVEN modulus m = P-1 == 0 mod 4), proved elementarily:
  for odd e, gcd(e, m) = 1: sign( tau_e : n -> e*n mod m ) = (-1)^((e-1)/2) = chi4(e),
  chi4 = the nontrivial quadratic character mod 4 = Kronecker symbol (-4/e) = (-1/e).
  Proof: Z/m = Z/4 x Z/M via CRT; sign = sign(tau_e mod 4)^M * sign(tau_e mod M)^4.
  On Z/4: e==1 mod 4 -> identity (+1), e==3 mod 4 -> transposition (1 3) (-1); the odd
  power M preserves the sign. On Z/M (odd modulus) Zolotarev gives the Jacobi symbol
  (e/M), and its 4th power is 1. []
  For m == 2 mod 4 (i.e. P == 3 mod 4): tau_e mod 2 is the identity => sign == +1
  always => sign(sigma_b) is base-independent: this is exactly the Wang-Pan/A27 case.

THEOREM V16: P == 1 (mod 4), g a primitive root mod P, b = g^e a full base
  (e odd, gcd(e, P-1) = 1). Then
      sign(sigma_b) = sign(sigma_g) * (-1)^((e-1)/2) = sign(sigma_g) * chi4(e).
  Proof: sigma_b(n) = b^n = g^{e n} = sigma_g(e n mod (P-1)) = sigma_g o tau_e,
  so sign(sigma_b) = sign(sigma_g) * sign(tau_e) = sign(sigma_g) * chi4(e) (lemma).

  "Kronecker-type" phrasing: chi4 is the 2-adic quadratic component of the characters
  modulo P-1 = 4M (lift of the nontrivial character of (Z/4)^x, trivial on the odd
  part (Z/M)^x). The naive Kronecker symbols (e/(P-1)) and (e/((P-1)/2)) do NOT equal
  the sign factor (their 2-part is (e/2) = (-1)^((e^2-1)/8), a character mod 8, and
  they carry the odd Jacobi part (e/M)); counterexamples are printed below.
  Equivalent forms of the factor chi4(e):
    (i)  (-1)^((e-1)/2)                       = Jacobi symbol (-1/e);
    (ii) Kronecker symbol (-4/e);
    (iii) +1  <=>  b^((P-1)/4) == g^((P-1)/4) (mod P)   <=>  e == 1 (mod 4).

COROLLARY (half/half): among the phi(P-1) full bases, exactly half have sign
  sign(sigma_g) and half the opposite sign (e == 1 mod 4 vs e == 3 mod 4).

LINK TO S39: for P == 1 mod 4 every full base b has (b/P) = (-1)^e = -1 (primitive
  roots are non-residues since (P-1) is even). S39 (b == 1 mod 4, b | d, d odd =>
  ord_P(b) != (P-1)/d) forces, under its hypotheses, (b/P) = +1 by reciprocity,
  i.e. b = square (even index e) - never a full base. So S39 works on e mod 2
  (the Legendre level), V16 works on the NEXT 2-adic bit e mod 4 (chi4): for P == 1
  mod 4 the class of non-residues splits by the sign of the digital permutation.
  Demo (b/P)=+1 => d even: 5/101: ord=25,d=4; 13/53: ord=13,d=4; 17/103: ord=51,d=2.
"""
import math

def invs(p):
    return sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])

def order(p, b):
    o = 1
    t = b % p
    while t != 1:
        t = (t * b) % p
        o += 1
    return o

def sign_word(p, b):
    """sign of the residue word (b^0,...,b^{P-2}) mod P (full bases only)."""
    w = []
    t = 1
    for _ in range(p - 1):
        w.append(t)
        t = (t * b) % p
    return -1 if invs(w) % 2 else 1

def sign_mult(m, e):
    """sign of the permutation x -> e*x mod m on {0,...,m-1}."""
    p = [(e * x) % m for x in range(m)]
    return -1 if invs(p) % 2 else 1

def kronecker(a, n):
    """Kronecker symbol (a/n), n > 0."""
    if n == 1:
        return 1
    a %= n
    if a == 0:
        return 0
    if n == 2:
        if a % 2 == 0:
            return 0
        return 1 if a % 8 in (1, 7) else -1
    if n % 2 == 0:
        # (a / 2^k) = (a/2)^k with (a/2) = (-1)^((a^2-1)/8)
        s = 1
        while n % 2 == 0:
            n //= 2
            if a % 8 in (3, 5):
                s = -s
        return s * kronecker(a, n)
    s = 1
    while a % 2 == 0:
        a //= 2
        if n % 8 in (3, 5):
            s = -s
    if a == 1:
        return s
    if a % 4 == 3 and n % 4 == 3:
        s = -s
    return s * kronecker(n % a, a)

def chi4(e):
    return 1 if e % 4 == 1 else -1

P1 = [5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97]   # all == 1 mod 4
out = []
def W(s):
    out.append(s)
    print(s)

# ---------- 1) Wang-Pan factor over ALL full bases of all 11 primes ----------
W("=== 1) P == 1 mod 4: sign(sigma_{g^e}) = sign(sigma_g) * (-1)^((e-1)/2) ===")
tot = bad = 0
for P in P1:
    roots = [b for b in range(2, P) if order(P, b) == P - 1]
    g = roots[0]
    sg = sign_word(P, g)
    plus = minus = 0
    for b in roots:
        e = 1
        t = g
        while t != b:
            t = (t * g) % P
            e += 1
        sb = sign_word(P, b)
        pred = sg * chi4(e)
        if sb == pred:
            tot += 1
        else:
            bad += 1
        if sb == sg:
            plus += 1
        else:
            minus += 1
    W(f"  P={P:3d} g={g:2d} sign_g={sg:+d}  bases={len(roots):2d}  sign+={plus:2d} sign-={minus:2d}")
W(f"  1) total full bases checked: {tot}, mismatches: {bad}")

# ---------- 2) lemma: even-modulus Zolotarev sign of n -> e n mod m ----------
W("=== 2) Lemma: sign(n -> e*n mod m) == chi4(e) for m == 0 mod 4, gcd(e,m)=1 ===")
ok = bad = 0
for m in range(4, 97, 4):
    for e in range(1, m, 2):
        if math.gcd(e, m) != 1:
            continue
        if sign_mult(m, e) == chi4(e):
            ok += 1
        else:
            bad += 1
W(f"  2a) m=4..96, m==0 mod 4, all odd e: {ok} OK, {bad} bad")

ok = bad = 0
for m in range(2, 59, 4):
    for e in range(1, m, 2):
        if math.gcd(e, m) != 1:
            continue
        if sign_mult(m, e) == 1:
            ok += 1
        else:
            bad += 1
W(f"  2b) m=2..58, m==2 mod 4 (P==3 mod 4 case): sign == +1 always: {ok} OK, {bad} bad")

# ---------- 3) Kronecker candidates ----------
W("=== 3) Kronecker candidates vs the true factor chi4(e)=(-4/e) ===")
ok_neg4 = bad_neg4 = ok_em = bad_em = 0
ctr = []
for P in P1:
    roots = [b for b in range(2, P) if order(P, b) == P - 1]
    g = roots[0]
    for b in roots:
        e = 1
        t = g
        while t != b:
            t = (t * g) % P
            e += 1
        m = P - 1
        true = chi4(e)
        if kronecker(-4, e) == true:
            ok_neg4 += 1
        else:
            bad_neg4 += 1
        if kronecker(e, m) == true:
            ok_em += 1
        else:
            bad_em += 1
            if len(ctr) < 6:
                ctr.append((P, e, m, true, kronecker(e, m), kronecker(e, m // 2)))
W(f"  3a) Kronecker(-4, e) == chi4(e): {ok_neg4} OK, {bad_neg4} bad")
W(f"  3b) naive Kronecker(e, P-1) == chi4(e): {ok_em} OK, {bad_em} bad")
W(f"      (2-part of Kronecker(e,.) is (-1)^((e^2-1)/8) mod 8 and it carries (e/M);")
W(f"       counterexamples where sign != (e/(P-1)), (e/((P-1)/2)): P,e: {ctr}")

# ---------- 4) equivalent form via 4th powers ----------
W("=== 4) chi4(e) == +1  <=>  b^((P-1)/4) == g^((P-1)/4) (mod P) ===")
ok = bad = 0
for P in P1:
    roots = [b for b in range(2, P) if order(P, b) == P - 1]
    g = roots[0]
    g4 = pow(g, (P - 1) // 4, P)
    for b in roots:
        e = 1
        t = g
        while t != b:
            t = (t * g) % P
            e += 1
        b4 = pow(b, (P - 1) // 4, P)
        chi4_b = 1 if b4 == g4 else -1
        if chi4_b == chi4(e):
            ok += 1
        else:
            bad += 1
W(f"  4) {ok} OK, {bad} bad (total {ok + bad} full bases)")

# ---------- 5) P == 3 mod 4: base-independence (lemma's 2 mod 4 branch) ----------
W("=== 5) P == 3 mod 4: sign constant over full bases (Wang-Pan regime) ===")
for P in [7, 11, 19, 23, 31, 43]:
    roots = [b for b in range(2, P) if order(P, b) == P - 1]
    sg = {b: sign_word(P, b) for b in roots}
    W(f"  P={P:2d}: signs={sg} constant={len(set(sg.values())) == 1}")

# ---------- 6) S39 link ----------
W("=== 6) S39 link: P == 1 mod 4 => every full base is a non-residue ===")
for P in [5, 13, 17, 29, 37]:
    roots = [b for b in range(2, P) if order(P, b) == P - 1]
    assert all(pow(b, (P - 1) // 2, P) == P - 1 for b in roots), P
W("  6a) (b/P) = -1 for all full bases b (5,13,17,29,37): OK")
W("  6b) (b/P) = +1 (S39 side) forces an EVEN class d = (P-1)/ord:")
for (b, P) in [(5, 101), (13, 53), (17, 103)]:
    o = order(P, b)
    d = (P - 1) // o
    lp = 1 if pow(b, (P - 1) // 2, P) == 1 else -1
    W(f"      b={b:2d} P={P:3d}: ord={o:2d} d={d:2d} (even={d % 2 == 0})  (b/P)={lp:+d}")

report = "\n".join(out)
with open("ath/research/v16_sign_report.txt", "w") as f:
    f.write(report)
print("\n[written to ath/research/v16_sign_report.txt]")
