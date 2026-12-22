"""
M22 (S48.3 extension): классификация c-значений const-D по квадратичным вычетам
во всех базах.

Для каждого const-D (base 10/7/8/16) вычисляет:
  - все proper нетривиальные reversed-пары (m, m'), c = m*m' mod D (const),
  - факторизацию D = prod p^e,
  - символ Лежандра (c/p) для всех нечётных p | D,
  - число решений x^2 = c (mod D) прямым перебором,
  - проверку #sol = prod_p (1 + (c/p)) * sol2 (2-часть),
  - число неподвижных точек инволюции x -> c/x, связь с rot+rev структурой.
"""
import math
from sympy import factorint, isprime, n_order


def order_mod(n, b):
    """Multiplicative order of b mod n."""
    if math.gcd(n, b) != 1:
        return None
    return n_order(b, n)


def rev_mod(n, T, b, mod):
    """Reversed-digit number of n (T digits, base b) modulo mod."""
    r = 0
    for _ in range(T):
        r = (r * b + (n % b)) % mod
        n //= b
    return r


def is_rotation(p, q, T, b, R):
    if p == q:
        return True
    x = p
    for _ in range(1, T):
        x = (x * b) % R
        if x == q:
            return True
    return False


def legendre(a, p):
    """Legendre symbol (a/p), p odd prime."""
    if a % p == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sol_mod_2e(c, e):
    """Number of solutions x^2 = c (mod 2^e) for odd c."""
    c2 = c % (2 ** e) if e else 1
    if e == 0:
        return 1
    if e == 1:
        return 1  # c odd: x=1
    if e == 2:
        return 2 if c2 % 4 == 1 else 0
    return 4 if c2 % 8 == 1 else 0


def count_solutions(c, D):
    return sum(1 for x in range(D) if (x * x - c) % D == 0)


def all_pairs(D, b):
    """Return dict c -> list of pairs (m, m') for ALL reversed pairs
    (proper: rev(period) is a period; incl. trivial rotations/palindromes)."""
    if math.gcd(D, b) != 1:
        return None, None, None, None
    T = order_mod(D, b)
    if T is None or T < 2:
        return None, None, None, None
    R = b ** T - 1
    s = R // D
    seen = set()
    pairs = {}     # c -> [(m, m', kind)]
    for m in range(1, D):
        if m in seen:
            continue
        x = m
        while x not in seen:
            seen.add(x)
            x = (x * b) % D
        if math.gcd(m, D) != 1:
            continue
        p = m * s % R
        rv = rev_mod(p, T, b, s)
        if rv != 0:
            continue  # rev period not a period of denominator D
        rvf = rev_mod(p, T, b, R)
        mp = rvf // s
        if mp >= D or math.gcd(mp, D) != 1:
            continue
        c = (m * mp) % D
        if rvf == p:
            kind = "pal"          # period is a palindrome
        elif is_rotation(p, rvf, T, b, R):
            kind = "rot"          # rev is a rotation
        else:
            kind = "non-trivial"
        pairs.setdefault(c, []).append((m, mp, kind))
    return T, R, s, pairs


def analyze(b, D, known_c=None):
    T, R, s, pairs = all_pairs(D, b)
    if T is None or pairs is None:
        return None
    fac = factorint(D)
    nontriv = {c: v for c, v in pairs.items()
               if any(k == "non-trivial" for (_, _, k) in v)}
    all_cvals = sorted(pairs)
    print(f"=== base {b}, D={D} = {'*'.join(f'{p}^{e}' if e>1 else f'{p}' for p,e in sorted(fac.items()))}"
          f", T={T}, R=b^{T}-1, s={s} ===")
    print(f"  all c-values (incl. trivial pairs): {all_cvals}")
    if len(nontriv) == 1:
        c = next(iter(nontriv))
        npairs = sum(1 for v in nontriv[c] if v[2] == "non-trivial")
        orbits = set()
        for (m, mp, _) in nontriv[c]:
            if _ != "non-trivial":
                continue
            orbits.add((m * b) % D if (m * b) % D < m else m)  # just count distinct orbit reps below
        q = (c * s) % D
        g = math.gcd(s, D)
        print(f"  const-c = {c}  (non-trivial pairs: {npairs})", end="")
        if known_c is not None:
            print(f"  [known={known_c}{' OK' if known_c == c else ' MISMATCH!'}]", end="")
        print()
        print(f"  q = c*s mod D = {q};  S = c*s^2 mod R = {(c * s * s) % R};"
              f"  g = gcd(s,D) = {g};  c*(s/g) = (q/g) mod (D/g): "
              f"{(c * (s // g)) % (D // g) == (q // g) % (D // g)}")
        # residue classification
        print(f"  c mod D = {c};  factorization {fac}")
        prod = 1
        for p, e in sorted(fac.items()):
            if p == 2:
                sol2 = sol_mod_2e(c, e)
                print(f"    p=2 (2^{e}): c mod 2^{e} = {c % 2**e}, #sol(x^2=c mod 2^{e}) = {sol2}")
                prod *= sol2
            else:
                L = legendre(c, p)
                print(f"    p={p}^{e} (p mod 4 = {p % 4}): c mod p = {c % p}, "
                      f"(c/p) = {L:+d}, #sol mod p^e = {1 + L}")
                prod *= 1 + L
        solD = count_solutions(c, D)
        print(f"  prod_p (1+(c/p)) * sol2 = {prod};  direct count x^2=c mod D = {solD}"
              f"  -> {'CHECK OK' if prod == solD else 'CHECK FAIL'}")
        print(f"  fixed points of involution x->c*x^-1 mod D: {solD}")
        if all(legendre(c, p) == 1 for p in fac if p != 2):
            print(f"  c is a QR modulo EVERY odd p | D")
        # also: QR status of c for each trivial c-value (S48.3 style)
        print(f"  QR status of ALL c-values (S48.3 style):")
        for cv in all_cvals:
            kinds = sorted({k for (_, _, k) in pairs[cv]})
            status = {p: legendre(cv, p) for p in fac if p != 2}
            sol2 = sol_mod_2e(cv, fac.get(2, 0))
            solDc = count_solutions(cv, D)
            isqr = all(v == 1 for v in status.values()) and sol2 > 0
            print(f"    c={cv}: (c/p)={status}, sol2={sol2}, #sol mod D={solDc}, "
                  f"{'QR(all)' if isqr else 'NON-QR'}, kinds={kinds}")
        # extra pattern data
        print(f"  pattern data:")
        for p, e in sorted(fac.items()):
            row = [f"p={p}"]
            row.append(f"p%4={p % 4}")
            if p != 2:
                row.append(f"ord_p(b)={order_mod(p, b)}")
                row.append(f"(b/p)={legendre(b, p):+d}")
                row.append(f"(c/p)={legendre(c, p):+d}")
                row.append(f"(s/p)={legendre(s, p):+d}")
                row.append(f"(-1/p)={legendre(-1, p):+d}")
                row.append(f"(-c/p)={legendre((-c) % p, p):+d}")
            else:
                row.append(f"v2={e}")
            print("    " + "  ".join(row))
        return c
    else:
        print(f"  NOT const: non-trivial c-values = {sorted(nontriv)}")
        return None


def main():
    cases = [
        (10, 111, 58),
        (10, 481, 40),
        (10, 777, 488),
        (7, 25, 21),
        (7, 38, 29),
        (7, 80, 71),
        (7, 86, 19),
        (7, 100, 19),
        (7, 228, 59),
        (7, 516, 271),
        (7, 912, 431),
        (8, 117, None),
        (8, 331, None),
        (8, 399, None),
        (16, 273, None),
    ]
    results = []
    for (b, D, c0) in cases:
        r = analyze(b, D, c0)
        results.append((b, D, r))
        print()
    print("=" * 70)
    print("SUMMARY (const-c only):")
    print("=" * 70)
    for (b, D, c) in results:
        fac = factorint(D)
        parts = []
        allqr = True
        for p, e in sorted(fac.items()):
            if p == 2:
                sol2 = sol_mod_2e(c, e)
                parts.append(f"2^{e}:sol={sol2}")
                if sol2 == 0:
                    allqr = False
            else:
                L = legendre(c, p)
                parts.append(f"{p}:{L:+d}")
                if L != 1:
                    allqr = False
        has1mod4 = any(p % 4 == 1 for p in fac)
        has2 = 2 in fac
        print(f"base {b:>2}  D={D:<4} c={c:<4} fac={dict(sorted(fac.items()))}  "
              f"[{' '.join(parts)}]  QR-all={allqr}  has_p=1mod4={has1mod4}  has_2={has2}")


if __name__ == "__main__":
    main()
