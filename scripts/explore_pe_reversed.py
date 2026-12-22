"""
Research M9 / S71-extension (2026-08-13):
FULL characterization of prime powers P^e with reversed pairs.

Scope: ALL P^e <= 10^4 (e >= 1), bases b = 2..10, T = ord_{P^e}(b) <= 100.

Per case (b, D = P^e):
  1. multiplicative order T; skip if gcd(b,D)!=1, T<2 or T>100.
  2. Ground-truth pair search over cosets of <b> mod D (one representative per
     coset covers all units, because rotating the numerator rotates the period
     and reversal commutes with rotations up to a rotation):
       period p(m), rev = reversed digits as int,
       D_rev(m) = (b^T-1)/gcd(b^T-1, rev)  [denominator of the reversed period],
       pair exists  <=>  D_rev(m) = D  (partner m' = rev*D/(b^T-1)),
       nontrivial   <=>  rev(p) is NOT a rotation of p.
  3. Criterion (S71) for m=1:  D_rev(1/P^e) = P^e  <=>  (b^{T/2}+1)/P^e | rev(A)+1,
     where A = first half of the period of 1/P^e (T/2 digits), rev(A) = digit
     reversal (with leading zeros kept), when b^{T/2} == -1 (mod P^e) [9's property].
  4. Pattern analysis: e, P, ord_P(b), K = (b^{T/2}+1)/P^e, Wieferich exponent
     v = v_P(b^{ord_P(b)}-1).
"""
import time
from math import gcd

DEADLINE = 55.0  # seconds; abort gracefully and dump partial results
T0 = time.time()
TOUCH = T0


def deadline_ok():
    return time.time() - T0 < DEADLINE


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    if n >= 0:
        sieve[0] = 0
    if n >= 1:
        sieve[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(2, n + 1) if sieve[i]]


def factor(n):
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


def phi(n):
    for p in factor(n):
        n -= n // p
    return n


def order_mod(n, b):
    o = phi(n)
    for p in factor(o):
        while o % p == 0 and pow(b, o // p, n) == 1:
            o //= p
    return o


def period_digits(m, D, b, T):
    """Digits d_i = floor(b * r_i / D), r_i = m*b^i mod D, i = 0..T-1."""
    r = m % D
    out = []
    for _ in range(T):
        v = r * b
        out.append(v // D)
        r = v % D
    return out


def reverse_value(digits, b):
    rev = 0
    for d in reversed(digits):
        rev = rev * b + d
    return rev


def is_rotation(seq, revseq):
    """True if revseq is a rotation of seq (including seq itself = palindrome)."""
    T = len(seq)
    seq = list(seq)
    revseq = list(revseq)
    if seq == revseq:
        return True  # palindrome
    for j in range(1, T):
        if revseq == seq[j:] + seq[:j]:
            return True
    return False


def coset_reps(D, b, T):
    """One representative per coset of <b> in (Z/D)^* (only units)."""
    seen = set()
    reps = []
    for m in range(1, D):
        if gcd(m, D) != 1 or m in seen:
            continue
        reps.append(m)
        x = m
        for _ in range(T):
            seen.add(x)
            x = (x * b) % D
    return reps


def analyze_case(b, D, P, e):
    """Return dict with all info about reversed pairs for denominator D=P^e."""
    if gcd(b, D) != 1:
        return None
    T = order_mod(D, b)
    if T < 2 or T > 100:
        return None
    info = {'b': b, 'D': D, 'P': P, 'e': e, 'T': T, 'K': None, 'A': None,
            'revA_plus1': None, 'K_div': None, 'ord_P': None, 'v_P': None}

    # ---- m = 1: period, D_rev, criterion ----
    p1 = period_digits(1, D, b, T)
    rev1 = reverse_value(p1, b)
    G1 = gcd(b ** T - 1, rev1)
    Drev1 = (b ** T - 1) // G1
    info['D_rev_1'] = Drev1
    info['D_rev_eq_D'] = (Drev1 == D)

    info['nines'] = False
    info['crit'] = None
    if T % 2 == 0:
        bm = b ** (T // 2)
        if (bm + 1) % D == 0:
            info['nines'] = True
            K = (bm + 1) // D
            half = p1[:T // 2]
            A = 0
            for d in half:
                A = A * b + d
            revA = reverse_value(half, b)
            info['K'] = K
            info['A'] = A
            info['revA_plus1'] = revA + 1
            info['crit'] = ((revA + 1) % K == 0)
            info['K_div'] = ((revA + 1) // K) if info['crit'] else None
    else:
        info['K'] = None

    # ---- Wieferich exponent v_P(b^ord_P(b) - 1) ----
    if P != 2:
        tP = order_mod(P, b)
        n = b ** tP - 1
        v = 0
        while n % P == 0:
            n //= P
            v += 1
        info['ord_P'] = tP
        info['v_P'] = v
    else:
        info['ord_P'] = None
        info['v_P'] = None

    # ---- ground truth pair search over coset representatives ----
    any_pair = False
    nontrivial_pair = False
    pair_rep = None          # representative m that has a pair
    partner_rep = None       # partner numerator m'
    nontrivial_rep = None    # representative with nontrivial pair
    nontrivial_partner = None
    M = b ** T - 1
    for m in coset_reps(D, b, T):
        p = period_digits(m, D, b, T)
        rev = reverse_value(p, b)
        G = gcd(M, rev)
        if (M // G) == D:
            any_pair = True
            mp = rev * D // M          # partner numerator (exact integer)
            if pair_rep is None:
                pair_rep, partner_rep = m, mp
            if not is_rotation(p, tuple(reversed(p))):
                nontrivial_pair = True
                if nontrivial_rep is None:
                    nontrivial_rep, nontrivial_partner = m, mp
    info['any_pair'] = any_pair
    info['nontrivial_pair'] = nontrivial_pair
    info['pair_sample'] = (pair_rep, partner_rep)
    info['nontriv_sample'] = (nontrivial_rep, nontrivial_partner)
    return info


def main():
    primes = primes_upto(10000)
    # prime powers P^e <= 10^4, e >= 2
    pp = []
    for P in primes:
        q = P * P
        e = 2
        while q <= 10000:
            pp.append((P, e, q))
            e += 1
            q *= P
    print(f"prime powers with e>=2 and value<=10000: {len(pp)}")

    results = []      # e >= 2
    results_e1 = []   # e = 1 (primes), criterion + spot ground truth
    for b in range(2, 11):
        for (P, e, D) in pp:
            if not deadline_ok():
                print("DEADLINE hit; dumping partial results")
                break
            r = analyze_case(b, D, P, e)
            if r is not None:
                results.append(r)
        if not deadline_ok():
            break

    # e = 1: primes P <= 10^4 with T <= 100 (criterion pass is cheap)
    for b in range(2, 11):
        for P in primes:
            if not deadline_ok():
                print("DEADLINE hit in e=1 pass")
                break
            if P > 10000:
                break
            r = analyze_case(b, P, P, 1)
            if r is not None:
                # full ground truth is O(P-1) per case; do it for all e=1
                # (sum over 1229 primes x 9 bases x ~P/2 ... guarded by deadline)
                results_e1.append(r)
        if not deadline_ok():
            break

    # ---------------- REPORT ----------------
    lines = []
    add = lines.append
    add("=" * 100)
    add("M9 / S71-extension: reversed pairs in prime powers P^e <= 10^4, bases 2..10, T<=100")
    add(f"generated {time.strftime('%Y-%m-%d %H:%M:%S')}; e>=2 cases: {len(results)}; e=1 cases: {len(results_e1)}")
    add("Definitions: pair = (m, m') units mod D with rev(period(m)) = period(m');")
    add("  nontrivial = rev is NOT a rotation; D_rev(1/D) = (b^T-1)/gcd(b^T-1, rev(period(1/D))).")
    add("")

    # verify HZ4 and criterion
    add("--- VERIFICATION: HZ4 (pairs exist <=> D_rev(1/D) = D) ---")
    bad_hz4 = []
    for r in results + results_e1:
        if r['any_pair'] != r['D_rev_eq_D']:
            bad_hz4.append(r)
    add(f"e>=2 + e=1 cases checked: {len(results)+len(results_e1)}, violations: {len(bad_hz4)}")
    for r in bad_hz4:
        add(f"   VIOLATION b={r['b']} D={r['D']} T={r['T']} any_pair={r['any_pair']} D_rev_eq_D={r['D_rev_eq_D']} D_rev_1={r['D_rev_1']}")
    add("")
    add("--- VERIFICATION: HZ4 restricted to NONTRIVIAL pairs ---")
    bad_hz4_nt = []
    for r in results + results_e1:
        if r['nontrivial_pair'] and not r['D_rev_eq_D']:
            bad_hz4_nt.append(r)
    add(f"cases with nontrivial pair but D_rev(1/D)!=D: {len(bad_hz4_nt)}")
    for r in bad_hz4_nt:
        add(f"   VIOLATION b={r['b']} D={r['D']} T={r['T']} D_rev_1={r['D_rev_1']} "
            f"nontriv_sample={r['nontriv_sample']}")
    add("")

    add("--- VERIFICATION: S71 criterion on m=1 (D_rev(1/D)=D <=> K | rev(A)+1) ---")
    bad_crit = []
    for r in results + results_e1:
        if r['nines']:
            if r['crit'] != r['D_rev_eq_D']:
                bad_crit.append(r)
    add(f"cases with 9's property: {sum(1 for r in results+results_e1 if r['nines'])}, "
        f"criterion violations: {len(bad_crit)}")
    for r in bad_crit:
        add(f"   VIOLATION b={r['b']} D={r['D']} T={r['T']} K={r['K']} revA+1={r['revA_plus1']} "
            f"crit={r['crit']} D_rev_eq_D={r['D_rev_eq_D']} D_rev_1={r['D_rev_1']}")
    add("")

    add("--- ALL cases with ANY reversed pair (D_rev(1/D) = D), e>=2 ---")
    anyl = sorted([r for r in results if r['any_pair']], key=lambda r: (r['D'], r['b']))
    for r in anyl:
        add(f"   {r['D']} = {r['P']}^{r['e']}  base {r['b']}  T={r['T']}  ord_P={r['ord_P']}  "
            f"v_P={r['v_P']}  K={r['K']}  D_rev_1={r['D_rev_1']}  pair={r['pair_sample']} "
            f"nontrivial={r['nontrivial_pair']}")
    if not anyl:
        add("   (none)")
    add("")

    add("--- ALL cases with NONTRIVIAL reversed pair, e>=2 ---")
    nt = sorted([r for r in results if r['nontrivial_pair']], key=lambda r: (r['D'], r['b']))
    for r in nt:
        add(f"   {r['D']} = {r['P']}^{r['e']}  base {r['b']}  T={r['T']}  ord_P={r['ord_P']}  "
            f"K={r['K']}  rev(A)+1={r['revA_plus1']}  pair sample={r['nontriv_sample']}")
    if not nt:
        add("   (none)")
    add("")

    # full pair enumeration (exact counts) for cases with pairs
    add("--- EXACT PAIR COUNTS (full unit enumeration) for cases with pairs, e>=2 ---")
    for r in anyl:
        b, D, T = r['b'], r['D'], r['T']
        M = b ** T - 1
        pairs = set()
        nontriv_pairs = set()
        for m in range(1, D):
            if gcd(m, D) != 1:
                continue
            p = period_digits(m, D, b, T)
            rev = reverse_value(p, b)
            if (M // gcd(M, rev)) == D:
                mp = rev * D // M
                if mp != m:
                    key = frozenset((m, mp))
                    if is_rotation(p, tuple(reversed(p))):
                        pairs.add(key)
                    else:
                        pairs.add(key)
                        nontriv_pairs.add(key)
        add(f"   {D} = {r['P']}^{r['e']} base {b}: total pairs={len(pairs)}, "
            f"nontrivial={len(nontriv_pairs)}; sample={sorted(sorted(s) for s in nontriv_pairs)[:4] if nontriv_pairs else sorted(sorted(s) for s in pairs)[:4]}")
    add("")

    # e = 1 summary
    add("--- e=1 (primes) with ANY reversed pair (D_rev(1/P)=P), T<=100 ---")
    e1 = sorted([r for r in results_e1 if r['any_pair']], key=lambda r: (r['P'], r['b']))
    add(f"count: {len(e1)}")
    for r in e1[:80]:
        add(f"   P={r['P']} base {r['b']} T={r['T']} K={r['K']} nontrivial={r['nontrivial_pair']}")
    if len(e1) > 80:
        add(f"   ... ({len(e1)-80} more)")
    add("")
    add("--- e=1 (primes) with NONTRIVIAL reversed pair, T<=100 ---")
    e1nt = sorted([r for r in results_e1 if r['nontrivial_pair']], key=lambda r: (r['P'], r['b']))
    add(f"count: {len(e1nt)}; list:")
    add("   " + ", ".join(f"{r['P']}(b{r['b']},T={r['T']})" for r in e1nt))
    add("")

    # pattern stats
    add("--- PATTERN ANALYSIS (e>=2, pairs) ---")
    for r in anyl:
        add(f"   e={r['e']} P={r['P']} b={r['b']} T={r['T']} ord_P={r['ord_P']} K={r['K']} "
            f"(b^{r['T']//2}+1)/D={r['K']} | rev(A)+1: {r['crit']}")
    add("")
    add("Hypothesis checks (e>=2):")
    add("   H1: only e=2 powers have pairs: " +
        str(all(r['e'] == 2 for r in anyl)))
    add("   H2: ord_P(b) even for all with pairs: " +
        str(all(r['ord_P'] is not None and r['ord_P'] % 2 == 0 for r in anyl)))
    add("   H3: K = (b^{T/2}+1)/P^e small (K <= 2): " +
        str(all(r['K'] is not None and r['K'] <= 2 for r in anyl)))

    out = "\n".join(lines)
    with open(__file__.rsplit('/', 1)[0] + '/pe_rev_results.txt', 'w') as f:
        f.write(out)
    print(out[:6000])
    print("\n... full report in ath/research/pe_rev_results.txt")
    print(f"elapsed {time.time()-T0:.1f}s")


if __name__ == "__main__":
    main()
