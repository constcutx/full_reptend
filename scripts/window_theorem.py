"""M18 / P37 formalization: WINDOW THEOREM for 1/P periods (holographic window).

Theorem (T36, conditional): for full reptend (P, b) [b a primitive root mod P],
two positions i, j with the same window of k = floor(log_b P) + 1 consecutive
digits force r_i = r_j  (equivalently i == j mod (P-1)).  The k-window map is a
bijection between residues/positions and their windows.

Numerical verification here (plain python3, no gmpy2), P <= 1000, ALL bases:

  Part A: for every full-reptend pair (P, b), P <= 1000, b in [2, P-1] (this
          covers every distinct base, since digits depend on b mod P only):
            - identity  X_i = floor(b^k r_i / P)            (lemma 2)
            - injectivity of the K-window map (theorem)
            - exact reconstruction r_i = ceil(X_i P / b^k)  (lemma 3)
            - k_min = minimal window length distinguishing all residues,
              checked against the pigeonhole bound b^k >= P-1 and brute
              forced on a subsample (P <= 60).
  Part B: universality (no full-reptend needed): f_K(r) = floor(b^K r/P) is
          injective on {1..P-1} for EVERY prime P, b (P <= 300).
  Part C: BBS (Blum-Blum-Shub 1986, Theorem 2 / Problem 4): unconditional
          recovery of (P, s) from 2|P|+1 = 2K+1 digits via continued
          fractions; verified for all FR primes P <= 1000 (b = 10, 2, 7),
          plus the sharpened k = 2K case.
  Part D: empirical unconditional threshold: minimal k making each window
          unique among ALL full-reptend windows (P' <= 1000, same base).
          Compared with the expected-collision formula k ~ log_b W,
          W ~ A(b) N^2 / (2 ln N)  -> ratio ~ 1.4-1.5 vs log_b N at N = 10^3.

Convention (project): r_0 = 1, r_{i+1} = b r_i mod P, digit d_i = floor(b r_i / P).
"""
import math
import time
from collections import Counter

OUT = "ath/research/window_theorem_results.txt"
CKPT = "ath/research/window_theorem_ckpt_v3.txt"


# ---------------------------------------------------------------- utilities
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


def factorize(n):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            fs.append((d, e))
        d += 1
    if n > 1:
        fs.append((n, 1))
    return fs


def divisors(n):
    fs = factorize(n)
    divs = [1]
    for (p, e) in fs:
        divs = [d * p ** j for d in divs for j in range(e + 1)]
    return sorted(divs)


def order(b, P, divs_cache=None):
    """ord_P(b), via divisors of P-1 (fast pow)."""
    e = b % P
    if e == 0:
        return 0
    divs = divs_cache if divs_cache is not None else divisors(P - 1)
    for d in divs:
        if pow(e, d, P) == 1:
            return d
    return 0


def digits(P, b):
    """digits d_i and remainders r_i of 1/P base b (period P-1)."""
    d, rem = [], []
    r = 1 % P
    for _ in range(P - 1):
        rem.append(r)
        d.append((b * r) // P)
        r = (b * r) % P
    return d, rem


def n_digits_b(P, b):
    """K = number of base-b digits of P = floor(log_b P) + 1."""
    K, x = 0, 1
    while x < P:
        x *= b
        K += 1
    return K


def grams_list(d, b, k):
    """list of all k-gram integer values over the cyclic digit string d.
    Exact even with leading zeros: tracks the leading digit explicitly."""
    T = len(d)
    Bkm = b ** (k - 1)
    dlong = d * (k // T + 2)
    X = 0
    for j in range(k):
        X = X * b + dlong[j]
    out = [0] * T
    out[0] = X
    lead = 0
    for i in range(1, T):
        X = (X - dlong[lead] * Bkm) * b + dlong[i + k - 1]
        lead = i
        out[i] = X
    return out


# ------------------------------------------------------------------- Part A
def part_a(checkpoint):
    """All full-reptend pairs (P, b), P <= 1000 prime, b in [2, P-1]."""
    t0 = time.time()
    done = set()
    try:
        with open(checkpoint) as fh:
            done = {int(x) for x in fh.read().split()}
    except Exception:
        pass

    primes = [P for P in range(3, 1001) if is_prime(P)]
    tot_pairs = 0
    all_ok = True
    kmin_eq_K = 0
    kmin_less = []          # (P, b, K, kmin)
    ident_fail = []
    recon_fail = []
    inj_fail = []
    brute_checked = 0

    fh = open(checkpoint, "a")
    try:
        for P in primes:
            if P in done:
                continue
            divs = divisors(P - 1)
            for b in range(2, P):
                if order(b, P, divs) != P - 1:
                    continue
                tot_pairs += 1
                K = n_digits_b(P, b)
                d, rem = digits(P, b)
                B = b ** K

                # theorem checks at k = K (identity, injectivity, reconstruction)
                gl = grams_list(d, b, K)
                seen = set()
                ok = True
                for i in range(P - 1):
                    X = gl[i]
                    r = rem[i]
                    if X != (B * r) // P:
                        ident_fail.append((P, b, i, X, (B * r) // P))
                        ok = False
                    if X in seen:
                        inj_fail.append((P, b, i, X))
                        ok = False
                    seen.add(X)
                    if (X * P + B - 1) // B != r:
                        recon_fail.append((P, b, i, r, (X * P + B - 1) // B))
                        ok = False
                    if not ok:
                        break
                if not ok:
                    all_ok = False

                # minimal window: pigeonhole says k_min in {K-1, K};
                # k_min = K-1 possible only if b^{K-1} >= P-1  <=>  P = b^{K-1}+1
                kmin = K
                if b ** (K - 1) == P - 1:
                    gl2 = grams_list(d, b, K - 1)
                    if len(set(gl2)) == P - 1:
                        kmin = K - 1
                if kmin == K:
                    kmin_eq_K += 1
                else:
                    kmin_less.append((P, b, K, kmin))

                # brute-force k_min on a subsample (validates the pigeonhole shortcut)
                if P <= 60:
                    brute_checked += 1
                    kb = None
                    for k in range(1, K + 1):
                        if len(set(grams_list(d, b, k))) == P - 1:
                            kb = k
                            break
                    if kb != kmin:
                        print("BRUTE MISMATCH", P, b, kb, kmin)
                        all_ok = False

            fh.write(str(P) + "\n")
            fh.flush()
            if time.time() - t0 > 22:
                print(f"  [part A deadline] finished through P={P}, "
                      f"pairs so far={tot_pairs}, {time.time()-t0:.1f}s")
                return False, dict(
                    tot_pairs=tot_pairs, all_ok=all_ok, kmin_eq_K=kmin_eq_K,
                    kmin_less=kmin_less, ident_fail=ident_fail[:5],
                    recon_fail=recon_fail[:5], inj_fail=inj_fail[:5],
                    brute_checked=brute_checked)
    finally:
        fh.close()

    return True, dict(
        tot_pairs=tot_pairs, all_ok=all_ok, kmin_eq_K=kmin_eq_K,
        kmin_less=kmin_less, ident_fail=ident_fail[:5],
        recon_fail=recon_fail[:5], inj_fail=inj_fail[:5],
        brute_checked=brute_checked)


# ------------------------------------------------------------------- Part B
def part_b(Pmax=300):
    """Injectivity of f_K on {1..P-1} for every prime P <= Pmax, every base b."""
    t0 = time.time()
    fails = []
    ncases = 0
    for P in range(3, Pmax + 1):
        if not is_prime(P):
            continue
        for b in range(2, P):
            K = n_digits_b(P, b)
            B = b ** K
            seen = set()
            ok = True
            for r in range(1, P):
                v = (B * r) // P
                if v in seen:
                    ok = False
                    break
                seen.add(v)
            ncases += 1
            if not ok:
                fails.append((P, b, K))
                if len(fails) > 5:
                    return ncases, fails
        if time.time() - t0 > 20:
            return ncases, fails + [("DEADLINE", P, 0)]
    return ncases, fails


# ------------------------------------------------------------------- Part C
def convergents(num, den, limit_q):
    """yield convergents (p, q) of num/den with q <= limit_q."""
    a, m = num, den
    h0, h1 = 0, 1
    k0, k1 = 1, 0
    while m:
        q_ = a // m
        h0, h1 = h1, q_ * h1 + h0
        k0, k1 = k1, q_ * k1 + k0
        if k1 > limit_q:
            break
        yield h1, k1
        a, m = m, a % m
        if m == 0:
            break


def part_c(b, Pmax=1000, with_plus_one=True):
    """BBS continued-fraction recovery. k = 2K+1 (plus one) or 2K (sharp).
    Returns (success, total, multi_hit)."""
    succ = 0
    tot = 0
    multi = 0
    for P in range(3, Pmax + 1):
        if not is_prime(P):
            continue
        if order(b, P) != P - 1:
            continue
        K = n_digits_b(P, b)
        k = 2 * K + (1 if with_plus_one else 0)
        d, rem = digits(P, b)
        T = len(d)
        dlong = d * (k // T + 2)
        Bk = b ** k
        limit_q = b ** K
        for s in range(P - 1):
            X = 0
            for j in range(k):
                X = X * b + dlong[s + j]
            hits = []
            for (p, q) in convergents(X, Bk, limit_q):
                # is p/q in [X/Bk, (X+1)/Bk) ?
                if X * q <= Bk * p <= (X + 1) * q - 1:
                    hits.append((p, q))
            tot += 1
            target = (rem[s], P)
            if target in hits:
                if len(hits) == 1:
                    succ += 1
                else:
                    multi += 1
    return succ, tot, multi


# ------------------------------------------------------------------- Part D
def part_d(b, Pmax=1000, kmax=None):
    """Empirical unconditional threshold: minimal k making each window unique
    among all full-reptend windows (P' <= Pmax, base b)."""
    fr = []
    for P in range(3, Pmax + 1):
        if not is_prime(P):
            continue
        e = b % P
        if e >= 2 and order(e, P) == P - 1:
            fr.append(P)
    W = sum(P - 1 for P in fr)
    if W == 0:
        return dict(b=b, fr_count=0, W=0, kmax=0, mean_k=0, max_k=0,
                    mean_ratio=0, max_ratio=0, missing=0, theory=0,
                    theory_ratio_N=0)
    if kmax is None:
        kmax = int(math.log(W, b)) + 8

    data = []
    for P in fr:
        d, rem = digits(P, b)
        per = {}
        for k in range(1, kmax + 1):
            per[k] = grams_list(d, b, k)
        data.append((P, per))

    kstar = {}
    for k in range(1, kmax + 1):
        cnt = Counter()
        for P, per in data:
            for x in per[k]:
                cnt[x] += 1
        for P, per in data:
            for s in range(P - 1):
                if (P, s) not in kstar and cnt[per[k][s]] == 1:
                    kstar[(P, s)] = k
    missing = W - len(kstar)
    ks = list(kstar.values())
    mean_k = sum(ks) / len(ks)
    mx = max(ks)
    ratios = [kstar[(P, s)] / (math.log(P, b))
              for (P, per) in data for s in range(P - 1) if (P, s) in kstar]
    mean_ratio = sum(ratios) / len(ratios)
    mx_ratio = max(ratios)
    return dict(
        b=b, fr_count=len(fr), W=W, kmax=kmax, mean_k=mean_k, max_k=mx,
        mean_ratio=mean_ratio, max_ratio=mx_ratio, missing=missing,
        theory=math.ceil(math.log(W, b)),
        theory_ratio_N=math.ceil(math.log(W, b)) / math.log(Pmax, b))


# -------------------------------------------------------------------- main
def main():
    t_start = time.time()
    with open(OUT, "w") as out:
        w = out.write
        w("WINDOW THEOREM — numerical verification (P37/M18)\n")
        w("run: python3 ath/research/window_theorem.py\n")
        w(f"time: {time.strftime('%Y-%m-%d %H:%M:%S')}\n\n")

        # ---- Part A
        w("=" * 70 + "\nPART A: full-reptend pairs (P,b), P<=1000, all bases\n")
        print("Part A ...")
        finished, stats = part_a(CKPT)
        w(f"total full-reptend pairs checked: {stats['tot_pairs']}\n")
        w(f"all window checks (identity + injectivity + reconstruction) OK: "
          f"{stats['all_ok']}\n")
        w(f"identity failures: {len(stats['ident_fail'])} {stats['ident_fail']}\n")
        w(f"injectivity failures at k=K: {len(stats['inj_fail'])} {stats['inj_fail']}\n")
        w(f"reconstruction failures: {len(stats['recon_fail'])} {stats['recon_fail']}\n")
        w(f"k_min == K = floor(log_b P)+1 for {stats['kmin_eq_K']} pairs\n")
        w(f"k_min == K-1 (sharp improvement) for {len(stats['kmin_less'])} pairs: "
          f"{stats['kmin_less']}\n")
        w(f"brute-force cross-check on P<=60: {stats['brute_checked']} pairs, "
          f"mismatches printed above if any\n")
        w(f"completed all primes: {finished}\n\n")

        # ---- Part B
        w("=" * 70 + "\nPART B: injectivity of f_K(r)=floor(b^K r/P) on {1..P-1}\n"
          "(universal statement, NO full-reptend assumption), primes P<=300\n")
        print("Part B ...")
        ncases, fails = part_b(300)
        w(f"cases checked: {ncases}, failures: {len(fails)} {fails[:5]}\n\n")

        # ---- Part C
        w("=" * 70 + "\nPART C: BBS unconditional recovery via continued fractions\n")
        print("Part C ...")
        for b in (10, 2, 7):
            for plus in (True, False):
                s, t_, m = part_c(b, 1000, with_plus_one=plus)
                tag = "2K+1 (BBS bound)" if plus else "2K   (sharpened)"
                w(f"  b={b:2d}  k={tag:18s}: {s}/{t_} windows recovered exactly"
                  f" (multi-hit: {m})\n")
            w("\n")
        w("\n")

        # ---- Part D
        w("=" * 70 + "\nPART D: empirical unconditional threshold\n")
        w("universe: all full-reptend (P', s) with P' <= 1000, same base\n")
        print("Part D ...")
        for b in (10, 2, 3, 5, 7, 6):
            r = part_d(b)
            w(f"  b={r['b']:2d}: FR primes={r['fr_count']:3d}, windows W={r['W']}, "
              f"mean k*={r['mean_k']:.2f}, max k*={r['max_k']}, "
              f"mean k*/log_b(P)={r['mean_ratio']:.2f}, "
              f"max k*/log_b(P)={r['max_ratio']:.2f}, "
              f"missing(>{r['kmax']})={r['missing']}\n")
            w(f"       theory k*=ceil(log_b W)={r['theory']}, "
              f"ratio to log_b(1000)={r['theory_ratio_N']:.2f} "
              f"(the '1.4' figure)\n\n")

    print(f"total time {time.time()-t_start:.1f}s; results -> {OUT}")


if __name__ == "__main__":
    main()
