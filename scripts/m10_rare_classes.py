#!/usr/bin/env python3
"""
M10 (HY-5 / S34 extension): rare length classes of cyclic primes.

Definitions (project ath/, base 10):
  P = 17 (full reptend, ord_17(10) = 16), P = 19 (ord_19(10) = 18).
  For length parameter L and numerator j in 1..P-1 define the L-block
      n(j, L) = floor(j * 10^L / P)      (the "cyclic" number of length ~L).
  T8/S29: L == 0 (mod P-1)  =>  n(j, L) composite for all j  (guaranteed hole).
  HY-5/S34: class L == 7 (mod 16) for P=17 and L == 11 (mod 18) for P=19
  are EMPTY (no primes among all j) up to L = 400..600.

A covering modulus for (P, r, j) is a prime q with
      n(j, L) == 0 (mod q)  for ALL L == r (mod P-1).
  Exact test: n == 0 (mod q)  <=>  (j*10^L mod P*q) < P.
  (A6/HY-5: for P=17, r=7 single-prime coverings exist for all j except
   j in {4,6,8,11,13,16}; q=5 for j=1,2; q=3 for j=3,5,7,10,12,14;
   q=101 for j=9; q=11 for j=15.)

This script:
  * finds single-prime covering moduli q <= COVER_LIMIT for each j;
  * computes the expected number of primes per class
        E = sum_{L == r (mod P-1), L <= LMAX} (P-1) / (L * ln 10)
    and E_free over uncovered j only; p-value = exp(-E_free) (Poisson);
  * runs PRP (Miller-Rabin via gmpy2) over uncovered j for L <= LMAX=10^4,
    with checkpointing + deadline control (each run < ~40 s, resumes on re-run).
"""
import json
import math
import os
import sys
import time

import gmpy2

HERE = os.path.dirname(os.path.abspath(__file__))
STATE_FILE = os.path.join(HERE, "m10_rare_classes_state.json")
COV_FILE = os.path.join(HERE, "m10_rare_classes_covers.json")

LMAX = 10_000          # hard deadline for L
COVER_LIMIT = 10_000   # single-prime covering moduli checked up to q
DEADLINE = 38.0        # seconds per run (run-tool timeout is 60 s)
LOG10 = math.log(10.0)

PROBLEMS = [
    {"P": 17, "r": 7},
    {"P": 19, "r": 11},
]


# ---------------------------------------------------------------- small primes
def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray([0]) * len(s[i * i::i])
    return [i for i in range(n + 1) if s[i]]


SMALL_PRIMES = sieve(1_000_000)  # for trial division


# ---------------------------------------------------------------- order mod m
def order_mod(a, m):
    """order of a modulo m (m >= 2, gcd(a, m) = 1); factors of phi via trial."""
    n = m
    phi = m
    for q in SMALL_PRIMES:
        if q * q > n:
            break
        if n % q == 0:
            phi = phi // q * (q - 1)
            while n % q == 0:
                n //= q
    if n > 1:
        phi = phi // n * (n - 1)
    order = phi
    n = phi
    for q in SMALL_PRIMES:
        if q * q > n:
            break
        if n % q == 0:
            while order % q == 0 and pow(a, order // q, m) == 1:
                order //= q
            while n % q == 0:
                n //= q
    if n > 1:
        if order % n == 0 and pow(a, order // n, m) == 1:
            order //= n
    return order


# ---------------------------------------------------------------- covers
def covering_q(P, r, j, limit):
    """Smallest prime q <= limit such that n(j,L)==0 (mod q) for all
    L == r (mod P-1); return None if none found.

    n == 0 (mod q)  <=>  (j*10^L mod P*q) < P.
    Sequence period = ord_{P*q}(10) = lcm(P-1, ord_q(10)) = (P-1)*o/g,
    L takes o/g distinct residues (o = ord_q(10), g = gcd(P-1, o)).
    """
    step = P - 1
    for q in SMALL_PRIMES:
        if q > limit:
            return None
        if q == P:
            continue
        pq = P * q
        L0 = r % step
        if 10 % q == 0:
            # q | 10: 10^L == 0 (mod q) for L >= 1, so x_L depends only on
            # L mod (P-1); one value per class.
            x = (j * pow(10, L0, pq)) % pq
            if x < P:
                return q
            continue
        o = order_mod(10, q)
        g = math.gcd(step, o)
        m = o // g
        # x_L = j*10^L mod pq, iterate with step multiplier
        c = pow(10, step, pq)          # 10^step mod pq
        x = (j * pow(10, L0, pq)) % pq
        ok = True
        for _ in range(m):
            if x >= P:
                ok = False
                break
            x = (x * c) % pq
        if ok:
            return q
    return None


def compute_covers():
    if os.path.exists(COV_FILE):
        with open(COV_FILE) as f:
            covers = json.load(f)
        return covers
    covers = {}
    for pr in PROBLEMS:
        P, r = pr["P"], pr["r"]
        jc = {}
        for j in range(1, P):
            q = covering_q(P, r, j, COVER_LIMIT)
            jc[str(j)] = q
        covers[f"{P}_{r}"] = {"P": P, "r": r, "cover_by_j": jc,
                              "uncovered": [j for j in range(1, P) if jc[str(j)] is None],
                              "limit": COVER_LIMIT}
    with open(COV_FILE, "w") as f:
        json.dump(covers, f, indent=1)
    return covers


# ---------------------------------------------------------------- expectations
def expectations(covers):
    out = {}
    for pr in PROBLEMS:
        P, r = pr["P"], pr["r"]
        n_cand = P - 1
        E = 0.0
        nL = 0
        for L in range(r, LMAX + 1, P - 1):
            E += n_cand / (L * LOG10)
            nL += 1
        unc = covers[f"{P}_{r}"]["uncovered"]
        E_free = E * len(unc) / n_cand
        out[f"{P}_{r}"] = {
            "P": P, "r": r, "nL": nL, "candidates_per_L": n_cand,
            "E_total_class": E, "n_uncovered": len(unc), "E_free": E_free,
            "p_free_empty_poisson": math.exp(-E_free),
            "p_total_empty_poisson": math.exp(-E),
        }
    return out


# ---------------------------------------------------------------- PRP
def is_prp(n):
    """Probable prime: trial division + Miller-Rabin (gmpy2)."""
    if not gmpy2.is_prime(n, 1):
        return False
    return gmpy2.is_prime(n, 25)


def search_once(covers, state, t0):
    """Continue search until done or deadline. Mutates state, returns True if all done."""
    all_done = True
    for pr in PROBLEMS:
        P, r = pr["P"], pr["r"]
        key = f"{P}_{r}"
        unc = covers[key]["uncovered"]
        st = state.setdefault(key, {"last_L": r, "found": {}, "done": []})
        found = st["found"]
        L0 = max(st["last_L"], r)
        for L in range(L0, LMAX + 1, P - 1):
            pending = [j for j in unc if str(j) not in found]
            if not pending:
                st["last_L"] = L + (P - 1)
                continue
            pw = gmpy2.mpz(10) ** L
            for j in pending:
                n = (j * pw) // P
                if is_prp(n):
                    found[str(j)] = {"L": L, "n": str(n)}
                    print(f"  FOUND P={P} L={L} j={j} n={str(n)[:40]}...", flush=True)
                if time.time() - t0 > DEADLINE:
                    st["last_L"] = L  # restart from this L (same L re-check of remaining j is cheap)
                    all_done = False
                    save_state(state)
                    return False
            st["last_L"] = L + (P - 1)
        all_done = all_done and (len(found) >= len(unc) or
                                 st["last_L"] > LMAX)
    save_state(state)
    return all_done


def save_state(state):
    with open(STATE_FILE, "w") as f:
        json.dump(state, f, indent=1)


def main():
    t0 = time.time()
    covers = compute_covers()
    print("=" * 70)
    print("M10 rare length classes: covers")
    for key, cv in covers.items():
        print(f"  P={cv['P']} r={cv['r']} (limit q<={cv['limit']}):")
        for j, q in cv["cover_by_j"].items():
            print(f"    j={j:>2}: cover q={q}")
        print(f"    UNCOVERED j: {cv['uncovered']}")
    print()
    exp = expectations(covers)
    print("Expectations (L <= %d):" % LMAX)
    for key, e in exp.items():
        print(f"  P={e['P']} r={e['r']}: nL={e['nL']}, E_total={e['E_total_class']:.3f}, "
              f"E_free({e['n_uncovered']} j)={e['E_free']:.3f}, "
              f"p_free={e['p_free_empty_poisson']:.3f}")
    print()

    if os.path.exists(STATE_FILE):
        with open(STATE_FILE) as f:
            state = json.load(f)
    else:
        state = {}
    done = search_once(covers, state, t0)
    print("=" * 70)
    for key, st in state.items():
        print(f"  {key}: last_L={st.get('last_L')}, found={st.get('found')}, done_j={sorted(st.get('done', []))}")
    print(f"  elapsed={time.time()-t0:.1f}s, all_done={done}")
    if done:
        print("SEARCH COMPLETE (L <= %d)" % LMAX)


if __name__ == "__main__":
    main()
