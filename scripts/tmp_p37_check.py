"""P37 check v3: holographic window reconstruction for 1/P periods.
Two regimes:
(a) conditional: knowing P, does a window of k digits pin the remainder r_s?
    (b^k > P  ->  interval width P/b^k < 1  -> unique)
(b) unconditional: given only the k-gram X, how many pairs (P', s') with
    P' <= N (prime, full reptend) produce the same window? Expected ~ N^2/(2 b^k).
    Threshold for uniqueness ~ k = 2 log_b N + 1  (cf. BBS: 2|P|+1 digits).
"""
import math, time

def is_prime(p):
    if p < 2: return False
    if p % 2 == 0: return p == 2
    d = 3
    while d * d <= p:
        if p % d == 0: return False
        d += 2
    return True

def order(b, P):
    x = b % P
    if x == 0: return 0
    r = x
    for t in range(1, P):
        if r == 1: return t
        r = (r * x) % P
    return 0

def period(P, b):
    """returns (digits, pre_remainders)"""
    d, pre = [], []
    r = 1 % P
    for _ in range(P - 1):
        pre.append(r)
        d.append((b * r) // P)
        r = (b * r) % P
    return d, pre

def window_recover_conditional(P, b, d, pre, k):
    """(a) window of k digits -> unique r_s when b^k > P; check all windows."""
    T = len(d)
    dd, pr = d + d, pre + pre
    ok = tot = 0
    for s in range(T):
        tot += 1
        X = 0
        for j in range(k):
            X = X * b + dd[s + j]
        # r_s is the unique integer in [X*P/b^k, (X+1)*P/b^k)
        r_s = math.ceil(X * P / b**k)
        if X * P <= b**k * r_s < (X + 1) * P and 0 < r_s < P and r_s == pr[s]:
            ok += 1
    return ok, tot

def unconditional_collisions(b, N, d, pre, X_target, k):
    """(b) count pairs (P', s') with P' <= N full reptend whose window (len k) == X_target."""
    hits = []
    t0 = time.time()
    for P2 in range(3, N + 1):
        if not is_prime(P2): continue
        if order(b, P2) != P2 - 1: continue
        if time.time() - t0 > 24:
            break
        d2, pre2 = period(P2, b)
        dd2 = d2 + d2
        for s in range(P2 - 1):
            X = 0
            for j in range(k):
                X = X * b + dd2[s + j]
            if X == X_target:
                hits.append((P2, s))
    return hits

def main():
    b = 10
    N = 600
    print("=== (a) conditional: window pins r_s iff b^k > P ===")
    for P in [7, 17, 19, 97, 109, 193, 389, 593]:
        if order(b, P) != P - 1:
            continue
        d, pre = period(P, b)
        k = int(math.log(P, b)) + 1  # minimal k with b^k > P
        for kk in [k - 1, k, k + 1]:
            ok, tot = window_recover_conditional(P, b, d, pre, kk)
            print(f"  P={P} k={kk}: {ok}/{tot} windows pin r_s")
    print("=== (b) unconditional: collisions of a k-gram among full-reptend P <= 600 (b=10) ===")
    P = 389
    d, pre = period(P, b)
    for s_sel in [0, 1]:
        for k in range(1, 8):
            X = 0
            for j in range(k):
                X = X * b + d[(s_sel + j) % len(d)]
            hits = unconditional_collisions(b, N, d, pre, X, k)
            ntrue = [(P2, s2) for (P2, s2) in hits if P2 == P and s2 == s_sel]
            print(f"  window start s={s_sel}, k={k}, gram={X}: {len(hits)} matching (P',s') pairs "
                  f"(expect ~{N*N/(2*b**k):.1f}), true pair present: {len(ntrue) > 0}, "
                  f"first hits: {hits[:3]}")
    # uniqueness threshold: 2*log_b(N)+1
    print(f"  theoretical threshold k = 2*log_{b}({N})+1 = {2*math.log(N, b)+1:.2f}")

if __name__ == "__main__":
    main()
