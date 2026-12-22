# -*- coding: utf-8 -*-
"""
M7-ext: проверка const-D за пределами 1e5: все делители R_T (T=7..12) с
ord_D(10) = T и D <= 10^7, плюс T=6: 111111, 333333, 999999.
Полный орбитный анализ + контрольная точка.
"""
import math, time, os
from collections import defaultdict

B = 10
RES = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(RES, "m7_const_ext_results.txt")
STATE = os.path.join(RES, "m7_const_ext_state.txt")
DEADLINE = 25.0
MAXD = 10 ** 7


def factorize(n):
    res = {}
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            res[d] = res.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        res[m] = res.get(m, 0) + 1
    return res


def divisors(fac):
    items = list(fac.items())
    divs = [1]
    for p, e in items:
        divs = [d * p ** k for d in divs for k in range(e + 1)]
    return sorted(divs)


def ord_mod(n, b=10):
    phi = n
    for p in factorize(n):
        phi -= phi // p
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def rev_num(n, T, b=10):
    r = 0
    for _ in range(T):
        r = r * b + (n % b)
        n //= b
    return r


def analyze(D, T):
    R = B ** T - 1
    s = R // D
    fac = factorize(D)
    pdiv = list(fac)
    cs = defaultdict(int)
    ntriv = 0
    nm = 0
    seen = bytearray(D)
    for m in range(1, D):
        if seen[m]:
            continue
        x = m
        while not seen[x]:
            seen[x] = 1
            x = (x * B) % D
        ok = True
        for p in pdiv:
            if m % p == 0:
                ok = False
                break
        if not ok:
            continue
        p = m * s
        rv = rev_num(p, T)
        if rv % s != 0:
            continue
        mp = rv // s
        if mp <= 0 or mp >= D:
            continue
        ok = True
        for q in pdiv:
            if mp % q == 0:
                ok = False
                break
        if not ok:
            continue
        nm += 1
        x = m
        triv = False
        for _ in range(T):
            if x == mp:
                triv = True
                break
            x = (x * B) % D
        if triv:
            ntriv += 1
        else:
            cs[(m * mp) % D] += 1
    return {"nm": nm, "ntriv": ntriv, "cs": dict(cs),
            "const": (len(cs) == 1 and cs)}


def main():
    cands = []
    for T in range(7, 13):
        R = B ** T - 1
        fac = factorize(R)
        for d in divisors(fac):
            if d > MAXD:
                continue
            if ord_mod(d) == T:
                cands.append((d, T))
    # T=6 большие делители
    for d in (111111, 333333, 999999):
        if ord_mod(d) == 6:
            cands.append((d, 6))
    cands = sorted(set(cands))
    print(f"candidates: {len(cands)}")

    idx0 = 0
    if os.path.exists(STATE):
        with open(STATE) as fh:
            idx0 = int(fh.read().strip())
        print(f"[resume] from index {idx0}")
    t0 = time.time()
    found = []
    with open(OUT, "a") as fout:
        for i in range(idx0, len(cands)):
            D, T = cands[i]
            r = analyze(D, T)
            line = (f"D={D} T={T} s={(B**T - 1) // D} M-orbits={r['nm']} "
                    f"triv={r['ntriv']} #c={len(r['cs'])} "
                    f"const={r['const']} c={sorted(r['cs'])[:6]}")
            if r["const"] or r["nm"] > 0:
                print(line, flush=True)
                fout.write(line + "\n")
                fout.flush()
                if r["const"]:
                    found.append((D, T, list(r["cs"])))
            if time.time() - t0 > DEADLINE:
                with open(STATE, "w") as fh:
                    fh.write(str(i + 1))
                print(f"[deadline] at D={D}, T={T}, i={i}")
                return
    if os.path.exists(STATE):
        os.remove(STATE)
    print("\n===== NEW CONST-D (T=7..12, D<=1e7) =====")
    for f in found:
        print("  ", f)
    print("Done.")


if __name__ == "__main__":
    main()
