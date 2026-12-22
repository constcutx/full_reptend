# -*- coding: utf-8 -*-
"""
M7-family: проверка кандидатов на const-D для T = 14,16,20,24,28,48,60 —
аналоги найденных const-D (семейства D=9*q*101, D=9*q*37*101, D=3^a*q*4649).
Полный орбитный анализ + контрольная точка.
"""
import math, time, os
from collections import defaultdict

B = 10
RES = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(RES, "m7_family_results.txt")
STATE = os.path.join(RES, "m7_family_state.txt")
DEADLINE = 25.0

# кандидаты (D, T): T = ord_D(10) вычисляется и проверяется
CANDIDATES = [
    # T=14 (Φ_14(10)=909091)
    (909091, 14), (2727273, 14), (8181819, 14),
    # T=16 (Φ_16(10)=17*5882353)
    (1717, 16), (5151, 16), (15453, 16), (169983, 16),
    (376623, 16), (707787, 16), (1129869, 16), (2123361, 16),
    # T=20 (Φ_10(10)=41*271)
    (4141, 20), (12423, 20), (37269, 20), (27371, 20), (82113, 20),
    (246339, 20), (10100169, 20),
    # T=24 (Φ_8(10)=73*137)
    (272601, 24), (817803, 24), (2453409, 24), (7360227, 24),
    (511969, 24), (1534707, 24), (4604121, 24),
    # T=28 (Φ_7(10)=239*4649)
    (217251, 28), (651753, 28), (1955259, 28), (4225941, 28),
    # T=48 (Φ_16(10)=17*5882353)
    (63529, 48), (190287, 48), (570861, 48), (1712583, 48),
    # T=60
    (1378353, 60), (9118143, 60),
]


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
    idx0 = 0
    if os.path.exists(STATE):
        with open(STATE) as fh:
            idx0 = int(fh.read().strip())
        print(f"[resume] from index {idx0}")
    t0 = time.time()
    found = []
    with open(OUT, "a") as fout:
        for i in range(idx0, len(CANDIDATES)):
            D, T0 = CANDIDATES[i]
            T = ord_mod(D)
            if T != T0:
                print(f"D={D}: ord={T} != expected {T0}, SKIP")
                continue
            r = analyze(D, T)
            line = (f"D={D} T={T} s={(B**T - 1) // D} fac={factorize(D)} "
                    f"M-orbits={r['nm']} triv={r['ntriv']} #c={len(r['cs'])} "
                    f"const={bool(r['const'])} c={sorted(r['cs'])[:5]}")
            print(line, flush=True)
            fout.write(line + "\n")
            fout.flush()
            if r["const"]:
                found.append((D, T, list(r["cs"])))
            if time.time() - t0 > DEADLINE:
                with open(STATE, "w") as fh:
                    fh.write(str(i + 1))
                print(f"[deadline] at D={D}")
                return
    if os.path.exists(STATE):
        os.remove(STATE)
    print("\n===== CONST-D среди кандидатов =====")
    for f in found:
        print("  ", f)
    print("Done.")


if __name__ == "__main__":
    main()
