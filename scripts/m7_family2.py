# -*- coding: utf-8 -*-
"""
M7-family2: семейство D = 3^a * 101 * q (q с ord_q(10)=d, T=lcm(4,d)).
Проверка const-ness. Полный орбитный анализ + checkpoint.
"""
import math, time, os
from collections import defaultdict

B = 10
RES = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(RES, "m7_family2_results.txt")
STATE = os.path.join(RES, "m7_family2_state.txt")
DEADLINE = 25.0

CANDIDATES = [
    # T=20: q с ord 5/10
    (918191, 20), (2754573, 20), (8263719, 20),          # q=9091 (ord 10)
    (357641, 20), (1072923, 20), (3218769, 20),          # q=3541 (ord 20)
    (2824061, 20), (8472183, 20),                        # q=27961 (ord 20)
    (1122211, 20), (3366633, 20), (10100199, 20),        # q=11111=41*271
    # T=28: q=4649, 239
    (1408647, 28), (4225941, 28), (129129, 28), (122319, 28),
    # T=12: q=9901
    (9000999, 12), (3000333, 12),
    # T=36: q=333667 (ord 9)
    (101101101, 36),
    # T=44: q=21649 (ord 11)
    (6559647, 44), (19678941, 44),
    # T=60: q=31 (ord 15)
    (28179, 60), (84537, 60), (253611, 60),
    # T=52: q=53 (ord 13)
    (48177, 52), (144531, 52),
    # T=68: q с ord 17: 103, 4013, 21993833369 — только 103
    (93627, 68), (280881, 68),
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
    print("\n===== CONST-D =====")
    for f in found:
        print("  ", f)
    print("Done.")


if __name__ == "__main__":
    main()
