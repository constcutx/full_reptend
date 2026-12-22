#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""omega_rn_scan.py — B4: ω(R_n) для простых n = 37, 41, 43, 47 (полная факторизация)."""
import sympy, math, time

def main():
    for n in (37, 41, 43, 47):
        t0 = time.time()
        R = (10**n - 1) // 9
        fac = sympy.factorint(R, limit=10**9)
        total = sum(fac.values())
        lnln = math.log(math.log(R))
        cum = sum(math.exp(-lnln)*lnln**k/math.factorial(k) for k in range(0, total+1))
        print(f"n={n}: w={total} (lnln={lnln:.2f}), P(w<={total})={cum:.4f}, time={time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    main()
