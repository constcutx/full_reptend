#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
freq_7_10_check.py — прямая численная проверка формул (7), (8), (9), (10)
статьи K. Girstmair, "Digit frequencies and class numbers", arXiv:2606.04512v1.

Формулы (дословно, §2-§3 статьи):
  (7)  gamma_{b,k} = −B_χ + (χ(b)/φ(b))·Σ_{ψ∈X_b} ψ̄(−kp)·B_{χψ},   (b,k)=1
  (8)  p≡3 (mod 4): gamma_{b,k} = −B_χ + (χ(b)/φ(b))·Σ_{ψ∈X_b⁺} ψ̄(kp)·B_{χψ}
  (9)  p≡1 (mod 4): gamma_{b,k} = −(χ(b)/φ(b))·Σ_{ψ∈X_b⁻} ψ̄(kp)·B_{χψ}
  (10) χψ нечётен: B_{χψ} = Π_{q|b}(1 − χψ_f(q))·B_{χψ_f},  f = cond(ψ), ψ_f |_f = ψ.

Определения: gamma_{b,k} = Σ_{1≤r≤kp/b} χ(r), χ = (·/p);
B_χ = (1/p)Σ_{j=1}^{p−1} jχ(j); B_{χψ} = (1/(bp))Σ_{j=1}^{bp−1} jχ(j)ψ(j).

Область: p простое, p<PMax (по умолчанию 1000), ord_p(b) = (p−1)/2, b ∈ BASES.
Арифметика: float + math.fsum; фиксируется max |LHS − RHS| по каждому каналу.

Запуск:  python3 freq_7_10_check.py [PMax]
"""
import cmath
import itertools
import sys
from math import gcd, fsum, lcm

BASES = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 21, 24, 30]
TOL = 1e-6  # порог фиксации нарушения (ожидаемый шум float ~1e-9)

# ---------------------------------------------------------------- базовые утилиты

def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]

def mult_order(g, n):
    g %= n
    assert gcd(g, n) == 1
    x, o = g, 1
    while x != 1:
        x = x * g % n
        o += 1
    return o

def divisors(n):
    ds = []
    for d in range(1, n + 1):
        if n % d == 0:
            ds.append(d)
    return ds

def prime_factors(n):
    fs, d = [], 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        fs.append(n)
    return fs

def units(n):
    return [r for r in range(1, n) if gcd(r, n) == 1]

# ---------------------------------------------------------------- характеры X_b

def split_generators(b):
    """Разложение G=(Z/bZ)^× в ПРЯМОЕ произведение циклических: [(g, ord g)].
    Малые группы (φ(b) ≤ 12) — честный брутфорс."""
    G = units(b)
    if len(G) == 1:
        return []
    for k in (1, 2, 3, 4):
        for gs in itertools.combinations_with_replacement(G, k):
            ords = [mult_order(g, b) for g in gs]
            size = 1
            for o in ords:
                size *= o
            if size != len(G):
                continue
            seen = set()
            for exps in itertools.product(*[range(o) for o in ords]):
                v = 1
                for g, e in zip(gs, exps):
                    v = v * pow(g, e, b) % b
                seen.add(v)
            if len(seen) == len(G):
                return list(zip(gs, ords))
    raise RuntimeError("split_generators failed for b=%d" % b)

def all_chars(b):
    """Все характеры Дирихле mod b: список dict(vals, ord_, parity).
    vals: r ↦ ψ(r) для r ∈ (Z/bZ)^×;  parity = ψ(−1) ∈ {+1,−1}."""
    G = units(b)
    gen = split_generators(b)
    if not gen:
        return [{"vals": {1: 1 + 0j}, "ord_": 1, "parity": 1}]
    ref = {}
    for exps in itertools.product(*[range(o) for (g, o) in gen]):
        v = 1
        for (g, o), e in zip(gen, exps):
            v = v * pow(g, e, b) % b
        ref[v] = exps
    chars = []
    for avec in itertools.product(*[range(o) for (g, o) in gen]):
        vals = {}
        for r in G:
            z = 1 + 0j
            for (g, o), a, e in zip(gen, avec, ref[r]):
                z *= cmath.exp(2j * cmath.pi * a * e / o)
            vals[r] = z
        o_psi = 1
        for (g, o), a in zip(gen, avec):
            o_psi = lcm(o_psi, o // gcd(a, o))
        parity = 1 if vals[b - 1].real > 0 else -1
        chars.append({"vals": vals, "ord_": o_psi, "parity": parity})
    return chars

# ---------------------------------------------------------------- числа Бернулли

def B_chi(p, chi_tab):
    return fsum(j * chi_tab[j % p] for j in range(1, p)) / p

def B_chi_psi_tab(p, m, tab, chi_tab):
    """B_{χψ} = (1/(m p)) Σ_{j=1}^{mp−1} j χ(j) ψ(j mod m),
    tab: r ↦ ψ(r) для gcd(r,m)=1 (для остальных ψ(j)=0)."""
    N = m * p
    re_l, im_l = [], []
    for j in range(1, N):
        c = chi_tab[j % p]
        if c == 0:
            continue
        v = tab.get(j % m)
        if v is None:
            continue
        w = j * c
        re_l.append(w * v.real)
        im_l.append(w * v.imag)
    return complex(fsum(re_l), fsum(im_l)) / N

def gamma_dir(p, b, k, chi_tab):
    return fsum(chi_tab[r % p] for r in range(1, k * p // b + 1))

# ---------------------------------------------------------------- (10): проводник

def conductor_of(ch, b):
    """f = наименьший делитель d | b, через который ψ факторизуется."""
    G = units(b)
    vals = ch["vals"]
    for d in divisors(b):
        ok = True
        for r in G:
            for s in G:
                if (r - s) % d == 0 and abs(vals[r] - vals[s]) > 1e-7:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return d
    return b

def tab_mod_f(ch, b, f):
    """ψ_f: s ↦ ψ(r), r ≡ s (mod f), r ∈ (Z/bZ)^×."""
    psif = {}
    for s in units(f):
        z = None
        for r in units(b):
            if r % f == s:
                z = ch["vals"][r] if z is None else z
        psif[s] = z if z is not None else 0j
    return psif

# ---------------------------------------------------------------- main

def main():
    PMax = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    primes = primes_upto(PMax)
    print("freq_7_10_check: p<%d, ord_p(b)=(p-1)/2; BASES=%s" % (PMax, BASES))
    print("b | n_p | phi | n_ch | (7): checks maxerr viol | (8): maxerr viol | "
          "(9): maxerr viol | (10): checks maxerr viol | rad|f: cnt min|B|")
    grand = dict(n7=0, n8=0, n9=0, n10=0, e7=0.0, e8=0.0, e9=0.0, e10=0.0,
                 v7=0, v8=0, v9=0, v10=0, rad_n=0, rad_min=float("inf"), n_p_tot=0)
    for b in BASES:
        chars = all_chars(b)
        phi_b = len(units(b))
        n_p = n7 = n8 = n9 = n10 = 0
        e7 = e8 = e9 = e10 = 0.0
        v7 = v8 = v9 = v10 = 0
        rad_n = 0
        rad_min = float("inf")
        for p in primes:
            if p <= 3 or gcd(b, p) != 1:
                continue
            if mult_order(b, p) != (p - 1) // 2:
                continue
            n_p += 1
            chi_tab = [legendre(r, p) for r in range(p)]
            Bchi = B_chi(p, chi_tab)
            Bs = [B_chi_psi_tab(p, b, ch["vals"], chi_tab) for ch in chars]
            chi_b = chi_tab[b % p]
            # --- (7) и (8)/(9)
            for k in range(1, b):
                if gcd(k, b) != 1:
                    continue
                lhs = gamma_dir(p, b, k, chi_tab)
                acc = 0j
                for ch, Bv in zip(chars, Bs):
                    m = (-k * p) % b
                    acc += ch["vals"][m].conjugate() * Bv
                rhs = -Bchi + (chi_b / phi_b) * acc
                e = abs(lhs - rhs)
                e7 = max(e7, e)
                n7 += 1
                if e > TOL:
                    v7 += 1
                if p % 4 == 3:
                    acc = 0j
                    for ch, Bv in zip(chars, Bs):
                        if ch["parity"] == 1:
                            m = (k * p) % b
                            acc += ch["vals"][m].conjugate() * Bv
                    rhs8 = -Bchi + (chi_b / phi_b) * acc
                    e = abs(lhs - rhs8)
                    e8 = max(e8, e)
                    n8 += 1
                    if e > TOL:
                        v8 += 1
                else:
                    acc = 0j
                    for ch, Bv in zip(chars, Bs):
                        if ch["parity"] == -1:
                            m = (k * p) % b
                            acc += ch["vals"][m].conjugate() * Bv
                    rhs9 = -(chi_b / phi_b) * acc
                    e = abs(lhs - rhs9)
                    e9 = max(e9, e)
                    n9 += 1
                    if e > TOL:
                        v9 += 1
            # --- (10) — только χψ нечётные (нетривиальный случай)
            chi_par = 1 if p % 4 == 1 else -1
            for ch, Bv in zip(chars, Bs):
                if ch["parity"] * chi_par != -1:
                    continue
                f = conductor_of(ch, b)
                if f == 1:
                    psif = {}
                    Bf = B_chi(p, chi_tab)
                else:
                    psif = tab_mod_f(ch, b, f)
                    Bf = B_chi_psi_tab(p, f, psif, chi_tab)
                prod = 1 + 0j
                for q in prime_factors(b):
                    if f == 1:
                        x = complex(chi_tab[q % p]) * 1.0
                    elif f % q == 0:
                        x = 0j
                    else:
                        x = complex(chi_tab[q % p]) * psif.get(q % f, 0j)
                    prod *= (1 - x)
                rhs10 = prod * Bf
                e = abs(Bv - rhs10)
                e10 = max(e10, e)
                n10 += 1
                if e > TOL:
                    v10 += 1
                if abs(Bv) > 1e-6 and all(f % q == 0 for q in prime_factors(b)):
                    rad_n += 1
                    rad_min = min(rad_min, abs(Bv))
        print("%2d | %3d | %2d | %2d | %4d %.2e %d | %.2e %d | %.2e %d | %4d %.2e %d | "
              "%d %s" % (b, n_p, phi_b, len(chars), n7, e7, v7, e8, v8, e9, v9,
                         n10, e10, v10, rad_n,
                         ("%.2e" % rad_min) if rad_n else "-"))
        grand["n7"] += n7; grand["n8"] += n8; grand["n9"] += n9; grand["n10"] += n10
        grand["e7"] = max(grand["e7"], e7); grand["e8"] = max(grand["e8"], e8)
        grand["e9"] = max(grand["e9"], e9); grand["e10"] = max(grand["e10"], e10)
        grand["v7"] += v7; grand["v8"] += v8; grand["v9"] += v9; grand["v10"] += v10
        grand["rad_n"] += rad_n
        grand["rad_min"] = min(grand["rad_min"], rad_min)
        grand["n_p_tot"] += n_p
    print("-" * 100)
    print("ИТОГО: p-баз-пар=%d; (7): %d проверок, maxerr=%.2e, нарушений=%d; "
          "(8): %d, %.2e, %d; (9): %d, %.2e, %d; (10): %d, %.2e, %d; "
          "rad(b)|f: %d шт, min|B|=%.2e" % (
              grand["n_p_tot"], grand["n7"], grand["e7"], grand["v7"],
              grand["n8"], grand["e8"], grand["v8"],
              grand["n9"], grand["e9"], grand["v9"],
              grand["n10"], grand["e10"], grand["v10"],
              grand["rad_n"], grand["rad_min"] if grand["rad_n"] else float("nan")))

if __name__ == "__main__":
    main()
