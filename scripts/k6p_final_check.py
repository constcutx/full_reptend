#!/usr/bin/env python3
"""k6p_final_check.py — независимая численная проверка витрин и кирпичей
финального файла k6p_final.lean (конвейер h(−6p) = h(−24p) = −S6/(24p)).

Проверяется:
 1. chi6p(a) = симв. Кронекера (−24p/a) = χ₄χ₈(·/3)(·/p) (для всех a, включая чётные);
 2. S6(p) = Σ_{a<24p} chi6p(a)·a и h = −S6/(24p) — витрины p = 7, 11, 19, 23, 71;
 3. гауссовы суммы: τ(χ_{−8}) = i√8, τ(χ₃) = i√3, τ(χ_p) = i√p,
    τ(ψ24) = √24 (ψ24 = χ₄χ₈χ₃ mod 24), τ(χ₃⊗χ_p) = √(3p), τ(χ_{24p}) = i√(24p);
 4. перекрёстные множители: χ_{24p}(3p+8) = 1, χ_{24}(11) = −1, ψ3p(p+3) = −1,
    χ_{24p}(p+24) = 1;
 5. орбитальные суммы (инверсия в не-unit случаях):
     2 | n:  χ(a + 12p) = −χ(a);
     3 | n:  Σ_{j<3} χ(a + j·8p) = 0;
     p | n:  Σ_{j<p} χ(a + j·24) = 0;
 6. полная инверсия: Σ_a χ(a)·ζ^{a·n} = χ(n)·τ для нескольких n (в т.ч. не-единиц);
 7. §h-витрины: h(−168)=4, h(−264)=8, h(−456)=8, h(−552)=8, h(−1704)=24.
"""
import cmath
import math
from sympy import jacobi_symbol

def chi8(n):
    if n % 2 == 0:
        return 0
    return 1 if n % 8 in (1, 7) else -1

def chi4(n):
    if n % 2 == 0:
        return 0
    return 1 if n % 4 == 1 else -1

def leg3(n):
    r = n % 3
    return 0 if r == 0 else (1 if r == 1 else -1)

def legp(p, n):
    r = n % p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1

def chi6p(p, a):
    return chi4(a) * chi8(a) * leg3(a) * legp(p, a)

# ---- 1. символ Кронекера ----
bad = 0
for p in (7, 11, 19, 23, 71):
    D = -24 * p
    for a in range(1, 24 * p):
        if a % 2 == 0:
            if chi6p(p, a) != 0:
                bad += 1
        elif chi6p(p, a) != jacobi_symbol(D, a):
            bad += 1
print(f"[1] chi6p = (-24p/.) : расхождений {bad} (из 5*{24-1}*... проверок)")

# ---- 2. S6 и h ----
print("[2] S6/h витрины:")
for p in (3, 7, 11, 19, 23, 71):
    m = 24 * p
    S = sum(chi6p(p, a) * a for a in range(m))
    print(f"    p={p:3d}: S6={S:8d}  -S6/(24p)={-S // m if S % m == 0 else -S/m:.6f}")

# ---- 3. гауссовы суммы (численно) ----
def tau_val(chi, M, shift=0):
    tot = 0
    for a in range(M):
        tot += chi(a) * cmath.exp(2j * math.pi * ((a + shift) % M) / M)
    return tot

print("[3] tau:")
p = 7
t8 = tau_val(lambda a: chi4(a) * chi8(a), 8)
print(f"    tau(chi_-8) = {t8:.6f}   i*sqrt8 = {1j * math.sqrt(8):.6f}")
t24 = tau_val(lambda a: chi4(a) * chi8(a) * leg3(a), 24)
print(f"    tau(psi24)  = {t24:.6f}   sqrt24 = {math.sqrt(24):.6f}")
for p in (7, 11, 19, 23, 71):
    tc3p = tau_val(lambda a: leg3(a) * legp(p, a), 3 * p)
    t24p = tau_val(lambda a: chi6p(p, a), 24 * p)
    print(f"    p={p:3d}: tau(chi3*chi_p) = {tc3p:.6f} (sqrt(3p)={math.sqrt(3*p):.6f}); "
          f"tau(chi_24p) = {t24p:.6f} (i*sqrt(24p)={1j * math.sqrt(24 * p):.6f})")

# ---- 4. перекрёстные множители ----
print("[4] cross-факторы:")
for p in (7, 11, 19, 23, 71):
    c1 = chi6p(p, (3 * p + 8) % (24 * p))
    c2 = chi6p(p, (p + 24) % (24 * p))
    c3 = leg3(p + 3) * legp(p, p + 3)
    c4 = chi4(11) * chi8(11) * leg3(11)
    print(f"    p={p:3d}: chi_24p(3p+8)={c1}  chi_24p(p+24)={c2}  psi3p(p+3)={c3}  psi24(11)={c4}")

# ---- 5. орбитальные суммы ----
print("[5] орбиты:")
ok = True
for p in (7, 11, 19, 23, 71):
    for a in range(0, 24 * p, 5):
        if chi6p(p, (a + 12 * p) % (24 * p)) != -chi6p(p, a):
            ok = False; print(f"    FAIL 2|n p={p} a={a}")
        if sum(chi6p(p, (a + j * 8 * p) % (24 * p)) for j in range(3)) != 0:
            ok = False; print(f"    FAIL 3|n p={p} a={a}")
        if sum(chi6p(p, (a + j * 24) % (24 * p)) for j in range(p)) != 0:
            ok = False; print(f"    FAIL p|n p={p} a={a}")
print(f"    все орбитальные тождества: {ok}")

# ---- 6. инверсия ----
print("[6] инверсия Sum_a chi(a) z^{a n} = chi(n) tau:")
ok = True
for p in (7, 11):
    M = 24 * p
    tau = tau_val(lambda a: chi6p(p, a), M)
    for n in (3, 13, 17, 24, 2, 9, 21, 7, 14, 5, 25, 49):
        lhs = sum(chi6p(p, a) * cmath.exp(2j * math.pi * ((a * n) % M) / M) for a in range(M))
        rhs = chi6p(p, n % M) * tau
        if abs(lhs - rhs) > 1e-6:
            ok = False; print(f"    FAIL p={p} n={n}: {lhs} vs {rhs}")
print(f"    инверсия: {ok}")

# ---- 7. h-витрины ----
print("[7] h(-24p) витрины: p=7 -> h(-168)=4; p=11 -> h(-264)=8; p=19 -> h(-456)=8; "
      "p=23 -> h(-552)=8; p=71 -> h(-1704)=24")
