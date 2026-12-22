"""EB-ATTACK-10-REDO, часть 4 — ТОЧНАЯ сверка главного тождества (★) с Lean-атакой.

Для всех простых p ≡ 3 (mod 8), p < PMAX:

  (★)  2·δ₀ = Σ_{k<5}(9−2k)δ_k − 3·Σ_{k<5}δ_k
  (A)  δ₂ = −δ₁;  (B) δ₄ = 2δ₀ + δ₁;
  (C)  Σ_{k<5}δ_k = 3h₁;
  (D1) ord₁₀=(p−1)/2 ⟹ Σ(9−2k)δ_k = 9h₁ и δ₀ = 0;
  (D2) ord₁₀=p−1      ⟹ Σ(9−2k)δ_k = 11h₁ и δ₀ = h₁;
  (E)  прочие ord — регистрируются отдельно (не покрыты теоремами).

Запуск: python3 ath/research/eb10_attack_check4.py [PMAX]
"""
import sys

import sympy as sp


def h_neg(D):
    """Число приведённых примитивных положительно определённых форм дискр. D < 0."""
    n = 0
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            num = b * b - D
            if num % (4 * a) == 0:
                c = num // (4 * a)
                if c >= a and (a < c or b >= 0):
                    n += 1
        a += 1
    return n


def gamma_prefix(p):
    """gam[i] = Σ_{r=1}^{i} χ_p(r) для i = 0..(p−1)//2 + 1 (точная арифметика)."""
    N = (p - 1) // 2
    is_qr = bytearray(p)
    for x in range(1, p):
        is_qr[(x * x) % p] = 1
    gam = [0] * (N + 2)
    s = 0
    for r in range(1, N + 1):
        s += 1 if is_qr[r] else -1
        gam[r] = s
    return gam


def check(p):
    N = (p - 1) // 2
    gam = gamma_prefix(p)
    g = [gam[k * p // 10] for k in range(6)]  # γ_{10,k}, k = 0..5
    d = [g[k + 1] - g[k] for k in range(5)]   # δ_{10,k}
    h1 = h_neg(-p)
    S = sum(d)
    W = sum((9 - 2 * k) * d[k] for k in range(5))
    o = int(sp.n_order(10, p))
    if o == (p - 1) // 2:
        branch, expW, expd0 = 'Th.1', 9 * h1, 0
    elif o == p - 1:
        branch, expW, expd0 = 'Th.2', 11 * h1, h1
    else:
        branch, expW, expd0 = 'other', None, None
    issues = []
    if not (d[2] == -d[1]):
        issues.append("A")
    if not (d[4] == 2 * d[0] + d[1]):
        issues.append("B")
    if not (S == 3 * h1):
        issues.append("C")
    if not (2 * d[0] == W - 3 * S):
        issues.append("star")
    if branch != 'other':
        if W != expW:
            issues.append("D-W")
        if d[0] != expd0:
            issues.append("D-d0")
    return branch, o, d, S, W, h1, issues


def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 25000
    tot = {b: 0 for b in ('Th.1', 'Th.2', 'other')}
    bad = []
    other_note = []
    for p in range(7, PMAX):
        if p % 8 != 3 or not sp.isprime(p):
            continue
        branch, o, d, S, W, h1, issues = check(p)
        tot[branch] += 1
        if issues:
            bad.append((p, branch, issues))
        if branch == 'other':
            other_note.append((p, o, d[0], 2 * d[0] == W - 3 * S))
    print(f"PMAX = {PMAX}")
    print(f"ветвей: Th.1 = {tot['Th.1']}, Th.2 = {tot['Th.2']}, other = {tot['other']}, "
          f"всего = {sum(tot.values())}")
    print(f"расхождений (A,B,C,★,D): {len(bad)}", bad[:5])
    print(f"ветвь 'other' (не покрыта теоремами; ord ∉ {{(p−1)/2, p−1}}): {len(other_note)} шт.")
    for p, o, d0, st in other_note[:12]:
        print(f"   p={p:6d} ord={o:5d} δ₀={d0:+4d} (★)={st}")
    if not bad:
        print("ИТОГ: все проверки пройдены — 0 расхождений.")


if __name__ == '__main__':
    main()
