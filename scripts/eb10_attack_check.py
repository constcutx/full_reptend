"""EB-ATTACK-10 — численная атака на точку EB10 1 (δ₀ = γ_{10,1}).

Структурные кирпичи (проверяются здесь численно, точная арифметика):

* (D) doubling identity (p ≡ 3 mod 4, 0 ≤ x ≤ N = (p−1)/2):
      γ(2x) = χ₂·(γ(x) + γ(N−x) − γ(N)),
  где γ(x) = Σ_{r≤x} χ_p(r) — интервальная сумма (GiriFreq.gamma).
* (S) symmetry: γ(p−1−y) = γ(y)  (полная сумма χ = 0).
* (P1) γ(N) = (2−χ₂)·h(−p)  (полупериодная классика Дирихле, безусловна).
* (P2) γ(⌊p/4⌋) = 0 при p ≡ 3 mod 8 (безусловна, `octal_quarter2`).

Вопрос: какие значения γ(⌊p/10⌋) (= γ_{10,1}) вынуждаются этими соотношениями?
Если вынуждается (1+χ₅)h₁/2 — ветви 3 mod 8 закрываются БЕЗ EB!

Запуск: python3 ath/research/eb10_attack_check.py [P]
"""
import sys
import sympy as sp
from sympy import legendre_symbol as chi
from fractions import Fraction as F


def gamma(p, x):
    return sum(chi(r, p) for r in range(1, x + 1))


def h_neg(D):
    """Число приведённых примитивных положительно определённых форм дискр. D<0."""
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


def branch_class(p):
    """Th.1 / Th.2 / other для p ≡ 3 mod 8."""
    if p % 8 == 3:
        o = sp.n_order(10, p)
        if o == (p - 1) // 2:
            return 'Th.1'
        if o == p - 1:
            return 'Th.2'
        return 'other'
    return None


def forced_value(p, extra_p1=True, extra_p2=True):
    """Линейная оболочка соотношений (D)+(S)+(P1)+(P2) над ℚ.

    Возвращает (fix_M10, val, dim_free, nvars).
    """
    N = (p - 1) // 2
    c2 = int(chi(2, p))
    n = p  # variables u_0..u_{p-1} = γ(0..p-1)
    eqs = []  # (dict idx->coef, rhs int)

    eqs.append(({0: 1}, 0))
    eqs.append(({(p - 1): 1}, 0))
    for y in range(0, p):
        if p - 1 - y != y:
            eqs.append(({p - 1 - y: 1, y: -1}, 0))
    for x in range(0, N + 1):
        d = {2 * x: 1}
        d[x] = d.get(x, 0) - c2
        d[N - x] = d.get(N - x, 0) - c2
        d[N] = d.get(N, 0) + c2
        eqs.append((d, 0))
    h1 = h_neg(-p)
    if extra_p1:
        eqs.append(({N: 1}, (2 - c2) * h1))
    if extra_p2 and p % 8 == 3:
        eqs.append(({p // 4: 1}, 0))

    A = sp.zeros(len(eqs), n + 1)
    for i, (d, b) in enumerate(eqs):
        for k, c in d.items():
            A[i, k] = sp.Rational(c)
        A[i, n] = sp.Rational(b)
    rref, piv = A.rref()
    pivcols = list(piv)
    ns = A[:, :n].nullspace()
    M10 = p // 10
    forced = all(v[M10] == 0 for v in ns)
    val = None
    if M10 in pivcols:
        val = rref[pivcols.index(M10), n]
    return forced, val, len(ns), n


def main():
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    print("== 1. Проверка doubling identity (D) и (S), точная арифметика ==")
    bad = []
    for p in range(7, P):
        if not sp.isprime(p) or p % 4 != 3:
            continue
        N = (p - 1) // 2
        c2 = int(chi(2, p))
        for x in range(0, N + 1):
            if gamma(p, 2 * x) != c2 * (gamma(p, x) + gamma(p, N - x) - gamma(p, N)):
                bad.append((p, 'D', x))
                break
        if bad:
            break
        for y in range(0, p):
            if gamma(p, p - 1 - y) != gamma(p, y):
                bad.append((p, 'S', y))
                break
        if bad:
            break
    print("   расхождений:", len(bad), bad[:3] if bad else "(нет)")

    print("== 2. Ветви p ≡ 3 mod 8: γ_{10,1} = (1+χ₅)h₁/2? ==")
    ok = tot = 0
    rows = []
    for p in range(7, P):
        if not sp.isprime(p) or p % 8 != 3:
            continue
        tot += 1
        g = gamma(p, p // 10)
        c5 = int(chi(5, p))
        h1 = h_neg(-p)
        exp = sp.Rational((1 + c5) * h1, 2)
        rows.append((p, branch_class(p), c5, g, exp, sp.n_order(10, p)))
        if g == exp:
            ok += 1
    print(f"   γ_{{10,1}} = (1+χ₅)h₁/2: {ok}/{tot}")
    for r in rows:
        print(f"   p={int(r[0]):4d} {r[1]:5s} χ₅={int(r[2]):+d} γ={int(r[3]):3d} (1+χ₅)h₁/2={int(r[4])} ord={int(r[5])}")

    print("== 3. Линейная оболочка (D)+(S)+(P1)+(P2): вынуждается ли γ_{10,1}? ==")
    for p in range(7, P):
        if not sp.isprime(p) or p % 8 != 3:
            continue
        forced, val, nfree, n = forced_value(p)
        c5 = int(chi(5, p))
        h1 = h_neg(-p)
        exp = sp.Rational((1 + c5) * h1, 2)
        mark = "OK" if (forced and val == exp) else ("НЕ вынуждено" if not forced else f"val={val} != {exp}")
        print(f"   p={p:4d} ord={sp.n_order(10,p):3d} χ₅={c5:+d} rank={n - nfree}/{n} "
              f"forced={forced} val={val} ожид={exp}  [{mark}]")


if __name__ == '__main__':
    main()
