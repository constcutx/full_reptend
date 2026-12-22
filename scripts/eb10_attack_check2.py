"""EB-ATTACK-10, часть 2 — можно ли вынудить γ_{10,1} элементарной алгеброй?

Точные (формализуемые Finset-биекциями) линейные соотношения между значениями
γ(y) = Σ_{r≤y} χ_p(r mod p), y ∈ [0, p−1] (γ периодична: γ(y+p) = γ(y)):

* (S) симметрия:      γ(p−1−y) = γ(y);
* (D) удвоение:       γ(2x) = χ₂·(γ(x) + γ(N−x) − γ(N)),  x ∈ [0,N];
* (Mm) разложение по классам mod m:
        γ(x) = χ(m)·Σ_{j=0}^{m−1} [γ(s_hi+c_j) − γ(s_lo−1+c_j)],
      где r = m s + j пробегает [1,x] ∩ (≡ j mod m), c_j = j·m⁻¹ mod p;
* (P1) γ(N) = (2−χ₂)h₁;  (P2) γ(⌊p/4⌋) = 0 при p ≡ 3 mod 8.

Вопрос: вынуждается ли γ(⌊p/10⌋) = (1+χ₅)h₁/2 в системе (S)+(D)+(Mm)+(P1)+(P2)?

Запуск: python3 ath/research/eb10_attack_check2.py [Pmax] [m]
  m = 5 (по умолчанию) или 10 — какие класс-разложения добавлять.
"""
import sys
import sympy as sp
from sympy import legendre_symbol as chi


def h_neg(D):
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


def relation_matrix(p, m_classes=(5,), x_set=None):
    N = (p - 1) // 2
    c2 = int(chi(2, p))
    n = p  # γ(0..p−1)
    eqs = [({0: 1}, 0)]
    for y in range(0, p):
        if p - 1 - y != y:
            eqs.append(({p - 1 - y: 1, y: -1}, 0))
    for x in range(0, N + 1):
        d = {2 * x % p: 1}
        d[x] = d.get(x, 0) - c2
        d[(N - x) % p] = d.get((N - x) % p, 0) - c2
        d[N % p] = d.get(N % p, 0) + c2
        eqs.append((d, 0))

    def add_class_eq(m, x):
        inv = pow(m, -1, p)
        dd = {x % p: 1}
        cm = int(chi(m, p))
        for j in range(0, m):
            if j >= 1 and x < j:
                continue
            if j == 0:
                s_lo = 1
            else:
                s_lo = 0
            s_hi = (x - j) // m
            if s_hi < s_lo:
                continue
            cj = (j * inv) % p
            t1 = (s_hi + cj) % p
            t0 = (s_lo - 1 + cj) % p
            dd[t1] = dd.get(t1, 0) - cm
            dd[t0] = dd.get(t0, 0) + cm
        eqs.append((dd, 0))

    xs = x_set if x_set is not None else range(0, N + 1)
    for m in m_classes:
        for x in xs:
            if x == 0:
                continue
            add_class_eq(m, x)

    h1 = h_neg(-p)
    eqs.append(({N % p: 1}, (2 - c2) * h1))
    if p % 8 == 3:
        eqs.append(({p // 4: 1}, 0))
    return eqs, n


def analyze(p, m_classes=(5,), x_set=None):
    eqs, n = relation_matrix(p, m_classes=m_classes, x_set=x_set)
    A = sp.zeros(len(eqs), n + 1)
    for i, (d, b) in enumerate(eqs):
        for k, c in d.items():
            A[i, k] = sp.Rational(c)
        A[i, n] = sp.Rational(b)
    ns = A[:, :n].nullspace()
    M10 = p // 10
    forced = all(v[M10] == 0 for v in ns)
    val = None
    rref, piv = A.rref()
    pivcols = list(piv)
    if M10 in pivcols:
        val = rref[pivcols.index(M10), n]
    return forced, val, len(ns), A[:, :n].rank(), n


def main():
    Pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 140
    m = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    good = tot = 0
    for p in range(7, Pmax):
        if not sp.isprime(p) or p % 8 != 3:
            continue
        tot += 1
        c5 = int(chi(5, p))
        h1 = h_neg(-p)
        exp = sp.Rational((1 + c5) * h1, 2)
        f, val, nfree, rank, n = analyze(p, m_classes=(m,))
        st = "FORCED-OK" if (f and val == exp) else ("fixed-but-wrong" if f else "not forced")
        if f and val == exp:
            good += 1
        print(f"p={p:4d} ord={sp.n_order(10,p):3d} χ₅={c5:+d} rank={rank:4d}/{n} "
              f"free={nfree:3d} val={val} exp={exp} [{st}]")
    print(f"ИТОГО: вынуждено {good}/{tot}")


if __name__ == '__main__':
    main()
