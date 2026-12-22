"""EB-ATTACK-10, часть 3 — быстрая линейная алгебра mod Q (спарс) + поиск подсхем.

Ищем: какое минимальное подмножество соотношений (S)/(D)/(Mm)/(P1)/(P2)
вынуждает γ(p//10) = (1+χ₅)h₁/2 (значение mod Q сравнивается с ожидаемым).

Запуск: python3 ath/research/eb10_attack_check3.py
"""
import sympy as sp
from sympy import legendre_symbol as chi

Q = (1 << 61) - 1  # простое Мерсенна, большое поле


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


def make_eqs(p, m_classes=(5,), xD=None, xM=None, use_S=True, use_P=True):
    """eqs: список (dict col->coef mod Q, rhs mod Q). cols = γ(0..p−1)."""
    N = (p - 1) // 2
    c2 = int(chi(2, p))
    eqs = [({0: 1}, 0)]
    if use_S:
        for y in range(0, p):
            if p - 1 - y != y:
                eqs.append(({p - 1 - y: 1 % Q, y: (Q - 1) % Q}, 0))
    if xD is None:
        xD = range(0, N + 1)
    for x in xD:
        if x < 0 or x > N:
            continue
        d = {2 * x % p: 1}
        d[x] = (d.get(x, 0) - c2) % Q
        d[(N - x) % p] = (d.get((N - x) % p, 0) - c2) % Q
        d[N % p] = (d.get(N % p, 0) + c2) % Q
        eqs.append((d, 0))
    for m in m_classes:
        inv = pow(m, -1, p)
        cm = int(chi(m, p))
        xs = xM if xM is not None else range(0, N + 1)
        for x in xs:
            if x <= 0 or x > N:
                continue
            dd = {x % p: 1}
            for j in range(0, m):
                if j >= 1 and x < j:
                    continue
                s_lo = 1 if j == 0 else 0
                s_hi = (x - j) // m
                if s_hi < s_lo:
                    continue
                cj = (j * inv) % p
                t1 = (s_hi + cj) % p
                t0 = (s_lo - 1 + cj) % p
                dd[t1] = (dd.get(t1, 0) - cm) % Q
                dd[t0] = (dd.get(t0, 0) + cm) % Q
            eqs.append((dd, 0))
    if use_P:
        h1 = h_neg(-p)
        eqs.append(({N % p: 1}, ((2 - c2) * h1) % Q))
        if p % 8 == 3:
            eqs.append(({p // 4: 1}, 0))
    return eqs, N


def rank_sparse(rows, ncols):
    """Ранг над F_Q: rows = список (dict, rhs); возвращает (rank, pivots, reduced)."""
    piv = {}  # col -> (rowdict, rhs)
    for d, b in rows:
        d = {k: v % Q for k, v in d.items() if v % Q}
        b = b % Q
        while d:
            c = max(d)  # старшая колонка
            if c in piv:
                pd, pb = piv[c]
                f = d[c]
                for k, v in pd.items():
                    d[k] = (d.get(k, 0) - f * v) % Q
                    if d[k] == 0:
                        del d[k]
                b = (b - f * pb) % Q
            else:
                f = d[c]
                invf = pow(f, Q - 2, Q)
                d = {k: (v * invf) % Q for k, v in d.items()}
                b = (b * invf) % Q
                d = {k: v for k, v in d.items() if v}
                piv[c] = (d, b)
                break
    return len(piv), piv


def forced_M10(p, rank_target, val_target, **kw):
    eqs, N = make_eqs(p, **kw)
    n = p
    r, piv = rank_sparse(eqs, n)
    M10 = p // 10
    # полное решение существует; γ(M10) вынуждено ⟺ добавление столбца-уравнения
    # u_M10 = val не увеличивает ранг И система совместна.
    # Проверка: добавим уравнение u_M10 = val_target и посмотрим ранг.
    r2, _ = rank_sparse(eqs + [({M10: 1}, val_target % Q)], n)
    # и контроль: u_M10 = (val_target+1) должно УВЕЛИЧИТЬ ранг (иначе не вынуждено)
    r3, _ = rank_sparse(eqs + [({M10: 1}, (val_target + 1) % Q)], n)
    determined = (r3 > r2)
    consistent = (r2 == r)
    return determined and consistent, r, r2, r3


def report(p, **kw):
    c5 = int(chi(5, p))
    h1 = h_neg(-p)
    exp = ((1 + c5) * h1) // 2
    assert (1 + c5) * h1 % 2 == 0
    ok, r, r2, r3 = forced_M10(p, None, exp, **kw)
    return ok, r, r2, r3, exp


if __name__ == '__main__':
    print("== полная система (S)+(D all x)+(M5 all x)+(P1)+(P2), mod Q ==")
    for p in [11, 19, 43, 59, 67, 83, 107, 131, 139, 163, 179, 211, 227, 251,
              283, 307, 331, 347, 379, 419, 443, 467, 491, 499, 523, 547]:
        if not sp.isprime(p) or p % 8 != 3:
            continue
        ok, r, r2, r3, exp = report(p)
        print(f"p={p:4d} ord={int(sp.n_order(10,p)):3d} χ₅={int(chi(5,p)):+d} rank={r}/{p} "
              f"r2={r2} r3={r3} exp={exp} forced={ok}")
