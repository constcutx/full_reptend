"""
Связь reversed-теоремы (S22) с круговыми многочленами Φ_T(b).

Для full reptend P (base 10): D_rev = 10^((P-1)/2)+1 (если (P-1)/2 чётно)
или (10^((P-1)/2)+1)/11. Все простые q | D_rev имеют ord_q(10) | P-1
(по теореме), т.е. q — делитель Φ_T(10) для T = ord_q(10), T | P-1.

Проверяем для P ∈ FR[10], P <= 60:
  1) q | D_rev => ord_q(10) | P-1;
  2) какие q имеют ord = P-1 (настоящие "родственники" P: q | Φ_{P-1}(10)),
     какие — меньший порядок;
  3) совпадает ли список родственников (ord = P-1, q <= 100000) с группой Φ_{P-1}.
"""
import gmpy2
import math
import os
from sympy import factorint

_HERE = os.path.dirname(os.path.abspath(__file__))
_fac_cache = {}


def factorize(n):
    if n in _fac_cache:
        return _fac_cache[n]
    f = {}
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            f[d] = f.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        f[m] = f.get(m, 0) + 1
    _fac_cache[n] = f
    return f


def period(P, b):
    if gmpy2.gcd(P, b) != 1:
        return 0
    phi = P - 1
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, P) == 1:
            order //= q
    return order


def order_divides(q, P):
    """ord_q(10) | P-1 (P-1 мало, q может быть огромным)."""
    return pow(10, P - 1, q) == 1


def order_is_full(q, P):
    """ord_q(10) == P-1: 10^(P-1) ≡ 1 и 10^((P-1)/r) ≢ 1 для всех r | P-1."""
    if pow(10, P - 1, q) != 1:
        return False
    for r in factorize(P - 1):
        if pow(10, (P - 1) // r, q) == 1:
            return False
    return True


def order_exact(q, P):
    """Точный ord_q(10): наименьший делитель d | P-1 с 10^d ≡ 1."""
    if pow(10, P - 1, q) != 1:
        return 0
    for d in range(1, P):          # P <= 60, перебор делителей тривиален
        if (P - 1) % d == 0 and pow(10, d, q) == 1:
            return d
    return P - 1


def main():
    FR60 = [P for P in [7, 17, 19, 23, 29, 47, 59] if period(P, 10) == P - 1]
    print("P ∈ FR[10], P <= 60:", FR60)
    print("=" * 100)
    for P in FR60:
        m = (P - 1) // 2
        D = 10 ** m + 1
        if m % 2 == 1:               # (P-1)/2 нечётно -> делим на 11 (S22)
            assert D % 11 == 0, (P, D)
            D //= 11
        fac = factorint(D)
        print(f"\nP={P}: D_rev = {D} = {'*'.join(f'{q}^{e}' if e > 1 else str(q) for q, e in sorted(fac.items()))}")
        rel = []          # q с ord_q(10) = P-1 (родственники)
        others = []       # q с ord_q(10) | P-1, но < P-1
        ok_all = True
        for q in sorted(fac):
            ok_all = ok_all and order_divides(q, P)
            if order_is_full(q, P):
                rel.append(q)
            else:
                others.append((q, order_exact(q, P)))
        print(f"   ord_q(10) | P-1 для всех q: {ok_all}")
        print(f"   родственники (ord = {P - 1}): {rel}")
        print(f"   прочие (ord < P-1): {others}")
        # сравнение с группой Φ_{P-1}(10) — из готового файла периодов
        with open(os.path.join(_HERE, "multibase", "periods_b10.txt")) as f:
            grp = [int(p) for line in f
                   for p, t in [line.split()]
                   if int(t) == P - 1 and int(p) >= 7]
        print(f"   полная группа Φ_{P - 1}(10) (q <= 100000): {grp}")


if __name__ == "__main__":
    main()
