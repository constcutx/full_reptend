#!/usr/bin/env python3
"""k3p_qr_check.py — независимая численная сверка k3p_qr.lean (K3p = Q(sqrt(-3p)), D = -12p).

Проверяет (0 расхождений ожидается):
  1) тождество chi3p(p,q) = chi4(q)*(q/3)*(q/p) = jacobi_symbol(-12p, q) = (-12p/q)
     для нечётных простых q (включая q=3, q=p: обе стороны 0; q=2 — chi=0);
  2) критерий: для q, не делящих 3p, корень x^2 + 3p = 0 mod q существует <=> chi3p = 1;
  3) разветвления q=2,3,p: f3 = X^2 + 3p имеет ЕДИНСТВЕННЫЙ двойной корень
     x=1 mod 2 (!), x=0 mod 3 и mod p (прямой перебор);
  4) калибр связи с K6p: chi3p(p,q) = chi6p(p,q)*chi8(q)  (chi_{-12p} = chi_{-24p}*chi8);
  5) витрины §7 k3p_qr.lean.
"""
from sympy import jacobi_symbol, primerange

def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def chi8(n):
    if n % 2 == 0:
        return 0
    r = n % 8
    return 1 if r in (1, 7) else -1

def chi3p(p, q):
    return chi4(q) * jacobi_symbol(q, 3) * jacobi_symbol(q, p)

def chi6p(p, q):
    return chi4(q) * chi8(q) * jacobi_symbol(q, 3) * jacobi_symbol(q, p)

def kron_D_12p(p, q):
    """(-12p / q) — символ Кронекера; q=2: 0 (аргумент чётен); q нечётно: Якоби."""
    if q == 2:
        return 0 if (-12 * p) % 2 == 0 else (1 if (-12 * p) % 8 in (1, 7) else -1)
    return jacobi_symbol(-12 * p, q)

def has_root(p, q):
    return any((x * x + 3 * p) % q == 0 for x in range(q))

def roots(p, q):
    return [x for x in range(q) if (x * x + 3 * p) % q == 0]

bad = 0
n_id, n_qr, n_ram, n_k6p = 0, 0, 0, 0

ps = [p for p in primerange(7, 200) if p % 4 == 3]
qs = list(primerange(2, 150))

for p in ps:
    for q in qs:
        c = chi3p(p, q)
        n_id += 1
        if q == 2:
            if c != 0:
                bad += 1
                print(f'ID FAIL p={p} q=2: chi3p={c}')
        else:
            jac = kron_D_12p(p, q)
            if jac != c:
                bad += 1
                print(f'ID FAIL p={p} q={q}: jacobi={jac} chi3p={c}')
        # калибр связи с K6p: chi3p = chi6p * chi8
        n_k6p += 1
        if c != chi6p(p, q) * chi8(q):
            bad += 1
            print(f'K6P FAIL p={p} q={q}')
        if q in (2, 3, p):
            n_ram += 1
            r = roots(p, q)
            exp = [1] if q == 2 else [0]
            if r != exp:
                bad += 1
                print(f'RAM FAIL p={p} q={q}: roots={r} (ожид. {exp})')
        else:
            n_qr += 1
            if has_root(p, q) != (c == 1):
                bad += 1
                print(f'QR FAIL p={p} q={q}: root={has_root(p,q)} chi={c}')

# витрины из k3p_qr.lean §7
show = [(7, 5, 1, True), (7, 13, -1, False), (11, 5, -1, False), (11, 7, 1, True),
        (19, 5, -1, False), (19, 11, 1, True),
        (7, 2, 0, None), (7, 3, 0, None), (7, 7, 0, None),
        (11, 2, 0, None), (19, 3, 0, None), (19, 19, 0, None)]
for p, q, exp, hasr in show:
    c = chi3p(p, q)
    ok = (c == exp)
    if hasr is not None:
        ok = ok and (has_root(p, q) == hasr)
    print(f'витрина p={p} q={q}: chi={c} (ожид. {exp}), корень есть: {has_root(p,q)} -> {"OK" if ok else "FAIL"}')
    if not ok:
        bad += 1

print(f'итого: тождеств {n_id}, QR-сверок {n_qr}, разветвлений {n_ram}, '
      f'калибр K6p {n_k6p}, расхождений = {bad}')
assert bad == 0
print('ВСЁ СОГЛАСОВАНО')
