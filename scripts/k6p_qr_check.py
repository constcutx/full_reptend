#!/usr/bin/env python3
"""k6p_qr_check.py — независимая численная сверка k6p_qr.lean (K6p = Q(sqrt(-6p)), D = -24p).

Проверяет (0 расхождений ожидается):
  1) тождество chi6p(p,q) = chi4(q)*chi8(q)*(q/3)*(q/p) = jacobi_symbol(-24p, q) = (-6p/q)
     для простых q (включая q=2,3,p: обе стороны 0);
  2) критерий: для q не делящих 6p корень x^2 + 6p = 0 mod q существует <=> chi = 1;
  3) разветвления q=2,3,p: f6 = X^2 + 6p имеет ЕДИНСТВЕННЫЙ двойной корень x=0 mod q
     (прямой перебор).
"""
from sympy import jacobi_symbol, isprime, primerange

def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def chi8(n):
    if n % 2 == 0:
        return 0
    r = n % 8
    return 1 if r in (1, 7) else -1

def chi6p(p, q):
    return chi4(q) * chi8(q) * jacobi_symbol(q, 3) * jacobi_symbol(q, p)

def kron_D_24p(p, q):
    """(-24p / q) — символ Кронекера; q=2: 0 (аргумент чётен), q нечётно: Якоби."""
    if q == 2:
        return 0 if (-24 * p) % 2 == 0 else (1 if (-24 * p) % 8 in (1, 7) else -1)
    return jacobi_symbol(-24 * p, q)

def has_root(p, q):
    return any((x * x + 6 * p) % q == 0 for x in range(q))

def roots(p, q):
    return [x for x in range(q) if (x * x + 6 * p) % q == 0]

bad = 0
n_id, n_qr, n_ram = 0, 0, 0

ps = [p for p in primerange(7, 200) if p % 4 == 3]
qs = list(primerange(2, 150))

for p in ps:
    for q in qs:
        jac = kron_D_24p(p, q)   # == (-6p/q) для нечётных q (4 = квадрат)
        c = chi6p(p, q)
        n_id += 1
        if jac != c:
            bad += 1
            print(f'ID FAIL p={p} q={q}: jacobi={jac} chi6p={c}')
        if q in (2, 3, p):
            n_ram += 1
            r = roots(p, q)
            if r != [0]:
                bad += 1
                print(f'RAM FAIL p={p} q={q}: roots={r}')
        else:
            n_qr += 1
            if has_root(p, q) != (c == 1):
                bad += 1
                print(f'QR FAIL p={p} q={q}: root={has_root(p,q)} chi={c}')

# витрины из k6p_qr.lean §7
show = [(7, 13, 1, True), (7, 5, -1, False), (11, 5, 1, True),
        (11, 7, 1, True), (7, 11, -1, False),
        (23, 5, -1, False), (23, 13, -1, False), (19, 3, 0, None),
        (7, 2, 0, None), (7, 3, 0, None), (7, 7, 0, None)]
for p, q, exp, hasr in show:
    c = chi6p(p, q)
    ok = (c == exp)
    if hasr is not None:
        ok = ok and (has_root(p, q) == hasr)
    print(f'витрина p={p} q={q}: chi={c} (ожид. {exp}), корень есть: {has_root(p,q)} -> {"OK" if ok else "FAIL"}')
    if not ok:
        bad += 1

print(f'итого: тождеств {n_id}, QR-сверок {n_qr}, разветвлений {n_ram}, расхождений = {bad}')
assert bad == 0
print('ВСЁ СОГЛАСОВАНО')
