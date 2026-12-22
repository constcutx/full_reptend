# -*- coding: utf-8 -*-
"""
M28 (A6 H3): Irregular prime divisors of repunits / cyclotomic values Phi_n(10).

For all irregular primes q <= 294001 (b-file A000928, 10000 terms):
    n = ord_q(10)   (q | Phi_n(10)  <=>  n = ord_q(10) * q^e)
Collect the table (n -> irregular primes with ord_q(10) = n).
For n <= 96 the multiplier q^e is forced to 1 (ord*q >= 3*37 = 111 > 96 for
irregular q), hence q | Phi_n(10)  <=>  ord_q(10) = n exactly.

Verify the claimed pairs (n=3:37, 4:101, 5:271, 11:21649, 12:9901, 18:52579,
21:1933, 22:8779, 33:67, 34:103, 58:59, 96:206209) and EXTEND the table.

Pure Python: trial division + Miller-Rabin + Pollard rho.
Cross-checks:
  A. full factorization of Phi_n(10) for the nonempty rows with n <= 60;
  B. minimal-order re-derivation over all n=2..96 x all 10000 irregular primes;
  C. direct exact-divisibility check Phi_n(10) % q == 0 for all rows n<=96.

Outputs (written by this script):
  ath/research/m28_irregular_repunit_results.md
  ath/research/m28_oeis_draft.txt
"""
import math
import os
import random
import sys
import time

T0 = time.time()
DEADLINE = 55.0

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
BFILE = os.path.join(ROOT, "downloads", "b000928.txt")

B = 10
N_MIN, N_MAX = 2, 96
VERIFY_LIST = [
    (3, 37), (4, 101), (5, 271), (11, 21649), (12, 9901), (18, 52579),
    (21, 1933), (22, 8779), (33, 67), (34, 103), (58, 59), (96, 206209),
]


def deadline(what=""):
    if time.time() - T0 > DEADLINE:
        print("DEADLINE EXCEEDED at:", what)
        sys.exit(1)


# ----------------------------------------------------------------------
# 1. Irregular primes (A000928) from the b-file
# ----------------------------------------------------------------------
def load_irregular_primes(path):
    primes = []
    with open(path) as f:
        for ln in f:
            parts = ln.split()
            if len(parts) >= 2:
                try:
                    int(parts[0])
                    p = int(parts[1])
                except ValueError:
                    continue
                primes.append(p)
    primes.sort()
    return primes


IRREG = load_irregular_primes(BFILE)
IRREG_SET = set(IRREG)
print("irregular primes loaded:", len(IRREG), "min:", IRREG[0], "max:", IRREG[-1])

# ----------------------------------------------------------------------
# 2. Number theory primitives (pure Python)
# ----------------------------------------------------------------------
_SMALL = None
_SMALL_LIMIT = 0


def small_primes(limit=100000):
    global _SMALL, _SMALL_LIMIT
    if _SMALL is not None and _SMALL_LIMIT >= limit:
        return _SMALL
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            start = i * i
            sieve[start::i] = bytearray(len(range(start, limit + 1, i)))
    _SMALL = [i for i in range(2, limit + 1) if sieve[i]]
    _SMALL_LIMIT = limit
    return _SMALL


MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)


def is_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_rho(n):
    if n % 2 == 0:
        return 2
    while True:
        y = random.randrange(1, n)
        c = random.randrange(1, n)
        m = 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g


def factorize(n):
    if n == 1:
        return []
    n0 = n
    res = []
    for p in small_primes():
        if p * p > n:
            break
        while n % p == 0:
            res.append(p)
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            res.append(m)
            continue
        d = pollard_rho(m)
        stack.append(d)
        stack.append(m // d)
    res.sort()
    assert math.prod(res) == n0, "factor mismatch"
    return res


def factor_trial(n):
    res = []
    for p in small_primes():
        if p * p > n:
            break
        while n % p == 0:
            res.append(p)
            n //= p
    if n > 1:
        res.append(n)
    return res


def ord_mod(a, q):
    order = q - 1
    for p in set(factor_trial(q - 1)):
        while order % p == 0 and pow(a, order // p, q) == 1:
            order //= p
    return order


# ----------------------------------------------------------------------
# 3. Order map
# ----------------------------------------------------------------------
deadline("before order map")
ORD = {}
for q in IRREG:
    n = ord_mod(B, q)
    ORD.setdefault(n, []).append(q)
deadline("after order map")
print("distinct ord values among irregular primes:", len(ORD))

print("\n--- verification of claimed pairs ---")
all_ok = True
for n, q in VERIFY_LIST:
    ok = (q in IRREG_SET) and (q in ORD.get(n, [])) and (pow(B, n, q) == 1)
    ok &= all(pow(B, n // p, q) != 1 for p in set(factor_trial(n))) if n > 1 else True
    all_ok &= ok
    print("n=%3d q=%-7d irregular=%s  in ORD[%d]=%s" % (n, q, q in IRREG_SET, n, q in ORD.get(n, [])))
print("ALL CLAIMED PAIRS OK:", all_ok)

print("\n--- rows n=2..96 ---")
rows = {n: ORD.get(n, []) for n in range(N_MIN, N_MAX + 1)}
for n in range(N_MIN, N_MAX + 1):
    if rows[n]:
        print("n=%3d : %s" % (n, ", ".join(map(str, rows[n]))))
n_nonempty = sum(1 for n in rows if rows[n])
print("nonempty rows in 2..96:", n_nonempty)

print("\n--- smallest ords beyond 96 (extension) ---")
big = sorted((n, qs) for n, qs in ORD.items() if n > N_MAX)
print("rows with n>96:", len(big))
for n, qs in big[:20]:
    print("n=%5d : %d primes, first: %s" % (n, len(qs), qs[:6]))

# ----------------------------------------------------------------------
# 4. Cross-check A: full factorization of Phi_n(10), nonempty rows n <= 60
# ----------------------------------------------------------------------
def phi_n_value(n, b=B, memo={}):
    if n in memo:
        return memo[n]
    val = b ** n - 1
    for d in range(1, n):
        if n % d == 0:
            val //= phi_n_value(d, b, memo)
    memo[n] = val
    return val


print("\n--- full factorization of Phi_n(10), nonempty rows n<=60 ---")
FAC = {}
deadline("before factorization A")
for n in sorted(k for k in rows if rows[k] and k <= 60):
    v = phi_n_value(n)
    fac = factorize(v)
    FAC[n] = (v, fac)
    irr = [q for q in fac if q in IRREG_SET]
    mark = "OK " if irr == rows[n] else "FAIL"
    print("%s n=%3d Phi=%s = %s" % (mark, n, v, " * ".join(map(str, fac))))
deadline("after factorization A")

# ----------------------------------------------------------------------
# 5. Cross-check B: minimal-order re-derivation (n=2..96 x 10000 primes)
# ----------------------------------------------------------------------
deadline("before cross-check B")
badB = 0
N_FACT = {n: sorted(set(factor_trial(n))) for n in range(N_MIN, N_MAX + 1)}
for n in range(N_MIN, N_MAX + 1):
    nps = N_FACT[n]
    for q in IRREG:
        if pow(B, n, q) == 1:
            mn = n
            for p in nps:
                while mn % p == 0 and pow(B, mn // p, q) == 1:
                    mn //= p
            # q | Phi_n(10)  <=>  n = ord*q^e ; for n<=96 and irregular q: <=> mn == n
            if (mn == n) != (q in rows[n]):
                badB += 1
                print("cross-check B mismatch: n=%d q=%d mn=%d" % (n, q, mn))
print("cross-check B done, mismatches:", badB)
deadline("after cross-check B")

# ----------------------------------------------------------------------
# 6. Cross-check C: direct divisibility Phi_n(10) % q for all rows n<=96
# ----------------------------------------------------------------------
deadline("before cross-check C")
badC = 0
for n in range(N_MIN, N_MAX + 1):
    if not rows[n]:
        continue
    v = phi_n_value(n)
    for q in rows[n]:
        if v % q != 0 or pow(B, n, q) != 1:
            badC += 1
            print("cross-check C mismatch: n=%d q=%d" % (n, q))
    # and: no OTHER irregular q <= 294001 divides Phi_n(10)
    for q in IRREG:
        if q not in rows[n] and v % q == 0:
            badC += 1
            print("cross-check C extra divisor: n=%d q=%d" % (n, q))
print("cross-check C done, mismatches:", badC)
deadline("after cross-check C")

# ----------------------------------------------------------------------
# 7. Statistics
# ----------------------------------------------------------------------
print("\n--- statistics ---")
total = len(IRREG)
for lim in (60, 96, 1000, 10000, 100000, 294001):
    cnt = sum(len(qs) for n, qs in ORD.items() if n <= lim)
    print("irregular primes with ord_q(10) <= %6d : %d" % (lim, cnt))
print("distinct ord values overall:", len(ORD))
minord, maxord = min(ORD), max(ORD)
print("min ord: %d -> %s" % (minord, ORD[minord]))
print("max ord: %d -> %s" % (maxord, ORD[maxord]))
qmax = IRREG[-1]
print("largest irregular prime:", qmax, "its ord:", ord_mod(B, qmax))

print("\nFINAL TABLE (n : irregular q | Phi_n(10), n=2..96):")
final = {n: rows[n] for n in range(N_MIN, N_MAX + 1) if rows[n]}
print(final)
flat = []
for n in range(N_MIN, N_MAX + 1):
    if rows[n]:
        flat.extend(rows[n])
print("flat sequence (sorted by n):", flat)
print("number of terms:", len(flat))

print("\nTOTAL TIME: %.2f s" % (time.time() - T0))

# ----------------------------------------------------------------------
# 8. Write result files
# ----------------------------------------------------------------------
def fmt_table():
    lines = []
    for n in range(N_MIN, N_MAX + 1):
        if rows[n]:
            lines.append("n=%-3d : %s" % (n, ", ".join(map(str, rows[n]))))
    return "\n".join(lines)


md = []
md.append("# M28 (A6 H3): иррегулярные простые делители Φ_n(10) (репьюниты)")
md.append("")
md.append("Дата: 2026-08-13. Источник иррегулярности: b-file A000928")
md.append("(`downloads/b000928.txt`, 10000 простых, 37..294001).")
md.append("")
md.append("Определение: для простого q ∤ 10 выполнено q | Φ_n(10) ⟺ n = ord_q(10)·q^e.")
md.append("При n ≤ 96 и q ≥ 37 (иррегулярные) множитель q^e вынужден равняться 1,")
md.append("поэтому для таблицы ниже q | Φ_n(10) ⟺ ord_q(10) = n.")
md.append("")
md.append("## Подтверждённая таблица (n = 2..96)")
md.append("")
md.append("```")
md.append(fmt_table())
md.append("```")
md.append("")
md.append("## Сверка с заданными парами")
md.append("")
for n, q in VERIFY_LIST:
    md.append("- n=%d: q=%d — %s" % (n, q, "ПОДТВЕРЖДЕНО" if q in rows.get(n, []) else "НЕ ПОДТВЕРЖДЕНО"))
md.append("")
md.append("## Расширение (новые строки относительно исходного списка)")
md.append("")
given = {n: {q for n0, q in VERIFY_LIST if n0 == n} for n, _ in VERIFY_LIST}
new_rows = []
for n in range(N_MIN, N_MAX + 1):
    extra = [q for q in rows[n] if q not in given.get(n, set())]
    if rows[n] and extra:
        new_rows.append("n=%d: %s" % (n, ", ".join(map(str, extra))))
md.append("\n".join(new_rows) if new_rows else "(нет — исходный список полон для n ≤ 96)")
md.append("")
md.append("## Полные факторизации Φ_n(10) для строк n ≤ 60")
md.append("")
md.append("```")
for n in sorted(FAC):
    v, fac = FAC[n]
    md.append("Φ_%d(10) = %d = %s" % (n, v, " * ".join(map(str, fac))))
md.append("```")
md.append("")
md.append("## Статистика")
md.append("")
md.append("- Всего иррегулярных простых в b-file (≤ 294001): %d" % total)
md.append("- Различных значений ord_q(10): %d" % len(ORD))
for lim in (60, 96, 1000, 10000, 100000, 294001):
    cnt = sum(len(qs) for n, qs in ORD.items() if n <= lim)
    md.append("- ord_q(10) ≤ %d: %d" % (lim, cnt))
md.append("- Минимальный порядок: %d (q = %s)" % (minord, ", ".join(map(str, ORD[minord]))))
md.append("- Максимальный порядок: %d (q = %s)" % (maxord, ", ".join(map(str, ORD[maxord]))))
md.append("- Крупнейшее иррегулярное q = %d: ord = %d" % (qmax, ord_mod(B, qmax)))
md.append("")
md.append("## Плоская последовательность (строки n=2..96 по возрастанию n)")
md.append("")
md.append(", ".join(map(str, flat)))
md.append("")
md.append("Число членов: %d" % len(flat))
md.append("")

with open(os.path.join(HERE, "m28_irregular_repunit_results.md"), "w") as f:
    f.write("\n".join(md))

# OEIS draft (tabl: row n = irregular q with ord_q(10) = n, n = 1..96)
oeis = []
oeis.append("%I Axxxxxx")
oeis.append("%S " + ", ".join(map(str, flat)))
oeis.append("%N Irregular primes q (A000928) such that the multiplicative order of 10")
oeis.append("%N modulo q is at most 96, i.e. irregular prime divisors of the cyclotomic")
oeis.append("%N values Phi_n(10) = product of (10^d-1)^mu(n/d) for some n <= 96;")
oeis.append("%N irregular triangle read by rows: row n lists irregular q with ord_q(10) = n.")
oeis.append("%C For a prime q not dividing 10, q divides Phi_n(10) iff n = ord_q(10)*q^e")
oeis.append("%C for some e >= 0.  For n <= 96 every irregular prime divisor of Phi_n(10)")
oeis.append("%C satisfies ord_q(10) = n exactly (the next case would be n = 3*37 = 111).")
oeis.append("%C Row n=1: none (q=3 is regular); row n=2: none (q=11 is regular).")
oeis.append("%C Values verified against the b-file of A000928 (q <= 294001) and by the")
oeis.append("%C factorization of Phi_n(10) for n <= 60 (pure Python: trial division,")
oeis.append("%C Miller-Rabin, Pollard rho).")
oeis.append(f"%C Rows (n : irregular q | Phi_n(10)):  {fmt_table()}")
oeis.append("%C The decimal period of 1/q has length ord_q(10) = n, so the sequence lists")
oeis.append("%C irregular primes with a short (<= 96) decimal period of their reciprocal.")
oeis.append("%e Phi_3(10) = 111 = 3*37, Phi_4(10) = 101, Phi_5(10) = 41*271,")
oeis.append("%e Phi_11(10) = 21649*513239, Phi_12(10) = 9901, Phi_18(10) = 19*52579,")
oeis.append("%e Phi_21(10) = 43*1933*10838689, Phi_22(10) = 11*23*4093*8779,")
oeis.append("%e Phi_33(10) = 67*1344628210313298373, Phi_34(10) = 103*4013*21993833369,")
oeis.append("%e Phi_58(10) = 59*154083204930662557781201849,")
oeis.append("%e Phi_96(10) = 97*206209*66554101249*75118313082913.")
oeis.append("%K tabl,nonn,hard")
oeis.append("%A Konstantin Kutsenko, Aug 13 2026")

with open(os.path.join(HERE, "m28_oeis_draft.txt"), "w") as f:
    f.write("\n".join(oeis) + "\n")

print("\nwritten: m28_irregular_repunit_results.md, m28_oeis_draft.txt")
