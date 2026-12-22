# -*- coding: utf-8 -*-
"""Instrumented probe to locate the stall in m28_irregular_repunit.py"""
import math
import os
import random
import sys
import time

LOG = "ath/research/m28_probe.log"


def mark(msg):
    with open(LOG, "a") as f:
        f.write("%.2f  %s\n" % (time.time(), msg))


open(LOG, "w").close()
mark("start")

IRREG = []
with open("downloads/b000928.txt") as f:
    for ln in f:
        parts = ln.split()
        if len(parts) >= 2:
            try:
                int(parts[0])
                p = int(parts[1])
            except ValueError:
                continue
            IRREG.append(p)
IRREG.sort()
IRREG_SET = set(IRREG)
mark("loaded %d irregular primes" % len(IRREG))

_SMALL = None


def small_primes(limit=100000):
    global _SMALL
    if _SMALL is not None and _SMALL[-1] >= limit:
        return _SMALL
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            start = i * i
            sieve[start::i] = bytearray(len(range(start, limit + 1, i)))
    _SMALL = [i for i in range(2, limit + 1) if sieve[i]]
    return _SMALL


mark("sieve ready %d" % len(small_primes()))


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


ORD = {}
for i, q in enumerate(IRREG):
    n = ord_mod(10, q)
    ORD.setdefault(n, []).append(q)
    if i % 2000 == 1999:
        mark("order map %d/%d" % (i + 1, len(IRREG)))
mark("order map done, %d distinct" % len(ORD))

rows = {n: ORD.get(n, []) for n in range(2, 97)}
mark("rows computed")


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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
    assert math.prod(res) == n0
    return res


def phi_n_value(n, b=10, memo={}):
    if n in memo:
        return memo[n]
    val = b ** n - 1
    for d in range(1, n):
        if n % d == 0:
            val //= phi_n_value(d, b, memo)
    memo[n] = val
    return val


for n in sorted(k for k in rows if rows[k]):
    v = phi_n_value(n)
    fac = factorize(v)
    mark("factored n=%d -> %s" % (n, fac))

mark("factorization done")

N_FACT = {n: sorted(set(factor_trial(n))) for n in range(2, 97)}
for n in range(2, 97):
    nps = N_FACT[n]
    for q in IRREG:
        if pow(10, n, q) == 1:
            mn = n
            for p in nps:
                while mn % p == 0 and pow(10, mn // p, q) == 1:
                    mn //= p
    if n % 20 == 0:
        mark("crossB n=%d" % n)
mark("cross-check B done")

# stats
for lim in (60, 96, 1000, 10000, 100000, 294001):
    cnt = sum(len(qs) for n, qs in ORD.items() if n <= lim)
    mark("stat lim=%d cnt=%d" % (lim, cnt))
mark("ALL DONE")
print("ALL DONE")
