#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
M6 (A6 H2/H3): иррегулярность "родственников" full reptend простых (base 10).

Родственники P = простые q с ord_q(10) = P-1 (q != P), т.е. простые делители
кругового многочлена Phi_{P-1}(10) (T14). Плюс собираем ВСЕ уровни:
q с ord_q(10) = d, d | P-1 (делители Phi_d(10)) — "клан" P.

Гипотеза: иррегулярность родственников случайна -> доля иррегулярных
~ плотность Зигеля 1 - e^{-1/2} = 0.393469...

Иррегулярность: q | числитель(B_2k) для некоторого 2k <= q-3 (Kummer).
Источники:
  - downloads/b000928.txt (A000928, иррегулярные простые до 294001);
  - downloads/To163.txt (Buhler–Harvey 2011, иррегулярные индексы всех простых
    до 163,577,356; строка "p k:v,s,t ..." = иррегулярно, "p" = регулярно);
  - факторизации Phi_d(10) из FactorDB (кэшируются).

Выход: таблица + статистика + OEIS-кандидат (иррегулярные делители репьюнитов).
"""
import json
import math
import os
import sys
import time
import urllib.request

import sympy

HERE = os.path.dirname(os.path.abspath(__file__))
BFILE = os.path.join(HERE, "..", "..", "downloads", "b000928.txt")
TO163 = os.path.join(HERE, "..", "..", "downloads", "To163.txt")
CACHE = os.path.join(HERE, "m6_cache_factordb.json")
REPORT = os.path.join(HERE, "m6_irregular_report.md")

P_LIMIT = 300          # full reptend P <= 300
BFILE_LIMIT = 294001   # b-file A000928 покрывает до 294001
TO163_LIMIT = 163577356


# ---------------------------------------------------------------- b-file A000928
def load_irregular_bfile():
    irr = set()
    with open(BFILE) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 2 and parts[1].isdigit():
                irr.add(int(parts[1]))
    return irr


# ---------------------------------------------------------- Buhler table To163
class BuhlerTable:
    """Поиск в To163.txt (строки отсортированы по p)."""

    def __init__(self, path):
        with open(path, "rb") as fh:
            self.data = fh.read()
        self.len = len(self.data)

    def check(self, q):
        """Возвращает ('irr', [k...]) / ('reg', []) / ('out', []) для простого q."""
        if q > TO163_LIMIT:
            return ("out", [])
        key = b"\n" + str(q).encode()
        i = self.data.find(key)
        if i < 0:
            return ("out", [])
        j = self.data.find(b"\n", i + 1)
        line = self.data[i + 1:j].decode()
        parts = line.split()
        ks = []
        for tok in parts[1:]:
            tok = tok.rstrip(";")
            if ":" in tok and "," in tok:
                ks.append(int(tok.split(":")[0]))
        if ks:
            return ("irr", ks)
        return ("reg", [])


# ------------------------------------------------------------------- full reptend
def is_full_reptend(P):
    m = P - 1
    fac = sympy.factorint(m)
    if pow(10, m, P) != 1:
        return False
    for ell in fac:
        if pow(10, m // ell, P) == 1:
            return False
    return True


def full_reptend_primes(limit):
    return [p for p in sympy.primerange(3, limit + 1) if is_full_reptend(p)]


# ------------------------------------------------------------- factorDB queries
def fetch_factordb(n, cache):
    if n in cache:
        return cache[n]
    url = "http://factordb.com/api?query=%d" % n
    result = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ath-m6/1.0"})
            data = urllib.request.urlopen(req, timeout=90).read()
            result = json.loads(data)
            break
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    if result is None:
        cache[n] = ("ERR", {})
        return cache[n]
    status = result.get("status", "U")
    fac = {}
    for item in result.get("factors", []):
        p = int(item[0])
        e = int(item[1])
        fac[p] = fac.get(p, 0) + e
    cache[n] = (status, fac)
    return cache[n]


def save_cache(cache):
    with open(CACHE, "w") as fh:
        json.dump({str(k): v for k, v in cache.items()}, fh, indent=1)


def load_cache():
    if os.path.exists(CACHE):
        with open(CACHE) as fh:
            raw = json.load(fh)
        out = {}
        for k, v in raw.items():
            status, fac = v
            out[int(k)] = (status, {int(p): e for p, e in fac.items()})
        return out
    return {}


# ------------------------------------------------------------ order of 10 mod q
def mobius(n):
    f = sympy.factorint(n)
    if any(e > 1 for e in f.values()):
        return 0
    return -1 if len(f) % 2 else 1


def phi_10(d):
    """Круговой многочлен Phi_d(10) через формулу Мебиуса."""
    num = 1
    den = 1
    for e in sympy.divisors(d):
        m = mobius(d // e)
        if m > 0:
            num *= (10 ** e - 1) ** m
        elif m < 0:
            den *= (10 ** e - 1) ** (-m)
    assert num % den == 0
    return num // den


def ord10_mod_q(q, divisors=None):
    if divisors is None:
        divisors = sorted(sympy.factorint(q - 1).keys())
    order = q - 1
    for ell in divisors:
        while order % ell == 0 and pow(10, order // ell, q) == 1:
            order //= ell
    return order


def has_exact_order(q, target):
    if (q - 1) % target != 0:
        return False
    if pow(10, target, q) != 1:
        return False
    for ell in sympy.factorint(target).keys():
        if pow(10, target // ell, q) == 1:
            return False
    return True


# ----------------------------------------------------- классификация иррегулярности
def classify(q, irr_bfile, buhler):
    if q <= BFILE_LIMIT:
        if q in irr_bfile:
            return ("ДА", "b-file A000928", "irr")
        return ("нет", "b-file A000928", "reg")
    st, ks = buhler.check(q)
    if st == "irr":
        return ("ДА", "Buhler To163: k=%s" % ",".join(map(str, ks)), "irr")
    if st == "reg":
        return ("нет", "Buhler To163", "reg")
    return ("?", "вне таблиц (q > %.0f млн)" % (TO163_LIMIT / 1e6), "?")


def binom_tail(n, k, p):
    """P(X <= k) для X ~ Bin(n, p)."""
    s = 0.0
    for j in range(k + 1):
        s += math.comb(n, j) * (p ** j) * ((1 - p) ** (n - j))
    return s


def main():
    cache = load_cache()
    irr_bfile = load_irregular_bfile()
    buhler = BuhlerTable(TO163)
    print("b-file A000928: %d irregular primes up to %d" % (len(irr_bfile), BFILE_LIMIT))

    Ps = full_reptend_primes(P_LIMIT)
    print("full reptend P <= %d: %d primes" % (P_LIMIT, len(Ps)))
    print(Ps)

    # множество уровней d | P-1 (все P)
    levels = set()
    for P in Ps:
        for d in sympy.divisors(P - 1):
            if d >= 2:
                levels.add(d)
    levels = sorted(levels)
    print("уровней d: %d" % len(levels))

    # сбор делителей Phi_d(10): q -> (d, P_parent)
    q_level = {}      # q -> d
    q_parents = {}    # q -> список P, для которых d | P-1
    missing = []
    for idx, d in enumerate(levels):
        phi = phi_10(d)
        status, fac = fetch_factordb(phi, cache)
        if idx % 20 == 0:
            save_cache(cache)
        if status not in ("FF", "P", "PRP"):
            missing.append((d, status))
        for q, e in fac.items():
            if q <= 1:
                continue
            if not sympy.isprime(q):
                sub = sympy.factorint(q)
                for qq, ee in sub.items():
                    if has_exact_order(qq, d):
                        q_level[qq] = d
                continue
            if has_exact_order(q, d):
                q_level[q] = d
    save_cache(cache)

    # родители: P с d | P-1
    level_to_Ps = {}
    for P in Ps:
        for d in sympy.divisors(P - 1):
            if d >= 2:
                level_to_Ps.setdefault(d, []).append(P)
    for q, d in q_level.items():
        q_parents[q] = level_to_Ps.get(d, [])

    # сами P как "тривиальные родственники" (P | Phi_{P-1}(10))
    for P in Ps:
        if P in q_level:
            q_level.pop(P)  # исключаем самих P из родственников

    # таблица строгих родственников (уровень P-1)
    strict = []
    for q, d in q_level.items():
        if d in set(P - 1 for P in Ps):
            strict.append((q, d))
    strict.sort()

    # полная выборка (все уровни)
    allq = sorted(q_level.items())

    def stats_for(items):
        n = len(items)
        checked = 0
        irr = 0
        unk = 0
        rows = []
        for q, d in items:
            verdict, src, kind = classify(q, irr_bfile, buhler)
            checked += kind in ("irr", "reg")
            irr += kind == "irr"
            unk += kind == "?"
            rows.append((q, d, verdict, src))
        frac = (irr / checked) if checked else 0.0
        return n, checked, irr, unk, frac, rows

    n1, c1, i1, u1, f1, rows1 = stats_for(strict)
    n2, c2, i2, u2, f2, rows2 = stats_for(allq)

    # сами P
    p_rows = []
    p_checked = p_irr = 0
    for P in Ps:
        verdict, src, kind = classify(P, irr_bfile, buhler)
        p_rows.append((P, verdict, src, kind))
        if kind in ("irr", "reg"):
            p_checked += 1
            p_irr += kind == "irr"

    ziel = 1 - math.exp(-0.5)
    print("")
    print("=== статистика ===")
    print("гипотеза Зигеля: 1-e^(-1/2) = %.6f" % ziel)
    print("строгие родственники (ord = P-1): всего %d, проверено %d, иррегулярных %d, доля %.6f, неизвестно %d"
          % (n1, c1, i1, f1, u1))
    if c1:
        print("  биномиальный хвост P(X<=%d | n=%d, p=0.3935) = %.4f" % (i1, c1, binom_tail(c1, i1, ziel)))
    print("весь клан (все уровни d | P-1): всего %d, проверено %d, иррегулярных %d, доля %.6f, неизвестно %d"
          % (n2, c2, i2, f2, u2))
    if c2:
        print("  биномиальный хвост P(X<=%d | n=%d, p=0.3935) = %.4f" % (i2, c2, binom_tail(c2, i2, ziel)))
    print("сами full reptend P <= %d: %d, иррегулярных %d (доля %.6f)" % (P_LIMIT, p_checked, p_irr, p_irr / p_checked))
    print("неполные факторизации factordb:", missing)

    # OEIS-кандидат: иррегулярные q из всей коллекции
    oeis_full = []
    for q, d in allq:
        verdict, src, kind = classify(q, irr_bfile, buhler)
        if kind == "irr":
            oeis_full.append((q, d))
    oeis_full.sort()
    # + сами P, если иррегулярны
    oeis_p = [P for P in Ps if classify(P, irr_bfile, buhler)[2] == "irr"]

    print("")
    print("OEIS-кандидат 'иррегулярные делители репьюнитов' (проверенная часть, %d):" % len(oeis_full))
    print(", ".join(str(q) for q, d in oeis_full))

    # отчёт
    lines = []
    lines.append("# M6: иррегулярность родственников full reptend простых (base 10, P <= %d)" % P_LIMIT)
    lines.append("")
    lines.append("Гипотеза (Siegel): доля иррегулярных среди случайных простых = 1 - e^(-1/2) = %.6f" % ziel)
    lines.append("")
    lines.append("Родственники P = простые q с ord_q(10) = P-1, q != P (делители Phi_{P-1}(10), T14).")
    lines.append("Клан P = все уровни: q с ord_q(10) = d, d | P-1 (делители Phi_d(10)).")
    lines.append("")
    lines.append("## Сводная статистика")
    lines.append("")
    lines.append("- full reptend P <= %d: %d" % (P_LIMIT, len(Ps)))
    lines.append("- строгие родственники (ord = P-1): всего %d; проверено %d; иррегулярных %d; доля %.4f; неизвестно %d" % (n1, c1, i1, f1, u1))
    lines.append("- весь клан (все уровни): всего %d; проверено %d; иррегулярных %d; доля %.4f; неизвестно %d" % (n2, c2, i2, f2, u2))
    if c1:
        lines.append("- биномиальный тест (строгие): P(X<=%d | n=%d, p=%.4f) = %.4f" % (i1, c1, ziel, binom_tail(c1, i1, ziel)))
    if c2:
        lines.append("- биномиальный тест (клан): P(X<=%d | n=%d, p=%.4f) = %.4f" % (i2, c2, ziel, binom_tail(c2, i2, ziel)))
    lines.append("- сами P: иррегулярных %d из %d (доля %.4f)" % (p_irr, p_checked, p_irr / p_checked))
    lines.append("")
    lines.append("Источники иррегулярности: b-file A000928 (до %d) + таблица Buhler/Harvey" % BFILE_LIMIT)
    lines.append("To163 (все простые до %d); большие q — за пределами опубликованных таблиц." % TO163_LIMIT)
    lines.append("")
    lines.append("## Таблица строгих родственников (ord_q(10) = P-1)")
    lines.append("")
    lines.append("| P | P-1 | q | цифр | иррегулярно? | источник |")
    lines.append("|---|---|---|---|---|---|")
    for q, d, verdict, src in rows1:
        P = q_parents.get(q, [None])[0]
        lines.append("| %s | %d | %d | %d | %s | %s |" % (P, d, q, len(str(q)), verdict, src))
    lines.append("")
    lines.append("## Весь клан (все уровни d | P-1)")
    lines.append("")
    lines.append("| q | ord_q(10)=d | родители P (d | P-1) | иррегулярно? | источник |")
    lines.append("|---|---|---|---|---|")
    for q, d, verdict, src in rows2:
        parents = ",".join(map(str, q_parents.get(q, [])))
        lines.append("| %d | %d | %s | %s | %s |" % (q, d, parents, verdict, src))
    lines.append("")
    lines.append("## OEIS-кандидат: иррегулярные делители репьюнитов")
    lines.append("")
    lines.append("Иррегулярные простые q с ord_q(10) = d, d | P-1 для full reptend P <= %d" % P_LIMIT)
    lines.append("(проверенная часть: %d членов):" % len(oeis_full))
    lines.append("")
    lines.append(", ".join(str(q) for q, d in oeis_full))
    lines.append("")
    lines.append("С уровнями:")
    lines.append("")
    for q, d in oeis_full:
        lines.append("%d (ord %d)" % (q, d))
    lines.append("")
    lines.append("Иррегулярные сами P (тривиальные делители Phi_{P-1}(10)): %s" % ", ".join(map(str, oeis_p)))
    if missing:
        lines.append("")
        lines.append("Неполные факторизации factordb: %s" % missing)
    lines.append("")
    with open(REPORT, "w") as fh:
        fh.write("\n".join(lines))
    print("отчёт сохранён: %s" % REPORT)


if __name__ == "__main__":
    t0 = time.time()
    main()
    print("время: %.1f c" % (time.time() - t0))
