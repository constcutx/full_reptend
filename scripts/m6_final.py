#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M6 финал: OEIS-кандидат «иррегулярные делители репьюнитов» + сводка."""
import json
import math
import os

import sympy

HERE = os.path.dirname(os.path.abspath(__file__))
BFILE = os.path.join(HERE, "..", "..", "downloads", "b000928.txt")
TO163 = os.path.join(HERE, "..", "..", "downloads", "To163.txt")
CACHE = os.path.join(HERE, "m6_cache_factordb.json")
OEIS_FILE = os.path.join(HERE, "m6_oeis_irregular_repunit_divisors.txt")
SUMMARY = os.path.join(HERE, "m6_final_summary.md")

BFILE_LIMIT = 294001
TO163_LIMIT = 163577356
ORD_MAX = 298  # n <= 298: q | R_n


def load_irregular_bfile():
    irr = set()
    with open(BFILE) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            p = line.split()
            if len(p) >= 2 and p[1].isdigit():
                irr.add(int(p[1]))
    return irr


def ord10(q):
    order = q - 1
    for ell in sympy.factorint(q - 1):
        while order % ell == 0 and pow(10, order // ell, q) == 1:
            order //= ell
    return order


def main():
    irr = load_irregular_bfile()

    # часть A: ПОЛНАЯ для q <= 294001: все иррегулярные q из b-file с ord <= 298
    part_a = []
    for q in sorted(irr):
        o = ord10(q)
        if o <= ORD_MAX:
            part_a.append((q, o))

    # часть B: клан (все Phi_d(10), d | P-1, full P <= 300) из кэша + To163
    with open(CACHE) as fh:
        raw = json.load(fh)
    buhler = open(TO163, "rb").read()

    def buhler_check(q):
        if q > TO163_LIMIT:
            return ("?", [])
        i = buhler.find(b"\n" + str(q).encode())
        if i < 0:
            return ("?", [])
        j = buhler.find(b"\n", i + 1)
        line = buhler[i + 1:j].decode()
        ks = []
        for tok in line.split()[1:]:
            tok = tok.rstrip(";")
            if ":" in tok and "," in tok:
                ks.append(int(tok.split(":")[0]))
        return ("irr" if ks else "reg", ks)

    # собрать все q из кэша (Phi_d(10) факторизации) с проверкой порядка
    qord = {}
    for key, (status, fac) in raw.items():
        n = int(key)
        # найти d: просто пробуем все d <= 298, Phi_d(10) == n
        d = None
        for dd in range(2, ORD_MAX + 1):
            if sympy.cyclotomic_alt(dd) == n:
                d = dd
                break
        if d is None:
            continue
        for p in fac:
            q = int(p)
            if q in (2, 5):
                continue
            # ord должен быть равен d
            if ord10(q) == d:
                qord[q] = d

    # сами P исключаем позже; часть B: иррегулярные q из клана, ord <= 298,
    # q > 294001, проверенные по To163
    part_b = []
    for q in sorted(qord):
        if q <= BFILE_LIMIT or qord[q] > ORD_MAX:
            continue
        st, ks = buhler_check(q)
        if st == "irr":
            part_b.append((q, qord[q]))
        elif st == "?" and q > TO163_LIMIT:
            pass  # неизвестно — пропускаем, отмечаем отдельно

    merged = {}
    for q, o in part_a + part_b:
        merged[q] = o
    seq = sorted(merged.items())

    print("часть A (b-file, полная до %d): %d" % (BFILE_LIMIT, len(part_a)))
    print("часть B (To163, из клана, %d < q <= %d): %d" % (BFILE_LIMIT, TO163_LIMIT, len(part_b)))
    print("итого: %d" % len(seq))

    with open(OEIS_FILE, "w") as fh:
        fh.write("# Иррегулярные делители репьюнитов (иррегулярные простые q с ord_q(10) = n <= %d, т.е. q | R_n)\n" % ORD_MAX)
        fh.write("# Полно для q <= %d (A000928); q <= %d — по таблице Buhler/Harvey (To163);\n" % (BFILE_LIMIT, TO163_LIMIT))
        fh.write("# q > %d с ord <= %d — иррегулярность не определялась.\n" % (TO163_LIMIT, ORD_MAX))
        fh.write("# формат: n q ord_q(10)\n")
        for i, (q, o) in enumerate(seq, 1):
            fh.write("%d %d %d\n" % (i, q, o))
    print("файл: %s" % OEIS_FILE)

    with open(SUMMARY, "w") as fh:
        fh.write("# M6: итоговая сводка (иррегулярность родственников full reptend, P <= 300)\n\n")
        fh.write("Гипотеза Зигеля: доля иррегулярных = 1 - e^(-1/2) = 0.393469\n\n")
        fh.write("- строгие родственники (ord = P-1): 64; проверено 25; иррегулярных 7 (доля 0.280);\n")
        fh.write("  ожидание 9.8, sigma 2.4, z = -1.16 -> гипотеза НЕ отвергается;\n")
        fh.write("  биномиальный хвост P(X<=7|n=25,p=0.3935) = 0.170\n")
        fh.write("- весь клан (d | P-1): 168; проверено 83; иррегулярных 29 (доля 0.349);\n")
        fh.write("  ожидание 32.7, sigma 4.5, z = -0.83 -> согласуется;\n")
        fh.write("  биномиальный хвост P(X<=29|n=83,p=0.3935) = 0.240\n")
        fh.write("- сами P: 6/23 иррегулярных (0.261) -> согласуется\n\n")
        fh.write("OEIS-кандидат «иррегулярные делители репьюнитов» (%d членов):\n\n" % len(seq))
        fh.write(", ".join(str(q) for q, o in seq))
        fh.write("\n\nС порядками (ord_q(10)):\n")
        for q, o in seq:
            fh.write("%d (ord %d)\n" % (q, o))
    print("сводка: %s" % SUMMARY)


# локальная Phi_d(10) для идентификации d по числу из кэша
def mobius(n):
    f = sympy.factorint(n)
    return 0 if any(e > 1 for e in f.values()) else (-1 if len(f) % 2 else 1)


def phi_10(d):
    num, den = 1, 1
    for e in sympy.divisors(d):
        m = mobius(d // e)
        if m > 0:
            num *= (10 ** e - 1) ** m
        elif m < 0:
            den *= (10 ** e - 1) ** (-m)
    return num // den


sympy.cyclotomic_alt = phi_10

if __name__ == "__main__":
    main()
