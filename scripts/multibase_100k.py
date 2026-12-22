#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
G1 (ath/docs/ROADMAP_MULTIMACHINE.md): Мультибаза до 10^5 — все базы b = 2..30.

Для каждой базы b ∈ [2, 30] и каждого простого p, 2 < p < 100000, gcd(b, p) = 1,
вычисляется ord = ord_p(b) (мультипликативный порядок b по модулю p) и p
классифицируется как k-рептенд (период T = ord = (p-1)/k):

    k = 1 (полный рептенд): ord == p - 1
    k = 2 (half-рептенд):   ord == (p - 1) / 2
    k = 3:                  ord == (p - 1) / 3
    k = 4:                  ord == (p - 1) / 4

Для k = 1 дополнительно считается подкласс p ≡ 3 (mod 4) — именно там работает
связь X = -(b+1)*h_-(p) (числа Бернулли / числа классов ℚ(√-p), DFT-1).

Метод (тот же, что в ath/research/multibase/run_m21_100bases_100k.py и
ath/FullReptend.py):
  * решето Эратосфена до LIMIT  (π(10^5) = 9592);
  * spf-решето для быстрой факторизации p-1;
  * ord_p(b): order = p-1; для каждого простого q | p-1, пока q | order и
    b^(order/q) ≡ 1 (mod p): order /= q  — pow(b, e, p) в C (gmpy2 не обязателен).

Артефакты:
  * ath/research/multibase_100k.csv — (b, p, k, ord) для всех классифицированных пар;
  * ath/docs/multibase_100k.md — отчёт (таблицы a/b/c + проверки).
"""
import math
import os
import sys
import time

LIMIT = 100000          # p < 100000 (простое 99991 — последнее)
BASES = list(range(2, 31))
NP_EXPECT = 9592        # π(10^5)

HERE = os.path.dirname(os.path.abspath(__file__))      # ath/research
DOCS = os.path.join(os.path.dirname(HERE), "docs")     # ath/docs
CSV_PATH = os.path.join(HERE, "multibase_100k.csv")
MD_PATH = os.path.join(DOCS, "multibase_100k.md")

# Известные счётчики full-reptend (p >= 7) сессии 13 (multibase/run_m21_100bases_100k.py)
# — используем как независимую сверку алгоритма ord.
KNOWN_FR_GE7 = {2: 3601, 3: 3627, 4: 0, 5: 3792, 6: 3585, 7: 3608, 8: 2157,
                9: 0, 10: 3617, 11: 3636, 12: 3637, 13: 3637, 14: 3599,
                15: 3609, 16: 0, 17: 3615, 20: 3815, 25: 0, 27: 2184}

# Несколько заведомо известных ord для независимой сверки (грубая проверка:
# вычисление ord перебором степеней, без факторизации p-1).
SPOT = {  # (b, p) -> ожидаемый ord
    (2, 3): 2, (2, 5): 4, (2, 7): 3, (2, 11): 10, (2, 13): 12,
    (10, 7): 6, (10, 13): 6, (10, 17): 16, (3, 7): 6, (7, 5): 4,
}


def sieve(n):
    s = bytearray(b'\x01') * (n + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:n + 1:i] = b'\x00' * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if s[i]]


def spf_sieve(n):
    """Наименьший простой делитель для каждого i <= n."""
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def distinct_prime_factors(n, spf):
    fs = []
    while n > 1:
        q = spf[n]
        fs.append(q)
        while n % q == 0:
            n //= q
    return fs


def mult_order(b, p, fac):
    """ord_p(b) через факторизацию p-1 (fac — простые делители p-1)."""
    o = p - 1
    for q in fac:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def brute_order(b, p):
    """Эталон ord перебором степеней (для SPOT-проверок, маленькие p)."""
    x, o = b % p, 1
    while x != 1:
        x = (x * b) % p
        o += 1
    return o


def fmt_first(seq, n=20):
    """Первые n элементов как строка '3, 5, 11, ...'."""
    if not seq:
        return "—"
    s = ", ".join(str(x) for x in seq[:n])
    if len(seq) > n:
        s += ", …"
    return s


def main():
    t0 = time.perf_counter()

    # ---------- решето и факторизация ----------
    primes = sieve(LIMIT - 1)  # простые p < LIMIT
    assert len(primes) == NP_EXPECT, f"{len(primes)} != {NP_EXPECT}"
    spf = spf_sieve(LIMIT)
    phifac = {p: distinct_prime_factors(p - 1, spf) for p in primes}
    t1 = time.perf_counter()

    # ---------- SPOT-проверка алгоритма ----------
    spot_bad = []
    for (b, p), exp in SPOT.items():
        got = mult_order(b, p, phifac[p])
        if got != exp or brute_order(b, p) != exp:
            spot_bad.append(((b, p), exp, got))
    assert not spot_bad, f"SPOT mismatch: {spot_bad}"

    # ---------- основной расчёт ----------
    rows = []          # (b, p, k, ord)
    stats = {}         # b -> dict
    total_pairs = 0
    for b in BASES:
        st = {"full": [], "full3m4": [], "k2": 0, "k3": 0, "k4": 0,
              "n_pairs": 0}
        for p in primes:
            if p < 3 or math.gcd(p, b) != 1:
                continue
            st["n_pairs"] += 1
            o = mult_order(b, p, phifac[p])
            pm1 = p - 1
            if o == pm1:                     # k = 1: полный рептенд
                st["full"].append(p)
                if p % 4 == 3:
                    st["full3m4"].append(p)
                rows.append((b, p, 1, o))
            elif 2 * o == pm1:               # k = 2: half
                st["k2"] += 1
                rows.append((b, p, 2, o))
            elif 3 * o == pm1:               # k = 3
                st["k3"] += 1
                rows.append((b, p, 3, o))
            elif 4 * o == pm1:               # k = 4
                st["k4"] += 1
                rows.append((b, p, 4, o))
        stats[b] = st
        total_pairs += st["n_pairs"]
    t2 = time.perf_counter()

    # ---------- CSV ----------
    with open(CSV_PATH, "w") as f:
        f.write("b,p,k,ord\n")
        for b, p, k, o in rows:
            f.write(f"{b},{p},{k},{o}\n")

    # ---------- сверка с сессией 13 (p >= 7) ----------
    mism = []
    for b, known in KNOWN_FR_GE7.items():
        got = sum(1 for p in stats[b]["full"] if p >= 7)
        if got != known:
            mism.append((b, known, got))
    check_line = ("ОК: все {n} известных FR-счётчиков (p>=7) совпали"
                  if not mism else
                  f"РАСХОЖДЕНИЯ с сессией 13: {mism}").format(n=len(KNOWN_FR_GE7))

    # ---------- Markdown-отчёт ----------
    t3 = time.perf_counter()
    total_full = sum(len(st["full"]) for st in stats.values())
    total_full34 = sum(len(st["full3m4"]) for st in stats.values())
    total_k2 = sum(st["k2"] for st in stats.values())
    total_k3 = sum(st["k3"] for st in stats.values())
    total_k4 = sum(st["k4"] for st in stats.values())

    md = []
    md.append("# Мультибаза до 10^5: full- и k-рептенды для всех баз b = 2..30\n")
    md.append("> Задача **G1** из `ath/docs/ROADMAP_MULTIMACHINE.md`. "
              "Скрипт: `ath/research/multibase_100k.py`. "
              f"Дата прогона: {time.strftime('%Y-%m-%d %H:%M:%S')}.\n")
    md.append("## Параметры и метод\n")
    md.append(f"- Диапазон: простые `p`, `3 <= p < {LIMIT}` (последнее `{primes[-1]}`), "
              f"`gcd(b, p) = 1`; π(10^5) = {NP_EXPECT}.\n")
    md.append(f"- Классификация: `ord_p(b) = (p-1)/k` при `k = 1,2,3,4` "
              "(k=1 — полный рептенд, k=2 — half).\n")
    md.append(f"- Вычисление `ord`: факторизация `p-1` (spf-решето), деление порядка на "
              "простые `q | p-1` пока `b^(ord/q) ≡ 1 (mod p)`.\n")
    md.append(f"- Проверено пар (b, p): **{total_pairs}**; "
              f"решето+факторизация {t1 - t0:.2f} с, расчёт {t2 - t1:.2f} с, "
              f"итого {t3 - t0:.2f} с.\n")
    md.append(f"- Сверка: {check_line}.\n")
    md.append(f"- SPOT-проверки ord (перебором степеней): {len(SPOT)} пар — все сошлись.\n")

    md.append("\n## (а) Full-reptend простые p < 10^5 по каждой базе\n")
    md.append("Первые 20 примеров; `count` — все full-reptend `p`, `3 <= p < 100000`; "
              "`full, p≡3 mod 4` — подкласс (связь X = −(b+1)·h₋). "
              "Включены и малые p = 3, 5 (там ord_p(b) = p−1 достижим); счётчики по "
              "классической конвенции `p >= 7` совпали с сессией 13 — см. Проверки ниже.\n")
    md.append("\n| b | count full | из них p≡3 mod 4 | min full | первые 20 full (p) |")
    md.append("|---|---:|---:|---:|---|")
    for b in BASES:
        st = stats[b]
        full = st["full"]
        md.append(f"| {b} | {len(full)} | {len(st['full3m4'])} | "
                  f"{full[0] if full else '—'} | {fmt_first(full)} |")

    md.append("\n## (б) Сводная таблица классов k = 1..4\n")
    md.append("| b | k=1 (full) | k=2 (half) | k=3 | k=4 | всего классиф. |")
    md.append("|---:|---:|---:|---:|---:|---:|")
    for b in BASES:
        st = stats[b]
        md.append(f"| {b} | {len(st['full'])} | {st['k2']} | {st['k3']} | {st['k4']} "
                  f"| {len(st['full']) + st['k2'] + st['k3'] + st['k4']} |")
    md.append(f"| **Σ** | **{total_full}** | **{total_k2}** | **{total_k3}** | "
              f"**{total_k4}** | **{total_full + total_k2 + total_k3 + total_k4}** |")

    md.append("\n## (в) Минимальное full-reptend p для каждой базы\n")
    md.append("| b | min full p | p mod 4 |")
    md.append("|---:|---:|---:|")
    for b in BASES:
        full = stats[b]["full"]
        md.append(f"| {b} | {full[0] if full else '—'} | "
                  f"{full[0] % 4 if full else '—'} |")

    md.append("\n## Дополнительно\n")
    md.append(f"- Среди full-reptend пар (b, p): `p ≡ 3 (mod 4)` — "
              f"**{total_full34}** из **{total_full}** "
              f"({100.0 * total_full34 / total_full:.1f}%).\n")
    md.append(f"- CSV: `ath/research/multibase_100k.csv` — {len(rows)} строк "
              "(столбцы `b, p, k, ord`), строки = классифицированные (b, p).\n")

    with open(MD_PATH, "w") as f:
        f.write("\n".join(md) + "\n")

    # ---------- stdout ----------
    print(f"primes={NP_EXPECT}, pairs={total_pairs}, csv_rows={len(rows)}")
    print(f"time: sieve+fac {t1 - t0:.2f}s, compute {t2 - t1:.2f}s, total {t3 - t0:.2f}s")
    print(f"totals: full={total_full} (3mod4={total_full34}), k2={total_k2}, "
          f"k3={total_k3}, k4={total_k4}")
    print(f"check: {check_line}")
    print(f"csv -> {CSV_PATH}")
    print(f"md  -> {MD_PATH}")


if __name__ == "__main__":
    main()
