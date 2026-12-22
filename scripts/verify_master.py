#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Мастер-формула (k = 1, full-reptend p ≡ 3 (mod 4), p >= 7):

        X(n/P) = (n/p)·X(1/P) = −(n/p)·(b+1)·h₋(p)   для ВСЕХ n ∈ [1, p−1],

где:
  * P = p, база b ∈ [2, 30], gcd(b, p) = 1, ord_p(b) = p − 1 (полный рептенд,
    период дроби n/p имеет T = p−1 цифр при любом n, 1 <= n <= p−1);
  * X(n/P) = Σ_{i=0}^{T−1} d_i·(−1)^i — знакопеременная сумма цифр периода n/P
    в базе b; цифры — делением в столбик: r_0 = n, d_i = ⌊b·r_i/p⌋,
    r_{i+1} = (b·r_i) mod p;
  * (n/p) — символ Лежандра: pow(n, (p−1)/2, p) == 1 → +1, == p−1 → −1
    (критерий Эйлера; n ∈ [1, p−1], n ≠ 0);
  * h₋(p) = −X(1/P)/(b+1) — целое положительное (проверка делимости
    (b+1) | X(1/P) — часть проверки); одно и то же для всех баз по данному p.

Теоретический фон: X(n/P) = (n/p)·X(1/P), т.к. цифры n/P при n ≡ b^j (mod p)
являются циклическим сдвигом цифр 1/P на j позиций (T = p−1 чётно, знак
знакопеременной суммы умножается на (−1)^j), а (n/p) = (b/p)^j = (−1)^j,
поскольку для full-reptend автоматически (b/p) = −1 (иначе ord_p(b) | (p−1)/2).
Соответствие X(1/P) = −(b+1)·h₋(p) — теорема DFT-1 (Гирстмайр/Дирихле);
в ath/docs/theorems.md (xn_main/xam_master) доказана в Lean — здесь независимый
численный контроль (проверка xn_main уже выполнена в witness_tables.md для
n = 1; этот скрипт проверяет ВСЕ числители n).

Объём/стратегия (полный перебор всех n длинным делением O(p²) на пару — дорого):
  (а) p < --p-full (500): ВСЕ n ∈ [1, p−1], все базы — полное длинное деление
      каждого n (независимый контроль);
  (б) p ∈ [500, limit): базы b ∈ --full-bases (2, 10): ВСЕ n — полное длинное
      деление (сплошной контроль на двух базах);
  (в) остальные пары (p ∈ [500, limit)): выборка n: n = 1..min(p−1, --head)
      + --rand случайных + границы {2, (p−1)/2, p−2} — полное длинное деление
      каждого выбранного n;
  (г) для КАЖДОЙ пары — структурная проверка символа Лежандра для ВСЕХ n:
      (n/p) = (−1)^j, где j = pos[n] из цикла степеней b (b — первообразный
      корень mod p, ord = p−1); сверяется с pow-критерием Эйлера.

Проверки целостности (ожидается 0 нарушений каждой):
  1. (b/p) = −1 (необходимо для full-reptend при p ≡ 3 (mod 4));
  2. делимость (b+1) | X(1/P), X(1/P) < 0, h₋ = −X(1/P)/(b+1) >= 1;
  3. кросс-база: для каждого p все базы дают одно и то же h₋(p);
  4. Лежандр: pow-Эйлер (n/p) == (−1)^{pos[n]} для всех n (все пары);
  5. ГЛАВНАЯ: X(n/P) == (n/p)·X(1/P) на всех n из (а)–(в).

Артефакты: ath/docs/verify_master.md (отчёт), stdout-сводка.
Запуск: python3 ath/research/verify_master.py [--limit 3000] [--seed 1]
"""
import argparse
import math
import os
import random
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.dirname(HERE) + "/docs"
MD_PATH = DOCS + "/verify_master.md"


# --------------------------------------------------------------------------
# теория чисел: решето / spf / ord (тот же метод, что в multibase_100k.py)
# --------------------------------------------------------------------------

def sieve(n):
    s = bytearray(b'\x01') * (n + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:n + 1:i] = b'\x00' * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if s[i]]


def spf_sieve(n):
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
    """ord_p(b): деление p−1 на простые q | p−1, пока b^(ord/q) ≡ 1 (mod p)."""
    o = p - 1
    for q in fac:
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o


def legendre(a, p):
    """(a/p) по критерию Эйлера: pow(a, (p−1)/2, p) ∈ {1, p−1} -> +1/−1."""
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


# --------------------------------------------------------------------------
# цифры периода n/P (длинное деление), X(n/P)
# --------------------------------------------------------------------------

def x1_and_pos(b, p):
    """X(1/P) = Σ_{i=0}^{T−1} d_i·(−1)^i и pos[r] = i (r ≡ b^i mod p), T = p−1.

    Один проход цикла степеней b: на итерации i остаток r = b^i mod p,
    цифра d_i = ⌊b·r/p⌋; pos[r] = i. Возвращает (X1, pos, T)."""
    T = p - 1
    pos = [0] * p
    X1 = 0
    r = 1
    add = True
    for i in range(T):
        pos[r] = i
        d, r = divmod(b * r, p)          # d = floor(b·r_i/p), r = r_{i+1}
        if add:
            X1 += d
        else:
            X1 -= d
        add = not add
    assert r == 1, "период не замкнулся (b=%d p=%d)" % (b, p)
    return X1, pos, T


def X_of_n(b, p, n):
    """X(n/P) длинным делением: r_0 = n, d_i = ⌊b·r_i/p⌋, T = p−1 цифр."""
    T = p - 1
    r = n
    X = 0
    add = True
    for _ in range(T):
        d, r = divmod(b * r, p)
        if add:
            X += d
        else:
            X -= d
        add = not add
    assert r == n, "период n/P не замкнулся (b=%d p=%d n=%d)" % (b, p, n)
    return X


# --------------------------------------------------------------------------
# выборка числителей n для пары (p >= p_full) — воспроизводимо (seed)
# --------------------------------------------------------------------------

def choose_ns(p, rng, head, rand):
    """n ∈ [1, p−1]: 1..min(p−1, head) + границы + rand случайных (без дублей)."""
    s = set(range(1, min(p, head + 1)))
    for c in (2, (p - 1) // 2, p - 2):
        if 1 <= c < p:
            s.add(c)
    pool = [n for n in range(1, p) if n not in s]
    if rand and pool:
        s.update(rng.sample(pool, min(rand, len(pool))))
    return s


# --------------------------------------------------------------------------
# основной прогон
# --------------------------------------------------------------------------

def run(limit, p_full, head, rand, full_bases, seed, full_cap=0, leg_cap=0):
    # full_cap: полный режим (б) для баз full_bases только при p < full_cap
    #           (0 = без ограничения; при full_cap <= p_full режим (б) выключен);
    # leg_cap:  полная (г)-сверка Лежандра (все n) только при p < leg_cap,
    #           при p >= leg_cap — на тех же выборочных n, что и (в)
    #           (0 = без ограничения).
    t0 = time.time()
    rng = random.Random(seed)

    primes = [p for p in sieve(limit - 1) if p % 4 == 3 and p >= 7]
    spf = spf_sieve(limit)
    fac_cache = {p: distinct_prime_factors(p - 1, spf) for p in primes}
    t1 = time.time()

    # статистика
    per_b = {}                       # b -> dict
    per_range = {}                   # ключ (lo, hi) -> dict
    ranges = [(0, 100), (100, 200), (200, 500), (500, 1000),
              (1000, 2000), (2000, 3000), (3000, 4000), (4000, limit)]
    ranges = [r for r in ranges if r[0] < limit]
    def rng_key(p):
        for lo, hi in ranges:
            if lo <= p < hi:
                return (lo, hi)
        return (ranges[-1][0], limit)

    viol = {k: [] for k in ("div", "x1", "bp", "leg", "main", "hcross")}
    counts = {k: 0 for k in viol}
    h_by_p = {}                      # p -> {b: h_}
    big_ex = None                    # первая пара с p >= 1000 (для примера)
    n_pair = 0
    n_full_pairs = 0                 # пар, где проверены ВСЕ n длинным делением
    n_checks_full = 0                # число n-проверок полного режима
    n_checks_samp = 0                # число n-проверок выборочного режима
    digits_full = 0                  # посчитано цифр: полный режим
    digits_samp = 0                  # посчитано цифр: выборочный режим
    leg_checks = 0                   # (n/p)-сверок через pos (все n всех пар)
    t2 = time.time()

    def add_v(key, rec):
        counts[key] += 1
        if len(viol[key]) < 20:
            viol[key].append(rec)

    for b in range(2, 31):
        st = {"pairs": 0, "pmin": 0, "pmax": 0, "hmin": None, "hmax": None,
              "checks": 0, "digits": 0}
        for p in primes:
            if math.gcd(p, b) != 1:
                continue
            T_ord = mult_order(b, p, fac_cache[p])
            if T_ord != p - 1:               # не full-reptend для базы b
                continue

            # --- пара (b, p): full-reptend, p ≡ 3 (mod 4), p >= 7 ---
            st["pairs"] += 1
            st["pmin"] = p if not st["pmin"] else min(st["pmin"], p)
            st["pmax"] = max(st["pmax"], p)
            n_pair += 1
            if p >= 1000 and big_ex is None:
                big_ex = (b, p)

            # 1) (b/p) == −1 (обязано быть: иначе ord | (p−1)/2)
            if legendre(b, p) != -1:
                add_v("bp", (b, p))

            # 2) X(1/P), pos[], делимость (b+1) | X(1/P), X1 < 0, h_ >= 1
            X1, pos, T = x1_and_pos(b, p)
            if X1 % (b + 1) != 0:
                add_v("div", (b, p, X1, b + 1))
            h_ = -X1 // (b + 1)
            if X1 >= 0 or h_ < 1:
                add_v("x1", (b, p, X1, h_))
            st["hmin"] = h_ if st["hmin"] is None else min(st["hmin"], h_)
            st["hmax"] = h_ if st["hmax"] is None else max(st["hmax"], h_)
            h_by_p.setdefault(p, {})[b] = h_

            # 4)-режим проверки n определяется заранее (нужен и для (г))
            full_mode = (p < p_full) or (b in full_bases
                                         and (full_cap <= 0 or p < full_cap))
            samp_ns = None
            if not full_mode:
                samp_ns = sorted(choose_ns(p, rng, head, rand))

            # 3) (n/p): pow-Эйлер vs (−1)^{pos[n]} (pos — из цикла b);
            #    все n при p < leg_cap (leg_cap = 0 — все p), иначе выборка
            leg_ns = range(1, p) if (leg_cap <= 0 or p < leg_cap) else samp_ns
            for n in leg_ns:
                leg = legendre(n, p)
                leg2 = 1 if pos[n] % 2 == 0 else -1
                if leg != leg2:
                    add_v("leg", (b, p, n, leg, leg2))
            leg_checks += len(leg_ns)

            # 4) ГЛАВНАЯ: X(n/P) == (n/p)·X1
            if full_mode:
                ns = range(1, p)
                n_full_pairs += 1
            else:
                ns = samp_ns
            for n in ns:
                Xn = X_of_n(b, p, n)
                exp = X1 if legendre(n, p) == 1 else -X1
                if Xn != exp:
                    add_v("main", (b, p, n, Xn, X1, exp))
                if full_mode:
                    n_checks_full += 1
                    digits_full += T
                else:
                    n_checks_samp += 1
                    digits_samp += T

            st["checks"] += p - 1 if full_mode else len(ns)
            st["digits"] += T * (p - 1 if full_mode else len(ns))
            kr = rng_key(p)
            d = per_range.setdefault(kr, {"pairs": 0, "checks": 0})
            d["pairs"] += 1
            d["checks"] += p - 1 if full_mode else len(ns)

            if n_pair % 200 == 0:
                print("... пар обработано: %d (b=%d p=%d), t=%.0fs"
                      % (n_pair, b, p, time.time() - t0), flush=True)
        per_b[b] = st
    t3 = time.time()

    # 5) кросс-база: h₋ зависит только от p
    for p, d in sorted(h_by_p.items()):
        vals = set(d.values())
        if len(vals) > 1:
            add_v("hcross", (p, d))
    t4 = time.time()

    stats = dict(limit=limit, p_full=p_full, head=head, rand=rand,
                 full_bases=sorted(full_bases), seed=seed,
                 full_cap=full_cap, leg_cap=leg_cap,
                 n_pair=n_pair, n_p=len(h_by_p),
                 n_full_pairs=n_full_pairs,
                 n_checks_full=n_checks_full, n_checks_samp=n_checks_samp,
                 n_checks=n_checks_full + n_checks_samp,
                 digits_full=digits_full, digits_samp=digits_samp,
                 digits=digits_full + digits_samp,
                 leg_checks=leg_checks,
                 counts=counts, viol=viol,
                 per_b=per_b, per_range=per_range,
                 h_by_p=h_by_p, big_ex=big_ex,
                 t_init=t1 - t0, t_main=t3 - t2, t_cross=t4 - t3,
                 t_all=time.time() - t0)
    return stats


# --------------------------------------------------------------------------
# отчёт в Markdown
# --------------------------------------------------------------------------

def md_report(st):
    L = []
    A = L.append
    c = st["counts"]
    v = st["viol"]
    A("# verify_master.md — Мастер-формула X(n/P) = −(n/p)·(b+1)·h₋(p)")
    A("")
    A("> Полная численная проверка формулы для **всех числителей n ∈ [1, p−1]** "
      "(k = 1, full-reptend, `p ≡ 3 (mod 4)`, `p >= 7`). Скрипт: "
      "`ath/research/verify_master.py`. Дата прогона: "
      + time.strftime("%Y-%m-%d %H:%M:%S") + ".")
    A("")
    A("## Проверяемая формула")
    A("")
    A("Для пары (b, p): база `b ∈ [2, 30]`, `gcd(b, p) = 1`, "
      "`ord_p(b) = p − 1` (полный рептенд, период любой дроби `n/p` имеет "
      "`T = p−1` цифр), `p ≡ 3 (mod 4)`, `p >= 7`, `p < %d`:" % st["limit"])
    A("")
    A("**`X(n/P) = (n/p)·X(1/P) = −(n/p)·(b+1)·h₋(p)`** для всех "
      "`n ∈ [1, p−1]`, где:")
    A("- `X(n/P) = Σ_{i=0}^{T−1} d_i·(−1)^i`, цифры длинным делением: "
      "`r_0 = n`, `d_i = ⌊b·r_i/p⌋`, `r_{i+1} = (b·r_i) mod p`;")
    A("- `(n/p)` — символ Лежандра: критерий Эйлера `pow(n,(p−1)/2,p)` "
      "(1 → +1, p−1 → −1); для full-reptend автоматически `(b/p) = −1`;")
    A("- `h₋(p) = −X(1/P)/(b+1)` — целое положительное (проверяется "
      "делимость `(b+1) | X(1/P)`); свойство только p: одинаково во всех "
      "базах.")
    A("")
    A("## Метод и объём")
    A("")
    A("Полный перебор всех n длинным делением стоит O(p²) на пару — "
      "использована стратегия:")
    A("- (а) `p < %d`: **все n ∈ [1, p−1]**, все базы (независимый полный "
      "контроль);" % st["p_full"])
    fb_hi = (min(st["full_cap"], st["limit"]) if st["full_cap"]
             else st["limit"])
    if st["full_cap"] and fb_hi <= st["p_full"]:
        A("- (б) полный режим для баз **b = %s** отключён опцией "
          "`--full-cap %d` (== p_full): эти базы идут в общую выборку (в);"
          % (", ".join(map(str, st["full_bases"])), st["full_cap"]))
    else:
        A("- (б) `p ∈ [%d, %d)`: базы **b = %s** — все n (сплошной контроль "
          "на этих базах%s);" % (st["p_full"], fb_hi,
          ", ".join(map(str, st["full_bases"])),
          "; при `--full-cap %d` полный режим (б) обрезан по p" % st["full_cap"]
          if st["full_cap"] and fb_hi < st["limit"] else ""))
    A("- (в) остальные пары: выборка `n = 1..min(p−1, %d)` + %d случайных "
      "(`seed = %d`) + границы `{2, (p−1)/2, p−2}`;" % (st["head"], st["rand"], st["seed"]))
    if st["leg_cap"] and st["leg_cap"] < st["limit"]:
        A("- (г) каждая пара: структурная сверка символа Лежандра "
          "`(n/p) = (−1)^j`, `j = pos[n]` (индекс в цикле степеней b, "
          "`b^i mod p`) против pow-критерия Эйлера — **для всех n при "
          "`p < %d`**, при `p >= %d` — на выборочных n из (в) "
          "(сверка знака (n/p) входит и в главную проверку (д) для "
          "каждого выбранного n);" % (st["leg_cap"], st["leg_cap"]))
    else:
        A("- (г) каждая пара: для **всех n** структурная сверка символа "
          "Лежандра `(n/p) = (−1)^j`, `j = pos[n]` (индекс в цикле "
          "степеней b, `b^i mod p`) против pow-критерия Эйлера.")
    A("")
    A("| Показатель | Значение |")
    A("|---|---:|")
    A("| пар (b, p), full-reptend p ≡ 3 (mod 4) | **%d** |" % st["n_pair"])
    A("| различных простых p | %d |" % st["n_p"])
    A("| пар с проверкой ВСЕХ n длинным делением | %d |" % st["n_full_pairs"])
    A("| проверок X(n/P) длинным делением: полный режим | %d |" % st["n_checks_full"])
    A("| проверок X(n/P) длинным делением: выборка | %d |" % st["n_checks_samp"])
    A("| проверок X(n/P) — всего | **%d** |" % st["n_checks"])
    A("| посчитано цифр периода (длинное деление), всего | %d |" % st["digits"])
    if st["leg_cap"] and st["leg_cap"] < st["limit"]:
        A("| сверок (n/p): pow-Эйлер vs (−1)^pos[n] (все n при p < %d, выборка при p >= %d) | %d |"
          % (st["leg_cap"], st["leg_cap"], st["leg_checks"]))
    else:
        A("| сверок (n/p): pow-Эйлер vs (−1)^pos[n] (все n всех пар) | %d |" % st["leg_checks"])
    A("")
    A("Распределение пар по диапазонам p:")
    A("")
    A("| p | пар | n-проверок X(n/P) |")
    A("|---|---:|---:|")
    for (lo, hi) in sorted(st["per_range"]):
        d = st["per_range"][(lo, hi)]
        hi_s = "∞" if hi >= st["limit"] else str(hi)
        A("| [%d, %s) | %d | %d |" % (lo, hi_s, d["pairs"], d["checks"]))
    A("| **Σ** | **%d** | **%d** |" % (st["n_pair"], st["n_checks"]))
    A("")
    A("По базам (pairs — full-reptend p ≡ 3 (mod 4); h-диапазон — "
      "встреченные h₋(p); checks — n-проверок X(n/P)):")
    A("")
    A("| b | пар | p min | p max | h₋ min | h₋ max | n-проверок | цифр |")
    A("|---|---:|---:|---:|---:|---:|---:|---:|")
    for b in range(2, 31):
        s = st["per_b"][b]
        if not s["pairs"]:
            A("| %d | 0 | — | — | — | — | 0 | 0 |" % b)
            continue
        A("| %d | %d | %d | %d | %d | %d | %d | %d |"
          % (b, s["pairs"], s["pmin"], s["pmax"], s["hmin"], s["hmax"],
             s["checks"], s["digits"]))
    A("")
    A("## Результаты")
    A("")
    A("| Проверка | Охват | Нарушений |")
    A("|---|---:|---:|")
    A("| full-классификация: ord_p(b) = p−1, p ≡ 3 (mod 4), p >= 7, gcd = 1 | %d пар | 0 (по построению) |" % st["n_pair"])
    A("| (b/p) = −1 (необходимо для full) | %d пар | %d |" % (st["n_pair"], c["bp"]))
    A("| делимость (b+1) \\| X(1/P) | %d пар | %d |" % (st["n_pair"], c["div"]))
    A("| X(1/P) < 0 и h₋ = −X(1/P)/(b+1) >= 1 | %d пар | %d |" % (st["n_pair"], c["x1"]))
    A("| кросс-база: одно h₋(p) во всех базах | %d простых p | %d |" % (st["n_p"], c["hcross"]))
    if st["leg_cap"] and st["leg_cap"] < st["limit"]:
        A("| (n/p): pow-Эйлер == (−1)^pos[n] (все n при p < %d, выборка при p >= %d) | %d сверок | %d |"
          % (st["leg_cap"], st["leg_cap"], st["leg_checks"], c["leg"]))
    else:
        A("| (n/p): pow-Эйлер == (−1)^pos[n], все n | %d сверок | %d |" % (st["leg_checks"], c["leg"]))
    A("| **X(n/P) == (n/p)·X(1/P)** (главная) | **%d проверок n** | **%d** |" % (st["n_checks"], c["main"]))
    A("")
    tot_viol = sum(c[k] for k in c)
    if st["full_cap"] and st["full_cap"] <= st["p_full"]:
        itog = ("все n ∈ [1, p−1] только для p < %d; "
                "выборка из (в) для p ∈ [%d, %d)") % (st["p_full"], st["p_full"], st["limit"])
    else:
        itog = ("все n ∈ [1, p−1] для p < %d и баз b = %s; "
                "выборка для остальных") % (st["p_full"], ", ".join(map(str, st["full_bases"])))
    if tot_viol == 0:
        A("**ИТОГ: 0 нарушений на %d проверок X(n/P) (%s) — мастер-формула "
          "подтверждена численно.**" % (st["n_checks"], itog))
    else:
        A("**НАРУШЕНИЯ: %d!**" % tot_viol)
    A("")
    for key in ("bp", "div", "x1", "hcross", "leg", "main"):
        if v[key]:
            A("Примеры нарушений `%s` (первые до 20 из %d):" % (key, c[key]))
            A("")
            A("```")
            for rec in v[key]:
                A("  %r" % (rec,))
            A("```")
            A("")
    A("## Примеры (n/p)-значений: X(n/P) для всех n")
    A("")
    for (b, p) in ((2, 11), (10, 7), (5, 23)):
        X1 = X_of_n(b, p, 1)
        h = -X1 // (b + 1)
        A("**(b, p) = (%d, %d)**: X(1/P) = %d, h₋ = %d (b+1 = %d). "
          "Все n ∈ [1, p−1]:" % (b, p, X1, h, b + 1))
        A("")
        A("| n | (n/p) | X(n/P) | (n/p)·X(1/P) |")
        A("|---:|---:|---:|---:|")
        rows = []
        for n in range(1, p):
            Xn = X_of_n(b, p, n)
            leg = legendre(n, p)
            rows.append("| %d | %+d | %d | %+d |" % (n, leg, Xn, leg * X1))
        A("\n".join(rows))
        A("")
    if st["big_ex"]:
        b, p = st["big_ex"]
        X1 = X_of_n(b, p, 1)
        h = -X1 // (b + 1)
        A("Пример крупного p (первая пара с p ≥ 1000 в прогоне): "
          "**(b, p) = (%d, %d)**, X(1/P) = %d, h₋ = %d:"
          % (b, p, X1, h))
        A("")
        A("| n | (n/p) | X(n/P) | (n/p)·X(1/P) |")
        A("|---:|---:|---:|---:|")
        for n in (1, 2, (p - 1) // 2, p - 2):
            Xn = X_of_n(b, p, n)
            leg = legendre(n, p)
            A("| %d | %+d | %d | %+d |" % (n, leg, Xn, leg * X1))
        A("")
    A("## Время и воспроизводимость")
    A("")
    cmd = ("python3 ath/research/verify_master.py --limit %d --p-full %d "
           "--head %d --rand %d --full-bases %s --seed %d"
           % (st["limit"], st["p_full"], st["head"], st["rand"],
              ",".join(map(str, st["full_bases"])), st["seed"]))
    if st["full_cap"]:
        cmd += " --full-cap %d" % st["full_cap"]
    if st["leg_cap"]:
        cmd += " --leg-cap %d" % st["leg_cap"]
    A("- Команда: `%s`" % cmd)
    A("- Время: решето/факторизация %.2f с, основной цикл %.1f с, "
      "кросс-проверки %.2f с, всего **%.1f с**."
      % (st["t_init"], st["t_main"], st["t_cross"], st["t_all"]))
    A("- Псевдослучайная выборка (в): фиксированный seed = %d — "
      "воспроизводимо." % st["seed"])
    A("- Источники метода: `ath/research/multibase_100k.py` (решето/ord), "
      "`ath/research/verify_dft3_massive.py` (длинное деление); теория — "
      "`ath/docs/theorems.md` (DFT-1: X = −(b+1)·h₋, доказано в Lean), "
      "`ath/docs/witness_tables.md` (проверка при n = 1).")
    A("- Файлы: `ath/research/verify_master.py`, `ath/docs/verify_master.md`.")
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser(description="verify_master: X(n/P) = −(n/p)(b+1)h₋")
    ap.add_argument("--limit", type=int, default=3000, help="p < limit (3000/5000)")
    ap.add_argument("--p-full", type=int, default=500, help="p < p_full: все n")
    ap.add_argument("--head", type=int, default=60, help="выборка: n = 1..head")
    ap.add_argument("--rand", type=int, default=40, help="выборка: случайных n")
    ap.add_argument("--full-bases", default="2,10", help="базы с полным перебором n")
    ap.add_argument("--seed", type=int, default=1, help="seed для выборки")
    ap.add_argument("--full-cap", type=int, default=0,
                    help="полный режим (б): базы full-bases только при p < full-cap (0 = все p)")
    ap.add_argument("--leg-cap", type=int, default=0,
                    help="(г): полная сверка Лежандра (все n) только при p < leg-cap (0 = все p)")
    ap.add_argument("--no-md", action="store_true", help="не писать md-отчёт")
    ap.add_argument("--md-path", default=MD_PATH, help="путь к md-отчёту")
    args = ap.parse_args()
    full_bases = tuple(sorted(int(x) for x in args.full_bases.split(",")))

    print("verify_master: limit=%d p_full=%d head=%d rand=%d full_bases=%s seed=%d"
          % (args.limit, args.p_full, args.head, args.rand, full_bases, args.seed),
          flush=True)
    if args.full_cap or args.leg_cap:
        print("ограничения: full_cap=%d leg_cap=%d" % (args.full_cap, args.leg_cap),
              flush=True)
    st = run(args.limit, args.p_full, args.head, args.rand, full_bases,
             args.seed, args.full_cap, args.leg_cap)

    c = st["counts"]
    print("пар=%d (p=%d), полных пар=%d, X-проверок=%d (full=%d + samp=%d), "
          "цифр=%d, leg-сверок=%d"
          % (st["n_pair"], st["n_p"], st["n_full_pairs"], st["n_checks"],
             st["n_checks_full"], st["n_checks_samp"], st["digits"],
             st["leg_checks"]))
    print("нарушения: div=%d x1=%d bp=%d hcross=%d leg=%d main=%d | всего=%d"
          % (c["div"], c["x1"], c["bp"], c["hcross"], c["leg"], c["main"],
             sum(c.values())))
    for key in ("bp", "div", "x1", "hcross", "leg", "main"):
        if st["viol"][key]:
            print("  %s:" % key)
            for rec in st["viol"][key][:20]:
                print("    %r" % (rec,))
    print("время: init=%.2fs main=%.1fs cross=%.2fs всего=%.1fs"
          % (st["t_init"], st["t_main"], st["t_cross"], st["t_all"]))

    if not args.no_md:
        md = md_report(st)
        with open(args.md_path, "w") as f:
            f.write(md)
        print("отчёт -> %s" % args.md_path)

    if sum(c.values()):
        sys.exit(1)


if __name__ == "__main__":
    main()
