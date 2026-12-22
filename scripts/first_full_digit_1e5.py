#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
first_full_digit_1e5.py — F1-РАСШИРЕНИЕ: «для каждого full-reptend простого P
есть полная база b_f (ord_P(b_f) = P−1), в периоде 1/P которой встречается
цифра P» — проверка расширена с P < 30000 до P < 10^5.

Определения и критерии (theorems.md §IXc, строки ~318-328; ath/lean/first_full_digit.lean):
  * full-reptend P (база 10): ord_P(10) = P−1  ⟺  10^((P−1)/q) ≢ 1 (mod P)
    для каждого простого q | P−1;
  * ПОЛНАЯ база b: ord_P(b) = P−1 (период 1/P в базе b имеет длину P−1);
    b полная ⟺ b mod P = s — примитивный корень mod P
    (s^((P−1)/q) ≢ 1 (mod P) для всех простых q | P−1);
  * ЦИФРА P в периоде 1/P (для полной базы b): ∃r ∈ {1..P−1}:
    P² ≤ b·r < P(P+1)  (цифра при остатке r есть d = ⌊b·r/P⌋; остатки периода
    пробегают все ненулевые классы). Для b = P+s это ⟺
    ∃k ∈ [1, s−1]: (k−1)P < s(s−k) ≤ kP  (цифра P ровно ОДИН раз, при
    остатке r = P−s+k; Lean: first_full_digit_k).

Минимальность: полная база b ≥ P+1 имеет вид b = mP + s, где s ∈ [2, P−1] —
примитивный корень mod P. Минимум достигается в слое m = 1: b = P + s с
наименьшим примитивным корнем s, удовлетворяющим условию цифры (любая база
слоя m ≥ 2 не меньше 2P+1 > P+s при s ≤ P−1). Слой m ≥ 2 сканируется только
как запасной путь, если слой m = 1 не дал результата (по гипотезе не бывает).

Лимиты (ТЗ): (30000, 50000) — полный перебор s ∈ [2, P−1];
[50000, 10^5) — перебор s ≤ 5000 и бюджет 5 c на P; не найденное в лимите
помечается «не проверено в лимите» (НЕ контрпример!).

Выход — markdown-совместимый отчёт в stdout; агрегаты переписаны в
first_full_digit_1e5.md.
"""
import statistics
import time

LO = 30000          # диапазон: (30000, 100000)
HI = 100000
CAP_SPLIT = 50000   # P < 50000: полный перебор; P >= 50000: лимит смещения
CAP_OFFSET = 5000   # для P >= 50000: перебор s = 2..5000
TIME_LIMIT = 5.0    # секунд на P


def sieve(n):
    bs = bytearray(b"\x01") * (n + 1)
    bs[0:2] = b"\x00\x00"
    r = int(n ** 0.5)
    for i in range(2, r + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(2, n + 1) if bs[i]]


PRIMES = sieve(HI)


def distinct_prime_factors(m):
    """различные простые делители m"""
    res = []
    x = m
    for q in PRIMES:
        if q * q > x:
            break
        if x % q == 0:
            res.append(q)
            while x % q == 0:
                x //= q
    if x > 1:
        res.append(x)
    return res


def is_full_reptend(p, pf):
    """ord_p(10) = p−1 (p простое, p ∤ 10)"""
    if 10 % p == 0:      # p = 2 или 5: ord не определён
        return False
    return all(pow(10, (p - 1) // q, p) != 1 for q in pf)


def is_primitive_root(p, s, pf):
    """s — примитивный корень mod p (2 ≤ s ≤ p−1)"""
    return all(pow(s, (p - 1) // q, p) != 1 for q in pf)


def digit_k(P, s):
    """единственный k ∈ [1, s−1] с (k−1)P < s(s−k) ≤ kP, или None.
    Цифра P в базе b = P+s ⟺ такой k существует (theorems.md §IXc)."""
    if s < 2:
        return None
    den = s + P
    k1 = (s * s + den - 1) // den          # ceil(s^2/(s+P))
    if k1 < 1:
        k1 = 1
    if k1 > s - 1:
        return None
    mid = s * (s - k1)
    if (k1 - 1) * P < mid <= k1 * P:
        return k1
    return None


def window_has_digit_p(P, b):
    """∃r ∈ [1, P−1]: P² ≤ b·r < P(P+1) (для ПОЛНОЙ базы b ⟺ цифра P есть
    в периоде 1/P; интервал длины P/b < 1 — не более одного r)"""
    rr = (P * P + b - 1) // b              # ceil(P^2/b)
    return rr <= P - 1 and b * rr < P * (P + 1)


def find_min_full_base(p, pf, full_scan, deadline):
    """минимальная полная база b_f ≥ p+1 с цифрой p в периоде 1/p.
    full_scan=False → лимит смещения s ≤ CAP_OFFSET (для p ≥ 50000).
    Возвращает (status, info); status ∈ {ok, limit, not_found}."""
    smax = p - 1 if full_scan else min(CAP_OFFSET, p - 1)
    g = None
    for s in range(2, smax + 1):
        if time.monotonic() > deadline:
            return ("limit", {"g": g, "reason": "тайм-лимит"})
        if not is_primitive_root(p, s, pf):
            continue
        if g is None:
            g = s
        k = digit_k(p, s)
        if k is not None:
            return ("ok", {"s": s, "g": g, "k": k, "b": p + s})
    # запасной путь: слои m = 2..9 (по гипотезе недостижим — для полноты)
    for m in range(2, 10):
        for s in range(2, p):
            if time.monotonic() > deadline:
                return ("limit", {"g": g, "reason": "тайм-лимит"})
            if not is_primitive_root(p, s, pf):
                continue
            b = m * p + s
            if window_has_digit_p(p, b):
                return ("ok_mge2", {"s": s, "g": g, "k": None, "b": b, "m": m})
    return ("not_found", {"g": g, "reason": "исчерпан слой 1 и слои 2..9"})


# ---------------------------------------------------------------- self-tests
def brute_digit_count(p, b, max_steps):
    """прямой перебор цифр периода 1/p в базе b (r_{j+1} = b·r_j mod p):
    сколько раз встречается цифра p"""
    if b % p == 0:
        return 0
    cnt = 0
    r = 1
    for _ in range(max_steps):
        d = (b * r) // p
        if d == p:
            cnt += 1
        r = (r * b) % p
        if r == 1:
            break
    return cnt


def self_tests():
    errs = []
    # 1) FR-список простых < 100 против известного
    known = {7, 17, 19, 23, 29, 47, 59, 61, 97}
    got = {p for p in PRIMES if p < 100
           and is_full_reptend(p, distinct_prime_factors(p - 1))}
    if got != known:
        errs.append(f"FR<100: got {sorted(got)} != known {sorted(known)}")
    # 2) Lean-свидетели: digit_k непуст и brute даёт ровно одну цифру P
    for p, s in [(7, 3), (11, 2), (17, 3), (191, 19), (199, 3), (409, 22),
                 (3001, 14)]:
        k = digit_k(p, s)
        c = brute_digit_count(p, p + s, p + 5)
        if not (k is not None and c == 1):
            errs.append(f"lean-witness p={p},s={s}: k={k}, brute_cnt={c}")
    # 3) P=409: первая база 430 (s=g=21) — цифры 409 НЕТ; база 431 (s=22) — есть
    if digit_k(409, 21) is not None or brute_digit_count(409, 430, 420) != 0:
        errs.append("P=409: ожидалось отсутствие цифры 409 в базе 430 (s=21)")
    if brute_digit_count(409, 431, 420) != 1:
        errs.append("P=409: ожидалась цифра 409 в базе 431 (s=22)")
    # 4) первые FR-простые из (30000, 31000): brute по базе p+g == criterion
    n4 = 0
    for p in PRIMES:
        if p <= 30000 or p >= 31000:
            continue
        pf = distinct_prime_factors(p - 1)
        if not is_full_reptend(p, pf):
            continue
        for s in range(2, p):
            if is_primitive_root(p, s, pf):
                break
        k = digit_k(p, s)
        c = brute_digit_count(p, p + s, p + 5)
        if not (k == 1 and c == 1):
            errs.append(f"sample p={p}: g={s}, k={k}, brute_cnt={c}")
        n4 += 1
        if n4 >= 8:
            break
    return errs


# ------------------------------------------------------------------- main
def main():
    errs = self_tests()
    t0 = time.monotonic()
    rows = []
    for p in PRIMES:
        if p <= LO or p >= HI:
            continue
        pf = distinct_prime_factors(p - 1)
        fr = is_full_reptend(p, pf)
        deadline = time.monotonic() + TIME_LIMIT
        status, info = find_min_full_base(p, pf, p < CAP_SPLIT, deadline)
        info.update(p=p, fr=fr, status=status)
        rows.append(info)

    fr_rows = [r for r in rows if r["fr"]]
    fr_lo = [r for r in fr_rows if r["p"] < CAP_SPLIT]      # (30000, 50000)
    fr_hi = [r for r in fr_rows if r["p"] >= CAP_SPLIT]     # [50000, 100000)
    notfr = [r for r in rows if not r["fr"]]

    def ok_rows(rs):
        return [r for r in rs if r["status"] == "ok"]

    def fail_rows(rs):
        return [r for r in rs if r["status"] != "ok"]

    W = []
    W.append("### first_full_digit_1e5.py — сводка")
    W.append("")
    W.append(f"- Диапазон простых: ({LO}, {HI}); всего простых: {len(rows)}")
    W.append(f"- Full-reptend (ord_P(10) = P−1): {len(fr_rows)}"
             f"  (в т.ч. ({LO},{CAP_SPLIT}): {len(fr_lo)},"
             f" [{CAP_SPLIT},{HI}): {len(fr_hi)})")
    W.append(f"- Не full-reptend: {len(notfr)}")
    W.append("")

    for tag, rs in [("(30000, 50000) — ПОЛНЫЙ перебор s ∈ [2, P−1]",
                     fr_lo),
                    ("[50000, 100000) — лимит: s ≤ 5000, 5 c/P", fr_hi)]:
        ok = ok_rows(rs)
        fl = fail_rows(rs)
        W.append(f"**FR {tag}:** найдено {len(ok)}/{len(rs)},"
                 f" не-найдено-в-лимите {len(fl)}")
        if fl:
            for r in fl:
                W.append(f"  - LIMIT P={r['p']}: {r.get('reason')}, g={r.get('g')}")
        else:
            W.append("  - (нет)")

    # статистика b_f по (30000, 50000) (задача: min/max/медиана, первые цифры)
    ok_lo = ok_rows(fr_lo)
    if ok_lo:
        bs = sorted(r["b"] for r in ok_lo)
        ss = [r["s"] for r in ok_lo]
        W.append("")
        W.append("**Статистика b_f, FR в (30000, 50000), N ="
                 f" {len(ok_lo)}:**")
        rmin = min(ok_lo, key=lambda r: r["b"])
        rmax = max(ok_lo, key=lambda r: r["b"])
        med = statistics.median(bs)
        W.append(f"- min b_f = {rmin['b']} (P={rmin['p']}, s={rmin['s']})")
        W.append(f"- max b_f = {rmax['b']} (P={rmax['p']}, s={rmax['s']})")
        W.append(f"- медиана b_f = {med}")
        W.append(f"- min s = {min(ss)}, max s = {max(ss)},"
                 f" медиана s = {statistics.median(ss)}")
        ld = {}
        for r in ok_lo:
            d = str(r["b"])[0]
            ld[d] = ld.get(d, 0) + 1
        W.append("- распределение ПЕРВЫХ (десятичных) цифр b_f: "
                 + ", ".join(f"{d}: {ld[d]}" for d in sorted(ld)))
        # k-гистограмма и исключения s != g
        kh = {}
        for r in ok_lo + ok_rows(fr_hi):
            kh[r["k"]] = kh.get(r["k"], 0) + 1
        W.append("- распределение k (цифра P при остатке r = P−s+k): "
                 + ", ".join(f"k={k}: {kh[k]}" for k in sorted(kh)))
    W.append("")

    # исключения: s != g или k != 1 или статус != ok
    exc = [r for r in fr_rows
           if r["status"] != "ok" or r.get("s") != r.get("g") or r.get("k") != 1]
    W.append(f"**Исключения по всем FR ({LO}, {HI}) — s_f != g, или k != 1,"
             f" или не найдено: {len(exc)}**")
    if exc:
        for r in sorted(exc, key=lambda r: r["p"]):
            W.append(f"  - P={r['p']}: status={r['status']}, g={r.get('g')},"
                     f" s_f={r.get('s')}, k={r.get('k')}, b_f={r.get('b')}")
    else:
        W.append("  - (нет)")

    # max g среди FR (интересно: насколько мал наименьший примитивный корень)
    gs = sorted(fr_rows, key=lambda r: r.get("g") or 0, reverse=True)[:10]
    W.append("")
    W.append("**Топ-10 FR по g (наименьший примитивный корень):**")
    for r in gs:
        W.append(f"  - P={r['p']}: g={r['g']}, s_f={r.get('s')},"
                 f" k={r.get('k')}, b_f={r.get('b')}")

    # контроль: ВСЕ простые (не только FR) — расширение проверки §IXc
    ok_all = ok_rows(fr_rows)          # FR
    ok_notfr = ok_rows(notfr)
    fl_notfr = fail_rows(notfr)
    W.append("")
    W.append(f"**Контроль (расширение утверждения §IXc «для каждого простого"
             f" P», P<30000 → P<10^5):** найдено для ВСЕХ простых"
             f" {len(ok_rows(rows))}/{len(rows)}; не-найдено-в-лимите"
             f" {len(fail_rows(rows))}"
             f" (из них FR: {len(fail_rows(fr_rows))},"
             f" не-FR: {len(fl_notfr)})")
    if fail_rows(rows):
        for r in fail_rows(rows):
            W.append(f"  - LIMIT P={r['p']} fr={r['fr']}: {r.get('reason')}")
    W.append("")

    W.append(f"- self-tests: {'OK' if not errs else 'ОШИБКИ'}")
    for e in errs:
        W.append(f"  - {e}")
    W.append(f"- время счёта: {time.monotonic() - t0:.2f} c")
    print("\n".join(W))

    # JSON-строка для md (компактные агрегаты) — печать ключевых таблиц
    print("\n### детали (P, g, s_f, k, b_f) для исключений — см. выше")
    return rows


if __name__ == "__main__":
    main()
