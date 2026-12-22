#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ath/research/kaprekar_scan.py — численные данные к теореме Капрекара
(theorems.md, §II, Теорема 5) для баз b = 2..30, простых P < 10^5.

Теорема 5 (цитата из ath/docs/theorems.md, §II):
  C — число Капрекара (половинный сплит C^2 = A|B, A + B = C)  <=>
  P | C - 1  <=>  b^(P-1) = 1 + P (mod P^2)  <=>
  частное Ферма q_P(b) = (b^(P-1) - 1)/P = 1 (mod P)   («слабое Вифериха»).

Скан (основной диапазон: простые P, 5 <= P < 100000, gcd(b, P) = 1):
    r = pow(b, P - 1, P*P):
      r == 1      -> «сильное Вифериха»:  q_P(b) = 0 (mod P);
      r == 1 + P  -> «слабое Вифериха»:   q_P(b) = 1 (mod P)  (Kaprekar-условие).

Для найденных пар помечается full-reptend: ord_P(b) = P - 1 (spf-факторизация
P - 1; решето/spf переиспользованы из ath/research/multibase_100k.py). Если P —
full-reptend и пара «слабая», то C1 = (b^(P-1) - 1)/P есть ЦИКЛИЧЕСКОЕ число
Капрекара (пример: b = 10, P = 7 -> C1 = 142857). Полная цифровая проверка
Kaprekar-сплита C1^2 = A·b^T + B (T = P - 1), A + B = C1, выполняется для
P < 300 (b^T умеренно; для больших P — теоретически, по Теореме 5, с проверкой
условия P | C1 - 1 <-> слабое Вифериха).

Контрольные сверки:
  * классика: b=2 -> P = 1093, 3511 (сильные); b=10 -> P = 3, 487 (сильные,
    P=3 вне основного диапазона); b=3 -> P = 11; b=5 -> P = 20771, 40487;
  * Kaprekar 142857: b=10, P=7 (слабое; 10^6 mod 49 = 8 = 1+7);
  * эквивалентность pow-классификации и прямого частного Ферма q для P < 5000;
  * Kaprekar-сплит: ВСЕ слабые пары P < 300 дают A + B = C1; «сильные» и
    случайные неклассифицированные пары — не дают (отрицательный контроль);
  * ord-флаги сверяются с ath/research/multibase_100k.csv (G1) и переборным
    ord для малых P.

Артефакты: ath/docs/kaprekar_data.md (отчёт).
"""
import math
import os
import random
import sys
import time

LIMIT = 100000          # простые p < LIMIT (последнее 99991)
MIN_P = 5               # основной диапазон; P = 3 — отдельная сверка
BASES = list(range(2, 31))

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.join(os.path.dirname(HERE), "docs")
MD_PATH = os.path.join(DOCS, "kaprekar_data.md")
CSV_PATH = os.path.join(HERE, "multibase_100k.csv")

sys.path.insert(0, HERE)
from multibase_100k import (sieve, spf_sieve, distinct_prime_factors,  # noqa: E402
                            mult_order, brute_order)


def classify(b, p):
    """Класс пары (b, p) по b^(p-1) mod p^2: 'weak' | 'strong' | None."""
    r = pow(b, p - 1, p * p)
    if r == 1:
        return "strong"
    if r == 1 + p:
        return "weak"
    return None


def fmt_seq(ps, b, frmap, n=20):
    """Список простых с full-reptend-отметкой '*', первые n элементов."""
    if not ps:
        return "—"
    head = ps[:n]
    s = ", ".join(f"{p}{'*' if frmap[(b, p)] else ''}" for p in head)
    if len(ps) > n:
        s += f", … (ещё {len(ps) - n})"
    return s


def md_table(headers, rows):
    """Простая markdown-таблица."""
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join(["---"] * len(headers)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return out


def main():
    t0 = time.perf_counter()

    # ---------- решето, spf (переиспользование G1) ----------
    primes = sieve(LIMIT - 1)
    assert len(primes) == 9592, f"primes={len(primes)} != 9592"
    spf = spf_sieve(LIMIT)
    fac_cache = {}

    def factors(p):
        f = fac_cache.get(p)
        if f is None:
            f = distinct_prime_factors(p - 1, spf)
            fac_cache[p] = f
        return f

    # ---------- основной скан ----------
    found = {b: {"weak": [], "strong": []} for b in BASES}
    scanned = 0
    for b in BASES:
        for p in primes:
            if p < MIN_P or math.gcd(b, p) != 1:
                continue
            scanned += 1
            c = classify(b, p)
            if c is not None:
                found[b][c].append(p)
    t1 = time.perf_counter()

    # ---------- full-reptend для найденных пар ----------
    fr, ordv = {}, {}
    for b in BASES:
        for p in found[b]["weak"] + found[b]["strong"]:
            o = mult_order(b, p, factors(p))
            ordv[(b, p)] = o
            fr[(b, p)] = (o == p - 1)
    t2 = time.perf_counter()

    # ---------- P = 3 (вне основного диапазона; независимая модульная формула) ----------
    small3 = []
    for b in BASES:
        if math.gcd(b, 3) != 1:
            continue
        c = classify(b, 3)
        if c:
            small3.append((b, c))
    exp_strong3 = sorted(b for b in BASES if math.gcd(b, 3) == 1 and b % 9 in (1, 8))
    exp_weak3 = sorted(b for b in BASES if math.gcd(b, 3) == 1 and b % 9 in (2, 7))
    assert sorted(b for b, c in small3 if c == "strong") == exp_strong3, small3
    assert sorted(b for b, c in small3 if c == "weak") == exp_weak3, small3

    # ---------- контрольные известные значения ----------
    KNOWN = [
        (2, 1093, "strong", "классика Вифериха b=2"),
        (2, 3511, "strong", "классика Вифериха b=2"),
        (3, 11, "strong", "Вифериха b=3 (наим.)"),
        (5, 20771, "strong", "Вифериха b=5 (наим.)"),
        (5, 40487, "strong", "Вифериха b=5"),
        (10, 3, "strong", "Вифериха b=10, P=3 (P<5)"),
        (10, 487, "strong", "Вифериха b=10: 10^486 = 1 (mod 487^2)"),
        (10, 7, "weak", "Kaprekar: C1 = 142857"),
        (2, 3, "weak", "b=2, P=3 (P<5); q_3(2) = 1"),
        (2, 29, "weak", "q_29(2) = 1; 2^28 mod 29^2 = 30"),
        (3, 5, "weak", "C1 = 16, full-reptend"),
        (4, 5, "weak", "C1 = 51, не full-reptend"),
    ]
    known_bad = []
    for b, p, exp, note in KNOWN:
        got = classify(b, p)
        if got != exp:
            known_bad.append((b, p, exp, got))
    assert not known_bad, f"KNOWN mismatch: {known_bad}"
    # принадлежность найденному сканом
    assert 1093 in found[2]["strong"] and 3511 in found[2]["strong"]
    assert 11 in found[3]["strong"] and 29 in found[2]["weak"]
    assert 487 in found[10]["strong"] and 7 in found[10]["weak"]
    assert 20771 in found[5]["strong"] and 40487 in found[5]["strong"]

    # ---------- эквивалентность: pow-классификация vs прямое q (P < 5000) ----------
    qmism = 0
    qcheck = 0
    for b in BASES:
        for p in primes:
            if p < MIN_P or p >= 5000 or math.gcd(b, p) != 1:
                continue
            qcheck += 1
            qmod = (pow(b, p - 1) - 1) // p % p
            got = classify(b, p)
            if qmod == 1:
                exp = "weak"
            elif qmod == 0:
                exp = "strong"
            else:
                exp = None
            if got != exp:
                qmism += 1
    assert qmism == 0, f"q-direct mismatch: {qmism}/{qcheck}"

    # ---------- Kaprekar-сплит: ВСЕ слабые пары P < 300 ----------
    kap_rows, kap_bad = [], []
    for b in BASES:
        for p in found[b]["weak"]:
            if p >= 300:
                continue
            T = p - 1
            C1 = (pow(b, T) - 1) // p
            sq = C1 * C1
            bT = pow(b, T)
            B = sq % bT
            A = sq // bT
            ok = (A + B == C1)
            kap_rows.append((b, p, fr[(b, p)], ok, A, B, C1))
            if not ok:
                kap_bad.append((b, p, A, B, C1))
    assert not kap_bad, f"Kaprekar FAIL: {kap_bad}"

    # ---------- отрицательный контроль 1: сильные пары P < 300 ----------
    strong_neg_bad = []
    for b in BASES:
        for p in found[b]["strong"]:
            if p >= 300:
                continue
            T = p - 1
            C1 = (pow(b, T) - 1) // p
            sq = C1 * C1
            bT = pow(b, T)
            B = sq % bT
            A = sq // bT
            if A + B == C1:
                strong_neg_bad.append((b, p, A, B, C1))
    assert not strong_neg_bad, f"strong kaprekar?! {strong_neg_bad}"

    # ---------- отрицательный контроль 2: случайные неклассифицированные ----------
    rng = random.Random(12345)
    cand = []
    for b in BASES:
        for p in primes:
            if MIN_P <= p < 2000 and math.gcd(b, p) == 1 and classify(b, p) is None:
                cand.append((b, p))
    sample = rng.sample(cand, min(300, len(cand)))
    neg_bad = []
    for b, p in sample:
        T = p - 1
        C1 = (pow(b, T) - 1) // p
        sq = C1 * C1
        bT = pow(b, T)
        B = sq % bT
        A = sq // bT
        if A + B == C1:
            neg_bad.append((b, p, A, B, C1))
    assert not neg_bad, f"random kaprekar?! {neg_bad}"

    # ---------- C1 для слабых full-reptend пар, P < 2000 ----------
    c1_rows = []   # (b, p, c1_str, digits, check_str)
    for b in BASES:
        for p in found[b]["weak"]:
            if not fr[(b, p)] or p >= 2000:
                continue
            C1 = (pow(b, p - 1) - 1) // p
            nd = len(str(C1))
            if p < 300:
                chk = "A+B=C1 ✓ (полная проверка)"
            else:
                chk = "P|C1-1 ✓ (теорема T.5; цифровая проверка только P<300)"
                assert (C1 - 1) % p == 0
            if nd <= 100:
                c1_rows.append((b, p, str(C1), nd, chk))
            else:
                c1_rows.append((b, p, f"[{nd} цифр]", nd, chk))

    # ---------- ord: сверка с CSV G1 и перебором ----------
    csv_bad = 0
    csv_hit = 0
    try:
        with open(CSV_PATH) as f:
            next(f)  # заголовок
            csvk = {}
            for line in f:
                bb, pp, k, o = line.strip().split(",")
                csvk[(int(bb), int(pp))] = (int(k), int(o))
        for (b, p), o in ordv.items():
            row = csvk.get((b, p))
            if row is None:
                continue
            kk, oo = row
            csv_hit += 1
            if oo != o or (kk == 1) != fr[(b, p)]:
                csv_bad += 1
    except OSError:
        csv_hit = -1  # CSV нет — пропускаем сверку

    # переборный ord (малые P, выборка)
    brute_cand = [(b, p) for (b, p) in ordv if p <= 3000]
    brute_samp = rng.sample(brute_cand, min(40, len(brute_cand)))
    brute_bad = 0
    for b, p in brute_samp:
        if brute_order(b, p) != ordv[(b, p)]:
            brute_bad += 1
    assert brute_bad == 0

    t3 = time.perf_counter()

    # ================= отчёт =================
    weak_full_total = sum(fr[(b, p)] for b in BASES for p in found[b]["weak"])
    strong_full_total = sum(fr[(b, p)] for b in BASES for p in found[b]["strong"])
    total_weak = sum(len(found[b]["weak"]) for b in BASES)
    total_strong = sum(len(found[b]["strong"]) for b in BASES)

    L = []
    A_ = L.append
    A_("# Kaprekar-скан: слабое/сильное Вифериха (q_P(b) ≡ 1 / 0) для b = 2..30, P < 10^5\n")
    A_("> Скрипт: `ath/research/kaprekar_scan.py` (решето/spf переиспользованы из "
       "`ath/research/multibase_100k.py`). "
       f"Дата прогона: {time.strftime('%Y-%m-%d %H:%M:%S')}.\n")
    A_("## 1. Теоретическая справка (theorems.md §II, Теорема 5)\n")
    A_("Для простого P, gcd(b, P) = 1:\n")
    A_("- **C — число Капрекара** (половинный сплит C² = A|B, A + B = C, "
       "C = (b^(P−1) − 1)/P)  ⟺  **P | C − 1**  ⟺  **b^(P−1) ≡ 1 + P (mod P²)**  ⟺  "
       "**частное Ферма q_P(b) = (b^(P−1) − 1)/P ≡ 1 (mod P)** — «слабое Вифериха».\n")
    A_("- Классическое «сильное Вифериха»: q_P(b) ≡ 0 (mod P), т.е. b^(P−1) ≡ 1 (mod P²).\n")
    A_("- Если P — full-reptend в базе b (ord_P(b) = P − 1), то C1 = (b^(P−1) − 1)/P — "
       "циклическое число периода 1/P; слабое Вифериха делает его **циклическим числом "
       "Капрекара** (b=10, P=7 → C1 = 142857).\n")
    A_("- Kaprekar-свойство сплита C1² = A·b^T + B (0 ≤ B < b^T, T = P − 1) эквивалентно "
       "слабому Вифериха и для НЕ-full-reptend P (сплит по P − 1 разряду базы b), но тогда "
       "C1 — не период 1/P, а «репьюнит-дробь» (b^(P−1) − 1)/P.\n")
    A_("\n## 2. Метод и параметры\n")
    A_(f"- Диапазон: базы b = 2..30, простые P, {MIN_P} ≤ P < {LIMIT} (последнее {primes[-1]}), "
       "gcd(b, P) = 1; π(10^5) = 9592.\n")
    A_(f"- Проверено пар: **{scanned}**; решето+спф {t1 - t0:.2f} с, ord-флаги {t2 - t1:.2f} с, "
       f"проверки+отчёт {t3 - t2:.2f} с, всего {t3 - t0:.2f} с.\n")
    A_("- Классификация: r = pow(b, P−1, P·P); r = 1 → сильное (q ≡ 0); r = 1 + P → слабое "
       "(q ≡ 1). Запись P* ниже — full-reptend (ord_P(b) = P − 1).\n")
    A_("- Сверки: (i) известные значения (1093, 3511 для b=2; 3, 487 для b=10; 11 для b=3; "
       "20771, 40487 для b=5); (ii) прямое частное Ферма q для P < 5000 — эквивалентность "
       "классификации; (iii) Kaprekar-сплит для всех слабых пар P < 300 — все A + B = C1; "
       "(iv) отрицательные контроли (сильные P < 300 и случайные пары — A + B ≠ C1); "
       "(v) ord-флаги vs multibase_100k.csv и переборный ord.\n")
    A_("\n## 3. Сводка\n")
    rows = []
    for b in BASES:
        wl, sl = found[b]["weak"], found[b]["strong"]
        wfr = sum(1 for p in wl if fr[(b, p)])
        sfr = sum(1 for p in sl if fr[(b, p)])
        rows.append([b, len(wl), wfr, len(sl), sfr])
    rows.append(["Σ (29 баз)", total_weak, weak_full_total, total_strong, strong_full_total])
    L += md_table(["b", "слабых q≡1 (Kaprekar)", "из них full-reptend",
                   "сильных q≡0", "из них full-reptend"], rows)
    A_(f"\nИтог: **{total_weak}** слабых пар (Kaprekar-условие), из них **{weak_full_total}** "
       f"full-reptend (циклические числа Капрекара); **{total_strong}** сильных пар Вифериха, "
       f"из них **{strong_full_total}** full-reptend.\n")

    A_("\n## 4. Слабое Вифериха (Kaprekar-условие, q_P(b) ≡ 1 mod P) — полные списки P\n")
    A_("`*` = full-reptend (ord = P − 1); при этом C1 = (b^(P−1) − 1)/P — циклическое Kaprekar-число.")
    L += md_table(["b", "P (полный список; * = full-reptend)"],
                  [[b, fmt_seq(found[b]["weak"], b, fr, 20)] for b in BASES])

    A_("\n## 5. Сильное Вифериха (q_P(b) ≡ 0 mod P) — полные списки P\n")
    L += md_table(["b", "P (полный список; * = full-reptend)"],
                  [[b, fmt_seq(found[b]["strong"], b, fr, 20)] for b in BASES])

    A_("\n## 6. P = 3 (вне основного диапазона P ≥ 5; сверка)\n")
    A_("Формула: b² mod 9 = 1 (сильное, b ≡ ±1 mod 9) либо 4 = 1 + 3 (слабое, b ≡ ±2 mod 9).")
    L += md_table(["тип", "b (2..30, gcd(b,3)=1)"],
                  [["weak", ", ".join(str(x) for x in exp_weak3)],
                   ["strong", ", ".join(str(x) for x in exp_strong3)]])
    A_("Сюда попадают литературные (b=10, P=3) — сильное: 10² = 100 ≡ 1 (mod 9), и "
       "(b=2, P=3) — слабое: 2² = 4 = 1 + 3 (mod 9).\n")

    A_("\n## 7. Циклические числа Капрекара C1 (слабое & full-reptend)\n")
    A_("### 7.1 Полная проверка Kaprekar-сплита (все слабые пары, P < 300)\n")
    A_(f"Проверено пар: **{len(kap_rows)}**, из них full-reptend: "
       f"{sum(1 for r in kap_rows if r[2])}; ВСЕ дают A + B = C1 (0 нарушений). "
       "Ниже — строки full-reptend (циклические) и две не-full-reptend для иллюстрации.\n")
    fr_kap = [r for r in kap_rows if r[2]]
    ex_rows = []

    def sh(s, lim=44):
        """Укорачивание длинных чисел для таблицы."""
        s = str(s)
        return s if len(s) <= lim else s[:lim - 6] + "…[" + str(len(s)) + " цифр]"

    for b, p, isfr, ok, A, B, C1 in fr_kap[:12]:
        ex_rows.append([b, p, "да", sh(C1),
                        f"A + B = C1 ✓" if len(str(A)) + len(str(B)) > 60
                        else f"{A} + {B} = {A + B} ✓"])
    for b, p, isfr, ok, A, B, C1 in kap_rows:
        if not isfr and len(ex_rows) < 14:
            ex_rows.append([b, p, "нет", sh(C1),
                            f"A + B = C1 ✓" if len(str(A)) + len(str(B)) > 60
                            else f"{A} + {B} = {A + B} ✓"])
    L += md_table(["b", "P", "full-reptend", "C1 = (b^(P−1) − 1)/P", "сплит C1² = A·b^T + B: A + B"], ex_rows)

    A_("\n### 7.2 C1 для слабых full-reptend пар, P < 2000\n")
    if c1_rows:
        L += md_table(["b", "P", "T = P−1", "C1 (десятичное, если < 10^100)", "проверка"],
                      [[b, p, p - 1, c1s, chk] for b, p, c1s, nd, chk in c1_rows])
    else:
        A_("Нет пар (слабое & full-reptend) с P < 2000.\n")
    A_("\nДля P ≥ 2000 C1 не вычислялся (размер); для 300 ≤ P < 2000 Kaprekar-свойство "
       "гарантировано Теоремой 5 (условие P | C1 − 1 проверено).\n")

    # ---------- детальные примеры ----------
    A_("\n## 8. Примеры с детальной проверкой\n")
    kap_all = sorted(kap_rows, key=lambda r: (0 if (r[0], r[1]) == (10, 7) else 1, r[1], r[0]))
    FR_ex = [r for r in kap_all if r[2]][:6]
    nonFR_ex = [r for r in kap_rows if not r[2]][:2]
    for b, p, isfr, ok, A, B, C1 in FR_ex + nonFR_ex:
        T = p - 1
        bT = pow(b, T)
        sq = C1 * C1
        A_("---")
        kind = ("full-reptend (ord = P−1), ЦИКЛИЧЕСКОЕ число" if isfr else
                "НЕ full-reptend (циклическое число неприменимо; сплит по P−1 разряду)")
        A_(f"**(b, P) = ({b}, {p})** — {kind} — "
           f"слабое Вифериха: {b}^({p}−1) mod {p}² = {pow(b, p - 1, p * p)} = 1 + {p}.")
        c1s = str(C1)
        if len(c1s) <= 60:
            A_(f"T = P−1 = {T};  C1 = ({b}^({p}−1) − 1)/{p} = {c1s}.")
            A_(f"C1² = {sq} = {A}·{b}^{T} + {B}   (b^T = {bT})")
            A_(f"A + B = {A} + {B} = {C1} = C1  ⟹  **Kaprekar ✓**")
        else:
            A_(f"T = P−1 = {T};  C1 = … ({len(c1s)} цифр);  A + B = C1 ✓ "
               f"(A, B по {len(str(A))}, {len(str(B))} цифр).")
        A_("---\n")

    # ---------- сверка с известными ----------
    A_("\n## 9. Сверка с известными значениями\n")
    krows = []
    for b, p, exp, note in KNOWN:
        r = pow(b, p - 1, p * p)
        if exp == "weak":
            okm = "✓" if r == 1 + p else "✗"
        else:
            okm = "✓" if r == 1 else "✗"
        krows.append([f"({b}, {p})", f"pow({b}, {p}−1, {p}²) = {r}",
                      "слабое (q≡1)" if exp == "weak" else "сильное (q≡0)", okm, note])
    L += md_table(["пара (b, P)", "значение", "ожидаемый класс", "", "примечание"], krows)
    A_("- Вифериха b=2: P = 1093, 3511 найдены (сильные). "
       "b=10: P = 3 (P<5, §6) и P = 487 найдены: 10^486 ≡ 1 (mod 487²) ✓.")
    A_("- Среди full-reptend слабых пар базы 10 — только P = 7 (циклическое 142857); "
       f"полный список слабых пар базы 10 (P < 10^5): {fmt_seq(found[10]['weak'], 10, fr)} "
       "(P=11 — слабое, но НЕ full-reptend: ord_11(10) = 2; примечание к Теореме 5 в "
       "theorems.md «base 10, P≤233: только P=7» относится к циклическому (full-reptend) "
       "случаю — с нашими данными согласуется).\n")
    A_(f"- b=10, P=7: 10^6 mod 49 = {pow(10, 6, 49)} = 1 + 7 — СЛАБОЕ (не сильное: "
       "10^6 mod 49 ≠ 1), C1 = 142857 — Kaprekar ✓ (§8).\n")
    A_(f"- b=2, P=29 (найдено в скане): 2^28 mod 29² = {pow(2, 28, 841)} = 1 + 29; "
       "P=29 full-reptend в базе 2 → C1 = 9256395 — циклическое число Капрекара.\n")

    # ---------- независимые проверки ----------
    A_("\n## 10. Независимые сверки\n")
    A_(f"- **Прямое частное Ферма** (q = (b^(P−1) − 1)/P mod P) для P < 5000, все базы: "
       f"{qcheck} пар, расхождений с pow-классификацией: **{qmism}**.\n")
    A_(f"- **Kaprekar-сплит, слабые пары P < 300**: {len(kap_rows)} пар — все A + B = C1 "
       f"(нарушений 0).\n")
    A_(f"- **Отрицательный контроль (сильные P < 300)**: {len(strong_neg_bad)} нарушений — "
       "ни одна сильная пара не дала A + B = C1 (пример: (7,5), C1 = 480: A + B = 2400 ≠ 480).\n")
    A_(f"- **Отрицательный контроль (случайные неклассифицированные, P < 2000)**: "
       f"{len(sample)} пар — нарушений {len(neg_bad)}.\n")
    if csv_hit >= 0:
        A_(f"- **CSV-сверка (G1 multibase_100k.csv)**: {csv_hit} пар совпало (ord и full-reptend), "
           f"расхождений {csv_bad}.\n")
    else:
        A_("- CSV-сверка (G1): файл multibase_100k.csv не найден, пропущена.\n")
    A_(f"- **Переборный ord** (brute, P ≤ 3000, выборка {len(brute_samp)}): расхождений "
       f"{brute_bad}.\n")
    A_(f"- P = 3 (§6): совпало с модульной формулой b² mod 9 (weak: b ≡ ±2 mod 9, "
       f"strong: b ≡ ±1 mod 9).\n")

    A_("\n## Приложение: файлы\n")
    A_("- `ath/research/kaprekar_scan.py` — скрипт (запуск: `python3 "
       "ath/research/kaprekar_scan.py`).\n")
    A_("- `ath/research/multibase_100k.py` — решето/spf/ord (переиспользованы).\n")

    with open(MD_PATH, "w") as f:
        f.write("\n".join(L) + "\n")

    # ---------- stdout ----------
    print(f"primes=9592, scanned={scanned}, weak_total={total_weak} "
          f"(full={weak_full_total}), strong_total={total_strong} (full={strong_full_total})")
    print(f"time: scan {t1 - t0:.2f}s, ord {t2 - t1:.2f}s, checks+report {t3 - t2:.2f}s, "
          f"total {t3 - t0:.2f}s")
    print(f"kaprekar digit checks (weak, P<300): {len(kap_rows)} OK; "
          f"negative strong {len(strong_neg_bad)} violations; random {len(neg_bad)} violations")
    print(f"q-direct equivalence: {qcheck} pairs, {qmism} mismatches")
    print(f"csv check: {'skipped' if csv_hit < 0 else str(csv_hit) + ' hits, ' + str(csv_bad) + ' bad'}")
    print(f"md  -> {MD_PATH}")
    print("examples (weak & full-reptend, smallest P):")
    for b, p, isfr, ok, A, B, C1 in sorted([r for r in kap_rows if r[2]], key=lambda r: (r[1], r[0]))[:10]:
        print(f"  b={b:2d} P={p:4d}  C1={C1}  A+B ok={ok}")


if __name__ == "__main__":
    main()
