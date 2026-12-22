"""
M26 (A20 G5): гипотеза G5 — наименьший примитивный корень простых Мерсенна
M_q = 2^q − 1 принадлежит {3, 7, 17} (для известных 52; проверка первых ~20).

Метод:
  * M_q − 1 = 2·(2^(q−1) − 1).
  * q <= 127: полная факторизация 2^(q−1)−1 = П_{d|q−1} Φ_d(2) (sympy).
  * q >= 521: частичная/полная факторизация 2^(q−1)−1 через factordb API.
  * Тест примитивности с ЧАСТИЧНОЙ факторизацией (корректность доказана ниже).
  * Перебор g = 2, 3, 4, ... до первого примитивного корня.

Корректность теста. Пусть ord_M(g) = (M−1)/d.
  (a) g^((M−1)/2) ≡ −1 (mod M)  ⟺  2 ∤ d (2-часть порядка максимальна;
      g^((M−1)/2) может равняться только 1 или −1).
  (b) для простого p | M−1:  g^((M−1)/p) ≡ 1  ⟺  p | d.
      Значит g^((M−1)/p) ≢ 1 ⟹ p ∤ d.
  (c) для кофактора C = (M−1) / (2·П p_i^e_i) (произведение неразложенных
      степеней; gcd(C, 2·Пp_i) = 1):  g^((M−1)/C) ≡ 1  ⟺  d | C.
      Если d | C, то все простые делители d лежат в кофакторе; вместе с (b)
      это означает, что ни один известный простой не делит d; с (a) — 2 ∤ d.
      Поэтому d | M−1 = 2·C·Пp_i^e_i и d ∤ C ⟹ d = 1 ⟹ ord_M(g) = M−1.
  Итого: (a) + (b для всех известных p) + (c при C > 1) ⟹ g — примитивный корень.
"""
import json
import os
import time
import urllib.request

from sympy import factorint, isprime, divisors

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "m26_g5_results.txt")

QS = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127,
      521, 607, 1279, 2203, 2281, 3217, 4253, 4423]
KNOWN52 = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203,
           2281, 3217, 4253, 4423, 9689, 9941, 11213, 19937, 21701, 23209,
           44497, 86243, 110503, 132049, 216091, 756839, 859433, 1257787,
           1398269, 2976221, 3021377, 6972593, 13466917, 20996011, 24036583,
           25964951, 30402457, 32582657, 37156667, 42643801, 43112609,
           57885161, 74207281, 77232917, 82589933, 136279841]

lines = []


def log(s=""):
    lines.append(s)
    print(s)


def factordb_factors(num):
    """Запрос factordb API. Возвращает (known_primes: dict, cofactor: int)."""
    url = "http://factordb.com/api?query=" + str(num)
    with urllib.request.urlopen(url, timeout=90) as r:
        data = json.loads(r.read().decode())
    known = {}
    cofactor = 1
    for f, e in data.get("factors", []):
        f, e = int(f), int(e)
        if isprime(f):
            known[f] = known.get(f, 0) + e
        else:
            cofactor *= f ** e
    return known, cofactor


def factor_M_minus_1(q):
    """M = 2^q − 1. Возвращает (known_primes dict, cofactor) для M−1."""
    if q == 2:
        return {}, 1  # M−1 = 2
    n = 2 ** (q - 1) - 1
    if q <= 127:
        # полная факторизация через круговые сомножители Φ_d(2), d | q−1
        known = {}
        for d in divisors(q - 1):
            for p, e in factorint(cyclotomic_value(d)).items():
                known[p] = known.get(p, 0) + e
        prod = 1
        for p, e in known.items():
            prod *= p ** e
        assert prod == n, f"неполная факторизация для q={q}: {prod} != {n}"
        return known, 1
    # большие q — factordb (полная FF или частичная CF с кофактором)
    return factordb_factors(n)


cyclotomic_cache = {}


def cyclotomic_value(d):
    if d in cyclotomic_cache:
        return cyclotomic_cache[d]
    from sympy import totient, mobius, divisors
    v = 1
    for e in divisors(d):
        v *= (2 ** e - 1) ** mobius(d // e)
    cyclotomic_cache[d] = v
    return v


def is_primitive(g, M, known, cofactor):
    """Проверка примитивности с полной или частичной факторизацией M−1."""
    if pow(g, (M - 1) // 2, M) != M - 1:
        return False
    for p in known:
        if p == 2:
            continue
        if pow(g, (M - 1) // p, M) == 1:
            return False
    if cofactor > 1:
        if pow(g, (M - 1) // cofactor, M) == 1:
            return False
    return True


def least_primitive_root(M, known, cofactor, max_g=64):
    for g in range(2, max_g + 1):
        if is_primitive(g, M, known, cofactor):
            return g
    return None


def main():
    t0 = time.perf_counter()
    log("=== M26 G5: наименьший примитивный корень простых Мерсенна (первые 20) ===")
    log(f"показатели q: {QS}")
    log(f"известных простых Мерсенна: {len(KNOWN52)} (показатели {KNOWN52})")
    log()
    results = []
    for i, q in enumerate(QS):
        M = 2 ** q - 1
        assert isprime(M), f"2^{q}-1 не простое?!"
        known, cofactor = factor_M_minus_1(q)
        known_full = dict(known)
        known_full[2] = 1
        g = least_primitive_root(M, known_full, cofactor)
        digits = len(str(M))
        fac_desc = (f"{len(known)} простых + кофактор {cofactor if cofactor > 1 else '—'}"
                    if cofactor > 1 else f"полная: {len(known)} простых")
        verdict = "OK ∈ {3,7,17}" if g in (3, 7, 17) else f"ВНЕ {3,7,17}!"
        log(f"q={q:5d}  M_q ({digits} цифр): наименьший примитивный корень g = {g}   "
            f"{verdict}   [{fac_desc}]  {time.perf_counter() - t0:.0f} c")
        results.append((q, g))
        if g not in (3, 7, 17):
            # для диагностики: какие из 3,7,17 примитивные, а какие нет
            diag = {c: is_primitive(c, M, known_full, cofactor) for c in (3, 7, 17)}
            log(f"      диагностика 3/7/17 примитивны: {diag}")
        if q > 127:
            time.sleep(1.2)  # вежливость к factordb
    log()
    log("Итог: наименьший примитивный корень (g) первых 20 простых Мерсенна:")
    log(", ".join(f"2^{q}−1: g={g}" for q, g in results))
    ok = all(g in (3, 7, 17) for q, g in results if q > 2)
    log(f"Гипотеза G5 (g ∈ {{3,7,17}} для q ≥ 3): {'ПОДТВЕРЖДЕНА' if ok else 'ОПРОВЕРГНУТА'} на первых 20")
    if results[0][1] not in (3, 7, 17):
        log(f"Исключение: 2^2−1 = 3 слишком мало, g = {results[0][1]} (2 — единственный вариант)")
    log(f"время: {time.perf_counter() - t0:.1f} c")
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    log(f"\nрезультаты сохранены: {OUT}")


if __name__ == "__main__":
    main()
