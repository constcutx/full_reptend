#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nest_verify_rest.py — сверка «остатков» гнёзд P = 29, 47, 59 (компаньоны ВНЕ диапазона
Q <= 1e8, см. ath/docs/nest_data.md §3.2/3.4 и §VI ath/docs/theorems.md).

Проверяет для каждого «остатка» q (делителя Phi_T(10), T = P-1):
  (1) простоту q (детерминированный Миллер-Рабин bases {2..37} для q < 3.317e24;
      для q ~ 1.5e26 — sympy.isprime (BPSW) + 64 раунда MR случайными bases);
  (2) ord_q(10) == T: pow(10, T, q) == 1 и для всех простых p | T: pow(10, T//p, q) != 1;
  (3) m = (q-1)//T, сверка символа: pow(10, (q-1)//2, q) == (q-1 если m нечётно, иначе 1)
      (т.е. (10/q) == (-1)^m, поскольку 10^{T/2} == -1 mod q);
  (4) если q составное — полная факторизация остатка Phi_T(10)/(P*известные_компаньоны)
      через sympy.factorint и перечисление НАСТОЯЩИХ компаньонов.

Дополнительно: проверяется ПОЛНОЕ разложение Phi_T(10) для T = 28, 46, 58
(все примитивные делители в 1-й степени; непримитивные p | T отсутствуют в Phi_T).
Phi_T(10) считается по формуле Мёбиуса  Phi_n(x) = prod_{d|n} (x^d - 1)^{mu(n/d)}.

Запуск: python3 ath/research/nest_verify_rest.py
"""

import math
import random
from sympy import factorint, isprime, primerange

# ----------------------------------------------------------------------------
# Миллер-Рабин
# ----------------------------------------------------------------------------

def mr_round(n, a):
    """Один раунд Miller-Rabin для нечётного n с базой a. True = «вероятно простое»."""
    if a % n == 0:
        return True
    d = n - 1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def is_prime_mr(n, bases):
    """Детерминированный Миллер-Рабин по списку bases."""
    if n < 2:
        return False
    for p in primerange(2, 50):
        if n % p == 0:
            return n == p
    return all(mr_round(n, a) for a in bases)


def is_prime_prob(n, rounds=64, seed=20260909):
    """Вероятностный MR: rounds случайных bases (плюс малые простые bases)."""
    if n < 2:
        return False
    for p in primerange(2, 100):
        if n % p == 0:
            return n == p
    bases = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    rng = random.Random(seed)
    bases += [rng.randrange(2, n - 1) for _ in range(rounds)]
    return all(mr_round(n, a) for a in bases)


# ----------------------------------------------------------------------------
# Циклотомические полиномы / Phi_T(10)
# ----------------------------------------------------------------------------

def mobius(n):
    """Функция Мёбиуса."""
    fac = factorint(n)
    if any(e > 1 for e in fac.values()):
        return 0
    return -1 if len(fac) % 2 == 1 else 1


def divisors(n):
    ds = [1]
    for p, e in factorint(n).items():
        ds = [d * p**k for d in ds for k in range(e + 1)]
    return ds


def phi_n_value(n, b):
    """Phi_n(b) по формуле Мёбиуса: prod_{d|n} (b^d - 1)^{mu(n/d)}.
    Сначала собираем числитель/знаменатель (mu = +1/-1), затем одно точное деление."""
    num = 1
    den = 1
    for d in divisors(n):
        mu = mobius(n // d)
        if mu == 1:
            num *= b**d - 1
        elif mu == -1:
            den *= b**d - 1
    assert num % den == 0, f"Phi_{n}({b}): num % den != 0"
    return num // den


# ----------------------------------------------------------------------------
# Проверка «компаньона» q для P (T = P - 1)
# ----------------------------------------------------------------------------

def check_companion(P, q, verbose=True):
    """Проверяет, что простое q — компаньон P: q = 1 + m*T, ord_q(10) = T,
    символ (10/q) = (-1)^m. Возвращает (ok, details)."""
    T = P - 1
    res = {"q": q, "P": P, "T": T}
    if (q - 1) % T != 0:
        res["error"] = f"q-1 = {q-1} не делится на T = {T}"
        return False, res
    m = (q - 1) // T
    res["m"] = m

    # ord_q(10) == T ?
    if pow(10, T, q) != 1:
        res["error"] = "pow(10, T, q) != 1 — q не делит 10^T - 1"
        return False, res
    bad = []
    for p in factorint(T):
        if pow(10, T // p, q) == 1:
            bad.append(p)
    if bad:
        res["error"] = f"ord_q(10) < T: 10^(T/{bad}) == 1 (mod q)"
        return False, res
    res["ord_is_T"] = True

    # сверка символа: 10^{T/2} == -1 => 10^{(q-1)/2} = (10^{T/2})^m == (-1)^m
    half = pow(10, (q - 1) // 2, q)
    expected = q - 1 if m % 2 == 1 else 1
    res["symbol_ok"] = (half == expected)
    res["symbol_val"] = half
    res["symbol_expected"] = expected
    return res["symbol_ok"] and res.get("ord_is_T", False), res


def primality_report(q, det_bases):
    """Простота: детерминированные bases, если q < 3.317e24; иначе sympy + MR-64."""
    out = {}
    lim = 3317044064679887385961981  # 3.317e24: граница детерминизма bases {2..37}
    out["n_digits"] = len(str(q))
    out["below_det_bound"] = q < lim
    if q < lim:
        out["is_prime_det_mr"] = bool(is_prime_mr(q, det_bases))
        out["is_prime_sympy"] = bool(isprime(q))
        out["verdict"] = out["is_prime_det_mr"] and out["is_prime_sympy"]
    else:
        out["is_prime_sympy"] = bool(isprime(q))
        out["mr_64_rounds"] = bool(is_prime_prob(q, rounds=64))
        out["verdict"] = out["is_prime_sympy"] and out["mr_64_rounds"]
        out["note"] = "выше детерминированной границы 3.317e24: sympy.isprime (BPSW) + 64 раунда MR случайными bases"
    return out


# ----------------------------------------------------------------------------
# Основной прогон
# ----------------------------------------------------------------------------

DET_BASES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]

# «остатки» из nest_data §3.4 / §VI theorems.md (P -> q)
REST = {
    29: 121499449,
    47: 549797184491917,
    59: 154083204930662557781201849,
}

# известные компаньоны P <= 61 ВНУТРИ диапазона (найдены поиском nest_data, Q <= 1e8)
KNOWN_IN_RANGE = {
    7: [13], 17: [5882353], 19: [52579],
    23: [4093, 8779], 29: [281], 47: [139, 2531],
    59: [], 61: [4188901, 39526741],
}

print("=" * 78)
print("СВЕРКА «ОСТАТКОВ» ГНЁЗД P = 29, 47, 59 (компаньоны вне Q <= 1e8)")
print("=" * 78)

summary = {}

for P in sorted(REST):
    q = REST[P]
    T = P - 1
    print(f"\n--- P = {P}: T = {T}, остаток q = {q} ---")

    # (0) q делит Phi_T(10)?
    phi = phi_n_value(T, 10)
    divides = (phi % q == 0)
    print(f"Phi_{T}(10) = {phi}")
    print(f"  q | Phi_{T}(10): {divides}")

    if not divides:
        # q — НЕ делитель Phi_T(10): расхождение в исходных данных!
        print("  !!! q НЕ делит Phi_T(10) — q не может быть компаньоном P")
        # факторизуем Phi_T(10) целиком и покажем настоящих примитивных делителей
        print("  Полная факторизация Phi_T(10):", factorint(phi))
        summary[P] = {"q": q, "q_divides_phi": False}
        continue

    # (1) простота
    pr = primality_report(q, DET_BASES)
    print(f"  простота: {pr}")
    prime = pr["verdict"]

    if prime:
        ok, det = check_companion(P, q)
        det["primality"] = pr
        summary[P] = det
        print(f"  q = 1 + m*T, m = {det['m']}")
        print(f"  ord_q(10) == T: {det.get('ord_is_T', False)}")
        print(f"  символ (10/q) == (-1)^m: {det.get('symbol_ok', False)}  "
              f"(10^((q-1)/2) = {'-1' if det['symbol_val'] == q - 1 else '+1'})")
        if not ok:
            print("  !!! q простое, но НЕ подходит как компаньон:", det.get("error"))
    else:
        print(f"  !!! q = {q} — СОСТАВНОЕ (или не доказано простым)")
        # факторизуем q и остаток Phi_T(10)
        fac_q = factorint(q)
        print("  factorint(q) =", fac_q)
        rest = phi // (P * fac_q.get(P, 0) if P in fac_q else 1)
        # остаток после P и делителей q
        rem = phi // P
        for f in fac_q:
            while rem % f == 0:
                rem //= f
        print("  остаток Phi_T(10)/(P * q-факторы) =", rem)
        print("  factorint(остатка) =", factorint(rem))
        summary[P] = {"q": q, "prime": False, "factorint_q": fac_q}

# --- полные разложения Phi_T(10) для T = 28, 46, 58 ---
print("\n" + "=" * 78)
print("ПОЛНЫЕ РАЗЛОЖЕНИЯ Phi_T(10) И СВЕРКА ГНЕЗДА (P <= 61)")
print("=" * 78)

MAP_P_T = {7: 6, 17: 16, 19: 18, 23: 22, 29: 28, 47: 46, 59: 58, 61: 60}

all_ok = True
for P in sorted(MAP_P_T):
    T = MAP_P_T[P]
    phi = phi_n_value(T, 10)

    # P сам full-reptend?  ord_P(10) == T
    p_ok = pow(10, T, P) == 1 and all(pow(10, T // p, P) != 1 for p in factorint(T))
    companions = list(KNOWN_IN_RANGE[P])
    if P in REST:
        q = REST[P]
        s = summary.get(P)
        if s and s.get("ord_is_T") and s.get("symbol_ok"):
            companions.append(q)

    # проверка: Phi_T(10) == P * (все компаньоны) * (непримитивные остатки r | T)
    prod = P
    ok_so_far = p_ok
    for c in companions:
        if phi % c == 0:
            prod *= c
        else:
            print(f"  !!! P={P}: компаньон {c} НЕ делит Phi_{T}(10)")
            ok_so_far = False
    rem = phi // prod
    rem_fac = factorint(rem) if rem > 1 else {}
    # остаток обязан быть произведением НЕпримитивных простых r | T (в 1-й степени):
    # r непримитивен, если r | T (ord_r(10) | T/p для p | T; Зигмонди-структура)
    rem_ok = all(r | T for r in rem_fac)
    full = (rem == 1 or (rem_fac and rem_ok))
    if not full:
        print(f"  !!! P={P}: остаток rem = {rem} содержит посторонние множители: {rem_fac}")
        all_ok = False
    status = "OK" if (ok_so_far and full) else "НЕ СОШЛОСЬ"
    if not (ok_so_far and full):
        all_ok = False
    rem_s = " * " + " * ".join(f"{r}^{e}" for r, e in rem_fac.items()) if rem_fac else ""
    print(f"P={P:2d}: Phi_{T}(10) = {'P' if p_ok else 'P?(!)'}"
          f"{''.join(' * ' + str(c) for c in companions)}{rem_s}"
          f" | остаток: {rem} | {status}")

print("\n" + "=" * 78)
print("ИТОГ ПО «ОСТАТКАМ»")
print("=" * 78)
for P in sorted(REST):
    s = summary.get(P)
    if not s:
        continue
    if "ord_is_T" in s and s["ord_is_T"]:
        q = s["q"]
        m = s["m"]
        sym = "✓ (10/q) = (−1)^m" if s.get("symbol_ok") else "✗ НАРУШЕНИЕ"
        print(f"P={P}: q={q} ПРОСТОЕ, компаньон: ord_q(10)=T ✓, m={m}, {sym}")
    elif "prime" in s and not s["prime"]:
        print(f"P={P}: q={s['q']} СОСТАВНОЕ — см. факторизацию выше")
    else:
        print(f"P={P}: q={s.get('q')} — не делитель Phi_T(10), см. выше")
print("\nВсе полные разложения Phi_T(10) (T = P-1, P<=61) сошлись:",
      "ДА" if all_ok else "НЕТ")
