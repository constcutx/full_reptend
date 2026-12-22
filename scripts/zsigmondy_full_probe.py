#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
zsigmondy_full_probe.py — ПОЛНАЯ ЗИГМОНДИ ДЛЯ (10, 1): численный зонд T = 2..200.
(машина M2, 08.09.2026; для ath/lean/zsigmondy_full.lean и
 ath/docs/zsigmondy_full_probe.md)

Формальная цель Lean-файла:
    Zsigmondy10FullGoal := ∀ T, 2 ≤ T → ∃ q, Nat.Prime q ∧ orderOf (10 : ZMod q) = T
т.е. у 10^T − 1 есть ПРИМИТИВНЫЙ простой делитель q (ord_q(10) = T) для ВСЕХ T ≥ 2
(для a=10, b=1 исключения Зигмонди не наступают: n=2 дал бы a+b = 11 — не степень
 двойки; (n,a,b) = (6,2,1) не про нас: a=10 ≠ 2).

ОСНОВНОЙ МЕТОД (критерий из ТЗ, per-T): для каждого T = 2..200 перебираем
m = 1, 2, 3, ... и кандидата q = 1 + m·T (примитивный делитель обязан иметь
вид q = 1 + m·T: ZsigLean.companion_form). Для кандидата:
  (i)  быстрый фильтр: pow(10, T, q) == 1  (иначе q ∤ 10^T−1);
  (ii) sympy.isprime(q);
  (iii) критерий: pow(10, T//p, q) != 1  для всех простых p | T.
Тогда ord_q(10) = T (ord | T из (i), и ни один собственный делитель e | T
не годится: e | T/p для некоторого p | T). Первый прошедший q — НАИМЕНЬШИЙ
примитивный делитель 10^T−1 (перебор m по возрастанию; q = 1 + m·T).

ВАЛИДАЦИЯ КРИТЕРИЯ (перекрёстная): на малом капе CAP_ORD (точный порядок через
факторизацию q−1 — там это дёшево) сравниваем результаты обоих методов:
для каждого простого q <= CAP_ORD с ord_q(10) =: d | T: критерий для (T, q)
должен дать ровно d == T; отдельно критерий-позитив ⟺ точный порядок = T.

Сверки (циклотомическая ветка Lean: isRoot_cyclotomic_iff + 
IsPrimitiveRoot.iff_orderOf ⟹ корень Φ_T mod q + q ∤ T ⟹ ord_q(10) = T):
  • Φ_T(10) > 1 (точное значение, Горнер в ℤ; нужно для «есть простой делитель»);
  • q_min | Φ_T(10) (Горнер mod q_min) — «примитивный делит Φ_T(10)»;
  • q_min ≡ 1 (mod T) и q_min ∤ T (структура компаньонов);
  • КЛЮЧЕВОЙ ИФФ (численно, по всем q <= CAP_ORD с ord_q(10) | T, q ∤ T):
        q | Φ_T(10)  ⟺  ord_q(10) = T;
  • «остаток BV» (def-цель Cyclotomic10HasPrimitiveFactor): для каждого T есть
    простое q | Φ_T(10) с q ∤ T (достаточно q_min) — численно подтверждается.

Выход: сводка проверок + таблица (T, q_min, m=(q−1)/T) — переносится в
ath/docs/zsigmondy_full_probe.md.
"""

import time

import sympy
from sympy.ntheory.generate import primerange
from sympy.ntheory.factor_ import factorint
from sympy.polys.specialpolys import cyclotomic_poly

T_MIN, T_MAX = 2, 200
CAP_ORD = 200_000    # кап для точного порядка (валидация критерия)
CAP_M = 20_000_000   # кап перебора m в основном методе (q <= 1 + m*T)
BASE = 10

# простые делители каждого T (для критерия)
T_PRIMES = {T: sorted(factorint(T)) for T in range(T_MIN, T_MAX + 1)}


def order_mod_prime(q: int) -> int:
    """Точный порядок 10 по модулю простого q (q != 2, 5): наименьшее e > 0 с
    10^e ≡ 1 (mod q). e := q−1, делим на простые p | q−1, пока 10^{e/p} ≡ 1."""
    e = q - 1
    for p in factorint(q - 1):
        while e % p == 0 and pow(BASE, e // p, q) == 1:
            e //= p
    return e


def primitive_by_criterion(T: int, q: int) -> bool:
    """Критерий из ТЗ: q | 10^T−1 и q ∤ 10^{T/p}−1 для всех простых p | T
    (тогда ord_q(10) = T)."""
    if pow(BASE, T, q) != 1:
        return False
    return all(pow(BASE, T // p, q) != 1 for p in T_PRIMES[T])


def horner_val(coeffs, x):
    """Значение полинома (coeffs — старшие вперёд) в точке x."""
    r = 0
    for c in coeffs:
        r = r * x + c
    return r


def main():
    t0 = time.time()

    # ---------------- ОСНОВНОЙ МЕТОД: per-T перебор q = 1 + m·T -------------
    best = {}          # T -> q_min
    for T in range(T_MIN, T_MAX + 1):
        found = None
        m = 1
        while m <= CAP_M:
            q = 1 + m * T
            if q % 2 != 0 and pow(BASE, T, q) == 1 and sympy.isprime(q) and \
                    all(pow(BASE, T // p, q) != 1 for p in T_PRIMES[T]):
                found = q
                break
            m += 1
        best[T] = found if found is not None else 0

    missing = [T for T in best if best[T] == 0]

    # ---------------- ВАЛИДАЦИЯ КРИТЕРИЯ на точных порядках ----------------
    crit_bad = []   # расхождения критерий vs точный порядок
    exact_best = {}  # наименьший примитивный q по точному методу (<= CAP_ORD)
    for q in primerange(3, CAP_ORD + 1):
        if q in (2, 5):
            continue
        d = order_mod_prime(q)
        if d > T_MAX:
            continue
        if d not in exact_best:
            exact_best[d] = q
        for T in range(T_MIN, T_MAX + 1):
            if d <= T and T % d == 0:
                c = primitive_by_criterion(T, q)
                if c != (d == T):
                    crit_bad.append((T, q, d, c))
    # (точный метод ищет только до CAP_ORD; совпадение проверяем там, где
    #  q_min основного метода <= CAP_ORD: тогда q_min обязан быть найден и
    #  точным методом как наименьший)
    disagree = []
    for T in range(T_MIN, T_MAX + 1):
        if best[T] != 0 and best[T] <= CAP_ORD:
            if T not in exact_best or exact_best[T] != best[T]:
                disagree.append((T, best[T], exact_best.get(T)))

    # ---------------- циклотомические сверки ----------------
    iff_viol = []
    phi_le_one = []
    phi_val = {}
    for T in range(T_MIN, T_MAX + 1):
        coeffs = [int(c) for c in sympy.Poly(cyclotomic_poly(T)).all_coeffs()]
        phi_val[T] = horner_val(coeffs, BASE)   # ТОЧНОЕ Φ_T(10)
        if phi_val[T] <= 1:
            phi_le_one.append(T)
    for T in range(T_MIN, T_MAX + 1):
        if best[T] == 0:
            continue
        q = best[T]
        if phi_val[T] % q != 0:                  # q_min | Φ_T(10)?
            iff_viol.append((T, q, "q_min !| Φ_T(10)"))
        if (q - 1) % T != 0:
            iff_viol.append((T, q, "q_min ≢ 1 mod T"))
        if T % q == 0:
            iff_viol.append((T, q, "q_min | T"))
        if not primitive_by_criterion(T, q):
            iff_viol.append((T, q, "критерий не прошёл"))
    # ифф по всем q <= CAP_ORD (ord | T, q ∤ T): q | Φ_T(10) ⟺ ord = T
    for q in primerange(3, CAP_ORD + 1):
        if q in (2, 5):
            continue
        d = order_mod_prime(q)
        if d > T_MAX:
            continue
        for T in range(T_MIN, T_MAX + 1):
            if d <= T and T % d == 0 and T % q != 0:
                if (phi_val[T] % q == 0) != (d == T):
                    iff_viol.append((T, q, d))

    n_ok = T_MAX - T_MIN + 1
    print(f"Диапазон T = {T_MIN}..{T_MAX}: всего {n_ok}")
    print(f"Исключения (T без примитивного делителя q<=1+CAP_M*T): "
          f"{missing if missing else 'НЕТ'}")
    print(f"Расхождения критерий vs точный порядок (q <= {CAP_ORD}): "
          f"{crit_bad if crit_bad else 'НЕТ'}")
    print(f"Расхождения методов на общем капе: "
          f"{disagree if disagree else 'НЕТ'}")
    print(f"Нарушения (q_min|Φ_T(10), q_min≡1 mod T, ифф по q<={CAP_ORD}): "
          f"{iff_viol if iff_viol else 'НЕТ'}")
    print(f"Φ_T(10) <= 1: {phi_le_one if phi_le_one else 'НЕТ'}")
    covered = {T: q for T, q in best.items() if q != 0}
    mx_t = max(covered, key=lambda T: covered[T])
    print(f"max наименьшего примитивного q: {covered[mx_t]} (T = {mx_t}, "
          f"m = {(covered[mx_t] - 1) // mx_t})")
    print(f"время: {time.time() - t0:.1f} c")
    print()
    print("Таблица: T -> q_min (наименьший примитивный делитель 10^T−1), "
          "m=(q_min−1)/T")
    line = []
    for T in range(T_MIN, T_MAX + 1):
        q = best[T]
        if q == 0:
            line.append(f"{T}->НЕТ")
        else:
            line.append(f"{T}->{q}(m={(q - 1) // T})")
    for i in range(0, len(line), 5):
        print("  ".join(line[i:i + 5]))

    # кэш для режима finalize (временный файл)
    import json
    with open("ath/research/zsigmondy_full_cache.json", "w") as fh:
        json.dump({str(T): q for T, q in best.items()}, fh)
    print("(кэш сохранён: ath/research/zsigmondy_full_cache.json)")


def finalize():
    """Режим finalize: точная факторизация Φ_T(10) для T, не покрытых m-сканом
    (по кэшу best из основного режима). Для каждого T ищем НАИМЕНЬШИЙ простой
    делитель q Φ_T(10) с q ∤ T (он обязан иметь ord_q(10)=T, что и проверяем
    критерием). Лимит CPU на число — 120 c (signal.alarm)."""
    import json
    import signal

    cache_path = "ath/research/zsigmondy_full_cache.json"
    with open(cache_path) as fh:
        cache = json.load(fh)
    best = {int(k): v for k, v in cache.items()}

    def _handler(_sig, _fr):
        raise TimeoutError("factorint timeout")

    print("== ФАЗА FINALIZE (факторизация Φ_T(10) для непокрытых T) ==")
    unresolved = []
    for T in range(T_MIN, T_MAX + 1):
        if best.get(T, 0) != 0:
            continue
        coeffs = [int(c) for c in sympy.Poly(cyclotomic_poly(T)).all_coeffs()]
        phi_val = horner_val(coeffs, BASE)
        bound = 1 + CAP_M * T  # нижняя граница из m-скана: q_min > bound
        signal.signal(signal.SIGALRM, _handler)
        signal.alarm(120)
        try:
            fac = factorint(phi_val)
            signal.alarm(0)
        except TimeoutError:
            signal.alarm(0)
            unresolved.append((T, bound, "факторизация Φ_T(10) не завершена за 120 c"))
            print(f"T={T}: НЕ ЗАВЕРШЕНО (q_min > {bound}); Φ_T(10) ~ {len(str(phi_val))} цифр")
            continue
        cands = [q for q in fac if T % q != 0]
        if not cands:
            unresolved.append((T, bound, "все простые делители Φ_T(10) делят T?!"));
            print(f"T={T}: ВСЕ ДЕЛИТЕЛИ ДЕЛЯТ T (аномалия)")
            continue
        q = min(cands)
        ok = (q > bound) and sympy.isprime(q) and (q - 1) % T == 0 and \
            primitive_by_criterion(T, q) and phi_val % q == 0
        if not ok:
            unresolved.append((T, bound, f"q={q} не прошёл сверки"))
            print(f"T={T}: q={q} НЕ ПРОШЁЛ сверки")
            continue
        best[T] = q
        print(f"T={T}: q_min={q} (m={(q - 1) // T}, делителей Φ_T(10): "
              f"{sorted(fac.items())})")
    print()
    print(f"Не разрешено: {unresolved if unresolved else 'НЕТ'}")
    if not unresolved:
        covered = {T: q for T, q in best.items() if q != 0}
        mx_t = max(covered, key=lambda T: covered[T])
        print(f"ИТОГ: все {T_MAX - T_MIN + 1} T покрыты; "
              f"max q_min = {covered[mx_t]} (T={mx_t})")


def verify():
    """Режим verify: ВСЕ сверки по кэшу (без повторного m-скана).
    Для каждого T с найденным q_min: q_min | Φ_T(10) (ТОЧНОЕ значение),
    q_min ≡ 1 (mod T), q_min ∤ T, критерий примитивности. Плюс ключевой ифф
    по всем простым q <= CAP_ORD с точным порядком (ord | T, q ∤ T):
        q | Φ_T(10)  ⟺  ord_q(10) = T.
    (Исправление бага предыдущей версии: Φ_T(10) — значение в точке 10,
    а не в точке q.)"""
    import json

    with open("ath/research/zsigmondy_full_cache.json") as fh:
        cache = json.load(fh)
    best = {int(k): v for k, v in cache.items()}
    bad = []
    phi_val = {}
    for T in range(T_MIN, T_MAX + 1):
        coeffs = [int(c) for c in sympy.Poly(cyclotomic_poly(T)).all_coeffs()]
        phi_val[T] = horner_val(coeffs, BASE)
    # 1) свойства q_min
    for T in range(T_MIN, T_MAX + 1):
        q = best.get(T, 0)
        if q == 0:
            continue
        if phi_val[T] % q != 0:
            bad.append((T, q, "q_min !| Φ_T(10)"))
        if (q - 1) % T != 0:
            bad.append((T, q, "q_min ≢ 1 mod T"))
        if T % q == 0:
            bad.append((T, q, "q_min | T"))
        if not primitive_by_criterion(T, q):
            bad.append((T, q, "критерий не прошёл"))
    # 2) ифф по точным порядкам (q <= CAP_ORD)
    for q in primerange(3, CAP_ORD + 1):
        if q in (2, 5):
            continue
        d = order_mod_prime(q)
        if d > T_MAX:
            continue
        for T in range(T_MIN, T_MAX + 1):
            if d <= T and T % d == 0 and T % q != 0:
                if (phi_val[T] % q == 0) != (d == T):
                    bad.append((T, q, d))
    n_found = sum(1 for T in best if best[T] != 0)
    print(f"verify: найдено q_min: {n_found} из {T_MAX - T_MIN + 1}; "
          f"непокрытые: {[T for T in best if best[T] == 0]}")
    print(f"Нарушения (q_min|Φ_T(10), q_min≡1 mod T, ифф по q<={CAP_ORD}): "
          f"{bad if bad else 'НЕТ'}")


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "finalize":
        finalize()
    elif len(sys.argv) > 1 and sys.argv[1] == "verify":
        verify()
    else:
        main()
