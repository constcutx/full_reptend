"""
M12 (A24 H-A8): точная формула кратностей k-грамм периода n-th reptend.

Формула (теорема):
    mult(j) = #{ r in H : r in [ceil(j*P/b^k), ceil((j+1)*P/b^k)) },
где H = <b> = {b^i mod P}, T = ord_P(b) = (P-1)/k0, j = 0..b^k-1.

Полное слово Кристоффеля наклона P/b^k (все остатки 1..P-1):
    mult_full(j) = ceil((j+1)*P/b^k) - ceil(j*P/b^k) - [j == 0].

Скрипт:
  1) сверяет формулу с фактическим подсчётом циклических k-грамм периода 1/P
     для пар (13,5), (13,10), (37,10), (17,2), (31,3) и k = 1..6;
  2) сравнивает с полным словом Кристоффеля и со словами смежных классов gH;
  3) проверяет закономерности (k0-кратность базового слова, зеркальная
     симметрия, разбиение носителя при b^k >= P);
  4) массовая проверка: все n-th пары P <= 101, b <= 20, k <= 3, b^k <= 8000;
  5) пишет полный отчёт в ath/research/M12_RESULTS.md.
"""
import sys
from collections import Counter
from pathlib import Path


def order_mod(P, b):
    cur = 1
    for t in range(1, P):
        cur = (cur * b) % P
        if cur == 1:
            return t
    return 0


def subgroup(P, b, T):
    H = []
    cur = 1
    for _ in range(T):
        H.append(cur)
        cur = (cur * b) % P
    return H


def coset_reps(P, b, T, H):
    seen = set(H)
    reps = [1]
    for g in range(2, P):
        if g in seen:
            continue
        cls = set()
        cur = g
        for _ in range(T):
            cls.add(cur)
            cur = (cur * b) % P
        seen |= cls
        reps.append(g)
    return reps


def coset(g, P, b, T):
    cls = []
    cur = g
    for _ in range(T):
        cls.append(cur)
        cur = (cur * b) % P
    return cls


def period_digits(P, b, T, H):
    return [(b * r) // P for r in H]


def kgrams_of(digits, b, k):
    T = len(digits)
    out = []
    for i in range(T):
        g = 0
        for s in range(k):
            g = g * b + digits[(i + s) % T]
        out.append(g)
    return out


def mult_from_set(X, P, BK):
    """#{x in X : floor(BK*x/P) = j} для всех j — через Counter (факт)."""
    return Counter((BK * x) // P for x in X)


def mult_interval(P, BK, mask, prefix):
    """Формула: |{r: r in [ceil(jP/BK), ceil((j+1)P/BK))}| через префиксные суммы."""
    out = {}
    for j in range(BK):
        A = (j * P + BK - 1) // BK
        B = ((j + 1) * P + BK - 1) // BK
        c = prefix[B - 1] - (prefix[A - 1] if A > 0 else 0)
        if c:
            out[j] = c
    return Counter(out)


def full_word(P, BK):
    w = []
    for j in range(BK):
        A = (j * P + BK - 1) // BK
        B = ((j + 1) * P + BK - 1) // BK
        w.append(B - A - (1 if j == 0 else 0))
    return w


def fmt_counter(c, BK):
    """Компактное представление кратностей."""
    if not c:
        return "{}"
    mx = max(c.values())
    if mx == 1:
        return "{" + ",".join(f"{j}×1" for j in sorted(c)) + "}"
    return "{" + ",".join(f"{j}×{c[j]}" for j in sorted(c)) + "}"


def histogram(c):
    if not c:
        return "{}"
    h = Counter(c.values())
    return "{" + ",".join(f"×{m}:{h[m]}" for m in sorted(h)) + "}"


def describe(P, b, T, k0, H, k, verbose_rows=False):
    BK = b ** k
    # фактический подсчёт циклических k-грамм периода 1/P
    digits = period_digits(P, b, T, H)
    grams = kgrams_of(digits, b, k)
    actual = Counter(grams)

    # формула через интервалы (префиксные суммы по индикатору H)
    mask = [0] * (P + 1)
    for r in H:
        mask[r] = 1
    prefix = [0] * (P + 1)
    for r in range(1, P + 1):
        prefix[r] = prefix[r - 1] + mask[r]
    formula = mult_interval(P, BK, mask, prefix)

    # полное слово Кристоффеля
    fw = full_word(P, BK)
    full = Counter({j: c for j, c in enumerate(fw) if c})

    # слова смежных классов
    reps = coset_reps(P, b, T, H)
    class_words = {}
    for g in reps:
        class_words[g] = mult_from_set(set(coset(g, P, b, T)), P, BK)

    # S14-обобщение: фактический спектр k-грамм дроби g/P совпадает со словом класса
    s14_ok = True
    for g in reps:
        cls = coset(g, P, b, T)
        digits_g = [(b * r) // P for r in cls]
        grams_g = Counter(kgrams_of(digits_g, b, k))
        if grams_g != class_words[g]:
            s14_ok = False

    # сумма слов классов == полное слово
    acc = Counter()
    for g in reps:
        acc.update(class_words[g])
    sum_ok = (acc == full)

    # зеркальная симметрия: W_{gH}(j) == W_{(-g)H}(BK-1-j)
    inv = {g: (P - g) % P for g in reps}
    mirror_ok = True
    for g in reps:
        h = inv[g] % P
        # представитель класса (-g)H — любой элемент; ищем его класс
        for gg in reps:
            if (gg * pow(b, 0, P)) % P in set(coset(h, P, b, T)):
                break
        wh = class_words[gg]
        wg = class_words[g]
        if not all(wg.get(j, 0) == wh.get(BK - 1 - j, 0) for j in range(BK)):
            mirror_ok = False

    # b^k >= P: все кратности 0/1, носители классов дизъюнктны
    distinct = len(actual)
    split_ok = None
    if BK >= P:
        split_ok = True
        supp = [False] * BK
        for j in full:
            supp[j] = True
        for g in reps:
            for j in class_words[g]:
                if not supp[j]:
                    split_ok = False
                supp[j] = False
        if any(supp):
            split_ok = False

    d = {
        'P': P, 'b': b, 'T': T, 'k0': k0, 'k': k, 'BK': BK,
        'digits': digits, 'actual': actual, 'formula': formula,
        'full': full, 'reps': reps, 'class_words': class_words,
        'formula_ok': (formula == actual),
        'sum_ok': sum_ok, 's14_ok': s14_ok, 'mirror_ok': mirror_ok,
        'distinct': distinct, 'min': min(T, BK),
        'split_ok': split_ok,
    }
    return d


def md_table_rows(P, BK, actual, full, k0):
    """Строки полной таблицы j -> кратности (для небольших алфавитов)."""
    rows = []
    for j in range(BK):
        m = actual.get(j, 0)
        f = full.get(j, 0)
        rows.append((j, m, f, k0 * m, f - k0 * m))
    return rows


def class_types(class_words):
    """Группировка классов по типу слова."""
    types = {}
    for g, w in class_words.items():
        key = tuple(sorted(w.items()))
        types.setdefault(key, []).append(g)
    return types


def report_pair(f, P, b, T, k0, data_list):
    f.write(f"\n## Пара (P, b) = ({P}, {b}): T = {T}, k0 = {k0}, "
            f"H = {subgroup(P, b, T)}\n\n")
    f.write(f"Период 1/{P} в базе {b}: {data_list[0]['digits']}\n\n")
    for d in data_list:
        k = d['k']
        BK = d['BK']
        f.write(f"### k = {k}, b^k = {BK} ({'b^k >= P' if BK >= P else 'b^k < P'})\n\n")
        flags = []
        flags.append(("формула == факт", d['formula_ok']))
        flags.append(("сумма классов == полное слово", d['sum_ok']))
        flags.append(("S14: спектр n/P зависит только от класса", d['s14_ok']))
        flags.append(("зеркальная симметрия W_gH(j)=W_-gH(BK-1-j)", d['mirror_ok']))
        if BK >= P:
            flags.append(("b^k>=P: носители классов дизъюнктны, все mult<=1", bool(d['split_ok'])))
        f.write("Проверки: " + "; ".join(f"{'OK' if ok else 'FAIL'}: {name}" for name, ok in flags) + "\n\n")
        f.write(f"Фактический спектр k-грамм периода 1/{P}: "
                f"{fmt_counter(d['actual'], BK)}\n\n")
        f.write(f"Формула (интервалы): {fmt_counter(d['formula'], BK)}  "
                f"— {'СОВПАДАЕТ' if d['formula_ok'] else 'НЕ СОВПАДАЕТ!'}\n\n")
        f.write(f"Полное слово Кристоффеля наклона P/b^k = {P}/{BK}:\n"
                f"{fmt_counter(d['full'], BK)} (сумма = {sum(d['full'].values())} = P-1)\n\n")
        f.write(f"Сумма по {len(d['reps'])} = k0 смежным классам = полное слово"
                f"{' ✓' if d['sum_ok'] else ' ✗'};\n"
                f"базовое слово (класс H=1H) даёт {sum(d['actual'].values())} = T = (P-1)/k0 "
                f"— ровно 1/{k0} от полного слова (k0-кратность).\n\n")
        if BK <= 125:
            f.write("Таблица сравнения j -> кратности:\n\n")
            f.write("| j | mult_H(j) | mult_full(j) | k0·mult_H | Δ = full − k0·H |\n")
            f.write("|---:|---:|---:|---:|---:|\n")
            for j, m, ff, km, delta in md_table_rows(P, BK, d['actual'], d['full'], k0):
                f.write(f"| {j} | {m} | {ff} | {km} | {delta} |\n")
            f.write("\n")
        else:
            f.write(f"Гистограмма кратностей базового слова: {histogram(d['actual'])}; "
                    f"носитель: {fmt_counter(d['actual'], BK)}\n\n")
        f.write(f"Число различных k-грамм: {d['distinct']} "
                f"(min(T, b^k) = {d['min']}"
                f"{' — равенство (b^k >= P)' if BK >= P else ' — равенство min() НЕ обязано выполняться при b^k < P'})\n\n")
        types = class_types(d['class_words'])
        f.write(f"Слова k0 смежных классов (типы, представители g):\n\n")
        for key, gs in types.items():
            w = Counter(dict(key))
            f.write(f"- g ∈ {gs}: {fmt_counter(w, BK)}\n")
        f.write("\n")


def main():
    pairs = [(13, 5), (13, 10), (37, 10), (17, 2), (31, 3)]
    KMAX = 6
    all_data = {}
    for P, b in pairs:
        T = order_mod(P, b)
        k0 = (P - 1) // T
        H = subgroup(P, b, T)
        lst = []
        for k in range(1, KMAX + 1):
            lst.append(describe(P, b, T, k0, H, k))
        all_data[(P, b)] = (T, k0, H, lst)

    out = Path(__file__).parent / "M12_RESULTS.md"
    with open(out, "w", encoding="utf-8") as f:
        f.write("# M12 (A24 H-A8): кратности k-грамм периода n-th reptend — "
                "ограничение слова Кристоффеля на подгруппу ⟨b⟩\n\n")
        f.write("Дата: 2026-08-13. Скрипт: `ath/research/m12_kgrams_nth.py`. "
                "Все проверки — точные целочисленные.\n\n")
        f.write("""## 1. Обозначения
- P — простое, b — основание, gcd(b, P) = 1;
- T = ord_P(b), k0 = (P-1)/T (n-th reptend: T < P-1 ⟺ k0 > 1);
- H = ⟨b⟩ = {b^i mod P : i = 0..T-1} — циклическая подгруппа (Z/PZ)*;
- остатки периода 1/P: r_i = b^i mod P, i = 0..T-1 (r_0 = 1);
- цифры: d_i = floor(b·r_i / P); k-грамма на позиции i (циклическое окно):
  g_i = Σ_{s<k} d_{i+s}·b^{k-1-s} ∈ [0, b^k).

## 2. Теорема (точная формула)
Для каждого k ≥ 1 и каждой k-граммы j ∈ [0, b^k):

    mult(j) = #{ i ∈ [0,T) : g_i = j } = #{ r ∈ H : r ∈ [⌈jP/b^k⌉, ⌈(j+1)P/b^k⌉) }.

Иными словами: кратность k-граммы j равна числу элементов подгруппы H в
полуоткрытом интервале [⌈jP/b^k⌉, ⌈(j+1)P/b^k⌉) длины P/b^k. Это в точности
ограничение полного слова Кристоффеля наклона P/b^k на подгруппу H.

## 3. Доказательство
Индукцией по k из поразрядного тождества b·r = d·P + r' (r' = b·r mod P):

    b^k·r_i = P·(d_i b^{k-1} + d_{i+1} b^{k-2} + … + d_{i+k-1}) + r_{i+k}
            = P·g_i + r_{i+k},   r_{i+k} ∈ [0, P).

Так как gcd(b^k, P) = 1 и r ≤ P-1, число b^k·r/P никогда не целое, поэтому

    g_i = floor(b^k·r_i / P).

Следовательно, для фиксированного j:

    g_i = j  ⟺  j ≤ b^k·r_i/P < j+1  ⟺  jP/b^k ≤ r_i < (j+1)P/b^k
             ⟺  r_i ∈ [⌈jP/b^k⌉, ⌈(j+1)P/b^k⌉).

Поскольку отображение i ↦ r_i — биекция Z_T → H, получаем формулу. ∎

Предельный случай k0 = 1 (full reptend, H = все ненулевые остатки): формула
переходит в T22/S49.2:
    mult_full(j) = ⌈(j+1)P/b^k⌉ − ⌈jP/b^k⌉ − [j = 0]
(для простого P поправка [j = b^k−1, b^k | P] не возникает, т.к. b^k | P
невозможно при k ≥ 1, gcd(b,P)=1).

""")
        f.write("## 4. Численные проверки: 5 пар × k = 1..6\n\n")
        f.write("| (P,b) | T | k0 | период 1/P |\n|---|---|---|---|\n")
        for P, b in pairs:
            T, k0, H, lst = all_data[(P, b)]
            f.write(f"| ({P},{b}) | {T} | {k0} | {lst[0]['digits']} |\n")
        f.write("\n")
        for P, b in pairs:
            T, k0, H, lst = all_data[(P, b)]
            report_pair(f, P, b, T, k0, lst)

        f.write("""## 5. Сравнение с полным словом Кристоффеля (сводка)
Для каждой пары и каждого k полное слово (все P-1 остатков) совпадает с суммой
слов ровно k0 смежных классов. Базовое слово (класс H) имеет сумму
Σ_j mult(j) = T = (P-1)/k0, т.е. оно ровно в k0 раз «легче» полного слова —
k0-кратность базового слова. При b^k ≥ P кратности базового слова ∈ {0,1},
носитель разбивается на k0 дизъюнктных частей по классам, и все T k-грамм
периода различны (субсловная сложность = T).

## 6. Закономерности через смежные классы
1. **k0-кратность базового слова.** Пусть G = (Z/PZ)* = ⊔_{g∈G/H} gH
   (k0 смежных классов). Тогда для каждого j:
       mult_full(j) = Σ_{g∈G/H} W_{gH}(j),
       W_{gH}(j) = #{ x ∈ gH : x ∈ [⌈jP/b^k⌉, ⌈(j+1)P/b^k⌉) }.
   Базовое слово W_H — это ограничение полного слова на H; слово класса gH
   получается «растяжением наклона» в g раз:
       W_{gH}(j) = #{ r ∈ H : r ∈ [⌈jP/(b^k·g)⌉, ⌈(j+1)P/(b^k·g)⌉) }.
   Сумма по классу: Σ_j W_{gH}(j) = T для всех g.
2. **S14-обобщение.** W_{gH} — это в точности спектр k-грамм дроби g/P
   (числитель g), поэтому спектр зависит только от смежного класса g по ⟨b⟩
   (S14 для k = 1). Проверено для всех пар.
3. **Зеркальная симметрия.** r ↦ P−r — биекция gH → (−g)H, и
   floor(b^k(P−r)/P) = b^k−1 − floor(b^k·r/P). Поэтому
       W_{gH}(j) = W_{(−g)H}(b^k−1−j).
   Если −1 ∈ H (T чётно), то −gH = gH и слово каждого класса самозеркально:
   W_{gH}(j) = W_{gH}(b^k−1−j). Проверено во всех таблицах.
4. **b^k ≥ P.** Каждый интервал длины P/b^k ≤ 1 содержит не более одного
   остатка ⟹ все T k-грамм периода различны, mult ∈ {0,1}, носитель полного
   слова дизъюнктно разбивается на k0 носителей классов мощности T.
5. **Число различных k-грамм** ≤ min(T, b^k); равенство min(T, b^k)
   достигается всегда при b^k ≥ P, а при b^k < P может нарушаться
   (пример: (17,2), k=3: 6 < min(8,8) = 8; полный reptend покрывает всё —
   T21/S47).
6. **Предельный переход.** При k0 = 1 (31,3) формула воспроизводит T22 для
   full reptend: mult(j) = ⌈(j+1)P/b^k⌉ − ⌈jP/b^k⌉ − [j=0].

## 7. Массовая проверка (все n-th пары P ≤ 101, b ≤ 20, k ≤ 3, b^k ≤ 8000)
""")
    # --- массовая проверка ---
    def isprime(n):
        if n < 2:
            return False
        d = 2
        while d * d <= n:
            if n % d == 0:
                return False
            d += 1
        return True

    primes = [p for p in range(5, 102) if isprime(p)]
    n_checked = 0
    n_pairs = 0
    fails = []
    sum_fails = 0
    split_fails = 0
    min_violations = []
    for P in primes:
        for b in range(2, min(P, 21)):
            T = order_mod(P, b)
            if T in (0, P - 1):
                continue  # только настоящие n-th (k0 > 1)
            k0 = (P - 1) // T
            H = subgroup(P, b, T)
            mask = [0] * (P + 1)
            for r in H:
                mask[r] = 1
            prefix = [0] * (P + 1)
            for r in range(1, P + 1):
                prefix[r] = prefix[r - 1] + mask[r]
            for k in range(1, 4):
                BK = b ** k
                if BK > 8000:
                    continue
                n_checked += 1
                digits = period_digits(P, b, T, H)
                grams = Counter(kgrams_of(digits, b, k))
                formula = mult_interval(P, BK, mask, prefix)
                if formula != grams:
                    fails.append((P, b, k))
                reps = coset_reps(P, b, T, H)
                acc = Counter()
                for g in reps:
                    acc.update(mult_from_set(set(coset(g, P, b, T)), P, BK))
                fw = full_word(P, BK)
                full = Counter({j: c for j, c in enumerate(fw) if c})
                if acc != full:
                    sum_fails += 1
                if BK >= P:
                    ok = True
                    for v in grams.values():
                        if v > 1:
                            ok = False
                    if ok and len(grams) != T:
                        ok = False
                    if not ok:
                        split_fails += 1
                if BK < P and len(grams) > min(T, BK):
                    min_violations.append((P, b, k, len(grams), min(T, BK)))
        n_pairs += 1

    with open(out, "a", encoding="utf-8") as f:
        f.write(f"Проверено комбинаций (P,b,k): {n_checked}\n\n")
        f.write(f"- формула == фактический подсчёт k-грамм: "
                f"{'OK, 0 расхождений' if not fails else f'FAIL: {fails[:10]}'}\n")
        f.write(f"- сумма слов всех k0 классов == полное слово: "
                f"{'OK' if sum_fails == 0 else f'FAIL {sum_fails}'}\n")
        f.write(f"- при b^k >= P: mult ∈ {{0,1}}, все T грамм различны: "
                f"{'OK' if split_fails == 0 else f'FAIL {split_fails}'}\n")
        f.write(f"- при b^k < P случаев len(distinct) > min(T,b^k): "
                f"{len(min_violations)}"
                f"{'' if not min_violations else ' — ' + str(min_violations[:8])}\n\n")

    # --- stdout сводка ---
    print("=" * 78)
    print("M12: кратности k-грамм n-th reptend")
    print("=" * 78)
    for P, b in pairs:
        T, k0, H, lst = all_data[(P, b)]
        print(f"\n(P,b)=({P},{b})  T={T}  k0={k0}  период={lst[0]['digits']}")
        for d in lst:
            print(f"  k={d['k']:>1} BK={d['BK']:>7} {'b^k>=P' if d['BK'] >= P else 'b^k<P '}: "
                  f"mult_H={fmt_counter(d['actual'], d['BK'])}  "
                  f"full={fmt_counter(d['full'], d['BK'])}  "
                  f"formula={'OK' if d['formula_ok'] else 'FAIL'} "
                  f"sum={'OK' if d['sum_ok'] else 'FAIL'} "
                  f"s14={'OK' if d['s14_ok'] else 'FAIL'} "
                  f"mirror={'OK' if d['mirror_ok'] else 'FAIL'} "
                  f"distinct={d['distinct']}/{d['min']}")
    print(f"\nМассовая проверка: {n_checked} комбинаций, "
          f"formula-fails={len(fails)}, sum-fails={sum_fails}, "
          f"split-fails={split_fails}, min-violations={len(min_violations)}")
    print(f"\nПолный отчёт: {out}")


if __name__ == "__main__":
    main()
