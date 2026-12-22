"""
DR3 (2026-08-13): следствия теоремы T55.

T55 (S83, проверена 31/31): для периода 1/P в базе b с остатками
    r_i = b^i mod P  (i = 0..T-1, T = ord_P(b), r_T = r_0)
и цифрами (длинное деление: b·r_i = P·d_i + r_{i+1}):
    d_i ≡ P⁻¹·(r_i − r_{i+1})  (mod b−1)   при gcd(P, b−1) = 1.

СОДЕРЖАНИЕ ЭТОГО ФАЙЛА (результаты DR3):

(1) ПРОДОЛЖЕНИЕ T55 НА n-th REPTEND (T < P−1) — доказательство.
    Лемма A: P·d_i ≡ r_i − r_{i+1} (mod b−1) — ТОЖДЕСТВО для ВСЕХ i, без
    ограничений на gcd(P, b−1); верно и для n-th reptend, и для любого
    модуля. Доказательство: b·r_i = P·d_i + r_{i+1} (деление с остатком),
    редукция mod (b−1): b ≡ 1 ⟹ r_i ≡ P·d_i + r_{i+1}. ∎
    Вырождение при g = gcd(P, b−1) > 1: конгруэнция P·x ≡ Δ (mod b−1)
    разрешима ⟺ g | Δ (для наших Δ = r_i − r_{i+1} это выполняется
    АВТОМАТИЧЕСКИ в силу тождества), и решение единственно только
    mod (b−1)/g:
        d_i ≡ (P/g)⁻¹·( (r_i − r_{i+1})/g )  (mod (b−1)/g).
    Цифра d_i ∈ [0, b−1] восстанавливается по классу mod (b−1)/g НЕ
    однозначно: каждый класс x ∈ [1, (b−1)/g − 1] содержит ровно g цифр
    {x + j·(b−1)/g}, а класс 0 содержит g+1 цифр {j·(b−1)/g, j=0..g} ⊇ {b−1}.
    Даже при g = 1 есть цифровая неоднозначность: класс 0 mod (b−1) ↔
    цифры {0, b−1}; разрешается условиями r_i < P/b (d_i = 0) и
    r_i ≥ P − P/b (d_i = b−1); для c ∈ [1, b−2]: d_i = c ⟺
    cP/b ≤ r_i < (c+1)P/b — интервалы Кристоффеля (связь с T22).

(2) СЛЕДСТВИЕ (сумма цифр, телескоп) — новое доказательство
    «цифровой корень = b−1»:
        Σ_{i=0}^{T-1} P·d_i ≡ Σ (r_i − r_{i+1}) = r_0 − r_T = 0 (mod b−1)
        ⟹ Σ d_i ≡ 0 (mod (b−1)/g)  всегда;
        при g = 1: Σ d_i ≡ 0 (mod b−1) — цифровой корень периода = b−1.
    Доказательство НЕ использует ни full reptend, ни точное значение суммы
    (T4), а только периодичность остатков r_T = r_0. Для full reptend и
    b = 10: циклическое число делится на 9 (цифровой корень 9). При g > 1
    цифровой корень может быть ≠ b−1: P=3, b=10: 1/3 = 0.(3), Σd = 3 ≢ 0
    (mod 9), но ≡ 0 (mod 3 = (b−1)/g) ✓. Точное значение суммы даёт T4
    (сильнее: Σd = (b−1)/P·Σ⟨b⟩ = (P−1)(b−1)/2 для full reptend).

(3) СЛЕДСТВИЕ (набор цифр = образ разностного отображения). Определим
        σ(r) = ( r − (b·r mod P) ) mod (b−1)   ∈ Z/(b−1),  r ∈ Z_P*;
        Δ(r) = ( r − (b·r mod P) ) mod P = ((1−b)·r) mod P  ∈ Z_P*  — ПЕРЕСТАНОВКА
               Z_P* (умножение на 1−b; корректно, т.к. при g = gcd(P, b−1) = 1
               выполнено b ≢ 1 (mod P)).
    Тогда {σ(r_i) : i=0..T-1} = P·{d_i} mod (b−1) (мультимножества). Для full
    reptend {r_i} = Z_P* ⟹ образ σ(Z_P*) = P·(набор цифр) mod (b−1); при g = 1:
    набор цифр mod (b−1) = P⁻¹·σ(Z_P*). Пример (7,10): σ(Z_7*) = {7,1,5,2,8,4},
    набор цифр = 4·σ = {1,4,2,8,5,7} mod 9.
    Связь σ ↔ Δ: r − (b·r mod P) = Δ(r) − ε·P, ε = [r < (b·r mod P)] ∈ {0,1},
    ⟹ σ(r) ≡ Δ(r) − ε·P (mod b−1).

(4) ГИПОТЕЗА о циклах (проверена и УТОЧНЕНА). Циклы графа ×b (S48.2) =
    смежные классы Z_P* по ⟨b⟩: k = (P−1)/T циклов длины T. Циклы разностной
    перестановки Δ = смежные классы по ⟨1−b⟩: (P−1)/ord_P(1−b) циклов длины
    ord_P(1−b). ТОЧНАЯ СВЯЗЬ:
      (a) 1−b ∈ ⟨b⟩ ⟺ каждый цикл Δ лежит внутри некоторого цикла ×b
          (цикл ×b разбивается на T/ord_P(1−b) подциклов Δ; при
          ord_P(1−b) = T множества циклов СОВПАДАЮТ);
      (b) 1−b ∉ ⟨b⟩ ⟹ цикл Δ пронизывает ровно |⟨b, 1−b⟩|/T циклов ×b.
      (c) σ — метка ребра r → b·r mod P графа ×b: вдоль цикла ×b длины T
          стоят метки σ(r_i) = P·d_i; сумма меток ≡ 0 (mod b−1) (телескоп (2));
          граф переходов ЦИФР (S48.1) = образ графа ×b под ребёрной меткой
          σ, умноженной на P⁻¹ mod (b−1) — «циклы σ ↔ циклы ×b» в точной форме.
    Примеры (b = 10):
      P=7:  1−b ≡ 5, ord=6 ⟹ Δ-цикл = ×b-цикл (1 цикл длины 6);
      P=13: 1−b ≡ 4 = 10⁵ ∈ ⟨10⟩, ord(4)=6=T ⟹ циклы Δ = циклы ×b (2 цикла по 6);
      P=17: 1−b ≡ 8 = 10¹⁴, ord(8)=8 ⟹ 2 Δ-цикла длины 8 ВНУТРИ одного
            ×b-цикла длины 16;
      P=19: 2b−1 = 19 = P ⟹ 1−b ≡ b ⟹ Δ = ×b (1 цикл длины 18);
      P=11: 1−b ≡ 2 ∉ ⟨10⟩ = {1,10} ⟹ Δ-цикл (длины 10) пронизывает все
            5 циклов ×b длины 2.

ЧИСЛЕННЫЕ ПРОВЕРКИ СКРИПТА:
  CHECK 1: все простые P ≤ 100, базы 2 ≤ b ≤ 50 (≈1200 пар, включая
           gcd(P, b−1) > 1): тождество леммы A, обратная формула (g=1),
           формула mod (b−1)/g (g>1), разрешимость g | Δ, телескоп суммы,
           интервалы Кристоффеля — 0 нарушений.
  CHECK 2: образ σ|_H = P·{d_i} (мультимножества) — 0 нарушений.
  CHECK 3: гипотеза (4a): «1−b ∈ ⟨b⟩ ⟺ Δ-циклы ⊆ ×b-циклы» — 0 нарушений;
           число циклов Δ = (P−1)/ord_P(1−b) — 0 нарушений.
  CHECK 4: цифровой корень = b−1 при g=1 (и НЕ обязан быть при g>1) —
           примеры вырождения (3,10), (3,7), (7,8).
  ТАБЛИЦЫ: главная для P = 7, 11, 13, 17, 19 (base 10) — цифры, разности,
           P·d mod 9, суммы, циклы ×b и Δ; дополнительная — P ≤ 50.
"""
from collections import Counter
from math import gcd


# ----------------------------------------------------------------------
# базовые объекты
# ----------------------------------------------------------------------
def order_mod(P, b):
    """T = ord_P(b); период цифр 1/P равен T. Требуется gcd(P, b) = 1."""
    cur = 1
    for t in range(1, P):
        cur = (cur * b) % P
        if cur == 1:
            return t
    return P - 1


def orbit(P, b, T):
    """Остатки r_i = b^i mod P, i = 0..T-1."""
    H = []
    cur = 1
    for _ in range(T):
        H.append(cur)
        cur = (cur * b) % P
    return H


def digits_from_remainders(P, b, H):
    """Цифры d_i = floor(b·r_i / P) и следующие остатки r_{i+1} = b·r_i mod P."""
    ds, rs = [], []
    for r in H:
        br = b * r
        ds.append(br // P)
        rs.append(br % P)
    return ds, rs


def inv_mod(a, m):
    """Обратный элемент по модулю m (gcd(a, m) = 1)."""
    return pow(a, -1, m)


def cycles_of_perm(perm):
    """Цикловое разложение перестановки perm (dict x -> perm[x]), каждый цикл
    нормализован с минимального элемента."""
    seen, out = set(), []
    for x in perm:
        if x in seen:
            continue
        cyc = []
        y = x
        while y not in seen:
            seen.add(y)
            cyc.append(y)
            y = perm[y]
        i = cyc.index(min(cyc))
        out.append(cyc[i:] + cyc[:i])
    return out


def subgroup_closure(P, gens):
    """Подгруппа Z_P*, порождённая множеством gens (замыкание)."""
    S = {1}
    while True:
        new = set(S)
        for x in S:
            for g in gens:
                new.add((x * g) % P)
        if new == S:
            return S
        S = new


def sigma(P, b, r):
    """σ(r) = (r − (b·r mod P)) mod (b−1) — метка ребра r → b·r mod P."""
    return (r - (b * r) % P) % (b - 1)


# ----------------------------------------------------------------------
# CHECK 1: массовая проверка леммы A, обращения, суммы, интервалов
# ----------------------------------------------------------------------
def check_mass(primes, bmax):
    stats = Counter()
    fails = {"identity": [], "inverse_g1": [], "mod_m_g1": [], "div_g": [],
             "tele_sum": [], "tele_g1": [], "christoffel": []}
    examples_g1 = []
    n_pairs = n_pairs_g1 = n_pairs_gbig = 0
    for P in primes:
        for b in range(2, bmax + 1):
            if b % P == 0:
                continue
            T = order_mod(P, b)
            H = orbit(P, b, T)
            ds, rs = digits_from_remainders(P, b, H)
            m = b - 1
            g = gcd(P, m)
            stats[f"g={g}"] += 1
            n_pairs += 1
            if g == 1:
                n_pairs_g1 += 1
                Pinv = inv_mod(P, m)
            else:
                n_pairs_gbig += 1
                Pinvg = inv_mod(P // g, m // g)
            ssum = 0
            for i in range(T):
                d, ri, rip = ds[i], H[i], rs[i]
                Delta = ri - rip
                ssum += d
                # лемма A — тождество без условий
                if (P * d - Delta) % m != 0:
                    fails["identity"].append((P, b, T, i, d, ri, rip))
                # разрешимость g | Delta
                if Delta % g != 0:
                    fails["div_g"].append((P, b, T, i))
                if g == 1:
                    # обратная формула T55
                    if (d - Pinv * Delta) % m != 0:
                        fails["inverse_g1"].append((P, b, T, i))
                else:
                    # вырожденная форма: d известна только mod (b−1)/g
                    if (d - Pinvg * (Delta // g)) % (m // g) != 0:
                        fails["mod_m_g1"].append((P, b, T, i))
                # интервалы Кристоффеля (разрешение неоднозначности 0 / b−1)
                ok = True
                if d == 0:
                    ok = (b * ri < P)
                elif d == b - 1:
                    ok = (b * ri >= (b - 1) * P)
                else:
                    ok = (d * P <= b * ri < (d + 1) * P)
                if not ok:
                    fails["christoffel"].append((P, b, T, i, d, ri))
            # телескоп суммы: Σd ≡ 0 (mod (b−1)/g) ВСЕГДА; mod (b−1) при g=1
            if ssum % (m // g) != 0:
                fails["tele_sum"].append((P, b, T, ssum))
            if g == 1 and ssum % m != 0:
                fails["tele_g1"].append((P, b, T, ssum))
            if g == 1 and len(examples_g1) < 3 and T > 2:
                examples_g1.append((P, b, T, ssum))
    return (n_pairs, n_pairs_g1, n_pairs_gbig, stats, fails, examples_g1)


# ----------------------------------------------------------------------
# CHECK 2/3: образ σ, циклы Δ и их связь с графом ×b
# ----------------------------------------------------------------------
def check_sigma_and_cycles(primes, bmax):
    fails = {"image": [], "cycles_count": [], "embedding": [], "nvisited": []}
    n_degen = 0
    for P in primes:
        for b in range(2, bmax + 1):
            if b % P == 0:
                continue
            T = order_mod(P, b)
            H = orbit(P, b, T)
            ds, rs = digits_from_remainders(P, b, H)
            m = b - 1
            # CHECK 2: образ σ|_H = P·{d_i} mod (b−1) (мультимножества)
            img = sorted(sigma(P, b, r) for r in H)
            pd = sorted((P * d) % m for d in ds)
            if img != pd:
                fails["image"].append((P, b, T))
            # циклы ×b и Δ = умножение на (1−b) на ВСЁМ Z_P*
            c = (1 - b) % P
            if c == 0:          # b ≡ 1 (mod P): Δ вырождена (нулевое отображение)
                n_degen += 1
                continue
            perm_b = {r: (b * r) % P for r in range(1, P)}
            perm_D = {r: (c * r) % P for r in range(1, P)}
            cyc_b = cycles_of_perm(perm_b)
            cyc_D = cycles_of_perm(perm_D)
            # CHECK 3: число циклов Δ = (P−1)/ord_P(1−b); циклов ×b = (P−1)/T
            ord_c = order_mod(P, c)
            if len(cyc_D) != (P - 1) // ord_c or len(cyc_b) != (P - 1) // T:
                fails["cycles_count"].append((P, b, T, ord_c))
            inH = (c in H)
            for cyc in cyc_D:
                s = set(cyc)
                inside = any(s <= set(cb) for cb in cyc_b)
                if inside != inH:
                    fails["embedding"].append((P, b, T, ord_c))
            # число ×b-циклов, пересекаемых циклом Δ(1) = ⟨1−b⟩: |⟨b,1−b⟩|/T
            subgrp = subgroup_closure(P, [b % P, c])
            nvis = len(subgrp) // T
            orb_c = {(c ** j) % P for j in range(P - 1)}
            visited = sum(1 for cb in cyc_b if set(cb) & orb_c)
            if visited != nvis:
                fails["nvisited"].append((P, b, T, visited, nvis))
    return fails, n_degen


# ----------------------------------------------------------------------
# ТАБЛИЦЫ
# ----------------------------------------------------------------------
def perm_to_str(cycs):
    if len(cycs) == 1:
        return "(" + " ".join(map(str, cycs[0])) + ")"
    return "  ".join("(" + " ".join(map(str, c)) + ")" for c in cycs)


def main_table(P, b=10):
    """Главная таблица для одного P (base 10): всё из задачи (3)."""
    T = order_mod(P, b)
    H = orbit(P, b, T)
    ds, rs = digits_from_remainders(P, b, H)
    m = b - 1
    g = gcd(P, m)
    Pinv = inv_mod(P, m) if g == 1 else None
    c = (1 - b) % P
    ord_c = order_mod(P, c)
    perm_b = {r: (b * r) % P for r in range(1, P)}
    perm_D = {r: (c * r) % P for r in range(1, P)}
    cyc_b = cycles_of_perm(perm_b)
    cyc_D = cycles_of_perm(perm_D)
    print(f"\n{'─' * 78}")
    print(f"P = {P}, b = {b}, T = ord = {T}, k = (P−1)/T = {(P-1)//T}, "
          f"g = gcd(P, b−1) = {g}, P⁻¹ mod 9 = {Pinv}, 1−b ≡ {c} (mod P), "
          f"ord_P(1−b) = {ord_c}")
    print(f"период 1/{P}      = {''.join(map(str, ds))}")
    print("  i | r_i | r_{i+1} | r_i−r_{i+1} | mod 9 | P·d_i mod 9 | d_i")
    for i in range(T):
        d, ri, rip = ds[i], H[i], rs[i]
        Delta = ri - rip
        print(f"{i:3d} | {ri:3d} | {rip:5d} | {Delta:8d} | {Delta % m:5d} | "
              f"{(P * d) % m:9d} | {d:3d}")
    ssum = sum(ds)
    print(f"Σ d_i = {ssum};  Σ d_i mod 9 = {ssum % m}  "
          f"(≡ P⁻¹·(r_0 − r_T) = 0 — телескоп ✓)")
    img = sorted(sigma(P, b, r) for r in H)
    print(f"образ σ на H  = {img}")
    print(f"P·{ds} mod 9  = {sorted((P * d) % m for d in ds)}   "
          f"(равенство — CHECK 2)")
    print(f"циклы графа ×b  ({len(cyc_b)} шт, длина {T}): {perm_to_str(cyc_b)}")
    print(f"циклы перестановки Δ = ×(1−b)  ({len(cyc_D)} шт, длина {ord_c}): "
          f"{perm_to_str(cyc_D)}")
    inH = c in H
    print(f"1−b ∈ ⟨b⟩ ?  {inH}   ⟹ циклы Δ ⊆ циклы ×b: "
          f"{'ДА (вложение)' if inH else 'НЕТ (Δ пронизывает циклы ×b)'}")
    return dict(P=P, b=b, T=T, k=(P - 1) // T, g=g, Pinv=Pinv, c=c, ord_c=ord_c,
                ds=ds, H=H, cyc_b=cyc_b, cyc_D=cyc_D, inH=inH)


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


# ----------------------------------------------------------------------
# main
# ----------------------------------------------------------------------
def main():
    print("=" * 78)
    print("DR3: T55-следствия — цифры ≡ P⁻¹·(разности остатков) mod (b−1)")
    print("=" * 78)

    # ---- (1)+(2) массовая проверка -------------------------------------
    primes = [p for p in range(2, 101) if is_prime(p)]
    bmax = 50
    print(f"\nCHECK 1. Все простые P ≤ 100, базы b ≤ {bmax} "
          f"(пары с b ≡ 0 mod P пропущены):")
    n_pairs, n_g1, n_gbig, stats, fails, examples = check_mass(primes, bmax)
    print(f"  пар: {n_pairs}  (g = gcd(P, b−1) = 1: {n_g1};  g > 1: {n_gbig})")
    print(f"  распределение по g (топ): "
          f"{dict(sorted(stats.items(), key=lambda kv: -kv[1])[:6])}")
    allok = True
    for name, lst in fails.items():
        print(f"  {name:>12}: нарушений {len(lst)}"
              f"{'' if not lst else '  ' + str(lst[:5])}")
        allok = allok and not lst
    print("  ВЫВОД: лемма A (P·d_i ≡ r_i − r_{i+1} mod b−1) — тождество для "
          "ВСЕХ i и ВСЕХ пар, включая g > 1 и n-th reptend: "
          f"{'0 нарушений ✓' if allok else 'ЕСТЬ НАРУШЕНИЯ ✗'}")
    print(f"  примеры g=1 (T>1): (P,b,T,Σd) = {examples} — все Σd ≡ 0 mod (b−1) ✓")

    # ---- (3)+(4) образ σ и циклы ---------------------------------------
    print("\nCHECK 2/3. Образ σ|_H = P·{d_i} mod (b−1); циклы Δ ↔ циклы ×b:")
    fails2, n_degen = check_sigma_and_cycles(primes, bmax)
    for name, lst in fails2.items():
        print(f"  {name:>12}: нарушений {len(lst)}"
              f"{'' if not lst else '  ' + str(lst[:5])}")
    ok2 = all(not lst for lst in fails2.values())
    print(f"  (пар с b ≡ 1 mod P — вырождение Δ в нулевое отображение, "
          f"пропущено: {n_degen})")
    print(f"  ВЫВОД: {'0 нарушений ✓' if ok2 else 'ЕСТЬ НАРУШЕНИЯ ✗'}"
          f" — образ σ на орбите = набор цифр (×P mod b−1); "
          f"циклы Δ = ×(1−b); «1−b ∈ ⟨b⟩ ⟺ вложение циклов» подтверждено; "
          f"число посещаемых циклов = |⟨b,1−b⟩|/T.")

    # ---- вырождение при g > 1 ------------------------------------------
    print("\nCHECK 4. Вырождение при g = gcd(P, b−1) > 1 (цифра восстанавливается")
    print("только mod (b−1)/g; цифровой корень может быть ≠ b−1):")
    for P, b in [(3, 10), (3, 7), (7, 8), (3, 4), (11, 12)]:
        T = order_mod(P, b)
        H = orbit(P, b, T)
        ds, rs = digits_from_remainders(P, b, H)
        m = b - 1
        g = gcd(P, m)
        ssum = sum(ds)
        print(f"  P={P:2d}, b={b:2d}: g={g}, период = {''.join(map(str, ds))}, "
              f"T={T}, Σd={ssum}: mod (b−1)={ssum % m} "
              f"(≠ 0 — корень не b−1), mod (b−1)/g={ssum % (m // g)} = 0 ✓; "
              f"цифры класса 0 mod (b−1)/g: "
              f"{[j * (m // g) for j in range(g + 1)]}")

    # ---- главная таблица P = 7, 11, 13, 17, 19 -------------------------
    print("\n" + "=" * 78)
    print("ГЛАВНАЯ ТАБЛИЦА (задача DR3): P = 7, 11, 13, 17, 19, base 10")
    print("=" * 78)
    rows = []
    for P in (7, 11, 13, 17, 19):
        rows.append(main_table(P, 10))

    # сводная строка
    print(f"\n{'─' * 78}")
    print(f"{'P':>3} | {'T':>3} | {'k':>2} | {'1−b':>4} | ord(1−b) | "
          f"{'циклы ×b':>10} | {'циклы Δ':>16} | 1−b∈⟨b⟩ | соотношение")
    for r in rows:
        cb = f"{len(r['cyc_b'])}×{r['T']}"
        cd = f"{len(r['cyc_D'])}×{r['ord_c']}"
        if r['c'] == 10:
            rel = "Δ = ×b (2b ≡ 1 mod P)"
        elif r['ord_c'] == r['T']:
            rel = "Δ-циклы = ×b-циклы"
        elif r['inH']:
            rel = "Δ ⊆ ×b (вложение)"
        else:
            rel = "Δ пронизывает циклы ×b"
        print(f"{r['P']:>3} | {r['T']:>3} | {r['k']:>2} | {r['c']:>4} | "
              f"{r['ord_c']:>7} | {cb:>10} | {cd:>16} | {str(r['inH']):>6} | {rel}")

    # ---- дополнительная таблица: цикловые структуры для малых P --------
    print(f"\n{'─' * 78}")
    print("ДОП. ТАБЛИЦА: цикловые структуры ×b и Δ = ×(1−b) для простых P ≤ 50, "
          "base 10 (связь с графом переходов S48.2)")
    print(f"{'P':>3} | {'T':>3} | {'k':>2} | 1−b mod P | ord | циклы ×b | "
          f"{'циклы Δ':>12} | 1−b∈⟨b⟩ | классов посещает Δ")
    for P in [p for p in range(3, 50) if is_prime(p)]:
        if gcd(P, 10) != 1:          # P=5: b ≡ 0 (mod P) — конечная дробь
            continue
        T = order_mod(P, 10)
        H = orbit(P, 10, T)
        c = (1 - 10) % P
        if c == 0:
            print(f"{P:>3} | {T:>3} | {(P-1)//T:>2} | {'0 (вырожд.)':>11} |  -  | "
                  f"{(P-1)//T}×{T:>2} | {'—':>12} |  -  | —")
            continue
        ord_c = order_mod(P, c)
        cyc_b = cycles_of_perm({r: (10 * r) % P for r in range(1, P)})
        cyc_D = cycles_of_perm({r: (c * r) % P for r in range(1, P)})
        subgrp = subgroup_closure(P, [10 % P, c])
        nvis = len(subgrp) // T
        inH = c in H
        print(f"{P:>3} | {T:>3} | {(P-1)//T:>2} | {c:>9} | {ord_c:>3} | "
              f"{len(cyc_b)}×{T:>2} | {len(cyc_D)}×{ord_c:>2} | "
              f"{str(inH):>7} | {nvis}")

    print("\n" + "=" * 78)
    print("ИТОГ DR3. (1) T55 верна для ВСЕХ i при любом T = ord_P(b) "
          "(n-th reptend")
    print("включительно): P·d_i ≡ r_i − r_{i+1} (mod b−1) — тождество; при g =")
    print("gcd(P, b−1) > 1 цифра определяется только mod (b−1)/g. (2) Телескоп")
    print("Σd_i ≡ P⁻¹(r_0 − r_T) ≡ 0 (mod b−1) — НОВОЕ доказательство «цифровой")
    print("корень = b−1» (для b=10: делимость циклического числа на 9), без full")
    print("reptend и без T4. (3) Набор цифр mod (b−1) = P⁻¹·σ(Z_P*) для full")
    print("reptend, σ(r) = (r − b·r mod P) mod (b−1). (4) Разностная перестановка")
    print("Δ = ×(1−b): её циклы = смежные классы по ⟨1−b⟩; 1−b ∈ ⟨b⟩ ⟺ циклы Δ")
    print("лежат внутри циклов графа ×b (S48.2); σ — ребёрная метка графа ×b,")
    print("граф цифр (S48.1) = её P⁻¹-образ.")
    print()
    print("ОТВЕТ НА ГИПОТЕЗУ (4) — уточнённая форма. «Образ σ = набор цифр»: верно")
    print("с множителем P: σ|_H = P·{d_i} (mod b−1) — ТОЧНО (для full reptend H =")
    print("Z_P* и σ(Z_P*) = P·набор цифр; для n-th reptend σ(Z_P*) шире: это")
    print("объединение P·(наборов цифр всех числителей m/P)). «Циклы σ ↔ циклы ×b»:")
    print("в точной форме — вложение Δ-циклов в ×b-циклы ⟺ 1−b ∈ ⟨b⟩ (ord(1−b)|T");
    print("и совпадение Δ = ×b ⟺ P | 2b−1 (пример P=19, b=10: 1−b ≡ b mod P);")
    print("при 1−b ∉ ⟨b⟩ цикл Δ пронизывает |⟨b,1−b⟩|/T циклов ×b (P=11: 5 из 5).")


if __name__ == "__main__":
    main()
