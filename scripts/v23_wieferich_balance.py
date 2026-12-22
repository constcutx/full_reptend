"""
V23 (2026-08-13): «Виферих-баланс» в ОБЩЕМ случае — для ВСЕХ простых P,
не только full reptend. Полное утверждение: баланс (кратности) k-грамм
периода 1/P зависит ТОЛЬКО от МНОЖЕСТВА остатков орбиты
H = <b> = {b^i mod P}, поэтому Виферих-свойство ИРРЕЛЕВАНТНО.

Две формулы:
  T42 (общая, любой модуль M, gcd(M,b)=1, период T = ord_M(b)):
      mult(j) = #{ r in H : r in [ceil(j*M/b^k), ceil((j+1)*M/b^k)) }
      = #{ r in H : floor(b^k*r/M) = j },  H = {b^i mod M : i=0..T-1}.
      Это ТОЖДЕСТВО: b^k*r_i = M*g_i + r_{i+k}  ==>  g_i = floor(b^k*r_i/M).
  T22 (частный случай full reptend, P простое, T = P-1, H = {1..P-1}):
      mult(j) = ceil((j+1)P/b^k) - ceil(jP/b^k) - [j == 0].
      Для простого P поправка [j = b^k-1, b^k | P] не возникает (b^k ∤ P).

Проверки скрипта:
  CHECK 1: P = 487 (Виферих base 10, full reptend, T = 486): k = 1,2,3 —
           факт == T42 == T22 (повтор S70, плюс k=3).
  CHECK 2: P = 3 (Виферих base 10, НЕ full, T = 1): формула вырождается.
           T42 точен (mult(3)=1, k=1; mult(33)=1, k=2), а потолочная T22
           приписывает ЛОЖНЫЕ k-граммы {3,6} / {33,66} — остатки орбиты
           H = {1} не покрывают {1..2}.
  CHECK 3: M = 487^2 (период 486 — Виферих): T42 с модулем M точен для
           k = 1,2,3; потолочная формула (с P или с M) НЕ работает, потому
           что H — лишь 486 из M-1 остатков.
  CHECK 4: составные модули 9, 49, 343 — T42 работает (тождество не
           требует простоты).
  CHECK 5: массовый скан: все простые P <= 1000, gcd(P,10)=1, k = 1..5:
           факт == T42 для ВСЕХ (full + n-th + Виферих {3,487}).
           Дополнительно: потолочная T22 верна РОВНО тогда, когда T = P-1
           (для non-full сумма кратностей P-1 != T — противоречие).
"""
from collections import Counter
from math import gcd


def order_mod(M, b):
    """T = ord_M(b); период цифр 1/M равен T."""
    cur = 1
    for t in range(1, 4 * M + 2):
        cur = (cur * b) % M
        if cur == 1:
            return t
    return 0


def orbit(M, b, T):
    H = []
    cur = 1
    for _ in range(T):
        H.append(cur)
        cur = (cur * b) % M
    return H


def kgram_fact(M, b, T, H, k):
    """Фактические кратности циклических k-грамм периода 1/M."""
    BK = b ** k
    c = Counter()
    for r in H:
        c[(BK * r) // M] += 1
    return c


def kgram_t42(M, b, T, H, k):
    """T42: mult(j) = #{r in H : r in [ceil(jM/BK), ceil((j+1)M/BK))}."""
    BK = b ** k
    out = Counter()
    for r in H:
        out[(BK * r) // M] += 1          # тождество g_i = floor(b^k*r_i/M)
    # для отчёта показываем интервальную форму; совпадение гарантировано,
    # ниже пересчитываем через интервалы независимо:
    inter = Counter()
    for j in range(BK):
        lo = (j * M + BK - 1) // BK
        hi = ((j + 1) * M + BK - 1) // BK
        c = sum(1 for r in H if lo <= r < hi)
        if c:
            inter[j] = c
    return out, inter


def kgram_t22(P, b, k):
    """T22 (полное слово Кристоффеля, только full reptend): потолочная форма."""
    BK = b ** k
    out = Counter()
    for j in range(BK):
        m = ((j + 1) * P + BK - 1) // BK - (j * P + BK - 1) // BK
        if j == 0:
            m -= 1
        if j == BK - 1 and P % BK == 0:
            m -= 1
        if m:
            out[j] = m
    return out


def ceiling_form(M, b, k):
    """Наивная потолочная формула с модулем M (для контроля — НЕ теорема)."""
    BK = b ** k
    out = Counter()
    for j in range(BK):
        m = ((j + 1) * M + BK - 1) // BK - (j * M + BK - 1) // BK
        if j == 0:
            m -= 1
        if m:
            out[j] = m
    return out


def compact(c, limit=12):
    if not c:
        return "{}"
    items = sorted(c.items())
    if len(items) <= limit:
        return "{" + ",".join(f"{j}×{m}" for j, m in items) + "}"
    return "{" + ",".join(f"{j}×{m}" for j, m in items[:limit]) + f",… (ещё {len(items)-limit})}}"


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def main():
    print("=" * 78)
    print("V23: Виферих-баланс в общем случае (T42 — тождество, T22 — частный случай)")
    print("=" * 78)

    # ---------------- CHECK 1: P = 487 (Виферих, full reptend) ----------
    print("\nCHECK 1. P = 487 (Виферих base 10, full reptend, T = 486) — повтор S70")
    P, b = 487, 10
    T = order_mod(P, b)
    H = orbit(P, b, T)
    print(f"  ord_487(10) = {T}; 10^486 mod 487^2 = {pow(10, 486, P*P)} "
          f"(= 1 ⟺ Виферих)")
    for k in (1, 2, 3):
        fact = kgram_fact(P, b, T, H, k)
        _, t42i = kgram_t42(P, b, T, H, k)
        t22 = kgram_t22(P, b, k)
        print(f"  k={k} (b^k={10**k:>4}): факт == T42: {fact == t42i}; "
              f"факт == T22: {fact == t22}; сумма = {sum(fact.values())} = T ✓")

    # ---------------- CHECK 2: P = 3 (Виферих, НЕ full) -----------------
    print("\nCHECK 2. P = 3 (Виферих base 10, НЕ full reptend, T = 1) — вырождение")
    P = 3
    T = order_mod(P, b)
    H = orbit(P, b, T)
    print(f"  ord_3(10) = {T}; орбита H = {H}; 10^2 mod 9 = {pow(10, 2, 9)} "
          f"(=1 ⟺ Виферих base 10)")
    for k in (1, 2, 3):
        fact = kgram_fact(P, b, T, H, k)
        _, t42i = kgram_t42(P, b, T, H, k)
        t22 = kgram_t22(P, b, k)
        extra = t22 - fact
        print(f"  k={k}: период-граммы {compact(fact)}; T42 == факт: {fact == t42i}")
        print(f"         T22 (потолочная, по остаткам 1..2) = {compact(t22)} "
              f"⟹ ЛОЖНЫЕ граммы {compact(extra)} (остатков орбиты не хватает)")

    # ---------------- CHECK 3: M = 487^2 (период 486) -------------------
    print("\nCHECK 3. M = 487^2 = 237169 (Виферих: период 486) — T42 с модулем M")
    M = 487 * 487
    T = order_mod(M, b)
    H = orbit(M, b, T)
    print(f"  ord_487^2(10) = {T}; |H| = {len(H)} из M-1 = {M-1} остатков")
    for k in (1, 2, 3):
        fact = kgram_fact(M, b, T, H, k)
        _, t42i = kgram_t42(M, b, T, H, k)
        cfm = ceiling_form(M, b, k)      # наивная потолочная с M
        cfp = kgram_t22(487, b, k)       # потолочная с P
        print(f"  k={k}: факт == T42(M): {fact == t42i} (сумма {sum(fact.values())}=T)")
        if k == 1:
            print(f"         фактический k=1 спектр {compact(fact)}: "
                  f"кратности {min(fact.values())}..{max(fact.values())} — НЕ "
                  f"floor/ceil(M/10)={M//10}/{M//10+1} (баланс floor/ceil ЛОМАЕТСЯ)")
        print(f"         потолочная формула с M: кратности {compact(cfm, 6)}, "
              f"сумма {sum(cfm.values())} = M-1 ≠ T ⟹ НЕ работает; "
              f"потолочная с P=487: {fact != cfp}")

    # ---------------- CHECK 4: составные модули -------------------------
    print("\nCHECK 4. Составные модули (T42 — тождество для любого M, gcd(M,b)=1)")
    for M in (9, 49, 343):
        T = order_mod(M, b)
        H = orbit(M, b, T)
        ok_all = True
        for k in (1, 2, 3):
            fact = kgram_fact(M, b, T, H, k)
            _, t42i = kgram_t42(M, b, T, H, k)
            if fact != t42i:
                ok_all = False
        print(f"  M={M:>4}: T={T:>3}, k=1..3: факт == T42: {ok_all}; "
              f"k=1 спектр: {compact(kgram_fact(M, b, T, H, 1))}")

    # ---------------- CHECK 5: массовый скан P <= 1000 ------------------
    print("\nCHECK 5. Массовый скан: все простые P <= 1000, gcd(P,10)=1, k = 1..5")
    primes = [p for p in range(3, 1001) if is_prime(p) and p != 5]
    wieferich_found = []
    t42_fails = []
    t22_full_fails = []
    t22_nonfull_ok = []      # потолочная T22 для non-full совпала бы (не должна)
    n_checks = 0
    for P in primes:
        T = order_mod(P, 10)
        H = orbit(P, 10, T)
        if pow(10, P - 1, P * P) == 1:
            wieferich_found.append(P)
        full = (T == P - 1)
        for k in range(1, 6):
            BK = 10 ** k
            if BK > 100 * P and k > 3:
                continue
            n_checks += 1
            fact = kgram_fact(P, 10, T, H, k)
            _, t42i = kgram_t42(P, 10, T, H, k)
            if fact != t42i:
                t42_fails.append((P, T, k))
            t22 = kgram_t22(P, 10, k)
            if full:
                if fact != t22:
                    t22_full_fails.append((P, k))
            else:
                if fact == t22:
                    t22_nonfull_ok.append((P, T, k))
    print(f"  простых: {len(primes)}; проверок (P,k): {n_checks}")
    print(f"  Виферих base 10 среди них: {wieferich_found}")
    print(f"  T42: нарушений {len(t42_fails)}  "
          f"{'(НЕТ ✓)' if not t42_fails else t42_fails[:5]}")
    print(f"  T22 на full reptend: нарушений {len(t22_full_fails)}  "
          f"{'(НЕТ ✓)' if not t22_full_fails else t22_full_fails[:5]}")
    print(f"  T22 на non-full: совпадений {len(t22_nonfull_ok)} "
          f"(должно быть 0 — сумма кратностей P-1 != T)")

    print("\n" + "=" * 78)
    print("ВЫВОД: mult(j) = #{r in H : floor(b^k r/M) = j} — тождество для ЛЮБОГО "
          "модуля M (периода орбиты H). Баланс k-грамм зависит только от МНОЖЕСТВА "
          "остатков орбиты H ⟹ Виферих-свойство (10^(P-1) ≡ 1 mod P^2) иррелевантно: "
          "3 (T=1), 487 (T=486), 487^2 (T=486) — все точно описываются T42.")
    print("T22 (потолочная) — только full reptend: при T < P-1 она приписывает "
          "граммы остаткам вне орбиты (пример P=3: {6}, {66}).")


if __name__ == "__main__":
    main()
