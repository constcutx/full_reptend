"""midy_check_numeric.py — численная проверка теоремы Миди (классической и обобщённой).

Для будущей Lean-формализации (результаты: ath/docs/subtask_results/midy_check.md).

Содержание проверок (база b = 10, знаменатели — простые p):
  1. КЛАССИЧЕСКАЯ Миди (2 половины): для full reptend p (ord_p(10) = p−1, T = p−1 чётно)
     период 1/p разбивается на 2 части по T/2 цифр: A + B =? 10^{T/2} − 1.
  2. РАЗБИЕНИЕ на m частей (m = 3, 4, 6, m | T): сумма m блоков по T/m цифр
     КРАТНА 10^{T/m} − 1 (обобщённая Миди / Gupta–Sury; для простого p — теорема:
     Σ блоков ≡ a·(1+b^n+...+b^{(m−1)n})/p·(b^n−1) ≡ 0 mod (b^n−1)).
  3. ОБОБЩЕНИЕ на n-th рептенды (half-period p, A097443, k=2: T=(p−1)/2):
     для p ≡ 1 (mod 4) T чётно; для ВСЕХ числителей n = 1..p−1 проверяем
     A + B = 10^{T/2} − 1 для периода n/p.
     (Теоретически: ord_p(10)=T чётно ⟹ 10^{T/2} ≡ −1 (mod p) ⟹ остаток после T/2
     шагов деления равен p−n ⟹ цифры второй половины = 9-комплемент первой ⟹
     A+B = 10^{T/2}−1 для ЛЮБОГО n — класс числителя не важен. Проверяем!)
  4. БОНУС: то же (2 половины, все n) для k=3 (T=(p−1)/3) и k=4 (T=(p−1)/4)
     рептендов с чётным T; плюс «по-классовый» мультипликатор для m=3 блоков
     (half-period p): зависит ли q = Σблоков/(10^{T/3}−1) от класса n (QR/NQR).

Метод цифр периода: деление в столбик (long division); длина периода T = ord_p(10)
(вычисляется по p−1 и его простым делителям). Для периодов n/p используем
X = n·C, C = (10^T−1)/p (эквивалентность с делением в столбик ПРОВЕРЯЕТСЯ
ассертами для всех n при p < 1000 в проверяемых классах).

Запуск: python3.10 ath/research/midy_check_numeric.py
"""
from math import isqrt
from collections import Counter

B = 10


# --------------------------------------------------------------------------
# решето минимальных простых делителей + порядки + деление в столбик
# --------------------------------------------------------------------------

def make_spf(n):
    spf = list(range(n + 1))
    if n >= 0:
        spf[0] = 0
    if n >= 1:
        spf[1] = 1
    for i in range(2, isqrt(n) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def primes_upto(n, spf):
    return [i for i in range(2, n + 1) if spf[i] == i]


def distinct_factors(x, spf):
    out = []
    while x > 1:
        q = spf[x]
        out.append(q)
        while x % q == 0:
            x //= q
    return out


def ord10(p, spf):
    """ord_p(10) — длина периода 1/p (p простое, p не делит 10)."""
    d = p - 1
    for q in distinct_factors(p - 1, spf):
        while d % q == 0 and pow(10, d // q, p) == 1:
            d //= q
    return d


def long_division_digits(num, p, T):
    """Цифры периода num/p делением в столбик (T = ord_p(10) шагов)."""
    rem = num
    digs = []
    for _ in range(T):
        rem *= 10
        digs.append(rem // p)
        rem %= p
    assert rem == num, f"long division не вернулся: num={num} p={p} T={T}"
    return digs


def class_of(n, p, T):
    """Смежный класс n относительно ⟨10⟩ (порядка T) в (Z/p)×: 1 — если n ∈ ⟨10⟩."""
    return 1 if pow(n, T, p) == 1 else 2


def is_qr(n, p):
    """Квадратичный вычет (символ Лежандра +1)?"""
    return pow(n, (p - 1) // 2, p) == 1


# --------------------------------------------------------------------------
# проверки
# --------------------------------------------------------------------------

def check_classic_full(limit):
    """(1) Классическая Миди: 2 половины, full reptend p < limit."""
    spf = make_spf(limit)
    full = []
    viol = []
    for p in primes_upto(limit - 1, spf):
        if p == 2 or p == 5:
            continue
        T = ord10(p, spf)
        if T != p - 1:
            continue
        full.append(p)
        n = T // 2                      # T = p−1 чётно (p нечётно)
        C = (10 ** T - 1) // p
        A = C // 10 ** n
        Bk = C % 10 ** n
        if A + Bk != 10 ** n - 1:
            viol.append((p, A, Bk))
    return full, viol


def check_mblocks_full(limit, ms=(3, 4, 6)):
    """(2) Разбиение периода 1/p на m блоков по T/m цифр (full p), кратность."""
    spf = make_spf(limit)
    res = {m: dict(total=0, tested=0, viol=[],
                   mult=Counter()) for m in ms}
    for p in primes_upto(limit - 1, spf):
        if p == 2 or p == 5:
            continue
        T = ord10(p, spf)
        if T != p - 1:
            continue
        s = str((10 ** T - 1) // p).zfill(T)
        for m in ms:
            res[m]['total'] += 1
            if T % m:
                continue
            res[m]['tested'] += 1
            t = T // m
            parts = [int(s[i * t:(i + 1) * t]) for i in range(m)]
            S = sum(parts)
            d = 10 ** t - 1
            if S % d:
                res[m]['viol'].append((p, S, d))
            else:
                res[m]['mult'][S // d] += 1
    return res


def _half_parts(n, p, T, c_hi, c_lo, pow10n):
    """A, B — половины периода n/p (по T/2 цифр), через X = n·C без строк."""
    k = T // 2
    x_lo = (n * c_lo) % pow10n          # B = X mod 10^k
    carry = (n * c_lo - x_lo) // pow10n
    A = n * c_hi + carry                # A = X // 10^k
    return A, x_lo


def check_nth_all_n(limit, k, spf):
    """(3/4) k-й рептенд (T=(p−1)/k), T чётно: для всех n=1..p−1 проверка
    A + B = 10^{T/2} − 1 (период n/p). Возвращает статистику."""
    stats = dict(primes_even_T=0, primes_total=0, n_checked=0,
                 viol=[], n_viol_by_class=Counter(), p_viol=[])
    for p in primes_upto(limit - 1, spf):
        if p == 2 or p == 5:
            continue
        T = ord10(p, spf)
        if T * k != p - 1:
            continue
        stats['primes_total'] += 1
        if T % 2:
            continue                       # T нечётно — Миди-2 неприменим
        stats['primes_even_T'] += 1
        C = (10 ** T - 1) // p
        h = T // 2
        c_hi = C // 10 ** h
        c_lo = C % 10 ** h
        pow10h = 10 ** h
        target = pow10h - 1
        bad_p = 0
        for n in range(1, p):
            stats['n_checked'] += 1
            A, Bb = _half_parts(n, p, T, c_hi, c_lo, pow10h)
            if A + Bb != target:
                stats['viol'].append((p, n, A, Bb))
                stats['n_viol_by_class'][class_of(n, p, T)] += 1
                bad_p += 1
        if bad_p:
            stats['p_viol'].append((p, bad_p, p - 1))
    return stats


def check_half_m3_classes(limit):
    """Бонус: half-period p, m=3 блока: мультипликатор q блока по классам n."""
    spf = make_spf(limit)
    table = Counter()      # (class, q) -> count
    tested_p = 0
    for p in primes_upto(limit - 1, spf):
        if p == 2 or p == 5:
            continue
        T = ord10(p, spf)
        if 2 * T != p - 1 or T % 3:
            continue
        tested_p += 1
        C = (10 ** T - 1) // p
        t = T // 3
        pow10t = 10 ** t
        d = pow10t - 1
        for n in range(1, p):
            X = n * C
            b2 = X // pow10t // pow10t   # блок 0 (левые t цифр)
            b1 = (X // pow10t) % pow10t
            b0 = X % pow10t
            S = b0 + b1 + b2
            assert S % d == 0, (p, n, S)
            q = S // d
            table[(class_of(n, p, T), q)] += 1
    return tested_p, table


# --------------------------------------------------------------------------
# эквивалентность X = n·C и деления в столбик (для p<1000, все n)
# --------------------------------------------------------------------------

def verify_nC_against_long_division(classes, limit=1000):
    """Для p < limit классов classes: период n/p по X=n·C == делению в столбик."""
    spf = make_spf(limit)
    ok = True
    pairs = 0
    for p in primes_upto(limit - 1, spf):
        if p == 2 or p == 5:
            continue
        T = ord10(p, spf)
        if any(T * k == p - 1 for k in classes):
            C = (10 ** T - 1) // p
            for n in range(1, p):
                digs = long_division_digits(n, p, T)
                val = int(''.join(map(str, digs))) if digs else 0
                # период n/p как T-значное число = n·C
                if val != n * C:
                    ok = False
                    print(f"  MISMATCH: p={p} k-класс n={n}: "
                          f"long={val} nC={n * C}")
                pairs += 1
    return ok, pairs


def main():
    L = 10000

    # --- самопроверка метода: период через деление в столбик == n·C ----------
    ok, pairs = verify_nC_against_long_division((1, 2, 3, 4))
    print(f"[method] деление в столбик == n*C для k=1..4, p<1000, всех n: "
          f"{'OK' if ok else 'FAIL'} ({pairs} пар)")

    # --- (1) классическая Миди, full p < 10000 -------------------------------
    full, viol1 = check_classic_full(L)
    print(f"\n[1] Классическая Миди (2 половины), full reptend p < {L}:")
    print(f"    full p: {len(full)}; нарушений A+B != 10^(T/2)-1: {len(viol1)}")
    if viol1:
        print("    нарушители:", viol1[:10])
    # примеры
    for p in (7, 19):
        T = ord10(p, make_spf(p + 1))
        s = str((10 ** T - 1) // p).zfill(T)
        h = T // 2
        print(f"    пример p={p}: период {s} -> "
              f"{int(s[:h])}+{int(s[h:])}={int(s[:h]) + int(s[h:])} "
              f"= 10^{h}-1={'1' * h}")

    # --- (2) m блоков, full p < 2000 ------------------------------------------
    res2 = check_mblocks_full(2000)
    print(f"\n[2] Разбиение на m блоков (m=3,4,6), full p < 2000 "
          f"(m | T = p−1):")
    for m in (3, 4, 6):
        r = res2[m]
        print(f"    m={m}: full p в диапазоне: {r['total']}, "
              f"с m|T: {r['tested']}, нарушений кратности: {len(r['viol'])}")
        if r['viol']:
            print("      нарушители:", r['viol'][:5])
        print(f"      распределение мультипликатора q = Σ/(10^(T/m)-1): "
              f"{dict(sorted(r['mult'].items()))}")

    # --- (3) half-period (k=2, A097443) p < 10000: все n ---------------------
    spf = make_spf(L)
    st2 = check_nth_all_n(L, 2, spf)
    print(f"\n[3] Half-period (k=2, T=(p-1)/2) p < {L}:")
    print(f"    half p всего: {st2['primes_total']}, с чётным T "
          f"(p≡1 mod 4): {st2['primes_even_T']}")
    print(f"    проверено пар (p, n): {st2['n_checked']}; "
          f"нарушений A+B != 10^(T/2)-1: {len(st2['viol'])}")
    print(f"    нарушений по классам n (1=⟨10⟩=QR, 2=NQR): "
          f"{dict(st2['n_viol_by_class'])}")
    if st2['p_viol']:
        print("    p с нарушениями:", st2['p_viol'][:10])
    # список проверенных p для отчёта
    ev = [p for p in primes_upto(L - 1, spf)
          if p not in (2, 5) and ord10(p, spf) * 2 == p - 1
          and ord10(p, spf) % 2 == 0]
    print(f"    half p ≡1 mod 4 (T чётно), список: {ev}")

    # --- (4) k=3 и k=4 рептенды (бонус), p < 10000: все n --------------------
    for k in (3, 4):
        st = check_nth_all_n(L, k, spf)
        print(f"\n[4+] k={k}-й рептенд (T=(p-1)/{k}) p < {L}:")
        print(f"    p всего: {st['primes_total']}, с чётным T: "
              f"{st['primes_even_T']}")
        print(f"    проверено пар (p, n): {st['n_checked']}; нарушений: "
              f"{len(st['viol'])}; по классам: {dict(st['n_viol_by_class'])}")

    # --- бонус: m=3 блоки, half-period: мультипликатор по классам -------------
    tested_p, tab = check_half_m3_classes(2000)
    print(f"\n[бонус] half-period p<2000 с 3|T: {tested_p} p; "
          f"мультипликатор q=Σ3блоков/(10^(T/3)-1) по классам n:")
    label = {1: "1 (QR=⟨10⟩)", 2: "2 (NQR)"}
    for (cl, q), c in sorted(tab.items()):
        print(f"    класс {label[cl]}: q={q}: {c}")

    # итоги
    print("\nИТОГИ:")
    print(f"  full p < 10000: {len(full)}, классическая Миди нарушений: {len(viol1)}")
    print(f"  half (k=2) с T чётным, p < 10000: пар (p,n) {st2['n_checked']}, "
          f"нарушений {len(st2['viol'])}")


if __name__ == '__main__':
    main()
