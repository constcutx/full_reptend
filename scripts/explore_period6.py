"""
Research v14 (COMPACT): все знаменатели с периодом РОВНО 6 в base 10.

ord_D(10) = 6  <=>  D | 10^6 - 1 = 999999 И ord_D(10) = 6.
999999 = 3^3 * 7 * 11 * 13 * 37; простые с периодом 6: {7, 13}.

ВАЖНО: вывод специально компактный (лимит ~10k токенов):
только сводные таблицы и итоги. НИКАКОГО перечисления всех proper
периодов и наборов цифр для больших D (это и раздувало вывод).

Задачи:
  V14.1. Полный список D (простые + составные) с периодом 6.
  V14.2. Сводка по каждому D: разложение, спектр 1/D, #unique proper
         периодов, #наборов цифр, метка "спектр 1/7".
  V14.3. D со спектром 1/7 {1,2,4,5,7,8}.
  V14.4. 24-е D (по возрастанию) и D с ровно 24 unique периодами.
  V14.5. Вариации простых 7 и 13: все n/P, спектры, Midy, reversed-пары.
  V14.6. 9-симметрия наборов (d => 9-d) — один итоговый флаг.
  V14.7. Гистограмма числа unique периодов по D.
"""
import math
from collections import Counter


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def all_divisors(n):
    divs = [1]
    for p, e in factorize(n).items():
        pe = 1
        new = []
        for _ in range(e + 1):
            for d in divs:
                new.append(d * pe)
            pe *= p
        divs = new
    return sorted(divs)


def order_mod(n, b):
    m = n
    phi = n
    d = 2
    while d * d <= m:
        if m % d == 0:
            phi -= phi // d
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        phi -= phi // m
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def period_digits(num, den, base):
    """Цифры периода дроби num/den в базе base (list[int])."""
    seen = {}
    r = num % den
    pos = 0
    while r not in seen:
        seen[r] = pos
        r = (r * base) % den
        pos += 1
    start = seen[r]
    L = pos - start
    r = num % den
    for _ in range(start):
        r = (r * base) % den
    out = []
    for _ in range(L):
        r *= base
        out.append(r // den)
        r %= den
    return out


def rev_tuple(p):
    return tuple(reversed(p))


def rotations(p):
    return {tuple(p[s:] + p[:s]) for s in range(len(p))}


def proper_unique_periods(D, B):
    """Считает unique proper периоды (по ротациям) для D. Без печати."""
    uniq = {}
    for n in range(1, D):
        if math.gcd(n, D) != 1:
            continue
        p = tuple(period_digits(n, D, B))
        uniq.setdefault(p, n)
    return uniq


def main():
    B = 10
    R = B ** 6 - 1                                  # 999999
    SPEC17 = frozenset([1, 2, 4, 5, 7, 8])          # набор цифр 1/7 = 142857

    ds = [D for D in all_divisors(R)
          if D > 1 and math.gcd(D, B) == 1 and order_mod(D, B) == 6]

    print(f"999999 = {factorize(R)} | D с ord=6: {len(ds)} | "
          f"простые: {[D for D in ds if len(factorize(D)) == 1]}")

    # ---- V14.1/2/3: сводная таблица (компактно) ----
    print(f"\n{'#':>3} {'D':>7} {'разложение':<18} {'1/D':<10} {'#uniq':>5} {'#sets':>5}  1/7")
    hits17 = []
    uniq_by_D = {}
    for idx, D in enumerate(ds, 1):
        fac = factorize(D)
        fac_s = '*'.join(f"{p}^{e}" if e > 1 else str(p)
                         for p, e in sorted(fac.items()))
        digs = period_digits(1, D, B)
        uniq = proper_unique_periods(D, B)
        uniq_by_D[D] = uniq
        sets = {frozenset(p) for p in uniq}
        is17 = frozenset(digs) == SPEC17
        if is17:
            hits17.append(D)
        print(f"{idx:>3} {D:>7} {fac_s:<18} {''.join(map(str, digs)):<10} "
              f"{len(uniq):>5} {len(sets):>5}  {'*' if is17 else ''}")

    # ---- V14.3: список D со спектром 1/7 ----
    print(f"\nD со спектром 1/7 {sorted(SPEC17)} (s = 999999/D): "
          + ", ".join(f"{D}(s={R // D})" for D in hits17))

    # ---- V14.4: 24-е D и D с 24 unique периодами ----
    print(f"\n24-е D (по возрастанию): D = {ds[23]}")
    d24 = [D for D, u in uniq_by_D.items() if len(u) == 24]
    print(f"D с ровно 24 unique периодами: {d24}")

    # ---- V14.5: вариации простых 7 и 13 (все n/P) ----
    print("\nВариации простых с периодом 6 (Midy: полусумма = 999):")
    for P in (7, 13):
        per = {}
        for n in range(1, P):
            digs = period_digits(n, P, B)
            per[tuple(digs)] = n
            h = ''.join(map(str, digs))
            m = int(h[:3]) + int(h[3:]) == 999
            print(f"  {n}/{P} = 0.({h})  набор {sorted(set(digs))}  Midy={'OK' if m else 'NO'}")
        pairs = []
        for p, n in per.items():
            r = rev_tuple(p)
            if r in per and r != p and r not in rotations(p) and p <= r:
                pairs.append((n, per[r], ''.join(map(str, p))))
        print(f"  P={P}: нетривиальные reversed-пары: {pairs if pairs else 'нет'}")

    # ---- V14.6: 9-симметрия (один флаг) ----
    sym = all(all((9 - d) in set(p) for d in p)
              for u in uniq_by_D.values() for p in u)
    print(f"\n9-симметрия всех proper периодов (d => 9-d): {sym}")

    # ---- V14.7: гистограмма ----
    hist = Counter(len(u) for u in uniq_by_D.values())
    print(f"Гистограмма #unique периодов по D: {dict(sorted(hist.items()))}")


if __name__ == "__main__":
    main()
