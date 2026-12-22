#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
M13 (P53 RG-7): ord_P(b) vs период Пизано pi(P) для корней x^2 - x - 1 и x^2 + x - 1 (mod P).

ГИПОТЕЗА: для простого P и b с  b^2 - b - 1 == 0 (mod P)  или  b^2 + b - 1 == 0 (mod P):
    ord_P(b) = pi(P)  или  pi(P)/2   (P != 5;  для P = 5:  ord_5(b) = 4 = pi(5)/5).

Матрица Фибоначчи Q = [[1,1],[1,0]]: Q^n = [[F_{n+1}, F_n],[F_n, F_{n-1}]],
собственные значения fi, psi = 1 - fi = -fi^{-1} (fi*psi = -1).
Корни x^2 - x - 1: {fi, psi};  корни x^2 + x - 1: {-fi, -psi} = {fi^{-1}, psi^{-1}}.

Проверка: все простые P <= 10^4 (1229 простых). Результат в m13_pisano_ord.txt.
"""
import time
import os

LIMIT = 10 ** 4
DEADLINE = 28.0  # deadline-контроль (соглашение проекта)
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "m13_pisano_ord.txt")


def primes_upto(n):
    if n < 2:
        return []
    sieve = bytearray(b'\x01') * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            start = i * i
            step = i
            sieve[start::step] = b'\x00' * (((n - start) // step) + 1)
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def pisano(p):
    """Период Пизано: наименьшее n >= 1 с (F_{n+1}, F_n) == (1, 0) (mod p)."""
    a, b = 1, 0  # (F_1, F_0)
    n = 0
    while True:
        n += 1
        a, b = (a + b) % p, a  # (F_{n+1}, F_n)
        if a == 1 and b == 0:
            return n


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            c = 0
            while n % d == 0:
                n //= d
                c += 1
            f[d] = c
        d += 1
    if n > 1:
        f[n] = 1
    return f


def order(b, p):
    """ord_p(b) через факторизацию p-1."""
    n = p - 1
    res = n
    for q in factor(n):
        while res % q == 0 and pow(b, res // q, p) == 1:
            res //= q
    return res


def sqrt_mod(a, p):
    """Один из корней x^2 == a (mod p), p нечётное простое, (a/p) = 1. Tonelli-Shanks."""
    a %= p
    if a == 0:
        return 0
    if p % 4 == 3:
        r = pow(a, (p + 1) // 4, p)
        return r if (r * r - a) % p == 0 else p - r
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def main():
    ps = primes_upto(LIMIT)
    total = len(ps)
    lines = []
    lines.append(f"# M13: ord_P(b) vs pi(P) для b^2 +- b - 1 == 0 (mod P), простые P <= {LIMIT}")
    lines.append("# P  P%5  pi(P)  корни(x^2-x-1):(b:ord)  корни(x^2+x-1):(b:ord)  d=ord(fi)  случай")

    n_pm1 = n_pm2 = 0  # P ≡ ±1 mod 5 / ±2 mod 5
    pairs = ord_pi = ord_half = ord_other = 0
    other_rows = []
    case_0mod4 = case_2mod4 = 0
    minus_both = minus_mixed = plus_both = plus_mixed = 0
    d_odd = d_2mod4 = d_0mod4 = 0
    set_S = []      # {P: ∃b, ord_P(b) = pi(P)}
    C0, C2 = [], []  # P ≡ ±1 mod 5: pi ≡ 0 mod 4 / pi ≡ 2 mod 4
    errors = []
    pm1_list = []
    wall_ok = wall_ok2 = 0

    for p in ps:
        if time.time() - T0 > DEADLINE:
            print("!! DEADLINE at p =", p)
            lines.append("# !! DEADLINE")
            break
        pi = pisano(p)
        r_minus = [x for x in range(p) if (x * x - x - 1) % p == 0]
        r_plus = [x for x in range(p) if (x * x + x - 1) % p == 0]

        if p == 5:
            # ramified: дискриминант 5 ≡ 0 (mod 5); двойные корни 3 и 2
            for b in sorted(set(r_minus + r_plus)):
                o = order(b, p)
                pairs += 1
                if o == pi:
                    ord_pi += 1
                elif o == pi // 2:
                    ord_half += 1
                else:
                    ord_other += 1
                    other_rows.append((p, b, o, pi))
            lines.append(f"5  0  20  [3:{order(3,5)}]  [2:{order(2,5)}]  -  P=5 (ramified, ord = pi/5)")
            continue

        if p % 5 in (1, 4):
            if not r_minus:
                errors.append((p, "p ≡ ±1 mod 5, но нет корней"))
                continue
            n_pm1 += 1
            pm1_list.append(p)
            if len(r_minus) != 2 or len(r_plus) != 2:
                errors.append((p, "не ровно 2 корня", r_minus, r_plus))
                continue
            # структурная проверка: корни = {fi, psi}, {-fi, -psi} с fi = (1+√5)/2
            s = sqrt_mod(5, p)
            inv2 = (p + 1) // 2
            fi = (1 + s) * inv2 % p
            psi = (1 - s) * inv2 % p
            if set(r_minus) != {fi, psi}:
                errors.append((p, "корни x^2-x-1 != {fi, psi}", r_minus, {fi, psi}))
            if set(r_plus) != {(-fi) % p, (-psi) % p}:
                errors.append((p, "корни x^2+x-1 != {-fi, -psi}", r_plus, {(-fi) % p, (-psi) % p}))
            d = order(fi, p)
            dpsi = order(psi, p)
            # ключевое тождество матричного доказательства: pi = lcm(ord fi, ord psi)
            lcm_d = d * dpsi // math_gcd(d, dpsi)
            if lcm_d != pi:
                errors.append((p, "pi != lcm(ord fi, ord psi)", pi, lcm_d, d, dpsi))
            if pi % 4 == 0:
                case_0mod4 += 1
                C0.append(p)
            elif pi % 4 == 2:
                case_2mod4 += 1
                C2.append(p)
            else:
                errors.append((p, "pi нечётно/не 0,2 mod 4", pi))
            if d % 4 == 0:
                d_0mod4 += 1
            elif d % 4 == 2:
                d_2mod4 += 1
            else:
                d_odd += 1
            ords = {
                'fi': d, 'psi': dpsi,
                'mfi': order((-fi) % p, p), 'mpsi': order((-psi) % p, p),
            }
            # проверка таблицы случаев (теорема):
            if d % 2 == 1:
                pred = {'fi': d, 'psi': 2 * d, 'mfi': 2 * d, 'mpsi': d}
            elif d % 4 == 2:
                pred = {'fi': d, 'psi': d // 2, 'mfi': d // 2, 'mpsi': d}
            else:
                pred = {'fi': d, 'psi': d, 'mfi': d, 'mpsi': d}
            if ords != pred:
                errors.append((p, "таблица порядков не совпала", ords, pred, d, pi))
            # основная гипотеза: все порядки ∈ {pi, pi/2}
            allords = list(ords.values())
            for o in allords:
                pairs += 1
                if o == pi:
                    ord_pi += 1
                elif o == pi // 2:
                    ord_half += 1
                else:
                    ord_other += 1
                    other_rows.append((p, 'root', o, pi))
            if pi in allords:
                set_S.append(p)
            ominus = sorted(orders_of(r_minus, p))
            oplus = sorted(orders_of(r_plus, p))
            if set(ominus) == {pi}:
                minus_both += 1
            elif set(ominus) == {pi, pi // 2}:
                minus_mixed += 1
            else:
                errors.append((p, "минус-случай не распознан", ominus, pi))
            if set(oplus) == {pi}:
                plus_both += 1
            elif set(oplus) == {pi, pi // 2}:
                plus_mixed += 1
            else:
                errors.append((p, "плюс-случай не распознан", oplus, pi))
            if pi and (p - 1) % pi == 0:
                wall_ok += 1
            else:
                errors.append((p, "pi ∤ p-1", pi))
            dcase = "d_odd" if d % 2 == 1 else ("d_2mod4" if d % 4 == 2 else "d_0mod4")
            lines.append(
                f"{p}  {p % 5}  {pi}  [{','.join(f'{b}:{order(b,p)}' for b in sorted(r_minus))}]  "
                f"[{','.join(f'{b}:{order(b,p)}' for b in sorted(r_plus))}]  d={d}  {dcase}  pi%4={pi % 4}"
            )
        elif p % 5 in (2, 3):
            n_pm2 += 1
            if r_minus or r_plus:
                errors.append((p, "p ≡ ±2 mod 5, но корни есть", r_minus, r_plus))
            # Wall: pi | 2(p+1); дополнительно pi ≡ 0 (mod 4) и pi ∤ p-1 (лемма отчёта)
            if (2 * (p + 1)) % pi == 0 and pi % 4 == 0 and (p - 1) % pi != 0:
                wall_ok2 += 1
            else:
                errors.append((p, "p ≡ ±2 mod 5: нарушено pi|2(p+1), 4|pi или pi∤p-1", pi, p))
        else:
            errors.append((p, "непокрытый класс", p % 5))
        # глобальная проверка: pi | p-1  ⟺  p ≡ ±1 mod 5  (для всех простых p <= LIMIT)
        if ((p - 1) % pi == 0) != (p % 5 in (1, 4)):
            errors.append((p, "эквивалентность pi|p-1 <-> p ≡ ±1 mod 5 нарушена", pi))

    # ---------- сводка ----------
    print(f"Простых <= {LIMIT}: {total}")
    print(f"P ≡ ±1 mod 5 (корни есть): {n_pm1}   P ≡ ±2 mod 5 (корней нет): {n_pm2}   P=5: 1")
    print(f"Сумма классов: {n_pm1 + n_pm2 + 1} (должно быть {total})")
    print()
    print(f"Всего пар (P, b) с b^2 ± b - 1 ≡ 0: {pairs}")
    print(f"  ord = pi(P)    : {ord_pi}")
    print(f"  ord = pi(P)/2  : {ord_half}")
    print(f"  другое         : {ord_other}  {other_rows}")
    print()
    print(f"P ≡ ±1 mod 5:  pi ≡ 0 (mod 4) [все 4 корня имеют порядок pi]: {case_0mod4}")
    print(f"               pi ≡ 2 (mod 4) [ровно 2 корня порядка pi]:     {case_2mod4}")
    print(f"d = ord(fi): нечётное {d_odd},  2 mod 4: {d_2mod4},  0 mod 4: {d_0mod4}")
    print()
    print(f"Уравнение x^2-x-1: P, где ОБА корня имеют ord=pi: {minus_both},  P с {{pi, pi/2}}: {minus_mixed}")
    print(f"Уравнение x^2+x-1: P, где ОБА корня имеют ord=pi: {plus_both},  P с {{pi, pi/2}}: {plus_mixed}")
    print()
    print(f"Проверка pi | p-1 (P ≡ ±1 mod 5): {wall_ok}/{n_pm1}")
    print(f"Проверка pi | 2(p+1), 4 | pi, pi ∤ p-1 (P ≡ ±2 mod 5): {wall_ok2}/{n_pm2}")
    print()
    print("ОШИБКИ:", errors if errors else "нет")
    print()
    # ручные примеры
    for P in (89, 11, 109):
        if P <= LIMIT:
            pi = pisano(P)
            rm = [x for x in range(P) if (x * x - x - 1) % P == 0]
            rp = [x for x in range(P) if (x * x + x - 1) % P == 0]
            print(f"Пример P={P}: pi={pi}; корни x^2-x-1: {[(b, order(b, P)) for b in rm]}; "
                  f"корни x^2+x-1: {[(b, order(b, P)) for b in rp]}")
    # OEIS-кандидат S = {P: ∃b, ord_P(b) = pi(P)} = {P: pi(P) | P-1}
    A045468_like = [p for p in ps if p % 5 in (1, 4)]
    S_all = [p for p in ps if (p - 1) % pisano(p) == 0]
    print()
    print(f"|S (корни: ∃b, ord=pi)| = {len(set_S)}, |{{P ≡ ±1 mod 5}}| = {len(A045468_like)}, "
          f"совпадение: {set(set_S) == set(A045468_like)}")
    print(f"|{{P: pi | P-1}} (∃b с ord=pi вообще)| = {len(S_all)}, "
          f"совпадение с {{P ≡ ±1 mod 5}}: {set(S_all) == set(A045468_like)}")
    print("S (первые 30):", set_S[:30])
    print()
    print(f"C0 = {{P ≡ ±1 mod 5: pi ≡ 0 mod 4}} (все 4 корня порядка pi): {len(C0)} шт.")
    print("C0 (первые 40):", C0[:40])
    print(f"C2 = {{P ≡ ±1 mod 5: pi ≡ 2 mod 4}} (2 корня порядка pi): {len(C2)} шт.")
    print("C2 (первые 40):", C2[:40])
    print()
    print("C0 (все):", C0)
    print("C2 (все):", C2)

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
        f.write("\n# C0 (pi ≡ 0 mod 4): " + ",".join(map(str, C0)) + "\n")
        f.write("# C2 (pi ≡ 2 mod 4): " + ",".join(map(str, C2)) + "\n")


def math_gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def orders_of(roots, p):
    return [order(b, p) for b in roots]


if __name__ == "__main__":
    main()
