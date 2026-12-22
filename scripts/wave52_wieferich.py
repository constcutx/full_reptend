"""Волна 52, часть (1): Weiferich-слой.

Lyons 2016, Th 1.18 (обобщение на базу b): пусть l = per(1/p) = ord_p(b),
b^(p-1) - 1 = p^tau * s, p не делит s. Тогда per(1/p^k) = l * p^(max(0,k-tau)).
Замечание Lyons: v_p(b^(p-1)-1) = v_p(b^l-1).

Задачи:
  (а) таблицы b^(p-1) == 1 (mod p^2) для баз b = 2..30, p < 10^6: все Weiferich-пары;
  (б) для найденных пар: tau, l, примитивность b mod p; проверка формулы Th 1.18
      для k = 1,2,3 (прямое вычисление порядка mod p^k);
  контроль: степенные семейства (4,8,16 ~ 2; 9,27 ~ 3; 25 ~ 5), не-Виферих-базлайн,
  сверка с внутренними данными (b=2: 1093,3511; b=10: 3,487).

Запуск: python3 ath/research/wave52_wieferich.py   (только вывод в stdout, git не используется)
"""
import time

L = 10 ** 6


def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
        i += 1
    return [i for i in range(n + 1) if s[i]]


def factor(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f.append(n)
    return f


def vp_int(x, p):
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


def tau_exact(b, p, kmax=8):
    """v_p(b^(p-1)-1) точно, если tau < kmax; иначе вернуть kmax (>=)."""
    for K in range(3, kmax + 1):
        r = pow(b, p - 1, p ** K)
        if r != 1:
            return vp_int(r - 1, p)
    return kmax


def ord_p(b, p):
    l = p - 1
    for q in factor(p - 1):
        while l % q == 0 and pow(b, l // q, p) == 1:
            l //= q
    return l


def ord_mod_pk(b, p, k, l):
    """Точный ord_{p^k}(b) (l = ord_p(b)): минимальный l*p^j, j=0..k."""
    pk = p ** k
    t = l
    while pow(b, t, pk) != 1:
        t *= p
    return t


def period_longdiv(b, n):
    """Период 1/n в позиционной базе b (по остаткам деления в столбик)."""
    seen = {}
    r = 1 % n
    k = 0
    while r not in seen:
        seen[r] = k
        r = (r * b) % n
        k += 1
    return k - seen[r]


def main():
    t0 = time.time()
    primes = sieve(L)
    bases = list(range(2, 31))
    found = {}
    ntest = 0
    for b in bases:
        lst = []
        for p in primes:
            if b % p == 0:
                continue
            ntest += 1
            if pow(b, p - 1, p * p) == 1:
                lst.append(p)
        found[b] = lst
    dt = time.time() - t0
    print("=" * 78)
    print("(1a) WEIFERICH-ПАРЫ (b,p): b^(p-1) == 1 (mod p^2), базы 2..30, p < 10^6")
    print("=" * 78)
    print(f"Проверок pow(b,p-1,p^2): {ntest}; время: {dt:.1f} c")
    total = sum(len(v) for v in found.values())
    print(f"Всего пар: {total}")
    for b in bases:
        print(f"  b={b:2d}: {found[b] if found[b] else '—'}")

    print()
    print("=" * 78)
    print("(1б) ДЕТАЛИ ПАР: tau, l=ord_p(b), примитивность, периоды 1/p^k (Th 1.18)")
    print("=" * 78)
    print("Формат: b, p, tau=v_p(b^(p-1)-1), l=ord_p(b), prim=(l==p-1),")
    print("        per2=ord_{p^2}(b) прямо [теор. l*p^max(0,2-tau)], per3 аналогично")
    bad = 0
    for b in bases:
        for p in found[b]:
            l = ord_p(b, p)
            tau = tau_exact(b, p)
            tau_l = tau_exact_exp(b, p, l)  # контроль замечания Lyons: tau по l
            prim = (l == p - 1)
            per1 = l
            per2 = ord_mod_pk(b, p, 2, l)
            per3 = ord_mod_pk(b, p, 3, l)
            th2 = l * p ** max(0, 2 - tau)
            th3 = l * p ** max(0, 3 - tau)
            ok = (per1 == l) and (per2 == th2) and (per3 == th3) and (tau_l == tau)
            if not ok:
                bad += 1
            print(f"  b={b:2d} p={p:8d} tau={tau} l={l:8d} prim={str(prim):5s} "
                  f"per2={per2:10d} [{th2:10d}] per3={per3:11d} [{th3:11d}] "
                  f"tau(l)={tau_l} {'OK' if ok else 'FAIL'}")
    print(f"Нарушений формулы Th 1.18: {bad}")

    print()
    print("=" * 78)
    print("(1в) КОНТРОЛЬ: степенные семейства и не-Виферих-базлайн")
    print("=" * 78)
    for child, parent in [(4, 2), (8, 2), (16, 2), (9, 3), (27, 3), (25, 5)]:
        same = found[child] == found[parent]
        print(f"  b={child} vs b={parent}: sets_equal={same} "
              f"{'' if same else 'child=' + str(found[child])}")

    # не-Виферих p: tau=1, per(1/p^2) = l*p; контроль на p<2000, b=2..5
    n_nw = 0
    bad_nw = 0
    for p in primes:
        if p >= 2000:
            break
        for b in (2, 3, 4, 5):
            if b % p == 0:
                continue
            n_nw += 1
            l = ord_p(b, p)
            r2 = pow(b, l, p * p)
            if r2 == 1:  # неожиданно Виферих
                continue
            bad_nw += 0 if pow(b, l * p, p * p) == 1 else 1
    print(f"  Не-Виферих базлайн (p<2000, b=2..5): проверок {n_nw}, "
          f"нарушений per2=l*p: {bad_nw}")

    print()
    print("=" * 78)
    print("(1г) СВЕРКА С ВНУТРЕННИМИ ДАННЫМИ И ЗНАМЕНИТЫЕ СЛУЧАИ")
    print("=" * 78)
    print(f"  b=2  : {found[2]}  (ожидалось [1093, 3511] из explore_wieferich_m5) "
          f"{'OK' if found[2] == [1093, 3511] else 'DIFF'}")
    print(f"  b=10 : {found[10]}  (ожидалось [3, 487] из m14_fr_wieferich) "
          f"{'OK' if found[10] == [3, 487] else 'DIFF'}")
    print("  Знаменитый пример Lyons b=10, p=487: 10^486 == 1 (mod 487^2) "
          f"{pow(10, 486, 487 * 487) == 1}; per(1/487^2)= {ord_mod_pk(10, 487, 2, 486)} "
          f"(= l = p-1 = 486, НЕ p(p-1)=237168)")
    print("  Не-Виферих пример b=10, p=7 (full reptend): per(1/7)=6; "
          f"per(1/49)={ord_mod_pk(10, 7, 2, 6)} = 6*7 (степень p добавляется)")
    print()
    print("=" * 78)
    print("(1д) ПРЯМАЯ ПРОВЕРКА ПЕРИОДА 1/n ДЕЛЕНИЕМ В СТОЛБИК (позиционная база b)")
    print("=" * 78)
    cases = [
        (10, 487 * 487, 486, "b=10, p=487 (Виферих, tau=2): per(1/p^2)=l=486"),
        (10, 487 ** 3, 486 * 487,
         "b=10, p=487, k=3: l*p^(3-2)=486*487=236682"),
        (10, 7 * 7, 6 * 7, "b=10, p=7 (не-Виферих, tau=1): per(1/p^2)=l*p=42"),
        (10, 3 ** 2, 1, "b=10, p=3, k=2: per(1/9)=1=l (tau=2)"),
        (10, 3 ** 5, 27, "b=10, p=3, k=5: per(1/3^5)=l*p^(5-2)=27"),
        (2, 1093 * 1093, 364, "b=2, p=1093 (Виферих): per(1/p^2)=l=364"),
        (2, 7 * 7, 3 * 7, "b=2, p=7 (не-Виферих): per(1/49 в базе 2)=21"),
        (3, 11 * 11, 5, "b=3, p=11 (Виферих, tau=2): per(1/121 в базе 3)=5"),
        (8, 9, 2, "b=8, p=3 (p|e=3): per(1/9 в базе 8)=2"),
    ]
    bad_ld = 0
    for b, n, exp, txt in cases:
        got = period_longdiv(b, n)
        ok = got == exp
        bad_ld += 0 if ok else 1
        print(f"  {txt}: got={got} exp={exp} {'OK' if ok else 'FAIL'}")
    print()
    print(f"ИТОГ (1): время {time.time() - t0:.1f} c, пар {total}, "
          f"нарушений формулы {bad}, не-Виферих-контроль {bad_nw}, "
          f"деление-в-столбик {bad_ld}")
# вспомогательная функция для контроля замечания Lyons (tau по l)
def tau_by_exp(b, p, e, kmax=8):
    for K in range(3, kmax + 1):
        r = pow(b, e, p ** K)
        if r != 1:
            return vp_int(r - 1, p)
    return kmax


def tau_exact_exp(b, p, l, kmax=8):
    return tau_by_exp(b, p, l, kmax)


if __name__ == "__main__":
    main()
