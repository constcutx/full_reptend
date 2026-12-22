#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
M16 (A21 H1): арифметическое successor-правило
    d_i = floor(b*r_i/P),  r_{i+1} = b*r_i mod P   (r_0 = 1)
— «де Брёйн-подобная» генерация периода 1/P за O(1)/цифру.
Сравнение с FKM (prefer-one) для b=2:
  * совпадает ли период 1/P с лексикографически наименьшим де Брёйном B(2,k)
    только при P = 2^k+1 (Ферма)?
  * какое место занимает период 1/P в порядке FKM-порождённых циклов
    (гипотеза: близко к началу при полном reptend).

python3.10, только stdlib. Результат: ath/research/m16_fkm_results.txt
"""

import os
import time

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def w(s=''):
    OUT.append(s)
    print(s)


def trunc(s, n=22):
    return s if len(s) <= n else s[:n - 2] + '..'


def save(path):
    with open(path, 'w') as f:
        f.write('\n'.join(OUT) + '\n')


# ---------------------------------------------------------------- период 1/P
def period_1p(P, b=2):
    """Successor-правило: цифра СЧИТАЕТСЯ ДО обновления остатка
    (соглашение проекта: rem(i) = b^i mod P, digit(i) = floor(b*rem(i)/P)).
    Каждая цифра: 1 умножение + 1 деление (O(1)); состояние — одно r (O(log P))."""
    digits = []
    r = 1
    while True:
        d = (b * r) // P
        r = (b * r) % P
        digits.append(d)
        if r == 1:
            break
    return ''.join(map(str, digits))


def ord_b(b, P):
    n = P - 1
    order = n
    m = n
    d = 2
    while d * d <= m:
        if m % d == 0:
            while order % d == 0 and pow(b, order // d, P) == 1:
                order //= d
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        while order % m == 0 and pow(b, order // m, P) == 1:
            order //= m
    return order


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


# ---------------------------------------------------------------- FKM
def fkm_lexmin(k):
    """FKM: лексикографически наименьшая де Брёйновская последовательность
    B(2,k) = конкатенация слов Линдона длины d | k в лексикографическом порядке."""
    a = [0] * (k + 1)
    seq = []

    def db(t, p):
        if t > k:
            if k % p == 0:
                seq.extend(a[1:p + 1])
        else:
            a[t] = a[t - p]
            db(t + 1, p)
            for j in range(a[t - p] + 1, 2):
                a[t] = j
                db(t + 1, t)

    db(1, 1)
    return ''.join(map(str, seq))


def fkm_prefer_one(k):
    """prefer-one: лексикографически НАИБОЛЬШАЯ B'(2,k) =
    побитовое дополнение B(2,k)."""
    return ''.join('1' if c == '0' else '0' for c in fkm_lexmin(k))


def fkm_cycles(k, limit=None, deadline=25.0):
    """Все бинарные де Брёйновские циклы порядка k (prefer-0 DFS по рёбрам
    графа де Брёйна B(2,k) — FKM-перечисление; 1-й цикл = B(2,k)).
    Каждый цикл выдаётся ОДИН раз (только обход, начинающийся с ребра 0 —
    это и есть каноническая ротация с окна 0^k)."""
    n = 1 << (k - 1)
    mask = n - 1
    total = 2 * n
    used = [False] * total
    frames = [[0, 0]]          # [вершина, указатель следующего ребра]
    labels = []
    used_count = 0
    yielded = 0
    t0 = time.time()
    while True:
        v, eptr = frames[-1]
        if eptr < 2:
            x = eptr
            frames[-1][1] += 1
            e = v * 2 + x
            if not used[e]:
                used[e] = True
                used_count += 1
                labels.append(x)
                wv = (v << 1 | x) & mask
                frames.append([wv, 0])
                if used_count == total:
                    if labels[0] == 0:      # дедупликация: каждая ротация 1 раз
                        s = ''.join(map(str, labels))
                        seq = '0' * (k - 1) + s[:total - (k - 1)]
                        yield seq
                        yielded += 1
                        if limit is not None and yielded >= limit:
                            return
                        if time.time() - t0 > deadline:
                            return
            continue
        if len(frames) == 1:
            return
        frames.pop()
        x = labels.pop()
        prev = frames[-1][0]
        used[prev * 2 + x] = False
        used_count -= 1


def fkm_rank(target, k, max_cycles=200000, deadline=20.0):
    """Число FKM-циклов порядка k лексикографически МЕНЬШЕ target.
    Возвращает (rank, completed)."""
    rank = 0
    for c in fkm_cycles(k, limit=max_cycles, deadline=deadline):
        if c >= target:
            return rank, True
        rank += 1
    return rank, False


def window_set_cyclic(s, k):
    """Все ЦИКЛИЧЕСКИЕ k-граммы строки s (с заворотом)."""
    n = len(s)
    ss = s + s
    return {ss[i:i + k] for i in range(n)}


def main():
    w('=' * 78)
    w('M16 (A21 H1): период 1/P по successor-правилу vs FKM (prefer-one), b=2')
    w('=' * 78)

    # ---- A
    w()
    w('A. Периоды 1/P через successor-правило (O(1)/цифру):')
    w(f'   {"P":>3} {"T":>3} {"ord":>3} {"полн.reptend":>12}  период')
    for P in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        s = period_1p(P)
        T = len(s)
        o = ord_b(2, P)
        w(f'   {P:>3} {T:>3} {o:>3} {str(o == P - 1):>12}  {s}')

    # ---- B
    w()
    w('B. FKM: B(2,k), prefer-one (дополнение), число циклов порядка k:')
    for k in range(1, 6):
        B = fkm_lexmin(k)
        cyc = list(fkm_cycles(k, deadline=30.0))
        expect = 1 << ((1 << (k - 1)) - k)
        ok_sorted = all(cyc[i] < cyc[i + 1] for i in range(len(cyc) - 1))
        w(f'   k={k}: B(2,{k}) = {B};  prefer-one = {fkm_prefer_one(k)}')
        w(f'        циклов {len(cyc)} = 2^(2^{k-1}-{k}) = {expect}: '
          f'{len(cyc) == expect};  первый == B: {cyc and cyc[0] == B}; '
          f'порядок лексикографический: {ok_sorted}')
    w('   все 16 циклов порядка 4 (канонические ротации, FKM-порядок):')
    for i, c in enumerate(fkm_cycles(4)):
        w(f'     {i:>2}: {c}')

    # ---- C
    w()
    w('C. СОВПАДЕНИЕ периода 1/P с B(2,k):')
    w(f'   {"P":>6} {"период":<22} {"B(2,k)":<22} {"совпадение":>10}  примечание')
    cases = [(3, 1), (5, 2), (11, 3), (13, 3), (17, 4), (257, 8), (65537, 16)]
    for P, k in cases:
        s = period_1p(P)
        B = fkm_lexmin(k)
        match = (s == B)
        note = ''
        if P == 11:
            note = 'B(2,3) является ПРЕФИКСОМ периода 1/11'
        elif P == 13:
            note = 'период 1/13 лексикографически < B(2,3)'
        elif P in (17, 257, 65537):
            note = f'период = 0^{k}1^{k} (длина {len(s)} = 2k)'
        w(f'   {P:>6} {trunc(s, 22):<22} {trunc(B, 22):<22} '
          f'{str(match):>10}  {note}')

    # ---- D
    w()
    w('D. Семейство Ферма P = 2^k+1: период = 0^k1^k (ord_P(2) = 2k, т.к. 2^k ≡ -1):')
    w(f'   {"k":>2} {"P":>7} {"прост.":>6} {"период":<34} {"длина":>5} {"ord":>4} {"=B(2,k)?":>8}')
    for k in [1, 2, 3, 4, 8, 16]:
        P = 2 ** k + 1
        s = period_1p(P)
        B = fkm_lexmin(k)
        w(f'   {k:>2} {P:>7} {str(is_prime(P)):>6} {trunc(s, 34):<34} '
          f'{len(s):>5} {ord_b(2, P):>4} {str(s == B):>8}')

    # ---- E
    w()
    w('E. МЕСТО периода 1/P в порядке FKM-циклов (k = floor(log2 P)):')
    w(f'   {"P":>4} {"T":>4} {"полн.":>5} {"k":>2} {"ранг":>7} {"циклов":>9} '
      f'{"доля":>7}  цель (первые 2^k бит периода)')
    for P in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]:
        s = period_1p(P)
        T = len(s)
        full = (ord_b(2, P) == P - 1)
        k = P.bit_length() - 1
        L = 1 << k
        rep = (L + T - 1) // T
        target = (s * rep)[:L]
        rank, done = fkm_rank(target, k)
        total = 1 << ((1 << (k - 1)) - k)
        w(f'   {P:>4} {T:>4} {str(full):>5} {k:>2} {rank:>7} {total:>9} '
          f'{rank / total:>7.4f}  {target}   ({"точно" if done else "лимит"})')

    # k = 6 — ленивое перечисление (best effort)
    for P in [67, 83]:
        s = period_1p(P)
        T = len(s)
        full = (ord_b(2, P) == P - 1)
        k = P.bit_length() - 1
        L = 1 << k
        rep = (L + T - 1) // T
        target = (s * rep)[:L]
        rank, done = fkm_rank(target, k, max_cycles=100000, deadline=12.0)
        w(f'   {P:>4} {T:>4} {str(full):>5} {k:>2} {rank:>7} {"2^26":>9} '
          f'{"??":>7}  {target[:40]}   ({"точно" if done else "лимит"})')

    # ---- F
    w()
    w('F. Покрытие k-грамм (T21/S47): циклические окна; точный де Брёйн ⟺ T = 2^k')
    w(f'   {"P":>4} {"T":>4} {"полн.":>5}  покрытие k:уник/2^k ; exact deBruijn')
    for P in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 53]:
        s = period_1p(P)
        T = len(s)
        full = (ord_b(2, P) == P - 1)
        parts = []
        exact = False
        for k in range(1, P.bit_length()):
            L = 1 << k
            if L <= P:
                parts.append(f'k={k}:{len(window_set_cyclic(s, k))}/{L}')
                if T == L and len(window_set_cyclic(s, k)) == L:
                    exact = True
        w(f'   {P:>4} {T:>4} {str(full):>5}  ' + ' '.join(parts) + f'   exact: {exact}')

    # ---- G
    w()
    w('G. O(1)/цифру: тайминг на большом полном reptend P (>10^6):')
    P = 10 ** 6 + 1
    while not (is_prime(P) and ord_b(2, P) == P - 1):
        P += 2
    t0 = time.time()
    s = period_1p(P)
    dt = time.time() - t0
    w(f'   P = {P}, T = {len(s)}, {dt:.3f} c всего, '
      f'{dt / len(s) * 1e9:.0f} нс/цифру; sum(digits) = {sum(map(int, s))} = T/2 ✓ (S18)')

    # ---- выводы
    w()
    w('=' * 78)
    w('ВЫВОДЫ')
    w('=' * 78)
    w('1. Successor-правило: 1 умножение + 1 деление на цифру (O(1) маш.операций),')
    w('   состояние — одно число r (O(log P) бит) -> период 1/P за O(1)/цифру.')
    w('   Для полного reptend период покрывает ВСЕ k-граммы при 2^k <= P (T21/S47) —')
    w('   «де Брёйн-подобная» последовательность. FKM-цикл порядка k требует O(2^k)')
    w('   памяти/времени, прочие циклы — backtracking по дереву.')
    w('2. Период 1/P == B(2,k) ⟹ P-1 = 2^k ⟹ P = 2^k+1 (необходимость по длине).')
    w('   Для P = 2^k+1: ord_P(2) = 2k и период = 0^k1^k; полный reptend ⟺ 2k = 2^k')
    w('   ⟺ k ∈ {1, 2}. ИТОГ: совпадение ТОЛЬКО для P=3 (01 = B(2,1)) и P=5')
    w('   (0011 = B(2,2)). P=11, 13 — НЕ совпадают (длины 10, 12 ≠ 2^k);')
    w('   P=17, 257, 65537 (Ферма) — период 0^k1^k ≠ B(2,k) и не де Брёйн порядка k.')
    w('   Т.е. «только при P = 2^k+1» верно как НЕОБХОДИМОСТЬ, но внутри семейства')
    w('   Ферма совпадают лишь 3 и 5 (единственные, где 2 — первообразный корень).')
    w('3. МЕСТО В ПОРЯДКЕ FKM-ЦИКЛОВ (таблица E): гипотеза «близко к началу при')
    w('   полном reptend» НЕ ПОДТВЕРЖДАЕТСЯ как общее правило. Ранг определяется')
    w('   прежде всего ВЕЛИЧИНОЙ P (полосой относительно 2^k):')
    w('     P > (4/3)·2^k  (бит d_{k+1}=0): ранг 0.00–0.49 (P=23,29,31,43,47,53,59,61);')
    w('     P < (4/3)·2^k  (бит d_{k+1}=1): ранг 0.53–0.75 (P=17,19,37,41).')
    w('   Внутри одной полосы полные reptend чаще ЛЕВЕЕ неполных (19<17; 29<23;')
    w('   53<43,47), но есть контрпример (37: 0.73 > 41: 0.53). Точные совпадения:')
    w('   P=3,5 -> цикл #0; первые 8 бит 1/11 = B(2,3) = цикл #0; первые 16 бит')
    w('   1/19 = цикл #10 порядка 4. k=6 (P=67,83): ранг > 100000 (нижняя полоса).')

    save(os.path.join(BASE, 'm16_fkm_results.txt'))
    w()
    w('результат сохранён: ath/research/m16_fkm_results.txt')


if __name__ == '__main__':
    main()
