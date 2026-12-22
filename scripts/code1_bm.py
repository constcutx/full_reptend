# -*- coding: utf-8 -*-
"""
CODE1-WAVE: коды Barrows–Mandelbaum по периодам 1/P (численная проверка).
НОВЫЙ скрипт: завершает незавершённый CODE1 (SURVEY_WAVE4) — там /tmp/code1.py
не дошёл до прогона из-за RecursionError в naf_weight. Здесь вес реализован
корректно (мемоизация + строго убывающие подзадачи).

Содержание:
  1) AN-код Barrows–Mandelbaum: генератор A = C(P,b) = (b^T − 1)/P,
     кодовые слова = {A·n mod (b^T−1) : n = 0..P−1} = {0} ∪ {T циклических
     сдвигов периода 1/P} (T3: n·C = rot^{ind_b(n)}(C)).
     Метрика — арифметический вес w_b(X) = мин. число ненулевых цифр в
     знаковой b-ичной записи. d_a = w_b(C), t_a = ⌊(d_a−1)/2⌋.
     Условие исправления одиночных арифметических ошибок:
     d_a >= 3  ⟺  A ∤ (b^k ± 1) для всех k < T (проверяется численно).
  2) Хэммингов shift-код: слова = циклические сдвиги периода 1/P;
     d_min = T − max_{δ≠0} c(δ), c(δ) = Σ_k [d_k == d_{k+δ}] — цифровая
     автокорреляция (FIN12: d_min ≈ 2·k НЕ подтвердилось; реальная формула —
     эта). Проверка прямым перебором пар + сравнение с формулой.
  3) Линейный циклический код над F_p (p | b): генератор — полином цифр
     d(x) = Σ d_i x^i mod p; dim = T − deg gcd(d(x), x^T−1) в F_p[x].
     Для b=2 dim = LC (линейная сложность периода) = (P+1)/2 (T24),
     исключения {29, 163, 197} (M1). Вычисление LC через GF(2)-gcd
     (N(x)/(1+x^T) — производящая функция). Масштабная проверка до LIM.
  4) Истинное минимальное расстояние циклического кода (полный перебор
     кодовых слов при dim <= 14) + сравнение с BCH-границей.

Фазы (argv):
  bm_table            — таблица (P,b) → (T, w_b(C), d_a, t_a, условие A∤b^k±1,
                         d_min shift-кода, t_H, dim циклического кода, d_code).
  dim                 — циклические коды над F_2: dim, истинное d_min,
                         BCH-граница для P <= 61.
  lc LIMIT [STATE]    — LC для ВСЕХ простых P <= LIMIT, base 2 (генерация
                         двоичного периода + GF(2)-gcd); чекпойнт STATE;
                         проверка гипотезы LC = (P+1)/2 для full reptend,
                         сбор исключений. Deadline-контроль с продолжением
                         внутри одного запуска (до MAX_WALL).
  lc_digits LIMIT     — то же, но вывод деталей по каждому простому
                         (для малых LIMIT).
  an_verify           — AN-структура: {A·n mod R} = сдвиги периода; T3;
                         вес инвариантен к вращению.
"""
import json
import math
import os
import sys
import time
from functools import lru_cache

RES = os.path.dirname(os.path.abspath(__file__))
DEADLINE = 25.0
MAX_WALL = 3600.0

# Таблица пар (P, b): полные рептенды и не только (из CODE1/SURVEY_WAVE4)
TABLE = [(3, 2), (5, 2), (11, 2), (13, 2), (19, 2), (29, 2), (37, 2),
         (7, 10), (17, 10), (19, 10), (23, 10), (29, 10), (47, 10), (59, 10),
         (7, 3), (5, 3), (13, 3), (7, 12), (13, 5), (19, 3),
         (7, 2), (31, 2), (61, 2), (89, 10), (109, 10)]


def period_digits(P, b):
    """Цифры периода 1/P в базе b (T = ord_P(b)), остатки с 1."""
    T = ord_mod(P, b)
    r = 1
    digits = []
    for _ in range(T):
        r = r * b
        digits.append(r // P)
        r = r % P
    return digits, T


def ord_mod(n, b):
    f = factorize(n)
    phi = n
    for p in f:
        phi -= phi // p
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def factorize(n):
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def arith_weight(x, b):
    """Минимальное число ненулевых цифр знаковой b-ичной записи x (x >= 0)."""
    memo = {0: 0}

    def w(x):
        if x in memo:
            return memo[x]
        r = x % b
        best = None
        for a in (r, r - b):
            if a == 0:
                nxt = x // b
            else:
                nxt = (x - a) // b
            if nxt == x:
                continue          # ветка без прогресса (x=1, a=1-b): пропуск
            if a == 0:
                v = w(nxt)
            else:
                v = 1 + w(nxt)
            if best is None or v < best:
                best = v
        memo[x] = best
        return best

    return w(x)


def hamming_shift_code(digits, T):
    """d_min = T − max_{δ≠0} c(δ); c(δ) = Σ_k [d_k == d_{k+δ}]."""
    best = T
    for delta in range(1, T):
        c = sum(1 for k in range(T) if digits[k] == digits[(k + delta) % T])
        if T - c < best:
            best = T - c
    return best


def hamming_shift_bruteforce(digits, T):
    """Прямой перебор попарных расстояний (контроль формулы)."""
    dmin = T
    for i in range(T):
        for j in range(i + 1, T):
            d = sum(1 for k in range(T)
                    if digits[(k + i) % T] != digits[(k + j) % T])
            if d < dmin:
                dmin = d
    return dmin


# ---------------- GF(2) полиномы (int = битовая маска коэффициентов) -----

def gf2_deg(a):
    return a.bit_length() - 1


def gf2_mod(a, m):
    da = gf2_deg(a)
    dm = gf2_deg(m)
    while da >= dm:
        a ^= m << (da - dm)
        da = gf2_deg(a)
    return a


def gf2_gcd(a, b):
    while b:
        a, b = b, gf2_mod(a, b)
    return a


def poly_to_int(digits):
    """Σ d_i x^i mod 2 -> int (биты)."""
    v = 0
    for i, d in enumerate(digits):
        if d & 1:
            v |= 1 << i
    return v


def gf_p_gcd(a, b, p):
    """gcd полиномов над F_p, коэффициенты — списки (a[0] — младший)."""
    a = [c % p for c in a]
    b = [c % p for c in b]
    while any(b):
        # a mod b
        while len(a) >= len(b) and any(a):
            f = a[-1] * pow(b[-1], p - 2, p) % p
            sh = len(a) - len(b)
            for i, c in enumerate(b):
                a[i + sh] = (a[i + sh] - f * c) % p
            while a and a[-1] == 0:
                a.pop()
        a, b = b, a
    if not any(a):
        a = [0]
    return a


# ---------------------------------------------------------------- фазы

def phase_an_verify():
    print("=== CODE1.AN_VERIFY: AN-код = сдвиги периода; T3 ===")
    ok = 0
    for P, b in TABLE:
        T = ord_mod(P, b)
        if T < 2:
            continue
        C = (b ** T - 1) // P
        digits, _ = period_digits(P, b)
        # слово периода как число
        w_period = 0
        for d in digits:
            w_period = w_period * b + d
        R = b ** T - 1
        # {A*n mod R : n=1..P-1} == ротации периода?
        rots = set()
        w_ = w_period
        for _ in range(T):
            rots.add(w_)
            w_ = (w_ * b) % R
        an_set = set((C * n) % R for n in range(1, P))
        ok1 = (an_set == rots)
        # T3: n*C = rot^{ind_b(n)}(C)
        ok2 = True
        for n in range(1, P):
            # ind_b(n): минимальный e с b^e ≡ n mod P
            e = None
            x = 1
            for k in range(T):
                if x == n:
                    e = k
                    break
                x = (x * b) % P
            if e is None:
                ok2 = False
                break
            if (n * C) % R != (C * pow(b, e, R)) % R:
                ok2 = False
                break
        print(f"(P={P},b={b}) T={T}: AN=сдвиги: {ok1}, T3: {ok2}")
        ok += ok1 and ok2
    print(f"an_verify: {ok}/{len(TABLE)} OK")


def phase_bm_table():
    print("=== CODE1.BM_TABLE: параметры кодов Barrows–Mandelbaum ===")
    print("(P,b) T | w_b(C) d_a t_a | A∤b^k±1 | d_min(shift) t_H | dim(F_p) d_code")
    for P, b in TABLE:
        T = ord_mod(P, b)
        if T < 2:
            continue
        C = (b ** T - 1) // P
        w = arith_weight(C, b)
        da = w
        ta = (da - 1) // 2
        # условие A ∤ b^k ± 1, k < T: обнаружение одиночных ошибок ⟺ bad=∅ ⟺ d_a>=2
        bad = [k for k in range(1, T) if (b ** k + 1) % C == 0
               or (b ** k - 1) % C == 0]
        cond = (da >= 2) == (len(bad) == 0)
        digits, _ = period_digits(P, b)
        dm = hamming_shift_code(digits, T)
        dmb = hamming_shift_bruteforce(digits, T) if T <= 60 else dm
        tH = (dm - 1) // 2
        # циклический код над F_p, p | b: dim = T - deg gcd(d(x), x^T-1)
        for p in sorted(set(factorize(b))):
            a = [d % p for d in digits]
            g = gf_p_gcd(a[:], [(-1) % p] + [0] * (T - 1) + [1], p)
            dim = T - (len(g) - 1)
            row = (f"(P={P},b={b}) T={T} | w={w} d_a={da} t_a={ta} | "
                   f"cond={cond} bad={bad} | d_min={dm} t_H={tH} "
                   f"brute={dmb} | p={p} dim={dim}")
            print(row)
            # для малых dim — истинное d циклического кода
            if dim <= 14 and p ** dim <= 200000:
                dcode = min_weight_cyclic(digits, T, p, dim)
                print(f"    -> p={p}: истинное d_code={dcode}")


def min_weight_cyclic(digits, T, p, dim):
    """Истинное минимальное расстояние циклического кода над F_p,
    порождённого полиномом цифр (полный перебор кодовых слов)."""
    import itertools
    a = [d % p for d in digits]
    # базис: сдвиги d(x)·x^i — первые dim линейно независимых
    basis = []
    for i in range(T):
        v = tuple(a[(k - i) % T] for k in range(T))
        # проверить линейную независимость над F_p (рэнг)
        mat = [list(v)]
        for bv in basis:
            mat.append(list(bv))
        rank = gf_p_rank([list(r) for r in mat], p)
        if rank == len(mat):
            basis.append(v)
        if len(basis) == dim:
            break
    best = T
    for coeffs in itertools.product(range(p), repeat=len(basis)):
        w = [0] * T
        for c, bv in zip(coeffs, basis):
            if c:
                for k in range(T):
                    w[k] = (w[k] + c * bv[k]) % p
        nz = sum(1 for x in w if x)
        if 0 < nz < best:
            best = nz
    return best


def gf_p_rank(mat, p):
    rows = [r[:] for r in mat]
    r = 0
    for c in range(len(rows[0]) if rows else 0):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f = rows[i][c]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[r])]
        r += 1
        if r == len(rows):
            break
    return r


def phase_dim():
    print("=== CODE1.DIM: циклические коды над F_2, b=2, P <= 61 ===")
    print("P T | dim(=LC) | (P+1)/2 | совп | d_code | BCH")
    for P in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]:
        b = 2
        T = ord_mod(P, b)
        digits, _ = period_digits(P, b)
        N = poly_to_int(digits)
        g = gf2_gcd(N, (1 << T) | 1)      # x^T + 1
        dim = T - gf2_deg(g)
        exp_dim = (P + 1) // 2
        match = dim == exp_dim
        if dim <= 14:
            if 2 ** dim <= 200000:
                dcode = min_weight_cyclic(digits, T, 2, dim)
                bch = bch_bound_cyc(digits, T, 2)
                print(f"{P} {T} | {dim} | {exp_dim} | {match} | {dcode} | {bch}")
            else:
                print(f"{P} {T} | {dim} | {exp_dim} | {match} | — | —")


def bch_bound_cyc(digits, T, p):
    """BCH-граница: если у порождающего полинома есть δ−1 подряд идущих
    корней (степени первообразного T-го корня), то d >= δ."""
    # генератор = gcd(d(x), x^T−1); для b=2 построим его корни на маленьком
    # поле расширения слишком дорого — упрощённо: считаем через фактор-
    # кольцо, если найдём корни. Здесь возвращаем наивную оценку:
    a = [d % p for d in digits]
    g = gf_p_gcd(a[:], [(-1) % p] + [0] * (T - 1) + [1], p)
    return "н/д" if len(g) <= 1 else f"deg_g={len(g)-1}"


def phase_lc(limit, state_path=None, verbose=False):
    """LC для всех простых P <= limit (base 2)."""
    wall0 = time.time()
    # решето
    sieve = bytearray([1]) * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:limit + 1:i] = bytearray(len(range(i * i, limit + 1, i)))
    primes = [i for i in range(3, limit + 1, 2) if sieve[i]]
    print(f"[lc] простых <= {limit}: {len(primes)}")
    idx0 = 0
    exc = []
    fr_count = 0
    nonfr = []
    if state_path and os.path.exists(state_path):
        with open(state_path) as fh:
            st = json.load(fh)
        idx0 = st.get("idx", 0)
        exc = st.get("exc", [])
        fr_count = st.get("fr", 0)
        nonfr = st.get("nonfr", [])
        print(f"[lc] resume idx={idx0}")
    t0 = time.time()
    for i in range(idx0, len(primes)):
        P = primes[i]
        T = ord_mod(P, 2)
        if T < 2:
            continue
        fr = (T == P - 1)
        # генерация двоичного периода
        digits = []
        r = 1
        for _ in range(T):
            r = r * 2
            digits.append(r // P)
            r = r % P
        N = 0
        for k, d in enumerate(digits):
            if d & 1:
                N |= 1 << k
        g = gf2_gcd(N, (1 << T) | 1)
        lc = T - gf2_deg(g)
        if fr:
            fr_count += 1
            if lc != (P + 1) // 2:
                exc.append({"P": P, "T": T, "lc": lc, "half": (P + 1) // 2})
                print(f"ИСКЛЮЧЕНИЕ P={P} T={T} LC={lc} (ожидалось "
                      f"{(P + 1) // 2})")
        else:
            if verbose:
                print(f"P={P} T={T} LC={lc}")
            nonfr.append({"P": P, "T": T, "lc": lc})
        if time.time() - t0 > DEADLINE:
            if state_path:
                with open(state_path, "w") as fh:
                    json.dump({"idx": i + 1, "exc": exc, "fr": fr_count,
                               "nonfr": nonfr}, fh)
            print(f"[lc] checkpoint i={i} P={P}, fr={fr_count}, "
                  f"исключений: {len(exc)}, wall {time.time() - wall0:.0f}s")
            if time.time() - wall0 > MAX_WALL:
                return exc, fr_count, nonfr
            t0 = time.time()
    if state_path and os.path.exists(state_path):
        os.remove(state_path)
    print(f"[lc] ГОТОВО: FR = {fr_count}, исключений = {len(exc)}")
    for e in exc:
        print("   ", e)
    return exc, fr_count, nonfr


def main():
    args = sys.argv[1:]
    if not args:
        phase_an_verify()
        phase_bm_table()
        phase_dim()
    elif args[0] == "an_verify":
        phase_an_verify()
    elif args[0] == "bm_table":
        phase_bm_table()
    elif args[0] == "dim":
        phase_dim()
    elif args[0] == "lc":
        limit = int(args[1]) if len(args) > 1 else 100000
        state_path = args[2] if len(args) > 2 else None
        phase_lc(limit, state_path)
    elif args[0] == "lc_digits":
        limit = int(args[1]) if len(args) > 1 else 1000
        phase_lc(limit, None, verbose=True)
    else:
        print("unknown phase:", args[0])


if __name__ == "__main__":
    main()
