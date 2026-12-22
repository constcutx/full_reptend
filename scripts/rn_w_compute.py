#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rn_w_compute.py — T3-RNW: атака на лемму W (R-N гэп k = 5 (mod 8)).

НОВАЯ ТОЧКА ЗРЕНИЯ (эта задача). 2-адический корень a: a^2 - a + 2 = 0,
a = 11 (mod 16); xi = 2a-1 (xi^2 = -7); A = a^{2^11}; delta = a - 91;
Z = 1 - delta*a^{-13} = -xi*a^{-13} (обе части = 1 mod 2^13).
Пусть u* in Z_2 — единственное решение A^{u*} = Z (существует и единственно:
A = 1 + 2^13*A0, v2(log A) = 13, exp/log дают биекцию).

ТОЖДЕСТВО (изометрия). Для всех u in Z_2: v2(A^u - A^{u*}) = 13 + v2(u - u*).
Следствие: для k = 13 + 2^11*u:
    e_k := v2(a^k + xi) = v2(A^u - Z) = 13 + v2(u - u*),
    w(u) = v2(F(u)) = v2(u - u*),   F(u) = (A^u - Z)/2^13.
Отсюда:
  * u чётное  => e_k = 13 (val = 14, "застревание");
  * u нечётное => e_k = 13 + w(u), w(u) = v2(u - u*) = длина общего префикса
    u и u* в бинарном разложении;
  * РЕЗОНАНС (решение t_k = ±1): w(u) = 2^11*u  <=>  u = r_{2048u} и
    бит 2048u числа u* равен 1, где r_s = u* mod 2^s (наименьший полож. вычет);
  * ЛЕММА W (w(u) <= log2 u + C) <=> бинарное разложение u* имеет
    ОГРАНИЧЕННЫЕ серии нулей (zero runs length <= C').

Скрипт проверяет/сертифицирует:
  [1] настройка (a, delta, A, Z), все v2;
  [2] u*: log-ряды (степенной трюк B = A^{2^r}, C = Z^{2^r}, u* = logC/logB)
      + НЕЗАВИСИМАЯ проверка: битовый Hensel-подъём u* через pow(A, ., 2^{13+w+1});
  [3] w(u) = v2(u - u*) прямым вычислением F(u) для всех нечётных u <= U0 = 7811;
      распределение w и сверка с таблицей m=8 из rn_full_verification.md (J = 2*10^6);
  [4] полный пересчёт val = v2(s_k^2+7) для k = 5 (mod 8), k <= 2*10^6 (независимо
      от отчёта), и сверка с формулой через u* (все ветви: m13 <= 10, 11, >= 12);
  [5] чемпионы r_w: D(T) = max_w (w - log2 r_w) — эмпирическая константа W на
      диапазоне u < r_T; самый длинный нулевой прогон; скан «плохих» u
      (кандидаты резонанса) по всем сериям нулей;
  [6] расширенная сертификация для u <= U_max и спот-проверки.

Запуск: python3 ath/research/rn_w_compute.py [BITS] [U0] [VAL_MAX]
  BITS   — целевая точность u* в битах (по умолчанию 60000; большой прогон 10^6)
  U0     — верхняя граница u для прямых проверок (7833)
  VAL_MAX— верхняя граница k для пересчёта val (2*10^6)
"""
import math
import sys
import time

BITS_DEFAULT = 60000
U0_DEFAULT = 7833
VAL_MAX_DEFAULT = 2 * 10 ** 6


def v2(x: int) -> int:
    """v2(x) для x > 0."""
    return (x & -x).bit_length() - 1


def newton_root_a(bits: int) -> int:
    """a in Z/2^bits: a^2 - a + 2 = 0, a = 11 (mod 16) (Ньютон в Z_2)."""
    a = 11
    m = 4
    while m < bits:
        mod = 1 << (2 * m)
        g = (a * a - a + 2) % mod
        inv = pow((2 * a - 1) % mod, -1, mod)
        a = (a - g * inv) % mod
        m *= 2
    a %= (1 << bits)
    assert (a * a - a + 2) % (1 << bits) == 0
    assert a % 16 == 11
    return a


def log1p(x: int, N: int, s: int) -> int:
    """log(1+x) mod 2^N для v2(x) = s >= 2 (x = 4k: сходится).
    Ряд: sum_{j>=1} (-1)^{j+1} x^j / j. Член j обнуляется при sj - v2(j) >= N."""
    mod = 1 << N
    total = 0
    p = 1  # x^j
    j = 1
    while True:
        e = v2(j)          # j = 2^e * m, m — нечётно
        if s * j - e >= N:
            break
        p = (p * x) & (mod - 1)
        m = j >> e
        term = ((p >> e) * pow(m, -1, mod)) & (mod - 1)  # x^j / j
        if j & 1:
            total = (total + term) & (mod - 1)
        else:
            total = (total - term) & (mod - 1)
        j += 1
    return total


def main() -> int:
    t00 = time.time()
    BITS = int(sys.argv[1]) if len(sys.argv) > 1 else BITS_DEFAULT
    U0 = int(sys.argv[2]) if len(sys.argv) > 2 else U0_DEFAULT
    VAL_MAX = int(sys.argv[3]) if len(sys.argv) > 3 else VAL_MAX_DEFAULT
    N = BITS + 2048  # запас: 13 + r + инверсия
    r = 1024          # "степенной" множитель: B = A^{2^r}
    S = 13 + r
    print("=" * 78)
    print(f"T3-RNW rn_w_compute.py | BITS = {BITS:,} | U0 = {U0:,} | VAL_MAX = {VAL_MAX:,}")
    print("=" * 78)

    # ---------------------------------------------------------------- [1]
    t0 = time.time()
    modN = 1 << N
    a = newton_root_a(N)
    assert a % 16 == 11
    delta = a - 91
    vd = v2(delta)
    A = pow(a, 2048, modN)
    vA1 = v2((A - 1) % modN) if (A - 1) % modN else N
    xi = (2 * a - 1) % modN
    assert (xi * xi + 7) % modN == 0
    a13 = pow(a, 13, modN)
    Z = (1 - delta * pow(a13, -1, modN)) % modN
    assert Z == (-xi * pow(a13, -1, modN)) % modN
    vZ1 = v2((Z - 1) % modN) if (Z - 1) % modN else N
    print(f"[1] a mod 16 = {a % 16}, a mod 32 = {a % 32}; "
          f"v2(a-91) = {vd}; v2(A-1) = {vA1}; v2(Z-1) = {vZ1}; "
          f"Z = -xi*a^-13: ok  ({time.time()-t0:.1f} c)")

    # ---------------------------------------------------------------- [2]
    t0 = time.time()
    # u* = log(Z)/log(A) = log(Z^{2^r}) / log(A^{2^r})
    B = pow(a, 2048 << r, modN)      # A^{2^r}
    C = pow(Z, 1 << r, modN)         # Z^{2^r}
    vB1 = v2((B - 1) % modN) if (B - 1) % modN else N
    vC1 = v2((C - 1) % modN) if (C - 1) % modN else N
    assert vB1 == S and vC1 == S, (vB1, vC1, S)
    Lb = log1p((B - 1) % modN, N, S)
    Lc = log1p((C - 1) % modN, N, S)
    vLb = v2(Lb) if Lb else N
    vLc = v2(Lc) if Lc else N
    assert vLb == S and vLc == S, (vLb, vLc, S)
    T_avail = N - S
    lbo = (Lb >> S)
    ustar = ((Lc >> S) * pow(lbo, -1, 1 << T_avail)) % (1 << T_avail)
    tmp = time.time() - t0
    # контроль: A^{u*} = Z mod 2^W (W ограничен; экспонента u* ~ T_avail бит)
    W = 300
    ok_exp = pow(A, ustar, 1 << W) == Z % (1 << W)
    print(f"[2] log-ряд: B = A^(2^{r}), C = Z^(2^{r}); v2(B-1) = vB1, v2(C-1) = vC1; "
          f"T = {T_avail:,} бит u*; A^u* = Z mod 2^{W}: {ok_exp}  ({tmp:.1f} c)")
    # независимый Hensel-подъём (W2 бит)
    W2 = min(2500, T_avail)
    t1 = time.time()
    u = 1
    assert pow(A, u, 1 << 17) == Z % (1 << 17)  # v2(A - Z) >= 17 (w(1) = 4)
    wbit = 0
    for wbit in range(4, W2):
        bit = 1 << wbit
        ok = False
        for cand in (u, u + bit):
            mtest = 1 << (13 + wbit + 1)
            if pow(A, cand, mtest) == Z % mtest:
                u = cand
                ok = True
                break
        if not ok:
            break
    ustar_lift = u
    same = (ustar_lift % (1 << wbit)) == (ustar % (1 << wbit))
    print(f"[2] Hensel-подъём до {wbit} бит: совпадает с log-версией: {same}  "
          f"({time.time()-t1:.1f} c)")
    # быстрые контрольные значения
    maskT = (1 << T_avail) - 1

    def v2u_minus(d):
        t = (d - ustar) & maskT
        return v2(t) if t else T_avail
    print(f"[2] u* mod 32 = {ustar % 32}; v2(1-u*) = {v2u_minus(1)}; "
          f"v2(1969-u*) = {v2u_minus(1969)}; v2(4017-u*) = {v2u_minus(4017)}")
    v1969 = v2u_minus(1969)

    # ---------------------------------------------------------------- [3]
    t0 = time.time()
    M0 = 512 + 64
    modM = 1 << M0
    ZM = Z % modM
    dist = {}
    dist_direct = {}
    bad_direct = []
    max_w = -1
    max_w_u = None
    for u_ in range(1, U0 + 1, 2):
        fu = (pow(A, u_, modM) - ZM) % modM
        if fu == 0:
            wd = M0 - 13  # >= границы
        else:
            wd = v2(fu) - 13
        dist_direct[wd] = dist_direct.get(wd, 0) + 1
        wu = v2u_minus(u_)
        if wu != wd:
            bad_direct.append((u_, wu, wd))
        dist[wu] = dist.get(wu, 0) + 1
        if wd > max_w:
            max_w, max_w_u = wd, u_
    print(f"[3] прямой контроль w(u) = v2(F(u)) для нечётных u <= {U0}: "
          f"расхождений {len(bad_direct)} {bad_direct[:5]}  ({time.time()-t0:.1f} c)")
    print(f"    max w = {max_w} (u = {max_w_u}); распределение w (u <= {U0}): "
          f"{dict(sorted(dist_direct.items()))}")
    print(f"    (ожидание из rn_full_verification, m=8, J=2e6: "
          f"{{1: 976, 2: 488, 3: 244, 4: 123, 5: 61, 6: 30, 7: 16, 8: 8, 9: 4, "
          f"10: 2, 11: 1, 14: 1}})")

    # ---------------------------------------------------------------- [4]
    t0 = time.time()
    BITS_S = 160
    MS = 1 << BITS_S
    # перебор k = 1, 3, 5, ...: в начале цикла s_a = s_k, s_b = s_{k+1}
    val14_list = []
    val14_by_m = {}
    mism = []
    nk = 0
    k = 1
    s_a, s_b = 1, (-3) % MS  # s_1, s_2
    while k <= VAL_MAX:
        if k >= 21 and k % 8 == 5:
            val = v2(s_a * s_a + 7) if (s_a * s_a + 7) % MS else BITS_S
            # предсказание через u* (по ветвям m13 = v2(k-13))
            m13 = v2(k - 13)
            if m13 <= 10:
                e = 2 + m13
            else:
                # k - 13 = 2^11 * uu; e_k = 13 + v2(uu - u*):
                # uu чётно => v2 = 0 (застревание e = 13); uu нечётно => тонкий слой
                uu = (k - 13) >> 11
                e = 13 + v2u_minus(uu)
            pred = e + 1
            if val != pred:
                mism.append((k, m13, val, pred))
            nk += 1
            if val == 14:
                val14_by_m[m13] = val14_by_m.get(m13, 0) + 1
                if len(val14_list) < 25:
                    val14_list.append((k, m13))
        # двухшаговый сдвиг: (s_k, s_{k+1}) -> (s_{k+2}, s_{k+3})
        s_a, s_b = (s_b - 2 * s_a) % MS, (-s_b - 2 * s_a) % MS
        k += 2
    print(f"[4] val = v2(s_k^2+7) для k = 5 (mod 8), k <= {VAL_MAX:,}: "
          f"проверено {nk:,}; расхождений с формулой через u*: {len(mism)} {mism[:5]}")
    print(f"    val = 14: впервые k = {val14_list[:6]}; по m13: "
          f"{dict(sorted(val14_by_m.items())[:12])}")
    tot14 = sum(val14_by_m.values())
    print(f"    всего val = 14: {tot14:,} (слои m13 >= 12; из них m13 = 12: "
          f"{val14_by_m.get(12, 0):,})")
    print(f"    ({time.time()-t0:.1f} c)")

    # ---------------------------------------------------------------- [5]
    t0 = time.time()
    bits = bin(ustar)[2:]  # bit 0 последний
    T = len(bits)
    # чемпионы: r_w, D(T)
    rv = 0
    records = []
    Dmax = -10 ** 9
    wD = None
    rD = None
    for w in range(1, T + 1):
        if bits[T - w] == '1':
            rv += 1 << (w - 1)
        bl = rv.bit_length()
        d = w - bl
        if d > Dmax:
            Dmax, wD, rD = d, w, rv
            records.append((w, rv, d))
    print(f"[5] чемпионы r_w (u* mod 2^w): D(T) = {Dmax} (при w = {wD}); "
          f"W-константа эмпирически C = D+1 = {Dmax+1}")
    print(f"    последние рекорды (w, deficit, r_w hex[:20]): "
          f"{[(w, d, hex(r)[:20]) for (w, r, d) in records[-6:]]}")
    print(f"    r_4 = {ustar % 16}, r_11 = {ustar % 2048}, r_14 = {ustar % 16384}, "
          f"r_15 = {ustar % 32768}")
    # сверка чемпионов с прямым минимумом для малых w
    champ_ok = True
    for w in range(1, 15):
        r_w = ustar % (1 << w)
        # прямой минимум: первое u с v2(u - u*) >= w среди нечётных u <= U0
        direct_min = None
        for u_ in range(1, U0 + 1, 2):
            if v2u_minus(u_) >= w:
                direct_min = u_
                break
        if direct_min is not None and r_w != direct_min and r_w <= U0:
            champ_ok = False
    print(f"    сверка min{{u <= {U0}: v2(u-u*) >= w}} = r_w для w <= 14: {champ_ok}")
    # серии нулей
    runs = []
    i = 0
    n = len(bits)
    while i < n:
        if bits[i] == '0':
            j = i
            while j < n and bits[j] == '0':
                j += 1
            runs.append((i, j - 1, j - i))  # [i..j-1], длина
            i = j
        else:
            i += 1
    # биты: bits[i] отвечает 2^(n-1-i); бит s = bits[n-1-s]
    runs_s = [(n - 1 - i, n - 1 - j, L) for (i, j, L) in runs]
    runs_s.sort()
    Lmax = max((L for (_, _, L) in runs_s), default=0)
    print(f"[5] серии нулей u* в первых {T:,} битах: всего {len(runs_s)}, "
          f"макс. длина {Lmax}; топ-5 по длине: "
          f"{sorted([(L, a, b) for (a, b, L) in runs_s], reverse=True)[:5]}")
    # скан «плохих» u: u = r_{2048u} = u* mod 2^{2048u}, бит 2048u = 1
    cands = []
    bad = []
    for (a_pos, b_pos, L) in runs_s:
        if b_pos + 1 >= T:
            continue  # хвост не внутри окна
        snext = b_pos + 1
        if bits[n - 1 - snext] != '1':
            continue
        r_s = ustar % (1 << snext)
        if 2048 * r_s == snext:
            cands.append((r_s, snext, L))
            if bits[n - 1 - snext] == '1':
                bad.append((r_s, snext))
    print(f"[5] скан серий: кандидатов резонанса (2048*r_s = s_next): {len(cands)} "
          f"{cands[:5]}; ПЛОХИХ (резонанс): {len(bad)} {bad[:3]}")
    # сертификация диапазона: W (C = D+1) для u < r_T
    r_T = ustar % (1 << T)
    print(f"[5] диапазон сертификации W: все нечётные u < r_T "
          f"(r_T hex[:16] = {hex(r_T)[:16]}..., бит ~2^{r_T.bit_length()-1}) "
          f"с константой C <= {Dmax+1}  ({time.time()-t0:.1f} c)")

    # ---------------------------------------------------------------- [6]
    t0 = time.time()
    # спот-проверки больших u: прямой pow против формулы
    import random
    random.seed(20260913)
    nspot = 60
    spot_bad = []
    spot_max = 0
    for _ in range(nspot):
        u_ = random.randrange(1, 10 ** 7) | 1
        fu = (pow(A, u_, modM) - ZM) % modM
        wd = (M0 - 13) if fu == 0 else v2(fu) - 13
        wu = v2u_minus(u_)
        if wd != wu:
            spot_bad.append((u_, wu, wd))
        spot_max = max(spot_max, wu)
    print(f"[6] спот-проверки u ~ 10^7 ({nspot} шт): расхождений {len(spot_bad)}; "
          f"max w = {spot_max}")
    # прямой контроль резонансного условия для u <= 10^5 (k <= 2*10^8): e_k < k
    Uchk = 10 ** 5
    worst = 0.0
    for u_ in range(1, Uchk + 1, 2):
        wu = v2u_minus(u_)
        worst = max(worst, wu - math.log2(u_))
    print(f"[6] max (w(u) - log2 u) для нечётных u <= {Uchk:,}: {worst:.3f} "
          f"(нужно < 2048u - log2u ~ 2048*1; запас огромен)")
    print(f"    ({time.time()-t0:.1f} c)")

    print("=" * 78)
    print(f"ИТОГ: u* вычислен mod 2^{T:,}; W: C = {Dmax+1} на диапазоне до ~2^{r_T.bit_length()-1};")
    print(f"резонансных u (t_k = ±1) в сертифицированном диапазоне: {len(bad)}")
    print(f"(полное время {time.time()-t00:.1f} c)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
