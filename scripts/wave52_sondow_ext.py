"""Волна 52: РАСШИРЕНИЕ MacMillan-Sondow + delta-связи до p < 10^5 (numpy).

Тот же набор проверок, что в wave52_sondow_delta.py (p < 3*10^4), но быстрее:
  (а) p≡3 (mod 4), p!=3: max S(k) > h(-p);
  (б) p≡1: min+max = 0 (и S(p-1-k) = -S(k)); p≡3: min+max > 0 (и S(p-1-k) = S(k));
  (3) delta_{2,0} = (2-chi(2))h = SN-SH (-2T_H); обобщённо sum_{j<b} gamma_j =
      (b-chi(b))h, b=2..30 (p≡3); sum_j gamma_j = 0 (p≡1).
Плюс агрегатная статистика экстремумов.

Запуск: python3 ath/research/wave52_sondow_ext.py   (только stdout, git не используется)
"""
import time

import numpy as np


def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
        i += 1
    return [i for i in range(n + 1) if s[i]]


N = 100000


def main():
    t0 = time.time()
    primes = [p for p in sieve(N) if p > 2]
    n1 = n3 = 0
    v_eq = v_pos = v_maxh = v_delta = v_floor = v_gen3 = v_gen1 = 0
    v_sym1 = v_sym3 = 0
    min_diff = None
    arg_min_diff = None
    max_diff = None
    arg_max_diff = None
    min_ppm = None
    arg_min_ppm = None
    most_neg = None       # самый отрицательный min (p≡3)
    arg_most_neg = None
    biggest_max = None    # наибольший max (p≡3)
    arg_biggest_max = None
    n_min0 = 0            # p≡3 с min == 0
    n_gen = 0
    tot_ops = 0

    for p in primes:
        half = (p - 1) // 2
        idx = (np.arange(1, half + 1, dtype=np.int64) ** 2) % p
        chi = np.zeros(p, dtype=np.int64)
        chi[idx] = 1
        chi[chi == 0] = -1
        chi[0] = 0
        S = np.cumsum(chi)          # S[k], k=0..p-1
        Sv = S[1:]
        mn = int(Sv.min())
        mx = int(Sv.max())
        tot_ops += p
        hsum = int((np.arange(p, dtype=np.int64) * chi).sum())

        if p % 4 == 1:
            n1 += 1
            if mn + mx != 0:
                v_eq += 1
            if not np.array_equal(S[p - 1::-1][1:], -Sv):
                v_sym1 += 1
            for b in range(2, 31):
                if b >= p:
                    break
                gsum = int(sum(int(S[(j * p) // b]) for j in range(1, b)))
                n_gen += 1
                if gsum != 0:
                    v_gen1 += 1
        else:
            n3 += 1
            if mn + mx <= 0:
                v_pos += 1
            if not np.array_equal(S[p - 1::-1][1:], Sv):
                v_sym3 += 1
            if p > 3:
                h = -hsum // p
                assert hsum % p == 0
                if mx <= h:
                    v_maxh += 1
                d = mx - h
                if min_diff is None or d < min_diff:
                    min_diff, arg_min_diff = d, (p, mx, h)
                if max_diff is None or d > max_diff:
                    max_diff, arg_max_diff = d, (p, mx, h)
                if min_ppm is None or mn + mx < min_ppm:
                    min_ppm, arg_min_ppm = mn + mx, (p, mn, mx, h)
                chi2 = 1 if p % 8 in (1, 7) else -1
                delta0 = int(S[half])
                if delta0 != (2 - chi2) * h:
                    v_delta += 1
                mask1 = (chi == 1)
                ks = np.arange(p, dtype=np.int64)
                SH = int((2 * ks // p)[mask1].sum())
                SN = int((2 * ks // p)[~mask1 & (ks > 0)].sum())
                if delta0 != SN - SH:
                    v_floor += 1
                for b in range(2, 31):
                    if b >= p:
                        break
                    cb = 1 if pow(b, (p - 1) // 2, p) == 1 else -1
                    gsum = int(sum(int(S[(j * p) // b]) for j in range(1, b)))
                    n_gen += 1
                    if gsum != (b - cb) * h:
                        v_gen3 += 1
                if most_neg is None or mn < most_neg:
                    most_neg, arg_most_neg = mn, p
                if biggest_max is None or mx > biggest_max:
                    biggest_max, arg_biggest_max = mx, p
                if mn == 0:
                    n_min0 += 1

    dt = time.time() - t0
    print("=" * 78)
    print(f"РАСШИРЕНИЕ p < {N}: numpy-прогон")
    print("=" * 78)
    print(f"Простых: p≡1: {n1}, p≡3: {n3}; элементов S просуммировано ~{tot_ops}; "
          f"время {dt:.1f} c")
    print(f"(б) p≡1: min+max=0 нарушений: {v_eq}; симметрия -S(k): {v_sym1}")
    print(f"(б) p≡3: min+max>0 нарушений: {v_pos}; симметрия S(k): {v_sym3}")
    print(f"(а) p≡3,p!=3: max>h нарушений: {v_maxh}")
    print(f"(3) delta_2,0=(2-chi2)h нарушений: {v_delta}; delta=SN-SH: {v_floor}")
    print(f"(3) sum_j gamma_j=(b-chi(b))h: проверок {n_gen}, "
          f"нарушений p≡3: {v_gen3}, p≡1(ожидание 0): {v_gen1}")
    print(f"(а) slack min(max-h): {min_diff} при p={arg_min_diff}; "
          f"max(max-h): {max_diff} при p={arg_max_diff}")
    print(f"(б) min(min+max) p≡3: {min_ppm} при p={arg_min_ppm}")
    print(f"Экстремумы p≡3: min={most_neg} (p={arg_most_neg}); "
          f"max={biggest_max} (p={arg_biggest_max}); p≡3 c min=0: {n_min0}")
    print(f"ИТОГ: eq={v_eq}, pos={v_pos}, maxh={v_maxh}, delta={v_delta}, "
          f"floor={v_floor}, gen3={v_gen3}, gen1={v_gen1}, "
          f"sym=({v_sym1},{v_sym3})")


if __name__ == "__main__":
    main()
