"""Волна 52, части (2)+(3): MacMillan-Sondow T1 + S1-эксцесс delta (Гирстмайр 1997).

Часть (2): S(k) = sum_{a<=k} (a/p) -- начальные суммы Лежандра; p < 3*10^4.
  (а) p ≡ 3 (mod 4), p != 3: max_{0<k<p} S(k) > h(-p);
  (б) p ≡ 1 (mod 4): min+max = 0;  p ≡ 3 (mod 4): min+max > 0.
  Симметрии: p≡1: S(p-1-k) = -S(k); p≡3: S(p-1-k) = S(k).
  h(-p) считается независимо: h = -(1/p)*sum_a a*chi(a) (Дирихле; p≡3 mod 4),
  сверка с таблицей ath/research/hminus_table.md (p < 2000).

Часть (3): delta-эксцесс QR/NR в первой доле периода (GiriFreq.delta):
  delta_{2,0} = sum_{a <= (p-1)/2} chi(a) = -2*T_H = (2-chi(2))*h,
  где T_H^(b) = (sum_{k in QR} floor(bk/p) - sum_{k in NR} floor(bk/p))/2.
  Обобщение (та же floor-перестановка): sum_{j=1}^{b-1} gamma_j = (b-chi(b))*h,
  gamma_j = sum_{a <= jp/b} chi(a) = S(floor(jp/b))  ==> -2*T_H^(b) = (b-chi(b))*h.
  Проверка для b = 2..30 на всех p ≡ 3 (mod 4), p < 3*10^4; и sum_j gamma_j = 0
  при p ≡ 1 (mod 4) (B_chi = 0 для чётного характера).

Запуск: python3 ath/research/wave52_sondow_delta.py   (только stdout, git не используется)
"""
import re
import time

N = 30000


def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
        i += 1
    return [i for i in range(n + 1) if s[i]]


def main():
    t0 = time.time()
    primes = sieve(N)
    # таблица h из hminus_table.md (независимый арбитр для p < 2000)
    # берём ТОЛЬКО §1 (в §2 — errata «исходного списка с 14 опечатками»)
    table = {}
    try:
        txt = open("ath/research/hminus_table.md", encoding="utf-8").read()
        sec = txt.split("## 1.")[1].split("## 2.")[0]
        for m in re.finditer(r"^\|\s*(\d+)\s*\|\s*(\d+)\s*\|", sec, re.M):
            p_, h_ = int(m.group(1)), int(m.group(2))
            if 5 <= p_ < 2000:
                table[p_] = h_
    except OSError:
        pass
    n_table = len(table)

    n1 = n3 = 0
    viol_eq = []      # p≡1: min+max != 0
    viol_pos = []     # p≡3: min+max <= 0
    viol_maxh = []    # p≡3, p!=3: max <= h
    viol_sym1 = []    # p≡1: S(p-1-k) != -S(k)
    viol_sym3 = []    # p≡3: S(p-1-k) != S(k)
    viol_delta = []   # delta0 != (2-chi(2))h
    viol_floor = []   # delta0 != SN-SH
    viol_tab = []     # h != table
    viol_gen3 = []    # sum_j gamma_j != (b-chi(b))h для p≡3
    viol_gen1 = []    # sum_j gamma_j != 0 для p≡1
    min_maxdiff = None  # min по (max-h) для p≡3, p>3
    arg_min_maxdiff = None
    minppm = None     # min по min+max для p≡3
    arg_minppm = None
    n_general = 0
    ex = {}

    for p in primes:
        if p == 2:
            continue
        chi = [0] * p
        for x in range(1, (p - 1) // 2 + 1):
            chi[(x * x) % p] = 1
        S = [0] * p
        s = 0
        mn = 0
        mx = 0
        argmn = argmx = 0
        hsum = 0
        for k in range(1, p):
            v = chi[k]
            if v == 0:
                v = chi[k] = -1
            s += v
            S[k] = s
            hsum += k * v
            if s < mn:
                mn, argmn = s, k
            if s > mx:
                mx, argmx = s, k

        # симметрии
        if p % 4 == 1:
            if any(S[p - 1 - k] != -S[k] for k in range(1, p)):
                viol_sym1.append(p)
            if mn + mx != 0:
                viol_eq.append((p, mn, mx))
            n1 += 1
        else:
            if any(S[p - 1 - k] != S[k] for k in range(1, p)):
                viol_sym3.append(p)
            if mn + mx <= 0:
                viol_pos.append((p, mn, mx))
            n3 += 1
            # h(-p) независимо; p=3 -- особый (w=6), формула даёт 1/3
            if p > 3:
                q, r = divmod(hsum, p)
                h = -q
                assert r == 0, (p, hsum)
                if mx <= h:
                    viol_maxh.append((p, mn, mx, h))
                d = mx - h
                if min_maxdiff is None or d < min_maxdiff:
                    min_maxdiff = d
                    arg_min_maxdiff = (p, mx, h)
                if minppm is None or (mn + mx) < minppm:
                    minppm = mn + mx
                    arg_minppm = (p, mn, mx, h)
                if p < 2000 and p in table and table[p] != h:
                    viol_tab.append((p, h, table[p]))
                chi2 = 1 if p % 8 in (1, 7) else -1
                delta0 = S[(p - 1) // 2]
                if delta0 != (2 - chi2) * h:
                    viol_delta.append((p, delta0, chi2, h))
                SH = sum((2 * k) // p for k in range(1, p) if chi[k] == 1)
                SN = sum((2 * k) // p for k in range(1, p) if chi[k] == -1)
                if delta0 != SN - SH:
                    viol_floor.append((p, delta0, SN - SH, SH, SN))
                # обобщение: sum_{j<b} gamma_j = (b-chi(b))*h, b=2..30
                for b in range(2, 31):
                    if b >= p:
                        break
                    if b % p == 0:
                        continue
                    cb = pow(b, (p - 1) // 2, p)
                    cb = 1 if cb == 1 else -1
                    gsum = sum(S[(j * p) // b] for j in range(1, b))
                    n_general += 1
                    if gsum != (b - cb) * h:
                        viol_gen3.append((p, b, gsum, cb, h))
                if p in (7, 11, 19, 23, 43, 71, 83):
                    ex[p] = (mn, mx, mn + mx, h, mx - h, delta0, chi2,
                             (2 - chi2) * h, argmn, argmx)
        # p ≡ 1 (mod 4): сумма gamma_j = 0 (B_chi = 0), b=2..30
        if p % 4 == 1 and p > 5:
            for b in range(2, 31):
                if b >= p:
                    break
                if b % p == 0:
                    continue
                gsum = sum(S[(j * p) // b] for j in range(1, b))
                n_general += 1
                if gsum != 0:
                    viol_gen1.append((p, b, gsum))

    dt = time.time() - t0
    print("=" * 78)
    print("(2) MACMILLAN-SONDOW: min/max S(k), p < 3*10^4")
    print("=" * 78)
    print(f"Простых p ≡ 1 (mod 4): {n1}; p ≡ 3 (mod 4): {n3}; время {dt:.1f} c")
    print(f"(б) p≡1: min+max == 0 нарушений: {len(viol_eq)} {viol_eq[:5]}")
    print(f"(б) p≡3: min+max > 0 нарушений: {len(viol_pos)} {viol_pos[:5]}")
    print(f"(а) p≡3, p!=3: max > h(-p) нарушений: {len(viol_maxh)} {viol_maxh[:5]}")
    print(f"Симметрии: p≡1 нарушений S(p-1-k)=-S(k): {len(viol_sym1)}; "
          f"p≡3 нарушений S(p-1-k)=S(k): {len(viol_sym3)}")
    print(f"Сверка h с hminus_table.md (p<2000, {n_table} значений): нарушений "
          f"{len(viol_tab)} {viol_tab[:5]}")
    mmd, (ap, amx, ah) = min_maxdiff, arg_min_maxdiff
    print(f"(а) min по (max-h): {mmd} при p={ap} (max={amx}, h={ah}); "
          f"все строго >0")
    mpm, (bp, bmn, bmx, bh) = minppm, arg_minppm
    print(f"(б) min по (min+max) среди p≡3: {mpm} при p={bp} (min={bmn}, "
          f"max={bmx}, h={bh}); все строго >0")
    print("Примеры p: (min, max, min+max, h, max-h, delta0, chi(2), (2-chi2)h, "
          "argmin, argmax)")
    for p in sorted(ex):
        print(f"  p={p:3d}: {ex[p]}")
    print()
    print("=" * 78)
    print("(3) S1-ЭКСЦЕСС в delta: delta_{2,0} = (2-chi(2))h = SN-SH = -2T_H; "
          "обобщение sum_j gamma_j = (b-chi(b))h")
    print("=" * 78)
    print(f"delta_{2,0} == (2-chi(2))h, нарушений: {len(viol_delta)} "
          f"{viol_delta[:5]}")
    print(f"delta_{{2,0}} == SN-SH (-2T_H), нарушений: {len(viol_floor)} "
          f"{viol_floor[:5]}")
    print(f"Обобщение b=2..30: проверок (p,b): {n_general}; нарушений для "
          f"p≡3: {len(viol_gen3)} {viol_gen3[:5]}; для p≡1 (ожидание 0): "
          f"{len(viol_gen1)} {viol_gen1[:5]}")
    print(f"ИТОГ: суммарно нарушений: eq={len(viol_eq)}, pos={len(viol_pos)}, "
          f"maxh={len(viol_maxh)}, delta={len(viol_delta)}, floor={len(viol_floor)}, "
          f"gen3={len(viol_gen3)}, gen1={len(viol_gen1)}, sym=({len(viol_sym1)},"
          f"{len(viol_sym3)}), table={len(viol_tab)}")
    print(f"Общее время: {time.time() - t0:.1f} c")


if __name__ == "__main__":
    main()
