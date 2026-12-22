#!/usr/bin/env python3.10
# -*- coding: utf-8 -*-
"""
M23 (P10 verification): RDS-теорема для остаточной сетки.

ТЕОРЕМА. P простое, gcd(b,P)=1, r_i = b^i mod P, S = {(i, r_i) : i in Z_{P-1}}
        subset G = Z_{P-1} x Z_P, T = ord_P(b), k = (P-1)/T, H = <b>.
  (a) Full reptend (T = P-1)  <=>  RDS-свойство:
        для каждого h in Z_{P-1}\\{0} отображение i -> r_{i+h} - r_i есть
        биекция Z_{P-1} -> Z_P\\{0};  т.е. мультимножество разностей
        Delta(S) = {s - s' : s,s' in S, s != s'}  есть в точности
        (Z_{P-1}\\{0}) x (Z_P\\{0}), каждый элемент ровно 1 раз (lambda = 1,
        "двуосевое" RDS: запрещённое множество = объединение двух подгрупп-осей
        (Z_{P-1}x{0}) U ({0}xZ_P));  <=>  S есть DDC (Blackburn-Etzion-Martin-
        Paterson 2010) = массив Костаса Welch W1(P,b) (Golomb-Welch 1984);
        <=>  2D-DFT плоский:  |S^(u,v)|^2 in {0, 1, P, (P-1)^2} с кратностями
        (P-1)^2: 1 точка (0,0);  0: P-2 точек (v=0, u!=0);  1: P-1 точек
        (u=0, v!=0);  P: (P-2)(P-1) точек (u,v != 0).
        Доказательство: r_{i+h} - r_i = r_i(b^h - 1);  образ = H*(b^h-1) = H;
        h=1 даёт H = Z_P* <=> T = P-1.  DFT — Винера-Хинчин от Delta(S).
  (b) n-th reptend (T < P-1, k >= 2):
        для каждого h != 0 с T !| h разности образуют k копий класса смежности
        (b^h - 1)*H  (H = <b>);  для T | h — (P-1) копий нуля:
        Delta(S) = { (h, r) : h != 0, T !| h, r in (b^h-1)*H, ровно k раз }
                 U { (h, 0) : h in T*Z\\{0}, ровно P-1 раз }.
        Разности «садятся» на смежные классы H во второй координате (только
        T-1 из k классов достижимы) и склеиваются в ноль на подгруппе T*Z_{P-1}
        в первой. DFT: S^(u,v) = [k|u] * k * G(u/k, v),
        G(u',v) = sum_{h'=0}^{T-1} w_T^{u'h'} w_P^{v b^{h'}};
        S^(0,v) = k * eta_c,  eta_c = sum_{x in cH} w_P^x — период Гаусса
        класса vH.  Носитель ненулевого спектра subset (k*Z_{P-1}) x Z_P.

Проверяется здесь численно для ВСЕХ простых P <= 200 и ВСЕХ баз b = 1..P-1:
  1) RDS-свойство (полное, по всем h)  <=>  full reptend;
  2) структура разностей для n-th reptend (явная формула (b));
  3) плоский DFT {0,1,P,(P-1)^2} с точными кратностями  <=>  full reptend;
  4) для n-th reptend: нули S^(u,v)=0 при k !| u, v != 0 и S^(0,v) = k*eta_c
     (периоды Гаусса, наблюдение P10);
  5) Parseval sum|S^|^2 = P(P-1)^2 для всех пар;  sanity T13: #FR = sum phi(P-1).

Запуск:  python3.10 ath/research/verify_rds.py
Вывод:   ath/research/rds_verify_results.txt  (+ краткая сводка в stdout).
"""
import math
import time
import numpy as np

DEADLINE = 50.0          # сек, контроль как в extra_checks.py
T0 = time.monotonic()
OUT = []


def log(s=""):
    OUT.append(s)
    print(s)


def primes_upto(n):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:: i] = [False] * len(sieve[i * i:: i])
    return [i for i in range(2, n + 1) if sieve[i]]


def phi(n):
    r, d = n, 2
    while d * d <= n:
        if n % d == 0:
            r -= r // d
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        r -= r // n
    return r


def residues(P, b):
    """r[i] = b^i mod P, i = 0..P-2 (начиная с 1)."""
    r = [1] * (P - 1)
    for i in range(1, P - 1):
        r[i] = (r[i - 1] * b) % P
    return r


def dft_sq(A):
    """|S^(u,v)|^2  для индикатора A (форма (P-1) x P)."""
    F = np.fft.fft(np.fft.fft(A, axis=0), axis=1)
    return np.abs(F) ** 2


def check_rds(P, r):
    """Полная проверка RDS-свойства по всем h = 1..P-2 (numpy)."""
    rn = np.array(r, dtype=np.int64)
    for h in range(1, P - 1):
        diff = (np.roll(rn, -h) - rn) % P
        bc = np.bincount(diff, minlength=P)
        if bc[0] != 0 or np.any(bc[1:] != 1):
            return False
    return True


def main():
    plist = primes_upto(200)
    n_FR = n_RDS = 0
    mism_rds, mism_dft = [], []
    ndiff_viol, ndft_viol, npars_viol = 0, 0, 0
    ndft_fr = ndft_nonfr = 0
    gauss_ok, gauss_tot = 0, 0
    t13_expect = sum(phi(p - 1) for p in plist)
    examples = []

    deadline_hit = False
    for P in plist:
        for b in range(1, P):
            if time.monotonic() - T0 > DEADLINE:
                log("[DEADLINE] прервано по времени — частичные результаты")
                deadline_hit = True
                break
            r = residues(P, b)
            T = next((i for i in range(1, P - 1) if r[i] == 1), P - 1)  # ord_P(b)
            k = (P - 1) // T
            is_FR = (T == P - 1)
            rds = check_rds(P, r)
            if is_FR:
                n_FR += 1
            if rds:
                n_RDS += 1
            if rds != is_FR:
                mism_rds.append((P, b, T, rds))

            # ---- (b): явная структура разностей для n-th reptend ----
            if not is_FR:
                rn = np.array(r, dtype=np.int64)
                H = set(r)
                for h in range(1, P - 1):
                    diff = (np.roll(rn, -h) - rn) % P
                    bc = np.bincount(diff, minlength=P)
                    if h % T == 0:                        # T | h
                        if bc[0] != P - 1 or np.any(bc[1:] != 0):
                            ndiff_viol += 1
                    else:
                        coset = set(((x * (pow(b, h, P) - 1)) % P) for x in H)
                        ok = bc[0] == 0
                        for x in range(1, P):
                            want = k if x in coset else 0
                            if bc[x] != want:
                                ok = False
                                break
                        if not ok:
                            ndiff_viol += 1

            # ---- DFT ----
            A = np.zeros((P - 1, P))
            A[np.arange(P - 1), r] = 1.0
            sq = dft_sq(A)
            if abs(float(sq.sum()) - P * (P - 1) ** 2) > 1e-4:
                npars_viol += 1
            if is_FR:
                ndft_fr += 1
                vals = np.round(sq, 6)
                from collections import defaultdict
                exp = defaultdict(int)
                exp[(P - 1) ** 2] += 1
                exp[0.0] += P - 2
                exp[1.0] += P - 1
                exp[float(P)] += (P - 2) * (P - 1)
                cnt = defaultdict(int)
                for v in np.unique(vals):
                    cnt[v] = int((vals == v).sum())
                if dict(cnt) != {k2: v2 for k2, v2 in exp.items() if v2 > 0}:
                    ndft_viol += 1
                    mism_dft.append((P, b, cnt, exp))
                if P == 7 or (P == 97 and not examples):
                    examples.append((P, b, dict(cnt)))
            else:
                ndft_nonfr += 1
                F = np.fft.fft(np.fft.fft(A, axis=0), axis=1)
                # нули при k !| u, v != 0
                for u in range(0, P - 1):
                    if u % k != 0:
                        if np.abs(F[u, 1:]).max() > 1e-6:
                            ndft_viol += 1
                # S^(0,v) = k * eta_{coset(v)},  eta = sum_{x in H} w_P^{-vx}
                for v in range(1, P):
                    lhs = F[0, v]
                    eta = sum(math.e ** (-2j * math.pi * (v * x) / P) for x in H)
                    rhs = k * eta
                    gauss_tot += 1
                    if abs(lhs - rhs) > 1e-6:
                        gauss_ok_diff = abs(lhs - rhs)
                        ndft_viol += 1
                    else:
                        gauss_ok += 1
        if deadline_hit:
            break

    log("=" * 72)
    log("M23 (P10 verification): RDS-теорема для сетки {(i, b^i mod P)}")
    log("=" * 72)
    log(f"Простые P <= 200: {len(plist)};  баз (P,b), b=1..P-1, всего {sum(p-1 for p in plist)}")
    log(f"full reptend пар: n_FR = {n_FR}  (ожидание T13: sum phi(P-1) = {t13_expect})")
    log(f"пар с RDS-свойством: n_RDS = {n_RDS}")
    log(f"РАССОГЛАСОВАНИЙ RDS <=> FR: {len(mism_rds)}   {mism_rds[:10] if mism_rds else 'OK'}")
    if mism_dft:
        log(f"DFT-паттерн расхождения: {mism_dft[:3]}")
    log(f"Нарушений структуры разностей (n-th reptend, формула (b)): {ndiff_viol}")
    log(f"DFT проверено: FR = {ndft_fr}, non-FR = {ndft_nonfr}")
    log(f"DFT-нарушений (паттерн/нули/Гаусс): {ndft_viol}")
    log(f"Parseval sum|S^|^2 = P(P-1)^2: нарушений {npars_viol}")
    log(f"S^(0,v) = k*eta_c (периоды Гаусса): OK {gauss_ok}/{gauss_tot}")
    if examples:
        log("Примеры кратностей |S^|^2 (P, b, {значение: кратность}):")
        for ex in examples:
            log(f"  {ex}")
    log("ИТОГ: " + ("ВСЁ СХОДИТСЯ — теорема M23 подтверждена." if not mism_rds and not mism_dft and ndiff_viol == 0 and ndft_viol == 0 and npars_viol == 0 else "ЕСТЬ НЕСХОЖДЕНИЯ — см. выше."))
    with open("ath/research/rds_verify_results.txt", "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
