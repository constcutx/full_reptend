#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""girstmair_2026exp_m4.py

Расширение численной проверки arXiv:2606.29930 (Girstmair, среднее/дисперсия
цифр 1/p) на m >= 4:  l = ord_p(b) = (p-1)/2^m  РОВНО, база b = 10.

Контекст: в ath/research/girstmair_2026exp_check.py проверены m = 1,2,3
(360/84/21 пар p < 10^4, 0 нарушений). Здесь:

  (1) scan  -- для всех простых p < P (P = 10^6) находим точный
      ord_p(10) = (p-1)/2^m; считаем N_p по m (m = 1..).
  (2) m3    -- регрессия: полный прогон m=3 при p < 10^4 новым кодом
      (должно быть 21 пара, 0 нарушений) + детали p=1609 (статья).
  (3) m4, m5 -- полная проверка формул S (Thm 1) и T (Thm 2, ф.(6)-(9))
      для КАЖДОГО найденного p:
         S = (b-1)(p-1)/2^{m+1}                       (chi_m чётный, (Thm 1))
         S = (b-1)(l + [B_{chi_m}]_0)/2               (chi_m нечётный, (Thm 1))
         T = (T_0+T_1)/2^m + [T_2]_0/2^{m-1} + ... + [T_m]_0/2,   (6)
         T_r по (8) (через G.T_r_fast: CRT-разложение B_{chi_r psi}, d=5,10),
         T_m = 81 B_{chi_m} для нечётного chi_m (9).
      chi_m нечётный <=> v2(p-1) = m; chi_m чётный <=> v2(p-1) > m.

Реализовано поверх функций из girstmair_2026exp_check.py (import):
  primes_upto, factorize, mult_order, digits_sums, subgroup_elements,
  primitive_root, ind_table, is_pow2, dedekind_s, T0_value, T_r_fast.
Добавлено здесь: характеры chi_m^a для любых порядков 2^m (массивами),
следы [X]_0 = Tr_{Q(zeta_{2^r})/Q}(X)/phi(2^r) (усреднение по нечётным
галуа-сопряжениям a: X -> X^a), сборка T_pred по (6).

Запуск (секции и лимит P):
    python3 girstmair_2026exp_m4.py scan [P]
    python3 girstmair_2026exp_m4.py m3
    python3 girstmair_2026exp_m4.py m4 [P]
    python3 girstmair_2026exp_m4.py m5 [P]
    python3 girstmair_2026exp_m4.py all [P]

Только stdlib + numpy. Формулы статьи проверяются против реальных цифр
периода 1/p (прямое длинное деление), поэтому проверка независима.
"""

import math
import cmath
import os
import sys
import time
from fractions import Fraction

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import numpy as np
import girstmair_2026exp_check as G          # переиспользование кода проверки

B = 10                 # база
PLIM = 10 ** 6         # предел поиска p


# ------------------------------------------------------- классификация p ---

def classify_p(p):
    """(l, q, m, v2) если q = (p-1)/ord_p(10) -- степень 2, иначе None."""
    fac = G.factorize(p - 1)
    l = G.mult_order(B % p, p, fac)
    q = (p - 1) // l
    if not G.is_pow2(q) or q < 2:
        return None
    m = q.bit_length() - 1
    v2 = fac.get(2, 0)
    return l, q, m, v2


def scan(P=PLIM, list_from=4):
    """Подсчёт всех p < P с точным ord_p(10) = (p-1)/2^m; печать таблицы."""
    t0 = time.time()
    pr = [p for p in G.primes_upto(P) if p >= 3 and p % B != 0]
    by_m = {}
    n_pow2 = 0
    for p in pr:
        r = classify_p(p)
        if r is None:
            continue
        l, q, m, v2 = r
        n_pow2 += 1
        by_m.setdefault(m, []).append((p, l, v2))
    print("=" * 78)
    print("СКАН: простые p < %d, b=%d; q=(p-1)/ord_p(b) -- степень 2" % (P, B))
    print("=" * 78)
    print("всего простых p (p>=3, p не делит 10): %d; из них q=2^m: %d"
          % (len(pr), n_pow2))
    print("   m :     N_p  |  v2(p-1)=m (chi_m нечётный) | v2(p-1)>m (chi_m чётный)")
    for m in sorted(by_m):
        lst = by_m[m]
        nodd = sum(1 for x in lst if x[2] == m)
        neven = len(lst) - nodd
        print("   %-2d: %7d  | %10d                   | %10d"
              % (m, len(lst), nodd, neven))
    for m in sorted(by_m):
        if m >= list_from:
            lst = [x[0] for x in by_m[m]]
            print("-" * 78)
            print("m=%d: все p < %d (N=%d):" % (m, P, len(lst)))
            print("   " + ", ".join(map(str, lst)))
    print("время скана: %.1f c" % (time.time() - t0))
    sys.stdout.flush()
    return by_m


# ------------------------------------------------ характеры и следы [.]_0 ---

def chi_arr_m(p, ind_np, m, a):
    """Массив характера chi_m^a mod p: vals[k]=zeta_{2^m}^{a*ind(k)}, k=0..p-1.

    ind_np[t] = log_g(t+1) (t=0..p-2) для первообразного корня g.
    """
    mod = 1 << m
    tab = np.exp(2j * np.pi * np.arange(mod) / mod)
    e = (a * ind_np) % mod
    vals = np.zeros(p, dtype=np.complex128)
    vals[1:] = tab[e]
    return vals


def T_of_a(p, ind_np, m, a):
    """T_r(chi_m^a) по формуле (8) через G.T_r_fast (CRT, d=5,10)."""
    return complex(G.T_r_fast(p, chi_arr_m(p, ind_np, m, a)))


def trace_T(p, ind_np, m, r):
    """[T_r]_0 = (1/phi(2^r)) * sum_{a odd < 2^r} T_r(chi_m^{a*2^{m-r}}).

    [.]_0 -- коэффициент при zeta^0 в стандартном базисе Q(zeta_{2^r}):
    [X]_0 = Tr(X)/phi = (1/2^{r-1}) sum_{a in (Z/2^r)^*} sigma_a(X).
    """
    mod = 1 << r
    step = 1 << (m - r)
    s = 0j
    for a in range(1, mod, 2):
        s += T_of_a(p, ind_np, m, a * step)
    return s / (1 << (r - 1))


def trace_B(p, ind_np, m):
    """[B_{chi_m}]_0 = (1/2^{m-1}) sum_{a odd < 2^m} B_{chi_m^a} (chi_m нечётный)."""
    mod = 1 << m
    k = np.arange(1, p, dtype=np.float64)
    s = 0j
    for a in range(1, mod, 2):
        chi = chi_arr_m(p, ind_np, m, a)
        s += complex((k * chi[1:]).sum()) / p
    return s / (1 << (m - 1))


def B_chi_m_a(p, ind_np, m, a):
    """B_{chi_m^a} = (1/p) sum k chi(k)."""
    k = np.arange(1, p, dtype=np.float64)
    chi = chi_arr_m(p, ind_np, m, a)
    return complex((k * chi[1:]).sum()) / p


# --------------------------------------------------------------- проверка ---

def verify_p(p, l, m, v2, want_details=False):
    """Полная проверка S (Thm 1) и T (Thm 2) для одного p.

    Возвращает dict с фактическими и предсказанными значениями.
    """
    b = B
    fac = G.factorize(p - 1)
    S, T = G.digits_sums(b, p, l)
    # формула (5) 2607: S = (b-1)/p * sum(<b>)
    H = G.subgroup_elements(b % p, p, l)
    okS5 = (Fraction((b - 1) * sum(H), p) == S)
    g = G.primitive_root(p, fac)
    ind = G.ind_table(p, g)
    ind_np = np.array(ind[1:], dtype=np.int64)

    T0 = float(G.T0_value(p, b))
    T1 = trace_T(p, ind_np, m, 1)                     # для r=1 [T_1]_0 = T_1
    Tpred = (T0 + T1) / (1 << m)
    parts = [T0, T1]
    src = [""]
    for r in range(2, m + 1):
        if r == m and v2 == m:                        # chi_m нечётный -> (9)
            tr = (b - 1) ** 2 * trace_B(p, ind_np, m)
            src.append("(9)")
        else:                                          # чётный -> (8)
            tr = trace_T(p, ind_np, m, r)
            src.append("(8)")
        Tpred += tr / (1 << (m - r + 1))
        parts.append(tr)

    # S по Thm 1 статьи 2606
    if v2 == m:                                        # chi_m нечётный
        E = trace_B(p, ind_np, m)
        Spred_f = (b - 1) * (l + E.real) / 2.0
        Spred_alt = ((b - 1) * (p - 1) / (1 << (m + 1))
                     + (b - 1) * E.real / 2.0)
    else:                                              # chi_m чётный
        E = 0j
        Spred_f = (b - 1) * (p - 1) / (1 << (m + 1))
        Spred_alt = Spred_f
    S_pred_int = int(round(Spred_f))
    Tpred_re = Tpred.real
    Tpred_int = int(round(Tpred_re))

    sig_act = T / l - (S / l) ** 2
    sig_pred = Tpred_int / l - (Spred_f / l) ** 2
    res = dict(p=p, l=l, m=m, v2=v2, S=S, T=T,
               S_pred=S_pred_int, S_pred_dev=abs(Spred_f - S_pred_int),
               S_alt_dev=abs(Spred_alt - S_pred_int),
               okS=(S_pred_int == S), okS5=okS5,
               T_pred=Tpred_int, T_dev=abs(Tpred_re - Tpred_int),
               T_im=abs(Tpred.imag), okT=(Tpred_int == T),
               sig_act=sig_act, sig_pred=sig_pred,
               dsig=abs(sig_act - sig_pred), E_im=abs(E.imag))
    if want_details:
        res["T0"] = T0
        res["T1"] = T1
        res["parts"] = parts
        res["src"] = src
    return res





def verify_range(m_target, P=PLIM, verbose_every=25):
    """Прогон всех p < P с точным q = 2^m_target: проверка S и T."""
    t0 = time.time()
    pr = [p for p in G.primes_upto(P) if p >= 3 and p % B != 0]
    todo = []
    for p in pr:
        r = classify_p(p)
        if r is None:
            continue
        l, q, m, v2 = r
        if m == m_target:
            todo.append((p, l, v2))
    print("=" * 78)
    print("ПРОВЕРКА m=%d: все p < %d c ord_p(10) = (p-1)/2^%d ровно (N=%d)"
          % (m_target, P, m_target, len(todo)))
    print("=" * 78)
    rows = []
    errs = []
    for i, (p, l, v2) in enumerate(todo):
        try:
            res = verify_p(p, l, m_target, v2)
            rows.append(res)
        except Exception as exc:                       # pragma: no cover
            errs.append((p, repr(exc)))
            print("   ОШИБКА p=%d: %r" % (p, exc))
        if (i + 1) % verbose_every == 0:
            print("   ... %d/%d, t=%.1f c" % (i + 1, len(todo), time.time() - t0))
            sys.stdout.flush()
    n = len(rows)
    badS = sum(1 for r in rows if not r["okS"])
    badS5 = sum(1 for r in rows if not r["okS5"])
    badT = sum(1 for r in rows if not r["okT"])
    maxTdev = max([r["T_dev"] for r in rows], default=0.0)
    maxTim = max([r["T_im"] for r in rows], default=0.0)
    maxSdev = max([r["S_pred_dev"] for r in rows], default=0.0)
    maxdsig = max([r["dsig"] for r in rows], default=0.0)
    for tag, cond in (("chi_m нечётный (v2=m)", lambda r: r["v2"] == r["m"]),
                      ("chi_m чётный  (v2>m)", lambda r: r["v2"] > r["m"])):
        sel = [r for r in rows if cond(r)]
        if sel:
            print("   [%s]: пар %d, S наруш. %d, T наруш. %d"
                  % (tag, len(sel),
                     sum(1 for r in sel if not r["okS"]),
                     sum(1 for r in sel if not r["okT"])))
    print("-" * 78)
    print("ИТОГ m=%d: N_p=%d | S(Thm 1): нарушений %d | S=(b-1)sum(<b>)/p: нарушений %d"
          % (m_target, n, badS, badS5))
    print("           T(Thm 2, (6)-(9)): нарушений %d | max|T_pred-round|=%.3g | max|Im T_pred|=%.3g"
          % (badT, maxTdev, maxTim))
    print("           max|S_pred-round|=%.3g | max|d sigma^2|=%.3g | ошибок выполнения: %d"
          % (maxSdev, maxdsig, len(errs)))
    print("примеры (p, l, v2, S, S_pred, T, T_pred, sigma2_act, sigma2_pred):")
    for r in rows[:5]:
        print("   p=%-8d l=%-7d v2=%d S=%-8d S_p=%-8d T=%-10d T_p=%-10d %.6f %.6f"
              % (r["p"], r["l"], r["v2"], r["S"], r["S_pred"], r["T"], r["T_pred"],
                 r["sig_act"], r["sig_pred"]))
    if n > 7:
        print("   ... последние:")
        for r in rows[-2:]:
            print("   p=%-8d l=%-7d v2=%d S=%-8d S_p=%-8d T=%-10d T_p=%-10d %.6f %.6f"
                  % (r["p"], r["l"], r["v2"], r["S"], r["S_pred"], r["T"],
                     r["T_pred"], r["sig_act"], r["sig_pred"]))
    shown = 0
    for r in rows:
        if not (r["okS"] and r["okT"] and r["okS5"]):
            print("   НАРУШЕНИЕ p=%d: S=%d S_p=%d T=%d T_p=%d dev=%.6g"
                  % (r["p"], r["S"], r["S_pred"], r["T"], r["T_pred"], r["T_dev"]))
            shown += 1
            if shown >= 10:
                break
    print("время: %.1f c" % (time.time() - t0))
    sys.stdout.flush()
    return rows


# --------------------------------------------------------------- регрессия ---

def selftest():
    """Регрессия: m=3, p<10^4 (ожидаем 21 пару, 0 нарушений); детали p=1609."""
    print("=" * 78)
    print("РЕГРЕССИЯ: m=3, p<10^4 (сверка с girstmair_2026exp_check.py)")
    print("=" * 78)
    rows = verify_range(3, P=10 ** 4, verbose_every=1000)
    # детали статьи: p=1609, m=3, l=201
    p = 1609
    res = verify_p(p, 201, 3, 3, want_details=True)
    ind = G.ind_table(p, G.primitive_root(p, G.factorize(p - 1)))
    ind_np = np.array(ind[1:], dtype=np.int64)
    T2direct = T_of_a(p, ind_np, 3, 2)      # chi_2 = chi_3^2
    print("-" * 78)
    print("детали p=1609 (статья: T0=45804, T1=504, T2=240+408i, [T3]0=-1863, T=4917):")
    print("   T0=%.6f  T1=%s" % (res["T0"], res["parts"][1]))
    print("   T2(chi2)=%s" % T2direct)
    print("   [T2]_0=%s   [T3]_0=%s" % (res["parts"][2], res["parts"][3]))
    print("   T_pred=%d T_act=%d S_pred=%d S_act=%d"
          % (res["T_pred"], res["T"], res["S_pred"], res["S"]))
    sys.stdout.flush()
    return rows


# ------------------------------------------------------------------- main ---

def verify_deep(P=PLIM, m_min=6):
    """Прогон всех m >= m_min, встречающихся среди p < P (полное покрытие)."""
    pr = [p for p in G.primes_upto(P) if p >= 3 and p % B != 0]
    ms = set()
    for p in pr:
        r = classify_p(p)
        if r is not None:
            ms.add(r[2])
    ms = sorted(m for m in ms if m >= m_min)
    print("### verify_deep: найдены m>=%d со степенными q: %s" % (m_min, ms))
    out = {}
    for m in ms:
        if m <= 12:                     # разумный предел по числу сопряжений
            out[m] = verify_range(m, P, verbose_every=10)
        else:
            print("### m=%d: пропущен (слишком много сопряжений 2^m)" % m)
    return out


def main():
    sec = sys.argv[1] if len(sys.argv) > 1 else "all"
    P = int(sys.argv[2]) if len(sys.argv) > 2 else PLIM
    if sec in ("scan", "all"):
        scan(P)
    if sec in ("m3", "selftest", "all"):
        selftest()
    if sec in ("m4", "all"):
        verify_range(4, P)
    if sec in ("m5", "all"):
        verify_range(5, P)
    if sec in ("deep", "all"):
        verify_deep(P)


if __name__ == "__main__":
    main()
