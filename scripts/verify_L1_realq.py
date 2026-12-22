#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_L1_realq.py — ВЫСОКОТОЧНАЯ перепроверка формулы Дирихле для p ≡ 1 (mod 4):

    L(1, χ_p) = 2 · h(p) · ln(ε_p) / √p,

где χ_p = (·/p) — символ Лежандра, h(p) — число классов Q(√p),
ε_p — ФУНДАМЕНТАЛЬНАЯ единица Q(√p) (минимальное ε > 1 вида (x + y√p)/2
с x² − p y² = ±4, x,y > 0 — Пелль с нормой ±4; p ≡ 1 (mod 4) ⟹ D = p
фундаментальный дискриминант).

Это классическая формула числа классов Дирихле:
    Res_{s=1} ζ_K(s) = 2^{r1}(2π)^{r2}·h·R/(w·√|D|),  K = Q(√p): r1=2, r2=0,
    w = torsionOrder = 2, R = регулятор = ln ε  ⟹  Res = 2h·ln ε/√p,
    и Res = L(1, χ_p) (так как ζ_K = ζ·L(χ_p)).

⚠ ВАЖНО (находка REALQ-L): «синий пункт §49» и NUMERIC_ONLY_LIST.md формулируют
   это как «L(1,χ) = h·ln ε/√p» — БЕЗ МНОЖИТЕЛЯ 2. Правильная нормировка —
   2h·ln ε/√p (видно уже на p=5: L(1,χ₅) = 2·ln φ/√5 = 0.4304...).
   Старый чек «8/8» (number_theory.md §6, 06.09) измерял L·√p/ln ε и получал
   целые; для p=5 там стоит 1 вместо 2, потому что ε было взято как
   φ² = (3+√5)/2 — минимальное решение x²−5y² = +4, а НЕ фундаментальная
   единица φ = (1+√5)/2 (норма −4). Скрипт это воспроизводит (колонка
   «старый чек»), а затем делает корректную сверку.

Два НЕЗАВИСИМЫХ аналитических метода при χ ЧЁТНОМ (p ≡ 1 mod 4):

  A) Дигамма-формула (Гурвиц, 60 значащих цифр, mpmath):
        L(1,χ) = −(1/p)·Σ_{a=1}^{p−1} χ(a)·ψ(a/p),   ψ = digamma.
     (из L(s,χ) = p^{−s}Σ_a χ(a)ζ(s,a/p), ζ(1,x) = −ψ(x), полюс гасится Σχ = 0)

  C) Лог-синус формула (Гаусс, 60 цифр, mpmath):
        L(1,χ) = −(2√p/p)·Σ_{a=1}^{(p−1)/2} χ(a)·ln sin(πa/p).
     Вывод: теорема Гаусса о ψ(a/p) + чётность χ (Σ_a χ(a)cos(2πna/p) =
     χ(n)·√p, т.к. гауссова сумма τ(χ) = √p при p ≡ 1 mod 4). Аналог
     классической котангенс-формулы для НЕЧЁТНОГО χ: у чётного χ котангенс-член
     умирает, выживает лог-синус.

  B) Частичные суммы по блокам периода + аналитическая поправка хвоста
     (stdlib, float64; как в verify_L1.py): для блока b
        g(b) = Σ_a χ(a)/(bp+a) = −S₁/(bp)² + O(1/(bp)³), S₁ = Σχ(a)a,
     хвост Σ_{b≥K} g(b) ≈ −(S₁/p²)·Σ_{b≥K} b^{−2}.
     (mpmath.dirichlet не используется: его реализация через Hurwitz-ζ с
      eps-сдвигом s=1+ε практически виснет при p ≥ 13, dps=60 — проверено;
      формула та же, что A, поэтому потеря нулевая.)

Число классов h(p): для всех 8 простых h(p) = 1 (классические таблицы
вещественных квадратичных полей с h=1; ср. LMFDB, OEIS A003652). В скрипте
h НЕ пересчитывается перебором форм — и это важно: для положительного
дискриминанта «классы ↔ приведённые формы» НЕ биекция (D=17: три приведённые
формы {(2,1,−2),(1,3,−2),(2,3,−1)} при h=1 — ловушка, в отличие от мнимого
случая). Вместо этого проверяется ЦЕЛОСТНОСТЬ h_impl = L·√p/(2 ln ε) = 1
с 40+ знаками — сильный тест формулы.

Фундаментальная единица берётся как МИНИМАЛЬНОЕ по величине ε решение
x² − py² = ±4 (а не первое, как раньше: у старого чека для p=5 +4-решение
проверялось раньше −4 и дало φ²).

Запуск:  python3 -u verify_L1_realq.py
"""
import math
import sys
import time

PRIMES = [5, 13, 17, 29, 37, 41, 53, 61]

try:
    import mpmath as _mp

    HAS_MP = True
    MP_VERSION = _mp.__version__
except Exception:
    HAS_MP = False
    MP_VERSION = "нет"
    _mp = None

DPS = 60
N_TOTAL_BLOCKS = 1_000_000  # суммарное число слагаемых метода B на простое


# ----------------------------------------------------------------------
# Характер Лежандра
# ----------------------------------------------------------------------
def legendre_char(p):
    chi = [0] * p
    for a in range(1, p):
        chi[a] = 1 if pow(a, (p - 1) // 2, p) == 1 else -1
    residues = {(x * x) % p for x in range(1, (p - 1) // 2 + 1)}
    assert {a for a in range(1, p) if chi[a] == 1} == residues, p
    assert sum(chi[1:]) == 0, p
    assert chi[p - 1] == 1, p  # p ≡ 1 mod 4 ⟹ χ чётный
    return chi


# ----------------------------------------------------------------------
# Методы L(1,χ)
# ----------------------------------------------------------------------
def method_digamma(p, chi):
    """A: L(1,χ) = −(1/p)·Σ χ(a)ψ(a/p), 60 значащих цифр."""
    _mp.mp.dps = DPS
    s = _mp.mpf(0)
    for a in range(1, p):
        s += chi[a] * _mp.digamma(_mp.mpf(a) / p)
    return -s / p


def method_logsin(p, chi):
    """C: L(1,χ) = −(2√p/p)·Σ_{a≤(p−1)/2} χ(a)·ln sin(πa/p), 60 цифр."""
    _mp.mp.dps = DPS
    sp = _mp.sqrt(p)
    s = _mp.mpf(0)
    half = (p - 1) // 2
    for a in range(1, half + 1):
        s += chi[a] * _mp.log(_mp.sin(_mp.pi * a / p))
    return -2 * sp / p * s


def method_partial_blocks(p, chi, n_total=N_TOTAL_BLOCKS):
    """B: stdlib-сумма по блокам + поправка хвоста. Возвращает (значение, K, остаток≲)."""
    K = max(1, n_total // p)
    s = 0.0
    for b in range(K):
        base = b * p
        for a in range(1, p):
            s += chi[a] / (base + a)
    S1 = sum(chi[a] * a for a in range(1, p))
    ztail = 1.0 / K + 1.0 / (2.0 * K * K) + 1.0 / (6.0 * K ** 3) + 1.0 / (30.0 * K ** 5)
    corr = -(S1 / (p * p)) * ztail
    tail_est = 1.0 / (6.0 * K * K)
    return s + corr, K, tail_est


# ----------------------------------------------------------------------
# Число классов: классические таблицы (h=1) + ЛОВУШКА приведённых форм
# ----------------------------------------------------------------------
# h(p) для p = 5, 13, 17, 29, 37, 41, 53, 61: все 1 — классический список
# вещественных квадратичных полей с числом классов 1 (D = 5, 8, 12, 13, 17,
# 21, 24, 28, 29, 33, 37, 41, 44, 57, 73, 76, 89, 92, 97, 101, …; ср. LMFDB,
# OEIS A003652). В скрипте h НЕ пересчитывается (см. ниже), а проверяется
# ЦЕЛОСТНОСТЬ отношения L·√p/(2 ln ε) ≈ 1 с 40+ знаками.
LIT_H = {5: 1, 13: 1, 17: 1, 29: 1, 37: 1, 41: 1, 53: 1, 61: 1}

# ЛОВУШКА (проверено): число ПРИВЕДЁННЫХ неопределённых форм — это НЕ h!
# Для D=17 их 3 при h=1: {(2,1,−2), (1,3,−2), (2,3,−1)} — «цикл» длины 3.
# (положительные D не дают биекции «классы ↔ приведённые формы», в отличие
# от мнимых). Считаем их лишь как диагностику; h берём из таблиц.
def reduced_forms_count(D):
    """Число приведённых форм (a,b,c): b²−4ac = D, gcd=1, 0 < b < √D,
    √D − b < 2|a| < √D + b  (диагностика, НЕ число классов)."""
    sq = math.sqrt(D)
    forms = []
    b = 1 if D % 2 else 2
    while b < sq:
        lo = (sq - b) / 2
        hi = (sq + b) / 2
        a = math.floor(lo) + 1
        while a < hi:
            if (b * b - D) % (4 * a) == 0:
                c = (b * b - D) // (4 * a)
                if math.gcd(math.gcd(a, b), c) == 1 and lo < a < hi:
                    forms.append((a, b, c))
            a += 1
        b += 2
    return len(forms), forms


# ----------------------------------------------------------------------
# Фундаментальная единица: минимальное ε = (x+y√p)/2 с x²−py² = ±4
# ----------------------------------------------------------------------
def fundamental_unit(p, ymax=2_000):
    """(x, y, sgn, ε) — МИНИМАЛЬНОЕ по величине ε среди ±4-решений при y ≤ ymax."""
    best = None
    for y in range(1, ymax + 1):
        for sgn in (-4, 4):
            d = p * y * y + sgn
            x = math.isqrt(d)
            if x * x == d and x > 0:
                eps = (_mp.mpf(x) + _mp.mpf(y) * _mp.sqrt(p)) / 2
                if best is None or eps < best[3]:
                    best = (x, y, sgn, eps)
    return best


def first_plus4_unit_bug(p, ymax=2_000):
    """«Старый чек»: первое найденное решение, +4 проверяется РАНЬШЕ −4 (баг для p=5)."""
    for y in range(1, ymax + 1):
        for sgn in (4, -4):
            d = p * y * y + sgn
            x = math.isqrt(d)
            if x * x == d and x > 0:
                return x, y, sgn, (_mp.mpf(x) + _mp.mpf(y) * _mp.sqrt(p)) / 2
    return None


def main():
    t0 = time.perf_counter()
    if HAS_MP:
        _mp.mp.dps = DPS
    print("verify_L1_realq.py — L(1,chi_p) = 2*h(p)*ln(eps_p)/sqrt(p),  p ≡ 1 (mod 4)")
    print(f"python: {sys.version.split()[0]}, mpmath: {MP_VERSION}, dps={DPS}", flush=True)

    rows = []
    all_ok = True
    for p in PRIMES:
        chi = legendre_char(p)
        h = LIT_H[p]
        n_red, forms = reduced_forms_count(p)
        x, y, sgn4, eps = fundamental_unit(p)
        ln_eps = _mp.log(eps)
        target = 2 * h * ln_eps / _mp.sqrt(p)

        L_A = method_digamma(p, chi)
        L_C = method_logsin(p, chi)
        LB, K, tail_est = method_partial_blocks(p, chi)
        dA = abs(L_A - target)
        dC = abs(L_C - target)
        dB = float(abs(LB - target))

        ratio = L_A * _mp.sqrt(p) / ln_eps       # = 2h (старая «измеряемая» величина)
        h_impl = ratio / 2                        # = h — проверка целостности
        h_impl_int = round(float(h_impl))
        int_ok = abs(h_impl - h_impl_int) < _mp.mpf("1e-40") and h_impl_int == h
        xb, yb, sb, epsb = first_plus4_unit_bug(p)
        ratiob = L_A * _mp.sqrt(p) / _mp.log(epsb)

        ok = (dB < 1e-4 and dA < _mp.mpf("1e-30") and dC < _mp.mpf("1e-30")
              and int_ok)
        all_ok = all_ok and ok
        rows.append(dict(p=p, h=h, n_red=n_red, forms=forms, x=x, y=y, sgn4=sgn4,
                         eps=eps, ln_eps=ln_eps, target=target, L_A=L_A, L_C=L_C,
                         LB=LB, K=K, tail_est=tail_est, dA=dA, dC=dC, dB=dB,
                         ratio=ratio, h_impl=h_impl, int_ok=int_ok,
                         bug=(xb, yb, sb), ratiob=ratiob, ok=ok))
        print(f"  p={p:2d}: h={h}, L(A)={_mp.nstr(L_A, 15)}, |A−2hlnε/√p|={_mp.nstr(dA, 3)},"
              f" L√p/(2lnε)={_mp.nstr(h_impl, 15)}", flush=True)

    # ---------------- таблица 1 ----------------
    print("\n=== Таблица 1. Формула 2h·lnε/√p и метод A (дигамма, 60 dps) ===")
    print(" p   h  ε=(x+y√p)/2 (норма)       ln ε           L(1,χ) (A)       |A−формула|")
    for r in rows:
        s4 = "+4" if r["sgn4"] > 0 else "−4"
        eps_s = f"({r['x']}+{r['y']}√{r['p']})/2 ({s4})"
        print(f"{r['p']:2d}   {r['h']}  {eps_s:25s} {_mp.nstr(r['ln_eps'], 12):13s} "
              f"{_mp.nstr(r['L_A'], 16):16s} {_mp.nstr(r['dA'], 3)}")

    # ---------------- таблица 2 ----------------
    print("\n=== Таблица 2. Независимые методы L(1,χ) ===")
    print(" p   A:дигамма (60 dps)    C:лог-синус (60 dps)    B:float-блоки+хвост")
    for r in rows:
        print(f"{r['p']:2d}   {_mp.nstr(r['L_A'], 16):20s} {_mp.nstr(r['L_C'], 16):22s} "
              f"{r['LB']:.12f}")
    print(" отклонения от 2h·lnε/√p:  |A−цель|   |C−цель|   |B−цель|   (остаток B ≲)")
    for r in rows:
        print(f"{r['p']:2d}   {_mp.nstr(r['dA'], 3):12s} {_mp.nstr(r['dC'], 3):12s} "
              f"{r['dB']:.3e}   {r['tail_est']:.1e}")

    # ---------------- таблица 3 ----------------
    print("\n=== Таблица 3. Обратная сверка: h_impl = L·√p/(2 ln ε) и L·√p/ln ε = 2h ===")
    print(" p   h(табл.)  h_impl=L√p/(2lnε)      целое?  L√p/lnε=2h    старый чек (ε, +4 раньше −4)")
    for r in rows:
        xb, yb, sb = r["bug"]
        sb_s = "+4" if sb > 0 else "−4"
        print(f"{r['p']:2d}    {r['h']}        {_mp.nstr(r['h_impl'], 16):20s} "
              f"{'✓' if r['int_ok'] else '✗'}      {_mp.nstr(r['ratio'], 12):8s} "
              f"({xb}+{yb}√{r['p']})/2 ({sb_s}): {_mp.nstr(r['ratiob'], 12)}")

    # ---------------- таблица 4 ----------------
    print("\n=== Таблица 4. Диагностика: приведённые неопределённые формы (НЕ число классов!) ===")
    print("(положительный дискриминант: классы ↔ ЦИКЛЫ форм; у D=17 3 формы при h=1)")
    for r in rows:
        fl = ", ".join(f"({a},{b},{c})" for a, b, c in r["forms"])
        print(f"  p={r['p']:2d}: h={r['h']}, приведённых форм {r['n_red']}: {fl}")

    verdict = "ПОДТВЕРЖДЕНО (8/8)" if all_ok else "НЕ ПОДТВЕРЖДЕНО"
    print(f"\nИТОГ: {verdict}: L(1,χ_p) = 2·h(p)·ln ε_p/√p для всех 8 p ≡ 1 (mod 4);")
    print("      max |метод−формула|: "
          f"A {_mp.nstr(max(r['dA'] for r in rows), 3)}, "
          f"C {_mp.nstr(max(r['dC'] for r in rows), 3)}, "
          f"B {max(r['dB'] for r in rows):.1e}; "
          "h_impl = L√p/(2lnε) — целое (1) с ≥40 знаками.")
    print("ВАЖНО: множитель 2 обязателен; формулировка «L = h·ln ε/√p» (§49, "
          "NUMERIC_ONLY_LIST) его теряет.")
    print("Также: L·√p/ln ε = 2h — целое; «1» для p=5 в старом чеке — следствие ε=φ² "
          "(+4-решение) вместо φ (норма −4).")
    print(f"Полное время: {time.perf_counter() - t0:.2f} c")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
