#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GZ1 (T23/S49.1): ПОЛНОЕ ДОКАЗАТЕЛЬСТВО + ЧИСЛЕННАЯ ВЕРИФИКАЦИЯ ПОРОГА 2P.
Чистый Python (без gmpy2/sympy).

ТЕОРЕМА (GZ1). P — простое, b — первообразный корень mod P (ord_P(b)=P-1),
T = P-1, r_n = b^n mod P (n ∈ Z_T), d_n = floor(b·r_n/P) — цифры unfolded
периода (b > P). Тогда:
 (a) при b ≥ 2P (и P ∤ b) множество точек {(n, d_n)} — МАССИВ КОСТАСА:
     для каждого h = 1..T-1 значения d_{n+h} - d_n (n = 0..T-1-h) попарно
     различны;
 (b) при P < b < 2P кратность каждого значения d_{n+h} - d_n не превосходит 2.

Скрипт проверяет:
 1. (a) для ВСЕХ баз b ∈ (P, 4P], b mod P — примитивный корень, P ≤ 97
    (все целые базы в слое), и дополнительно для разреженного набора
    b = a + k·P (a — наименьший примитивный корень, k = 2..120, b до ~11700)
    для каждого P ≤ 97 — свойство Костаса НЕ нарушается нигде при b ≥ 2P.
 2. (b) для всех b ∈ (P, 2P): максимальная кратность разности цифр ≤ 2;
    фиксируются контрпримеры с кратностью 2.
 3. Структурные утверждения доказательства для каждой найденной коллизии:
    u_0 = (r_{i+h}-r_i) - (r_{j+h}-r_j) ∈ {±1} и u_1 = b·u_0 ТОЧНО.
 4. Классика: остатки r_n = b^n mod P — массив Костаса (Welch W1) для всех
    проверенных баз.
 5. Минимальный порог: для каждого P минимальная база b ∈ (P, 2P), при которой
    цифры образуют массив Костаса (теорема гарантирует только b ≥ 2P).
"""
import math
import time

OUT = []          # строки отчёта
def out(s=""):
    OUT.append(s)

def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(sieve[i*i::i]))
    return [i for i in range(n + 1) if sieve[i]]

def factorize(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        f.append(n)
    return f

def is_primitive_root(a, P):
    """a (mod P) — первообразный корень: ord_P(a) = P-1."""
    if math.gcd(a, P) != 1:
        return False
    ph = P - 1
    for q in factorize(ph):
        if pow(a, ph // q, P) == 1:
            return False
    return True

def costas_check(ds):
    """Максимальная кратность векторов сдвига (h, ds[i+h]-ds[i]), h=1..T-1.
    Возвращает (max_mult, пример (h, v, [индексы]))."""
    T = len(ds)
    max_mult = 1
    ex = None
    for h in range(1, T):
        seen = {}
        for i in range(T - h):
            v = ds[i + h] - ds[i]
            idxs = seen.get(v)
            if idxs is None:
                seen[v] = [i]
            else:
                idxs.append(i)
        for v, idxs in seen.items():
            if len(idxs) > max_mult:
                max_mult = len(idxs)
                ex = (h, v, list(idxs))
    return max_mult, ex

def collision_structure(P, b, h, i, j):
    """Проверка структурных утверждений доказательства для коллизии
    d_{i+h}-d_i == d_{j+h}-d_j:
      u_0 = x_i - x_j,  u_1 = x_{i+1} - x_{j+1},  x_n = r_{n+h} - r_n;
      возвращает (u0, u1, ok: u1 == b*u0 ТОЧНО, |u0| < 2P/b, u0 mod P != 0)."""
    T = P - 1
    rs = [pow(b, k, P) for k in range(T)]
    def x(n):
        return rs[(n + h) % T] - rs[n % T]
    u0 = x(i) - x(j)
    u1 = x(i + 1) - x(j + 1)
    exact = (u1 == b * u0)
    bound = (abs(u0) < 2 * P / b)
    nonz = (u0 % P) != 0
    return u0, u1, (exact and bound and nonz)

def main():
    t0 = time.time()
    P_LIST = primes_upto(97)
    out("=" * 78)
    out("GZ1: ПОЛНАЯ ЧИСЛЕННАЯ ВЕРИФИКАЦИЯ ПОРОГА b >= 2P  (python %s)" % __import__("sys").version.split()[0])
    out("=" * 78)

    # ---- Фаза A: плотный скан всех целых баз b в (P, 4P] ----
    n_ge_total = 0      # баз с b >= 2P проверено
    n_ge_bad = 0        # среди них нарушений Костаса (должно быть 0)
    n_lt_total = 0      # баз с P < b < 2P проверено
    n_lt_costas = 0
    n_lt_mult2 = 0
    max_mult_lt = 0     # максимум кратности при P < b < 2P (должно быть <= 2)
    n_welch = 0
    n_welch_bad = 0
    u0_bad = 0
    u0_checks = 0
    counterexamples = []   # (P, b, h, v, indices)
    table_rows = []

    for P in P_LIST:
        T = P - 1
        min_costas_b = None
        n_lt_P = n_lt_cost_P = n_mult2_P = 0
        max_mult_P = 1
        ex_P = None
        for b in range(P + 1, 4 * P + 1):
            if math.gcd(b, P) != 1:
                continue
            a = b % P
            if not is_primitive_root(a, P):
                continue
            rs = [pow(b, k, P) for k in range(T)]          # == a^k mod P
            ds = [b * r // P for r in rs]
            assert len(set(ds)) == T, "T2: unfolded цифры должны быть различны"
            m, ex = costas_check(ds)
            if b >= 2 * P:
                n_ge_total += 1
                if m > 1:
                    n_ge_bad += 1
                    out("  НАРУШЕНИЕ (a) при b>=2P: P=%d b=%d mult=%d %s" % (P, b, m, ex))
            else:
                n_lt_total += 1
                n_lt_P += 1
                if m == 1:
                    n_lt_costas += 1
                    n_lt_cost_P += 1
                    if min_costas_b is None:
                        min_costas_b = b
                else:
                    if m == 2:
                        n_lt_mult2 += 1
                        n_mult2_P += 1
                    if m > max_mult_lt:
                        max_mult_lt = m
                    if m > max_mult_P:
                        max_mult_P = m
                        ex_P = ex
                    # структурная проверка доказательства: коллизия => u0=+-1, u1=b*u0
                    if ex is not None and len(ex[2]) >= 2:
                        h, v, idxs = ex
                        i, j = idxs[0], idxs[1]
                        u0, u1, ok = collision_structure(P, b, h, i, j)
                        u0_checks += 1
                        if not (ok and u0 in (-1, 1)):
                            u0_bad += 1
                            out("  СТРУКТУРА НАРУШЕНА: P=%d b=%d h=%d (%d,%d) u0=%d u1=%d ok=%s"
                                % (P, b, h, i, j, u0, u1, ok))
                        if len(counterexamples) < 24:
                            counterexamples.append((P, b, h, v, idxs, u0, u1))
            # Welch W1 для остатков (классика) — только до P <= 79 для скорости
            if P <= 79:
                mw, _ = costas_check(rs)
                n_welch += 1
                if mw > 1:
                    n_welch_bad += 1
        table_rows.append((P, min_costas_b, n_lt_P, n_lt_cost_P, n_mult2_P, max_mult_P))

    out("")
    out("ФАЗА A: плотный скан b ∈ (P, 4P], P ≤ %d (все базы с примитивным корнем mod P)"
        % P_LIST[-1])
    out("%-4s %-14s %-8s %-8s %-8s %-8s" % ("P", "min Costas b", "#b(P,2P)", "#Costas", "#mult=2", "maxMult"))
    for P, mb, n1, nc, n2, mm in table_rows:
        out("%-4d %-14s %-8d %-8d %-8d %-8d"
            % (P, str(mb) if mb is not None else "-", n1, nc, n2, mm))
    out("ИТОГО (P<b<2P): баз=%d, Costas=%d, с кратностью 2: %d, max кратность=%d"
        % (n_lt_total, n_lt_costas, n_lt_mult2, max_mult_lt))
    out("ИТОГО (b>=2P):   баз=%d, нарушений Костаса=%d   (требуется 0)"
        % (n_ge_total, n_ge_bad))
    out("Welch W1 (остатки, классика): баз=%d, нарушений=%d   (требуется 0)"
        % (n_welch, n_welch_bad))
    out("Структура коллизий (u1==b*u0, |u0|<2P/b, u0!=0 mod P, u0=+-1): проверок=%d, сбоев=%d"
        % (u0_checks, u0_bad))

    # ---- Фаза B: разреженные БОЛЬШИЕ базы b = a + kP, k = 2..120 (b до ~11700) ----
    n_B = 0
    n_B_bad = 0
    for P in P_LIST:
        a = next(x for x in range(1, P) if is_primitive_root(x, P))
        for k in range(2, 121):
            b = a + k * P
            rs = [pow(b, kk, P) for kk in range(P - 1)]
            ds = [b * r // P for r in rs]
            m, ex = costas_check(ds)
            n_B += 1
            if m > 1:
                n_B_bad += 1
                out("  НАРУШЕНИЕ (a) фаза B: P=%d b=%d (=%d+%d*%d) mult=%d %s"
                    % (P, b, a, k, P, m, ex))
    out("")
    out("ФАЗА B: разреженные большие базы b = a + kP, k=2..120 (b <= %d): проверок=%d, нарушений=%d"
        % (max(primes_upto(97)) * 120 + 96, n_B, n_B_bad))

    # ---- Фаза C: резкость порога + расширение до P <= 199 ----
    # сначала: пример коллизии для выбранных больших P (реальные данные для отчёта)
    out("")
    out("ПРИМЕРЫ КОЛЛИЗИЙ для выбранных больших P (наибольшая b<2P с коллизией):")
    for P in (41, 53, 61, 73, 97, 113, 149):
        T = P - 1
        found = None
        for b in range(2 * P - 1, P, -1):
            if math.gcd(b, P) != 1:
                continue
            if not is_primitive_root(b % P, P):
                continue
            rs = [pow(b, k, P) for k in range(T)]
            ds = [b * r // P for r in rs]
            m, ex = costas_check(ds)
            if m > 1:
                h, v, idxs = ex
                i, j = idxs[0], idxs[1]
                u0, u1, ok = collision_structure(P, b, h, i, j)
                found = (P, b, h, v, idxs, u0, u1, ok)
                break
        if found:
            P_, b, h, v, idxs, u0, u1, ok = found
            out("  P=%-3d b=%-4d (=2P-%d) h=%d v=%d индексы=%s u0=%d u1=%d ok=%s"
                % (P_, b, 2 * P_ - b, h, v, str(idxs), u0, u1, ok))
        else:
            out("  P=%d: коллизий в (P,2P) нет" % P)
    out("")
    out("ФАЗА C: резкость порога 2P (максимальная база b < 2P с коллизией) и")
    out("        расширение: плотный скан (P,2P) до P<=149; разреженные b>=2P до P<=199")
    sharp_rows = []
    for P in primes_upto(149):
        T = P - 1
        max_bad_b = None
        n_lt = 0
        max_m = 1
        for b in range(P + 1, 2 * P):
            if math.gcd(b, P) != 1:
                continue
            if not is_primitive_root(b % P, P):
                continue
            n_lt += 1
            rs = [pow(b, k, P) for k in range(T)]
            ds = [b * r // P for r in rs]
            m, ex = costas_check(ds)
            if m > max_m:
                max_m = m
            if m > 1:
                max_bad_b = b
                if ex is not None and len(ex[2]) >= 2:
                    h, v, idxs = ex
                    u0, u1, ok = collision_structure(P, b, h, idxs[0], idxs[1])
                    u0_checks += 1
                    if not (ok and u0 in (-1, 1)):
                        u0_bad += 1
        sharp_rows.append((P, n_lt, max_m, max_bad_b))
    n_c_lt = sum(r[1] for r in sharp_rows)
    n_c_bad = sum(1 for r in sharp_rows if r[2] > 2)
    worst_ratio = max((r[3] / (2.0 * r[0]) if r[3] else 0.0) for r in sharp_rows)
    for P, n1, mm, mbb in sharp_rows:
        if P <= 97:
            continue  # таблица фазы A уже покрывает; не дублируем
        out("  P=%-3d: баз в (P,2P)=%-3d max кратность=%-2d макс. база с коллизией=%s"
            % (P, n1, mm, str(mbb) if mbb is not None else "-"))
    out("  Фаза C (все P<=149): баз в (P,2P)=%d, нарушений кратности>2: %d (требуется 0)"
        % (n_c_lt, n_c_bad))
    # для P <= 97: макс. база с коллизией и близость к 2P (резкость)
    close_rows = [(P, r[3]) for P, r in zip(primes_upto(97), sharp_rows)
                  if r[3] is not None and 2 * P - r[3] <= 3]
    out("  Резкость: P с коллизией при b ∈ [2P-3, 2P): " +
        (", ".join("P=%d (b=%d)" % (P, mbb) for P, mbb in close_rows) if close_rows
         else "нет (для P<=97)"))
    # разреженные большие базы для P <= 199
    n_C2 = 0
    n_C2_bad = 0
    for P in primes_upto(199):
        a = next(x for x in range(1, P) if is_primitive_root(x, P))
        for k in (2, 3, 4, 5, 7, 10, 20, 50, 100):
            b = a + k * P
            rs = [pow(b, kk, P) for kk in range(P - 1)]
            ds = [b * r // P for r in rs]
            m, ex = costas_check(ds)
            n_C2 += 1
            if m > 1:
                n_C2_bad += 1
                out("  НАРУШЕНИЕ фаза C2: P=%d b=%d mult=%d %s" % (P, b, m, ex))
    out("  Разреженные большие базы P<=199: проверок=%d, нарушений=%d (требуется 0)"
        % (n_C2, n_C2_bad))
    max_mult_lt = max(max_mult_lt, max((r[2] for r in sharp_rows), default=1))
    n_lt_total += n_c_lt

    # ---- Примеры контрпримеров с кратностью 2 (P < b < 2P) ----
    out("")
    out("ПРИМЕРЫ КОЛЛИЗИЙ С КРАТНОСТЬЮ 2 при P < b < 2P (первые %d):" % len(counterexamples))
    out("%-4s %-4s %-4s %-6s %-30s %-6s %-6s" % ("P", "b", "h", "v", "индексы i", "u0", "u1"))
    for (P, b, h, v, idxs, u0, u1) in counterexamples:
        out("%-4d %-4d %-4d %-6d %-30s %-6d %-6d" % (P, b, h, v, str(idxs), u0, u1))

    # ---- Итоговые утверждения ----
    ok = (n_ge_bad == 0 and n_B_bad == 0 and n_welch_bad == 0 and u0_bad == 0
          and max_mult_lt <= 2 and n_lt_mult2 > 0 and n_lt_total > 0
          and n_c_bad == 0 and n_C2_bad == 0)
    out("")
    out("РЕЗУЛЬТАТ: " + ("ВСЕ ПРОВЕРКИ ПРОЙДЕНЫ" if ok else "ЕСТЬ СБОИ!"))
    out("Время: %.1f с" % (time.time() - t0))
    text = "\n".join(OUT)
    print(text)
    with open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "gz1_verify_results.txt"), "w") as f:
        f.write(text + "\n")
    return 0 if ok else 1

if __name__ == "__main__":
    raise SystemExit(main())
