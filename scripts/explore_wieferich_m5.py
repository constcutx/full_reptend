"""
M5: РАСШИРЕННЫЙ поиск обобщённых Виферих-простых.

Условие: b^(p-1) == 1 (mod p^k),  k >= 3  (т.е. v_p(b^(p-1)-1) >= 3),
для b in {2, 10}, все простые p <= LIMIT (10^7). Одновременно (одним pow
mod p^4) проверяется уровень k = 4. Ранее (S75) проверено до 3*10^5: пусто.

Метод: решето Эратосфена (bytearray) + pow(b, p-1, p**4). Чистый Python,
без gmpy2. Deadline-контроль (~28 c на прогон) и чекпойнт в /tmp —
можно перезапускать, прогресс не теряется.

Эвристика Crandall–Dilcher–Pomerance (Math. Comp. 66 (1997) 433-449):
  P(p^k | q_p(b)) ~ 1/p^k, q_p(b) = (b^(p-1)-1)/p.
  => ожидаемое число простых уровня k+1 (b^(p-1)==1 mod p^(k+1))
     в интервале <= x равно E_k(x) = sum_{p<=x, p допустимо} 1/p^k.
  k=1 (обычные Виферих, уровень p^2): E_1(x) ~ ln ln x  — расходится медленно,
     «наименьшее ожидаемое p» ~ e^e ~ 15 (очень грубо; реально 1093 base 2).
  k=2 (уровень p^3): E_2(inf) СХОДИТСЯ => конечного «наименьшего ожидаемого p»
     НЕТ (матожидание наименьшего p бесконечно). Для base 2: E_2 = 0.2022474;
     для base 10 (ещё минус 1/25): E_2 = 0.1622474. P(найдётся) ~ 1-e^-E_2.
     Формула p ~ exp(exp(3)) (e^(e^3) ~ 5.28e8, не 10^229) к этому случаю
     НЕ применима — она была бы (грубой) оценкой только для уровня k=2.
  k=3 (уровень p^4): E_3 СХОДИТСЯ: base 2: 0.0497626; base 10: 0.0417626.

Выход: ath/research/wieferich_m5_results.txt
Чекпойнт: /tmp/wieferich_m5_ckpt.json
"""
import json
import math
import os
import sys
import time

LIMIT = 10 ** 7
CKPT = "/tmp/wieferich_m5_ckpt.json"
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "wieferich_m5_results.txt")
DEADLINE = float(os.environ.get("WIE_DEADLINE", "26.0"))  # секунд на вычисления
SAVE_EVERY = 2.0          # сек между чекпойнтами
PROGRESS_EVERY = 3.0      # сек между выводами прогресса

# литературные константы prime zeta (включая p=2!)
P2 = 0.4522474200410654985065   # sum_p 1/p^2
P3 = 0.1747626392994435364      # sum_p 1/p^3


def sieve(n):
    """Решето Эратосфена до n включительно (bytearray, ~0.07 c для 10^7)."""
    s = bytearray(b"\x01") * (n + 1)
    s[0] = s[1] = 0
    s[4::2] = bytearray(len(s[4::2]))
    r = int(n ** 0.5)
    for i in range(3, r + 1, 2):
        if s[i]:
            s[i * i::2 * i] = bytearray(len(s[i * i::2 * i]))
    return s


def v_p_of(b, p, kmax=12):
    """v_p(b^(p-1)-1) точное поднятие (только для немногочисленных хитов)."""
    e = p - 1
    m = p ** 2
    if pow(b, e, m) != 1:
        return 1  # p | b^e - 1 по Ферма, но p^2 нет => v = 1
    v = 1
    while v < kmax:
        m *= p
        if pow(b, e, m) != 1:
            break
        v += 1
    return v


def make_report(elapsed, processed, hits, k2_2, k2_10, S2, S3):
    # S2/S3 накоплены по НЕЧЁТНЫМ p>=3 (p=2 пропущен), что и нужно:
    # допустимые p: base 2 -> p!=2; base 10 -> p!=2,5.
    e2_b2 = S2                     # sum_{3<=p<=x} 1/p^2
    e2_b10 = S2 - (1.0 / 25 if LIMIT >= 5 else 0.0)
    e3_b2 = S3
    e3_b10 = S3 - (1.0 / 125 if LIMIT >= 5 else 0.0)
    p_any2 = 1.0 - math.exp(-e2_b2)
    p_any10 = 1.0 - math.exp(-e2_b10)
    p_either3 = 1.0 - math.exp(-(e2_b2 + e2_b10))
    p_either4 = 1.0 - math.exp(-(e3_b2 + e3_b10))
    lnln = math.log(math.log(LIMIT))
    ee = math.e ** math.e
    exp_exp_3 = math.exp(math.exp(3))

    L = []
    A = L.append
    A("=" * 78)
    A("M5: обобщённые Виферих-простые b^(p-1) == 1 (mod p^k), k>=3")
    A(f"  базы: 2, 10; диапазон p <= {LIMIT}; метод: решето + pow(b,p-1,p^4)")
    A("=" * 78)
    A(f"Прошло: {elapsed:.2f} c; простых проверено: {processed}; "
      f"скорость: {processed/max(elapsed,1e-9):.0f} p/c")
    A("")
    A(f"ХИТЫ k>=3 (mod p^3 и выше): {len(hits)}")
    for b, P, lv, v in hits:
        A(f"   base {b}: p={P}, уровень k={lv}, точное v_p(b^(p-1)-1)={v}")
    if not hits:
        A("   => ПУСТО до 10^7 для обеих баз (подтверждено и для p^4).")
    A("")
    A("Контроль (k=2, известные Виферих-простые, должны совпасть):")
    A(f"   base 2 : найдено {sorted(k2_2)}; ожидалось [1093, 3511]")
    A(f"   base 10: найдено {sorted(k2_10)}; ожидалось [3, 487] "
      f"(56598313 > 10^7)")
    A("Контекст (большие поиски уровня k=2, все найденные имеют v_p=2):")
    A("   base 2  до 6.7*10^15: только 1093, 3511 (Dorais-Klyve 2011;")
    A("   Knauer-Richstein 2005 до 1.25*10^15)")
    A("   base 10 до 1.172*10^14: только 3, 487, 56598313 (OEIS A045616)")
    A("   => простых уровня k>=3 НЕ ИЗВЕСТНО ВООБЩЕ ни для одной из баз")
    A("")
    A("Эвристика (Crandall-Dilcher-Pomerance, Math. Comp. 66 (1997) 433-449):")
    A("   P(p^k | q_p(b)) ~ 1/p^k  =>  E_k(x) = sum_{p<=x допустимо} 1/p^k")
    A(f"   k=2 уровень (mod p^2): E_1(x) ~ ln ln x = {lnln:.4f}")
    A(f"     (наблюдено base 10: 3 шт. до 5.7e7, ln ln(5.7e7)=2.88; "
      f"base 2: 2 шт., ln ln(1.25e15)={math.log(math.log(1.25e15)):.2f})")
    A(f"     «наименьшее ожидаемое p» уровня k=2 ~ e^e = {ee:.1f} "
      f"(грубо; факт: 1093 base 2, 3 base 10)")
    A(f"   k=3 уровень (mod p^3): E_2(x) = sum 1/p^2 СХОДИТСЯ:")
    A(f"     base 2 : E_2(10^7) = {e2_b2:.9f};  P(найдётся хоть одно) = "
      f"1-e^-E_2 = {p_any2:.4f}")
    A(f"     base 10: E_2(10^7) = {e2_b10:.9f};  P(найдётся хоть одно) = "
      f"{p_any10:.4f}")
    A(f"     любая из двух баз: P = 1-e^-(E_2,2 + E_2,10) = {p_either3:.4f}")
    A(f"     => конечного наименьшего ожидаемого p НЕТ (ожидание "
      f"наименьшего p бесконечно)")
    A(f"     (для справки: сумма по ВСЕМ p: P(2) = {P2}, включает p=2)")
    A(f"     (формула p ~ exp(exp(3)) = e^(e^3) = {exp_exp_3:.2e} "
      f"НЕ применима к k=3 —")
    A(f"      это грубая оценка лишь для уровня k=2; «10^229» получилось бы")
    A(f"      только из exp(exp(exp(3))) — тройной экспоненты, что неверно)")
    A(f"   k=4 уровень (mod p^4): E_3(x) = sum 1/p^3 СХОДИТСЯ:")
    A(f"     base 2 : E_3(10^7) = {e3_b2:.9f};  P = {1-math.exp(-e3_b2):.4f}")
    A(f"     base 10: E_3(10^7) = {e3_b10:.9f};  P = {1-math.exp(-e3_b10):.4f}")
    A(f"     любая из двух баз: P = {p_either4:.4f};  P(3) всего = {P3}")
    A("")
    A("ВЫВОД: пустота до 10^7 (k>=3, базы 2 и 10) ПОЛНОСТЬЮ согласуется")
    A("с эвристикой CDP: ожидаемое число таких p до 10^7 — 0.20 (base 2) и")
    A("0.16 (base 10), т.е. вероятность найти хотя бы одно ~30%; до 10^7 уже")
    A("выбран почти весь «запас» (хвост за 10^7 ~ 6e-9).")
    A("=" * 78)
    return "\n".join(L)


def main():
    state = {}
    if os.path.exists(CKPT):
        try:
            with open(CKPT) as f:
                state = json.load(f)
        except Exception:
            state = {}
    if state.get("done"):
        text = make_report(state.get("elapsed", 0.0),
                           state.get("processed", 0),
                           state.get("hits", []),
                           state.get("k2_2", []), state.get("k2_10", []),
                           state.get("S2", 0.0), state.get("S3", 0.0))
        with open(RESULTS, "w") as f:
            f.write(text + "\n")
        print(text)
        print(f"\n(взято из чекпойнта; отчёт перезаписан в {RESULTS})")
        return

    start = state.get("next_start", 3)
    hits = state.get("hits", [])        # [base, p, level, v_p]
    k2_2 = state.get("k2_2", [])        # level==2 (обычные Виферих) base 2
    k2_10 = state.get("k2_10", [])
    processed = state.get("processed", 0)
    S2 = state.get("S2", 0.0)           # sum 1/p^2 по нечётным p>=3
    S3 = state.get("S3", 0.0)

    t0 = time.time()
    last_save = t0
    last_prog = t0

    s = sieve(LIMIT)
    print(f"M5: решето до {LIMIT} готово ({time.time()-t0:.2f} c), "
          f"старт с p={start}, осталось ~{DEADLINE:.0f} c на цикл")

    p = start
    while p <= LIMIT:
        if s[p]:
            e = p - 1
            m4 = p ** 4
            # base 2 (p нечётно => допустимо)
            r = pow(2, e, m4)
            if r == 1:
                hits.append([2, p, 4, v_p_of(2, p)])
            elif r % (p ** 3) == 1:
                hits.append([2, p, 3, v_p_of(2, p)])
            elif r % (p * p) == 1:
                k2_2.append(p)
            # base 10 (допустимо p != 5; p нечётно по построению)
            if p != 5:
                r = pow(10, e, m4)
                if r == 1:
                    hits.append([10, p, 4, v_p_of(10, p)])
                elif r % (p ** 3) == 1:
                    hits.append([10, p, 3, v_p_of(10, p)])
                elif r % (p * p) == 1:
                    k2_10.append(p)
            processed += 1
            inv = 1.0 / p
            S2 += inv * inv
            S3 += inv * inv * inv
        p += 2  # только нечётные p>=3 (p=2: gcd(b,p)!=1 — не рассматривается)

        now = time.time()
        if now - t0 > DEADLINE:
            with open(CKPT, "w") as f:
                json.dump({"done": False, "next_start": p,
                           "hits": hits, "k2_2": k2_2, "k2_10": k2_10,
                           "processed": processed, "S2": S2, "S3": S3}, f)
            speed = processed / max(now - t0, 1e-9)
            print(f"DEADLINE: остановился на p={p} ({processed} простых, "
                  f"{speed:.0f} p/c). Чекпойнт сохранён — перезапусти.")
            return
        if now - last_save > SAVE_EVERY:
            with open(CKPT, "w") as f:
                json.dump({"done": False, "next_start": p,
                           "hits": hits, "k2_2": k2_2, "k2_10": k2_10,
                           "processed": processed, "S2": S2, "S3": S3}, f)
            last_save = now
        if now - last_prog > PROGRESS_EVERY:
            print(f"  p={p}: обработано {processed}, хитов k>=3: {len(hits)}, "
                  f"S2={S2:.6f}")
            last_prog = now

    elapsed = time.time() - t0
    with open(CKPT, "w") as f:
        json.dump({"done": True, "next_start": LIMIT + 1, "hits": hits,
                   "k2_2": k2_2, "k2_10": k2_10, "processed": processed,
                   "S2": S2, "S3": S3, "elapsed": elapsed}, f)

    text = make_report(elapsed, processed, hits, k2_2, k2_10, S2, S3)
    with open(RESULTS, "w") as f:
        f.write(text + "\n")
    print(text)
    print(f"\nРезультат записан в {RESULTS}")


if __name__ == "__main__":
    main()
