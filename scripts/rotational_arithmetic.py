#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rotational_arithmetic.py — ROTARITH: «умножение как сдвиг» от разрядов до колец.

Идея пользователя: «можно быстрее считать за счёт замены умножения на сдвиг;
в классических системах, видимо, только бинарные варианты, но и это немало».

Скрипт проверяет идею на трёх уровнях (все числа — из этого прогона):
  1) позиционная запись: ×b^k = сдвиг записи на k разрядов (любая база b);
  2) кольца Z/(b^n − 1) и Z/(b^n + 1): ×b = ЦИКЛИЧЕСКИЙ ПОВОРОТ разрядов
     (b^n ≡ 1) и «негациклический» поворот с отрицанием (b^n ≡ −1);
  3) скорость: приведение по модулю b^k − 1 блок-суммами вместо деления
     («casting out nines»: 9, 99, 999999 = 10^6−1), поворот вместо умножения
     на степени базы, фолдинг для 2^61−1 / 2^64−1 (one's complement, DWT/FFT),
     ротационная машина цифр 1/p (сдвиг + сравнение + вычитание),
     BCD/тетрадный поворот.

Каждый раздел печатает проверки (OK/FAIL + assert) и замеры времени.
Запуск:  python3 ath/research/rotational_arithmetic.py [--no-log]
Лог:     ath/research/rotational_arithmetic_run.txt (пишется рядом со скриптом)
"""

from __future__ import annotations

import argparse
import platform
import random
import struct
import sys
import time
from pathlib import Path

try:  # Python 3.11+: снимаем лимит на int<->str для 10^5-значных чисел
    sys.set_int_max_str_digits(0)
except AttributeError:
    pass

SEED = 20260913
SEP = "=" * 78
DIGITS = "0123456789abcdefghijklmnopqrstuvwxyz"


class _Tee:
    """Дублирование stdout в файл лога."""

    def __init__(self, *streams):
        self.streams = streams

    def write(self, data):
        for s in self.streams:
            s.write(data)

    def flush(self):
        for s in self.streams:
            s.flush()


def section(n, title):
    print()
    print(SEP)
    print(f"{n}. {title}")
    print(SEP)


def check(label, ok, extra=""):
    print(f"  [{'OK ' if ok else 'FAIL'}] {label}" + (f" — {extra}" if extra else ""))
    if not ok:
        raise AssertionError(f"проверка не прошла: {label}")


def bench(fn, reps):
    fn()
    t0 = time.perf_counter()
    for _ in range(reps):
        fn()
    return (time.perf_counter() - t0) / reps


def us(t):
    return f"{t * 1e6:.1f}us"


def ms(t):
    return f"{t * 1e3:.3f}ms"


def to_digits(x, n, b):
    """n младших разрядов x по базе b, старший первым."""
    ds = [0] * n
    for i in range(n - 1, -1, -1):
        ds[i] = x % b
        x //= b
    assert x == 0, "число не влезло в n разрядов"
    return ds


def from_digits(ds, b):
    v = 0
    for d in ds:
        v = v * b + d
    return v


def rot_left(ds, k):
    """Циклический сдвиг списка разрядов на k влево."""
    k %= len(ds)
    return list(ds) if k == 0 else ds[k:] + ds[:k]


def digits_str(ds):
    return "".join(DIGITS[d] for d in ds)


def factorize(x):
    f = []
    d = 2
    while d * d <= x:
        while x % d == 0:
            f.append(d)
            x //= d
        d += 1
    if x > 1:
        f.append(x)
    return f


def fmt_factor(x):
    fs = factorize(x)
    parts = []
    for p in sorted(set(fs)):
        c = fs.count(p)
        parts.append(str(p) if c == 1 else f"{p}^{c}")
    return "·".join(parts)


def ord_mod(b, p):
    x = 1
    for t in range(1, p + 1):
        x = x * b % p
        if x == 1:
            return t
    return None


def dlog_base(b, p, y):
    """min d>=1: b^d ≡ y (mod p), перебором (p мало)."""
    x = 1
    for d in range(1, p + 1):
        x = x * b % p
        if x == y:
            return d
    return None


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def is_perfect_power(x):
    """x == b^n, b>=2, n>=2?"""
    if x < 4:
        return False
    n = 2
    while 2 ** n <= x:
        r = round(x ** (1.0 / n))
        for b in range(max(2, r - 2), r + 3):
            if b ** n == x:
                return True
        n += 1
    return False


# --------------------------------------------------------------- блок-суммы
def block_sum(s, k):
    """Σ k-значных блоков строки s (выравнивание от младших разрядов)."""
    pad = (-len(s)) % k
    sp = ("0" * pad) + s
    return sum(int(sp[i:i + k]) for i in range(0, len(sp), k))


def alt_block_sum(s, k):
    """Σ (−1)^i·(k-значный блок) — для модулей b^k + 1."""
    pad = (-len(s)) % k
    sp = ("0" * pad) + s
    total = 0
    j = 0
    for i in range(len(sp) - k, -1, -k):
        v = int(sp[i:i + k])
        total += v if j % 2 == 0 else -v
        j += 1
    return total


def digit_sum_count(s):
    """Сумма десятичных цифр через C-уровневые str.count (без int(s))."""
    return sum(s.count(d) * int(d) for d in "123456789")


# --------------------------------------------------------------- фолдинг
def fold_shift(x, n):
    """x mod (2^n − 1) фолдингом x = (x & M) + (x >> n).  Возвращает (y, итераций)."""
    M = (1 << n) - 1
    it = 0
    while x > M:
        x = (x & M) + (x >> n)
        it += 1
    if x >= M:
        x -= M
        it += 1
    return x, it


def fold_words64(x):
    """mod (2^64 − 1) суммой 64-битных слов (модель one's complement / RFC 1071)."""
    w = 64
    W = (x.bit_length() + w - 1) // w or 1
    words = struct.unpack("<%dQ" % W, x.to_bytes(8 * W, "little"))
    s = sum(words)
    M = (1 << w) - 1
    while s > M:
        s = (s & M) + (s >> w)
    if s >= M:
        s -= M
    return s


# --------------------------------------------------------------- 1/p машина
def rotate_divide(p):
    """Длинное деление 1/p как «ротационная машина»: r←10r; d вычитаний p; r←r−d·p.

    Возвращает (digits, remainders, shifts, subs, cmps).  Цикл до r == 1.
    """
    r = 1
    digits = []
    rems = []
    shifts = subs = cmps = 0
    while True:
        r *= 10
        shifts += 1
        d = 0
        cmps += 1
        while r >= p:
            r -= p
            d += 1
            subs += 1
            cmps += 1
        digits.append(d)
        rems.append(r)
        if r == 1:
            break
        if len(digits) > 4 * p:
            raise RuntimeError("период не найден")
    return digits, rems, shifts, subs, cmps


# =====================================================================  1
def sec1():
    section(1, "БАЗОВЫЙ ФАКТ: ×b^k = СДВИГ РАЗРЯДОВ В ЛЮБОЙ БАЗЕ b")
    print("В позиционной системе с базой b: x·b^k = запись x, сдвинутая на k разрядов")
    print("влево (дописать k нулей справа).  Это ТОЧНОЕ равенство, не приближение.")
    print()
    print("  база b | сдвиг на k разрядов     | аппаратная цена              | где применяется")
    print("  -------+-------------------------+------------------------------+---------------------------")
    print("   2     | << k бит                | 1 такт (barrel shifter)      | ВСЁ: x86 SHL/SAL, ARM LSL, регистры")
    print("   8, 16  | << 3k, << 4k бит        | тоже бесплатно               | микроконтроллеры, адресация, hex")
    print("   10     | сдвиг k тетрад (BCD)    | serial shift по тетрадам     | IBM z packed decimal, калькуляторы, касса")
    print("   3      | сдвиг k тритов          | массового железа нет         | Сетунь (1958), экзотика")
    print("   60     | сдвиг k 60-ричных цифр  | только руками/таблицами      | Вавилон (историческое)")
    print("   любая b| сдвиг цифровой записи   | 0, если цифры в своих слотах | «блочные» системы: base 2^30 (CPython), 10^9 (GMP)")
    print()

    x = 12345
    cases = [(2, 3), (3, 2), (10, 3), (16, 2), (8, 1), (60, 1)]
    print(f"  x = {x}: проверка «сдвинул запись — умножил на b^k»:")
    for b, k in cases:
        n = 1
        t = x
        while t >= b:
            t //= b
            n += 1
        before = to_digits(x, n, b)
        after = before + [0] * k
        mult = from_digits(after, b)
        ok = mult == x * b ** k
        bs = digits_str(before) if b <= 16 else str(before)
        as_ = digits_str(after) if b <= 16 else str(after)
        check(f"база {b:>2}, k={k}: запись {bs} → {as_}", ok, f"{x}·{b}^{k} = {mult}")
    print()

    # обратная сторона: НЕ степени базы сдвигом не берутся
    x = 12345
    check("×7 — НЕ сдвиг, но = (x<<3) − x (base 2)", x * 7 == (x << 3) - x)
    check("×10 — НЕ сдвиг base 2, но = (x<<3) + (x<<1)",
          x * 10 == (x << 3) + (x << 1))
    check("×999 — НЕ сдвиг, но = x·1000 − x", x * 999 == x * 1000 - x)
    print("  Итог: чистый сдвиг даёт только множитель b^k (в своей базе). Для произвольной")
    print("  константы c работает shift-and-add (бинарный метод / NAF): c = Σ ±2^{e_i};")
    print("  так и устроены аппаратные умножители и strength reduction в компиляторах.")
    print("  Именно поэтому «в классических системах» выжил бинарный случай: для b=2")
    print("  сдвиг — это и есть машинная операция, для b=10 в бинарной машине ×10^k")
    print("  приходится набирать shift-and-add'ами (×10 = 2 сдвига + 1 сложение).")


# =====================================================================  2
def sec2():
    section(2, "КОЛЬЦА Z/(b^n ∓ 1): ×b = ЦИКЛИЧЕСКИЙ / НЕГАЦИКЛИЧЕСКИЙ ПОВОРОТ")
    print("(b^n − 1):  b^n ≡ 1.  x·b = (сдвиг влево на разряд) + (старший разряд → младший).")
    print("(b^n + 1):  b^n ≡ −1. x·b = сдвиг + (старший разряд со знаком МИНУС в младший).")
    print()

    # --- классические примеры
    x, b, n = 142857, 10, 6
    M = b ** n - 1
    y = (x * b) % M
    ds = to_digits(x, n, b)
    r = from_digits(rot_left(ds, 1), b)
    check("b=10, n=6: 142857·10 mod 999999 = 428571 = rotl(142857)",
          y == r == 428571, f"{digits_str(ds)} → {digits_str(to_digits(r, n, b))}")
    check("b=10, n=6: 10^6 mod 999999 = 1 (переполнение заворачивается)",
          10 ** 6 % 999999 == 1)
    check("b=10, n=6: 100000·10 mod 999999 = 1 = rotl(100000) (ведущий ноль)",
          (100000 * 10) % M == 1 == from_digits(rot_left(to_digits(100000, n, b), 1), b))

    xb, nb = 0b10110100, 8
    Mb = 2 ** nb - 1
    yb = (xb * 2) % Mb
    rbs = from_digits(rot_left(to_digits(xb, nb, 2), 1), 2)
    check("b=2, n=8: 0b10110100·2 mod 255 = rotl = 0b01101001",
          yb == rbs == 0b01101001, f"{xb:08b} → {rbs:08b} = {rbs}")

    # --- негациклический (b^n + 1)
    M2 = b ** n + 1
    y2 = (x * b) % M2
    high, low = divmod(x, b ** (n - 1))
    model2 = (low * b - high) % M2
    check("b=10, n=6: 142857·10 mod 10^6+1 = 428569 = 428570 − 1 (отрицание)",
          y2 == model2 == 428569, "сдвиг дал 428570, старший разряд 1 вычтен")
    high8, low8 = divmod(xb, 2 ** (nb - 1))
    model8 = (low8 * 2 - high8) % (2 ** nb + 1)
    check("b=2, n=8: 0b10110100·2 mod 257 = 0b01100111 = rotl со снятым MSB",
          (xb * 2) % (2 ** nb + 1) == model8 == 0b01100111,
          "103 = 104 − 1 (MSB=1)")
    check("b=10, n=6: ×b^n = −x в Z/(b^n+1): 142857·10^6 mod 1000001 = 857144",
          (x * 10 ** 6) % 1000001 == 1000001 - x, "b^n ≡ −1")

    # --- массовые случайные проверки обоих колец
    rnd = random.Random(SEED + 2)
    cnt = 0
    for (bb, nn) in [(2, 8), (3, 5), (10, 6), (7, 4), (16, 3)]:
        m1 = bb ** nn - 1
        m2 = bb ** nn + 1
        for _ in range(50):
            xx = rnd.randrange(bb ** nn)
            k = rnd.randrange(1, nn)
            dsx = to_digits(xx, nn, bb)
            assert (xx * bb ** k) % m1 == from_digits(rot_left(dsx, k), bb)
            hi, lo = divmod(xx, bb ** (nn - k))
            assert (xx * bb ** k) % m2 == (lo * bb ** k - hi) % m2
            cnt += 1
    check("250 случайных проверок (5 колец × 50): оба тождества", True,
          f"{cnt}/250 циклических + {cnt}/250 негациклических")

    # --- порядки и неподвижные точки
    check("порядок ×10 в Z/(10^6−1) равен 6: 10^k ≠ 1 при k<6",
          all(pow(10, k, 999999) != 1 for k in range(1, 6)) and pow(10, 6, 999999) == 1)
    check("порядок ×10 в Z/(10^6+1) равен 12",
          all(pow(10, k, 1000001) != 1 for k in range(1, 12))
          and pow(10, 6, 1000001) == 1000000 and pow(10, 12, 1000001) == 1)
    check("неподвижные точки поворота: 123123 (rotl 3), 777777 (rotl 1); 999999 ≡ 0",
          (123123 * 1000) % 999999 == 123123
          and (777777 * 10) % 999999 == 777777
          and (999999 * 10) % 999999 == 0)
    print()
    print("  Полиномиальная аналогия: Z[b]/(b^n ∓ 1) — циклическая/негациклическая свёртка;")
    print("  FFT-умножение Шёнхаге–Штрассена живёт в x^n+1 (с «twist»), DWT в GIMPS —")
    print("  в 2^p−1 (перенос заворачивается в младшие разряды).")


# =====================================================================  3
def sec3():
    section(3, "СКОРОСТЬ-1: ПРИВЕДЕНИЕ mod (b^k − 1) БЛОКАМИ vs ДЕЛЕНИЕ")
    print("Тождество: N = Σ a_i·b^(ki) ≡ Σ a_i (mod b^k−1) — сумма k-значных блоков,")
    print("итерируемая до < b^k−1.  Это классическое «casting out nines» (выбрасывание девяток).")
    print("Наши случаи: k=1 → 9, k=2 → 99, k=3 → 999, k=6 → 999999 = 10^6−1.")
    print()
    check("999999 = 10^6−1 = 3^3·7·11·13·37", fmt_factor(999999) == "3^3·7·11·13·37",
          fmt_factor(999999))
    check("1001 = 10^3+1 = 7·11·13", fmt_factor(1001) == "7·11·13", fmt_factor(1001))
    check("999 = 10^3−1 = 3^3·37", fmt_factor(999) == "3^3·37", fmt_factor(999))
    check("142857 = (10^6−1)/7 = 3^3·11·13·37", fmt_factor(142857) == "3^3·11·13·37")

    rnd = random.Random(SEED + 3)
    print()
    print("  ЗАМЕРЫ (Python %s, bigint): строка цифр → остаток; усреднение по повторам."
          % platform.python_version())
    print("  T — число десятичных цифр.  В скобках — отношения времён.")
    print()
    hdr = (f"  {'T':>7} | {'int(s)':>10} | {'X % 999999':>11} | {'int(s)+%':>10} | "
           f"{'блоки k=6':>10} | {'e2e: блоки vs bigint':>20}")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    table = []
    for T in (10 ** 3, 10 ** 4, 10 ** 5):
        s = "".join(rnd.choice("0123456789") for _ in range(T))
        X = int(s)
        assert block_sum(s, 6) % 999999 == X % 999999
        assert block_sum(s, 2) % 99 == X % 99
        assert digit_sum_count(s) % 9 == X % 9
        reps = max(3, 300_000 // T)
        t_conv = bench(lambda: int(s), max(3, reps // 3))
        t_mod = bench(lambda: X % 999999, reps)
        t_e2e = bench(lambda: int(s) % 999999, reps)
        t_blk6 = bench(lambda: block_sum(s, 6) % 999999, reps)
        table.append((T, t_conv, t_mod, t_e2e, t_blk6))
        print(f"  {T:>7} | {ms(t_conv):>10} | {us(t_mod):>11} | {ms(t_e2e):>10} | "
              f"{us(t_blk6):>10} | {t_e2e / t_blk6:>17.1f}×")
    print()
    for (T, t_conv, t_mod, t_e2e, t_blk6) in table:
        r = t_e2e / t_blk6
        e2e_word = (f"блоки в {r:.1f}× быстрее" if r >= 1 else f"блоки в {1 / r:.1f}× медленнее")
        print(f"  T={T:>6}: «число уже bigint»: X%999999 = {us(t_mod)} vs блоки = {us(t_blk6)} "
              f"→ деление в {t_blk6 / t_mod:.1f}× быстрее;")
        print(f"           «строка → остаток»: int(s)+% = {ms(t_e2e)} vs блоки = {us(t_blk6)} "
              f"→ {e2e_word}")
    print()
    print("  ГЛАВНЫЙ ВЫВОД ЗАМЕРОВ: сам % по однозначному модулю в CPython — это C-код O(T),")
    print("  поэтому в процессе он быстрее Python-блок суммы; но на полном пути «десятичная")
    print("  строка → остаток» блоки выигрывают (bigint вообще не строится), а в железе/ПЛИС")
    print("  выигрыш решающий: блок-сумма — только СЛОЖЕНИЯ, у деления такой роскоши нет.")
    print()

    # --- отдельно mod 9 / mod 99 / mod 999999 при T = 10^5 (полная картина)
    T = 10 ** 5
    s = "".join(rnd.choice("0123456789") for _ in range(T))
    X = int(s)
    reps = 3
    t_conv = bench(lambda: int(s), 5)
    rows = [
        ("9", lambda: X % 9, lambda: digit_sum_count(s) % 9, "цифры (k=1)"),
        ("99", lambda: X % 99, lambda: block_sum(s, 2) % 99, "блоки (k=2)"),
        ("999999", lambda: X % 999999, lambda: block_sum(s, 6) % 999999, "блоки (k=6)"),
    ]
    print(f"  Детально для T={T} (одно и то же число; строка уже есть):")
    print(f"    {'модуль':>8} | {'X % M':>11} | {'блоки':>11} | {'в процессе':>12} | "
          f"{'int(s):':>8} | {'e2e: % vs блоки':>16}")
    for name, fmod, fblk, desc in rows:
        tm = bench(fmod, 20)
        tb = bench(fblk, reps)
        e2e_ratio = (t_conv + tm) / tb
        print(f"    {name:>8} | {us(tm):>11} | {us(tb):>11} | {tm / tb:>11.2f}× | "
              f"{ms(t_conv):>8} | {e2e_ratio:>14.1f}×  ({desc})")
    print()
    print("  Оценка сложности: блоки = ⌈T/k⌉ сложений k-значных чисел + 1-2 финальных")
    print("  фолдинга; деление = O(T) шагов с вычитанием/сдвигом ОСТАТКА (в школьной")
    print("  модели O((T/k)^2) операций, в железе — десятки тактов на разряд).")
    for k in (1, 2, 6):
        print(f"    k={k}: ⌈T/k⌉ = {(T + k - 1) // k} сложений блоков при T={T}")
    print()

    # --- делимости и повороты
    print("  ДЕЛИМОСТЬ ЧЕРЕЗ БЛОКИ И ПОВОРОТЫ (пример N = 142857142857, T=12):")
    N = 142857142857
    rules = [
        (9, "цифры (k=1, 10−1)", lambda z: block_sum(z, 1)),
        (11, "знакоперем. цифры (k=1, 10+1)", lambda z: alt_block_sum(z, 1)),
        (99, "блоки (k=2, 10²−1)", lambda z: block_sum(z, 2)),
        (101, "знакоперем. блоки (k=2, 10²+1)", lambda z: alt_block_sum(z, 2)),
        (27, "блоки (k=3, 27 | 10³−1)", lambda z: block_sum(z, 3)),
        (37, "блоки (k=3, 37 | 10³−1)", lambda z: block_sum(z, 3)),
        (999, "блоки (k=3, 10³−1)", lambda z: block_sum(z, 3)),
        (7, "знакоперем. блоки (k=3, 7 | 10³+1)", lambda z: alt_block_sum(z, 3)),
        (13, "знакоперем. блоки (k=3, 13 | 10³+1)", lambda z: alt_block_sum(z, 3)),
        (1001, "знакоперем. блоки (k=3, 10³+1)", lambda z: alt_block_sum(z, 3)),
        (999999, "блоки (k=6, 10⁶−1)", lambda z: block_sum(z, 6)),
        (9901, "знакоперем. блоки (k=6, 9901 | 10⁶+1)", lambda z: alt_block_sum(z, 6)),
    ]
    for d, desc, fn in rules:
        assert fn(str(N)) % d == N % d, d
    check("12 правил блоков дают N mod d для всех d", True, "см. таблицу")

    T12 = 12
    Mrot = 10 ** T12 - 1
    rots = [(N * 10 ** k) % Mrot for k in range(T12)]
    print(f"    {'d':>6} | правило                          | N mod d | делятся все 12 поворотов?")
    for d, desc, fn in rules:
        div_n = sum(1 for r in rots if r % d == 0)
        same = all((r % d == 0) == (N % d == 0) for r in rots)
        check(f"делимость на {d} инвариантна при повороте", same)
        flag = ("да" if div_n == T12 else "нет") if N % d == 0 else ("нет" if div_n == 0 else "???")
        print(f"    {d:>6} | {desc:<32} | {N % d:>7} | {flag}  ({div_n}/12)")
    check("поворот: rot_k(N) ≡ 10^k·N (mod 10^12−1); остаток mod 999999 домножается на 10^k",
          all(r == (N * 10 ** k) % Mrot and r % 999999 == N % 999999 * 10 ** k % 999999
              for k, r in enumerate(rots)))
    print("  Почему: rot_k(N) = 10^k·N mod (10^T−1); если d | 10^T−1, то N ≡ 0 (mod d) ⟹")
    print("  rot ≡ 0 (mod d); остатки же домножаются на 10^k (mod d) — не инвариантны, а масштабируются.")


# =====================================================================  4
def sec4():
    section(4, "СКОРОСТЬ-2: ПОВОРОТ vs УМНОЖЕНИЕ (T = 10^4, 10^5; k = 1..100)")
    print("Тождество: (X·10^k) mod (10^T − 1) = циклический сдвиг T-значной записи X на k влево.")
    print("Замеряем: (а) сдвиг строки (модель аппаратного поворота), (б) арифметическую")
    print("эмуляцию (X·10^k) mod M, (в) само X·10^k и (г) полное умножение X·X.")
    rnd = random.Random(SEED + 4)
    for T in (10 ** 4, 10 ** 5):
        s = "".join(rnd.choice("0123456789") for _ in range(T))
        X = int(s)
        M = 10 ** T - 1
        okk = 0
        for k in range(1, 101):
            if int(s[k:] + s[:k]) == (X * 10 ** k) % M:
                okk += 1
        check(f"T={T}: 100 поворотов == (X·10^k) mod (10^T−1)", okk == 100, f"{okk}/100")
        reps = 100
        t0 = time.perf_counter()
        for k in range(1, reps + 1):
            s[k:] + s[:k]
        t_rot = (time.perf_counter() - t0) / reps
        t0 = time.perf_counter()
        for k in range(1, reps + 1):
            (X * 10 ** k) % M
        t_ar = (time.perf_counter() - t0) / reps
        t0 = time.perf_counter()
        for k in range(1, reps + 1):
            X * 10 ** k
        t_sh = (time.perf_counter() - t0) / reps
        t_xx = bench(lambda: X * X, max(3, 300_000 // T))
        print(f"  T={T:>6}: поворот(строка) = {us(t_rot):>9} | (X·10^k)%M = {us(t_ar):>9} | "
              f"X·10^k = {us(t_sh):>9} | X·X = {ms(t_xx):>9}")
        print(f"           выигрыш поворота: ×{t_ar / t_rot:.0f} против арифметики кольца, "
              f"×{t_xx / t_rot:.0f} против полного умножения, ×{t_sh / t_rot:.0f} против одного сдвига bigint")
    print()
    print("  Модель стоимости: поворот = O(T) перестановка разрядов (в железе — перекоммутация")
    print("  проводов: 0 вентилей, O(1) задержка); арифметика кольца = k сдвиго-сложений")
    print("  (×10 = 2 сдвига + 1 сложение) + приведение mod (10^T−1) фолдингом (ещё сложение).")
    print("  Полное умножение — O(M(T)).  Поворот бесплатен ровно для множителя 10^k.")


# =====================================================================  5
def sec5():
    section(5, "МЕРСЕННОВСКИЕ МОДУЛИ 2^n ± 1: ФОЛДИНГ, ONE'S COMPLEMENT, DWT/FFT")
    M61 = (1 << 61) - 1
    M127 = (1 << 127) - 1
    M32 = (1 << 32) - 1
    M64 = (1 << 64) - 1
    print(f"  2^61−1  = {M61}  (простое Мерсенна; типовой модуль быстрых хешей и DWT)")
    print(f"  2^127−1 = {M127}  (простое; {len(str(M127))} цифр)")
    print(f"  2^32−1  = {M32} = {fmt_factor(M32)}")
    print(f"  2^64−1  = {fmt_factor(M64)}")
    check("2^61−1 простое", is_prime(M61))
    check("2^127−1 простое", is_prime(M127))
    check("b^n−1 всегда делится на b−1", M32 % 3 == 0 and M64 % 3 == 0,
          "поэтому в модулярной арифметике берут простые 2^p−1 (p простое)")

    rnd = random.Random(SEED + 5)
    for n, M in ((61, M61), (64, M64)):
        xx = rnd.getrandbits(4 * n)
        yy, it = fold_shift(xx, n)
        check(f"фолдинг mod 2^{n}−1 == %", yy == xx % M, f"{it} фолдинг(ов) на {4 * n}-битном числе")
    xx = rnd.getrandbits(100_000)
    yy, it = fold_shift(xx, 61)
    check("фолдинг 100000-битного числа mod 2^61−1", yy == xx % M61,
          f"{it} итераций цикла; в железе это {100_000 // 61} сложений 61-битных слов")
    a = rnd.getrandbits(61)
    b = rnd.getrandbits(61)
    ym, itm = fold_shift(a * b, 61)
    check("умножение в Z/(2^61−1): (a·b) mod M фолдингом", ym == (a * b) % M61,
          f"122 бита → {itm} фолдинга(ов), ни одного деления")
    print()

    print("  ONE'S COMPLEMENT (сумма слов + перенос — это и есть RFC 1071, IP-контрольная сумма):")
    print(f"    {'размер':>12} | {'x % (2^64−1)':>13} | {'сумма слов':>12} | отношение")
    for EB in (2_000, 100_000, 1_000_000):
        xx = rnd.getrandbits(EB)
        assert fold_words64(xx) == xx % M64
        reps = max(3, 600_000 // EB)
        t_pct = bench(lambda: xx % M64, reps)
        t_fw = bench(lambda: fold_words64(xx), reps)
        print(f"    {EB:>9} бит | {us(t_pct):>13} | {us(t_fw):>12} | {t_fw / t_pct:.2f}×")
    print("  В Python C-деление конкурентоспособно; в железе сумма слов — это только сумматоры")
    print("  (IP/Fletcher-32: mod 2^16−1; Adler-32: mod 65521).")
    print()

    MOD = 10 ** 9 + 7
    check("10^9+7 простое", is_prime(MOD))
    check("10^9+7 НЕ вида b^n±1 (нет дармового фолдинга)",
          not is_perfect_power(MOD + 1) and not is_perfect_power(MOD - 1),
          "10^9+8 и 10^9+6 не полные степени")
    print("  → для 10^9+7 нужны деление/Barrett/Montgomery; а 2^61−1, 2^127−1, 2^32−1 —")
    print("    «ротационные»: приведение = сдвиг + сложение.")
    print()
    print("  GIMPS/Prime95: квадраты по mod 2^p−1 через DWT — перенос заворачивается в младшие")
    print("  разряды (циклическая свёртка = поворот с переносами). Schönhage–Strassen — mod 2^n+1,")
    print("  негациклическая свёртка (раздел 2).  MT19937: период 2^19937−1 — та же семья.")


# =====================================================================  6
def sec6():
    section(6, "РОТАЦИОННАЯ МАШИНА 1/p: СДВИГ + СРАВНЕНИЕ + ВЫЧИТАНИЕ")
    print("Длинное деление как конечный автомат: r ← 10r (сдвиг); d = сколько раз p влезает")
    print("(сравнения/вычитания); r ← r − d·p.  Цикл по остаткам, пока r не вернётся к 1.")
    print()
    hdr = (f"  {'p':>4} | {'T=ord':>5} | {'сдвигов':>7} | {'вычитаний':>9} | {'сравнений':>9} | "
           f"{'Σ цифр':>6} | блок периода C = (10^T−1)/p")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    data = {}
    for p in (7, 17, 61):
        digits, rems, shifts, subs, cmps = rotate_divide(p)
        T = len(digits)
        sdig = digits_str(digits)
        C = (10 ** T - 1) // p
        check(f"p={p}: период T = ord_p(10)", T == ord_mod(10, p), f"T={T}")
        check(f"p={p}: цифры машины == (10^T−1)/p", int(sdig) == C)
        check(f"p={p}: Σ цифр = 9T/2", sum(digits) == 9 * T // 2,
              f"{sum(digits)} = {subs} вычитаний")
        cshow = sdig if T <= 20 else sdig[:10] + "…" + sdig[-10:]
        print(f"  {p:>4} | {T:>5} | {shifts:>7} | {subs:>9} | {cmps:>9} | {sum(digits):>6} | {cshow}")
        data[p] = (digits, T, C, sdig)
    print()
    print("  1/7  = 0.(142857):   остатки 1→3→2→6→4→5→1 — цикл из всех ненулевых вычетов")
    print("  (full reptend); на цикл: 6 сдвигов + 27 вычитаний вместо 6 «настоящих» делений.")
    print(f"  1/17 = 0.({data[17][3]}), 1/61 = 0.({data[61][3][:24]}…)")
    print()

    # --- таблица «умножение = поворот»: C·n mod (10^T−1) = rot^{dlog(n)}(C)
    print("  ТАБЛИЦА УМНОЖЕНИЯ КАК ТАБЛИЦА ПОВОРОТОВ:  C·n mod (10^T−1) = поворот C на dlog_10(n):")
    for p in (7, 17):
        digits, T, C, sdig = data[p]
        M = 10 ** T - 1
        rows = []
        allok = True
        for n in range(1, p):
            d = dlog_base(10, p, n)
            prod = (n * C) % M
            rot = from_digits(rot_left(to_digits(C, T, 10), d), 10)
            allok &= (prod == rot)
            rows.append((n, d, prod, to_digits(prod, T, 10)))
        check(f"p={p}: все {p - 1} произведений C·n — повороты C", allok)
        if p == 7:
            for n, d, prod, dsr in rows:
                print(f"    n={n}: dlog={d}  C·n={prod:>16}  = {digits_str(dsr)}")
        else:
            for n, d, prod, dsr in rows[:4]:
                print(f"    n={n}: dlog={d:>2}  C·n={prod:>16}  = {digits_str(dsr)}")
            print(f"    … ещё {len(rows) - 4} строк — все {len(rows)}/{len(rows)} суть повороты")
    print()
    print("  Это ровно T3 проекта (vis3_dlog.py, code1_bm.py): n·C mod (b^T−1) = rot^{ind_b(n)}(C);")
    print("  AN-коды Барроуза–Мандельбаума = {0} ∪ {повороты периода}.  Цена: поиск dlog (таблица)")
    print("  + поворот O(T) — вместо умножения; для полного рептенда p таблица накрывает n<p.")


# =====================================================================  7
def sec7():
    section(7, "BCD/ТЕТРАДЫ: ДЕСЯТИЧНЫЙ ПОВОРОТ В ЖЕЛЕЗЕ")
    s = "142857"
    n = len(s)
    packed = int(s, 16)          # каждая десятичная цифра — своя тетрада
    M16 = 16 ** n - 1
    ds = to_digits(packed, n, 16)
    check("упаковка цифр в тетрады: 142857 → 0x142857",
          digits_str(ds) == "142857", f"0x{packed:0{n}x}")
    y = (packed * 16) % M16
    rotr = from_digits(rot_left(ds, 1), 16)
    check("×16 mod (16^n−1) = поворот тетрад = поворот десятичных цифр",
          y == rotr and f"{y:0{n}x}" == "428571")
    print(f"    0x{packed:0{n}x} → 0x{y:0{n}x}  (142857 → 428571), одно действие: rotate nibbles")
    for k in (1, 2, 3, 6):
        z = (packed * 16 ** k) % M16
        zr = from_digits(rot_left(ds, k), 16)
        assert z == zr
        print(f"    ×16^{k}: 0x{packed:0{n}x} → 0x{z:0{n}x}  ({s} → {digits_str(to_digits(zr, n, 16))})")
    check("проверка всех k=1..6", True, "тетрадный поворот = умножение на степень 10 в Z/(10^n−1)")
    print()
    print("  Где это железо: IBM z/Architecture (packed decimal, до 31 цифры), десятичные")
    print("  калькуляторы, COBOL/банки; x86 имел DAA/AAM (BCD-коррекции, сейчас медленно).")
    print("  IEEE 754-2008 decimal: ×10^k = правка экспоненты (бесплатно) — как ×2^k в binary FP.")


# =====================================================================  8
def sec8():
    section(8, "ИТОГ")
    print("1) ×b^k = сдвиг записи в ЛЮБОЙ базе; аппаратно дешёвый — только там, где цифры")
    print("   лежат раздельно: бинарные регистры (b=2) и BCD (b=10). Троичное — экзотика.")
    print("2) В Z/(b^n−1) ×b — циклический поворот разрядов (проверено: 142857→428571;")
    print("   0b10110100→0b01101001); в Z/(b^n+1) — поворот с отрицанием (428569; 0b01100111).")
    print("3) Приведение mod (b^k−1) = сумма k-значных блоков: O(T) сложений вместо деления")
    print("   (9, 99, 999999 = 10^6−1; делимости через блоки и повороты).")
    print("4) Поворот вместо умножения: (X·10^k) mod (10^T−1); в замерах поворот дешевле")
    print("   арифметики кольца и полного умножения — см. числа раздела 4.")
    print("5) Мерсенновские модули 2^61−1/2^64−1: приведение фолдингом (сдвиг+сложение),")
    print("   one's complement, DWT/FFT (GIMPS); у 10^9+7 дармового фолдинга нет.")
    print("6) 1/p генерируется ротационной машиной (сдвиг+сравнение+вычитание); C·n = поворот")
    print("   по dlog — таблица умножения становится таблицей поворотов.")
    print("7) Связь с проектом: T3 (n·C = rot^{ind_b n}), vis3_dlog, code1_bm (AN-коды),")
    print("   FCSR/2-адический спан (перенос — «поворот с переносом»), линейная сложность (T24).")
    print()
    print("ВЫВОД ПРО «ТОЛЬКО БИНАРНЫЕ ВАРИАНТЫ»: бинарный — главный, потому что сдвиг —")
    print("машинная команда; но b=10 жива в BCD/банках и в десятичных проверках, а кольца")
    print("b^n±1 дают реальный выигрыш в специализированных задачах (контрольные суммы,")
    print("хеши, FFT/NTT, длинное деление, циклические коды). Общее умножение сдвигом")
    print("не заменить: сдвиг — это только множители b^k (и их комбинации shift-and-add).")


def main():
    ap = argparse.ArgumentParser(description="ROTARITH: умножение как сдвиг")
    ap.add_argument("--no-log", action="store_true", help="не писать лог-файл")
    args = ap.parse_args()

    log_path = Path(__file__).resolve().parent / "rotational_arithmetic_run.txt"
    out = sys.stdout
    fh = None
    if not args.no_log:
        fh = open(log_path, "w", encoding="utf-8")
        sys.stdout = _Tee(out, fh)
    try:
        random.seed(SEED)
        print("ROTARITH — РОТАЦИОННАЯ АРИФМЕТИКА: УМНОЖЕНИЕ КАК СДВИГ")
        print(f"Python {platform.python_version()}, {platform.platform()}")
        print(f"seed={SEED}; лог: {log_path.name if not args.no_log else '(выключен)'}")
        t0 = time.perf_counter()
        sec1()
        sec2()
        sec3()
        sec4()
        sec5()
        sec6()
        sec7()
        sec8()
        print(f"\nВРЕМЯ ПРОГОНА: {time.perf_counter() - t0:.1f} c")
    finally:
        sys.stdout = out
        if fh is not None:
            fh.close()
    if not args.no_log:
        print(f"[лог: {log_path}]")


if __name__ == "__main__":
    main()
