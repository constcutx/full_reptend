#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""vis10_midy.py — F10: Midy-галерея — половинки периодов 1/p и дополнения до 9.

Для простых p < 100 с ЧЁТНЫМ периодом T = ord_p(10) = 2m:
  A — первые m цифр десятичного периода 1/p, B — вторые m цифр;
  проверяем A + B = 10^m − 1 = 99…9 (теорема Миди), а также «двигатель» теоремы
  10^m ≡ −1 (mod p) и поцифровое 9-дополнение d_i + d_{i+m} = 9.

Выход:
  * ath/docs/final/wnw/visuals/vis10_midy.png — лист-галерея (компактная сетка,
    зелёные строки = Миди выполняется, красные = нет; контроль на непростых N);
  * числа и таблицы — в отчёте ath/research/vis10_midy_report.md.

Контроль сплошным перебором (в этом же прогоне, всё проверяется ассертами):
  * простые p < 100000, T чётно: 10^{T/2} ≡ −1 (mod p) — 0 нарушений;
  * простые p < 10000,  T чётно: A + B = 10^m − 1 и d_i + d_{i+m} = 9 — 0 нарушений;
  * составные N < 10000 (gcd(N,10)=1), T чётно: A + B = 10^m − 1  ⟺  N | 10^m + 1.

Теоретический факт (проверяется и формулируется аккуратно; см. отчёт):
  для простого p и T = ord_p(10) = 2m: (10^m)^2 = 10^T ≡ 1 (mod p); в ПОЛЕ F_p
  из x^2 = 1 следует x = ±1; вариант 10^m ≡ +1 означал бы ord | m — противоречие
  с ord = 2m > m; значит 10^m ≡ −1 (mod p) ВСЕГДА, и A + B = 10^m − 1.

Запуск: python3.10 ath/research/vis10_midy.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(200000)          # периоды до 10^5 цифр в строку

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent                       # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals

MONO = "DejaVu Sans Mono"
GREEN_FACE, GREEN_EDGE, GREEN_BAR = "#eef7e9", "#2e7d32", "#43a047"
RED_FACE, RED_EDGE, RED_BAR = "#fdecea", "#c62828", "#e53935"
GREY = "0.35"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 150,
    "savefig.dpi": 150,
})

SAVED: list[Path] = []


def save(fig, name: str) -> Path:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    path = OUTDIR / name
    fig.savefig(path, dpi=150)
    plt.close(fig)
    SAVED.append(path)
    print(f"[save] {name}: {path.stat().st_size} bytes")
    return path


# ------------------------------------------------------------------ теория чисел
def sieve(n: int) -> list[int]:
    bs = bytearray([1]) * (n + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if bs[i]:
            bs[i * i::i] = bytearray(len(bs[i * i::i]))
    return [i for i in range(n + 1) if bs[i]]


def spf_table(n: int) -> list[int]:
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def distinct_factors(x: int, spf: list[int]) -> list[int]:
    out: list[int] = []
    while x > 1:
        q = spf[x]
        out.append(q)
        while x % q == 0:
            x //= q
    return out


def ord10_prime(p: int, spf: list[int]) -> int:
    """ord_p(10) для простого p (p не делит 10)."""
    d = p - 1
    for q in distinct_factors(p - 1, spf):
        while d % q == 0 and pow(10, d // q, p) == 1:
            d //= q
    return d


def ord10_direct(N: int) -> int | None:
    """ord_N(10) для N < ~10^5 прямым умножением; None если gcd(N,10) > 1."""
    if N % 2 == 0 or N % 5 == 0:
        return None
    x, k = 10 % N, 1
    while x != 1:
        x = x * 10 % N
        k += 1
        if k > N:
            raise RuntimeError(f"ord не найден для N={N}")
    return k


def period_digits(p: int) -> str:
    """Цифры периода десятичной записи 1/p (деление в столбик)."""
    seen: dict[int, int] = {}
    ds: list[str] = []
    r = 1
    while r not in seen:
        seen[r] = len(ds)
        r *= 10
        ds.append(str(r // p))
        r %= p
    return "".join(ds[seen[r]:])


def midy_row(numer: int, N: int, T: int) -> dict:
    """Полная строка про N: период numer/N длины T, половины A | B, все проверки."""
    m = T // 2
    C = (10 ** T - 1) // N * numer          # T-значный блок периода numer/N
    A_int, B_int = C // 10 ** m, C % 10 ** m
    s = str(C).zfill(T)
    A, B = s[:m], s[m:]
    assert int(A) == A_int and int(B) == B_int
    d = {
        "N": N, "T": T, "m": m, "A": A, "B": B, "A_int": A_int, "B_int": B_int,
        "sum": A_int + B_int, "target": 10 ** m - 1,
        "pow10m": pow(10, m, N),
        "ok_midy": A_int + B_int == 10 ** m - 1,
        "ok_digitwise": all(int(s[i]) + int(s[i + m]) == 9 for i in range(m)),
        "ok_crit": (10 ** m + 1) % N == 0,
    }
    return d


# ------------------------------------------------------------------ сбор данных
def collect() -> dict:
    spf = spf_table(100000)
    primes = sieve(100000)

    # ---- простые p < 100 (вся картина: конечные / T нечётно / T чётно)
    term, odd_T, rows100 = [2, 5], [], []
    for p in [q for q in primes if q < 100]:
        if p in term:
            continue
        T = ord10_prime(p, spf)
        s = period_digits(p)
        assert len(s) == T, (p, T, len(s))
        if T % 2:
            odd_T.append((p, T, s))
        else:
            d = midy_row(1, p, T)
            assert d["ok_midy"] and d["ok_digitwise"] and d["ok_crit"]
            assert pow(10, d["m"], p) == p - 1
            rows100.append(d)
    assert len(rows100) == 13 and len(odd_T) == 10
    # эталоны
    by_p = {d["N"]: d for d in rows100}
    assert (by_p[7]["A"], by_p[7]["B"]) == ("142", "857")
    assert (by_p[11]["A"], by_p[11]["B"]) == ("0", "9")
    assert (by_p[17]["A"], by_p[17]["B"]) == ("05882352", "94117647")
    assert by_p[97]["m"] == 48 and by_p[97]["sum"] == 10 ** 48 - 1

    # ---- сплошной перебор: простые p < 10000 — полная проверка A+B и поцифрово
    bulk10k = {"N_p": 0, "bad_midy": 0, "bad_digit": 0, "bad_pow": 0}
    for p in [q for q in primes if q < 10000]:
        if p in term:
            continue
        T = ord10_prime(p, spf)
        if T % 2:
            continue
        bulk10k["N_p"] += 1
        d = midy_row(1, p, T)
        if not d["ok_midy"]:
            bulk10k["bad_midy"] += 1
        if not d["ok_digitwise"]:
            bulk10k["bad_digit"] += 1
        if pow(10, T // 2, p) != p - 1:
            bulk10k["bad_pow"] += 1
    assert bulk10k["bad_midy"] == bulk10k["bad_digit"] == bulk10k["bad_pow"] == 0

    # ---- сплошной перебор: простые p < 100000 — проверка 10^m ≡ −1 (mod p)
    bulk100k = {"N_p": 0, "bad_pow": 0}
    for p in [q for q in primes if q < 100000]:
        if p in term:
            continue
        T = ord10_prime(p, spf)
        if T % 2:
            continue
        bulk100k["N_p"] += 1
        if pow(10, T // 2, p) != p - 1:
            bulk100k["bad_pow"] += 1
    assert bulk100k["bad_pow"] == 0

    # ---- составные N < 10000: A+B ⇔ N | 10^m + 1
    comp = []
    primes_set = set(primes)
    for N in range(2, 10000):
        if N % 2 == 0 or N % 5 == 0:
            continue
        T = ord10_direct(N)
        if T is None or T % 2:
            continue
        d = midy_row(1, N, T)
        d["is_prime"] = N in primes_set
        comp.append(d)
    mismatch = [d for d in comp if d["ok_midy"] != d["ok_crit"]]
    assert not mismatch
    comp = [d for d in comp if not d["is_prime"]]       # только составные
    assert all(d["ok_crit"] == d["ok_midy"] for d in comp)
    comp_lt100 = [d for d in comp if d["N"] < 100]
    comp_fail100 = [d for d in comp_lt100 if not d["ok_midy"]]
    comp_ok100 = [d for d in comp_lt100 if d["ok_midy"]]
    assert len(comp_lt100) == 12 and len(comp_fail100) == 9 and len(comp_ok100) == 3
    assert [d["N"] for d in comp_ok100] == [49, 77, 91]

    summary = {
        "rows100": sorted(rows100, key=lambda d: (d["m"], d["N"])),
        "odd_T": odd_T,
        "term": term,
        "bulk10k": bulk10k,
        "bulk100k": bulk100k,
        "comp": comp,
        "comp_lt100": comp_lt100,
        "comp_fail100": comp_fail100,
        "comp_ok100": comp_ok100,
    }
    return summary


# ------------------------------------------------------------------ отрисовка
def fmt_sum(d: dict, full_max: int = 21) -> str:
    """Представление A+B: для m ≤ full_max — сами девятки, иначе 9…9 (m)."""
    m = d["m"]
    if m <= full_max:
        return "= " + str(d["sum"])
    return f"= 9…9 ({m} девяток)"


def draw_row(ax, y, text, color="black", face=None, bar=None, x0=1.0,
             fs=11.0, weight="normal") -> None:
    if face:
        ax.add_patch(Rectangle((0.35, y - 1.28), 99.3, 2.56, facecolor=face,
                               edgecolor="none", zorder=1))
    if bar:
        ax.add_patch(Rectangle((0.35, y - 1.28), 0.55, 2.56, facecolor=bar,
                               edgecolor="none", zorder=2))
    ax.text(x0, y, text, family=MONO, fontsize=fs, color=color, va="center",
            ha="left", zorder=3, weight=weight)


def prime_row_text(d: dict, maxm: int) -> str:
    p, T, m = d["N"], d["T"], d["m"]
    col = (f"1/{p:<4} T={T:<5} m={m:<5} "
           f"{d['A']:<{maxm}} | {d['B']:<{maxm}}   A+B {fmt_sum(d)}")
    tail = f"   10^m mod p = {d['pow10m']} = p−1 ✓"
    return col + tail


def comp_row_text(d: dict, maxm: int) -> str:
    N, T, m = d["N"], d["T"], d["m"]
    mark = "✓" if d["ok_midy"] else "✗"
    col = (f"1/{N:<4} T={T:<5} m={m:<5} "
           f"{d['A']:<{maxm}} | {d['B']:<{maxm}}   A+B {fmt_sum(d)} {mark}")
    need = f"N−1={N - 1}" if d["ok_midy"] else f"нужно {N - 1}"
    tail = f"   10^m mod N = {d['pow10m']} ({need})"
    return col + tail


def make_figure(res: dict) -> Path:
    rows = res["rows100"]
    short = [d for d in rows if d["m"] <= 16]
    long_ = [d for d in rows if d["m"] > 16]
    maxm_short = max(d["m"] for d in short)          # 14
    maxm_long = max(d["m"] for d in long_)           # 48

    fig = plt.figure(figsize=(15.8, 10.0))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    fig.text(0.5, 0.978, "Midy-галерея: половинки периода 1/p и дополнения до 9",
             ha="center", va="top", fontsize=18.5, weight="bold")
    fig.text(0.5, 0.951,
             "простые p < 100; T = ord_p(10) = 2m (чётный);  A — первые m цифр периода, "
             "B — вторые m;  критерий Миди:  A + B = 10^m − 1 = 999…9",
             ha="center", va="top", fontsize=12.5)

    # легенда — одной строкой под подзаголовком
    ax.add_patch(Rectangle((3.0, 90.0), 1.7, 1.7, facecolor=GREEN_FACE,
                           edgecolor=GREEN_EDGE, lw=1.2))
    ax.text(5.4, 90.85, "зелёный — A + B = 10^m − 1 (Миди выполняется)", fontsize=11.5,
            va="center")
    ax.add_patch(Rectangle((45.0, 90.0), 1.7, 1.7, facecolor=RED_FACE,
                           edgecolor=RED_EDGE, lw=1.2))
    ax.text(47.4, 90.85, "красный — A + B ≠ 10^m − 1 (бывает только у составных N)",
            fontsize=11.5, va="center")

    y = 87.4
    ax.text(1.0, y, "(1) простые p < 100 с ЧЁТНЫМ периодом T — все 13 дают Миди:",
            fontsize=13, weight="bold", va="center")
    y -= 2.1
    for d in short:
        draw_row(ax, y, prime_row_text(d, maxm_short), face=GREEN_FACE, bar=GREEN_BAR)
        y -= 2.25
    for d in long_:
        draw_row(ax, y, prime_row_text(d, maxm_long), face=GREEN_FACE, bar=GREEN_BAR,
                 fs=10.0)
        y -= 2.25

    y -= 0.1
    ax.text(1.0, y, "(2) контроль на НЕпростых N (Z/N — не поле; красная строка — "
            "нетривиальный корень из 1):",
            fontsize=13, weight="bold", va="center")
    y -= 2.1
    comp_show = [d for d in res["comp_fail100"] if d["N"] in (21, 39)]
    comp_show += [d for d in res["comp_ok100"] if d["N"] in (49, 77)]
    for d in comp_show:
        face, bar = (GREEN_FACE, GREEN_BAR) if d["ok_midy"] else (RED_FACE, RED_BAR)
        draw_row(ax, y, comp_row_text(d, 21), face=face, bar=bar, fs=10.0)
        y -= 2.25

    # ---------------- нижние блоки: теория и исключения
    b10k, b100k = res["bulk10k"], res["bulk100k"]
    fig.text(0.035, 0.425,
             "Почему у простых — всегда  (T = ord_p(10) = 2m):\n"
             "1)  (10^m)² = 10^T ≡ 1 (mod p)  ⇒  10^m = ±1 — корни x²=1 в поле F_p;\n"
             "2)  10^m ≡ +1 дало бы ord | m, т.е. T ⩽ m — противоречие; значит\n"
             "3)  10^m ≡ −1 (mod p)  — ВСЕГДА, без исключений (работает поле);\n"
             "4)  10^T−1 = (10^m−1)(10^m+1) = p·C,  Q = (10^m+1)/p  ⇒\n"
             "     C = Q·(10^m−1) = (Q−1)·10^m + (10^m−Q), т.е. A = Q−1, B = 10^m−Q;\n"
             "     для 1/7: Q = 1001/7 = 143, A = 142, B = 857:  142 + 857 = 999;\n"
             "     сильнее: остатки через m шагов дополняют друг друга (x ↔ p−x),"
             "\n     поэтому поцифрово d_i + d_(i+m) = 9 (без переносов).",
             fontsize=10.9, va="top", family="DejaVu Sans", linespacing=1.42)
    fig.text(0.535, 0.425,
             "Границы и «исключения»:\n"
             "• p = 2, 5 — конечная десятичная дробь, периода нет;\n"
             "• T нечётно у 10 простых p < 100 (3, 31, 37, 41, 43, 53, 67, 71, 79, 83) —\n"
             "  ровно двух половин нет, Миди-2 неприменим (это не «нарушение»);\n"
             "• составные N: Z/N — не поле, x² ≡ 1 имеет и нетривиальные корни;\n"
             "  N = 21: 10³ ≡ 13 (mod 21), 13² ≡ 1 ≠ −1  ⇒  047 + 619 = 666 ≠ 999;\n"
             "  критерий: A + B = 10^m−1  ⟺  N | 10^m + 1  (для N = 21: 21 ∤ 1001);\n"
             "  N < 100 с чётным T: 12 шт. — ✓ лишь у 3 (49, 77, 91):  N | 10^m + 1;\n"
             "  ✗ у 9: 21, 33, 39, 51, 57, 63, 69, 87, 99.  N = 49: 10²¹ ≡ −1 (mod 49).",
             fontsize=10.9, va="top", family="DejaVu Sans", linespacing=1.42)

    fig.text(0.035, 0.082,
             f"сплошной перебор: простые p < 10000 с чётным T — {b10k['N_p']} шт.: "
             f"A + B и поцифровое d_i + d_(i+m) = 9 — 0 нарушений.",
             fontsize=11, va="bottom", color=GREY)
    fig.text(0.035, 0.042,
             f"простые p < 100000 — {b100k['N_p']} шт.: 10^m ≡ −1 (mod p) — 0 нарушений;   "
             f"составные N < 10000 — критерий N | 10^m + 1 совпал с A + B во всех случаях.",
             fontsize=11, va="bottom", color=GREY)

    return save(fig, "vis10_midy.png")


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("F10 vis10_midy: Midy-галерея ->", OUTDIR)
    print("=" * 78)
    res = collect()

    print(f"[100] простые p < 100 с чётным T: {len(res['rows100'])}")
    for d in res["rows100"]:
        A, B, m = d["A"], d["B"], d["m"]
        dis = f"{A} | {B}" if m <= 16 else f"{A[:8]}…{A[-4:]} | {B[:8]}…{B[-4:]}"
        print(f"   1/{d['N']:<3} T={d['T']:<3} m={d['m']:<3} {dis}   "
              f"A+B = 10^m−1 ✓  10^m mod p = {d['pow10m']} = p−1")
    print(f"[100] T нечётно (половин нет): "
          + ", ".join(f"{p} (T={T})" for p, T, _ in res["odd_T"]))
    print(f"[bulk] простые p < 10000, T чётно: {res['bulk10k']['N_p']}, "
          f"нарушений A+B: {res['bulk10k']['bad_midy']}, "
          f"поцифровых: {res['bulk10k']['bad_digit']}")
    print(f"[bulk] простые p < 100000, T чётно: {res['bulk100k']['N_p']}, "
          f"нарушений 10^m≡−1: {res['bulk100k']['bad_pow']}")
    print(f"[comp] составные N < 10000 с чётным T: {len(res['comp'])}, "
          f"критерий N|10^m+1 совпал с A+B: во всех")
    for d in res["comp_lt100"]:
        print(f"   1/{d['N']:<3} T={d['T']:<3} m={d['m']:<3} "
              f"{d['A']}|{d['B']}  A+B={d['sum']:<22} 10^m mod N={d['pow10m']:<3} "
              f"{'✓' if d['ok_midy'] else '✗'}")

    path = make_figure(res)
    print("-" * 78)
    print(f"[done] {path} ({path.stat().st_size} bytes), "
          f"время {time.time() - t0:.1f} с")
    print("[примеры] 1/7: 142+857=999;  1/11: 0+9=9;  1/17: 05882352+94117647=99999999;  "
          "1/97: 48+48 цифр, сумма = 48 девяток")


if __name__ == "__main__":
    main()
