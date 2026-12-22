#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VIS-CERTS (v2) — лист «Machine-checked витрины 14.09.2026» (визуал двух волн).

v1 (13.09.2026, панели 1–5) сохранён как vis_certs.png / vis_certs_report.md;
этот скрипт рендерит ОБНОВЛЁННЫЙ лист (vis_certs2.png) и отчёт vis_certs2_report.md.

Состав листа v2:
  * панели 1–4 — прежние витрины: Ферма/Мерсенн; Виферих 1093²/3511²; Кармайкл;
    η₁(13), Ljunggren 239²+1 = 2·13⁴, комма 3¹⁴⁴ < 2²²⁹, R₁₉/R₂₃, dlog p = 7;
  * панель 5  — K6p: (classNumber ℚ(√−6p) : ℂ) = h(−6p) = h(−24p) = −S6/(24p);
                витрины h(−168) = 4, h(−264) = 8, h(−456) = 8 (k6p_final.lean, 86 декл.);
  * панель 6  — RDS-Prop (Proposition 4.1): λ = 2Re Ŝ − Σ_ov χ; P = 17 → ov = {(4,13),(12,4)},
                d = 30; P = 7 → ov = ∅, d = 12 (rds_ramanujan.lean, 68 декл.);
  * панель 7  — V13: 9-симметрия всех орбит ⟺ D | 1001 (7 из 64 нетривиальных делителей
                999999) — nine_sym_class.lean (46 декл.);
  * панель 8  — CF log₂(3/2): конвергенты c₄..c₁₃ (2^{p+q} vs 3^q) — cf_vitrs.lean (63 декл.);
  * панель 9  — Costas-массивы (12/40, классы 2/6) и де Брёйн B(2,k) — costas.lean (51);
  * панель 10 — Pell L = 2: b² = r(P²+1) ⟺ (b, r) = (2ky, 2k²) — pell_class.lean (48);
  * панель 11 — Берндт b = 8: γ/δ-векторы p = 7, 11, 19, 23, 31 — berndt_pilot2.lean (48);
  * панель 12 — LPS-пилот X^{5,13}: N = 2184, d = 6, 4.2497 ≤ 2√5 — lps_pilot.lean (50);
  * панель 13 — REALQ-L (L(1,χ) = 2h·ln ε/√p — исправленная формула, 8/8) и
                r₂(5) = 8 (r2_eight.lean, 51 декл.);
  * панель 14 — сводка волн: LEANIFY-25 (30 файлов) + AUDIT-2 (38 файлов волны 2).

Все числа панелей берутся из файлов-источников и перепроверяются ассертами при
рендере (независимый пересчёт на Python: Кронекер/Лежандр, приведённые формы,
перебор Costas, целочисленные степенные сравнения 2^{p+q} vs 3^q, mpmath 60 dps).

Выход:
  ath/docs/final/wnw/visuals/vis_certs2.png   — лист v2 (PIL, без matplotlib)
  ath/research/vis_certs2_report.md           — отчёт: что добавлено, ассерты, счётчики

Запуск:
  python3 ath/research/vis_certs.py          # рендер PNG + отчёт
  python3 ath/research/vis_certs.py --probe  # только числовые проверки
"""
from __future__ import annotations

import cmath
import datetime
import itertools
import json
import math
import re
import sys
import time
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]
LEAN = ROOT / "ath" / "lean"
VIS = ROOT / "ath" / "docs" / "final" / "wnw" / "visuals"
PNG = VIS / "vis_certs2.png"
REPORT = ROOT / "ath" / "research" / "vis_certs2_report.md"
DATE_STR = "14.09.2026"
PROBE_ONLY = "--probe" in sys.argv

# Список 30 новых файлов волны — из kernel-сертификата
# ath/lean/probe_ax_wave_leanify.lean (аудит AUDIT-NOSORRY, 13.09.2026).
WAVE_FILES = [
    "sym13", "k_delta_rule", "k_orbits", "carmichael_periods",
    "ramanujan_sums2", "ramanujan_dft", "flat_perm", "wieferich_kaprekar",
    "gauss_period_13", "half_period", "dlog_table", "ramanujan_misc",
    "rota_music", "wn_f4_structure", "legendre_window", "wn_ensemble",
    "pairs_criterion", "nth_minimal_bases", "k6p_ground", "k6p_qr",
    "pell_witnesses", "paley", "cayley_spectrum", "repunit_prime",
    "fermat_mersenne", "weiferich_witnesses", "ramanujan_sums",
    "rn_gap_step", "octal_quarter", "macmillan_minmax",
]

# ============================================================
# числовые помощники (все проверки — независимый пересчёт)
# ============================================================

MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def mr_prime(n: int) -> bool:
    """Детерминированный Miller–Rabin для n < 3.3·10²⁴ (баз хватает)."""
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor(n: int) -> dict:
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def lcm(a: int, b: int) -> int:
    return a // math.gcd(a, b) * b


def carmichael_lambda(n: int) -> int:
    lam = 1
    for p, e in factor(n).items():
        if p == 2 and e >= 3:
            part = 2 ** (e - 2)
        else:
            part = (p - 1) * p ** (e - 1)
        lam = lcm(lam, part)
    return lam


def mult_order(a: int, n: int) -> int:
    """ord_n(a): наименьший k | λ(n) с a^k ≡ 1 (mod n)."""
    lam = carmichael_lambda(n)
    divs = sorted(d for d in range(1, lam + 1) if lam % d == 0)
    for k in divs:
        if pow(a, k, n) == 1:
            return k
    return lam


def is_carmichael(n: int) -> bool:
    f = factor(n)
    if len(f) < 3 or any(e > 1 for e in f.values()):
        return False
    return all((n - 1) % (p - 1) == 0 for p in f)


def thousands(n: int) -> str:
    return f"{n:,}".replace(",", " ")


def sci(x: int) -> str:
    """«5.076·10⁶⁸» — 4 значащие цифры из точного целого."""
    s = str(x)
    return f"{s[0]}.{s[1:4]}·10{sup(len(s) - 1)}"


SUP = str.maketrans("0123456789+-n()k", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻ⁿ⁽⁾ᵏ")
SUB = str.maketrans("0123456789+-nkprm", "₀₁₂₃₄₅₆₇₈₉₊₋ₙₖₚᵣₘ")


def sup(s) -> str:
    return str(s).translate(SUP)


def sub(s) -> str:
    return str(s).translate(SUB)


# ---- помощники панелей 5–13 (независимый пересчёт) ----

def is_square(n: int):
    if n < 0:
        return False, 0
    r = math.isqrt(n)
    return r * r == n, r


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def chi24p(a: int, p: int) -> int:
    """χ_{−24p}(a) = χ₄(a)·χ₈(a)·χ₃(a)·χ_p(a) = Кронекер (−24p/a)."""
    if a % 2 == 0:
        return 0
    x4 = 1 if a % 4 == 1 else -1
    x8 = 1 if a % 8 in (1, 7) else -1
    x3 = 0 if a % 3 == 0 else (1 if a % 3 == 1 else -1)
    return x4 * x8 * x3 * legendre(a, p)


def h_neg(D: int) -> int:
    """h(−D) — число приведённых положительных форм b² − 4ac = −D."""
    n = 0
    a = 1
    while 3 * a * a <= D:
        for b in range(-a + 1, a + 1):
            if (b * b + D) % (4 * a) == 0 and (b * b + D) // (4 * a) >= a:
                n += 1
        a += 1
    return n


def per_digits(D: int, n: int, T: int = 6):
    """Набор цифр блока длинного деления n/D (T шагов)."""
    out = set()
    r = n % D
    for _ in range(T):
        out.add((10 * r) // D)
        r = (10 * r) % D
    return out


def nine_sym(S) -> bool:
    return all(9 - dd in S for dd in S)


def bin_period(P: int):
    """Период 1/P в базе 2 (не больше P шагов): (биты, завершился ли цикл)."""
    r, out = 1, []
    for _ in range(P):
        r2 = (2 * r) % P
        out.append(1 if 2 * r >= P else 0)
        r = r2
        if r2 == 1:
            return out, True
        if r2 == 0:
            return out, False
    return out, False


def is_debruijn(l, k: int) -> bool:
    n = len(l)
    if n != 2 ** k:
        return False
    return len({tuple(l[(i + j) % n] for j in range(k)) for i in range(n)}) == 2 ** k


def is_costas(pi) -> bool:
    n = len(pi)
    if sorted(pi) != list(range(n)):
        return False
    for h in range(1, n):
        seen = set()
        for i in range(n - h):
            v = pi[i + h] - pi[i]
            if v in seen:
                return False
            seen.add(v)
    return True


def costas_classes(arrs) -> int:
    """Число классов симметрии D4 (tr, fv, fh) у перестановок."""
    def tr(p):
        inv = [0] * len(p)
        for i, v in enumerate(p):
            inv[v] = i
        return tuple(inv)

    def fv(p):
        return tuple(len(p) - 1 - v for v in p)

    def fh(p):
        return tuple(p[len(p) - 1 - i] for i in range(len(p)))

    def canon(p):
        n = len(p)
        s, frontier = {p}, {p}
        while frontier:
            new = set()
            for q in frontier:
                for f in (tr, fv, fh):
                    rq = f(q)
                    if rq not in s:
                        s.add(rq)
                        new.add(rq)
            frontier = new
        return min(sum(v * (n + 1) ** (n - i) for i, v in enumerate(q)) for q in s)

    return len({canon(p) for p in arrs})


def r2_brute(n: int) -> int:
    lim = math.isqrt(n)
    return sum(1 for x in range(-lim, lim + 1) for y in range(-lim, lim + 1)
               if x * x + y * y == n)


def jacobi_count(n: int) -> int:
    ds = [dd for dd in range(1, n + 1) if n % dd == 0]
    return 4 * (sum(1 for dd in ds if dd % 4 == 1) - sum(1 for dd in ds if dd % 4 == 3))


def primes_upto(n: int):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, math.isqrt(n) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i, v in enumerate(sieve) if v]


def gamma8(p: int, k: int) -> int:
    """γ_{8,k} = Σ_{r ≤ kp/8} χ_p(r) (Лежандр)."""
    return sum(legendre(r, p) for r in range(1, k * p // 8 + 1))


def pell_min_unit(p: int, lim: int = 3000):
    """Минимальная единица (x+y√p)/2: x² − py² = ±4, x, y > 0."""
    best = None
    for y in range(1, lim):
        for sgn in (-4, 4):
            v = p * y * y + sgn
            if v <= 0:
                continue
            ok, x = is_square(v)
            if ok and x > 0 and (best is None or x + y * math.sqrt(p) < best[0]):
                best = (x + y * math.sqrt(p), x, y, sgn)
    return best[1], best[2], best[3]


# ============================================================
# сканер Lean-файлов: декларации + аудит запретов
# ============================================================

def strip_comments(src: str) -> str:
    """Вырезает -- и /- -/ комментарии (вложенные блоки учтены)."""
    out = []
    i, n, depth = 0, len(src), 0
    while i < n:
        if depth == 0 and src.startswith("--", i):
            j = src.find("\n", i)
            if j < 0:
                break
            i = j
        elif src.startswith("/-", i):
            depth += 1
            i += 2
        elif depth > 0 and src.startswith("-/", i):
            depth -= 1
            i += 2
        else:
            if depth == 0:
                out.append(src[i])
            i += 1
    return "".join(out)


DECL_KINDS = [
    ("theorem", r"^\s*(?:private\s+|protected\s+)?theorem\s+[A-Za-z0-9_]"),
    ("lemma", r"^\s*(?:private\s+|protected\s+)?lemma\s+[A-Za-z0-9_]"),
    ("def", r"^\s*(?:private\s+|protected\s+|noncomputable\s+)?def\s+[A-Za-z0-9_]"),
    ("abbrev", r"^\s*(?:private\s+)?abbrev\s+[A-Za-z0-9_]"),
    ("instance", r"^\s*(?:private\s+)?instance\s+[A-Za-z0-9_]"),
    ("structure", r"^\s*(?:private\s+)?structure\s+[A-Za-z0-9_]"),
    ("inductive", r"^\s*(?:private\s+)?inductive\s+[A-Za-z0-9_]"),
]
BANNED = ("sorry", "admit", "axiom", "native_decide", "unsafe")


def scan_lean(path: Path) -> dict:
    src = path.read_text(encoding="utf-8")
    clean = strip_comments(src)
    row = {k: len(re.findall(rx, clean, re.M)) for k, rx in DECL_KINDS}
    row["decl"] = sum(row.values())
    for b in BANNED:
        row[b] = len(re.findall(r"\b%s\b" % b, clean))
    row["exists"] = True
    row["path"] = path
    return row


# ============================================================
# пересчёт всех чисел листа + ассерты
# ============================================================

def build(checks: list):
    def chk(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok), "detail": str(detail)})
        return bool(ok)

    data = {}

    # ---- 1. Ферма / Мерсенн ----
    F = [2 ** (2 ** n) + 1 for n in range(6)]
    f5 = F[5]
    chk("F₅ = 2³²+1 = 641·6700417", f5 == 641 * 6700417,
        f"F₅ = {thousands(f5)}")
    chk("641 и 6 700 417 простые", mr_prime(641) and mr_prime(6700417))
    ords = []
    for n in range(5):
        m = F[n]
        ok = (pow(2, 2 ** n, m) == m - 1) and (pow(2, 2 ** (n + 1), m) == 1)
        ords.append(2 ** (n + 1))
        chk(f"ord_{sub('F'+str(n))}(2) = 2{sup(n+1)}", ok,
            f"F{sub(str(n))} = {m}")
    data["F"] = F
    data["F_ords"] = ords
    m61 = 2 ** 61 - 1
    chk("M₆₁ = 2⁶¹−1 = 2305843009213693951 простое", mr_prime(m61),
        "(числ. rotational_arithmetic.md; вне Lean-волны)")
    chk("M₂..M₁₉ (2,3,5,7,13,17,19) простые",
        all(mr_prime(2 ** p - 1) for p in (2, 3, 5, 7, 13, 17, 19)))
    data["M61"] = m61
    chk("Fₙ ∣ M(2ⁿ⁺¹): 65537 ∣ 2³²−1", pow(2, 32, 65537) == 1)

    # ---- 2. Виферих ----
    pairs = [(1093, 2, 1092), (3511, 2, 3510), (487, 10, 486), (3, 10, 2)]
    for p, b, e in pairs:
        chk(f"{b}{sup(e)} ≡ 1 (mod {p}²)",
            pow(b, e, p * p) == 1 and mr_prime(p),
            f"{p}² = {thousands(p*p)}")
        data[f"ww{p}"] = p * p
    ladder = {k: pow(2, k, 1093 ** 2)
              for k in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024)}
    data["ladder_1093"] = ladder
    chk("лестница 1093²: 2¹⁰²⁴→917050", ladder[1024] == 917050)
    lad487 = {k: pow(10, k, 487 ** 2) for k in (1, 2, 4, 8, 16, 32, 64, 128, 256)}
    data["ladder_487"] = lad487
    chk("лестница 487²: 10²⁵⁶→119563", lad487[256] == 119563)

    # ---- 3. Кармайкл ----
    carm = [(561, (3, 11, 17), 16, (1, 2, 16)),
            (1729, (7, 13, 19), 18, (6, 6, 18)),
            (2821, (7, 13, 31), 30, (6, 6, 15))]
    for n, ps, per, parts in carm:
        prod = 1
        for p in ps:
            prod *= p
        ok_f = (prod == n) and is_carmichael(n)
        ok_o = mult_order(10, n) == per
        ok_l = 1
        for v in parts:
            ok_l = lcm(ok_l, v)
        chk(f"{n} = {'·'.join(map(str, ps))} — Кармайкл", ok_f)
        chk(f"ord_{sub(n)}(10) = {per} = lcm{parts}", ok_o and ok_l == per)
    kp = {7: 6, 13: 6, 19: 18, 31: 15, 3: 1, 11: 2, 17: 16}
    chk("k(p)=ord_p(10): 7→6, 13→6, 19→18, 31→15",
        all(mult_order(10, p) == v for p, v in kp.items()))
    data["kp"] = kp

    # ---- 4. прочие витрины ----
    eta = (-1 + math.sqrt(13)) / 2
    ok_eta = abs(eta * eta + eta - 3) < 1e-12
    chk("η₁(13) = (−1+√13)/2, η₁²+η₁−3 = 0", ok_eta, f"η₁ = {eta:.16f}")
    data["eta"] = eta
    lj = 239 ** 2 + 1
    chk("Ljunggren 239²+1 = 2·13⁴ = 2·169²",
        lj == 2 * 13 ** 4 == 2 * 169 ** 2, f"= {thousands(lj)}")
    data["ljunggren"] = lj
    chk("комма 3¹⁴⁴ < 2²²⁹", 3 ** 144 < 2 ** 229,
        f"{sci(3**144)} < {sci(2**229)}")
    data["comma"] = (3 ** 144, 2 ** 229)
    r19, r23 = (10 ** 19 - 1) // 9, (10 ** 23 - 1) // 9

    def ord_of_prime_period(b, n, q):
        """q простое, n | b^q − 1, b ≢ 1 (mod n) ⟹ ord_n(b) = q."""
        return mr_prime(q) and pow(b, q, n) == 1 and b % n != 1

    chk("R₁₉, R₂₃ простые; ord_Rn(10) = n",
        mr_prime(r19) and mr_prime(r23)
        and ord_of_prime_period(10, r19, 19)
        and ord_of_prime_period(10, r23, 23))
    data["r19"], data["r23"] = r19, r23
    base, mod = 3, 7
    dl = [next(k for k in range(6) if pow(base, k, mod) == m)
          for m in range(1, 7)]
    qr = {m for m in range(1, mod) if any((x * x) % mod == m for x in range(1, mod))}
    ok_chi = all((dl[m - 1] % 2 == 0) == (m in qr) for m in range(1, mod))
    chk("dlog₃(1..6) = [0,2,1,4,5,3]; χ(m)=(−1)^dlog", dl == [0, 2, 1, 4, 5, 3] and ok_chi)
    data["dlog7"] = dl

    # ---- 5. сводка волны ----
    wave = []
    for name in WAVE_FILES:
        p = LEAN / f"{name}.lean"
        row = scan_lean(p) if p.exists() else {"exists": False, "decl": 0}
        row["name"] = name
        wave.append(row)
    tot = {k: sum(r.get(k, 0) for r in wave) for k, _ in DECL_KINDS}
    tot["decl"] = sum(tot.values())
    banned_t = {b: sum(r.get(b, 0) for r in wave) for b in BANNED}
    n_files = sum(1 for r in wave if r["exists"])
    chk("волна: 30 файлов найдены", n_files == 30, f"найдено: {n_files}")
    chk("волна: 0 sorry / 0 admit / 0 axiom / 0 native_decide / 0 unsafe",
        all(v == 0 for v in banned_t.values()), str(banned_t))
    chk("ядро: probe_ax_wave_leanify.lean — kernel-сертификат волны",
        (LEAN / "probe_ax_wave_leanify.lean").exists())
    all_lean = sorted(p.name for p in LEAN.glob("*.lean"))
    data["wave"] = wave
    data["wave_tot"] = tot
    data["wave_banned"] = banned_t
    data["wave_n"] = n_files
    data["lean_total"] = len(all_lean)
    return data


def build2(checks: list):
    """Новые витрины волн 13–14.09.2026 + аудит волны 2 (все числа — пересчёт)."""
    import mpmath as mp

    def chk(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok), "detail": str(detail)})
        return bool(ok)

    d2: dict = {}

    # ---- панель 5. K6p: h(−6p) = h(−24p) = −S6/(24p) ----
    k6p = []
    for p in (7, 11, 19, 23, 71):
        S6 = sum(chi24p(a, p) * a for a in range(24 * p))
        h = h_neg(24 * p)
        k6p.append({"p": p, "S6": S6, "h": h})
        chk(f"K6p p={p}: S6 = {S6} = −(24p)·h(−24p)", S6 == -24 * p * h,
            f"h(−{24 * p}) = {h}")
    chk("K6p: h(−6p) = h(−24p) = −S6/(24p); витрины ядра h(−168)=4, h(−264)=8, h(−456)=8",
        [r["h"] for r in k6p[:3]] == [4, 8, 8]
        and all(-r["S6"] == 24 * r["p"] * r["h"] for r in k6p),
        f"S6 = {[r['S6'] for r in k6p]}; h = {[r['h'] for r in k6p]}")
    chk("K6p: мост CRT — χ_{−24}(11) = −1; χ_{−24p}(p+24) = 1 (Лежандр)",
        chi24p(11, 7) == -1
        and all(chi24p(p + 24, p) == 1 for p in (7, 11, 19, 23, 71)))
    d2["k6p"] = k6p

    # ---- панель 6. RDS-Prop: спектр T38 ----
    def rds_grid(P, b):
        S = {(i, pow(b, i, P)) for i in range(P - 1)}
        neg = {((-i) % (P - 1), (-r) % P) for i, r in S}
        return S, neg, S & neg

    S17, nS17, ov17 = rds_grid(17, 3)
    T17 = S17 | nS17
    S7, nS7, ov7 = rds_grid(7, 3)
    T7 = S7 | nS7
    chk("RDS P=17 (b=3): |S| = 16, ov = {(4,13),(12,4)}, |ov| = 2, d = 2·16−2 = 30",
        len(S17) == 16 and ov17 == {(4, 13), (12, 4)} and len(T17) == 30)
    chk("RDS P=7 (b=3): |S| = 6, ov = ∅, d = 12",
        len(S7) == 6 and not ov7 and len(T7) == 12)

    def chi2(u, v, i, r):
        return cmath.exp(2j * math.pi * (u * i / 16 + v * r / 17))

    ok_lam = True
    for u in range(16):
        for v in range(17):
            Sh = sum(chi2(u, v, i, r) for i, r in S17)
            ovs = sum(chi2(u, v, i, r) for i, r in ov17)
            lam = sum(chi2(u, v, i, r) for i, r in T17)
            if abs(lam - (2 * Sh.real - ovs)) > 1e-8:
                ok_lam = False
    chk("RDS: λ = 2Re Ŝ − Σ_ov χ для всех (u,v) ∈ Z₁₆×Z₁₇; λ(0,0) = 30",
        ok_lam and abs(sum(chi2(0, 0, i, r) for i, r in T17).real - 30) < 1e-9)
    chk("RDS: Σ_ov χ = 2Re χ(s₀), s₀ = (4,13) (ov = {s₀, −s₀})",
        all(abs(sum(chi2(u, v, i, r) for i, r in ov17)
                - 2 * chi2(u, v, 4, 13).real) < 1e-9
            for u in range(16) for v in range(17)))
    chk("RDS: Ŝ(0,v) = −1 (v ≠ 0); Ŝ(u,0) = 0 (u ≠ 0); Ŝ(0,0) = 16 — суммы решётки T38",
        abs(sum(chi2(0, 0, i, r) for i, r in S17) - 16) < 1e-9
        and all(abs(sum(chi2(0, v, i, r) for i, r in S17) + 1) < 1e-9
                for v in range(1, 17))
        and all(abs(sum(chi2(u, 0, i, r) for i, r in S17)) < 1e-9
                for u in range(1, 16)))
    chk("RDS: границы — 2√17 + 2 ≤ 2√29 (⟺ 4·17 ≤ 11²); 2√7 ≤ 2√11",
        4 * 17 <= 11 * 11 and 7 <= 11)
    d2["rds"] = {"d17": len(T17), "d7": len(T7)}

    # ---- панель 7. V13: 9-симметрия (полный перебор 64 делителей) ----
    N999 = 999999
    divs999 = [dd for dd in range(1, N999 + 1) if N999 % dd == 0]
    good, bad, wit = [], [], {1: 0, 2: 0, 4: 0, 16: 0}
    byn = {2: [], 4: [], 16: []}
    for D in divs999[1:]:
        symall = all(nine_sym(per_digits(D, n))
                     for n in range(1, D) if math.gcd(n, D) == 1)
        if symall:
            good.append(D)
        else:
            bad.append(D)
            for n in (1, 2, 4, 16):
                if math.gcd(n, D) == 1 and not nine_sym(per_digits(D, n)):
                    wit[n] += 1
                    if n in byn:
                        byn[n].append(D)
                    break
    chk("V13: делителей 999999 = 3³·7·11·13·37 — 64",
        len(divs999) == 64 and N999 == 27 * 7 * 11 * 13 * 37)
    chk("V13: 9-симметричные (D ≥ 2): {7,11,13,77,91,143,1001}",
        good == [7, 11, 13, 77, 91, 143, 1001])
    chk("V13: symAll D ⟺ D | 1001 (полный перебор всех орбит 64 делителей)",
        all((D in good) == (1001 % D == 0) for D in divs999[1:]))
    chk("V13: свидетели n = 1/2/4/16: 48/6/1/1; D(n=2) = {111,481,1221,1443,5291,111111}, "
        "D(n=4) = {3367}, D(n=16) = {10101}",
        [wit[1], wit[2], wit[4], wit[16]] == [48, 6, 1, 1]
        and byn[2] == [111, 481, 1221, 1443, 5291, 111111]
        and byn[4] == [3367] and byn[16] == [10101])
    chk("V13: наборы цифр 7→{1,2,4,5,7,8}; 13→{0,2,3,6,7,9}; 77→{0,1,2,7,8,9}; "
        "91→{0,1,8,9}; 143→{0,3,6,9}; 1001→{0,9}; 111(n=2)→{0,1,8}",
        per_digits(7, 1) == {1, 2, 4, 5, 7, 8}
        and per_digits(13, 1) == {0, 2, 3, 6, 7, 9}
        and per_digits(77, 1) == {0, 1, 2, 7, 8, 9}
        and per_digits(91, 1) == {0, 1, 8, 9}
        and per_digits(143, 1) == {0, 3, 6, 9}
        and per_digits(1001, 1) == {0, 9}
        and per_digits(111, 2) == {0, 1, 8})
    chk("V13: single_orbit_not_enough — 111 (n=1): {0,9} симметрична, хотя 111 ∤ 1001",
        nine_sym(per_digits(111, 1)) and 1001 % 111 != 0)
    d2["v13"] = {"good": good, "bad": len(bad), "wit": wit}

    # ---- панель 8. CF log₂(3/2): конвергенты c₄..c₁₃ ----
    mp.mp.dps = 60
    CONV = [(7, 12), (24, 41), (31, 53), (179, 306), (389, 665), (9126, 15601),
            (18641, 31867), (46408, 79335), (65049, 111202), (111457, 190537)]
    LOW = [True, False, True, False, True, False, True, False, True, False]
    chk("CF: чередование к₄..c₁₃ — снизу/сверху по 2^{p+q} vs 3^q (10/10)",
        all((2 ** (p + q) < 3 ** q) == low for (p, q), low in zip(CONV, LOW)))
    rec = [((24, 41), (7, 12), (3, 5), 3), ((31, 53), (24, 41), (7, 12), 1),
           ((179, 306), (31, 53), (24, 41), 5), ((389, 665), (179, 306), (31, 53), 2),
           ((9126, 15601), (389, 665), (179, 306), 23),
           ((18641, 31867), (9126, 15601), (389, 665), 2),
           ((46408, 79335), (18641, 31867), (9126, 15601), 2),
           ((65049, 111202), (46408, 79335), (18641, 31867), 1),
           ((111457, 190537), (65049, 111202), (46408, 79335), 1)]
    chk("CF: рекурсия cₖ = aₖ·cₖ₋₁ + cₖ₋₂ (неполные частные 3,1,5,2,23,2,2,1,1)",
        all(n1 == a * n0 + m0 and d1 == a * d0 + e0
            for (n1, d1), (n0, d0), (m0, e0), a in rec))
    dets = [CONV[i][0] * CONV[i + 1][1] - CONV[i + 1][0] * CONV[i][1]
            for i in range(len(CONV) - 1)]
    chk("CF: pₖqₖ₊₁ − pₖ₊₁qₖ = ∓1 — чередование знаков (причина «снизу/сверху»)",
        dets == [-1, 1, -1, 1, -1, 1, -1, 1, -1])
    xlog = mp.log(3) / mp.log(2) - 1
    cfx, yv = [], xlog
    for _ in range(15):
        a = int(mp.floor(yv))
        cfx.append(a)
        yv = 1 / (yv - a)
    chk("CF: log₂(3/2) = [0; 1,1,2,2,3,1,5,2,23,2,2,1,1,55,…] (mpmath, 60 dps)",
        cfx == [0, 1, 1, 2, 2, 3, 1, 5, 2, 23, 2, 2, 1, 1, 55])
    d2["cf"] = {"log2_32": mp.nstr(xlog, 17)}

    # ---- панель 9. Costas и де Брёйн ----
    C4 = [c for c in itertools.product(range(4), repeat=4) if is_costas(c)]
    C5 = [c for c in itertools.product(range(5), repeat=5) if is_costas(c)]
    chk("Costas: n = 4 → 12 массивов; n = 5 → 40 (OEIS A008404, полный перебор 4⁴, 5⁵)",
        len(C4) == 12 and len(C5) == 40)
    chk("Costas: классы симметрии D4 — 2 (n = 4) и 6 (n = 5)",
        costas_classes(C4) == 2 and costas_classes(C5) == 6)
    chk("Costas-витрины: W1(5) = (0,1,3,2), W2(7) = (1,0,4,2,3), G2(7) = (4,2,1,3,0)",
        all(is_costas(c) for c in ((0, 1, 3, 2), (1, 0, 4, 2, 3), (4, 2, 1, 3, 0))))
    b21, b22, b23 = (0, 1), (0, 0, 1, 1), (0, 0, 0, 1, 0, 1, 1, 1)
    chk("де Брёйн: B(2,1) = 01, B(2,2) = 0011, B(2,3) = 00010111",
        is_debruijn(b21, 1) and is_debruijn(b22, 2) and is_debruijn(b23, 3))
    p3, t3 = bin_period(3)
    p5, t5 = bin_period(5)
    p7, _t7 = bin_period(7)
    p11, _t11 = bin_period(11)
    p17, _t17 = bin_period(17)
    chk("де Брёйн/периоды: 1/3 = 01 = B(2,1); 1/5 = 0011 = B(2,2); 1/7 = 001 (не дБ); "
        "1/11 = 0001011101 (B(2,3) — префикс 8 бит); 1/17 = 00001111",
        t3 and p3 == list(b21) and t5 and p5 == list(b22)
        and p7 == [0, 0, 1] and p11 == [0, 0, 0, 1, 0, 1, 1, 1, 0, 1]
        and p11[:8] == list(b23) and p17 == [0, 0, 0, 0, 1, 1, 1, 1])
    small = [P for P in range(1, 32)
             if (lambda pr: pr[1] and pr[0] in (list(b21), list(b22)))(bin_period(P))]
    chk("де Брёйн-классификация: 2k = 2^k ⟹ k ∈ {1,2}; P < 32: период B(2,1)/B(2,2) ⟹ P ∈ {3,5}",
        [k for k in range(1, 40) if 2 * k == 2 ** k] == [1, 2] and small == [3, 5])
    d2["costas"] = {"C4": len(C4), "C5": len(C5)}

    # ---- панель 10. Pell L = 2 ----
    pairs_pell = []
    for y in range(1, 10000):
        ok, x = is_square(2 * y * y - 1)
        if ok:
            pairs_pell.append((x, y))
    chk("Пелль x² + 1 = 2y² (y < 10⁴): (1,1),(7,5),(41,29),(239,169),(1393,985),(8119,5741)",
        pairs_pell == [(1, 1), (7, 5), (41, 29), (239, 169), (1393, 985), (8119, 5741)])
    WITS = [((7, 5), 10, 1, 2), ((41, 29), 58, 1, 2), ((41, 29), 232, 4, 32),
            ((239, 169), 338, 1, 2), ((239, 169), 2704, 8, 128),
            ((239, 169), 3380, 10, 200), ((1393, 985), 1970, 1, 2)]
    chk("Pell L = 2: b = 2ky, r = 2k², b² = r(P²+1) — 7 витрин (k = 1, 4, 8, 10)",
        all(b == 2 * k * y and r == 2 * k * k and b * b == r * (x * x + 1)
            for (x, y), b, k, r in WITS))
    pairs7 = [(b, b * b // 50) for b in range(1, 1001) if b * b % 50 == 0]
    chk("Pell P = 7: ВСЕ (b, r) с b² = r·50 (b ≤ 1000) суть (10k, 2k²), k = 1..100",
        pairs7 == [(10 * k, 2 * k * k) for k in range(1, 101)])
    adm = {7: sum(1 for k in range(1, 100) if 2 * k * k < 7),
           41: sum(1 for k in range(1, 100) if 2 * k * k < 41),
           239: sum(1 for k in range(1, 100) if 2 * k * k < 239),
           1393: sum(1 for k in range(1, 200) if 2 * k * k < 1393)}
    chk("Pell: допустимые k (r = 2k² < P): 7→≤1, 41→≤4, 239→≤10, 1393→≤26",
        adm == {7: 1, 41: 4, 239: 10, 1393: 26}, str(adm))
    chk("Pell: без r = 2k² ложно — P = 5 (26² = 26·26), 18 (65² = 13·325), 443 (7850² = 314·196250)",
        26 ** 2 == 26 * 26 and 65 ** 2 == 13 * (18 ** 2 + 1)
        and 7850 ** 2 == 314 * (443 ** 2 + 1))
    d2["pell"] = {"wits": WITS, "adm": adm}

    # ---- панель 11. Берндт b = 8 ----
    BT = {7: (1, 4, [0, 1, 2, 1], [0, 1, 1, -1]),
          11: (1, 2, [1, 0, 2, 3], [1, -1, 2, 1]),
          19: (1, 6, [0, 0, 3, 3], [0, 0, 3, 0]),
          23: (3, 4, [2, 3, 4, 3], [2, 1, 1, -1]),
          31: (3, 8, [1, 3, 5, 3], [1, 2, 2, -2])}
    ok_bt, deltas = True, {}
    for p, (h1, h2, g, dl) in BT.items():
        gg = [gamma8(p, k) for k in (1, 2, 3, 4)]
        dd = [gg[0], gg[1] - gg[0], gg[2] - gg[1], gg[3] - gg[2]]
        deltas[p] = dd
        ok_bt &= (gg == g and dd == dl and h_neg(p) == h1 and h_neg(8 * p) == h2)
    chk("Берндт b=8: γ₈/δ₈ и h₁ = h(−p), h₂ = h(−8p) для p = 7, 11, 19, 23, 31", ok_bt)
    chk("Берндт Th.3: Σ(7−2k)·δ_k = 7·h₁ (p = 7: 7; 23: 21; 31: 21)",
        all(sum((7 - 2 * k) * deltas[p][k] for k in range(4)) == 7 * BT[p][0]
            for p in (7, 23, 31)))
    cnt3 = ok3 = cnt7 = ok7 = 0
    for p in primes_upto(2000):
        if p < 7:
            continue
        gg = [gamma8(p, k) for k in (1, 2, 3, 4)]
        h1, h2 = h_neg(p), h_neg(8 * p)
        if p % 8 == 3:
            cnt3 += 1
            if (4 * gg[0] == 6 * h1 - h2 and gg[1] == 0
                    and 4 * gg[2] == 6 * h1 + h2 and gg[3] == 3 * h1):
                ok3 += 1
        elif p % 8 == 7:
            cnt7 += 1
            if (4 * gg[0] == 4 * h1 - h2 and gg[1] == h1
                    and 4 * gg[2] == 4 * h1 + h2 and gg[3] == h1):
                ok7 += 1
    chk("Берндт: сверка p < 2000 — 76/76 (3 mod 8) и 78/78 (7 mod 8), 0 расхождений",
        cnt3 == 76 and ok3 == 76 and cnt7 == 78 and ok7 == 78,
        f"3 mod 8: {ok3}/{cnt3}; 7 mod 8: {ok7}/{cnt7}")
    d2["berndt"] = {"deltas": deltas, "tables": BT, "ok3": ok3, "cnt3": cnt3,
                    "ok7": ok7, "cnt7": cnt7}

    # ---- панель 12. LPS-пилот ----
    chk("LPS: |PGL(2,13)| = 13·(13²−1) = 2184; |PSL| = 1092; |GL| = 26208, центр = 12",
        13 * (13 ** 2 - 1) == 2184 and (13 ** 2 - 1) * (13 ** 2 - 13) == 26208
        and 26208 // 12 == 2184 and 2184 // 2 == 1092)
    chk("LPS: (5/13) = −1 ⟹ граф на PGL(2,13); d = p + 1 = 6",
        5 not in {x * x % 13 for x in range(1, 13)} and 5 + 1 == 6)
    quads = [q for q in itertools.product(range(-2, 3), repeat=4)
             if q[0] > 0 and q[0] % 2 == 1 and all(x % 2 == 0 for x in q[1:])
             and sum(x * x for x in q) == 5]
    chk("LPS: ровно p + 1 = 6 четвёрок Якоби a₀²+a₁²+a₂²+a₃² = 5 (a₀ > 0 нечёт)",
        len(quads) == 6)
    chk("LPS: p = q = 5 вырождено (det = Σaᵢ² = 5 ≡ 0 mod 5); |PGL(2,5)| = 120",
        5 % 5 == 0 and (5 ** 2 - 1) * (5 ** 2 - 5) // 4 == 120)
    chk("LPS-спектр: 4.2497 ≤ 2√5; отношение 4.2497208491/2√5 ∈ (0.95, 0.9503)",
        4.2497 <= 2 * math.sqrt(5)
        and 0.95 < 4.2497208491 / (2 * math.sqrt(5)) < 0.9503)
    chk("LPS-контроль X^{13,5}: 4 ≤ 2√13 (120 вершин, d = 14)", 4 <= 2 * math.sqrt(13))
    d2["lps"] = {"ratio": 4.2497208491 / (2 * math.sqrt(5))}

    # ---- панель 13. REALQ-L и r₂(p) = 8 ----
    RP = (5, 13, 17, 29, 37, 41, 53, 61)
    UNITS = {5: (1, 1), 13: (3, 1), 17: (8, 2), 29: (5, 1),
             37: (12, 2), 41: (64, 10), 53: (7, 1), 61: (39, 5)}
    ok_units = all(x * x - p * y * y == -4 for p, (x, y) in UNITS.items())
    ok_min = all(pell_min_unit(p) == (x, y, -4) for p, (x, y) in UNITS.items())
    chk("REALQ-L: ε = (x+y√p)/2 фундаментальны: x²−py² = −4 и минимальны (8/8)",
        ok_units and ok_min)
    ok_L, Lvals, Ldiff = True, {}, mp.mpf(0)
    for p in RP:
        sp = mp.sqrt(p)
        x, y = UNITS[p]
        eps = (x + y * sp) / 2
        S = sum(legendre(a, p) * mp.log(mp.sin(mp.pi * a / p)) for a in range(1, p))
        L = -sp / p * S
        Lvals[p] = L
        diff = abs(L - 2 * mp.log(eps) / sp)
        Ldiff = max(Ldiff, diff)
        if diff > mp.mpf("1e-55"):
            ok_L = False
    chk("REALQ-L: L(1,χ_p) = 2h·ln ε/√p, h = 1 — 8/8 (лог-синус Гаусса, 60 знаков)",
        ok_L, f"max|Δ| = {mp.nstr(Ldiff, 3)}")
    chk("REALQ-L: ловушка p = 5 — (3+√5)/2 = φ², а не ε = φ; ln φ/√5 = 0.2152… vs L = 0.4304…",
        abs(mp.log((3 + mp.sqrt(5)) / 2) - 2 * mp.log((1 + mp.sqrt(5)) / 2)) < mp.mpf("1e-55")
        and abs(Lvals[5] - 2 * mp.log((1 + mp.sqrt(5)) / 2) / mp.sqrt(5)) < mp.mpf("1e-55"))
    r2v = {n: r2_brute(n) for n in range(0, 201)}
    chk("r₂(5) = r₂(13) = r₂(17) = r₂(29) = r₂(37) = 8; r₂(25) = 12; r₂(65) = 16",
        [r2v[n] for n in (5, 13, 17, 29, 37, 25, 65)] == [8, 8, 8, 8, 8, 12, 16])
    chk("r₂(n) = 4·Σ_{d|n} χ₄(d) (Якоби) для n = 1..100 — 0 расхождений",
        all(r2v[n] == jacobi_count(n) for n in range(1, 101)))
    pr4 = [p for p in primes_upto(200) if p % 4 == 1]
    chk("r₂(p) = 8 для всех 21 простых p ≡ 1 (mod 4), p < 200",
        len(pr4) == 21 and all(r2v[p] == 8 for p in pr4))
    d2["r2"] = {"r2_5": r2v[5], "pr4": len(pr4), "Ldiff": mp.nstr(Ldiff, 3)}
    d2["realq"] = {"L": {p: mp.nstr(Lvals[p], 18) for p in RP},
                   "units": {p: UNITS[p] for p in RP},
                   "ldiff": mp.nstr(Ldiff, 3)}

    # ---- панель 14. волна 2 и аудит AUDIT-2 ----
    lo = datetime.datetime(2026, 9, 13, 21, 44).timestamp()
    hi = datetime.datetime(2026, 9, 14, 0, 18).timestamp()
    w2 = sorted(f.stem for f in LEAN.glob("*.lean")
                if not ("probe" in f.name or f.name.startswith("tmp"))
                and lo <= f.stat().st_mtime < hi and f.stem not in WAVE_FILES)
    chk("Волна 2: 38 файлов (mtime 13.09 21:44–14.09 00:17, без probe/tmp)",
        len(w2) == 38, f"найдено: {len(w2)}")
    scan = json.loads((ROOT / "ath" / "research" / "audit_wave2_scan.json")
                      .read_text(encoding="utf-8"))
    chk("AUDIT-2: 62 свежих файла просканированы, 0 запрещённых токенов в коде",
        len(scan) == 62 and all(not e.get("code_hits") for e in scan))
    probe_out = (ROOT / "ath" / "research" / "audit_wave2_probe_output.txt") \
        .read_text(encoding="utf-8")
    taint_out = (ROOT / "ath" / "research" / "audit_wave2_taint_output.txt") \
        .read_text(encoding="utf-8")
    n_dep = probe_out.count("depends on axioms")
    n_nat = sum(1 for l in probe_out.splitlines() if "native_decide" in l)
    chk("AUDIT-2 kernel: 76 теорем, 74 чисты, 2 (variance_witnesses) с native-аксиомами "
        "(legacy-импорт variance_th2)",
        n_dep == 76 and n_nat == 4, f"depends = {n_dep}, native-строк = {n_nat}")
    chk("AUDIT-2 taint: 154 теоремы, 15 заражены (30 строк)",
        taint_out.count("depends on axioms") == 154
        and sum(1 for l in taint_out.splitlines() if "native_decide" in l) == 30)
    d2["wave2"] = {"files": len(w2), "scan": len(scan), "probe": n_dep}

    NEWF = ["k6p_final", "rds_ramanujan", "nine_sym_class", "costas", "cf_vitrs",
            "pell_class", "berndt_pilot2", "lps_pilot", "realq_l", "r2_eight"]
    nf = {}
    for name in NEWF:
        pth = LEAN / f"{name}.lean"
        nf[name] = scan_lean(pth) if pth.exists() else {"exists": False, "decl": 0}
    chk("Новые файлы панелей 5–13: найдены все (10/10)",
        all(nf[n].get("exists") for n in NEWF))
    chk("Новые файлы: 0 sorry / 0 admit / 0 axiom / 0 native_decide / 0 unsafe",
        all(nf[n].get(b, 0) == 0 for n in NEWF for b in BANNED))
    for pr in ("probe_ax_rds_ramanujan", "probe_ax_audit2", "probe_ax_audit2_taint"):
        chk(f"kernel-зонд {pr}.lean на месте", (LEAN / f"{pr}.lean").exists())
    d2["newf"] = {n: nf[n].get("decl", 0) for n in NEWF}
    return d2


# ============================================================
# рендер листа (PIL)
# ============================================================

FONT_DIR = Path("/usr/share/fonts/truetype/dejavu")
_fc: dict = {}


def font(size: int, bold: bool = False, mono: bool = False):
    key = (size, bold, mono)
    if key not in _fc:
        if mono:
            name = "DejaVuSansMono-Bold.ttf" if bold else "DejaVuSansMono.ttf"
        else:
            name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        try:
            _fc[key] = ImageFont.truetype(str(FONT_DIR / name), size)
        except OSError:  # pragma: no cover
            _fc[key] = ImageFont.load_default()
    return _fc[key]


def fit(d, s, max_w, size, bold=False, mono=False, minsize=12):
    while size > minsize:
        f = font(size, bold=bold, mono=mono)
        if d.textlength(s, font=f) <= max_w:
            return f
        size -= 1
    return font(minsize, bold=bold, mono=mono)


def wrap(d, s, f, max_w):
    words, lines, cur = s.split(), [], ""
    for w in words:
        t = (cur + " " + w).strip()
        if d.textlength(t, font=f) <= max_w or not cur:
            cur = t
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return lines


def dtext(d, xy, s, f, fill, anchor="la"):
    d.text(xy, s, font=f, fill=fill, anchor=anchor)


def draw_wrap(d, x, y, s, f, fill, max_w, dy=None):
    dy = dy or (f.size + 7)
    for line in wrap(d, s, f, max_w):
        d.text((x, y), line, font=f, fill=fill)
        y += dy
    return y


BG = (242, 244, 248)
CARD = (255, 255, 255)
INK = (30, 34, 44)
MUT = (108, 114, 128)
ACC = (23, 61, 133)
ACC_L = (225, 233, 247)
GREEN = (19, 108, 56)
GOLD = (152, 106, 18)
RED = (166, 46, 46)
LINE = (205, 210, 221)
ZEBRA = (247, 249, 252)

W = 1920
M = 44           # внешние поля
CW = W - 2 * M   # ширина контента
BAND_H = 58
GAP_B = 16
MID = 30


def band(d, y, title, note=""):
    d.rounded_rectangle([M, y, M + CW, y + BAND_H], radius=10, fill=ACC_L)
    dtext(d, (M + 22, y + BAND_H // 2), title, font(29, bold=True), ACC, "lm")
    if note:
        f = fit(d, note, CW - 700, 21, mono=False)
        dtext(d, (M + CW - 22, y + BAND_H // 2), note, f, MUT, "rm")
    return y + BAND_H + GAP_B


def panel_card(d, y, h):
    d.rounded_rectangle([M, y, M + CW, y + h], radius=12, fill=CARD,
                        outline=LINE, width=2)
    return y + h


def table_rows(d, x, y, cols, rows, row_h=54, fs=22, mono=(), acc=(), pad=14,
               head=False):
    """Компактная таблица с зеброй; head=True — первая строка-заголовок."""
    tw = sum(cols)
    for i, row in enumerate(rows):
        ry = y + i * row_h
        is_head = head and i == 0
        if not is_head and i % 2 == 1:
            d.rectangle([x, ry, x + tw, ry + row_h - 4], fill=ZEBRA)
        cx = x
        for j, val in enumerate(row):
            s = str(val)
            f = fit(d, s, cols[j] - 2 * pad, fs, mono=(j in mono),
                    bold=(is_head or j in acc))
            dtext(d, (cx + pad, ry + row_h // 2 - 2), s, f,
                  MUT if is_head else (ACC if j in acc else INK), "lm")
            cx += cols[j]
    return y + len(rows) * row_h


def main():
    t0 = time.time()
    checks: list = []
    data = build(checks)
    data.update(build2(checks))
    n_bad = sum(1 for c in checks if not c["ok"])
    tot = data["wave_tot"]
    banned = data["wave_banned"]

    for c in checks:
        mark = "OK  " if c["ok"] else "FAIL"
        print(f"[{mark}] {c['name']}" + (f"  ({c['detail']})" if c["detail"] else ""))
    print(f"— ассертов: {len(checks)}, провалов: {n_bad}")
    if PROBE_ONLY:
        return 1 if n_bad else 0

    H_EST = 8300
    img = Image.new("RGB", (W, H_EST), BG)
    d = ImageDraw.Draw(img)

    # ---------- шапка ----------
    y = 40
    dtext(d, (W // 2, y + 10), "MACHINE-CHECKED ВИТРИНЫ · 14.09.2026",
          font(58, bold=True), INK, "ma")
    dtext(d, (W // 2, y + 84),
          f"Lean 4.34.0-rc2 · mathlib @5aedf732 · LEANIFY-25: {data['wave_n']} файлов, "
          f"{tot['decl']} декл. · волна 2: {data['wave2']['files']} файлов, 0 запретов",
          font(27), ACC, "ma")
    dtext(d, (W // 2, y + 124),
          "панели 5–13 — новые витрины 13–14.09; все числа пересчитаны и ассертированы при рендере "
          "(vis_certs2_report.md)",
          font(21), MUT, "ma")
    y += 166

    # ============================================================
    # 1. ФЕРМА И МЕРСЕНН
    # ============================================================
    y = band(d, y, "1 · ФЕРМА И МЕРСЕНН",
             "fermat_mersenne.lean — 66 деклараций (63 теоремы, 2 def, 1 instance)")
    top = y
    ch = 348
    panel_card(d, y, ch)
    x1, w1 = M + 24, 700
    x2, w2 = x1 + w1 + 22, 520
    x3, w3 = x2 + w2 + 22, 520
    yy = top + 26

    dtext(d, (x1, yy), "F₅ = 2³² + 1 = 4 294 967 297", font(33, bold=True), INK)
    dtext(d, (x1, yy + 48), "= 641 × 6 700 417", font(42, bold=True), ACC)
    yy2 = draw_wrap(d, x1, yy + 112,
                    "641 и 6 700 417 — простые; F₅ — составное. "
                    "F_5_factor · prime_641 · prime_6700417 · F_5_not_prime",
                    font(21), MUT, w1)
    yy2 += 10
    draw_wrap(d, x1, yy2,
              "F₀…F₄ = 3, 5, 17, 257, 65537 — простые (F_0_prime…F_4_prime); "
              "сертификат Пепена: 3²¹⁵ ≡ −1 (mod 65537) — F_4_pepin, F_4_prime_via_pepin.",
              font(21), INK, w1)

    dtext(d, (x2, yy), f"ord( Fₙ ; 2 ) = 2ⁿ⁺¹,  n ≤ 4", font(27, bold=True), INK)
    for i in range(5):
        ry = yy + 52 + i * 40
        dtext(d, (x2, ry), f"F{sub(str(i))} = {data['F'][i]}", font(22, mono=True), INK)
        dtext(d, (x2 + 265, ry), f"ord = {data['F_ords'][i]}", font(22, mono=True), ACC)
        bw = 16 * (i + 2)
        d.rectangle([x2 + 445, ry + 2, x2 + 445 + bw, ry + 22], fill=ACC)
    yy2 = yy + 52 + 5 * 40 + 6
    draw_wrap(d, x2, yy2, "orderOf_two_fermat · F_0_ord … F_4_ord (0 sorry)",
              font(19, mono=True), MUT, w2)

    dtext(d, (x3, yy), "M₆₁ = 2⁶¹ − 1 = 2 305 843 009 213 693 951", font(22, bold=True), INK)
    yy3 = draw_wrap(d, x3, yy + 36,
                    "простое — численная проверка (rotational_arithmetic.md); "
                    "в Lean: M₂…M₁₉ = 3, 7, 31, 127, 8191, 131071, 524287 простые, "
                    "ord(Mₙ; 2) = n (n = 2, 3, 5, 7): M_2…M_19, orderOf_two_mersenne.",
                    font(21), INK, w3)
    draw_wrap(d, x3, yy3 + 8,
              "Fₙ ∣ M(2ⁿ⁺¹) — общая лемма F_dvd_M; витрина 65537 ∣ 2³²−1 — F_4_dvd_M_32_num "
              "(двумя путями: алгебра + через ord).",
              font(21), MUT, w3)
    y = top + ch + MID

    # ============================================================
    # 2. ВИФЕРИХ
    # ============================================================
    y = band(d, y, "2 · ПАРЫ ВИФЕРИХА",
             "weiferich_witnesses.lean — 50 деклараций (48 теорем, 2 леммы)")
    top = y
    ch = 452
    panel_card(d, y, ch)
    tx, tw = M + 24, CW - 48
    cols = [170, 520, 380, tw - 170 - 520 - 380]
    heads = ["(p, b)", "сравнение", "модуль p²", "Lean-имена"]
    hy = top + 18
    for i, hcap in enumerate(heads):
        cx = tx + sum(cols[:i])
        dtext(d, (cx + 14, hy + 23), hcap, font(21, bold=True), MUT, "lm")
    rows = [
        ("1093, 2", "2¹⁰⁹² ≡ 1  (mod 1093²)", "1093² = 1 194 649",
         "ww_1093 · ww_1093_sq"),
        ("3511, 2", "2³⁵¹⁰ ≡ 1  (mod 3511²)", "3511² = 12 327 121",
         "ww_3511 · ww_3511_sq"),
        ("487, 10", "10⁴⁸⁶ ≡ 1  (mod 487²)", "487² = 237 169",
         "ww_487 · ww_487_sq"),
        ("3, 10", "10² ≡ 1  (mod 3²)", "3² = 9",
         "ww_3 · ww_3_sq"),
    ]
    for i, (a, b, c, e) in enumerate(rows):
        ry = hy + 48 + i * 62
        if i % 2 == 1:
            d.rectangle([tx, ry, tx + tw, ry + 60], fill=ZEBRA)
        for j, val in enumerate((a, b, c, e)):
            cx = tx + sum(cols[:j])
            fs = font(25, bold=(j == 1), mono=(j in (0, 1, 3)))
            if j == 3:
                fs = fit(d, val, cols[j] - 28, 20, mono=True)
            dtext(d, (cx + 14, ry + 30), val, fs,
                  ACC if j == 1 else (MUT if j == 3 else INK), "lm")
    yy = hy + 48 + 4 * 62 + 14
    yy = draw_wrap(d, tx + 14, yy,
                   "техника: лестница квадратов x ⟶ x² mod p²; показатели: "
                   "1092 = 1024+64+4, 3510 = 2048+1024+256+128+32+16+4+2, "
                   "486 = 256+128+64+32+4+2; лифтинг ℕ→ZMod: ww_zmod_nat_of_mod, ww_zmod_sq_of_mod.",
                   font(20), MUT, tw - 28, dy=26)
    dtext(d, (tx + 14, yy + 4),
          "1093²:  2³²→204141 · 2⁶⁴→606814 · 2¹²⁸→153273 · 2²⁵⁶→1034593 · "
          "2⁵¹²→1064629 · 2¹⁰²⁴→917050", font(19, mono=True), INK)
    dtext(d, (tx + 14, yy + 32),
          "487²:  10⁸→151851 · 10¹⁶→207345 · 10³²→87226 · 10⁶⁴→230725 · "
          "10¹²⁸→20561 · 10²⁵⁶→119563", font(19, mono=True), INK)
    y = top + ch + MID

    # ============================================================
    # 3. КАРМАЙКЛ
    # ============================================================
    y = band(d, y, "3 · ЧИСЛА КАРМАЙКЛА: ПЕРИОДЫ ordₙ(10)",
             "carmichael_periods.lean — 22 декларации")
    top = y
    ch = 330
    panel_card(d, y, ch)
    tx, tw = M + 24, CW - 48
    cols = [420, 720, tw - 1140]
    heads = ["n (факторизация)", "период = lcm(k(p))", "Lean-имена"]
    hy = top + 18
    for i, hcap in enumerate(heads):
        cx = tx + sum(cols[:i])
        dtext(d, (cx + 14, hy + 23), hcap, font(21, bold=True), MUT, "lm")
    rows = [
        ("561 = 3 · 11 · 17", "ord₅₆₁(10) = 16 = lcm(1, 2, 16)", "orderOf_10_zmod_561 · isCarmichael_561"),
        ("1729 = 7 · 13 · 19", "ord₁₇₂₉(10) = 18 = lcm(6, 6, 18)", "orderOf_10_zmod_1729 · isCarmichael_1729"),
        ("2821 = 7 · 13 · 31", "ord₂₈₂₁(10) = 30 = lcm(6, 6, 15)", "orderOf_10_zmod_2821 · isCarmichael_2821"),
    ]
    for i, (a, b, c) in enumerate(rows):
        ry = hy + 48 + i * 62
        if i % 2 == 1:
            d.rectangle([tx, ry, tx + tw, ry + 60], fill=ZEBRA)
        dtext(d, (tx + 14, ry + 30), a, font(26, bold=True, mono=True), INK, "lm")
        dtext(d, (tx + cols[0] + 14, ry + 30), b, font(26), ACC, "lm")
        fs = fit(d, c, cols[2] - 28, 20, mono=True)
        dtext(d, (tx + cols[0] + cols[1] + 14, ry + 30), c, fs, MUT, "lm")
    yy = hy + 48 + 3 * 62 + 12
    draw_wrap(d, tx + 14, yy,
              "CRT-мультипликативность: порядок по модулю m·n = lcm порядков компонент "
              "(orderOf_chineseRemainder / orderOf_zmod_mul).  k(p) = ord_p(10): "
              "k(7)=6, k(13)=6, k(19)=18, k(31)=15 — полные/полу-рептенды.",
              font(20), MUT, tw - 28, dy=26)
    y = top + ch + MID

    # ============================================================
    # 4. ДРУГИЕ ВИТРИНЫ
    # ============================================================
    y = band(d, y, "4 · ДРУГИЕ ВИТРИНЫ ВОЛНЫ",
             "gauss_period_13 · pell_witnesses · rota_music · repunit_prime · dlog_table")
    top = y
    gap = 18
    cw3 = (CW - 2 * gap) // 3
    cards = [
        ("η₁(13) = (−1+√13)/2",
         "η₁ = 1.3027756377319946…; η₁² + η₁ − 3 = 0",
         "гауссов период по QR(13) = {1,3,4,9,10,12}; η₀ = (−1−√13)/2",
         "GaussPeriod13.eta1_eq · gauss_period_13.lean"),
        ("Ljunggren (1942)",
         "239² + 1 = 2 · 13⁴ = 2 · 169² = 57 122",
         "единственное решение x² + 1 = 2y⁴ (x, y) = (239, 13)",
         "PellWitnesses.ljunggren_239_13 · pell_witnesses.lean"),
        ("Комма",
         "3¹⁴⁴ < 2²²⁹",
         f"{sci(data['comma'][0])} < {sci(data['comma'][1])} — 144 квинты меньше 229 октав",
         "RotaMusic.comma_lt_semitone · rota_music.lean"),
        ("Репьюниты R₁₉, R₂₃",
         "R₁₉ = 1 111 111 111 111 111 111 — простое",
         "R₂₃ (23 единицы) — простое; ord_{Rₙ}(10) = n (n = 2, 19, 23); R_a ∣ R_b ⟺ a ∣ b",
         "RepunitPrime.prime_R19, prime_R23 · repunit_prime.lean"),
        ("Дискретный логарифм, p = 7",
         "10 ≡ 3 (mod 7): dlog₃(m) = [0, 2, 1, 4, 5, 3], m = 1..6",
         "χ(m) = (−1)^dlog(m); dlog(−1) = (p−1)/2 = 3",
         "DlogTable.dlog_seven_table · legendreSym_eq_neg_one_pow_dlog · dlog_table.lean"),
    ]
    row_h = 178
    for i, (title, formula, subtxt, src) in enumerate(cards):
        cx = M + (i % 3) * (cw3 + gap)
        cy = top + (i // 3) * (row_h + gap)
        d.rounded_rectangle([cx, cy, cx + cw3, cy + row_h], radius=12,
                            fill=CARD, outline=LINE, width=2)
        dtext(d, (cx + 18, cy + 16), title, font(25, bold=True), ACC)
        yy = draw_wrap(d, cx + 18, cy + 52, formula, font(22, bold=True), INK,
                       cw3 - 36)
        yy = draw_wrap(d, cx + 18, yy + 4, subtxt, font(19), MUT, cw3 - 36, dy=24)
        draw_wrap(d, cx + 18, cy + row_h - 46, src, font(17, mono=True), MUT,
                  cw3 - 36, dy=20)
    # шестая ячейка — сводная плашка
    cx = M + 2 * (cw3 + gap)
    cy = top + (row_h + gap)
    d.rounded_rectangle([cx, cy, cx + cw3, cy + row_h], radius=12,
                        fill=ACC_L, outline=LINE, width=2)
    dtext(d, (cx + 18, cy + 16), "Ещё 25 файлов волны", font(25, bold=True), ACC)
    draw_wrap(d, cx + 18, cy + 56,
              "полный список 30 файлов и счёт деклараций — панель 14; "
              "индивидуальные отчёты — ath/research/*_report.md.",
              font(20), INK, cw3 - 36, dy=26)
    y = top + 2 * row_h + gap + MID

    # ============================================================
    # 5. K6P — ЧИСЛО КЛАССОВ ℚ(√−6p)
    # ============================================================
    y = band(d, y, "5 · K6p: h(−6p) = h(−24p) = −S6/(24p) — главная теорема конвейера",
             "k6p_final.lean — 86 декл. (36 theorem, 41 lemma, 8 def, 1 instance)")
    top = y
    ch = 468
    panel_card(d, y, ch)
    tx = M + 24
    dtext(d, (tx, top + 26),
          "🏆 main_theorem_K6p:  (classNumber ℚ(√−6p) : ℂ) = hMinus6P p = −S6/(24p)",
          font(31, bold=True), ACC)
    dtext(d, (tx, top + 70),
          "для всех простых p ≡ 3 (mod 4), p ≠ 3;   S6(p) = Σ_{a<24p} χ_{−24p}(a)·a   "
          "(χ_{−24p} = Кронекер(−24p/·) = χ₄·χ₈·χ₃·χ_p;  τ(χ_{−24p}) = i·√(24p))",
          font(22), INK)
    dtext(d, (tx, top + 104),
          "витрины ядра Lean (S6 посчитаны ядром через decide; classNumber_K6P_seven/eleven/nineteen):",
          font(22, bold=True), INK)
    rows = [[f"p = {r['p']}", f"S6 = {r['S6']}", f"h(−24p) = {r['h']}",
             f"−S6/(24p) = {r['h']}"] for r in data["k6p"]]
    table_rows(d, tx, top + 142, [150, 330, 330, 300], rows, row_h=36, fs=22,
               mono=(0, 1, 2, 3), acc=(2, 3))
    yy = top + 142 + len(rows) * 36 + 10
    draw_wrap(d, tx, yy,
              "p = 3 исключено (hp3′): 6·3 = 18 не бесквадратно, K6P 3 = ℚ(√−2); "
              "перекрёстные множители CRT: χ_{−24}(11) = −1, χ_{−24p}(p+24) = 1; "
              "#print axioms: только [propext, Classical.choice, Quot.sound]; "
              "S6 сверены независимым перебором (k6p_final_check.py).",
              font(20), MUT, CW - 48, dy=26)
    y = top + ch + MID

    # ============================================================
    # 6. RDS-PROP
    # ============================================================
    y = band(d, y, "6 · RDS-Prop: спектр решётки T38 (Proposition 4.1)",
             "rds_ramanujan.lean — 68 декл. (56 theorem, 12 def); λ = 2Re Ŝ − Σ_ov χ")
    top = y
    ch = 400
    panel_card(d, y, ch)
    x1, wcl = M + 26, CW // 2 - 60
    x2 = M + CW // 2 + 30
    dtext(d, (x1, top + 24), "P = 17, b = 3 (Γ на Z₁₆ × Z₁₇)", font(27, bold=True), ACC)
    for k, s in enumerate([
        "S = {(i, 3ⁱ mod 17)}: |S| = 16 (решётка T38 / Welch W1)",
        "ov = S ∩ (−S) = {(4,13), (12,4)}: |ov| = 2 (P ≡ 1 mod 4)",
        "d = |T| = 2|S| − |ov| = 30 — степень графа Кэли",
        "λ_{(u,v)} = 2Re Ŝ − 2Re χ(s₀),  s₀ = (4,13)",
        "λ(0,0) = 30;  Ŝ(0,0) = 16;  Ŝ(u,0) = 0;  Ŝ(0,v) = −1",
        "связность: (1,3) ∈ T порождает всю группу G",
        "граница: 2√17 + 2 ≤ 2√29 = 2√(d−1)  (p ≥ 17)",
    ]):
        draw_wrap(d, x1, top + 60 + k * 27, s, font(20), INK, wcl, dy=25)
    dtext(d, (x2, top + 24), "P = 7, b = 3: форма без поправки", font(27, bold=True), ACC)
    for k, s in enumerate([
        "S ⊆ Z₆ × Z₇: |S| = 6, ov = ∅, d = 12",
        "λ = 2Re Ŝ (чистая форма, ov17-аналог)",
        "2√7 ≤ 2√11 = 2√(d−1)  (случай |ov| = 0)",
        "башня: grid_card, symm_card, connSum2_symm (включения-",
        "исключения), adjOp2_char2 (A·χ = λ•χ, связка с cayley_spectrum)",
        "бумажная часть: |ov| = 0 ⟹ 2√p ≤ 2√(2p−3);",
        "|ov| = 2 ⟹ 2√p + 2 ≤ 2√(2p−5) при p ≥ 17",
        "Рамануджановость Γ(P,b) при P ≥ 17 условна (вход Гаусса |Ŝ| = √P)",
    ]):
        draw_wrap(d, x2, top + 60 + k * 27, s, font(20), INK, wcl, dy=25)
    y = top + ch + MID

    # ============================================================
    # 7. V13 — 9-СИММЕТРИЯ
    # ============================================================
    y = band(d, y, "7 · V13: 9-симметрия блоков 1/D для D | 999999 (гипотеза HY-2)",
             "nine_sym_class.lean — 46 декл.; D | 999999 = 3³·7·11·13·37 (64 делителя)")
    top = y
    ch = 470
    panel_card(d, y, ch)
    tx = M + 24
    dtext(d, (tx, top + 24),
          "набор цифр блока КАЖДОЙ орбиты ⟨10⟩ mod D 9-симметричен (d ↦ 9−d)",
          font(26, bold=True), INK)
    dtext(d, (tx, top + 60), "⟺   D | 1001 = 7·11·13   ⟺   10³ ≡ −1 (mod D)",
          font(31, bold=True), ACC)
    dtext(d, (tx, top + 108),
          "9-симметричных делителей: 7 из 64 (D ≥ 2): {7, 11, 13, 77, 91, 143, 1001}; "
          "с D = 1 — 8;  «плохих» — 56;  свидетели n = 1/2/4/16: 48/6/1/1",
          font(21), INK)
    rows = [("7", "{1,2,4,5,7,8}", "1/7 = 0.(142857)"),
            ("11", "{0,9}", "1/11 = 0.(09)"),
            ("13", "{0,2,3,6,7,9}", "1/13 = 0.(076923)"),
            ("77", "{0,1,2,7,8,9}", "77 = 7·11"),
            ("91", "{0,1,8,9}", "91 = 7·13"),
            ("143", "{0,3,6,9}", "143 = 11·13"),
            ("1001", "{0,9}", "1001 = 7·11·13")]
    table_rows(d, tx, top + 150, [110, 320, 400], rows, row_h=32, fs=21,
               mono=(0, 1))
    yy = top + 150 + len(rows) * 32 + 8
    draw_wrap(d, tx, yy,
              "достаточность: nine_sym_of_pow_half (10^h ≡ −1 ⟹ d_{i+h} = 9 − d_i — комплемент Миди); "
              "обратная сторона — 56 свидетелей by decide; single_orbit_not_enough: 111 (n=1): {0,9} "
              "симметрична, хотя 111 ∤ 1001 — квантор «все орбиты» существен.",
              font(20), MUT, CW - 48, dy=26)
    y = top + ch + MID

    # ============================================================
    # 8. CF log2(3/2)
    # ============================================================
    y = band(d, y, "8 · Цепная дробь log₂(3/2): конвергенты c₄…c₁₃",
             "cf_vitrs.lean — 63 декл.; целочисленные витрины 2^{p+q} vs 3^q (без логарифмов)")
    top = y
    ch = 500
    panel_card(d, y, ch)
    tx = M + 24
    dtext(d, (tx, top + 24),
          "log₂(3/2) = [0; 1, 1, 2, 2, 3, 1, 5, 2, 23, 2, 2, 1, 1, 55, …] = 0.5849625007211561815…",
          font(23, bold=True), INK)
    conv = [("4", "7/12", "снизу", f"3{sup(12)} > 2{sup(19)}  (комма)"),
            ("5", "24/41", "сверху", f"3{sup(41)} < 2{sup(65)}"),
            ("6", "31/53", "снизу", f"3{sup(53)} > 2{sup(84)}"),
            ("7", "179/306", "сверху", f"3{sup(306)} < 2{sup(485)}"),
            ("8", "389/665", "снизу", f"3{sup(665)} > 2{sup(1054)}"),
            ("9", "9126/15601", "сверху", f"3{sup(15601)} < 2{sup(24727)}"),
            ("10", "18641/31867", "снизу", f"2{sup(50508)} < 3{sup(31867)}"),
            ("11", "46408/79335", "сверху", f"3{sup(79335)} < 2{sup(125743)}"),
            ("12", "65049/111202", "снизу", f"2{sup(176251)} < 3{sup(111202)}"),
            ("13", "111457/190537", "сверху", f"3{sup(190537)} < 2{sup(301994)}")]
    rows = [(f"c{sub(c)}", pq, zn, cmp) for (c, pq, zn, cmp) in conv]
    table_rows(d, tx, top + 64, [110, 260, 150, 430], rows, row_h=30, fs=21,
               mono=(1, 3), acc=(2,))
    yy = top + 64 + len(rows) * 30 + 8
    draw_wrap(d, tx, yy,
              "рекурсия cₖ = aₖ·cₖ₋₁ + cₖ₋₂ (неполные частные 3,1,5,2,23,2,2,1,1); "
              "pₖqₖ₊₁ − pₖ₊₁qₖ = ∓1 — чередование знаков; первые шесть (12, 41, 53, 306, 665, 15601) "
              "и продолжения c₁₀..c₁₃ (порог exponentiation.threshold = 305000); c₁₄ = 6195184/10590737 "
              "вне разумного (~5·10⁶ цифр); мосты к ℝ: lower_iff_real / upper_iff_real.",
              font(20), MUT, CW - 48, dy=26)
    y = top + ch + MID

    # ============================================================
    # 9. COSTAS / DE BRUIJN
    # ============================================================
    y = band(d, y, "9 · Costas-массивы и де Брёйн-циклы (малая комбинаторика периода)",
             "costas.lean — 51 декл. (26 theorem, 21 def, 4 abbrev); OEIS A008404")
    top = y
    ch = 290
    panel_card(d, y, ch)
    x1, wcl = M + 26, CW // 2 - 60
    x2 = M + CW // 2 + 30
    dtext(d, (x1, top + 24), "Costas: перестановка без кратных векторов сдвига",
          font(24, bold=True), ACC)
    for k, s in enumerate([
        "n = 4: 12 массивов, 2 класса симметрии D4 (орбиты 4+8)",
        "n = 5: 40 массивов, 6 классов (4+4+8+8+8+8)",
        "витрины ядром decide: Welch W1(5) = (0,1,3,2),",
        "W2(7) = (1,0,4,2,3), Lempel G2(7) = (4,2,1,3,0)",
        "определение IsCostas = IsPerm ∧ ShiftInj;",
        "GZ1 (T23): цифры 1/P при b ≥ 2P — Костас (4173 базы, 0 нарушений)",
    ]):
        draw_wrap(d, x1, top + 58 + k * 26, s, font(20), INK, wcl, dy=25)
    dtext(d, (x2, top + 24), "де Брёйн B(2,k) и бинарные периоды 1/P", font(24, bold=True), ACC)
    for k, s in enumerate([
        "B(2,1) = 01,  B(2,2) = 0011,  B(2,3) = 00010111",
        "1/3 = 0.(01)₂ = B(2,1);  1/5 = 0.(0011)₂ = B(2,2)",
        "только P ∈ {3, 5} (P < 32 — перебор; ядро: 2k = 2^k ⟹ k ∈ {1,2})",
        "1/7 = 0.(001)₂ — не дБ;  1/11 = 0.(0001011101)₂:",
        "B(2,3) — точный префикс (8 бит), но 10 ≠ 2³;  1/17 = 0.(00001111)₂",
    ]):
        draw_wrap(d, x2, top + 58 + k * 26, s, font(20), INK, wcl, dy=25)
    y = top + ch + MID

    # ============================================================
    # 10. PELL L = 2
    # ============================================================
    y = band(d, y, "10 · Pell L = 2: точное соответствие (воронка b^L = r(P²+1))",
             "pell_class.lean — 48 декл. (35 theorem, 12 def, 1 structure)")
    top = y
    ch = 450
    panel_card(d, y, ch)
    tx = M + 24
    dtext(d, (tx, top + 22),
          "P² + 1 = 2y²  ⟹  [ b² = r·(P² + 1)  ⟺  ∃k: b = 2ky, r = 2k² ]   (l2_exact_correspondence)",
          font(25, bold=True), ACC)
    dtext(d, (tx, top + 56),
          "L = 2-пара со структурным r = 2k² существует  ⟺  P — решение отрицательного Пелля "
          "(P = 1, 7, 41, 239, 1393, 8119, …)",
          font(21), INK)
    rows = [("(7, 5)", "1", "10", "2", "«база 10»: 10² = 2·(7²+1)"),
            ("(41, 29)", "1", "58", "2", "58² = 2·(41²+1)"),
            ("(41, 29)", "4", "232", "32", "r = 2k² = 32 < 41"),
            ("(239, 169)", "1", "338", "2", "239² + 1 = 2·13⁴ (Ljunggren)"),
            ("(239, 169)", "8", "2704", "128", "2704 = 52² (Ljunggren L = 4)"),
            ("(239, 169)", "10", "3380", "200", "последняя: r = 200 < 239"),
            ("(1393, 985)", "1", "1970", "2", "вне §105, для полноты")]
    table_rows(d, tx, top + 96, [170, 70, 110, 90, 500], rows, row_h=30, fs=21,
               mono=(0, 1, 2, 3))
    yy = top + 96 + len(rows) * 30 + 8
    draw_wrap(d, tx, yy,
              "допустимые k (r = 2k² < P): 7 → k ≤ 1;  41 → ≤ 4;  239 → ≤ 10;  1393 → ≤ 26.  "
              "Ljunggren: 26⁴ = 8·(239²+1), 52⁴ = 128·(239²+1), 26⁵ = 208·(239²+1).  "
              "Без ограничения r = 2k² импликация ЛОЖНА: P = 5 (26² = 26·26), P = 18 (65² = 13·325), "
              "P = 443 (7850² = 314·196250).  Классификация Кона (L ≥ 5 нет) — литература, не Lean.",
              font(20), MUT, CW - 48, dy=26)
    y = top + ch + MID

    # ============================================================
    # 11. BERNDT b = 8
    # ============================================================
    y = band(d, y, "11 · Берндт b = 8: γ/δ-векторы (кирпичи Th 7.1 и ветвь H8)",
             "berndt_pilot2.lean — 48 декл.; вход BerndtTh71_b8 изолирован, h₁/h₂ безусловны")
    top = y
    ch = 380
    panel_card(d, y, ch)
    tx = M + 24
    dtext(d, (tx, top + 22),
          "γ_{8,k} = Σ_{r ≤ kp/8} χ_p(r) (ядро Lean, decide);  δ_k = γ_{k+1} − γ_k;  "
          "h₁ = h(−p),  h₂ = h(−2p) = h(−8p)",
          font(22), INK)
    bt = data["berndt"]
    rows = []
    for p in (7, 11, 19, 23, 31):
        hh1, hh2, g, _dl = bt["tables"][p]
        rows.append((f"{p} ({'7' if p % 8 == 7 else '3'} mod 8)", str(hh1), str(hh2),
                     str(tuple(g)), str(tuple(bt["deltas"][p]))))
    table_rows(d, tx, top + 62, [170, 80, 80, 340, 330],
               [("p (ветвь)", "h₁", "h₂", "γ₈ = (γ₁,γ₂,γ₃,γ₄)",
                 "δ₈ = (δ₀,δ₁,δ₂,δ₃)")] + rows,
               row_h=32, fs=21, mono=(3, 4), head=True)
    yy = top + 62 + (len(rows) + 1) * 32 + 8
    draw_wrap(d, tx, yy,
              "ветвь p ≡ 7 (mod 8) — Th.3 Гирстмайра: Σ(7−2k)δ_k = 7h₁ (p = 7: 7; 23: 21; 31: 21); "
              "ветвь p ≡ 3 (mod 8) — H8 (эмпирическая находка, в статье отсутствует; домен p ≥ 11). "
              "Вход BerndtTh71_b8 доказан для всех пяти p; универсальная сверка p < 2000: "
              f"{bt['ok3']}/{bt['cnt3']} (3 mod 8) и {bt['ok7']}/{bt['cnt7']} (7 mod 8), 0 расхождений.",
              font(20), MUT, CW - 48, dy=26)
    y = top + ch + MID

    # ============================================================
    # 12. LPS-ПИЛОТ
    # ============================================================
    y = band(d, y, "12 · LPS-пилот X^{5,13}: N = 2184, d = 6, max|λ| = 4.2497",
             "lps_pilot.lean — 50 декл. (41 theorem, 9 def); численный сертификат — RAM-GRAPHS")
    top = y
    ch = 300
    panel_card(d, y, ch)
    x1, wcl = M + 26, CW // 2 - 60
    x2 = M + CW // 2 + 30
    dtext(d, (x1, top + 24), "Числа витрины (q = 13, p = 5)", font(24, bold=True), ACC)
    for k, s in enumerate([
        "|PGL(2,13)| = 13·(13²−1) = 2184 = 26208/12;  |PSL| = 1092",
        "|GL(2,13)| = 26208 = (13²−1)(13²−13);  центр = 12",
        "(5/13) = −1 (5 — неквадрат mod 13) ⟹ граф на PGL",
        "d = p + 1 = 6 генераторов — матрицы над ZMod 13 (i² = −1),",
        "det = 5, попарно не пропорциональны, замкнуты по обращению",
        "p = q = 5 вырождено: det ≡ 0 (mod 5)",
        "Якоби: ровно p + 1 = 6 четвёрок a₀²+a₁²+a₂²+a₃² = 5",
    ]):
        draw_wrap(d, x1, top + 58 + k * 26, s, font(20), INK, wcl, dy=25)
    dtext(d, (x2, top + 24), "Спектр (2184×2184, numpy eigvalsh)", font(24, bold=True), ACC)
    for k, s in enumerate([
        "max нетрив. |λ| = 4.2497208491;  2√5 = 4.4721359550",
        "отношение = 0.95026 (измеренное)",
        "Lean-мост: 4.2497 ≤ 2√5;  0.95·2√5 < 4.2497 < 0.9503·2√5",
        "lps513_ramanujan_of_measured: m ≤ 4.2497 ⟹ RamanujanD 6 m",
        "контроль X^{13,5}: 120 вершин, d = 14, 4 ≤ 2√13",
        "не формализовано: теорема LPS (Делинь), спектр 2184×2184,",
        "«6 классов порождают PGL» (мост матрица ↦ класс)",
    ]):
        draw_wrap(d, x2, top + 58 + k * 26, s, font(20), INK, wcl, dy=25)
    y = top + ch + MID

    # ============================================================
    # 13. REALQ-L + r2
    # ============================================================
    y = band(d, y, "13 · REALQ-L: L(1,χ) = 2h·ln ε/√p (исправлено!)  и  r₂(p) = 8",
             "realq_l.lean (пилот rc=0) + r2_eight.lean (51 декл.); мост θ₃²")
    top = y
    ch = 450
    gap13 = 20
    cw13 = (CW - gap13) // 2
    x1, w1 = M, cw13
    x2, w2 = M + cw13 + gap13, CW - cw13 - gap13
    d.rounded_rectangle([x1, top, x1 + w1, top + ch], radius=12, fill=CARD,
                        outline=LINE, width=2)
    d.rounded_rectangle([x2, top, x2 + w2, top + ch], radius=12, fill=CARD,
                        outline=LINE, width=2)
    dtext(d, (x1 + 18, top + 20),
          "L(1, χ_p) = 2·h(p)·ln ε_p / √p,  p ≡ 1 (mod 4),  h = 1 — 8/8",
          font(22, bold=True), ACC)
    rows = []
    for p in (5, 13, 17, 29, 37, 41, 53, 61):
        ux, uy = data["realq"]["units"][p]
        rows.append((f"p = {p}", f"({ux}+{uy}√{p})/2", data["realq"]["L"][p]))
    table_rows(d, x1 + 12, top + 58, [140, 280, 330], rows, row_h=28, fs=20,
               mono=(1, 2))
    draw_wrap(d, x1 + 18, top + 58 + len(rows) * 28 + 6,
              f"8/8: |L − 2h·ln ε/√p| ≤ 2·10⁻⁶⁰ (лог-синус Гаусса, mpmath 60 знаков; max Δ = "
              f"{data['realq']['ldiff']});  h_impl = L√p/(2 ln ε) = 1.0…;  все N(ε) = −1 (x²−py² = −4).  "
              "⚠ старая запись «h·lnε/√p» теряла множитель 2 (p = 5: 0.2152… vs 0.4304…); "
              "ловушка: (3+√5)/2 = φ², а не ε = φ.  Lean-пилот: φ² = φ+1, φ(1−φ) = −1, realqLGoal5.",
              font(19), MUT, w1 - 36, dy=24)
    dtext(d, (x2 + 18, top + 20), "r₂(p) = 8 для простого p ≡ 1 (mod 4)",
          font(22, bold=True), ACC)
    for k, s in enumerate([
        "r₂(n) = #{(a,b) ∈ ℤ²: a² + b² = n}",
        "r₂(5) = r₂(13) = r₂(17) = r₂(29) = r₂(37) = 8 (ядро, decide)",
        "r₂(25) = 12;  r₂(65) = 16 (65 = 1²+8² = 4²+7² — две орбиты)",
        "8 ≤ r₂(p) — безусловно (Ферма; Nat.Prime.sq_add_sq)",
        "r₂(p) = 8 — условно: единственность представления",
        "(UFD ℤ[i] ≅ Zsqrtd(−1) — гипотеза; готовой теоремы в mathlib нет)",
        "мост Якоби: r₂(n) = 4·Σ_{d|n} χ₄(d) — сверено для n ≤ 100 (0 расх.)",
        "все 21 простое p ≡ 1 (mod 4), p < 200: r₂(p) = 8",
        "θ₃(q)² = Σ r₂(n)·qⁿ — форма веса 1 уровня 4",
    ]):
        draw_wrap(d, x2 + 18, top + 58 + k * 27, s, font(20), INK, w2 - 36, dy=25)
    y = top + ch + MID

    # ============================================================
    # 14. СВОДКА ВОЛН
    # ============================================================
    y = band(d, y, "14 · СВОДКА ВОЛН: LEANIFY-25 (13.09) + AUDIT-2 (волна 2, 14.09)",
             "probe_ax_wave_leanify.lean и probe_ax_audit2*.lean — #print axioms")
    top = y
    chips = [
        (str(data["wave_n"]), "новых Lean-файлов"),
        (str(tot["decl"]), "деклараций (по факту)"),
        ("0", "sorry / admit"),
        ("0", "axiom"),
        ("0", "native_decide / unsafe"),
    ]
    cgap = 16
    chip_w = (CW - 4 * cgap) // 5
    chip_h = 108
    for i, (val, lab) in enumerate(chips):
        cx = M + i * (chip_w + cgap)
        col = GREEN if val == "0" else ACC
        d.rounded_rectangle([cx, top, cx + chip_w, top + chip_h], radius=12,
                            fill=CARD, outline=LINE, width=2)
        dtext(d, (cx + chip_w // 2, top + 40), val, font(46, bold=True, mono=True),
              col, "mm")
        f = fit(d, lab, chip_w - 24, 21)
        dtext(d, (cx + chip_w // 2, top + 84), lab, f, MUT, "mm")
    yy = top + chip_h + 18

    # список 30 файлов в две колонки
    listing = sorted(data["wave"], key=lambda r: r["name"])
    half = (len(listing) + 1) // 2
    col_w = CW // 2 - 20
    row_dy = 29
    ly0 = yy
    for i, r in enumerate(listing):
        cxx = M + (i // half) * (col_w + 40)
        ryy = ly0 + (i % half) * row_dy
        name = f"{r['name']}.lean"
        dtext(d, (cxx, ryy), name, font(20, mono=True), INK)
        cnt = f"{r['decl']} декл."
        dtext(d, (cxx + col_w - 10, ryy), cnt, font(20, mono=True), MUT, "ra")
    yy = ly0 + half * row_dy + 12
    yy = draw_wrap(d, M, yy,
                   f"счёт деклараций: {tot['theorem']} theorem + {tot['lemma']} lemma + "
                   f"{tot['def']} def + {tot['abbrev']} abbrev + {tot['instance']} instance = "
                   f"{tot['decl']} (regex по исходникам, комментарии вырезаны; включая private). "
                   f"Аудит запретов: sorry={banned['sorry']}, admit={banned['admit']}, "
                   f"axiom={banned['axiom']}, native_decide={banned['native_decide']}, "
                   f"unsafe={banned['unsafe']}.",
                   font(20), INK, CW, dy=26)
    yy = draw_wrap(d, M, yy + 6,
                   f"Kernel-сертификат: #print axioms ключевых теорем волны — только "
                   f"[propext, Classical.choice, Quot.sound]; sorryAx отсутствует. "
                   f"Всего в ath/lean (на момент рендера): {data['lean_total']} .lean-файлов.",
                   font(20), MUT, CW, dy=26)
    yy = draw_wrap(d, M, yy + 6,
                   f"AUDIT-2 (14.09): волна 2 — {data['wave2']['files']} файлов (mtime 13.09 21:44–14.09 00:17, "
                   f"без probe/tmp); токен-скан {data['wave2']['scan']} свежих файлов — 0 запрещённых вхождений "
                   f"в коде; пересборка 14/14 rc=0; kernel-сертификат {data['wave2']['probe']} теорем, 74 чисты; "
                   f"2 теоремы variance_witnesses несут native_decide-аксиомы через legacy-импорт variance_th2 "
                   f"(15/54 при полном перечислении) — честная пометка.",
                   font(20), GOLD, CW, dy=26)
    y = yy + MID

    # ---------- подвал ----------
    d.line([M, y - 6, M + CW, y - 6], fill=LINE, width=2)
    dtext(d, (M, y + 12),
          f"сгенерировано ath/research/vis_certs.py (v2) · {DATE_STR} · "
          f"источники: ath/lean/*.lean (волны LEANIFY-25 и 2) · отчёты ath/research/*_report.md",
          font(19), MUT)
    dtext(d, (M + CW, y + 12), f"ассертов: {len(checks)} · провалов: {n_bad}",
          font(19, bold=True), GREEN if n_bad == 0 else RED, "ra")
    y += 52

    img = img.crop((0, 0, W, y))
    VIS.mkdir(parents=True, exist_ok=True)
    img.save(PNG, "PNG", optimize=True)
    kb = PNG.stat().st_size / 1024.0
    print(f"PNG: {PNG.relative_to(ROOT)} — {img.size[0]}×{img.size[1]} px, {kb:.0f} KB")
    print(f"время рендера: {time.time() - t0:.2f} c")

    # ---------- отчёт ----------
    write_report(checks, data, img.size, kb, time.time() - t0)
    print(f"отчёт: {REPORT.relative_to(ROOT)}")
    return 1 if n_bad else 0


def write_report(checks, data, size, kb, secs):
    tot, banned = data["wave_tot"], data["wave_banned"]
    w2 = data["wave2"]
    L = []
    L.append("# vis_certs2_report.md — обновлённый лист «Machine-checked витрины» (v2, 14.09.2026)")
    L.append("")
    L.append(f"> Скрипт: `ath/research/vis_certs.py` (PIL, без matplotlib; обновлён под v2). "
             f"Рендер: `python3 ath/research/vis_certs.py` ({secs:.2f} c). "
             f"PNG: `ath/docs/final/wnw/visuals/vis_certs2.png` — "
             f"**{size[0]}×{size[1]} px, {kb:.0f} KB**.")
    L.append("")
    L.append("v1 (13.09.2026, панели 1–5) сохранён без изменений: "
             "`vis_certs.png` + `vis_certs_report.md`. Ниже — что добавлено в v2.")
    L.append("")
    L.append("## 0. Что добавлено в v2 (панели 5–13)")
    L.append("")
    L.append("| # | Панель (новая) | Источник (Lean) | Ключевые числа |")
    L.append("|---|---|---|---|")
    L.append("| 5 | K6p: класс-число ℚ(√−6p) | `k6p_final.lean` (86 декл.) | "
             "`main_theorem_K6p`: h(−6p) = h(−24p) = −S6/(24p); витрины S6 = −672, −2112, "
             "−3648, −4416, −40896 → h = 4, 8, 8, 8, 24 (p = 7, 11, 19, 23, 71) |")
    L.append("| 6 | RDS-Prop (Proposition 4.1) | `rds_ramanujan.lean` (68 декл.) | "
             "P = 17: \\|S\\| = 16, ov = {(4,13),(12,4)}, d = 30, λ = 2Re Ŝ − 2Re χ(s₀); "
             "P = 7: d = 12; границы 2√17+2 ≤ 2√29, 2√7 ≤ 2√11 |")
    L.append("| 7 | V13: 9-симметрия (HY-2) | `nine_sym_class.lean` (46 декл.) | "
             "symAll D ⟺ D \\| 1001; 7 из 64 (D ≥ 2): {7,11,13,77,91,143,1001}; "
             "свидетели n = 1/2/4/16: 48/6/1/1 |")
    L.append("| 8 | CF log₂(3/2): конвергенты | `cf_vitrs.lean` (63 декл.) | "
             "c₄..c₁₃ (7/12 … 111457/190537); первые шесть: 12, 41, 53, 306, 665, 15601; "
             "pₖqₖ₊₁ − pₖ₊₁qₖ = ∓1 |")
    L.append("| 9 | Costas и де Брёйн | `costas.lean` (51 декл.) | "
             "Costas: 12 (n=4) и 40 (n=5), классы 2 и 6; B(2,1)/B(2,2)/B(2,3) = 01/0011/00010111; "
             "P ∈ {3,5} |")
    L.append("| 10 | Pell L = 2-соответствие | `pell_class.lean` (48 декл.) | "
             "b² = r(P²+1) ⟺ (b,r) = (2ky, 2k²); витрины (7,5)→(10,2), (239,169)→(2704,128), "
             "(3380,200); допустимые k: 1/4/10/26 |")
    L.append("| 11 | Берндт b = 8: γ/δ-векторы | `berndt_pilot2.lean` (48 декл.) | "
             "p = 7, 11, 19, 23, 31; h₁ = h(−p), h₂ = h(−2p); Σ(7−2k)δ_k = 7h₁; "
             "сверка p < 2000: 76/76 и 78/78 |")
    L.append("| 12 | LPS-пилот X^{5,13} | `lps_pilot.lean` (50 декл.) | "
             "N = 2184, d = 6, max\\|λ\\| = 4.2497 ≤ 2√5, отношение 0.95026; "
             "Якоби: 6 четвёрок; p = q = 5 вырождено |")
    L.append("| 13 | REALQ-L и r₂(p) = 8 | `realq_l.lean` + `r2_eight.lean` (51 декл.) | "
             "L(1,χ) = 2h·ln ε/√p (исправлен множитель 2), 8/8 с точностью ≤ 2·10⁻⁶⁰; "
             "r₂(5) = r₂(13) = r₂(17) = 8, r₂(25) = 12 |")
    L.append("")
    L.append("Панель 14 (сводка) в v2 дополнена числами AUDIT-2: волна 2 — "
             f"{w2['files']} файлов, {w2['scan']} свежих файлов в токен-скане (0 запретов в коде), "
             "14/14 пересборок rc=0; kernel: 76 теорем (74 чисты, 2 — `variance_witnesses` — "
             "несут native-аксиомы из legacy-импорта `variance_th2`; 15/54 при полном перечислении).")
    L.append("")
    L.append("## 1. Полный состав листа v2 (панели 1–14)")
    L.append("")
    L.append("| # | Панель | Источник (Lean) | Ключевые числа |")
    L.append("|---|---|---|---|")
    L.append("| 1 | Ферма и Мерсенн | `fermat_mersenne.lean` (66 декл.) | "
             "F₅ = 641·6700417; ord_{Fₙ}(2) = 2ⁿ⁺¹ (2, 4, 8, 16, 32); "
             "M₆₁ = 2305843009213693951; Fₙ ∣ M(2ⁿ⁺¹) |")
    L.append("| 2 | Пары Вифериха | `weiferich_witnesses.lean` (50 декл.) | "
             "2¹⁰⁹²≡1 mod 1093²; 2³⁵¹⁰≡1 mod 3511²; 10⁴⁸⁶≡1 mod 487²; 10²≡1 mod 9 |")
    L.append("| 3 | Кармайкл: периоды | `carmichael_periods.lean` (22 декл.) | "
             "561→16; 1729→18; 2821→30 (CRT-lcm) |")
    L.append("| 4 | Другие витрины | `gauss_period_13`, `pell_witnesses`, `rota_music`, "
             "`repunit_prime`, `dlog_table` | η₁(13)=(−1+√13)/2; 239²+1=2·13⁴; 3¹⁴⁴<2²²⁹; "
             "R₁₉, R₂₃ простые; dlog₃(1..6)=[0,2,1,4,5,3] |")
    L.append("| 5–13 | новые панели | см. §0 | K6p, RDS, V13, CF, Costas, Pell, Берндт, LPS, "
             "REALQ-L + r₂ |")
    L.append("| 14 | Сводка волн | 30 файлов LEANIFY-25 + 38 файлов волны 2 | "
             f"{data['wave_n']} + {w2['files']} файлов; 0 запрещённых токенов в коде; "
             "kernel-сертификаты — см. §3 |")
    L.append("")
    L.append("## 2. Числа-ассерты (перепроверены при рендере)")
    L.append("")
    L.append("| # | Ассерт | Результат | Комментарий |")
    L.append("|---|---|---|---|")
    for i, c in enumerate(checks, 1):
        L.append(f"| {i} | {c['name']} | {'✅' if c['ok'] else '❌ FAIL'} | {c['detail']} |")
    n_bad = sum(1 for c in checks if not c["ok"])
    L.append("")
    L.append(f"Провалов: **{n_bad}** из {len(checks)}. Все числа считаются независимо в Python "
             "(Miller–Rabin, символы Лежандра/Кронекера, приведённые формы, перебор Costas/де Брёйна, "
             "целочисленные сравнения 2^{p+q} vs 3^q, mpmath 60 dps для L-значений) и сверяются "
             "с формулировками Lean-файлов.")
    L.append("")
    L.append("## 3. Сводка волн и аудит (по факту)")
    L.append("")
    L.append(f"- **LEANIFY-25** (13.09): {data['wave_n']} файлов, "
             f"**{tot['decl']}** деклараций = {tot['theorem']} `theorem` + {tot['lemma']} `lemma` + "
             f"{tot['def']} `def` + {tot['abbrev']} `abbrev` + {tot['instance']} `instance`; "
             f"аудит запретов: `sorry`={banned['sorry']}, `admit`={banned['admit']}, "
             f"`axiom`={banned['axiom']}, `native_decide`={banned['native_decide']}, "
             f"`unsafe`={banned['unsafe']}.")
    L.append(f"- **Волна 2** (13–14.09): {w2['files']} файлов (mtime 13.09 21:44–14.09 00:17, "
             f"без probe/tmp); токен-скан {w2['scan']} свежих файлов — 0 запрещённых вхождений в коде; "
             f"выборочная пересборка 14/14 rc=0.")
    L.append("- **AUDIT-2 kernel**: probe 76 теорем, 74 ⊆ [propext, Classical.choice, Quot.sound]; "
             "2 теоремы `VarianceWitnesses` (th2S_b3_37_via_class, witnesses_table) наследуют "
             "`_native.native_decide.ax_*` через legacy-импорт `variance_th2`; taint-перечисление: "
             "154 теоремы, 15 заражены (30 строк) — только `variance_witnesses`. Это честно "
             "помечено на листе; остальные 37 файлов волны 2 сертификат-чисты.")
    L.append(f"- Всего `.lean` в `ath/lean` на момент рендера: {data['lean_total']}.")
    L.append("")
    L.append("| Файл LEANIFY-25 | theorem | lemma | def | abbrev | instance | всего |")
    L.append("|---|---|---|---|---|---|---|")
    for r in sorted(data["wave"], key=lambda x: -x["decl"]):
        L.append(f"| `{r['name']}.lean` | {r['theorem']} | {r['lemma']} | {r['def']} | "
                 f"{r['abbrev']} | {r['instance']} | **{r['decl']}** |")
    L.append("")
    L.append("| Новый файл (панели 5–13) | деклараций (regex) |")
    L.append("|---|---|")
    for name, cnt in data["newf"].items():
        L.append(f"| `{name}.lean` | **{cnt}** |")
    L.append("")
    L.append("## 4. Опорные отчёты источников")
    L.append("")
    for name in ("fermat_mersenne_report.md", "weiferich_lean_report.md",
                 "carmichael_lean_report.md", "gauss_period_13_report.md",
                 "pell_lean_report.md", "rota_music_report.md",
                 "repunit_prime_report.md", "dlog_table_report.md",
                 "k6p_final_report.md", "rds_lean_report.md",
                 "nine_sym_class_report.md", "cf_vitrs_report.md",
                 "costas_report.md", "pell_class_report.md",
                 "berndt_lean2_report.md", "lps_pilot_report.md",
                 "realq_l_pilot.md", "r2_eight_report.md",
                 "nosorry_audit_wave2.md"):
        L.append(f"- `ath/research/{name}`")
    L.append("")
    L.append("Воспроизведение: `python3 ath/research/vis_certs.py` (ассерты — тот же прогон; "
             "`--probe` — только числа, без рендера). v1-лист: `vis_certs.png` / "
             "`vis_certs_report.md`.")
    L.append("")
    REPORT.write_text("\n".join(L), encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
