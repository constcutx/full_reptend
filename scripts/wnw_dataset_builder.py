#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DB1 — единый каталог окон/семейств последовательностей с метриками.

Скрипт детерминированно строит каталог «окон» (family x N x норм-вариант),
считает спектральные метрики и пишет:
  * ath/research/wnw_windows_catalog.csv  — таблица метрик;
  * ath/research/wnw_dataset_report.md    — отчёт (топы, распределения, замечания).

Определения метрик (X = fft(w), k = 1..N-1, DC-бин k=0 исключён):
  * absX_min / absX_max / absX_mean — min/max/среднее |X_k|;
  * absX_plane  — |X|-плоскость = max|X_k| / min|X_k| (inf, если есть численный нуль);
  * SFM         = exp(mean log|X_k|^2) / mean|X_k|^2  (1 = идеально плоско, 0 при численном нуле);
  * PSLR        = max_{m!=0} |r(m)| / r(0), где r(m) = ifft(|X|^2)[m] — циклическая АКФ;
                  PSLR_dB = 20*log10(PSLR);
  * energy      = sum_n |w_n|^2, сверяется с (1/N)*sum_k |X_k|^2 (Парсеваль).

Численный нуль: |X_k| <= 1e-12 * max_j |X_j| (k != 0). При нём SFM = 0, plane = inf;
фактическое значение min |X_k| хранится в CSV как есть (обычно ~1e-16 — шум точного нуля).

Семейства:
  identity  w_n = n, n = 0..N-1;
  reversed  w_n = N-1-n;
  sawtooth  w_n = 2n/(N-1) - 1 (проектная «пила-градиент», аффинный образ identity);
  randperm  случайная перестановка 0..N-1, seeds 1..3 (default_rng(seed));
  legendre  w = chi(n), n = 1..p-1 (N = p-1);
  qr        w = 1[chi(n)=+1], n = 1..p-1 (N = p-1);
  chu       стандартная Zadoff-Chu: exp(i*pi*n^2/N) при чётном N, exp(i*pi*n(n+1)/N) при нечётном;
  mseq      ±1 m-последовательность (примитивные трёхчлены), N = 2^m-1, m = 3..6;
  frank     Frank-Zadoff, N = m^2, m = 2..8;
  bitrev    w_n = bit-reversal(n), N = 16, 32, 64;
  xorshift  w_x = x ^ (x>>4), x = 0..255 (N = 256);
  chirp     w_n = exp(i*pi*a*n^2/N), a = 1..3, N = 13, 16, 31.

Норм-варианты: raw (как задано) и unit (w / ||w||_2, единичная энергия).
absX_plane / SFM / PSLR инвариантны к масштабу — у raw и unit совпадают
(численно — всюду, кроме окон с численными нулями, где min|X| — шум).
"""

from __future__ import annotations

import csv
import math
import statistics
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_CSV = HERE / "wnw_windows_catalog.csv"
OUT_MD = HERE / "wnw_dataset_report.md"

GRID = list(range(4, 65)) + [100, 101, 250, 251, 256]   # сетка для «общих» семейств
PRIMES = [5, 7, 11, 13, 31, 101, 251]                    # для Лежандра и QR
NORMS = ("raw", "unit")
FAMILY_ORDER = ["identity", "reversed", "sawtooth", "randperm", "legendre",
                "qr", "chu", "mseq", "frank", "bitrev", "xorshift", "chirp"]
CSV_COLUMNS = ["N", "family", "name", "norm_variant", "absX_min", "absX_max",
               "absX_mean", "absX_plane", "SFM", "PSLR", "PSLR_dB", "energy"]


# --------------------------------------------------------------------------
# Семейства последовательностей
# --------------------------------------------------------------------------

def legendre_chi(p: int) -> np.ndarray:
    """chi(n) для n = 1..p-1: +1 на квадратичных вычетах mod p, иначе -1 (N = p-1)."""
    qr = {(t * t) % p for t in range(1, p)}
    return np.array([1.0 if (t % p) in qr else -1.0 for t in range(1, p)])


def chu_standard(N: int) -> np.ndarray:
    """Стандартная Zadoff-Chu: n^2 при чётном N, n(n+1) при нечётном (|X_k| = sqrt(N))."""
    n = np.arange(N, dtype=float)
    ph = np.pi * (n * n if N % 2 == 0 else n * (n + 1)) / N
    return np.exp(1j * ph)


MSEQ_TAPS = {3: (0, 1), 4: (0, 1), 5: (0, 2), 6: (0, 1)}  # новые биты: reg[i] ^ reg[j]


def mseq(m: int) -> np.ndarray:
    """±1 m-последовательность (LFSR с примитивным трёхчленом), N = 2^m - 1."""
    reg = [1] + [0] * (m - 1)
    taps = MSEQ_TAPS[m]
    bits = []
    for _ in range((1 << m) - 1):
        bits.append(reg[0])
        fb = 0
        for i in taps:
            fb ^= reg[i]
        reg = reg[1:] + [fb]
    return 1.0 - 2.0 * np.array(bits, dtype=float)


def frank(m: int) -> np.ndarray:
    """Frank-Zadoff N = m^2: a_{p,q} = exp(2*pi*i*p*q/m); из двух порядков берём CAZAC."""
    p = np.arange(m)
    W = np.exp(2j * np.pi * np.outer(p, p) / m)
    best, spread_best = None, None
    for c in (W.reshape(-1), W.T.reshape(-1)):
        mag = np.abs(np.fft.fft(c))
        spread = float(mag.max() - mag.min())
        if spread_best is None or spread < spread_best:
            best, spread_best = c, spread
    assert spread_best < 1e-9, "Frank m={}: CAZAC-порядок не найден".format(m)
    return best


def bitrev_seq(N: int) -> np.ndarray:
    """w_n = bit-reversal(n) в m = log2(N) битах."""
    m = int(round(math.log2(N)))
    out = np.zeros(N, dtype=float)
    for n in range(N):
        out[n] = int(format(n, "0{}b".format(m))[::-1], 2)
    return out


def xorshift4(N: int = 256) -> np.ndarray:
    x = np.arange(N)
    return (x ^ (x >> 4)).astype(float)


def chirp(N: int, a: int) -> np.ndarray:
    """Буквальная квадратичная «чирп»-фаза exp(i*pi*a*n^2/N)."""
    n = np.arange(N, dtype=float)
    return np.exp(1j * np.pi * a * n ** 2 / N)


def build_windows():
    """Список кортежей (N, family, name, seq)."""
    ws = []
    for N in GRID:
        ws.append((N, "identity", "identity", np.arange(N, dtype=float)))
        ws.append((N, "reversed", "reversed", np.arange(N - 1, -1, -1, dtype=float)))
        ws.append((N, "sawtooth", "sawtooth", 2.0 * np.arange(N) / (N - 1) - 1.0))
        for seed in (1, 2, 3):
            perm = np.random.default_rng(seed).permutation(N).astype(float)
            ws.append((N, "randperm", "perm_seed{}".format(seed), perm))
    for p in PRIMES:
        chi = legendre_chi(p)
        ws.append((p - 1, "legendre", "chi_p{}".format(p), chi))
        ws.append((p - 1, "qr", "qr_p{}".format(p), (1.0 + chi) / 2.0))
    for N in range(4, 65):
        ws.append((N, "chu", "chu", chu_standard(N)))
    for m in (3, 4, 5, 6):
        ws.append(((1 << m) - 1, "mseq", "mseq_m{}".format(m), mseq(m)))
    for m in range(2, 9):
        ws.append((m * m, "frank", "frank_m{}".format(m), frank(m)))
    for N in (16, 32, 64):
        ws.append((N, "bitrev", "bitrev", bitrev_seq(N)))
    ws.append((256, "xorshift", "x^(x>>4)", xorshift4()))
    for N in (13, 16, 31):
        for a in (1, 2, 3):
            ws.append((N, "chirp", "chirp_a{}".format(a), chirp(N, a)))
    return ws


# --------------------------------------------------------------------------
# Метрики
# --------------------------------------------------------------------------

def metrics(w: np.ndarray) -> dict:
    N = len(w)
    X = np.fft.fft(w)
    absX = np.abs(X)
    nz = absX[1:]                       # k = 1..N-1
    mn = float(nz.min())
    mx = float(nz.max())
    mean = float(nz.mean())
    num_zero = mn <= 1e-12 * mx         # численный нуль (в т.ч. точный 0)
    plane = math.inf if num_zero else (mx / mn)
    P = nz ** 2
    if num_zero:
        sfm = 0.0
    else:
        sfm = min(float(math.exp(float(np.mean(np.log(P)))) / float(P.mean())), 1.0)
    r = np.fft.ifft(np.abs(X) ** 2).real
    r0 = float(r[0])
    side = float(np.max(np.abs(r[1:])))
    pslr = side / r0 if r0 > 0.0 else math.inf
    pslr_db = 20.0 * math.log10(pslr) if pslr > 0.0 else -math.inf
    e_t = float(np.sum(np.abs(w) ** 2))
    e_f = float(np.mean(np.abs(X) ** 2))
    scale = max(e_t, e_f)
    parseval_err = abs(e_t - e_f) / scale if scale > 0 else 0.0
    return {"N": N, "absX_min": mn, "absX_max": mx, "absX_mean": mean,
            "absX_plane": plane, "SFM": sfm, "PSLR": pslr, "PSLR_dB": pslr_db,
            "energy": e_t, "parseval_err": parseval_err, "num_zero": num_zero}


def build_rows(windows):
    rows = []
    for N, family, name, seq in windows:
        nrm = math.sqrt(float(np.sum(np.abs(seq) ** 2)))
        for norm in NORMS:
            w = seq if norm == "raw" else seq / nrm
            m = metrics(w)
            row = {"family": family, "name": name, "norm_variant": norm}
            row.update(m)
            rows.append(row)
    return rows


# --------------------------------------------------------------------------
# Проверки
# --------------------------------------------------------------------------

def run_checks(rows, windows):
    checks = {}
    uniq = {}
    for r in rows:
        uniq.setdefault((r["family"], r["name"], r["N"]), {})[r["norm_variant"]] = r
    checks["n_windows"] = len(uniq)
    checks["n_rows"] = len(rows)
    checks["parseval_max_rel_err"] = max(r["parseval_err"] for r in rows)
    checks["n_num_zero"] = sum(1 for d in uniq.values() if d["raw"]["num_zero"])
    checks["n_exact_zero"] = sum(1 for d in uniq.values() if d["raw"]["absX_min"] == 0.0)

    devs = []
    for N, fam, name, s in windows:
        if fam == "mseq":
            r = np.fft.ifft(np.abs(np.fft.fft(s)) ** 2).real
            devs.append(max(abs(float(r[0]) - N), float(np.max(np.abs(r[1:] + 1.0)))))
    checks["mseq_corr_max_dev"] = max(devs)

    checks["chu_frank_flat_max_dev"] = max(
        float(np.max(np.abs(np.abs(np.fft.fft(s)) - math.sqrt(N))))
        for N, fam, name, s in windows if fam in ("chu", "frank"))

    checks["legendre_dc_max_abs"] = max(
        abs(float(np.sum(s))) for N, fam, name, s in windows if fam == "legendre")

    devs = []
    for N, fam, name, s in windows:
        if fam == "chirp" and N == 16 and name in ("chirp_a1", "chirp_a3"):
            mag = np.abs(np.fft.fft(s))
            devs.append(float(mag.max() - mag.min()))
    checks["chirp16_flat_spread"] = max(devs)

    ml = {"SFM": 0.0, "PSLR": 0.0, "absX_plane_rel": 0.0}
    skipped = []
    for key, d in uniq.items():
        a, b = d["raw"], d["unit"]
        ml["PSLR"] = max(ml["PSLR"], abs(a["PSLR"] - b["PSLR"]))
        if a["num_zero"] or b["num_zero"]:
            skipped.append(key)
            continue
        ml["SFM"] = max(ml["SFM"], abs(a["SFM"] - b["SFM"]))
        pa, pb = a["absX_plane"], b["absX_plane"]
        ml["absX_plane_rel"] = max(ml["absX_plane_rel"], abs(pa - pb) / max(pa, pb))
    checks["norm_invariance"] = ml
    checks["norm_invariance_skipped"] = skipped

    raw = {key: d["raw"] for key, d in uniq.items()}
    md = 0.0
    for N in GRID:
        a = raw[("identity", "identity", N)]
        b = raw[("reversed", "reversed", N)]
        for f in ("absX_min", "absX_max", "absX_mean", "SFM", "PSLR"):
            md = max(md, abs(a[f] - b[f]) / max(1e-300, abs(a[f])))
        md = max(md, abs(a["absX_plane"] - b["absX_plane"]) / max(1e-300, a["absX_plane"]))
    checks["identity_reversed_max_rel_diff"] = md

    seq = {(N, fam, name): s for N, fam, name, s in windows}
    mr = 0.0
    for N in GRID:
        mi = np.abs(np.fft.fft(seq[(N, "identity", "identity")]))[1:]
        ms = np.abs(np.fft.fft(seq[(N, "sawtooth", "sawtooth")]))[1:] * (N - 1) / 2.0
        mr = max(mr, float(np.max(np.abs(ms - mi) / np.maximum(mi, 1e-300))))
    checks["sawtooth_identity_scale_max_rel_diff"] = mr

    s = seq[(256, "xorshift", "x^(x>>4)")]
    zk = (np.where(np.abs(np.fft.fft(s))[1:] == 0.0)[0] + 1).tolist()
    checks["xorshift_zero_bins"] = len(zk)
    checks["xorshift_zero_ks"] = zk

    checks["randperm_exact_zero_count"] = sum(
        1 for key, d in uniq.items() if key[0] == "randperm" and d["raw"]["absX_min"] == 0.0)

    rp = [d["raw"]["SFM"] for key, d in uniq.items()
          if key[0] == "randperm" and key[2] == 256]
    checks["randperm_sfm_N256_mean"] = sum(rp) / len(rp)
    return checks, uniq


# --------------------------------------------------------------------------
# Запись CSV
# --------------------------------------------------------------------------

def fmt(v):
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, float):
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        if math.isnan(v):
            return "nan"
        if v == 0.0:
            return "0"
        return "{:.12g}".format(v)
    return str(v)


def write_csv(rows):
    rows_sorted = sorted(rows, key=lambda r: (FAMILY_ORDER.index(r["family"]),
                                              r["N"], r["name"],
                                              NORMS.index(r["norm_variant"])))
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(CSV_COLUMNS)
        for r in rows_sorted:
            wr.writerow([fmt(r[c]) for c in CSV_COLUMNS])
    return rows_sorted


# --------------------------------------------------------------------------
# Отчёт
# --------------------------------------------------------------------------

FAMILY_SPEC = {
    "identity": "w_n = n, n = 0..N-1; N = 4..64, 100, 101, 250, 251, 256",
    "reversed": "w_n = N-1-n; N = 4..64, 100, 101, 250, 251, 256",
    "sawtooth": "w_n = 2n/(N-1) - 1 («пила-градиент»); N = 4..64, 100, 101, 250, 251, 256",
    "randperm": "случайная перестановка 0..N-1 (default_rng(seed), seeds 1..3); N = 4..64, 100, 101, 250, 251, 256",
    "legendre": "chi(n) = +-1, n = 1..p-1 (N = p-1); p = 5, 7, 11, 13, 31, 101, 251",
    "qr": "1[chi(n) = +1], n = 1..p-1 (N = p-1); p = 5, 7, 11, 13, 31, 101, 251",
    "chu": "стандартная Zadoff-Chu (n^2 при чётном N, n(n+1) при нечётном); N = 4..64",
    "mseq": "±1 m-последовательность; N = 2^m-1 = 7, 15, 31, 63",
    "frank": "Frank-Zadoff a_{p,q} = exp(2*pi*i*p*q/m); N = m^2 = 4, 9, 16, 25, 36, 49, 64",
    "bitrev": "bit-reversal(n); N = 16, 32, 64",
    "xorshift": "x ^ (x>>4), x = 0..255; N = 256",
    "chirp": "exp(i*pi*a*n^2/N); a = 1, 2, 3; N = 13, 16, 31",
}


def num(v, sig=6):
    if isinstance(v, float):
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        if v == 0:
            return "0"
        return "{:.{sig}g}".format(v, sig=sig)
    return str(v)


def generate_report(rows, uniq, checks):
    U = uniq
    uniqs = sorted((d["raw"] for d in U.values()),
                   key=lambda r: (FAMILY_ORDER.index(r["family"]), r["N"], r["name"]))

    def field(fam, name, N, f):
        return U[(fam, name, N)]["raw"][f]

    sfm1 = [u for u in uniqs if u["SFM"] >= 1.0 - 1e-12]
    zeros = [u for u in uniqs if u["num_zero"]]
    ideal = [u for u in uniqs if u["PSLR_dB"] < -120.0]
    nonideal_best = sorted([u for u in uniqs if u["SFM"] < 1.0 - 1e-12],
                           key=lambda r: (-r["SFM"], -r["N"]))[:3]

    def diverse(items, k=10, cap=2):
        out, seen, cnt = [], set(), {}
        for x in items:
            key = (x["family"], x["name"], x["N"])
            if cnt.get(x["family"], 0) >= cap or key in seen:
                continue
            out.append(x)
            seen.add(key)
            cnt[x["family"]] = cnt.get(x["family"], 0) + 1
            if len(out) == k:
                return out
        for x in items:
            key = (x["family"], x["name"], x["N"])
            if key in seen:
                continue
            out.append(x)
            if len(out) == k:
                break
        return out

    top_sfm = diverse(sorted(sfm1, key=lambda r: (-r["N"],
                                                  FAMILY_ORDER.index(r["family"]), r["name"])))
    top_pslr = sorted(uniqs, key=lambda r: (r["PSLR_dB"], -r["N"],
                                            FAMILY_ORDER.index(r["family"]), r["name"]))[:10]
    pslr2 = sorted([u for u in uniqs if u["PSLR_dB"] >= -120.0],
                   key=lambda r: (r["PSLR_dB"], -r["N"],
                                  FAMILY_ORDER.index(r["family"]), r["name"]))[:10]

    L = []
    A = L.append
    A("# DB1 — единый каталог окон и семейств: метрики спектров")
    A("")
    A("Дата: 2026-09-13. Скрипт: `ath/research/wnw_dataset_builder.py` (только numpy;")
    A("всё детерминировано, random perm — `default_rng(seed)`, seeds 1..3).")
    A("Каталог: `ath/research/wnw_windows_catalog.csv` — **{} строк** = {} окон x 2 норм-варианта."
      .format(checks["n_rows"], checks["n_windows"]))
    A("")
    A("Воспроизведение:")
    A("")
    A("```bash")
    A("python3 ath/research/wnw_dataset_builder.py")
    A("```")
    A("")
    A("## 1. Определения")
    A("")
    A("Для окна w длины N: X = fft(w); все спектральные метрики — по k != 0 (DC-бин k = 0 исключён):")
    A("")
    A("- `absX_min/absX_max/absX_mean` — min/max/среднее |X_k|, k = 1..N-1;")
    A("- `absX_plane` — |X|-плоскость = max|X_k|/min|X_k| (k != 0); `inf`, если есть численный нуль;")
    A("- `SFM` = exp(mean log|X_k|^2) / mean|X_k|^2 in (0,1]; 1 <=> |X_k| = const; 0 при численном нуле;")
    A("- `PSLR` = max_{m!=0} |r(m)| / r(0), r(m) = ifft(|X|^2)[m] — циклическая АКФ; `PSLR_dB` = 20 log10;")
    A("- `energy` = sum_n |w_n|^2, сверено с (1/N) sum_k |X_k|^2 (Парсеваль; max отн. откл. {:.1e})."
      .format(checks["parseval_max_rel_err"]))
    A("")
    A("**Численный нуль**: |X_k| <= 1e-12 * max_j |X_j| (k != 0). При нём SFM = 0, plane = inf;")
    A("фактическое значение min |X_k| в CSV хранится как есть (~1e-16 — шум точного нуля).")
    A("")
    A("Норм-варианты: **raw** (как задана) и **unit** (w/||w||_2, единичная энергия).")
    A("`absX_plane`, `SFM`, `PSLR` инвариантны к масштабу — у raw и unit совпадают")
    A("(численно: всюду, кроме окон с численными нулями; см. раздел 7).")
    A("")
    A("Семейства:")
    A("")
    A("| Семейство | Формула, охват N |")
    A("|---|---|")
    for fam in FAMILY_ORDER:
        A("| {} | {} |".format(fam, FAMILY_SPEC[fam]))
    A("")
    A("## 2. Состав каталога")
    A("")
    A("| Семейство | окон | строк CSV |")
    A("|---|---|---|")
    for fam in FAMILY_ORDER:
        n = sum(1 for u in uniqs if u["family"] == fam)
        A("| {} | {} | {} |".format(fam, n, 2 * n))
    A("| **Итого** | **{}** | **{}** |".format(len(uniqs), len(rows)))
    A("")
    A("## 3. Топ-10 по SFM (плоскостность спектра)")
    A("")
    c1 = Counter(u["family"] for u in sfm1)
    A("Идеальная плоскость (SFM = 1, |X_k| = const при k != 0): **{} окон** — {}."
      .format(len(sfm1), ", ".join("{}: {}".format(k, v) for k, v in sorted(c1.items()))))
    A("Таблица ниже — 10 представителей (не более 2 на семейство; при равенстве SFM — по N убыв.);")
    A("лучшие не-идеальные по SFM: {}."
      .format("; ".join("{} ({}, N={}) SFM={}".format(u["name"], u["family"], u["N"], num(u["SFM"], 6))
                        for u in nonideal_best)))
    A("")
    A("| # | family | name | N | SFM | plane | PSLR_dB |")
    A("|---|---|---|---|---|---|---|")
    for i, u in enumerate(top_sfm, 1):
        A("| {} | {} | {} | {} | {} | {} | {} |".format(
            i, u["family"], u["name"], u["N"], num(u["SFM"], 12), num(u["absX_plane"]),
            num(u["PSLR_dB"])))
    A("")
    A("## 4. Топ-10 по PSLR (боковые лепестки циклической АКФ)")
    A("")
    A("Первое место делят все «идеальные» окна с PSLR на уровне машинного нуля: **{} шт.** (PSLR_dB < -120)."
      .format(len(ideal)))
    A("")
    A("| # | family | name | N | PSLR_dB | PSLR | SFM |")
    A("|---|---|---|---|---|---|---|")
    for i, u in enumerate(top_pslr, 1):
        A("| {} | {} | {} | {} | {} | {} | {} |".format(
            i, u["family"], u["name"], u["N"], num(u["PSLR_dB"]), num(u["PSLR"]), num(u["SFM"])))
    A("")
    A("Второй эшелон (лучшие не-идеальные окна, PSLR >= -120 дБ):")
    A("")
    A("| # | family | name | N | PSLR_dB | PSLR | SFM |")
    A("|---|---|---|---|---|---|---|")
    for i, u in enumerate(pslr2, 1):
        A("| {} | {} | {} | {} | {} | {} | {} |".format(
            i, u["family"], u["name"], u["N"], num(u["PSLR_dB"]), num(u["PSLR"]), num(u["SFM"])))
    A("")
    A("Во втором эшелоне первые места — m-seq с теоретическим PSLR = 1/N (m=6, N=63: 20log10(1/63) = -36.0 дБ).")
    A("")
    A("## 5. Распределения по семействам")
    A("")
    A("| Семейство | окон | SFM=1 | SFM=0 | plane=inf | SFM медиана | SFM мин | PSLR_dB мин | PSLR_dB медиана |")
    A("|---|---|---|---|---|---|---|---|---|")
    for fam in FAMILY_ORDER:
        us = [u for u in uniqs if u["family"] == fam]
        n1 = sum(1 for u in us if u["SFM"] >= 1.0 - 1e-12)
        n0 = sum(1 for u in us if u["SFM"] == 0.0)
        ninf = sum(1 for u in us if math.isinf(u["absX_plane"]))
        A("| {} | {} | {} | {} | {} | {} | {} | {} | {} |".format(
            fam, len(us), n1, n0, ninf,
            num(statistics.median([u["SFM"] for u in us])),
            num(min(u["SFM"] for u in us)),
            num(min(u["PSLR_dB"] for u in us)),
            num(statistics.median([u["PSLR_dB"] for u in us]))))
    A("")
    A("## 6. Замечания и аномалии")
    A("")
    if zeros:
        zs = "; ".join("{} {} (N={})".format(u["family"], u["name"], u["N"]) for u in zeros)
        A("- **Численные нули |X_k|** (k != 0; порог 1e-12*max) у {} окон: {}.".format(len(zeros), zs))
        exact = [u for u in zeros if u["absX_min"] == 0.0]
        A("  У них SFM = 0, plane = inf; absX_min = 0 ровно у {} из них{}, у остальных —"
          .format(len(exact),
                  (" (" + "; ".join("{} {} (N={})".format(u["family"], u["name"], u["N"]) for u in exact) + ")")
                  if exact else ""))
        A("  шум точного нуля ~1e-16 (хранится в CSV как есть).")
    else:
        A("- Численных нулей |X_k| (k != 0) нет.")
    A("- **identity и reversed** дают идентичные метрики (X_k реверса = -X_k при k != 0;")
    A("  макс. отн. отклонение {:.1e}) — строки каталога дублируют друг друга (ожидаемо)."
      .format(checks["identity_reversed_max_rel_diff"]))
    A("- **пила** — аффинный образ identity: |X_k| (k != 0) масштабируются на 2/(N-1)")
    A("  (проверено, макс. отн. отклонение {:.1e}), SFM/плоскость совпадают; PSLR отличается"
      .format(checks["sawtooth_identity_scale_max_rel_diff"]))
    A("  из-за DC-сдвига. Пример N=256: пила SFM = {}, PSLR_dB = {}; identity SFM = {}, PSLR_dB = {}."
      .format(num(field("sawtooth", "sawtooth", 256, "SFM"), 8),
              num(field("sawtooth", "sawtooth", 256, "PSLR_dB")),
              num(field("identity", "identity", 256, "SFM"), 8),
              num(field("identity", "identity", 256, "PSLR_dB"))))
    A("- **Случайные перестановки** — шумовой эталон: при N=256 SFM = {} (эталон e^(-gamma) = 0.5615);"
      .format(num(checks["randperm_sfm_N256_mean"])))
    A("  PSLR при N=256: {} дБ на seed (в согласии с E1/E4: PSLR ~ 0.13-0.3);"
      .format(", ".join(num(field("randperm", "perm_seed{}".format(s), 256, "PSLR_dB"))
                        for s in (1, 2, 3))))
    A("  точные нули спектра — у {} из 198 перестановочных окон (малые N); ср. E4 (1 из 8000 при N=256)."
      .format(checks["randperm_exact_zero_count"]))
    A("- **chirp**: exp(i*pi*a*n^2/N) плоская (SFM = 1) ровно в «целых» квадратичных случаях:")
    A("  N=13 a=2 и N=31 a=2 (это exp(2*pi*i*n^2/N)), N=16 a=1 (совпадает со стандартной Chu) и N=16 a=3.")
    A("  Остальные не плоские: N=13: a=1 SFM {}, a=3 {}; N=31: a=1 SFM {}, a=3 {};"
      .format(num(field("chirp", "chirp_a1", 13, "SFM"), 5),
              num(field("chirp", "chirp_a3", 13, "SFM"), 5),
              num(field("chirp", "chirp_a1", 31, "SFM"), 5),
              num(field("chirp", "chirp_a3", 31, "SFM"), 5)))
    A("  N=16 a=2 — аномалия: численные нули (SFM = 0) и PSLR = 1 (0 дБ): последовательность имеет")
    A("  период 8, поэтому r(8) = r(0) (сайдлоб равен главному пику), а нечётные бины |X| нулевые.")
    A("- **Лежандр N = p-1** (как в постановке) не плоский: плоский вариант — «период p» (chi(0)=0), см. E5.")
    A("  Здесь SFM: p=7: {}, p=11: {}, p=31: {}, p=251: {}; при p=5, 13, 101 — численные нули (SFM = 0)."
      .format(num(field("legendre", "chi_p7", 6, "SFM"), 5),
              num(field("legendre", "chi_p11", 10, "SFM"), 5),
              num(field("legendre", "chi_p31", 30, "SFM"), 5),
              num(field("legendre", "chi_p251", 250, "SFM"), 5)))
    A("- **QR-индикатор** (N = p-1, значения 0/1): qr = (1+chi)/2 = chi/2 + 1/2, поэтому при k != 0")
    A("  |X_k(qr)| = |X_k(chi)|/2 (сдвиг затрагивает только DC): SFM и плоскость совпадают с Лежандром,")
    A("  а масштаб/PSLR — свои (например, PSLR = 0.5 при p=5, 0.6667 при p=7). Здесь SFM: {}."
      .format(", ".join("p={}: {}".format(p, num(field("qr", "qr_p{}".format(p), p - 1, "SFM"), 5))
                        for p in PRIMES)))
    A("  (вариант «период p» с w_0 = 0 — другой объект, см. E5).")
    A("- **x^(x>>4)** (N=256): {} точных нулей |X_k| при k = {} (SFM = 0, plane = inf) —"
      .format(checks["xorshift_zero_bins"], ", ".join(str(k) for k in checks["xorshift_zero_ks"])))
    A("  независимое подтверждение наблюдения нулей спектра в E1.")
    A("- **identity/reversed** (сырые целочисленные окна с большим DC) имеют PSLR ~ 1 (почти как главный пик):")
    A("  N=256: PSLR_dB = {} — заведомо не плоские окна (контроль)."
      .format(num(field("identity", "identity", 256, "PSLR_dB"))))
    A("- **Frank-Zadoff m=2** = [1,1,1,-1] (Turyn) — единственное нетривиальное perfect +-1 длины 4.")
    A("")
    A("## 7. Контроль (автопроверки прогона)")
    A("")
    A("- Парсеваль: max отн. отклонение {:.1e}.".format(checks["parseval_max_rel_err"]))
    A("- m-seq: max|r(0)-N|, max|r(m)+1| (m != 0): {:.1e} (теория 0).".format(checks["mseq_corr_max_dev"]))
    A("- Chu (стандартная) и Frank-Zadoff: max ||X_k| - sqrt(N)|: {:.1e} (теория 0)."
      .format(checks["chu_frank_flat_max_dev"]))
    A("- Лежандр: max|X_0| = max|sum chi|: {:.1e} (теория 0).".format(checks["legendre_dc_max_abs"]))
    A("- chirp N=16 (a=1,3): размах |X|: {:.1e} (теория 0).".format(checks["chirp16_flat_spread"]))
    A("- Инвариантность raw/unit (без {} окон с численными нулями): max dSFM = {:.1e}, max dPSLR = {:.1e}, max d(plane) = {:.1e}."
      .format(len(checks["norm_invariance_skipped"]),
              checks["norm_invariance"]["SFM"], checks["norm_invariance"]["PSLR"],
              checks["norm_invariance"]["absX_plane_rel"]))
    A("")
    A("## 8. Поля CSV")
    A("")
    A("| Колонка | Смысл |")
    A("|---|---|")
    A("| N | длина окна (ДПФ) |")
    A("| family | семейство (identity, reversed, sawtooth, randperm, legendre, qr, chu, mseq, frank, bitrev, xorshift, chirp) |")
    A("| name | конкретный экземпляр (p, m, seed, a и т.п.) |")
    A("| norm_variant | raw / unit |")
    A("| absX_min, absX_max, absX_mean | min/max/среднее |X_k|, k = 1..N-1 |")
    A("| absX_plane | max/min |X_k| (k != 0); inf при численном нуле |")
    A("| SFM | спектральная плоскостность (по мощности, k != 0) |")
    A("| PSLR, PSLR_dB | боковые лепестки циклической АКФ (линейно и в дБ) |")
    A("| energy | sum |w_n|^2 (Парсеваль) |")
    A("")
    return "\n".join(L)


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main():
    windows = build_windows()
    rows = build_rows(windows)
    checks, uniq = run_checks(rows, windows)
    write_csv(rows)
    report = generate_report(rows, uniq, checks)
    OUT_MD.write_text(report, encoding="utf-8")

    uniqs = [d["raw"] for d in uniq.values()]
    top5 = sorted(uniqs, key=lambda r: (-r["SFM"], -r["N"],
                                        FAMILY_ORDER.index(r["family"]), r["name"]))[:5]
    best5 = sorted(uniqs, key=lambda r: (r["PSLR_dB"], -r["N"]))[:5]
    print("=" * 72)
    print("DB1: windows = {}, csv rows = {}".format(checks["n_windows"], checks["n_rows"]))
    print("checks: parseval {:.2e}; mseq {:.2e}; chu/frank {:.2e}; legendre {:.2e}; chirp16 {:.2e};"
          .format(checks["parseval_max_rel_err"], checks["mseq_corr_max_dev"],
                  checks["chu_frank_flat_max_dev"], checks["legendre_dc_max_abs"],
                  checks["chirp16_flat_spread"]))
    print("numerical zeros {} (exact {}); identity-reversed dup {:.2e}; sawtooth scale {:.2e}; randperm SFM(N=256) {:.6f}"
          .format(checks["n_num_zero"], checks["n_exact_zero"],
                  checks["identity_reversed_max_rel_diff"],
                  checks["sawtooth_identity_scale_max_rel_diff"],
                  checks["randperm_sfm_N256_mean"]))
    print("top-5 SFM:")
    for u in top5:
        print("  {:9s} {:11s} N={:3d} SFM={:.12g} plane={:.6g} PSLR_dB={:.6g}".format(
            u["family"], u["name"], u["N"], u["SFM"], u["absX_plane"], u["PSLR_dB"]))
    print("top-5 PSLR:")
    for u in best5:
        print("  {:9s} {:11s} N={:3d} PSLR_dB={:.6g} PSLR={:.3g} SFM={:.6g}".format(
            u["family"], u["name"], u["N"], u["PSLR_dB"], u["PSLR"], u["SFM"]))
    print("=" * 72)


if __name__ == "__main__":
    main()
