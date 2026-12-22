#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS5 — озвучка (sonification): WAV-файлы «как звучат спектры» WnW.

Выход (16 бит PCM, 44.1 кГц, моно, пик −3 dBFS, без клиппинга):
  ath/docs/final/wnw/audio/period_142857.wav    — 142857 как мелодия (2 прохода)
  ath/docs/final/wnw/audio/spectrum_random.wav  — озвученный |X_k| случайной перестановки (N = 64)
  ath/docs/final/wnw/audio/spectrum_chu.wav     — озвученный |X_k| Chu (Zadoff–Chu, N = 64)
  ath/docs/final/wnw/audio/spectrum_saw.wav     — озвученный |X_k| пилы (N = 64)
  ath/docs/final/wnw/audio/click.wav            — одиночный импульс (δ) и тишина
  ath/docs/final/wnw/audio/mls.wav              — m-последовательность N = 4095 как аудио (11 эпох)
  ath/docs/final/wnw/audio/periods_13_17.wav    — периоды 1/13 и 1/17 как мелодии
Числа для отчёта печатаются на stdout (их копирует README_audio.md).

Идея озвучки спектра.  Окно w_n (n = 0..N−1) имеет ДПФ X_k; озвучиваем |X_k| аддитивным
синтезом — каждой частотной компоненте окна сопоставляем слышимый партиал на сетке
f_k = k·(f_max/N), f_max = 5000 Гц (f_63 = 4921.875 Гц); 3 c на 44.1 кГц:
      вещественное окно (random, пила):  s(t) = 2·Σ_{k=1}^{31} A_k cos(2π f_k t + φ_k) +
                                                A_32 cos(2π f_32 t + φ_32)   (полоса 78…2500 Гц);
      комплексное окно (Chu, CAZAC):     s(t) = Σ_{k=1}^{63} A_k sin(2π f_k t + φ_k)
                                                (полоса 78…4922 Гц),
где A_k = |X_k| / max|X_k|, φ_k = arg X_k.
Почему так, а не «sin по всем бинам»: у вещественного окна бины k и N−k комплексно сопряжены
(бины 33…63 — «зеркала» 31…1), поэтому в звук идёт односторонний спектр k = 1…32, а пары
складываются когерентно (косинус, коэффициент 2; у найквистового бина 32 — 1).  Прямая сумма
sin по всем 63 положительным бинам дала бы не окно, а паразитную кольцевую модуляцию на
f_32 = 2500 Гц; sin-форма по k ≤ 32 — квадратурную (гильбертову) копию (тот же |X_k|, тот же
тембр на слух, но сдвинутые на 90° фазы).  Косинусная форма возвращает саму форму окна —
проверка в коде: s(n/f_max) = N·(w_n − mean)/max|X_k| (откл. < 1e−12), т.е. звук = «окно,
проигранное с периодом 12.8 мс» (низкая основная 78.125 Гц), а набор A_k задаёт ТЕМБР:
  * random — рэлеевские A_k, случайные фазы → шумоподобная шероховатость (SFM ≈ e^−γ);
  * пила   — |X_k| ∝ 1/sin(πk/N) ≈ 1/k → яркий «пилообразный» тон со спадом обертонов;
  * Chu    — |X_k| ≡ √N (плоский спектр), квадратичные фазы: внутри каждого периода 12.8 мс
             мгновенная частота пробегает 0 → 5 кГц — ровный «металлический» аккорд.
Огибающие: attack 10 мс (raised cosine) + release, чтобы не было щелчков на краях;
каждый файл нормирован по пику на −3 dBFS (0.70795), запись с проверкой «нет клиппинга».

Мелодии цифр.  Пентатоника (A-мажорная: A B C# E F#) на две октавы от A3 = 220 Гц:
цифра d ↦ ступень 12·(d//5) + PENT[d mod 5], PENT = (0, 2, 4, 7, 9); f = 220·2^(ступень/12).
Пентатоника выбрана, чтобы любая последовательность цифр (в т.ч. 0…9) звучала консонантно.
Нота: синус с огибающей attack 10 мс, спад exp(−t/0.12 c), release 30 мс.

MLS: LFSR x^12 + x^6 + x^4 + x + 1 (отводы 0,1,4,6), период 4095, баланс 2048/2047,
|X_k| = √(N+1) = 64 при k ≠ 0 — «почти белый» детерминированный шум.

Только numpy + stdlib (wave).  Запуск:  python3 ath/research/vis5_sonify.py
"""
from __future__ import annotations

import math
import wave
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent                       # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "audio"    # ath/docs/final/wnw/audio

FS = 44100                 # частота дискретизации WAV
N = 64                     # длина окон, спектры которых озвучиваем
F_MAX = 5000.0             # верхняя частота озвучки, Гц (f_63 = 4921.875)
F0 = F_MAX / N             # 78.125 Гц — шаг сетки партиалов
PEAK_DBFS = -3.0           # нормировка пика файла
PEAK_LIN = 10.0 ** (PEAK_DBFS / 20.0)   # 0.7079457… (полная шкала = 1.0)
SEED_RAND = 20260977       # как в wnw_visuals_gen.py / vis2_gen.py (20260913 + 64)
PENT = (0, 2, 4, 7, 9)     # A-мажорная пентатоника: A B C# E F#
BASE_HZ = 220.0            # A3
N_MLS_BITS = 12
MLS_MASK = 0b01010011      # биты 0,1,4,6 ↔ x^12 + x^6 + x^4 + x + 1
MLS_REPEAT = 11            # эпох подряд в mls.wav (11·4095 = 45045 отсч. ≈ 1.021 с)

SAVED: list[dict] = []


# ------------------------------------------------------------------ утилиты
def sfm(A: np.ndarray) -> float:
    """Спектральная плоскостность GM/AM мощностей по k ≠ 0; есть нули ⇒ 0."""
    P = np.asarray(A, float) ** 2
    P = P[1:]
    if P.min() <= 0:
        return 0.0
    return float(np.exp(np.mean(np.log(P))) / np.mean(P))


def fade(n: int, fs: int = FS, attack: float = 0.010, release: float = 0.050) -> np.ndarray:
    """Огибающая «raised cosine»: attack с нуля и release до нуля (против щелчков)."""
    e = np.ones(n)
    na = max(2, int(round(attack * fs)))
    nr = max(2, int(round(release * fs)))
    assert na < n and nr < n, "огибающая длиннее сигнала"
    e[:na] = 0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, na)))
    e[-nr:] = 0.5 * (1.0 + np.cos(np.pi * np.linspace(0.0, 1.0, nr)))
    return e


# ------------------------------------------------------------------- окна ----
def make_windows() -> dict[str, np.ndarray]:
    """Три окна N = 64: случайная перестановка (seed 20260977), Chu, пила.

    Конвенции проекта (vis2_gen.py / wnw_visuals_gen.py):
      w_random = 2·perm(0..63)/63 − 1   (среднее ровно 0 ⇒ X_0 = 0);
      w_chu    = exp(iπn²/N)            (комплексное CAZAC, |X_k| = √N);
      w_saw    = 2n/63 − 1              (среднее 0 ⇒ X_0 = 0).
    """
    n = np.arange(N)
    rng = np.random.default_rng(SEED_RAND)
    w_rand = 2.0 * rng.permutation(N) / (N - 1.0) - 1.0
    w_saw = 2.0 * n / (N - 1.0) - 1.0
    w_chu = np.exp(1j * np.pi * n * n / N)
    return {"random": w_rand, "chu": w_chu, "saw": w_saw}


def window_spectra(wins: dict[str, np.ndarray]) -> dict[str, dict]:
    """ДПФ окон + проверки точных законов |X_k| и arg X_k."""
    kk = np.arange(1, N)
    out: dict[str, dict] = {}
    for name, w in wins.items():
        X = np.fft.fft(w)
        A, phi = np.abs(X), np.angle(X)
        out[name] = dict(X=X, A=A, phi=phi, sfm=sfm(A), w=w, is_complex=bool(np.iscomplexobj(w)))
    # парсеваль (все три)
    for name, w in wins.items():
        X = out[name]["X"]
        lhs = float(np.sum(np.abs(X) ** 2))
        rhs = float(N * np.sum(np.abs(w) ** 2))
        assert abs(lhs - rhs) < 1e-9 * rhs, name
        out[name]["parseval_dev"] = abs(lhs - rhs) / rhs
    # случайная: X_0 = 0 (среднее 0), спектр без нулей
    r = out["random"]
    assert abs(r["A"][0]) < 1e-12, "random: X_0 != 0"
    assert r["A"][1:].min() > 0.1, "random: нулевой бин"
    # Chu: |X_k| ≡ √N, квадратичный закон фаз arg X_k = φ0 − πk²/N
    c = out["chu"]
    c_dev_abs = float(np.abs(c["A"] - math.sqrt(N)).max())
    resid = np.angle(c["X"][1:] * np.exp(1j * np.pi * kk ** 2 / N))
    c_dev_phi = float(np.abs(np.angle(np.exp(1j * (resid - np.angle(np.exp(1j * resid).mean()))))).max())
    assert c_dev_abs < 1e-9 and c_dev_phi < 1e-9
    c["dev_abs"], c["dev_phi"] = c_dev_abs, c_dev_phi
    # пила: |X_k| = N/((N−1)·sin(πk/N)), линейный закон arg X_k = π/2 + πk/N
    s = out["saw"]
    A_law = N / ((N - 1.0) * np.sin(np.pi * kk / N))
    s_dev_abs = float(np.abs(s["A"][1:] - A_law).max())
    resid_s = s["phi"][1:] - (np.pi / 2 + np.pi * kk / N)
    s_dev_phi = float(np.abs(np.angle(np.exp(1j * resid_s))).max())
    assert s_dev_abs < 1e-9 and s_dev_phi < 1e-9
    s["dev_abs"], s["dev_phi"] = s_dev_abs, s_dev_phi
    return out


# ------------------------------------------------------- аддитивный синтез ---
def synth_real(A: np.ndarray, phi: np.ndarray, t: np.ndarray,
               f_max: float = F_MAX, nbin: int = N) -> np.ndarray:
    """Вещественное окно: косинусные пары (k, nbin−k) складываются когерентно.

    s(t) = 2·Σ_{k=1..nbin/2−1} A_k·cos(2π f_k t + φ_k) + A_{nbin/2}·cos(2π f_{nbin/2} t + φ_{nbin/2}).
    Тогда s(t_n) = nbin·w_n при t_n = n/f_max — звучит сама форма окна (см. проверку в main)."""
    y = np.zeros_like(t)
    half = nbin // 2
    for k in range(1, half):
        y += 2.0 * A[k] * np.cos(2.0 * np.pi * (k * f_max / nbin) * t + phi[k])
    y += A[half] * np.cos(2.0 * np.pi * (half * f_max / nbin) * t + phi[half])
    return y


def synth_complex(A: np.ndarray, phi: np.ndarray, t: np.ndarray,
                  f_max: float = F_MAX, nbin: int = N) -> np.ndarray:
    """Комплексное окно (Chu): односторонний спектр, s(t) = Σ_{k=1..nbin−1} A_k·sin(2πf_k t+φ_k)."""
    y = np.zeros_like(t)
    for k in range(1, nbin):
        y += A[k] * np.sin(2.0 * np.pi * (k * f_max / nbin) * t + phi[k])
    return y


def sonify_spectrum(name: str, spec: dict, dur: float = 3.0) -> np.ndarray:
    """Озвучка |X_k| окна + фейды 10/50 мс; для вещественных окон — контроль формы окна.

    Вещественные окна (random, пила): k = 1..N/2, косинусные пары (зеркальные бины 33…63 —
    сопряжённые копии, отдельными партиалами не идут).  Комплексное Chu: k = 1..N−1."""
    t = np.arange(int(round(dur * FS)), dtype=float) / FS
    if name in ("random", "saw"):
        k_max = N // 2
        peak = float(spec["A"][1: k_max + 1].max())
        A = spec["A"][: k_max + 1] / peak
        y = synth_real(A, spec["phi"], t)
        w = spec["w"]
        dev = float(np.max(np.abs(synth_real(A, spec["phi"], np.arange(N) / F_MAX)
                                  - N * (w - w.mean()) / peak)))
        assert dev < 1e-9 * N, f"{name}: форма окна не воспроизводится"
        spec["check_dev_real"] = dev
    else:
        k_max = N - 1
        peak = float(spec["A"][1: k_max + 1].max())
        A = spec["A"][: k_max + 1] / peak
        y = synth_complex(A, spec["phi"], t)
    spec["k_max"] = k_max
    spec["A_norm_peak"] = peak
    y *= fade(len(y), attack=0.010, release=0.050)
    return y


# ------------------------------------------------------------------ мелодии ---
def digit_freq(d: int, base: float = BASE_HZ) -> float:
    """Пентатонический маппинг цифры: d ↦ ступень 12·(d//5) + PENT[d mod 5] от base."""
    semi = 12 * (d // 5) + PENT[d % 5]
    return base * 2.0 ** (semi / 12.0)


def digit_note(d: int) -> tuple[int, float]:
    semi = 12 * (d // 5) + PENT[d % 5]
    return semi, BASE_HZ * 2.0 ** (semi / 12.0)


def note(f0: float, dur: float, fs: int = FS, attack: float = 0.010,
         tau: float = 0.12, release: float = 0.030) -> np.ndarray:
    """Синус-нота: attack 10 мс, экспоненциальный спад exp(−t/τ), release 30 мс."""
    n = int(round(dur * fs))
    t = np.arange(n, dtype=float) / fs
    env = np.exp(-np.maximum(t - attack, 0.0) / tau)
    na = max(2, int(round(attack * fs)))
    nr = max(2, int(round(release * fs)))
    env[:na] *= 0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, na)))
    env[-nr:] *= 0.5 * (1.0 + np.cos(np.pi * np.linspace(0.0, 1.0, nr)))
    return env * np.sin(2.0 * np.pi * f0 * t)


def period_digits(p: int) -> str:
    """Период десятичной записи 1/p (деление в столбик)."""
    ds: list[str] = []
    seen: dict[int, int] = {}
    r = 1 % p
    while r not in seen:
        seen[r] = len(ds)
        r *= 10
        ds.append(str(r // p))
        r %= p
    return "".join(ds[seen[r]:])


def melody_track(items: list[tuple[str, object]], note_dur: float, fs: int = FS) -> np.ndarray:
    """items: ("digits", str) — ноты по цифрам; ("rest", sec) — пауза; ("pass", mark) — пауза-разделитель."""
    segs: list[np.ndarray] = []
    for kind, val in items:
        if kind == "digits":
            for ch in str(val):
                segs.append(note(digit_freq(int(ch)), note_dur, fs))
        elif kind == "rest":
            segs.append(np.zeros(int(round(float(val) * fs))))
        else:
            raise ValueError(kind)
    return np.concatenate(segs) if len(segs) > 1 else segs[0]


# ------------------------------------------------------------------- MLS -----
def gen_mls(nbits: int = N_MLS_BITS, mask: int = MLS_MASK) -> np.ndarray:
    """m-последовательность длины 2^nbits − 1, значения ±1 (LFSR, отводы mask)."""
    m = (1 << nbits) - 1
    state = 1
    bits = np.empty(m, dtype=np.int8)
    for i in range(m):
        bits[i] = state & 1
        par = bin(state & mask).count("1") & 1
        state = (state >> 1) | (par << (nbits - 1))
    return 1.0 - 2.0 * bits


def verify_mls(x: np.ndarray) -> dict:
    """Проверки: период, баланс, |X_k| = √(N+1), |X_0| = 1, АКФ (N, −1, −1, …)."""
    n = len(x)
    assert n == (1 << N_MLS_BITS) - 1, "MLS: длина"
    b = (1.0 - x) / 2.0
    assert int(b.sum()) == 2048, "MLS: баланс"
    X = np.fft.fft(x)
    A = np.abs(X)
    dev = float(np.abs(A[1:] - math.sqrt(n + 1)).max())
    assert dev < 1e-9 and abs(A[0] - 1.0) < 1e-9, "MLS: спектр"
    r = np.fft.ifft(np.abs(X) ** 2).real
    dev_r = float(np.abs(r[1:] + 1.0).max())
    assert dev_r < 1e-9, "MLS: АКФ"
    return dict(n=n, balance=(int(b.sum()), n - int(b.sum())),
                absX1=float(A[1:].mean()), dev=dev, r0=float(r[0]), dev_r=dev_r,
                sfm=sfm(A))


# ------------------------------------------------------------------- WAV -----
def write_wav(name: str, y: np.ndarray, content: str, fs: int = FS) -> dict:
    """Нормировка пика на −3 dBFS, int16 PCM, проверки записи и отсутствия клиппинга."""
    OUTDIR.mkdir(parents=True, exist_ok=True)
    y = np.asarray(y, dtype=float)
    y = y * (PEAK_LIN / float(np.max(np.abs(y))))
    data = np.round(y * 32767.0)
    assert float(np.max(np.abs(data))) <= 32767.0, "клиппинг (округление)"
    di = data.astype("<i2")
    path = OUTDIR / name
    with wave.open(str(path), "wb") as w:
        w.setnchannels(1)
        w.setsampwidth(2)
        w.setframerate(fs)
        w.writeframes(di.tobytes())
    with wave.open(str(path), "rb") as w:
        nf, fr, sw, ch = w.getnframes(), w.getframerate(), w.getsampwidth(), w.getnchannels()
    assert (nf, fr, sw, ch) == (len(di), fs, 2, 1), f"{name}: заголовок"
    peak = float(np.max(np.abs(di))) / 32767.0
    rms = float(np.sqrt(np.mean((di.astype(float) / 32767.0) ** 2)))
    info = dict(name=name, content=content, path=str(path), samples=len(di),
                dur=len(di) / fs, bytes=path.stat().st_size,
                peak_dbfs=20.0 * math.log10(peak) if peak else float("-inf"),
                rms_dbfs=20.0 * math.log10(rms) if rms else float("-inf"),
                crest=peak / rms if rms else float("inf"),
                head=int(di[0]), tail=int(di[-1]),
                head_rel=abs(float(di[0])) / 32767.0 / peak, tail_rel=abs(float(di[-1])) / 32767.0 / peak)
    assert abs(info["peak_dbfs"] - PEAK_DBFS) < 0.01, f"{name}: пик != −3 dBFS"
    SAVED.append(info)
    return info


def report_windows(specs: dict[str, dict]) -> None:
    print("\n[1] ОКНА N = 64 (seed случайной перестановки = %d)" % SEED_RAND)
    for name, sp in specs.items():
        A = sp["A"][1:]
        print(f"    {name:6s}: |X_k| = {A.min():.3f} … {A.max():.3f} (среднее {A.mean():.3f}); "
              f"X_0 = {abs(sp['X'][0]):.4f}; SFM = {sp['sfm']:.6f}; "
              f"Парсеваль: отн. откл. {sp['parseval_dev']:.1e}")
    c, s = specs["chu"], specs["saw"]
    print(f"    Chu: |X_k| = √64 = 8, макс. откл. {c['dev_abs']:.1e}; "
          f"arg X_k = φ₀ − πk²/64, макс. откл. {c['dev_phi']:.1e} рад")
    print(f"    пила: |X_k| = N/((N−1)sin(πk/N)), макс. откл. {s['dev_abs']:.1e}; "
          f"arg X_k = π/2 + πk/64, макс. откл. {s['dev_phi']:.1e} рад")
    print(f"    e^−γ = {math.exp(-0.5772156649015329):.6f}; "
          f"случайная перестановка: SFM = {specs['random']['sfm']:.6f}")


def main() -> None:
    print("=" * 78)
    print("VIS5 — ОЗВУЧКА (sonification): WAV-файлы для прослушивания")
    print("=" * 78)
    print(f"выход: {OUTDIR}")
    print(f"формат: 16 бит PCM, {FS} Гц, моно; пик каждого файла −3 dBFS; "
          f"огибающие attack 10 мс")

    # ---- окна и их спектры ----
    wins = make_windows()
    specs = window_spectra(wins)
    report_windows(specs)

    # ---- мелодии: таблица маппинга ----
    print("\n[2] МАППИНГ ЦИФР (пентатоника A: A B C# E F#; A3 = 220 Гц)")
    pent_names = ("A", "B", "C#", "E", "F#")
    pent_oct = (0, 0, 1, 1, 1)      # B3 выше A3, но C#4/E4/F#4 — уже другая октава
    tab = []
    for d in range(10):
        semi, f = digit_note(d)
        name = f"{pent_names[d % 5]}{3 + d // 5 + pent_oct[d % 5]}"
        tab.append(f"{d}→{name}={f:.1f}")
        print(f"    d = {d}: ступень {semi:2d} от A3 → {f:7.2f} Гц ({name})")
    print("    " + " | ".join(tab))

    # ---- озвучка трёх спектров ----
    print("\n[3] ОЗВУЧЕННЫЕ СПЕКТРЫ (3 с; f_k = k·78.125 Гц)")
    for name in ("random", "chu", "saw"):
        sp = specs[name]
        y = sonify_spectrum(name, sp, dur=3.0)
        km = sp["k_max"]
        form = "cos-пары (веществ. окно)" if not sp["is_complex"] else "sin (комплексное окно)"
        band = f"k = 1…{km} → 78…{km * F0:.1f} Гц"
        write_wav(f"spectrum_{name}.wav", y,
                  f"озвученный спектр окна «{name}» (N = 64): A_k = |X_k|/max|X|, "
                  f"фазы φ_k = arg X_k, {band}, {form}")
        extra = (f"; контроль формы окна: макс. откл. {sp['check_dev_real']:.1e}"
                 if not sp["is_complex"] else "")
        print(f"    spectrum_{name}.wav: {band}, {form}; нормировка A на max|X_k| = "
              f"{sp['A_norm_peak']:.3f}; SFM = {sp['sfm']:.6f}{extra}")

    # ---- мелодия 142857 ----
    print("\n[4] МЕЛОДИЯ 142857 (нота 0.4 с, 2 прохода)")
    dig7 = period_digits(7)
    assert dig7 == "142857", dig7
    mel = melody_track([("digits", dig7), ("rest", 0.4), ("digits", dig7)], 0.4)
    write_wav("period_142857.wav", mel, "мелодия цифр периода 1/7 = 0.142857…, 2 прохода")
    print(f"    период 1/7 = {dig7}; проходы: {dig7} | {dig7}; длительность "
          f"{len(mel) / FS:.2f} с")

    # ---- периоды 13 и 17 ----
    print("\n[5] ПЕРИОДЫ 1/13 и 1/17 (нота 0.30 с)")
    d13, d17 = period_digits(13), period_digits(17)
    assert d13 == "076923" and d17 == "0588235294117647", (d13, d17)
    mel2 = melody_track([("digits", d13), ("rest", 0.6), ("digits", d17)], 0.30)
    write_wav("periods_13_17.wav", mel2, "мелодии цифр периодов 1/13 и 1/17 (пауза 0.6 с)")
    print(f"    1/13 = 0.{d13}…  ({len(d13)} цифр); 1/17 = 0.{d17}…  ({len(d17)} цифр); "
          f"длительность {len(mel2) / FS:.2f} с")
    print(f"    Миди: {d13[:3]} + {d13[3:]} = 999; "
          f"{d17[:8]} + {d17[8:]} = 99999999")

    # ---- click vs MLS ----
    print("\n[6] CLICK vs MLS")
    n_file = MLS_REPEAT * ((1 << N_MLS_BITS) - 1)       # 45045 отсч. ≈ 1.021 с
    click = np.zeros(n_file)
    click[int(round(0.1 * FS))] = 1.0                   # единичный импульс при t = 0.1 с
    write_wav("click.wav", click, "одиночный импульс 1.0 при t = 0.1 с и тишина")
    assert int(np.count_nonzero(click)) == 1
    mls = gen_mls()
    m = verify_mls(mls)
    print(f"    MLS: N = {m['n']}, баланс +1/−1 = {m['balance'][0]}/{m['balance'][1]}, "
          f"|X_k| = {m['absX1']:.9f} ≈ √4096 (макс. откл. {m['dev']:.1e}), "
          f"|X_0| = 1, r(0) = {m['r0']:.1f}, max|r(τ≠0)+1| = {m['dev_r']:.1e}, "
          f"SFM = {m['sfm']:.6f}")
    mls_audio = np.tile(mls, MLS_REPEAT)
    mls_audio *= fade(len(mls_audio), attack=0.010, release=0.010)
    write_wav("mls.wav", mls_audio, f"m-последовательность N = 4095, {MLS_REPEAT} эпох подряд")
    print(f"    click.wav и mls.wav одной длины: {n_file} отсч. = {n_file / FS:.4f} с")
    print(f"    выигрыш MLS по энергии при равном пике: 10·log10(4095) = "
          f"{10 * math.log10(4095):.2f} дБ")

    # ---- сводка файлов ----
    print("\n[7] ФАЙЛЫ (все: пик −3 dBFS, без клиппинга)")
    print("    | файл | отсч. | с | байт | пик dBFS | rms dBFS | CF | head | tail |")
    print("    |" + "---|" * 10)
    for it in SAVED:
        print(f"    | {it['name']} | {it['samples']} | {it['dur']:.4f} | {it['bytes']} | "
              f"{it['peak_dbfs']:.2f} | {it['rms_dbfs']:.2f} | {it['crest']:.3f} | "
              f"{it['head']} | {it['tail']} |")
    print("\nГотово: все проверки пройдены.")


if __name__ == "__main__":
    main()
