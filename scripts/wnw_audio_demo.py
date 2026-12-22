#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A2 (WnW, §8 «Applications»): аудио-демонстрация пробных сигналов.

Сравнение пяти сигналов-«зондов» для измерения передаточной функции:
  1. delta — единичный импульс (δ), длина N = 2^12 = 4096;
  2. mls   — m-последовательность (MLS) длины N = 4095 = 2^12 − 1, ±1;
  3. noise — белый гауссов шум, N = 4096 (seed фиксирован);
  4. chirp — линейный чирп cos(φ_n), мгновенная частота π·n/(N−1): 0 → π, N = 4096;
  5. tone  — тон (синус на биновой частоте k0 = N/8), N = 4096;
  + tone_offbin — контроль: тот же тон при небиновой частоте k0 = 512.5.

Метрики (соглашение статьи wn1_draft.tex §2.4: SFM/PSLR/PTM по k ≠ 0):
  |X_k|       — амплитудный спектр (FFT): mean/min/max по k = 1..N−1;
  SFM         — спектральная плоскостность: GM/AM мощности P_k = |X_k|², k ≠ 0;
                P_k, считающиеся нулевыми (< 1e-12·max P), дают SFM := 0;
  r(0)        — круговая автокорреляция при сдвиге 0: r(0) = Σ x² = E (энергия);
  PSLR        — пик/боковой лепесток: max_{τ≠0}|r(τ)| / r(0);
  PTM         — max|X_k| / mean|X_k|, k ≠ 0;
  огибающая   — min|x|, max|x|; пик-фактор CF = max|x| / rms (rms = √(E/N)).

MLS: LFSR с примитивным полиномом x^12 + x^6 + x^4 + x + 1 (отводы 0,1,4,6);
свойства (проверяются в коде): период 4095, баланс 2048/2047, круговая АКФ
(N, −1, −1, ...), |X_k| = √(N+1) = 64 при k ≠ 0, |X_0| = 1.

Демо-wav (16 бит, 44.1 кГц, моно, 8 повторов эпохи подряд) пишутся в
ath/research/audio_out/ для всех пяти сигналов; единый масштаб 0.88/max|x|
сохраняет относительные амплитуды эксперимента (пики нормированы так, что
самый «громкий» сэмпл = 0.88 полной шкалы).

Только numpy + stdlib (wave).  Запуск:  python3 ath/research/wnw_audio_demo.py
"""
from pathlib import Path
import wave

import numpy as np

N = 4096            # длина эпохи для delta/noise/chirp/tone
N_MLS = 4095        # 2^12 - 1
FS = 44100          # частота дискретизации демо-wav
SEED = 20260913     # фиксированный seed шума
TONE_BIN = N // 8   # биновый тон: f0 = 512*44100/4096 = 5512.5 Гц
TONE_BIN_OFF = 512.5
REPEAT = 8          # повторов эпохи в демо-wav
ZERO_TOL = 1e-12    # относительный порог «нулевого» бина


# ---------------------------------------------------------------- сигналы ---
def gen_delta(n=N):
    """Единичный импульс: x[0]=1, остальное 0."""
    x = np.zeros(n)
    x[0] = 1.0
    return x


def gen_mls(nbits=12, mask=0b01010011):
    """m-последовательность длины 2^nbits − 1, значения ±1.

    LFSR: состояние сдвигается вправо, бит обратной связи (XOR по маске)
    вставляется сверху.  mask = биты 0,1,4,6 ↔ x^12 + x^6 + x^4 + x + 1
    (примитивный полином; проверено: x^4095 ≡ 1 mod p, p неприводим).
    Выходной бит: state & 1; отображение {0,1} → {+1,−1}.
    """
    m = (1 << nbits) - 1
    state = 1
    bits = np.empty(m, dtype=np.int8)
    for i in range(m):
        bits[i] = state & 1
        par = bin(state & mask).count("1") & 1
        state = (state >> 1) | (par << (nbits - 1))
    return 1.0 - 2.0 * bits


def gen_noise(n=N, seed=SEED):
    """Белый гауссов шум, σ = 1 (энергия ≈ N, пик ≈ 3.5σ)."""
    rng = np.random.default_rng(seed)
    return rng.standard_normal(n)


def gen_chirp(n=N):
    """Линейный чирп: мгновенная частота ω_n = π·n/(N−1), т.е. 0 → π.
    Фаза: φ_n = π·n(n−1)/(2(N−1))  (квадратичная; ω_n = φ_{n+1}−φ_n)."""
    t = np.arange(n)
    phase = np.pi * t * (t - 1.0) / (2.0 * (n - 1))
    return np.cos(phase)


def gen_tone(n=N, k0=TONE_BIN):
    """Тон: cos(2π·k0·n/N).  k0 целое → биновый (точные нули спектра)."""
    t = np.arange(n)
    return np.cos(2.0 * np.pi * k0 * t / n)


# ---------------------------------------------------------------- метрики ---
def metrics(x):
    """Полный набор метрик §2.4 статьи + огибающая/пик-фактор."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    X = np.fft.fft(x)
    absX = np.abs(X)
    P = absX ** 2
    # --- спектр (k = 1..N−1) ---
    a1 = absX[1:]
    P1 = P[1:]
    pmax = P1.max()
    zeros = P1 < (ZERO_TOL * pmax)
    nz = int(zeros.sum())
    if nz:
        sfm = 0.0
    else:
        sfm = float(np.exp(np.mean(np.log(P1))) / np.mean(P1))
    ptm = float(a1.max() / a1.mean()) if nz == 0 else float(a1.max() / a1.mean())
    # --- круговая АКФ: r(m) = Σ_n x_n x_{n+m mod N} = ifft(|X|²) ---
    r = np.fft.ifft(P).real
    r0 = float(r[0])
    sidelobe = np.abs(r[1:])
    pslr = float(sidelobe.max() / r0)
    rms = float(np.sqrt(np.mean(x ** 2)))
    return dict(
        n=n, energy=r0, rms=rms, xmin=float(np.abs(x).min()), xmax=float(np.abs(x).max()),
        crest=float(np.abs(x).max() / rms),
        absX_mean=float(a1.mean()), absX_min=float(a1.min()), absX_max=float(a1.max()),
        sfm=sfm, ptm=ptm, n_zeros=nz, r0=r0, sidelobe=float(sidelobe.max()), pslr=pslr,
    )


def aperiodic_mls_note(x):
    """Справка: апериодическая (линейная) АКФ одного периода MLS.
    Используется дополнение нулями до 2N; возвращает максимум |АКФ| при τ≠0
    и его отношение к r(0) = E."""
    n = len(x)
    nfft = 1 << int(np.ceil(np.log2(2 * n - 1)))
    A = np.fft.fft(x, nfft)
    ac = np.fft.ifft(A * np.conj(A)).real
    lags = np.concatenate([ac[1:n], ac[nfft - (n - 1):]])
    return float(np.abs(lags).max()), float(np.abs(lags).max() / ac[0])


def verify(sigs, mets):
    """Самопроверки ключевых аналитических свойств (raise при провале)."""
    checks = []
    # 1) Parseval: Σ|X|² = N·Σx² для каждого сигнала
    for name, x in sigs.items():
        X = np.fft.fft(x)
        lhs = np.sum(np.abs(X) ** 2)
        rhs = len(x) * np.sum(np.asarray(x, float) ** 2)
        assert abs(lhs - rhs) < 1e-6 * rhs, name
        checks.append(f"Parseval[{name}] ok (отн. нев. < 1e-6)")
    # 2) delta: |X_k| = 1, боковые лепестки АКФ = 0
    xd = sigs["delta"]
    assert np.allclose(np.abs(np.fft.fft(xd)) ** 2, 1.0, atol=1e-12)
    assert mets["delta"]["sidelobe"] < 1e-12
    checks.append("delta: |X_k| ≡ 1, r(τ≠0) ≡ 0 ok")
    # 3) MLS: баланс, период (все состояния), АКФ (N,−1), |X_k|=64
    b = (1.0 - sigs["mls"]) / 2.0
    assert int(b.sum()) == 2048, "MLS: дисбаланс"
    st, seen = 1, set()
    for _ in range(N_MLS):
        assert st not in seen, "MLS: период < 4095"
        seen.add(st)
        st = (st >> 1) | ((bin(st & 0b01010011).count("1") & 1) << 11)
    assert st == 1 and len(seen) == N_MLS, "MLS: период != 4095"
    Xm = np.fft.fft(sigs["mls"])
    assert np.allclose(np.abs(Xm[1:]), np.sqrt(N_MLS + 1), atol=1e-9)
    assert abs(abs(Xm[0]) - 1.0) < 1e-9
    r = np.fft.ifft(np.abs(Xm) ** 2).real
    assert np.allclose(np.abs(r[1:]), 1.0, atol=1e-9)
    checks.append("MLS: баланс 2048/2047, период 4095, PACF (4095,−1), |X_k|=64 ok")
    # 4) tone: точные нули спектра, PSLR = 1
    t = mets["tone"]
    assert t["n_zeros"] == N - 3, "tone: число нулей"
    assert abs(t["pslr"] - 1.0) < 1e-9, "tone: PSLR"
    checks.append("tone: 4093 нулевых бина k≠0, PSLR = 1 ok")
    return checks


# ------------------------------------------------------------------- wav ----
def write_wav(path, x, scale, fs=FS, repeat=REPEAT):
    y = np.tile(np.asarray(x, dtype=float), repeat) * scale
    data = np.clip(np.round(y * 32767.0), -32767.0, 32767.0).astype("<i2")
    with wave.open(str(path), "wb") as w:
        w.setnchannels(1)
        w.setsampwidth(2)
        w.setframerate(fs)
        w.writeframes(data.tobytes())
    # контроль чтением: число кадров совпадает
    with wave.open(str(path), "rb") as w:
        assert w.getnframes() == repeat * len(x), path
    return data.size


def fmt_row(m, name):
    dbp = lambda v: 10 * np.log10(v) if v > 0 else float("-inf")   # мощности
    dba = lambda v: 20 * np.log10(v) if v > 0 else float("-inf")   # амплитуды (и АКФ)
    return ("| {name} | {n} | {E:.4g} | {rms:.4g} | {xmin:.3g} | {xmax:.4g} | "
            "{crest:.3f} | {crestdb:.2f} | {amean:.4g} | {amin:.4g} | {amax:.4g} | "
            "{sfm:.4g} | {sfmdb:.2f} | {ptm:.3f} | {r0:.6g} | {side:.4g} | "
            "{pslr:.4g} | {pslrdb:.2f} | {nz} |").format(
        name=name, n=m["n"], E=m["energy"], rms=m["rms"], xmin=m["xmin"], xmax=m["xmax"],
        crest=m["crest"], crestdb=20 * np.log10(m["crest"]),
        amean=m["absX_mean"], amin=m["absX_min"], amax=m["absX_max"],
        sfm=m["sfm"], sfmdb=dbp(m["sfm"]), ptm=m["ptm"], r0=m["r0"],
        side=m["sidelobe"], pslr=m["pslr"], pslrdb=dba(m["pslr"]), nz=m["n_zeros"])


def main():
    sigs = {
        "delta": gen_delta(),
        "mls": gen_mls(),
        "noise": gen_noise(),
        "chirp": gen_chirp(),
        "tone": gen_tone(),
        "tone_offbin": gen_tone(k0=TONE_BIN_OFF),
    }
    mets = {name: metrics(x) for name, x in sigs.items()}

    print("=" * 100)
    print("A2: аудио-демонстрация δ / MLS / шум / чирп / тон  (N=4096; MLS=4095)")
    print("=" * 100)
    print("\n--- проверки аналитических свойств ---")
    for c in verify(sigs, mets):
        print("  [ok]", c)

    hdr_t = ("| сигнал | N | E=Σx² | rms | min\\|x\\| | max\\|x\\| | CF | CF, дБ | "
             "mean\\|X\\| | min\\|X\\| | max\\|X\\| | SFM | SFM, дБ | PTM | r(0) | "
             "бок.леп. | PSLR | PSLR, дБ | нулей |")
    print("\n--- таблица метрик (k = 1..N−1; нули < 1e-12·max P) ---")
    print(hdr_t)
    print("|" + "---|" * 19)
    for name in ["delta", "mls", "noise", "chirp", "tone", "tone_offbin"]:
        print(fmt_row(mets[name], name))

    ml = mets["mls"]
    dl = mets["delta"]
    print("\n--- ключевые числа для §8 ---")
    print(f"  MLS: |X_k| = {ml['absX_max']:.12g} (k≠0, точно √4096), PTM={ml['ptm']}, "
          f"PSLR = 1/4095 = {ml['pslr']:.6e} ({20*np.log10(ml['pslr']):.2f} дБ)")
    print(f"  delta: |X_k| ≡ 1, PSLR = {dl['pslr']:.3g}, CF = {dl['crest']:.1f} "
          f"({20*np.log10(dl['crest']):.2f} дБ)")
    print(f"  уровень плоского спектра: δ = 1, MLS = {ml['absX_max']:.1f} = √(N+1); "
          f"отношение = {ml['absX_max']/dl['absX_max']:.1f} → "
          f"{20*np.log10(ml['absX_max']/dl['absX_max']):.2f} дБ (то же, что выигрыш по энергии)")
    print(f"  энергия при равном пике: δ -> E=1;  MLS -> E={ml['energy']:.1f};  "
          f"выигрыш MLS = {10*np.log10(ml['energy']):.2f} дБ")
    print(f"  суммарная энергия всех сигналов (пик=1): "
          f"δ={mets['delta']['energy']:.0f}, MLS={ml['energy']:.0f}, "
          f"шум={mets['noise']['energy']:.0f}, чирп={mets['chirp']['energy']:.0f}, "
          f"тон={mets['tone']['energy']:.0f}")

    a_sl, a_rel = aperiodic_mls_note(sigs["mls"])
    print(f"\n  [справка] апериодическая АКФ одного периода MLS: max|АКФ|(τ≠0) = {a_sl:.2f}, "
          f"отн. = {a_rel:.4e} ({20*np.log10(a_rel):.2f} дБ) — сравнить с круговой PSLR")

    # ---- демо-wav ----
    outdir = Path(__file__).resolve().parent / "audio_out"
    outdir.mkdir(exist_ok=True)
    xmax_all = max(np.abs(x).max() for x in sigs.values() if x is not sigs["tone_offbin"])
    scale = 0.88 / xmax_all
    print(f"\n--- демо-wav: 16 бит, {FS} Гц, моно, {REPEAT} повторов эпохи; "
          f"единый масштаб {scale:.6f} (0.88/max|x|={xmax_all:.4g}) ---")
    for name in ["delta", "mls", "noise", "chirp", "tone"]:
        fname = f"wnw_demo_{name}.wav"
        nbytes = write_wav(outdir / fname, sigs[name], scale)
        dur = REPEAT * len(sigs[name]) / FS
        print(f"  {fname}: {REPEAT}×{len(sigs[name])} отсч. = {dur*1000:.0f} мс, "
              f"{nbytes*2} Б, пик {np.abs(np.tile(sigs[name], REPEAT)*scale).max():.3f} FS")
    print("\nГотово.")


if __name__ == "__main__":
    main()
