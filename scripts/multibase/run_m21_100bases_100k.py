#!/usr/bin/env python3
"""
M21: расширенный мультибазовый расчёт — 100 баз (2..101) x LIMIT=100000.

Сессия 13 дала: 16 баз (2..17) до 10^5 (ath/research/multibase/), 50 баз
(2..51) до 10^5 (ath/research/multibaseperiods_b*.txt), 100 баз до 10^3
(multibase/limit1000/). Здесь — расширение до 100 баз x 10^5.

- чекпойнты: база пропускается, если periods_b{b}.txt валиден (9592 строки,
  первая "2 ...", последняя "99991 ...", все ключи = простые)
- deadline-контроль: лимит на фазу вычислений (DEADLINE_S), ETA, прогресс
  в m21_progress.txt
- повторное использование: b=2..17 из multibase/; b=18..51 из ath/research/
  multibaseperiods_b*.txt (копируются в multibase/); b=52..101 — новый расчёт
- артефакты: periods_b{b}.txt (b=2..101), intersections_100bases_full.txt,
  m21_report.txt, m21_progress.txt

Алгоритм period — тот же, что в multibase_periods.py (ord_P(b), 0 при
gcd(b,P)>1), но факторизация P-1 предвычисляется один раз (та же математика).
"""
import math
import os
import shutil
import time
from collections import Counter
from fractions import Fraction

try:
    import gmpy2
    HAVE_GMP = True
    _gcd = lambda a, b: int(gmpy2.gcd(a, b))
    GMP_VER = str(gmpy2.version())
except ImportError:
    HAVE_GMP = False
    _gcd = math.gcd
    GMP_VER = "n/a (math.gcd)"

LIMIT = 100000
BASES = list(range(2, 102))
HERE = os.path.dirname(os.path.abspath(__file__))          # ath/research/multibase
RESEARCH = os.path.dirname(HERE)                            # ath/research
NP_EXPECT = 9592
DEADLINE_S = 120.0                                          # лимит фазы вычислений

# FR-счётчики сессии 13 для сверки (16 баз из summary.txt, 50 баз из RESULTS_MULTIBASE.md)
KNOWN_FR = {
    2: 3601, 3: 3627, 4: 0, 5: 3792, 6: 3585, 7: 3608, 8: 2157, 9: 0,
    10: 3617, 11: 3636, 12: 3637, 13: 3637, 14: 3599, 15: 3609, 16: 0,
    17: 3615, 20: 3815, 27: 2184, 32: 2831,
}

# Формула A1: delta(b) = F_b * A  (A — константа Артина)
A1_F = {
    2: Fraction(1), 5: Fraction(20, 19), 8: Fraction(3, 5),
    13: Fraction(156, 155), 17: Fraction(272, 271), 21: Fraction(204, 205),
    27: Fraction(3, 5), 32: Fraction(15, 19),
    4: Fraction(0), 9: Fraction(0), 16: Fraction(0), 25: Fraction(0),
    36: Fraction(0), 49: Fraction(0), 64: Fraction(0), 81: Fraction(0),
    100: Fraction(0),
}


def sieve(n):
    s = bytearray(b'\x01') * (n + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:n + 1:i] = b'\x00' * (((n - i * i) // i) + 1)
    return [i for i in range(n + 1) if s[i]]


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def valid_periods_file(path, primes):
    if not os.path.isfile(path):
        return False
    try:
        with open(path) as f:
            lines = f.readlines()
    except OSError:
        return False
    if len(lines) != NP_EXPECT:
        return False
    if not lines[0].startswith("2 ") or not lines[-1].startswith("99991 "):
        return False
    keys = set()
    for ln in lines:
        p, _ = ln.split()
        keys.add(int(p))
    return keys == set(primes)


def load_periods(path):
    per = {}
    with open(path) as f:
        for ln in f:
            p, t = ln.split()
            per[int(p)] = int(t)
    return per


def compute_base(b, primes, phifac):
    """ord_P(b) для всех простых P <= LIMIT; 0 если gcd(b,P)>1."""
    per = {}
    for P in primes:
        if _gcd(P, b) != 1:
            per[P] = 0
            continue
        order = P - 1
        for q in phifac[P]:
            while order % q == 0 and pow(b, order // q, P) == 1:
                order //= q
        per[P] = order
    return per


def now():
    return time.strftime("%H:%M:%S")


def main():
    t0 = time.perf_counter()
    log = []
    out = []
    out.append(f"=== M21: 100 баз (2..101) x LIMIT={LIMIT} ===")
    out.append(f"start {now()} | gmpy2={GMP_VER} | deadline {DEADLINE_S:.0f} s")

    # ---------- решето ----------
    primes = sieve(LIMIT)
    assert len(primes) == NP_EXPECT, f"{len(primes)} != {NP_EXPECT}"
    t_sieve = time.perf_counter()
    out.append(f"простых <= {LIMIT}: {len(primes)} | решето {t_sieve - t0:.3f} с")

    phifac = {P: list(factorize(P - 1)) for P in primes}
    t_prep = time.perf_counter()
    out.append(f"факторизация P-1: {t_prep - t_sieve:.3f} с")

    # ---------- фаза 1: периоды по базам (чекпойнты + deadline) ----------
    results = {}
    status = {}
    times_per_base = {}
    computed = copied = reused = 0
    prog_path = os.path.join(HERE, "m21_progress.txt")
    with open(prog_path, "w") as pf:
        pf.write(f"M21 progress | start {now()}\n")

    for b in BASES:
        # deadline-контроль: останавливаемся на границе базы, файлы уже сохранены
        elapsed = time.perf_counter() - t0
        if elapsed > DEADLINE_S and results.get(b) is None:
            out.append(f"DEADLINE {DEADLINE_S:.0f} s достигнут на базе b={b} — останавливаем фазу 1")
            break

        target = os.path.join(HERE, f"periods_b{b}.txt")
        src = os.path.join(RESEARCH, f"multibaseperiods_b{b}.txt")
        t_b = time.perf_counter()
        if valid_periods_file(target, primes):
            per = load_periods(target)
            st = "reuse"
            reused += 1
        elif b <= 51 and valid_periods_file(src, primes):
            shutil.copyfile(src, target)
            per = load_periods(target)
            st = "copy-s13"
            copied += 1
        else:
            per = compute_base(b, primes, phifac)
            with open(target, "w") as f:
                for P in primes:
                    f.write(f"{P} {per[P]}\n")
            st = "compute"
            computed += 1
        results[b] = per
        status[b] = st
        times_per_base[b] = time.perf_counter() - t_b

        # ETA
        done = [k for k in BASES if k in results]
        avg = sum(times_per_base.values()) / len(times_per_base)
        remaining = len(BASES) - len(done)
        eta = avg * remaining
        elapsed = time.perf_counter() - t0
        msg = (f"{now()} b={b:>3} [{st:>9}] {times_per_base[b]:.3f} с | "
               f"elapsed {elapsed:.1f} с | ETA {eta:.1f} с | "
               f"computed={computed} copied={copied} reused={reused}")
        print(msg, flush=True)
        log.append(msg)
        with open(prog_path, "a") as pf:
            pf.write(msg + "\n")

    t_phase1 = time.perf_counter()
    n_done = len(results)
    out.append(f"фаза 1: {n_done}/100 баз | computed={computed} copied={copied} "
               f"reused={reused} | {t_phase1 - t_prep:.3f} с")

    # ---------- фаза 2: FR-множества ----------
    fr = {}
    for b in BASES:
        if b not in results:
            continue
        fr[b] = {P for P, T in results[b].items() if T == P - 1 and P >= 7}
    t_fr = time.perf_counter()

    # сверка с сессией 13
    mism = [(b, KNOWN_FR[b], len(fr[b])) for b in KNOWN_FR if b in fr and len(fr[b]) != KNOWN_FR[b]]
    if mism:
        out.append("ВНИМАНИЕ! расхождения с сессией 13: " + str(mism))
    else:
        out.append(f"сверка с сессией 13 ({len(KNOWN_FR)} известных FR-счётчиков): OK")

    # ---------- A = константа Артина (по простым <= LIMIT) ----------
    A = 1.0
    for P in primes:
        A *= 1.0 - 1.0 / (P * (P - 1))
    out.append(f"константа Артина A = {A:.12f} (хвост > {LIMIT} даёт "
               f"{0.37395581361920228805 - A:.2e})")

    # ---------- фаза 3: таблица FR + проверка A1 ----------
    out.append("")
    out.append(f"{'b':>3} {'#FR':>5} {'доля':>7} {'F_b(A1)':>9} {'ожид.F_b*A*N':>12} "
               f"{'откл.,sig':>10}  статус")
    npr = len(primes)
    for b in BASES:
        if b not in fr:
            out.append(f"{b:>3}   нет данных (deadline)")
            continue
        c = len(fr[b])
        share = c / npr
        fb = A1_F.get(b)
        if fb is not None:
            exp = float(fb) * A * npr
            if exp > 0:
                sig = (c - exp) / math.sqrt(exp)
                out.append(f"{b:>3} {c:>5} {share:>7.4f} {str(fb):>9} {exp:>12.1f} "
                           f"{sig:>+10.2f}  {'OK' if abs(sig) < 3 else 'РАСХОЖДЕНИЕ'}")
            else:
                st = "OK (0)" if c == 0 else "РАСХОЖДЕНИЕ"
                out.append(f"{b:>3} {c:>5} {share:>7.4f} {str(fb):>9} {exp:>12.1f} "
                           f"{'':>10}  {st}")
        else:
            out.append(f"{b:>3} {c:>5} {share:>7.4f} {'':>9} {'':>12} {'':>10}  "
                       f"{status.get(b, '')}")
    out.append("")
    out.append("A1-сводка: 5->20A/19, 13->156A/155, 17->272A/271, 21->204A/205, "
               "8/27->3A/5, 32->15A/19, квадраты->0")
    bad = []
    for b, fb in A1_F.items():
        if b not in fr:
            continue
        exp = float(fb) * A * npr
        if exp > 0:
            sig = (len(fr[b]) - exp) / math.sqrt(exp)
            if abs(sig) >= 3:
                bad.append((b, sig))
        else:
            if len(fr[b]) != 0:
                bad.append((b, len(fr[b])))
    out.append(f"A1 ВЕРДИКТ: {'ПОДТВЕРЖДЕНА' if not bad else 'нарушения: ' + str(bad)}")

    # ---------- фаза 4: матрица пересечений 100x100 ----------
    out.append("")
    mtx_path = os.path.join(HERE, "intersections_100bases_full.txt")
    with open(mtx_path, "w") as f:
        f.write("b1\\b2 " + " ".join(map(str, BASES)) + "\n")
        for b1 in BASES:
            row = []
            for b2 in BASES:
                row.append(len(fr[b1] & fr[b2]) if b1 in fr and b2 in fr else 0)
            f.write(f"{b1} " + " ".join(map(str, row)) + "\n")
    out.append(f"матрица пересечений 100x100 -> {mtx_path}")

    # симметричность
    mat = {}
    for b1 in BASES:
        mat[b1] = [len(fr[b1] & fr[b2]) for b2 in BASES]
    sym_ok = all(mat[b1][i] == mat[BASES[i]][BASES.index(b1)]
                 for b1 in BASES for i in range(len(BASES)))
    out.append(f"симметричность матрицы: {'OK' if sym_ok else 'НАРУШЕНА'}")

    # пересечения с base 10 (аномалии b=40, 90 из сессии 12/13)
    out.append("")
    out.append("|FR[b] ∩ FR[10]| по базам (FR[10] = %d):" % len(fr[10]))
    for b in BASES:
        if b in fr:
            out.append(f"  b={b:>3}: {len(fr[b] & fr[10])}")

    # топ-10 пар пересечений (b1<b2)
    pairs = []
    for i, b1 in enumerate(BASES):
        for b2 in BASES[i + 1:]:
            if b1 in fr and b2 in fr:
                pairs.append((len(fr[b1] & fr[b2]), b1, b2))
    pairs.sort(reverse=True)
    out.append("")
    out.append("топ-10 пар баз по |FR ∩ FR|:")
    for cnt, b1, b2 in pairs[:10]:
        out.append(f"  ({b1},{b2}): {cnt}")

    # ---------- фаза 5: чемпионы по числу баз ----------
    cnt = Counter()
    for b in BASES:
        if b in fr:
            for P in fr[b]:
                cnt[P] += 1
    maxc = max(cnt.values()) if cnt else 0
    champs = sorted(P for P, c in cnt.items() if c == maxc)
    top20 = sorted(cnt.items(), key=lambda kv: -kv[1])[:20]
    hist = Counter(cnt.values())
    out.append("")
    out.append(f"гистограмма: число баз, в которых P full reptend (из {n_done}):")
    out.append("   " + ", ".join(f"{k} баз: {hist[k]} простых" for k in sorted(hist)))
    out.append(f"ЧЕМПИОНЫ (максимум {maxc} баз): {champs}")
    out.append("топ-20:")
    for P, c in top20:
        out.append(f"  P={P} (P-1={P - 1}): full reptend в {c} базах из {n_done}")
    if 10343 in cnt:
        out.append(f"проверка V15.4: P=10343 -> {cnt[10343]} баз (ожидалось ~63 по V15.4)")

    # ---------- итоги ----------
    t_end = time.perf_counter()
    out.append("")
    out.append(f"ВРЕМЯ: решето {t_sieve - t0:.3f} с | факторизация {t_prep - t_sieve:.3f} с | "
               f"периоды {t_phase1 - t_prep:.3f} с ({n_done} баз) | FR+матрица "
               f"{t_end - t_fr:.3f} с | ИТОГО {t_end - t0:.3f} с")
    tb = sorted(times_per_base.values())
    out.append(f"время на базу: среднее {sum(tb) / len(tb):.3f} с, "
               f"мин {tb[0]:.3f} с, макс {tb[-1]:.3f} с")

    report = "\n".join(out)
    print("\n" + "=" * 70)
    print(report)
    with open(os.path.join(HERE, "m21_report.txt"), "w") as f:
        f.write(report + "\n")
    with open(prog_path, "a") as pf:
        pf.write(report + "\n")
    print("\nАртефакты: periods_b*.txt (2..101), intersections_100bases_full.txt, "
          "m21_report.txt, m21_progress.txt")


if __name__ == "__main__":
    main()
