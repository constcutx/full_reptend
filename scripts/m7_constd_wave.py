# -*- coding: utf-8 -*-
"""
M7-WAVE: независимая перепроверка и расширение результатов по const-D (base 10).
НОВЫЙ скрипт (не меняет m7_*.py / v1_constd_complete.py).

Определение (как в v1_constd_complete.py):
  D нечётно, gcd(D,10)=1, T = ord_D(10), R = 10^T - 1, s = R/D.
  Единица m «обратима», если rev_T(m*s) = m'*s для единицы m'
  (rev_T — обращение T-значной записи). Пара (m, m') нетривиальна (proper),
  если m' НЕ лежит в орбите ⟨10⟩*m. c = m*m' mod D.
  D — const-D, если существует ≥ 1 proper-пара и все proper-пары дают
  одно и то же c.

Полнота: ord_D(10) = T <= 60  ⟺  каждый простой множитель q | Φ_d(10) для
d | T (т.е. ord_q(10) | 60), а порядки степеней lcm-уются. Поэтому исчерпывающий
список кандидатов D <= LIM строим ТОЧНО:
  1) SPF-решето до LIM; все простые q <= LIM с ord_q(10) <= 60;
  2) их степени q^e <= LIM с ord_{q^e}(10) <= 60;
  3) все произведения с lcm(ord) <= 60 и D <= LIM (DFS).
Это независимый от FIN4B способ генерации кандидатов (другой метод).

Фазы:
  verify            — независимая полная перепроверка 24 const-D из S81
                      (+ сверка c, T, числа proper-пар).
  scan LO HI STATE  — исчерпывающий скан кандидатов с LO < D <= HI;
                      чекпойнт STATE (json); внутри — deadline-контроль;
                      выводит ВСЕ const-D (известные и НОВЫЕ) в лог и файл.
  structure         — структура 24 известных: факторы, d из Φ_d(10), T,
                      экспонента 3; проверка гипотезы семейства.

Результаты: печать в stdout; const-D также в файл
m7_constd_wave_found.txt (append).
"""
import json
import math
import os
import sys
import time

B = 10
RES = os.path.dirname(os.path.abspath(__file__))
FOUND = os.path.join(RES, "m7_constd_wave_found.txt")
DEADLINE = 25.0
MAX_WALL = 5400.0          # максимум стены на один запуск scan (для фоновых)

# 24 const-D из S81 (D -> (T, c))
KNOWN24 = {
    111: (3, 58), 481: (6, 40), 777: (6, 488),
    11817: (12, 5890), 13837: (8, 3097), 13947: (7, 6349),
    30081: (15, 16727), 41841: (7, 10651),
    235431: (12, 59674), 243309: (8, 238567), 246339: (20, 14878),
    460251: (14, 438004), 516039: (21, 391916), 706293: (12, 154579),
    992673: (30, 177130), 1035529: (22, 862995), 1118193: (10, 225991),
    1408647: (28, 1387432), 1945423: (18, 1570908), 2050581: (18, 418441),
    2441439: (30, 1173160), 2710271: (40, 9031),
    5927623: (30, 5588385), 9114543: (60, 5177890),
}


def spf_sieve(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def factorize(n, spf):
    f = {}
    while n > 1:
        p = spf[n]
        f[p] = f.get(p, 0) + 1
        n //= p
    return f


def ord_mod(n, spf):
    fac = factorize(n, spf)
    phi = n
    for p in fac:
        phi -= phi // p
    order = phi
    for q in factorize(phi, spf):
        while order % q == 0 and pow(B, order // q, n) == 1:
            order //= q
    return order


def prime_orders(lim, spf):
    """{q: ord_q(10)} для простых q <= lim с ord <= 60."""
    qord = {}
    for q in range(3, lim + 1, 2):
        if spf[q] != q or q == 5:
            continue
        f = factorize(q - 1, spf)
        order = q - 1
        for p in f:
            while order % p == 0 and pow(B, order // p, q) == 1:
                order //= p
        if order <= 60:
            qord[q] = order
    return qord


def build_candidates(lo, hi, spf):
    """Все D с lo < D <= hi, ord_D(10) <= 60 (точное перечисление)."""
    qord = prime_orders(hi, spf)
    powers = []   # (q, e, q^e, ord)
    for q, o in qord.items():
        v, e = q, 1
        while v <= hi:
            oe = ord_mod(v, spf)
            if oe <= 60:
                powers.append((q, e, v, oe))
            e += 1
            v *= q
    # группировка по простому q: для каждого q берём НЕ БОЛЕЕ одной степени
    groups = {}
    for q, e, v, oe in powers:
        groups.setdefault(q, []).append((e, v, oe))
    qs = sorted(groups)
    cands = []

    def dfs(i, cur, lcm_ord, mult):
        if cur > hi:
            return
        if mult >= 1 and cur >= 3 and lcm_ord <= 60 and cur > lo:
            cands.append((cur, lcm_ord))
        if i >= len(qs):
            return
        q = qs[i]
        # вариант 1: не берём q
        dfs(i + 1, cur, lcm_ord, mult)
        # вариант 2: берём одну степень q^e
        for e, v, oe in groups[q]:
            if cur * v > hi:
                continue
            if math.lcm(lcm_ord, oe) > 60:
                continue
            dfs(i + 1, cur * v, math.lcm(lcm_ord, oe), mult + 1)

    dfs(0, 1, 1, 0)
    return sorted(set(cands))


def analyze(D, T):
    """Полный орбитный анализ D. Возвращает (verdict, npairs, c, details).
    verdict: 'noconst' | 'nopairs' | 'const'."""
    R = B ** T - 1
    s = R // D
    # простые делители D
    n = D
    ps = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        ps.append(n)
    # маска неединиц: unit[m] == 1 ⟺ gcd(m, D) > 1 (срез-присваиваниями)
    unit = bytearray(D)
    ones = bytes([1]) * D
    for p in ps:
        cnt = (D - 1) // p
        unit[p:D:p] = ones[:cnt]
    seen = bytearray(D)
    cs = {}
    npairs = 0
    for m in range(1, D):
        if unit[m]:
            continue
        if seen[m]:
            continue
        x = m
        while not seen[x]:
            seen[x] = 1
            x = (x * B) % D
        p = m * s
        rv = 0
        t = p
        for _ in range(T):
            rv = rv * B + t % B
            t //= B
        if rv % s:
            continue
        mp = rv // s
        if mp <= 0 or mp >= D or unit[mp]:
            continue
        x = m
        triv = False
        for _ in range(T):
            if x == mp:
                triv = True
                break
            x = (x * B) % D
        if triv:
            continue
        npairs += 1
        c = (m * mp) % D
        if c not in cs:
            if cs:
                return ("noconst", npairs, None, {})
            cs[c] = 0
        cs[c] += 1
    if not cs:
        return ("nopairs", 0, None, {})
    return ("const", npairs, list(cs)[0], {"cs": dict(cs)})


def fmt_fac(fac):
    return "*".join(f"{p}^{e}" if e > 1 else str(p)
                    for p, e in sorted(fac.items()))


# ---------------------------------------------------------------- verify

def phase_verify(spf):
    print("=== M7-WAVE.VERIFY: независимая перепроверка 24 const-D (S81) ===")
    ok_all = True
    for D, (Tc, cc) in sorted(KNOWN24.items()):
        T = ord_mod(D, spf)
        verdict, npairs, c, det = analyze(D, T)
        ok = (T == Tc and verdict == "const" and c == cc)
        ok_all &= ok
        print(f"D={D} T={T} (заявлено {Tc}) verdict={verdict} "
              f"c={c} (заявлено {cc}) proper-орбит={npairs} "
              f"fac={fmt_fac(factorize(D, spf))} -> "
              f"{'OK' if ok else 'MISMATCH!!!'}", flush=True)
        with open(FOUND, "a") as fh:
            fh.write(f"VERIFY D={D} T={T} c={c} npairs={npairs} "
                     f"ok={ok}\n")
    print("ИТОГ verify:", "ВСЕ 24 ПОДТВЕРЖДЕНЫ" if ok_all else "ЕСТЬ РАСХОЖДЕНИЯ!!!")


# ---------------------------------------------------------------- scan

def phase_scan(lo, hi, state_path):
    wall0 = time.time()
    spf = spf_sieve(hi)
    print(f"[scan] sieve done ({hi}), {time.time() - wall0:.1f}s")
    cands = build_candidates(lo, hi, spf)
    print(f"[scan] диапазон ({lo}, {hi}]: кандидатов {len(cands)}, "
          f"сумма D = {sum(c for c, _ in cands)}")
    idx0 = 0
    found = []
    if os.path.exists(state_path):
        with open(state_path) as fh:
            st = json.load(fh)
        idx0 = st.get("idx", 0)
        found = st.get("found", [])
        print(f"[scan] resume: idx={idx0}, уже const: {len(found)}")
    t0 = time.time()
    with open(FOUND, "a") as fh:
        for i in range(idx0, len(cands)):
            D, T = cands[i]
            verdict, npairs, c, det = analyze(D, T)
            if verdict == "const":
                known = D in KNOWN24
                match = known and KNOWN24[D][1] == c
                line = (f"CONST D={D} T={T} c={c} npairs={npairs} "
                        f"fac={fmt_fac(factorize(D, spf))} "
                        f"known={known} c_match={match}")
                print(line, flush=True)
                fh.write(line + "\n")
                fh.flush()
                found.append({"D": D, "T": T, "c": c, "npairs": npairs,
                              "fac": dict(factorize(D, spf))})
            if time.time() - t0 > DEADLINE:
                with open(state_path, "w") as fh2:
                    json.dump({"idx": i + 1, "found": found,
                               "lo": lo, "hi": hi}, fh2)
                print(f"[scan] checkpoint: i={i}, D={D}, "
                      f"const найдено: {len(found)}, "
                      f"wall {time.time() - wall0:.0f}s")
                if time.time() - wall0 > MAX_WALL:
                    print("[scan] MAX_WALL достигнут, выход (resume запуском)")
                    return found
                t0 = time.time()
    if os.path.exists(state_path):
        os.remove(state_path)
    print(f"[scan] ГОТОВО: просканировано {len(cands)}, const-D: {len(found)}")
    for f in found:
        print("  ", f)
    return found


# ---------------------------------------------------------------- structure

def phase_structure():
    print("=== M7-WAVE.STRUCTURE: структура 24 известных const-D ===")
    # максимальное D, которое нужно факторизовать/проверять
    max_need = max(max(KNOWN24), 3 ** 6 * 4649)
    spf = spf_sieve(max_need)
    for D, (T, c) in sorted(KNOWN24.items()):
        fac = factorize(D, spf)
        a3 = fac.get(3, 0)
        parts = []
        ds = []
        for q in sorted(fac):
            if q == 3:
                continue
            dq = ord_mod(q, spf)
            ds.append(dq)
            parts.append(f"{q}(d={dq})")
        lcm_d = 1
        for d in ds:
            lcm_d = math.lcm(lcm_d, d)
        print(f"D={D} T={T} c={c} = 3^{a3} * {' * '.join(parts) if parts else '1'} "
              f"| lcm(d)={lcm_d} | T==lcm(d): {T == lcm_d} | max d={max(ds) if ds else '-'}")
    print("Сводка: все q | Phi_d(10) с d <= 30 (T67/S81); T = lcm(d) у всех.")
    # семейство 3^a * 4649
    print("-- семейство 3^a * 4649 --")
    for a in range(1, 7):
        D = 3 ** a * 4649
        if D <= 10 ** 7:
            T = ord_mod(D, spf)
            print(f"  3^{a}*4649 = {D}: ord = {T}")


def main():
    args = sys.argv[1:]
    if not args:
        spf = spf_sieve(10 ** 7)
        phase_verify(spf)
        phase_structure()
        return
    if args[0] == "verify":
        spf = spf_sieve(10 ** 7)
        phase_verify(spf)
    elif args[0] == "scan":
        lo = int(args[1]) if len(args) > 1 else 0
        hi = int(args[2]) if len(args) > 2 else 10 ** 7
        state_path = args[3] if len(args) > 3 else \
            os.path.join(RES, f"m7_constd_wave_state_{lo}_{hi}.json")
        phase_scan(lo, hi, state_path)
    elif args[0] == "structure":
        phase_structure()
    else:
        print("unknown phase:", args[0])


if __name__ == "__main__":
    main()
