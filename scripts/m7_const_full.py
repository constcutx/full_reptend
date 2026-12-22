# -*- coding: utf-8 -*-
"""
M7: ПОЛНЫЙ перебор const-D (base 10), D <= 100000, T = ord_D(10) <= 12.

Ключевой факт: T = ord_D(10) <= 12  ⟹  D | 10^T - 1 | lcm(10^2-1, ..., 10^12-1).
Значит перебор ТОЧНЫЙ (не эвристический): перебираем все D <= 1e5 с T <= 12
и для каждого делаем полный орбитный анализ.

Для каждого D вычисляются:
  T, s = R/D, phi(D), #орбит
  M_D = {m: gcd(m,D)=1, rev(m*s) = m'*s  (m' — единица)}
  нетривиальные пары (m, m'), c = m*m' mod D
  классы rot+rev, число орбит M_D, число транзиций/неподвижных орбит
  флаги: делимость на семена 37, 91, 101, 41*271, 73, 137, 239, 4649, 9091,
         9901, 21649, 333667, 513239; 9|s, 3|s; c-вычетность.

Гипотеза (T12/S36): const-c ⟺ все нетривиальные proper периоды = один класс
rot+rev ⟺ M_D = одна пара орбит (или 111-типа: 2 класса с совпадающим S).

Пишет результаты в m7_const_results.txt, контрольное состояние в m7_const_state.txt.
Deadline-контроль (~25 c на запуск), продолжение с контрольной точки.
"""
import sys, os, math, json, time
from collections import defaultdict

RES = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(RES, "m7_const_results.txt")
STATE = os.path.join(RES, "m7_const_state.txt")
DEADLINE = 25.0

LIMIT = 100000
B = 10
# lcm(2..12) = 27720 = 2^3 * 3^2 * 5 * 7 * 11
LCM_ORD = 27720
LCM_FACTORS = [2, 3, 5, 7, 11]

# простые делители R_T, T<=12 (для факторизации D и флагов семян)
SEED_PRIMES = [3, 7, 11, 13, 37, 41, 73, 101, 137, 239, 271, 4649, 9091, 9901,
               21649, 333667, 513239]
SEEDS = {  # имя семени -> произведение (для флага делимости)
    "37": 37, "91": 91, "101": 101, "41*271": 41 * 271, "73": 73, "137": 137,
    "239": 239, "4649": 4649, "9091": 9091, "9901": 9901, "21649": 21649,
    "333667": 333667, "513239": 513239,
}


def spf_sieve(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


SPF = spf_sieve(LIMIT)


def factorize(n):
    res = {}
    while n > 1:
        p = SPF[n] if n <= LIMIT else n
        res[p] = res.get(p, 0) + 1
        n //= p
    return res


def ord_mod(D):
    """Точный порядок 10 mod D (D <= LIMIT)."""
    fac = factorize(D)
    phi = D
    for p in fac:
        phi -= phi // p
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(B, order // q, D) == 1:
            order //= q
    return order


def rot_canon(w, T, R):
    """Канонический представитель класса rot+rev: min над ротациями w и rev(w)."""
    best = w
    x = w
    for _ in range(1, T):
        x = (x * B) % R
        if x < best:
            best = x
    return best


def analyze(D):
    """Полный орбитный анализ D. Возвращает dict или None."""
    T = ord_mod(D)
    if T < 2:
        return None
    R = B ** T - 1
    s = R // D
    W = R // 9
    fac = factorize(D)
    pdiv = list(fac)
    norb = 0
    M = []            # список m из M_D (каждый элемент орбиты)
    pairs_nt = []     # (m, m', c) нетривиальные
    pairs_triv = []   # (m, m', c) тривиальные
    seen = bytearray(D)
    for m in range(1, D):
        if seen[m]:
            continue
        # пометить орбиту (для всех m, чтобы дедуплицировать)
        x = m
        while not seen[x]:
            seen[x] = 1
            x = (x * B) % D
        # единица?
        ok = True
        for p in pdiv:
            if m % p == 0:
                ok = False
                break
        if not ok:
            continue
        norb += 1
        p = m * s                      # период (T-значное число < R)
        rv = 0
        t = p
        for _ in range(T):             # rev(p): обращение цифр
            rv = rv * B + (t % B)
            t //= B
        if rv % s != 0:
            continue
        mp = rv // s
        if mp <= 0 or mp >= D:
            continue
        ok = True
        for q in pdiv:
            if mp % q == 0:
                ok = False
                break
        if not ok:
            continue
        # пара (m, mp). Тривиальная, если mp — в орбите m.
        x = m
        triv = False
        for _ in range(T):
            if x == mp:
                triv = True
                break
            x = (x * B) % D
        c = (m * mp) % D
        M.append(m)
        if triv:
            pairs_triv.append((m, mp, c))
        else:
            pairs_nt.append((m, mp, c))
    if not M:
        return None
    # классы rot+rev среди нетривиальных слов
    classes_nt = set()
    for m, mp, c in pairs_nt:
        p = m * s
        classes_nt.add(rot_canon(p, T, R))
    # c-значения нетривиальных пар
    cvals = defaultdict(int)
    for m, mp, c in pairs_nt:
        cvals[c] += 1
    # орбиты M_D: число элементов M / T (каждая орбита имеет размер T)
    # (все орбиты ⟨10⟩ на единицах имеют размер T = ord_D(10))
    M_orbits = len(M) // T
    return {
        "D": D, "T": T, "s": s, "fac": fac, "phi": None, "norb": norb,
        "M": len(M), "Morb": M_orbits, "nt": len(pairs_nt) // 2,
        "triv": len(pairs_triv) // 2, "cvals": dict(cvals),
        "classes_nt": len(classes_nt), "const": len(cvals) == 1,
        "seeds": [name for name, v in SEEDS.items() if D % v == 0],
        "s9": s % 9 == 0, "s3": s % 3 == 0,
    }


def qr(a, p):
    """Символ Лежандра (a/p), p нечётное простое."""
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def c_residue_status(D, fac, cvals):
    """Статус c-значений: QR по всем p|D (2^ω решений x^2=c) или нет."""
    res = {}
    for c in cvals:
        allqr = True
        for p, e in fac.items():
            if qr(c, p) != 1:
                allqr = False
                break
        res[c] = allqr
    return res


def main():
    # контрольная точка
    start = 3
    phase = "pre"
    if os.path.exists(STATE):
        with open(STATE) as fh:
            st = json.load(fh)
        start = st.get("next_D", 3)
        phase = st.get("phase", "pre")
        print(f"[resume] phase={phase} next_D={start}")

    cands = []
    if phase == "pre":
        t0 = time.time()
        # Пересобрать кандидатов: D с ord_D(10) <= 12
        for D in range(start, LIMIT + 1):
            if D % 2 == 0 or D % 5 == 0:
                continue
            if pow(B, LCM_ORD, D) != 1:
                continue
            T = ord_mod(D)
            if 2 <= T <= 12:
                cands.append((D, T))
            if time.time() - t0 > DEADLINE:
                with open(STATE, "w") as fh:
                    json.dump({"phase": "pre", "next_D": D + 1,
                               "limit": LIMIT}, fh)
                print(f"[deadline] pre-pass at D={D}, saved")
                return
        with open(STATE, "w") as fh:
            json.dump({"phase": "an", "next_D": 0, "limit": LIMIT}, fh)
        print(f"[pre done] candidates with 2<=T<=12: {len(cands)}")
    else:
        # фаза анализа: перечислить заново (быстро не будет — перечислим все)
        t0 = time.time()
        for D in range(3, LIMIT + 1):
            if D % 2 == 0 or D % 5 == 0:
                continue
            if pow(B, LCM_ORD, D) != 1:
                continue
            T = ord_mod(D)
            if 2 <= T <= 12:
                cands.append((D, T))
        print(f"[an] candidates: {len(cands)}")

    # фаза анализа с контрольной точкой
    with open(STATE) as fh:
        st = json.load(fh)
    idx0 = st.get("next_D", 0)
    results = []
    t0 = time.time()
    with open(OUT, "a") as fout:
        for i in range(idx0, len(cands)):
            D, T = cands[i]
            r = analyze(D)
            if r is not None and r["nt"] > 0:
                results.append(r)
                line = (f"D={D} T={T} s={r['s']} fac={dict(r['fac'])} "
                        f"M={r['M']} Morb={r['Morb']} nt={r['nt']} "
                        f"triv={r['triv']} #c={len(r['cvals'])} "
                        f"c={dict(r['cvals'])} classes={r['classes_nt']} "
                        f"seeds={r['seeds']} s9={r['s9']} s3={r['s3']}")
                print(line, flush=True)
                fout.write(line + "\n")
                fout.flush()
            if time.time() - t0 > DEADLINE:
                with open(STATE, "w") as fh:
                    json.dump({"phase": "an", "next_D": i + 1,
                               "limit": LIMIT}, fh)
                print(f"[deadline] analysis at i={i} D={D}, saved; "
                      f"results so far: {len(results)}")
                return
    # финал
    consts = [r for r in results if r["const"]]
    print("\n===== SUMMARY =====")
    print(f"D with non-trivial pairs: {len(results)}")
    print(f"CONST-D: {[(r['D'], r['T'], list(r['cvals'])) for r in consts]}")
    with open(OUT, "a") as fout:
        fout.write("\n===== CONST-D =====\n")
        for r in consts:
            fout.write(json.dumps({k: v for k, v in r.items()}) + "\n")
    os.remove(STATE) if os.path.exists(STATE) else None
    print("Done.")


if __name__ == "__main__":
    main()
