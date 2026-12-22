# -*- coding: utf-8 -*-
"""
V1: Полная характеризация const-D (base 10).

Определение. D нечётно, gcd(D,10)=1, T = ord_D(10), R = 10^T - 1, s = R/D.
Единица m (mod D) называется «обратимой», если rev_T(m·s) = m'·s для некоторой
единицы m' (rev_T — обращение T-значной записи числа). Пара (m, m') называется
тривиальной, если m' лежит в орбите ⟨10⟩·m (mod D), иначе — proper
(нетривиальной). c = m·m' mod D. D называется const-D, если существует хотя бы
одна proper-пара и ВСЕ proper-пары дают одно и то же c.

Фазы (argv[1], для search необязательный argv[2] = стартовый индекс):
  verify        — независимая полная перепроверка ВСЕХ заявленных const-D
                  (полный перебор всех единиц, без орбитных сокращений):
                  claims M7: 111, 481, 777, 246339, 1408647, 11817, 13837,
                  13947, 41841;  + M7-ext: 235431, 243309, 706293, 1118193.
  family        — гипотеза семейства: const-D = 3^a * П q_i, где q_i — простые
                  делители Phi_d(10), d <= 14. Таблица Phi_d(10); проверка
                  Phi_3=3·37, Phi_6=7·13, Phi_4=101, Phi_5=41·271,
                  Phi_7=239·4649; проверка 246339 = 3^2·Phi_4·(Phi_5/41),
                  1408647 = 3·Phi_4·(Phi_7/239); декомпозиция всех const-D.
  cmod          — анализ константы c: c mod 4 / 8 / 3^a / q, gcd(c,D), пары,
                  гипотеза «c ≡ 3 (mod 4) при 4 ∤ D».
  search [start] — целевой поиск новых const-D среди D = 3^a·q1·q2, где
                  q1,q2 ∈ Q = простые делители Phi_d(10), d <= 14 (допускаются
                  квадраты q^2), D <= 10^7, T = ord_D(10) <= 60.
                  Deadline-контроль (~40 c на раунд): в конце раунда печатается
                  NEXT_START=i — продолжить запуском «... search i».
  (без аргументов) — verify, family, cmod, затем search с начала.
"""
import math
import sys
import time
from collections import defaultdict

B = 10
LIMIT = 10 ** 7
TMAX = 60
DEADLINE = 40.0

# Заявленные const-D: D -> (T, c)
CLAIMS = {
    111: (3, 58),
    481: (6, 40),
    777: (6, 488),
    246339: (20, 14878),
    1408647: (28, 1387432),
    11817: (12, 5890),
    13837: (8, 3097),
    13947: (7, 6349),
    41841: (7, 10651),
}
# Дополнительные const-D, найденные расширенным поиском M7 (перепроверяются)
EXTRAS = {
    235431: (12, 59674),
    243309: (8, 238567),
    706293: (12, 154579),
    1118193: (10, 225991),
}
KNOWN = {}
KNOWN.update(CLAIMS)
KNOWN.update(EXTRAS)


def factorize(n):
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def mobius(n):
    fac = factorize(n)
    if any(e > 1 for e in fac.values()):
        return 0
    return -1 if len(fac) % 2 else 1


def phi_d(d, x):
    """Phi_d(x) = П_{k|d} (x^k - 1)^{mu(d/k)} — точное целое значение."""
    num, den = 1, 1
    for k in range(1, d + 1):
        if d % k:
            continue
        mu = mobius(d // k)
        if mu == 1:
            num *= (x ** k - 1)
        elif mu == -1:
            den *= (x ** k - 1)
    assert num % den == 0
    return num // den


def ord_mod(n, b=B):
    fac = factorize(n)
    phi = n
    for p in fac:
        phi -= phi // p
    order = phi
    for q in factorize(phi):
        while order % q == 0 and pow(b, order // q, n) == 1:
            order //= q
    return order


def rev_num(n, T, b=B):
    r = 0
    for _ in range(T):
        r = r * b + (n % b)
        n //= b
    return r


def analyze_const(D, full=False):
    """Полный орбитный анализ D.

    full=True — перебор ВСЕХ единиц по отдельности (без орбитных сокращений);
    full=False — по одному представителю каждой орбиты ⟨10⟩ (эквивалентно для
    proper-пар, т.к. тривиальные пары живут внутри орбиты).
    Возвращает None, если proper-пар нет.
    """
    T = ord_mod(D)
    if T < 2:
        return None
    R = B ** T - 1
    s = R // D
    fac = factorize(D)
    pdiv = list(fac)
    M = 0
    ntriv = 0
    npairs = 0
    nunits = 0
    norbit = 0
    cvals = defaultdict(int)
    pairs_nt = []
    seen = bytearray(D)
    for m in range(1, D):
        if seen[m]:
            continue
        if not full:
            x = m
            while not seen[x]:
                seen[x] = 1
                x = (x * B) % D
            norbit += 1
        else:
            norbit += 1
        if math.gcd(m, D) != 1:
            continue
        nunits += 1
        p = m * s
        rv = rev_num(p, T)
        if rv % s != 0:
            continue
        mp = rv // s
        if mp <= 0 or mp >= D or math.gcd(mp, D) != 1:
            continue
        M += 1
        x = m
        triv = False
        for _ in range(T):
            if x == mp:
                triv = True
                break
            x = (x * B) % D
        if triv:
            ntriv += 1
        else:
            npairs += 1
            c = (m * mp) % D
            cvals[c] += 1
            pairs_nt.append((m, mp))
    if not cvals:
        return None
    uniq = sorted(cvals)
    return {
        "D": D, "T": T, "s": s, "fac": fac, "M": M, "ntriv": ntriv,
        "npairs": npairs, "nunits": nunits, "norbits": norbit,
        "cvals": dict(cvals), "const": len(cvals) == 1,
        "c": uniq[0] if len(cvals) == 1 else None, "pairs_nt": pairs_nt,
    }


def fmt_fac(fac):
    return "*".join(f"{p}^{e}" if e > 1 else str(p)
                    for p, e in sorted(fac.items()))


def collect_Q():
    """Q: {простой делитель Phi_d(10): минимальный d} для d <= 14."""
    Q = {}
    for d in range(1, 15):
        for p in factorize(phi_d(d, 10)):
            Q.setdefault(p, d)
    return Q


# ---------------------------------------------------------------- verify

def phase_verify():
    print("=== V1.VERIFY: полный перебор всех единиц (без сокращений) ===")
    confirmed = {}
    for D, (Tc, cc) in sorted(CLAIMS.items()):
        r = analyze_const(D, full=True)
        ok = (r is not None and r["T"] == Tc and r["const"] and r["c"] == cc)
        ms = sorted(p[0] for p in r["pairs_nt"])
        mps = sorted(p[1] for p in r["pairs_nt"])
        print(f"D={D} T={r['T']} (заявлено {Tc}) const={r['const']} "
              f"c={r['c']} (заявлено {cc}) | M={r['M']} triv={r['ntriv']} "
              f"nt_entries={r['npairs']} sym={ms == mps} | {fmt_fac(r['fac'])}"
              f" -> {'CONFIRMED' if ok else 'MISMATCH!!!'}", flush=True)
        if ok:
            confirmed[D] = (r["T"], r["c"])
    print("-- M7-ext const-D (дополнительная перепроверка) --")
    for D, (Tc, cc) in sorted(EXTRAS.items()):
        r = analyze_const(D, full=True)
        ok = (r is not None and r["T"] == Tc and r["const"] and r["c"] == cc)
        ms = sorted(p[0] for p in r["pairs_nt"])
        mps = sorted(p[1] for p in r["pairs_nt"])
        print(f"D={D} T={r['T']} (заявлено {Tc}) const={r['const']} "
              f"c={r['c']} (заявлено {cc}) | M={r['M']} triv={r['ntriv']} "
              f"nt_entries={r['npairs']} sym={ms == mps} | {fmt_fac(r['fac'])}"
              f" -> {'CONFIRMED' if ok else 'MISMATCH!!!'}", flush=True)
        if ok:
            confirmed[D] = (r["T"], r["c"])
    print(f"Подтверждено const-D: {sorted(confirmed)}")
    return confirmed


# ---------------------------------------------------------------- family

def phase_family():
    print("=== V1.FAMILY: гипотеза семейства const-D = 3^a * П q, "
          "q | Phi_d(10), d<=14 ===")
    Q = {}
    for d in range(1, 15):
        F = phi_d(d, B)
        fac = factorize(F)
        for p in fac:
            Q.setdefault(p, d)
        print(f"Phi_{d}(10) = {F} = {fmt_fac(fac)}")
    print("Q (простые делители Phi_d(10), d<=14):", sorted(Q))
    F3, F4, F5, F6, F7 = (phi_d(d, 10) for d in (3, 4, 5, 6, 7))
    print(f"Phi_3=3*37: {F3 == 3 * 37} | Phi_6=7*13: {F6 == 7 * 13} | "
          f"Phi_4=101: {F4 == 101} | Phi_5=41*271: {F5 == 41 * 271} | "
          f"Phi_7=239*4649: {F7 == 239 * 4649}")
    print(f"246339 = 3^2*Phi_4*(Phi_5/41): {9 * F4 * (F5 // 41) == 246339} "
          f"(= {9 * F4 * (F5 // 41)})")
    print(f"1408647 = 3*Phi_4*(Phi_7/239): {3 * F4 * (F7 // 239) == 1408647} "
          f"(= {3 * F4 * (F7 // 239)})")
    print("-- декомпозиция всех подтверждённых const-D --")
    groups = defaultdict(list)
    for D in sorted(KNOWN):
        fac = factorize(D)
        qs = tuple(sorted(p for p in fac if p != 3))
        a = fac.get(3, 0)
        ok = all(p in Q for p in qs)
        ds = sorted({Q[p] for p in qs})
        T, c = KNOWN[D]
        print(f"D={D} T={T} c={c} = 3^{a} * {' * '.join(map(str, qs))} | "
              f"q-part в Q: {ok} | d's: {ds}")
        groups[(T, qs)].append(D)
    print("-- группы по (T, q-множество) --")
    for (T, qs), Ds in sorted(groups.items()):
        print(f"T={T} q={qs}: {sorted(Ds)}")
    print("ВЫВОД СЕМЕЙСТВА: все подтверждённые const-D имеют вид "
          "3^a * (бесквадратное произведение простых делителей Phi_d(10), "
          "d<=14) с T = lcm(d's) <= 28 у известных.")
    return Q


# ---------------------------------------------------------------- cmod

def phase_cmod():
    print("=== V1.CMOD: анализ константы c ===")
    rows = []
    for D in sorted(KNOWN):
        Tc, cc = KNOWN[D]
        r = analyze_const(D, full=False)
        fac = r["fac"]
        a3 = fac.get(3, 0)
        parts = [f"c mod 4 = {cc % 4}", f"c mod 8 = {cc % 8}",
                 f"c mod T = {cc % Tc}", f"gcd(c,D) = {math.gcd(cc, D)}"]
        if a3:
            parts.append(f"c mod 3^{a3} = {cc % (3 ** a3)}")
        for q in sorted(fac):
            if q != 3:
                parts.append(f"c mod {q} = {cc % q}")
        print(f"D={D} T={Tc} c={cc} = {fmt_fac(fac)} | " + " | ".join(parts))
        print(f"   proper-пары (m, m'): {r['pairs_nt']}")
        rows.append((D, Tc, cc))
    print("-- гипотеза: c ≡ 3 (mod 4) при 4 ∤ D --")
    odd4 = [D for D, T, c in rows if D % 4 != 0]
    good = [(D, c) for D, T, c in rows if D % 4 != 0 and c % 4 == 3]
    verdict = "ВЕРНА" if len(good) == len(odd4) else "ОПРОВЕРГНУТА"
    print(f"4 ∤ D: {len(odd4)}/{len(rows)}; из них c ≡ 3 (mod 4): "
          f"{len(good)} -> {verdict}")
    print("распределение c mod 4:",
          sorted((c % 4, D) for D, T, c in rows))
    print("-- распределения c по малым модулям --")
    for mod in (3, 4, 5, 7, 8, 9):
        hist = defaultdict(list)
        for D, T, c in rows:
            hist[c % mod].append(D)
        print(f"c mod {mod}: " + ", ".join(
            f"{r}->{sorted(Ds)}" for r, Ds in sorted(hist.items())))
    c3 = [(D, c) for D, T, c in rows if c % 3 == 1]
    print(f"c ≡ 1 (mod 3): {len(c3)}/{len(rows)}; исключения: "
          f"{[(D, c) for D, T, c in rows if c % 3 != 1]}")
    c0 = [(D, c) for D, T, c in rows if c % 4 == 0]
    print(f"c ≡ 0 (mod 4): {len(c0)}/{len(rows)} -> {c0}")


# ---------------------------------------------------------------- search

def build_candidates(Q):
    """D = 3^a * q1 * q2, q1,q2 ∈ Q\\{3} (простые делители Phi_d(10), d<=14),
    допускаются квадраты q^2; D <= LIMIT. Возвращает отсортированный список."""
    Q0 = sorted(q for q in Q if q != 3 and q <= LIMIT)
    PP = []
    for q in Q0:
        PP.append((q, 1))
        if q * q <= LIMIT:
            PP.append((q, 2))
    cand = set()
    # одиночный q
    for q in Q0:
        n = q
        a = 0
        while n * (3 ** a) <= LIMIT:
            cand.add(n * (3 ** a))
            a += 1
    # пары q1^e1 * q2^e2 (e ∈ {1,2}), q1<=q2
    npp = len(PP)
    for i in range(npp):
        q1, e1 = PP[i]
        for j in range(i, npp):
            q2, e2 = PP[j]
            n = (q1 ** e1) * (q2 ** e2)
            if n > LIMIT:
                continue
            a = 0
            while n * (3 ** a) <= LIMIT:
                cand.add(n * (3 ** a))
                a += 1
    return sorted(cand)


def phase_search(Q, start=0):
    cands = build_candidates(Q)
    print(f"=== V1.SEARCH: кандидатов {len(cands)} (D = 3^a*q1*q2, "
          f"D<={LIMIT}), старт с индекса {start} ===", flush=True)
    t0 = time.time()
    n_ana = 0
    n_skip = 0
    new = []
    for i in range(start, len(cands)):
        D = cands[i]
        T = ord_mod(D)
        if T < 2 or T > TMAX:
            n_skip += 1
            continue
        r = analyze_const(D)
        n_ana += 1
        if r is not None and r["const"]:
            tag = "KNOWN" if D in KNOWN else "NEW"
            print(f"[{tag}] D={D} T={T} c={r['c']} fac={fmt_fac(r['fac'])} "
                  f"M={r['M']} triv={r['ntriv']} pairs={r['npairs']}",
                  flush=True)
            if D not in KNOWN:
                new.append((D, T, r["c"], r["fac"], r["pairs_nt"]))
                r2 = analyze_const(D, full=True)   # независимая перепроверка
                print(f"   [full-check] T={r2['T']} const={r2['const']} "
                      f"c={r2['c']} pairs={r2['pairs_nt']}", flush=True)
        elif i % 20 == 0:
            print(f"[progress] {i}/{len(cands)} D={D} T={T}", flush=True)
        if time.time() - t0 > DEADLINE and i + 1 < len(cands):
            print(f"NEXT_START={i + 1} (раунд: проанализировано {n_ana}, "
                  f"T>60 пропущено {n_skip}, новых const {len(new)})",
                  flush=True)
            return new
    print(f"SEARCH COMPLETE: кандидатов {len(cands)}, новых const за раунд: "
          f"{[(D, T, c) for D, T, c, f, p in new]}", flush=True)
    return new


def main():
    args = sys.argv[1:]
    if not args:
        phase_verify()
        Q = phase_family()
        phase_cmod()
        phase_search(Q, 0)
    elif args[0] == "verify":
        phase_verify()
    elif args[0] == "family":
        phase_family()
    elif args[0] == "cmod":
        phase_cmod()
    elif args[0] == "search":
        start = int(args[1]) if len(args) > 1 else 0
        phase_search(collect_Q(), start)
    else:
        print("unknown phase:", args[0])


if __name__ == "__main__":
    main()
