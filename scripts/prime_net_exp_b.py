#!/usr/bin/env python3
"""prime_net_exp_b.py — эксперимент B по «сети простых» (prime_net): структура связей и симметрия.

Задачи (отчёт: math/research/PRIME_NET_EXP_B.md):
  1) симметрия при ПОЛНОМ T (Tmax=200), N=200 и N=300, B=20, L=5: все / без {2,3,5,7} /
     только sub-связи; список асимметрий;
  2) исключение «digit»-переходов (q — просто цифра периода, т.е. b > q): как меняется симметрия;
  3) «сильная» симметрия: q — простая ПОДСТРОКА периода 1/P ⇒ P — простая подстрока 1/q (доля);
  4) асимметрия «большое P → маленькое q ∈ {11,13,17,19}»: все случаи при N=300;
     связано ли с числом баз — прогон с B=30;
  5) степени вершин (исходящие/входящие), хабы, сироты;
  6) q появляется у P через factor ⇔ q | b^T−1 (для какой-то b ≤ B): доля.

Запуск:
  python3 math/research/prime_net_exp_b.py                       # все задачи 1-6
  python3 math/research/prime_net_exp_b.py --tasks 1,2           # выбранные задачи
  python3 math/research/prime_net_exp_b.py --tasks 4             # задача 4 (внутри: B=20 и B=30)
  python3 math/research/prime_net_exp_b.py > math/research/PRIME_NET_EXP_B_run.txt   # полный лог

Конфигурации зафиксированы внутри задач: N=200/300, B=20, L=5, Tmax=200;
контроли — B=30 (задача 4), Tmax=300 (задачи 1, 5).

Обозначения видов связи (см. prime_net_graph.py):
  D = digit (простая цифра периода, q < b)          f = subfactor1 (множитель цифры)
  S = sub2 (простая подстрока длины 2..L)           F = subfactor2 (множитель подстроки длины 2..L)
  R = rotfactor (множитель вращения полного периода, T ≤ 12)
  старый 'sub' = D ∪ S;  старый 'subfactor' = f ∪ F.
"""
from __future__ import annotations

import argparse
import os
import sys
from collections import Counter, defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from prime_net_graph import (  # noqa: E402
    build_graph, edges, has_nontrivial, has_sub, has_sub2, has_subfactor,
)

TRIV = {2, 3, 5, 7}
_CODE = {"digit": "D", "sub2": "S", "subfactor1": "f", "subfactor2": "F", "rotfactor": "R"}
_ORDER = ("digit", "sub2", "subfactor1", "subfactor2", "rotfactor")


def kcode(ks) -> str:
    return "".join(_CODE[k] for k in _ORDER if k in ks)


def stats(E, ref=None):
    """(n, sym, loops, asym). sym — рёбер, у которых есть обратное в ref (по умолчанию в E)."""
    E = set(E)
    R = E if ref is None else set(ref)
    n = len(E)
    loops = sum(1 for P, q in E if P == q)
    sym = sum(1 for P, q in E if (q, P) in R)
    return n, sym, loops, n - sym


def pline(name, E, ref=None, extra=""):
    n, sym, loops, asym = stats(E, ref)
    pct = 100.0 * sym / n if n else 0.0
    print(f"  {name:<40} n={n:5d}  симм={sym:5d} ({pct:5.1f}%)  асимм={asym:4d}  петель={loops:3d} {extra}")
    return n, sym, pct


def print_asym(E, ref=None, title="", indent="    ", only_q=None, code=True):
    Ed = E if isinstance(E, dict) else dict.fromkeys(E)
    keys = set(Ed)
    R = keys if ref is None else set(ref)
    asym = sorted((P, q) for (P, q) in keys if P != q and (q, P) not in R)
    if only_q is not None:
        asym = [e for e in asym if e[1] in only_q]
    byq = defaultdict(list)
    for P, q in asym:
        byq[q].append(P)
    print(f"{indent}{title}: {len(asym)} асимм. рёбер (P≠q), различных q: {len(byq)}")
    for q in sorted(byq):
        lst = sorted(byq[q])
        if code:
            print(f"{indent}  q={q:>3} (k={len(lst):2d}): " +
                  " ".join(f"{P}{{{kcode(Ed.get((P, q)) or ())}}}" for P in lst))
        else:
            print(f"{indent}  q={q:>3} (k={len(lst):2d}): " + " ".join(str(P) for P in lst))
    return asym


def asym_pairs(E, ref=None):
    E = set(E)
    R = E if ref is None else set(ref)
    return {(P, q) for (P, q) in E if P != q and (q, P) not in R}


# ============================================================================== ЗАДАЧА 1
def task1(log=None):
    print("\n" + "=" * 100)
    print("ЗАДАЧА 1. СИММЕТРИЯ ПРИ ПОЛНОМ T (Tmax=200), B=20, L=5: N=200 и N=300")
    print("=" * 100)
    for N in (200, 300):
        G = build_graph(N, 20, 5, 200)
        ps = G["primes"]
        E = edges(G)
        used = sum(len(v) for v in G["bases"].values())
        skip = sum(len(v) for v in G["skipped"].values())
        maxT = max(T for v in G["bases"].values() for _, T in v)
        print(f"\n--- N={N}: простых={len(ps)}, B=20, L=5, Tmax=200; использовано баз (P,b)={used}, "
              f"пропущено T>200: {skip}; max T использованный={maxT} ---")
        print("  (виды: D=digit S=sub2 f=subfactor1 F=subfactor2 R=rotfactor; старый sub = D∪S, "
              "старый subfactor = f∪F)")
        c = Counter()
        for k in E.values():
            c.update(k)
        print("  рёбер с видом:", dict(sorted(c.items(), key=lambda kv: _ORDER.index(kv[0]))))

        pline("ВСЕ связи (E_all)", E, E)
        pline("  без q∈{2,3,5,7} (E_notriv)", {e for e in E if e[1] not in TRIV},
              {e for e in E if e[1] not in TRIV})
        Es = {e for e in E if has_sub(E[e])}
        pline("только sub (D∪S), обратная ∈ sub", Es, Es)
        pline("только sub (D∪S), обратная ∈ E_all", Es, E)
        Es2 = {e for e in E if has_sub2(E[e])}
        pline("только sub2 (S, длина≥2), обратная ∈ sub2", Es2, Es2)
        pline("только sub2 (S), обратная ∈ E_all", Es2, E)
        Esf = {e for e in E if has_sub(E[e]) or has_subfactor(E[e])}
        pline("sub|subfactor (старый v1), обратная ∈ v1", Esf, Esf)
        Ef = {e for e in E if has_subfactor(E[e])}
        pline("только subfactor (f∪F), обратная ∈ E_all", Ef, E)
        Er = {e for e in E if "rotfactor" in E[e]}
        pline("только rotfactor (R), обратная ∈ E_all", Er, E)
        En = {e for e in E if has_nontrivial(E[e])}
        pline("без «цифровых» (S∪F∪R), обратная ∈ E_all", En, E)

        loops = sorted(P for P in ps if P in G["kinds"][P])
        print(f"  самопетли: {len(loops)} из {len(ps)}: {loops}")
        print("  виды самопетель:", dict(Counter(kcode(G["kinds"][P][P]) for P in loops)))
        print("  асимметрии по q:", dict(Counter(q for _, q in asym_pairs(E)).most_common()))
        print_asym(E, E, "АСИММЕТРИИ (все, P→q без обратной)")

    # контроль: «абсолютно полный T» для N=300 (Tmax=300)
    print("\n--- Контроль «абсолютно полный T»: N=300, Tmax=300 (T ≤ P−1 ≤ 298 всегда) ---")
    G = build_graph(300, 20, 5, 300)
    E = edges(G)
    skip = sum(len(v) for v in G["skipped"].values())
    print(f"  пропущено T>Tmax: {skip}; рёбер: {len(E)}")
    pline("ВСЕ связи (E_all), Tmax=300", E, E)
    pline("  без q∈{2,3,5,7}", {e for e in E if e[1] not in TRIV}, {e for e in E if e[1] not in TRIV})
    Es = {e for e in E if has_sub(E[e])}
    pline("только sub (D∪S), обратная ∈ sub", Es, Es)
    a = asym_pairs({e for e in E if e[1] not in TRIV})
    print(f"  асимметрий (без q∈{{2,3,5,7}}) при Tmax=300: {len(a)}")


# ============================================================================== ЗАДАЧА 2
def task2(log=None):
    print("\n" + "=" * 100)
    print("ЗАДАЧА 2. ИСКЛЮЧЕНИЕ «DIGIT»-ПЕРЕХОДОВ (q — цифра периода, b > q)")
    print("=" * 100)
    for N in (200, 300):
        G = build_graph(N, 20, 5, 200)
        E = edges(G)
        print(f"\n--- N={N}, B=20, L=5, Tmax=200 ---")
        E_len1 = {e for e in E if E[e] <= {"digit", "subfactor1"}}      # только цифровое объяснение
        E_mix = {e for e in E if (E[e] & {"digit", "subfactor1"}) and e not in E_len1}
        E_nolen1 = set(E) - E_len1
        E_dig = {e for e in E if "digit" in E[e]}
        E_nodig = set(E) - E_dig
        pline("ВСЕ связи", E, E)
        pline("  с видом digit (D)", E_dig, E_dig)
        pline("  с видом digit (D), обратная ∈ E_all", E_dig, E)
        pline("  БЕЗ вида digit — обратная ∈ без digit", E_nodig, E_nodig)
        pline("  БЕЗ вида digit — обратная ∈ E_all", E_nodig, E)
        pline("  из них ЧИСТО цифровые (только D/f)", E_len1, E_len1)
        pline("  смешанные (есть и D/f, и иное)", E_mix, E_mix)
        pline("БЕЗ цифровых (E_nolen1) — обратная ∈ E_nolen1", E_nolen1, E_nolen1)
        pline("БЕЗ цифровых (E_nolen1) — обратная ∈ E_all", E_nolen1, E)
        E_S = {e for e in E if "sub2" in E[e]}
        pline("только sub2 (S) — обратная ∈ S", E_S, E_S)
        E_SF = {e for e in E if ("sub2" in E[e] or "subfactor2" in E[e])}
        pline("sub2|subfactor2 — обратная ∈ то же", E_SF, E_SF)
        E_SFR = {e for e in E if has_nontrivial(E[e])}
        pline("S|F|R (нет подстрок длины 1) — обр. ∈ то же", E_SFR, E_SFR)
        # сколько асимметрий было «чисто цифровыми»
        a_all = asym_pairs(E)
        a_len1 = asym_pairs({e: E[e] for e in E_len1}) & a_all
        print(f"  асимметрий всего: {len(a_all)}; из них «чисто цифровых»: {len(a_len1)} "
              f"({100.0*len(a_len1)/max(1,len(a_all)):.1f}%)")
        a_no = asym_pairs(E_nolen1)
        print(f"  асимметрий без цифровых: {len(a_no)}")
        cq = Counter(q for _, q in a_no)
        print("  оставшиеся асимметрии по q (топ-15):", cq.most_common(15))
        a_rev_digit = {(P, q) for (P, q) in E_nolen1 if (q, P) in E and (q, P) not in E_nolen1}
        print(f"  из них: обратная есть, но ТОЛЬКО цифровая: {len(a_rev_digit)}")


# ============================================================================== ЗАДАЧА 3
def task3(log=None):
    print("\n" + "=" * 100)
    print("ЗАДАЧА 3. «СИЛЬНАЯ» СИММЕТРИЯ sub → sub: q — простая подстрока 1/P ⇒ P — простая подстрока 1/q?")
    print("=" * 100)
    for N in (200, 300):
        G = build_graph(N, 20, 5, 200)
        E = edges(G)
        print(f"\n--- N={N}, B=20, L=5, Tmax=200 ---")
        S = {e for e in E if has_sub(E[e])}          # sub = D ∪ S  (простая подстрока длины 1..L)
        S2 = {e for e in E if has_sub2(E[e])}        # только длина ≥ 2
        for name, X, Xrev in (("sub (любая длина 1..L)", S, S),
                              ("sub2 (длина ≥ 2)", S2, S2)):
            n = len(X)
            s_self = sum(1 for (P, q) in X if (q, P) in Xrev)
            s_all = sum(1 for (P, q) in X if (q, P) in E)
            print(f"  {name:<30} n={n:5d}; обратная sub: {s_self:5d} ({100.0*s_self/max(1,n):5.1f}%); "
                  f"обратная любая: {s_all:5d} ({100.0*s_all/max(1,n):5.1f}%)")
        n = len(S2)
        s_rev_sub = sum(1 for (P, q) in S2 if (q, P) in S)
        print(f"  sub2 → обратная sub (любой длины): {s_rev_sub}/{n} ({100.0*s_rev_sub/max(1,n):5.1f}%)")
        for name, X in (("sub, q∉{2,3,5,7}", {e for e in S if e[1] not in TRIV}),
                        ("sub2, q∉{2,3,5,7}", {e for e in S2 if e[1] not in TRIV})):
            n = len(X)
            s_self = sum(1 for (P, q) in X if (q, P) in X)
            print(f"  {name:<30} n={n:5d}; обратная sub: {s_self:5d} ({100.0*s_self/max(1,n):5.1f}%)")
        bad = sorted((P, q) for (P, q) in S2 if (q, P) not in S2)
        print(f"  НАРУШЕНИЯ sub2→sub2: {len(bad)}; по q:", Counter(q for _, q in bad).most_common(12))
        print("    примеры (P→q, виды):", " ".join(f"{P}→{q}{{{kcode(E[(P,q)])}}}" for P, q in bad[:25]))
        rev_other = sum(1 for (P, q) in bad if (q, P) in E)
        print(f"    из них обратная связь есть (другого вида): {rev_other} "
              f"({100.0*rev_other/max(1,len(bad)):.1f}%)")


# ============================================================================== ЗАДАЧА 4
def cand_stats(G, P):
    """Сколько кандидатов-подстрок и баз у вершины P (для оценки «размера поиска»)."""
    from primes_closure import period_digits
    L = G["params"]["L"]
    nb = 0
    vals = set()
    for b, T in G["bases"][P]:
        d = period_digits(P, b)
        for i in range(T):
            if d[i] == 0:
                continue
            n = 0
            for j in range(i, min(T, i + L)):
                n = n * b + d[j]
                nb += 1
                vals.add(n)
    return len(G["bases"][P]), sum(T for _, T in G["bases"][P]), nb, len(vals)


def task4(log=None):
    print("\n" + "=" * 100)
    print("ЗАДАЧА 4. АСИММЕТРИЯ «БОЛЬШОЕ P → МАЛЕНЬКОЕ q ∈ {11,13,17,19}» (N=300); прогон B=30")
    print("=" * 100)
    SMALL = [11, 13, 17, 19]
    G = build_graph(300, 20, 5, 200)
    G30 = build_graph(300, 30, 5, 200)
    ps = G["primes"]
    E = edges(G)
    E30 = edges(G30)
    print("\n[A] B=20, N=300: ресурсы малых вершин и их связи")
    print("  q   баз  ΣT  кандидатов  различных  исх.степень  вх.степень  самопетля")
    for q in SMALL:
        nb_, sumT, ncand, ndist = cand_stats(G, q)
        outd = len(G["kinds"][q])
        ind = sum(1 for P in ps if q in G["kinds"][P])
        print(f"  {q:>3} {nb_:4d} {sumT:4d} {ncand:10d} {ndist:10d} {outd:10d} {ind:10d}   {q in G['kinds'][q]}")
    nbas = {P: len(G["bases"][P]) for P in ps}
    print(f"\n  Число использованных баз по всем P: min={min(nbas.values())}, max={max(nbas.values())}; "
          f"P с <19 базами: {sorted((P, k) for P, k in nbas.items() if k < 19)}")
    for q in SMALL:
        print(f"  q={q}: пропущено баз из-за T>Tmax: {len(G['skipped'][q])}; "
              f"max T(q,b)={max(T for _, T in G['bases'][q])}")

    print("\n[B] B=20, N=300: все случаи P > 19 → q, где НЕТ обратной q → P")
    tot = 0
    for q in SMALL:
        asym = sorted(P for (P, qq) in E if qq == q and P > 19 and (q, P) not in E)
        tot += len(asym)
        allin = sorted(P for (P, qq) in E if qq == q and P > 19)
        kind_d = sum(1 for P in asym if "digit" in E[(P, q)])
        pure_d = sum(1 for P in asym if E[(P, q)] <= {"digit", "subfactor1"})
        n_sub = sum(1 for P in asym if ("sub2" in E[(P, q)]))
        print(f"\n  q={q}: всего P>19 с P→q: {len(allin)}; асимм. (q→P нет): {len(asym)}; "
              f"среди них digit: {kind_d}, только-цифровые: {pure_d}, sub2: {n_sub}")
        print("    списком: " + " ".join(f"{P}{{{kcode(E[(P, q)])}}}" for P in asym))
    print(f"\n  ИТОГО асимметрий «P>19 → q∈{{11,13,17,19}}»: {tot}")
    tot_edges = sum(1 for (P, q) in E if q in SMALL and P > 19)
    print(f"  всего рёбер P>19 → q∈{{11,13,17,19}}: {tot_edges} "
          f"({100.0*tot/max(1,tot_edges):.1f}% асимметричны)")

    print("\n[C] Прогон B=30 (N=300, L=5, Tmax=200)")
    print("  q   баз  ΣT  кандидатов  различных  исх.степень  вх.степень  (B=20 → B=30)")
    for q in SMALL:
        nb_, sumT, ncand, ndist = cand_stats(G30, q)
        print(f"  {q:>3} {nb_:4d} {sumT:4d} {ncand:10d} {ndist:10d} {len(G30['kinds'][q]):10d} "
              f"{sum(1 for P in ps if q in G30['kinds'][P]):10d}   "
              f"({len(G['kinds'][q])}→{len(G30['kinds'][q])}, "
              f"{sum(1 for P in ps if q in G['kinds'][P])}→{sum(1 for P in ps if q in G30['kinds'][P])})")
    print("\n  Все случаи P>19 → q (B=30), где НЕТ обратной:")
    tot30 = 0
    fixed = 0
    for q in SMALL:
        asym20 = {P for (P, qq) in E if qq == q and P > 19 and (q, P) not in E}
        asym30 = sorted(P for (P, qq) in E30 if qq == q and P > 19 and (q, P) not in E30)
        tot30 += len(asym30)
        fix = sorted(asym20 - set(asym30))
        fixed += len(fix)
        print(f"  q={q}: B=20: {len(asym20)} → B=30: {len(asym30)}; исчезло: {fix}")
        print("    B=30 списком: " + " ".join(f"{P}{{{kcode(E30[(P, q)])}}}" for P in asym30))
    print(f"  ИТОГО B=30: {tot30} (было {tot}); исправлено {fixed}")
    n30 = len(E30)
    s30 = sum(1 for (P, q) in E30 if (q, P) in E30)
    s20 = sum(1 for (P, q) in E if (q, P) in E)
    print(f"\n  Общая симметрия B=30: E={n30}, симм.={s30} ({100.0*s30/n30:.1f}%); "
          f"B=20: E={len(E)}, симм.={s20} ({100.0*s20/len(E):.1f}%)")
    newdig = Counter()
    for (P, q), k in E30.items():
        if q not in E.get((P, q), set()) and "digit" in k:
            newdig[q] += 1
    print("  новые рёбра-цифры при B=30 по q (топ-10):", newdig.most_common(10))


# ============================================================================== ЗАДАЧА 5
def task5(log=None):
    print("\n" + "=" * 100)
    print("ЗАДАЧА 5. СТЕПЕНИ ВЕРШИН (исходящие/входящие), ХАБЫ, СИРОТЫ")
    print("=" * 100)
    for N, Tmax in ((200, 200), (300, 200), (300, 300)):
        G = build_graph(N, 20, 5, Tmax)
        ps = G["primes"]
        E = edges(G)
        outd = {P: 0 for P in ps}
        ind = {P: 0 for P in ps}
        for (P, q) in E:
            outd[P] += 1
            ind[q] += 1
        print(f"\n--- N={N}, B=20, L=5, Tmax={Tmax}: вершин {len(ps)}, рёбер {len(E)} ---")
        ovals = sorted(outd.values())
        ivals = sorted(ind.values())
        print(f"  исх.степень: min={ovals[0]} median={ovals[len(ovals)//2]} max={ovals[-1]} сумма={sum(ovals)}")
        print(f"  вх.степень : min={ivals[0]} median={ivals[len(ivals)//2]} max={ivals[-1]} сумма={sum(ivals)}")
        print("  топ-12 по ИСХОДЯЩИМ:", sorted(outd.items(), key=lambda kv: (-kv[1], kv[0]))[:12])
        print("  min-12 по ИСХОДЯЩИМ:", sorted(outd.items(), key=lambda kv: (kv[1], kv[0]))[:12])
        print(f"  вершин с исх.степенью = |ps| ({len(ps)}): "
              f"{sum(1 for P in ps if outd[P] == len(ps))}; с вх.степенью = |ps|: "
              f"{sum(1 for P in ps if ind[P] == len(ps))}")
        print("  топ-12 по ВХОДЯЩИМ:", sorted(ind.items(), key=lambda kv: (-kv[1], kv[0]))[:12])
        print("  топ-12 по СУММЕ   :", sorted(((P, ind[P] + outd[P]) for P in ps),
                                             key=lambda kv: (-kv[1], kv[0]))[:12])
        hist = Counter()
        for v in ovals:
            hist[min(v // 10 * 10, 50)] += 1
        print("  гистограмма исх.степени (корзины по 10):", {k: hist[k] for k in sorted(hist)})
        print("  гистограмма вх.степени (корзины по 5):",
              {k: v for k, v in sorted(Counter(min(x // 5 * 5, 40) for x in ivals).items())})
        orphans = sorted(P for P in ps if outd[P] == 0 and ind[P] == 0)
        out0 = sorted(P for P in ps if outd[P] == 0)
        in0 = sorted(P for P in ps if ind[P] == 0)
        print(f"  СИРОТЫ (степень 0): {len(orphans)}: {orphans}")
        print(f"  без исходящих (out=0): {len(out0)}: {out0}")
        print(f"  без входящих (in=0)  : {len(in0)}: {in0}")
        loops = sorted(P for P in ps if P in G["kinds"][P])
        print(f"  самопетли: {loops}")
        print("  вершин с 0 баз (все T>Tmax):",
              sorted(P for P in ps if not G["bases"][P]))
        if N == 300 and Tmax == 200:
            print("  исх.степень для P>200:", {P: outd[P] for P in ps if P > 200})
        mo = sum(ovals) / len(ovals)
        mi = sum(ivals) / len(ivals)
        cov = sum((outd[P] - mo) * (ind[P] - mi) for P in ps) / len(ps)
        so = (sum((outd[P] - mo) ** 2 for P in ps) / len(ps)) ** 0.5
        si = (sum((ind[P] - mi) ** 2 for P in ps) / len(ps)) ** 0.5
        print(f"  корреляция Пирсона out~in: {cov / (so * si):+.3f}")


# ============================================================================== ЗАДАЧА 6
def task6(log=None):
    print("\n" + "=" * 100)
    print("ЗАДАЧА 6. q появляется у P через factor  ⇔  q | b^T − 1 (для какой-то b ≤ B)?")
    print("=" * 100)
    G = build_graph(300, 20, 5, 200)
    ps = G["primes"]
    E = edges(G)
    F = {}
    for (P, q), k in E.items():
        if ("subfactor1" in k) or ("subfactor2" in k) or ("rotfactor" in k):
            F[(P, q)] = k
    D = {}
    for P in ps:
        for (b, T) in G["bases"][P]:
            for q in ps:
                if pow(b, T, q) == 1:
                    if (P, q) not in D or T < D[(P, q)]:
                        D[(P, q)] = T
    selfpairs = {(P, q) for (P, q) in D if P == q}
    D_ns = set(D) - selfpairs
    F_ns = {e for e in F if e[0] != e[1]}
    print(f"\nвершин {len(ps)}; рёбер-факторов F (subfactor|rotfactor): {len(F)} "
          f"(вкл. самопетли {len(F)-len(F_ns)}); пар D (q | b^T−1): {len(D)} (из них q=P: {len(selfpairs)})")
    print("\n[A] F ⇒ D  и  D ⇒ F  (q ≠ P)")
    inter = set(F_ns) & D_ns
    print(f"  |F|={len(F_ns)}, |D|={len(D_ns)}, |F∩D|={len(inter)}")
    print(f"  F ⇒ D: {len(inter)}/{len(F_ns)} = {100.0*len(inter)/len(F_ns):.2f}%")
    print(f"  D ⇒ F: {len(inter)}/{len(D_ns)} = {100.0*len(inter)/len(D_ns):.2f}%")
    print(f"  F\\D (фактор есть, а q∤b^T−1 ни для какой b): {len(set(F_ns)-D_ns)}")
    print(f"  D\\F (q|b^T−1, но фактора нет): {len(set(D_ns)-F_ns)}")

    print("\n[B] разложение F по видам")
    for name, pred in (
            ("rotfactor (R)", lambda k: "rotfactor" in k),
            ("subfactor1 (f, множитель цифры)", lambda k: "subfactor1" in k),
            ("subfactor2 (F, множитель подстроки ≥2)", lambda k: "subfactor2" in k),
            ("subfactor (f∪F)", lambda k: ("subfactor1" in k) or ("subfactor2" in k)),
    ):
        X = {e for e, k in F.items() if pred(k) and e[0] != e[1]}
        if not X:
            print(f"  {name:<42} n=0")
            continue
        inD = len(X & D_ns)
        print(f"  {name:<42} n={len(X):5d}; из них q|b^T−1: {inD:5d} ({100.0*inD/len(X):5.2f}%)")

    print("\n[C] что даёт D\\F: это множители ВРАЩЕНИЙ с T > 12 (обрезка rotfactor)?")
    miss = sorted(set(D_ns) - F_ns)
    wit = {}
    for (P, q) in miss:
        best = None
        for (b, T) in G["bases"][P]:
            if pow(b, T, q) == 1:
                if best is None or T < best[1]:
                    best = (b, T)
        wit[(P, q)] = best
    le12 = sum(1 for v in wit.values() if v[1] <= 12)
    gt12 = sum(1 for v in wit.values() if v[1] > 12)
    print(f"  |D\\F|={len(miss)}; свидетеля с T≤12: {le12}; все свидетели T>12: {gt12}")
    ok = 0
    for (P, q), (b, T) in wit.items():
        M = (b ** T - 1) // P
        if M % q == 0:
            ok += 1
    print(f"  проверка: q | M=(b^T−1)/P для свидетеля (b,T): {ok}/{len(miss)} "
          f"({100.0*ok/max(1,len(miss)):.1f}%) — т.е. q действительно множитель вращения M")
    Fstar = set(F_ns) | set(miss)
    print(f"  F* = F ∪ D\\F (= вращения при всех T ≤ Tmax): |F*|={len(Fstar)}; "
          f"D ⊆ F*: {len(D_ns & Fstar)}/{len(D_ns)} = 100% (по построению); F*\\D = {len(Fstar - D_ns)}")

    print("\n[C2] rotfactor ⊄ D (почему): q делит МНОЖИТЕЛЬ вращения r_i = b^i mod P, а не M=(b^T−1)/P")
    from primes_closure import period_digits
    R_not_D = sorted(e for e, k in F.items() if ("rotfactor" in k) and e not in D and e[0] != e[1])
    print(f"  |rotfactor \\ D| = {len(R_not_D)} (q≠P)")
    ok_r = 0
    bad_r = []
    for (P, q) in R_not_D:
        found = False
        for (b, T) in G["bases"][P]:
            if T > G["params"]["rot_tmax"]:
                continue
            d = period_digits(P, b)
            M = (b ** T - 1) // P
            for i in range(T):
                n = 0
                for kk in range(T):
                    n = n * b + d[(i + kk) % T]
                if n % q == 0:
                    r = n // M                      # множитель вращения
                    if n % M == 0 and r % q == 0:
                        found = True
                        break
            if found:
                break
        ok_r += found
        if not found:
            bad_r.append((P, q))
    print(f"  из них q | r_i (множитель вращения) подтверждено: {ok_r}/{len(R_not_D)} "
          f"({100.0*ok_r/max(1,len(R_not_D)):.1f}%)")
    if bad_r:
        print("  не объяснено:", bad_r[:20])
    # rotfactor ∩ D: q | M
    R_in_D = [e for e, k in F.items() if ("rotfactor" in k) and e in D and e[0] != e[1]]
    print(f"  |rotfactor ∩ D| = {len(R_in_D)} (q | M — множитель самого числа периода (b^T−1)/P)")

    print("\n[D] F\\D — примеры (фактор есть, q ∤ b^T−1 ни при какой b ≤ B)")
    fmd = sorted(set(F_ns) - D_ns)
    print(f"  всего {len(fmd)}; по видам: ", Counter(kcode(F[e]) for e in fmd).most_common(10))
    print("  примеры:", " ".join(f"{P}→{q}{{{kcode(F[(P,q)])}}}" for P, q in fmd[:30]))
    print("  по q (топ-15):", Counter(q for _, q in fmd).most_common(15))
    print("  есть ли среди них subfactor1/f (множители цифр)?",
          sum(1 for e in fmd if "subfactor1" in F[e]))

    print("\n[E] Самопетли D (q=P): P | b^T−1 всегда (T=ord_P(b)); а фактор P у P есть?")
    sf = sorted(P for (P, q) in F if P == q)
    print(f"  q=P в F: {len(sf)}: {sf}")


# ============================================================================== main
def main():
    ap = argparse.ArgumentParser(description="PRIME_NET_EXP_B: задачи 1-6 (конфигурации заданы внутри задач)")
    ap.add_argument("--tasks", default="all")
    args = ap.parse_args()

    tasks = args.tasks
    if tasks == "all":
        tasks = "1,2,3,4,5,6"
    ts = set(t.strip() for t in tasks.split(","))

    print("#" * 100)
    print("# PRIME_NET_EXP_B — структура связей и симметрия «сети простых»")
    print("#   базовые конфигурации задач: N=200/300, B=20, L=5, Tmax=200 (контроль: B=30, Tmax=300; см. задачу)")
    print("#" * 100)

    if "1" in ts:
        task1()
    if "2" in ts:
        task2()
    if "3" in ts:
        task3()
    if "4" in ts:
        task4()
    if "5" in ts:
        task5()
    if "6" in ts:
        task6()


if __name__ == "__main__":
    main()
