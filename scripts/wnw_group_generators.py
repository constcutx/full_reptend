#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""W2-G1. Группы перестановок на 256 точках, порождённые «оконными» операциями.

Операции (перестановки множества {0..255} = значения байта):
    X1  : x -> x xor 1              (сдвиг по GF(2)^8 на вектор 1)
    X55 : x -> x xor 0x55           (контроль)
    A1  : x -> (x + 1) mod 256      (одометр; 256-цикл)
    R1  : x -> rol1(x)              (циклический сдвиг битов влево, порядок 8)
    R4  : x -> rol4(x)              (== SW, перестановка полубайтов; порядок 2)
    SW  : x -> swap nibbles         (проверяется, что SW == R4)
    NOT : x -> 255 - x              (== x xor 0xFF)
    REV : x -> bit-reversal (8 бит)

Что считается:
  1) порядки подгрупп для наборов генераторов: {X1,A1}, {X1,R1}, {A1,R1},
     {X1,A1,R1}, {X1,A1,R1,NOT,REV}, {A1,REV}, {X1,REV}, {R1,NOT}
     (+ контроли {X55,A1}, {X55,R1}, доп. {A1,R4}, {X1,R4});
     малые группы — полным перечислением (точный порядок),
     большие — своя рандомизированная реализация Шрайера–Симса.
     Для перестановочных групп всегда гарантировано claimed <= |G|; если
     claimed достигает 256! (максимума для S_256), это строгий сертификат
     |G| = 256!.
  2) орбита точки 0, транзитивность, 2-транзитивность (точный BFS по парам).
  3) проверка {X1,A1,R1} на лежание в AGL(8,2): аффинность генераторов
     (тест h(u)+h(v)+h(u xor v) = 0) + сравнение порядка с
     |AGL(8,2)| = 2^8·|GL(8,2)|.
  4) сертификат S_256 по теореме Джордана: 2-транзитивность + явный p-цикл
     (p <= 253, простое) => A_256 <= G; нечётный элемент (A1, 256-цикл) =>
     G = S_256.
  5) сверки с sympy (порядки, тайминги) и самотесты S–S на малых N.

Запуск:
    python3 ath/research/wnw_group_generators.py --mode selftest
    python3 ath/research/wnw_group_generators.py --mode probe
    python3 ath/research/wnw_group_generators.py --mode main
    python3 ath/research/wnw_group_generators.py --mode main --sets "A1,R1"
"""

from __future__ import annotations

import argparse
import itertools
import math
import random
import signal
import sys
import time
from collections import Counter, deque

N = 256
ID = bytes(range(N))
FACT256 = math.factorial(256)

# --------------------------------------------------------------------------
# 0. Утилиты перестановок (bytes длины 256, композиция через bytes.translate)
# --------------------------------------------------------------------------

def compose(p: bytes, q: bytes) -> bytes:
    """(p o q)(x) = p[q[x]] — на C через q.translate(p)."""
    return q.translate(p)


def inverse(p: bytes) -> bytes:
    t = bytearray(N)
    for i, v in enumerate(p):
        t[v] = i
    return bytes(t)


def perm_power(p: bytes, k: int) -> bytes:
    r = ID
    base = p
    while k:
        if k & 1:
            r = compose(r, base)
        base = compose(base, base)
        k >>= 1
    return r


def cycles_of(p: bytes) -> list:
    seen = bytearray(N)
    out = []
    for i in range(N):
        if not seen[i]:
            l = 0
            j = i
            while not seen[j]:
                seen[j] = 1
                j = p[j]
                l += 1
            out.append(l)
    return out


def perm_order(p: bytes) -> int:
    o = 1
    for l in cycles_of(p):
        o = o * l // math.gcd(o, l)
    return o


def sign_of(p: bytes) -> int:
    c = len(cycles_of(p))
    return -1 if (N - c) % 2 else 1


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def cycle_type_str(p: bytes, maxlen: int = 6) -> str:
    c = [l for l in cycles_of(p) if l > 1]
    c.sort(reverse=True)
    s = ",".join(str(x) for x in c[:maxlen])
    if len(c) > maxlen:
        s += ",..."
    return f"[{s}] ({len(c)} нетрив. циклов)" if c else "[id]"


def approx_str(n: int) -> str:
    s = str(n)
    if len(s) <= 28:
        return f"{n}"
    return f"≈{s[0]}.{s[1:7]}e{len(s) - 1} ({len(s)} цифр)"


# --------------------------------------------------------------------------
# 1. Генераторы (N = 256)
# --------------------------------------------------------------------------

def make_generators() -> dict:
    g = {}
    g["X1"] = bytes(x ^ 1 for x in range(N))
    g["X55"] = bytes(x ^ 0x55 for x in range(N))
    g["X0F"] = bytes(x ^ 0x0F for x in range(N))
    g["A1"] = bytes((x + 1) & 0xFF for x in range(N))
    g["R1"] = bytes(((x << 1) | (x >> 7)) & 0xFF for x in range(N))
    g["R4"] = bytes(((x << 4) | (x >> 4)) & 0xFF for x in range(N))
    g["SW"] = bytes(((x & 0x0F) << 4) | ((x >> 4) & 0x0F) for x in range(N))
    g["NOT"] = bytes(0xFF - x for x in range(N))
    g["REV"] = bytes(int(format(x, "08b")[::-1], 2) for x in range(N))
    return g


# --------------------------------------------------------------------------
# 2. Орбиты, транзитивность, пары
# --------------------------------------------------------------------------

def orbit_of_point(gens, b=0) -> list:
    seen = bytearray(N)
    seen[b] = 1
    stack = [b]
    while stack:
        x = stack.pop()
        for g in gens:
            y = g[x]
            if not seen[y]:
                seen[y] = 1
                stack.append(y)
    return [i for i in range(N) if seen[i]]


def pair_orbit_size(gens) -> tuple:
    """Размер орбиты упорядоченной пары (0,1); 256*255 => 2-транзитивность."""
    seen = bytearray(N * N)
    seen[1] = 1
    stack = [1]
    cnt = 1
    total = N * (N - 1)
    while stack:
        p = stack.pop()
        a = p >> 8
        b = p & 255
        for g in gens:
            q = (g[a] << 8) | g[b]
            if not seen[q]:
                seen[q] = 1
                cnt += 1
                stack.append(q)
    return cnt, total


def pair_orbits_rank(gens) -> int:
    """Число орбит на упорядоченных парах (rank) через DSU."""
    parent = list(range(N * N))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a in range(N):
        for b in range(N):
            if a == b:
                continue
            p = (a << 8) | b
            for g in gens:
                q = (g[a] << 8) | g[b]
                ra, rb = find(p), find(q)
                if ra != rb:
                    parent[ra] = rb
    roots = set()
    for a in range(N):
        for b in range(N):
            if a != b:
                roots.add(find((a << 8) | b))
    return len(roots)


# --------------------------------------------------------------------------
# 3. Аффинность
# --------------------------------------------------------------------------

def is_gf2_affine(g: bytes) -> bool:
    """g(x) = M x + b над GF(2)^8? Проверка h(u)+h(v)+h(u xor v)=h(0)."""
    b0 = g[0]
    for v in (1, 2, 4, 8, 16, 32, 64, 128):
        gv = g[v] ^ b0
        for u in range(N):
            if g[u ^ v] ^ b0 != (g[u] ^ b0) ^ gv:
                return False
    return True


def gl_agl_orders() -> tuple:
    gl = 1
    for i in range(8):
        gl *= (256 - (1 << i))
    return gl, 256 * gl


# --------------------------------------------------------------------------
# 4. Рандомизированный Шрайер–Симс (своя реализация)
# --------------------------------------------------------------------------

def random_word(rng: random.Random, gens, invs, length: int) -> bytes:
    w = ID
    k = len(gens)
    for _ in range(length):
        j = rng.randrange(k)
        s = gens[j] if rng.getrandbits(1) else invs[j]
        w = w.translate(s)          # s o w
    return w


class Chain:
    """Инкрементальный рандомизированный Шрайер–Симс.

    Уровень k: base[k]; lgens[k] — генераторы, впервые добавленные на уровне k
    (фиксируют base[0..k-1], двигают base[k]); glist[k] — все сильные
    генераторы, фиксирующие base[0..k-1] (lgens[j], j >= k); orbits[k] — орбита
    base[k] под glist[k] с трансверсалями; applied[k] — сколько генераторов из
    glist[k] уже «впитано».

    Гарантия: claimed_order = prod |orbits[k]| <= |H| <= |G|, где H — группа,
    порождённая всеми добавленными генераторами (каждый из них — элемент G).
    """

    def __init__(self, gens):
        self.gens = list(gens)
        self.base = []
        self.lgens = []
        self.glist = []
        self.orbits = []
        self.applied = []
        self.additions = 0
        self.index_ops = 0

    # --- внутреннее ---
    def _close(self, k):
        orb = self.orbits[k]
        gl = self.glist[k]
        ap = self.applied[k]
        if ap >= len(gl):
            return
        nq = deque()
        for s in gl[ap:]:
            for x in list(orb):
                y = s[x]
                if y not in orb:
                    u = compose(s, orb[x][0])
                    orb[y] = (u, inverse(u))
                    nq.append(y)
        self.applied[k] = len(gl)
        while nq:
            z = nq.popleft()
            uz = orb[z][0]
            for s in gl:
                y = s[z]
                if y not in orb:
                    u = compose(s, uz)
                    orb[y] = (u, inverse(u))
                    nq.append(y)

    # --- внешнее ---
    def sift(self, g: bytes):
        """Возвращает (остаток, уровень) — остаток не прошёл уровень."""
        for i, b in enumerate(self.base):
            x = g[b]
            t = self.orbits[i].get(x)
            if t is None:
                return g, i
            g = g.translate(t[1])       # u^{-1} o g
        return g, None

    def add(self, g: bytes) -> bool:
        rem, i = self.sift(g)
        if rem == ID:
            return False
        if i is None:
            p = 0
            while rem[p] == p:
                p += 1
            self.base.append(p)
            self.lgens.append([])
            self.glist.append([])
            self.orbits.append({p: (ID, ID)})
            self.applied.append(0)
            i = len(self.base) - 1
        self.lgens[i].append(rem)
        for k in range(i + 1):
            self.glist[k].append(rem)
            self._close(k)
        self.additions += 1
        return True

    def order(self) -> int:
        o = 1
        for orb in self.orbits:
            o *= len(orb)
        return o

    def orbit_sizes(self) -> list:
        return [len(orb) for orb in self.orbits]


def run_chain(gens, rng, wlen=200, stall=3000, verify=200, maxtries=400000,
              tmax=900.0, verbose=False):
    ch = Chain(gens)
    invs = [inverse(g) for g in gens]
    t0 = time.time()
    for g in gens:
        ch.add(g)
    tries = 0
    stall_count = 0
    verif_bad = 0
    while tries < maxtries and time.time() - t0 < tmax:
        w = random_word(rng, gens, invs, wlen)
        tries += 1
        if ch.add(w):
            stall_count = 0
        else:
            stall_count += 1
            if stall_count >= stall:
                verif_bad = 0
                for _ in range(verify):
                    w2 = random_word(rng, gens, invs, wlen)
                    if ch.sift(w2)[0] != ID:
                        verif_bad += 1
                        ch.add(w2)
                if verif_bad == 0:
                    break
                stall_count = 0
    gens_ok = all(ch.sift(g)[0] == ID for g in gens)
    return ch, {
        "tries": tries,
        "seconds": time.time() - t0,
        "verif_bad": verif_bad,
        "gens_sift_ok": gens_ok,
    }


# --------------------------------------------------------------------------
# 5. Полное перечисление (для групп малого порядка)
# --------------------------------------------------------------------------

def enumerate_group(gens, cap=120000):
    seen = {ID}
    stack = [ID]
    while stack:
        g = stack.pop()
        for s in gens:
            h = compose(s, g)
            if h not in seen:
                if len(seen) >= cap:
                    return None
                seen.add(h)
                stack.append(h)
    return seen


def order_histogram(elems) -> Counter:
    cnt = Counter()
    for g in elems:
        cnt[perm_order(g)] += 1
    return cnt


def stab_orbits(elems, pt=0):
    stab = [g for g in elems if g[pt] == pt]
    seen = bytearray(N)
    seen[pt] = 1
    comps = []
    for x in range(N):
        if seen[x]:
            continue
        comp = [x]
        seen[x] = 1
        st = [x]
        while st:
            y = st.pop()
            for g in stab:
                z = g[y]
                if not seen[z]:
                    seen[z] = 1
                    comp.append(z)
                    st.append(z)
        comps.append(comp)
    return comps, len(stab)


def is_block(gens, B) -> bool:
    Bset = set(B)
    for g in gens:
        img = {g[x] for x in B}
        if img == Bset:
            continue
        if img & Bset:
            return False
    return True


PARTITION_CANDIDATES = [
    ("пары {x, x^1}", [0, 1]),
    ("пары {x, x^0x0F}", [0, 0x0F]),
    ("пары {x, x^128}", [0, 128]),
    ("пары {x, 255-x}", [0, 255]),
    ("классы {x, x+128 mod 256}", [0, 128]),
    ("V4 {0,0x55,0xAA,0xFF}", [0, 0x55, 0xAA, 0xFF]),
    ("V4 {0,0x0F,0xF0,0xFF}", [0, 0x0F, 0xF0, 0xFF]),
    ("классы по старшему полубайту (V = младший ниббл)", list(range(16))),
    ("классы по младшему полубайту (V = старший ниббл)",
     [0, 16, 32, 48, 64, 80, 96, 112, 128, 144, 160, 176, 192, 208, 224, 240]),
    ("V4 {0,1,128,129}", [0, 1, 128, 129]),
]


def preserves_partition(gens, V) -> bool:
    """Сохраняет ли группа разбиение на классы x xor V (V — подгруппа)?

    Достаточно проверить генераторы: инвариантность разбиения замкнута
    относительно композиции (в отличие от «блочности» одного множества).
    """
    for g in gens:
        for x in range(N):
            img = tuple(sorted(g[x ^ v] for v in V))
            tgt = tuple(sorted(g[x] ^ v for v in V))
            if img != tgt:
                return False
    return True


def preserved_partitions(gens) -> list:
    return [nm for nm, V in PARTITION_CANDIDATES if preserves_partition(gens, V)]


def find_min_block(gens, elems, pt=0, max_orbit_union=3, max_subsets=6000):
    """Минимальный блок, содержащий pt (перебор подмножеств орбит стабилизатора)."""
    comps, stab_order = stab_orbits(elems, pt)
    found = None
    tested = 0
    subsets = []
    for r in range(1, max_orbit_union + 1):
        for combo in itertools.combinations(range(len(comps)), r):
            subsets.append(combo)
            if len(subsets) >= max_subsets:
                break
        if len(subsets) >= max_subsets:
            break
    for combo in subsets:
        B = {pt}
        for idx in combo:
            B.update(comps[idx])
        tested += 1
        if is_block(gens, B):
            found = sorted(B)
            break
    return found, len(comps), stab_order, tested


# --------------------------------------------------------------------------
# 6. sympy-сверка
# --------------------------------------------------------------------------

class SympyTimeout(Exception):
    pass


def sympy_order(perms_bytes, seconds):
    from sympy.combinatorics import Permutation, PermutationGroup
    perms = [Permutation(list(p)) for p in perms_bytes]
    grp = PermutationGroup(perms)

    def handler(signum, frame):
        raise SympyTimeout()

    old = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    t0 = time.time()
    try:
        o = int(grp.order())
        return o, time.time() - t0, False
    except SympyTimeout:
        return None, time.time() - t0, True
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)


# --------------------------------------------------------------------------
# 7. Сертификат Джордана: поиск p-цикла (p <= 253)
# --------------------------------------------------------------------------

def search_pcycle_random(gens, invs, rng, wlen, tries, prime_max=253):
    for t in range(1, tries + 1):
        w = random_word(rng, gens, invs, wlen)
        cyc = [l for l in cycles_of(w) if l > 1]
        if len(cyc) == 1 and cyc[0] <= prime_max and is_prime(cyc[0]):
            return w, cyc[0], t
    return None, None, tries


def search_pcycle_systematic(gens_dict, rng, prime_max=253):
    """2-буквенные слова A1^a R^b и выборка 3-буквенных A1^a R^b A1^c."""
    A1 = gens_dict.get("A1")
    R = gens_dict.get("R1") or gens_dict.get("REV")
    if A1 is None or R is None:
        return None, None, None
    Rorder = perm_order(R)
    pwA = [perm_power(A1, k) for k in range(N)]
    pwR = [perm_power(R, k) for k in range(Rorder)]
    best = None
    def check(w, desc):
        nonlocal best
        cyc = [l for l in cycles_of(w) if l > 1]
        if len(cyc) == 1 and cyc[0] <= prime_max and is_prime(cyc[0]):
            if best is None:
                best = (w, cyc[0], desc)
    words = 0
    for a in range(N):
        for b in range(Rorder):
            check(compose(pwA[a], pwR[b]), f"A1^{a} o R^{b}")
            check(compose(pwR[b], pwA[a]), f"R^{b} o A1^{a}")
            words += 2
    for _ in range(4000):
        a = rng.randrange(N)
        c = rng.randrange(N)
        b = rng.randrange(Rorder)
        w = compose(compose(pwR[b], pwA[a]), pwA[c])
        check(w, f"R^{b} o A1^{a} o A1^{c}")
        words += 1
    if best is None:
        return None, None, words
    return best[0], best[1], best[2]


# --------------------------------------------------------------------------
# 8. Самотесты на малых N
# --------------------------------------------------------------------------

def make_gens_nbits(nbits: int, gens256: dict) -> dict:
    m = 1 << nbits
    n = N
    out = {}
    def pad(perm_map):
        return bytes(perm_map[x] if x < m else x for x in range(n))
    out["X1"] = pad({x: x ^ 1 for x in range(m)})
    out["X55"] = pad({x: x ^ (0x55 & (m - 1)) for x in range(m)})
    out["A1"] = pad({x: (x + 1) % m for x in range(m)})
    out["R1"] = pad({x: ((x << 1) | (x >> (nbits - 1))) & (m - 1) for x in range(m)})
    out["R4"] = pad({x: ((x << 4) | (x >> (nbits - 4))) & (m - 1) for x in range(m)}) if nbits >= 4 else None
    out["NOT"] = pad({x: (m - 1) - x for x in range(m)})
    out["REV"] = pad({x: int(format(x, "0%db" % nbits)[::-1], 2) for x in range(m)})
    out = {k: v for k, v in out.items() if v is not None}
    return out


def mode_selftest(args):
    rng = random.Random(args.seed)
    known = {
        (5, "X1,A1"): 512,
        (5, "A1,R1"): math.factorial(32),
        (5, "A1,REV"): math.factorial(32),
        (5, "X55,A1"): 16384,
        (5, "R1,NOT"): 10,
        (5, "X1,REV"): 8,
        (6, "X1,A1"): 2048,
        (6, "A1,R1"): math.factorial(64),
        (6, "A1,REV"): math.factorial(64),
        (6, "X1,A1,R1"): math.factorial(64),
        (6, "X55,A1"): 33554432,
    }
    print("== Self-test: Шрайер–Симс на малых N (аналоги 2^n точек) ==")
    for nbits in (5, 6):
        gs = make_gens_nbits(nbits, None)
        for setname, keys in [("X1,A1", ["X1", "A1"]),
                              ("A1,R1", ["A1", "R1"]),
                              ("A1,REV", ["A1", "REV"]),
                              ("X55,A1", ["X55", "A1"]),
                              ("R1,NOT", ["R1", "NOT"]),
                              ("X1,REV", ["X1", "REV"]),
                              ("X1,A1,R1", ["X1", "A1", "R1"])]:
            gens = [gs[k] for k in keys]
            t0 = time.time()
            ch, info = run_chain(gens, rng, wlen=args.wlen, stall=args.stall,
                                 verify=args.verify, maxtries=args.maxtries,
                                 tmax=args.tmax)
            claimed = ch.order()
            exp = known.get((nbits, setname))
            ok = (exp is None) or (claimed == exp)
            print(f"  n={nbits:2d} {{{setname:12s}}} claimed={approx_str(claimed):>34s} "
                  f"base={len(ch.base):3d} adds={ch.additions:4d} tries={info['tries']:6d} "
                  f"t={info['seconds']:6.2f}s gens_ok={info['gens_sift_ok']} "
                  f"{'OK' if ok else 'MISMATCH exp=' + str(exp)}")
    # полное перечисление как контроль S–S
    gs = make_gens_nbits(5, None)
    for setname, keys in [("X1,A1", ["X1", "A1"]), ("X55,A1", ["X55", "A1"]),
                          ("X1,REV", ["X1", "REV"]), ("R1,NOT", ["R1", "NOT"])]:
        elems = enumerate_group([gs[k] for k in keys], cap=1000000)
        print(f"  перечисление n=5 {{{setname}}}: |G| = "
              f"{len(elems) if elems is not None else '> cap'}")


def mode_probe(args):
    """Частота p-циклов в случайных словах (калибровка сертификата)."""
    rng = random.Random(args.seed)
    print("== Probe: частота p-циклов в случайных словах ==")
    for nbits in (5, 6):
        gs = make_gens_nbits(nbits, None)
        gens = [gs["A1"], gs["R1"]]
        invs = [inverse(g) for g in gens]
        m = 1 << nbits
        for wlen in (50, 150, 400):
            t0 = time.time()
            tries = 20000 if wlen <= 150 else 8000
            hits = 0
            best = None
            for _ in range(tries):
                w = random_word(rng, gens, invs, wlen)
                cyc = [l for l in cycles_of(w) if l > 1]
                if len(cyc) == 1 and cyc[0] <= m - 3 and is_prime(cyc[0]):
                    hits += 1
                    if best is None:
                        best = cyc[0]
            print(f"  n={nbits} wlen={wlen:4d}: hits={hits}/{tries} "
                  f"({100.0 * hits / tries:.4f}%), первый p={best}, "
                  f"t={time.time() - t0:.1f}s")


# --------------------------------------------------------------------------
# 9. Основной прогон
# --------------------------------------------------------------------------

SETS = [
    ("X1,A1", ["X1", "A1"]),
    ("X1,R1", ["X1", "R1"]),
    ("A1,R1", ["A1", "R1"]),
    ("X1,A1,R1", ["X1", "A1", "R1"]),
    ("X1,A1,R1,NOT,REV", ["X1", "A1", "R1", "NOT", "REV"]),
    ("A1,REV", ["A1", "REV"]),
    ("X1,REV", ["X1", "REV"]),
    ("R1,NOT", ["R1", "NOT"]),
    ("X55,A1", ["X55", "A1"]),
    ("X55,R1", ["X55", "R1"]),
    ("A1,R4", ["A1", "R4"]),
    ("X1,R4", ["X1", "R4"]),
]

BIG_SETS = {"A1,R1", "X1,A1,R1", "X1,A1,R1,NOT,REV", "A1,REV"}


def analyze_set(name, keys, allperms, args, rng):
    gens = [allperms[k] for k in keys]
    invs = [inverse(g) for g in gens]
    res = {"name": name, "keys": keys}

    # --- базовые факты о генераторах
    res["signs"] = [sign_of(g) for g in gens]
    res["all_even"] = all(s == 1 for s in res["signs"])
    res["affine_gens"] = [is_gf2_affine(g) for g in gens]
    res["all_affine"] = all(res["affine_gens"])

    # --- орбита 0 и пары
    orb = orbit_of_point(gens, 0)
    res["orbit0"] = orb
    res["transitive"] = len(orb) == N
    t0 = time.time()
    cnt, total = pair_orbit_size(gens)
    res["pair_orbit"] = (cnt, total)
    res["2transitive"] = cnt == total
    res["pair_time"] = time.time() - t0
    if not res["2transitive"]:
        res["rank"] = pair_orbits_rank(gens)

    # --- порядок
    t0 = time.time()
    elems = enumerate_group(gens, cap=args.cap)
    if elems is not None:
        res["order"] = len(elems)
        res["method"] = "полное перечисление"
        res["elems"] = elems
        res["enum_time"] = time.time() - t0
    else:
        ch, info = run_chain(gens, rng, wlen=args.wlen, stall=args.stall,
                             verify=args.verify, maxtries=args.maxtries,
                             tmax=args.tmax)
        res["order"] = ch.order()
        res["method"] = "Шрайер–Симс (рандом.)"
        res["chain"] = ch
        res["chain_info"] = info
        res["enum_time"] = None

    # --- сертификат Джордана для больших групп
    if name in BIG_SETS:
        cert = {"p": None, "desc": None, "word": None}
        t0 = time.time()
        # систематический поиск (A1 + R1/REV — только из генераторов набора!)
        gdict = {k: allperms[k] for k in keys}
        w, p, desc = search_pcycle_systematic(gdict, rng)
        cert["systematic"] = {"found": w is not None, "p": p, "desc": desc,
                              "seconds": time.time() - t0}
        if w is not None:
            cert["p"], cert["desc"], cert["word"] = p, desc, w
        else:
            t0 = time.time()
            w, p, tries = search_pcycle_random(gens, invs, rng, args.cert_wlen,
                                               args.cert_tries)
            cert["random"] = {"found": w is not None, "p": p, "tries": tries,
                              "seconds": time.time() - t0}
            if w is not None:
                cert["p"], cert["desc"], cert["word"] = p, f"случайное слово (попытка {tries})", w
        res["cert"] = cert
    return res


def print_report(results, allperms, args):
    gl, agl = gl_agl_orders()
    print("\n== 0. Генераторы ==")
    for k in ["X1", "X55", "A1", "R1", "R4", "SW", "NOT", "REV"]:
        p = allperms[k]
        print(f"  {k:4s}: порядок={perm_order(p):3d} sign={'+1' if sign_of(p) > 0 else '-1'} "
              f"циклы={cycle_type_str(p)}")
    print(f"  SW == R4: {allperms['SW'] == allperms['R4']}")
    print(f"  NOT == xor255: {allperms['NOT'] == bytes(x ^ 0xFF for x in range(N))}")
    print(f"  A1^128 == xor128: {perm_power(allperms['A1'], 128) == bytes(x ^ 0x80 for x in range(N))}")
    print(f"  |GL(8,2)| = {gl} ({approx_str(gl)})")
    print(f"  |AGL(8,2)| = 2^8*|GL(8,2)| = {agl} ({approx_str(agl)})")
    print(f"  (число из задания 32212254720 = 30*2^30 {approx_str(32212254720)} — НЕ равно |AGL(8,2)|)")

    print("\n== 1–2. Сводная таблица ==")
    print(f"{'набор':22s} {'порядок':>26s} {'метод':22s} {'|орб0|':>6s} {'транз':>5s} "
          f"{'|орб(0,1)|':>10s} {'2-транз':>7s} {'rank':>4s} {'аффин':>5s}")
    for r in results:
        o = r["order"]
        rank = r.get("rank", "-")
        print(f"{r['name']:22s} {approx_str(o):>26s} {r['method']:22s} "
              f"{len(r['orbit0']):6d} {'да' if r['transitive'] else 'нет':>5s} "
              f"{r['pair_orbit'][0]:10d} {'да' if r['2transitive'] else 'нет':>7s} "
              f"{str(rank):>4s} {'да' if r['all_affine'] else 'нет':>5s}")

    print("\n== детали по наборам ==")
    for r in results:
        print(f"\n-- {r['name']}: генераторы {r['keys']}")
        print(f"   порядок: {approx_str(r['order'])}  [{r['method']}]")
        if r["order"] == FACT256:
            print("   *** claimed = 256! => |G| = 256! (S_256) — строгий сертификат "
                  "(claimed <= |G| <= 256!)")
        print(f"   орбита 0: {len(r['orbit0'])} точек "
              f"{sorted(r['orbit0'])[:12]}{'...' if len(r['orbit0']) > 12 else ''}")
        print(f"   орбита (0,1): {r['pair_orbit'][0]}/{r['pair_orbit'][1]} "
              f"({'2-транзитивна' if r['2transitive'] else 'НЕ 2-транзитивна'}, "
              f"rank={r.get('rank', '-')})")
        print(f"   знаки генераторов: {r['signs']}, все чётные: {r['all_even']}")
        print(f"   аффинность генераторов: {dict(zip(r['keys'], r['affine_gens']))}, "
              f"вся группа в AGL(8,2): {'да' if r['all_affine'] else 'НЕТ'}")
        parts = preserved_partitions(gens_for(r, allperms))
        print(f"   сохраняемые разбиения: {parts if parts else 'нет (из списка кандидатов)'}")
        if r["order"] > 1 and r["order"] != FACT256 and r["all_affine"]:
            gl, agl = gl_agl_orders()
            print(f"   порядок vs |AGL|: {r['order']} | {agl} ? {agl % r['order'] == 0}")
        ch = r.get("chain")
        if ch is not None:
            sizes = ch.orbit_sizes()
            print(f"   Шрайер–Симс: base={len(ch.base)}, орбиты={sizes[:12]}"
                  f"{'...' if len(sizes) > 12 else ''}{sizes[-6:] if len(sizes) > 12 else ''}, "
                  f"добавлений={ch.additions}, попыток={r['chain_info']['tries']}, "
                  f"время={r['chain_info']['seconds']:.1f}s, "
                  f"верификация bad={r['chain_info']['verif_bad']}, "
                  f"генераторы сдвигаются в id: {r['chain_info']['gens_sift_ok']}")
        if r.get("elems") is not None:
            elems = r["elems"]
            hist = order_histogram(elems)
            print(f"   гистограмма порядков: {dict(sorted(hist.items()))}")
            if r["transitive"]:
                comps, stord = stab_orbits(elems, 0)
                print(f"   стабилизатор 0: порядок {stord}, орбит на остальных точках: {len(comps)}")
            if r.get("aff_compare"):
                a = r["aff_compare"]
                print(f"   сравнение с Aff(Z/256): |G|={a['order_g']}, |Aff(Z/256)|={a['order_aff']}, "
                      f"совпадение гистограмм порядков: {a['equal_hist']}")
                print(f"   гистограмма Aff(Z/256): {a['hist_aff']}")
            if r.get("membership"):
                mm = r["membership"]
                print(f"   вхождение операций в G: "
                      f"{ {k: mm[k] for k in ['X1', 'X55', 'X0F', 'A1', 'R1', 'R4', 'NOT', 'REV']} }")
                print(f"   все 256 сдвигов x->x+c лежат в G: {mm['ALL TRANSLATIONS']}")
        if "cert" in r:
            c = r["cert"]
            print(f"   сертификат Джордана: системат. поиск {c['systematic']}")
            if "random" in c:
                print(f"                       случайный поиск {c['random']}")
            if c.get("word") is not None:
                print(f"   найденный элемент: цикл длины {c['p']}, описание {c['desc']}, "
                      f"тип {cycle_type_str(c['word'])}")

    # --- sympy-сверки
    if args.sympy_sec > 0:
        print("\n== 3. Сверка с sympy (PermutationGroup.order) ==")
        for r in results:
            gens = [allperms[k] for k in r["keys"]]
            o, secs, timed_out = sympy_order(gens, args.sympy_sec)
            if timed_out:
                print(f"  {r['name']:22s}: TIMEOUT > {args.sympy_sec:.0f}s (sympy не осилил)")
            else:
                mark = "OK" if o == r["order"] else f"РАСХОЖДЕНИЕ (наша {approx_str(r['order'])})"
                print(f"  {r['name']:22s}: sympy={approx_str(o):>26s} t={secs:7.2f}s  {mark}")


def gens_for(r, allperms):
    return [allperms[k] for k in r["keys"]]


def mode_main(args):
    allperms = make_generators()
    rng = random.Random(args.seed)
    minblock = make_generators()

    sel = None
    if args.sets:
        sel = [s.strip() for s in args.sets.split(";") if s.strip()]

    results = []
    print("== W2-G1: группы, порождённые оконными операциями (N=256) ==")
    print(f"seed={args.seed} wlen={args.wlen} stall={args.stall} verify={args.verify} "
          f"cap={args.cap} cert_tries={args.cert_tries}")
    for name, keys in SETS:
        if sel is not None and not any(s in name for s in sel):
            continue
        t0 = time.time()
        r = analyze_set(name, keys, allperms, args, rng)
        print(f"[{name}] готово за {time.time() - t0:.1f}s: "
              f"порядок {approx_str(r['order'])}, метод {r['method']}")
        if name == "X1,A1" and r.get("elems") is not None:
            # сравнение с аффинной группой кольца Z/256
            elems = r["elems"]
            hist_g = order_histogram(elems)
            aff = [bytes(((u * x + v) & 0xFF) for x in range(N))
                   for u in range(1, N, 2) for v in range(N)]
            aff_set = set(aff)
            hist_a = order_histogram(aff_set)
            r["aff_compare"] = {
                "equal_hist": dict(hist_g) == dict(hist_a),
                "order_g": len(elems), "order_aff": len(aff_set),
                "hist_g": dict(sorted(hist_g.items())),
                "hist_aff": dict(sorted(hist_a.items())),
            }
            # вхождение операций
            membership = {}
            for k in ["X1", "X55", "X0F", "A1", "R1", "R4", "NOT", "REV"]:
                membership[k] = allperms[k] in elems
            r["membership"] = membership
            nott = bytes(0xFF - x for x in range(N))
            membership["ALL TRANSLATIONS"] = all(
                bytes((x + c) & 0xFF for x in range(N)) in elems for c in range(N))
        results.append(r)

    print_report(results, allperms, args)

    # сохранение сырых данных в простом виде
    if args.dump:
        with open(args.dump, "w") as f:
            for r in results:
                f.write(f"{r['name']}: order={r['order']} method={r['method']} "
                        f"orbit0={len(r['orbit0'])} 2trans={r['2transitive']} "
                        f"pair={r['pair_orbit'][0]} rank={r.get('rank')}\n")


def mode_syms(args):
    """sympy: замеры времени на аналогах 2^n точек (включая целевой n=8)."""
    print("== sympy (PermutationGroup.order): замеры на аналогах ==")
    plan = [(5, "A1,R1"), (6, "A1,R1"), (6, "A1,REV"),
            (7, "A1,R1"), (8, "X1,A1"), (8, "X55,A1")]
    for nbits, setname in plan:
        gs = make_gens_nbits(nbits, None)
        keys = setname.split(",")
        gens = [gs[k] for k in keys]
        o, secs, to = sympy_order(gens, args.sympy_sec)
        target = math.factorial(1 << nbits)
        if to:
            print(f"  n={nbits} {{{setname}}}: TIMEOUT > {args.sympy_sec:.0f}s")
        else:
            print(f"  n={nbits} {{{setname}}}: order={approx_str(o)} t={secs:.2f}s "
                  f"{'== (2^n)!' if o == target else ''}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="main",
                    choices=["main", "selftest", "probe", "syms"])
    ap.add_argument("--seed", type=int, default=20260913)
    ap.add_argument("--wlen", type=int, default=200)
    ap.add_argument("--stall", type=int, default=3000)
    ap.add_argument("--verify", type=int, default=200)
    ap.add_argument("--maxtries", type=int, default=400000)
    ap.add_argument("--tmax", type=float, default=900.0)
    ap.add_argument("--cap", type=int, default=120000)
    ap.add_argument("--cert-wlen", type=int, default=400)
    ap.add_argument("--cert-tries", type=int, default=120000)
    ap.add_argument("--sympy-sec", type=float, default=20.0)
    ap.add_argument("--sets", default="")
    ap.add_argument("--dump", default="")
    args = ap.parse_args()
    if args.mode == "selftest":
        mode_selftest(args)
    elif args.mode == "probe":
        mode_probe(args)
    elif args.mode == "syms":
        mode_syms(args)
    else:
        mode_main(args)


if __name__ == "__main__":
    main()
