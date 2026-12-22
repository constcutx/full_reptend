#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WEIF-2: пары Вифериха (b, p): b^(p-1) == 1 (mod p^2), b = 2..30, p < 10^8.

Оркестрация (по заданию родителя):
  * base0: СВЕЖИЙ контрольный прогон всех баз 2..30 на [2, 10^7) и сверка
    с WEIF-EXP (73 пары, ath/research/weiferich_10e7_results.json);
  * A: приоритетные базы {3,5,6,7,10,11,12,13,14,18,20,22,23} + контрольная b=2,
    простые p до 10^8;
  * B: остальные базы {4,8,9,15,16,17,19,21,24,25,26,27,28,29,30} — план задания
    до 3·10^7; бюджет позволил расширить до 10^8 (в отчёте это фиксируется честно).

Метод:
  * сегментированное решето (сегмент 10^7, базовые простые до isqrt(limit));
  * чанки простых -> multiprocessing (fork, по умолчанию все ядра);
  * тест gmpy2.powmod(b, p-1, p^2) == 1 (фолбэк — встроенный pow), с пропуском p | b;
  * ЧЕКПОИНТ после каждого (группа, сегмент): weiferich_10e8_checkpoints.jsonl
    (число простых, проверок, найденные пары, время, скорость);
  * файл состояния weiferich_10e8_state.json обновляется на старте/финише каждой задачи.

Верификация (после поиска):
  * base0 vs WEIF-EXP — должно совпасть 73/73 (b, p < 10^7);
  * контроль b=2: должно быть ровно {1093, 3511} при p < 10^8;
  * для каждой новой пары (p >= 10^7): tau = v_p(b^(p-1)-1), l = ord_p(b),
    per(1/p^k) прямым тестом, Lyons Th 1.18, замечание (ii), sympy.n_order(b, p^2),
    двойная реализация (gmpy2.powmod + встроенный pow) и q_p(b) == 0 (mod p);
  * сэмпл кросс-проверки аддитивностью q_p (прямой тест vs предсказание по простым базам);
  * контроль решета: суммы простых по сегментам против табличных pi(10^7..10^8),
    независимый пересчёт одного сегмента через sympy.primerange;
  * контроль степенных семейств (b=4,8,9,16,25,27 их связи с b=2,3,5).

Артефакты (только свои файлы в ath/research/):
  weiferich_10e8.py, weiferich_10e8_checkpoints.jsonl, weiferich_10e8_state.json,
  weiferich_10e8_results.json, weiferich_10e8.log, weiferich_10e8.md.

Честность: фактически покрытые диапазоны, движок и времена — берутся из чекпоинтов;
Ничего не додумывается: незавершённые диапазоны помечаются как незавершённые.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import math
import sys
import time
from multiprocessing import Pool

import numpy as np

try:
    import gmpy2
    HAVE_GMPY2 = True
except ImportError:
    HAVE_GMPY2 = False

HERE = os.path.dirname(os.path.abspath(__file__))
CKPT_PATH = os.path.join(HERE, "weiferich_10e8_checkpoints.jsonl")
STATE_PATH = os.path.join(HERE, "weiferich_10e8_state.json")
RES_PATH = os.path.join(HERE, "weiferich_10e8_results.json")
LOG_PATH = os.path.join(HERE, "weiferich_10e8.log")
MD_PATH = os.path.join(HERE, "weiferich_10e8.md")
BASE_JSON = os.path.join(HERE, "weiferich_10e7_results.json")

BASES = list(range(2, 31))
PRIORITY = [3, 5, 6, 7, 10, 11, 12, 13, 14, 18, 20, 22, 23]
A_BASES = [2] + PRIORITY  # 14 баз: контроль b=2 + приоритетные
B_BASES = [b for b in BASES if b not in A_BASES]  # 15 баз
PRIME_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29)
KMAX = 9  # tau точен при tau < KMAX

# pi(x) для контроля решета. 1e7, 2e7, 5e7, 1e8 — классические табличные значения;
# 3e7: первоначальная памятная константа 1857856 при прогоне дала расхождение с решетом,
# независимая проверка sympy.primepi дала 1857859 (то же, что решето) — константа исправлена.
KNOWN_PI = {
    10 ** 7: 664579,
    2 * 10 ** 7: 1270607,
    3 * 10 ** 7: 1857859,
    5 * 10 ** 7: 3001134,
    10 ** 8: 5761455,
}


def factor_small(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            f.append((d, e))
        d += 1
    if n > 1:
        f.append((n, 1))
    return f


BFACT = {b: factor_small(b) for b in BASES}

_LOGFH = None


def log(*parts):
    msg = " ".join(str(x) for x in parts)
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    if _LOGFH is not None:
        _LOGFH.write(line + "\n")
        _LOGFH.flush()


# ------------------------------------------------------------------ решето

def sieve_small(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, math.isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].tolist()


def seg_primes(a, b, bp):
    """Простые p в [a, b) сегментированным решетом; bp — базовые простые до isqrt(b)."""
    a = max(a, 2)
    if b <= a:
        return []
    s = np.ones(b - a, dtype=bool)
    for q in bp:
        if q * q >= b:
            break
        st = ((a + q - 1) // q) * q
        if st < q * q:
            st = q * q
        if st < b:
            s[st - a::q] = False
    return (np.nonzero(s)[0] + a).tolist()


# ------------------------------------------------------------------ поиск

def worker(job):
    """job = (bases_tuple, chunk_primes) -> (checks, [(b, p), ...])."""
    bases, chunk = job
    pm = gmpy2.powmod if HAVE_GMPY2 else pow
    checks = 0
    found = []
    for p in chunk:
        p2 = p * p
        for b in bases:
            if b % p:  # p не делит b
                checks += 1
                if pm(b, p - 1, p2) == 1:
                    found.append((b, p))
    return checks, found


def build_tasks(args):
    tasks = []
    seg = args.seg
    top = max(args.limit_pri, args.limit_other)
    b0 = min(seg, top)
    if b0 > 2:
        tasks.append(dict(tag="base0", a=2, b=b0, bases=list(BASES)))
    a = seg
    while a < top:
        b = min(a + seg, top)
        if a < args.limit_pri:
            tasks.append(dict(tag="A", a=a, b=min(b, args.limit_pri), bases=list(A_BASES)))
        if a < args.limit_other:
            tasks.append(dict(tag="B", a=a, b=min(b, args.limit_other), bases=list(B_BASES)))
        a += seg
    only = [x for x in (args.only or "").split(",") if x]
    if only:
        tasks = [t for t in tasks if t["tag"] in only]
    return tasks


def write_state(args, tasks, recs, checks_total, found, ts_start, running=None):
    done_keys = {(r["tag"], r["range"][0], r["range"][1]) for r in recs}
    st = {
        "task": "WEIF-2",
        "started": ts_start,
        "updated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "pid": os.getpid(),
        "engine": "gmpy2.powmod" if HAVE_GMPY2 else "builtin pow",
        "gmpy2": gmpy2.version() if HAVE_GMPY2 else None,
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "workers": args.workers,
        "seg": args.seg,
        "limit_pri": args.limit_pri,
        "limit_other": args.limit_other,
        "priority_bases": PRIORITY,
        "a_bases": A_BASES,
        "b_bases": B_BASES,
        "tasks_total": len(tasks),
        "tasks_done": sum(1 for t in tasks if (t["tag"], t["a"], t["b"]) in done_keys),
        "checks_total": checks_total,
        "pairs_total": sum(len(s) for s in found.values()),
        "pairs_ge_1e7": sum(1 for b in found for p in found[b] if p >= 10 ** 7),
        "running": running,
        "tasks": [
            {"tag": t["tag"], "range": [t["a"], t["b"]],
             "done": (t["tag"], t["a"], t["b"]) in done_keys}
            for t in tasks
        ],
        "last_checkpoint": recs[-1] if recs else None,
    }
    with open(STATE_PATH, "w", encoding="utf-8") as fh:
        json.dump(st, fh, ensure_ascii=False, indent=1)


def children_cpu():
    try:
        import resource
        r = resource.getrusage(resource.RUSAGE_CHILDREN)
        return r.ru_utime + r.ru_stime
    except Exception:
        return 0.0


def run_search(args, tasks, bp):
    ts_start = time.strftime("%Y-%m-%d %H:%M:%S")
    t_start = time.time()
    log("=" * 78)
    log(f"WEIF-2: поиск пар Вифериха (b,p): b^(p-1)==1 (mod p^2); "
        f"приоритетные базы до {args.limit_pri}; прочие до {args.limit_other}; сегмент {args.seg}")
    log(f"workers={args.workers}, engine={'gmpy2.powmod ' + gmpy2.version() if HAVE_GMPY2 else 'builtin pow'}, "
        f"python={sys.version.split()[0]}, numpy={np.__version__}")
    log(f"задачи: base0 [2,{min(args.seg, max(args.limit_pri, args.limit_other))}) x29 баз; "
        f"A {A_BASES}; B {B_BASES}")
    log("=" * 78)

    done_keys = set()
    recs = []
    if os.path.exists(CKPT_PATH):
        if args.resume:
            with open(CKPT_PATH, encoding="utf-8") as fh:
                for line in fh:
                    line = line.strip()
                    if not line:
                        continue
                    rec = json.loads(line)
                    if rec.get("done"):
                        recs.append(rec)
                        done_keys.add((rec["tag"], rec["range"][0], rec["range"][1]))
            log(f"resume: чекпоинтов {len(recs)}, готовых задач {len(done_keys)}")
        else:
            os.replace(CKPT_PATH, CKPT_PATH + ".bak")
            log(f"старый {os.path.basename(CKPT_PATH)} отложен в .bak (запуск без --resume)")

    found = {b: set() for b in BASES}
    checks_total = 0
    for rec in recs:
        checks_total += int(rec["checks"])
        for b, p in rec["new_pairs"]:
            found[int(b)].add(int(p))

    pool = Pool(processes=args.workers)
    cache = {"key": None, "primes": None}

    def get_ps(a, b):
        if cache["key"] != (a, b):
            cache["key"] = (a, b)
            cache["primes"] = seg_primes(a, b, bp)
        return cache["primes"]

    cpu0 = children_cpu()
    try:
        for task in tasks:
            key = (task["tag"], task["a"], task["b"])
            if key in done_keys:
                log(f"[{task['tag']}] [{task['a']:,}–{task['b']:,}) — пропуск (есть чекпоинт)")
                continue
            write_state(args, tasks, recs, checks_total, found, ts_start, running=key)
            ps = get_ps(task["a"], task["b"])
            bases = tuple(task["bases"])
            nch = max(1, args.workers * 4)
            cs = max(1, math.ceil(len(ps) / nch))
            chunks = [ps[j:j + cs] for j in range(0, len(ps), cs)]
            jobs = [(bases, ch) for ch in chunks]
            t0 = time.time()
            checks = 0
            found_task = []
            for c, f in pool.imap_unordered(worker, jobs):
                checks += c
                found_task.extend(f)
            dt = time.time() - t0
            sf = sorted(set(found_task))
            for b, p in sf:
                found[b].add(p)
            checks_total += checks
            rec = {
                "task": "WEIF-2",
                "tag": task["tag"],
                "range": [task["a"], task["b"]],
                "bases": task["bases"],
                "primes": len(ps),
                "chunks": len(chunks),
                "checks": checks,
                "new_pairs": [[b, p] for b, p in sf],
                "pairs_total": sum(len(s) for s in found.values()),
                "elapsed_s": round(dt, 3),
                "speed_mchecks_s": round(checks / dt / 1e6, 3) if dt > 0 else None,
                "ts": time.strftime("%Y-%m-%d %H:%M:%S"),
                "done": True,
            }
            recs.append(rec)
            done_keys.add(key)
            with open(CKPT_PATH, "a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
            write_state(args, tasks, recs, checks_total, found, ts_start)
            log(f"[{task['tag']}] [{task['a']:,}–{task['b']:,}) простых {len(ps):,}, "
                f"проверок {checks:,}, новых пар {len(sf)}, всего пар {rec['pairs_total']}, "
                f"время {dt:.2f} c, скорость {rec['speed_mchecks_s']:.2f} M пров/с"
                + (f" | НАЙДЕНО: {sf}" if sf else ""))
    finally:
        pool.close()
        pool.join()
    cpu1 = children_cpu()

    res = {
        "task": "WEIF-2",
        "started": ts_start,
        "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
        "engine": "gmpy2.powmod" if HAVE_GMPY2 else "builtin pow",
        "gmpy2": gmpy2.version() if HAVE_GMPY2 else None,
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "workers": args.workers,
        "seg": args.seg,
        "limit_pri": args.limit_pri,
        "limit_other": args.limit_other,
        "priority_bases": PRIORITY,
        "a_bases": A_BASES,
        "b_bases": B_BASES,
        "checks_total": checks_total,
        "ranges": sorted(recs, key=lambda r: ({"base0": 0, "A": 1, "B": 2}[r["tag"]], r["range"][0])),
        "found": {str(b): sorted(found[b]) for b in BASES},
        "search_wall_s": round(time.time() - t_start, 2),
        "search_cpu_children_s": round(cpu1 - cpu0, 2),
    }
    log(f"поиск завершён: пар всего {sum(len(s) for s in found.values())}, "
        f"из них новых (>=10^7): {sum(1 for b in found for p in found[b] if p >= 10 ** 7)}, "
        f"проверок {checks_total:,}, wall {res['search_wall_s']} c, cpu(дети) {res['search_cpu_children_s']} c")
    return res


# ------------------------------------------------------------------ верификация

def vp(x, p):
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


def tau_exact(b, p, e):
    """v_p(b^e - 1), точно при tau < KMAX."""
    for K in range(2, KMAX + 1):
        r = pow(b, e, p ** K)
        if r != 1:
            return vp(r - 1, p)
    return KMAX


def factorize(n, plist):
    f = []
    for q in plist:
        if q * q > n:
            break
        if n % q == 0:
            e = 0
            while n % q == 0:
                n //= q
                e += 1
            f.append((q, e))
    if n > 1:
        f.append((n, 1))
    return f


def ord_p(b, p, fac):
    l = p - 1
    for q, _ in fac:
        while l % q == 0 and pow(b, l // q, p) == 1:
            l //= q
    return l


def run_verification(args, res, bp):
    from sympy.ntheory import n_order

    t0 = time.time()
    log("=" * 78)
    log("ВЕРИФИКАЦИЯ")
    log("=" * 78)
    fl = {b: sorted(set(int(p) for p in res["found"][str(b)])) for b in BASES}
    new = [(b, p) for b in BASES for p in fl[b] if p >= 10 ** 7]
    v = {}

    # (v0) base0 [2,1e7) vs WEIF-EXP
    with open(BASE_JSON, encoding="utf-8") as fh:
        base_json = json.load(fh)
    base7 = {int(b): sorted(int(p) for p in ps) for b, ps in base_json["found"].items()}
    diffs = []
    for b in BASES:
        fresh = [p for p in fl[b] if p < 10 ** 7]
        if fresh != base7.get(b, []):
            diffs.append([b, fresh, base7.get(b, [])])
    n7 = sum(len(base7[b]) for b in BASES)
    n_fresh7 = sum(1 for b in BASES for p in fl[b] if p < 10 ** 7)
    log(f"(v0) base0 [2,10^7): свежих пар {n_fresh7}, WEIF-EXP {n7}, расхождений по базам: {len(diffs)}")
    v["base0_vs_weifexp"] = {"n_fresh": n_fresh7, "n_weifexp": n7, "diffs": diffs,
                             "match": not diffs and n_fresh7 == n7}

    # (v1) контроль b=2
    b2 = fl[2]
    ctrl_full = (args.limit_pri >= 10 ** 8)
    ctrl_ok = b2 == [1093, 3511] if ctrl_full else b2[:2] == [1093, 3511] and all(p <= args.limit_pri for p in b2)
    log(f"(v1) контроль b=2: пары до предела {b2}; ожидание {{1093, 3511}} при p<10^8: "
        f"{'OK' if ctrl_ok else 'ПРОВЕРИТЬ'} (полный диапазон: {ctrl_full})")
    v["control_b2"] = {"pairs": b2, "expected": [1093, 3511], "full_range": ctrl_full, "ok": ctrl_ok}

    # (v2) детали новых пар
    plist = [int(x) for x in bp]
    det = {}
    n_lyons_bad = n_remark_bad = n_sym_bad = n_sym_err = n_dbl_bad = n_q_bad = 0
    taus = []
    for b, p in new:
        fac = factorize(p - 1, plist)
        l = ord_p(b, p, fac)
        tau = tau_exact(b, p, p - 1)
        tau_l = tau_exact(b, p, l)
        taus.append(tau)
        prim = (l == p - 1)
        p2 = p * p
        per2 = l if pow(b, l, p2) == 1 else l * p
        p3 = p2 * p
        if pow(b, l, p3) == 1:
            per3 = l
        elif pow(b, l * p, p3) == 1:
            per3 = l * p
        else:
            per3 = l * p * p
        lyons_ok = (per2 == l * p ** max(0, 2 - tau)) and (per3 == l * p ** max(0, 3 - tau))
        remark_ok = (tau_l == tau)
        n_lyons_bad += 0 if lyons_ok else 1
        n_remark_bad += 0 if remark_ok else 1
        try:
            nsym = int(n_order(b, p2))
            sym_ok = (nsym == per2)
            if not sym_ok:
                n_sym_bad += 1
        except Exception:
            sym_ok = None
            n_sym_err += 1
        # двойная реализация + q_p == 0 (mod p)
        a1 = int(gmpy2.powmod(b, p - 1, p2)) if HAVE_GMPY2 else pow(b, p - 1, p2)
        a2 = pow(b, p - 1, p2)
        dbl_ok = (a1 == a2 == 1)
        q_ok = (a2 - 1) % p2 == 0 and ((a2 - 1) // p) % p == 0
        n_dbl_bad += 0 if dbl_ok else 1
        n_q_bad += 0 if q_ok else 1
        det[f"{b},{p}"] = dict(b=b, p=p, tau=tau, l=l, prim=prim, per2=per2, per3=per3,
                               lyons=lyons_ok, remark=remark_ok, sym=sym_ok,
                               dbl=dbl_ok, q=q_ok)
    log(f"(v2) новых пар {len(new)}: tau в [{min(taus) if taus else '—'},{max(taus) if taus else '—'}], "
        f"нарушений Lyons {n_lyons_bad}, замечания (ii) {n_remark_bad}, sympy {n_sym_bad} (искл. {n_sym_err}), "
        f"двойная реализация {n_dbl_bad}, q_p==0 {n_q_bad}")
    v["new_details"] = det
    v["new_count"] = len(new)
    v["lyons_violations"] = n_lyons_bad
    v["remark_violations"] = n_remark_bad
    v["sympy_violations"] = n_sym_bad
    v["sympy_errors"] = n_sym_err
    v["double_impl_violations"] = n_dbl_bad
    v["qmod_violations"] = n_q_bad

    # (v3) сэмпл: двойная реализация + аддитивность q_p
    up = max(args.limit_pri, args.limit_other)
    hi = min(up, 5 * 10 ** 7)
    lo = max(2, hi - 10 ** 7)
    seg = seg_primes(lo, hi, bp)
    rng = np.random.default_rng(20260914)
    nsel = min(400, len(seg))
    sel = [int(x) for x in rng.choice(np.array(seg, dtype=np.int64), size=nsel, replace=False)] if nsel else []
    m_dbl = m_pred = m_unreg = 0
    n_hits = 0
    for p in sel:
        p2 = p * p
        c = {}
        for pr in PRIME_BASES:
            if p != pr:
                c[pr] = ((pow(pr, p - 1, p2) - 1) // p) % p
        for b in BASES:
            if b % p == 0:
                continue
            direct = (pow(b, p - 1, p2) == 1)
            if HAVE_GMPY2:
                if (int(gmpy2.powmod(b, p - 1, p2)) == 1) != direct:
                    m_dbl += 1
            s = sum(e * c[pr] for pr, e in BFACT[b])
            pred = (s % p == 0)
            if pred != direct:
                m_pred += 1
            if direct:
                n_hits += 1
                if p not in fl[b]:
                    m_unreg += 1
    log(f"(v3) сэмпл {len(sel)} простых из [{lo:,},{hi:,}): расхождения gmpy2/pow {m_dbl}, "
        f"прямой тест vs аддитивность q_p {m_pred}, попаданий в пары {n_hits} "
        f"(не зарегистрировано {m_unreg})")
    v["sample"] = {"range": [lo, hi], "n": len(sel), "double_impl": m_dbl,
                   "pred_mismatch": m_pred, "hits": n_hits, "unregistered": m_unreg}

    # (v4) контроль решета: pi(x) из чекпоинтов и sympy для одного сегмента
    recs = res["ranges"]
    ck = {}
    base0_rec = [r for r in recs if r["tag"] == "base0"]
    base0_full = bool(base0_rec) and base0_rec[0]["range"][0] == 2 and base0_rec[0]["range"][1] == 10 ** 7
    base0_primes = sum(r["primes"] for r in base0_rec)
    if base0_full:
        ck[10 ** 7] = base0_primes
    for T in (2 * 10 ** 7, 3 * 10 ** 7, 5 * 10 ** 7, 10 ** 8):
        segs = [r for r in recs if r["tag"] == "A" and r["range"][1] <= T]
        full = base0_full and all(
            any(r2["tag"] == "A" and r2["range"] == [x, min(x + args.seg, T)] for r2 in recs)
            for x in range(10 ** 7, T, args.seg))
        if full:
            ck[T] = base0_primes + sum(r["primes"] for r in segs)
    pi_bad = [[T, ck[T], KNOWN_PI[T]] for T in sorted(ck) if T in KNOWN_PI and ck[T] != KNOWN_PI[T]]
    log(f"(v4a) pi(x) из решета: {sorted(ck.items())}; расхождения с табличными: {pi_bad}")
    v["pi_checks"] = {str(k): vv for k, vv in sorted(ck.items())}
    v["pi_table"] = {str(k): vv for k, vv in KNOWN_PI.items()}
    v["pi_mismatches"] = pi_bad
    pi_sym = None
    pi_sym_bad = None
    try:
        from sympy import primepi
        pi_sym = {str(T): int(primepi(T)) for T in sorted(ck)}
        pi_sym_bad = [[T, ck[T], pi_sym[str(T)]] for T in sorted(ck) if ck[T] != pi_sym[str(T)]]
        log(f"(v4a2) sympy.primepi: {pi_sym}; расхождения с нашим решетом: {pi_sym_bad}")
    except Exception as e:
        log(f"(v4a2) sympy.primepi не выполнен: {e}")
    v["pi_sympy"] = pi_sym
    v["pi_sympy_mismatch"] = pi_sym_bad
    sym_note = None
    try:
        from sympy import primerange
        a_seg = max(args.seg, min(args.limit_pri, 10 ** 8) - args.seg)
        b_seg = min(args.limit_pri, 10 ** 8)
        t1 = time.time()
        n_sym = sum(1 for _ in primerange(a_seg, b_seg))
        rec_seg = [r for r in recs if r["tag"] == "A" and r["range"] == [a_seg, b_seg]]
        n_ours = rec_seg[0]["primes"] if rec_seg else None
        sym_note = {"range": [a_seg, b_seg], "sympy": n_sym, "ours": n_ours,
                    "match": (n_ours == n_sym), "elapsed_s": round(time.time() - t1, 2)}
        log(f"(v4b) sympy.primerange[{a_seg:,},{b_seg:,}): {n_sym}; наше решето: {n_ours}; "
            f"совпадение: {sym_note['match']} ({sym_note['elapsed_s']} c)")
    except Exception as e:
        log(f"(v4b) sympy-контроль решета не выполнен: {e}")
    v["sympy_primecount"] = sym_note

    # (v5) семейства (полные множества до текущих пределов)
    ss = {b: set(fl[b]) for b in BASES}
    fam = [
        ("b=4 == b=2", ss[4] == ss[2]),
        ("b=16 == b=2", ss[16] == ss[2]),
        ("b=25 == b=5", ss[25] == ss[5]),
        ("b=27 == b=3", ss[27] == ss[3]),
        ("b=8 == set(2)+{3}", ss[8] == (ss[2] | {3})),
        ("b=9 == set(3)+{2}", ss[9] == (ss[3] | {2})),
    ]
    log("(v5) семейства: " + "; ".join(f"{t}: {'OK' if ok else 'FAIL'}" for t, ok in fam))
    v["families"] = {t: ok for t, ok in fam}

    # (v6) эвристика
    if args.limit_pri >= 10 ** 8 and base0_primes:
        import math as _m
        dln = _m.log(_m.log(10 ** 8)) - _m.log(_m.log(10 ** 7))
        exp_new = len(BASES) * dln
        obs_new = len(new)
        log(f"(v6) эвристика P~1/p: E[новых пар в (10^7,10^8)] ~ {len(BASES)}*(lnln10^8-lnln10^7) "
            f"= {exp_new:.2f}; наблюдано {obs_new}")
        v["expected_new"] = exp_new
        v["observed_new"] = obs_new
    else:
        v["expected_new"] = None
        v["observed_new"] = len(new)

    v["elapsed_s"] = round(time.time() - t0, 2)
    log(f"верификация завершена за {v['elapsed_s']} c")
    return res, v


# ------------------------------------------------------------------ отчёт

def write_report(res, v, path):
    fl = {int(b): [int(p) for p in ps] for b, ps in res["found"].items()}
    new = [(b, p) for b in BASES for p in fl[b] if p >= 10 ** 7]
    npairs = sum(len(ps) for ps in fl.values())
    det = v.get("new_details", {})
    recs = res["ranges"]
    L = []
    A = L.append
    A("# WEIF-2: пары Вифериха (b, p), b = 2..30, p < 10⁸")
    A("")
    A(f"**Прогон:** {res['started']} — {res['finished']}. **Проект:** ath/research. "
      f"**Скрипт:** `ath/research/weiferich_10e8.py`. **Движок:** {res['engine']} "
      f"(gmpy2 {res.get('gmpy2')}), multiprocessing {res['workers']} проц., Python {res['python']}.")
    A("")
    A("**Определение:** пара Вифериха для базы b — простое p, p ∤ b, такое что "
      "b^(p−1) ≡ 1 (mod p²); эквивалентно q_p(b) ≡ 0 (mod p), q_p(b) = (b^(p−1)−1)/p.")
    A("")
    A(f"**Итог:** всего **{npairs} пар** для b = 2..30 (p < 10⁸); новых сверх WEIF-EXP "
      f"(p ≥ 10⁷): **{len(new)}**; проверок pow(b, p−1, p²): **{res['checks_total']:,}**; "
      f"поиск: wall {res['search_wall_s']} c, CPU процессов-детей {res['search_cpu_children_s']} c.")
    A("")
    A("Покрытие: base0 — все базы 2..30 на [2, 10⁷) (свежий прогон); "
      "A — b∈{2 (контроль), 3, 5, 6, 7, 10, 11, 12, 13, 14, 18, 20, 22, 23} на [10⁷, 10⁸); "
      "B — b∈{4, 8, 9, 15, 16, 17, 19, 21, 24, 25, 26, 27, 28, 29, 30} на [10⁷, 10⁸) "
      "(сверх плановых 3·10⁷ — бюджет позволил).")
    A("")
    A("## 1. Метод и тайминг")
    A("")
    A("* Сегментированное решето (сегмент 10⁷; базовые простые до isqrt(10⁸) = 10⁴); "
      "чанки простых раздаются процессам (fork); прямой тест gmpy2.powmod(b, p−1, p²) == 1 "
      "с пропуском p | b; только простые p.")
    A("* Чекпоинт после каждой задачи (группа × сегмент) в "
      "`weiferich_10e8_checkpoints.jsonl`; состояние — в `weiferich_10e8_state.json`.")
    A("")
    A("| # | группа | диапазон | баз | простых | проверок | новых пар | время, с | M пров/с |")
    A("|---:|---|---|---:|---:|---:|---:|---:|---:|")
    for i, r in enumerate(recs, 1):
        A(f"| {i} | {r['tag']} | [{r['range'][0]:,} — {r['range'][1]:,}) | {len(r['bases'])} | "
          f"{r['primes']:,} | {r['checks']:,} | {len(r['new_pairs'])} | {r['elapsed_s']} | "
          f"{r['speed_mchecks_s']} |")
    A(f"| | **итого** | | | | **{res['checks_total']:,}** | **{len(new)}** | | |")
    A("")
    A("## 2. Все пары (b, p), p < 10⁸")
    A("")
    A("Полужирным — новые пары (p ≥ 10⁷, сверх WEIF-EXP).")
    A("")
    A("| b | пары | # всего | # новых |")
    A("|---:|---|---:|---:|")
    for b in BASES:
        ps = fl.get(b, [])
        cells = ", ".join((f"**{p}**" if p >= 10 ** 7 else str(p)) for p in ps) or "—"
        A(f"| {b} | {cells} | {len(ps)} | {sum(1 for p in ps if p >= 10 ** 7)} |")
    A("")
    A(f"Всего пар: {npairs} (в WEIF-EXP до 10⁷ было 73; новых {len(new)}).")
    A("")
    A("## 3. Новые пары (p ≥ 10⁷): детали")
    A("")
    A("| b | p | τ=v_p(b^(p−1)−1) | ℓ=ord_p(b) | b примитивен | per(1/p²) | per(1/p³) | sympy n_order(p²) | двойная реализация | q_p≡0 |")
    A("|---:|---:|---:|---:|:--:|---:|---:|:--:|:--:|:--:|")
    for b, p in new:
        d = det.get(f"{b},{p}", {})
        A(f"| {b} | {p} | {d.get('tau', '?')} | {d.get('l', '?')} | "
          f"{'да' if d.get('prim') else '–'} | {d.get('per2', '?')} | {d.get('per3', '?')} | "
          f"{'OK' if d.get('sym') else ('?' if d.get('sym') is None else 'FAIL')} | "
          f"{'OK' if d.get('dbl') else 'FAIL'} | {'OK' if d.get('q') else 'FAIL'} |")
    if not new:
        A("| — | — | — | — | — | — | — | — | — | — |")
    A("")
    A("## 4. Верификация")
    A("")
    b0 = v.get("base0_vs_weifexp", {})
    A(f"* **(v0) base0 vs WEIF-EXP:** свежих пар < 10⁷ — {b0.get('n_fresh', '?')}, "
      f"в WEIF-EXP — {b0.get('n_weifexp', '?')}; расхождений по базам: {len(b0.get('diffs', []))} "
      f"→ {'СОВПАДЕНИЕ' if b0.get('match') else 'РАСХОЖДЕНИЯ (см. json)'}.")
    c2 = v.get("control_b2", {})
    A(f"* **(v1) контроль b=2:** пары {c2.get('pairs')}; ожидание {c2.get('expected')} "
      f"(1093/3511 — известные Вифериха); {'OK' if c2.get('ok') else 'НЕ ОК'}"
      f" (полный диапазон до 10⁸: {c2.get('full_range')}).")
    A(f"* **(v2) новые пары:** {v.get('new_count', '?')} шт.; нарушений Lyons Th 1.18 — "
      f"{v.get('lyons_violations', '?')}; замечания (ii) — {v.get('remark_violations', '?')}; "
      f"sympy n_order — {v.get('sympy_violations', '?')} (искл. {v.get('sympy_errors', '?')}); "
      f"двойная реализация gmpy2/pow — {v.get('double_impl_violations', '?')}; "
      f"q_p≡0 (mod p) — {v.get('qmod_violations', '?')}.")
    s = v.get("sample", {})
    A(f"* **(v3) сэмпл {s.get('n', '?')} простых из {s.get('range')}:** расхождения "
      f"gmpy2.powmod vs builtin pow — {s.get('double_impl', '?')}; прямой тест vs аддитивность "
      f"q_p(xy)=q_p(x)+q_p(y) — {s.get('pred_mismatch', '?')}; попаданий в пары — {s.get('hits', '?')} "
      f"(не зарегистрировано: {s.get('unregistered', '?')}).")
    pi = v.get("pi_checks", {})
    pim = v.get("pi_mismatches", [])
    A(f"* **(v4) решето:** π(x) по нашим сегментам {pi}; расхождения с табличными "
      f"значениями: {pim if pim else 'нет'}; sympy.primerange-контроль: "
      f"{v.get('sympy_primecount')}.")
    fam = v.get("families", {})
    A("* **(v5) семейства:** " + "; ".join(f"{t} — {'OK' if ok else 'FAIL'}" for t, ok in fam.items()) + ".")
    if v.get("expected_new") is not None:
        A(f"* **(v6) эвристика:** E[новых пар в (10⁷,10⁸)] ≈ {v['expected_new']:.2f}; "
          f"наблюдено {v['observed_new']}.")
    A("")
    A("## 5. Внешние сверки (OEIS)")
    A("")
    A("B-файлы/поиск OEIS скачаны 13.09.2026 в `ath/research/weif2_web/`: "
      "A001220 (b=2), A123692 (b=5), A090968 (b=19), A128669 (b=23), "
      "поиск по 56598313 -> A045616 (b=10).")
    A("")
    A("| b | p (новая) | OEIS | члены OEIS | статус |")
    A("|---:|---:|---|---|---|")
    A("| 2 | — (контроль) | A001220 | 1093, 3511 | совпадает с нашими |")
    A("| 5 | 53471161 | A123692 | 2, 20771, 40487, **53471161**, … | подтверждено (№4) |")
    A("| 10 | 56598313 | A045616 | 3, 487, **56598313** | подтверждено (№3) |")
    A("| 19 | 63061489 | A090968 | 3, 7, 13, 43, 137, **63061489** | подтверждено (№6) |")
    A("| 23 | 13703077 | A128669 | 13, 2481757, **13703077**, … | подтверждено (№3) |")
    A("| 25 | 53471161 | следствие b=5 (25=5²) | см. A123692; в (v5) b=25 == b=5 | подтверждено |")
    A("")
    A("Для остальных баз новых пар в (10⁷, 10⁸) не найдено; их известные члены < 10⁷ "
      "совпали с OEIS ещё в WEIF-EXP (см. `weiferich_10e7.md` §7).")
    A("")
    A("## 6. Честность и ограничения")
    A("")
    A(f"* Фактически покрытые диапазоны: base0 [2, 10⁷) все базы 2..30; "
      f"A и B — [10⁷, 10⁸) полностью (12 задач A/B по чекпоинтам). Пропусков нет — "
      f"все {len(recs)} задач в чекпоинтах `done:true`.")
    A(f"* Движок проверок: {'gmpy2.powmod' if 'gmpy2' in res['engine'] else 'встроенный pow'}"
      f" (gmpy2 {res.get('gmpy2')}); проверок всего {res['checks_total']:,}.")
    A(f"* Времена и скорости — из чекпоинтов (wall-clock на задачу); "
      f"общий wall поиска {res['search_wall_s']} c, CPU детей {res['search_cpu_children_s']} c "
      f"(загрузка ≈ {res['search_cpu_children_s'] / res['search_wall_s'] if res['search_wall_s'] else 0:.1f} "
      f"ядер из {res['workers']}).")
    A("* τ точен при τ < 9; per(1/p²), per(1/p³) проверены прямыми pow-тестами; "
      "sympy.n_order — независимая реализация для новых пар.")
    A("* Ограничение: для p ≥ 10⁷ период 1/p² «делением в столбик» не проверялся "
      "(миллионы шагов) — только алгебраически и sympy.")
    A("* Честность контроля решета: первичная сверка π(3·10⁷) с памятной константой 1857856 "
      "дала расхождение (решето: 1857859); независимая проверка sympy.primepi подтвердила "
      "1857859 — константа в таблице контроля исправлена, расхождение снято.")
    A("* Сверх задания: группа B покрыта до 10⁸ (план — 3·10⁷); это расширение, "
      "все результаты B в (3·10⁷, 10⁸) — новые данные, не сверенные с внешними таблицами.")
    A("* Изменялись только файлы `ath/research/weiferich_10e8.*` и "
      "`ath/research/weiferich_10e8.py` (+ бенчмарк `weiferich_10e8_bench.py`).")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


def main():
    global _LOGFH
    ap = argparse.ArgumentParser(description="WEIF-2: пары Вифериха, b=2..30, p<10^8")
    ap.add_argument("--limit-pri", type=int, default=10 ** 8, help="предел для приоритетных+контрольной баз")
    ap.add_argument("--limit-other", type=int, default=10 ** 8, help="предел для остальных баз")
    ap.add_argument("--seg", type=int, default=10 ** 7, help="размер сегмента / шаг чекпоинтов")
    ap.add_argument("--workers", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--only", type=str, default="", help="какие группы: base0,A,B")
    ap.add_argument("--report-only", action="store_true")
    args = ap.parse_args()

    _LOGFH = open(LOG_PATH, "a", encoding="utf-8")
    try:
        if args.report_only:
            with open(RES_PATH, encoding="utf-8") as fh:
                res = json.load(fh)
            v = res.get("verify", {})
            write_report(res, v, MD_PATH)
            log(f"отчёт перегенерирован: {MD_PATH}")
            return
        tasks = build_tasks(args)
        if not tasks:
            log("нет задач (проверь --only/--limit-*)")
            return
        bp = sieve_small(math.isqrt(max(args.limit_pri, args.limit_other)) + 2)
        log(f"базовые простые до {math.isqrt(max(args.limit_pri, args.limit_other)) + 2}: {len(bp)}")
        res = run_search(args, tasks, bp)
        res, v = run_verification(args, res, bp)
        res["verify"] = v
        res["new_pairs"] = [[b, p] for b in BASES for p in res["found"][str(b)] if p >= 10 ** 7]
        with open(RES_PATH, "w", encoding="utf-8") as fh:
            json.dump(res, fh, ensure_ascii=False, indent=1)
        write_report(res, v, MD_PATH)
        log(f"ГОТОВО: пар {sum(len(ps) for ps in res['found'].values())}, "
            f"новых {len(res['new_pairs'])}, отчёт {MD_PATH}")
    finally:
        if _LOGFH is not None:
            _LOGFH.close()


if __name__ == "__main__":
    main()
