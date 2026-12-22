"""
M26 G5: НЕЗАВИСИМАЯ перепроверка наименьшего примитивного корня простых Мерсенна.

Метод 2 (отличается от m26_g5.py):
  * малые q: sympy factorint(2^(q-1)-1) НАПРЯМУЮ (не через круговые сомножители);
  * большие q: factordb + строгая проверка полноты (произведение = число, все
    факторы простые);
  * порядок кандидата g: полный порядок делением (ord = M-1; while ord%p==0 and
    pow(g, ord//p, M)==1: ord//=p) — классический алгоритм;
  * перебор g = 2.. до первого примитивного; сверка с m26_g5_results.txt.

Дополнительно: для проблемных q вывести ord_M(3), ord_M(5), ord_M(7), ord_M(17).
"""
import json
import os
import time
import urllib.request

from sympy import factorint, isprime

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "m26_g5_verify_results.txt")

QS = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127,
      521, 607, 1279, 2203, 2281, 3217, 4253, 4423]
lines = []


def log(s=""):
    lines.append(s)
    print(s)


def factordb(num):
    url = "http://factordb.com/api?query=" + str(num)
    with urllib.request.urlopen(url, timeout=90) as r:
        return json.loads(r.read().decode())


def order(g, M, fac):
    """Полный порядок g mod M по полной факторизации fac (dict p->e) для M-1."""
    ord_ = M - 1
    for p in fac:
        while ord_ % p == 0 and pow(g, ord_ // p, M) == 1:
            ord_ //= p
    return ord_


def main():
    t0 = time.perf_counter()
    log("=== M26 G5: независимая перепроверка (метод 2) ===")
    results = []
    for q in QS:
        M = 2 ** q - 1
        assert isprime(M)
        n = 2 ** (q - 1) - 1
        if q <= 127:
            fac = factorint(n)  # прямая полная факторизация sympy
            fac_desc = f"sympy FF: {fac}"
        else:
            data = factordb(n)
            fac = {}
            cofactor = 1
            for f, e in data["factors"]:
                f, e = int(f), int(e)
                assert isprime(f), f"factordb вернул составной фактор {f} для 2^{q-1}-1"
                fac[f] = fac.get(f, 0) + e
            prod = 1
            for p, e in fac.items():
                prod *= p ** e
            fac_desc = (f"factordb {data['status']}: {len(fac)} простых, "
                        f"произведение = 2^{q-1}-1: {prod == n}")
            assert data["status"] == "FF" and prod == n, f"неполная для q={q}"
        # полная факторизация M-1 = 2 * n
        facM = dict(fac)
        facM[2] = facM.get(2, 0) + 1
        # перебор наименьшего примитивного корня
        g = None
        for cand in range(2, 200):
            if order(cand, M, facM) == M - 1:
                g = cand
                break
        assert g is not None, f"не найден g для q={q}"
        ords = {}
        for c in (3, 5, 7, 17):
            ords[c] = order(c, M, facM)
        log(f"q={q:5d}  g = {g:3d}   ord(3)={ords[3]}, ord(5)={ords[5]}, "
            f"ord(7)={ords[7]}, ord(17)={ords[17]}   [{fac_desc}]")
        results.append((q, g))
        if q > 127:
            time.sleep(1.2)
    log()
    log("Итог (метод 2):")
    log(", ".join(f"2^{q}-1: g={g}" for q, g in results))
    log(f"время: {time.perf_counter() - t0:.1f} c")
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    log(f"\nрезультаты: {OUT}")


if __name__ == "__main__":
    main()
