#!/usr/bin/env python3
# k3p_reassess.py — K3P-REASSESS: численная переоценка конвейера K3p (h(−3p), D = −12p)
# после K6p (ground/qr/kd/basis готовы). Проверяет места, которые K3p переиспользует
# у K6p, и специфику K3p (ветвь 2 с корнем 1, parity_step 3p≡1 mod 4, χ₄ вместо χ₈).
#
# Запуск: cd ath/research && python3 k3p_reassess.py
# Все числа/тождества — 0 расхождений при корректности.
import sys, os, math, cmath
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b24_pipeline as B   # kronecker, number_of_classes, dirichlet_sum, jacobi, sieve_primes

def chi4(a):        # χ₄ = символ Кронекера (−4/·); 0 на чётных
    r = a % 4
    return 0 if r % 2 == 0 else (1 if r == 1 else -1)

def leg3(a):        # (a/3)
    r = a % 3
    return 0 if r == 0 else (1 if r == 1 else -1)

def legp(p, a):     # (a/p)
    r = a % p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1

def chi3p(p, a):    # chi3p(a) = χ₄(a)·(a/3)·(a/p)  [= (−12p/a) при p≡3 mod 4]
    return chi4(a) * leg3(a) * legp(p, a)

def chi6p(p, a):    # полный аналог K6pGround.chi6p: χ₄·χ₈·(a/3)·(a/p)
    r = a % 8
    chi8 = 0 if r % 2 == 0 else (1 if r in (1, 7) else -1)
    return chi4(a) * chi8 * leg3(a) * legp(p, a)

def report(ok, msg):
    print(("  OK   " if ok else "  FAIL ") + msg)
    return ok

def main():
    primes = [p for p in B.sieve_primes(600) if p > 3 and p % 4 == 3]
    primes = [p for p in primes][:40]          # p = 7..179 (p≡3 mod 4)
    allok = True

    print("=" * 78)
    print("§1. Характер: chi3p(p,a) = (−12p/a) на ПОЛНОМ периоде 12p")
    print("=" * 78)
    for p in primes[:12]:
        D = -12 * p
        bad = 0
        for a in range(12 * p):
            if chi3p(p, a) != B.kronecker(D, a):
                bad += 1
        allok &= report(bad == 0, "p=%2d  D=%5d  период 12p=%4d  расхождений=%d" % (p, D, 12 * p, bad))

    print()
    print("=" * 78)
    print("§2. QR-мост: корень f3 = X²+3p mod q  ⟺  chi3p(p,q) = 1   (q ∉ {2,3,p})")
    print("=" * 78)
    qs = [q for q in B.sieve_primes(80) if q > 3]
    bad = 0; tot = 0
    for p in primes[:12]:
        for q in qs:
            if q == p:
                continue
            roots = [x for x in range(q) if (x * x + 3 * p) % q == 0]
            pred = (chi3p(p, q) == 1)
            tot += 1
            if pred != (len(roots) > 0):
                bad += 1
    allok &= report(bad == 0, "QR-сверок=%d, расхождений=%d" % (tot, bad))

    print()
    print("=" * 78)
    print("§3. Ветвления K3p: q=2 (КОРЕНЬ 1 — отличие от K6p!), q=3, q=p")
    print("=" * 78)
    for p in primes[:8]:
        # f3 mod 2 = X²+1 = (X+1)² (двойной корень 1, в K6p был 0)
        r2 = [x for x in range(2) if (x * x + 3 * p) % 2 == 0]
        ok2 = (r2 == [1])
        # f3 mod 3 = X²; f3 mod p = X² (двойной корень 0)
        r3 = [x for x in range(3) if (x * x + 3 * p) % 3 == 0]
        rp = [x for x in range(p) if (x * x + 3 * p) % p == 0]
        allok &= report(ok2 and r3 == [0] and rp == [0],
                        "p=%2d: roots mod 2 = %s (ждём [1]); mod 3 = %s; mod p = %s" % (p, r2, r3, rp))

    print()
    print("=" * 78)
    print("§4. Гауссова сумма τ(χ_{−12p}) = i·√(12p)  (D3), τ(χ_{−24p}) = i·√(24p) (D6)")
    print("=" * 78)
    spf = B.spf_sieve(24 * 600 + 1)
    for p in [7, 11, 19, 23, 31, 43, 47, 71, 79, 83]:
        D3 = -12 * p
        chi = B.character_table(D3, spf)
        tau = B.gauss_sum(D3, chi)
        ratio = tau / (1j * math.sqrt(12 * p))
        ok = abs(ratio - 1) < 1e-9
        allok &= report(ok, "p=%2d: τ(χ_−12p)/(i√12p) = %+.9f%+.9f i" % (p, ratio.real, ratio.imag))
        D6 = -24 * p
        chi6 = B.character_table(D6, spf)
        tau6 = B.gauss_sum(D6, chi6)
        ratio6 = tau6 / (1j * math.sqrt(24 * p))
        ok6 = abs(ratio6 - 1) < 1e-9
        allok &= report(ok6, "p=%2d: τ(χ_−24p)/(i√24p) = %+.9f%+.9f i" % (p, ratio6.real, ratio6.imag))

    print()
    print("=" * 78)
    print("§5. S3, h(−3p) = −S3/(12p): сверка форм ↔ Дирихле")
    print("=" * 78)
    for p in [7, 11, 19, 23, 31, 43, 47, 71, 79, 83, 103, 107, 139, 151, 163]:
        D3 = -12 * p
        S3 = B.dirichlet_sum(D3, spf)
        h_dir = (-S3) // (12 * p)   # h = −S3/(12p), S3<0 → целое
        h_form = B.number_of_classes(D3)
        allok &= report(h_dir == h_form, "p=%3d: h(−%4d)=%d (S3=%d), формы=%d" % (p, 12 * p, h_dir, S3, h_form))

    print()
    print("=" * 78)
    print("§6. Связь K3p ↔ K6p: χ_{−12p}(a) = χ_{−24p}(a)·χ₈(a)  (полиномиальный слой)")
    print("=" * 78)
    for p in primes[:10]:
        bad = 0
        for a in range(1, 24 * p):
            if chi3p(p, a) != chi6p(p, a) * (0 if a % 2 == 0 else (1 if a % 8 in (1, 7) else -1)):
                bad += 1
        allok &= report(bad == 0, "p=%2d: расхождений=%d (полный период)" % (p, bad))

    print()
    print("=" * 78)
    print("§7. Спуск/parity_step: 4N = T² + 3p·t², t нечётно ⟹ t,T чётны (3p≡1 mod 4)")
    print("=" * 78)
    for p in [7, 11, 19, 23, 31, 43]:
        bad3 = 0; bad6 = 0
        for T in range(0, 60):
            for t in range(1, 60, 2):
                if (T * T + 3 * p * t * t) % 4 == 0:
                    bad3 += 1
                if (T * T + 6 * p * t * t) % 4 == 0:
                    bad6 += 1
        allok &= report(bad3 == 0 and bad6 == 0,
                        "p=%2d: 3p mod 4 = %d; (T^2+3p t^2) mod 4 == 0: %d раз; (T^2+6p t^2): %d (K6p-шаблон)" %
                        (p, 3 * p % 4, bad3, bad6))

    print()
    print("=" * 78)
    print("§8. Витрины K3p (из k3p6_recon §6.2): h(−84)=4, h(−132)=4, h(−228)=4, h(−852)=8")
    print("=" * 78)
    for p, h in [(7, 4), (11, 4), (19, 4), (71, 8)]:
        got = B.number_of_classes(-12 * p)
        allok &= report(got == h, "p=%2d: h(−%d) = %d (ожидалось %d)" % (p, 12 * p, got, h))

    print()
    print("=" * 78)
    print("ИТОГ: " + ("ВСЁ СОГЛАСОВАНО (0 расхождений)" if allok else "ЕСТЬ РАСХОЖДЕНИЯ — смотреть выше"))
    print("=" * 78)
    return 0 if allok else 1

if __name__ == "__main__":
    sys.exit(main())
