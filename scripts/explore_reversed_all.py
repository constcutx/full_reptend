"""Research v5: reversed pairs over ALL m (not only coprime) - H10 phenomenon."""
import math


def frac_period_digits(num, den, base):
    seen = {}
    r = num % den
    pos = 0
    while r not in seen:
        seen[r] = pos
        r = (r * base) % den
        pos += 1
    start = seen[r]
    period = pos - start
    r = num % den
    for _ in range(start):
        r = (r * base) % den
    out = []
    for _ in range(period):
        r *= base
        out.append(r // den)
        r %= den
    return out


def find_reversed_D(base, maxD):
    found = []
    for D in range(3, maxD + 1):
        if math.gcd(D, base) != 1:
            continue
        p1 = frac_period_digits(1, D, base)
        L = len(p1)
        if L < 2:
            continue
        uniq = {}
        for m in range(1, D):
            d = tuple(frac_period_digits(m, D, base))
            if len(d) != L:
                continue  # only full-length periods
            uniq.setdefault(d, []).append(m)
        revs = 0
        pals = 0
        pairs = []
        for p in uniq:
            r = tuple(reversed(p))
            if r == p:
                pals += 1
            elif r in uniq:
                revs += 1
                if (r, p) not in [(q[1], q[0]) for q in pairs]:
                    pairs.append((p, r))
        if revs > 0 or pals > 0:
            found.append((D, L, len(uniq), len(pairs), pals, pairs[:3]))
    return found


def main():
    print("K. reversed pairs over ALL m (full-length periods), base 10, D <= 500:")
    f = find_reversed_D(10, 500)
    for (D, L, n, rp, pal, ex) in f:
        print(f"   D={D}: period={L}, distinct={n}, rev pairs={rp}, pals={pal}")
        for (p, r) in ex:
            ms = None
            print(f"      {''.join(map(str,p))} <-> {''.join(map(str,r))}")
    print("   sequence:", [x[0] for x in f])
    print()
    print("K2. same for base 7, D <= 500:")
    f7 = find_reversed_D(7, 500)
    print("   sequence:", [x[0] for x in f7])
    for (D, L, n, rp, pal, ex) in f7:
        print(f"   D={D}: period={L}, distinct={n}, rev pairs={rp}, pals={pal}")


if __name__ == "__main__":
    main()
