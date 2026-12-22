# -*- coding: utf-8 -*-
"""
M29 (S77 follow-up): музыкальная теорема о ладах Кристоффеля.

Тезис: последовательность промежутков между сменами ДЕСЯТИЧНОЙ длины числа
a·b^n есть (механическое / штурмовское) слово наклона gamma(b) = 1/log10(b).
Формально:
  n_k(a) = min{ n : a·b^n >= 10^k }   (k-я смена длины),
  g_k    = n_{k+1} - n_k  =  floor((k+1)·gamma + c) - floor(k·gamma + c),
  c = log10(a)·gamma — конечный сдвиг (слово не зависит от a, только фаза).

Скрипт проверяет (ТОЧНОЙ целочисленной арифметикой, без плавающей точки там,
где это важно; Decimal — только для формулы сравнения):
 1) точное совпадение целочисленных промежутков с механическим словом
    floor((k+1)γ)-floor(kγ) для b=2,3,4;
 2) независимость хвоста слова от a (a=1,2,3,5,7);
 3) узоры: b=2 -> {3,4}, период-3 (3,3,4) = слово Кристоффеля наклона 10/3;
            b=3 -> {2,3}, период-10 (3,2^9) = слово Кристоффеля наклона 21/10;
            b=4 -> {1,2}, период-3 (1,2,2) = слово Кристоффеля наклона 5/3;
 4) штурмовскую сложность p(L)=L+1 (для b=4, L=2..10);
 5) окна длины 7 для b=4: суммы {11,12}; ТОЧНУЮ перепись всех 8 факторов,
    с мерами в замкнутой форме (5-3γ и 5γ-8) и классификацией по ладам;
 6) разбор утверждений «7 окон = 7 вращений» (b=2) и «b=4 даёт вращения
    лидийского 2,2,1,2,2,2,1» — с точным вердиктом;
 7) точную диатонику: слово наклона 12/7 = вращения (2,2,1,2,2,2,1),
    достигается при b = 10^(7/12) ≈ 3.831 (иррационально); ближайшая
    целая база — b=4;
 8) два точных целочисленных факта, из которых следует ВСЯ перепись b=4:
    4^5 = 1024 > 10^3 = 1000  и  4^8 = 65536 < 10^5 = 100000.
"""
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 200

# ---------- слова ладов (полутоновые шаги 7-ступенной диатоники) ----------
IONIAN = (2, 2, 1, 2, 2, 2, 1)      # мажор
DORIAN = (2, 1, 2, 2, 2, 1, 2)
PHRYGIAN = (1, 2, 2, 2, 1, 2, 2)
LYDIAN = (2, 2, 2, 1, 2, 2, 1)
MIXOLYDIAN = (2, 2, 1, 2, 2, 1, 2)
AEOLIAN = (2, 1, 2, 2, 1, 2, 2)     # натуральный минор
LOCRIAN = (1, 2, 2, 1, 2, 2, 2)

MODES = {
    IONIAN: "Ионийский (мажор)",
    DORIAN: "Дорийский",
    PHRYGIAN: "Фригийский",
    LYDIAN: "Лидийский",
    MIXOLYDIAN: "Миксолидийский",
    AEOLIAN: "Эолийский (минор)",
    LOCRIAN: "Локрийский",
}

# ---------- точная целочисленная арифметика ----------

def jumps_exact(a, b, k_max):
    """n_k = min{ n >= 0 : a*b^n >= 10^k }, k = 1..k_max. Точные целые."""
    out = []
    v = a            # a * b^n
    n = 0
    target = 10
    for _k in range(k_max):
        while v < target:
            v *= b
            n += 1
        out.append(n)
        target *= 10
    return out


def gaps_exact(a, b, k_max):
    """Промежутки g_k = n_{k+1} - n_k (k=1..k_max-1). Точные целые."""
    js = jumps_exact(a, b, k_max)
    return [js[i + 1] - js[i] for i in range(len(js) - 1)]


# ---------- механическое слово через Decimal ----------

def gamma_dec(b):
    ln10 = Decimal(10).ln()
    return Decimal(1) / (Decimal(b).ln() / ln10)   # 1 / log10(b)


def mech_word(b, K):
    """s_k = floor((k+1)*gamma) - floor(k*gamma), k=0..K (положительные -> int()=floor)."""
    g = gamma_dec(b)
    return [int((k + 1) * g) - int(k * g) for k in range(K + 1)]


def jumps_mech(b, K):
    """n_k = floor(k*gamma)+1 = ceil(k*gamma) (gamma иррационально)."""
    g = gamma_dec(b)
    return [int(k * g) + 1 for k in range(1, K + 1)]


def windows(word, L):
    return [tuple(word[i:i + L]) for i in range(len(word) - L + 1)]


def census(word, L, label):
    ws = windows(word, L)
    cnt = {}
    sums = {}
    for w in ws:
        cnt[w] = cnt.get(w, 0) + 1
        sums[w] = sum(w)
    print(f"  [{label}] L={L}: окон {len(ws)}, различных факторов {len(cnt)}"
          f" (Штурм требует p({L})={L+1})")
    for w in sorted(cnt, key=lambda w: (-cnt[w], w)):
        mode = MODES.get(w, "")
        print(f"      {w}  sum={sums[w]:2d}  x{cnt[w]:6d}  ({cnt[w]/len(ws)*100:5.2f}%)  {mode}")
    return cnt


# ---------- проверки ----------

def check_formula(b, K=200):
    """g_k(a) = ceil((k+1+c)·γ) - ceil(k+c·γ), c = -log10(a). Точное сравнение."""
    g = gamma_dec(b)
    ln10 = Decimal(10).ln()
    ok = True
    for a in (1, 2, 3, 5, 7):
        ge = gaps_exact(a, b, K)          # точные целые
        la = Decimal(a).ln() / ln10       # log10(a)
        for k in range(1, len(ge) + 1):
            val = ((k + 1 - la) * g).to_integral_value(rounding='ROUND_CEILING') \
                  - ((k - la) * g).to_integral_value(rounding='ROUND_CEILING')
            if int(val) != ge[k - 1]:
                ok = False
                print(f"    НЕСОВПАДЕНИЕ b={b} a={a} k={k}: exact={ge[k-1]} ceil-formula={int(val)}")
                break
        else:
            print(f"    b={b} a={a}: g_k = ceil((k+1-log10(a))γ) - ceil((k-log10(a))γ) — OK")
    print(f"  формула с фазой c=-log10(a): b={b} -> {'OK' if ok else 'FAIL'}")
    return ok


def check_tail_independence(b, K=60):
    # Локальный изоморфизм: слова разных a — РАЗНЫЕ ФАЗЫ того же штурмовского
    # слова (наклон один), т.е. наборы факторов длины L совпадают.
    tails = {}
    for a in (1, 2, 3, 5, 7):
        tails[a] = gaps_exact(a, b, K)
    base = gaps_exact(1, b, 400)          # длинный образец слова a=1
    L = 15
    base_factors = set(windows(base, L))
    ok = True
    for a in (2, 3, 5, 7):
        g = tails[a]
        fac = set(windows(g, L))
        ok_a = (fac <= base_factors)
        ok = ok and ok_a
        print(f"    b={b} a={a}: все {L}-факторы входят в слово a=1 — {'OK' if ok_a else 'FAIL'}")
    print(f"  локальный изоморфизм фаз (b={b}): {'OK' if ok else 'FAIL'}")
    return ok


def check_b4_window_census(N=200000):
    """Полная перепись 7-окон слова b=4 + сравнение с теоретическими мерами."""
    g = gamma_dec(4)
    gamma = g
    K = N + 8
    nks = jumps_mech(4, K)
    word = [nks[i + 1] - nks[i] for i in range(len(nks) - 1)]   # g_k, k=1..
    ws = windows(word, 7)
    cnt = {}
    for w in ws:
        cnt[w] = cnt.get(w, 0) + 1
    total = len(ws)

    # теоретические меры (в долях от полной орбиты, через замкнутые формы)
    t = {
        (1, 2, 1, 2, 2, 1, 2): 5 - 3 * gamma,
        (1, 2, 2, 1, 2, 1, 2): 5 - 3 * gamma,
        (1, 2, 2, 1, 2, 2, 1): 5 * gamma - 8,
        (2, 1, 2, 1, 2, 2, 1): 5 - 3 * gamma,
        (2, 1, 2, 2, 1, 2, 1): 5 - 3 * gamma,
        AEOLIAN: 5 * gamma - 8,
        (2, 2, 1, 2, 1, 2, 2): 5 - 3 * gamma,
        MIXOLYDIAN: 5 * gamma - 8,
    }
    print(f"  b=4: γ = 1/log10(4) = {gamma}")
    print(f"  5-3γ = {5 - 3 * gamma}  (дефектные окна),  5γ-8 = {5 * gamma - 8} (диатонические)")
    print(f"  7γ = {7 * gamma}  (средняя сумма 7 окон = 11.63, НЕ 12)")
    print(f"  Перепись 7-окон (N={total}):")
    mode_set_observed = set()
    for w in sorted(cnt, key=lambda w: (-cnt[w], w)):
        th = t.get(w)
        obs = cnt[w] / total
        mode = MODES.get(w, "")
        if mode:
            mode_set_observed.add(mode)
        print(f"      {w}  sum={sum(w)}  obs={obs*100:6.4f}%  theor={float(th)*100:6.4f}%  {mode}")
    diaton = sum(cnt[w] for w in cnt if w in MODES)
    sum12 = sum(cnt[w] for w in cnt if sum(w) == 12)
    sum11 = sum(cnt[w] for w in cnt if sum(w) == 11)
    print(f"  сумма=12: {sum12/total*100:.4f}% (теория 7γ-11 = {(7*gamma-11)*100:.4f}%)")
    print(f"  сумма=11: {sum11/total*100:.4f}% (теория 12-7γ = {(12-7*gamma)*100:.4f}%)")
    print(f"  диатонических вращений: {diaton/total*100:.4f}% (теория 10γ-16 = {(10*gamma-16)*100:.4f}%)")
    missing = set(MODES.values()) - mode_set_observed
    print(f"  встреченные лады: {sorted(mode_set_observed) or 'НЕТ'}")
    print(f"  НИКОГДА не встречаются: {sorted(missing)}")

    # частные проверки
    first7 = tuple(word[:7])
    print(f"  первые 7 промежутков b=4 (a=1): {first7}  sum={sum(first7)}  {MODES.get(first7, 'не лад')}")
    print(f"  первые 10 промежутков b=4: {tuple(word[:10])}")
    return cnt


def check_first_patterns():
    print("  Первые промежутки (от n=0, т.е. включая начальный):")
    for b, K in ((2, 30), (3, 30), (4, 20)):
        js = jumps_exact(1, b, K)
        with0 = [js[0]] + [js[i + 1] - js[i] for i in range(len(js) - 1)]
        print(f"    b={b}: {with0[:16]}")
        tail = [js[i + 1] - js[i] for i in range(len(js) - 1)]
        print(f"        хвост (без начального): {tail[:16]}")


def check_b2_b3_census():
    print("  Перепись окон b=2 (длина 7) и b=3 (длина 5):")
    for b, L, K in ((2, 7, 100000), (3, 5, 100000)):
        nks = jumps_mech(b, K + L)
        word = [nks[i + 1] - nks[i] for i in range(len(nks) - 1)]
        census(word, L, f"b={b}")
    # доминирующие периоды
    print("  Доминирующие периоды:")
    print("    b=2: (3,3,4) — слово Кристоффеля наклона 10/3 (3 окна суммы 10)")
    print("    b=3: (3,2,2,2,2,2,2,2,2,2) — слово Кристоффеля наклона 21/10 (10 окон суммы 21)")
    print("    b=4: (1,2,2) — слово Кристоффеля наклона 5/3 (3 окна суммы 5)")


def check_sturmian_complexity(b=4, Lmax=10, N=200000):
    nks = jumps_mech(b, N + Lmax)
    word = [nks[i + 1] - nks[i] for i in range(len(nks) - 1)]
    print(f"  Сложность p(L) слова b={b} (Штурм: p(L)=L+1):")
    for L in range(2, Lmax + 1):
        ws = windows(word, L)
        uniq = len(set(ws))
        print(f"    p({L}) = {uniq}  (ожидается {L+1})  {'OK' if uniq == L + 1 else 'FAIL'}")


def check_exact_diatonic():
    """Слово наклона 12/7 = точная диатоника; база b = 10^(7/12)."""
    p, q = 12, 7
    word = [(p * (k + 1)) // q - (p * k) // q for k in range(30)]
    ws = windows(word, 7)
    uniq = sorted(set(w for w in ws))
    print(f"  Слово наклона 12/7 (точное, рациональное): {tuple(word[:21])}")
    print(f"  Все 7-окна — вращения (2,2,1,2,2,2,1)? "
          f"{'ДА' if all(w in MODES for w in uniq) and len(uniq) == 7 else 'НЕТ'}")
    for w in uniq:
        print(f"      {w}  sum={sum(w)}  {MODES.get(w, '???')}")
    ln10 = Decimal(10).ln()
    b_star = ((Decimal(7) / Decimal(12)) * ln10).exp()
    print(f"  База: 10^(7/12) = {b_star}  (log10 = 7/12 = {Decimal(7)/Decimal(12)})")
    # иррациональность 10^(7/12): если (p/q)^12 = 10^7, то v_2 и v_5 — не кратные 12
    print("  Иррациональность: 10^7 = 2^7·5^7; если b^12 = 10^7, то 7 = v_2(b^12) кратно 12 — противоречие.")
    # ближайшая целая база
    print("  Ближайшие целые базы к 10^(7/12):")
    best = None
    for b in range(2, 11):
        gb = gamma_dec(b)
        d = abs(gb - Decimal(12) / Decimal(7))
        if best is None or d < best[0]:
            best = (d, b)
        print(f"    b={b}: γ={gb:.6f}  |γ-12/7|={d:.6f}")
    print(f"  БЛИЖАЙШАЯ ЦЕЛАЯ БАЗА: b={best[1]} (|γ-12/7|={best[0]:.6f})")


def check_exact_integer_facts():
    print("  Точные целочисленные факты, определяющие ВСЮ перепись b=4:")
    print(f"    4^5 = {4**5} > 10^3 = {10**3}  ->  γ < 5/3  (t1 = 5-3γ > 0)")
    print(f"    4^8 = {4**8} < 10^5 = {10**5}  ->  γ > 8/5  (все пороги упорядочены)")
    print(f"    Цепочка порогов: 0 < 5-3γ < 10-6γ < 2-γ < 7-4γ < 12-7γ < 4-2γ < 9-5γ < 1")
    g = gamma_dec(4)
    ts = [Decimal(0), 5 - 3 * g, 10 - 6 * g, 2 - g, 7 - 4 * g, 12 - 7 * g, 4 - 2 * g, 9 - 5 * g, Decimal(1)]
    print(f"    Значения порогов: {[f'{float(t):.6f}' for t in ts]}")
    ok = all(ts[i] < ts[i + 1] for i in range(len(ts) - 1))
    print(f"    Строго возрастает: {'OK' if ok else 'FAIL'}")


def main():
    print("=" * 78)
    print("M29: слово Кристоффеля промежутков смен десятичной длины a·b^n")
    print("=" * 78)
    print("\n[1] Формула механического слова (точные целые vs Decimal):")
    for b in (2, 3, 4):
        check_formula(b)
    print("\n[2] Независимость хвоста от множителя a:")
    for b in (2, 3, 4):
        check_tail_independence(b)
    print("\n[3] Первые узоры:")
    check_first_patterns()
    print("\n[4] Сложность (Штурм):")
    check_sturmian_complexity()
    print("\n[5] Переписи окон b=2 и b=3:")
    check_b2_b3_census()
    print("\n[6] ПЕРЕПИСЬ 7-ОКОН ДЛЯ b=4 (проверка гипотезы «вращения лидийского»):")
    check_b4_window_census()
    print("\n[7] Точная диатоника (наклон 12/7) и база 10^(7/12):")
    check_exact_diatonic()
    print("\n[8] Точные целочисленные факты:")
    check_exact_integer_facts()
    print("\n" + "=" * 78)
    print("ИТОГ: гипотеза «для b=4 узор = вращения лидийского» — см. раздел [6].")
    print("=" * 78)


if __name__ == "__main__":
    main()
