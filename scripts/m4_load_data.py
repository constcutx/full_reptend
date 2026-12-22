"""M4 (c(b1,b2) верификация): загрузка данных и пересчёт матрицы пересечений FR.

Пересчитывает |FR[b1] ∩ FR[b2]| из ath/research/multibase/periods_b{b}.txt
(b=2..17, LIMIT=100000, FR = период == P-1 и P >= 7) и сверяет с
ath/research/joint_fr_matrix.txt.
"""
import os

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "multibase")
BASES = list(range(2, 18))


def load_fr(b):
    """Множество full reptend простых для базы b (период == P-1, P >= 7)."""
    fr = set()
    path = os.path.join(OUT_DIR, f"periods_b{b}.txt")
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            P_str, t_str = line.split()
            P, t = int(P_str), int(t_str)
            if P >= 7 and t == P - 1:
                fr.add(P)
    return fr


def main():
    fr = {b: load_fr(b) for b in BASES}
    np_ = 9592

    print("Однобазовая плотность FR[b] (данные) vs теория:")
    print(f"{'b':>2} {'#FR':>5} {'доля':>8} {'#FR/9592':>10}")
    for b in BASES:
        print(f"{b:>2} {len(fr[b]):>5} {len(fr[b]) / np_:>8.4f}")

    # матрица пересечений
    mat = [[0] * len(BASES) for _ in range(len(BASES))]
    for i, b1 in enumerate(BASES):
        for j, b2 in enumerate(BASES):
            mat[i][j] = len(fr[b1] & fr[b2])

    print("\nПересчитанная матрица |FR[b1] ∩ FR[b2]|:")
    print("b1\\b2 " + " ".join(f"{b:>4}" for b in BASES))
    for i, b1 in enumerate(BASES):
        print(f"{b1:>4} " + " ".join(f"{mat[i][j]:>4}" for j in range(len(BASES))))

    # сверка с сохранённой матрицей
    mpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "joint_fr_matrix.txt")
    print("\nСверка с joint_fr_matrix.txt:")
    ok = True
    with open(mpath) as f:
        lines = [l for l in f if not l.startswith("#") and l.strip()]
    for line in lines:
        parts = line.split()
        b1 = int(parts[0])
        vals = [float(x) for x in parts[1:]]
        for b2, v in zip(BASES, vals):
            i, j = BASES.index(b1), BASES.index(b2)
            expected = round(v * np_)
            if abs(mat[i][j] - expected) > 0.6:
                ok = False
                print(f"  РАСХОЖДЕНИЕ b1={b1} b2={b2}: файл={v} ({expected}) "
                      f"пересчёт={mat[i][j]}")
    print("  OK: матрица совпадает с пересчётом" if ok else "  ЕСТЬ расхождения!")


if __name__ == "__main__":
    main()
