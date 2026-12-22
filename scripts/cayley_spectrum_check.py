#!/usr/bin/env python3
"""cayley_spectrum_check.py — численная сверка к ath/lean/cayley_spectrum.lean
(CAYLEY-LEAN, LEANIFY §70/§69, агент A5).

Проверяет:
  §70: спектр абелева графа Кэли на (Z/p,+) равен DFT индикатора S;
       n = 17, S = {10, 10^{-1} = 12}; сверка eig(A) ↔ FFT(1_S) (max abs dev);
       симметризация T = S ∪ (−S), d = 4; max |λ| = 2cos(π/p) для направленного.
  §69: p = 31, S = {10, 10^{-1} = 28}, T = {3,10,21,28} (d = 4):
       max |λ| = 2cos(π/31) + 2cos(7π/31) ≈ 3.5073 > 2√3 ≈ 3.4641 — НЕ Рамануджан;
       точное значение реализуется на j = 5 (λ_5 < 0).
  Контроль: p = 61 (тоже нарушение), вещественность λ для симметричного T,
       дискретный лог: 3 — первообразный корень mod 31, 3^14 = 10, 10^15 = 1, 14^2 = 10.

Запуск: python3 ath/research/cayley_spectrum_check.py
Все ассерты зелёные ⟹ числа ниже согласованы с формализацией.
"""
import numpy as np

np.set_printoptions(precision=12)

ok = True
def check(name, cond, extra=""):
    global ok
    status = "OK " if cond else "FAIL"
    if not cond:
        ok = False
    print(f"[{status}] {name} {extra}")

def circulant_and_eigs(p, S):
    """A_{xy} = 1_S(y - x); eig(A) обычным numpy (не FFT)."""
    A = np.zeros((p, p), dtype=complex)
    for x in range(p):
        for s in S:
            A[x, (x + s) % p] += 1.0
    return A, np.linalg.eigvals(A)

def dft_indicator(p, S, j):
    w = np.exp(2j * np.pi / p)
    return sum(w ** ((s * j) % p) for s in S)

print("=" * 72)
print("[1] §70: n = 17, S = {10, 12} (10^{-1} = 12 mod 17)")
print("=" * 72)
p = 17
S = [10, 12]
check("10 * 12 = 1 (mod 17)", (10 * 12) % 17 == 1)
check("12 = 10^{-1}, NO symmetry (-10 = 7 ∉ S)", (-10) % 17 == 7 and 7 not in S)
A, eigs = circulant_and_eigs(p, S)
fft = np.array([dft_indicator(p, S, j) for j in range(p)])
dev = np.max(np.abs(np.sort(np.abs(eigs)) - np.sort(np.abs(fft))))
print(f"    max | |eig(A)| - |DFT(1_S)| | = {dev:.3e}")
check("|eig| ↔ |DFT| (направленный d=2)", dev < 1e-12)
mx = max(abs(fft[j]) for j in range(1, p))
print(f"    max_{{j≠0}} |λ_j| = {mx:.12f}   2cos(π/17) = {2*np.cos(np.pi/17):.12f}")
check("max|λ| = 2cos(π/17) (направленный)", abs(mx - 2 * np.cos(np.pi / 17)) < 1e-12)
T = sorted(set([s % p for s in S] + [(-s) % p for s in S]))
print(f"    T = S ∪ (−S) = {T}, d = {len(T)}")
AT, eigsT = circulant_and_eigs(p, T)
fftT = np.array([dft_indicator(p, T, j) for j in range(p)])
devT = np.max(np.abs(np.sort(eigsT.real) - np.sort(fftT.real)))
print(f"    max |eigvalsh(A_T) - Re DFT(1_T)| = {devT:.3e}")
check("eig ↔ Re DFT (симметричный d=4)", devT < 1e-12)
check("все λ_T вещественны", np.max(np.abs(eigsT.imag)) < 1e-12)
mxT = max(abs(fftT[j].real) for j in range(1, p))
print(f"    max_{{j≠0}} |λ_j(T)| = {mxT:.12f} vs 2√3 = {2*np.sqrt(3):.12f} -> Рамануджан Да")
check("17: d=4 Рамануджан", mxT <= 2 * np.sqrt(3))

print()
print("=" * 72)
print("[2] §69: p = 31, S = {10, 28}, T = {3,10,21,28} (d = 4)")
print("=" * 72)
p = 31
S = [10, 28]
T = sorted(set([s % p for s in S] + [(-s) % p for s in S]))
print(f"    T = {T}")
check("10 * 28 = 1 (mod 31)", (10 * 28) % 31 == 1)
check("T = {3,10,21,28}", T == [3, 10, 21, 28])
A, eigs = circulant_and_eigs(p, T)
fft = np.array([dft_indicator(p, T, j) for j in range(p)])
dev = np.max(np.abs(np.sort(eigs.real) - np.sort(fft.real)))
print(f"    max |eigvalsh(A) - Re DFT(1_T)| = {dev:.3e}")
check("eig ↔ Re DFT (p=31, d=4)", dev < 1e-12)
absl = np.abs(fft.real)
nontriv = [(j, absl[j]) for j in range(1, p)]
jmax, mxt = max(nontriv, key=lambda t: t[1])
print(f"    argmax (j ≠ 0) = {jmax} (и -j = {p-jmax}), max_{{j≠0}} |λ| = {mxt:.12f}")
exact = 2 * np.cos(np.pi / 31) + 2 * np.cos(7 * np.pi / 31)
print(f"    2cos(π/31) + 2cos(7π/31)      = {exact:.12f}")
check("λ_5 = -(2cos(π/31)+2cos(7π/31))",
      abs(fft[5].real + exact) < 1e-12 and abs(fft[5].imag) < 1e-12,
      f"(λ_5 = {fft[5]:.12f})")
print(f"    2√3 = {2*np.sqrt(3):.12f}   -> 3.5073 > 3.4641")
check("p=31: НЕ Рамануджан (max|λ| > 2√3)", absl[jmax] > 2 * np.sqrt(3))
top = sorted(range(p), key=lambda j: -absl[j])[:6]
print("    top-6 |λ_j|:", [(j, round(absl[j], 6)) for j in top])
print(f"    запас нарушения: {absl[jmax] - 2*np.sqrt(3):.6f}")

print()
print("=" * 72)
print("[3] Контроль: p = 61 (та же конструкция) и характер-суммы (Z/p)*")
print("=" * 72)
p = 61
S = [10, 55]
check("10 * 55 = 1 (mod 61)", (10 * 55) % 61 == 1)
T = sorted(set([s % p for s in S] + [(-s) % p for s in S]))
print(f"    T = {T}, d = {len(T)}")
absl = [abs(dft_indicator(p, T, j).real) for j in range(p)]
mx = max(absl[1:])
print(f"    max |λ| = {mx:.6f} > 2√3 = {2*np.sqrt(3):.6f} -> НЕ Рамануджан")
check("61: нарушение", mx > 2 * np.sqrt(3))

p = 31
print(f"    (Z/31)*: 3^14 mod 31 = {pow(3,14,31)}, 10^15 mod 31 = {pow(10,15,31)}, "
      f"14^2 mod 31 = {pow(14,2,31)}  (χ₂(10) = (10/31) = +1)")
check("10 = 3^14, ord(10) = 15 (QR-подгруппа)", pow(3, 14, 31) == 10 and pow(10, 15, 31) == 1)
check("(14)^2 = 10: 10 — квадратичный вычет mod 31", pow(14, 2, 31) == 10)
# мультипликативная группа (Z/31)*: λ_χ = χ(10)+χ(10^{-1}) = 2Re χ(10)
mult = [abs(2 * np.cos(2 * np.pi * 14 * k / 30)) for k in range(30)]
nontriv_mult = max(mult[k] for k in range(30) if k not in (0, 15))
print(f"    мультипликативный циркулянт d=2 (через dlog): max |λ_χ| (k≠0) = {max(mult):.6f} "
      f"(k=15: χ₂, λ=2 — равенство границе), k∉{{0,15}}: {nontriv_mult:.6f} "
      f"= 2cos(π/15) = {2*np.cos(np.pi/15):.6f} < 2 -> Рамануджан")
check("мультипликативный d=2: Рамануджан (max ≤ 2)",
      max(mult) <= 2 + 1e-12 and abs(nontriv_mult - 2 * np.cos(np.pi / 15)) < 1e-12)

print()
print("ИТОГ:", "все проверки зелёные" if ok else "ЕСТЬ FAIL!")
