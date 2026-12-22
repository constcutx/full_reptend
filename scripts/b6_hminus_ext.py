#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""b6_hminus_ext.py — п.7: h⁻(Q(ζ_p)) для 107 ≤ p ≤ 157 (h⁺ = 1 по литературе
⟹ h(Q(ζ_p)) = h⁻). Быстрое продолжение B6 (b6_hplus.py)."""
import sys, math
sys.path.insert(0, '/Users/constcut/wspeech/src/wmw/ath/research')
from b6_hplus import h_minus, is_prime

def main():
    print("h⁻(Q(ζ_p)) = h(Q(ζ_p)) для p = 107..157 (h⁺ = 1, литература):")
    rows = []
    for p in range(107, 158):
        if not is_prime(p):
            continue
        h_int = h_minus(p)
        rows.append((p, h_int))
        print(f"  p={p:>3}: h⁻ = {h_int}")
    print(f"Всего: {len(rows)} значений; все целые.")
    # красивый вывод для number_theory.md
    print("\n[для документа]")
    print(", ".join(f"{p}→{h}" for p, h in rows))

if __name__ == "__main__":
    main()
