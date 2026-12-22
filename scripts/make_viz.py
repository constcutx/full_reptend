#!/usr/bin/env python3
"""Визуализации периодов 1/p: Пэли-звёзды, решётка пар, DFT-спектры.
Сохраняет PNG в ath/docs/pictures/viz/."""
import os, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT = 'ath/docs/pictures/viz'
os.makedirs(OUT, exist_ok=True)

def period(P, b=10):
    r, ds, rs = 1, [], []
    while True:
        rs.append(r)
        ds.append((b * r) // P)
        r = (b * r) % P
        if r == 1:
            break
    return ds, rs

# ---------- 1. ПЭЛИ-ЗВЁЗДЫ: умножение r -> r*n mod P ----------
def paley_star(P, n, fname):
    fig, ax = plt.subplots(figsize=(6, 6), facecolor='#141824')
    ax.set_facecolor('#141824')
    # узлы на окружности
    ang = {r: 2 * math.pi * (r - 1) / (P - 1) for r in range(1, P)}
    pts = {r: (math.cos(a), math.sin(a)) for r, a in ang.items()}
    # рёбра r -> r*n
    for r in range(1, P):
        rr = (r * n) % P
        if rr == 0:
            continue
        x1, y1 = pts[r]; x2, y2 = pts[rr]
        # цвет по орбите: определяем компоненты (классы)
        ax.plot([x1, x2], [y1, y2], color='#4a6fa5', alpha=0.35, lw=0.7)
    # орбиты через union-find
    parent = {r: r for r in range(1, P)}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b):
        parent[find(a)] = find(b)
    for r in range(1, P):
        rr = (r * n) % P
        if rr:
            union(r, rr)
    comps = {}
    for r in range(1, P):
        comps.setdefault(find(r), []).append(r)
    colors = ['#2ecc71', '#e67e22', '#3498db', '#e74c3c', '#9b59b6', '#f1c40f']
    # рисуем узлы ОДИН раз по орбитам
    for ci, (root, members) in enumerate(comps.items()):
        col = colors[ci % len(colors)]
        for r in members:
            x, y = pts[r]
            ax.scatter([x], [y], s=130, color=col, zorder=6, edgecolors='white', linewidths=0.8)
            ax.text(x * 1.2, y * 1.2, str(r), color='#fff', fontsize=9, ha='center',
                    fontweight='bold', zorder=7)
    ax.set_title(f'Звезда умножения ×{n} mod {P}  ({len(comps)} орбит)',
                 color='#eee', fontsize=11)
    ax.set_aspect('equal'); ax.axis('off')
    fig.tight_layout(); fig.savefig(fname, dpi=110)
    plt.close(fig)
    print(f'{fname}: {len(comps)} орбит')

# ---------- 2. РЕШЁТКА ПАР (r_i, r_{i+1}) ----------
def lattice_pairs(P, fname):
    ds, rs = period(P)
    T = len(ds)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), facecolor='#141824')
    for ax in axes:
        ax.set_facecolor('#141824')
    # левая: пары остатков
    x = rs[:-1] + [rs[-1]]  # циклически
    ax = axes[0]
    ax.scatter(rs, rs[1:] + [rs[0]], s=6, color='#3498db', alpha=0.7)
    ax.set_title(f'Пары остатков (r_i, r_{{i+1}}), P={P}, T={T}', color='#eee', fontsize=10)
    ax.set_xlabel('r_i', color='#9aa3c0'); ax.set_ylabel('r_{i+1}', color='#9aa3c0')
    ax.tick_params(colors='#9aa3c0')
    # правая: пары цифр (d_i, d_{i+1}) + равномерность
    ax = axes[1]
    ax.hist2d(ds, ds[1:] + [ds[0]], bins=10, range=[[0, 10], [0, 10]],
              cmap='viridis')
    ax.set_title(f'Пары ЦИФР (d_i, d_{{i+1}}), P={P}', color='#eee', fontsize=10)
    ax.set_xlabel('d_i', color='#9aa3c0'); ax.set_ylabel('d_{i+1}', color='#9aa3c0')
    ax.tick_params(colors='#9aa3c0')
    fig.tight_layout(); fig.savefig(fname, dpi=110)
    plt.close(fig)
    print(f'{fname}: T={T}')

# ---------- 3. DFT-СПЕКТР ----------
def dft_spectrum(P, fname):
    ds, rs = period(P)
    T = len(ds)
    X = []
    for k in range(T):
        s = sum(d * complex(math.cos(2 * math.pi * k * n / T),
                            -math.sin(2 * math.pi * k * n / T)) for n, d in enumerate(ds))
        X.append(abs(s) ** 2)
    fig, ax = plt.subplots(figsize=(9, 4), facecolor='#141824')
    ax.set_facecolor('#141824')
    ks = range(T)
    colors = ['#e67e22' if X[k] > 0 else '#555' for k in ks]
    ax.bar(ks, X, color=colors, width=0.8)
    ax.set_title(f'DFT-спектр |X_k|² периода 1/{P} (T={T}; нули = чётные k, Миди)',
                 color='#eee', fontsize=10)
    ax.set_xlabel('k', color='#9aa3c0'); ax.set_ylabel('|X_k|²', color='#9aa3c0')
    ax.tick_params(colors='#9aa3c0')
    fig.tight_layout(); fig.savefig(fname, dpi=110)
    plt.close(fig)
    print(f'{fname}: T={T}')

# ---------- 4. МАРШРУТ ЦИФР (спираль) ----------
def digit_path(P, fname):
    ds, rs = period(P)
    T = len(ds)
    fig, ax = plt.subplots(figsize=(6, 6), facecolor='#141824')
    ax.set_facecolor('#141824')
    # путь: точки (i, d_i) соединённые; полярная спираль лучше:
    theta = np.linspace(0, 2 * math.pi * T / 10, T)  # T/10 оборотов?
    r = ds
    ax = plt.subplot(111, projection='polar')
    ax.set_facecolor('#141824')
    theta = [2 * math.pi * i / T for i in range(T)]
    ax.plot(theta + [theta[0]], ds + [ds[0]], color='#2ecc71', lw=1.2)
    ax.scatter(theta, ds, s=25, color='#3498db', zorder=5)
    ax.set_title(f'Цифры 1/{P} на окружности (T={T})', color='#eee', fontsize=11)
    ax.tick_params(colors='#9aa3c0')
    fig.tight_layout(); fig.savefig(fname, dpi=110)
    plt.close(fig)
    print(f'{fname}: T={T}')

# ===== ГЕНЕРАЦИЯ =====
# Пэли-звёзды: P=13 (k=2: ×10 даёт 2 звезды), P=17 (full: ×10 = 1 звезда), P=7
paley_star(13, 10, f'{OUT}/paley_13_x10.png')   # half: 2 орбиты
paley_star(13, 2, f'{OUT}/paley_13_x2.png')     # full: 1 орбита
paley_star(17, 10, f'{OUT}/paley_17_x10.png')   # full: 1 орбита
paley_star(47, 10, f'{OUT}/paley_47_x10.png')   # full: 1 орбита, 46 узлов

# Решётки пар
lattice_pairs(13, f'{OUT}/lattice_13.png')
lattice_pairs(97, f'{OUT}/lattice_97.png')

# DFT-спектры
dft_spectrum(7, f'{OUT}/dft_7.png')
dft_spectrum(19, f'{OUT}/dft_19.png')

# Маршруты цифр
digit_path(7, f'{OUT}/path_7.png')
digit_path(19, f'{OUT}/path_19.png')

print('\\nГОТОВО. Файлы в', OUT)
