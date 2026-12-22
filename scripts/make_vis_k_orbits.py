#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_vis_k_orbits.py --- лист визуализации K-ORBITS:
орбитальные кольца k-х рептендов для p = 7 (k=1), 13 (k=2), 103 (k=3), 53 (k=4).

Точки кольца --- числители n = 1..p-1, расставленные в порядке ind_g(n)
(по часовой стрелке от верха); цвет --- номер орбиты j = ind_g(n) mod k
(орбиты O_j = g^j*<10> = классы дискретного логарифма mod k).
Отмечены: -1 = p-1 (квадратик, лежит в O_δ) и подписи чередования:
  ×g: O_j -> O_{j+1} (цикл порядка k);
  n -> p-n: O_j -> O_{j+δ}, δ = 0 (T чётно, самодополнение)
            или δ = k/2 (T нечётно, обмен орбит).

Данные (k, T, δ, периоды) --- из прогона ath/research/k_orbits.py
(k_orbits_results.txt). PIL, без внешних зависимостей.

Запуск: python3 ath/research/make_vis_k_orbits.py
Пишет: ath/docs/final/wnw/visuals/vis_k_orbits.png
"""
import math
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]          # .../wmw
OUT = ROOT / "ath" / "docs" / "final" / "wnw" / "visuals" / "vis_k_orbits.png"
FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
FONTB = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"

W, H = 1800, 1300
img = Image.new("RGB", (W, H), "white")
dr = ImageDraw.Draw(img)

def F(size, bold=False):
    return ImageFont.truetype(FONTB if bold else FONT, size)

def fit_text(x, y, s, size, bold=False, fill="#111111", maxw=None):
    """Рисует текст; при maxw — уменьшает кегль, пока не влезет."""
    f = F(size, bold)
    while maxw is not None and dr.textlength(s, font=f) > maxw and size > 9:
        size -= 1
        f = F(size, bold)
    dr.text((x, y), s, font=f, fill=fill)
    return size

# ------------------------------------------------------------------ данные
def factor_distinct(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f.append(n)
    return f

def order_mod(b, p):
    o = p - 1
    for q in factor_distinct(p - 1):
        while o % q == 0 and pow(b, o // q, p) == 1:
            o //= q
    return o

def primitive_root(p):
    phi = p - 1
    qs = factor_distinct(phi)
    g = 2
    while any(pow(g, phi // q, p) == 1 for q in qs):
        g += 1
    return g

def period(n, p, T):
    r = n
    out = []
    for _ in range(T):
        out.append((10 * r) // p)
        r = (10 * r) % p
    return out

PANELS = [7, 13, 103, 53]
PALETTE = ["#c62828", "#1565c0", "#2e7d32", "#f9a825", "#6a1b9a", "#00838f"]

# ------------------------------------------------------------------ заголовок
dr.text((56, 26), "K-ORBITS: орбитальные кольца k-х рептендов (база 10)",
        font=F(38, True), fill="#111111")
dr.text((56, 80),
        "точки n = 1..p−1 в порядке ind_g(n) (по часовой стрелке); цвет — орбита O_j = g^j·⟨10⟩",
        font=F(20), fill="#333333")
dr.text((56, 108),
        "×g:  O_j → O_{j+1}   (цикл порядка k);        n ↦ p−n:  O_j → O_{j+δ},   δ = 0 (T чётно)  или  δ = k/2 (T нечётно)",
        font=F(20), fill="#333333")

cell_w = W // 2
top = 170
cell_h = (H - top) // 2
ring_r = 190

for idx, p in enumerate(PANELS):
    col, row = idx % 2, idx // 2
    cx = col * cell_w + cell_w // 2
    cy = top + row * cell_h + 215
    T = order_mod(10, p)
    k = (p - 1) // T
    g = primitive_root(p)
    delta = ((p - 1) // 2) % k
    ind = {}
    v = 1
    for m in range(p - 1):
        ind[v] = m
        v = v * g % p
    pers = []
    for j in range(k):
        pers.append("".join(str(d) for d in period(pow(g, j, p), p, T)))
    R = ring_r
    # точки кольца
    for n in range(1, p):
        m = ind[n]
        a = -math.pi / 2 + 2 * math.pi * m / (p - 1)
        x = cx + R * math.cos(a)
        y = cy + R * math.sin(a)
        j = m % k
        c = PALETTE[j % len(PALETTE)]
        rr = 5 if p < 20 else (4 if p < 60 else 3)
        dr.ellipse([x - rr, y - rr, x + rr, y + rr], fill=c)
        if n == p - 1:  # -1
            dr.rectangle([x - 10, y - 10, x + 10, y + 10], outline="black", width=3)
            dr.text((x + 13, y - 11), "−1", font=F(19, True), fill="black")
    # стрелки ×g между орбитами (снаружи кольца)
    if k >= 2:
        rr = R + 40
        for j in range(k):
            a1 = -math.pi / 2 + 2 * math.pi * (j + 0.17) / k
            a2 = -math.pi / 2 + 2 * math.pi * (j + 0.83) / k
            x1 = cx + rr * math.cos(a1); y1 = cy + rr * math.sin(a1)
            x2 = cx + rr * math.cos(a2); y2 = cy + rr * math.sin(a2)
            dr.line([x1, y1, x2, y2], fill="#999999", width=2)
            aa = math.atan2(y2 - y1, x2 - x1)
            for s in (-0.5, 0.5):
                dr.line([x2, y2, x2 - 9 * math.cos(aa + s), y2 - 9 * math.sin(aa + s)],
                        fill="#999999", width=2)
    # заголовок панели (в две строки)
    par = "T чётно — самодополнение" if T % 2 == 0 else "T нечётно — обмен орбит"
    t1 = "p = %d:  k = %d,  T = %d  (%s)" % (p, k, T, par)
    t2 = "g = %d,   δ = ((p−1)/2) mod k = %d" % (g, delta)
    fit_text(col * cell_w + 50, top + row * cell_h + 14, t1, 23, True, maxw=cell_w - 90)
    fit_text(col * cell_w + 50, top + row * cell_h + 44, t2, 20, False, "#333333", maxw=cell_w - 90)
    # легенда орбит: по строке на орбиту; период не длиннее 20 знаков
    ly = cy + R + 30
    for j in range(k):
        c = PALETTE[j % len(PALETTE)]
        x0 = col * cell_w + 60
        yy = ly + j * 24
        dr.ellipse([x0, yy + 5, x0 + 13, yy + 18], fill=c)
        per = pers[j]
        if len(per) > 20:
            per = per[:20] + "…"
        lab = "O_%d:  период %s   (|O_%d| = %d = T)" % (j, per, j, T)
        fit_text(x0 + 20, yy, lab, 17, False, "#222222", maxw=cell_w - 100)
    # аннотация чередования (две строки)
    ay = ly + k * 24 + 6
    a1 = "×g: O_j → O_{j+1} по кругу (порядок k = %d)" % k
    if delta == 0:
        a2 = "n ↦ p−n: −1 ∈ O_0 ⇒ каждая орбита самодополнима (сдвиг T/2, 9-комплемент)"
    else:
        a2 = "n ↦ p−n: −1 ∈ O_δ ⇒ O_j ↔ O_{j+%d} (9-комплемент цифр)" % delta
    fit_text(col * cell_w + 60, ay, a1, 16, False, "#444444", maxw=cell_w - 100)
    fit_text(col * cell_w + 60, ay + 22, a2, 16, False, "#444444", maxw=cell_w - 100)

# подписи внизу
dr.text((56, H - 60),
        "○ данные: ath/research/k_orbits.py (k_orbits_results.txt): p<3000 δ-правило 0 нарушений; p<2000 ×g-цикл и ×(−1)-обмен 0 нарушений",
        font=F(17), fill="#555555")
dr.text((56, H - 34),
        "○ k=2: 30/30 формул X(g^j)=11·(Re/Im B_1,ψ4) при T чётно; k=3: 27/27 X(1)−X(g)+X(g²) = −11h",
        font=F(17), fill="#555555")

OUT.parent.mkdir(parents=True, exist_ok=True)
img.save(OUT)
print("written:", OUT)
