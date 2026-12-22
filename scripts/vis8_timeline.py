#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIS8 — ТАЙМЛАЙН ПРОЕКТА: волны 1..60+ и ключевые результаты (WMW/ath).

Горизонтальная временная лента: волны Lean-формализации 1–60 (+ отдельная
зона «13.09.2026 — после волн 60»), 27 меток ключевых событий, цвета по
направлениям (конвейеры h(−p)/h(−5p)/h(−2p), DFT-3/цифры, Дедекинд/BHK/
Variance/Girstmair, Zsigmondy-восстановление, Лежандр/вейвлеты, WN,
публикации/книга, инфраструктура/vision). Подписи вертикальные (90°), крупно.

Выход:
  ath/docs/final/wnw/visuals/vis8_timeline.png
Отчёт (расшифровка «волна → событие → источник»):
  ath/docs/final/wnw/visuals/vis8_report.md
Запуск:
  python3.14 ath/research/vis8_timeline.py     (matplotlib + numpy)

Источники меток и дат:
  ath/docs/last_progress.md (волны 54–60, инцидент §5, merge-цепочка §1);
  ath/docs/final/change_log.md (13.09: final/, книга, dft3_base2, WN, vision);
  ath/docs/RESTORE_VERIFICATION_20260912.md (охрана восстановления zsigmondy);
  ath/docs/WAVES59_60_STATUS.md (волны 59–60, инциденты среды);
  хронология волн: ath/docs/math_MASTER.md §V.2 + git-лог коммитов «wave…».
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

HERE = Path(__file__).resolve().parent                       # ath/research
OUTDIR = HERE.parent / "docs" / "final" / "wnw" / "visuals"   # ath/docs/final/wnw/visuals

# ----------------------------------------------------------------------------
# Палитра по направлениям
# ----------------------------------------------------------------------------
DIRS = {
    "h_p":    ("#14559e", "h(−p): конвейер classNumber (волны 22–23)"),
    "h_5p":   ("#2f7fc4", "h(−5p): K5pFinal (волны 40–44)"),
    "h_2p":   ("#5aa7dd", "h(−2p): K2pFinal (волны 45–49)"),
    "digits": ("#e07b0e", "DFT-3 / цифры / Zsigmondy (число-теория)"),
    "dedek":  ("#7d4fa8", "Дедекинд / BHK / Variance / Girstmair"),
    "rest":   ("#d62728", "Zsigmondy-охрана: инцидент восстановления 12.09"),
    "wave":   ("#2e9e35", "Лежандр / вейвлеты Хаара (волны 56–60)"),
    "wnw":    ("#0f8b8d", "WN «White-Noise Windows» (flat-spectrum)"),
    "pub":    ("#8c564b", "Публикации / книга / каталог final"),
    "infra":  ("#7f7f7f", "Инфраструктура / статусы / vision-день"),
}

# ----------------------------------------------------------------------------
# События: (x = волна/слот, сторона, полоса, направление, текст)
# x: 1..60 — волны; 62..70 — слоты дня 13.09.2026 (после волн 60)
# ----------------------------------------------------------------------------
EVENTS = [
    # ---- TOP: математика / Lean -------------------------------------------------
    dict(x=5,  side="top", lane=0, color="digits",
         text="Ранние волны 1–9 (≈07–08.09): сборка X = −(b+1)·h(−p); свёртки Эйзенштейна–Лерха"),
    dict(x=12, side="top", lane=1, color="digits",
         text="Волны 10–13 (08.09): DFT-3 для k=2,3,4 и общая; E-блок; Zsigmondy; RNagell, Kaprekar"),
    dict(x=16, side="top", lane=2, color="digits",
         text="Волны 15–17 (08.09): coeffIdentity K11/K23 безусловно; L(1, χ₂₃) = 3π/√23"),
    dict(x=20, side="top", lane=0, color="digits",
         text="Волны 18–21 (08–09.09): формула Дирихле L1 machine-checked; Zsigmondy BV"),
    dict(x=23, side="top", lane=1, color="h_p",
         text="★ h(−p): волны 22–23 (10.09) — main_theorem: classNumber(K_p) = h(−p) для всех p ≡ 3 (mod 4), БЕЗУСЛОВНО"),
    dict(x=25, side="top", lane=2, color="digits",
         text="Волны 24–25 (10.09): zsigmondy10_full — база-10 полностью; секции статьи 1–10; replay 144 rc=0"),
    dict(x=31, side="top", lane=3, color="dedek",
         text="Волны 30–32 (10–11.09): Girstmair-блок — coverage 36 теорем; B_χ = classNumber (giri_linked)"),
    dict(x=34, side="top", lane=0, color="dedek",
         text="Волны 33–35 (11.09): взаимность Дедекинда — пробел mathlib закрыт"),
    dict(x=36, side="top", lane=1, color="dedek",
         text="★ Variance Th.1 (q=2): variance_th1_goal_unconditional — σ² = T − (b−1)²h²/(p−1)², безусловно (волны 36–38)"),
    dict(x=44, side="top", lane=2, color="h_5p",
         text="★ h(−5p): K5pFinal.main_theorem_K5p — ФИНАЛ волны 44 (11.09), включая p = 3"),
    dict(x=49, side="top", lane=3, color="h_2p",
         text="★ h(−2p): main_theorem_K2p — ФИНАЛ волны 49 (11.09); волна 50 — октальные δ-суммы элементарно (без Берндта), Satz 11"),
    dict(x=51, side="top", lane=0, color="dedek",
         text="Волна 51 (12.09): Girstmair-1997 + Майе-1×1; field mapping — 130 работ Girstmair"),
    dict(x=52, side="top", lane=1, color="dedek",
         text="★ BHK (волна 52, 12.09): BKHClaim_all machine-checked — 12·s(a,b) = T + (a+a*)/b − 3; Виферих 64 пары; Sondow до 10⁵"),
    dict(x=56, side="top", lane=2, color="wave",
         text="Волна 56 (12.09): Лежандр legendre_transform (27 декл.) + Хаар wavelet_transform (77 декл.; мост к DFT-3, Миди = ×2)"),
    dict(x=57, side="top", lane=3, color="wave",
         text="Волна 57 (12.09): CWT Хаара wavelet_cwt; Лежандр-дополнение legendre_extra, f** = f"),
    dict(x=58, side="top", lane=0, color="wave",
         text="Волна 58 (12.09): CWT-пила φ·ψ; Лежандр-квадратичная legendre_quadratic"),
    dict(x=59, side="top", lane=1, color="wave",
         text="★ Волна 59 (12.09): инверсия пирамиды Хаара; ψ-тент; Фенхель–Моро; infConv (+4 файла, «мигание веток»)"),
    dict(x=60, side="top", lane=2, color="wave",
         text="Волна 60 (12–13.09): 2D-Хаар (2D-Парсеваль); инволюция Лежандра L(L(q)) = q"),
    dict(x=66, side="top", lane=3, color="digits",
         text="★ dft3_base2 (13.09): DFT-3 → b = 2, X = −3·h(−p); 240 строк, rc=0"),
    dict(x=68, side="top", lane=0, color="wnw",
         text="★ WN (13.09): «White-Noise Windows: flat-spectrum sequences and windows»; E1–E5: flatness ≈ e^(−γ), |X_k| = √p (Лежандр); волны W2–W5"),
    # ---- BOTTOM: процесс / публикации / инфраструктура --------------------------
    dict(x=27, side="bot", lane=0, color="pub",
         text="Волны 26–29 (10.09): main.pdf 155 стр., QA; 2-адическое семейство — 908 пар, 0 нарушений"),
    dict(x=39, side="bot", lane=1, color="pub",
         text="Волна 39 (11.09): пересборка PDF — 166 стр., 0 ошибок"),
    dict(x=53, side="bot", lane=0, color="rest",
         text="★ Волны 53–54 (12.09): критическое восстановление 12 файлов; zsigmondy §11 LTE (−1016 строк) из c30a712a5; 12/12 rc=0; охрана — RESTORE_VERIFICATION"),
    dict(x=55, side="bot", lane=1, color="infra",
         text="Волна 55 (12.09): last_progress.md — канон-статус: 183 файла, 6675 декл., sorry = 0"),
    dict(x=62, side="bot", lane=2, color="pub",
         text="13.09 (день 0): основание final/ — 8 статей + change_log; компиляция 18 OK; master_166_ru — 176 стр."),
    dict(x=64, side="bot", lane=0, color="pub",
         text="★ 13.09: книга — book.pdf 120 стр., 4 части / 14 глав (2 прогона pdflatex, 0 undefined refs)"),
    dict(x=70, side="bot", lane=1, color="infra",
         text="13.09: vision-день — image/image_ocr включены (ACTIVE_TOOL_NAMES), OCR-тест пройден; VN-VIS визуальные листы"),
]

TOP_LANES = {0: 0.530, 1: 0.655, 2: 0.780, 3: 0.905}
BOT_LANES = {0: 0.420, 1: 0.300, 2: 0.180}

RIBBON_Y0, RIBBON_Y1 = 0.489, 0.511
DOT_TOP, DOT_BOT = 0.5165, 0.4835

# даты по волнам (git-лог + math_MASTER §V.2; волны 1–9 — оценка по COMPILE_STATUS 07.09)
DATE_BANDS = [
    (0.6, 9.5,  "≈07–08.09", "#f6efe4"),
    (9.5, 17.5, "08.09",     "#efe6d6"),
    (17.5, 21.5, "08–09.09", "#f6efe4"),
    (21.5, 29.5, "10.09",    "#efe6d6"),
    (29.5, 50.5, "11.09",    "#f6efe4"),
    (50.5, 59.5, "12.09",    "#efe6d6"),
    (59.5, 60.5, "13.09",    "#f6efe4"),
    (60.5, 73.2, "13.09.2026 — после волн 60", "#fdeee0"),
]


def wrap(text: str, width: int = 15) -> str:
    """Мягкий перенос подписи под вертикальную (90°) ориентацию."""
    words = text.split()
    lines, cur = [], ""
    for w in words:
        if len(w) > width + 2:
            if cur:
                lines.append(cur)
                cur = ""
            while len(w) > width + 2:
                lines.append(w[: width + 2])
                w = w[width + 2:]
            if w:
                cur = w
            continue
        if not cur:
            cur = w
        elif len(cur) + 1 + len(w) <= width:
            cur = cur + " " + w
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return "\n".join(lines)


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 13,
        "mathtext.fontset": "dejavusans",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })

    fig = plt.figure(figsize=(32, 20), dpi=130)
    ax = fig.add_axes([0.025, 0.115, 0.95, 0.80])
    ax.set_xlim(-0.5, 74.5)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # ---- зона «после волн 60» -------------------------------------------------
    ax.add_patch(Rectangle((60.5, 0.10), 14.0, 0.86, facecolor="#fdf6ec",
                           edgecolor="#e3cfae", lw=1.2, zorder=0))
    ax.text(73.9, 0.55, "ДЕНЬ 13.09.2026\n(после волн 60)", rotation=90,
            ha="center", va="center", fontsize=14.5, color="#a0662a",
            fontweight="bold", zorder=5)

    # ---- центральная лента ----------------------------------------------------
    ax.add_patch(Rectangle((0.6, RIBBON_Y0), 72.6, RIBBON_Y1 - RIBBON_Y0,
                           facecolor="#f2f2f2", edgecolor="#9a9a9a", lw=1.2, zorder=1))
    ax.annotate("", xy=(60.6, 0.5), xytext=(0.7, 0.5),
                arrowprops=dict(arrowstyle="-|>", lw=3.2, color="#3a3a3a",
                                shrinkA=0, shrinkB=0), zorder=4)
    ax.annotate("", xy=(73.1, 0.5), xytext=(61.0, 0.5),
                arrowprops=dict(arrowstyle="-|>", lw=3.2, color="#a0662a",
                                shrinkA=0, shrinkB=0), zorder=4)

    # ---- волновая ось: тики и номера -----------------------------------------
    for w in range(1, 61):
        ax.plot([w, w], [RIBBON_Y0 - 0.011, RIBBON_Y0], color="#8a8a8a",
                lw=0.8, zorder=3)
    for w in (62, 64, 66, 68, 70):
        ax.plot([w, w], [RIBBON_Y0 - 0.011, RIBBON_Y0], color="#c08a4a",
                lw=1.0, zorder=3)
    for w in [1] + list(range(5, 61, 5)):
        ax.text(w, RIBBON_Y0 - 0.014, str(w), ha="center", va="top",
                fontsize=11.5, color="#444444", zorder=4)
    ax.text(30.5, 0.462, "волны Lean-формализации (номер волны — под риской)",
            ha="center", va="top", fontsize=12.5, color="#666666", style="italic", zorder=4)

    # ---- полосы дат -----------------------------------------------------------
    for x0, x1, label, col in DATE_BANDS:
        ax.add_patch(Rectangle((x0, 0.4375), x1 - x0, 0.021, facecolor=col,
                               edgecolor="#cdbb9e", lw=0.8, zorder=1))
        ax.text((x0 + x1) / 2.0, 0.448, label, ha="center", va="center",
                fontsize=11.5, color="#6b5638", zorder=3)

    # ---- разделитель зон ------------------------------------------------------
    ax.plot([60.5, 60.5], [0.12, 0.97], ls="--", lw=1.8, color="#c08a4a",
            alpha=0.9, zorder=3)
    ax.text(60.85, 0.155, "13.09.2026 →", rotation=90, ha="left", va="bottom",
            fontsize=12.5, color="#a0662a", zorder=5)

    # ---- события --------------------------------------------------------------
    n = 0
    label_artists = []
    for ev in EVENTS:
        n += 1
        color = DIRS[ev["color"]][0]
        x = float(ev["x"])
        if ev["side"] == "top":
            lane_y = TOP_LANES[ev["lane"]]
            ax.plot([x], [DOT_TOP], marker="o", ms=10, mfc=color, mec="white",
                    mew=1.3, zorder=7)
            ax.plot([x, x], [DOT_TOP, lane_y - 0.004], color=color, lw=1.1,
                    alpha=0.55, zorder=2)
            ax.text(x + 0.30, DOT_TOP + 0.002, str(n), color=color, fontsize=11,
                    ha="left", va="center", fontweight="bold", zorder=8)
            tag = f"ev{n}(x={x:g},top,lane{ev['lane']})"
            t = ax.text(x, lane_y, wrap(ev["text"]), rotation=90, ha="center",
                        va="bottom", fontsize=13, color=color, linespacing=1.12,
                        zorder=6)
            label_artists.append((tag, t))
        else:
            lane_y = BOT_LANES[ev["lane"]]
            ax.plot([x], [DOT_BOT], marker="o", ms=10, mfc=color, mec="white",
                    mew=1.3, zorder=7)
            ax.plot([x, x], [DOT_BOT, 0.462], color=color, lw=1.1,
                    alpha=0.55, zorder=2)
            ax.plot([x, x], [0.435, lane_y + 0.004], color=color, lw=1.1,
                    alpha=0.55, zorder=2)
            ax.text(x - 0.30, DOT_BOT, str(n), color=color, fontsize=11,
                    ha="right", va="center", fontweight="bold", zorder=8)
            tag = f"ev{n}(x={x:g},bot,lane{ev['lane']})"
            t = ax.text(x, lane_y, wrap(ev["text"]), rotation=90, ha="center",
                        va="top", fontsize=13, color=color, linespacing=1.12,
                        zorder=6)
            label_artists.append((tag, t))

    # ---- заголовок и легенда --------------------------------------------------
    fig.text(0.5, 0.968, "ТАЙМЛАЙН ПРОЕКТА WMW/ath: волны 1–60+ и ключевые результаты",
             ha="center", va="top", fontsize=28, fontweight="bold", color="#1a1a1a")
    fig.text(0.5, 0.938, "VIS8 · ≈07.09 → 13.09.2026 · Lean 4, mathlib @5aedf732, 0 sorry · "
                         "источники: last_progress.md / change_log.md / RESTORE_VERIFICATION_20260912.md / "
                         "WAVES59_60_STATUS.md (+ math_MASTER.md §V.2, git-лог «wave…»)",
             ha="center", va="top", fontsize=13.5, color="#555555")

    handles = [Patch(facecolor=c, edgecolor="none", label=lab)
               for c, lab in DIRS.values()]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=13.5,
               frameon=False, bbox_to_anchor=(0.5, 0.012), handlelength=1.2,
               columnspacing=1.4, handletextpad=0.6)
    fig.text(0.5, 0.082, "★ — вехи проекта · нумерация событий 1–27 → таблица расшифровки в vis8_report.md · "
                         "подписи вертикальные, цвета — по направлениям",
             ha="center", va="center", fontsize=11.5, color="#777777")

    # ---- самопроверка: пересечения подписей ----------------------------------
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [(tag, t.get_window_extent(renderer=renderer))
             for tag, t in label_artists]
    conflicts = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            t1, b1 = boxes[i]
            t2, b2 = boxes[j]
            if b1.overlaps(b2):
                dx = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
                dy = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
                if dx > 3 and dy > 3:
                    conflicts.append((t1, t2, round(dx, 1), round(dy, 1)))
    for c in conflicts:
        print("[overlap]", c)
    print(f"[VIS8] label boxes: {len(boxes)}, overlaps: {len(conflicts)}")

    out = OUTDIR / "vis8_timeline.png"
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"[VIS8] OK: {out} ({out.stat().st_size} B), событий: {len(EVENTS)}")


if __name__ == "__main__":
    main()
