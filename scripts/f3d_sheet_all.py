#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""F3D-SHEET-FINAL — финальные контактные листы галереи 40 пресетов «3D Flowers» + сверка.

Собирает листы из АКТУАЛЬНЫХ PNG (после F3D-MORPH-2); подписи «N. id + формула» — КРУПНЕЕ
(F3D-SHEET-FINAL: id 28 px bold, формула 34 px mono, до 2 строк, плашка подписи 140 px).

Вход:
    ath/docs/final/wnw/flowers_gallery/<id>.png                     — 40 рендеров 900×900 (F3D-PRESETS)
    ath/docs/final/wnw/flowers_gallery/flowers_gallery_sheet_1..4.png — листы по 12 (от F3D-PRESETS)

Выход:
    ath/docs/final/wnw/flowers_gallery_sheet_all.png                — сводный лист 8×5, 40 миниатюр 336 px, подписи «id + формула»
    ath/docs/final/wnw/flowers_gallery/flowers_gallery_sheet_all.png — та же копия рядом с исходниками
    ath/research/f3d_sheet_report.md                                — отчёт: id → файл/размер, раскладка по листам

Проверки (независимо от f3d_gallery.py):
    • 40/40 PNG на месте, кадр ровно 900×900, вес > 2.5 КБ;
    • объект на кадре: «цветных» пикселей ≥ 2 %, bbox не касается границ (≥ 3 px), центроид в центральной зоне;
    • миниатюры существующих листов 1..4 сверяются ПОПИКСЕЛЬНО с текущими PNG (LANCZOS 336×336);
      при расхождении (или отсутствии) лист перегенерируется в том же оформлении, что и f3d_gallery.py;
    • покрытие: листы 1–4 — 12/12/12/4 = 40 пресетов, каждый id ровно один раз, пересечений нет;
    • md5-уникальность рендеров: 40/40.

Запуск: python3.14 ath/research/f3d_sheet_all.py   (нужны PIL + numpy; PySide6 не требуется)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import Counter
from datetime import date
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]
PRESETS_JSON = ROOT / "ath" / "docs" / "F3D_PRESETS.json"
GALLERY = ROOT / "ath" / "docs" / "final" / "wnw" / "flowers_gallery"
SHEET_ALL = ROOT / "ath" / "docs" / "final" / "wnw" / "flowers_gallery_sheet_all.png"
SHEET_ALL_COPY = GALLERY / "flowers_gallery_sheet_all.png"
REPORT = ROOT / "ath" / "research" / "f3d_sheet_report.md"

WIDTH = HEIGHT = 900            # кадр рендеров
BG_DIFF_THRESHOLD = 40          # |ΔR|+|ΔG|+|ΔB| от фона — «цветной» пиксель (как в f3d_gallery.py)
MIN_FRAC = 0.02                 # минимум «объектных» пикселей
MAX_CX_OFF = 0.28               # центроид: |cx − W/2| ≤ 0.28·W
MAX_CY_OFF = 0.32               # центроид: |cy − H/2| ≤ 0.32·H
MIN_MARGIN = 3                  # px до границы кадра
MIN_KB = 2.5                    # минимальный вес файла
DIFF_OK = 8.0                   # порог среднего |Δ| при сверке миниатюры листа с PNG (0..255)

DATE_STR = date.today().strftime("%d.%m.%Y")

# --- оформление: как в f3d_gallery.py (контактные листы; F3D-SHEET-FINAL — подписи крупнее) ---
THUMB = 336                     # миниатюра, px
CARD_W = 392
CAP_H = 140                     # плашка подписи (112 → 140: кегли крупнее)
CAP_ID_PX = 28                  # строка «N. id» (было 22)
CAP_ID_MIN = 18
CAP_FORMULA_PX = 34             # формула (было 27): mono, до 2 строк
CAP_FORMULA_MIN = 20
CAP_FORMULA_Y = 50              # отступ формулы от низа миниатюры, px
CAP_FORMULA_DY = 40             # шаг второй строки формулы, px
GAP = 14
PAD = 30
HEADER_H = 116
FOOTER_H = 46
COLS_ALL = 8                    # сводный лист: 8×5 = 40
COLS_SHEET = 4                  # листы 1..4: 4×3 = 12
PER_SHEET = 12
BG = (18, 24, 32)
CARD = (26, 36, 48)
BORDER = (52, 68, 86)
INK = (228, 236, 245)
DIM = (150, 168, 186)
ACCENT = (150, 190, 230)
FORMULA = (238, 245, 252)       # формульные подписи — светлее (F3D-MORPH-2)

FONT_DIR = Path("/usr/share/fonts/truetype/dejavu")
_fc: dict = {}


def font(size: int, bold: bool = False, mono: bool = False):
    key = (size, bold, mono)
    if key not in _fc:
        if mono:
            name = "DejaVuSansMono-Bold.ttf" if bold else "DejaVuSansMono.ttf"
        else:
            name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        try:
            _fc[key] = ImageFont.truetype(str(FONT_DIR / name), size)
        except OSError:  # pragma: no cover
            _fc[key] = ImageFont.load_default()
    return _fc[key]


def elide(draw: ImageDraw.ImageDraw, text: str, fnt, max_w: int) -> str:
    """Обрезает текст с «…», если не влезает."""
    if draw.textlength(text, font=fnt) <= max_w:
        return text
    tail = "…"
    while text and draw.textlength(text + tail, font=fnt) > max_w:
        text = text[:-1]
    return text + tail


def fit_font(draw, text, max_w, size=22, min_size=14, bold=False, mono=False):
    while size > min_size:
        f = font(size, bold=bold, mono=mono)
        if draw.textlength(text, font=f) <= max_w:
            return f
        size -= 1
    return font(min_size, bold=bold, mono=mono)


def formula_lines(draw, text, max_w, size):
    """Разбивка формулы на 1–2 строки по пробелам (F3D-MORPH-2: крупные подписи)."""
    f = font(size, mono=True)
    if draw.textlength(text, font=f) <= max_w:
        return [text]
    parts = text.split(" ")
    if len(parts) < 2:
        return [text]
    best = None
    for k in range(1, len(parts)):
        a = " ".join(parts[:k])
        b = " ".join(parts[k:])
        worst = max(draw.textlength(a, font=f), draw.textlength(b, font=f))
        if best is None or worst < best[0]:
            best = (worst, a, b)
    if best and best[0] <= max_w:
        return [best[1], best[2]]
    return [text]

def draw_formula(draw, text, cx, cy, max_w, color, size=CAP_FORMULA_PX, dy=CAP_FORMULA_DY):
    """Формула под миниатюрой: кегль size (F3D-SHEET-FINAL — крупный);
    при нехватке ширины — 2 крупные строки. Возвращает число строк."""
    f = font(size, mono=True)
    lines = formula_lines(draw, text, max_w, size)
    if len(lines) == 2:
        draw.text((cx, cy), lines[0], font=f, fill=color, anchor="ma")
        draw.text((cx, cy + dy), lines[1], font=f, fill=color, anchor="ma")
        return 2
    f2 = fit_font(draw, text, max_w, size=size, min_size=CAP_FORMULA_MIN, mono=True)
    draw.text((cx, cy), text, font=f2, fill=color, anchor="ma")
    return 1


# ---------------------------------------------------------------------------
# Пиксель-анализ PNG пресета (пороговые значения — как в f3d_gallery.py)
# ---------------------------------------------------------------------------
def analyze_png(path: Path) -> dict:
    res: dict = {"file_kb": path.stat().st_size / 1024.0 if path.exists() else 0.0}
    try:
        with Image.open(path) as src:
            im = src.convert("RGB")
    except Exception as e:
        res.update(ok=False, errors=["не открывается: " + str(e)])
        return res
    w, h = im.size
    res["w"], res["h"] = w, h
    res["ok_size"] = (w == WIDTH and h == HEIGHT)
    res["ok_weight"] = res["file_kb"] > MIN_KB

    a = np.asarray(im, dtype=np.int16)
    bg = a[4, 4].astype(np.int16)
    diff = np.abs(a - bg).sum(axis=2)
    mask = diff > BG_DIFF_THRESHOLD
    n = int(mask.sum())
    res["bg"] = [int(x) for x in bg]
    res["px"] = n
    res["frac"] = n / float(w * h)
    if n > 0:
        ys, xs = np.nonzero(mask)
        minx, maxx = int(xs.min()), int(xs.max())
        miny, maxy = int(ys.min()), int(ys.max())
        cx, cy = float(xs.mean()), float(ys.mean())
        res["bbox"] = [minx, miny, maxx, maxy]
        res["centroid"] = [round(cx, 1), round(cy, 1)]
        res["margins"] = {"l": minx, "t": miny, "r": w - 1 - maxx, "b": h - 1 - maxy}
        res["ok_nonempty"] = res["frac"] >= MIN_FRAC
        res["ok_center"] = (abs(cx - w / 2.0) <= MAX_CX_OFF * w
                            and abs(cy - h / 2.0) <= MAX_CY_OFF * h)
        res["ok_unclipped"] = min(res["margins"].values()) >= MIN_MARGIN
    else:
        res.update(bbox=None, centroid=None, margins=None,
                   ok_nonempty=False, ok_center=False, ok_unclipped=False)

    res["ok"] = bool(res.get("ok_size") and res.get("ok_weight")
                     and res.get("ok_nonempty") and res.get("ok_center")
                     and res.get("ok_unclipped"))
    return res


def load_items() -> list:
    """40 пресетов в порядке F3D_PRESETS.json + анализ их PNG."""
    presets = json.loads(PRESETS_JSON.read_text(encoding="utf-8"))
    items = []
    for i, p in enumerate(presets, 1):
        png = GALLERY / (p["id"] + ".png")
        exists = png.exists()
        an = analyze_png(png) if exists else {"ok": False, "file_kb": 0.0,
                                              "errors": ["нет файла"]}
        md5 = hashlib.md5(png.read_bytes()).hexdigest() if exists else None
        items.append({"i": i, "id": p["id"], "name": p["name_ru"], "formula": p["formula"],
                      "family": p.get("family", ""), "png": str(png), "a": an,
                      "md5": md5, "ok": bool(an.get("ok")), "exists": exists})
    return items


# ---------------------------------------------------------------------------
# Рендер сетки контактного листа
# ---------------------------------------------------------------------------
def grid_size(cols: int, n: int):
    rows_n = math.ceil(n / cols)
    W = PAD * 2 + cols * CARD_W + (cols - 1) * GAP
    H = HEADER_H + rows_n * (THUMB + CAP_H + GAP) + FOOTER_H + PAD
    return W, H, rows_n


def render_grid(items, cols: int, out_path: Path, title: str, subtitle: str,
                footer: str, mono2: bool = False):
    W, H, rows_n = grid_size(cols, len(items))
    img = Image.new("RGB", (W, H), BG)
    draw = ImageDraw.Draw(img)
    draw.text((W // 2, 38), title, font=font(36 if cols > 4 else 34, bold=True),
              fill=INK, anchor="mm")
    draw.text((W // 2, 80), subtitle, font=font(21 if cols > 4 else 20),
              fill=ACCENT, anchor="mm")
    for i, r in enumerate(items):
        cx = PAD + (i % cols) * (CARD_W + GAP)
        cy = HEADER_H + (i // cols) * (THUMB + CAP_H + GAP)
        draw.rounded_rectangle([cx, cy, cx + CARD_W, cy + THUMB + CAP_H],
                               radius=6, fill=CARD, outline=BORDER, width=1)
        p = Path(r["png"])
        if p.exists():
            with Image.open(p) as src:
                th = src.convert("RGB")
                scale = min(THUMB / th.width, THUMB / th.height)
                tw, thh = max(1, round(th.width * scale)), max(1, round(th.height * scale))
                th = th.resize((tw, thh), Image.LANCZOS)
            img.paste(th, (cx + (CARD_W - tw) // 2, cy + (THUMB - thh) // 2))
        line1 = f"{r['i']}. {r['id']}"
        f1 = fit_font(draw, line1, CARD_W - 16, size=CAP_ID_PX, min_size=CAP_ID_MIN, bold=True)
        draw.text((cx + CARD_W // 2, cy + THUMB + 12), line1, font=f1, fill=INK, anchor="ma")
        if mono2:
            draw_formula(draw, r["formula"], cx + CARD_W // 2, cy + THUMB + CAP_FORMULA_Y,
                         CARD_W - 16, FORMULA, size=CAP_FORMULA_PX, dy=CAP_FORMULA_DY)
        else:
            f2 = fit_font(draw, r["name"], CARD_W - 16, size=24, min_size=15)
            draw.text((cx + CARD_W // 2, cy + THUMB + 42),
                      elide(draw, r["name"], f2, CARD_W - 16), font=f2, fill=INK, anchor="ma")
    draw.text((W // 2, H - FOOTER_H // 2), footer, font=font(16), fill=DIM, anchor="mm")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    img.save(out_path, "PNG", optimize=True)
    del img  # отпускаем память до сверки
    return (W, H)


# ---------------------------------------------------------------------------
# Сверка существующего листа с текущими PNG: миниатюры должны совпадать попиксельно
# ---------------------------------------------------------------------------
def verify_sheet(sheet_path: Path, items, cols: int) -> dict:
    res: dict = {"mismatch": []}
    try:
        with Image.open(sheet_path) as s:
            im = s.convert("RGB")
    except Exception as e:
        res.update(ok=False, error="не открывается: " + str(e))
        return res
    exp = grid_size(cols, len(items))
    res["dims"] = im.size
    res["expected_dims"] = (exp[0], exp[1])
    res["ok_dims"] = im.size == (exp[0], exp[1])
    for i, r in enumerate(items):
        cx = PAD + (i % cols) * (CARD_W + GAP) + (CARD_W - THUMB) // 2
        cy = HEADER_H + (i // cols) * (THUMB + CAP_H + GAP)
        cell = im.crop((cx, cy, cx + THUMB, cy + THUMB))
        with Image.open(r["png"]) as src:
            ref = src.convert("RGB").resize((THUMB, THUMB), Image.LANCZOS)
        d = np.abs(np.asarray(cell, dtype=np.int16) - np.asarray(ref, dtype=np.int16))
        mad = float(d.mean())
        if mad > DIFF_OK:
            res["mismatch"].append({"id": r["id"], "mad": round(mad, 2)})
    res["ok"] = bool(res["ok_dims"] and not res["mismatch"])
    return res


# ---------------------------------------------------------------------------
# Отчёт
# ---------------------------------------------------------------------------
def write_report(items, sheet_records, sheet_all, extras, coverage, args) -> None:
    n_ok = sum(1 for r in items if r["ok"])
    kb = [r["a"].get("file_kb", 0.0) for r in items]
    fr = [r["a"].get("frac", 0.0) for r in items]
    md5s = [r["md5"] for r in items if r["md5"]]
    n_unique = len(set(md5s))
    dup_groups: dict = {}
    for r in items:
        if r["md5"]:
            dup_groups.setdefault(r["md5"], []).append(r["i"])
    dup_groups = {k: v for k, v in dup_groups.items() if len(v) > 1}

    L = []
    L.append("# F3D-SHEET-FINAL — контактные листы галереи «3D Flowers» (40 пресетов)")
    L.append("")
    L.append(f"**Дата:** {DATE_STR} · **Скрипт:** `ath/research/f3d_sheet_all.py` · "
             f"**Вход:** `ath/docs/final/wnw/flowers_gallery/` (F3D-PRESETS) · "
             f"**Каталог пресетов:** `ath/docs/F3D_PRESETS.json`")
    L.append("")
    L.append("## Сводка")
    L.append("")
    L.append(f"- PNG на месте: **{n_ok}/{len(items)}** (900×900, статичный кадр, HUD скрыт);")
    cover_str = "/".join(str(c) for c in coverage["counts"])
    cov_ok = coverage["ok"]
    L.append(f"- покрытие листов 1–{len(sheet_records)}: **{cover_str} = {coverage['total']}/"
             f"{coverage['n_expected']}** — " + ("каждый пресет ровно один раз, пересечений нет ✅;"
             if cov_ok else f"⚠ дубли: {coverage['duplicates'] or '—'}; пропущены: "
                            f"{coverage['missing'] or '—'};"))
    L.append("- подписи F3D-SHEET-FINAL (крупнее): «N. id» 28 px bold + формула 34 px mono "
             "(длинные — в 2 строки), плашка подписи 140 px; сводный лист — также «id + формула»;")
    L.append(f"- вес файлов: {min(kb):.0f}–{max(kb):.0f} КБ; «объектная» доля пикселей: "
             f"{min(fr)*100:.1f}–{max(fr)*100:.1f} %;")
    L.append(f"- сводный лист: `{rel(SHEET_ALL)}` — {sheet_all['dims'][0]}×{sheet_all['dims'][1]} px, "
             f"сетка {COLS_ALL}×{math.ceil(len(items)/COLS_ALL)}, {len(items)} миниатюр ×{THUMB} px, "
             f"вес {sheet_all['mb']:.2f} МБ" + (" (копия: `" + rel(SHEET_ALL_COPY) + "`)" if sheet_all.get("copy") else "") + ";")
    for rec in sheet_records:
        st = "миниатюры совпадают с PNG ✅" if rec.get("ok") and not rec.get("regenerated") \
            else ("перегенерирован" + (", сверка ok ✅" if rec.get("ok") else "; ⚠️ сверка не прошла"))
        L.append(f"- лист {rec['k']}: `{rel(Path(rec['file']))}` — {rec.get('dims', ('?', '?'))[0]}×"
                 f"{rec.get('dims', ('?', '?'))[1]} px, пресеты {rec['first']}–{rec['last']} "
                 f"({rec['n']} шт) — {st};")
    if n_unique == len(items):
        L.append(f"- уникальных изображений по md5: **{n_unique} из {len(items)}** — все рендеры различны;")
    else:
        L.append(f"- уникальных изображений по md5: **{n_unique} из {len(items)}** "
                 f"(дословные дубли формул — свойство каталога, см. `ath/docs/f3d_gallery_report.md`);")
    if extras:
        L.append(f"- ⚠️ посторонние PNG в каталоге галереи: {', '.join('`' + e + '`' for e in extras)};")
    else:
        L.append("- посторонних PNG в каталоге галереи нет (кроме листов и `checks/lamium_brackets.png`);")
    L.append("- проверки: файл не пустой · кадр ровно 900×900 · объект ≥ 2 % кадра · "
             "центроид в центральной зоне · bbox ≥ 3 px от границ.")
    L.append("")
    L.append("## Раскладка: что на каком листе")
    L.append("")
    for rec in sheet_records:
        ids = [r["id"] for r in rec["items"]]
        L.append(f"- **Лист {rec['k']}** (`{Path(rec['file']).name}`, {rec.get('dims', ('?','?'))[0]}×"
                 f"{rec.get('dims', ('?','?'))[1]}), пресеты {rec['first']}–{rec['last']}: " + ", ".join(ids) + ";")
    rows_all = math.ceil(len(items) / COLS_ALL)
    L.append(f"- **Сводный лист** (`{SHEET_ALL.name}`, {COLS_ALL}×{rows_all}):")
    for r in range(rows_all):
        chunk = items[r * COLS_ALL:(r + 1) * COLS_ALL]
        if chunk:
            L.append(f"  - ряд {r + 1}: " + ", ".join(f"{c['i']}. {c['id']}" for c in chunk) + ";")
    L.append("")
    L.append("## Покрытие и уникальность (F3D-SHEET-FINAL)")
    L.append("")
    L.append(f"- листы 1–{len(sheet_records)}: **{cover_str}** = {coverage['total']}/"
             f"{coverage['n_expected']} пресетов — " + ("каждый id ровно один раз, "
             "пересечений между листами нет ✅" if cov_ok else
             f"⚠ дубли: {coverage['duplicates'] or '—'}; не показаны: {coverage['missing'] or '—'}") + ";")
    L.append(f"- уникальных PNG по md5: **{n_unique} из {len(items)}**"
             + (" ✅" if n_unique == len(items) else " ⚠") + ";")
    L.append("- стиль листов синхронен с `ath/research/f3d_gallery.py`: плашка 140 px, "
             "id 28 px bold, формула 34 px mono (до 2 строк).")
    L.append("")
    L.append("## Пресеты → файлы")
    L.append("")
    L.append("| # | id | Название | Файл | px | КБ | md5 (8) | Лист | Поз. на листе | Сводный лист |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for r in items:
        a = r["a"]
        md5 = (r["md5"] or "—")[:8]
        rec = next(s for s in sheet_records if s["first"] <= r["i"] <= s["last"])
        pos = r["i"] - rec["first"] + 1
        row = (pos - 1) // COLS_SHEET + 1
        col = (pos - 1) % COLS_SHEET + 1
        rrow = (r["i"] - 1) // COLS_ALL + 1
        rcol = (r["i"] - 1) % COLS_ALL + 1
        L.append(f"| {r['i']} | `{r['id']}` | {r['name']} | `flowers_gallery/{Path(r['png']).name}` | "
                 f"{a.get('w','?')}×{a.get('h','?')} | {a.get('file_kb',0):.0f} | `{md5}` | "
                 f"{rec['k']} | {pos}/{rec['n']} (ряд {row}, кол {col}) | R{rrow}C{rcol} |")
    L.append("")
    L.append("## Проверка листов")
    L.append("")
    L.append("| Лист | Файл | Размер, px | Изображений | Вес, МБ | Сверка миниатюр с PNG | Статус |")
    L.append("|---|---|---|---|---|---|---|")
    for rec in sheet_records:
        p = Path(rec["file"])
        mb = p.stat().st_size / 1e6 if p.exists() else 0.0
        n_mis = len(rec.get("mismatch", []))
        check = "0 расхождений ✅" if rec.get("ok") else f"⚠️ {n_mis} расхождений"
        status = "оставлен как есть" if not rec.get("regenerated") else "перегенерирован"
        L.append(f"| {rec['k']} | `{rel(p)}` | {rec.get('dims', ('?','?'))[0]}×{rec.get('dims', ('?','?'))[1]} | "
                 f"{rec['n']} | {mb:.2f} | {check} | {status} |")
    L.append(f"| all | `{rel(SHEET_ALL)}` | {sheet_all['dims'][0]}×{sheet_all['dims'][1]} | {len(items)} | "
             f"{sheet_all['mb']:.2f} | собрана из текущих PNG ✅ | новая |")
    L.append("")
    if dup_groups:
        L.append("## Совпадения md5 (дословные дубли формул)")
        L.append("")
        L.append("| md5 (8) | Пресеты # | id |")
        L.append("|---|---|---|")
        for k, v in sorted(dup_groups.items(), key=lambda kv: kv[1][0]):
            ids = [items[i - 1]["id"] for i in v]
            L.append(f"| `{k[:8]}` | {', '.join(str(x) for x in v)} | " + ", ".join(f"`{x}`" for x in ids) + " |")
        L.append("")
        L.append("Причина — идентичные (или визуально эквивалентные для движка) формулы; "
                 "разбор в `ath/docs/f3d_gallery_report.md`.")
        L.append("")
    L.append("## Воспроизведение")
    L.append("")
    L.append("```bash")
    L.append("python3.14 ath/research/f3d_sheet_all.py            # проверка 40 PNG + сводный лист 8×5 + отчёт")
    L.append("python3.14 ath/research/f3d_sheet_all.py --regen-sheets  # плюс принудительная пересборка листов 1..4")
    L.append("python3.14 ath/research/f3d_sheet_all.py --no-copy       # без копии сводного листа в flowers_gallery/")
    L.append("```")
    L.append("")
    L.append("Зависимости: PIL + numpy (PySide6 не требуется — рендеры уже готовы F3D-PRESETS).")
    L.append("")
    L.append("## Замечания")
    L.append("")
    L.append("- Листы 1–4 (`flowers_gallery_sheet_1..4.png`, 4×3) генерирует и `ath/research/f3d_gallery.py` "
             "(`render_sheet`/`build_sheets`), и этот скрипт — из уже готовых PNG, по одному стилю; "
             "здесь листы сверяются попиксельно по миниатюрам и **сохраняются без изменений**, если совпадают "
             "с текущими PNG; `--regen-sheets` пересобирает их принудительно (F3D-SHEET-FINAL).")
    L.append("- Сводный лист продублирован в `flowers_gallery/` (рядом с листами 1–4) и в корне "
             "`ath/docs/final/wnw/` (путь из задания).")
    L.append("- `checks/lamium_brackets.png` — служебный кадр проверки `[ ]` («Яснотка»), в 40 пресетов не входит.")
    L.append("- Рендеры — статичный кадр 900×900 без HUD, Θ-параметры дефолтные; детали — "
             "`ath/docs/f3d_gallery_report.md`.")
    L.append("")
    REPORT.write_text("\n".join(L), encoding="utf-8")


def rel(p: Path) -> str:
    try:
        return str(p.relative_to(ROOT))
    except ValueError:
        return str(p)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Сводный контакт-лист 40 пресетов «3D Flowers» + проверки.")
    ap.add_argument("--regen-sheets", action="store_true", help="перегенерировать листы 1..4 принудительно")
    ap.add_argument("--no-copy", action="store_true", help="не дублировать сводный лист в flowers_gallery/")
    ap.add_argument("--no-report", action="store_true", help="не писать отчёт")
    args = ap.parse_args(argv)

    if not PRESETS_JSON.exists():
        print("⚠ нет каталога пресетов:", PRESETS_JSON)
        return 2
    if not GALLERY.is_dir():
        print("⚠ нет каталога галереи:", GALLERY)
        return 2

    items = load_items()
    print(f"F3D-SHEET-FINAL: {len(items)} пресетов · каталог {rel(GALLERY)}")
    for r in items:
        a = r["a"]
        mark = "ok " if r["ok"] else "FAIL"
        print(f"  [{mark}] {r['i']:>2}. {r['id']:<24} {a.get('w','?')}×{a.get('h','?')} · "
              f"{a.get('file_kb',0):5.0f} КБ · obj {(a.get('frac') or 0)*100:4.1f}% · "
              f"md5 {(r['md5'] or '—')[:8]}")

    n_ok = sum(1 for r in items if r["ok"])

    # посторонние PNG в каталоге (кроме 40 рендеров и листов)
    ids = {r["id"] for r in items}
    extras = sorted(p.name for p in GALLERY.glob("*.png")
                    if p.stem not in ids and not p.stem.startswith("flowers_gallery_sheet"))

    # --- листы 1..4: сверка (и пересборка при расхождении/отсутствии) ---
    chunks = [items[i:i + PER_SHEET] for i in range(0, len(items), PER_SHEET)]
    sheet_records = []
    n_regen = 0
    for k, chunk in enumerate(chunks, 1):
        sp = GALLERY / f"flowers_gallery_sheet_{k}.png"
        rec = {"k": k, "file": str(sp), "n": len(chunk),
               "first": chunk[0]["i"], "last": chunk[-1]["i"], "items": chunk,
               "mismatch": [], "regenerated": False}
        if sp.exists() and not args.regen_sheets:
            v = verify_sheet(sp, chunk, COLS_SHEET)
            rec.update(v)
        if (not sp.exists()) or args.regen_sheets or not rec.get("ok", False):
            W, H = render_grid(
                chunk, COLS_SHEET, sp,
                "F3D Flowers — галерея пресетов (page3DFlowers)",
                f"Лист {k}/{len(chunks)} · пресеты {chunk[0]['i']}–{chunk[-1]['i']} из {len(items)} · "
                f"900×900, статичный кадр · {DATE_STR}",
                "ath/research/f3d_sheet_all.py · источник: ath/docs/F3D_PRESETS.json · "
                "рендер: k.py --render-qml ath/f3d_gallery_item.qml",
                mono2=True)
            rec["regenerated"] = True
            n_regen += 1
            v = verify_sheet(sp, chunk, COLS_SHEET)
            rec["dims"] = (W, H)
            rec["ok"] = v.get("ok", False)
            rec["mismatch"] = v.get("mismatch", [])
            print(f"  лист {k}: ПЕРЕСОБРАН {W}×{H} · сверка "
                  f"{'ok' if rec['ok'] else 'FAIL: ' + str(rec['mismatch'])}")
        else:
            rec.setdefault("dims", None)
            print(f"  лист {k}: {rec['dims'][0]}×{rec['dims'][1]} · сверка с PNG ok (0 расхождений)")
        sheet_records.append(rec)

    # --- F3D-SHEET-FINAL: покрытие 12/12/12/4 и уникальность всех 40 id на листах ---
    cover = [s["n"] for s in sheet_records]
    ids_flat = [r["id"] for s in sheet_records for r in s["items"]]
    cnt = Counter(ids_flat)
    dup_ids = sorted(k for k, v in cnt.items() if v > 1)
    missing_ids = [r["id"] for r in items if r["id"] not in cnt]
    coverage_ok = bool(sum(cover) == len(items) and not dup_ids and not missing_ids
                       and all(n <= PER_SHEET for n in cover))
    cover_str = "/".join(str(c) for c in cover)
    if coverage_ok:
        print(f"  покрытие листов 1–{len(sheet_records)}: {cover_str} = {sum(cover)}/{len(items)} — "
              f"каждый пресет ровно один раз ✅")
    else:
        print(f"  ⚠ покрытие листов: {cover_str} = {sum(cover)}/{len(items)}; "
              f"дубли: {dup_ids or '—'}; пропущены: {missing_ids or '—'}")
    coverage = {"counts": cover, "total": sum(cover), "n_expected": len(items),
                "duplicates": dup_ids, "missing": missing_ids, "ok": coverage_ok}

    # --- сводный лист 8×5 ---
    footer = ("ath/research/f3d_sheet_all.py · источник: ath/docs/F3D_PRESETS.json · "
              "рендеры: flowers_gallery/<id>.png · 40 пресетов, статичный кадр 900×900")
    W, H = render_grid(
        items, COLS_ALL, SHEET_ALL,
        "F3D Flowers — сводный контакт-лист 40 пресетов",
        f"Все {len(items)} пресетов · 900×900, статичный кадр · {DATE_STR} · сетка {COLS_ALL}×"
        f"{math.ceil(len(items)/COLS_ALL)} · подписи: id + формула",
        footer, mono2=True)
    all_mb = SHEET_ALL.stat().st_size / 1e6
    v_all = verify_sheet(SHEET_ALL, items, COLS_ALL)
    print(f"  сводный лист: {rel(SHEET_ALL)} — {W}×{H} px, {all_mb:.2f} МБ, "
          f"сверка миниатюр: {'ok' if v_all['ok'] else 'FAIL ' + str(v_all['mismatch'])}")

    sheet_all = {"dims": (W, H), "mb": all_mb, "copy": False, "ok": v_all["ok"]}
    if not args.no_copy:
        SHEET_ALL_COPY.write_bytes(SHEET_ALL.read_bytes())
        sheet_all["copy"] = True
        print(f"  копия: {rel(SHEET_ALL_COPY)}")

    if not args.no_report:
        write_report(items, sheet_records, sheet_all, extras, coverage, args)
        print("Отчёт:", rel(REPORT))

    result = {"n_ok": n_ok, "n_total": len(items),
              "sheets": [{"k": s["k"], "file": rel(Path(s["file"])), "dims": list(s["dims"]) if s["dims"] else None,
                          "n": s["n"], "mismatch": len(s.get("mismatch", [])),
                          "regenerated": s["regenerated"], "ok": s["ok"]} for s in sheet_records],
              "sheet_all": {"file": rel(SHEET_ALL), "dims": [W, H], "mb": round(all_mb, 3),
                            "copy": rel(SHEET_ALL_COPY) if sheet_all["copy"] else None,
                            "ok": v_all["ok"]},
              "coverage": coverage,
              "extras": extras,
              "n_unique_md5": len(set(r["md5"] for r in items if r["md5"]))}
    print("__VIS_F3D_SHEET_JSON__ " + json.dumps(result, ensure_ascii=False))

    bad = (n_ok < len(items) or not sheet_all["ok"] or not coverage_ok
           or any(not s["ok"] for s in sheet_records))
    return 0 if not bad else 1


if __name__ == "__main__":
    raise SystemExit(main())
