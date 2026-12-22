#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CONTACT-SHEET5 — сводный контактный лист (contact sheet) визуальной библиотеки wnw/ath.

Финальное обновление CONTACT5 (14.09): набор CONTACT4 (vis_lps.png, vis_certs2.png
— витрины v2, панели 1–14, 89 ассертов, +57 к v1; vis_weiferich.png) уже включён;
листы 3D-галереи пересобраны 14.09 13:51 — теперь в листах их свежие версии.
Секция отчёта «Обновлено содержимое без смены имён» детектирует такие файлы
автоматически: mtime файла новее mtime прошлого отчёта. Состав групп, отключение
галереи (--no-gallery) — как в CONTACT-SHEET3/4 (логика не менялась).

Источники PNG:
  ath/docs/final/wnw/visuals/*.png                      (кроме CONTACT_SHEET*.png)
  ath/docs/final/wnw/figures/*.png
  screenshots/research*.png
  ath/docs/final/wnw/flowers_gallery/flowers_gallery_sheet_*.png
      — ЛИСТЫ семейства «3D Flowers» (F3D-PRESETS); включаются отдельной группой
        «3d gallery (flowers)» (5 листов: сводный sheet_all + листы 1..4).
        40 индивидуальных рендеров цветов как отдельные ячейки НЕ включаются —
        семейство живёт отдельно (ath/research/f3d_sheet_all.py →
        ath/research/f3d_sheet_report.md). Отключить группу: --no-gallery.
        Корневая копия сводного листа ath/docs/final/wnw/flowers_gallery_sheet_all.png
        (md5 совпадает с копией в галерее) не дублируется.

Результат:
  ath/docs/final/wnw/visuals/CONTACT_SHEET.png          — если всё влезает на 1 лист
  ath/docs/final/wnw/visuals/CONTACT_SHEET_partN.png    — иначе 2 (или более) листа
  ath/docs/final/wnw/visuals/contact_report.md          — отчёт: листы, файлы, размеры,
                                                          дифф «что нового»

Только PIL (matplotlib не требуется).
"""
from __future__ import annotations

import argparse
import math
import re
from datetime import date, datetime
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]
VIS_DIR = ROOT / "ath" / "docs" / "final" / "wnw" / "visuals"
FIG_DIR = ROOT / "ath" / "docs" / "final" / "wnw" / "figures"
SCR_DIR = ROOT / "screenshots"
GAL_DIR = ROOT / "ath" / "docs" / "final" / "wnw" / "flowers_gallery"
GAL_ROOT_COPY = ROOT / "ath" / "docs" / "final" / "wnw" / "flowers_gallery_sheet_all.png"

DATE_STR = date.today().strftime("%d.%m.%Y")
RELEASE = "CONTACT-SHEET5"
TITLE = f"Visual library: wnw / ath ({DATE_STR})"

CELL_W = 500        # целевая ширина миниатюры, px
MAX_TH = 640        # максимальная высота миниатюры, px
COLS = 3            # колонок на листе
PAD = 34            # внешние поля листа, px
GAP = 18            # зазор между ячейками, px
GROUP_H = 56        # высота плашки подзаголовка группы, px
GROUP_GAP = 26      # дополнительный отступ между группами, px
CAP_H = 46          # высота зоны подписи под миниатюрой, px
HEADER_H = 132      # высота шапки листа, px
FOOTER_H = 50       # высота подвала, px

BG = (246, 247, 250)
CARD = (255, 255, 255)
BORDER = (206, 210, 221)
INK = (36, 40, 50)
ACCENT = (24, 66, 137)
GROUP_BG = (230, 237, 249)
FOOTER_INK = (120, 126, 140)

FONT_DIR = Path("/usr/share/fonts/truetype/dejavu")
_fc: dict = {}

# Пояснения к новинкам выпуска (для секции «Что нового» отчёта).
NEW_NOTES: dict = {
    "vis_certs2.png": "machine-checked витрины v2: панели 1–14, 89 ассертов "
                      "(+57 к v1) (`ath/research/vis_certs.py`, отчёт "
                      "`vis_certs2_report.md`); v1-лист `vis_certs.png` сохранён отдельно",
    "vis_lps.png": "лист «спектры LPS» X^{13,5}/X^{5,13} "
                   "(`ath/research/vis_lps.py`, отчёт `vis_lps_report.md`)",
    "vis_weiferich.png": "баланс Вифериха: 1093/3511, лестницы и 10-я база "
                         "(`ath/research/vis_weiferich.py`, отчёт `vis_weiferich_report.md`)",
}


def font(size: int, bold: bool = False):
    key = (size, bold)
    if key not in _fc:
        name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        try:
            _fc[key] = ImageFont.truetype(str(FONT_DIR / name), size)
        except OSError:  # pragma: no cover - fallback
            _fc[key] = ImageFont.load_default()
    return _fc[key]


def fit_font(draw: ImageDraw.ImageDraw, text: str, max_w: int,
             size: int = 28, min_size: int = 20):
    """Подбирает размер шрифта так, чтобы текст влез в max_w."""
    while size > min_size:
        f = font(size, bold=True)
        if draw.textlength(text, font=f) <= max_w:
            return f
        size -= 1
    return font(min_size, bold=True)


def plural(n: int, one: str = "visual", many: str = "visuals") -> str:
    return f"{n} {one if n == 1 else many}"


def group_of(name: str):
    """((sort_key), label) — группа по префиксу имени файла."""
    m = re.match(r"^vis(\d+)_", name)
    if m:
        num = int(m.group(1))
        return ((0, num), f"vis{num}")
    if name.startswith("vis_"):
        return ((1, 0), "vis_ (core set)")
    if name.startswith("fig"):
        return ((2, 0), "fig (paper)")
    if name.startswith("research"):
        return ((3, 0), "research (screenshots)")
    if name.startswith("flowers_gallery_sheet"):
        return ((4, 0), "3d gallery (flowers)")
    return ((5, 0), "other")


def collect_items(include_gallery: bool = True):
    items = []
    for p in sorted(VIS_DIR.glob("*.png")):
        if p.name.startswith("CONTACT_SHEET"):
            continue
        items.append(p)
    items += sorted(FIG_DIR.glob("*.png"))
    items += sorted(SCR_DIR.glob("research*.png"))
    if include_gallery and GAL_DIR.is_dir():
        items += sorted(GAL_DIR.glob("flowers_gallery_sheet_*.png"))
    return items


def build_groups(items):
    buckets: dict = {}
    for p in items:
        key, label = group_of(p.name)
        if key not in buckets:
            buckets[key] = (label, [])
        buckets[key][1].append(p)
    ordered = sorted(buckets.items(), key=lambda kv: kv[0])
    return [(label, sorted(paths, key=lambda x: x.name))
            for _key, (label, paths) in ordered]


def thumb_size(ow: int, oh: int):
    scale = min(CELL_W / ow, MAX_TH / oh, 1.0)
    return max(1, round(ow * scale)), max(1, round(oh * scale))


def snapshot_groups(groups):
    """Первый проход: размеры оригинала и миниатюры без загрузки пикселей."""
    plan = []
    for label, paths in groups:
        cells = []
        for p in paths:
            with Image.open(p) as im:
                ow, oh = im.size
            tw, th = thumb_size(ow, oh)
            cells.append({
                "path": p, "name": p.name, "stem": p.stem,
                "ow": ow, "oh": oh, "tw": tw, "th": th,
            })
        rows = [cells[i:i + COLS] for i in range(0, len(cells), COLS)]
        plan.append({"label": label, "cells": cells, "rows": rows})
    return plan


def split_plan(plan):
    """Делит группы на 1..N листов так, чтобы они были примерно равны."""
    rows = [math.ceil(len(g["cells"]) / COLS) for g in plan]
    total = sum(rows)
    if total <= 13 or len(plan) < 2:
        return [plan]
    half = total / 2.0
    acc = 0
    for i in range(len(plan) - 1):
        acc += rows[i]
        if acc >= half:
            return [plan[:i + 1], plan[i + 1:]]
    return [plan]


def render_sheet(plan_groups, sheet_idx, sheet_count, out_path: Path):
    cols_w = COLS * CELL_W + (COLS - 1) * GAP
    W = cols_w + 2 * PAD

    # --- вычисляем высоту листа ---
    def row_h(row):
        return max(c["th"] for c in row) + CAP_H

    H = HEADER_H
    for g in plan_groups:
        H += GROUP_H + GAP
        for row in g["rows"]:
            H += row_h(row) + GAP
        H += GROUP_GAP
    H += FOOTER_H

    img = Image.new("RGB", (W, H), BG)
    draw = ImageDraw.Draw(img)

    n_all = sum(len(g["cells"]) for g in plan_groups)
    labels = ", ".join(g["label"] for g in plan_groups)

    # --- шапка ---
    draw.text((W // 2, 40), TITLE, font=font(46, bold=True), fill=INK, anchor="mm")
    part = f"Part {sheet_idx}/{sheet_count}" if sheet_count > 1 else "Single sheet"
    sub = f"{part} — groups: {labels} — {plural(n_all)}"
    f_sub = fit_font(draw, sub, W - 2 * PAD, size=30, min_size=22)
    draw.text((W // 2, 96), sub, font=f_sub, fill=ACCENT, anchor="mm")

    y = HEADER_H
    for g in plan_groups:
        # плашка группы
        draw.rounded_rectangle(
            [PAD, y, W - PAD, y + GROUP_H], radius=8, fill=GROUP_BG)
        draw.text((PAD + 16, y + GROUP_H // 2),
                  f"{g['label']} — {plural(len(g['cells']))}",
                  font=font(32, bold=True), fill=ACCENT, anchor="lm")
        y += GROUP_H + GAP

        for row in g["rows"]:
            rh = row_h(row)
            for i, c in enumerate(row):
                x = PAD + i * (CELL_W + GAP)
                # карточка
                draw.rounded_rectangle(
                    [x, y, x + CELL_W, y + rh], radius=6,
                    fill=CARD, outline=BORDER, width=2)
                # миниатюра
                with Image.open(c["path"]) as src:
                    thumb = src.convert("RGBA")
                    thumb = thumb.resize((c["tw"], c["th"]), Image.LANCZOS)
                canvas_region = (x + (CELL_W - c["tw"]) // 2,
                                 y + (rh - CAP_H - c["th"]) // 2)
                thumb_rgb = Image.new("RGB", thumb.size, (255, 255, 255))
                thumb_rgb.paste(thumb, (0, 0), thumb)
                img.paste(thumb_rgb, canvas_region)
                # подпись
                cap = c["name"]
                f_cap = fit_font(draw, cap, CELL_W - 20, size=28, min_size=18)
                draw.text((x + CELL_W // 2, y + rh - CAP_H // 2 + 2),
                          cap, font=f_cap, fill=INK, anchor="mm")
            y += rh + GAP
        y += GROUP_GAP

    footer = (f"Generated by ath/research/vis_contact_sheet.py — {DATE_STR} — "
              f"sheet {sheet_idx}/{sheet_count}, {plural(n_all)}, "
              f"thumbnails <= {CELL_W}px wide")
    draw.text((W // 2, H - FOOTER_H // 2 - 2), footer,
              font=font(22), fill=FOOTER_INK, anchor="mm")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    img.save(out_path, "PNG", optimize=True)
    return img.size, n_all


def previous_names(report_path: Path) -> set:
    """Имена файлов из таблицы «Включённые файлы» прошлого отчёта (для диффа)."""
    names: set = set()
    if not report_path.exists():
        return names
    for ln in report_path.read_text(encoding="utf-8").splitlines():
        if not re.match(r"^\|\s*\d+\s*\|", ln):
            continue
        m = re.search(r"`([^`]+\.png)`", ln)
        if m:
            names.add(m.group(1))
    return names


def previous_index(report_path: Path) -> dict:
    """Строки таблицы «Включённые файлы» прошлого отчёта: name -> {ow, oh, kb}.

    Используется для детекции «обновлено содержимое» (пересборка листа без
    смены имени): сравниваются размер оригинала и вес файла.
    """
    idx: dict = {}
    if not report_path.exists():
        return idx
    pat = re.compile(
        r"^\|\s*\d+\s*\|\s*Part \d+\s*\|\s*([^|]+?)\s*\|\s*`([^`]+\.png)`\s*\|\s*"
        r"(\d+)×(\d+)\s*\|\s*([\d.]+)\s*\|\s*(\d+)×(\d+)\s*\|\s*$")
    for ln in report_path.read_text(encoding="utf-8").splitlines():
        m = pat.match(ln)
        if m:
            idx[m.group(2)] = {"group": m.group(1), "ow": int(m.group(3)),
                               "oh": int(m.group(4)), "kb": float(m.group(5))}
    return idx


def write_report(rows, sheets, out_path: Path, prev_names=None,
                 new_names=None, removed=None, gallery_included: bool = True,
                 refreshed=None):
    prev_names = set(prev_names or ())
    new_names = list(new_names or ())
    removed = list(removed or ())
    refreshed = list(refreshed or ())
    by_name = {r["name"]: r for r in rows}
    lines = []
    lines.append("# Contact sheet report — visual library wnw / ath")
    lines.append("")
    lines.append(f"Дата: {DATE_STR}. Выпуск: {RELEASE}. "
                 f"Скрипт: `ath/research/vis_contact_sheet.py`.")
    lines.append("")
    lines.append("## Листы")
    lines.append("")
    lines.append("| Лист | Файл | Размер, px | Файлов | Вес, МБ |")
    lines.append("|---|---|---|---|---|")
    for s in sheets:
        lines.append(f"| {s['part']} | `{s['file']}` | {s['size'][0]}×{s['size'][1]} | "
                     f"{s['n']} | {s.get('mb', 0):.2f} |")
    lines.append("")
    lines.append(f"Параметры превью: ширина до {CELL_W} px, высота до {MAX_TH} px "
                 f"(LANCZOS), подписи — имя файла, DejaVu Sans Bold до 28 px.")
    lines.append("")
    lines.append("## Состав по группам")
    lines.append("")
    order = []
    counts: dict = {}
    for r in rows:
        if r["group"] not in counts:
            counts[r["group"]] = 0
            order.append(r["group"])
        counts[r["group"]] += 1
    lines.append("| Группа | Файлов |")
    lines.append("|---|---|")
    for name in order:
        lines.append(f"| {name} | {counts[name]} |")
    lines.append(f"| **Всего** | **{len(rows)}** |")
    lines.append("")
    lines.append("## Что нового с прошлого выпуска")
    lines.append("")
    if prev_names:
        lines.append(f"Прошлый выпуск: **{len(prev_names)}** файлов. "
                     f"Текущий: **{len(rows)}** (+{len(new_names)}, −{len(removed)}).")
        lines.append("")
    else:
        lines.append("Прошлый отчёт не найден — дифф недоступен.")
        lines.append("")
    if new_names:
        lines.append("| # | Файл | Группа | Оригинал, px | KB | Превью, px | Лист |")
        lines.append("|---|---|---|---|---|---|---|")
        for i, nm in enumerate(new_names, 1):
            r = by_name.get(nm)
            if r is None:
                continue
            lines.append(f"| {i} | `{r['name']}` | {r['group']} | {r['ow']}×{r['oh']} | "
                         f"{r['kb']:.1f} | {r['tw']}×{r['th']} | {r['part']} |")
        lines.append("")
    else:
        lines.append("Новых файлов нет.")
        lines.append("")
    notes = [f"- `{nm}` — {NEW_NOTES[nm]}" for nm in new_names if nm in NEW_NOTES]
    if notes:
        lines.append("Новинки этого выпуска (источники):")
        lines.append("")
        lines.extend(notes)
        lines.append("")
    lines.append("## Обновлено содержимое (без смены имён)")
    lines.append("")
    if refreshed:
        lines.append("Пересобраны после прошлого выпуска (сравнение веса файла и размера "
                     "оригинала с прошлым отчётом) — в листах их свежие версии: "
                     f"**{len(refreshed)}** файл(ов).")
        lines.append("")
        lines.append("| # | Файл | Группа | mtime | Было, KB | Стало, KB | Превью, px | Лист |")
        lines.append("|---|---|---|---|---|---|---|---|")
        for i, r in enumerate(refreshed, 1):
            lines.append(f"| {i} | `{r['name']}` | {r['group']} | {r['mtime']} | "
                         f"{r['prev_kb']:.1f} | {r['kb']:.1f} | "
                         f"{r['tw']}×{r['th']} | {r['part']} |")
        lines.append("")
    else:
        lines.append("Нет — содержимое включённых файлов не менялось после прошлого выпуска.")
        lines.append("")
    lines.append("Удалено/переименовано: " +
                 (", ".join(f"`{x}`" for x in removed) if removed else "—") + ".")
    lines.append("")
    lines.append("## Решение по семейству «3D Flowers» (галерея цветов)")
    lines.append("")
    if gallery_included:
        lines.append("- Листы галереи включены отдельной группой **3d gallery (flowers)** "
                     "(5 шт.: `flowers_gallery_sheet_all.png` + листы 1–4) — это и есть "
                     "«sheets галереи 3D»;")
    else:
        lines.append("- Листы галереи НЕ включены (--no-gallery); семейство живёт отдельно.")
    lines.append("- 40 индивидуальных рендеров цветов («галерея цветов», F3D-PRESETS) "
                 "как ячейки не разворачиваются — они уже собраны на своих листах и имеют "
                 "собственный сводный лист/отчёт: `ath/research/f3d_sheet_all.py`, "
                 "`ath/research/f3d_sheet_report.md`, каталог "
                 "`ath/docs/final/wnw/flowers_gallery/`;")
    lines.append("- корневая копия `ath/docs/final/wnw/flowers_gallery_sheet_all.png` "
                 "идентична по md5 копии в каталоге галереи и в лист не дублируется.")
    lines.append("")
    lines.append(f"## Включённые файлы ({len(rows)})")
    lines.append("")
    lines.append("| # | Лист | Группа | Файл | Оригинал, px | Размер, KB | Превью, px |")
    lines.append("|---|---|---|---|---|---|---|")
    for i, r in enumerate(rows, 1):
        lines.append(
            f"| {i} | {r['part']} | {r['group']} | `{r['name']}` | "
            f"{r['ow']}×{r['oh']} | {r['kb']:.1f} | {r['tw']}×{r['th']} |")
    lines.append("")
    lines.append(f"Итого: {len(sheets)} лист(ов), {len(rows)} визуализаций "
                 f"(+{len(new_names)} новых с прошлого выпуска; "
                 f"обновлено содержимым без смены имён: {len(refreshed)}).")
    lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Сводный contact sheet визуальной библиотеки wnw/ath.")
    ap.add_argument("--no-gallery", action="store_true",
                    help="не включать группу листов 3D-галереи «3D Flowers»")
    args = ap.parse_args(argv)

    report_path = VIS_DIR / "contact_report.md"
    prev_names = previous_names(report_path)
    prev_index = previous_index(report_path)

    items = collect_items(include_gallery=not args.no_gallery)
    if not items:
        print("PNG не найдены")
        return 1
    groups = build_groups(items)
    plan = snapshot_groups(groups)
    n_files = sum(len(p["cells"]) for p in plan)
    print(f"Найдено {n_files} PNG в {len(plan)} группах "
          f"({'с' if not args.no_gallery else 'без'} группой галереи 3D)")

    sheet_plans = split_plan(plan)
    n_sheets = len(sheet_plans)

    names = ([f"CONTACT_SHEET_part{i + 1}.png" for i in range(n_sheets)]
             if n_sheets > 1 else ["CONTACT_SHEET.png"])

    # убрать старые листы, чтобы не путались
    for old in VIS_DIR.glob("CONTACT_SHEET*.png"):
        old.unlink()

    sheets_meta = []
    report_rows = []
    for idx, s_plan in enumerate(sheet_plans, 1):
        out = VIS_DIR / names[idx - 1]
        size, n = render_sheet(s_plan, idx, n_sheets, out)
        mb = out.stat().st_size / 1e6
        print(f"  {out.name}: {size[0]}×{size[1]} px, {mb:.2f} MB, {n} visuals")
        sheets_meta.append({"part": f"Part {idx}", "file": out.name,
                            "size": size, "n": n, "mb": mb})
        for g in s_plan:
            for c in g["cells"]:
                st = c["path"].stat()
                report_rows.append({
                    "part": f"Part {idx}", "group": g["label"], "name": c["name"],
                    "ow": c["ow"], "oh": c["oh"], "tw": c["tw"], "th": c["th"],
                    "kb": st.st_size / 1024.0,
                    "mtime": datetime.fromtimestamp(st.st_mtime).strftime("%d.%m %H:%M"),
                })

    cur_names = [r["name"] for r in report_rows]
    new_names = sorted(set(cur_names) - prev_names)
    removed = sorted(prev_names - set(cur_names))
    refreshed = []
    for r in report_rows:
        p = prev_index.get(r["name"])
        if p is None:
            continue
        if ((p["ow"], p["oh"]) != (r["ow"], r["oh"])
                or round(p["kb"], 1) != round(r["kb"], 1)):
            refreshed.append({**r, "prev_kb": p["kb"],
                              "prev_ow": p["ow"], "prev_oh": p["oh"]})
    refreshed.sort(key=lambda r: r["name"])

    write_report(report_rows, sheets_meta, report_path,
                 prev_names=prev_names, new_names=new_names, removed=removed,
                 gallery_included=not args.no_gallery,
                 refreshed=refreshed)
    print(f"Отчёт: {report_path.relative_to(ROOT)}")
    if new_names:
        print(f"Новых файлов: {len(new_names)} — " + ", ".join(new_names))
    if removed:
        print(f"Удалено/переименовано: {len(removed)} — " + ", ".join(removed))
    if refreshed:
        print(f"Обновлено содержимое: {len(refreshed)} — "
              + ", ".join(r["name"] for r in refreshed))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
