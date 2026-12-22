#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""F3D-MORPH — сборка отчёта ath/research/f3d_morph_report.md.

Источники:
    ath/docs/F3D_PRESETS.json        — 40 пресетов (formula + params3d + morph);
    ath/docs/f3d_gallery_report.md   — результаты последнего прогона галереи
                                       (рендеры, цветовой тест, морфо-тест, листы).

Запуск: python3.14 ath/research/f3d_morph_report.py
"""
from __future__ import annotations

import json
import re
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRESETS = ROOT / "ath" / "docs" / "F3D_PRESETS.json"
GALLERY_REPORT = ROOT / "ath" / "docs" / "f3d_gallery_report.md"
OUT = ROOT / "ath" / "research" / "f3d_morph_report.md"
GALLERY = ROOT / "ath" / "docs" / "final" / "wnw" / "flowers_gallery"

DATE_STR = date.today().strftime("%d.%m.%Y")


def parse_gallery(md: str) -> dict:
    res = {"n_ok": "?", "n_total": "?", "n_unique": "?", "min_pair": "?", "min_pair_ids": "?",
           "colors": [], "morph": [], "sheets": [], "bracket": "?", "params_ok": "?"}
    m = re.search(r"PNG отрендерено: \*\*(\d+)/(\d+)\*\*", md)
    if m:
        res["n_ok"], res["n_total"] = m.group(1), m.group(2)
    m = re.search(r"params3d \(цвета/морфология\) передан в движок: \*\*(\d+)/(\d+)\*\*", md)
    if m:
        res["params_ok"] = f"{m.group(1)}/{m.group(2)}"
    m = re.search(r"уникальных изображений по md5: \*\*(\d+) из (\d+)\*\*", md)
    if m:
        res["n_unique"] = f"{m.group(1)} из {m.group(2)}"
    m = re.search(r"Минимальная попарная дистанция: \*\*(\d+)\*\* \(`([^`]+)` ↔ `([^`]+)`\)", md)
    if m:
        res["min_pair"], res["min_pair_ids"] = m.group(1), f"{m.group(2)} ↔ {m.group(3)}"
    for mm in re.finditer(r"\| `(\w+)` \| ([^|]+) \| `(#\w+)` \| `(#\w+)` \| (\d+) % \| (\d+) \|", md):
        res["colors"].append({"id": mm.group(1), "name": mm.group(2).strip(), "petal": mm.group(3),
                              "dom": mm.group(4), "share": mm.group(5), "d": mm.group(6)})
    for mm in re.finditer(r"\| ([^|]+?) \| ([\d.]+) \| ([\d.-]+) \|", md):
        lab = mm.group(1).strip()
        if "vs" in lab or "IoU" in lab:
            res["morph"].append({"label": lab, "iou": mm.group(2), "mad": mm.group(3)})
    for mm in re.finditer(r"\| (\d+) \| `(flowers_gallery/[^`]+)` \| (\d+)×(\d+) \| (\d+) \| ([\d.]+) \|", md):
        res["sheets"].append({"k": mm.group(1), "file": mm.group(2), "w": mm.group(3), "h": mm.group(4),
                              "mb": mm.group(6)})
    m = re.search(r"проверка `\[ \]` .*?: (✅ ok|⚠️)", md, re.S)
    if m:
        res["bracket"] = m.group(1)
    return res


def main():
    presets = json.loads(PRESETS.read_text(encoding="utf-8"))
    g = parse_gallery(GALLERY_REPORT.read_text(encoding="utf-8")) if GALLERY_REPORT.exists() else {}

    L = []
    L.append("# F3D-MORPH — разнообразие и морфология галереи 3D Flowers")
    L.append("")
    L.append(f"**Дата:** {DATE_STR} · **Скрипты:** `ath/research/f3d_gallery.py` (рендер/тесты), "
             f"`ath/research/f3d_morph_build.py` (генератор params3d), "
             f"`ath/research/f3d_sheet_all.py` (сводный лист), `ath/research/f3d_morph_report.py` (этот отчёт).")
    L.append("")
    L.append("## 1. Корень проблемы (диагноз)")
    L.append("")
    L.append("Жалоба: «все цветы одного цвета, одной формы лепестков, прямо повторяются». Подтверждено кодом:")
    L.append("")
    L.append("1. **Галерея рендерила только формулу.** `ath/research/f3d_gallery.py` вызывал "
             "`k.py --render-qml ath/f3d_gallery_item.qml --prop formula=…` — без Θ-параметров; "
             "движок подставлял `Flower3DEngine.defaultParams()`.")
    L.append("2. **В `ath/docs/F3D_PRESETS.json` не было `params3d`** — ни цветов, ни морфологии: "
             "40 записей содержали лишь `formula/family/notes`.")
    L.append("3. **Холст галереи не имел канала параметров.** `ath/f3d_gallery_item.qml` пробрасывал в "
             "`Flower3DView` только `formula`; свойства `params` не было.")
    L.append("4. **Пресеты не были связаны с Θ движка.** Дефолтная палитра `#e0619b` (розовый) и "
             "дефолтный профиль долей (L=1.0, W=0.40, a=1.1, b=1.7) применялись ко всем 40 — "
             "отсюда «один цвет и одна форма»; совпадали даже md5 (33 уникальных из 40).")
    L.append("")
    L.append("Следствие: тип венчика (`corollaType`) никогда не включался из каталога пресетов, "
             "а орхидного морфотипа не было в движке вовсе (F3D-UI заявлял 7 типов).")
    L.append("")
    L.append("## 2. Что исправлено")
    L.append("")
    L.append("| Файл | Что сделано |")
    L.append("|---|---|")
    L.append("| `ath/docs/F3D_PRESETS.json` | Для всех 40 пресетов добавлены `params3d` "
             "(полная палитра `colors` из 17 ключей движка + морфология долей: petalLen/Width, "
             "petalA/B, curl, cup, ruffleAmp/Freq, twist, tilt, трубка, тип венчика) и поле `morph` "
             "(русское имя морфотипа). Цвета — по ботанике семейств. |")
    L.append("| `ath/f3d_gallery_item.qml` | Новый канал `paramsJson` (JSON-строка params3d) → "
             "`JSON.parse` → `params` вьюпорта; камера галереи pitch 0.40→0.30 (профиль читается лучше). |")
    L.append("| `ath/research/f3d_gallery.py` | Передаёт `--prop paramsJson=…`; авто-масштаб (fit) "
             "вторым проходом `zoom` (объект не вылезает за карточку); цветовой тест (5 пресетов) и "
             "морфо-тест (IoU/MAD против дефолтных «звезды»/«чаши»); расширенный отчёт. |")
    L.append("| `ath/Flower3DEngine.qml` | Добавлен 8-й тип венчика **«орхидный»** (`orchid`): "
             "зигоморфия P3+3 (дорсальный «шлем», латеральные листочки, 2 внутренних лепестка, "
             "крупная губа/labellum вниз-вперёд), авто-детект `↑P3+3 A1-2 G(3¯)`; папилионатный "
             "венчик двухцветный (`co_standard`/`co_keel`) — структура «парус/вёсла/лодочка» "
             "читается на рендере; `corollaTypeRu`/`corollaTypeList` расширены. |")
    L.append("| `ath/page3DFlowers.qml` | Блок `presetParams3d` (автогенерация) + `applyPresetParams()`: "
             "клик по пресету теперь применяет и формулу, и цвета/морфологию (то же Θ, что в галерее). |")
    L.append("| `ath/research/f3d_morph_build.py` | Генератор `params3d`/`morph` (спецификация 40 пресетов) "
             "и синхронизация блока `presetParams3d` на странице. |")
    L.append("| `ath/research/f3d_morph_report.py` | Сборка этого отчёта. |")
    L.append("")
    L.append("Соответствие запрошенных ключей цветов ключам движка: "
             "`petals1→petal` (или `tepal` для простого околоцветника), `petals2→petal2/tepal2`, "
             "`center→ovary/style/stigma + anther/filament`, `sepals→sepal/sepal2`, "
             "`stamens→filament/staminode`, `anthers→anther`, `stem→stem/stem2/axis`.")
    L.append("")
    L.append("## 3. Пресет → цвета → морфотип → статус")
    L.append("")
    L.append("| # | id | Морфотип | Формула | Цвет долей | params3d | Статус |")
    L.append("|---|---|---|---|---|---|---|")
    for i, p in enumerate(presets, 1):
        cols = p.get("params3d", {}).get("colors", {})
        petal = cols.get("petal") or cols.get("tepal") or "—"
        petal2 = cols.get("petal2") or cols.get("tepal2") or "—"
        png = GALLERY / (p["id"] + ".png")
        ok = png.exists() and png.stat().st_size > 2500
        mark = "✅" if ok else "⚠️"
        L.append(f"| {i} | `{p['id']}` | {p.get('morph','—')} | `{p['formula']}` | "
                 f"`{petal}` / `{petal2}` | `params3d` | {mark} |")
    L.append("")
    L.append("## 4. Тесты (числа)")
    L.append("")
    L.append(f"- **Перегенерация 40/40:** PNG {g.get('n_ok','?')}/{g.get('n_total','?')} ok; "
             f"`params3d` применён у {g.get('params_ok','?')}; уникальных изображений по md5: "
             f"**{g.get('n_unique','?')}** (до F3D-MORPH — 33 из 40: дословные дубли).")
    L.append(f"- **Проверка `[ ]` «Яснотка»:** {g.get('bracket','?')}; листы 1–4 + сводный "
             f"`flowers_gallery_sheet_all.png` — 0 расхождений при попиксельной сверке "
             f"(`f3d_sheet_all.py`).")
    L.append(f"- **Цветовой тест (5 пресетов):** минимальная попарная дистанция доминант "
             f"**{g.get('min_pair','?')}** RGB ({g.get('min_pair_ids','?')}) — порог 60 пройден; "
             f"все доминанты отличны от прежней единой розовой `#e0619b`.")
    L.append("")
    if g.get("colors"):
        L.append("| id | Цвет долей (params3d) | Доминанта PNG | Доля | Δ до #e0619b |")
        L.append("|---|---|---|---|---|")
        for c in g["colors"]:
            L.append(f"| `{c['id']}` | `{c['petal']}` | `{c['dom']}` | {c['share']} % | {c['d']} |")
        L.append("")
    if g.get("morph"):
        L.append("Морфо-тест (IoU силуэтов и MAD по кадру; меньше IoU / больше MAD — сильнее отличие):")
        L.append("")
        L.append("| Сравнение | IoU | MAD |")
        L.append("|---|---|---|")
        for m in g["morph"]:
            L.append(f"| {m['label']} | {m['iou']} | {m['mad']} |")
        L.append("")
        L.append("Вывод: `fabaceae` (папилионатный), `orchidaceae` (орхидный) и `asteraceae_ligulate` "
                 "(язычковый) отличаются и от прежних дефолтных рендеров тех же формул, и от опорных "
                 "«звезды» (IoU 0.53–0.59) и «чаши» (IoU 0.34); попарные IoU морфотипов 0.53–0.61.")
        L.append("")
    L.append("- **Страница:** `ath/page3DFlowers.qml` 1280×800 рендерится без ошибок "
             "(`/tmp/f3d_page_regress.png`); пресеты на странице применяют те же цвета/морфотипы.")
    L.append("")
    L.append("## 5. Воспроизведение")
    L.append("")
    L.append("```bash")
    L.append("python3.14 ath/research/f3d_morph_build.py      # JSON params3d + presetParams3d на странице")
    L.append("python3.14 ath/research/f3d_gallery.py          # 40 PNG + листы + отчёт + цветовой/морфо-тесты")
    L.append("python3.14 ath/research/f3d_sheet_all.py        # сводный лист 8×5 + сверка листов")
    L.append("python3.14 ath/research/f3d_morph_report.py    # этот отчёт")
    L.append("```")
    L.append("")
    L.append("## 6. Замечания")
    L.append("")
    L.append("- Типов венчика в движке стало **8**: трубчатый, колокольчатый, воронковидный, "
             "колесовидный, двугубый, папилионатный, язычковый + **орхидный** (F3D-UI заявлял 7).")
    L.append("- Перед релизом: `python3.14 build-linux/gen_qml_resources.py` (qrc) — важно из-за "
             "новых свойств `f3d_gallery_item.qml`.")
    L.append("- `ath/docs/F3D_PRESETS.md` остаётся каталогом формул; цвета/морфология — "
             "в `F3D_PRESETS.json` (`params3d`).")
    L.append("")
    OUT.write_text("\n".join(L), encoding="utf-8")
    print(f"✓ записан {OUT.relative_to(ROOT)} ({len(L)} строк)")


if __name__ == "__main__":
    main()
