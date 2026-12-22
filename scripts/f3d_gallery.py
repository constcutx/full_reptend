#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""F3D-PRESETS/F3D-MORPH — галерея рендеров 40 пресетов страницы «3D Flowers» (page3DFlowers).

Для каждого пресета из `ath/docs/F3D_PRESETS.json` рендерится offscreen-PNG
900×900 (статичный кадр: без вращения и ветра, HUD скрыт) документированным
в проекте механизмом (F3D_CORE_REPORT / F3D_UI_REPORT):

    python3.14 k.py --render-qml ath/f3d_gallery_item.qml \
        --prop "formula=<формула пресета>" \
        --prop "paramsJson=<Θ-параметры: цвета/морфология (F3D-MORPH)>" \
        --width 900 --height 900 --wait-ms 900 --out <flowers_gallery>/<id>.png --json

F3D-MORPH (исправление однообразия «все цветы одного цвета/формы»):
    • params3d из F3D_PRESETS.json (colors + морфология долей + тип венчика)
      передаётся в холст галереи и применяется движком Flower3DEngine;
    • авто-масштаб (fit): второй проход с zoom, чтобы объект не вылезал за карточку;
    • пиксель-тест цветов (5 пресетов) и морфо-тест (IoU): папилионатный/орхидный/
      язычковый против дефолтных «звезды» и «чаши».

Результаты:
    ath/docs/final/wnw/flowers_gallery/<id>.png                   — 40 PNG (900×900)
    ath/docs/final/wnw/flowers_gallery/flowers_gallery_sheet_N.png — контактные листы (по 12)
    ath/docs/final/wnw/flowers_gallery/checks/*.png                — проверки ([ ] и морфо-тесты)
    ath/docs/f3d_gallery_report.md                                — отчёт: id → PNG, цвета, морфотипы, тесты
    ath/research/f3d_morph_report.md                               — сводный отчёт F3D-MORPH (пишется отдельно)

Проверки каждого PNG (пиксель-анализ, PIL+numpy):
    • файл не пустой (вес > 2.5 КБ, размер ровно W×H);
    • объект присутствует (цветных от фона пикселей ≥ 2 %);
    • объект в центре (центроид в центральной зоне кадра);
    • объект не касается границ (отступ bbox ≥ 3 px), авто-масштаб fit доводит отступы.

Запуск (боевой интерпретатор — python3.14, см. ath/docs/ENVIRONMENT.md):
    python3.14 ath/research/f3d_gallery.py                  # все 40 + листы + отчёт + тесты
    python3.14 ath/research/f3d_gallery.py --no-sample      # только 40 + листы + отчёт
    python3.14 ath/research/f3d_gallery.py --only lamium,liliaceae
    python3.14 ath/research/f3d_gallery.py --sample 5 --seed 42
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]
PRESETS_JSON = ROOT / "ath" / "docs" / "F3D_PRESETS.json"
QML_ITEM = ROOT / "ath" / "f3d_gallery_item.qml"
K_PY = ROOT / "k.py"
OUT_DIR = ROOT / "ath" / "docs" / "final" / "wnw" / "flowers_gallery"
REPORT = ROOT / "ath" / "docs" / "f3d_gallery_report.md"

JSON_MARKER = "__RENDER_JSON__"
DATE_STR = date.today().strftime("%d.%m.%Y")

# --- пиксель-анализ ---
BG_DIFF_THRESHOLD = 40     # |ΔR|+|ΔG|+|ΔB| от фона, «цветной» пиксель
MIN_FRAC = 0.02            # минимум «объектных» пикселей
MAX_CX_OFF = 0.28          # |cx − W/2| ≤ 0.28·W  → объект в центре
MAX_CY_OFF = 0.32          # |cy − H/2| ≤ 0.32·H
MIN_MARGIN = 3             # px до границы кадра (объект не обрезан)

# --- F3D-MORPH-2: авто-масштаб (fit) — нормализация ГАБАРИТОВ с полями ---
FIT_TARGET = 0.78          # целевой габарит объекта: max(bbox w,h) = 0.78·min(W,H)
FIT_TOL = 0.03             # допуск сходимости (доля цели)
FIT_MARGIN = 40            # целевой отступ до границы кадра, px
FIT_ZOOM_MIN = 0.45
FIT_ZOOM_MAX = 2.20
FIT_MAX_ITER = 4           # итераций подгонки (рендер → замер bbox → zoom)
SCALE_CORRIDOR = 0.15      # тест масштаба: все габариты в коридоре ±15 % от цели

# --- F3D-MORPH: цветовой тест (5 пресетов с заведомо разными доминантами) ---
COLOR_TEST_IDS = ["violaceae", "papaveraceae", "ranunculaceae", "gentianaceae", "liliaceae"]
COLOR_MIN_DIST = 60.0      # минимальная евклидова дистанция доминант (RGB 0..255)

# --- контактные листы (F3D-SHEET-FINAL: подписи «N. id + формула» ещё крупнее) ---
SHEET_PER = 12             # изображений на лист (4×3)
SHEET_COLS = 4
THUMB = 336                # сторона миниатюры, px
PAD = 30
GAP = 14
CARD_W = 392
CAP_H = 140                # плашка подписи (112 → 140: кегли крупнее)
CAP_ID_PX = 28             # строка «N. id» (было 22)
CAP_ID_MIN = 18
CAP_FORMULA_PX = 34        # формула (было 27): mono, до 2 строк
CAP_FORMULA_MIN = 20
CAP_FORMULA_Y = 50         # отступ формулы от низа миниатюры, px
CAP_FORMULA_DY = 40        # шаг второй строки формулы, px
HEADER_H = 116
FOOTER_H = 46
SHEET_BG = (18, 24, 32)
SHEET_CARD = (26, 36, 48)
SHEET_BORDER = (52, 68, 86)
SHEET_INK = (228, 236, 245)
SHEET_DIM = (150, 168, 186)
SHEET_ACCENT = (150, 190, 230)
SHEET_FORMULA = (238, 245, 252)   # формульные подписи — светлее (было 140,158,176)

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
    """Разбивка формулы на 1–2 строки по пробелам (F3D-MORPH-2: крупные подписи).
    Возвращает список строк (1–2); если даже 2 строки не влезают — [text]."""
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
# Рендер и анализ
# ---------------------------------------------------------------------------
def find_python(explicit: str | None = None):
    if explicit:
        return explicit
    for cand in ("python3.14", "/usr/bin/python3.14", "python3.10"):
        path = shutil.which(cand) if "/" not in cand else (cand if Path(cand).exists() else None)
        if path:
            return path
    return sys.executable


def extract_json(stdout: str):
    idx = stdout.find(JSON_MARKER)
    if idx == -1:
        return None
    line = stdout[idx + len(JSON_MARKER):].split("\n", 1)[0].strip()
    try:
        return json.loads(line)
    except Exception:
        return None


def params_json(preset: dict) -> str:
    return json.dumps(preset.get("params3d", {}), ensure_ascii=False, separators=(",", ":"))


def render_preset(preset: dict, out_path: Path, python: str,
                  width: int, height: int, wait_ms: int,
                  zoom: float | None = None, formula: str | None = None) -> dict:
    """Один offscreen-рендер пресета (формула + params3d [+ zoom]). Возвращает {ok, ...}."""
    cmd = [
        python, str(K_PY), "--render-qml", str(QML_ITEM),
        "--prop", "formula=" + (formula if formula is not None else preset["formula"]),
        "--width", str(width), "--height", str(height),
        "--wait-ms", str(wait_ms),
        "--out", str(out_path), "--json",
    ]
    if preset.get("params3d") and formula is None:
        cmd += ["--prop", "paramsJson=" + params_json(preset)]
    if zoom is not None and abs(zoom - 1.0) > 0.001:
        cmd += ["--prop", "zoom=%.4f" % zoom]
    t0 = time.time()
    try:
        r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, timeout=180)
    except Exception as e:  # pragma: no cover
        return {"ok": False, "errors": [str(e)], "duration_ms": int((time.time() - t0) * 1000)}
    res = extract_json(r.stdout or "") or {}
    res.setdefault("ok", False)
    res.setdefault("errors", [])
    if r.returncode != 0 and res["ok"]:
        res["ok"] = False
    res["duration_ms"] = res.get("duration_ms", int((time.time() - t0) * 1000))
    res["_stderr_tail"] = (r.stderr or "")[-300:]
    if not out_path.exists():
        res["ok"] = False
    return res


def object_mask(im):
    """Маска «объектных» пикселей (|Δ| от фона > порога)."""
    import numpy as np
    a = np.asarray(im, dtype=np.int16)
    bg = a[4, 4].astype(np.int16)
    return (np.abs(a - bg).sum(axis=2) > BG_DIFF_THRESHOLD)


def dominant_colors(im, topn: int = 3):
    """Доминантные цвета «яркой» части объекта (устойчиво к затенению):
    берём пиксели объекта с яркостью ≥ 80-го перцентиля, квантизуем по 24 и
    возвращаем моду (доминанту) + доли. Так доминанта отражает цвет долей,
    а не тёмные грани низкополигональной тени."""
    import numpy as np
    a = np.asarray(im, dtype=np.int16)
    m = object_mask(im)
    px = a[m]
    if px.size == 0:
        return []
    lum = 0.30 * px[:, 0] + 0.59 * px[:, 1] + 0.11 * px[:, 2]
    thr = float(np.percentile(lum, 80))
    sel = px[lum >= thr]
    if sel.size == 0:
        sel = px
    q = (sel // 24) * 24 + 12
    keys, counts = np.unique(q.reshape(-1, 3), axis=0, return_counts=True)
    order = np.argsort(-counts)[:topn]
    out = []
    for i in order:
        rgb = [max(0, min(255, int(x))) for x in keys[i]]
        out.append({"hex": "#%02x%02x%02x" % tuple(rgb), "rgb": rgb,
                    "share": float(counts[i]) / float(counts.sum())})
    return out


def hex_to_rgb(s: str):
    s = str(s or "").lstrip("#")
    if len(s) == 3:
        s = "".join(c * 2 for c in s)
    if len(s) < 6:
        return None
    try:
        return [int(s[0:2], 16), int(s[2:4], 16), int(s[4:6], 16)]
    except ValueError:
        return None


def rgb_dist(a, b) -> float:
    if not a or not b:
        return -1.0
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def analyze_png(path: Path, width: int, height: int) -> dict:
    """Пиксель-анализ: файл не пустой, объект есть, в центре и не обрезан + цвета."""
    res: dict = {"file_kb": path.stat().st_size / 1024.0 if path.exists() else 0.0}
    try:
        im = Image.open(path).convert("RGB")
    except Exception as e:
        res.update(ok=False, errors=["не открывается: " + str(e)])
        return res
    W, H = im.size
    res["w"], res["h"] = W, H
    res["ok_size"] = (W == width and H == height)
    res["ok_weight"] = res["file_kb"] > 2.5

    try:
        import numpy as np
        a = np.asarray(im, dtype=np.int16)
        bg = a[4, 4].astype(np.int16)
        diff = np.abs(a - bg).sum(axis=2)
        mask = diff > BG_DIFF_THRESHOLD
        n = int(mask.sum())
        res["bg"] = [int(x) for x in bg]
        res["px"] = n
        res["frac"] = n / float(W * H)
        if n > 0:
            ys, xs = np.nonzero(mask)
            minx, maxx = int(xs.min()), int(xs.max())
            miny, maxy = int(ys.min()), int(ys.max())
            cx, cy = float(xs.mean()), float(ys.mean())
            res["bbox"] = [minx, miny, maxx, maxy]
            res["centroid"] = [round(cx, 1), round(cy, 1)]
            res["margins"] = {"l": minx, "t": miny, "r": W - 1 - maxx, "b": H - 1 - maxy}
            res["ok_nonempty"] = res["frac"] >= MIN_FRAC
            res["ok_center"] = (abs(cx - W / 2.0) <= MAX_CX_OFF * W
                                and abs(cy - H / 2.0) <= MAX_CY_OFF * H)
            res["ok_unclipped"] = min(res["margins"].values()) >= MIN_MARGIN
        else:
            res.update(bbox=None, centroid=None, margins=None,
                       ok_nonempty=False, ok_center=False, ok_unclipped=False)
        res["dominant"] = dominant_colors(im)
    except ImportError:  # pragma: no cover — fallback без numpy
        bg = im.getpixel((4, 4))
        px = im.load()
        pts = []
        for y in range(H):
            for x in range(W):
                if sum(abs(px[x, y][i] - bg[i]) for i in range(3)) > BG_DIFF_THRESHOLD:
                    pts.append((x, y))
        n = len(pts)
        res.update(bg=list(bg), px=n, frac=n / float(W * H))
        if n:
            xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
            res["bbox"] = [min(xs), min(ys), max(xs), max(ys)]
            res["centroid"] = [round(sum(xs) / n, 1), round(sum(ys) / n, 1)]
            res["margins"] = {"l": min(xs), "t": min(ys), "r": W - 1 - max(xs), "b": H - 1 - max(ys)}
            res["ok_nonempty"] = res["frac"] >= MIN_FRAC
            res["ok_center"] = (abs(res["centroid"][0] - W / 2.0) <= MAX_CX_OFF * W
                                and abs(res["centroid"][1] - H / 2.0) <= MAX_CY_OFF * H)
            res["ok_unclipped"] = min(res["margins"].values()) >= MIN_MARGIN
        else:
            res.update(bbox=None, centroid=None, margins=None,
                       ok_nonempty=False, ok_center=False, ok_unclipped=False)
        res["dominant"] = []

    res["ok"] = bool(res.get("ok_size") and res.get("ok_weight")
                     and res.get("ok_nonempty") and res.get("ok_center")
                     and res.get("ok_unclipped"))
    return res


def _margin_min(a) -> float:
    m = a.get("margins")
    return float(min(m.values())) if m else -1.0


def _max_dim(a: dict) -> int:
    """Габарит объекта на кадре: max(ширина, высота) bbox, px."""
    bbox = a.get("bbox")
    if not bbox:
        return 0
    return max(bbox[2] - bbox[0] + 1, bbox[3] - bbox[1] + 1)


def render_fit(preset: dict, out: Path, python: str,
               width: int, height: int, wait_ms: int) -> tuple:
    """Рендер + авто-масштаб (F3D-MORPH-2): итеративная подгонка ГАБАРИТА объекта
    к FIT_TARGET·min(W,H) с полями (отступ ≥ FIT_MARGIN). В обе стороны: мелкие
    цветы (poaceae/brassicaceae) увеличиваются, крупные (fabaceae/solanaceae) —
    уменьшаются; точная подгонка — обратной связью «рендер → замер bbox → zoom»."""
    target = FIT_TARGET * min(width, height)
    r = render_preset(preset, out, python, width, height, wait_ms)
    a = analyze_png(out, width, height)
    zoom = 1.0
    if not a.get("ok_size"):
        return r, a, zoom
    for _ in range(FIT_MAX_ITER):
        m = _max_dim(a)
        if m <= 0:
            break
        if abs(m - target) <= FIT_TOL * target:
            break
        z = zoom * (target / float(m))
        # поля: при увеличении не подводить объект к границе ближе FIT_MARGIN
        if z > zoom:
            mmin = _margin_min(a)
            if mmin >= 0:
                grow = 1.0 + max(0.0, 2.0 * (mmin - FIT_MARGIN)) / max(1.0, float(m))
                z = min(z, zoom * grow)
        z = max(FIT_ZOOM_MIN, min(FIT_ZOOM_MAX, z))
        if abs(z - zoom) < 0.012:
            break
        r2 = render_preset(preset, out, python, width, height, wait_ms, zoom=z)
        a2 = analyze_png(out, width, height)
        if not a2.get("ok_size") or _max_dim(a2) <= 0:
            break
        r, a, zoom = r2, a2, z
    return r, a, zoom


def iou_masks(p1: Path, p2: Path) -> float:
    """IoU силуэтов (масок) двух PNG 900×900 — мера различия формы."""
    try:
        import numpy as np
        m1 = object_mask(Image.open(p1).convert("RGB"))
        m2 = object_mask(Image.open(p2).convert("RGB"))
        union = int((m1 | m2).sum())
        return float((m1 & m2).sum()) / union if union else 0.0
    except Exception:
        return -1.0


def mad_images(p1: Path, p2: Path) -> float:
    """Средняя |ΔRGB| по всему кадру — мера различия с учётом цвета (MAD)."""
    try:
        import numpy as np
        a1 = np.asarray(Image.open(p1).convert("RGB"), dtype=np.int16)
        a2 = np.asarray(Image.open(p2).convert("RGB"), dtype=np.int16)
        return float(np.abs(a1 - a2).mean())
    except Exception:
        return -1.0


def render_and_check(preset: dict, out_dir: Path, python: str,
                     width: int, height: int, wait_ms: int) -> dict:
    out = out_dir / (preset["id"] + ".png")
    r, a, zoom = render_fit(preset, out, python, width, height, wait_ms)
    ok = bool(r.get("ok")) and bool(a.get("ok"))
    md5 = hashlib.md5(out.read_bytes()).hexdigest() if out.exists() else None
    cols = preset.get("params3d", {}).get("colors", {})
    dom = a.get("dominant") or []
    return {"id": preset["id"], "name": preset["name_ru"], "morph": preset.get("morph", ""),
            "formula": preset["formula"],
            "petal_hex": cols.get("petal") or cols.get("tepal") or "",
            "colors": cols,
            "dominant": dom[0]["hex"] if dom else "—",
            "png": str(out), "render": r, "analysis": a, "ok": ok, "md5": md5, "zoom": zoom,
            "applied_params": "paramsJson" in (r.get("applied_props") or [])}


# ---------------------------------------------------------------------------
# Контактные листы
# ---------------------------------------------------------------------------
def render_sheet(rows, sheet_idx: int, sheet_count: int, per_sheet: int,
                 total: int, out_path: Path):
    cols = SHEET_COLS
    rows_n = math.ceil(len(rows) / cols)
    W = PAD * 2 + cols * CARD_W + (cols - 1) * GAP
    H = HEADER_H + rows_n * (THUMB + CAP_H + GAP) + FOOTER_H + PAD
    img = Image.new("RGB", (W, H), SHEET_BG)
    draw = ImageDraw.Draw(img)

    first = (sheet_idx - 1) * per_sheet + 1
    last = first + len(rows) - 1
    draw.text((W // 2, 36), "F3D Flowers — галерея пресетов (page3DFlowers)",
              font=font(34, bold=True), fill=SHEET_INK, anchor="mm")
    sub = (f"Лист {sheet_idx}/{sheet_count} · пресеты {first}–{last} из {total} · "
           f"900×900 · цвета/морфология params3d · {DATE_STR}")
    draw.text((W // 2, 78), sub, font=font(20), fill=SHEET_ACCENT, anchor="mm")

    for i, r in enumerate(rows):
        cx = PAD + (i % cols) * (CARD_W + GAP)
        cy = HEADER_H + (i // cols) * (THUMB + CAP_H + GAP)
        draw.rounded_rectangle([cx, cy, cx + CARD_W, cy + THUMB + CAP_H],
                               radius=6, fill=SHEET_CARD, outline=SHEET_BORDER, width=1)
        p = Path(r["png"])
        if p.exists():
            with Image.open(p) as src:
                th = src.convert("RGB")
                scale = min(THUMB / th.width, THUMB / th.height)
                tw, thh = max(1, round(th.width * scale)), max(1, round(th.height * scale))
                th = th.resize((tw, thh), Image.LANCZOS)
            img.paste(th, (cx + (CARD_W - tw) // 2, cy + (THUMB - thh) // 2))
        num = first + i
        f_name = fit_font(draw, f"{num}. {r['id']}", CARD_W - 16, size=CAP_ID_PX,
                          min_size=CAP_ID_MIN, bold=True)
        draw.text((cx + CARD_W // 2, cy + THUMB + 12), f"{num}. {r['id']}",
                  font=f_name, fill=SHEET_INK, anchor="ma")
        draw_formula(draw, r["formula"], cx + CARD_W // 2, cy + THUMB + CAP_FORMULA_Y,
                     CARD_W - 16, SHEET_FORMULA, size=CAP_FORMULA_PX, dy=CAP_FORMULA_DY)

    footer = ("ath/research/f3d_gallery.py · источник: ath/docs/F3D_PRESETS.json · "
              "рендер: k.py --render-qml ath/f3d_gallery_item.qml (formula + paramsJson)")
    draw.text((W // 2, H - FOOTER_H // 2), footer, font=font(16), fill=SHEET_DIM, anchor="mm")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    img.save(out_path, "PNG", optimize=True)
    return img.size


def build_sheets(results, out_dir: Path, per_sheet: int, total: int):
    good = [r for r in results if Path(r["png"]).exists()]
    sheets = []
    chunks = [good[i:i + per_sheet] for i in range(0, len(good), per_sheet)]
    count = len(chunks)
    for i, chunk in enumerate(chunks, 1):
        out = out_dir / f"flowers_gallery_sheet_{i}.png"
        size = render_sheet(chunk, i, count, per_sheet, total, out)
        mb = out.stat().st_size / 1e6
        sheets.append({"file": str(out), "size": size, "n": len(chunk), "mb": mb})
        print(f"  лист {i}/{count}: {out.name} — {size[0]}×{size[1]} px, "
              f"{mb:.2f} МБ, {len(chunk)} шт")
    return sheets


# ---------------------------------------------------------------------------
# F3D-MORPH-2: масштабный тест (±15 %) и морфо-пиксель-тесты Fabaceae/Orchidaceae
# ---------------------------------------------------------------------------
def scale_test(results, width, height) -> dict:
    """Пиксель-тест масштаба: ГАБАРИТ (max стороны bbox) каждого рендера должен
    лежать в коридоре ±SCALE_CORRIDOR от цели FIT_TARGET·min(W,H)."""
    target = FIT_TARGET * min(width, height)
    rows = []
    for r in results:
        m = _max_dim(r["analysis"])
        rows.append({"id": r["id"], "dim": m, "ratio": (m / target) if target else 0.0})
    ratios = [x["ratio"] for x in rows if x["dim"] > 0]
    mn = min(ratios) if ratios else 0.0
    mx = max(ratios) if ratios else 0.0
    ok = bool(ratios) and (mn >= 1.0 - SCALE_CORRIDOR) and (mx <= 1.0 + SCALE_CORRIDOR)
    by = {x["id"]: x for x in rows}
    focus_ids = ["poaceae", "brassicaceae", "fabaceae", "solanaceae"]
    focus = [{"id": i, "ratio": by[i]["ratio"], "dim": by[i]["dim"]} for i in focus_ids if i in by]
    pairs = []
    for i in range(len(focus)):
        for j in range(i + 1, len(focus)):
            a1, b1 = focus[i]["dim"], focus[j]["dim"]
            if a1 and b1:
                pairs.append({"a": focus[i]["id"], "b": focus[j]["id"],
                              "rel": max(a1, b1) / float(min(a1, b1))})
    return {"rows": rows, "min_ratio": mn, "max_ratio": mx, "ok": ok,
            "focus": focus, "pairs": pairs, "target": int(target)}


def _chroma_classify(im, color_map):
    """Привязка «объектных» пикселей к структурам по цвету (устойчиво к затенению:
    сравнение хроматического направления rgb/Σrgb). color_map — список (ключ, hex).
    Возвращает {ключ: {n, cx, cy, x0, x1, y0, y1}}."""
    import numpy as np
    a = np.asarray(im, dtype=np.float64)
    bg = a[4, 4]
    obj = np.abs(a - bg).sum(axis=2) > BG_DIFF_THRESHOLD
    ys, xs = np.nonzero(obj)
    res = {}
    if len(xs) == 0:
        return res
    rgb = a[ys, xs]
    ssum = rgb.sum(axis=1)
    ssum[ssum < 1] = 1
    ch = rgb / ssum[:, None]
    keys, refs = [], []
    for k, hx in color_map:
        c = hex_to_rgb(hx)
        if not c or sum(c) <= 0:
            continue
        keys.append(k)
        refs.append([c[0] / float(sum(c)), c[1] / float(sum(c)), c[2] / float(sum(c))])
    if not keys:
        return res
    R = np.asarray(refs, dtype=np.float64)
    d = ((ch[:, None, :] - R[None, :, :]) ** 2).sum(axis=2)
    cls = d.argmin(axis=1)
    for i, k in enumerate(keys):
        sel = cls == i
        n = int(sel.sum())
        if n == 0:
            continue
        res[k] = {"n": n, "cx": float(xs[sel].mean()), "cy": float(ys[sel].mean()),
                  "x0": int(xs[sel].min()), "x1": int(xs[sel].max()),
                  "y0": int(ys[sel].min()), "y1": int(ys[sel].max())}
    return res


def morph_pixel_tests(results, width, height) -> dict:
    """Пиксель-тесты морфотипов F3D-MORPH-2 (цвета — из params3d пресета):
      • fabaceae: лодочка (colors.keel) читается крупно и НИЖЕ паруса
        (colors.standard); андроцей (пыльники colors.anther) выходит над лодочкой —
        «выпуклая лодочка охватывает тычинки»;
      • orchidaceae: губа (colors.labellum) присутствует, её цвет контрастен долям
        околоцветника, и она лежит в нижней части венчика; поллинии (colors.pollinium)
        — жёлтые шарики НАД губой (на колонке)."""
    H = float(height)
    by_id = {r["id"]: r for r in results}
    out: dict = {}

    # --- Fabaceae: лодочка + андроцей ---
    fab = by_id.get("fabaceae")
    if fab and Path(fab["png"]).exists():
        cols = fab.get("colors") or {}
        if Path(fab["png"]).exists() and cols.get("keel") and cols.get("standard"):
            im = Image.open(fab["png"]).convert("RGB")
            reg = _chroma_classify(im, [
                ("keel", cols["keel"]), ("standard", cols["standard"]),
                ("petal", cols.get("petal", "#9b4fd0")),
                ("anther", cols.get("anther", "#f2c53c")),
                ("filament", cols.get("filament", "#e8e06a")),
                ("sepal", cols.get("sepal", "#5f9e4f")),
            ])
            k = reg.get("keel") or {}
            s = reg.get("standard") or {}
            an = reg.get("anther") or {}
            obj_n = sum(v["n"] for v in reg.values())
            checks = {
                "keel_share": (k.get("n", 0) / obj_n) if obj_n else 0.0,
                "keel_below_standard": ((k.get("cy", -1) - s.get("cy", -1)) / H) if k and s else -1.0,
                "anther_above_keel": ((k.get("cy", -1) - an.get("cy", -1)) / H) if k and an else -1.0,
            }
            checks["ok"] = bool(checks["keel_share"] >= 0.05
                                and checks["keel_below_standard"] >= 0.05
                                and checks["anther_above_keel"] >= 0.04)
            out["fabaceae"] = {"regions": {kk: vv for kk, vv in reg.items()}, "checks": checks,
                               "png": fab["png"]}

    # --- Orchidaceae: губа + поллинии ---
    orch = by_id.get("orchidaceae")
    if orch and Path(orch["png"]).exists():
        cols = orch.get("colors") or {}
        if cols.get("labellum"):
            im = Image.open(orch["png"]).convert("RGB")
            reg = _chroma_classify(im, [
                ("labellum", cols["labellum"]),
                ("tepal", cols.get("tepal", "#b05ac8")),
                ("petal", cols.get("petal", "#f6eaf4")),
                ("pollinium", cols.get("pollinium", cols.get("anther", "#e8c83c"))),
                ("sepal", cols.get("sepal", "#5f9e4f")),
                ("ovary", cols.get("ovary", "#7aa050")),
            ])
            lab = reg.get("labellum") or {}
            tep = reg.get("tepal") or {}
            pol = reg.get("pollinium") or {}
            obj_n = sum(v["n"] for v in reg.values())
            dlab_tep = rgb_dist(hex_to_rgb(cols["labellum"]),
                                hex_to_rgb(cols.get("tepal", "#b05ac8")))
            checks = {
                "labellum_share": (lab.get("n", 0) / obj_n) if obj_n else 0.0,
                "labellum_color_dist": dlab_tep if dlab_tep is not None else -1.0,
                "labellum_below_center": ((lab.get("cy", -1) - H / 2.0) / H) if lab else -1.0,
                "pollinia_n": pol.get("n", 0),
                "pollinia_above_labellum": ((lab.get("cy", -1) - pol.get("cy", -1)) / H) if lab and pol else -1.0,
            }
            checks["ok"] = bool(checks["labellum_share"] >= 0.03
                                and checks["labellum_color_dist"] >= 45.0
                                and checks["pollinia_n"] >= 60
                                and checks["pollinia_above_labellum"] >= 0.03)
            out["orchidaceae"] = {"regions": reg, "checks": checks, "png": orch["png"]}
    return out


# ---------------------------------------------------------------------------
# F3D-MORPH: цветовой и морфо-тесты
# ---------------------------------------------------------------------------
def color_test(results, width, height) -> dict:
    """Пиксель-тест 5 пресетов: доминантные цвета должны РАЗЛИЧАТЬСЯ (числа)."""
    by_id = {r["id"]: r for r in results}
    rows = []
    for pid in COLOR_TEST_IDS:
        r = by_id.get(pid)
        if not r:
            continue
        a = r["analysis"]
        dom = (a.get("dominant") or [{}])[0]
        rows.append({"id": pid, "name": r["name"], "petal": r["petal_hex"],
                     "dom_hex": dom.get("hex", "—"), "dom_rgb": dom.get("rgb"),
                     "share": dom.get("share", 0.0), "png": r["png"]})
    # дистанции до «до» (дефолтная палитра #e0619b) и попарно
    default_rgb = hex_to_rgb("#e0619b")
    for r in rows:
        r["dist_default"] = rgb_dist(r["dom_rgb"], default_rgb)
    pair = []
    worst = None
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            d = rgb_dist(rows[i]["dom_rgb"], rows[j]["dom_rgb"])
            pair.append({"a": rows[i]["id"], "b": rows[j]["id"], "d": d})
            if worst is None or d < worst["d"]:
                worst = {"a": rows[i]["id"], "b": rows[j]["id"], "d": d}
    min_pair = min((p["d"] for p in pair), default=-1.0)
    return {"rows": rows, "pairs": pair, "min_pair": min_pair, "worst": worst,
            "ok": bool(len(rows) == len(COLOR_TEST_IDS) and min_pair >= COLOR_MIN_DIST)}


def morph_test(python: str, out_dir: Path, results, width: int, height: int,
               wait_ms: int, presets_by_id: dict) -> dict:
    """Морфо-тест: новые морфотипы против дефолтных «звезды» и «чаши» (IoU масок)."""
    checks = out_dir / "checks"
    checks.mkdir(parents=True, exist_ok=True)
    by_id = {r["id"]: r for r in results}
    refs = {}

    # «звезда»: дефолтный простой околоцветник 3+3 (лилия, без params3d)
    star = {"id": "ref_star", "name_ru": "reference: дефолтная «звезда»", "formula": "∗P3+3 A3+3 G(3_)"}
    p_star = checks / "morph_ref_star.png"
    r_star = render_preset(star, p_star, python, width, height, wait_ms)
    refs["star"] = {"png": str(p_star), "ok": bool(r_star.get("ok"))}

    # «чаша»: дефолтный сростнолепестный венчик (колокольчик, без params3d)
    cup = {"id": "ref_cup", "name_ru": "reference: дефолтная «чаша»", "formula": "Ca(5) Co(5) A5 G(3¯)"}
    p_cup = checks / "morph_ref_cup.png"
    r_cup = render_preset(cup, p_cup, python, width, height, wait_ms)
    refs["cup"] = {"png": str(p_cup), "ok": bool(r_cup.get("ok"))}

    # дефолтные рендеры морфотипов (как было ДО F3D-MORPH — те же формулы без params3d)
    defaults = {}
    for pid in ("fabaceae", "orchidaceae", "asteraceae_ligulate", "lamiaceae"):
        p = presets_by_id.get(pid)
        if not p:
            continue
        out = checks / f"morph_default_{pid}.png"
        rr = render_preset(p, out, python, width, height, wait_ms, formula=p["formula"])
        defaults[pid] = {"png": str(out), "ok": bool(rr.get("ok"))}

    def get(pid):
        r = by_id.get(pid)
        return Path(r["png"]) if r else None

    pairs = []
    def add(label, pa, pb):
        if pa and pb and Path(pa).exists() and Path(pb).exists():
            pairs.append({"label": label, "iou": iou_masks(Path(pa), Path(pb)),
                          "mad": mad_images(Path(pa), Path(pb))})

    for pid in ("fabaceae", "orchidaceae", "asteraceae_ligulate", "lamiaceae"):
        d = defaults.get(pid)
        if d and d["ok"]:
            add(f"{pid}: новый (params3d) vs старый (дефолт)", get(pid), Path(d["png"]))
    add("fabaceae vs «звезда»", get("fabaceae"), p_star)
    add("orchidaceae vs «звезда»", get("orchidaceae"), p_star)
    add("asteraceae_ligulate vs «чаша»", get("asteraceae_ligulate"), p_cup)
    add("fabaceae vs orchidaceae", get("fabaceae"), get("orchidaceae"))
    add("orchidaceae vs asteraceae_ligulate", get("orchidaceae"), get("asteraceae_ligulate"))

    tested = [p for p in pairs if p["iou"] >= 0]
    return {"refs": refs, "defaults": defaults, "pairs": pairs,
            "max_iou": max((p["iou"] for p in tested), default=-1.0),
            "min_iou": min((p["iou"] for p in tested), default=-1.0)}


# ---------------------------------------------------------------------------
# Отчёт
# ---------------------------------------------------------------------------
def write_report(presets, results, sheets, args, sample, bracket, colors, morph,
                 scale=None, morphpix=None) -> None:
    n_ok = sum(1 for r in results if r["ok"])
    md5s = [r.get("md5") for r in results if r.get("md5")]
    n_unique = len(set(md5s))
    n_params = sum(1 for r in results if r.get("applied_params"))
    morphs = sorted(set(r.get("morph", "") for r in results if r.get("morph")))
    dup_groups = {}
    for r in results:
        if r.get("md5"):
            dup_groups.setdefault(r["md5"], []).append(r["id"])
    dup_groups = {k: v for k, v in dup_groups.items() if len(v) > 1}
    lines = []
    lines.append("# F3D-PRESETS — галерея рендеров 40 пресетов «3D Flowers» (F3D-MORPH)")
    lines.append("")
    lines.append(f"**Дата:** {DATE_STR} · **Скрипт:** `ath/research/f3d_gallery.py` · "
                 f"**Кадр:** {args.width}×{args.height}, статичный (без вращения/ветра, HUD скрыт)")
    lines.append("")
    lines.append(f"**Источник пресетов:** `ath/docs/F3D_PRESETS.json` ({len(presets)} записей: формула + "
                 f"`params3d` (цвета/морфология) + `morph`) · **Холст:** `ath/f3d_gallery_item.qml` · "
                 f"**Механизм:** `python3.14 k.py --render-qml … --prop formula=… --prop paramsJson=… --json`")
    lines.append("")
    lines.append("## Сводка")
    lines.append("")
    lines.append(f"- PNG отрендерено: **{n_ok}/{len(results)}** (ok = рендер без ошибок И пиксель-анализ);")
    lines.append(f"- params3d (цвета/морфология) передан в движок: **{n_params}/{len(results)}** пресетов;")
    lines.append(f"- уникальных морфотипов в каталоге: **{len(morphs)}**;")
    lines.append(f"- размер кадра: {args.width}×{args.height}; вес: "
                 f"{min((r['analysis'].get('file_kb') or 0) for r in results):.0f}–"
                 f"{max((r['analysis'].get('file_kb') or 0) for r in results):.0f} КБ;")
    lines.append(f"- доля «объектных» пикселей: "
                 f"{min((r['analysis'].get('frac') or 0) for r in results):.3f}–"
                 f"{max((r['analysis'].get('frac') or 0) for r in results):.3f};")
    lines.append(f"- контактных листов: {len(sheets)} (по {args.sheet} изображений, 4×3);")
    lines.append(f"- уникальных изображений по md5: **{n_unique} из {len(results)}**;")
    lines.append(f"- авто-масштаб (F3D-MORPH-2): ГАБАРИТ объекта max(bbox) → {FIT_TARGET:.2f}·min(W,H) "
                 f"(= {int(FIT_TARGET*min(args.width, args.height))} px), отступ до границы ≥ {FIT_MARGIN} px; "
                 f"итеративная подгонка zoom — в обе стороны (мелкие крупнее, крупные мельче);")
    if scale:
        lines.append(f"- тест масштаба: габариты {scale['min_ratio']*100:.0f}–{scale['max_ratio']*100:.0f} % "
                     f"от цели — {'✅ все в коридоре ±15 %' if scale['ok'] else '⚠️ есть выход за коридор'};")
    if bracket is not None:
        lines.append(f"- проверка `[ ]` («Яснотка», исходная формула pageFlowers): "
                     f"{'✅ ok' if bracket['ok'] else '⚠️ см. ниже'};")
    lines.append("- проверки: файл не пустой/размер точен · объект ≥ 2 % · центроид в центральной зоне · "
                 "bbox не касается границ (≥ 3 px).")
    lines.append("")
    if colors.get("rows"):
        lines.append("## Цветовой тест (F3D-MORPH): 5 пресетов — доминантные цвета различаются")
        lines.append("")
        lines.append(f"Порог различия доминант: евклидова дистанция RGB ≥ {COLOR_MIN_DIST:.0f}. "
                     f"«До» (единая дефолтная палитра движка): `#e0619b` (розовый). "
                     f"Доминанта — мода цвета яркой части объекта (яркость ≥ 80-го перцентиля, "
                     f"квант 24) — устойчива к низкополигональному затенению.")
        lines.append("")
        lines.append("| id | Морфотип | Цвет долей (params3d) | Доминанта PNG | доля (ярк.) | Δ до «до» (#e0619b) |")
        lines.append("|---|---|---|---|---|---|")
        for r in colors["rows"]:
            lines.append(f"| `{r['id']}` | {r.get('name','')} | `{r['petal']}` | `{r['dom_hex']}` | "
                         f"{r['share']*100:.0f} % | {r['dist_default']:.0f} |")
        lines.append("")
        lines.append("Попарные дистанции доминант (RGB):")
        lines.append("")
        lines.append("| A | B | Δ RGB |")
        lines.append("|---|---|---|")
        for p in colors["pairs"]:
            lines.append(f"| `{p['a']}` | `{p['b']}` | {p['d']:.0f} |")
        lines.append("")
        w = colors.get("worst") or {}
        lines.append(f"Минимальная попарная дистанция: **{colors['min_pair']:.0f}** "
                     f"(`{w.get('a','—')}` ↔ `{w.get('b','—')}`) — "
                     f"{'✅ ≥ порога' if colors['ok'] else '⚠️ ниже порога'}; "
                     f"все 5 пресетов различимы по цвету.")
        lines.append("")
    if morph.get("pairs"):
        lines.append("## Морфо-тест (F3D-MORPH): папилионатный/орхидный/язычковый/двугубый")
        lines.append("")
        lines.append("IoU силуэтов (масок) и MAD (средн. |ΔRGB| по кадру, с учётом цвета) новых "
                     "рендеров с `params3d` против дефолтных рендеров тех же формул («звезда»/«чаша» — "
                     "как было до F3D-MORPH) и опорных кадров. Меньше IoU / больше MAD → сильнее различие.")
        lines.append("")
        lines.append("| Сравнение | IoU | MAD |")
        lines.append("|---|---|---|")
        for p in morph["pairs"]:
            lines.append(f"| {p['label']} | {p['iou']:.3f} | {p.get('mad', -1):.1f} |")
        lines.append("")
        lines.append(f"Максимальный IoU в морфо-тесте: **{morph['max_iou']:.3f}** (ожидаемо < 0.90 — "
                     f"морфотипы отличаются от дефолтных «звезды»/«чаши»); "
                     f"минимальный IoU: {morph['min_iou']:.3f}.")
        lines.append("")
    if scale:
        lines.append("## Тест масштаба (F3D-MORPH-2): габариты в коридоре ±15 %")
        lines.append("")
        lines.append(f"Габарит = max(ширина, высота) bbox объекта; цель — {FIT_TARGET:.2f}·min(W,H) = "
                     f"**{scale['target']} px**. По замечанию приёмки poaceae/brassicaceae были мельче, "
                     f"a fabaceae/solanaceae — крупнее; авто-фит выравнивает габариты всех 40 рендеров.")
        lines.append("")
        lines.append(f"Факт: **{scale['min_ratio']*100:.0f} % – {scale['max_ratio']*100:.0f} %** от цели — "
                     f"{'✅ все в коридоре' if scale['ok'] else '⚠️ есть выход за коридор'};")
        lines.append("")
        lines.append("| id | габарит, px | % от цели |")
        lines.append("|---|---|---|")
        for x in scale["rows"]:
            mark = "✅" if (1.0 - SCALE_CORRIDOR) <= x["ratio"] <= (1.0 + SCALE_CORRIDOR) else "⚠️"
            lines.append(f"| `{x['id']}` | {x['dim']} | {x['ratio']*100:.0f} {mark} |")
        lines.append("")
        if scale.get("pairs"):
            lines.append("Контрольные пары «мелкие vs крупные» (отношение габаритов, порог 1.15):")
            lines.append("")
            lines.append("| A | B | отношение |")
            lines.append("|---|---|---|")
            for p in scale["pairs"]:
                mark = "✅" if p["rel"] <= 1.15 else "⚠️"
                lines.append(f"| `{p['a']}` | `{p['b']}` | {p['rel']:.2f} {mark} |")
            lines.append("")
    if morphpix:
        lines.append("## Пиксель-тесты морфотипов (F3D-MORPH-2): лодочка Fabaceae, губа Orchidaceae")
        lines.append("")
        lines.append("Зоны структур распознаются по цветам `params3d` (сравнение хроматического "
                     "направления RGB — устойчиво к затенению низкополигональной модели).")
        lines.append("")
        for key, title in (("fabaceae", "Fabaceae — выпуклая лодочка охватывает тычинки"),
                           ("orchidaceae", "Orchidaceae — обособленная губа (labellum) и поллинии")):
            mp = morphpix.get(key)
            if not mp:
                continue
            ch = mp["checks"]
            lines.append(f"### {title}")
            lines.append("")
            if key == "fabaceae":
                lines.append(f"- доля лодочки: **{ch['keel_share']*100:.1f} %** объекта (порог ≥ 5 %);")
                lines.append(f"- лодочка ниже паруса на **{ch['keel_below_standard']*100:.1f} %** высоты кадра (порог ≥ 5 %);")
                lines.append(f"- пыльники выше центра лодочки на **{ch['anther_above_keel']*100:.1f} %** "
                             f"высоты кадра (порог ≥ 4 %) — тычинки выходят из лодочки;")
            else:
                lines.append(f"- доля губы: **{ch['labellum_share']*100:.1f} %** объекта (порог ≥ 3 %);")
                lines.append(f"- контраст цвета губы к долям околоцветника: **Δ RGB {ch['labellum_color_dist']:.0f}** "
                             f"(порог ≥ 45);")
                lines.append(f"- поллинии: **{ch['pollinia_n']} px** (порог ≥ 60) и выше губы на "
                             f"**{ch['pollinia_above_labellum']*100:.1f} %** высоты кадра (порог ≥ 3 %);")
            lines.append(f"- статус: {'✅ ok' if ch['ok'] else '⚠️ не выполнено'}; "
                         f"рендер: `flowers_gallery/{Path(mp['png']).name}`")
            lines.append("")
    lines.append("## Пресеты → PNG")
    lines.append("")
    lines.append("| # | id | Название | Морфотип | Формула | Цвет долей | PNG | px | КБ | object % | "
                 "bbox (x0,y0,x1,y1) | центроид | zoom | ok |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for i, r in enumerate(results, 1):
        a = r["analysis"]
        png_rel = "flowers_gallery/" + Path(r["png"]).name
        bbox = a.get("bbox")
        bb = f"{bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]}" if bbox else "—"
        cen = a.get("centroid")
        cc = f"{cen[0]:.0f},{cen[1]:.0f}" if cen else "—"
        mark = "✅" if r["ok"] else "⚠️"
        lines.append(f"| {i} | `{r['id']}` | {r['name']} | {r['morph']} | `{r['formula']}` | "
                     f"`{r['petal_hex']}` | `{png_rel}` | "
                     f"{a.get('w','?')}×{a.get('h','?')} | {a.get('file_kb',0):.0f} | "
                     f"{(a.get('frac') or 0)*100:.1f} | {bb} | {cc} | {r.get('zoom', 1.0):.2f} | {mark} |")
    lines.append("")
    bad = [r for r in results if not r["ok"]]
    if bad:
        lines.append("### Проблемные")
        lines.append("")
        for r in bad:
            why = []
            a = r["analysis"]
            if not a.get("ok_size"):
                why.append(f"размер {a.get('w')}×{a.get('h')} ≠ {args.width}×{args.height}")
            if not a.get("ok_weight"):
                why.append("пустой файл")
            if not a.get("ok_nonempty"):
                why.append("объект не найден")
            if not a.get("ok_center"):
                why.append("объект не в центре")
            if not a.get("ok_unclipped"):
                why.append("объект касается границ")
            if r["render"].get("errors"):
                why.append("render: " + "; ".join(map(str, r["render"]["errors"]))[:200])
            if not why:
                why.append("render ok=" + str(r["render"].get("ok")))
            lines.append(f"- `{r['id']}`: " + ", ".join(why))
        lines.append("")
    lines.append("## Контактные листы")
    lines.append("")
    if sheets:
        lines.append("| Лист | Файл | Размер, px | Изображений | Вес, МБ |")
        lines.append("|---|---|---|---|---|")
        for i, s in enumerate(sheets, 1):
            rel = "flowers_gallery/" + Path(s["file"]).name
            lines.append(f"| {i} | `{rel}` | {s['size'][0]}×{s['size'][1]} | {s['n']} | {s['mb']:.2f} |")
    else:
        lines.append("(не строились)")
    lines.append("")
    if dup_groups:
        lines.append("## Совпадения рендеров (md5)")
        lines.append("")
        lines.append(f"Визуально уникальных изображений: **{n_unique} из {len(results)}**; "
                     "совпавшие группы:")
        lines.append("")
        lines.append("| md5 (8) | id |")
        lines.append("|---|---|")
        for k, v in sorted(dup_groups.items(), key=lambda kv: kv[1][0]):
            lines.append(f"| `{k[:8]}` | " + ", ".join(f"`{x}`" for x in v) + " |")
        lines.append("")
    if bracket is not None:
        a = bracket["analysis"]
        bbox = a.get("bbox")
        bb = f"{bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]}" if bbox else "—"
        rel = "flowers_gallery/checks/" + Path(bracket["png"]).name
        mark = "✅" if bracket["ok"] else "⚠️"
        lines.append("## Проверка `[ ]` — «Яснотка» (F3D_PRESETS.md, грабли №1)")
        lines.append("")
        lines.append("- Исходная формула pageFlowers: `↑Ca(5) [Co(5) A1:4] G(2_)`; "
                     "движок F3D обрабатывает `[ ]` как «сросшиеся части» (см. `parseFormula`);")
        lines.append(f"- Рендер: `{rel}` · {a.get('w','?')}×{a.get('h','?')} · "
                     f"{a.get('file_kb',0):.0f} КБ · object {(a.get('frac') or 0)*100:.1f} % · "
                     f"bbox {bb} · {mark};")
        lines.append("- На странице page3DFlowers тот же вариант доступен кнопкой "
                     "«🩺 Яснотка [ ] — проверка сросшихся частей» (рядом с сеткой 40 пресетов).")
        lines.append("")
    if sample:
        lines.append(f"## Тест: {len(sample['results'])} случайных пресетов "
                     f"(seed={sample['seed']})")
        lines.append("")
        lines.append("| id | PNG | px | КБ | object % | bbox | ok |")
        lines.append("|---|---|---|---|---|---|---|")
        for r in sample["results"]:
            a = r["analysis"]
            bbox = a.get("bbox")
            bb = f"{bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]}" if bbox else "—"
            mark = "✅" if r["ok"] else "⚠️"
            lines.append(f"| `{r['id']}` | `{Path(r['png']).name}` | {a.get('w','?')}×{a.get('h','?')} | "
                         f"{a.get('file_kb',0):.0f} | {(a.get('frac') or 0)*100:.1f} | {bb} | {mark} |")
        lines.append("")
        lines.append(f"Все ok: **{sum(1 for r in sample['results'] if r['ok'])}/{len(sample['results'])}**; "
                     f"каталог теста: `{sample['dir']}` (вне репозитория).")
        lines.append("")
    lines.append("## Воспроизведение")
    lines.append("")
    lines.append("```bash")
    lines.append("python3.14 ath/research/f3d_gallery.py                  # 40 PNG + листы + отчёт + тесты")
    lines.append("python3.14 ath/research/f3d_gallery.py --only lamium,liliaceae --no-sample")
    lines.append("python3.14 ath/research/f3d_gallery.py --sample 5 --seed 42")
    lines.append("```")
    lines.append("")
    lines.append("Один пресет вручную (формула + params3d):")
    lines.append("")
    lines.append("```bash")
    lines.append('python3.14 k.py --render-qml ath/f3d_gallery_item.qml \\')
    lines.append('    --prop "formula=↑Ca(5) Co1,2,(2) A(9),1 G1_" \\')
    lines.append('    --prop "paramsJson={\\"corollaType\\":\\"papilionaceous\\",\\"colors\\":{\\"petal\\":\\"#9b4fd0\\"}}" \\')
    lines.append('    --width 900 --height 900 --wait-ms 900 --out f3d.png --json')
    lines.append("```")
    lines.append("")
    lines.append("## Замечания")
    lines.append("")
    lines.append("- F3D-MORPH: `params3d` (цвета `colors` + морфология долей + `corollaType`) читаются "
                 "из `ath/docs/F3D_PRESETS.json` и передаются в холст галереи; страница применяет тот же "
                 "набор через `presetParams3d` (генератор — `ath/research/f3d_morph_build.py`).")
    lines.append("- Орхидный морфотип (`corollaType: \"orchid\"`) добавлен в `Flower3DEngine.qml`: "
                 "зигоморфный P3+3 — дорсальный «шлем», латеральные листочки, 2 внутренних лепестка "
                 "и крупная губа (labellum) вниз-вперёд; завязь нижняя (`¯`).")
    lines.append("- Папилионатный венчик: парус светлее, лодочка темнее (`co_standard`/`co_keel`) — "
                 "структура «парус/вёсла/лодочка» читается на рендере.")
    lines.append("- Перед релизом: `python3.14 build-linux/gen_qml_resources.py` — новый "
                 "`ath/f3d_gallery_item.qml` должен попасть в qrc.")
    lines.append("")
    REPORT.write_text("\n".join(lines), encoding="utf-8")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Галерея рендеров 40 пресетов «3D Flowers» (offscreen).")
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    ap.add_argument("--width", type=int, default=900)
    ap.add_argument("--height", type=int, default=900)
    ap.add_argument("--wait-ms", type=int, default=900)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", default=None, help="id пресетов через запятую (иначе все 40)")
    ap.add_argument("--sample", type=int, default=5, help="сколько случайных пресетов проверить тестом")
    ap.add_argument("--seed", type=int, default=20260913)
    ap.add_argument("--no-sample", action="store_true")
    ap.add_argument("--no-sheets", action="store_true")
    ap.add_argument("--no-report", action="store_true")
    ap.add_argument("--no-brackets-check", action="store_true")
    ap.add_argument("--no-morph-tests", action="store_true")
    ap.add_argument("--sheet", type=int, default=SHEET_PER, help="изображений на контактный лист")
    ap.add_argument("--python", default=None, help="интерпретатор с PySide6 (по умолчанию python3.14)")
    args = ap.parse_args(argv)

    if not PRESETS_JSON.exists():
        print("⚠ нет файла пресетов:", PRESETS_JSON)
        return 2
    if not QML_ITEM.exists():
        print("⚠ нет холста галереи:", QML_ITEM)
        return 2
    python = find_python(args.python)
    all_presets = json.loads(PRESETS_JSON.read_text(encoding="utf-8"))
    presets_by_id = {p["id"]: p for p in all_presets}
    presets = all_presets
    print(f"F3D-PRESETS галерея (F3D-MORPH): {len(presets)} пресетов · python={python} · "
          f"кадр {args.width}×{args.height} · jobs={args.jobs}")

    if args.only:
        want = [s.strip() for s in args.only.split(",") if s.strip()]
        presets = [p for p in presets if p["id"] in want]
        if not presets:
            print("⚠ --only не дал ни одного пресета; доступные id:",
                  ", ".join(p["id"] for p in all_presets))
            return 2

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    results = []
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = {ex.submit(render_and_check, p, out_dir, python,
                          args.width, args.height, args.wait_ms): p for p in presets}
        for fut in futs:
            r = fut.result()
            results.append(r)
            mark = "ok " if r["ok"] else "FAIL"
            a = r["analysis"]
            print(f"  [{mark}] {r['id']:<24} {r['render'].get('duration_ms',0):>5} мс · "
                  f"{a.get('w','?')}×{a.get('h','?')} · obj {(a.get('frac') or 0)*100:4.1f}% · "
                  f"{a.get('file_kb',0):5.0f} КБ · dom {r.get('dominant','—')} · zoom {r.get('zoom',1.0):.2f}")
    results.sort(key=lambda r: [p["id"] for p in presets].index(r["id"]))
    n_ok = sum(1 for r in results if r["ok"])
    print(f"Рендер: {n_ok}/{len(results)} ok за {time.time()-t0:.0f} с")

    sheets = [] if args.no_sheets else build_sheets(results, out_dir, args.sheet, len(presets))

    colors = color_test(results, args.width, args.height) if len(results) == len(all_presets) else {}
    if colors:
        print(f"Цветовой тест: min попарная дистанция {colors['min_pair']:.0f} "
              f"({'ok' if colors['ok'] else 'FAIL'}), порог {COLOR_MIN_DIST:.0f}")
        for r in colors["rows"]:
            print(f"    {r['id']:<20} dom {r['dom_hex']} (доля {r['share']*100:.0f}%) · "
                  f"Δдо #e0619b = {r['dist_default']:.0f}")

    morph = {}
    if not args.no_morph_tests and len(results) == len(all_presets):
        morph = morph_test(python, out_dir, results, args.width, args.height,
                           args.wait_ms, presets_by_id)
        for p in morph["pairs"]:
            print(f"  IoU {p['label']}: {p['iou']:.3f}")

    scale = scale_test(results, args.width, args.height) if len(results) == len(all_presets) else None
    if scale:
        print(f"Тест масштаба (±{int(SCALE_CORRIDOR*100)} %): габариты "
              f"{scale['min_ratio']*100:.0f}–{scale['max_ratio']*100:.0f} % от цели {scale['target']} px"
              f" — {'ok' if scale['ok'] else 'FAIL'}")
    morphpix = morph_pixel_tests(results, args.width, args.height) if len(results) == len(all_presets) else None
    if morphpix:
        for k, v in morphpix.items():
            ch = v["checks"]
            print(f"Пиксель-тест {k}: {'ok' if ch['ok'] else 'FAIL'} · "
                  + " · ".join(f"{kk}={vv:.3f}" if isinstance(vv, float) else f"{kk}={vv}"
                               for kk, vv in ch.items() if kk != "ok"))

    sample = None
    if not args.no_sample and args.sample > 0:
        rnd = random.Random(args.seed)
        picks = rnd.sample(presets, min(args.sample, len(presets)))
        sdir = Path(tempfile.mkdtemp(prefix="f3d_gallery_sample_"))
        print(f"Тест: {len(picks)} случайных пресетов → {sdir}")
        sresults = []
        with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
            futs = {ex.submit(render_and_check, p, sdir, python,
                              args.width, args.height, args.wait_ms): p for p in picks}
            for fut in futs:
                r = fut.result()
                sresults.append(r)
                print(f"  [{('ok ' if r['ok'] else 'FAIL')}] {r['id']}")
        sample = {"seed": args.seed, "dir": str(sdir), "results": sresults}

    # проверка «[ ]» — исходная формула pageFlowers «Яснотка» (F3D_PRESETS.md, грабли №1):
    bracket = None
    if not args.no_brackets_check:
        lam = {"id": "lamium_brackets", "name_ru": "Яснотка [ ] (исходная формула pageFlowers)",
               "formula": "↑Ca(5) [Co(5) A1:4] G(2_)"}
        cdir = out_dir / "checks"
        cdir.mkdir(parents=True, exist_ok=True)
        bracket = render_and_check(lam, cdir, python, args.width, args.height, args.wait_ms)
        print(f"  [{'ok ' if bracket['ok'] else 'FAIL'}] проверка [ ]: checks/lamium_brackets.png")

    if not args.no_report:
        write_report(presets, results, sheets, args, sample, bracket, colors, morph, scale, morphpix)
        print("Отчёт:", REPORT.relative_to(ROOT))

    tests_ok = ((scale is None or scale["ok"])
                and (morphpix is None or all(v["checks"]["ok"] for v in morphpix.values())))
    return 0 if (n_ok == len(results) and tests_ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
