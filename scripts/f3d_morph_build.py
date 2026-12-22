#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""F3D-MORPH — генератор params3d (цвета + морфология) для 40 пресетов «3D Flowers».

Проблема (диагноз F3D-MORPH): `ath/docs/F3D_PRESETS.json` содержал только `formula`,
поэтому и страница, и галерея (`ath/research/f3d_gallery.py` → `ath/f3d_gallery_item.qml`)
рендерили все 40 пресетов дефолтными Θ (`Flower3DEngine.defaultParams()`): одна розовая
палитра `#e0619b`, одна форма долей, без морфотипов.

Что делает скрипт (идемпотентно):
  1. читает `ath/docs/F3D_PRESETS.json`;
  2. добавляет/обновляет в каждой из 40 записей:
       - `params3d`  — Θ-параметры движка: морфология долей (L/W, a/b, curl, cup,
                       ruffle, twist, tilt, трубка, тип венчика) + полная палитра
                       `colors` (petal/petal2/tepal/tepal2/sepal/sepal2/filament/
                       staminode/anther/ovary/style/stigma/axis/stem/stem2/leaf/leaf2);
       - `morph`     — русское имя морфотипа (папилионатный, орхидный, двугубый,
                       язычковый, трубчатый, эпигинный и т.д.);
  3. синхронизирует блок `presetParams3d` в `ath/page3DFlowers.qml`
     (чтобы кнопки 40 пресетов на странице применяли цвета/морфологию).

Цвета заданы по ботанике семейств (см. шапку SPEC: Violaceae фиолетовый,
Papaveraceae алый, Nymphaeaceae белый+жёлтый, Asteraceae жёлтый/синий, Orchidaceae
пурпур+белый, Fabaceae пурпур/розовый, Liliaceae оранжево-лилейный, Iridaceae
сине-фиолетовый, Rosaceae розовый, Ranunculaceae жёлтый, Malvaceae пурпур с тёмным
центром, Campanulaceae сине-фиолетовый, Primulaceae жёлтый, Gentianaceae синий,
Onagraceae розово-белый, Ericaceae белый/розовый …).

Запуск: python3.14 ath/research/f3d_morph_build.py [--check]
        python3.14 ath/research/f3d_morph_build.py --check   # только проверка, без записи
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRESETS_JSON = ROOT / "ath" / "docs" / "F3D_PRESETS.json"
PAGE_QML = ROOT / "ath" / "page3DFlowers.qml"

# --- палитра: ключи движка Flower3DEngine (_mergeParams → p.colors[...]) ---------
# petal/petal2 — двойной околоцветник (Co), tepal/tepal2 — простой (P),
# sepal/sepal2 — чашечка; filament/staminode/anther — андроцей; ovary/style/stigma —
# гинецей (у части пресетов = «центр»); axis/stem/stem2/leaf/leaf2 — ось и побег.
PINK = {"petal": "#e0619b", "petal2": "#c94f86", "tepal": "#e37aa8", "tepal2": "#cf6894"}
GREEN = {
    "sepal": "#5f9e4f", "sepal2": "#4c8340",
    "filament": "#e8d06a", "staminode": "#cfd8a0", "anther": "#f2b53c",
    "ovary": "#7cb342", "style": "#8bc34a", "stigma": "#d0e06a",
    "axis": "#55803a", "stem": "#5b8a3c", "stem2": "#497131",
    "leaf": "#4f8a3d", "leaf2": "#3c6e2f",
}

# --- базовая «форма»: поля, которые проставляются всем пресетам, если не заданы ---
BASE_SHAPE = {
    "petalLen": 1.0, "petalWidth": 0.40, "petalA": 1.1, "petalB": 1.7,
    "petalCurl": 0.05, "cup": 0.35, "ruffleAmp": 0.02, "ruffleFreq": 5,
    "twist": 0.0, "petalTilt": 56,
    "sepLen": 0.46, "sepTilt": 68, "tubeUF": 0.42, "fusedTilt": 64,
}

# =============================================================================
# СПЕЦИФИКАЦИЯ 40 ПРЕСЕТОВ: morph — морфотип, m — Θ-морфология, c — цвета.
# a/b профиля: a<b — ланцетная доля (максимум ширины у основания), a>b —
# обратнояйцевидная (максимум у верхушки), a≈b — округлая.
# =============================================================================
SPEC = {
    # 1. Fabaceae: папилионатный венчик (парус/вёсла/лодочка), пурпур
    "fabaceae": {
        "morph": "папилионатный (парус/вёсла/лодочка)",
        "m": {"corollaType": "papilionaceous", "petalLen": 0.95, "petalWidth": 0.45,
              "petalA": 1.2, "petalB": 1.8, "petalCurl": 0.15, "cup": 0.45,
              "ruffleAmp": 0.0, "ruffleFreq": 5, "twist": 0.10, "petalTilt": 58,
              "fusedTilt": 55, "tubeUF": 0.38, "sepLen": 0.50, "sepTilt": 70,
              "filLen": 0.85, "filTilt": 42, "filBend": 0.45, "stemLen": 0.30},
        "c": {"petal": "#9b4fd0", "petal2": "#7a3cae", "tepal": "#9b4fd0", "tepal2": "#7a3cae",
              "standard": "#b678ea", "keel": "#4b2080",
              "filament": "#e8e06a", "anther": "#f2c53c", "stigma": "#c8e06a"},
    },
    # 2. Lamiaceae: двугубый (2 верхние + 3 нижние), розово-пурпурный
    "lamiaceae": {
        "morph": "двугубый (2 верхние + 3 нижние доли)",
        "m": {"corollaType": "bilabiate", "petalLen": 0.85, "petalWidth": 0.42,
              "petalA": 1.3, "petalB": 1.6, "petalCurl": 0.08, "cup": 0.55, "twist": 0.05,
              "petalTilt": 62, "fusedTilt": 55, "tubeUF": 0.52, "sepLen": 0.40,
              "sepTilt": 72, "filLen": 0.70, "filTilt": 35},
        "c": {"petal": "#d85ab0", "petal2": "#b03c8c", "tepal": "#d85ab0", "tepal2": "#b03c8c",
              "filament": "#f2e8b0", "anther": "#e8b83c"},
    },
    # 3. Lamium: двугубый, длинная трубка, розово-пурпурный
    "lamium": {
        "morph": "двугубый, сросшаяся трубка (2/3)",
        "m": {"corollaType": "bilabiate", "petalLen": 0.80, "petalWidth": 0.40,
              "petalA": 1.3, "petalB": 1.5, "cup": 0.50, "twist": 0.0, "petalTilt": 60,
              "fusedTilt": 57, "tubeUF": 0.58, "sepLen": 0.38, "sepTilt": 70,
              "filLen": 0.65},
        "c": {"petal": "#c86ad8", "petal2": "#a04cb0", "tepal": "#c86ad8", "tepal2": "#a04cb0",
              "filament": "#eee0b0", "anther": "#e8c050"},
    },
    # 4. Brassicaceae: крестоцветный, 4 свободных белых лепестка
    "brassicaceae": {
        "morph": "крестоцветный (4 свободных лепестка)",
        "m": {"petalLen": 0.75, "petalWidth": 0.45, "petalA": 1.2, "petalB": 1.4,
              "petalCurl": 0.10, "cup": 0.25, "ruffleAmp": 0.0, "twist": 0.0,
              "petalTilt": 64, "sepLen": 0.35, "sepWidth": 0.12, "sepTilt": 75,
              "filLen": 0.55, "filTilt": 30, "antherLen": 0.09, "stemLen": 0.25},
        "c": {"petal": "#f4f2ea", "petal2": "#e2ded2", "tepal": "#f4f2ea", "tepal2": "#e2ded2",
              "filament": "#f0e8a0", "anther": "#e8c83c"},
    },
    # 5. Solanaceae: колесовидный, фиолетовый, тёмный зев
    "solanaceae": {
        "morph": "колесовидный, тёмный зев",
        "m": {"corollaType": "rotate", "petalLen": 0.85, "petalWidth": 0.42,
              "petalA": 1.2, "petalB": 1.5, "petalCurl": 0.06, "cup": 0.30, "twist": 0.0,
              "petalTilt": 80, "fusedTilt": 82, "tubeUF": 0.24, "tubeFlare": 0.05,
              "tubeR": 0.16, "sepLen": 0.42, "sepTilt": 75, "filLen": 0.60, "filTilt": 30},
        "c": {"petal": "#8a5ae0", "petal2": "#4a2f8c", "tepal": "#8a5ae0", "tepal2": "#4a2f8c",
              "filament": "#f0e0a0", "anther": "#f2c53c", "ovary": "#6aa53a"},
    },
    # 6. Asteraceae (диск): трубчатый, жёлтый
    "asteraceae_tubular": {
        "morph": "трубчатый (диск корзинки), сингинезийные тычинки",
        "m": {"corollaType": "tubular", "petalLen": 0.70, "petalWidth": 0.28,
              "petalA": 1.1, "petalB": 1.7, "petalCurl": 0.06, "cup": 0.40,
              "ruffleAmp": 0.0, "twist": 0.0, "petalTilt": 76, "fusedTilt": 72,
              "tubeUF": 0.68, "sepLen": 0.30, "sepTilt": 80, "filLen": 0.50,
              "filTilt": 25, "antherLen": 0.12, "antherR": 0.035, "ovR": 0.15, "ovH": 0.30},
        "c": {"petal": "#f2c93c", "petal2": "#d8a82a", "tepal": "#f2c93c", "tepal2": "#d8a82a",
              "filament": "#e8d060", "anther": "#e8a820", "style": "#c8d060", "stigma": "#e0e080"},
    },
    # 7. Asteraceae (край): язычковый, синий
    "asteraceae_ligulate": {
        "morph": "язычковый (лента долей в одну сторону)",
        "m": {"corollaType": "ligulate", "petalLen": 1.00, "petalWidth": 0.22,
              "petalA": 1.0, "petalB": 2.0, "petalCurl": 0.10, "cup": 0.35,
              "ruffleAmp": 0.03, "ruffleFreq": 7, "twist": 0.0, "petalTilt": 72,
              "fusedTilt": 76, "tubeUF": 0.22, "sepLen": 0.25, "sepTilt": 82,
              "filLen": 0.45, "filTilt": 20},
        "c": {"petal": "#5b7be0", "petal2": "#3f5fc4", "tepal": "#5b7be0", "tepal2": "#3f5fc4",
              "filament": "#e8e0a0", "anther": "#e8c83c", "style": "#c8d8f0", "stigma": "#e8e8f0"},
    },
    # 8. Poaceae: лодикулы, зеленовато-соломенный
    "poaceae": {
        "morph": "лодикулы (плёнчатый околоцветник), ветроопыление",
        "m": {"petalLen": 0.32, "petalWidth": 0.10, "petalA": 1.0, "petalB": 1.4,
              "petalCurl": 0.30, "cup": 0.20, "petalTilt": 40, "sepLen": 0.30,
              "sepWidth": 0.08, "sepTilt": 55, "filLen": 0.60, "filTilt": 30,
              "antherLen": 0.16, "antherR": 0.02, "ovR": 0.12, "ovH": 0.28,
              "styleLen": 0.35, "stemLen": 0.55, "stemR": 0.03},
        "c": {"tepal": "#c8c07a", "tepal2": "#a89e5e", "petal": "#c8c07a", "petal2": "#a89e5e",
              "sepal": "#b8b06a", "sepal2": "#98904e", "filament": "#d8d090",
              "anther": "#e8c060", "ovary": "#8aa850", "stem": "#6a8a3c"},
    },
    # 9. Liliaceae: оранжево-лилейный, ланцетные доли 3+3
    "liliaceae": {
        "morph": "простой 3+3, ланцетные доли",
        "m": {"petalLen": 1.00, "petalWidth": 0.50, "petalA": 1.0, "petalB": 2.3,
              "petalCurl": 0.22, "cup": 0.35, "ruffleAmp": 0.0, "twist": 0.05,
              "petalTilt": 52, "filLen": 0.85, "filTilt": 45, "filBend": 0.35,
              "antherLen": 0.13, "antherR": 0.035, "stemLen": 0.45},
        "c": {"tepal": "#f29a3c", "tepal2": "#d87f2a", "petal": "#f29a3c", "petal2": "#d87f2a",
              "filament": "#e8d890", "anther": "#b05a2a", "stigma": "#c8a05a",
              "ovary": "#7aa042", "style": "#9ab04a"},
    },
    # 10. Rosaceae (шиповник): розовый, округлые лепестки, апокарпия
    "rosaceae_apocarpous": {
        "morph": "округлые лепестки, спиральный апокарпный гинецей",
        "m": {"petalLen": 0.85, "petalWidth": 0.55, "petalA": 1.2, "petalB": 1.3,
              "petalCurl": 0.15, "cup": 0.35, "ruffleAmp": 0.03, "ruffleFreq": 6,
              "twist": 0.0, "petalTilt": 58, "sepLen": 0.50, "sepWidth": 0.14,
              "sepTilt": 72, "filLen": 0.50, "filTilt": 28, "filBend": 0.20,
              "antherLen": 0.09},
        "c": {"petal": "#f08ab0", "petal2": "#d8709a", "tepal": "#f08ab0", "tepal2": "#d8709a",
              "filament": "#e8e0a0", "anther": "#f2c53c"},
    },
    # 11. Rosaceae (яблоня): бело-розовый, эпигинный
    "rosaceae_maloideae": {
        "morph": "эпигинный (нижняя завязь 5¯), округлые лепестки",
        "m": {"petalLen": 0.80, "petalWidth": 0.50, "petalA": 1.2, "petalB": 1.3,
              "petalCurl": 0.12, "cup": 0.32, "petalTilt": 60, "sepLen": 0.45,
              "sepTilt": 70, "filLen": 0.55, "filTilt": 30, "recR": 0.26, "recH": 0.18,
              "ovR": 0.18, "ovH": 0.35},
        "c": {"petal": "#f6e8ec", "petal2": "#e8c8d4", "tepal": "#f6e8ec", "tepal2": "#e8c8d4",
              "anther": "#f2c53c", "ovary": "#7cb342"},
    },
    # 12. Ranunculaceae: жёлтый глянцевый, округлые
    "ranunculaceae": {
        "morph": "округлые глянцевые доли, спиральный гинецей",
        "m": {"petalLen": 0.65, "petalWidth": 0.50, "petalA": 1.2, "petalB": 1.3,
              "petalCurl": 0.08, "cup": 0.45, "ruffleAmp": 0.0, "twist": 0.0,
              "petalTilt": 62, "sepLen": 0.40, "sepWidth": 0.18, "sepTilt": 70,
              "filLen": 0.40, "filTilt": 25, "filBend": 0.10, "antherLen": 0.07,
              "ovR": 0.14},
        "c": {"petal": "#f2d43c", "petal2": "#d8b02a", "tepal": "#f2d43c", "tepal2": "#d8b02a",
              "filament": "#f0e8a0", "anther": "#e8b83c"},
    },
    # 13. Apiaceae: мелкие белые, эпигинный
    "apiaceae": {
        "morph": "мелкие белые, эпигинный (нижняя завязь 2¯)",
        "m": {"petalLen": 0.45, "petalWidth": 0.30, "petalA": 1.2, "petalB": 1.4,
              "petalCurl": 0.15, "cup": 0.30, "petalTilt": 70, "sepLen": 0.20,
              "sepTilt": 82, "filLen": 0.40, "filTilt": 30, "ovR": 0.12, "ovH": 0.25,
              "stemLen": 0.35, "recR": 0.14, "recH": 0.10},
        "c": {"petal": "#f2f0e8", "petal2": "#dcd8cc", "tepal": "#f2f0e8", "tepal2": "#dcd8cc",
              "anther": "#e8e0d0", "ovary": "#8aa850", "style": "#a8c060"},
    },
    # 14. Malvaceae: пурпур с тёмным центром, колонка тычинок
    "malvaceae": {
        "morph": "пурпур с тёмным центром, колонка сросшихся нитей",
        "m": {"petalLen": 0.95, "petalWidth": 0.60, "petalA": 1.2, "petalB": 1.4,
              "petalCurl": 0.18, "cup": 0.40, "ruffleAmp": 0.02, "ruffleFreq": 5,
              "twist": 0.05, "petalTilt": 62, "sepLen": 0.45, "sepWidth": 0.15,
              "sepTilt": 74, "filLen": 0.75, "filTilt": 45, "filBend": 0.50,
              "antherLen": 0.10, "antherR": 0.04, "recR": 0.26, "recH": 0.16},
        "c": {"petal": "#a05ec8", "petal2": "#7c46a0", "tepal": "#a05ec8", "tepal2": "#7c46a0",
              "filament": "#6b3a8f", "anther": "#f2c53c", "ovary": "#5a2f7a",
              "style": "#b07ad0", "stigma": "#d8b0e8", "axis": "#4a2a60"},
    },
    # 15. Boraginaceae: колесовидный синий
    "boraginaceae": {
        "morph": "колесовидный, синий зев (завиток)",
        "m": {"corollaType": "rotate", "petalLen": 0.70, "petalWidth": 0.40,
              "petalA": 1.3, "petalB": 1.5, "petalCurl": 0.05, "cup": 0.25, "twist": 0.0,
              "petalTilt": 78, "fusedTilt": 80, "tubeUF": 0.30, "sepLen": 0.40,
              "sepTilt": 72, "filLen": 0.45},
        "c": {"petal": "#5b8ce0", "petal2": "#3f68c0", "tepal": "#5b8ce0", "tepal2": "#3f68c0",
              "filament": "#e8e0a0", "anther": "#e8c83c", "style": "#c8d8f0"},
    },
    # 16. Campanulaceae: колокольчатый сине-фиолетовый
    "campanulaceae": {
        "morph": "колокольчатый, нижняя завязь 3¯",
        "m": {"corollaType": "campanulate", "petalLen": 0.90, "petalWidth": 0.40,
              "petalA": 1.3, "petalB": 1.5, "petalCurl": 0.06, "cup": 0.50, "twist": 0.05,
              "petalTilt": 60, "fusedTilt": 60, "tubeUF": 0.55, "tubeFlare": 0.06,
              "sepLen": 0.40, "sepTilt": 74, "filLen": 0.65, "filTilt": 30},
        "c": {"petal": "#7a6ae0", "petal2": "#5a4ac0", "tepal": "#7a6ae0", "tepal2": "#5a4ac0",
              "filament": "#e8e0a8", "anther": "#e8c83c", "style": "#c8b8f0"},
    },
    # 17. Orchidaceae: орхидный — зигоморфия, губа (labellum), эпигиния
    "orchidaceae": {
        "morph": "орхидный: зигоморфия, губа, эпигиния 3¯",
        "m": {"corollaType": "orchid", "petalLen": 0.80, "petalWidth": 0.50,
              "petalA": 1.1, "petalB": 1.6, "petalCurl": 0.12, "cup": 0.50,
              "ruffleAmp": 0.02, "ruffleFreq": 6, "twist": 0.05, "petalTilt": 58,
              "fusedTilt": 62, "tubeUF": 0.35, "filLen": 0.45, "filTilt": 20,
              "filBend": 0.20, "antherLen": 0.08, "ovR": 0.16, "ovH": 0.40,
              "styleLen": 0.50, "stemLen": 0.40},
        "c": {"tepal": "#b05ac8", "tepal2": "#d88ae0", "petal": "#f6eaf4", "petal2": "#e8c8e8",
              "labellum": "#cf3fae", "pollinium": "#f2d43c",
              "filament": "#f2e8c8", "anther": "#e8c83c", "ovary": "#7aa050",
              "style": "#f0e0f0", "stigma": "#f8f0f8"},
    },
    # 18. Papaveraceae: алый, 4 широких гофрированных, опадающая чашечка
    "papaveraceae": {
        "morph": "4 широких гофрированных лепестка, опадающая чашечка",
        "m": {"petalLen": 1.00, "petalWidth": 0.80, "petalA": 1.15, "petalB": 1.15,
              "petalCurl": 0.30, "cup": 0.45, "ruffleAmp": 0.05, "ruffleFreq": 6,
              "twist": 0.08, "petalTilt": 66, "sepLen": 0.35, "sepWidth": 0.20,
              "sepTilt": 78, "filLen": 0.45, "filTilt": 30, "filBend": 0.30,
              "antherLen": 0.07, "antherR": 0.025, "ovR": 0.12, "ovH": 0.35,
              "styleLen": 0.15},
        "c": {"petal": "#e83a2a", "petal2": "#c22a1e", "tepal": "#e83a2a", "tepal2": "#c22a1e",
              "filament": "#5a4a3a", "anther": "#e8c83c", "ovary": "#6a8a4a", "stigma": "#c8a05a"},
    },
    # 19. Caryophyllaceae: розовые бахромчатые (оборка края)
    "caryophyllaceae": {
        "morph": "бахромчатые лепестки (оборка края), 5+5 тычинок",
        "m": {"petalLen": 0.80, "petalWidth": 0.50, "petalA": 1.2, "petalB": 1.5,
              "petalCurl": 0.20, "cup": 0.35, "ruffleAmp": 0.09, "ruffleFreq": 9,
              "twist": 0.05, "petalTilt": 68, "sepLen": 0.50, "sepWidth": 0.12,
              "sepTilt": 74, "filLen": 0.60, "filTilt": 32},
        "c": {"petal": "#ef8fb0", "petal2": "#d8709a", "tepal": "#ef8fb0", "tepal2": "#d8709a",
              "anther": "#e8d8e0", "filament": "#f0e8c0"},
    },
    # 20. Scrophulariaceae: двугубый жёлтый
    "scrophulariaceae": {
        "morph": "двугубый, жёлтый зев, 4 тычинки",
        "m": {"corollaType": "bilabiate", "petalLen": 0.80, "petalWidth": 0.38,
              "petalA": 1.3, "petalB": 1.6, "petalCurl": 0.06, "cup": 0.55, "twist": 0.0,
              "petalTilt": 62, "fusedTilt": 56, "tubeUF": 0.50, "sepLen": 0.38,
              "sepTilt": 72, "filLen": 0.60},
        "c": {"petal": "#e8c83c", "petal2": "#c8a02a", "tepal": "#e8c83c", "tepal2": "#c8a02a",
              "filament": "#d8c880", "anther": "#b89a3a"},
    },
    # 21. Convolvulaceae: воронковидный синий
    "convolvulaceae": {
        "morph": "воронковидный сростнолепестный",
        "m": {"corollaType": "funnelform", "petalLen": 0.95, "petalWidth": 0.45,
              "petalA": 1.3, "petalB": 1.5, "petalCurl": 0.05, "cup": 0.35, "twist": 0.0,
              "petalTilt": 54, "fusedTilt": 52, "tubeUF": 0.60, "tubeFlare": 0.10,
              "sepLen": 0.40, "sepTilt": 70, "filLen": 0.70},
        "c": {"petal": "#6a8ae8", "petal2": "#4a68c8", "tepal": "#6a8ae8", "tepal2": "#4a68c8",
              "filament": "#f0e8a8", "anther": "#e8c83c", "style": "#d0d8f0"},
    },
    # 22. Iridaceae: сине-фиолетовый, наружные доли отогнуты
    "iridaceae": {
        "morph": "простой 3+3, отгиб наружных долей, сине-фиолетовый",
        "m": {"petalLen": 0.95, "petalWidth": 0.50, "petalA": 1.2, "petalB": 1.6,
              "petalCurl": 0.35, "cup": 0.40, "ruffleAmp": 0.03, "ruffleFreq": 7,
              "twist": 0.25, "petalTilt": 74, "stemLen": 0.45, "filLen": 0.40,
              "antherLen": 0.12},
        "c": {"tepal": "#7a5ec8", "tepal2": "#5a3fa8", "petal": "#7a5ec8", "petal2": "#5a3fa8",
              "filament": "#c8b0e8", "anther": "#e8d890", "stigma": "#e8e0f0"},
    },
    # 23. Amaryllidaceae: белый + жёлтая коронка, эпигинный
    "amaryllidaceae": {
        "morph": "простой 3+3, эпигинный, жёлтая коронка",
        "m": {"petalLen": 0.80, "petalWidth": 0.45, "petalA": 1.15, "petalB": 1.5,
              "petalCurl": 0.12, "cup": 0.30, "petalTilt": 55, "tubeUF": 0.30,
              "tubeFlare": 0.04, "filLen": 0.35, "antherLen": 0.10, "ovR": 0.16,
              "ovH": 0.30, "stemLen": 0.50},
        "c": {"tepal": "#f6f2e8", "tepal2": "#e8e2d0", "petal": "#f6f2e8", "petal2": "#e8e2d0",
              "filament": "#f0e0a0", "anther": "#e8b83c", "ovary": "#7aa050", "style": "#b8d070"},
    },
    # 24. Primulaceae: жёлтый колесовидный
    "primulaceae": {
        "morph": "колесовидный жёлтый (5-членный)",
        "m": {"corollaType": "rotate", "petalLen": 0.60, "petalWidth": 0.42,
              "petalA": 1.2, "petalB": 1.4, "petalCurl": 0.06, "cup": 0.30, "twist": 0.0,
              "petalTilt": 80, "fusedTilt": 82, "tubeUF": 0.30, "sepLen": 0.35,
              "sepTilt": 76, "filLen": 0.35, "antherLen": 0.07},
        "c": {"petal": "#f2d43c", "petal2": "#d8ac2a", "tepal": "#f2d43c", "tepal2": "#d8ac2a",
              "anther": "#e8b83c", "stigma": "#e8e080"},
    },
    # 25. Geraniaceae: 5 свободных розово-пурпурных
    "geraniaceae": {
        "morph": "5 свободных округлых лепестков, клювовидный столбик",
        "m": {"petalLen": 0.60, "petalWidth": 0.42, "petalA": 1.25, "petalB": 1.4,
              "petalCurl": 0.10, "cup": 0.30, "ruffleAmp": 0.02, "ruffleFreq": 6,
              "petalTilt": 66, "sepLen": 0.35, "sepTilt": 74, "filLen": 0.40,
              "filTilt": 28, "filBend": 0.15},
        "c": {"petal": "#d86a9a", "petal2": "#b85080", "tepal": "#d86a9a", "tepal2": "#b85080",
              "filament": "#e8d8c0", "anther": "#c88a3c"},
    },
    # 26. Violaceae: фиолетовый, обратнояйцевидные доли, шпорец
    "violaceae": {
        "morph": "5 свободных обратнояйцевидных, нижняя доля-шпорец, зигоморфия",
        "m": {"petalLen": 0.80, "petalWidth": 0.50, "petalA": 1.6, "petalB": 1.1,
              "petalCurl": 0.12, "cup": 0.40, "ruffleAmp": 0.0, "twist": 0.05,
              "petalTilt": 64, "sepLen": 0.42, "sepTilt": 72, "filLen": 0.40,
              "filTilt": 25, "ovR": 0.15, "styleLen": 0.35, "stemLen": 0.30},
        "c": {"petal": "#7a4fd0", "petal2": "#5a35a8", "tepal": "#7a4fd0", "tepal2": "#5a35a8",
              "filament": "#e8d8a0", "anther": "#e8c83c", "stigma": "#d8c0f0"},
    },
    # 27. Crassulaceae: жёлтый звёздчатый, апокарпия
    "crassulaceae": {
        "morph": "звёздчатый плоский, апокарпный G5",
        "m": {"petalLen": 0.55, "petalWidth": 0.40, "petalA": 1.25, "petalB": 1.5,
              "petalCurl": 0.05, "cup": 0.20, "twist": 0.0, "petalTilt": 40,
              "sepLen": 0.30, "sepTilt": 78, "filLen": 0.40, "filTilt": 20,
              "antherLen": 0.06},
        "c": {"petal": "#f2c83c", "petal2": "#d8a82a", "tepal": "#f2c83c", "tepal2": "#d8a82a",
              "filament": "#f0e0a0", "anther": "#e8b83c"},
    },
    # 28. Ericaceae: бело-розовый кувшинчатый, эпигинный
    "ericaceae": {
        "morph": "кувшинчатый/колокольчатый, эпигинный 5¯",
        "m": {"corollaType": "campanulate", "petalLen": 0.75, "petalWidth": 0.38,
              "petalA": 1.3, "petalB": 1.5, "petalCurl": 0.05, "cup": 0.60, "twist": 0.05,
              "petalTilt": 55, "fusedTilt": 58, "tubeUF": 0.62, "tubeFlare": 0.03,
              "sepLen": 0.30, "sepTilt": 78, "filLen": 0.50, "filTilt": 30},
        "c": {"petal": "#f6ecf0", "petal2": "#e0c0d0", "tepal": "#f6ecf0", "tepal2": "#e0c0d0",
              "filament": "#e8d8c0", "anther": "#b8683c"},
    },
    # 29. Gentianaceae: глубокий синий колокольчик со скруткой долей
    "gentianaceae": {
        "morph": "колокольчатый, скрутка долей в бутоне",
        "m": {"corollaType": "campanulate", "petalLen": 0.85, "petalWidth": 0.40,
              "petalA": 1.3, "petalB": 1.5, "petalCurl": 0.08, "cup": 0.45, "twist": 0.35,
              "petalTilt": 62, "fusedTilt": 58, "tubeUF": 0.50, "sepLen": 0.40,
              "sepTilt": 74, "filLen": 0.60},
        "c": {"petal": "#3a5ad8", "petal2": "#2a3fa8", "tepal": "#3a5ad8", "tepal2": "#2a3fa8",
              "filament": "#b0c0e8", "anther": "#e8e0a0"},
    },
    # 30. Onagraceae: розово-белый 4-членный, эпигинный
    "onagraceae": {
        "morph": "4-членный, эпигинный 4¯, длинная трубка",
        "m": {"petalLen": 0.55, "petalWidth": 0.45, "petalA": 1.2, "petalB": 1.35,
              "petalCurl": 0.15, "cup": 0.30, "ruffleAmp": 0.02, "ruffleFreq": 5,
              "petalTilt": 72, "sepLen": 0.35, "sepWidth": 0.10, "sepTilt": 76,
              "filLen": 0.50, "filTilt": 40, "filBend": 0.30, "antherLen": 0.08,
              "ovR": 0.14, "ovH": 0.30, "styleLen": 0.60, "stigmaR": 0.07},
        "c": {"petal": "#f2a0b8", "petal2": "#e08098", "tepal": "#f2a0b8", "tepal2": "#e08098",
              "filament": "#f0e0d0", "anther": "#d8b060", "stigma": "#e8e0a0"},
    },
    # 31. Plantaginaceae: мелкий зеленоватый колесовидный (ветроопыление)
    "plantaginaceae": {
        "morph": "мелкий колесовидный, редукция чашечки (ветроопыление)",
        "m": {"corollaType": "rotate", "petalLen": 0.40, "petalWidth": 0.30,
              "petalA": 1.2, "petalB": 1.4, "petalCurl": 0.10, "cup": 0.30,
              "petalTilt": 76, "fusedTilt": 78, "tubeUF": 0.40, "sepLen": 0.25,
              "sepTilt": 80, "filLen": 0.50, "filTilt": 25, "antherLen": 0.07},
        "c": {"petal": "#c8d0a8", "petal2": "#a8b888", "tepal": "#c8d0a8", "tepal2": "#a8b888",
              "filament": "#d8d8b0", "anther": "#c8b070"},
    },
    # 32. Rubiaceae: белый 4-членный, эпигинный
    "rubiaceae": {
        "morph": "4-членный колесовидный, эпигинный 2¯",
        "m": {"corollaType": "rotate", "petalLen": 0.50, "petalWidth": 0.35,
              "petalA": 1.2, "petalB": 1.4, "petalCurl": 0.10, "cup": 0.30,
              "petalTilt": 78, "fusedTilt": 80, "tubeUF": 0.35, "sepLen": 0.20,
              "sepTilt": 82, "filLen": 0.35, "antherLen": 0.05},
        "c": {"petal": "#f4f0e8", "petal2": "#dcd4c8", "tepal": "#f4f0e8", "tepal2": "#dcd4c8",
              "filament": "#e8e0d0", "anther": "#d8c8a0"},
    },
    # 33. Saxifragaceae: бело-кремовый звёздчатый, 5+5 тычинок
    "saxifragaceae": {
        "morph": "звёздчатый, 5+5 тычинок",
        "m": {"petalLen": 0.55, "petalWidth": 0.42, "petalA": 1.25, "petalB": 1.5,
              "petalCurl": 0.08, "cup": 0.25, "petalTilt": 46, "sepLen": 0.30,
              "sepTilt": 78, "filLen": 0.40, "filTilt": 25, "antherLen": 0.06},
        "c": {"petal": "#f6f0e0", "petal2": "#e0d8c0", "tepal": "#f6f0e0", "tepal2": "#e0d8c0",
              "filament": "#f0e8d0", "anther": "#e8c83c"},
    },
    # 34. Magnoliaceae: спиральный, широкие кремовые листочки
    "magnoliaceae": {
        "morph": "спиральный (ациклический), широкие листочки",
        "m": {"petalLen": 1.05, "petalWidth": 0.62, "petalA": 1.15, "petalB": 1.4,
              "petalCurl": 0.10, "cup": 0.40, "ruffleAmp": 0.03, "ruffleFreq": 5,
              "twist": 0.10, "petalTilt": 68, "filLen": 0.50, "filTilt": 35,
              "antherLen": 0.09, "stemLen": 0.35, "recR": 0.30, "recH": 0.20},
        "c": {"tepal": "#f6efe0", "tepal2": "#e6d8c0", "petal": "#f6efe0", "petal2": "#e6d8c0",
              "filament": "#e8d8b0", "anther": "#d8b060", "stigma": "#c8a8a0"},
    },
    # 35. Nymphaeaceae: белый + жёлтый центр, плоские широкие
    "nymphaeaceae": {
        "morph": "спиральный, широкие плоские, жёлтый центр",
        "m": {"petalLen": 1.00, "petalWidth": 0.60, "petalA": 1.2, "petalB": 1.35,
              "petalCurl": 0.12, "cup": 0.28, "ruffleAmp": 0.02, "ruffleFreq": 4,
              "twist": 0.05, "petalTilt": 78, "filLen": 0.45, "filTilt": 55,
              "filBend": 0.25, "antherLen": 0.10, "ovR": 0.20, "ovH": 0.35},
        "c": {"tepal": "#f8f4ee", "tepal2": "#eee6da", "petal": "#f8f4ee", "petal2": "#eee6da",
              "filament": "#e8d060", "anther": "#f2d43c", "ovary": "#f2d43c",
              "style": "#e8c22a", "stigma": "#f2d43c"},
    },
    # 36. Juncaceae: плёнчатый 3+3, соломенный
    "juncaceae": {
        "morph": "плёнчатый 3+3, ветроопыление",
        "m": {"petalLen": 0.50, "petalWidth": 0.15, "petalA": 1.1, "petalB": 1.7,
              "petalCurl": 0.20, "cup": 0.25, "petalTilt": 60, "filLen": 0.50,
              "filTilt": 30, "antherLen": 0.12, "antherR": 0.02, "ovR": 0.12,
              "ovH": 0.28, "stemLen": 0.50},
        "c": {"tepal": "#b8a878", "tepal2": "#a09060", "petal": "#b8a878", "petal2": "#a09060",
              "filament": "#d0c8a0", "anther": "#c8a860", "ovary": "#8aa050"},
    },
    # 37. Linaceae: синий лён, 5 свободных плоских + стаминодии
    "linaceae": {
        "morph": "5 свободных плоских лепестков + 5 стаминодиев",
        "m": {"petalLen": 0.60, "petalWidth": 0.40, "petalA": 1.25, "petalB": 1.4,
              "petalCurl": 0.10, "cup": 0.25, "ruffleAmp": 0.02, "ruffleFreq": 6,
              "petalTilt": 70, "sepLen": 0.30, "sepTilt": 78, "filLen": 0.45,
              "filTilt": 35, "filBend": 0.20, "antherLen": 0.06, "styleLen": 0.50},
        "c": {"petal": "#7a9ae8", "petal2": "#5a7ad0", "tepal": "#7a9ae8", "tepal2": "#5a7ad0",
              "filament": "#c8d8f0", "staminode": "#e8e8f0", "anther": "#e8d870"},
    },
    # 38. Cucurbitaceae (мужской): жёлтый колокольчатый, крупные пыльники
    "cucurbitaceae_male": {
        "morph": "колокольчатый, мужской цветок (A(2)+(2)+1)",
        "m": {"corollaType": "campanulate", "petalLen": 0.90, "petalWidth": 0.55,
              "petalA": 1.2, "petalB": 1.4, "petalCurl": 0.08, "cup": 0.45, "twist": 0.05,
              "petalTilt": 58, "fusedTilt": 58, "tubeUF": 0.50, "tubeFlare": 0.08,
              "sepLen": 0.35, "sepTilt": 76, "filLen": 0.70, "filTilt": 40,
              "filBend": 0.45, "antherLen": 0.16, "antherR": 0.05},
        "c": {"petal": "#f2c83c", "petal2": "#d8a82a", "tepal": "#f2c83c", "tepal2": "#d8a82a",
              "filament": "#e8d060", "anther": "#e8b820"},
    },
    # 39. Cucurbitaceae (женский): жёлтый, крупная нижняя завязь
    "cucurbitaceae_female": {
        "morph": "колокольчатый, женский: эпигинная завязь 3¯",
        "m": {"corollaType": "campanulate", "petalLen": 0.90, "petalWidth": 0.55,
              "petalA": 1.2, "petalB": 1.4, "petalCurl": 0.08, "cup": 0.45, "twist": 0.05,
              "petalTilt": 58, "fusedTilt": 58, "tubeUF": 0.50, "tubeFlare": 0.08,
              "sepLen": 0.35, "sepTilt": 76, "filLen": 0.30, "antherLen": 0.04,
              "ovR": 0.26, "ovH": 0.50, "styleLen": 0.30, "stigmaR": 0.10,
              "recR": 0.28, "recH": 0.20},
        "c": {"petal": "#f2c83c", "petal2": "#d8a82a", "tepal": "#f2c83c", "tepal2": "#d8a82a",
              "ovary": "#7ab84a", "stigma": "#e8d870"},
    },
    # 40. Medicago: папилионатный со спиральной скруткой
    "medicago": {
        "morph": "папилионатный, спиральная скрутка (люцерна)",
        "m": {"corollaType": "papilionaceous", "petalLen": 0.75, "petalWidth": 0.35,
              "petalA": 1.2, "petalB": 1.7, "petalCurl": 0.20, "cup": 0.50, "twist": 0.45,
              "petalTilt": 60, "fusedTilt": 54, "tubeUF": 0.40, "sepLen": 0.35,
              "sepTilt": 72, "filLen": 0.50, "filTilt": 35, "filBend": 0.50},
        "c": {"petal": "#6a5ad8", "petal2": "#4a3cb0", "tepal": "#6a5ad8", "tepal2": "#4a3cb0",
              "standard": "#8f80ee", "keel": "#3f2f9f",
              "filament": "#e8e0a0", "anther": "#e8c83c"},
    },
}

MARK_BEGIN = "    // >>> F3D-MORPH presetParams3d (generated: ath/research/f3d_morph_build.py) >>>"
MARK_END = "    // <<< F3D-MORPH presetParams3d <<<"


def build_params3d(spec: dict) -> dict:
    """Собирает params3d = морфология (BASE_SHAPE ∪ m) + полная палитра colors."""
    morph = dict(BASE_SHAPE)
    for k, v in spec["m"].items():
        if v is None:
            continue
        morph[k] = v
    colors = dict(PINK)
    colors.update(GREEN)
    for k, v in spec["c"].items():
        if v is None:
            continue
        colors[k] = v
    out = {}
    for k in sorted(morph):
        out[k] = morph[k]
    out["colors"] = {k: colors[k] for k in sorted(colors)}
    return out


def page_block(presets_params: dict) -> str:
    lines = [MARK_BEGIN, "    property var presetParams3d: {"]
    ids = list(presets_params.keys())
    for i, pid in enumerate(ids):
        val = json.dumps(presets_params[pid], ensure_ascii=False, separators=(", ", ": "))
        comma = "," if i < len(ids) - 1 else ""
        lines.append('        "%s": %s%s' % (pid, val, comma))
    lines.append("    }")
    lines.append(MARK_END)
    return "\n".join(lines)


def patch_page(block: str) -> str:
    txt = PAGE_QML.read_text(encoding="utf-8")
    if MARK_BEGIN in txt:
        i = txt.index(MARK_BEGIN)
        j = txt.index(MARK_END, i) + len(MARK_END)
        txt2 = txt[:i] + block + txt[j:]
        what = "обновлён"
    else:
        # после массива presets: ищем строку 'property var presets: [' и закрывающую '    ]'
        anchor = "property var presets: ["
        i = txt.index(anchor)
        k = txt.index("\n    ]", i) + len("\n    ]")
        txt2 = txt[:k] + "\n\n" + block + txt[k:]
        what = "вставлен"
    if txt2 != txt:
        PAGE_QML.write_text(txt2, encoding="utf-8")
    return what


def main(argv=None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    check = "--check" in args

    presets = json.loads(PRESETS_JSON.read_text(encoding="utf-8"))
    ids = [p["id"] for p in presets]
    missing = [i for i in ids if i not in SPEC]
    extra = [i for i in SPEC if i not in ids]
    if missing or extra:
        print("⚠ несогласованные id: missing =", missing, "| extra =", extra)
        return 2

    presets_params = {}
    for p in presets:
        spec = SPEC[p["id"]]
        p["morph"] = spec["morph"]
        p["params3d"] = build_params3d(spec)
        presets_params[p["id"]] = p["params3d"]

    n_params = sum(1 for p in presets if p.get("params3d"))
    n_colors = sum(1 for p in presets if p["params3d"].get("colors"))
    print(f"спецификаций: {len(SPEC)} · пресетов: {len(presets)} · params3d: {n_params} · с colors: {n_colors}")

    if check:
        print("--check: файлы не изменялись")
        return 0

    PRESETS_JSON.write_text(json.dumps(presets, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"✓ записан {PRESETS_JSON.relative_to(ROOT)}")
    what = patch_page(page_block(presets_params))
    print(f"✓ page3DFlowers.qml: блок presetParams3d {what}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
