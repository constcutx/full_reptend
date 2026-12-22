#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Обёртка запуска ПОЛНОГО H-LC прогона (G5, base 2): все full-reptend
простые p < 10^6 — 29341 FR, БЕЗ выборки (детерминированная выборка 1/10,
как в hlc_check_1e6.py по умолчанию, не используется).

Запуск:  python3 ath/research/hlc_full_run.py
Ребёнок: hlc_check_1e6.py --full  (stdout+stderr -> hlc_full_progress.log,
         построчный flush: прогресс-строки скрипта «...p=... rate=... ETA=...»
         появляются в логе сразу; итоговый отчёт — в конце того же файла).

Поведение обёртки: НЕ завершается сразу — живёт, пока жив ребёнок, и держит
его PID (статус прогона виден через инфраструктуру фоновых процессов:
running/done + хвост stdout). PID ребёнка печатается в stdout обёртки в
первую секунду и дублируется в лог. При завершении ребёнка его rc пишется
в лог и в stdout.

Полный прогон ~29341 FR (ΣT ≈ 1.4·10^10 бит длинного деления при скорости
~0.5 Mbit/s ≈ 7-11 часов) — НЕ ждать в этой сессии; результат родитель
забирает из hlc_full_progress.log / proc_status по завершении.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)          # каталог, содержащий ath/
LOG_PATH = os.path.join(HERE, "hlc_full_progress.log")
CMD = [sys.executable, os.path.join(HERE, "hlc_check_1e6.py"), "--full"]


def main():
    with open(LOG_PATH, "a", buffering=1) as logf:
        stamp = time.strftime("%Y-%m-%d %H:%M:%S")
        print(f"# hlc_full_run {stamp}: старт полного прогона "
              f"(все FR p < 10^6): {' '.join(CMD)}", file=logf, flush=True)
        proc = subprocess.Popen(CMD, stdout=logf, stderr=subprocess.STDOUT,
                                cwd=ROOT)
        pid = proc.pid
        print(f"# hlc_full_run: ПОЛНЫЙ прогон запущен: PID={pid}, "
              f"лог={LOG_PATH}", flush=True)
        try:
            rc = proc.wait()
        except KeyboardInterrupt:
            print(f"# hlc_full_run {time.strftime('%Y-%m-%d %H:%M:%S')}: "
                  f"прерван (Ctrl-C); ребёнок продолжает работать, "
                  f"PID={pid}", file=logf, flush=True)
            raise
        stamp = time.strftime("%Y-%m-%d %H:%M:%S")
        print(f"# hlc_full_run {stamp}: ребёнок завершился rc={rc}",
              file=logf, flush=True)
        print(f"# hlc_full_run: ребёнок завершился rc={rc} "
              f"(полный отчёт: {LOG_PATH})", flush=True)
        return rc


if __name__ == "__main__":
    sys.exit(main())
