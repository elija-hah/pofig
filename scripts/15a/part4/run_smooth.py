#!/usr/bin/env python3
"""Часть 4.2: запуск расчётов на гладком тесте."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import subprocess
from common import EXE_TASK, task_cfg, ROOT


def main():
    cfg = task_cfg("part4_smooth.json")
    if not cfg.exists():
        print(f"[ошибка] нет task-конфига: {cfg}")
        return 1
    if not EXE_TASK.exists():
        print(f"[ошибка] нет {EXE_TASK} — соберите проект")
        return 1

    print("=" * 70)
    print("Часть 4.2: порядок точности на гладком тесте (63 прогона)")
    print("=" * 70)
    print()
    r = subprocess.run([str(EXE_TASK), str(cfg)], cwd=str(ROOT))
    return r.returncode


if __name__ == "__main__":
    sys.exit(main())