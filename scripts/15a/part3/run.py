#!/usr/bin/env python3
"""Часть 3, этап 1: перебор CFL (3.1 + 3.3). Пишет metrics.csv + exact.csv на тест."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import subprocess
from common import EXE_TASK, task_cfg, ROOT


def main():
    cfg = task_cfg("part3.json")
    if not cfg.exists():
        print(f"[ошибка] нет task-конфига: {cfg}")
        return 1
    if not EXE_TASK.exists():
        print(f"[ошибка] нет {EXE_TASK} — соберите проект")
        return 1

    print("=" * 70)
    print("Часть 3, этап 1: перебор CFL (5×3×3×12 = 540 прогонов)")
    print("=" * 70)
    print()
    r = subprocess.run([str(EXE_TASK), str(cfg)], cwd=str(ROOT))
    return r.returncode


if __name__ == "__main__":
    sys.exit(main())