#!/usr/bin/env python3
"""Часть 2: запуск всех расчётов одной командой (run_task + task-конфиг)."""

import subprocess
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

from common import EXE_TASK, task_cfg, ROOT


def main():
    cfg = task_cfg("part2.json")
    if not cfg.exists():
        print(f"[ошибка] нет task-конфига: {cfg}")
        return 1
    if not EXE_TASK.exists():
        print(f"[ошибка] нет исполняемого файла {EXE_TASK} — соберите проект")
        return 1

    print("=" * 70)
    print("Часть 2: расчёты (N=200, CFL=0.45, 5 тестов × 3 схемы + точное)")
    print("=" * 70)
    print()

    # cwd=ROOT, чтобы относительный output_dir из task-конфига разрешился корректно
    result = subprocess.run([str(EXE_TASK), str(cfg)], cwd=str(ROOT))
    if result.returncode != 0:
        print("\n[ошибка] run_task завершился ненулевым кодом")
        return result.returncode
    return 0


if __name__ == "__main__":
    sys.exit(main())