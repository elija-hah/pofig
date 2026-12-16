#!/usr/bin/env python3
"""Часть 2: одна команда — расчёты + графики."""

import subprocess
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

SCRIPTS_DIR = Path(__file__).parent


def run_script(name):
    return subprocess.run([sys.executable, str(SCRIPTS_DIR / name)]).returncode == 0


def main():
    print("=" * 70)
    print("Часть 2: полный цикл")
    print("=" * 70)
    print()
    print(">>> Шаг 1: Расчёты (run_task)")
    if not run_script("run.py"):
        sys.exit(1)
    print()
    print(">>> Шаг 2: Графики")
    if not run_script("plot.py"):
        sys.exit(1)
    print()
    print("=" * 70)
    print("Готово! Данные: output/15a/part2/, графики: .../plots/")
    print("=" * 70)


if __name__ == "__main__":
    main()