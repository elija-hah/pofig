#!/usr/bin/env python3
"""Часть 3: одна команда — перебор + анализ + графики."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
import subprocess

SCRIPTS_DIR = Path(__file__).parent


def run_script(name):
    return subprocess.run([sys.executable, str(SCRIPTS_DIR / name)]).returncode == 0


def main():
    print("=" * 70)
    print("Часть 3: полный цикл")
    print("=" * 70)
    print("\n>>> Этап 1: перебор CFL (540 прогонов, только метрики + точное)")
    if not run_script("run.py"):
        sys.exit(1)
    print("\n>>> Этап 2: таблицы 3.1/3.3, CFL_max, part3_plots.json")
    if not run_script("find_cflmax.py"):
        sys.exit(1)
    print("\n>>> Этап 3: решения при CFL_max/CFL_next + графики 3.2")
    if not run_script("plot_cfl.py"):
        sys.exit(1)
    print("\n" + "=" * 70)
    print("Готово! Данные: output/15a/part3/, графики: .../plots/")
    print("=" * 70)


if __name__ == "__main__":
    main()