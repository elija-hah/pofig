#!/usr/bin/env python3
"""Часть 4: одна команда — расчёты + p_N + графики + проверки."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import subprocess

SCRIPTS_DIR = Path(__file__).parent


def run_script(name):
    return subprocess.run([sys.executable, str(SCRIPTS_DIR / name)]).returncode == 0


def main():
    print("=" * 70)
    print("Часть 4: полный цикл")
    print("=" * 70)
    
    print("\n>>> Этап 1: расчёты на разрывных тестах (150 прогонов)")
    if not run_script("run_toro.py"):
        sys.exit(1)
    
    print("\n>>> Этап 2: расчёты на гладком тесте (63 прогона)")
    if not run_script("run_smooth.py"):
        sys.exit(1)
    
    print("\n>>> Этап 3: вычисление p_N")
    if not run_script("compute_order.py"):
        sys.exit(1)
    
    print("\n>>> Этап 4: графики ε_N(N) и p_N(N)")
    if not run_script("plot_order.py"):
        sys.exit(1)
    
    print("\n>>> Этап 5: проверка постоянства u,p (4.2.1)")
    if not run_script("check_smooth.py"):
        sys.exit(1)
    
    print("\n" + "=" * 70)
    print("Готово! Данные: output/15a/part4_*/")
    print("=" * 70)


if __name__ == "__main__":
    main()