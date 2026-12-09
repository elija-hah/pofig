#!/usr/bin/env python3
"""
Построение всех графиков точного решателя.

Использование:
  python3 scripts/exact/plot_exact.py                  # все тесты, все графики
  python3 scripts/exact/plot_exact.py test1.json       # один тест
  python3 scripts/exact/plot_exact.py test1.json test3.json  # несколько тестов
  python3 scripts/exact/plot_exact.py --distributions  # только распределения
  python3 scripts/exact/plot_exact.py --xt             # только x-t
  python3 scripts/exact/plot_exact.py --pu             # только p-u
  python3 scripts/exact/plot_exact.py --pu test1.json  # p-u для конкретных тестов
"""

import sys
import subprocess
from pathlib import Path

SCRIPTS_DIR = Path(__file__).parent


def run_script(script_name, args):
    script = SCRIPTS_DIR / script_name
    if not script.exists():
        print(f"[ошибка] скрипт не найден: {script}")
        return False
    cmd = [sys.executable, str(script)] + args
    result = subprocess.run(cmd)
    return result.returncode == 0


def main():
    args = sys.argv[1:]
    
    plot_dist = plot_xt = plot_pu = False
    tests = []
    
    for arg in args:
        if arg == '--distributions':
            plot_dist = True
        elif arg == '--xt':
            plot_xt = True
        elif arg == '--pu':
            plot_pu = True
        elif arg.endswith('.json'):
            tests.append(arg)
    
    if not (plot_dist or plot_xt or plot_pu):
        plot_dist = plot_xt = plot_pu = True
    
    if not tests:
        tests = ['test1.json', 'test2.json', 'test3.json', 'test4.json', 'test5.json']
    
    print("=" * 60)
    print("Построение графиков точного решателя")
    print("=" * 60)
    print()
    
    if plot_dist:
        print(">>> Распределения")
        run_script('plot_distributions.py', tests)
        print()
    
    if plot_xt:
        print(">>> x-t диаграммы")
        run_script('plot_xt_diagram.py', tests)
        print()
    
    if plot_pu:
        print(">>> p-u диаграммы")
        run_script('plot_pu_diagram.py', tests)
        print()
    
    print("=" * 60)
    print("Готово! Графики сохранены в output/<test>/plots/")
    print("=" * 60)


if __name__ == '__main__':
    main()