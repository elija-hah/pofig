#!/usr/bin/env python3
"""
Точный решатель: генерация данных + графики одной командой.

  python3 scripts/exact/plot_exact.py                 # все тесты, все графики
  python3 scripts/exact/plot_exact.py toro1 toro3     # конкретные тесты
  python3 scripts/exact/plot_exact.py --xt            # только x-t (все тесты)
  python3 scripts/exact/plot_exact.py --pu toro1      # только p-u для toro1
  python3 scripts/exact/plot_exact.py --skip-run      # только графики (данные уже есть)
"""

import sys
import subprocess
from pathlib import Path

from common import TESTS

SCRIPTS_DIR = Path(__file__).parent


def run_script(script_name, args):
    script = SCRIPTS_DIR / script_name
    if not script.exists():
        print(f"[ошибка] нет скрипта: {script}"); return False
    return subprocess.run([sys.executable, str(script)] + args).returncode == 0


def main():
    args = sys.argv[1:]
    want = {'dist': False, 'xt': False, 'pu': False}
    tests = []
    skip_run = False
    for a in args:
        if a == '--distributions': want['dist'] = True
        elif a == '--xt':          want['xt'] = True
        elif a == '--pu':          want['pu'] = True
        elif a == '--skip-run':    skip_run = True
        else:                      tests.append(a)   # 'toro1' или 'toro1.json'

    if not (want['dist'] or want['xt'] or want['pu']):
        want = {'dist': True, 'xt': True, 'pu': True}

    print("=" * 70)
    print("Точный решатель: генерация данных и построение графиков")
    print("=" * 70)
    print()

    if not skip_run:
        print(">>> Шаг 1: Генерация данных")
        if not run_script('run.py', tests):
            print("[ошибка] генерация не завершилась успешно"); sys.exit(1)
        print()
    else:
        print(">>> Шаг 1: Пропущен (--skip-run)"); print()

    print(">>> Шаг 2: Построение графиков")
    if want['dist']:
        print("  Распределения..."); run_script('plot_distributions.py', tests)
    if want['xt']:
        print("  x-t диаграммы...");  run_script('plot_xt_diagram.py', tests)
    if want['pu']:
        print("  p-u диаграммы...");  run_script('plot_pu_diagram.py', tests)

    print()
    print("=" * 70)
    print("Готово! Графики в output/exact/plots/")
    print("=" * 70)


if __name__ == '__main__':
    main()