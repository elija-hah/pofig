"""Общие пути/константы для папки eno. Независим от scripts/15a."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent   # корень проекта
EXE_TASK = ROOT / "build" / "run_task"
OUT_ENO = ROOT / "output" / "eno"
TASKS_ENO = ROOT / "config" / "tasks" / "eno"

ENO_SCHEMES = ["eno3", "godunov_kolgan_rodionov"]
ENO_TORO_TESTS = ["toro1_lec", "toro2_lec", "toro3_lec", "toro4_lec", "toro5_lec"]

def cfl_str(c):
    return f"{c:g}"   # как %g в C++ (0.4 -> "0.4")

def task_cfg(name):
    """name = 'part2_toro.json' -> путь к config/tasks/eno/<name>"""
    return TASKS_ENO / name

def metrics_csv(part, name="metrics.csv"):
    return OUT_ENO / part / name

def solution_csv(part, test, scheme, n, cfl):
    return (OUT_ENO / part / test / scheme
            / f"N{n}_CFL{cfl_str(cfl)}" / "solution.csv")

def templates_csv(part, test, scheme, n, cfl):
    return (OUT_ENO / part / test / scheme
            / f"N{n}_CFL{cfl_str(cfl)}" / "templates.csv")

def exact_csv(part, test):
    return OUT_ENO / part / test / "exact.csv"