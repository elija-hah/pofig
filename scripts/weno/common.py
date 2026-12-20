"""Общие пути/константы для папки weno. Независим от scripts/eno."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent   # корень проекта
EXE_TASK = ROOT / "build" / "run_task"
OUT_WENO = ROOT / "output" / "weno"
TASKS_WENO = ROOT / "config" / "tasks" / "weno"

WENO_SCHEMES = ["weno5", "eno3", "godunov_kolgan_rodionov"]
WENO_TORO_TESTS = ["toro1_lec", "toro2_lec", "toro3_lec", "toro4_lec", "toro5_lec"]

def cfl_str(c):
    return f"{c:g}"

def task_cfg(name):
    """name = 'part2_toro.json' -> путь к config/tasks/weno/<name>"""
    return TASKS_WENO / name

def metrics_csv(part, name="metrics.csv"):
    return OUT_WENO / part / name

def solution_csv(part, test, scheme, n, cfl):
    return (OUT_WENO / part / test / scheme
            / f"N{n}_CFL{cfl_str(cfl)}" / "solution.csv")

def weights_csv(part, test, scheme, n, cfl):
    return (OUT_WENO / part / test / scheme
            / f"N{n}_CFL{cfl_str(cfl)}" / "weights.csv")

def exact_csv(part, test):
    return OUT_WENO / part / test / "exact.csv"