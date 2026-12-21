"""Общие пути/константы для папки semenov."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
EXE_TASK = ROOT / "build" / "run_task"
OUT_SEMENOV = ROOT / "output" / "semenov"
TASKS_SEMENOV = ROOT / "config" / "tasks" / "semenov"

SEMENOV_MODES = ["godunov","minmod","vanleer","semenov_s0","semenov_mm","semenov_vl","semenov_sim"]
SEMENOV_GAS_SCHEMES = ["semenov","godunov_kolgan","godunov_kolgan_rodionov"]
SEMENOV_TORO = ["toro1_lec","toro2_lec","toro3_lec","toro4_lec","toro5_lec","sod"]

def cfl_str(c): return f"{c:g}"
def task_cfg(name): return TASKS_SEMENOV / name
def metrics_csv(part, name="metrics.csv"): return OUT_SEMENOV / part / name
def solution_csv(part, test, scheme, n, cfl):
    return (OUT_SEMENOV / part / test / scheme / f"N{n}_CFL{cfl_str(cfl)}" / "solution.csv")
def slopes_csv(part, test, scheme, n, cfl):
    return (OUT_SEMENOV / part / test / scheme / f"N{n}_CFL{cfl_str(cfl)}" / "slopes.csv")
def exact_csv(part, test): return OUT_SEMENOV / part / test / "exact.csv"