from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
EXE = ROOT/"build"/"run_task"
OUT = ROOT/"output"/"riemann"
RES = ROOT/"results"/"riemann"
TASKS = ROOT/"config"/"tasks"/"riemann"
SOLVERS = ["exact", "roe", "roe_nofix", "osher", "hll", "hllc"]
TESTS = ["sod", "toro1_lec", "toro2_lec", "toro3_lec", "toro4_lec", "toro5_lec"]

def metrics(part): return OUT/part/"metrics.csv"
def sol(part, test, solver, n): return OUT/part/test/"godunov"/f"N{n}_CFL0.8"/"solution.csv"