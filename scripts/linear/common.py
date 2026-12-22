from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
EXE = ROOT/"build"/"run_task"
OUT = ROOT/"output"/"linear"
RES = ROOT/"results"/"linear"
TASKS = ROOT/"config"/"tasks"/"linear"
SCHEMES = ["upwind","lax_friedrichs","lax_wendroff","beam_warming",
           "tvd_minmod","tvd_vanleer","tvd_superbee","tvd_mc"]
def metrics(part): return OUT/part/"metrics.csv"
def sol(part,test,scheme,n): return OUT/part/test/scheme/f"N{n}_CFL0.5"/"solution.csv"