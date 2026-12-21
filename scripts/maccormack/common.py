from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
EXE = ROOT/"build"/"run_task"
OUT = ROOT/"output"/"maccormack"
TASKS = ROOT/"config"/"tasks"/"maccormack"
KAPPAS = [0.0, 0.5, 1.0, 2.0]
TORO = ["toro1_lec","toro2_lec","toro3_lec","toro4_lec","toro5_lec"]
CFL_BY_TEST = {"toro1_lec":0.8,"toro2_lec":0.2,"toro3_lec":0.4,"toro4_lec":0.8,"toro5_lec":0.8,"sod":0.8}
def cf(c): return f"{c:g}"
def metrics(part): return OUT/part/"metrics.csv"
def sol(part,test,scheme,n,cfl,k=1.0):
    suf = "" if abs(k-1.0)<1e-9 else f"_k{cf(k)}"
    return OUT/part/test/scheme/f"N{n}_CFL{cf(cfl)}{suf}"/"solution.csv"
def exact(part,test): return OUT/part/test/"exact.csv"