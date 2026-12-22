#!/usr/bin/env python3
import sys, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd, numpy as np
import plot_all as PA
from common import EXE, TASKS, metrics, SCHEMES

CFGS = ["part1_lin_sine.json", "part2_adv.json"]

def run(c):
    if not (TASKS/c).exists(): print(f"[нет] {c}"); return False
    print(f"\n>>> {c}")
    return subprocess.run([str(EXE), str(TASKS/c)], cwd=str(EXE.parent.parent)).returncode == 0

def order(df, test, scheme):
    d = df[(df.test==test) & (df.scheme==scheme)].sort_values("N")["l1"].values
    return np.log2(d[:-1]/d[1:]) if len(d) > 1 else np.array([0.0])

def check():
    print("\n=== п.2.3 порядок на lin_sine ===")
    d = pd.read_csv(metrics("part1_lin_sine"))
    ok = True
    for s in SCHEMES:
        q = order(d, "lin_sine", s)[-1]
        lim = 0.85 if s in ("upwind","lax_friedrichs") else 1.85
        p = q >= lim; ok &= p
        print(f"  {s:16s} q={q:.2f} (≥{lim}) {'PASS' if p else 'FAIL'}")
    print("\n=== п.2.4 TV_growth (adv_step, N=100) ===")
    d = pd.read_csv(metrics("part2_adv"))
    for s in SCHEMES:
        r = d[(d.test=="adv_step") & (d.scheme==s) & (d.N==100)]
        if r.empty: continue
        tv = r.iloc[0]["tv_growth"]
        if s == "lax_wendroff":
            p = tv >= 0.001; print(f"  {s:16s} tv_growth={tv:.4f} (≥0.001) {'PASS' if p else 'FAIL'}")
        elif s.startswith("tvd"):
            p = tv <= 1e-10; print(f"  {s:16s} tv_growth={tv:.2e} (≤1e-10) {'PASS' if p else 'FAIL'}")
    return ok

def main():
    print("="*70); print("Раздел 2: линейный перенос"); print("="*70)
    for c in CFGS:
        if not run(c): print(f"[ошибка] {c}"); return 1
    check()
    print("\n=== графики ===")
    PA.profiles_adv(); PA.order_lin_sine(); PA.tv_growth_bar()
    print(f"\nГотово. Всё в {PA.RES}/")
    return 0

if __name__ == "__main__": sys.exit(main())