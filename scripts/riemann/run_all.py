#!/usr/bin/env python3
import sys, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd
import plot_all as PA
from common import EXE, TASKS, metrics, SOLVERS, TESTS

CFGS = ["part1_flux_compare.json"]

def run(c):
    if not (TASKS/c).exists(): print(f"[нет] {c}"); return False
    print(f"\n>>> {c}")
    return subprocess.run([str(EXE), str(TASKS/c)], cwd=str(EXE.parent.parent)).returncode == 0

def check():
    print("\n=== Сверка с лекциями (§17.12, §18.11, §19.10, §20.9) ===")
    d = pd.read_csv(metrics("part1_flux_compare"))
    # Roe toro3 N=200
    r = d[(d.scheme=="godunov") & (d.flux=="roe") & (d.test=="toro3_lec") & (d.N==200)]
    if not r.empty:
        l1 = r.iloc[0]["l1"]
        print(f"  Roe toro3 N=200: {l1:.4f} (эталон 0.156) {'PASS' if abs(l1-0.156)<0.01 else 'FAIL'}")
    # HLL toro5 N=200
    r = d[(d.scheme=="godunov") & (d.flux=="hll") & (d.test=="toro5_lec") & (d.N==200)]
    if not r.empty:
        l1 = r.iloc[0]["l1"]
        print(f"  HLL toro5 N=200: {l1:.4f} (эталон 0.137) {'PASS' if abs(l1-0.137)<0.01 else 'FAIL'}")
    # Osher toro5 N=200
    r = d[(d.scheme=="godunov") & (d.flux=="osher") & (d.test=="toro5_lec") & (d.N==200)]
    if not r.empty:
        l1 = r.iloc[0]["l1"]
        print(f"  Osher toro5 N=200: {l1:.4f} (эталон 0.475) {'PASS' if abs(l1-0.475)<0.05 else 'FAIL'}")

def main():
    print("="*70); print("Раздел 4: решатели Римана"); print("="*70)
    for c in CFGS:
        if not run(c): print(f"[ошибка] {c}"); return 1
    check()
    print("\n=== графики ===")
    PA.compare_solvers()
    print(f"\nГотово. Всё в {PA.RES}/")
    return 0

if __name__ == "__main__": sys.exit(main())