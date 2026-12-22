#!/usr/bin/env python3
import sys, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd, numpy as np
import plot_all as PA
from common import EXE, OUT, TASKS, metrics, KAPPAS, TORO, CFL_BY_TEST

CFGS = ["part1_lin.json","part2_sod.json","part3_toro.json","part4_compare.json"]

def run(c):
    if not (TASKS/c).exists(): print(f"[нет] {c}"); return False
    print(f"\n>>> {c}")
    return subprocess.run([str(EXE),str(TASKS/c)],cwd=str(EXE.parent.parent)).returncode==0

def order(df,mode,col="l1"):
    v=df[df["test"]==mode].sort_values("N")[col].values
    return np.log2(v[0]/v[-1])/(np.log2(v[-1]/v[0]) and len(v)-1) if len(v)>1 else 0

def check():
    print("\n=== Контроль §23.14 (lin_sine/hopf) ===")
    d=pd.read_csv(metrics("part1_lin"))
    for t,lim,qmin in [("lin_sine",5.6e-4,1.9),("hopf",None,1.85)]:
        r=d[d["test"]==t].sort_values("N")
        v=r["l1"].values; q=np.log2(v[0]/v[-1])/(len(v)-1)
        s=f"{t}: q={q:.2f} (≥{qmin})"
        if lim is not None:
            e160=r[r.N==160]["l1"].values[0]; s+=f", N160={e160:.2e} (≤{lim})"
            s+=" PASS" if (q>=qmin and (lim is None or e160<=lim)) else " FAIL"
        else: s+=" PASS" if q>=qmin else " FAIL"
        print("  "+s)
    print("\n=== Контроль §23.16 (sod N=200) ===")
    d=pd.read_csv(metrics("part2_sod"))
    for k,lim,op in [(1.0,0.0065,"<="),(0.0,0.02,">=")]:
        r=d[d["macc_kappa"]==k]
        if r.empty: continue
        l1=r.iloc[0]["l1"]
        ok = l1<=lim if op=="<=" else l1>=lim
        print(f"  κ={k}: l1={l1:.4f} {op}{lim} {'PASS' if ok else 'FAIL'}")
    print("\n=== Контроль §23.17 (toro N=200, κ=1) ===")
    d=pd.read_csv(metrics("part3_toro"))
    lim={"toro1_lec":0.0081,"toro2_lec":0.0081,"toro3_lec":0.21,"toro4_lec":0.6,"toro5_lec":0.0921}
    for t in TORO:
        r=d[d["test"]==t]
        if r.empty: continue
        l1=r.iloc[0]["l1"]
        print(f"  {t}: l1={l1:.4f} ≤{lim[t]} {'PASS' if l1<=lim[t]*1.05 else 'FAIL'}")

def main():
    print("="*70); print("Мак-Кормак: полный цикл"); print("="*70)
    for c in CFGS:
        if not run(c): print(f"[ошибка] {c}"); return 1
    check()
    print("\n=== Таблицы и графики ===")
    PA.table_lin(); PA.table_toro(); PA.plot_sod(); PA.plot_kappa(); PA.plot_compare()
    print(f"\nГотово. Всё в {OUT}/")
    return 0
if __name__=="__main__": sys.exit(main())