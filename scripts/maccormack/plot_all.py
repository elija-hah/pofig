#!/usr/bin/env python3
import sys, glob
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import OUT, metrics, sol, exact, KAPPAS, TORO, CFL_BY_TEST

def table_lin():
    d=pd.read_csv(metrics("part1_lin"))
    print("\n§23.14:")
    print(f"{'N':>5}{'перенос':>12}{'q':>6}{'Хопф':>12}{'q':>6}")
    prev={}
    for N in [20,40,80,160,320]:
        row={}
        for t in ["lin_sine","hopf"]:
            r=d[(d.test==t)&(d.N==N)]["l1"].values
            row[t]=r[0] if len(r) else float('nan')
        qs={}
        for t in ["lin_sine","hopf"]:
            if N>20 and t in prev and prev[t]>0 and row[t]>0:
                qs[t]=np.log2(prev[t]/row[t])
            else: qs[t]=float('nan')
        print(f"{N:>5}{row['lin_sine']:>12.2e}{qs['lin_sine']:>6.2f}{row['hopf']:>12.2e}{qs['hopf']:>6.2f}")
        prev=row

def table_toro():
    d=pd.read_csv(metrics("part3_toro"))
    print("\n§23.17 (N=200, κ=1):")
    for t in TORO:
        r=d[d.test==t]
        if len(r): print(f"  {t}: l1={r.iloc[0]['l1']:.4f}  C={CFL_BY_TEST[t]}")

def plot_sod():
    fig,ax=plt.subplots(1,3,figsize=(16,4.5))
    for k,col in [(0.0,"crimson"),(1.0,"navy")]:
        f=sol("part2_sod","sod","maccormack",200,0.8,k)
        if not f.exists(): continue
        d=pd.read_csv(f)
        for a,c in zip(ax,["rho","u","p"]): a.plot(d["x"],d[c],'-',color=col,lw=1.2,label=f"κ={k:g}")
    e=exact("part2_sod","sod")
    if e.exists():
        ed=pd.read_csv(e)
        for a,c in zip(ax,["rho","u","p"]): a.plot(ed["x"],ed[c],'k--',lw=1.2,label="точное")
    for a,c in zip(ax,["ρ","u","p"]): a.set_ylabel(c); a.legend(); a.grid(alpha=0.3)
    ax[0].set_title("плотность"); ax[1].set_title("скорость"); ax[2].set_title("давление")
    out=OUT/"part2_sod"/"plots"/"sod_k.png"; out.parent.mkdir(parents=True,exist_ok=True)
    plt.tight_layout(); plt.savefig(out,dpi=150); plt.close(); print(f"  [ok] {out}")

def plot_kappa():
    d=pd.read_csv(metrics("part2_sod"))
    fig,ax=plt.subplots(figsize=(7,5))
    ks=sorted(d["macc_kappa"].unique())
    ax.plot(ks,[d[d.macc_kappa==k]["l1"].values[0] for k in ks],'o-',color="navy")
    ax.set_xticks(ks)
    ax.set_xlabel("κ"); ax.set_ylabel("L1 (ρ)"); ax.set_title("Влияние κ на Сода, N=200")
    ax.grid(alpha=0.3)
    out=OUT/"part2_sod"/"plots"/"kappa.png"; out.parent.mkdir(parents=True,exist_ok=True)
    plt.tight_layout(); plt.savefig(out,dpi=150); plt.close(); print(f"  [ok] {out}")

def plot_compare():
    d=pd.read_csv(metrics("part4_compare"))
    fig,ax=plt.subplots(figsize=(8,5))
    for sch,col in [("maccormack","navy"),("godunov_kolgan_rodionov","crimson")]:
        r=d[d.scheme==sch].sort_values("time_s")
        ax.plot(r["time_s"],r["l1"],'o-',color=col,label=sch)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("время, с"); ax.set_ylabel("L1"); ax.legend(); ax.grid(alpha=0.3)
    ax.set_title("погрешность–время (одинаковое время)")
    out=OUT/"part4_compare"/"plots"/"err_time.png"; out.parent.mkdir(parents=True,exist_ok=True)
    plt.tight_layout(); plt.savefig(out,dpi=150); plt.close(); print(f"  [ok] {out}")

def main():
    table_lin(); table_toro(); plot_sod(); plot_kappa(); plot_compare()
if __name__=="__main__": main()