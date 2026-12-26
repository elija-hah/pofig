#!/usr/bin/env python3
"""Семёнов: таблицы и графики."""
import sys, glob
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import OUT_SEMENOV, metrics_csv, slopes_csv, SEMENOV_MODES, SEMENOV_TORO, SEMENOV_GAS_SCHEMES

plt.rcParams["figure.figsize"]=(10,6)

def table_recon_sin():
    df=pd.read_csv(metrics_csv("part1_recon_sin"))
    print("\n§15б.11:")
    print(f"{'режим':<14}{'N=32':>10}{'N=64':>10}{'N=128':>10}{'N=256':>10}{'q':>6}")
    for m in SEMENOV_MODES+["third"]:
        rows=df[df.recon_mode==m].sort_values("N")
        if len(rows)<2: continue
        v=[rows[rows.N==n]["l1"].values[0] if len(rows[rows.N==n]) else float('nan') for n in [32,64,128,256]]
        q=np.log2(v[0]/v[3])/3 if v[0]>0 and v[3]>0 else 0
        print(f"{m:<14}{v[0]:>10.2e}{v[1]:>10.2e}{v[2]:>10.2e}{v[3]:>10.2e}{q:>6.2f}")

def table_adv():
    df=pd.read_csv(metrics_csv("part2_adv"))
    print("\n§15б.13:")
    print(f"{'режим':<14}{'ступ N100':>10}{'ступ N400':>11}{'гладк N100':>11}{'гладк N400':>11}")
    for m in SEMENOV_MODES:
        s1=df[(df.recon_mode==m)&(df.test=="adv_step")&(df.N==100)]["l1"].values
        s4=df[(df.recon_mode==m)&(df.test=="adv_step")&(df.N==400)]["l1"].values
        g1=df[(df.recon_mode==m)&(df.test=="adv_sin2")&(df.N==100)]["l1"].values
        g4=df[(df.recon_mode==m)&(df.test=="adv_sin2")&(df.N==400)]["l1"].values
        print(f"{m:<14}{s1[0] if len(s1) else 0:>10.4f}{s4[0] if len(s4) else 0:>11.5f} "
              f"{g1[0] if len(g1) else 0:>11.5f}{g4[0] if len(g4) else 0:>11.6f}")

def plot_profiles():
    fig,axes=plt.subplots(1,2,figsize=(14,5))
    for ax,test in zip(axes,["adv_step","adv_sin2"]):
        for mode,col in [("minmod","orange"),("semenov_mm","blue"),("semenov_sim","green")]:
            # Ищем файл slopes.csv
            base = OUT_SEMENOV/"part2_adv"/test/"advection"
            files = list(base.glob("N100_CFL0.5/slopes.csv"))
            if not files: continue
            d=pd.read_csv(files[0])
            ax.plot(d['x'],d['u'],'-',color=col,lw=1.2,label=mode)
        ax.set_title(f"{test}, N=100"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    out=OUT_SEMENOV/"part2_adv"/"plots"/"profiles.png"; out.parent.mkdir(parents=True,exist_ok=True)
    plt.tight_layout(); plt.savefig(out,dpi=150); plt.close(); print(f"  [ok] {out}")

def plot_gas():
    df=pd.read_csv(metrics_csv("part3_gas"))
    fig,axes=plt.subplots(1,2,figsize=(14,5))
    for ax,test in zip(axes,["toro1","toro1_lec"]):  # было ["sod","toro1_lec"]
        for sch,col in zip(SEMENOV_GAS_SCHEMES,["green","red","blue"]):
            base = OUT_SEMENOV/"part3_gas"/test/sch
            files = list(base.glob("N100_CFL0.4/solution.csv"))
            if not files: continue
            d=pd.read_csv(files[0]); ax.plot(d['x'],d['rho'],'-',color=col,lw=1.2,label=sch)
            ex = OUT_SEMENOV/"part3_gas"/test/"exact.csv"
            if ex.exists():
                e=pd.read_csv(ex); ax.plot(e['x'],e['rho'],'k:',lw=1,label='точное')
        ax.set_ylabel('ρ'); ax.legend(); ax.grid(alpha=0.3); ax.set_title(test)
    out=OUT_SEMENOV/"part3_gas"/"plots"/"gas.png"; out.parent.mkdir(parents=True,exist_ok=True)
    plt.tight_layout(); plt.savefig(out,dpi=150); plt.close(); print(f"  [ok] {out}")

def plot_toro_tests():
    """Построение графиков для всех тестов Торо (toro1..toro5 и их lec-версий)."""
    df = pd.read_csv(metrics_csv("part3_gas"))
    # Берём все тесты, содержащие 'toro' в имени
    tests = sorted([t for t in df['test'].unique() if 'toro' in t])
    if not tests:
        print("  [warn] нет данных по тестам Торо для графиков")
        return
        
    n_tests = len(tests)
    # Сетка: строки - тесты, столбцы - переменные (rho, u, p)
    fig, axes = plt.subplots(n_tests, 3, figsize=(15, 4 * n_tests))
    if n_tests == 1:
        axes = axes.reshape(1, -1)
        
    for i, test in enumerate(tests):
        for j, var in enumerate(['rho', 'u', 'p']):
            ax = axes[i, j]
            for sch, col in zip(SEMENOV_GAS_SCHEMES, ["green", "red", "blue"]):
                base = OUT_SEMENOV/"part3_gas"/test/sch
                files = list(base.glob("N100_CFL0.4/solution.csv"))
                if not files: continue
                d = pd.read_csv(files[0])
                ax.plot(d['x'], d[var], '-', color=col, lw=1.2, label=sch)
            
            ex = OUT_SEMENOV/"part3_gas"/test/"exact.csv"
            if ex.exists():
                e = pd.read_csv(ex)
                ax.plot(e['x'], e[var], 'k:', lw=1.5, label='exact')
                
            ax.set_title(f"{test} — {var}")
            ax.grid(alpha=0.3)
            if j == 0:
                ax.set_ylabel(var)
            if i == n_tests - 1:
                ax.set_xlabel('x')
            if i == 0 and j == 2:
                ax.legend(fontsize=8)
                
    out = OUT_SEMENOV/"part3_gas"/"plots"/"toro_tests.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(out, dpi=150)
    plt.close()
    print(f"  [ok] {out}")

def main():
    table_recon_sin()
    table_adv()
    plot_profiles()
    plot_gas()
    plot_toro_tests()  # <-- добавлено построение графиков по всем тестам Торо

if __name__=="__main__":
    main()