#!/usr/bin/env python3
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import OUT, RES, metrics, SOLVERS

def compare_solvers():
    d = pd.read_csv(metrics("part1_flux_compare"))
    d = d[d.N==200]  # только N=200 для сверки с лекциями
    
    fig, ax = plt.subplots(figsize=(10, 6))
    for solver in SOLVERS:
        g = d[d.flux==solver].sort_values("test")
        ax.plot(range(len(g)), g["l1"], "o-", label=solver)
    
    ax.set_xticks(range(6))
    ax.set_xticklabels(["sod", "toro1", "toro2", "toro3", "toro4", "toro5"], rotation=30)
    ax.set_ylabel("L1 (ρ)"); ax.set_title("Погрешность решателей, N=200, C=0.8")
    ax.legend(); ax.grid(alpha=.3)
    ax.set_yscale("log")
    
    RES.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(RES/"compare_solvers.png", dpi=150); plt.close()
    print(f"  [ok] {RES/'compare_solvers.png'}")

if __name__ == "__main__":
    compare_solvers()