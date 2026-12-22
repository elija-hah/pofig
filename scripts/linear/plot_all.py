#!/usr/bin/env python3
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import OUT, RES, metrics, sol, SCHEMES

def u0(x):
    x = np.asarray(x, dtype=float)
    y = x % 1.0
    out = np.zeros_like(y)
    out = np.where((y > 0.1) & (y < 0.3), 1.0, out)
    s = np.sin(np.pi * (y - 0.45) / 0.5) ** 2
    out = np.where((y >= 0.45) & (y <= 0.95), s, out)
    return out

def profiles_adv():
    fig, ax = plt.subplots(figsize=(9,5))
    xs = np.linspace(0,1,2000); ax.plot(xs, u0(xs), "k--", lw=1.5, label="exact")
    for s in SCHEMES:
        f = sol("part2_adv","adv",s,100)
        if not f.exists(): continue
        d = pd.read_csv(f); ax.plot(d["x"], d["u"], lw=1.1, label=s)
    ax.set_xlabel("x"); ax.set_ylabel("u"); ax.legend(fontsize=8, ncol=2)
    ax.set_title("перенос комбинированного профиля, N=100, t=5 (5 периодов)")
    ax.grid(alpha=.3)
    RES.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(RES/"profiles_adv.png", dpi=150); plt.close()
    print(f"  [ok] {RES/'profiles_adv.png'}")

def order_lin_sine():
    d = pd.read_csv(metrics("part1_lin_sine"))
    fig, ax = plt.subplots(figsize=(7,5))
    for s in SCHEMES:
        g = d[d.scheme==s].sort_values("N")
        ax.loglog(g["N"], g["l1"], "o-", label=s)
    N = np.array([20,320]); ax.loglog(N, N**-1.0, "k--", alpha=.4, label="наклон 1")
    ax.loglog(N, N**-2.0, "k:", alpha=.4, label="наклон 2")
    ax.set_xlabel("N"); ax.set_ylabel(r"$\|e\|_1$")
    ax.set_title("lin_sine: погрешность от N"); ax.legend(fontsize=7); ax.grid(alpha=.3, which="both")
    plt.tight_layout(); plt.savefig(RES/"order_lin_sine.png", dpi=150); plt.close()
    print(f"  [ok] {RES/'order_lin_sine.png'}")

def tv_growth_bar():
    d = pd.read_csv(metrics("part2_adv"))
    d = d[(d.test=="adv_step") & (d.N==100)]
    fig, ax = plt.subplots(figsize=(9,4))
    ax.bar(d["scheme"], d["tv_growth"].abs(), color="steelblue")
    ax.set_yscale("log"); ax.set_ylabel("|TV_growth|")
    ax.set_title("прирост полной вариации, adv_step N=100")
    plt.xticks(rotation=30, ha="right"); ax.grid(alpha=.3, axis="y")
    plt.tight_layout(); plt.savefig(RES/"tv_growth.png", dpi=150); plt.close()
    print(f"  [ok] {RES/'tv_growth.png'}")

if __name__ == "__main__":
    profiles_adv(); order_lin_sine(); tv_growth_bar()