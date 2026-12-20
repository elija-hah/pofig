#!/usr/bin/env python3
"""WENO-5: все графики — полоса весов, порядок, сравнение, стоимость."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from common import (OUT_WENO, metrics_csv, solution_csv, weights_csv, exact_csv,
                    WENO_SCHEMES, WENO_TORO_TESTS)

plt.rcParams["figure.figsize"] = (10, 6)
plt.rcParams["lines.markersize"] = 3
plt.rcParams["lines.markeredgewidth"] = 0

# ===== 1. График торo с полосой весов =====
def plot_toro_with_weights(test, N=100, cfl=0.4):
    part = "part2_toro"; scheme = "weno5"
    sol_path = solution_csv(part, test, scheme, N, cfl)
    wp = weights_csv(part, test, scheme, N, cfl)
    ex_path = exact_csv(part, test)

    if not (sol_path.exists() and wp.exists() and ex_path.exists()):
        print(f"  [пропуск] нет файлов для {test} N={N}"); return

    sol = pd.read_csv(sol_path)
    wdf = pd.read_csv(wp)
    exact = pd.read_csv(ex_path)

    fig, (ax, axb) = plt.subplots(2, 1, figsize=(10, 7),
        gridspec_kw={'height_ratios': [4, 1]}, sharex=True)

    ax.plot(sol['x'], sol['rho'], 'r-', lw=1.5, label='WENO-5')
    ax.plot(exact['x'], exact['rho'], 'k--', lw=1, label='точное')
    ax.set_ylabel('ρ'); ax.legend(); ax.set_title(f'{test}, N={N}')
    ax.grid(alpha=0.3)

    dx = 1.0 / N
    for _, row in wdf.iterrows():
        xc = row['x'] + dx / 2.0
        axb.bar(xc, row['w0'], width=dx, bottom=0.0,
                color='#c07020', alpha=0.9, align='center', linewidth=0)
        axb.bar(xc, row['w1'], width=dx, bottom=row['w0'],
                color='#2060c0', alpha=0.9, align='center', linewidth=0)
        axb.bar(xc, row['w2'], width=dx, bottom=row['w0'] + row['w1'],
                color='#108050', alpha=0.9, align='center', linewidth=0)
    axb.set_ylim(0, 1); axb.set_xlim(0, 1)
    axb.set_yticks([0, 0.5, 1]); axb.set_yticklabels(['0', '0.5', '1'], fontsize=8)
    axb.set_xlabel('x')
    axb.set_title('веса w0 (S0) / w1 (S1) / w2 (S2) — stacked', fontsize=9)

    out = OUT_WENO / part / "plots" / f"{test}_weights.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ===== 2. Порядок =====
def compute_order(part):
    df = pd.read_csv(metrics_csv(part))
    rows = []
    for (test, scheme, cfl), g in df.groupby(["test", "scheme", "CFL"]):
        g = g.sort_values("N")
        Ns = g["N"].to_numpy(); Es = g["l1"].to_numpy()
        for i in range(len(Ns) - 1):
            if Es[i] > 0 and Es[i + 1] > 0:
                rows.append({"test": test, "scheme": scheme, "CFL": cfl,
                             "N": f"{Ns[i]}->{Ns[i+1]}",
                             "order": np.log2(Es[i] / Es[i + 1])})
    out = OUT_WENO / part / "order.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    df_o = pd.DataFrame(rows)
    df_o.to_csv(out, index=False)
    mean = df_o.groupby("test")["order"].mean().round(2).to_dict() if len(df_o) else {}
    print(f"  [ok] {out}  (средний порядок: {mean})")
    return out

# ===== 3. Сравнение ENO vs WENO =====
def plot_compare():
    part = "part3_compare"
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for ax, test in zip(axes, ["smooth_entropy", "toro1_lec"]):
        N = 160 if test == "smooth_entropy" else 100
        for scheme, col, mk in [("eno3", "r", "o"), ("weno5", "b", "s")]:
            sp = solution_csv(part, test, scheme, N, 0.4)
            if not sp.exists():
                print(f"  [пропуск] нет {sp}"); continue
            d = pd.read_csv(sp)
            ax.plot(d['x'], d['rho'], f'{col}{mk}-', lw=1.4, label=scheme)
        # Для smooth exact не нужен (аналитическое решение)
        if test != "smooth_entropy":
            ex = exact_csv(part, test)
            if ex.exists():
                ax.plot(pd.read_csv(ex)['x'], pd.read_csv(ex)['rho'], 'k:', lw=1, label='точное')
        ax.set_ylabel('ρ'); ax.legend(); ax.grid(alpha=0.3)
        ax.set_title(test)
    out = OUT_WENO / part / "plots" / "compare.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ===== 4. Погрешность–время =====
def plot_time():
    df = pd.read_csv(metrics_csv("part3_time"))
    tests = ["smooth_entropy", "toro1_lec"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for ax, test in zip(axes, tests):
        sub = df[df['test'] == test]
        for scheme, col, mk in [("eno3", "r", "o"), ("weno5", "b", "s")]:
            g = sub[sub['scheme'] == scheme].sort_values('N')
            if g.empty: continue
            ax.plot(g['time_s'], g['l1'], f'{col}{mk}-', label=scheme)
            for _, r in g.iterrows():
                ax.annotate(f"N={int(r['N'])}", (r['time_s'], r['l1']), fontsize=7)
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.set_xlabel('время счёта, с'); ax.set_ylabel('‖e‖₁')
        ax.set_title(test); ax.legend(); ax.grid(alpha=0.3)
    out = OUT_WENO / "part3_time" / "plots" / "error_vs_time.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ===== 5. Стоимость шага =====
def cost_table(N=200):
    df = pd.read_csv(metrics_csv("part3_time"))
    test = "toro1_lec"
    print(f"\nСтоимость шага (N={N}, {test}):")
    print(f"{'схема':<25} {'dt, с':>10} {'реконстр.':>10} {'риман':>10} {'доля рек.':>10}")
    for scheme in ["eno3", "weno5"]:
        row = df[(df['scheme']==scheme) & (df['test']==test) & (df['N']==N)]
        if row.empty: continue
        r = row.iloc[0]
        dt = r['time_s'] / r['steps']
        rec = r['recon_time'] / r['steps']
        rim = r['riemann_time'] / r['steps']
        frac = rec / dt if dt > 0 else 0
        print(f"{scheme:<25} {dt:>10.2e} {rec:>10.2e} {rim:>10.2e} {frac:>9.1%}")

def main():
    print("=== Полоса весов (торo1-5, N=100) ===")
    for t in WENO_TORO_TESTS: plot_toro_with_weights(t, N=100)
    
    print("\n=== Порядок ===")
    compute_order("part1_smooth_dx53")
    compute_order("part2_toro")
    
    print("\n=== Сравнение ENO vs WENO ===")
    plot_compare()
    
    print("\n=== Погрешность–время ===")
    plot_time()
    
    print("\n=== Стоимость шага ===")
    cost_table()

if __name__ == "__main__":
    main()