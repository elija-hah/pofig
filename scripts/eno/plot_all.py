#!/usr/bin/env python3
"""ENO-3: все графики — полоса шаблонов, порядок, сравнение, стоимость."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from common import (OUT_ENO, metrics_csv, solution_csv, templates_csv,
                    exact_csv, ENO_SCHEMES, ENO_TORO_TESTS)

plt.rcParams["figure.figsize"] = (10, 6)

# ===== 1. График toro с полосой шаблонов =====
def plot_toro_with_strip(test, N=100, cfl=0.4, cons=False):
    base = "part2_toro_cons" if cons else "part2_toro"
    scheme = "eno3"
    sol_path = solution_csv(base, test, scheme, N, cfl)
    tpl_path = templates_csv(base, test, scheme, N, cfl)
    ex_path  = exact_csv(base, test)

    if not (sol_path.exists() and tpl_path.exists() and ex_path.exists()):
        print(f"  [пропуск] нет файлов для {test} N={N}"); return

    sol = pd.read_csv(sol_path)
    tpl = pd.read_csv(tpl_path)
    exact = pd.read_csv(ex_path)

    fig, (ax, axb) = plt.subplots(2, 1, figsize=(10, 7),
        gridspec_kw={'height_ratios': [4, 1]}, sharex=True)

    ax.plot(sol['x'], sol['rho'], 'r-', lw=1.5, label='ENO-3')
    ax.plot(exact['x'], exact['rho'], 'k--', lw=1, label='точное')
    ax.set_ylabel('ρ'); ax.legend(); ax.set_title(f'{test}, N={N}')
    ax.grid(alpha=0.3)

    colors = {0: '#c07020', 1: '#2060c0', 2: '#108050'}
    for _, row in tpl.iterrows():
        axb.axvspan(row['x'], row['x'] + 1.0/N,
                    color=colors[int(row['tmpl_right'])], alpha=0.9)
    axb.set_yticks([]); axb.set_xlabel('x')
    axb.set_title('выбранный шаблон (S0/S1/S2)')

    out = OUT_ENO / base / "plots" / f"{test}_strip.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ===== 2. Порядок по toro =====
def compute_order(part):
    mpath = metrics_csv(part)
    if not mpath.exists():
        print(f"  [пропуск] нет {mpath}"); return
    df = pd.read_csv(mpath)
    rows = []
    for (test, scheme, cfl), g in df.groupby(["test", "scheme", "CFL"]):
        g = g.sort_values("N")
        Ns = g["N"].to_numpy()
        Es = g["l1"].to_numpy()
        for i in range(len(Ns) - 1):
            if Es[i] > 0 and Es[i + 1] > 0:
                rows.append({"test": test, "scheme": scheme, "CFL": cfl,
                             "N": f"{Ns[i]}->{Ns[i+1]}",
                             "order": np.log2(Es[i] / Es[i + 1])})
    out = OUT_ENO / part / "order.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    df_o = pd.DataFrame(rows)
    df_o.to_csv(out, index=False)
    mean = df_o.groupby("test")["order"].mean().round(2).to_dict() if len(df_o) else {}
    print(f"  [ok] {out}  (средний порядок: {mean})")
    return out

# ===== 3. Sod: ENO-3 vs ГКР =====
def plot_sod():
    part = "part3_sod"; test = "toro1"   # Sod из 15a, без _lec
    sol_eno = solution_csv(part, test, "eno3", 200, 0.4)
    sol_gkr = solution_csv(part, test, "godunov_kolgan_rodionov", 200, 0.4)
    ex_path = exact_csv(part, test)

    if not (sol_eno.exists() and sol_gkr.exists() and ex_path.exists()):
        print(f"  [пропуск] нет файлов для sod"); return

    d_eno = pd.read_csv(sol_eno)
    d_gkr = pd.read_csv(sol_gkr)
    ex = pd.read_csv(ex_path)

    fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
    for ax, var in zip(axes, ['rho', 'u', 'p']):
        ax.plot(d_eno['x'], d_eno[var], 'r-', lw=1.4, label='ENO-3')
        ax.plot(d_gkr['x'], d_gkr[var], 'b--', lw=1.4, label='ГКР')
        ax.plot(ex['x'], ex[var], 'k:', lw=1, label='точное')
        ax.set_ylabel(var); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    axes[-1].set_xlabel('x')
    fig.suptitle(f"Sod (toro1), N=200: ENO-3 vs ГКР")
    out = OUT_ENO / part / "plots" / "sod_comparison.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ===== 4. Погрешность–время =====
def plot_time():
    part = "part3_time"
    mpath = metrics_csv(part)
    if not mpath.exists():
        print(f"  [пропуск] нет {mpath}"); return
    df = pd.read_csv(mpath)

    # имена тестов в part3_time — smooth_entropy + toro1_lec
    tests = ["smooth_entropy", "toro1_lec"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    any_plot = False
    for ax, test in zip(axes, tests):
        sub = df[df['test'] == test]
        if sub.empty:
            ax.set_visible(False); continue
        for scheme, color, marker in [("eno3","r","o"),
                                      ("godunov_kolgan_rodionov","b","s")]:
            g = sub[sub['scheme'] == scheme].sort_values('N')
            if g.empty: continue
            ax.plot(g['time_s'], g['l1'], f'{color}{marker}-', label=scheme)
            for _, r in g.iterrows():
                ax.annotate(f"N={int(r['N'])}", (r['time_s'], r['l1']), fontsize=7)
            any_plot = True
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.set_xlabel('время счёта, с'); ax.set_ylabel('‖e‖₁')
        ax.set_title(test); ax.legend(); ax.grid(alpha=0.3)
    if not any_plot:
        print("  [пропуск] нет данных для plot_time"); plt.close(); return
    out = OUT_ENO / part / "plots" / "error_vs_time.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ===== 5. Стоимость шага =====
def cost_table(N=200):
    mpath = metrics_csv("part3_time")
    if not mpath.exists():
        print(f"  [пропуск] нет {mpath}"); return
    df = pd.read_csv(mpath)
    test = "toro1_lec"
    print(f"\nСтоимость шага (N={N}, {test}):")
    print(f"{'схема':<28} {'dt, с':>10} {'реконстр.':>10} {'риман':>10} {'доля рек.':>10}")
    print("-" * 70)
    for scheme in ENO_SCHEMES:
        row = df[(df['scheme']==scheme) & (df['test']==test) & (df['N']==N)]
        if row.empty: continue
        r = row.iloc[0]
        dt = r['time_s'] / r['steps']
        rec = r['recon_time'] / r['steps']
        rim = r['riemann_time'] / r['steps']
        frac = rec / dt if dt > 0 else 0
        print(f"{scheme:<28} {dt:>10.2e} {rec:>10.2e} {rim:>10.2e} {frac:>9.1%}")
    # во сколько раз ENO дороже ГКР
    eno = df[(df["scheme"] == "eno3") & (df["test"] == test) & (df["N"] == N)]
    gkr = df[(df["scheme"] == "godunov_kolgan_rodionov") & (df["test"] == test) & (df["N"] == N)]
    if not eno.empty and not gkr.empty:
        ratio = (eno.iloc[0]["time_s"] / eno.iloc[0]["steps"]) / \
                (gkr.iloc[0]["time_s"] / gkr.iloc[0]["steps"])
        print(f"\nШаг ENO-3 дороже шага ГКР в {ratio:.1f} раз (N={N}, {test})")

def main():
    print("=== Полоса шаблонов (char, N=100) ===")
    for t in ENO_TORO_TESTS: plot_toro_with_strip(t, N=100)

    print("\n=== Conservative vs characteristic (toro3, toro4) ===")
    for t in ["toro3_lec", "toro4_lec"]:
        plot_toro_with_strip(t, N=100, cons=True)

    print("\n=== Порядок ===")
    compute_order("part2_toro")
    compute_order("part2_toro_cons")

    print("\n=== Sod: ENO-3 vs ГКР ===")
    plot_sod()

    print("\n=== Погрешность–время ===")
    plot_time()

    print("\n=== Стоимость шага ===")
    cost_table()

if __name__ == "__main__":
    main()