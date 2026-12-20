#!/usr/bin/env python3
"""ENO-3: одна команда — расчёты (5 конфигов) + все графики + контроль цифр."""
import sys, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import (EXE_TASK, OUT_ENO, task_cfg, metrics_csv, solution_csv,
                    templates_csv, exact_csv, ENO_SCHEMES, ENO_TORO_TESTS, cfl_str)

plt.rcParams["figure.figsize"] = (10, 6)
plt.rcParams["font.size"] = 11

CONFIGS = ["part1_smooth.json", "part2_toro.json", "part2_toro_cons.json",
           "part3_sod.json", "part3_time.json"]

def run_calc(cfg_name):
    cfg = task_cfg(cfg_name)
    if not cfg.exists():
        print(f"[ошибка] нет конфига {cfg}"); return False
    if not EXE_TASK.exists():
        print(f"[ошибка] нет {EXE_TASK} — соберите проект"); return False
    print(f"\n>>> run_task {cfg_name}")
    return subprocess.run([str(EXE_TASK), str(cfg)],
                          cwd=str(EXE_TASK.parent.parent)).returncode == 0

# ---------------------------------------------------------------- 1. полоса шаблонов
COL = {0: "#c07020", 1: "#2060c0", 2: "#108050"}

def plot_toro_strip(part, test, N, cfl, cons=False):
    sp = solution_csv(part, test, "eno3", N, cfl)
    tp = templates_csv(part, test, "eno3", N, cfl)
    ep = exact_csv(part, test)
    if not (sp.exists() and tp.exists() and ep.exists()):
        print(f"  [пропуск] нет файлов для {test} N={N}"); return
    sol, tpl, ex = pd.read_csv(sp), pd.read_csv(tp), pd.read_csv(ep)
    dx = 1.0 / N
    fig, (ax, axb) = plt.subplots(2, 1, figsize=(10, 6.5),
        gridspec_kw={"height_ratios": [4, 1]}, sharex=True)
    ax.plot(sol["x"], sol["rho"], "r-", lw=1.6, label="ENO-3")
    ax.plot(ex["x"], ex["rho"], "k--", lw=1.0, label="точное")
    ax.set_ylabel("ρ"); ax.legend(); ax.grid(alpha=0.3)
    ax.set_title(f"{test}{' (cons.)' if cons else ''}, N={N}, CFL={cfl}")
    for _, row in tpl.iterrows():
        axb.axvspan(row["x"], row["x"] + dx, color=COL[int(row["tmpl_left"])], alpha=0.9)
    axb.set_yticks([]); axb.set_xlabel("x")
    axb.set_title("выбранный шаблон W^L (S0/S1/S2)", fontsize=9)
    out = OUT_ENO / part / "plots" / f"{test}_strip.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ---------------------------------------------------------------- 2. порядок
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
    out = OUT_ENO / part / "order.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    df_o = pd.DataFrame(rows)
    df_o.to_csv(out, index=False)
    mean = df_o.groupby("test")["order"].mean().round(2).to_dict() if len(df_o) else {}
    print(f"  [ok] {out}  (средний порядок: {mean})")
    return out

# ---------------------------------------------------------------- 3. Sod ENO vs ГКР
def plot_sod(N=200, cfl=0.4):
    part = "part3_sod"; test = "toro1"   # <-- здесь реально toro1 (Sod из 15a)
    ep = exact_csv(part, test)
    if not ep.exists():
        print("  [пропуск] нет exact.csv для sod"); return
    ex = pd.read_csv(ep)
    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    for ax, var in zip(axes, ["rho", "u", "p"]):
        for scheme, sty, lab in [("eno3", "r-", "ENO-3"),
                                 ("godunov_kolgan_rodionov", "b--", "ГКР")]:
            sp = solution_csv(part, test, scheme, N, cfl)
            if sp.exists():
                d = pd.read_csv(sp)
                ax.plot(d["x"], d[var], sty, lw=1.4, label=lab)
        ax.plot(ex["x"], ex[var], "k:", lw=1.0, label="точное")
        ax.set_ylabel(var); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    axes[-1].set_xlabel("x")
    fig.suptitle(f"Sod (toro1), N={N}: ENO-3 vs ГКР")
    out = OUT_ENO / part / "plots" / "sod_comparison.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ---------------------------------------------------------------- 4. погрешность–время
def plot_time():
    df = pd.read_csv(metrics_csv("part3_time"))
    # имена тестов в part3_time — с суффиксом _lec (кроме smooth_entropy)
    tests = ["smooth_entropy", "toro1_lec"]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    any_plot = False
    for ax, test in zip(axes, tests):
        sub = df[df["test"] == test]
        if sub.empty:
            ax.set_visible(False); continue
        for scheme, col, mk in [("eno3", "r", "o"),
                                ("godunov_kolgan_rodionov", "b", "s")]:
            g = sub[sub["scheme"] == scheme].sort_values("N")
            if g.empty: continue
            ax.plot(g["time_s"], g["l1"], f"{col}{mk}-", label=scheme)
            for _, r in g.iterrows():
                ax.annotate(f"N={int(r['N'])}", (r["time_s"], r["l1"]), fontsize=7)
            any_plot = True
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("время счёта, с"); ax.set_ylabel("‖e‖₁")
        ax.set_title(test); ax.legend(); ax.grid(alpha=0.3, which="both")
    if not any_plot:
        print("  [пропуск] нет данных для plot_time"); plt.close(); return
    out = OUT_ENO / "part3_time" / "plots" / "error_vs_time.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(out, dpi=150); plt.close()
    print(f"  [ok] {out}")

# ---------------------------------------------------------------- 5. стоимость шага
def cost_table(N=200):
    df = pd.read_csv(metrics_csv("part3_time"))
    test = "toro1_lec"   # <-- ENO-задачи используют _lec
    print(f"\nСтоимость шага (N={N}, {test}):")
    hdr = f"{'схема':<28}{'dt,с':>11}{'реконстр.':>12}{'риман':>11}{'доля рек.':>11}"
    print(hdr); print("-" * len(hdr))
    for scheme in ENO_SCHEMES:
        row = df[(df["scheme"] == scheme) & (df["test"] == test) & (df["N"] == N)]
        if row.empty: continue
        r = row.iloc[0]
        dt = r["time_s"] / r["steps"]
        rec = r["recon_time"] / r["steps"]
        rim = r["riemann_time"] / r["steps"]
        frac = rec / dt if dt > 0 else 0
        print(f"{scheme:<28}{dt:>11.2e}{rec:>12.2e}{rim:>11.2e}{frac:>10.1%}")
    eno = df[(df["scheme"] == "eno3") & (df["test"] == test) & (df["N"] == N)]
    gkr = df[(df["scheme"] == "godunov_kolgan_rodionov") & (df["test"] == test) & (df["N"] == N)]
    if not eno.empty and not gkr.empty:
        ratio = (eno.iloc[0]["time_s"] / eno.iloc[0]["steps"]) / \
                (gkr.iloc[0]["time_s"] / gkr.iloc[0]["steps"])
        print(f"\nШаг ENO-3 дороже шага ГКР в {ratio:.1f} раз (N={N}, {test})")

# ---------------------------------------------------------------- 6. контроль цифр
LIMITS = {"toro1_lec": 0.0086, "toro2_lec": 0.018, "toro3_lec": 0.16,
          "toro4_lec": 0.5, "toro5_lec": 0.06}

def check_limits():
    df = pd.read_csv(metrics_csv("part2_toro"))
    print("\nКонтроль L1 при N=100 (char):")
    for t, lim in LIMITS.items():
        row = df[(df["test"] == t) & (df["N"] == 100)]
        if row.empty: continue
        l1 = row.iloc[0]["l1"]
        print(f"  {t}: l1={l1:.4f}  лимит={lim}  {'PASS' if l1 <= lim else 'FAIL'}")

def smooth_order_table():
    part = "part1_smooth"
    df = pd.read_csv(metrics_csv(part)).sort_values("N")
    print(f"\n{'N':>6} {'||e||_1':>12} {'порядок':>10}")
    print("-" * 30)
    prev_e = None
    for _, r in df.iterrows():
        n, e = int(r["N"]), r["l1"]
        if prev_e is not None and prev_e > 0 and e > 0:
            print(f"{n:>6} {e:>12.4e} {np.log2(prev_e/e):>10.3f}")
        else:
            print(f"{n:>6} {e:>12.4e}")
        prev_e = e

def check_smooth_limits():
    df = pd.read_csv(metrics_csv("part1_smooth"))
    print("\nКонтроль smooth:")
    e80 = df[df["N"] == 80]["l1"].values
    e160 = df[df["N"] == 160]["l1"].values
    if len(e80) and len(e160) and e80[0] > 0 and e160[0] > 0:
        p = np.log2(e80[0] / e160[0])
        print(f"  порядок 80→160: {p:.3f}  (≥ 2.7)  {'PASS' if p >= 2.7 else 'FAIL'}")
    if len(e160):
        print(f"  ||e||_1 при N=160: {e160[0]:.3e}  (≤ 1e-5)  "
              f"{'PASS' if e160[0] <= 1e-5 else 'FAIL'}")

def main():
    print("=" * 70); print("ENO-3: полный цикл"); print("=" * 70)
    for cfg in CONFIGS:
        if not run_calc(cfg):
            print(f"[ошибка] прогон {cfg} не выполнен"); return 1

    print("\n=== 0. Smooth: порядок ===")
    smooth_order_table(); check_smooth_limits()

    print("\n=== 1. Полоса шаблонов (char, N=100) ===")
    for t in ENO_TORO_TESTS: plot_toro_strip("part2_toro", t, 100, 0.4)
    print("\n=== 1b. Полоса шаблонов (conservative, toro3/4) ===")
    for t in ["toro3_lec", "toro4_lec"]:
        plot_toro_strip("part2_toro_cons", t, 100, 0.4, cons=True)

    print("\n=== 2. Порядок ===")
    compute_order("part2_toro"); compute_order("part2_toro_cons")

    print("\n=== 3. Sod ENO vs ГКР ===")
    plot_sod()

    print("\n=== 4. Погрешность–время ===")
    plot_time()

    print("\n=== 5. Стоимость шага ===")
    cost_table()

    print("\n=== 6. Контроль цифр ===")
    check_limits()

    print(f"\nГотово. Всё в {OUT_ENO}/")
    return 0

if __name__ == "__main__":
    sys.exit(main())