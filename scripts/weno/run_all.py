#!/usr/bin/env python3
"""WENO-5: полный цикл — расчёты, CHECK, контроль цифр."""
import sys, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import (EXE_TASK, OUT_WENO, task_cfg, metrics_csv, solution_csv,
                    weights_csv, exact_csv, WENO_SCHEMES, WENO_TORO_TESTS, cfl_str)
import plot_all as PA

plt.rcParams["figure.figsize"] = (10, 6)
plt.rcParams["font.size"] = 11

CONFIGS = ["part1_smooth_dx53.json", "part1_smooth_cfl.json", "part2_toro.json",
           "part3_compare.json", "part3_time.json"]

def run_calc(cfg_name):
    cfg = task_cfg(cfg_name)
    if not cfg.exists():
        print(f"[ошибка] нет конфига {cfg}"); return False
    if not EXE_TASK.exists():
        print(f"[ошибка] нет {EXE_TASK} — соберите проект"); return False
    print(f"\n>>> run_task {cfg_name}")
    return subprocess.run([str(EXE_TASK), str(cfg)],
                          cwd=str(EXE_TASK.parent.parent)).returncode == 0

# ============================================================================
# CHECK: WENO5_WEIGHTS (упрощённая проверка на гладкой зоне торo1)
# ============================================================================
def check_weno5_weights():
    """Проверяет, что в гладкой зоне веса близки к линейным (0.1, 0.6, 0.3)."""
    part = "part2_toro"; test = "toro1_lec"; scheme = "weno5"; N = 100; cfl = 0.4
    wp = weights_csv(part, test, scheme, N, cfl)
    if not wp.exists():
        print(f"  [пропуск] нет {wp}"); return
    df = pd.read_csv(wp)
    # В гладкой зоне (x < 0.2, где ρ=1, u=0.75, p=1) веса должны быть близки к (0.1, 0.6, 0.3)
    smooth = df[df["x"] < 0.2]
    if smooth.empty:
        print("  [пропуск] нет гладкой зоны"); return
    w0_mean = smooth["w0"].mean()
    w1_mean = smooth["w1"].mean()
    w2_mean = smooth["w2"].mean()
    ok = (abs(w0_mean - 0.1) < 0.05 and abs(w1_mean - 0.6) < 0.05 and abs(w2_mean - 0.3) < 0.05)
    print(f"  [CHECK: WENO5_WEIGHTS] w0={w0_mean:.3f}, w1={w1_mean:.3f}, w2={w2_mean:.3f}  {'PASS' if ok else 'FAIL'}")

# ============================================================================
# Контроль цифр
# ============================================================================
SMOOTH_LIMITS = {"l1_160": 5e-8, "order": 4.5}
TORO_LIMITS = {"toro1_lec": 0.0074, "toro2_lec": 0.015, "toro3_lec": 0.14,
               "toro4_lec": 0.42, "toro5_lec": 0.048}

def check_smooth_limits():
    part = "part1_smooth_dx53"
    df = pd.read_csv(metrics_csv(part)).sort_values("N")
    print(f"\nКонтроль smooth (dt ~ dx^5/3):")
    e160 = df[df["N"] == 160]["l1"].values
    if len(e160):
        print(f"  ||e||_1 при N=160: {e160[0]:.3e}  (≤ {SMOOTH_LIMITS['l1_160']:.1e})  "
              f"{'PASS' if e160[0] <= SMOOTH_LIMITS['l1_160'] else 'FAIL'}")
    # Порядок
    e80 = df[df["N"] == 80]["l1"].values
    if len(e80) and len(e160) and e80[0] > 0 and e160[0] > 0:
        p = np.log2(e80[0] / e160[0])
        print(f"  порядок 80→160: {p:.3f}  (≥ {SMOOTH_LIMITS['order']})  {'PASS' if p >= SMOOTH_LIMITS['order'] else 'FAIL'}")

def check_toro_limits():
    df = pd.read_csv(metrics_csv("part2_toro"))
    print(f"\nКонтроль L1 при N=100 (WENO-5):")
    for t, lim in TORO_LIMITS.items():
        row = df[(df["test"] == t) & (df["N"] == 100)]
        if row.empty: continue
        l1 = row.iloc[0]["l1"]
        print(f"  {t}: l1={l1:.4f}  лимит={lim}  {'PASS' if l1 <= lim else 'FAIL'}")

# ============================================================================
# Таблица §22.11 (ENO vs WENO при N=800)
# ============================================================================
def table_22_11():
    eno_df = pd.read_csv(metrics_csv("part2_toro", name="../../eno/part2_toro/metrics.csv"))
    weno_df = pd.read_csv(metrics_csv("part2_toro"))
    print(f"\nТаблица §22.11 (N=800):")
    print(f"{'тест':<12} {'ENO l1':>10} {'WENO l1':>10} {'ENO пор.':>10} {'WENO пор.':>10}")
    print("-" * 55)
    for t in WENO_TORO_TESTS:
        eno_row = eno_df[(eno_df["test"] == t) & (eno_df["N"] == 800)]
        weno_row = weno_df[(weno_df["test"] == t) & (weno_df["N"] == 800)]
        if eno_row.empty or weno_row.empty: continue
        eno_l1 = eno_row.iloc[0]["l1"]
        weno_l1 = weno_row.iloc[0]["l1"]
        # Средний порядок (упрощённо: 400→800)
        eno_400 = eno_df[(eno_df["test"] == t) & (eno_df["N"] == 400)]
        weno_400 = weno_df[(weno_df["test"] == t) & (weno_df["N"] == 400)]
        eno_order = np.log2(eno_400.iloc[0]["l1"] / eno_l1) if not eno_400.empty else 0
        weno_order = np.log2(weno_400.iloc[0]["l1"] / weno_l1) if not weno_400.empty else 0
        print(f"{t:<12} {eno_l1:>10.3e} {weno_l1:>10.3e} {eno_order:>10.2f} {weno_order:>10.2f}")

def main():
    print("=" * 70); print("WENO-5: полный цикл"); print("=" * 70)
    for cfg in CONFIGS:
        if not run_calc(cfg):
            print(f"[ошибка] прогон {cfg} не выполнен"); return 1

    print("\n=== CHECK: WENO5_WEIGHTS ===")
    check_weno5_weights()

    print("\n=== Контроль smooth (dt ~ dx^5/3) ===")
    check_smooth_limits()

    print("\n=== Контроль торo1-5 ===")
    check_toro_limits()

    print("\n=== Таблица §22.11 ===")
    table_22_11()
    print("\n=== Графики ===")
    for t in WENO_TORO_TESTS:
        PA.plot_toro_with_weights(t, N=100)
    PA.compute_order("part1_smooth_dx53")
    PA.compute_order("part2_toro")
    PA.plot_compare()
    PA.plot_time()
    PA.cost_table()

    print(f"\nГотово. Всё в {OUT_WENO}/")
    return 0

if __name__ == "__main__":
    sys.exit(main())