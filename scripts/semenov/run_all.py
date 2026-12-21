#!/usr/bin/env python3
"""Семёнов: полный цикл — расчёты + CHECK + контроль цифр + графики."""
import sys, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import plot_all as PA
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import (EXE_TASK, OUT_SEMENOV, task_cfg, metrics_csv,
                    SEMENOV_MODES)

plt.rcParams["figure.figsize"] = (10, 6)
plt.rcParams["font.size"] = 11

CONFIGS = ["part1_recon_sin.json", "part2_adv.json", "part3_gas.json"]

def run_calc(cfg_name):
    cfg = task_cfg(cfg_name)
    if not cfg.exists():
        print(f"[ошибка] нет конфига {cfg}"); return False
    if not EXE_TASK.exists():
        print(f"[ошибка] нет {EXE_TASK} — соберите проект"); return False
    print(f"\n>>> run_task {cfg_name}")
    return subprocess.run([str(EXE_TASK), str(cfg)],
                          cwd=str(EXE_TASK.parent.parent)).returncode == 0

# Контроль §15б.11 (recon_sin N=256)
def check_recon_sin():
    df = pd.read_csv(metrics_csv("part1_recon_sin"))
    print("\nКонтроль §15б.11 (recon_sin N=256):")
    limits = {"minmod": 2.0e-4, "semenov_s0": 1.2e-2, "semenov_mm": 2.0e-4,
              "semenov_sim": 5.0e-5, "vanleer": 2.0e-4, "semenov_vl": 1.9e-3, "third": 5.0e-5}
    for mode, lim in limits.items():
        row = df[(df["recon_mode"]==mode) & (df["N"]==256)]
        if row.empty: continue
        l1 = row.iloc[0]["l1"]
        ok = l1 <= lim * 2  # допуск ×2 из-за разницы метрик
        print(f"  {mode}: l1={l1:.3e}  лимит≈{lim:.1e}  {'PASS' if ok else 'FAIL'}")

# Контроль §15б.13 (adv N=100)
def check_adv():
    df = pd.read_csv(metrics_csv("part2_adv"))
    print("\nКонтроль §15б.13 (N=100):")
    # ступенька
    for mode, lim in [("semenov_mm", 0.064), ("semenov_sim", 0.047)]:
        row = df[(df["recon_mode"]==mode) & (df["test"]=="adv_step") & (df["N"]==100)]
        if row.empty: continue
        l1 = row.iloc[0]["l1"]
        print(f"  {mode} ступенька: l1={l1:.4f}  лимит={lim}  {'PASS' if l1<=lim else 'FAIL'}")
    # гладкий
    for mode, lim in [("semenov_mm", 0.009), ("semenov_sim", 0.0057)]:
        row = df[(df["recon_mode"]==mode) & (df["test"]=="adv_sin2") & (df["N"]==100)]
        if row.empty: continue
        l1 = row.iloc[0]["l1"]
        print(f"  {mode} гладкий: l1={l1:.4f}  лимит={lim}  {'PASS' if l1<=lim else 'FAIL'}")
    # TV_growth
    for mode in SEMENOV_MODES:
        row = df[(df["recon_mode"]==mode) & (df["test"]=="adv_sin2") & (df["N"]==100)]
        if row.empty: continue
        tvg = row.iloc[0]["tv_growth"]
        ok = tvg <= 1e-10
        print(f"  {mode} TV_growth={tvg:.2e}  {'PASS' if ok else 'FAIL'}")

def main():
    print("=" * 70); print("Семёнов: полный цикл"); print("=" * 70)
    for cfg in CONFIGS:
        if not run_calc(cfg):
            print(f"[ошибка] прогон {cfg} не выполнен"); return 1

    check_recon_sin()
    check_adv()
    print(f"\nГотово. Всё в {OUT_SEMENOV}/")
    print("\n=== Таблицы и графики ===")
    PA.table_recon_sin()
    PA.table_adv()
    PA.plot_profiles()
    PA.plot_gas()
    return 0

if __name__ == "__main__":
    sys.exit(main())