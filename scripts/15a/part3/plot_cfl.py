#!/usr/bin/env python3
"""Часть 3, этап 3: расчёт решений при CFL_max/CFL_next (run_task part3_plots) + графики 3.2."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import subprocess
import pandas as pd
import matplotlib.pyplot as plt

from common import (EXE_TASK, ROOT, task_cfg, TESTS_1_4, SCHEMES, TITLES,
                    SCHEME_LABELS, flat_exact, flat_solution, flat_tables_dir,
                    base_dir)

plt.rcParams["figure.figsize"] = (12, 6)
plt.rcParams["font.size"] = 12
N_MAIN = 400


def run_plot_task():
    cfg = task_cfg("part3_plots.json")
    if not cfg.exists():
        print(f"[ошибка] нет {cfg}. Запустите find_cflmax.py")
        return False
    return subprocess.run([str(EXE_TASK), str(cfg)], cwd=str(ROOT)).returncode == 0


def plot_one(test, scheme, cfl_max, cfl_next, out_file):
    fig, ax = plt.subplots(figsize=(12, 6))

    ex = flat_exact("part3", test)
    if ex.exists():
        e = pd.read_csv(ex)
        ax.plot(e["x"], e["rho"], "k-", lw=2.5, label="Точное", zorder=10)
    else:
        print(f"    [внимание] нет {ex}")

    sm = flat_solution("part3", test, scheme, N_MAIN, cfl_max)
    if sm.exists():
        d = pd.read_csv(sm)
        ax.plot(d["x"], d["rho"], "b-", lw=1.5, marker="o", ms=2, markevery=20,
                label=f"CFL={cfl_max:.2f} (CFL_max)")
    else:
        print(f"    [внимание] нет {sm}")

    if cfl_next is not None:
        sn = flat_solution("part3", test, scheme, N_MAIN, cfl_next)
        if sn.exists():
            d = pd.read_csv(sn)
            ax.plot(d["x"], d["rho"], "r--", lw=1.5, marker="s", ms=2, markevery=20,
                    label=f"CFL={cfl_next:.2f}")
        else:
            print(f"    [внимание] нет {sn}")

    ax.set_xlabel("x"); ax.set_ylabel("ρ")
    nxt = f"{cfl_next:.2f}" if cfl_next is not None else "нет"
    ax.set_title(f"{TITLES[test]}, {SCHEME_LABELS[scheme]}, N={N_MAIN}\n"
                 f"CFL_max={cfl_max:.2f}, next={nxt}", fontsize=13, fontweight="bold")
    ax.legend(loc="best"); ax.grid(True, alpha=0.3)
    plt.tight_layout(); plt.savefig(out_file, dpi=150, bbox_inches="tight"); plt.close()
    print(f"  [ok] {out_file}")


def main():
    print(">>> Расчёт решений при CFL_max / CFL_next")
    if not run_plot_task():
        return 1
    print()

    cflmax_csv = flat_tables_dir("part3") / "3.2_cflmax_N400.csv"
    if not cflmax_csv.exists():
        print(f"[ошибка] нет {cflmax_csv}. Запустите find_cflmax.py")
        return 1
    cm = pd.read_csv(cflmax_csv)

    plots_dir = base_dir("part3") / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    print(">>> Графики 3.2")
    for scheme in SCHEMES:
        for test in TESTS_1_4:
            row = cm[(cm["scheme"] == scheme) & (cm["test"] == test)]
            if row.empty:
                continue
            cfl_max = row.iloc[0]["CFL_max"]
            cfl_next = row.iloc[0]["CFL_next"]
            if pd.isna(cfl_max):
                print(f"  {test}/{scheme}: CFL_max не найден — пропуск")
                continue
            cfl_next = None if pd.isna(cfl_next) else float(cfl_next)
            plot_one(test, scheme, float(cfl_max), cfl_next,
                     plots_dir / f"{test}_{scheme}_N{N_MAIN}.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())