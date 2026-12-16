#!/usr/bin/env python3
"""
Часть 4: графики ε_N(N) в лог-масштабе и p_N(N).

Для part4_toro:
  - Для каждой схемы: график ε_N(N), линии = тесты, стили = CFL
  - Эталонные линии наклона -1 и -2
  - Отдельный график p_N(N)

Для part4_smooth:
  - Для каждой схемы: график ε_N(N), линии = CFL
  - Эталонные линии наклона -1 и -2
  - Отдельный график p_N(N)
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

from common import (ROOT, flat_metrics, flat_tables_dir, base_dir,
                    SCHEMES, SCHEME_LABELS, TORO_TESTS)

plt.rcParams["figure.figsize"] = (10, 7)
plt.rcParams["font.size"] = 12


def plot_eps_N_toro(df, scheme, out_file):
    """График ε_N(N) для разрывных тестов: линии = тесты, маркеры = CFL."""
    fig, ax = plt.subplots(figsize=(10, 7))
    
    sub = df[df["scheme"] == scheme]
    if sub.empty:
        return
    
    cfls = sorted(sub["CFL"].unique())
    tests = [t for t in TORO_TESTS if t in sub["test"].values]
    
    colors = plt.cm.tab10(np.linspace(0, 1, len(tests)))
    markers = ['o', 's', '^', 'D', 'v']
    
    for i, test in enumerate(tests):
        for j, cfl in enumerate(cfls):
            grp = sub[(sub["test"] == test) & (sub["CFL"] == cfl)]
            if grp.empty:
                continue
            ns = grp["N"].values
            eps = grp["l1"].values
            valid = ~np.isnan(eps) & (eps > 0)
            if not valid.any():
                continue
            
            label = f"{test}, CFL={cfl}"
            ax.loglog(ns[valid], eps[valid], color=colors[i],
                     marker=markers[j % len(markers)], linestyle='-',
                     markersize=6, label=label)
    
    # Эталонные линии
    n_ref = np.array([100, 1600])
    eps_ref_1 = np.array([1e-1, 1e-1 * (100/1600)])
    eps_ref_2 = np.array([1e-1, 1e-1 * (100/1600)**2])
    ax.loglog(n_ref, eps_ref_1, 'k--', lw=1.5, label='1-й порядок', alpha=0.5)
    ax.loglog(n_ref, eps_ref_2, 'k:', lw=1.5, label='2-й порядок', alpha=0.5)
    
    ax.set_xlabel("N", fontsize=13)
    ax.set_ylabel("ε_N", fontsize=13)
    ax.set_title(f"4.1: {SCHEME_LABELS[scheme]}, разрывные тесты", fontsize=14, fontweight="bold")
    ax.legend(loc="best", fontsize=8)
    ax.grid(True, alpha=0.3, which="both")
    
    plt.tight_layout()
    plt.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [ok] {out_file}")


def plot_eps_N_smooth(df, scheme, out_file):
    """График ε_N(N) для гладкого теста: линии = CFL."""
    fig, ax = plt.subplots(figsize=(10, 7))
    
    sub = df[df["scheme"] == scheme]
    if sub.empty:
        return
    
    cfls = sorted(sub["CFL"].unique())
    colors = plt.cm.tab10(np.linspace(0, 1, len(cfls)))
    markers = ['o', 's', '^']
    
    for j, cfl in enumerate(cfls):
        grp = sub[sub["CFL"] == cfl]
        if grp.empty:
            continue
        ns = grp["N"].values
        eps = grp["l1"].values
        valid = ~np.isnan(eps) & (eps > 0)
        if not valid.any():
            continue
        
        ax.loglog(ns[valid], eps[valid], color=colors[j],
                 marker=markers[j % len(markers)], linestyle='-',
                 markersize=6, label=f"CFL={cfl}")
    
    n_ref = np.array([25, 1600])
    eps_ref_1 = np.array([1e-1, 1e-1 * (25/1600)])
    eps_ref_2 = np.array([1e-1, 1e-1 * (25/1600)**2])
    ax.loglog(n_ref, eps_ref_1, 'k--', lw=1.5, label='1-й порядок', alpha=0.5)
    ax.loglog(n_ref, eps_ref_2, 'k:', lw=1.5, label='2-й порядок', alpha=0.5)
    
    ax.set_xlabel("N", fontsize=13)
    ax.set_ylabel("ε_N", fontsize=13)
    ax.set_title(f"4.2: {SCHEME_LABELS[scheme]}, гладкий тест", fontsize=14, fontweight="bold")
    ax.legend(loc="best", fontsize=10)
    ax.grid(True, alpha=0.3, which="both")
    
    plt.tight_layout()
    plt.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [ok] {out_file}")


def plot_pN(pN_df, scheme, group_key, title, out_file, is_smooth=False):
    """График p_N(N)."""
    fig, ax = plt.subplots(figsize=(10, 6))
    
    sub = pN_df[pN_df["scheme"] == scheme]
    if sub.empty:
        return
    
    if is_smooth:
        keys = sorted(sub["CFL"].unique())
        key_col = "CFL"
    else:
        keys = [t for t in TORO_TESTS if t in sub["test"].values]
        key_col = "test"
    
    colors = plt.cm.tab10(np.linspace(0, 1, len(keys)))
    
    for i, key in enumerate(keys):
        grp = sub[sub[key_col] == key]
        if grp.empty:
            continue
        
        ns = grp["N"].values
        pns = grp["p_N"].values
        valid = ~np.isnan(pns)
        
        ax.plot(ns[valid], pns[valid], color=colors[i], marker='o',
               linestyle='-', markersize=6, label=key)
    
    ax.axhline(y=1.0, color='k', ls='--', lw=1, alpha=0.5, label='p=1')
    ax.axhline(y=2.0, color='k', ls=':', lw=1, alpha=0.5, label='p=2')
    ax.set_xlabel("N", fontsize=13)
    ax.set_ylabel("p_N", fontsize=13)
    ax.set_title(title, fontsize=14, fontweight="bold")
    ax.legend(loc="best", fontsize=9)
    ax.grid(True, alpha=0.3)
    ax.set_ylim(0, 3)
    
    plt.tight_layout()
    plt.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [ok] {out_file}")


def main():
    # ===== part4_toro =====
    print("\n" + "=" * 70)
    print("4.1: графики порядка точности на разрывных тестах")
    print("=" * 70)
    
    metrics_toro = flat_metrics("part4_toro")
    if not metrics_toro.exists():
        print(f"[ошибка] нет {metrics_toro}. Запустите run_toro.py")
        return 1
    
    df_toro = pd.read_csv(metrics_toro)
    pN_toro = pd.read_csv(flat_tables_dir("part4_toro") / "pN_toro.csv")
    
    plots_dir = base_dir("part4_toro") / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)
    
    for scheme in SCHEMES:
        plot_eps_N_toro(df_toro, scheme, plots_dir / f"eps_{scheme}.png")
        plot_pN(pN_toro, scheme, None,
               f"4.1: p_N, {SCHEME_LABELS[scheme]}",
               plots_dir / f"pN_{scheme}.png", is_smooth=False)
    
    # ===== part4_smooth =====
    print("\n" + "=" * 70)
    print("4.2: графики порядка точности на гладком тесте")
    print("=" * 70)
    
    metrics_smooth = flat_metrics("part4_smooth")
    if not metrics_smooth.exists():
        print(f"[ошибка] нет {metrics_smooth}. Запустите run_smooth.py")
        return 1
    
    df_smooth = pd.read_csv(metrics_smooth)
    pN_smooth = pd.read_csv(flat_tables_dir("part4_smooth") / "pN_smooth.csv")
    
    plots_dir_smooth = base_dir("part4_smooth") / "plots"
    plots_dir_smooth.mkdir(parents=True, exist_ok=True)
    
    for scheme in SCHEMES:
        plot_eps_N_smooth(df_smooth, scheme, plots_dir_smooth / f"eps_{scheme}.png")
        plot_pN(pN_smooth, scheme, None,
               f"4.2: p_N, {SCHEME_LABELS[scheme]}",
               plots_dir_smooth / f"pN_{scheme}.png", is_smooth=True)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())