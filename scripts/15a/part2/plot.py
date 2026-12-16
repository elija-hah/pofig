#!/usr/bin/env python3

"""Часть 2: графики сравнения трёх схем с точным решением."""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pandas as pd
import matplotlib.pyplot as plt

from common import (TORO_TESTS, SCHEMES, SCHEME_LABELS, TITLES,
                    data_dir, plots_dir, load_metrics, tout_of)

plt.rcParams["figure.figsize"] = (14, 10)
plt.rcParams["font.size"] = 12

FIELDS = [
    ("rho", "ρ", "Плотность"),
    ("u",   "u", "Скорость"),
    ("p",   "p", "Давление"),
    ("e",   "e", "Удельная внутренняя энергия"),
]

COLORS = {
    "godunov": "tab:blue",
    "godunov_kolgan": "tab:green",
    "godunov_kolgan_rodionov": "tab:red",
}
MARKERS = {
    "godunov": "o",
    "godunov_kolgan": "s",
    "godunov_kolgan_rodionov": "^",
}


def plot_comparison(test, schemes_data, exact_data, out_file, title, metrics):
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(title, fontsize=14, fontweight="bold")

    for ax, (col, ylab, ttl) in zip(axes.flat, FIELDS):
        ax.plot(exact_data["x"], exact_data[col], color="black", ls="--",
                lw=1.5, label="Точное", zorder=5)
        for scheme in SCHEMES:
            d = schemes_data.get(scheme)
            if d is None:
                continue
            ax.plot(d["x"], d[col], color=COLORS[scheme], ls="-",
                    marker=MARKERS[scheme], markersize=2, markevery=10,
                    lw=1.2, label=SCHEME_LABELS[scheme])
        ax.set_xlabel("x")
        ax.set_ylabel(ylab)
        ax.set_title(ttl)
        ax.legend(fontsize=9, loc="best")
        ax.grid(True, alpha=0.3)

    # Табличка L1 / TV+ в углу
    info = "  ".join(
        f"{SCHEME_LABELS[s]}: L1={metrics.get(s, {}).get('l1', float('nan')):.3e}"
        for s in SCHEMES if s in metrics
    )
    fig.text(0.5, 0.005, info, ha="center", fontsize=9, color="dimgray")

    plt.tight_layout(rect=[0, 0.02, 1, 1])
    plt.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [ok] {out_file}")


def process_test(test):
    d = data_dir("part2", test)
    if not d.exists():
        print(f"  [пропуск] нет данных: {d}")
        return False
    exact_csv = d / "exact.csv"
    if not exact_csv.exists():
        print(f"  [пропуск] нет точного решения: {exact_csv}")
        return False

    exact = pd.read_csv(exact_csv)
    schemes_data = {}
    for s in SCHEMES:
        f = d / f"{s}.csv"
        schemes_data[s] = pd.read_csv(f) if f.exists() else None

    metrics = load_metrics("part2", test)
    tout = tout_of(test)
    title = f"{TITLES[test]}  (N=200, CFL=0.45, t_out={tout})"

    pdir = plots_dir("part2", test)
    pdir.mkdir(parents=True, exist_ok=True)
    print(f"{test}:")
    plot_comparison(test, schemes_data, exact,
                    pdir / f"{test}_comparison.png", title, metrics)
    return True


def main():
    tests = sys.argv[1:] or TORO_TESTS
    print("=" * 60)
    print("Часть 2: построение графиков сравнения")
    print("=" * 60)
    print()
    ok = sum(process_test(t) for t in tests)
    print(f"\nПостроено: {ok}, пропущено: {len(tests) - ok}")


if __name__ == "__main__":
    main()