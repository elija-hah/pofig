#!/usr/bin/env python3
"""
Часть 3, этап 2: анализ metrics.csv.
  - 3.1: таблицы «тест × CFL» при N=400 для каждой схемы.
  - 3.2: CFL_max по критерию TV+ <= 0.02*TV(rho_bar) для тестов 1-4, N=400.
  - 3.3: CFL_max по N (200/400/800) для тестов 1-4.
  - Генерация part3_plots.json (явный список runs для 3.2).
"""

import sys
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import pandas as pd
from common import (TORO_TESTS, TESTS_1_4, SCHEMES,
                    ROOT, task_cfg, flat_metrics, flat_tables_dir,
                    get_cfl_grid)

CRITERION = 0.02
N_MAIN = 400
N_GRID = [200, 400, 800]


def find_cfl_max(df, test, scheme, n):
    """CFL_max = наибольшее CFL из перебора, при котором расчёт не разрушился
    и TV+ <= 0.02*TV(rho_bar). Возвращает (cfl_max, cfl_next)."""
    sub = df[(df["test"] == test) & (df["scheme"] == scheme) & (df["N"] == n)]
    sub = sub.sort_values("CFL")

    cfl_max = None
    for _, row in sub.iterrows():
        if row["crashed"] == 1:
            continue
        tv_plus, tv_exact = row["tv_plus"], row["tv_exact"]
        if pd.notna(tv_plus) and pd.notna(tv_exact) and tv_plus <= CRITERION * tv_exact:
            cfl_max = row["CFL"]

    cfl_next = None
    if cfl_max is not None:
        cfl_grid = get_cfl_grid("part3.json")
        for c in cfl_grid:
            if c > cfl_max:
                cfl_next = c
                break
    return cfl_max, cfl_next


def make_table_31(df, scheme, n):
    sub = df[(df["scheme"] == scheme) & (df["N"] == n)].copy()
    rows = []
    cfl_grid = get_cfl_grid("part3.json")
    for test in TORO_TESTS:
        row = {"test": test}
        for cfl in cfl_grid:
            r = sub[(sub["test"] == test) & (sub["CFL"] == cfl)]
            key = f"CFL={cfl:g}"
            if r.empty:
                row[key] = "-"
                continue
            r = r.iloc[0]
            if r["crashed"] == 1:
                row[key] = f"CRASH(t={r['crash_time']:.3f},s={int(r['crash_step'])})"
            else:
                eps = r["l1"] if pd.notna(r["l1"]) else float("nan")
                tvp = r["tv_plus"] if pd.notna(r["tv_plus"]) else float("nan")
                fix = int(r["positivity_fixes"]) if pd.notna(r["positivity_fixes"]) else 0
                row[key] = f"eps={eps:.3e},TV+={tvp:.3e},fix={fix}"
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    metrics_csv = flat_metrics("part3")
    if not metrics_csv.exists():
        print(f"[ошибка] нет {metrics_csv}. Запустите run.py")
        return 1
    df = pd.read_csv(metrics_csv)
    tables_dir = flat_tables_dir("part3")
    tables_dir.mkdir(parents=True, exist_ok=True)

    # ===== 3.1 =====
    print("\n" + "=" * 70)
    print("3.1: таблицы «тест × CFL» (N=400)")
    print("=" * 70)
    for scheme in SCHEMES:
        make_table_31(df, scheme, N_MAIN).to_csv(
            tables_dir / f"3.1_{scheme}_N{N_MAIN}.csv", index=False)
        print(f"  [ok] 3.1_{scheme}_N{N_MAIN}.csv")

    # ===== 3.2 =====
    print("\n" + "=" * 70)
    print("3.2: CFL_max (N=400, тесты 1-4)")
    print("=" * 70)
    cflmax_rows, runs = [], []
    for scheme in SCHEMES:
        print(f"\n  {scheme}:")
        for test in TESTS_1_4:
            cfl_max, cfl_next = find_cfl_max(df, test, scheme, N_MAIN)
            print(f"    {test}: CFL_max={cfl_max}, next={cfl_next}")
            cflmax_rows.append({"scheme": scheme, "test": test, "N": N_MAIN,
                                "CFL_max": cfl_max, "CFL_next": cfl_next})
            if cfl_max is not None:
                runs.append({"test": test, "scheme": scheme, "N": N_MAIN,
                             "CFL": cfl_max, "snapshot_every": 0})
            if cfl_next is not None:
                runs.append({"test": test, "scheme": scheme, "N": N_MAIN,
                             "CFL": cfl_next, "snapshot_every": 0})
        sub = df[(df["test"] == "toro5") & (df["scheme"] == scheme) & (df["N"] == N_MAIN)]
        crashed = sub[sub["crashed"] == 1]["CFL"].tolist()
        print(f"    toro5: разрушения при CFL={crashed}")
    pd.DataFrame(cflmax_rows).to_csv(tables_dir / "3.2_cflmax_N400.csv", index=False)

    # ===== 3.3 =====
    print("\n" + "=" * 70)
    print("3.3: CFL_max по N (тесты 1-4)")
    print("=" * 70)
    by_n = []
    for scheme in SCHEMES:
        for test in TESTS_1_4:
            row = {"scheme": scheme, "test": test}
            for n in N_GRID:
                row[f"N={n}"] = find_cfl_max(df, test, scheme, n)[0]
            by_n.append(row)
            print(f"  {scheme} {test}: " +
                  "  ".join(f"N={n}:{row[f'N={n}']}" for n in N_GRID))
    pd.DataFrame(by_n).to_csv(tables_dir / "3.3_cflmax_by_N.csv", index=False)

    # ===== part3_plots.json =====
    plot_cfg = {
        "task": "part3_plots",
        "description": "Решения при CFL_max и CFL_next для графиков 3.2",
        "output_mode": "flat_csv",
        "output_dir": "output/15a/part3",
        "metrics_csv": "metrics_plots.csv",
        "runs": runs,
        "save_solutions": "all",
        "save_exact": True,
        "exact_quadrature": 16,
    }
    out_cfg = task_cfg("part3_plots.json")
    out_cfg.write_text(json.dumps(plot_cfg, indent=2))
    print(f"\n  Сгенерирован {out_cfg.name} ({len(runs)} прогонов)")
    return 0


if __name__ == "__main__":
    sys.exit(main())