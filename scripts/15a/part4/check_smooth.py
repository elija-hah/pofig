#!/usr/bin/env python3
"""
Часть 4.2.1: проверка постоянства u и p в численном решении гладкого теста.

Читает solution.csv при N=400 для всех схем и CFL, вычисляет:
  - max|u - 1|
  - max|p - 1|
  - max|ρ - ρ_exact| (для справки)
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import pandas as pd
import numpy as np
from common import (ROOT, flat_solution, SCHEMES, SCHEME_LABELS,
                    flat_metrics)


def main():
    print("=" * 70)
    print("4.2.1: проверка постоянства u и p (N=400)")
    print("=" * 70)
    print()
    
    N = 400
    test = "smooth_entropy"
    
    # Берём CFL из metrics.csv
    metrics_csv = flat_metrics("part4_smooth")
    if not metrics_csv.exists():
        print(f"[ошибка] нет {metrics_csv}. Запустите run_smooth.py")
        return 1
    
    df_metrics = pd.read_csv(metrics_csv)
    
    rows = []
    for scheme in SCHEMES:
        sub = df_metrics[(df_metrics["scheme"] == scheme) & (df_metrics["N"] == N)]
        cfls = sorted(sub["CFL"].unique())
        
        for cfl in cfls:
            sol_file = flat_solution("part4_smooth", test, scheme, N, cfl)
            if not sol_file.exists():
                print(f"  [пропуск] нет {sol_file}")
                continue
            
            df = pd.read_csv(sol_file)
            u_err = np.max(np.abs(df["u"].values - 1.0))
            p_err = np.max(np.abs(df["p"].values - 1.0))
            rho_exact = 1.0 + 0.2 * np.sin(2 * np.pi * df["x"].values)
            rho_err = np.max(np.abs(df["rho"].values - rho_exact))
            
            rows.append({
                "scheme": scheme,
                "CFL": cfl,
                "max|u-1|": u_err,
                "max|p-1|": p_err,
                "max|ρ-ρ_exact|": rho_err
            })
    
    if not rows:
        print("  [ошибка] нет данных. Запустите run_smooth.py")
        return 1
    
    result = pd.DataFrame(rows)
    print(result.to_string(index=False))
    
    tables_dir = (ROOT / "output" / "15a" / "part4_smooth" / "tables")
    tables_dir.mkdir(parents=True, exist_ok=True)
    result.to_csv(tables_dir / "check_smooth_N400.csv", index=False)
    print(f"\n  [ok] {tables_dir / 'check_smooth_N400.csv'}")
    
    print("\nВывод:")
    if result["max|u-1|"].max() < 1e-10 and result["max|p-1|"].max() < 1e-10:
        print("  u и p постоянны с точностью ~1e-10 (решатель Римана сохраняет u,p)")
    else:
        print("  ВНИМАНИЕ: u или p не постоянны — возможна ошибка в схеме")
    
    return 0


if __name__ == "__main__":
    sys.exit(main())