#!/usr/bin/env python3
"""
Часть 4: вычисление наблюдаемого порядка точности p_N.

Для разрывных тестов (part4_toro):
  - Группировка по (test, scheme, CFL)
  - Для каждой группы: сортировка по N, p_N = log2(ε_N / ε_2N) для соседних пар
  - Вывод: tables/pN_toro.csv

Для гладкого теста (part4_smooth):
  - Группировка по (scheme, CFL)
  - p_N = log2(ε_N / ε_2N)
  - Дополнительно: ε по CFL при фикс. N (вопрос 4.2.3)
  - Вывод: tables/pN_smooth.csv, tables/eps_vs_cfl.csv
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import math
import pandas as pd
from common import (ROOT, flat_metrics, flat_tables_dir, SCHEMES)


def compute_pN(df, group_cols, n_col="N", eps_col="l1"):
    """Вычисляет p_N для группировки по group_cols.
    Возвращает DataFrame с колонками: group_cols + ['N', 'p_N'].
    """
    rows = []
    for keys, grp in df.groupby(group_cols):
        grp = grp.sort_values(n_col)
        ns = grp[n_col].values
        eps = grp[eps_col].values
        
        for i in range(len(ns) - 1):
            if ns[i+1] == 2 * ns[i]:  # только пары (N, 2N)
                if eps[i] > 0 and eps[i+1] > 0:
                    p = math.log2(eps[i] / eps[i+1])
                else:
                    p = float('nan')
                row = dict(zip(group_cols, keys))
                row['N'] = ns[i]
                row['p_N'] = p
                rows.append(row)
    return pd.DataFrame(rows)


def main():
    # ===== part4_toro =====
    print("\n" + "=" * 70)
    print("4.1: наблюдаемый порядок на разрывных тестах")
    print("=" * 70)
    
    metrics_toro = flat_metrics("part4_toro")
    if not metrics_toro.exists():
        print(f"[ошибка] нет {metrics_toro}. Запустите run_toro.py")
        return 1
    
    df_toro = pd.read_csv(metrics_toro)
    pN_toro = compute_pN(df_toro, ["test", "scheme", "CFL"])
    
    tables_dir = flat_tables_dir("part4_toro")
    tables_dir.mkdir(parents=True, exist_ok=True)
    pN_toro.to_csv(tables_dir / "pN_toro.csv", index=False)
    print(f"  [ok] pN_toro.csv ({len(pN_toro)} строк)")
    
    print("\nСредний p_N по схемам:")
    for scheme in SCHEMES:
        sub = pN_toro[pN_toro["scheme"] == scheme]
        if not sub.empty:
            avg = sub["p_N"].mean()
            print(f"  {scheme}: {avg:.2f}")
    
    # ===== part4_smooth =====
    print("\n" + "=" * 70)
    print("4.2: наблюдаемый порядок на гладком тесте")
    print("=" * 70)
    
    metrics_smooth = flat_metrics("part4_smooth")
    if not metrics_smooth.exists():
        print(f"[ошибка] нет {metrics_smooth}. Запустите run_smooth.py")
        return 1
    
    df_smooth = pd.read_csv(metrics_smooth)
    pN_smooth = compute_pN(df_smooth, ["scheme", "CFL"])
    
    tables_dir_smooth = flat_tables_dir("part4_smooth")
    tables_dir_smooth.mkdir(parents=True, exist_ok=True)
    pN_smooth.to_csv(tables_dir_smooth / "pN_smooth.csv", index=False)
    print(f"  [ok] pN_smooth.csv ({len(pN_smooth)} строк)")
    
    # Вопрос 4.2.3: ε по CFL при фикс. N
    print("\nВопрос 4.2.3: ε ГК при фикс. N, разный CFL")
    eps_vs_cfl = []
    for n in [100, 200, 400, 800]:
        sub_n = df_smooth[(df_smooth["scheme"] == "godunov_kolgan") & (df_smooth["N"] == n)]
        for _, row in sub_n.iterrows():
            eps_vs_cfl.append({"N": n, "CFL": row["CFL"], "eps": row["l1"]})
    pd.DataFrame(eps_vs_cfl).to_csv(tables_dir_smooth / "eps_vs_cfl.csv", index=False)
    print(f"  [ok] eps_vs_cfl.csv")
    
    print("\nСредний p_N по схемам:")
    for scheme in SCHEMES:
        sub = pN_smooth[pN_smooth["scheme"] == scheme]
        if not sub.empty:
            avg = sub["p_N"].mean()
            print(f"  {scheme}: {avg:.2f}")
    
    return 0


if __name__ == "__main__":
    sys.exit(main())