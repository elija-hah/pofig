#!/usr/bin/env python3
import os, sys, json, subprocess, re, csv, math
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent.parent
EXE = ROOT / "build" / "run_schemes"
CFG = ROOT / "config"
OUT = ROOT / "output" / "data"

SCHEMES = ["godunov", "godunov_kolgan", "godunov_kolgan_rodionov"]
TESTS_TORO = [f"test{i}.json" for i in range(1, 6)]
TEST_SMOOTH = "test_smooth.json"

# Числа Куранта для разных схем (часть 4.1)
CFL_TORO = {
    "godunov": [0.45, 0.9],
    "godunov_kolgan": [0.3, 0.45],
    "godunov_kolgan_rodionov": [0.45, 0.9]
}

# Числа Куранта для гладкого теста (часть 4.2)
CFL_SMOOTH = [0.3, 0.5, 0.9]

N_VALUES_ORDER = [100, 200, 400, 800, 1600]
N_VALUES_SMOOTH = [25, 50, 100, 200, 400, 800, 1600]

def key(d, s):
    for k in d:
        if s in k: return k
    return s

def calc_l1_from_csv(csv_path, exact_func=None):
    """Вычисляет L1 ошибку из CSV файла."""
    with open(csv_path) as f:
        rows = list(csv.DictReader(f))
    
    if not rows:
        return None
    
    dx = float(rows[1]['x']) - float(rows[0]['x'])
    l1 = 0.0
    
    for row in rows:
        x = float(row['x'])
        rho_num = float(row['rho'])
        
        if exact_func:
            rho_exact = exact_func(x)
        else:
            rho_exact = float(row.get('rho_exact', rho_num))
        
        l1 += abs(rho_num - rho_exact) * dx
    
    return l1

def exact_rho_toro(test_name, x):
    """Заглушка — точное решение берётся из CSV."""
    return None

def exact_rho_smooth(x):
    """Точное решение для энтропийной волны: ρ = 1 + 0.2·sin(2πx)."""
    return 1.0 + 0.2 * math.sin(2 * math.pi * x)

def run_sim(test, scheme, cfl, n):
    """Запускает симуляцию и возвращает метрики."""
    cfg_path = CFG / test
    if not cfg_path.exists():
        return {"ok": False, "error": f"Config {test} not found"}
    
    cfg = json.load(open(cfg_path))
    cfg[key(cfg, "scheme")] = scheme
    cfg[key(cfg, "cfl")] = cfl
    cfg[key(cfg, "n_cells")] = n
    
    tmp = CFG / f"tmp_{test}"
    json.dump(cfg, open(tmp, 'w'), indent=2)
    
    try:
        r = subprocess.run([str(EXE), str(tmp)],
                          capture_output=True, text=True, timeout=120)
        out = r.stdout + r.stderr
        
        if r.returncode != 0 or 'nan' in out.lower() or 'inf' in out.lower():
            return {"ok": False}
        
        l1_out = re.search(r"Ошибка L1:\s*([\d.eE+-]+)", out)
        cm = re.search(r"Записан:\s*(.+\.csv)", out)
        
        l1 = float(l1_out.group(1)) if l1_out else None
        csv_path = cm.group(1).strip() if cm else None
        
        return {"ok": True, "l1": l1, "csv": csv_path}
    except:
        return {"ok": False}
    finally:
        if tmp.exists():
            tmp.unlink()

def compute_order(epsilons):
    """Вычисляет наблюдаемый порядок p_N = log2(ε_N / ε_{2N})."""
    orders = []
    ns = sorted(epsilons.keys())
    for i in range(len(ns) - 1):
        n1, n2 = ns[i], ns[i+1]
        if epsilons[n1] and epsilons[n2] and epsilons[n2] > 0:
            p = math.log2(epsilons[n1] / epsilons[n2])
            orders.append((n1, n2, p))
    return orders

def plot_order(title, ns, epsilons, output_file, ref_slopes=[-1, -2]):
    """Строит график ε_N(N) в логарифмическом масштабе."""
    fig, ax = plt.subplots(figsize=(10, 7))
    
    colors = {'godunov': 'blue', 'godunov_kolgan': 'red', 
              'godunov_kolgan_rodionov': 'green'}
    markers = {'godunov': 'o', 'godunov_kolgan': 's', 
               'godunov_kolgan_rodionov': '^'}
    
    for scheme, eps_dict in epsilons.items():
        ns_sorted = sorted(eps_dict.keys())
        eps_vals = [eps_dict[n] for n in ns_sorted if eps_dict[n] is not None]
        ns_vals = [n for n in ns_sorted if eps_dict[n] is not None]
        
        if eps_vals:
            ax.loglog(ns_vals, eps_vals, 
                     marker=markers.get(scheme, 'o'),
                     color=colors.get(scheme, 'black'),
                     linewidth=2, markersize=8,
                     label=scheme.replace('_', ' ').title())
    
    # Референсные прямые с наклонами -1 и -2
    n_ref = np.array(ns)
    eps_ref = epsilons.get(list(epsilons.keys())[0], {})
    if eps_ref:
        n0 = ns[0]
        eps0 = next((v for v in eps_ref.values() if v), 1e-3)
        for slope in ref_slopes:
            eps_line = eps0 * (n_ref / n0) ** slope
            ax.loglog(n_ref, eps_line, 'k--', linewidth=1, alpha=0.5,
                     label=f'Наклон {slope}')
    
    ax.set_xlabel('N', fontsize=12)
    ax.set_ylabel('ε_N', fontsize=12)
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3, which='both')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  График сохранён: {output_file}")

def part_4_1_toro_tests():
    """Часть 4.1: Тесты Торо."""
    print("\n" + "="*70)
    print("ЧАСТЬ 4.1: Тесты Торо — порядок точности")
    print("="*70)
    
    # Словарь: scheme -> cfl -> n -> epsilon
    results = {s: {c: {} for c in CFL_TORO[s]} for s in SCHEMES}
    
    for scheme in SCHEMES:
        print(f"\nСхема: {scheme}")
        for cfl in CFL_TORO[scheme]:
            print(f"  CFL = {cfl}")
            for n in N_VALUES_ORDER:
                for test in TESTS_TORO[:4]:  # Только тесты 1-4
                    m = run_sim(test, scheme, cfl, n)
                    if m["ok"] and m["l1"]:
                        if n not in results[scheme][cfl]:
                            results[scheme][cfl][n] = []
                        results[scheme][cfl][n].append(m["l1"])
                    print(f"    {test}, N={n}: L1={m['l1']:.6e}" if m["ok"] and m["l1"] else f"    {test}, N={n}: FAIL")
            
            # Усредняем по тестам
            avg_eps = {}
            for n, eps_list in results[scheme][cfl].items():
                avg_eps[n] = sum(eps_list) / len(eps_list)
            results[scheme][cfl] = avg_eps
            
            # Вычисляем порядок
            orders = compute_order(avg_eps)
            print(f"\n  Наблюдаемый порядок p_N:")
            for n1, n2, p in orders:
                print(f"    N={n1} -> N={n2}: p = {p:.2f}")
    
    # Строим графики
    plots_dir = ROOT / "output" / "plots" / "order"
    plots_dir.mkdir(parents=True, exist_ok=True)
    
    for cfl in [0.45, 0.9]:
        epsilons = {}
        for scheme in SCHEMES:
            if cfl in CFL_TORO[scheme]:
                epsilons[scheme] = results[scheme][cfl]
        
        if epsilons:
            plot_file = plots_dir / f"toro_tests_cfl{cfl}.png"
            plot_order(f"Тесты Торо, CFL={cfl}", N_VALUES_ORDER, epsilons, plot_file)

def part_4_2_smooth_test():
    """Часть 4.2: Гладкий тест (энтропийная волна)."""
    print("\n" + "="*70)
    print("ЧАСТЬ 4.2: Гладкий тест — энтропийная волна")
    print("="*70)
    
    if not (CFG / TEST_SMOOTH).exists():
        print(f"  Конфиг {TEST_SMOOTH} не найден. Создайте его сначала.")
        return
    
    results = {s: {c: {} for c in CFL_SMOOTH} for s in SCHEMES}
    
    for scheme in SCHEMES:
        print(f"\nСхема: {scheme}")
        for cfl in CFL_SMOOTH:
            print(f"  CFL = {cfl}")
            for n in N_VALUES_SMOOTH:
                m = run_sim(TEST_SMOOTH, scheme, cfl, n)
                if m["ok"] and m["l1"]:
                    results[scheme][cfl][n] = m["l1"]
                    print(f"    N={n}: L1={m['l1']:.6e}")
                else:
                    print(f"    N={n}: FAIL")
            
            orders = compute_order(results[scheme][cfl])
            print(f"\n  Наблюдаемый порядок p_N:")
            for n1, n2, p in orders:
                print(f"    N={n1} -> N={n2}: p = {p:.2f}")
    
    plots_dir = ROOT / "output" / "plots" / "order"
    plots_dir.mkdir(parents=True, exist_ok=True)
    
    for cfl in CFL_SMOOTH:
        epsilons = {s: results[s][cfl] for s in SCHEMES if results[s][cfl]}
        if epsilons:
            plot_file = plots_dir / f"smooth_test_cfl{cfl}.png"
            plot_order(f"Энтропийная волна, CFL={cfl}", N_VALUES_SMOOTH, epsilons, plot_file)

def main():
    if not EXE.exists():
        print(f"Соберите проект: cd build && cmake .. && make")
        sys.exit(1)
    
    print("Исследование порядка точности (Часть 4)")
    
    part_4_1_toro_tests()
    part_4_2_smooth_test()
    
    print("\n" + "="*70)
    print("Исследование завершено. Графики в output/plots/order/")
    print("="*70)

if __name__ == "__main__":
    main()