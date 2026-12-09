import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
import sys
from pathlib import Path

plt.rcParams['figure.figsize'] = (12, 10)
plt.rcParams['font.size'] = 12

ROOT = Path(__file__).parent.parent.parent
OUT = ROOT / "output"

TEST_NAMES = {
    "test1.json": "test1_sod",
    "test2.json": "test2_two_rarefactions",
    "test3.json": "test3_left_woodward_colella",
    "test4.json": "test4_right_woodward_colella",
    "test5.json": "test5_shock_collision",
}

TEST_TITLES = {
    "test1.json": "Тест 1: Sod",
    "test2.json": "Тест 2: Две волны разрежения",
    "test3.json": "Тест 3: Левая половина Вудворда-Колеллы",
    "test4.json": "Тест 4: Правая половина Вудворда-Колеллы",
    "test5.json": "Тест 5: Столкновение ударных волн",
}


def read_waves(waves_file):
    if not os.path.exists(waves_file):
        return []
    waves = []
    with open(waves_file, 'r') as f:
        lines = f.readlines()
        for line in lines[1:]:
            parts = line.strip().split(',')
            if len(parts) >= 6:
                waves.append({
                    'type': parts[0],
                    'side': parts[1],
                    'speed_head': float(parts[2]),
                    'speed_tail': float(parts[3]),
                    'pos_head': float(parts[4]),
                    'pos_tail': float(parts[5])
                })
    return waves


def plot_xt_diagram(xt_file, waves_file, output_file, test_title):
    data = pd.read_csv(xt_file)
    waves = read_waves(waves_file)
    
    x_unique = sorted(data['x'].unique())
    t_unique = sorted(data['t'].unique())
    nx, nt = len(x_unique), len(t_unique)
    
    X = np.zeros((nt, nx))
    T = np.zeros((nt, nx))
    RHO = np.zeros((nt, nx))
    
    for idx, row in data.iterrows():
        i = x_unique.index(row['x'])
        j = t_unique.index(row['t'])
        X[j, i] = row['x']
        T[j, i] = row['t']
        RHO[j, i] = row['rho']
    
    fig, ax = plt.subplots(figsize=(12, 10))
    im = ax.pcolormesh(X, T, RHO, shading='auto', cmap='coolwarm')
    plt.colorbar(im, ax=ax, label='ρ')
    
    t_line = np.linspace(0, t_unique[-1], 100)
    x0 = (x_unique[0] + x_unique[-1]) / 2

    for wave in waves:
        if wave['type'] == 'shock':
            x_line = x0 + wave['speed_head'] * t_line
            ax.plot(x_line, t_line, 'r-', linewidth=2.5, 
                    label=f'Ударная ({wave["side"]})')
        elif wave['type'] == 'rarefaction':
            x_head = x0 + wave['speed_head'] * t_line
            x_tail = x0 + wave['speed_tail'] * t_line
            ax.plot(x_head, t_line, 'b--', linewidth=2, 
                label=f'Разрежение голова ({wave["side"]})')
            ax.plot(x_tail, t_line, 'b:', linewidth=2, 
                label=f'Разрежение хвост ({wave["side"]})')
            for k in range(1, 6):
                alpha = k / 6.0
                speed = wave['speed_head'] + alpha * (wave['speed_tail'] - wave['speed_head'])
                x_ray = x0 + speed * t_line
                ax.plot(x_ray, t_line, 'b-', linewidth=1, alpha=0.5)
        elif wave['type'] == 'contact':
            if 'contact' not in [t.get_label() for t in ax.get_lines()]:
                x_contact = x0 + wave['speed_head'] * t_line
                ax.plot(x_contact, t_line, 'k--', linewidth=2, 
                    label='Контактный разрыв')
    
    ax.text(x_unique[0] + 0.02, t_unique[-1] * 0.1, 'W_L', 
            fontsize=14, fontweight='bold', color='white',
            bbox=dict(boxstyle='round', facecolor='black', alpha=0.7))
    ax.text(x_unique[-1] - 0.12, t_unique[-1] * 0.1, 'W_R', 
            fontsize=14, fontweight='bold', color='white',
            bbox=dict(boxstyle='round', facecolor='black', alpha=0.7))
    
    ax.set_xlabel('x', fontsize=14)
    ax.set_ylabel('t', fontsize=14)
    ax.set_title(f'Диаграмма x-t: {test_title}', fontsize=16, fontweight='bold')
    ax.legend(loc='upper right', fontsize=10)
    ax.set_xlim(x_unique[0], x_unique[-1])
    ax.set_ylim(0, t_unique[-1])
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  [ok] {output_file}')


def process_test(test_file):
    if not test_file.endswith('.json'):
        test_file += '.json'
    if test_file not in TEST_NAMES:
        print(f'  [пропуск] неизвестный тест: {test_file}')
        return False
    
    test_name = TEST_NAMES[test_file]
    test_title = TEST_TITLES[test_file]
    
    # === ИЗМЕНЁННЫЕ ПУТИ ===
    xt_dir = OUT / "exact" / "data" / "xt"
    dist_dir = OUT / "exact" / "data" / "distributions"
    plots_dir = OUT / "exact" / "plots" / "xt"
    
    xt_file = xt_dir / f"{test_name}.csv"
    waves_file = dist_dir / f"{test_name}_waves.csv"
    
    if not xt_file.exists():
        print(f'  [пропуск] нет {xt_file}')
        return False
    
    plots_dir.mkdir(parents=True, exist_ok=True)
    output_file = plots_dir / f"{test_name}.png"
    
    print(f'{test_title}:')
    plot_xt_diagram(str(xt_file), str(waves_file), str(output_file), test_title)
    return True


def main():
    if len(sys.argv) == 1:
        tests = list(TEST_NAMES.keys())
    else:
        tests = sys.argv[1:]
    
    print("=" * 60)
    print("Построение x-t диаграмм (точный решатель)")
    print("=" * 60)
    print()
    
    ok = skip = 0
    for test in tests:
        if process_test(test):
            ok += 1
        else:
            skip += 1
    
    print()
    print(f"Построено: {ok}, пропущено: {skip}")


if __name__ == '__main__':
    main()