import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
import sys
from pathlib import Path

plt.rcParams['figure.figsize'] = (14, 10)
plt.rcParams['font.size'] = 12
plt.rcParams['axes.grid'] = True
plt.rcParams['grid.alpha'] = 0.3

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
    "test1.json": "Тест 1: Sod (распад разрыва)",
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
                    'pos_head': float(parts[4]),
                    'pos_tail': float(parts[5])
                })
    return waves


def plot_distributions(csv_file, waves_file, output_file, test_title):
    data = pd.read_csv(csv_file)
    waves = read_waves(waves_file)
    
    x = data['x'].values
    rho = data['rho'].values
    u = data['u'].values
    p = data['p'].values
    e = data['e'].values
    a = data['a'].values
    s = data['s'].values
    
    fig, axes = plt.subplots(2, 3, figsize=(18, 12))
    fig.suptitle(f'{test_title}: Распределения величин', fontsize=16, fontweight='bold')
    
    def add_wave_lines(ax, legend_added):
        for wave in waves:
            if wave['type'] == 'shock':
                label = f'Ударная ({wave["side"]})'
                if label not in legend_added:
                    ax.axvline(x=wave['pos_head'], color='red', linestyle='--', 
                              linewidth=2, label=label, alpha=0.7)
                    legend_added.add(label)
                else:
                    ax.axvline(x=wave['pos_head'], color='red', linestyle='--', 
                              linewidth=2, alpha=0.7)
            elif wave['type'] == 'rarefaction':
                label_head = f'Разрежение голова ({wave["side"]})'
                if label_head not in legend_added:
                    ax.axvline(x=wave['pos_head'], color='blue', linestyle='--', 
                              linewidth=2, label=label_head, alpha=0.7)
                    legend_added.add(label_head)
                else:
                    ax.axvline(x=wave['pos_head'], color='blue', linestyle='--', 
                              linewidth=2, alpha=0.7)
                label_tail = f'Разрежение хвост ({wave["side"]})'
                if label_tail not in legend_added:
                    ax.axvline(x=wave['pos_tail'], color='blue', linestyle=':', 
                              linewidth=2, label=label_tail, alpha=0.7)
                    legend_added.add(label_tail)
                else:
                    ax.axvline(x=wave['pos_tail'], color='blue', linestyle=':', 
                              linewidth=2, alpha=0.7)
            elif wave['type'] == 'contact':
                label = 'Контактный разрыв'
                if label not in legend_added:
                    ax.axvline(x=wave['pos_head'], color='black', linestyle='-.', 
                              linewidth=2, label=label, alpha=0.7)
                    legend_added.add(label)
                else:
                    ax.axvline(x=wave['pos_head'], color='black', linestyle='-.', 
                              linewidth=2, alpha=0.7)
    
    plots = [
        (x, rho, axes[0, 0], 'x', 'ρ', 'Плотность', 'b-'),
        (x, u, axes[0, 1], 'x', 'u', 'Скорость', 'g-'),
        (x, p, axes[0, 2], 'x', 'p', 'Давление', 'r-'),
        (x, e, axes[1, 0], 'x', 'e', 'Удельная внутренняя энергия', 'm-'),
        (x, a, axes[1, 1], 'x', 'a', 'Скорость звука', 'c-'),
        (x, s, axes[1, 2], 'x', 's', 'Энтропийная функция s = p/ρ^γ', 'y-'),
    ]

    for xs, ys, ax, xlabel, ylabel, title, color in plots:
        ax.plot(xs, ys, color, linewidth=2)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        add_wave_lines(ax, set())
        ax.legend(loc='best')
    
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
    data_dir = OUT / "exact" / "data" / "distributions"
    plots_dir = OUT / "exact" / "plots" / "distribution"
    
    csv_file = data_dir / f"{test_name}.csv"
    waves_file = data_dir / f"{test_name}_waves.csv"
    
    if not csv_file.exists():
        print(f'  [пропуск] нет {csv_file}')
        return False
    
    plots_dir.mkdir(parents=True, exist_ok=True)
    output_file = plots_dir / f"{test_name}.png"
    
    print(f'{test_title}:')
    plot_distributions(str(csv_file), str(waves_file), str(output_file), test_title)
    return True


def main():
    if len(sys.argv) == 1:
        tests = list(TEST_NAMES.keys())
    else:
        tests = sys.argv[1:]
    
    print("=" * 60)
    print("Построение графиков распределений (точный решатель)")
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