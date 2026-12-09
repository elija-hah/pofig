import pandas as pd
import matplotlib.pyplot as plt
import os
import sys
import re
from pathlib import Path

plt.rcParams['figure.figsize'] = (9, 7)
plt.rcParams['font.size'] = 12
plt.rcParams['axes.grid'] = True
plt.rcParams['grid.alpha'] = 0.4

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


def plot_pu(curves_file, points_file, output_file, test_title, test_num):
    curves = pd.read_csv(curves_file)
    points = pd.read_csv(points_file)
    use_log = (test_num >= 3)

    fig, ax = plt.subplots()

    styles = {
        'left': {'color': 'tab:blue', 'label_base': 'Левая волна'},
        'right': {'color': 'tab:red', 'label_base': 'Правая волна'}
    }

    for side, style in styles.items():
        u_col = 'u_left' if side == 'left' else 'u_right'
        type_col = 'left_type' if side == 'left' else 'right_type'

        shock_data = curves[curves[type_col] == 'shock']
        if not shock_data.empty:
            ax.plot(shock_data['p'], shock_data[u_col], '-', 
                    color=style['color'], linewidth=2.5,
                    label=f"{style['label_base']} (ударная)")

        rare_data = curves[curves[type_col] == 'rarefaction']
        if not rare_data.empty:
            ax.plot(rare_data['p'], rare_data[u_col], '--', 
                    color=style['color'], linewidth=2.5,
                    label=f"{style['label_base']} (разрежение)")

    point_styles = {
        'W_L': {'color': 'tab:blue', 'marker': 'o', 'size': 10},
        'W_R': {'color': 'tab:red', 'marker': 'o', 'size': 10},
        'W_star': {'color': 'black', 'marker': '*', 'size': 16}
    }

    for _, row in points.iterrows():
        name = row['name']
        style = point_styles[name]
        ax.plot(row['p'], row['u'], marker=style['marker'], color=style['color'],
                markersize=style['size'], zorder=5,
                markeredgecolor='white', markeredgewidth=1.5)
        ax.annotate(name, (row['p'], row['u']),
                    textcoords='offset points', xytext=(8, 8),
                    fontsize=8, fontweight='bold')

    if use_log:
        ax.set_xscale('log')

    ax.set_xlabel('Давление $p$')
    ax.set_ylabel('Скорость $u$')
    title = f'Диаграмма $p-u$: {test_title}'
    if use_log:
        title += '  (логарифмическая шкала $p$)'
    ax.set_title(title, fontweight='bold')
    ax.legend(loc='best', fontsize=10)
    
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
    test_num = int(re.search(r'test(\d+)', test_file).group(1))
    
    # === ИЗМЕНЁННЫЕ ПУТИ ===
    pu_dir = OUT / "exact" / "data" / "pu"
    plots_dir = OUT / "exact" / "plots" / "pu"
    
    curves_file = pu_dir / f"{test_name}_curves.csv"
    points_file = pu_dir / f"{test_name}_points.csv"
    
    if not curves_file.exists():
        print(f'  [пропуск] нет {curves_file}')
        return False
    if not points_file.exists():
        print(f'  [пропуск] нет {points_file}')
        return False
    
    plots_dir.mkdir(parents=True, exist_ok=True)
    output_file = plots_dir / f"{test_name}.png"
    
    print(f'{test_title}:')
    plot_pu(str(curves_file), str(points_file), str(output_file), test_title, test_num)
    return True


def main():
    if len(sys.argv) == 1:
        tests = list(TEST_NAMES.keys())
    else:
        tests = sys.argv[1:]
    
    print("=" * 60)
    print("Построение p-u диаграмм (точный решатель)")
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