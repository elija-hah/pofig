import pandas as pd
import matplotlib.pyplot as plt
import re
import sys

from common import TESTS, TITLES, data_dir, plots_dir, normalize

plt.rcParams['figure.figsize'] = (9, 7)
plt.rcParams['font.size'] = 12
plt.rcParams['axes.grid'] = True
plt.rcParams['grid.alpha'] = 0.4


def plot_pu(curves_file, points_file, output_file, test_title, test_num):
    curves = pd.read_csv(curves_file)
    points = pd.read_csv(points_file)
    use_log = (test_num >= 3)
    fig, ax = plt.subplots()

    styles = {'left':  {'color': 'tab:blue', 'label_base': 'Левая волна'},
              'right': {'color': 'tab:red',  'label_base': 'Правая волна'}}
    for side, st in styles.items():
        u_col = 'u_left' if side == 'left' else 'u_right'
        t_col = 'left_type' if side == 'left' else 'right_type'
        shock = curves[curves[t_col] == 'shock']
        if not shock.empty:
            ax.plot(shock['p'], shock[u_col], '-', color=st['color'], lw=2.5,
                    label=f"{st['label_base']} (ударная)")
        rare = curves[curves[t_col] == 'rarefaction']
        if not rare.empty:
            ax.plot(rare['p'], rare[u_col], '--', color=st['color'], lw=2.5,
                    label=f"{st['label_base']} (разрежение)")

    pstyles = {'W_L': ('tab:blue','o',10), 'W_R': ('tab:red','o',10), 'W_star': ('black','*',16)}
    for _, row in points.iterrows():
        c, m, s = pstyles[row['name']]
        ax.plot(row['p'], row['u'], marker=m, color=c, markersize=s, zorder=5,
                markeredgecolor='white', markeredgewidth=1.5)
        ax.annotate(row['name'], (row['p'], row['u']), textcoords='offset points',
                    xytext=(8, 8), fontsize=8, fontweight='bold')

    if use_log:
        ax.set_xscale('log')
    ax.set_xlabel('Давление $p$'); ax.set_ylabel('Скорость $u$')
    title = f'Диаграмма $p-u$: {test_title}'
    if use_log:
        title += '  (логарифмическая шкала $p$)'
    ax.set_title(title, fontweight='bold')
    ax.legend(loc='best', fontsize=10)
    plt.tight_layout(); plt.savefig(output_file, dpi=150, bbox_inches='tight'); plt.close()
    print(f'  [ok] {output_file}')


def process_test(name):
    d = data_dir(name)
    curves_file = d / "curves.csv"; points_file = d / "points.csv"
    if not curves_file.exists() or not points_file.exists():
        print(f'  [пропуск] нет данных для {name}'); return False
    test_num = int(re.search(r'toro(\d+)', name).group(1))
    pdir = plots_dir("pu"); pdir.mkdir(parents=True, exist_ok=True)
    print(f'{TITLES[name]}:')
    plot_pu(str(curves_file), str(points_file),
            str(pdir / f"{name}.png"), TITLES[name], test_num)
    return True


def main():
    names = [normalize(a) for a in sys.argv[1:]] or TESTS
    names = [n for n in names if n]
    print("=" * 60); print("p-u диаграммы (точный решатель)"); print("=" * 60); print()
    ok = sum(process_test(n) for n in names)
    print(f"\nПостроено: {ok}, пропущено: {len(names)-ok}")


if __name__ == '__main__':
    main()