import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
import sys

from common import TESTS, TITLES, data_dir, plots_dir, normalize

plt.rcParams['figure.figsize'] = (12, 10)
plt.rcParams['font.size'] = 12


def read_waves(waves_file):
    if not os.path.exists(waves_file):
        return []
    waves = []
    with open(waves_file) as f:
        for line in f.readlines()[1:]:
            parts = line.strip().split(',')
            if len(parts) >= 6:
                waves.append({
                    'type': parts[0], 'side': parts[1],
                    'speed_head': float(parts[2]), 'speed_tail': float(parts[3]),
                    'pos_head': float(parts[4]), 'pos_tail': float(parts[5])
                })
    return waves


def plot_xt_diagram(xt_file, waves_file, output_file, test_title):
    data = pd.read_csv(xt_file)
    waves = read_waves(waves_file)

    x_unique = sorted(data['x'].unique())
    t_unique = sorted(data['t'].unique())
    nx, nt = len(x_unique), len(t_unique)
    X = np.zeros((nt, nx)); T = np.zeros((nt, nx)); RHO = np.zeros((nt, nx))
    for _, row in data.iterrows():
        i = x_unique.index(row['x']); j = t_unique.index(row['t'])
        X[j, i] = row['x']; T[j, i] = row['t']; RHO[j, i] = row['rho']

    fig, ax = plt.subplots(figsize=(12, 10))
    im = ax.pcolormesh(X, T, RHO, shading='auto', cmap='coolwarm')
    plt.colorbar(im, ax=ax, label='ρ')

    t_line = np.linspace(0, t_unique[-1], 100)
    x0 = (x_unique[0] + x_unique[-1]) / 2
    for wave in waves:
        if wave['type'] == 'shock':
            ax.plot(x0 + wave['speed_head']*t_line, t_line, 'r-', lw=2.5,
                    label=f'Ударная ({wave["side"]})')
        elif wave['type'] == 'rarefaction':
            ax.plot(x0 + wave['speed_head']*t_line, t_line, 'b--', lw=2,
                    label=f'Разрежение голова ({wave["side"]})')
            ax.plot(x0 + wave['speed_tail']*t_line, t_line, 'b:', lw=2,
                    label=f'Разрежение хвост ({wave["side"]})')
            for k in range(1, 6):
                sp = wave['speed_head'] + (k/6.0)*(wave['speed_tail']-wave['speed_head'])
                ax.plot(x0 + sp*t_line, t_line, 'b-', lw=1, alpha=0.5)
        elif wave['type'] == 'contact':
            ax.plot(x0 + wave['speed_head']*t_line, t_line, 'k--', lw=2,
                    label='Контактный разрыв')

    ax.text(x_unique[0]+0.02, t_unique[-1]*0.1, 'W_L', fontsize=14, fontweight='bold',
            color='white', bbox=dict(boxstyle='round', facecolor='black', alpha=0.7))
    ax.text(x_unique[-1]-0.12, t_unique[-1]*0.1, 'W_R', fontsize=14, fontweight='bold',
            color='white', bbox=dict(boxstyle='round', facecolor='black', alpha=0.7))
    ax.set_xlabel('x', fontsize=14); ax.set_ylabel('t', fontsize=14)
    ax.set_title(f'Диаграмма x-t: {test_title}', fontsize=16, fontweight='bold')
    ax.legend(loc='upper right', fontsize=10)
    ax.set_xlim(x_unique[0], x_unique[-1]); ax.set_ylim(0, t_unique[-1])
    plt.tight_layout(); plt.savefig(output_file, dpi=150, bbox_inches='tight'); plt.close()
    print(f'  [ok] {output_file}')


def process_test(name):
    d = data_dir(name)
    xt_file = d / "xt.csv"; waves_file = d / "waves.csv"
    if not xt_file.exists():
        print(f'  [пропуск] нет {xt_file}'); return False
    pdir = plots_dir("xt"); pdir.mkdir(parents=True, exist_ok=True)
    print(f'{TITLES[name]}:')
    plot_xt_diagram(str(xt_file), str(waves_file),
                    str(pdir / f"{name}.png"), TITLES[name])
    return True


def main():
    names = [normalize(a) for a in sys.argv[1:]] or TESTS
    names = [n for n in names if n]
    print("=" * 60); print("x-t диаграммы (точный решатель)"); print("=" * 60); print()
    ok = sum(process_test(n) for n in names)
    print(f"\nПостроено: {ok}, пропущено: {len(names)-ok}")


if __name__ == '__main__':
    main()