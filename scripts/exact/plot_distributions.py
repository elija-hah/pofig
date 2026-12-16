import pandas as pd
import matplotlib.pyplot as plt
import os
import sys

from common import TESTS, TITLES, data_dir, plots_dir, normalize

plt.rcParams['figure.figsize'] = (14, 10)
plt.rcParams['font.size'] = 12
plt.rcParams['axes.grid'] = True
plt.rcParams['grid.alpha'] = 0.3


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
                    'pos_head': float(parts[4]), 'pos_tail': float(parts[5])
                })
    return waves


def plot_distributions(csv_file, waves_file, output_file, test_title):
    data = pd.read_csv(csv_file)
    waves = read_waves(waves_file)
    x = data['x'].values

    fig, axes = plt.subplots(2, 3, figsize=(18, 12))
    fig.suptitle(f'{test_title}: Распределения величин', fontsize=16, fontweight='bold')

    def add_wave_lines(ax, legend_added):
        for wave in waves:
            if wave['type'] == 'shock':
                lbl = f'Ударная ({wave["side"]})'
                ax.axvline(x=wave['pos_head'], color='red', ls='--', lw=2,
                           alpha=0.7, label=lbl if lbl not in legend_added else None)
                legend_added.add(lbl)
            elif wave['type'] == 'rarefaction':
                lh = f'Разрежение голова ({wave["side"]})'
                ax.axvline(x=wave['pos_head'], color='blue', ls='--', lw=2,
                           alpha=0.7, label=lh if lh not in legend_added else None)
                legend_added.add(lh)
                lt = f'Разрежение хвост ({wave["side"]})'
                ax.axvline(x=wave['pos_tail'], color='blue', ls=':', lw=2,
                           alpha=0.7, label=lt if lt not in legend_added else None)
                legend_added.add(lt)
            elif wave['type'] == 'contact':
                lbl = 'Контактный разрыв'
                ax.axvline(x=wave['pos_head'], color='black', ls='-.', lw=2,
                           alpha=0.7, label=lbl if lbl not in legend_added else None)
                legend_added.add(lbl)

    cols = [('rho', 'ρ', 'Плотность', 'b-'),
            ('u', 'u', 'Скорость', 'g-'),
            ('p', 'p', 'Давление', 'r-'),
            ('e', 'e', 'Удельная внутренняя энергия', 'm-'),
            ('a', 'a', 'Скорость звука', 'c-'),
            ('s', 's', 'Энтропийная функция s = p/ρ^γ', 'y-')]

    for (col, ylab, title, color), ax in zip(cols, axes.flat):
        ax.plot(x, data[col].values, color, linewidth=2)
        ax.set_xlabel('x'); ax.set_ylabel(ylab); ax.set_title(title)
        add_wave_lines(ax, set()); ax.legend(loc='best')

    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  [ok] {output_file}')


def process_test(name):
    d = data_dir(name)
    csv_file = d / "distribution.csv"
    waves_file = d / "waves.csv"
    if not csv_file.exists():
        print(f'  [пропуск] нет {csv_file}'); return False
    pdir = plots_dir("distribution"); pdir.mkdir(parents=True, exist_ok=True)
    print(f'{TITLES[name]}:')
    plot_distributions(str(csv_file), str(waves_file),
                       str(pdir / f"{name}.png"), TITLES[name])
    return True


def main():
    names = [normalize(a) for a in sys.argv[1:]] or TESTS
    names = [n for n in names if n]
    print("=" * 60); print("Распределения (точный решатель)"); print("=" * 60); print()
    ok = sum(process_test(n) for n in names)
    print(f"\nПостроено: {ok}, пропущено: {len(names)-ok}")


if __name__ == '__main__':
    main()