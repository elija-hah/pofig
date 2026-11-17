import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
import glob

plt.rcParams['figure.figsize'] = (12, 10)
plt.rcParams['font.size'] = 12

def read_waves(waves_file):
    """Читает CSV с информацией о волнах."""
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

def plot_xt_diagram(xt_file, waves_file, output_file, test_name):
    """Строит диаграмму x-t для одного теста."""
    
    # Читаем данные
    data = pd.read_csv(xt_file)
    waves = read_waves(waves_file)
    
    # Преобразуем в матрицу
    x_unique = sorted(data['x'].unique())
    t_unique = sorted(data['t'].unique())
    
    nx = len(x_unique)
    nt = len(t_unique)
    
    X = np.zeros((nt, nx))
    T = np.zeros((nt, nx))
    RHO = np.zeros((nt, nx))
    
    for idx, row in data.iterrows():
        i = x_unique.index(row['x'])
        j = t_unique.index(row['t'])
        X[j, i] = row['x']
        T[j, i] = row['t']
        RHO[j, i] = row['rho']
    
    # Строим график
    fig, ax = plt.subplots(figsize=(12, 10))
    
    # Фон — поле плотности
    im = ax.pcolormesh(X, T, RHO, shading='auto', cmap='coolwarm')
    plt.colorbar(im, ax=ax, label='ρ')
    
        # Линии волн
    t_line = np.linspace(0, t_unique[-1], 100)
    x0 = (x_unique[0] + x_unique[-1]) / 2

    for wave in waves:
        if wave['type'] == 'shock':
            # Ударная волна — сплошная красная линия
            x_line = x0 + wave['speed_head'] * t_line
            ax.plot(x_line, t_line, 'r-', linewidth=2.5, 
                    label=f'Ударная ({wave["side"]})')
    
        elif wave['type'] == 'rarefaction':
            # Волна разрежения — веер (голова, хвост, 5 промежуточных лучей)
            x_head = x0 + wave['speed_head'] * t_line
            x_tail = x0 + wave['speed_tail'] * t_line
            ax.plot(x_head, t_line, 'b--', linewidth=2, 
                label=f'Разрежение голова ({wave["side"]})')
            ax.plot(x_tail, t_line, 'b:', linewidth=2, 
                label=f'Разрежение хвост ({wave["side"]})')
        
            # 5 промежуточных лучей
            for k in range(1, 6):
                alpha = k / 6.0
                speed = wave['speed_head'] + alpha * (wave['speed_tail'] - wave['speed_head'])
                x_ray = x0 + speed * t_line
                ax.plot(x_ray, t_line, 'b-', linewidth=1, alpha=0.5)
    
        elif wave['type'] == 'contact':
            # Контактный разрыв — чёрная штриховая линия (рисуем только один раз)
            if 'contact' not in [t.get_label() for t in ax.get_lines()]:
                x_contact = x0 + wave['speed_head'] * t_line
                ax.plot(x_contact, t_line, 'k--', linewidth=2, 
                    label='Контактный разрыв')
    
    # Подписи областей
    ax.text(x_unique[0] + 0.02, t_unique[-1] * 0.1, 'W_L', 
            fontsize=14, fontweight='bold', color='white',
            bbox=dict(boxstyle='round', facecolor='black', alpha=0.7))
    ax.text(x_unique[-1] - 0.12, t_unique[-1] * 0.1, 'W_R', 
            fontsize=14, fontweight='bold', color='white',
            bbox=dict(boxstyle='round', facecolor='black', alpha=0.7))
    
    ax.set_xlabel('x', fontsize=14)
    ax.set_ylabel('t', fontsize=14)
    ax.set_title(f'Диаграмма x-t: {test_name}', fontsize=16, fontweight='bold')
    ax.legend(loc='upper right', fontsize=10)
    ax.set_xlim(x_unique[0], x_unique[-1])
    ax.set_ylim(0, t_unique[-1])
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Сохранен: {output_file}')

def main():
    """Обрабатывает все тесты Торо."""

    xt_dir = 'output/data/xt'
    csv_dir = 'output/data/distributions'
    
    if not os.path.exists(xt_dir):
        print(f'Ошибка: папка {xt_dir} не найдена. Запустите ./build/main --all --xt-diagram')
        return
    
    xt_files = sorted(glob.glob(os.path.join(xt_dir, '*_xt.csv')))
    
    if not xt_files:
        print('x-t данные не найдены. Запустите ./build/main --all --xt-diagram')
        return
    
    print(f'Найдено {len(xt_files)} тестов для построения x-t диаграмм\n')
    
    for xt_file in xt_files:
        basename = os.path.basename(xt_file).replace('_xt.csv', '')
        test_name = basename.replace('test', 'Тест ')
        
        waves_file = os.path.join(csv_dir, basename + '_waves.csv')
        
        plots_dir = 'output/plots/xt_diagrams/'
        os.makedirs(plots_dir, exist_ok=True)
        output_file = plots_dir + basename + '.png'
        
        print(f'Обработка: {basename}')
        plot_xt_diagram(xt_file, waves_file, output_file, test_name)
    
    print('\nВсе x-t диаграммы построены!')

if __name__ == '__main__':
    main()