import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
import glob

# Настройки графиков
plt.rcParams['figure.figsize'] = (14, 10)
plt.rcParams['font.size'] = 12
plt.rcParams['axes.grid'] = True
plt.rcParams['grid.alpha'] = 0.3

def read_waves(waves_file):
    """Читает CSV с информацией о волнах."""
    if not os.path.exists(waves_file):
        return []
    
    waves = []
    with open(waves_file, 'r') as f:
        lines = f.readlines()
        for line in lines[1:]:  # пропускаем заголовок
            parts = line.strip().split(',')
            if len(parts) >= 6:
                wave_type = parts[0]
                side = parts[1]
                pos_head = float(parts[4])
                pos_tail = float(parts[5])
                waves.append({
                    'type': wave_type,
                    'side': side,
                    'pos_head': pos_head,
                    'pos_tail': pos_tail
                })
    return waves

def plot_distributions(csv_file, waves_file, output_file, test_name):
    """Строит 6 графиков распределений для одного теста."""
    
    # Читаем данные
    data = pd.read_csv(csv_file)
    waves = read_waves(waves_file)
    
    x = data['x'].values
    rho = data['rho'].values
    u = data['u'].values
    p = data['p'].values
    e = data['e'].values
    a = data['a'].values
    s = data['s'].values
    
    # Создаем фигуру с 6 subplots (2x3)
    fig, axes = plt.subplots(2, 3, figsize=(18, 12))
    fig.suptitle(f'Тест {test_name}: Распределения величин', fontsize=16, fontweight='bold')
    
    # Функция для добавления вертикальных линий волн
    # legend_added — локальное множество для каждого вызова
    def add_wave_lines(ax, legend_added):
        for wave in waves:
            if wave['type'] == 'shock':
                # Ударная волна — красная штриховая линия
                label = f'Ударная ({wave["side"]})'
                if label not in legend_added:
                    ax.axvline(x=wave['pos_head'], color='red', linestyle='--', 
                              linewidth=2, label=label, alpha=0.7)
                    legend_added.add(label)
                else:
                    ax.axvline(x=wave['pos_head'], color='red', linestyle='--', 
                              linewidth=2, alpha=0.7)
            
            elif wave['type'] == 'rarefaction':
                # Волна разрежения — две линии (голова и хвост)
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
                # Контактный разрыв — чёрная штрихпунктирная линия
                label = 'Контактный разрыв'
                if label not in legend_added:
                    ax.axvline(x=wave['pos_head'], color='black', linestyle='-.', 
                              linewidth=2, label=label, alpha=0.7)
                    legend_added.add(label)
                else:
                    ax.axvline(x=wave['pos_head'], color='black', linestyle='-.', 
                              linewidth=2, alpha=0.7)
    
    # 1. Плотность ρ
    ax = axes[0, 0]
    ax.plot(x, rho, 'b-', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('ρ')
    ax.set_title('Плотность')
    add_wave_lines(ax, set())
    ax.legend(loc='best')
    
    # 2. Скорость u
    ax = axes[0, 1]
    ax.plot(x, u, 'g-', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('u')
    ax.set_title('Скорость')
    add_wave_lines(ax, set())
    ax.legend(loc='best')
    
    # 3. Давление p
    ax = axes[0, 2]
    ax.plot(x, p, 'r-', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('p')
    ax.set_title('Давление')
    add_wave_lines(ax, set())
    ax.legend(loc='best')
    
    # 4. Удельная внутренняя энергия e
    ax = axes[1, 0]
    ax.plot(x, e, 'm-', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('e')
    ax.set_title('Удельная внутренняя энергия')
    add_wave_lines(ax, set())
    ax.legend(loc='best')
    
    # 5. Скорость звука a
    ax = axes[1, 1]
    ax.plot(x, a, 'c-', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('a')
    ax.set_title('Скорость звука')
    add_wave_lines(ax, set())
    ax.legend(loc='best')
    
    # 6. Энтропийная функция s
    ax = axes[1, 2]
    ax.plot(x, s, 'y-', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('s')
    ax.set_title('Энтропийная функция s = p/ρ^γ')
    add_wave_lines(ax, set())
    ax.legend(loc='best')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Сохранен: {output_file}')

def main():
    """Обрабатывает все тесты Торо."""
    csv_dir = 'output/data/distributions'
    
    if not os.path.exists(csv_dir):
        print(f'Ошибка: папка {csv_dir} не найдена. Запустите ./build/main сначала.')
        return
    
    # Находим все CSV-файлы тестов (исключая _waves.csv)
    csv_files = sorted(glob.glob(os.path.join(csv_dir, 'test*.csv')))
    csv_files = [f for f in csv_files if '_waves' not in f]
    
    if not csv_files:
        print('CSV-файлы не найдены. Запустите ./build/main сначала.')
        return
    
    print(f'Найдено {len(csv_files)} тестов для построения графиков\n')
    
    for csv_file in csv_files:
        basename = os.path.basename(csv_file)
        test_name = basename.replace('.csv', '').replace('test', 'Тест ')
        
        # waves-файл лежит в той же папке, что и основной CSV
        waves_file = csv_file.replace('.csv', '_waves.csv')

        # Графики сохраняем в отдельную папку
        plots_dir = 'output/plots/distributions/'
        os.makedirs(plots_dir, exist_ok=True)
        output_file = plots_dir + basename.replace('.csv', '.png')
        
        print(f'Обработка: {basename}')
        plot_distributions(csv_file, waves_file, output_file, test_name)
    
    print('\nВсе графики построены!')

if __name__ == '__main__':
    main()