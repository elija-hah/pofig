import pandas as pd
import matplotlib.pyplot as plt
import os
import glob
import re

# Настройки внешнего вида графиков
plt.rcParams['figure.figsize'] = (9, 7)
plt.rcParams['font.size'] = 12
plt.rcParams['axes.grid'] = True
plt.rcParams['grid.alpha'] = 0.4


def plot_pu(curves_file, points_file, output_file, test_name):
    """Строит диаграмму p-u для одного теста."""
    
    curves = pd.read_csv(curves_file)
    points = pd.read_csv(points_file)

    # Определяем номер теста из имени файла (например, "test3..." -> 3)
    match = re.search(r'test(\d+)', curves_file)
    test_num = int(match.group(1)) if match else 1
    
    # Для тестов 3, 4, 5 используем логарифмическую шкалу
    use_log = (test_num >= 3)

    fig, ax = plt.subplots()

    # Цвета и стили для левой и правой волн
    styles = {
        'left': {'color': 'tab:blue', 'label_base': 'Левая волна'},
        'right': {'color': 'tab:red', 'label_base': 'Правая волна'}
    }

    for side, style in styles.items():
        u_col = 'u_left' if side == 'left' else 'u_right'
        type_col = 'left_type' if side == 'left' else 'right_type'

        # 1. Ударная волна (сплошная линия)
        shock_data = curves[curves[type_col] == 'shock']
        if not shock_data.empty:
            ax.plot(shock_data['p'], shock_data[u_col], '-', 
                    color=style['color'], linewidth=2.5,
                    label=f"{style['label_base']} (ударная)")

        # 2. Волна разрежения (штриховая линия)
        rare_data = curves[curves[type_col] == 'rarefaction']
        if not rare_data.empty:
            ax.plot(rare_data['p'], rare_data[u_col], '--', 
                    color=style['color'], linewidth=2.5,
                    label=f"{style['label_base']} (разрежение)")

    # Отмечаем характерные точки W_L, W_R, W_*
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
        
        # Подпись точки со смещением
        ax.annotate(name, (row['p'], row['u']),
                    textcoords='offset points', xytext=(8, 8),
                    fontsize=8, fontweight='bold')

    # Применяем логарифмическую шкалу, если нужно
    if use_log:
        ax.set_xscale('log')

    # Оформление осей и заголовка
    ax.set_xlabel('Давление $p$')
    ax.set_ylabel('Скорость $u$')
    
    title = f'Диаграмма $p-u$: {test_name}'
    if use_log:
        title += '  (логарифмическая шкала $p$)'
    ax.set_title(title, fontweight='bold')

    ax.legend(loc='best', fontsize=10)
    
    # Сохранение
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Сохранен: {output_file}')


def main():
    """Обрабатывает все тесты Торо."""
    pu_dir = 'output/data/pu'
    
    if not os.path.exists(pu_dir):
        print(f'Ошибка: папка {pu_dir} не найдена.')
        print('Запустите ./build/main для генерации данных.')
        return

    curve_files = sorted(glob.glob(os.path.join(pu_dir, '*_pu_curves.csv')))
    
    if not curve_files:
        print('p-u данные не найдены. Запустите ./build/main.')
        return

    print(f'Найдено {len(curve_files)} тестов для p-u диаграмм\n')
    
    plots_dir = 'output/plots/pu_diagrams/'
    os.makedirs(plots_dir, exist_ok=True)

    for cf in curve_files:
        basename = os.path.basename(cf).replace('_pu_curves.csv', '')
        test_name = basename.replace('test', 'Тест ').replace('_', ' ')
        
        pf = os.path.join(pu_dir, basename + '_pu_points.csv')
        out = plots_dir + basename + '.png'
        
        print(f'Обработка: {test_name}')
        plot_pu(cf, pf, out, test_name)

    print('\n✅ Все p-u диаграммы успешно построены!')


if __name__ == '__main__':
    main()