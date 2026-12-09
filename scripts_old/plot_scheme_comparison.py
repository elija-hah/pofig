import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Настройки
plt.rcParams['figure.figsize'] = (14, 10)
plt.rcParams['font.size'] = 12
plt.rcParams['axes.grid'] = True
plt.rcParams['grid.alpha'] = 0.3

def plot_comparison(test_name, scheme_csv, exact_csv, output_file, title):
    """Сравнивает численное решение схемы с точным."""
    scheme = pd.read_csv(scheme_csv)
    exact = pd.read_csv(exact_csv)
    
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(title, fontsize=14, fontweight='bold')
    
    # 1. Плотность
    ax = axes[0, 0]
    ax.plot(scheme['x'], scheme['rho'], 'b.-', label='Схема (N=200)', markersize=3)
    ax.plot(exact['x'], exact['rho'], 'r-', label='Точное', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('ρ')
    ax.set_title('Плотность')
    ax.legend()
    
    # 2. Скорость
    ax = axes[0, 1]
    ax.plot(scheme['x'], scheme['u'], 'b.-', label='Схема (N=200)', markersize=3)
    ax.plot(exact['x'], exact['u'], 'r-', label='Точное', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('u')
    ax.set_title('Скорость')
    ax.legend()
    
    # 3. Давление
    ax = axes[1, 0]
    ax.plot(scheme['x'], scheme['p'], 'b.-', label='Схема (N=200)', markersize=3)
    ax.plot(exact['x'], exact['p'], 'r-', label='Точное', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('p')
    ax.set_title('Давление')
    ax.legend()
    
    # 4. Внутренняя энергия
    gamma = 1.4
    e_scheme = scheme['p'] / ((gamma - 1.0) * scheme['rho'])
    ax = axes[1, 1]
    ax.plot(scheme['x'], e_scheme, 'b.-', label='Схема (N=200)', markersize=3)
    ax.plot(exact['x'], exact['e'], 'r-', label='Точное', linewidth=2)
    ax.set_xlabel('x')
    ax.set_ylabel('e')
    ax.set_title('Удельная внутренняя энергия')
    ax.legend()
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Сохранен: {output_file}')


def main():
    """Строит графики сравнения для всех тестов."""
    schemes_dir = 'output/data/schemes'
    exact_dir = 'output/data/distributions'
    plots_dir = 'output/plots/schemes'
    
    import os
    os.makedirs(plots_dir, exist_ok=True)
    
    # Список тестов
    tests = [
        ('test1_sod', 'Тест 1: Sod'),
        ('test2_two_rarefactions', 'Тест 2: Две волны разрежения'),
        ('test3_left_woodward_colella', 'Тест 3: Левая половина Вудворда-Колеллы'),
        ('test4_right_woodward_colella', 'Тест 4: Правая половина Вудворда-Колеллы'),
        ('test5_shock_collision', 'Тест 5: Столкновение ударных волн'),
    ]
    
    for name, title in tests:
        scheme_csv = f'{schemes_dir}/{name}_godunov_kolgan_rodionov.csv'
        exact_csv = f'{exact_dir}/{name}.csv'
        output_file = f'{plots_dir}/{name}_godunov_kolgan_rodionov_vs_exact.png'
        
        if not os.path.exists(scheme_csv):
            print(f'  Пропуск {name}: нет файла схемы')
            continue
        if not os.path.exists(exact_csv):
            print(f'  Пропуск {name}: нет файла точного решения')
            continue
        
        print(f'Обработка: {name}')
        plot_comparison(name, scheme_csv, exact_csv, output_file, title)
    
    print('\nВсе графики сравнения построены!')


if __name__ == '__main__':
    main()
