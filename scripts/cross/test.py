import os
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Настройки графиков
plt.rcParams['font.size'] = 12
plt.rcParams['lines.linewidth'] = 2
plt.rcParams['figure.figsize'] = (12, 10)

BASE_DIR = "output/cross_sod"
N_VALUES = [100, 1600]  # Сетки для детального сравнения
VARIABLES = [
    ('rho', r'Плотность $\rho$'),
    ('u', r'Скорость $u$'),
    ('p', r'Давление $p$')
]

def load_csv(filepath):
    """Безопасная загрузка CSV с обработкой возможных проблем"""
    if not os.path.exists(filepath):
        print(f"Предупреждение: файл не найден {filepath}")
        return None
    return pd.read_csv(filepath)

def plot_profiles():
    """Строит сравнение профилей переменных для разных N"""
    exact_path = os.path.join(BASE_DIR, "sod", "exact.csv")
    exact_df = load_csv(exact_path)
    
    if exact_df is None:
        print("Не удалось загрузить точное решение. Проверьте путь.")
        return

    for N in N_VALUES:
        fig, axes = plt.subplots(3, 1, figsize=(10, 12), sharex=True)
        fig.suptitle(f'Задача Содда: Сравнение схем (N={N}, CFL=0.45)', fontsize=16)
        
        # Пути к данным
        godunov_path = os.path.join(BASE_DIR, f"sod/godunov/N{N}_CFL0.45/solution.csv")
        cross_path = os.path.join(BASE_DIR, f"sod/cross/N{N}_CFL0.45/solution.csv")
        
        godunov_df = load_csv(godunov_path)
        cross_df = load_csv(cross_path)
        
        for ax, (var, label) in zip(axes, VARIABLES):
            # Точное решение (черная сплошная линия)
            ax.plot(exact_df['x'], exact_df[var], 'k-', label='Точное', linewidth=2.5, zorder=10)
            
            # Схема Годунова (синяя штриховая)
            if godunov_df is not None:
                ax.plot(godunov_df['x'], godunov_df[var], 'b--', label='Годунов', linewidth=1.5, alpha=0.8)
            
            # Схема Крест (красная штрихпунктирная)
            if cross_df is not None:
                ax.plot(cross_df['x'], cross_df[var], 'r-.', label='Крест', linewidth=1.5, alpha=0.8)
            
            ax.set_ylabel(label)
            ax.grid(True, alpha=0.3)
            ax.legend(loc='best')
            
            # Настройка пределов осей для лучшей видимости разрывов
            if var == 'rho':
                ax.set_ylim(-0.1, 1.1)
            elif var == 'u':
                ax.set_ylim(-0.1, 1.1)
            elif var == 'p':
                ax.set_ylim(-0.1, 1.1)

        axes[-1].set_xlabel('Координата $x$')
        plt.tight_layout()
        
        # Сохраняем график
        out_file = os.path.join(BASE_DIR, f"comparison_N{N}.png")
        plt.savefig(out_file, dpi=300)
        print(f"Сохранено: {out_file}")
        plt.close()

def plot_convergence():
    """Строит график сходимости (L1 ошибка от N)"""
    metrics_path = os.path.join(BASE_DIR, "metrics.csv")
    df = load_csv(metrics_path)
    
    if df is None:
        print("Не удалось загрузить metrics.csv")
        return

    # Фильтруем только задачу sod и успешные запуски
    df_sod = df[df['test'] == 'sod'].copy()
    df_sod = df_sod[df_sod['crashed'] == 0]
    
    plt.figure(figsize=(8, 6))
    
    schemes = ['godunov', 'cross']
    colors = {'godunov': 'blue', 'cross': 'red'}
    markers = {'godunov': 'o', 'cross': 's'}
    
    for scheme in schemes:
        df_scheme = df_sod[df_sod['scheme'] == scheme]
        if not df_scheme.empty:
            # Сортируем по N для корректного построения линии
            df_scheme = df_scheme.sort_values('N')
            plt.loglog(df_scheme['N'], df_scheme['l1'], 
                       marker=markers[scheme], color=colors[scheme], 
                       label=f'{scheme.capitalize()}', linewidth=2, markersize=8)
            
            # Добавим подписи значений L1 к точкам для наглядности
            for _, row in df_scheme.iterrows():
                plt.annotate(f"{row['l1']:.3f}", 
                             (row['N'], row['l1']), 
                             textcoords="offset points", 
                             xytext=(0, 10), ha='center', fontsize=9)

    # Эталонная линия 1-го порядка для справки
    N_ref = df_sod['N'].min()
    l1_ref = df_sod[(df_sod['scheme'] == 'godunov') & (df_sod['N'] == N_ref)]['l1'].values[0]
    N_vals = np.array([N_ref, df_sod['N'].max()])
    l1_vals = l1_ref * (N_vals / N_ref)**(-1)
    plt.loglog(N_vals, l1_vals, 'k:', label='1-й порядок точности', alpha=0.6)

    plt.title('Сходимость схем для задачи Содда (ошибка $L_1$)', fontsize=14)
    plt.xlabel('Число ячеек $N$ (log scale)', fontsize=12)
    plt.ylabel('Ошибка $L_1$ (log scale)', fontsize=12)
    plt.grid(True, which="both", ls="--", alpha=0.5)
    plt.legend()
    plt.xticks(df_sod['N'].unique())
    
    out_file = os.path.join(BASE_DIR, "convergence.png")
    plt.tight_layout()
    plt.savefig(out_file, dpi=300)
    print(f"Сохранено: {out_file}")
    plt.close()

if __name__ == "__main__":
    print("Генерация графиков сравнения профилей...")
    plot_profiles()
    print("Генерация графика сходимости...")
    plot_convergence()
    print("Готово! Проверьте папку output/cross_sod/")