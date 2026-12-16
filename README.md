# pofig

Тут есть решатель Годунова итд

# Скрипты построения графиков

## Точный решатель (`scripts/exact/`)

### Всё: генерация + все графики для всех тестов
python3 scripts/exact/plot_exact.py

### Один тест: генерация + все графики
python3 scripts/exact/plot_exact.py toro1

### Несколько тестов
python3 scripts/exact/plot_exact.py toro1 toro3 toro5

### Только определённый тип графиков (данные генерируются для всех тестов)
python3 scripts/exact/plot_exact.py --distributions
python3 scripts/exact/plot_exact.py --xt
python3 scripts/exact/plot_exact.py --pu

### Комбинация: только p-u для конкретных тестов
python3 scripts/exact/plot_exact.py --pu toro1 toro2

### Только графики без генерации (если данные уже есть)
python3 scripts/exact/plot_exact.py --skip-run
python3 scripts/exact/plot_exact.py --skip-run --distributions toro1

## Задание со схемами 15а

### Часть 2: сравнение трёх схем на пяти тестах Торо (N=200, CFL=0.45)
python3 scripts/15a/part2/run_all.py

### По отдельности
python3 scripts/15a/part2/run.py     # только расчёты (run_task)
python3 scripts/15a/part2/plot.py    # только графики (по уже готовым данным)

### Часть 3: допустимое число Куранта (перебор CFL, N=200/400/800)
python3 scripts/15a/part3/run_all.py

### По отдельности
python3 scripts/15a/part3/run.py          # только перебор (run_task, 540 прогонов)
python3 scripts/15a/part3/plot_cfl.py     # только графики CFL_max (по уже готовым данным)

### Часть 4: порядок точности
python3 scripts/15a/part4/run_all.py

### По отдельности
python3 scripts/15a/part4/run_toro.py          # 4.1: 150 прогонов
python3 scripts/15a/part4/run_smooth.py        # 4.2: 63 прогона
python3 scripts/15a/part4/compute_order.py     # p_N из metrics.csv
python3 scripts/15a/part4/plot_order.py        # графики ε_N(N) и p_N(N)
python3 scripts/15a/part4/check_smooth.py      # постоянство u,p (4.2.1)