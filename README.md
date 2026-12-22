# pofig

Тут есть решатель Годунова итд

## Состав группы

| Участник | Вклад |
|---|---|
| Умнова Диана | <!-- вписать: напр. решатели Римана, схемы, инфраструктура --> |
| Зарипов Илья  | <!-- вписать: напр. ENO/WENO, Семёнов, Мак-Кормак, скрипты --> |

## Быстрый старт (каждое действие — одной командой)

# 1. Сборка (C++17, Release, -Wall -Wextra, без предупреждений)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j

# 2. Автоматические тесты (ctest: точный решатель на 5 тестах Торо + консервативность)
ctest --test-dir build --output-on-failure

# 3. ВСЕ расчёты обязательной части + сводная таблица + все рисунки
./scripts/run_all.sh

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

## Задание ENO-3

### Полный цикл: расчёты (5 конфигов) + все графики + контроль цифр
python3 scripts/eno/run_all.py

### По отдельности
python3 scripts/eno/plot_all.py    # только графики (по уже готовым данным)

### Часть 1: порядок на гладком тесте (N=20/40/80/160, CFL=0.4)
./build/run_task config/tasks/eno/part1_smooth.json

### Часть 2: пять тестов Торо, характеристическая реконструкция (N=50..800, CFL=0.4)
./build/run_task config/tasks/eno/part2_toro.json

### Часть 2b: консервативная реконструкция (toro3/4, сравнение с char)
./build/run_task config/tasks/eno/part2_toro_cons.json

### Часть 3: сравнение ENO-3 и ГКР на sod (toro1, N=200, CFL=0.4)
./build/run_task config/tasks/eno/part3_sod.json

### Часть 3b: стоимость шага и диаграмма «погрешность–время» (smooth + toro1, N=50..800)
./build/run_task config/tasks/eno/part3_time.json

## Задание WENO-5

### Полный цикл: расчёты (5 конфигов) + все графики + контроль цифр
python3 scripts/weno/run_all.py

### По отдельности
python3 scripts/weno/plot_all.py     # только графики (по уже готовым данным)

### Часть 1: порядок на гладком тесте, dt ~ dx^{5/3} (N=20/40/80/160, CFL=0.4)
./build/run_task config/tasks/weno/part1_smooth_dx53.json

### Часть 1b: постоянный CFL=0.4 (показать маскировку 5-го порядка 3-м по времени)
./build/run_task config/tasks/weno/part1_smooth_cfl.json

### Часть 2: пять тестов Торо, характеристическая реконструкция (N=50..800, CFL=0.4)
./build/run_task config/tasks/weno/part2_toro.json

### Часть 3: сравнение WENO-5 и ENO-3 (smooth N=160 + toro1-5 N=100)
./build/run_task config/tasks/weno/part3_compare.json

### Часть 3b: стоимость шага и диаграмма «погрешность–время» (smooth + toro1, N=50..800)
./build/run_task config/tasks/weno/part3_time.json

## Задание D3.3. Предельная реконструкция Семёнова (§15б)

### Полный цикл: расчёты (3 конфига) + CHECK + контроль цифр + все графики
python3 scripts/semenov/run_all.py

### По отдельности
python3 scripts/semenov/plot_all.py     # только таблицы и графики (по готовым данным)

### Часть 1: погрешность реконструкции на гладком (N=32,64,128,256)
./build/run_task config/tasks/semenov/part1_recon_sin.json

### Часть 2: перенос ступеньки и синуса, 5 периодов, C=0.5 (N=100,400)
./build/run_task config/tasks/semenov/part2_adv.json

### Часть 3: газовая динамика, схема semenov vs ГК vs ГКР (N=100,200)
./build/run_task config/tasks/semenov/part3_gas.json

## Задание D3.4. Схема Мак-Кормака (§23)

### Полный цикл: расчёты + CHECK + контроль цифр + графики
python3 scripts/maccormack/run_all.py
### Только графики/таблицы
python3 scripts/maccormack/plot_all.py
### Части
./build/run_task config/tasks/maccormack/part1_lin.json      # §23.14 lin_sine/hopf
./build/run_task config/tasks/maccormack/part2_sod.json      # §23.16 sod κ=0/0.5/1/2
./build/run_task config/tasks/maccormack/part3_toro.json     # §23.17 toro1..5
./build/run_task config/tasks/maccormack/part4_compare.json  # сравнение с ГКР
