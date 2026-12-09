# pofig

Тут есть решатель Годунова итд

# Скрипты построения графиков

## Точный решатель (`scripts/exact/`)

### Все тесты, все графики
python3 scripts/exact/plot_exact.py

### Один тест, все графики
python3 scripts/exact/plot_exact.py test1.json

### Несколько тестов
python3 scripts/exact/plot_exact.py test1.json test3.json test5.json

### Только определённый тип графиков
python3 scripts/exact/plot_exact.py --distributions
python3 scripts/exact/plot_exact.py --xt
python3 scripts/exact/plot_exact.py --pu

### Комбинация: только p-u для конкретных тестов
python3 scripts/exact/plot_exact.py --pu test1.json test2.json