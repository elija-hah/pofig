#!/usr/bin/env bash
# scripts/run_all.sh — одна команда: сборка + тесты + ВСЕ расчёты обязательной части + обработка.
# (п.1.4, п.1.6)
set -euo pipefail
cd "$(dirname "$0")/.."

echo "=== 1. Сборка (Release, -Wall -Wextra) ==="
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release >/dev/null
cmake --build build -j

echo "=== 2. ctest (п.1.8) ==="
ctest --test-dir build --output-on-failure

echo "=== 3. Расчёты обязательной части (существующие run_all.py) ==="
# exact-решатель (раздел 4)
[ -f scripts/exact/plot_exact.py ] && python3 scripts/exact/plot_exact.py || true
# 15a (ГК/ГКР: порядок, CFL, сравнение схем) — разделы 5,6
for p in part2 part3 part4; do
  [ -f scripts/15a/$p/run_all.py ] && python3 scripts/15a/$p/run_all.py || true
done
# D3.1/D3.2 ENO-3, WENO-5 (раздел 5, hw)
for t in eno weno semenov maccormack; do
  [ -f scripts/$t/run_all.py ] && python3 scripts/$t/run_all.py || true
done
for t in linear eno weno semenov maccormack; do
  [ -f scripts/$t/run_all.py ] && python3 scripts/$t/run_all.py || true
done

echo "=== 4. Обработка: results/table.csv + results/*.png (один файл, п.1.6) ==="
python3 scripts/postprocess.py

echo "=== Готово. Сводка: results/table.csv ==="