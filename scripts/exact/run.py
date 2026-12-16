#!/usr/bin/env python3
"""Точный решатель: генерация данных (main.cpp) с параметрами из config/tests/."""

import json
import subprocess
import sys
from pathlib import Path

from common import EXE, TMP, TESTS, test_cfg, data_dir


def run_test(name):
    cfg_path = test_cfg(name)
    if not cfg_path.exists():
        print(f"{name}: [нет конфига] {cfg_path}")
        return False
    base = json.loads(cfg_path.read_text())

    # Собираем временный конфиг: добавляем то, что main.cpp ждёт, но чего нет в test-конфиге
    tmp_cfg = {
        "name":      base.get("name", name),
        "solver":    "exact",
        "domain":    base.get("domain", [0.0, 1.0]),
        "x0":        base.get("x0", 0.5),
        "gamma":     base.get("gamma", 1.4),
        "W_L":       base["W_L"],
        "W_R":       base["W_R"],
        "tout":      base["tout"],
        "n_samples": base.get("n_samples", 1000),
        "xt_nx":     base.get("xt_nx", 200),
        "xt_nt":     base.get("xt_nt", 100),
        "newton_max_iter": base.get("newton_max_iter", 1000),
        "newton_tol":      base.get("newton_tol", 1e-6),
        "output_dir": str(data_dir(name).relative_to(data_dir(name).parent.parent.parent.parent)),
    }
    # output_dir должен быть относительным от корня проекта (main.cpp запускается из корня)
    tmp_cfg["output_dir"] = f"output/exact/data/{name}"

    TMP.mkdir(parents=True, exist_ok=True)
    tmp = TMP / f"tmp_exact_{name}.json"
    tmp.write_text(json.dumps(tmp_cfg, indent=2))

    print(f"{name}:", end=' ')
    try:
        result = subprocess.run([str(EXE), str(tmp)],
                                capture_output=True, text=True, timeout=120,
                                cwd=str(EXE.parent.parent))
    except FileNotFoundError:
        print(f"CRASH: не найден {EXE} (соберите проект)")
        return False
    tmp.unlink()

    if result.returncode != 0:
        last = result.stderr.strip().splitlines()[-1] if result.stderr else ""
        print(f"CRASH: {last}")
        return False
    print("ok")
    return True


def main():
    names = [a for a in sys.argv[1:]] or TESTS
    print("=" * 70)
    print("Точный решатель: генерация данных")
    print("=" * 70)
    print()
    ok = 0
    for n in names:
        if run_test(n):
            ok += 1
    print()
    print(f"Готово: {ok}/{len(names)}. Данные в output/exact/data/")


if __name__ == "__main__":
    main()