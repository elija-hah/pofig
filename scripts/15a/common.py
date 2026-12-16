#!/usr/bin/env python3
"""Общие пути, имена и заголовки для всех частей задания 15а."""

import json
from pathlib import Path

ROOT = Path(__file__).parent.parent.parent
EXE_TASK    = ROOT / "build" / "run_task"
EXE_SCHEMES = ROOT / "build" / "run_schemes"
CFG  = ROOT / "config"
OUT  = ROOT / "output"

TORO_TESTS = ["toro1", "toro2", "toro3", "toro4", "toro5"]
TESTS_1_4  = ["toro1", "toro2", "toro3", "toro4"]
SCHEMES = ["godunov", "godunov_kolgan", "godunov_kolgan_rodionov"]

TITLES = {
    "toro1": "Тест 1: Sod",
    "toro2": "Тест 2: Две волны разрежения",
    "toro3": "Тест 3: Левая половина Вудворда–Колеллы",
    "toro4": "Тест 4: Правая половина Вудворда–Колеллы",
    "toro5": "Тест 5: Столкновение ударных волн",
    "smooth_entropy": "Гладкий тест: энтропийная волна",
}

SCHEME_LABELS = {
    "godunov": "Годунов",
    "godunov_kolgan": "ГК (Колган)",
    "godunov_kolgan_rodionov": "ГКР (Родионов)",
}


def cfl_str(c):
    """Каноническое имя CFL для путей. Совпадает с %g в C++: 0.4->'0.4', 1.0->'1'."""
    return f"{c:g}"


def task_cfg(part_file):
    """Путь к task-конфигу: part_file = 'part2.json' и т.п."""
    return CFG / "tasks" / "15a" / part_file


def load_task_cfg(part_file):
    """Загрузить task-конфиг как dict."""
    return json.loads(task_cfg(part_file).read_text())


def test_cfg(name):
    """Путь к базовому конфигу физики теста."""
    return CFG / "tests" / f"{name}.json"


def load_test_cfg(name):
    """Загрузить test-конфиг как dict."""
    return json.loads(test_cfg(name).read_text())


def tout_of(name):
    """tout из test-конфига (для заголовков графиков)."""
    return load_test_cfg(name)["tout"]


def base_dir(part):
    return OUT / "15a" / part


def data_dir(part, test):
    return base_dir(part) / test / "data"


def plots_dir(part, test=None):
    return base_dir(part) / "plots" if test is None else base_dir(part) / test / "plots"


def load_metrics(part, test):
    f = data_dir(part, test) / "metrics.json"
    return json.loads(f.read_text()) if f.exists() else {}


def flat_exact(part, test):
    return base_dir(part) / test / "exact.csv"


def flat_solution(part, test, scheme, n, cfl):
    return (base_dir(part) / test / scheme
            / f"N{n}_CFL{cfl_str(cfl)}" / "solution.csv")


def flat_metrics(part, name="metrics.csv"):
    return base_dir(part) / name


def flat_tables_dir(part):
    return base_dir(part) / "tables"


def get_cfl_from_task(part_file):
    """Получить список CFL из task-конфига (единый CFL или cfl_by_scheme)."""
    cfg = load_task_cfg(part_file)
    if "cfl_by_scheme" in cfg:
        return cfg["cfl_by_scheme"]
    return {scheme: cfg["CFL"] for scheme in SCHEMES}


def get_cfl_grid(part_file):
    """Получить единый список CFL (для part3 — из CFL, для part4 — объединённый)."""
    cfg = load_task_cfg(part_file)
    if "CFL" in cfg:
        return sorted(cfg["CFL"])
    if "cfl_by_scheme" in cfg:
        all_cfl = set()
        for cfls in cfg["cfl_by_scheme"].values():
            all_cfl.update(cfls)
        return sorted(all_cfl)
    return []


def get_n_list(part_file):
    """Получить список N из task-конфига."""
    cfg = load_task_cfg(part_file)
    return sorted(cfg.get("N", []))