#!/usr/bin/env python3
"""Общие пути и имена тестов для точного решателя (prac15)."""

from pathlib import Path

ROOT = Path(__file__).parent.parent.parent
CFG  = ROOT / "config"
OUT  = ROOT / "output"
EXE  = ROOT / "build" / "main"
TMP  = ROOT / "build" / "tmp"

# Имена тестов = имена конфигов в config/tests/ и имена папок вывода
TESTS = ["toro1", "toro2", "toro3", "toro4", "toro5"]

TITLES = {
    "toro1": "Тест 1: Sod (распад разрыва)",
    "toro2": "Тест 2: Две волны разрежения",
    "toro3": "Тест 3: Левая половина Вудворда-Колеллы",
    "toro4": "Тест 4: Правая половина Вудворда-Колеллы",
    "toro5": "Тест 5: Столкновение ударных волн",
}

def test_cfg(name):
    """Путь к базовому конфигу теста."""
    return CFG / "tests" / f"{name}.json"

def data_dir(name):
    return OUT / "exact" / "data" / name

def plots_dir(kind):
    return OUT / "exact" / "plots" / kind

def normalize(arg):
    """'toro1.json' или 'toro1' -> 'toro1' (если валидный)."""
    name = arg[:-5] if arg.endswith(".json") else arg
    return name if name in TESTS else None