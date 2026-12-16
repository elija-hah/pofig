#include "runner/task_runner.h"
#include <iostream>
int main(int argc, char* argv[]) {
    if (argc < 2) { std::cerr << "usage: run_task <task.json> [config_root]\n"; return 1; }
    std::string root = (argc > 2) ? argv[2] : "config";
    try { return runTask(readTaskConfig(argv[1]), root); }
    catch (const std::exception& e) { std::cerr << "Ошибка: " << e.what() << "\n"; return 1; }
}