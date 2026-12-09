#!/usr/bin/env python3
import os, sys, json, subprocess, re, csv
from pathlib import Path
import matplotlib.pyplot as plt

ROOT = Path(__file__).parent.parent
EXE = ROOT / "build" / "run_schemes"
CFG = ROOT / "config"
OUT = ROOT / "output" / "data" / "schemes"
PLOTS = ROOT / "output" / "plots" / "cfl"

def key(d, s):
    for k in d:
        if s in k: return k
    return s

def run_get_csv(test, scheme, cfl, n):
    cfg = json.load(open(CFG / test))
    cfg[key(cfg,"scheme")] = scheme
    cfg[key(cfg,"cfl")] = cfl
    cfg[key(cfg,"n_cells")] = n
    tmp = CFG / f"tmp_{test}"
    json.dump(cfg, open(tmp,'w'), indent=2)
    try:
        r = subprocess.run([str(EXE), str(tmp)],
                          capture_output=True, text=True, timeout=60)
        m = re.search(r"Записан:\s*(.+\.csv)", r.stdout)
        if m and os.path.exists(m.group(1).strip()):
            return m.group(1).strip()
    finally:
        if tmp.exists(): tmp.unlink()
    return None

def read(p):
    with open(p) as f:
        rows = list(csv.DictReader(f))
    return [float(r['x']) for r in rows], [float(r['rho']) for r in rows]

def main():
    if len(sys.argv) < 5:
        print("Использование: python3 plot_cfl.py <test.json> <scheme> <n> <cfl1> [cfl2] ...")
        print("Пример: python3 plot_cfl.py test1.json godunov_kolgan 400 0.6 0.9")
        sys.exit(1)
    test, scheme, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
    cfls = [float(x) for x in sys.argv[4:]]
    PLOTS.mkdir(parents=True, exist_ok=True)
    plt.figure(figsize=(10,6))
    colors = ['blue','red','green','orange','purple','brown']
    for i, cfl in enumerate(cfls):
        csv_p = run_get_csv(test, scheme, cfl, n)
        if csv_p:
            x, rho = read(csv_p)
            plt.plot(x, rho, label=f'CFL={cfl}', color=colors[i % len(colors)], linewidth=1.5)
    plt.xlabel('x'); plt.ylabel('rho')
    plt.title(f'{test}, {scheme}, N={n}')
    plt.legend(); plt.grid(alpha=0.3)
    out = PLOTS / f"{test.replace('.json','')}_{scheme}_N{n}.png"
    plt.savefig(out, dpi=150); plt.close()
    print(f"Сохранён: {out}")

if __name__ == "__main__":
    main()