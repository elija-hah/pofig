#!/usr/bin/env python3
"""scripts/postprocess.py — ОДИН файл обработки (п.1.6):
   заполняет results/table.csv и строит рисунки в results/.
   Читает все output/**/metrics.csv (flat_csv-режим runTask).
   ВНИМАНИЕ v1: ingeste только flat_csv; per_test-режим (15a/part2)
   и разделы 2,3,4 (линейный перенос, «крест», roe/osher/hll)
   подключим, когда эти расчёты появятся.
"""
import glob, platform, subprocess, sys
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
OUT  = ROOT / "output"
RES  = ROOT / "results"

# --- словари задания (п.1.7): внутреннее имя -> имя в table.csv ---
SCHEME_MAP = {
    "godunov":"godunov", "godunov_kolgan":"gk", "godunov_kolgan_rodionov":"gkr",
    "semenov":"semenov", "eno3":"eno3", "weno5":"weno5",
    "maccormack":"maccormack", "maccormack_scalar":"maccormack",
    "advection":"semenov", "cross":"cross_q0",
}
TEST_MAP = {
    "smooth_entropy":"smooth", "sod":"sod",
    "toro1_lec":"toro1","toro2_lec":"toro2","toro3_lec":"toro3",
    "toro4_lec":"toro4","toro5_lec":"toro5",
    "lin_sine":"lin_sine","hopf":"hopf","recon_sin":"recon_sin",
    "adv_step":"adv_step","adv_sin2":"adv_sin2",
}
def sname(x): return SCHEME_MAP.get(str(x), str(x))
def tname(x): return TEST_MAP.get(str(x), str(x))

def collect_rows():
    rows = []
    for m in sorted(glob.glob(str(OUT / "**" / "metrics.csv"), recursive=True)):
        df = pd.read_csv(m)
        if "l1" not in df.columns: continue          # не наш формат
        for _, r in df.iterrows():
            sch = str(r["scheme"]); rm = str(r.get("recon_mode",""))
            if sch == "advection" and rm in ("godunov","minmod","vanleer"):
                sch = "lin_" + rm
            rows.append({
                "scheme": sname(sch),
                "flux":   str(r.get("flux","none")),
                "test":   tname(r["test"]),
                "N": int(r["N"]), "CFL": r["CFL"],
                "t_end": r.get("t_end", np.nan),
                "L1": r["l1"], "Linf": r.get("linf", np.nan),
                "cpu_s": r["time_s"], "steps": int(r["steps"]),
                "TV_growth": r.get("tv_growth", np.nan),
            })
    return pd.DataFrame(rows)

def write_table(df):
    RES.mkdir(exist_ok=True)
    cols = ["scheme","flux","test","N","CFL","t_end","L1","Linf","cpu_s","steps","TV_growth"]
    df[cols].to_csv(RES/"table.csv", index=False)
    print(f"[table.csv] {len(df)} строк -> {RES/'table.csv'}")

def plot_profiles(test, n_target=200):
    """Один рисунок results/<test>/<test>.png: профили всех схем vs точное."""
    sols = glob.glob(str(OUT / "**" / test / "**" / "solution.csv"), recursive=True)
    if not sols: return
    ex = glob.glob(str(OUT / "**" / test / "exact.csv"), recursive=True)
    fig, axes = plt.subplots(1,3, figsize=(15,4.5))
    for f in sols:
        p = Path(f); parts = p.parts
        sch = parts[-3] if len(parts)>=3 else "x"
        n = int(parts[-2].split("_")[0][1:]) if parts[-2].startswith("N") else 0
        if n != n_target: continue
        d = pd.read_csv(f)
        for a,c in zip(axes,["rho","u","p"]): a.plot(d["x"], d[c], lw=1.2, label=sname(sch))
    if ex:
        e = pd.read_csv(ex[0])
        for a,c in zip(axes,["rho","u","p"]): a.plot(e["x"], e[c], "k--", lw=1.5, label="exact")
    for a,c in zip(axes,["ρ","u","p"]): a.set_ylabel(c); a.legend(fontsize=8); a.grid(alpha=.3)
    (RES/test).mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(RES/test/f"{test}.png", dpi=150); plt.close()
    print(f"[fig] {RES/test/f'{test}.png'}")

def plot_work_precision(test):
    """results/compare/work_precision_<test>.png: L1 vs cpu_s, log-log, ломаная по N."""
    df = pd.read_csv(RES/"table.csv")
    df = df[df["test"]==test].dropna(subset=["cpu_s","L1"])
    if df.empty: return
    fig, ax = plt.subplots(figsize=(7,5))
    for sch, g in df.groupby("scheme"):
        g = g.sort_values("N")
        ax.plot(g["cpu_s"], g["L1"], "o-", label=sch)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("cpu_s"); ax.set_ylabel(r"$\|e\|_1$")
    ax.set_title(f"погрешность–время: {test}"); ax.legend(fontsize=8); ax.grid(alpha=.3)
    (RES/"compare").mkdir(parents=True, exist_ok=True)
    plt.tight_layout(); plt.savefig(RES/"compare"/f"work_precision_{test}.png", dpi=150); plt.close()
    print(f"[fig] {RES/'compare'/f'work_precision_{test}.png'}")

def write_machine():
    (RES/"compare").mkdir(parents=True, exist_ok=True)
    cpu = platform.processor() or "unknown"
    try:
        model = Path("/proc/cpuinfo").read_text().split("model name")[1].split(":")[1].split("\n")[0].strip()
    except Exception:
        model = cpu
    nproc = subprocess.run(["nproc"], capture_output=True, text=True).stdout.strip() or "?"
    (RES/"compare"/"machine.txt").write_text(
        f"OS: {platform.system()} {platform.release()}\n"
        f"CPU: {model}\ncores: {nproc}\npython: {sys.version.split()[0]}\n"
        f"build: Release -O3 -DNDEBUG, single thread\n")
    print(f"[file] {RES/'compare'/'machine.txt'}")

def write_conclusions():
    p = RES/"compare"/"conclusions.md"
    if p.exists(): return   # не перетирать ручной текст
    p.write_text("# Выводы\n\n"
        "Заполняется после всех расчётов обязательной части.\n"
        "По диаграммам work_precision_*.png: схема, ломаная которой ниже,\n"
        "достигает заданной точности быстрее.\n")

def main():
    df = collect_rows()
    if df.empty:
        print("Нет данных metrics.csv — сначала выполните run_all.sh (шаги 1–3)."); return 1
    write_table(df)
    for t in ["sod","smooth","toro1","toro2","toro3","toro4","toro5"]:
        plot_profiles(t)
    for t in ["smooth","sod"]:
        plot_work_precision(t)
    write_machine(); write_conclusions()
    print("=== postprocess готово ===")
    return 0

if __name__ == "__main__":
    sys.exit(main())