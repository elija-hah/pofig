#!/usr/bin/env python3
import os, sys, json, subprocess, re, csv
from pathlib import Path

ROOT = Path(__file__).parent.parent
EXE = ROOT / "build" / "run_schemes"
CFG = ROOT / "config"
OUT = ROOT / "output" / "data"

SCHEMES = ["godunov", "godunov_kolgan", "godunov_kolgan_rodionov"]
TESTS = [f"test{i}.json" for i in range(1, 6)]
CFLS = [0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1]
NS = [200, 400, 800]

def key(d, s):
    for k in d:
        if s in k: return k
    return s

def tv_csv(p):
    with open(p) as f:
        r = [float(x['rho']) for x in csv.DictReader(f)]
    return sum(abs(r[i+1]-r[i]) for i in range(len(r)-1))

def exact_tv(test_json):
    """Находит TV точного решения по полю name в JSON."""
    cfg = json.load(open(CFG / test_json))
    name = cfg.get(key(cfg, "name"), "").strip()
    if not name:
        return None
    f = OUT / "distributions" / f"{name}.csv"
    if f.exists():
        return tv_csv(f)
    return None

def run(test, scheme, cfl, n):
    cfg = json.load(open(CFG / test))
    cfg[key(cfg,"scheme")] = scheme
    cfg[key(cfg,"cfl")] = cfl
    cfg[key(cfg,"n_cells")] = n
    tmp = CFG / f"tmp_{test}"
    json.dump(cfg, open(tmp,'w'), indent=2)
    try:
        r = subprocess.run([str(EXE), str(tmp)],
                          capture_output=True, text=True, timeout=120)
        out = r.stdout + r.stderr
        if r.returncode != 0 or 'nan' in out.lower() or 'inf' in out.lower():
            return {"ok": False}
        l1 = re.search(r"Ошибка L1:\s*([\d.eE+-]+)", out)
        pos = re.search(r"Замен положительности:\s*(\d+)", out)
        cm = re.search(r"Записан:\s*(.+\.csv)", out)
        tv = None
        if cm and os.path.exists(cm.group(1).strip()):
            tv = tv_csv(cm.group(1).strip())
        return {"ok": True,
                "l1": float(l1.group(1)) if l1 else None,
                "pos": int(pos.group(1)) if pos else None,
                "tv": tv}
    except:
        return {"ok": False}
    finally:
        if tmp.exists(): tmp.unlink()

def tbl(title, hdr, rows):
    print(f"\n{title}")
    w = [len(h) for h in hdr]
    for r in rows:
        for i,c in enumerate(r): w[i] = max(w[i], len(str(c)))
    fmt = " | ".join(f"{{:<{x}}}" for x in w)
    print(fmt.format(*hdr))
    print("-+-".join("-"*x for x in w))
    for r in rows: print(fmt.format(*[str(c) for c in r]))

def main():
    if not EXE.exists():
        print("Соберите проект: cd build && cmake .. && make"); sys.exit(1)

    print("TV точного решения из output/data/distributions/:")
    tv_ex = {}
    for t in TESTS[:4]:
        v = exact_tv(t)
        tv_ex[t] = v
        name = json.load(open(CFG / t)).get(key(json.load(open(CFG / t)),"name"),"").strip()
        print(f"  {t} (name={name}): TV = {v}")

    for n in NS:
        print(f"\n{'='*70}\nN = {n}\n{'='*70}")
        for scheme in SCHEMES:
            rows_tv, rows_l1, rows_pos = [], [], []
            for t in TESTS[:4]:
                rtv = [t.replace(".json","")]
                rl1 = [t.replace(".json","")]
                rpos = [t.replace(".json","")]
                for cfl in CFLS:
                    m = run(t, scheme, cfl, n)
                    if not m["ok"]:
                        rtv.append("CRASH"); rl1.append("CRASH"); rpos.append("CRASH")
                    else:
                        rtv.append(f"{m['tv']:.4f}" if m['tv'] else "N/A")
                        rl1.append(f"{m['l1']:.6g}" if m['l1'] else "N/A")
                        rpos.append(str(m['pos']) if m['pos'] is not None else "N/A")
                rows_tv.append(rtv); rows_l1.append(rl1); rows_pos.append(rpos)
            tbl(f"[{scheme}] TV+", ["Тест"]+[str(c) for c in CFLS], rows_tv)
            tbl(f"[{scheme}] L1",  ["Тест"]+[str(c) for c in CFLS], rows_l1)
            tbl(f"[{scheme}] pos", ["Тест"]+[str(c) for c in CFLS], rows_pos)

            print(f"\n  CFL_max для {scheme} (критерий TV+ <= 1.02*TV_exact):")
            for t in TESTS[:4]:
                tv = tv_ex[t]
                if tv is None:
                    print(f"    {t}: TV_exact не найден, пропускаем")
                    continue
                thr = 1.02 * tv
                cfl_max = None
                for cfl in CFLS:
                    m = run(t, scheme, cfl, n)
                    if m["ok"] and m["tv"] is not None and m["tv"] <= thr:
                        cfl_max = cfl
                    elif m["ok"] and m["tv"] is not None:
                        break
                print(f"    {t}: TV_exact={tv:.4f}, порог={thr:.4f}, CFL_max={cfl_max}")

if __name__ == "__main__":
    main()