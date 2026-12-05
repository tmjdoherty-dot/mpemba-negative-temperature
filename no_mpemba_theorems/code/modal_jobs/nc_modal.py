"""Modal runner for N1 (spins), N1b (two spins), N2 (2D Langevin) and N2c (grid convergence of N2 weak cases).
Run from negT_classes/:  python -m modal run modal_jobs/nc_modal.py --part all"""
import json, os, sys, time
import modal

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
app = modal.App("mpemba-negT-classes")
image = (modal.Image.debian_slim(python_version="3.11")
         .pip_install("numpy==1.26.4", "scipy==1.13.1")
         .env({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
         .add_local_python_source("nc_core", "n1_spins", "n2_langevin2d"))


@app.function(image=image, cpu=1, timeout=3600, retries=1)
def batch(kind, jobs):
    out = []
    if kind == "n1":
        from n1_spins import run_one
    else:
        from n2_langevin2d import run_one
    for j in jobs:
        try:
            out.append(run_one(tuple(j)))
        except Exception as e:
            out.append(dict(error=repr(e), job=list(j)))
    return out


def chunks(L, m):
    return [L[i:i + m] for i in range(0, len(L), m)]


@app.local_entrypoint()
def main(part: str = "all"):
    t0 = time.time()
    if part in ("all", "n1"):
        counts = dict(rand_spread=3000, rand_unif=2000, delta_scan=2000, ring_unif=120, ring_defect=400,
                      ring_fielddefect=400, ctrl_indep=1000, ctrl_meanfield=600)
        jobs = []
        for e, (ens, m) in enumerate(counts.items()):
            for k in range(m):
                jobs.append((ens, k, 1_000_000 * (e + 1) + k))
        res = [r for b in batch.map(["n1"] * 200, chunks(jobs, 48)) for r in b]
        json.dump(res, open(os.path.join(HERE, "results/n1_modal.json"), "w"))
        print("n1", len(res), f"{time.time() - t0:.0f} s")
    if part in ("all", "n2"):
        counts = {"C+": 1500, "C+wide": 500, "sep": 500, "neg": 800, "liu1d": 500}
        jobs = []
        for e, (ens, m) in enumerate(counts.items()):
            for k in range(m):
                jobs.append((ens, k, 7_000_000 * (e + 1) + k, 30 if ens != "liu1d" else 200))
        cs = chunks(jobs, 10)
        res = [r for b in batch.map(["n2"] * len(cs), cs) for r in b]
        json.dump(res, open(os.path.join(HERE, "results/n2_modal_n30.json"), "w"))
        print("n2", len(res), f"{time.time() - t0:.0f} s")
    if part in ("all", "n2c"):
        rows = json.load(open(os.path.join(HERE, "results/n2_modal_n30.json")))
        weak = [r for r in rows if r.get("weak_all")]
        # same seeds (same potential) at finer grids; plus 60 non-weak C+ cases near the boundary as a check
        near = [r for r in rows if r.get("ens") == "C+" and not r.get("weak_all") and r.get("d1", 9) < 0.05][:60]
        jobs = []
        for r in weak + near:
            e = ["C+", "C+wide", "sep", "neg", "liu1d"].index(r["ens"])
            for n in (45, 60):
                jobs.append((r["ens"], r["k"], 7_000_000 * (e + 1) + r["k"], n))
        cs = chunks(jobs, 2)
        res = [x for b in batch.map(["n2"] * len(cs), cs) for x in b]
        json.dump(res, open(os.path.join(HERE, "results/n2c_modal.json"), "w"))
        print("n2c", len(res), f"{time.time() - t0:.0f} s")
