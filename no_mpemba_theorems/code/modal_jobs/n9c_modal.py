"""N9c (Modal): validate the sparse backward solver, then redo the cold isotropic scan at n = 60 and 90."""
import json, os, sys, itertools
import modal
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
app = modal.App("mpemba-negT-n9c")
image = (modal.Image.debian_slim(python_version="3.11").pip_install("numpy==1.26.4", "scipy==1.13.1")
         .env({"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2"})
         .add_local_python_source("nc_core", "n2_langevin2d", "n9c_cold"))

@app.function(image=image, cpu=2, timeout=3600, retries=1)
def val(p):
    from n9c_cold import validate
    return validate(tuple(p))

@app.function(image=image, cpu=2, timeout=3600, retries=1)
def run(p):
    from n9c_cold import grid_case
    return grid_case(tuple(p))

@app.local_entrypoint()
def main(part: str = "both"):
    if part in ("both", "val"):
        V = list(val.map([(0.01, 3.0, 1.0, b, 40) for b in [0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0]]))
        print("validation (dense v/sqrt(pi) vs sparse backward):")
        for v in V: print(f"  beta_b W {v['bbW']:>5}: |lambda2 rel diff| {v['lam_rel']:.2e}, max |l diff| {v['l_maxdiff']:.2e}")
    if part in ("both", "run"):
        import numpy as np
        grid = list(itertools.product([0.0, 0.01, 0.03, 0.1], [3.0, 10.0, 30.0, 100.0], [1.0], [3.0, 10.0, 30.0, 100.0, 300.0], [60, 90]))
        rows = list(run.map(grid))
        json.dump(rows, open(os.path.join(HERE, "results/n9c_cold.json"), "w"))
        L = [f"T>0 monotone all: {all(r['mono_pos'] for r in rows)}  l monotone all: {all(r['l_mono'] for r in rows)}  zeros: {sum(r['z'] for r in rows)}  max const err {max(r['const_err'] for r in rows):.1e}  max resid/lambda2 {max(r['resid'] for r in rows):.1e}",
             "isotropic D (sparse backward solver). cell = dip % at n=60 / n=90 ('-' = no turn); gap = lambda2/lambda3 (n=90); inv = |beta_c|/beta_b (n=90)"]
        for d1 in [0.0, 0.01, 0.03, 0.1]:
            L.append(f"\nd1 = {d1}:  rows beta_b W, cols d2 = 3 | 10 | 30 | 100")
            for bbw in [3.0, 10.0, 30.0, 100.0, 300.0]:
                cells = []
                for d2 in [3.0, 10.0, 30.0, 100.0]:
                    c = {r["n"]: r for r in rows if r["d1"] == d1 and r["d2"] == d2 and r["bbW"] == bbw}
                    f = lambda r: f"{(1-r['depth'])*100:.1f}" if r["weak"] else "-"
                    inv = f"{c[90]['inv']:.2f}" if c[90].get("weak") else "-"
                    cells.append(f"{f(c[60])}/{f(c[90])} (gap {c[90]['gap']:.2f}, inv {inv})")
                L.append(f"  {bbw:<5g} | " + " | ".join(cells))
        txt = "\n".join(L); open(os.path.join(HERE, "results/n9c_cold.txt"), "w", encoding="utf8").write(txt); print(txt)
