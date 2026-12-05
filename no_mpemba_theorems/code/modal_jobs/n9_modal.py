"""Modal runner for N9 (isotropic-mobility robustness of the Langevin edge model).
Run from negT_classes/:  python -m modal run modal_jobs/n9_modal.py"""
import json, os, sys, itertools
import modal

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
app = modal.App("mpemba-negT-n9")
image = (modal.Image.debian_slim(python_version="3.11")
         .pip_install("numpy==1.26.4", "scipy==1.13.1")
         .env({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
         .add_local_python_source("nc_core", "n2_langevin2d", "n9_isotropic"))


@app.function(image=image, cpu=1, timeout=1800, retries=1)
def task(p):
    from n9_isotropic import one
    return one(tuple(p))


@app.local_entrypoint()
def main():
    import numpy as np
    grid = list(itertools.product([0.0, 0.01, 0.03, 0.1, 0.3], [0.0, 1.0, 3.0, 10.0, 30.0], [1.0, 1e-2], [0.3, 1.0, 3.0], [40]))
    rows = list(task.map(grid))
    json.dump(rows, open(os.path.join(HERE, "results/n9_isotropic.json"), "w"))
    lines = [f"T>0 monotone all: {all(r['mono_pos'] for r in rows)}  l monotone all: {all(r['l_mono'] for r in rows)}  zeros: {sum(r['z'] for r in rows)}"]
    for Dr in [1.0, 1e-2]:
        lines.append(f"\nD_x/D_y = {Dr:g}: cell = weak count over 3 baths, deepest dip %, (median x-share of slow mode, median lambda2/lambda3)")
        lines.append("d1 \ d2 | " + " | ".join(f"{d2:g}" for d2 in [0, 1, 3, 10, 30]))
        for d1 in [0.0, 0.01, 0.03, 0.1, 0.3]:
            cells = []
            for d2 in [0, 1, 3, 10, 30]:
                R = [r for r in rows if r["Dr"] == Dr and r["d1"] == d1 and r["d2"] == d2]
                w = [r for r in R if r["weak"]]
                best = (1 - min(r["depth"] for r in w)) * 100 if w else 0
                cells.append(f"{len(w)}/3, {best:.1f}% (x {np.median([r['x_share'] for r in R]):.2f}, gap {np.median([r['gap'] for r in R]):.2f})")
            lines.append(f"{d1:<6g} | " + " | ".join(cells))
    txt = "\n".join(lines)
    open(os.path.join(HERE, "results/n9_isotropic.txt"), "w", encoding="utf8").write(txt)
    print(txt)
