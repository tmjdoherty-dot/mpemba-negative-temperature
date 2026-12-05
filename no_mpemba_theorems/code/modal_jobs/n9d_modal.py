"""N9d (Modal): how much mobility anisotropy the Langevin edge model needs. D_x/D_y in {1, .5, .3, .1, .03, .01},
d1 in {0, .01, .03}, d2 in {1, 3}, beta_b W in {0.3, 1, 3}, n = 60 and 90, sparse backward solver."""
import json, os, sys, itertools
import modal
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
app = modal.App("mpemba-negT-n9d")
image = (modal.Image.debian_slim(python_version="3.11").pip_install("numpy==1.26.4", "scipy==1.13.1")
         .env({"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2"})
         .add_local_python_source("nc_core", "n2_langevin2d", "n9c_cold"))

@app.function(image=image, cpu=2, timeout=3600, retries=1)
def run(p):
    from n9c_cold import grid_case
    return grid_case(tuple(p))

@app.local_entrypoint()
def main():
    import numpy as np
    DR = [1.0, 0.5, 0.3, 0.1, 0.03, 0.01]
    grid = list(itertools.product([0.0, 0.01, 0.03], [1.0, 3.0], DR, [0.3, 1.0, 3.0], [60, 90]))
    rows = list(run.map(grid))
    json.dump(rows, open(os.path.join(HERE, "results/n9d_anisotropy.json"), "w"))
    L = [f"T>0 monotone all: {all(r['mono_pos'] for r in rows)}  l monotone all: {all(r['l_mono'] for r in rows)}  zeros: {sum(r['z'] for r in rows)}  max resid/lambda2 {max(r['resid'] for r in rows):.1e}",
         "cell = deepest dip % over the 3 baths, n=60 / n=90 ('-' = no turn at any bath); [turning baths at n=90]"]
    for d2 in [1.0, 3.0]:
        L.append(f"\nd2 = {d2}: rows D_x/D_y, cols d1 = 0 | 0.01 | 0.03")
        for Dr in DR:
            cells = []
            for d1 in [0.0, 0.01, 0.03]:
                out = []
                for n in (60, 90):
                    R = [r for r in rows if r["d1"] == d1 and r["d2"] == d2 and r["Dr"] == Dr and r["n"] == n and r["weak"]]
                    out.append(f"{(1-min(r['depth'] for r in R))*100:.1f}" if R else "-")
                nb = sum(r["weak"] for r in rows if r["d1"] == d1 and r["d2"] == d2 and r["Dr"] == Dr and r["n"] == 90)
                cells.append(f"{out[0]}/{out[1]} [{nb}/3]")
            L.append(f"  {Dr:<5g} | " + " | ".join(cells))
    txt = "\n".join(L); open(os.path.join(HERE, "results/n9d_anisotropy.txt"), "w", encoding="utf8").write(txt); print(txt)
