"""N9e (Modal): resolve the jump between D_x/D_y = 1 and 0.5 (d1 = 0, d2 = 1, beta_b W = 1, n = 60)."""
import json, os, sys
import modal
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
app = modal.App("mpemba-negT-n9e")
image = (modal.Image.debian_slim(python_version="3.11").pip_install("numpy==1.26.4", "scipy==1.13.1")
         .env({"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2"})
         .add_local_python_source("nc_core", "n2_langevin2d", "n9c_cold"))

@app.function(image=image, cpu=2, timeout=3600, retries=1)
def run(p):
    from n9c_cold import grid_case
    return grid_case(tuple(p))

@app.local_entrypoint()
def main():
    DR = [1.2, 1.1, 1.05, 1.0, 0.98, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5]
    rows = list(run.map([(0.0, 1.0, d, 1.0, 60) for d in DR]))
    json.dump(rows, open(os.path.join(HERE, "results/n9e_jump.json"), "w"))
    L = ["D_x/D_y | turn | dip % | lambda2 | lambda3 | x-share of mode 2 | x-share of mode 3"]
    for r in rows:
        L.append(f"{r['Dr']:<7} | {r['weak']} | {(1-r['depth'])*100 if r['weak'] else 0:.1f} | {r['lam2']:.5f} | {r['lam3']:.5f} | {r['xshare_u']:.3f} | {r['xshare3_u']:.3f}")
    txt = "\n".join(L); open(os.path.join(HERE, "results/n9e_jump.txt"), "w", encoding="utf8").write(txt); print(txt)
