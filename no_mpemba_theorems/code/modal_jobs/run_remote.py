"""Generic Modal runner: copies negT_classes/ (code + results, minus big .npy) into the container, runs one script there,
prints its stdout, and writes back any files it created or changed under results/.
Usage (from negT_classes/):  python -m modal run modal_jobs/run_remote.py --script n10_channels.py [--args "..."] [--cpu 2]"""
import os, sys, time
import modal
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
app = modal.App("mpemba-negT-remote")
image = (modal.Image.debian_slim(python_version="3.11").pip_install("numpy==1.26.4", "scipy==1.13.1")
         .env({"PYTHONUTF8": "1"})
         .add_local_dir(HERE, "/work", ignore=["*.npy", "__pycache__", "modal_jobs"]))

@app.function(image=image, cpu=8, timeout=7200)
def go(script, args):
    import subprocess, glob
    os.chdir("/work")
    before = {p: os.path.getmtime(p) for p in glob.glob("results/*")}
    t0 = time.time()
    proc = subprocess.run([sys.executable, script] + (args.split() if args else []), capture_output=True, text=True)
    out = {}
    for p in glob.glob("results/*"):
        if p not in before or os.path.getmtime(p) > before[p]:
            out[p] = open(p, "rb").read()
    return proc.stdout, proc.stderr[-4000:], proc.returncode, out, time.time() - t0

@app.local_entrypoint()
def main(script: str, args: str = ""):
    stdout, stderr, rc, files, dt = go.remote(script, args)
    print(stdout)
    if rc != 0:
        print("STDERR:", stderr)
    for p, b in files.items():
        open(os.path.join(HERE, p), "wb").write(b)
    print(f"[remote rc={rc}, {dt:.0f} s, wrote back: {sorted(files)}]")
