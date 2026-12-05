import json, sys, numpy as np
rows = json.load(open(sys.argv[1]))
f = lambda x: f"{np.mean(x)*100:.1f}%" if len(x) else "-"
print("| ensemble | n | l monotone | a2 monotone on β>0 | weak at β>0 | zeros β>0 / β<0 / cold | hot-side sign fixed | weak on whole hot side |")
print("|---|---|---|---|---|---|---|---|")
for e in ["C+", "C+wide", "sep", "neg", "liu1d"]:
    R = [r for r in rows if r["ens"] == e]
    if not R: continue
    print(f"| {e} | {len(R)} | {f([r['l_mono'] for r in R])} | {f([r['mono_pos'] for r in R])} | {f([r['weak_pos'] for r in R])} | "
          f"{sum(r['z_pos']>0 for r in R)} / {sum(r['z_neg']>0 for r in R)} / {sum(r['z_cold']>0 for r in R)} | {f([r['hot_sign_fixed'] for r in R])} | {f([r['weak_all'] for r in R])} |")
C = [r for r in rows if r["ens"] in ("C+", "C+wide")]
for lo, hi in [(0, .01), (.01, .03), (.03, .1), (.1, .2), (.2, .5), (.5, 2.1)]:
    R = [r for r in C if lo <= r["d1"] < hi]
    Rs = [r for r in R if r["slow"] == 1]; Rf = [r for r in R if r["slow"] == 2]
    print(f" d1 in [{lo},{hi}): weak (x slow) {f([r['weak_all'] for r in Rs])} of {len(Rs)}; (y slow) {f([r['weak_all'] for r in Rf])} of {len(Rf)}")
W = [r for r in C if r["weak_all"]]
if W:
    print(" weak beta_c W", np.quantile([r['bcW'] for r in W], [0, .5, 1]).round(2), " depth", np.quantile([r['depth'] for r in W], [0, .1, .5, 1]).round(3))
    print(" weak: d1 max", max(r['d1'] for r in W), " d2 range", min(r['d2'] for r in W), max(r['d2'] for r in W))
