import json, sys, numpy as np
rows = [r for r in json.load(open(sys.argv[1])) if "skip" not in r]
ens = sorted(set(r["ens"] for r in rows), key=lambda e: [r["ens"] for r in rows].index(e))
def f(x): return f"{np.mean(x)*100:.1f}%" if len(x) else "-"
print("| ensemble | n | l monotone | a2 monotone on β>0 | weak at β>0 | zeros β>0 / β<0 / cold | hot-side sign fixed | weak at β<0 | E-crossing β>0 pairs | E-crossing with β_h<0 |")
print("|---|---|---|---|---|---|---|---|---|---|")
for e in ens:
    R = [r for r in rows if r["ens"] == e]
    print(f"| {e} | {len(R)} | {f([r['l_mono'] for r in R])} | {f([r['mono_pos'] for r in R])} | {f([r['weak_pos'] for r in R])} | "
          f"{sum(r['z_pos']>0 for r in R)} / {sum(r['z_neg']>0 for r in R)} / {sum(r['z_cold']>0 for r in R)} | {f([r['hot_sign_fixed'] for r in R])} | "
          f"{f([r['weak_all'] for r in R])} | {f([r['Ecross_pos'] for r in R])} | {f([r['Ecross_neg'] for r in R])} |")
print("degenerate slow modes:", sum(r['degen'] for r in rows))
W = [r for r in rows if r["weak_all"]]
if W:
    q = lambda k: np.quantile([r[k] for r in W], [0, .1, .5, .9, 1]).round(3)
    print("weak: beta_c W", q("bcW")); print("weak: depth min|a|/|a(bc)| ", q("depth"))
print("\nby bath (rand_spread):")
for b in [0.3, 1, 3, 10]:
    R = [r for r in rows if r["ens"] == "rand_spread" and r["bbW"] == b]; print(" bbW", b, len(R), f([r['weak_all'] for r in R]))
print("by N (rand_spread):")
for N in [2, 3, 4, 6, 8]:
    R = [r for r in rows if r["ens"] == "rand_spread" and r["N"] == N]; print(" N", N, len(R), f([r['weak_all'] for r in R]))
print("delta scan:")
for d in [0.0, 0.1, 0.3, 1.0, 3.0]:
    R = [r for r in rows if r["ens"] == "delta_scan" and r.get("delta") == d]; print(" delta", d, len(R), f([r['weak_all'] for r in R]))
print("mechanism (rand_spread + rand_unif + delta_scan): weak rate | slow spin != strong-field spin vs ==")
R = [r for r in rows if r["ens"] in ("rand_spread", "rand_unif", "delta_scan") and r["N"] > 1]
print("  mismatch:", f([r['weak_all'] for r in R if r['mismatch']]), sum(r['mismatch'] for r in R),
      " match:", f([r['weak_all'] for r in R if not r['mismatch']]), sum(not r['mismatch'] for r in R))
print("by phi:", {p: f([r['weak_all'] for r in rows if r['phi']==p and r['ens']=='rand_spread']) for p in ['glauber','metro','sym']})
