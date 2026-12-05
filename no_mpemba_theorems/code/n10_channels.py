"""N10: is 'competing channels' the general mechanism? In the g < 0 trap (V = k1 x^2 + k2 y^2 + |g| x^2 y^2 + quartics,
no theorem on either side), positive-T weak effects should need x slow (the coordinate whose spread is opposed by the
coupling as y spreads) ... or y slow, symmetrically (x^2 y^2 couples both ways). Prediction: weak at T > 0 needs the
slow coordinate to be the softer one (its own field weak vs the coupling channel)."""
import json, numpy as np
rows = [r for r in json.load(open("results/n2_modal_n30.json")) if r["ens"] == "neg"]
for r in rows:
    k1, k2, c1, c2, g, D1, D2 = r["params"]
    slow_k = k1 if r["slow"] == 1 else k2           # quadratic stiffness of the slow coordinate
    fast_k = k2 if r["slow"] == 1 else k1
    r["soft_slow"] = slow_k < fast_k
    r["slow_k_over_g"] = slow_k / abs(g)
    r["Dratio"] = min(D1, D2) / max(D1, D2)
W = [r for r in rows if r["weak_pos"]]
print(f"g<0 ensemble: {len(rows)} instances, weak at T>0: {len(W)}, strong zeros at T>0: {sum(r['z_pos']>0 for r in rows)}")
print(f"  weak T>0 cases with the slow coordinate softer than the fast one: {sum(r['soft_slow'] for r in W)}/{len(W)}  (base rate {np.mean([r['soft_slow'] for r in rows]):.2f})")
for lo, hi in [(0, .05), (.05, .2), (.2, .5), (.5, 1), (1, 3)]:
    R = [r for r in rows if lo <= r["slow_k_over_g"] < hi]
    print(f"  slow stiffness / |g| in [{lo},{hi}): weak T>0 {sum(r['weak_pos'] for r in R)}/{len(R)}")
for lo, hi in [(0, .01), (.01, .1), (.1, 1.01)]:
    R = [r for r in rows if lo <= r["Dratio"] < hi]
    print(f"  mobility ratio in [{lo},{hi}): weak T>0 {sum(r['weak_pos'] for r in R)}/{len(R)}")
print("  weak T>0 cases (slow k/|g|, fast k/|g|, D ratio, beta_b W):")
for r in W:
    k1, k2, c1, c2, g, D1, D2 = r["params"]
    sk, fk = (k1, k2) if r["slow"] == 1 else (k2, k1)
    print(f"    {sk/abs(g):.3f}  {fk/abs(g):.3f}  {r['Dratio']:.3g}  {r['bbW']}")
