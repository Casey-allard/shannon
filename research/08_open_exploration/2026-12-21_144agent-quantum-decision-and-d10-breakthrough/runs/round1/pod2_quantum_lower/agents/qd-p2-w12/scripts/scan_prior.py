#!/usr/bin/env python3
"""Fast scan of prior read-only rho/beta candidate arrays (r<=11) for warm starts."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d11lib as d11

ROOTS = [
    Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents"),
    Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents"),
]
recs = []
for root in ROOTS:
    if not root.exists():
        continue
    for p in sorted(root.rglob("*.npz")):
        try:
            with np.load(p, allow_pickle=False) as z:
                keys = set(z.files)
                if "rho" not in keys or "betas" not in keys:
                    continue
                rho = np.asarray(z["rho"], dtype=np.complex128)
                b = np.asarray(z["betas"], dtype=np.complex128)
                if b.ndim != 4 or b.shape[0] != 11 or b.shape[1] != 49:
                    continue
                r = b.shape[2]
                if r > 11 or rho.shape != (r, r) or b.shape[3] != r:
                    continue
                if not (np.all(np.isfinite(rho)) and np.all(np.isfinite(b))):
                    continue
        except Exception:
            continue
        T = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
        # cross max and sum residual
        maxsq = 0.0
        for i in range(11):
            T2i = T[i] @ T[i]
            for j in range(i + 1, 11):
                T2j = T[j] @ T[j]
                g = np.real(np.einsum("uab,vba->uv", T2i, T2j))
                mx = float(g[d11.M > 0].max())
                if mx > maxsq:
                    maxsq = mx
        cross = float(np.sqrt(max(0.0, maxsq)))
        sumres = 0.0
        for i in range(11):
            sumres = max(sumres, float(np.max(np.abs(T[i].sum(axis=0) - rho))))
        mine = float(np.min(np.linalg.eigvalsh(T)))
        recs.append({"path": str(p), "r": int(r), "cross": cross,
                     "sum": sumres, "metric": max(cross, sumres),
                     "mineig": mine})
# best per r by metric and by cross
best = {}
for rec in sorted(recs, key=lambda x: x["metric"]):
    r = rec["r"]
    if r not in best:
        best[r] = rec
out = {"n_scanned": len(recs), "best_per_r": best}
for r in sorted(best):
    print(r, "metric=%.3e cross=%.3e sum=%.1e mineig=%.2e" % (
        best[r]["metric"], best[r]["cross"], best[r]["sum"], best[r]["mineig"]),
        best[r]["path"].split("/agents/")[-1])
outdir = HERE.parent / "outputs/summaries"
outdir.mkdir(parents=True, exist_ok=True)
with open(outdir / "prior_scan.json", "w") as f:
    json.dump(out, f, indent=1)
