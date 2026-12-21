# R2 W08 summary — polish residuals (authoritative common.verify_ensemble)

**No residual < 1e-12; no m=11 witness; no official povm_code manifest.** All improved arrays are numerical non-certificates (`witness: false`).

| candidate | baseline residual_metric | polished residual_metric | factor | polished sum_residual | min eig beta |
|---|---:|---:|---:|---:|---:|
| W05 r=5 cplx | 4.86170e-05 | 3.72578e-05 | 1.30× | 1.11e-16 | +4.079e-03 |
| W02 PGD r=3 uniform | 7.13995e-04 | 8.05551e-05 | 8.86× | 1.67e-16 | +6.771e-03 |
| W07 s=2 r=9 | 3.70466e-04 | 1.58128e-05 | 23.4× | 5.55e-17 | +2.174e-03 |
| W07 s=2 r=10 | 3.63588e-04 | 1.49031e-05 | 24.4× | 4.16e-17 | +1.842e-03 |
| W07 s=2 r=11 | 3.33417e-04 | 1.19314e-05 | 27.9× | 2.78e-17 | +1.747e-03 |
| W07 s=2 r=12 | 2.34612e-04 | 1.05970e-05 | 22.1× | 5.55e-17 | +1.576e-03 |
| GNS r=16 (d=4, Gu formula) | 2.29078e-05 | 9.75506e-06 | 2.35× | 4.16e-17 | +9.697e-06 |

Best overall: **gns_r16, 9.75505945623823e-06** (`outputs/improved/gns_r16.npz`).
GNS formula used: upper-W08 `falsifier.py` G_u (no conjugation change); baseline normalized 2.2907783e-05 (matches lead Gu). The lead's `Gc` (3.26358e-05) was not used.

Method: exact β-space gradient `G_i^u = Σ_{j≠i}Σ_{v~u} ½{β_i^u,(β_j^v)²}` with projected-gradient descent and retraction to {β⪰0, Σ_uβ_i^u=ρ common, Trρ=1} by batched PSD clipping + linear sum equalisation; deterministic backtracking (30/25/12/6 steps). Random zero-sum Hermitian directional perturbation probes at each start: nonzero gradient norm at all starts (not local minima); negative sampled curvature for W05 and W07 r9–12, positive for W02 and GNS r16 but those still descend.

Files: `outputs/SUMMARY.json`, `outputs/polish_results.json`, `outputs/inventory.json`, `outputs/improved/*.npz` + `*.manifest.json`, `outputs/start/*.npz`, `scripts/r2_01_inventory.py`, `scripts/r2_02_polish.py`, `logs/`.
