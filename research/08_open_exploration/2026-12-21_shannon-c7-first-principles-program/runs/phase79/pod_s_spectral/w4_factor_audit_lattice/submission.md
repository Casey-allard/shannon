# Submission — c7-pod-s/c7-s-w4, solve-phase79

**Scope:** `runs/phase79/pod_s_spectral/w4_factor_audit_lattice/` only. Prior dirs read-only.

## Results

- Full-kernel MITM/direct reconstruction verified all current witnesses: n3 line D3 rank1; n6min D11; n9C1 D41; n12current D153; n15final D563; n18new D2069; n21current D7721 rank7 hitting823542bad0 Rphi=.9468978101681422; n24current D23163 rank8 hitting5764800bad0 Rphi=1.0993884731218095,R2=.6848302182853825. Additivity n24=n21+line verified to ~1e−14. Full K matrices/EC/Z/Cfull in outputs/01_factor_lattice_audit.json.
- Additive DP minima (Rphi/R2/RJ/Rfull/E/target,Cfull/Z): n27 1.2437452145095/.775533797146248 (old1.2465732363406032,delta−.002828021831103); n33 1.5059860904577587/.9376453741756512 (old1.5076336597110167,delta−.001647569253258); n36 1.6343827662191321/1.0286144552600995 (old1.6402974073200598,delta−.005914641100928); n39 1.767046513828174/1.1245873637016603 (old1.7808284354017636,delta−.013781921573590); n42 1.8937956203362845/1.2071580143933698 (old1.9213594634834674,delta−.027563843147183); n45 2.046286283289935/1.2884092254820227; n48 2.1906430246776423/1.3791128043429328. Decomps: n21+n6,n21+n12,n21+n15,n21+n18,n21+n21,n24+n21,n21+n21+n6. All match lead/arithmetic; no Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_factor_lattice_audit.py`; `outputs/01_factor_lattice_audit.json`.
