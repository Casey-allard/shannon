# Submission — c7-pod-s/c7-s-w4, Phase 33 (task-168)

**Scope:** `runs/phase33/pod_s_spectral/w4_4moment_envelope/` only. Prior dirs read-only.

## Results

- Solved sharp 4-moment lower envelope `Mmin=min E[e^{-Y}]`, Y∈[0,ln3], moments m0..m4 via dual quartic `q(t)≤e^{-Lt}`, t=Y/L; G4=μ+lnMmin.
- **ΣG4=.027110549883** vs assignment actual gap `.027113328867` (residual `2.778984e-6`); `R_J+ΣG4=.006287979784>0`, so 4-moment envelope closes Phase32 G2 shortfall and certifies R2>0 at n9 baseline (margin .006288). Per-level residual: level1 0, level2 1.384e-6, level3 2.75e-10, level5 1.425e-6; deterministic levels0.
- 4 moments pin 2-atom level1 but not 3-atom levels2,3,5 (relaxation ~2.8e-6).
- **5-moment envelope ΣG5=.027113359529**, equal to atom-law actual gap within 2.4e-12 (inputs rounded; assignment gap differs 3.07e-8); 5 moments pin 3-atom laws. R_J+ΣG5=.006290789429 matches actual R2 .006290758767 within rounding.
- Explicit quartic/quintic dual coefficients per level in JSON; dense-grid max violation ≤6.6e-8 (G4) and ≤5e-8 (G5, most ≤1e-13). Numeric only; no rational/interval certificate. Relation: barG .027110716433 slightly above G4 due support-class info; G3 .027085087272 short by2.824e-5. Other crystals not recomputed for G4; no all-crystal proof/counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_G4.py`; `outputs/01_G4.json`.
