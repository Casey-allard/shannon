# Submission — c7-pod-s/c7-s-w4, Phase 25 (task-143)

**Scope:** `runs/phase25/pod_s_spectral/w4_degree_theory/` only. Prior dirs read-only.

## Results

- **P2 higher-degree orbit counts** (G2 order392 on49 coordinates): exact-degree orbit counts d0..6 `[1,1,10,73,808,7639,67224]`; cumulative columns `1,2,12,85,893,8532,75756`. d3/d4 match Phase23 w1 cols85/893; known ranks d3=12,d4=81; d5/d6 ranks not computed (7639/67224 cols). No higher-degree Handelman certificate attempted; degree needed unknown; Putinar suggests eventual degree if strict positivity but margin/boundary may demand high d.
- **Margin/conditioning:** corrected L coefficients range `[-59.691066,65.948726]`, constant `.959181065`; sampled P2 min `.159996678` (support23 vertex), all samples positive. Large cancellation vs margin `.16`; rational rounding may need fine denominator/PSD margin.
- **Exact field:** u1 minimal polynomial `x³−2x²−x+1=0`, degree3, discriminant49, basis `{1,u,u²}`, u³=2u²+u−1; θ in Q(u1); logs and C0* need rational interval enclosures. Verification design: interval arithmetic in Q(u1), exact rational LDL PSD after denominator rounding, residual bounds vs PSD margin/ranges.
- **Variants:** G2-invariant Handelman d5/d6 sparse/column generation; higher quadratic-module SOS with quadratic multipliers/SOS degree2–3 + Gram averaging symmetry; denominator rounding/final exact verification; exact dual Farkas; analytic collision/energy decomposition not found.
- No feasible higher-degree certificate, no analytic decomposition, no counterexample; d3/d4 Handelman and level1 SOS remain infeasible. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_degree_field_summary.py`; `outputs/01_degree_field_summary.json`.
