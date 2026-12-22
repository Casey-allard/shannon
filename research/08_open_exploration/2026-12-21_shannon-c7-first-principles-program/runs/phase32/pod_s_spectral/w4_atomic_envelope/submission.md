# Submission — c7-pod-s/c7-s-w4, Phase 32 (task-165)

**Scope:** `runs/phase32/pod_s_spectral/w4_atomic_envelope/` only. Prior dirs read-only.

## Results

- Recomputed Y_i=−lnC_i per-level μ=E Y,v=Var Y and sharp mean+variance envelope G(μ,v;L=ln3) at n9 baseline: ΣG=.019878462866, −RJ=.020822570100, **shortfall +.000944107234** (matches root quick); actual gap .027113328867, actual−G=.007234866001. Per-level table/EY/VarY in JSON.
- Support refinement L_i=ln(max support s_i) gives same .019878462866 at baseline: non-deterministic levels all maxsupport3, deterministic levels1,4,6,7,8; no maxsupport2 level. Structural C_i∈[1/3,1] not tighter here; atomic exact gap .0271133 exceeds −RJ but is not a universal bound.
- Other crystals all pass mean+variance envelope (negative shortfall): n6 leadK −.1773, n6 K* −.02053, n6 bestR2 −.01619, n9 bestRphi −.2530, n9 phase31 bestgap −.1207, n12 bestRphi −.3385, n12 K6lead×2 −.3546, n12 K6star×2 −.0411, n12 n9R2⊕line −.0803, n15 n6lead⊕n9R2 −.1764, n15 n6star⊕n9R2 −.01959, H n3 −.08125. Support-refined G is lower (weaker).
- All647 n6 scan planes evaluated: max shortfall −.01618617 (n6 bestR2), 0 positive. n9 baseline is unique positive shortfall among tested; no worse crystal/counterexample; no proof R2≥0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_envelopes.py`; `outputs/01_envelopes.json`.
