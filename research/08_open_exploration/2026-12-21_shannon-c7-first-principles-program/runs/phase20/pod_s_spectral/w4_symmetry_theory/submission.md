# Submission — c7-pod-s/c7-s-w4, Phase 20 (task-130)

**Scope:** `runs/phase20/pod_s_spectral/w4_symmetry_theory/` only. Prior dirs read-only.

## Results

- Symmetry group G=F7³⋊(C2³⋊S3), order343×48=16464, preserves P3 and Q. Burnside cycle index (13 unique cycle types) monomial orbits on343 coordinates: degree d=0,1,2,3,4,5,6 orbits **1,1,20,564,38276,2,501,992,143,834,916**; cumulative≤4 **38,862**. Raw degree4 monomials 586,862,710; reduction ~15,329×. Translation-only orbits degree0..4:1,1,172,19,780,1,710,970. Ambient counts; affine face constraints rank125 (dim218) would reduce further, not computed.
- Averaged invariant certificates: can average any Handelman/SOS certificate over G; only invariant orbit combinations needed. Still 38,862 ambient invariant params at degree≤4 (millions degree5/6), no explicit SDP/decomposition built.
- Q_{C0*} local margins: C0*=.40488174868787347; L_C0*: H `.002224737` (active min), p_outer `.002224811` (tie), uniform3 `.856718410`, p1³ `.607570697`, H×H `.150591726`. Along H→uniform L rises: t=1e-5 .00224629, .0001 .00244026, .001 .00437839, .01 .02360440, 1 .856718; positive slope near H, no negative direction found. p_outer isolated nonproduct, margin positive; no family computed.
- Obstruction: Q cubic invariant, not obviously convex/SOS; symmetry alone insufficient; narrow H/p_outer margins force near-tight certificate. No proof Q≥0 all P3/P6, no counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_symmetry_orbits.py`, `scripts/02_local_Q.py`; `outputs/01_symmetry_orbits.json`, `outputs/02_local_Q.json`.
