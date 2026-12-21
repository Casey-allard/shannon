# Submission — c7-pod-s/c7-s-w4, Phase 22 (task-135)

**Scope:** `runs/phase22/pod_s_spectral/w4_theory_structured/` only. Prior dirs read-only.

## Results

- **Classification of P6 hyperplane line minimizers:** for K=<k> dim1, p_K uniform on K^⊥ (dim5, 16807 support) in P6 iff every nonzero multiple of k hits {±3}; equivalently coordinates of k contain all three magnitude classes {±1},{±2},{±3}. Up to signed coordinate perms + scalar there are **8 patterns** `(z,n1,n2,n3)` positive; all have weight sum `Z=12.6035613368`, `D6∩K⊥` counts 81–105. All have C_full,T,R_full,Q margins positive.
- Values table: worst p_outer pattern(0,2,2,2) k=(1,2,3,1,2,3): C=.017538289,T=1.858618357,R=2.184750498,L=.002224811 (ties H). Lowest other hyperplane pattern(0,1,2,3): L=.017458537; then (0,1,3,2) .037324736,(1,1,2,2) .043340982,(0,1,1,4) .087658387,(1,1,1,3) .118173304,(2,1,1,2) .174523201; product line k=(1,2,3,0,0,0) pattern(3,1,1,1): C=.028116585,T=1.379346226,R=2.192049443,L=.455370065.
- P3 extremes: H L=.002224737 (lowest); p1⊗p2 .463269207 (C=.435050164,T=.366379356,R=.465914579); p1³ .607570697; uniform .856718410; H×H .150591726.
- Mixtures: C_full cubic/T quadratic in p along lines; H×H↔p_outer endpoints .150592 and .002224811 both positive; interior not computed (sparse 117649-state family); candidate to test L<0 but no negative found. Products: C_full product, T additive, R_full additive; L_C0* not additive. No lower-L product found.
- No counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_hyperplane_K.py`, `scripts/02_P3_extremes.py`; `outputs/01_hyperplane_lines.json`, `outputs/02_P3_extremes.json`.
