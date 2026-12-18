# ag1-tester — AG-1 n=3 type-LP calibration and exact reduced n=3 variable list

**Seat:** ag1-tester · 2026-12-17 · task: specialist tester for AG-1 (n-uniform level-3 type-limit SDP).
**Read:** SEAT_BRIEF, TEST_LOG, TOURNAMENT_DRAFT; proof-architect §4.5 (lines 215–231); field-algebraic-geometry §2 AG-1 (50–77); field-tcs-optimization (FTC-1, AG-1 fusion §106); conjecturer CJ-2 (65–73); Step-23 R2 (representation_theorist:42–51); Step-23 optimization_architect §1 (d=3 control); phase5 theta-rank §1; face2_level3 §1.1–1.2.
**Status tags:** [Numerical] calibration; [Numerical] orbit enumeration; no new bound.

## Bottom line

The n=3 calibration is **already in file data and reproduces exactly**. The D7≀S3-symmetric Delsarte type LP at n=3 (20 absolute-difference types) has HiGHS optimum **36.517283269183721 = θ³ = 36.517283269183743** (rel. diff 5.8e−16), with a dual certificate. This is the pair-only type LP (level 1); by L₁=θ it must be θ³. So the calibration is closed, not missing. What is missing is the actual n=3 level-3 SDP value.

## Calibration check (re-run from raw arrays)

Source: `research/06_socratic_steps/socratic_step23_convocation/optimization_architect/{d4_lp.py,G3.npy,N3.npy,meta3.json}`; README:27 already records `d=3 control 36.5172832691837=θ³`.

- Types: t=(n0,n1,n2,n3), composition of 3 into 4 absolute-difference classes; 20 types; i0=(3,0,0,0) index 19; edge types indices {9,15,18}.
- G[m,t]=N_t^{-1} Σ_{x:type t} χ_m(x) (20×20, G3.npy).
- LP: max Σ_t a_t s.t. a_i0=1, a_edge=0, a≥0, (Ga)_m≥0 (m≠i0).
- HiGHS status 0, value 36.517283269183721 vs θ³ (diff −2.13e−14). Dual: λ=36.517283269183729, ν=−ineqlin.marginals≥0, slacks 1−λe_i0+Gᵀν≥−4.0e−15. `checks/ag1_calib.py`, `checks/ag1_calib_out.json`.
- Trivial consistency: L₁(C₇³)=θ³ (Delsarte/theta LP); so the pair-only calibration cannot be anything else.
- C5 n=2 gate: recorded PASS in the Q-ψ type-LP (STEP21_SYNTHESIS:14, d≤11). I did not complete a fresh C5 rebuild (script bug, stopped on lead message); no over-kill claim was computed here.

## The 25/172 description is not the level-3 Lasserre variable list

The 25 pair and 172 triple counts are the **B1=⟨x↦−x⟩ local** orbit counts on Z₇², Z₇³. The n=3 B3-lift (compositions of 3) is 2925 pair-type classes and 862,924 triple-type classes (=C(174,3)); these index only moments of |S|≤3! The actual level-3 Lasserre SDP at n=3 has translation-orbit states K=15,444 (1+158+15,285) and moments y_S with |S|≤6. Its exact reduction (phase5 theta-rank §1): 20 χ-orbits, 65 isotypic blocks, largest 15,444²; Σd²=2.107e9 complex (33.7 GB), Σd³=1.757e13. No explicit definition of a “flag-moment PSD block” exists in the record (grep only prose). A degree-3 pseudoexpectation (moments≤3) is a weaker object and must not be substituted for Las₃ without proof.

## Exact n=3 reduced list (new enumeration)

`checks/ag1_orbit_enum.py` enumerates G3=D7≀S3 orbit representatives of independent subsets by canonical augmentation (centroid-zero translate + 48 B3 images). Counts of orbits by size:

| |S| | # G3-orbits |
|---|---:|
| 1 | 1 |
| 2 | 16 |
| 3 | 406 |
| 4 | 22,248 |

The 1+16+406=423 state orbits and 22,248 four-set orbits agree with the record's 22,671 (=1+16+406+22,248) B3-orbit count (optimization_architect §2). Full representative lists for sizes 1–4: `checks/ag1_g3_orbit_reps.json`. Size 5–6 enumeration was stopped on the lead's stop message (unfinished).

**Explicit n=3 level-3 Lasserre SDP (G3-symmetrized):**

  max 343·y_sing  s.t.  y_∅=1,  M(y)=(y_{S∪T})_{|S|,|T|≤3} ⪰ 0,  y_S ≥ 0 for all independent |S|≤6,

over the 15,444 translation-class states. After G3 averaging the variables are the G3-orbits of independent subsets of sizes ≤6: `1 + 16 + 406 + 22,248 + (size 5) + (size 6)`. The missing sizes 5,6 are the only unenumerated part of the exact variable list. Cheapest still-uncomputed symmetry-consistent relaxation: the B3-trivial χ=0 “type-Lasserre” block, dimension 423 (=1+16+406), or χ=0 only (10 blocks ≤3042), phase5 theta-rank §2–4.

## Fusion / adversarial note (two memos read)

- **field-algebraic-geometry AG-1 §2** supplies 25/172 counts but no explicit flag-PSD; its “172 triple-type classes at n=2” is the B1 alphabet count, not the n=2 B3 triple count (14,878). Use R2's compositions instead.
- **field-tcs-optimization FTC-1** is the same type algebra: my θ³ calibration is its T=2→3 first block; its separate requirement to reproduce Las₂⁺(C₇²)∈[10.00102,10.01098] (degree-2, not degree-3) is a different calibration. Its story method remains the all-n continuation. **conjecturer CJ-2**'s n=3 live test stands: θ³ calibration passes; a drop must be shown at n=3 (value <θ³, ideally 33) and a finite value alone never gives an all-n bound.

## Missing step (one line)

Compute the n=3 level-3 SDP value (or at least the 423-dim type-Lasserre block / χ=0 10-block relaxation) and compare with θ³=36.517283269 and α₃=33; the full SDP is blocked by the 15,444² block. No new bound.

## Files

`checks/ag1_calib.py`, `checks/ag1_calib_out.json`, `checks/ag1_orbit_enum.py`, `checks/ag1_g3_orbit_reps.json`.