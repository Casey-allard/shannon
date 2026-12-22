# w1_many_eval — Phase 38 (complete outputs; fallback docs pending w1)

w1 scripts: `m_mixture_lib.py` (general m-crystal affine-coset P9 evaluator,
quotient H=∩H_a^0, syndrome maps, exact rows), `01_validate_pairs.py`,
`02_family_B_shears.py`, `03_family_C_cosets.py`, `04_family_A_known.py`.
Outputs: `01_validate_pairs.json`, `02_family_B.json`, `03_family_C.json`,
`04_family_A.json`. w1 did not write README/submission before this fallback.

Findings: singles/C0..C4 and Phase37 pairs validated; Family A m3 mixtures
(C0,C4,C1) and (C0,C4,R23) all far above vertices; Family B common-base m5/m10
all far above; Family C same-K cosets k10/20/50 all huge above vertex. No
R2/Rphi<=0, no drop below .006290758767. Full five C0..C4 not completed:
common stabilizer H={0} size1, reps117649, prep infeasible (>2min killed).
See top-level PHASE38_RESULTS.md and outputs JSON.
