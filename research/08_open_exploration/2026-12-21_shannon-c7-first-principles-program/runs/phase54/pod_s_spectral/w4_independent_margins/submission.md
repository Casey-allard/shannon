# Submission — c7-pod-s/c7-s-w4, Phase 54 (task-231)

**Scope:** `runs/phase54/pod_s_spectral/w4_independent_margins/` only. Prior dirs read-only.

## Results

- Independent φ7(C) implemented/verified: φ(1/7)=1.945910149,φ(1/3)=1.098612289,φ(.5)=.693147181,φ(.530629)=.662197545,φ(.576242)=.614838707,φ(1)=0; derivatives/dense-grid table in JSON.
- Pointwise-valid [1/3,1] candidate bounds/margins (actual atom distributions): b=-lnC valid, worst margin −.025739337 at n12 D171 negperm/R2 negative; b=1−C valid, worst −.570052514; b=C² INVALID (min φ−b=−1); b=lnC valid worst −8.50978; **b=φ valid, positive all 11 laws, worst +.429682791 at n9 C1**; n9C0 .516431575; neg-R2 n12 .613493723/.658238108. Tangents to φ: only node1/3 pointwise valid (margin −94.34), others overshoot; chords/minorants not useful.
- φ is pointwise supremum of C-only scalar bounds, so no b≤φ can exceed Rphi margin; scalar route caps at worst .429683 and cannot give all-n c n without further structure/uniform Rphi bound. Negative R2 makes -lnC margin negative; φ remains positive.
- No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_phi_margins.py`; `outputs/01_phi_margins.json`.
