# Phase 20 / W4 — symmetry reduction and local behavior for Q_{C0*} ≥ 0 on P3

**Worker:** `c7-pod-s/c7-s-w4` (task-130, tree-6be26c8968d658d3)
**Write scope:** `runs/phase20/pod_s_spectral/w4_symmetry_theory/` only.

## 0. Bottom line

- Symmetry group `G=F7³ ⋊ (C2³⋊S3)` (translations343 × signed coordinate
  permutations48 =16464) preserves P3 and Q. Computed Burnside cycle types
  (13 unique) and ambient monomial-orbit counts: **degree1:1, degree2:20,
  degree3:564, degree4:38276; cumulative ≤4:38862** (raw monomials degree4
  `586,862,710`). Translation-only orbits degree≤4: `1,172,19780,1710970`.
- Q_{C0*} local margins at known points: **H `.002224737`**, p_outer
  `.002224811` (tie; H active min), uniform3 `.856718`, p1³ `.607571`,
  H×H `.150592`. Along H→uniform ray L_C0* rises immediately
  (`t=1e-5 .002246`, `.0001 .002440`, `.01 .023604`, `1 .856718`); no nearby
  negative direction found.
- Symmetry reduces ambient certificate parameters drastically but 38,862
  degree≤4 orbits (and millions at degree5/6) remain; affine face constraints
  (rank125, dim218) should reduce further but a full invariant SOS/Handelman
  SDP was not built. No proof/counterexample; no finite-only Θ(C7) claim.

## 1. Group action and monomial-orbit counts

Group elements `(t, sign, perm)` act on vertices by
`x_i ↦ t_i + sign_i · x_{perm(i)} mod7`; this is a subgroup of the graph
automorphism group of `C7^⊠3` fixing `W^{⊗3}` and P3. Burnside on multisets
(monomials `∏ p_x^{e_x}` of degree d): for a permutation with cycle lengths
`l_1,...,l_m`, fixed monomials have generating function
`∏(1−t^{l_i})^{-1}`; averaging over 16464 elements gives:

| d | raw monomials C(342+d,d) | full G orbits degree d | cumulative ≤d |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 |
| 1 | 343 | 1 | 2 |
| 2 | 58,996 | 20 | 22 |
| 3 | 6,784,540 | 564 | 586 |
| 4 | 586,862,710 | 38,276 | 38,862 |
| 5 | 40,728,272,074 | 2,501,992 | 2,540,854 |
| 6 | 2,362,239,780,292 | 143,834,916 | 146,375,770 |

Translation-only orbits (d<7 free except constant): d0=1,d1=1,d2=172,
d3=19780,d4=1710970,d5=118741318,d6=6886996444.
The full group reduces degree4 by factor ~15,329 (degree3 ~12,029, degree2
~2,950). These are **ambient** counts in the 343 p-coordinates; the affine face
`W3p=M1` has rank125 (dim218), so an affine-ideal/Handelman reduction would be
smaller, not computed. Unique cycle-type multiplicities and raw values are in
the JSON.

## 2. Averaged invariant certificate

Since P3 and Q are G-invariant, any Handelman/SOS certificate can be averaged
over G: only G-invariant combinations of monomials/multipliers are needed; the
orbit table bounds the number of coefficient parameters at each degree. For
example degree3 invariant polynomials have 564 ambient coefficients (vs
6.78M raw); degree≤4 certificate has 38,862. Still too large for a direct
unreduced SDP; must impose affine ideal (125 linear constraints) and/or exploit
translation Fourier/convolution. No explicit invariant SOS/Handelman
decomposition was found.

## 3. Local behavior of Q_{C0*}

`C0*=.40488174868787347`, `Q_correct=m² L_C0*`; margins `L_C0*` at the five
known points:

| point | C_full | T | R_full | L_C0* |
|---|---:|---:|---:|---:|
| H n3 | .587847 | .450037 | .081251 | **.002224737** |
| uniform n3 | .047830 | .929309 | 2.110798 | .856718410 |
| p1³ | .357514 | .413581 | .614999 | .607570697 |
| H×H n6 | .345564 | .900074 | .162502 | .150591726 |
| p_outer n6 | .017538 | 1.858618 | 2.184750 | **.002224811** |

H is the active minimum, p_outer essentially ties at the upper C0 endpoint.
Along H→uniform, `L_C0*(t)` increases from `.002224737` to `.856718`:
`t=1e-5 .00224629`, `.0001 .00244026`, `.001 .00437839`, `.01 .02360440`,
`.03 .0653260`, `.1 .200738`, `1 .856718`. The tangent lower bound has positive
slope at H along this feasible ray; no nearby negative direction found.
`p_outer` is isolated nonproduct; no family computed, margin positive by
construction.

## 4. Obstructions / status

- Q_correct is cubic and G-invariant; not obviously convex/SOS. Symmetry alone
  leaves large certificate dimensions (38,862 degree≤4 invariant params).
- The narrow H/p_outer margins mean a valid certificate must be near-tight on
  both; any relaxation dropping either will fail.
- Faces constraints/KKT and deterministic collision boundaries not fully
  exploited; no proof of Q≥0 all P3/P6, no counterexample to R_full≥0.
- No finite-only Θ(C7) claim.

## 5. Files

- [scripts/01_symmetry_orbits.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase20/pod_s_spectral/w4_symmetry_theory/scripts/01_symmetry_orbits.py>)
- [scripts/02_local_Q.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase20/pod_s_spectral/w4_symmetry_theory/scripts/02_local_Q.py>)
- [outputs/01_symmetry_orbits.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase20/pod_s_spectral/w4_symmetry_theory/outputs/01_symmetry_orbits.json>)
- [outputs/02_local_Q.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase20/pod_s_spectral/w4_symmetry_theory/outputs/02_local_Q.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase20/pod_s_spectral/w4_symmetry_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
