# Phase-6 obstruction theory, symmetry audit and exact symmetric Krawczyk40 certificates (w5)

**Scope.** Pod T Phase 6 (task-82). Exact/rational results unless marked `[numerical]`.
Evidence in this directory:
- `scripts/reproduce_symmetries.py` → `outputs/symmetry_reproduction.json` / `.log`
- `scripts/exact_audit_symK40.py` → `outputs/exact_audit_sym40_E77_{0,10,11}.json` / `.log`
- `outputs/F2_slice_strata_evidence.json` (rerun exhaustive F2 rank evidence)
- `scripts/lib_exact.py`

---

## 1. Independent reproduction of the mode-swap symmetries (all 9 remaining candidates)

For the 9 remaining certificate-less candidates we reconstructed `diag ∪ O` and checked all
`S3` mode permutations and vertex translations/dihedral maps
(`outputs/symmetry_reproduction.json`):

| candidate | O (offdiag) | invariant mode-swap | S3 mode autos | vertex dihedral autos | equation orbits (of 64) | duplicates |
|---|---:|---|---:|---:|---:|---:|
| E77_0,6,10,11,13,16,24,28 | 33–34 | swap modes 0↔1 = `(1,0,2)` | 2 | 2 | 40 | 24 |
| F567_O34 | 34 | swap modes 1↔2 = `(0,2,1)` | 2 | 2 | 40 | 24 |

All 9 are invariant under the stated swap; identity + transposition are the only `S3` mode
automorphisms; translations preserving support = 1 (identity); vertex dihedral preserving = 2.
Under the symmetric ansatz maps[swap0]=maps[swap1]=M and remaining map C, `Φ_{ijk}=Φ_{σ(i,j,k)}`
exactly, so the 64 target equations split into **40 orbits** (16 fixed rows + 24 pairs):
proving the 40 distinct equations proves all 64. (Same current status as lead's
`symmetry_automorphisms.json`; independently reproduced.)

---

## 2. Exact-rational Fraction audit: symmetric Krawczyk40 for E77_0, E77_10, E77_11

w3 `p6_krawczyk40_all.json` passes symmetric 40×40 Krawczyk for **E77_0, E77_10, E77_11**:
56 symmetric variables (M 28 + C 28), 40 distinct rows selected one per swap orbit, 40 free /
16 fixed variables, radius `1e-10`, binary64 margins:
E77_0 `9.99383908961704e-11`, E77_10 `9.888616668401684e-11`, E77_11
`9.995604344226194e-11`.

Our independent exact-rational Fraction interval audit (`scripts/exact_audit_symK40.py`; exact
binary rationals of the persisted xstar centers, exact `Phi`, exact Jacobian wrt the 56
symmetric variables, rational preconditioner Y from the float inverse rounded to denom `10^7`,
exact interval Krawczyk on the 40 distinct rows at radius `1/10^10`):

| candidate | full J40 rank mod p1,p2 | selected J rank mod p1,p2 | exact Krawczyk inclusion (40 rows) | exact min margin |
|---|---:|---:|---|---:|
| E77_0 | [40,40] | [40,40] | **true** | `9.99991200956174e-11` |
| E77_10 | [40,40] | [40,40] | **true** | `9.998524162627578e-11` |
| E77_11 | [40,40] | [40,40] | **true** | `9.999934214022232e-11` |

Verdict **ACCEPT** for all three (`outputs/exact_audit_sym40_E77_{0,10,11}.json`).
Since exact swap symmetry covers all 64 target rows, Krawczyk proves existence of a real
solution `(M⊗M⊗C)T=D4` (equivalently `(A⊗B⊗C)T=D4` with A=B=M) for each candidate.  Hence
**`Q(T)>=4` computer-assisted exact for E77_0, E77_10, E77_11**, hence every admissible
(M1)–(M3) `H` has `H(T)>=4>theta`.  These are newly sealed hard 77 candidates.
w1's corrected exact-rational audit (`w1/outputs/audit_krawczyk40_w3.log`) gives the same
acceptances/margins.  Note: the symmetric 40-row Krawczyk gives real existence only; it does
**not** by itself give maps-only rank 64 of the full 84-variable Jacobian, so no generic
stratum dominance is claimed from the symmetric certificate (unlike the full-64 Krawczyk
seals E77_9/20/8/30/17).  (w1's earlier `sym_krawczyk40_priority.log` E77_0 attempt showed
negative margins; that was a buggy/stale run superseded by the corrected audit and by ours.)

**Updated sealed/remaining sets after Phase-6 w5 audit:** hard 77 sealed now include
`E77_0,7,8,9,10,11,17,20,30,2` (and earlier); remaining certificate-less:
**`E77_6, E77_13, E77_16, E77_24, E77_28, F567_O34_allones`** (6).  E77_6 has
`NO_RANK40_SYMMETRIC_POINT` in w3's p6 record (max_sym_rank_found 40 but no seed with rank40
and residual<1e-9; lead sym probe max39 — the record is inconsistent, no accepted pass).
E77_13,16,24,28,F567 were pending at finalisation; no claim.

---

## 3. Reconcile Pod V Phase-5 notes

**(a) F2 slice-strata bonus substantiated (F2 only).**  Rerun and saved
`outputs/F2_slice_strata_evidence.json`: exhaustive over all `2^14 = 16384` `7×7` matrices
over F2 with all diagonal entries `1` and off-diagonal support only on cycle-neighbour edges:
rank distribution `{4:49, 5:2226, 6:9235, 7:4874}`, **minimum rank 4**.
Implication (exact): for `T = Σ_x e_x⊗e_x⊗w_x` with `w_x` supported in `N[x]` and diagonal
entries nonzero — over F2 nonzero diagonal forces entry `1` — the rows `w_x` form such a `W`;
`rank(W)>=4` gives four linearly independent rows `w_{x_i}`; taking `A=B=` selectors on
`x_i` and `C` a left inverse on those four rows yields `(A⊗B⊗C)T=D4`, so `Q(T)>=4` for **all**
tensors on the size-21 slice strata `rel(0,±1)` (and mode permutations `rel(±1,0)`) over F2.
This is a valid F2-only theorem; no claim over other fields (the exhaustive check is F2;
over F3/F5/F7 local search found min rank 4 but no proof).  So the Phase-5 bonus is
**substantiated, restricted to F2**.

**(b) w3 README/summary stale statuses:** w3's Phase-5 README/summary recorded E77_17 Krawczyk64
as pending, and some earlier screens list E77_9/20 etc. as numeric-only.  These are superseded
by later accepted exact audits: E77_9, E77_20 (Phase-4), E77_8, E77_30 (Phase-4/5), E77_17
(Phase-5), E77_0/10/11 (Phase-6 symmetric Krawczyk40).  Our ledger uses only the current
accepted statuses.  w3 p4_screen_all.json also predates the later seals.  No current claim is
taken from the stale status lines.

**(c) Binaries:** no `.npy/.npz/.pyc/__pycache__` exists anywhere in
`runs/phase6/pod_t_tensor/` at final check; our dir contains only text/JSON/scripts.  The lead's
stray `rank64_E77_17.npy` is gone (confirmed by find over the phase-6 Pod T tree).

---

## 4. Structural obstruction/proof for the remaining candidates

- All 9 remaining candidates have the mode-swap symmetry; symmetric ansatz `(M,M,C)` (or
  `(A,B,B)`) has 56 variables and only 40 distinct equations.  Krawczyk40 seals 3 of the 9
  (E77_0,10,11) exactly; remaining 6: E77_6, E77_13, E77_16, E77_24, E77_28, F567_O34.
- **E77_6:** w3 p6 reports `NO_RANK40_SYMMETRIC_POINT` (best symmetric residual ~1.78e-16 but
  no seed with both rank 40 and residual<1e-9; max rank found ambiguous 39/40).  No
  symmetric Krawczyk; general 84-var maps-only ranks earlier ≤~60; numeric-only.
- **E77_13,16,24,28, F567 O34:** w3 Phase-6 pending at finalisation; no new accepted
  certificates.  General maps-only ranks 56–60 (F567 O34 max 58–59); symmetric ranks for F567
  O34 37–39; no rank64 point known.  These remain numeric-only.
- No structural `Q(T)=3` witness and no proof `Q(T)>=4` for these 6.  The mode-swap symmetry
  reduces the search space but is not an obstruction; symmetric Krawczyk40 works whenever a
  symmetric solution with rank40 exists (E77_0,10,11), and fails to apply for E77_6 as above.
  All-`T` threshold remains ≤6 offdiag (support ≤13); no all-`T` proof beyond; size-7 blocking
  supports have numerical D4 solutions for random coefficients but fixed block-ansatz
  certificates do not extend (P3 idx25/28).
- Errata carried: w2 Phase-4 exhaustive block scan invalid; original 36×36 O34 Krawczyk
  withdrawn (repaired 40×40 valid F357/F367 only); containment tangent-only retracted;
  combined-rank criterion invalid; w4 border/Koszul LBs not subrank; rank-count slip 10+2=12;
  F567 O34 numeric-only; w3 stale statuses superseded.

---

## 5. Updated blocker (ML-P6)

> **ML-P6.**  Certify `Q(T)>=4` for the six remaining certificate-less candidates
> `E77_6, E77_13, E77_16, E77_24, E77_28, F567_O34_allones` (symmetric/general Krawczyk64 or
> 40×40 Krawczyk with exact-rational audit, exact rational maps, or a structural proof), or
> exhibit a sound `T` with `Q(T)=3` and a spectral point `H(T)<theta` (equivalently
> `Q~(T)<theta`).  If all six are sealed at `Q>=4`, the entire tensor spectral-point route
> closes at `H>=4>theta`.

Rigorous lower bounds now include: all earlier Phase-0–5 seals; **E77_0, E77_10, E77_11**
newly exact by symmetric Krawczyk40; all-`T` support≤13 threshold; all-`T` F2 slice strata;
`T_Q4` Q=Q~=4; no Q=3 witness, no Q~<theta, no H<theta, corridor unchanged
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
