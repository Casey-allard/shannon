# Phase-2 obstruction theory, audit and corrected lower bounds (w5, `c7-t-w5`)

**Scope.** Pod T Phase 2, task-59.  All results below are exact/rational unless marked
`[numerical]`.  All files referenced live in this directory (`scripts/`, `outputs/`); Phase-0/1
files are read-only inputs.

**Evidence files.**
- `outputs/verify_stratum_dominance.log` / `stratum_dominance_exact.json` —
  exact verification of all 16 exact `D4<=T` certificates, exact Fraction ranks maps-only /
  `L_T` / combined, the 11 all-`T` coordinate-sealed support strata.
- `outputs/audit_O7_escape_krawczyk.log` / `audit_O7_escape_krawczyk.json` — O7 audit, minimum
  coordinate-blocker MILP, escape77 maximality audit, Krawczyk scope audit.
- `scripts/verify_stratum_dominance.py`, `scripts/audit_O7_and_escape.py`.

---

## 0. Errata and retractions (mandatory)

1. **Retraction of the Phase-2 "generic on sparse strata via containment" claim.**
   In the first draft of `stratum_dominance_exact.json` we marked
   `generic_on_stratum_proved: true` from the condition
   `rank([L_T | J_maps]) = rank(J_maps)` (equivalently `im(L_T) ⊆ im(J_maps)`).
   **This is retracted.**  That containment is only a *first-order necessary condition* for
   the tangent projection of the incidence variety to be surjective; it is not sufficient for
   dominance (lead counterexample: `h(T,w)=T^2` has `d_T h=0` at `T=0`, containment holds
   trivially, yet only `T=0` is a zero; tangent space is larger than the actual set).
   The corrected JSON has `first_order_necessary_containment_im_LT_in_im_J: true` for all 16
   exact certificate points but `generic_on_stratum_proved: false` (maps-only ranks 40–56 < 64).
   **Valid sufficient criteria used here:** maps-only Jacobian rank 64 at an exact point
   (Phase-1 full-77 dominance; two independent witnesses), or an all-`T` certificate valid on
   the whole support stratum (coordinate projection; see §2).  No generic `Q>=4` claim is made
   for the 16 sparse strata.  The containment table is kept only as a first-order diagnostic.
2. **Krawczyk O34 certificate is incomplete.**  `c7-t-w3/outputs/p2_krawczyk.json` reports
   `KRAWCZYK_PASS` for all three O34 tensors, but the validated inclusion is for a **36×36
   square subsystem** (36 selected rows, 64 equations total; 20 of the 56 symmetric
   variables held fixed).  `p2_krawczyk.py` selects rows by complete-pivoting rank of the
   symmetric Jacobian (rank 36) and never enforces the other 28 rows.  With the mode-swap
   symmetry `A=B`, the 64 rows collapse to **40 distinct equations**; the selected 36 rows
   represent 36 distinct symmetry orbits (0 duplicates), leaving **4 distinct, dependent-but-
   not-identical symmetric equations unenforced** (missing orbits: F357
   `(0,2,1),(1,2,0),(1,2,3),(2,3,1)`; F367 `(0,1,2),(0,1,3),(1,0,2),(2,1,3)`; F567
   `(1,0,3),(1,2,3),(3,0,1),(3,0,2)`).  Pod V's independent audit
   (`phase2/pod_v_verify/c7-v-w3/outputs/audit_krawczyk.json`) shows the square-subsystem
   solution leaves unselected residual `~7.7e-7 / 3.9e-7 / 1.6e-6` (`full_system_solved_by_
   square_solution=false`).  Hence the Krawczyk run does **not** prove `D4<=T` for O34;
   O34 remains **numeric-only** (symmetric LS residual `~1e-16`, rational round false in
   `c7-t-w3/outputs/p2_o34_probe.json`; w2 `block_ansatz_scan.json`: no `A=B` block certificate
   among 8400 scans per O34 family).  A repaired certificate would need the full 40×40
   symmetric system (16 fixed vars) or an exact rational certificate.
3. **Phase-1 errata carried/confirmed:** (a) 77-family inclusion-maximality must be tested with
   the full Stage-34 twin-partition criterion, not the singleton-only test (fixed already in
   Phase 1; final numbers: 7 sound subsets containing K3, 3 maximal `{3,5,7},{3,6,7},{5,6,7}`);
   (b) the dominance condition is **maps-only** rank 64, not combined `[δT|maps]` rank;
   (c) `PHASE1_RESULTS` "all tested sparse candidates exact Q>=4" must exclude the three
   O34 all-ones tensors (numeric only); (d) `T_cover` / `T_Q4` are singular points of the
   incidence variety (maps-only rank 40); (e) S30-3C.1 applies to all-ones/dense clique
   tensors, not every sparse clique tensor.

---

## 1. Exact verification of the 16 Phase-1 `D4<=T` certificates

We reconstructed all 16 tensors from `phase1/pod_t_tensor/agents/c7-t-w3/scripts/p1_candidates.py`
and the exact maps from `p1_d4_certificates.json` (13) + `p1_extend77.json` (3 extraheavy
O20 tensors built from w2 `phase1_invariants.json`), and checked exactly over Q:
**16/16 satisfy `(A⊗B⊗C)T = D4` exactly** (no floating point).

Exact ranks over Q (Fraction Gaussian elimination; maps-only `J`, support-direction `L_T`,
combined `[L_T|J]`; full table in `stratum_dominance_exact.json`):

| tensor | support | maps-only | ‖L_T | combined |
|---|---:|---:|---:|---:|
| `T_w4_rank4_P3` | 14 | 40 | 4 | 40 |
| `T_lead_minO_allones` | 27 | 55 | 16 | 55 |
| `T_sparse_edge01` | 13 | 40 | 4 | 40 |
| `T_sparse_cycle7` | 14 | 50 | 7 | 50 |
| `T_sparse_p3_extra14` | 21 | 56 | 4 | 56 |
| `T_sparse_random_P3_8` | 15 | 40 | 4 | 40 |
| `T_sparse_random_P3_12` | 19 | 42 | 4 | 42 |
| `T_sparse_random_P3_16` | 23 | 53 | 9 | 53 |
| `T_sparse_random_P3_20` | 27 | 54 | 7 | 54 |
| `T_sparse_random_77_S357_20` | 27 | 51 | 4 | 51 |
| `T_sparse_random_77_S367_20` | 27 | 48 | 4 | 48 |
| `T_sparse_random_77_S567_20` | 27 | 53 | 10 | 53 |
| `T_cover` | 25 | 40 | 4 | 40 |
| `T_O20_extraheavy_allones_357` | 27 | 49 | 4 | 49 |
| `T_O20_extraheavy_allones_367` | 27 | 48 | 4 | 48 |
| `T_O20_extraheavy_allones_567` | 27 | 54 | 4 | 54 |

All 16 are exact points with `Q(T)>=4` (hence every (M1)–(M3) `H` gives `H(T)>=4`, no
additivity needed).  In all 16, `rank([L_T|J]) = rank(J)` (first-order containment diagnostic
holds) but maps-only rank `<64`, so **no** generic-stratum claim follows (retraction above).

---

## 2. New clean all-`T` lower bound: 11 coordinate-sealed support strata

For a support `Supp(T0)` of one of the exact-certificate tensors, let the *support stratum*
`L` be all tensors supported in `Supp(T0)`.  If there is a 4-subset `W ⊂ {0..6}` such that every
support triple with all coordinates in `W` is a true diagonal triple, then every `T ∈ L` with
all 7 diagonal entries nonzero satisfies:
`T|_{W^3}` is diagonal with nonzero diagonal; taking `A=B=C=` coordinate selectors on `W`
with one mode's rows scaled by `1/T(w,w,w)` gives `(A⊗B⊗C)T = D4` exactly.  Hence
**`Q(T) >= 4` for every fitting `T ∈ L`** (not merely generic), and every admissible `H` gives
`H(T)>=4`.

Exactly **11 of the 16** certificate supports have such a coordinate projection (checked by
enumerating all 35 4-subsets W; `stratum_dominance_exact.json:all_T_sealed_support_strata_via_
coordinate`):

`T_w4_rank4_P3`, `T_sparse_edge01`, `T_sparse_p3_extra14`, `T_sparse_random_P3_8`,
`T_sparse_random_P3_12`, `T_sparse_random_77_S357_20`, `T_sparse_random_77_S367_20`,
`T_cover`, `T_O20_extraheavy_allones_357/367/567`.

The other 5 supports (`T_lead_minO_allones`, `T_sparse_cycle7`, `T_sparse_random_P3_16/20`,
`T_sparse_random_77_S567_20`) have only a block-ansatz certificate at the specific all-ones
point; no all-`T` certificate is claimed for those strata (the exact all-ones points still have
`Q>=4` from their certificates).

**`T_cover` stratum explicitly.**  `T_cover` support is exactly the union of the four clique
cubes `{0,1}^3`, `{2,3}^3`, `{4,5}^3`, `{6}^3` (25 triples), i.e. a block-diagonal tensor in
the 4-clique partition `{0,1},{2,3},{4,5},{6}`.  For *every* tensor supported there with
nonzero diagonal, the coordinate projection onto `W={0,2,4,6}` (one vertex per block) is
diagonal with nonzero diagonal, hence `Q(T)>=4` for all such `T` (this is a special case of
the 11-strata theorem above, verified directly in `stratum_dominance_exact.json:T_cover`,
`coordinate_W_seals_whole_support_stratum=[0,2,4,6]`).

**Summary of rigorous lower bounds after Phase 2 (w5).**
1. Phase-1: generic `Q(T)>=4` on a nonempty Zariski-open dense subset of each full 77-support
   space via maps-only rank 64 (two independent exact witnesses; unchanged/valid).
2. All-`T` `Q(T)>=4` on each of the 11 coordinate-sealed sparse support strata above
   (including the entire `T_cover = <4>` support stratum).  This covers `T_Q4`'s 14-support
   stratum, the 4-clique-cover stratum, the extraheavy O20 strata (357/367/567), etc.
3. Exact point certificates `Q(T0)>=4` for all 16 tensors (including the 5 block-ansatz-only
   points); `T_Q4` has `Q(T_Q4)=Q~(T_Q4)=4` exactly.
4. Phase-0 sparse class theorems: all tensors on true diagonals + one of the four size-7
   escape orbits have `Q(T)>=4` over any field; exact F2 certificates etc.
5. No theorem gives `Q~(T)>=7/2` on a class; no `Q(T)=3` witness; O34 all-ones remain
   numeric-only (no exact `Q>=4` certificate); no `Q~<theta`/`H<theta` construction.

---

## 3. O7 coordinate-blocking escape and block certificate (verified)

Lead Phase-2 object:
`O7 = {(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)}` (7 P3 off-diagonal triples).
Independently verified (`audit_O7_escape_krawczyk.json:O7`):

- all 7 triples are P3-off-diagonal (allowed, not true diagonal);
- **coordinate-`W` blocking:** all `C(7,4)=35` 4-subsets `W` contain at least one `t∈O7`
  (so no coordinate-projection certificate exists), and O7 is inclusion-minimal for this
  property (removing any `t` leaves exactly one `W` unblocked);
- independent MILP over all 56 P3-off-diagonal triples: **minimum coordinate-blocking set = 7**
  (HiGHS status 0; one minimiser listed in log), matching the lead claim;
- `O7` contains no hyperedge `E_D` of the P3 monomial list (`7952` hyperedges) nor of the F357
  monomial list (`3752` hyperedges): it is a P3-escape and F357-escape support;
- **exact block certificate:** `T = diag + O7` all-ones; `A=B` block-indicator of
  `[[0,1,2,5],[3],[4],[6]]`; `C` rows
  `[0,1/2,0,0,0,0,0]`, `[0,-1,1,0,0,0,0]`, `[0,0,0,0,1,0,0]`, `[1,-1/2,0,0,0,0,0]`;
  exact check over Q gives `(A⊗B⊗C)T = D4` (diagonal `[1,1,1,1]`, all off-diagonal zero).
  This confirms coordinate-`W` certificates are not necessary and supplies an exact `Q>=4`
  point beyond the coordinate/block-ansatz Phase-1 list.
- w4 independently reports `o7_check.json`: ranks `(7,7,7)`, fits P3 and all three 77 families,
  `lead_block_cert_verified: true` (consistent).

No claim of a minimal blocking set for "coordinate + all block ansätze" is made; only the
coordinate family minimum 7 is certified above.

---

## 4. Audit of other Phase-2 outputs present at finalisation

- **w4 `escape77_milp.json`:** 31 supports, size hist `{31:1,32:1,33:5,34:24}`.  Independent
  check over all 31 (our `audit_O7_escape_krawczyk.json:escape77_milp`): every support is
  escape-free (no `E_D ⊂ O` against 3752 F357 hyperedges) and inclusion-maximal (adding any of
  the remaining F357 off-diagonal triples creates some `E_D`); 0 non-escape, 0 non-maximal.
  (The rank distribution claims in w4's README/exports were not all re-run here; exact ranks
  for its rank-drop tensors remain w4/w3 reproductions.)
- **w4 `escape_search_p3.json`:** 60 random greedy maximal P3-escape supports (sizes 15–20),
  rank-drop records; we did not re-run the random greedy search.  These are candidates, not
  lower-bound proofs; no `Q=3` or `Q~<theta` is claimed there.
- **w4 `functionals_probe.json`:** reports explicit counterexamples to natural new-function
  attempts (flattening entropy fails M1; analytic-rank bias fails M3 on `<2>` with
  `log2(16/9)=0.830075<2`; Koszul-ratio candidates fail M2).  These are consistent with the
  known impossibilities; not independently recomputed here (diagnostic).
- **w4 hard sparse escape supports (reported, supports audited escape/maximal; ranks/certificate-coverage reported):**
  - P3 escape search: 60 distinct random greedy maximal escape supports, sizes 15–20; all-ones
    rank distribution has 7 supports of rank type `(7,6,7)` with **neither** coordinate-`W`
    nor `A=B` block certificate, plus 4 `(7,7,7)` with neither; these are the hardest P3
    sparse candidates and their `Q(T)` is undecided.  (Our independent check on the 77 list
    found all 31 supports escape and inclusion-maximal; the P3 60 were not re-enumerated.)
  - 77 escape MILP: 31 supports (24 size 34; our check: all escape-free, all inclusion-maximal).
    All-ones ranks reported by w4: 16×`(7,7,7)`, 11×`(7,7,6)`, 4×`(7,7,5)`; certificate tests:
    15 of 31 escape both coordinate-`W` and `A=B` block ansätze (four rank-5, eight rank-6,
    three rank-7).  These are **not** covered by our 11 all-`T` coordinate-sealed strata nor
    by the 16 exact points; no `Q>=4` proof for them.
  - Koszul border-rank lower bounds reported by w4 (not re-derived here): `T_Q4` 7,
    lead `O20` 8, `O34` 9, lead `O7` 8, a new rank-5 77 support 8, a new rank-6 P3 support 8.
    These are lower bounds on border rank, not subrank/Q upper bounds; they only reinforce
    `Q>=?` nonexclusion and do not give `Q>=4`.
- **w3 `p2_o34_probe.json`:** symmetric numeric residual `~4.4e-16 / 2.6e-16 / 2.3e-16`
  [numerical], rational-round success false for all three → O34 still numeric-only.
- **w2 `block_ansatz_scan.json`:** scanned 8400 `A=B` block ansätze per O34 family with
  `found:false` for all three; `lead_O7_check:found:true` matches our exact O7 verification.
- **w1:** no Phase-2 files were present at finalisation; no claims audited.

---

## 5. Updated claim ledger / blocker

**Errata fixed in this document:** retraction of generic-on-stratum from containment (§0.1);
Krawczyk incompleteness and missing symmetry orbits (§0.2); Phase-1 errata restated (§0.3);
earlier transient Phase-1 maximality false (`audit_phase1.py`) was already fixed in Phase 1
(final `audit_phase1.json` has `maximal:true`; full twin-partition criterion).

**Still open / blocker (ML-P2).**  No exact sound tensor with `Q(T)=3`; no `Q~(T)<theta`; no
`H(T)<theta`.  Remaining gaps:
- O34 all-ones (three 77-escape support tensors): numeric-only; Krawczyk incomplete; need a
  repaired full 40×40 Krawczyk (or exact rational) certificate or a structural `Q>=4` proof.
- P3 escape supports of sizes 15–20 not covered by the 11 coordinate-sealed strata or exact
  points; w4 found rank-drop supports (e.g. seven `(7,6,7)` supports with neither coordinate
  nor `A=B` block certificate).  Their `Q(T)` is undecided.
- 77 escape supports of size ≤34: 31 MILP supports audited escape/maximal; 15 escape both
  coordinate and block ansatz tests, four have flattening rank `(7,7,5)` (w4); no `Q>=4`
  proof and no `Q=3` witness.
- No class theorem reaches `Q~>=7/2`; generic full-77 `Q>=4` and all-`T` 11-strata `Q>=4`
  are the strongest lower bounds.
**ML-P2:** find an exact `D4<=T` certificate (or repaired certified existence proof, or a
non-monomial/structural `Q>=4` argument) covering the remaining sparse escape supports,
especially O34 and the rank-drop P3/77 supports; or exhibit a sound `T` with `Q(T)=3` and a
spectral point `H(T)<theta` (equivalently `Q~(T)<theta`).  If every sparse support is sealed
at `Q>=4`, the whole tensor route closes at `H>=4>theta`.
