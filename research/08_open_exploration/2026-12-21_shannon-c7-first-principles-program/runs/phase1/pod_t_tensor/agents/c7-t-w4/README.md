# c7-t-w4 — Phase 1: sparse 77-support & P3 escape tensors, degeneration and subrank certificates

Agent `c7-t-w4` of Pod T, task-52 (Phase 1). All writes are in
`runs/phase1/pod_t_tensor/agents/c7-t-w4/`; Phase-0 files were read-only
references. The three maximal 77-support sound families are taken from Pod V
`c7-v-w3`; all claims below are exact/computer-assisted-exact unless explicitly
labelled numerical diagnostic.

## 0. Bottom line

* **No `Q(T)=3` or `Q~(T) < theta(C7)=3.3176672073940954` certificate was found.**
  No new winning spectral point. The best exact subrank certificate we hold is
  an explicit sparse C7-fitting tensor with **`Q(T)=Q~(T)=4` exactly** (7 nonzero
  off-diagonal triples, 14 nnz total), valid in all three 77-support families.
* **New exact 77-support monomial-degeneration classification.**
  For the maximal 77-support family `F357={3,5,7}`:
  - 4-matchings in the 77-support: **90,727**; symmetry-orbit reps under
    D7 × mode-swap (28 actions): **3,346**;
  - feasible coordinate-weight `<4>`-degeneration matchings: **139 orbit reps /
    3,864 distinct D**, with diagonal-count histogram `{0:2688, 1:1064, 2:112}`;
  - distinct nonempty off-diagonal hyperedges `E_D = D \ diag`: **3,752**
    (sizes `{2:112, 3:952, 4:2688}`, no singleton hyperedges);
  - exact minimum hitting set of these hyperedges: **36 of 70 off-diagonal
    triples** (HiGHS ILP status 0);
  - hence **every 77-support-fitting tensor with ≥ 35 nonzero off-diagonal
    triples** (out of 70) admits a coordinate-weight `<4> ≤_deg T` degeneration,
    and degeneration-free sparse supports have **≤ 34** nonzero off-diagonal
    triples (support size ≤ 7+34 = 41). Maximal degeneration-free `O34` is
    explicit.
  All **139** orbit-rep weight certificates were rationalised and verified
  exactly over Q (script `scripts/verify77.py`).
* **Explicit sparse tensors built on all three 77 families** (mode-permutation
  embeddings `F357→F367: [0,2,1]`, `F357→F567: [2,0,1]`):
  - lead minimal `O20` all-ones tensor (27 nnz, 20 offdiag): exact flattening
    ranks `(7,7,7)` in all three families; avoids all P3 and 77 hyperedges.
  - Phase-0 rank-4 `Q=Q~=4` tensor (14 nnz, 7 offdiag): exact ranks `(7,7,4)`
    in all three families.
  - new `O34` all-ones 77-escape tensor (41 nnz, 34 offdiag, degeneration-free
    for all 77 hyperedges): exact ranks `(7,7,6)` in `F357`, with the rank-6
    cut permuted to `(7,6,7)` / `(6,7,7)` in the other two mode-isomorphic
    families.
* **Exact subrank certificate for `T_Q4`:** explicit integer maps
  `A=B=C=diag(1 on {0,2,4,6})` (4×7) give `(A⊗B⊗C)T_Q4 = <4>` exactly over Q;
  the cut `(modes12)|mode3` flattening has rank exactly 4, so
  `4 ≤ Q(T) ≤ Q~(T) ≤ 4`.
* **Search negatives:** 210 coefficient/support probes on `O34` subsets all have
  exact flattening rank 7 (no rank drop); the all-ones `O34` tensor has exact
  rank `(7,7,6)`. Numerical D4-restriction least-squares diagnostics give RMS
  residuals ~1e-16 for both lead `O20` all-ones and `O34` all-ones (consistent
  with `Q≥4`, not a proof). A numerical coefficient search on `O34` for
  flattening rank ≤5 plateaued at relative squared singular-tail
  `2.63e-11` without a certified hit (diagnostic only).

## 1. The three 77-support sound families (Pod V correction adopted)

For a triple `(a,b,c)` let `m = μ(closed(a,b)) + 2μ(closed(a,c)) + 4μ(closed(b,c))`
with `closed(x,y) ⇔ x=y or x-y ≡ ±1 mod 7`. A family `S⊆{0..7}` allows the
triple iff `m ∈ S`. The three inclusion-maximal graph-universal sound families
are
```
F357 = {3,5,7}:  allowed iff (a≈b) ∧ ((a≈c) ∨ (b≈c))
F367 = {3,6,7}:  allowed iff (a≈c) ∧ ((a≈b) ∨ (b≈c))
F567 = {5,6,7}:  allowed iff (b≈c) ∧ ((a≈b) ∨ (a≈c))
```
Each has `|supp| = 77 = 49 K3-clique + 28 non-clique triples` and `70`
off-diagonal triples. `F367` is obtained from `F357` by the mode permutation
`[0,2,1]`, `F567` by `[2,0,1]`; we verified these embeddings on all 77
triples. Soundness follows from Stage-34 / the elementary connected-pattern
argument; all functionals sealed in Stage-34 (flattening ranks ≥4, CVZ,
support, slice/partition rank ≥3.5) remain sealed on all three families.
Our task is the coordinate-weight monomial degeneration class and plain/`Q~`
subrank on sparse supports.

## 2. Exact 77-support monomial-degeneration enumeration

A coordinate-weight monomial degeneration uses per-mode vertex weights
`α,β,γ ∈ Q^7`; the leading support is the minimiser set of
`w(a,b,c)=α_a+β_b+γ_c` over the family support. A 4-matching
`D={(a_i,b_i,c_i)}` (all `a_i`, all `b_i`, all `c_i` distinct) is feasible iff
```
w(d) = 0 for all d∈D,      w(s) ≥ 1 for all s∈supp \ D
```
is feasible (LP/HiGHS). Then any 77-fitting tensor with all four `T(d)` nonzero
and nonzero diagonal degenerates as `t→0` to the 4-entry tensor supported on
`D` (via `T_t(a,b,c)=t^{w(a,b,c)}T(a,b,c)`), which is GL-equivalent to `<4>`
(independent coordinates in each mode); every lower-semicontinuous,
GL-invariant, restriction-monotone functional `H` gives `H(T) ≥ 4`.

Results (`scripts/enum77_degen.py`, `outputs/enum77_F357.json`,
`scripts/hitting77.py`, `outputs/hitting77.json`, verification
`scripts/verify77.py`, `outputs/verify77.json`):
* 90,727 support 4-matchings; 3,346 orbits under the 28 support automorphisms
  (translations and reflection on vertices, plus mode swap `0↔1` preserving
  `F357`; note `F357` is symmetric in modes 0,1).
* 3,346 LPs → 139 feasible orbit representatives, full orbit closure = 3,864
  distinct feasible `D` (no missing/extra; checked by orbit expansion).
* Diagonal counts in feasible `D`: `{0:2688, 1:1064, 2:112}` (never 3 or 4);
  no singleton hyperedges, so no individual triple is forced zero.
* Distinct hyperedges `E_D` = `D` minus true diagonal triples: 3,752, sizes
  `{2:112,3:952,4:2688}`.
* HiGHS ILP minimum hitting set = **36** out of 70 off-diagonal triples.
  Therefore:
  - supports `O` (nonzero off-diagonal triples) with `|O| ≥ 35` necessarily
    contain some `E_D` ⇒ `<4> ≤_deg T` (sealed at ≥4);
  - degeneracy-free supports need `|O| ≤ 34`; `outputs/hitting77.json` stores
    an ILP-optimal 34-element `O34` with no `E_D ⊆ O34`.
* All 139 representative weight vectors were rationalised to exact `Fraction`
  vectors and verified over Q: every support exponent is `≥0`, the four
  minimisers have equal minimal exponent and every other of the 73 support
  triples is strictly larger (`outputs/verify77.json:
  num_exact_rational_certificates = 139`).
* `F367` and `F567` have identical counts via the mode permutations above.

Comparison with P3-star (Phase-0, corrected): P3 had 8,470 feasible `D`,
minimum hitting set 36 of 56 off-diagonal triples, max degeneration-free
off-diagonal 20 (and 14 singleton hyperedges). The 77-support families are
larger and have no singleton hyperedges, giving a larger escape locus (≤34
offdiag) and a different threshold (≥35 seals).

## 3. Explicit sparse tensors on the three 77 families

All tensors have all seven diagonal entries equal to 1 (exact normalisation);
entries are in `outputs/sparse_candidates.json` and `outputs/sparse77_tensors.json`.

| tensor | nnz / offdiag | family embeddings | exact flattening ranks (Q) |
|---|---:|---|---|
| lead minimal `O20` all-ones | 27 / 20 | `F357`, `F367` identity; `F567` mode perm `[1,0,2]` | `(7,7,7)` in all three |
| Phase-0 `T_Q4` (rank-4 F matrix) | 14 / 7 | identity in all three (all support triples are clique triples) | `(7,7,4)` in all three |
| new `O34` all-ones (`F357` escape) | 41 / 34 | `F357` identity; `F367` `[0,2,1]`; `F567` `[2,0,1]` | `(7,7,6)` / `(7,6,7)` / `(6,7,7)` |

* The lead `O20` all-ones tensor and the Phase-0 `T_Q4` both contain **no**
  feasible 77-support hyperedge `E_D`; `T_Q4` has only 7 off-diagonal triples
  (support `{(0,0,1),(1,1,0),(2,2,3),(3,3,2),(4,4,5),(5,5,4),(5,5,6)}` plus
  diagonal), so it is an extremely sparse clique-fitting tensor avoiding all
  77-support and all P3 support monomial degenerations. Its `Q=Q~=4` is
  certified by an ordinary restriction, not by a degeneration.
* `O34` all-ones is 77-fitting and degeneration-free by construction, and its
  exact mode-3 flattening rank is **6** (rank 7 on the other two modes); this
  is another genuine non-product slack-rank tensor (`scripts/sparse77_tensors.py`).
* 210 random coefficient probes on random subsets of `O34` (sizes
  4,8,12,16,20,24,34, 30 trials each, integer coefficients in ±1,±2, all
  diagonal 1) produced only exact flattening rank 7; no rank drop was found.
  The all-ones coefficient vector is the special point giving rank 6.

## 4. Plain subrank / asymptotic subrank certificates and search

* **`T_Q4` exact certificate** (`scripts/subrank_cert.py`,
  `outputs/subrank_certificate_Q4.json`):
  with `A=B=C` the 4×7 projection onto coordinates `{0,2,4,6}` (entries 1),
  `(A⊗B⊗C)T_Q4 = diag(1,1,1,1) = <4>` exactly over Q (verified: diagonal all
  1, all 60 off-diagonal entries zero). Hence `Q(T_Q4) ≥ 4`.
  The cut `(modes 1,2)|mode 3` flattening has exact rank 4 (the rank of the
  cyclic-tridiagonal matrix F), and flattening rank is a monotone
  multiplicative upper bound on `Q~`, so `Q~(T_Q4) ≤ 4`; together with
  `Q~ ≥ Q` this gives **`Q(T_Q4)=Q~(T_Q4)=4` exactly**. Mode permutations
  preserve `Q,Q~`, so the same holds for the `F367`,`F567` embeddings.
* **Lead minimal `O20` all-ones:** w3 (`../c7-t-w3/outputs/p1_d4_certificates.json`,
  candidate `T_lead_minO_allones`) produced an exact rational `D4` block-ansatz
  certificate using blocks `{[0,2,3,5],[1],[4],[6]}` (A=B block indicators,
  C solved over Q). We **independently re-verified** those rational maps over Q
  with our own checker: `(A⊗B⊗C)T = diag(1,1,1,1)` exactly, 0 nonzero
  off-diagonal entries (`outputs/w3_cert_checked.json`). Hence
  `Q(T_lead) ≥ 4` exactly. This supersedes our earlier numeric-only statement;
  our own numerical least-squares diagnostic (RMS residual `7.9e-17`,
  `scripts/d4_diag.py`, `outputs/d4_diagnostics.json`) agrees.
* **`O34` all-ones:** numerical `D4` diagnostic RMS residual `9.8e-17`
  (`outputs/d4_diagnostics.json`) — consistent with `Q≥4`, not an exact proof
  from our side. Exact ranks `(7,7,6)`; no exact D4 certificate was supplied by
  w3 for this candidate.
* **Search for `Q(T)=3` / `Q~<theta`:** no certified candidate. All exact
  flattening ranks of all sparse tensors tested are ≥4 (integer floor from
  Stage-34) and in fact ≥6 except `T_Q4`'s cut rank 4; numerical D4 residuals
  near zero for the two unstructured sparse tensors tested suggest `Q≥4`
  there. A numerical coefficient search on the 34-parameter `O34` family for
  rank ≤5 on all three modes reached relative squared singular-tail
  `2.63e-11` after L-BFGS but did not produce a certified rank≤5 tensor
  (diagnostic log `outputs/search_O34_rank.log`). No `H(T)<theta` or
  `Q~(T)<theta` value is proved.

## 5. Characterization summary: which sparse supports admit `<4>`-type degenerations?

Within the **coordinate-weight monomial** class (per-mode vertex weights
`α,β,γ`; four leading entries with distinct coordinates in each mode):

* P3-star support (Phase-0, re-verified here in the phase-1 lineage): `O`
  admits a degeneration iff it contains some `E_D` from the 8,470 feasible
  matchings; minimum hitting set 36 of 56 ⇒ `|O|≥21` seals; escape locus
  `|O|≤20`. (No universal *true-diagonal* 4-term certificate: accepted Pod V
  correction; the Phase-0 `p3_universal_witness.py` docstring is amended: each
  witness is only valid for tensors nonzero on all four entries of its `D`.)
* 77-support `F357` (and mode-isomorphic `F367`,`F567`): `O` admits a
  degeneration iff it contains some `E_D` from the 3,864 feasible matchings;
  minimum hitting set 36 of 70 ⇒ `|O|≥35` seals; escape locus `|O|≤34`.
  Explicit maximal escape support `O34` given. No singleton hyperedges, so
  there are no forced individual zeros.
* The lead's `O20` and our `O34` and `T_Q4`'s 7-entry support are all outside
  the corresponding coordinate-weight degeneration locus; `T_Q4` is however
  still `Q=Q~=4` by restriction. This shows: escaping the monomial
  degeneration seal is necessary for a `Q~<4` candidate, but not sufficient to
  get `Q~<4`; a sparse escape support still needs an independent argument
  ruling out all other restrictions/degenerations.
* **Caveats (honest scope):** the characterization is complete only for the
  coordinate-weight monomial minimiser class; non-monomial GL degenerations
  and non-additive spectral points are not classified. No claim is made that
  every P3/77 tensor is sealed at ≥4: that requires an argument over all
  functionals (or the appropriate lower-semicontinuity hypothesis for the
  displayed monomial degeneration). All count/threshold statements are exact
  for the described finite objects.

## 6. Calibration and consistency checks

* `theta(C7)=3.3176672073940954`, certified lower corridor
  `3.2588407547461085`; `H_f(C7)=3.5`; `alpha(C7)=3`; `minrank_F(C7)=4`.
  C5 `theta=sqrt5` and G27 positive control `Haemers rank 7<9` are inherited
  calibration constants; our exact rank routines were self-checked in Phase 0
  against these values and against integer/Fraction/modular rank agreement.
* `F357,F367,F567` supports were verified to have 77 triples (7 diagonal +70
  offdiag) and the stated mode-permutation isomorphisms.
* Lead minimal support was independently re-checked in Phase 0 and here:
  `O20` has 20 off-diagonal triples, avoids all 77-support hyperedges and all
  P3 hyperedges, and its all-ones tensor fits all three 77 families with exact
  ranks `(7,7,7)`.
* Phase-0 `T_Q4` exact tensor entries are reloaded from the read-only Phase-0
  file and re-verified in all three families (`ranks (7,7,4)`, exact integer
  `D4` restriction maps, `Q=Q~=4`).

## 7. Scripts and outputs (all under this directory)

| script | role |
|---|---|
| `scripts/lib77.py` | 77-family masks/supports, fitting checks, exact Q/mod-p ranks, 4-matching enumeration, symmetry actions |
| `scripts/enum77_degen.py` | enumerate 90,727 matchings / 3,346 reps; HiGHS LP feasibility; exact-ish weights → `outputs/enum77_F357.json`, `outputs/enum77_degen.log` |
| `scripts/hitting77.py` | hyperedges, exact ILP minimum hitting set 36 / O34, mode embeddings → `outputs/hitting77.json` |
| `scripts/verify77.py` | exact re-verification of orbit closure, all 139 rational weight certificates, hitting-set validity → `outputs/verify77.json` |
| `scripts/sparse_candidates.py` | lead O20 and Phase-0 T_Q4 embedded in all three families → `outputs/sparse_candidates.json` |
| `scripts/sparse77_tensors.py` | O34 all-ones construction, exact ranks, 210 coefficient/rank probes → `outputs/sparse77_tensors.json` |
| `scripts/subrank_cert.py` | exact `D4 <= T_Q4` maps and `Q=Q~=4` certificate → `outputs/subrank_certificate_Q4.json` |
| `scripts/d4_lead_ols.py`, `scripts/d4_diag.py` | numerical D4 least-squares diagnostics → `outputs/d4_lead_numeric.json`, `outputs/d4_diagnostics.json` |
| (inline checker; saved in `outputs/w3_cert_checked.json`) | independent exact verification of w3's rational D4 maps for lead minimal O20 |
| `scripts/search_O34_rank.py` | numerical coefficient search for rank ≤5 on O34 (diagnostic log `outputs/search_O34_rank.log`) |

No binary `.npy/.npz` files are produced or retained. All exact assertions are
in JSON outputs and can be re-run with the pinned Python command
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
