# Pod T — Phase 1 brief (same 6 roster: `c7-pod-t` + `c7-t-w1..w5`; no new agents)

Campaign root: `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
Phase-0 pod dir (READ-ONLY reference): `runs/phase0/pod_t_tensor/`
**Phase-1 write dir (ALL writes here): `runs/phase1/pod_t_tensor/`**
Read first: campaign `PHASE0_SYNTHESIS.md`; Pod V `runs/phase0/pod_v_verify/CLAIM_LEDGER.md`
(Pod-T entries around lines 130–150 and 870–1120) + `c7-v-w3/submission.md`;
phase-0 `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`, `ADDENDUM_T_FITTING.md`.

## 0. Task-52 obligation (Phase 1)

Focus on the **only unsealed tensor route**: explicit **sparse sound pattern-fitting
C7 tensors** on the escape locus (`<=20` nonzero off-diagonal triples; **include the
three 77-support maximal sound families**), and either

(a) a genuine proof / certified construction that **`Q~(T) < theta(C7)=3.3176672073940954`**
    (equivalently an explicit restriction-monotone multiplicative normalised `H` with
    `3 < H(T) < theta`), OR
(b) a **rigorous lower bound on a class** (e.g. `Q~(T) >= 4` / `>= 7/2` on a class, or
    a generic/nondegenerate dominance theorem `Q(T) >= 4`, or an exact `Q(T)=4`
    certificate, or a proof that a sparse-support class is still sealed `>=4`).

Build explicit tensors + exact subrank / degeneration / rank certificates; use
geometric / arithmetic spectral points if genuinely useful. **No finite-level-only
Theta claim.** Update ledger/blocker.

## 1. Adopted Pod-V corrections (must be honored)

1. **Three maximal 77-support sound families at s=3** (Pod V `c7-v-w3`): with masks
   on the three pairs (12,13,23), bit encoding 1={12},2={13},4={23}; the inclusion-
   maximal graph-universal sound support families are
   `{3,5,7}`, `{3,6,7}`, `{5,6,7}` — each = `K3` (7) plus two `P3` masks,
   support size **77** = 49 clique + 28 non-clique triples (14 + 14 from the two
   P3 patterns). `P3`-star (63) is maximal only among single-connected-pattern /
   AND-closed classes. All three 77 families are mode-permutation isomorphic
   (`{3,5,7}→{3,6,7}` swaps coords 2↔3; etc.) but keep all three explicit.
   Support definition: a triple is allowed by family `S` iff its closed-adjacency
   relation vector `r ⊆ {12,13,23}` contains at least one mask in `S`.
   (For `{3,5,7}`: allowed iff `(12 and (13 or 23))`; equivalently `u1≈u2` and
   (`u1≈u3` or `u2≈u3`).)
2. **S30-3C.1 scope:** it proves `<4> <=_deg T_clique` for the all-ones clique tensor
   (and dense tensors satisfying its selected entries), NOT literally every sparse
   clique-fitting tensor (3 of its 4 selected diagonal triples are not true
   diagonal). Rephrase lower bounds accordingly.
3. **`B9` equivalence:** dual part `Q~ = min_phi phi(T) = inf over (M1)-(M3) H of
   H(T)` is valid (Strassen compactness); the interval-connectedness part is
   external/conditional. Use the dual/compactness form only as needed.
4. `P4` (189) generic is sealed `>=4` by w4 weights; 77-support monomial
   enumeration NOT done in Phase 0 — do it in Phase 1.
5. w4 outputs `p3_hitting_set.json` stale, `p3_universal_witness.json` docstring
   overclaimed; authoritative numbers are the 8470 matchings + lead/w5 recomputed
   min hitting set 36.

## 2. Key prior facts (Phase 0, exact; for reference)

- Capacity implication: sound `T` + (M1) restriction-monotone, (M2)
  multiplicative/submultiplicative, (M3) `H(<m>)>=m` ⇒ `Theta(C7) <= H(T)`. Winning
  value must be non-integer in `(3.2588407547, 3.3176672074)`.
- Every cut flattening rank of every sound tensor `>= minrank_F(C7)=4` (Stage-34);
  all cut-rank / Gaussian-cut-integral geometric means `>=4>theta`; CVZ `F_theta`,
  Strassen `rho^theta`, asymptotic slice rank `>= H_f(C7)=7/2=3.5` (Stage-34);
  integer ranks `>=4`. Only the non-additive asymptotic subrank `Q~` (or a new
  non-slice-rank spectral point) can conceivably be `<theta`.
- `Q(T)=max{m: <m> <= T}` plain subrank; `Q~(T)=lim Q(T^{tensor n})^{1/n}`;
  `Q~=inf_phi phi(T)`; `Q~(T)>=Q(T)>=alpha(C7)=3`; soundness gives
  `Q~(T)>=Theta(C7)>3.25884`. For a winner at the plain level `Q(T)` is an integer,
  so `Q(T)=3` is forced (`3 <= Q(T) < theta < 4`).
- Sparse escape locus for P3: support with `>=36` zero off-diagonal triples
  (`<=20` nonzero off-diagonal, support size `<=27`). Known sparse results:
  w4 exact sparse P3 tensor with `Q=Q~=4` exactly (ranks `(7,7,4)`, avoids all
  8470 matchings); lead minimal escape support all-ones ranks `(7,7,7)`, LS
  `D_4`-restriction residual `3.55e-15` (numeric only); w5: 9/256 D7-circulant
  P3 supports escape coordinate-weight degenerations (O=∅, four size-7, four
  size-14; size-7 have `<7> <= T` exactly char≠2; all ranks `(7,7,7)`).
- Known generic-P3 seal: every P3-fitting T with `>=21` nonzero off-diagonal
  triples satisfies `<4> <=_deg T` via one of 8470 coordinate-weight matchings;
  min hitting set 36/56. No universal true-diagonal certificate.

## 3. Phase-1 work items per worker (do the assigned one; report exact evidence)

- **w1** — 77-support families: construct all three masks/supports explicitly,
  verify count 77 and soundness (Stage-34 Thm 34-T2.1 criterion or direct).
  Extend the arithmetic-tensor-geometry analysis: cut ranks/floors still ≥4;
  search for any *evaluable* non-cut geometric/compatible spectral point on sparse
  77/P3 tensors; try to certify an `H(T)` in the window; if not, record exact
  obstruction. Also attempt a rigorous **generic `Q(T)>=4`** dominance proof
  (see lead script `agents/c7-pod-t/scripts/jacobian_d4.py`: at `T_cover` the
  maps-only Jacobian rank is only 40/64, not a submersion — find a better base
  point or another dominance route).
- **w2** — Exact enumeration/classification for the 3 77-support families:
  monomial 4-matching enumeration (or exact filtering/LP) for 77 support;
  minimal hitting sets / escape supports within 77 support; exact flattening
  ranks/entropies/tensor-rank bounds for sparse candidates; exact subrank
  `Q(T)` certificates (`D_4 <= T` explicit rational maps or exact infeasibility).
- **w3** — Certified real-valued spectral-point bounds on sparse P3 and 77-support
  candidates; new non-additive monotone multiplicative `H` attempts; exact
  algebraic/rational `D_4`-restriction certificates; decide `Q(T)` for sparse
  candidates where possible; audit impossible-H statements.
- **w4** — Construct explicit sparse tensors on the three 77-support families and
  P3 escape locus (`<=20` nonzero off-diagonal triples), build rational/exact
  monomial-degeneration and subrank certificates; search for tensors with
  `Q(T)=3` or `Q~<theta`; characterize which sparse supports admit `<4>`-type
  degenerations; include the lead minimal support and w4 rank-4 tensor as checks.
- **w5** — Audit + obstruction/lower-bound theorems: verify 77-family claims and
  all new certificates; try to prove `Q(T)>=4` or `Q~(T)>=7/2` on a class (e.g.
  all tensors with support inside a maximal 77 family and diagonal nonzero, or
  all sparse supports containing a specific pattern); characterize the `Q<4`
  locus via dominance/Jacobian at a good point; update a Phase-1 claim ledger.

## 4. Rules (same as Phase 0)

- Write ONLY under `runs/phase1/pod_t_tensor/agents/<your-name>/`; lead owns
  `runs/phase1/pod_t_tensor/PHASE1_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`. Do not modify Phase-0 files (read-only).
- Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`; no installs,
  no git, no protected paths, no pycache/binaries (no .npy/.npz outputs).
- Exact/rational or certified intervals only for claims; label numerical
  diagnostics. Calibrate on C5 (sqrt5), G27 (Haemers 7<9), K2/edgeless, C7.
- Deliver in your dir: `README.md`, `submission.json`, runnable `scripts/`,
  captured `outputs/`. Message lead `c7-pod-t` with concise key results; final
  concise answer with evidence paths.
