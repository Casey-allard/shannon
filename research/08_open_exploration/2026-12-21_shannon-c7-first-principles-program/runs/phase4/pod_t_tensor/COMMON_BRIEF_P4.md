# Pod T — Phase 4 brief (`task-69`, tree `tree-6be26c8968d658d3`)

**Same 6 roster: lead `c7-pod-t` + `c7-t-w1`..`c7-t-w5`; no new agents.**
**ALL Phase-4 writes under `runs/phase4/pod_t_tensor/`** (phases 0–3 read-only).

Read first: campaign `PHASE3_SYNTHESIS.md` (and `PHASE2_SYNTHESIS.md`);
Pod V Phase-2 ledger `runs/phase2/pod_v_verify/CLAIM_LEDGER.md` entries
`P2-RESULT-T`, `P2-T2`, `P2-T3`, `P2-T4`, `P2-CORR-REGISTER`;
Phase-2 Pod T `runs/phase2/pod_t_tensor/PHASE2_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`;
Phase-1/0 docs as needed.

## 0. Mission (task-69)

Continue the only unsealed tensor route: sparse sound pattern-fitting C7 tensors.
**Continue hard sparse `Q~` candidates**:
- `O34_allones` **F567** (F357/F367 accepted `Q≥4` via Pod V-audited repaired
  40×40 Krawczyk; F567 symmetric rank only 37–39, numeric-only);
- **hard P3** escape candidates: `P3rec6`, `P3rec8`, `P3rec9` (rank `(7,6,7)`,
  numeric residual `~1e-16`, no coordinate/block certificate), plus
  `P3rec10–15` and 4 rank-`(7,7,7)` candidates;
- **hard 77** escape candidates: 15/31 without coordinate/block certificate,
  especially the four rank-`(7,7,5)` 41-nnz tensors, 8 rank6, 3 rank7.

Seek:
1. **Full-rank exact `D4`/Krawczyk certificates** for these candidates
   (general non-symmetric maps; maps-only rank 64; corrected 40×40/64×64
   Krawczyk; exact rational maps), or **new subrank spectral points** `H` with
   `H(T)<theta` (weaker `<3.5`);
2. exact `Q(T)=3` witness + certified `Q~(T)<theta`; or
3. extended lower bounds/seals (all-`T` coordinates strata, Q≥4 for classes).

**No finite-level-only Θ claim.** Every claim exact/rational or certified
interval; numerical residuals only diagnostic.

## 1. Carried facts / valid criteria / errata (must honor)

- Capacity implication & all-`H` seal: `(M1)` monotone, `(M2)` submultiplicative,
  `(M3)` `H(⟨m⟩)≥m` ⇒ `H(T)≥Q~(T)≥Q(T)`; any exact `Q(T)≥4` seals every
  admissible `H` at `≥4>theta`.
- **Dominance criteria (correct):** maps-only Jacobian rank **64** at an exact
  rational point `(T0,A,B,C)` with `(A⊗B⊗C)T0=D4` is a valid submersion
  criterion ⇒ `Q(T)≥4` on a nonempty Zariski-open dense subset of the linear
  stratum through `T0`. Combined `[δT|maps]` rank 64 alone is NOT sufficient
  for projection openness; containment `im(L_T)⊆im(J_maps)` is tangent-only
  (retracted). Maps-only ranks at the 16 phase-1 exact points are 40..56 (<64);
  no sparse-stratum dominance proved. Phase-1 generic full-77 dominance
  (maps-only rank 64) stands.
- **O34 status:** F357/F367 `Q≥4` accepted computer-assisted exact (Pod V
  exact-rational interval audit of w3 repaired 40×40 Krawczyk, margins
  2.1469446492e-6 / 3.3665207693e-6). Original 36×36 withdrawn. **F567
  numeric-only (no rank-40 symmetric point; best rank 39).**
- **11 coordinate-sealed sparse strata all-`T` `Q≥4`** (w5 phase2):
  T_w4_rank4_P3, edge01, p3_extra14, random P3 8/12, random77 S357/S367_20,
  T_cover, O20extra 357/367/567.
- O7 (7-offdiag coordinate-blocking, clique-supported, P3+F357 escape) exact
  rational block-ansatz `Q≥4`. T_Q4 `Q=Q~=4`. 16 phase-1 exact certificates.
- w4 phase-2 new sparse catalogs: `agents/c7-t-w4/outputs/escape_search_p3.json`
  (60 P3 maximal escape supports), `escape77_milp.json` (31 77 escape supports,
  15 hard incl. four rank `(7,7,5)`); w3 `p2_hard_screen.log` (P3rec6/8/9
  numeric-only; rec10–15 & hard77 unfinished); w2 phase2 partial cert scans.
- **Errata (Pod V):** w3 hard screen records 2,3,4 exact "per log" but maps not
  persisted ⇒ reported unverified (need explicit maps); w4 border-rank LBs do
  NOT lower-bound subrank/Q~; PHASE2_RESULTS "combined rank64" wording invalid
  (no claim used it); w4 rank-count slip 10+2 vs 12; O34 F567 remains numeric.
- Arithmetic-paper geometric functionals: cut ranks/cut integral ≥4; CVZ
  `F_theta`, Strassen `rho^theta`, asymptotic slice rank ≥`H_f(C7)=7/2`;
  integer ranks ≥4; only non-additive `Q~`/new spectral point could be `<theta`.

## 2. Suggested assignments (all in own dirs; message lead with exact results)

- **w1** — F567 O34 & general-map certificates: search general non-symmetric
  real solutions with high/full maps-only rank (84 vars; do not restrict to
  symmetric ansatz); if a rank-64 point is found, build exact rational
  Krawczyk/interval certificate on a full 64-row square subsystem (20 fixed
  vars) with exact rational interval arithmetic; attempt exact rational map
  reconstruction; report max ranks and any certificate.
- **w2** — Hard P3/77 exact certificates: complete screening all 26 hard
  candidates; new exact rational ansätze for C-linear solving with general A,B
  (e.g. 0/1/±1 rows, partition pairs, symmetry-reduced), rational
  reconstruction from high-precision solutions; identify any candidate with no
  exact certificate to date; report per-candidate status/maps.
- **w3** — Krawczyk/certified reals for hard P3/77: rectangular/full-rank
  interval Newton where a rank-r point exists (size equal to image rank r,
  with remaining rows/interval residuals checked or exact symmetry coverage);
  attempt F567 with non-symmetric or different ansatz; exact rational intervals
  for any pass; honest status.
- **w4** — Constructive hard candidates & search `Q=3`/new `H`: additional
  sparse escape supports, algebraic families, exact rank/Koszul/subrank
  checks; look for candidate whose D4 restriction fails numerically or
  structurally; new monotone multiplicative functional attempts.
- **w5** — Audit + lower bounds: independently verify new certificates/claims;
  reconcile Phase-2 errata; try to prove `Q(T)≥4` for a larger sparse class
  (e.g. all support size ≤ some threshold, or the F567 O34 support); maintain
  claim ledger/blocker; audit Pod V requests.

## 3. Rules (same)

- Write ONLY under `runs/phase4/pod_t_tensor/agents/<your-name>/`; lead owns
  root `PHASE4_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`.
- Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs/git/network/
  protected paths/pycache/binaries (.npy/.npz forbidden).
- Deliver in own dir: `README.md`, `submission.json`, `scripts/`, `outputs/`.
- Calibration: C5=√5, G27 rank 7<9, K2/edgeless, C7 corridor. No finite-only Θ.
