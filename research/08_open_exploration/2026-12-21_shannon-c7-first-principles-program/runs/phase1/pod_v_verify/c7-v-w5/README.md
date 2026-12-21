# c7-v-w5 (Phase 1) — adversarial audit of Pod A (algebraic invariants) + prior-art/novelty

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-57` |
| Campaign root | `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` |
| Write scope (ONLY) | `runs/phase1/pod_v_verify/c7-v-w5/` (phase0 read-only; never edit other pods) |
| Target | `runs/phase1/pod_a_algebraic/` |
| Status | live audit; Pod A phase1 dir absent at 13:11 ET, poller running |

Phase-1 role: independent adversarial audit of **Pod A = `runs/phase1/pod_a_algebraic/`**
plus prior-art/novelty checks for emerging Phase-1 ideas. This README, the
`submission.json`/`submission.md` ledger, scripts and captured outputs are the
deliverables.

Nothing here imports Pod A or `scripts/calibration_suite.py`; graph builders are
in `scripts/common.py` (independent; copied from my own Phase-0 audit code).

## 1. Focus of the Phase-1 audit

1. **`G_p(G) = inf_{d,M} ||M||_p^p / d`** (fractional block Schatten-p family):
   - any new explicit block matrix with `Σσ_i(M)^p / d < θ(C7)`?
   - any dual lower bound `G_p(C7) ≥ θ` (all-p) or refined interval/table?
   - independently verify laws: `α ≤ G_p`, strong-product submultiplicativity,
     `p ≥ 1 ⇒ G_p = |V|`, `p→0+ → H_f`; recompute explicit C5/C7 values for the
     best witness; check any claimed exact/rational bound.
2. **`Θ_box` / box-secant `r_+`**:
   - any new power-law construction `r_+(C7^{2k}) ≤ 11^k − 1` or stronger
     certificate (all-`k`)?
   - verify rank-10 Gram claims, exact `10 > 9` non-submultiplicativity,
     non-submultiplicativity and finite-level-only guards; A rank-10 witness
     only gives finite n=2 `√11 < θ`, not a Θ bound.
3. **Other Pod A objects** (`R_PSD`, `H_p` Hermitian, Q-valuation, `Φ_op`/`R`,
   fractional packing, sign-theta, H_A inner rank, cyclotomic/Fourier, Gowers/
   tropical, etc.): audit definitions/laws/values; prior-art duplication.
4. **Errata checks**: hom-direction / monotonicity / integer-obstruction wording;
   did Phase-1 root docs fix `OBJECT.md §0` law (M) and POD_REPORT claims?
5. **Prior art**: rerun archive FTS for any new Phase-1 acronyms; record nearest
   prior and novelty status.

## 2. Verdict vocabulary

- **VALID / PROVED FRAGMENT** — stated laws/values proved or exactly verified
  for the stated domain; may still be closed above θ.
- **CONDITIONAL** — valid reduction/conditional theorem with an explicitly
  unproved ingredient; no all-n proof.
- **REFUTED** — explicit counterexample / law violation / normalization error.
- **OVERCLAIM** — finite-level datum or unchecked statement presented as an
  all-n Theta bound, or proof gap presented as proof.
- **PRIOR_ART** — exact or near-exact duplicate of recorded work; state nearest
  prior path and what (if anything) differs.

Required per candidate: definition/domain, normalization + bound direction,
monotonicity direction (induced-subgraph correct; general homomorphism is the
wrong direction for upper bounds), all-n multiplicativity / closure, strict
evaluation vs `θ(C7)=3.317667207394096`, calibration (`C5=√5`, `G27`, small C7),
collapse check, prior-art note, proof-gap ledger.

## 3. Baseline independent receipts (this Phase-1 workspace)

- `outputs/gp_phase1.txt` / `.json` (`scripts/gp_phase1.py`):
  laws re-verified on 24 random d-representations each for C5/C7 (d=1,2,3),
  `Σσ^p/d ≥ α`; tensor identity verified; explicit witnesses:
  - w4 clique-partition `N_q = Σ_i 1_{P_i}1_{P_i}^T`, `P_i={(i,0),(i+1,1)}`,
    d=2, rank q, singular values all 2 → `G_p(C_q) ≤ (q/2) 2^p`;
  - w2 odd-cycle block matrix (slightly worse).
  - Intervals `[law lower, best explicit upper]` for p∈[0.02,2.0] (table in file).
    **No explicit C7 upper bound below θ** for any tested p; best explicit
    C7 upper `3.5·2^p` = 3.5489 (p=.02), 3.7512 (p=.1), 4.0204 (p=.2),
    4.9497 (p=.5), exact 7 (p≥1); p→0 limit 3.5. C5: `2.5·2^p` = 2.5349 (.02),
    2.6794 (.1), 3.5355 (.5), exact 5 (p≥1); C5² tensor `(2.5·2^p)²`.
- `outputs/box_phase1.txt` / `.json` (`scripts/box_phase1.py`):
  α(C7²)=10 exact MILP; `r_+(C7²)≥9`, `Φ_box(C7²)≥10 > 9 = Φ_box(C7)²`
  (non-submultiplicative); prior Track H rank-10 witness independently
  re-verified (rank 10, λ_min=−2.66e-15, diag 1, max nonedge −0.016348579,
  strict negative); `√11=3.3166247904 < θ=3.3176672074` gap 1.0424e-3,
  **finite n=2 only**; Theta_box power law `r_+(C7^{2k})≤11^k−1` open.
- `outputs/prior_art_phase1.txt` (`scripts/prior_art_phase1.py`): archive FTS
  for Pod A objects and Phase-1 acronyms.
- `outputs/gp_search_phase1.txt` / `.json` (`scripts/gp_search_phase1.py`):
  independent analytic-gradient L-BFGS perturbation search of the clique
  witness for d=2, p∈{.05,.1,.2,.5}: gradient check 3e-9; all perturbations
  stay at clique value `q/2·2^p` (no improvement, no sub-θ value); C7 best
  3.6234/3.7512/4.0204/4.9497 for p=.05/.1/.2/.5; C5 2.5882/2.6794/2.8717/
  3.5355. Supports clique witness as a strong local minimum.

## 4. Prior-art / novelty notes (updated as Phase 1 emerges)

- **`Θ_box` is NOT new — exact Stage-27 prior-art citation (verified lines):**
  - `research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md`
    - L266: heading `## §3. Mechanism 3 — Twistor / Projective Incidence Geometry & Asymptotic Multi-Power PSD Sign-Rank Capacity Θ_Box(G)`.
    - L270–272: *same rank-10 witness*: “Stage 18 (`Stage18UB.lean`) delivered ... an explicit `49 × 10` strict vector coloring of `overline{C_7^{⊠2}}` in `R^10` (`980/980` non-edges strictly negative, zero `sorry`), proving `10 = α(C_7^{⊠2}) ≤ Φ_Box(C_7^{⊠2}) ≤ 11 < 11.006916 = ϑ(C_7)^2`”, plus `Φ_Box(C_7)=3` and `Φ_Box(C_7^{⊠3})≤42<42.875`.
    - L278: Thm 3.1(1) exact identity `Φ_Box(G)=1+rank_+^neg(G)≥...≥α(G)`.
    - L280: exact co-homomorphism monotonicity + continuous-torus equivalence.
    - L291–292: rank 24→14→10; **factorized-bundle Haemers wall `≥3.5`**: “any all-n construction achieving `Θ_Box(C_7):=liminf_n Φ_Box(C_7^{⊠n})^{1/n}<ϑ(C_7)` MUST employ genuinely non-factorized ... arrangements”.
    - L309: `Θ_Box(C_7) := liminf_{n→∞} Φ_Box(C_7^{⊠n})^{1/n}`.
    - L335–348: proof tree — MAIN LEMMA 3.A (all-n non-factorized PSD sign-rank compression; `liminf rank(X_n)^{1/n}<ϑ(C_7)`), **SUB-LEMMA 3.2 (HARDEST OPEN LEMMA — tropical/min-kernel PSD-rank submultiplicativity)**, SUB-LEMMA 3.3 (equivariant-cohomology lower bound).
    - L352–354 (Weak Spot 1): C5 drift warning (`Φ_Box(C5)=3`, `Φ_Box(C5²)=7`); needs non-factorized all-n compression.
  - `.../round2_adversarial_repair/ADVERSARIAL_STRESS_TEST.md` L110–121: §1.3 audit of `S3`; L120 (quoted): “Unless a genuinely non-factorized compression beats `Thm 3.2(4)`'s Haemers wall (`B12`: ≥3.5), `Θ_Box(C_7)` risks drifting to ≥3.5>ϑ_7 (making n=1,2's beats 3 and 11 finite-dimension artifacts!)”.
  - `.../round2_adversarial_repair/REPAIR_SPECTRUM.md` L27 and L163–165: direct `Θ_Box(C7)<ϑ(C7)` **honestly downgraded to Tier-2** because `Φ_Box(C5^{⊠2})=7>6.25` Mycielskian drift warning; risk of drifting ≥ϑ or even ≥3.5 at n≥3; gated on kill-switches `Φ_Box(C7^{⊠3})≤36` and `Φ_Box(H7^{⊠2})<121.15`.
  - `.../round2_adversarial_repair/ROUND2_CONVERGENCE_MEMO.md` L39: S3 status “**CLOSED & GATED (TIER-2)**” (kill-switch gates on the same finite tests).
  - `.../round3_blueprint/EXACT_SOLUTION_DICHOTOMY_AND_FALSIFIABILITY.md` L118: D7 `S3` kill-switch item; `PROGRAM1Q_TRACIAL_AND_PROGRAM3_TENT_HOLEVO.md` L229: strict gating of direct `Θ_Box` claim.
  - `research/02_discovery_stages/stage18/lean_proto/Stage18UB.lean` exists; prior JSON witness re-verified independently in `outputs/box_phase1.txt`.
  **Conclusion:** lead's `Theta_box` (definition, rank-10 witness, factorized wall, finite-level caveat) is a **PRIOR_ART restatement** of Stage-27 S3; only the concrete sharp target `r_+(C7^{⊠2k})≤11^k−1` is a repackaging of the same open Main Lemma 3.A/Sub-Lemma 3.2. Stage 27 already downgraded it to Tier-2; current status remains open/unproved.
- **`G_p` block Schatten**: no exact archive duplicate found. Nearest prior:
  gen17 Thm W25.3 single-matrix `ψ_p` (= d=1 case, recorded killed),
  cycle15 Schatten-p quasi-norm fitting, Li's quantum `O_p` (2.5/3.5 on C5/C7,
  numerically closed), fractional Haemers as p→0 limit of `G_p`. Novelty
  plausible, not externally certified.
- **`F_p` (d=1)** is a prior-art duplicate of killed W25.3 / W1_SPEC
  KT-SPEC-03; **`H_p` Hermitian** nearest prior gen11 PSD/Hermitian Schatten
  collapse, Li O_p; no exact duplicate found but same closed behaviour.
- **`R_PSD`**: FTS hits for "R_PSD" are a different cosine-function name in
  gen12/13, not the PSD min-rank object; no archive duplicate of the PSD
  min-rank functional under that name. Integer + Θ>3.25884 ⇒ ≥4>θ (closed).
- **Q-valuation translate rank** (`τ_d`, `in_w`): no archive hit; prior
  char7_d1 group-ring/circulant study (with n=1 error min 3 vs exact 5),
  R5 group-algebra autocorrelation; negative barrier `(q−2)^d` (rate 5>θ).
- **`Φ_op`/`R`**: no direct archive duplicate; semiring operator-norm closure
  overkills C7 (10/3>θ, prior Stage-18 Thm 3B.1); `R` open.
- **TRMI, EOH**: no archive hits (new Phase-0 Pod E names; Phase-1 Pod E
  proving/falsifying TRMI(1/8), EOH(9/20,1/2)). Not Pod A; noted for novelty.
- **`Q~` asymptotic subrank**: prior W1-TENSOR-03 / stage11 residual; Pod T's
  Phase-1 live obligation is pre-existing open object, not a new duplicate.
- **VBP/row-dependent substitution**: prior external record check
  (`2026-12-18_founding_lab/checks/external_record/README.md`, Zenodo
  25299873) and Phase-0 Pod L; block-system abstraction is prior packaging.

## 5. Phase-0 errata still to verify in Phase-1 root docs

From my Phase-0 audit (phase0 `submission.json`, 23 candidates):

1. `OBJECT.md §0` law (M) stated homomorphism monotonicity in the wrong
   direction (`G→H ⇒ F(G)≤F(H)`; refuted by `C5→K3`, α(C5)=2>1=α(K3)).
   Correct sufficient law: induced-subgraph monotonicity. Was still unfixed at
   13:07 phase0 update — check Phase 1.
2. Integer-obstruction wording: integer `F≥α` alone allows `F(C7)=3<θ`; the
   correct exclusion uses `α(C7²)=10>9=F(C7)²` or `Θ(C7)≥3.25884>3` → `F(C7)≥4`.
3. w1 entrywise-polynomial no-go Lemma 4.3 proof gap (`c_{i0,j0}>0` not
   justified); LP deg≤7 found no counterexample; do not list as proved.
4. w2 Theorem A coherent-configuration scope beyond translation Schur rings
   unproved (F03-C1 excludes non-translation schemes).
5. `minrank(G27)=7` overclaim: rank of witness `I−A` is 7 (`≤7`); α=6 gives
   only `≥6`; equality needs a separate lower bound/source.
6. Sign-constrained theta: nonneg nonedges = θ (not new); nonpos nonedges ≡1
   for every graph (normalization error).
7. Cyclotomic MILP: current M=10 feasible/M=11 infeasible finite n=2 only;
   earlier 12:47 snapshot M=10 infeasible was fixed; K_3 timed out.
8. w4 `G_p` best explicit upper bound is clique-partition `3.5·2^p`, not
   random-start 5.7–6.6; C5 `2.5·2^p`; p→0 limit 3.5.
9. `Θ_box` power law needs all-`k` (subsequence) control; single n=2 beat is
   not a Θ bound; `Φ_box` non-submultiplicative.
10. Lead `R_CSD` etc. wording: `R_PSD(C7)=4` exact lower follows from Θ>3.25884;
    rank-4 witness numerical until certified.

## 6. Pod A Phase-1 audit log

- **2026-12-21 13:10–13:12** — `runs/phase1/pod_a_algebraic/` does not exist
  yet (poll log `outputs/pod_a_poll.log`). Prepared rubric, baseline checkers,
  prior-art FTS, and errata checklist above. Will audit every Pod A Phase-1
  file as it appears; message lead with interim findings and final verdict.

## 7. Scripts

| script | purpose |
| :--- | :--- |
| `scripts/common.py` | own C5/C7/G27 builders, strong product/power, exact rank, MILP α, θ SDP. |
| `scripts/gp_phase1.py` | G_p laws, explicit C5/C5²/C7 interval table, scan Pod A phase1 `.npy` matrices for feasibility/profile. |
| `scripts/box_phase1.py` | Θ_box / r_+ finite beat, non-submultiplicativity, rank witnesses, scan Pod A arrays/docs for power-law claims. |
| `scripts/prior_art_phase1.py` | archive FTS for Pod A objects + Phase-1 acronym frequency. |
| `scripts/poll_pod_a.sh` | 15-min directory snapshot poller for phase1 Pod A. |
| `scripts/phase1_claims.py` | (added as Pod A files appear) independent reproduction/falsification of every new claim. |
| `scripts/build_submission.py` | builds submission.json/md from the audited ledger. |

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<x>.py > outputs/<x>.txt 2>&1`.
No `__pycache__`, no git, no installs, no writes outside `runs/phase1/pod_v_verify/c7-v-w5/`.


## 8. Phase-1 Pod A content arrived 13:24–13:38 ET — audit results

Pod A phase-1 directory was created at 13:19–13:20 and files began appearing at
13:24. All files up to 13:39 ET were read/audited; independent receipts in
`outputs/audit_pod_a_phase1.txt`, `outputs/sym_bounds_phase1.txt`,
`outputs/witness_c74_check.txt`, `outputs/gp_phase1.txt`,
`outputs/gp_search_phase1.txt`. **No root README/OBJECT/CALIBRATION/LEDGER/
BLOCKER/POD_REPORT existed at 13:39 ET (only STATUS.md);** STATUS.md correctly
acknowledges Theta_box is prior art.

### 8.1 w4 G_p searches (`gp_blockcirculant`, `gp_global_scan`, `gp_weighted_cliques`, `gp_blockcirculant_d7`, `diffev_gp`, `gp_seeded_basin`, `certify_clique_rep`, `gp_lower_bounds`)

- **Block-circulant Fourier formula verified** independently: full block-circulant
  M singular values equal union over m=0..6 of symbols `S_m=I+w^m B_+ + w^{-m}B_-`
  to 8.9e-16 (random d=2,3); d=2 clique seed gives exactly `3.5·2^p` (to 8.9e-16).
- Reported block-circulant best: d1 5.0632 (p=.05), d2 3.512151 (p=.005; equals
  clique), d3 5.8150 (p=.5), d4 6.0236 (p=.5), d5 6.0509 (p=.5); d7 JSON
  6.011–6.835. **All > θ.** (d4,d6 padded clique not seeded, so their optimizer
  understates; no consequence.)
- **Global Monte-Carlo** top candidate d=2: rebuilt from x, exact feasible
  (diag_dev=0, nonedge_max=0), rank 7, profile min 3.512637 at p=.005 (slightly
  worse than clique 3.512151), all >θ. d=3 top: feasible rank21, min 6.885354 at
  p=.2 >θ. No sub-θ sample. `diffev_gp.json` 7.30/8.19/10.42 worse;
  `gp_seeded_basin.json` d2 witness unchanged, d4 5.27–5.97 (worse).
- **PSD weighted fractional-clique cover d=2**: the clique-partition point is
  feasible in their polytope and has value `3.5·2^p` (3.512151/.005, 3.524344/.01,
  3.548858/.02, 3.623427/.05, 3.751207/.1, 4.949747/.5). Their reported "best"
  at p=.01/.02/.05/.1 is **worse** than that feasible point by +0.48…+0.51
  (4.020867, 4.041878, 4.105795, 4.257128): SLSQP missed the clique vertex.
  README sentence "best values equal the clique witness at every p" is false
  (it also contains '[worse]'); fix wording. All values still valid upper
  bounds >θ; no improvement.
- **Clique certificate** `N_q²=2N_q`, diag I2, nonedges zero, symmetric, trace 2q,
  exact rank q (q=5,7) — valid, independently reproduced (rank q, σ all 2).
- `gp_lower_bounds.json` honest: rigorous lower 3.2588407547461085; rigorous
  upper `3.5·2^p`; upper_above_theta true at all p∈[.005,.95].
- **Correction to earlier lower-bound table (self-audit + w4 README):** the
  `n^p` bound (5^p/7^p) is **not** a valid lower bound on `G_p` for p<1: with
  d-blocks, `Σσ_i≥nd` gives `Σσ_i^p/d ≥ n^p d^{p-1}`, decreasing in d; it is
  valid only for F_p (d=1). Phase-0/early phase-1 lower entries using 5^p/7^p
  were corrected: valid lower bounds for p<1 are C5 `√5`, C5² `5`,
  C7 `max(√10,33^{1/3},3.2588407547461085)=3.2588407547461085`. Upper bounds
  unchanged; conclusions unchanged (all explicit upper bounds >θ).

### 8.2 w2 symmetry-structured PSD sign-rank floors — **refutes Stage-27 rank-24 claim**

`agents/c7-a-w2/scripts/symmetric_bounds_c7_4.py` + `outputs/symmetric_bounds_c7_4.log`:
wreath-type-invariant circulant PSD strict Gram floors for `r_+(C7^n)`:
**n=2 → 16, n=3 → 74, n=4 → 448** (after update margins 1e-5).

Independent re-implementation (`scripts/sym_bounds_phase1.py`,
`outputs/sym_bounds_phase1.txt`) confirms:
- n=2: R=15 infeasible (delta=-0.02644), R=16 feasible (delta=+0.029607),
  support types `(0,1,1,0)` N=8, `(0,2,0,0)` N=4, `(1,1,0,0)` N=4, rank sum 16.
  Explicit 49×49 Gram: diag 1.0000000004, λ_min −6.1e-15, rank 16, max nonedge
  `−0.02960736`, min nonedge −0.43405 — strict negative.
- n=3: R=73 infeasible (delta=-0.01806), R=74 feasible (+0.004325), rank sum 74.
- n=4: R=448 feasible (+0.000545), rank sum 448 (w2 log; my run to R=448).
- **Refutation:** the rank-16 n=2 Gram is invariant under `D7 wr S2` (f(g) depends
  only on coordinate absolute-distance types), hence under `D7×D7`, is PSD with
  positive diagonal and strictly negative on every nonedge, and has rank 16.
  This **contradicts Stage-27 `spectrum_proposals.md:287` Thm 3.2(1): "Every
  D7×D7-invariant PSD matrix X on C7^2 with X_xy<0 on all non-edges has rank 24"**.
  The value 24 is the rank of their canonical `M2`, not a floor; symmetric-class
  minimum is 16. (Symmetric floors 16,74,448 are far above θ; symmetric
  restriction hurts: global r_+(C7²)≤10<16; no sub-θ route.)
- w2 `lower_bounds_and_lift_rate.py`: q1=4, q2=14; b=3 MILP timed out (60 s)
  but q3=49 known from w1/w5; slice LB ceil(7·14/2)=49; fractional rate rho≥3.5;
  lift DP using only q1,q2 gives U4≤154 (root3.5227), U5..U12 roots 3.58–3.67
  (with actual q3=49 w1 gets U4=147/root3.482); block-simplex lift rate ≥3.5>θ;
  **lift cannot yield sub-θ** (matches Stage-27 factorized-bundle wall).
- w2 `prior_art_audit.json/log`: 12 prior files scanned; supports Theta_box
  PRIOR_ART conclusion.

### 8.3 w1/w5 exact clique covers of C7³ and rank-146 lift for C7⁴

- **Exact `barχ(C7²)=14`** (w1 MILP optimal; w5 MILP; LP 12.25; my earlier
  verification of 14-code/cover). **Exact `barχ(C7³)=49`**: lower bound
  slice-counting: every 3D box/clique meets ≤2 of 7 z-slices, each C7² slice
  needs ≥14 cliques ⇒ m≥ceil(7·14/2)=49; w5 MILP found a 49-box cover (with
  w5's "covering subspaces 8/57" note); w1 LP with slice cuts =49.00000000000002
  and explicit cover attains. I verified w5's 49-box JSON independently:
  49 boxes, covers 343/343 vertices, box size 8, clique violations 0, each box
  meets ≤2 slices per coordinate. **w4's 59-box heuristic (lead) was valid but
  not optimal** (I verified coverage/cliques); exact 49 improves it.
- **Block-simplex lift `r_+(C7^4) ≤ 3m−1 = 146`** (w1 `02_lift_C7_4.py`,
  `witness_C7_4_rank146.npy` 2401×146 int32; m=49): construction `V[(p,z)] =
  (W(z) at 2c(p):2c+2, S_{c(p)} at 2m:)`, W heptagon integer vectors, S simplex
  vectors; rank full 146. I independently verified the saved witness:
  shape (2401,146), modular rank 146 at 1e9+7 and 1e9+9, full Gram `V Vᵀ`
  5,570,320 nonedge pairs all strictly negative (max −1.0, min −90,099,952),
  diag 99,993,674…100,009,372 >0, numeric rank 146 (σ_min 45.44).
  Thus **r_+(C7^4)∈[107,146]**, `Φ_box(C7^4)≤147`, fourth root
  `147^{1/4}=3.482005 > θ`; **not a beat**.
- **Target r_+(C7^4)≤120 is impossible via this lift:** any clique cover has
  `m≥ceil((7/2)^3)=43` (actual 49), so `rank=3m−1≥128>120`. (Actual 146.)
  w1 goal "≤120" must be revised/dropped.
- w1 `03_truncation_probe`: truncating 146-dim V to k=107,108,110,112,115 loses
  strict negativity (max nonedge raw +486…+545, normalized ~5e-6); no rank
  reduction. `04_optimize_truncated.py` still running/initial stats only.
- w5 `block_simplex_lift_c74.py` **crashed** (AssertionError in rational_simplex
  Gram); its independent lift rerun incomplete. w1's lift independently verified
  by me; no issue with mathematics.

### 8.4 lead Phase-1 G_p scripts

- `clique_cover_search.py` heuristic 59-box cover of C7³: valid (343/343 covered,
  all boxes cliques, no clique violations); not optimal (exact 49).
- `gp_spectral_relax.py` / `gp_spectral_relax.json`: numerical SLSQP over
  necessary spectral constraints (sum x=7d, product top 3d≥1, rank≥ceil(3.5d),
  PSD x∈[0,3]). **Not rigorous lower bounds.** Nonconvex + discontinuous rank
  constraint; many entries 1e9 (failures); finite values all >θ (PSD min ~4.0,
  general min 3.732 at d=5,p=.2) but relaxation itself has infimum <θ at small
  p: d=1, p=.1, x=(5,1,1,ε) (sum≈7, product top3=5≥1, rank 4 for ε>0) gives
  Σx^.1≈3.175<θ (limit ε→0, not attained). So values cannot be reported as
  certified `lb`; no feasible x saved. Must be labelled numerical/heuristic.
- `gp_d2_general_search.py` / `.json`: direct real d=2 (56 params) 61 starts
  per p; best equals clique `3.5·2^p` exactly at every p=.005..0.5;
  below_theta false. Valid negative search (analytic gradient; no improvement).
- No `gp_d2_general_search` sub-θ found; no w4 d=2/d=3/d7 sub-θ; no w2; no w1.

### 8.5 Bottom line after Phase-1 content (13:39 ET)

**No complete proof.** Still no explicit G_p(C7) value below θ (best rigorous
upper `3.5·2^p`, limit 3.5) and no dual ≥θ; Theta_box is prior Stage-27 S3 and
its power law remains open (now with rank-16 refutation of one prior Stage-27
floor claim and exact barχ(C7³)=49 / r_+(C7⁴)≤146 >√11-target). All Pod A
Phase-1 results are valid finite calibrations, negative searches, exact
finitaries, or numerical-only outputs; none closes the strict/equality branch.

**Late additions 13:38–13:40 ET:** w1 `04_optimize_truncated.py` (k=120)
stages keep `max_nonedge` positive (min 5.72e-6 at stage 3, never <0), then
crash `TypeError: log() got an unexpected keyword argument 'flush'` after
saving `opt_V_C7_4_k120.npy` — **no rank≤120 strict Gram**; lead
`gp_d2_general_search.json` best equals clique at p=.005…0.5 (below_theta
false); w4 `diffev_gp.json` 7.30/8.19/10.42, `gp_seeded_basin.json` d2
unchanged, d4 5.27–5.97 (worse); w5 lift script still crashes
`AssertionError` in `rational_simplex`; w2 symmetric log remains
16/74/448 (n=2,3 independently confirmed; n=4 feasible at R=448); `w4/submission.json`
exists (not separately audited beyond README/certificates). `runs/phase1/
pod_a_algebraic/` root still only `STATUS.md` at 13:40 ET.
