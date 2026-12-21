# c7-v-w5 (Phase 2) — adversarial audit of Pod A + prior-art/novelty

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-63` |
| Campaign root | `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` |
| Write scope ONLY | `runs/phase2/pod_v_verify/c7-v-w5/` (phase1 read-only; never edit other pods) |
| Target | `runs/phase2/pod_a_algebraic/` (started 13:51 ET; STATUS.md only at 13:52) |
| Status | live audit; poller running |

Phase-2 role: independent adversarial audit of **Pod A = `runs/phase2/pod_a_algebraic/`**
plus prior-art/novelty checks. Pod A's phase-2 STATUS restricts itself to the
**Schatten-p block functional `G_p`** ("Do NOT revisit Theta_box/box-secant").
My brief additionally asks to audit Theta_box/box-secant carried facts, clique
covers 49/14, `Q_H` theta-tightness help, umbrella defect, weighted clique
cover/Haemers/PSD sign-rank, and any new Phase-2 object.

Deliverables: this README, `submission.json`/`submission.md` (per-candidate
verdicts + receipts), `scripts/`, `outputs/` (captured stdout of every
checker). No imports from Pod A; own graph builders in `scripts/common.py`.
Pinned env: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no git, no installs,
no `__pycache__`, no writes outside this directory.

## 1. Focus of this audit

1. **`G_p(G)=inf_{d,M} ||M||_p^p/d`** (M vv-block `I_d`, zero on ordered
   nonedges): any explicit block matrix with `Σσ_i(M)^p/d < θ(C7)`? any
   rigorous dual lower bound `≥ θ`? best known explicit `3.5·2^p`; laws and
   C5/C7 interval recomputation; status of `n^p` for p<1 (invalid for G_p,
   see §3); all structured/general searches; any new exact/rational bound.
2. **Theta_box / box-secant** (carried, phase-1 read-only): power law
   `r_+(C7^{2k})≤11^k−1`; `r_+(C7^4)≤146` (and unattained target ≤120);
   `barχ(C7²)=14`, `barχ(C7³)=49`; Stage-27 prior-art status and the refuted
   rank-24 D7×D7 floor.
3. **New Phase-2 objects**: `Q_H` 49-vertex theta-tight quotient help,
   umbrella defect, weighted clique cover / Haemers / PSD sign-rank.
4. **Prior-art/novelty**: rerun archive FTS for new Phase-2 acronyms; record
   nearest prior and novelty status.
5. **Errata/wording**: homomorphism monotonicity direction, integer-obstruction
   shorthand, no-go proof gaps, finite-level-as-Θ claims.

Verdict vocabulary: **VALID / PROVED FRAGMENT**, **CONDITIONAL**, **REFUTED**,
**OVERCLAIM**, **PRIOR_ART**. Every candidate gets definition/domain,
normalization/bound direction, monotonicity (induced-subgraph correct;
homomorphism direction wrong for upper bounds), all-n multiplicativity,
strict evaluation vs θ, C5/G27/small-C7 calibration, collapse/prior-art,
proof-gap ledger.

## 2. Baseline independent receipts (phase 2, recomputed)

- `outputs/gp_phase2.txt` / `.json` (`scripts/gp_phase2.py`):
  laws re-verified on 24 random d-representations each for C5/C7 (d=1,2,3),
  all `Σσ^p/d ≥ α`; tensor identity to 1e-8; explicit witnesses. Intervals:
  - **C5:** lower `√5=2.23607` for p<1 (the trace derivation does not give `5^p`; stronger block inequality status OPEN, see §7.2), upper best
    `2.5·2^p`: .02 [2.2361,2.5349], .05 [2.2361,2.5882], .1 [2.2361,2.6794],
    .2 [2.2361,2.8717], .25 [2.2361,2.9730], .5 [2.2361,3.5355],
    .75 [2.2361,4.2045], p=1 exact 5, p≥1 exact 5.
  - **C5²:** lower 5, upper `(2.5·2^p)²`: .02 [5,6.4257], .1 [5,7.1794],
    .25 [5,8.8388], .5 [5,12.5], p=1 exact 25. Sanity
    `5≤G_p(C5²)≤G_p(C5)²` passes; tensor identity exact.
  - **C7:** lower `max(√10,33^{1/3},3.2588407547461085)=3.2588407547461085`
    for p<1 (trace derivation does not give `7^p`; block inequality OPEN §7.2), upper `3.5·2^p`: .02 [3.25884,3.54886],
    .05 [3.25884,3.62343], .1 [3.25884,3.75121], .2 [3.25884,4.02044],
    .25 [3.25884,4.16222], .5 [3.25884,4.94975], .75 [3.25884,5.88627],
    p=1 exact 7. **No tested p gives an explicit C7 value below θ**;
    best explicit upper 3.548858 at p=.02 (limit 3.5 as p→0).
  - **Correction (carried from phase 1, refined in §7.2):** the trace derivation of `n^p` (5^p, 7^p) fails for G_p d>1: `Σσ_i≥nd` gives only `Σσ_i^p/d ≥ n^p d^{p−1}`. Whether the stronger inequality `Σσ_i^p≥d n^p` holds for all diag-block-I matrices is OPEN (not refuted; w4/my tests found no violation; J⊗I attains equality). Phase-0/early phase-1 lower entries using trace-only n^p are not used here.
- `outputs/box_phase2.txt` / `.json` (`scripts/box_phase2.py`): α(C7²)=10
  exact; `r_+(C7²)≥9`; `1+r_+≥10>9=Φ_box(C7)²` (non-submultiplicative);
  prior rank-10 witness re-verified (rank10, λ_min −2.66e-15, diag1, max
  nonedge −0.016348579); `√11=3.3166247904<θ` gap 1.0424e-3 finite n=2 only;
  no power law proved.
- `outputs/prior_art_phase2.txt` (`scripts/prior_art_phase2.py`): archive FTS
  for Pod A objects + Phase-2 acronyms (Q_H, umbrella defect, weighted clique
  cover, theta-tight quotient, G_p, theta_w, TRMI/EOH, etc.).

## 3. Carried Phase-0/1 results (read-only, for reference)

- **G_p:** laws (α≤G_p, ⊠-submultiplicative, p≥1 = |V|, p→0 H_f); best
  explicit upper `(7/2)2^p` from w4 clique-partition
  `N_q=Σ_i 1_{P_i}1_{P_i}^T` (`P_i={(i,0),(i+1,1)}`, d=2, rank q, σ all 2);
  all searches (block-circulant d≤7, global d=2,3, weighted cliques,
  lead d=2 real) negative; `G_p≥H_f` open. Phase-1 w4 README corrected the
  invalid `7^p` lower; I corrected my own phase-1 table similarly.
- **Theta_box:** Stage-27 S3 prior art (exact citations in phase-1
  submission/README §8; spectrum_proposals.md:266–354,
  ADVERSARIAL_STRESS_TEST.md:110–121, REPAIR_SPECTRUM.md:27/163–165,
  ROUND2_CONVERGENCE_MEMO.md:39, EXACT_SOLUTION_DICHOTOMY:118,
  PROGRAM1Q:229; Stage18UB.lean same rank-10 witness). Open power law,
  Tier-2/gated. Stage-27 rank-24 D7×D7 floor **refuted** by w2 rank-16
  symmetric Gram (independently verified phase 1).
- **Clique covers/lift:** exact `barχ(C7²)=14`, `barχ(C7³)=49` (slice LB 49 +
  verified 49-box cover); block-simplex lift `r_+(C7⁴)≤146` independently
  verified; Φ≤147, 147^{1/4}=3.482>θ; target ≤120 impossible via lift
  (m≥43 ⇒ rank≥128); truncation/k120 optimization failed.
- **Symmetric floors:** wreath n=2/3/4 = 16/74/448; no sub-θ; symmetric
  restriction hurts.
- **Prior-art FTS (phase 2 additions):** `Q_H` quotient concept is prior
  (`research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/cycle18_sift.md`
  Thm S18.1 exhaustive k=1,2 subgroup quotients Q_H=C7^n/H; §1.2 refutes
  arbitrary-I coset projection upper bounds). "Umbrella" has prior art
  (asymptotic umbrella/Bessel defect, Lovász umbrella purity). "Weighted
  clique cover" classical (Stage18LB Lean weighted clique cover/catalyst).
  TRMI/EOH still no exact archive hits (new names). `F_2/rho_2` prior
  Lasserre-2 lineage. `Q~` prior W1-TENSOR-03/stage11. `VBP` prior external
  row-dependent record.

## 4. Errata still to verify in Phase-2 docs

1. Homomorphism-monotonicity law direction (C5→K3 counterexample); correct
   law induced-subgraph monotonicity.
2. Integer-obstruction shorthand: use `α(C7²)=10>9` or Θ>3.25884.
3. w1 entrywise-polynomial Lemma 4.3 proof gap (`c_{i0,j0}>0` unjustified;
   no counterexample found by LP ≤7) — not proved as written.
4. w2 Theorem A coherent-configuration scope beyond translation Schur rings
   unproved (F03-C1 excludes non-translation).
5. `minrank(G27)=7` overclaim: witness `I−A` rank 7 gives ≤7; α=6 gives ≥6.
6. sign-θ nonpos variant ≡1 (normalization error); nonneg =θ not new.
7. `G_p` lower bound `n^p` (5^p/7^p) invalid for p<1; corrected.
8. Any finite-level value presented as Θ bound = OVERCLAIM.
9. Stage-27 rank-24 floor claim refuted; do not repeat it as fact.
10. w4 README weighted-clique "equal at every p" sentence false (optimizer
    missed feasible clique point at p=.01–.1); fix.
11. w5 `block_simplex_lift_c74.py` crashes AssertionError; w1 lift is the
    valid certificate.

## 5. Phase-2 Pod A audit log

- **13:51–13:52 ET** — Pod A phase-2 dir exists with `STATUS.md` (focus G_p
  only; do not revisit Theta_box). Lead script `gp_d2_complex_search.py`
  (general complex d=2 analytic-gradient multistart; output pending).
  Poller logging every 15 s (`outputs/pod_a_poll.log`).

(Further entries appended as Pod A Phase-2 files/outputs appear.)

## 6. Scripts

| script | purpose |
| :--- | :--- |
| `scripts/common.py` | independent C5/C7/G27 builders, strong product/power, exact rank, MILP α, θ SDP. |
| `scripts/gp_phase2.py` | G_p laws, corrected interval table, scan Pod A phase2 `.npy` matrices feasibility/profile. |
| `scripts/gp_search_phase2.py` | independent analytic-gradient d=2 complex perturbation search (seed clique; local min check). |
| `scripts/box_phase2.py` | box-secant finite beat, non-submultiplicativity, rank witness; scans Pod A arrays/docs. |
| `scripts/prior_art_phase2.py` | archive FTS for Pod A + Phase-2 acronyms. |
| `scripts/poll_pod_a.sh` | 15-min Pod A phase2 directory snapshot poller. |
| `scripts/audit_pod_a_phase2.py` | (added as content appears) independent reproduction/falsification of new Phase-2 claims. |
| `scripts/build_submission.py` | builds submission.json/md from the audited ledger. |


## 7. Phase-2 Pod A content audit (13:51–13:59 ET)

Pod A phase-2 root has only `STATUS.md` (focus G_p only; explicitly "Do NOT
revisit Theta_box"; acknowledges Theta_box Stage-27 prior art). Worker/lead
files below were audited. Receipts: `outputs/gp_phase2.txt`,
`outputs/box_phase2.txt`, `outputs/audit_pod_a_phase2.txt`,
`outputs/w5_sharp_certifier_selftest.txt`, `outputs/w4_test_block_np_rerun.txt`,
`outputs/prior_art_phase2.txt`, `outputs/pod_a_poll.log`.

### 7.1 Headline: no sub-theta G_p value, no dual ≥θ

All explicit matrices/certificates are ≥ clique profile `3.5·2^p` > θ; no
rigorous dual lower bound ≥θ; `G_p≥H_f=3.5` open. Best explicit upper remains
`(7/2)2^p`: 3.512151 (.005), 3.548858 (.02), 3.623427 (.05), 3.751207 (.1),
4.020444 (.2), 4.309005 (.3), 4.949747 (.5), 6.531231 (.9), 6.761554 (.95),
7 (p=1); limit 3.5. C5 upper `2.5·2^p`; C5² `(2.5·2^p)²`.

### 7.2 n^p status corrected to OPEN (not "invalid")

My phase-1 correction said `n^p` (5^p/7^p) is invalid for G_p. Precisely: the
**trace derivation** `Σσ≥nd ⇒ Σσ^p≥(nd)^p ⇒ /d≥n^p d^{p−1}` does not give
`n^p` for d>1. It does **not** refute the inequality itself. w4
`test_block_np.py` tested the stronger candidate `Σσ_i(M)^p ≥ d n^p` for
arbitrary matrices with d×d diagonal blocks `I_d` (no nonedge constraints) at
15 (n,d,p) points, 15 L-BFGS starts each: **no violation**; my independent
random probe (4000 matrices per point, n=2,3,d=2,3,p=.1,.5,.9) found **no
violation**, with best values equal to `d n^p` (attained by `J_n⊗I_d`).
Caveat: w4's optimizer **misses the J⊗I equality point** (e.g. n=2,d=2,p=.1
best 3.0365 vs target 2.1435), so its "best" is not the infimum; no
counterexample nonetheless. If `Σσ^p≥d n^p` is proved for all
d-representations, then `G_p(G)≥|V|^p`; on C7 `7^p≥θ` for
p ≥ ln θ/ln 7 = 0.61645…, closing those p; small p would still need
`H_f→3.5`/continuity. It is an **OPEN conjecture** worth pursuing
(`P2-NP-INEQUALITY` in submission).

### 7.3 w4 Phase-2 negative searches + relaxation audit

- `gp_round2_d2` (eps-homotopy, 17 seeds, correctly initializes best to witness):
  **improved=False at every p** .005–.9; best = witness (e.g. p=.5
  4.949747468). `gp_round2_dims`: d=3 base 4.699–5.2; d=4 padded clique
  3.548858…; d=5 base 5.62…; d=6 padded clique; **improved=False all**.
  `gp_round2_hermitian`: best=witness all p, improved False. `gp_rank_targets`:
  AP rank targets 7,11,… have huge σ, profiles 6.6–16.6 >θ.
- `lower_bound_relaxation.py` imposes **sum σ = 14 equality** though only
  nuclear ≥14 is necessary; extra restriction raises the min. Its values
  5.49(.02), 4.93(.1), 4.75(.2), 4.77(.35), 4.71(.5) are SLSQP numerics, NOT
  valid lower bounds on G_p.
- `relaxation_global.py/json`: with sum=14 and product top6≥1 (six top values)
  DE finds relaxed minima 3.0009(.02), 3.0188(.1), 3.0792(.2),
  3.2693(.35), 3.6195(.5) — **below θ for p≤.35**; one-large pattern tends to 3
  as d→∞. Correctly demonstrates spectral constraints alone are insufficient
  for a uniform lower bound; those σ vectors are not shown realizable. (My
  earlier x=(5,1,1,ε) remark was the same phenomenon.)

### 7.4 w5 exact certifier + certificates

`sharp_certifier.py` (exact Fraction): rational θ enclosure width 3.73e-61
(float endpoints match θ to 4.4e-16); rational rank-factorization; exact
charpoly/Sturm eigensolver; σ^p interval arithmetic. I ran its selftest and
imported it:
- clique N7 (d=2 rational): intervals at p=1/200,1/100,1/50,1/20,1/10,1/5,1/2,
  9/10,19/20 all **certified_above_theta**, below False; rank7. Selftest
  output: p=1/200 [3.512151120], 1/20 [3.623427233], 1/5 [4.020444242],
  1/2 [4.949747468].
- `candidate_rational_similarity_d2.json` → `certify_rational_similarity_d2.json`:
  valid 14×14 rational d=2 representation; p=1/200 [3.51583760712,
  3.51583760722] above θ; p=1/20 [3.6618251116,3.6618251117] above θ; rank7.
- `candidate_integer_rank14_d2.json` → exact certificate p=1/200
  [7.0055344589,7.0055344654] above θ; rank14.
- `search_gp_phase2.json`: random integer scan (920) best 3.5165556; sparse
  6.005; D7 symmetric = clique; similarity family n=300 best 3.512748 >
  clique 3.512151; all >θ. `general_d2_gradient` best 6.50–6.87 is **worse
  than feasible clique** — same start-value-omitted bug as lead (w5 recheck
  peer PASS only checks >θ, misses this).
- `profile_analysis.json`: threshold table showing for a spectral profile with
  k large σ~14 and rest ε, ε must be ≲ threshold to go below θ; one-large
  ε→0 gives 0.5066<θ at p=.005. This is a **spectral frontier only**, not a
  feasible matrix; w5 states frontier alone does not exclude θ.
- **Hygiene violation:** w5 created `scripts/__pycache__/*.pyc` inside Pod A
  phase2 at 13:53:48 and 13:55:12 (and 13:57:50); flag to lead.

### 7.5 w1/w2 Phase-2 searches

- w1 `01_rank7_manifold`: 120 trials, 61 good real rank7; best min-over-p
  3.512175022 at p=.005 (slightly worse than clique 3.512151 by 2.4e-5);
  profile .005 3.512175, .02 3.548955, .05 3.623674, .1 3.751718, .2 4.021539,
  .5 4.953118; no subθ. `03_rank_r_and_01_search`: rank8 4.0107, rank10
  5.0074, rank12 6.0045, rank14 6.9877; 0/1 SA returns N7; no subθ.
- w1 `02_matching_search`: **exact enumeration of all 16,640 perfect matchings**
  of C7[K2] (16 cycle types). Best per p equals the N7 clique partition
  exactly: .001 3.50242686, .005 3.51215112, .02 3.54885818, .1 3.75120712,
  .5 4.94974747, .99 6.95164747. Exhaustive within perfect-matching class only
  (not all matrices); no subθ.
- w1 `04_general_lbfgs.json/log`: starts N7 (val best), N7 perturbations and
  random starts; best always N7 value (3.548858/.02, 3.751207/.1,
  4.949747/.5); perturbations worse 5.06–6.3; no subθ.
- w2 `gp_blockcirculant_explore`: d=2 best=witness exactly; d=3 5.02/5.73
  worse; symmetry general: Hermitian d=2=witness, reflection 5.62–6.08 worse,
  Hermitian d=3 6.24–6.66 worse, general d=2=witness. `symmetrization_counterexample`:
  averaging a matrix with its Hermitian symmetrization can *increase* Σσ^p
  (p=.5 example M_p_sum 8.3496 vs avg 8.3097), showing symmetrization is not
  a valid reduction; no candidate.

### 7.6 Lead Phase-2 search bugs (negative results still true)

- `gp_d2_complex_search.json`: reported best 6.498993(.005), 6.492861(.01),
  6.483567(.02), 6.504984(.05), 6.499455(.1), 6.259134(.2), 5.999207(.3),
  5.870937(.5) — **all worse than the feasible clique witness**
  3.512151/3.524344/3.548858/3.623427/3.751207/4.020444/4.309005/4.949747 by
  +2.99…+0.92. Source: `best=1e9`; only minimized endpoints r.fun compared;
  witness_x() is in starts but its starting value is never recorded, and
  L-BFGS moves away from the nonsmooth witness. Gradient itself matches
  finite differences (3e-9). `below_theta false` is correct but "best" is not
  a best-known value; must initialize best to witness value and save x.
- `gp_rank7_manifold.json`: reported best_Gp_.05=4.164029 is **inflated by
  summing (σ≈1e-16)^0.05≈0.15 of numerical-zero singular values**:
  thresholded (σ>1e-9) value = 3.623456, which is ~clique at p=.05
  (3.623427) slightly worse, still >θ (margin .3058). pseudodet 128.0–129.85.
  No matrices saved; only svals. Reporting bug only; no subθ.

### 7.7 POD_REPORT/root status and prior-art novelty

- Pod A phase2 root still only `STATUS.md` at 13:59 ET; no OBJECT/CALIBRATION/
  LEDGER/BLOCKER/POD_REPORT. STATUS correctly restricts to G_p and states
  Theta_box is Stage-27 prior art / do not revisit.
- Carried `Theta_box` facts re-verified by `box_phase2.py`: α(C7²)=10,
  r_+≥9, 10>9 non-submultiple, √11<θ finite n=2 only, prior rank-10 witness
  strict negative. No new power law. r_+(C7⁴)≤146 / root3.482>θ; target≤120
  impossible via lift; barχ(C7²)=14, barχ(C7³)=49 (phase1).
- Prior-art novelty (phase2 FTS): **Q_H quotient prior** (cycle18 Thm S18.1
  exhaustive k=1,2 subgroup quotients; §1.2 arbitrary-I coset projection
  refuted); Pod L phase2 49-vertex θ-tightness is a new specialization, not
  Pod A. **Umbrella/Bessel defect prior** (asymptotic_dual_attack Track1_UB;
  invention-first blackboard). **Weighted clique cover prior** (Stage18LB).
  TRMI/EOH still zero exact archive hits. `Q~` prior W1-TENSOR-03/stage11.
  `F_2/rho_2` prior Lasserre-2 lineage. `VBP` prior external row-dependent.
- Carried errata still unfixed in phase0/phase1 root docs (homomorphism law
  direction, integer shorthand, W1-D Lemma 4.3 proof gap, W2-A non-translation
  scope, minrank(G27)=7, sign-theta nonpos=1, w4 weighted-clique sentence,
  w5 pycache). Phase-2 STATUS did fix the Theta_box scoping.

### 7.8 Bottom line after Phase-2 Pod A content (13:59 ET)

**No complete proof.** Every new Phase-2 G_p certificate/search is above θ or
negative; no explicit matrix below θ, no rigorous dual ≥θ. Two reporting bugs
in lead/w5 searches must be fixed (best worse than feasible witness; zero-sigma
power inflation). The only potentially closing new lead is the **open block
inequality Σσ_i(M)^p ≥ d n^p for diag-block-I matrices** (numerically supported,
unproved); if proved it gives G_p(C7)≥7^p and closes p≥0.6165. Theta_box
remains prior art with open power law. Q_H is a prior quotient concept, new
49-vertex specialization belongs to Pod L, not Pod A.
