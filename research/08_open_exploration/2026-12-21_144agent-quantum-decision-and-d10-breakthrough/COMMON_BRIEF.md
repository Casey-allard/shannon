# Common brief — 2026-12-21 quantum decision & d10 breakthrough campaign

**Read this file, `TARGETS.md`, `PRIOR_STATE.md`, and the full current
obstruction map before any work.**

- Campaign root (ONLY write here):
  `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/`
- Base commit: `a5a45703` (origin/main at launch).
- Full exclusion atlas:
  `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
  (Buckets 1–37 plus the existing prior-state closure records).
- Prior lower/quantum campaign: `.../2026-12-21_144agent-lower-and-quantum-breakthrough/`
  — **read-only**. The concurrent `.../2026-12-20_2026-12-20_144agent-global-tournament/`
  is **also strictly read-only**.

## Mission

1. Decide the entanglement-assisted problem `alpha*(C7⊠²) in {10,11}`:
   - Pod 1: fix all four blockers in the degree-4 clique-localizer/NPA model
     and produce an exact symmetry reduction + direct m=11 feasibility/Farkas
     certificate (or honest open outcome);
   - Pod 2: push an m=11 POVM/projective code below 1e-12 in higher local
     dimension / Z7^2-covariant search and lift any survivor to an exact
     cyclotomic certificate.
2. Break the certified lower bound `3.2588407547461085` via the d=10
   `M=134705` Gao construction (need `M>=135093`) and high-d non-K5 twisted
   constructions in d=7,8,9,11,12.
3. Probe only the unclosed upper-bound frontiers listed for Pod 4.
4. Pod 5: kernel-certify O(M) bucket checkers for d5 M367, d6 M1120, d10
   M134705 (and new records), plus an exact rational PSD/Cholesky Farkas
   verifier for Pod 1/Pod 2 certificates.
5. Pod 6: independent exact/tamper-proof audit, two hard syncs, no inflated
   claims.

## Protected paths and hard guardrails

- **Never modify:** `ShannonC7/`, `papers/`, `RESULTS.md`,
  `research/02_discovery_stages/`, `research/05_exact_theta_stages/`, and
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`.
  Also treat the prior `2026-12-21_144agent-lower-and-quantum-breakthrough/`
  directory as read-only.
- **No git commands by teammates.** No commit/push/switch/stage/restore/clean.
  Root alone commits after checking the diff touches no protected or old path.
- **Do not spawn new agents beyond your assigned pod roster** (24 per pod;
  Pod 4 = 12 upper + 12 lower seats in the brief, but this campaign has six
  top-level pods: Pod 1..6 each exactly 24 agents including lead).
- **Environment:** always `CUDA_VISIBLE_DEVICES=""` and pinned Python
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Available packages:
  numpy, scipy, cvxpy, clarabel, scs. `sympy` and OR-Tools are **not**
  installed; do not install packages. Never use the wick GPU. No compiled
  binaries or `__pycache__`/`.pyc` left in the repo.
- **Round-1 isolation:** pods 1–5 must not read other pods' Round-1 outputs
  before the root announces the hard sync. Pod 6 may read prior repository
  sources and shared verifier/protocol but not Pod-1..5 outputs before sync.
  The shared `checks/verify_lower_and_quantum.py` and any Pod-6 rational
  verifier are infrastructure, callable by all pods.

### EXPLICIT KILL-LIST — do not repeat these

- **DO NOT run local/LNS/SA/tabu/quotient polishing on d=5 M=367 or d=6
  M=1120 inside the K5 Bragg frame.** Both the 72 Round-2 agents and exact
  42/42 full-hyperplane-slice MILPs confirmed that basin is flat and rigid.
- **Do not re-run:** pure or defected circulant/skew-circulant Bragg lattices
  in d=6..9; non-symmetric Haemers minrank on `C7^⊠2`; single-copy CLP slice
  rank; Bukh–Cox k=2; the unreduced 4,957-var CLARABEL K-lift with max-p
  objective.
- Do not re-propose any closed Bucket 1–37 mechanism. Read the map and state
  which closed assumption each proposed new mechanism genuinely breaks.

## Exact target correction (important)

The true minimal integer thresholds to beat `3.2588407547461085` are:

`d7=3904, d8=12721, d9=41455, d10=135093, d11=440246, d12=1434689`.

The brief's `d8>=12566` and `d9>=40948` are **below** the certified baseline
(their roots are 3.25386576 and 3.25439527); treat them only as intermediate
non-K5 milestone markers, not baseline beats. The d10 threshold 135,093 is
correct, and the brief's d11 440247 / d12 1434696 do beat baseline.

## Pod assignments (Round 1)

### Pod 1 — Quantum alpha*(C7⊠²)=10 upper certification (24 agents)
Fix the four prior blockers: (i) quotient the degree-4 clique-localizer/NPA
moment matrix by `Aut(C7^⊠2)=D7 wr S2` (order 392) and `S11` measurement
permutation symmetry, removing explicit-zero bloat, 552 missing zero rows, and
23 redundant inequalities; (ii) direct m=11 feasibility/Farkas infeasibility
instead of max-p; (iii) solve with CLARABEL or a high-precision conic solver
and rationalize/interval-certify the dual Farkas witness `Y⪰0` (zero
float-only or SCS-only claims); (iv) six-agent parallel sub-track to close the
Gap Lemma strip inequality (`Tr V_P<=3`, `S_a>=1`, d>=4).
Write under `runs/round1/pod1_quantum_upper/`.

### Pod 2 — Quantum alpha*(C7⊠²)=11 lower construction (24 agents)
Polish the corrected site-dependent GNS `Gc` (3.2636e-5) and d=6 (2.5093e-6)
arrays with Riemannian trust-region/L-BFGS/alternating projections; expand
local Hilbert dimension to d=7,8,9,10,11 (especially d=7, the natural
Weyl–Heisenberg / Z7^2-covariant dimension for C7) and non-commuting
projective representations. Any `<1e-12` survivor must be lifted to an exact
algebraic/cyclotomic Q(zeta7) certificate before claiming m=11.
Write under `runs/round1/pod2_quantum_lower/`.

### Pod 3 — World-record lower-bound push: d=10 and non-K5 high-d (24 agents)
Part A (12 seats incl. lead): d=10 primary assault from verified `M=134705`
(only 388 short of 135093): multi-layer Gao/generalized blowups, non-binary
outer codes (ternary/quaternary/RS codes over Z7^5 coset partitions), targeted
cavity-MILP along the Gao stitching interface.
Part B (12 seats): non-K5 twisted & multi-domain packings in d=7,8,9,11,12:
break `k0=0` Bragg lock-in from iteration 0 using twisted-phase `k0!=0`
global Belief/Warning Propagation decimation, piecewise-lattice domain-wall
stitching, and lifted products of d4 M108/d3 M33. Target baseline beats:
d8>=12721, d9>=41455, d11>=440246, d12>=1434689; d8 12566 and d9 40948 are
only milestone markers.
Write under `runs/round1/pod3_lower_bound/`.

### Pod 4 — Unclosed upper-bound frontiers beyond Lovász theta (24 agents)
Only mechanisms not closed by Buckets 1–37 or exp168–173:
1. asymptotic spectrum / Strassen–Zuiddam–Vrana duals: fractional Haemers over
   F_p for p in {2,3,5,7,11} at blowup k>=3 and non-Lovász quantum functionals
   on C7 and C7^⊠2;
2. symmetry-reduced higher-order Lasserre/Schrijver `vartheta'` on C7^⊠3
   (343 vertices), quotient by Aut(C7^⊠3)=D7 wr S3 (order 16464; the brief's
   stated 2058 is the rotation subgroup C7 wr S3), check finite-d ceilings
   vs theta(C7)^3=36.517;
3. polynomial/tensor-rank methods on C7^⊠3, asymmetric subrank/slice-rank
   lifts beyond single-copy CLP.
First screen each proposed mechanism against Buckets 1–37 and exp168–173 and
record why it is genuinely open. Write under `runs/round1/pod4_upper_frontiers/`.

### Pod 5 — Lean 4.32.2 O(M) bucket-checker certification & rational dual verifier (24 agents)
Pure Lean 4.32.2, `Init`-only, zero `#eval`, zero `native_decide`, zero
`sorry`/`admit`, axioms subset `{Classical.choice, Quot.sound, propext}`.
(a) Implement and kernel-verify the O(M) spatial-bucket independence checker
for d5 M367, d6 M1120, and d10 M134705 (plus any new Pod-3 record).
(b) Build a Lean 4 exact rational PSD/Cholesky Farkas verifier so any rational
dual from Pod 1 (or exact cyclotomic POVM from Pod 2) can be kernel-certified
immediately in Round 2.
Never edit `ShannonC7/`; write under `runs/round1/pod5_lean/`. Record compile
logs and `#print axioms`.

### Pod 6 — Independent adversarial auditor (24 agents)
Use pinned `checks/verify_lower_and_quantum.py` (copied v1.1.0) plus build a new
rational Farkas verifier. Strict read-only verification of Pods 1–5:
double exact zero-conflict checks, exact Fraction torus checks, CLARABEL
dual-eigenvalue/primal-dual residual checks, POVM Gram/orthogonality, Lean
kernel replay/static scans. Audit protected-path and concurrent-tournament
mtimes. Build deterministic self-tests. Round 1: no reading Pod-1..5 outputs
until root signal. At sync write `SYNC_01.md/json`; after Round 2 write
`SYNC_02.md/json`. Do not modify other pods or master map.
Write pre-sync under `runs/round1/pod6_audit/`.

## Roster and evidence contract

- Exactly **24 agents per pod**, lead + 23 direct workers (Pod 1,2,3,4,5,6).
  Pod 4's 12 upper/12 lower seats and Pod 1's six-agent Gap sub-track are
  internal assignments, not extra agents.
- Every agent gets a distinct assignment and writes under its own directory
  `runs/round1/<pod>/agents/<agent>/` with `submission.json`, `README.md`,
  runnable scripts and exact captured outputs (or compiled Lean/logs).
- Pod lead writes `ROSTER.json`, `POD_REPORT.md/json`. Roster counts must be
  exactly 24.
- Any witness/manifest uses the formats in `CERTIFICATE_FORMAT.md` / the
  shared verifier `--schema`. No prose-only claims; no float-only record;
  label all partial results honestly by status.
- Write continuously. The root will freeze and signal hard sync after all pods
  report. No arbitrary time caps or quit talk; stop only when deliverable or
  concrete blocker is recorded.

## Two-round cadence

1. **Round 1 isolated** on the assigned targets. Pod 6 builds exact verifier
   and rational Farkas verifier and self-tests.
2. **SYNC_01**: Pod 6 audits all Pods 1–5 artifacts fresh; root reviews.
3. **Reallocation**: dead tracks move to the strongest current lead; Round 2
   pushes whichever construction beats 3.2579 in Round 1 and finishes
   rational/interval quantum certification.
4. **SYNC_02**: final adversarial audit, final claims, root commits cleanly
   to main after verifying zero protected and zero old-tournament paths.
