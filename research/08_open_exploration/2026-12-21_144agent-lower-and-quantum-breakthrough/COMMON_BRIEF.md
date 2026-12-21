# Common brief — 2026-12-21 lower-bound / quantum 144-agent campaign

**Read this file, `TARGETS.md`, and the full current obstruction map before any work.**

- **New campaign root (ONLY write here):**
  `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/`
- **Mandatory exclusion atlas (read fully, all Buckets 1–37):**
  `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
- **Previous campaign (STRICTLY OUT OF SCOPE; do not modify, delete, or use as a scratch area):**
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`
  It is running concurrently under Antigravity. Treat it as read-only external
  history; do not write there and do not use its changing files as evidence.

## Mission

Push the **constructive lower bound** `Theta(C7) >= 3.2588407547461085` upward,
ideally toward `3.260+` or `vartheta(C7)=3.3176672073940954`, and decide the
entanglement-assisted problem `alpha*(C7⊠²) in {10,11}`.

This is not another classical upper-bound sweep. The only allowed upper-bound
work is the quantum decision in Pod 4; do not re-propose any closed classical
upper-bound bucket.

## Hard rules (all agents)

1. **Closed list.** Buckets 1–37 of the master obstruction map are closed and
   auto-rejected for upper-bound proposals. Also closed: `POD1C`, the
   `T4-SHEARER-TC-1118` line, and single-vertex `P3^⊠d` local-field variance
   floors. The target is a new **lower-bound witness**, not a revived upper bound.
2. **Protected paths — never write there:** `ShannonC7/`, `papers/`,
   `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`.
   Do not modify any file outside this campaign except that the root alone
   updates the campaign registry/indexes at the end.
3. **No git operations by teammates.** Do not commit, push, switch branches,
   stage files, or run `git restore`/`git clean`. The root commits only after
   verifying that its staged diff has zero protected paths and zero files in
   the 2026-12-20 tournament.
4. **Environment lock.** Prefix every Python invocation with
   `CUDA_VISIBLE_DEVICES=""`. Use exactly
   `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` for all Python.
   Available: numpy, scipy, cvxpy, clarabel, scs. OR-Tools is not installed;
   do not install packages. For MILP use SciPy/HiGHS (`scipy.optimize.milp`)
   or write custom exact search. Do not use wick GPU; avoid remote compute.
   Use `TMPDIR` inside this campaign or `/tmp` only for temporary small files;
   do not leave scratch/cache files in the repo. No `__pycache__`, `.pyc`,
   compiled binaries, or large temp files committed.
5. **Round-1 isolation.** Pods 1–5 must not read another pod's Round-1 outputs
   before the root announces the hard sync. Pod 6 may read prior repository
   sources and the shared protocol, but not Pods 1–5 outputs before the sync
   signal. The Pod-6 `checks/verify_lower_and_quantum.py` script is shared
   verification infrastructure: once it exists, all pods may invoke it, but
   must not read Pod-6 audit reports before the sync. After the sync signal,
   Round 2 may read everything.
6. **Exactness.** A claimed lower-bound record is only a candidate until an
   exact deterministic verifier passes:
   - discrete `Z7^d`: integer coordinates only, zero conflicts by two methods;
   - continuous torus: exact `fractions.Fraction` coordinates, cyclic
     `L∞ >= 1` for every pair, no float-only claims.
   Every candidate witness must be stored as explicit data and accompanied by
   a runnable verifier/CSV/JSON. Numerical heuristics may guide a search, but
   must never be reported as a certified record.
7. **No duplicate proposals / no closed-bucket dressing.** Check the map and
   repository before proposing. A negative result is useful only as a precise
   falsifier or obstruction, not a prose claim.
8. **No arbitrary time caps or quit talk.** Work until the assigned deliverable
   is produced or a concrete falsifier/blocker is written. Write artifacts
   continuously so the hard sync does not lose work. The two hard syncs are
   coordination barriers set by the root, not excuses to stop early.

## Exact targets (also in `TARGETS.md`)

Current record sizes: d5=367, d6=1,118, d7=3,686, d8=12,143. To beat the
certified lower bound, the minimal integer packings are:

| d | min M | root |
|---:|---:|---:|
| 5 | **368** | 3.259639438693 |
| 6 | **1,198** | 3.258938285739 |
| 7 | **3,904** | 3.258913474021 |
| 8 | **12,721** | 3.258855894815 |
| 9 | **41,455** | 3.258847982729 |
| 10 | **135,093** | 3.258841848016 |
| 11 | **440,246** | 3.258841362307 |
| 12 | **1,434,689** | 3.258840818218 |
| 13 | **4,675,422** | 3.258840760599 |
| 14 | **15,236,456** | 3.258840763860 |
| 15 | **49,653,182** | 3.258840755504 |
| 16 | **161,811,813** | 3.258840755326 |

Important: the prompt's intermediate numbers d6=1,186 / d7=3,865 / d8=12,596
beat the *old integer records*, but `1186^(1/6)=3.25347`, `3865^(1/7)=3.25424`,
`12596^(1/8)=3.25484` are below the certified baseline. Do not call those a
certified lower-bound improvement. At d=5, M=368 does beat the baseline.

## Pod missions (Round 1)

### Pod 1 — Direct Discrete Record Assault (`d=5,6,7,8`), 24 agents
Targets: d5 M≥368; d6 M≥1198 for certified improvement (or at least >1118);
d7 M≥3904; d8 M≥12721. Start from repo record coordinates and search for
record-beating sets using:
- Lovász-field variance minimization `min Var(Phi_I)` with
  `Phi_I = 1_I * K_1^{⊗d}` and `c1 = 1/(2 cos(pi/7))`, especially deep
  interstitial voids `Phi_I(x) < 0.7` (the prompt cites exp143–exp144; those
  files may not exist in this checkout — inspect and document what exists,
  otherwise reconstruct the observable from its definition);
- multi-slice CP/SAT, LNS, tabu, simulated annealing, and P4-tail / fiber-release
  lifts (SciPy/HiGHS or custom; no OR-Tools).
Every claimed witness must be an explicit integer-coordinate file with 0
conflicts, stored in `runs/round1/pod1_lower_records/`.

### Pod 2 — High-d (9..16) Quotient, Circulant-Bragg, and Continuous-Torus Packings, 24 agents
Work on:
(a) subgroup-quotient discrete codes `Z7^d/H` (`|H|=7^k`) for d=9..14;
(b) continuous-torus `(R/(7/2)Z)^d` lattice/non-lattice packings for d=5..14
using FIRE/L-BFGS/Langevin soft-cube relaxation followed by exact Fraction
snapping (LP/MILP projection onto exact cyclic L∞≥1 constraints);
(c) skewed circulant / Bragg-lattice search (determinant, HNF, 2-point and
k-point periodic bases).
A packing of M open unit L∞ cubes (cyclic center separation ≥1) certifies
`Theta(C7) >= M^(1/d)`. The goal is to beat `3.25884075` directly with an exact
Fraction-certified witness in d∈[5,14] (d=5 M=369+ is the shortest path if
found). Save exact rational witnesses in `runs/round1/pod2_torus_highd/`.

### Pod 3 — Composition, Blow-Up, and Asymptotic Lift Engine, 24 agents
Take all verified discrete (d=5..12) and rational torus packings and apply
Polak–Schrijver, Bohman–Holzman, Baumert–McEliece–Rodemich–Rumsey–Stanley–Taylor
blow-ups, twisted strong-product glueings, and `(C7^{⊠d1}) ⊠ (C7^{⊠d2})`
expansions. Each lift must output an explicit finite-D witness or exact rational
blow-up certificate, never only an asymptotic slogan. You may read verified
seeds from repo sources, but not other pods' Round-1 directories until sync.

### Pod 4 — Decide `alpha*(C7⊠²) in {10,11}`, 24 agents = 12 Upper + 12 Lower
- **Upper 12:** symmetry-reduced degree-4 NPA with explicit `2×2` clique
  localizers; use `CLARABEL` + exact dual-eigenvalue / primal-dual residual
  receipt; **zero SCS-only claims**. Also repair the Gap Lemma
  (`sum_Q d(Q) >= 9`) using operator inequalities valid for indefinite `R_Q`.
- **Lower 12:** construct an exact 11-message zero-error entanglement-assisted
  POVM code on `C7⊠²` across ranks r=3..12 and local dimensions D=4..16 via
  Riemannian/Sinkhorn/alternating-projection/SDP-guided search. If found,
  produce explicit matrices and verify orthogonality residual <1e-12, then try
  an exact algebraic/rational lift.
Read the existing `2026-12-20_alpha-star-c7-sq-close` records/definitions
(read-only) before designing. The old SCS near-feasible pseudo-moment is not a
certificate or a code.

### Pod 5 — Pure Lean 4.32.2 Lower-Bound and Continuous-Torus Blow-Up Formalizer, 24 agents
Use standalone Lean 4.32.2, `Init` only, zero `sorry`, axioms strictly
`{propext, Classical.choice, Quot.sound}`. Never edit `ShannonC7/`; write new
modules and compile logs in `runs/round1/pod5_lean/`.
(a) Formalize the exact rational continuous-torus `(R/(7/2)Z)^d` packing →
`Theta(C7) >= M^(1/d)` blow-up theorem, so any verified Pod-2 rational witness
becomes a Lean-certified lower bound;
(b) Formalize any new world-record discrete witness from Pods 1–3 (d6 M>1118,
d7 M>3686, d8 M>12143) or another certified lower-bound improvement.
At minimum compile standalone definitions/lemmas even if a full theorem is out
of reach. Record `#print axioms` logs.

### Pod 6 — Independent Red-Team and Exact Verifier, 24 agents
Build `checks/verify_lower_and_quantum.py` (campaign-root file; draft under
`runs/round1/pod6_verifier/` until stable) with self-tests covering:
1. double-method exact zero-conflict verification for all discrete `Z7^d`
   witnesses (big-int bitmask + independent cyclic-Lee/L∞ distance check);
2. exact `fractions.Fraction` cyclic L∞≥1 verification for all rational torus
   witnesses (no float-only claims);
3. exact dual-eigenvalue + primal/dual residual verification (`CLARABEL`
   required) for Pod-4 NPA SDPs and exact Gram/orthogonality verification for
   any m=11 POVM code;
4. static + Lean kernel `#print axioms` verification for Pod-5 files;
5. deterministic self-tests that include both passing fixtures and intentional
   bad witnesses (duplicate points, near-conflicts, wrong denominator, non-
   independent quantum gram, bad axiom cases).
After the root signals the Round-1 hard sync, read all pods' submitted
artifacts, rerun all checks from clean subprocesses, write campaign-root
`SYNC_01.md` and `SYNC_01.json`, and reallocate dead tracks to the hottest
breakthrough leads for Round 2. After Round 2, write `SYNC_02.md/json` with
independent verification. Do not touch other pods' files or the master map.
The root will independently verify that the final staged commit diff touches
zero protected files and zero files under the old 2026-12-20 tournament.

## Evidence contract (all pods)

- Work in your own subdirectory:
  `runs/round1/podN_.../agents/<agent-name>/` (Pod 4: upper/lower halves).
- Each agent writes `submission.json` with: agent, pod, claim, status
  (`proved (Lean)`, `proved (written proof)`, `computer-assisted (exact
  arithmetic)`, `numerical`, `refuted`, `conjecture`, `killed`), scripts,
  outputs, files, falsifier, and which closed bucket(s)/constraint the work
  avoids.
- Every claim has a runnable script plus captured exact output, or a compiled
  Lean file plus compile/axiom log. Prose-only claims are discarded at sync.
- Candidate witnesses use `WITNESS_FORMAT.md`; store exact data, hash it, and
  label finite-level numerical results honestly.
- Pod leads write `ROSTER.json` (exact headcount 24) and `POD_REPORT.md/json`
  listing each member, files, candidate status, and blocked items.
- Pod 4 upper/lower each keep separate 12-seat reports; their union is 24
  agents in the quantum pod (the pod report merges both). Pods 1,2,3,5,6 have
  one lead + 23 direct workers each (exactly 24).
- Write continuously and concisely. Return a final handoff message to the
  root when your pod's contracted deliverables are on disk.

## Hard-sync flow

1. Root starts 144 official agents in six pods.
2. Round 1 isolated work; all artifacts and pod reports written.
3. Root freezes writes and signals Pod 6: `SYNC_01.md/json` plus exact gate
   results. Root reviews; reallocation orders are issued.
4. Round 2: dead tracks reassigned to hottest lower-bound leads or fresh
   directions; Lean formalization of verified records/witnesses; independent
   red-team reproduces every claimed record.
5. Pod 6 writes `SYNC_02.md/json`; root updates the campaign README and commits
   cleanly. **No corridor movement is claimed unless the exact verifier and
   independent red-team agree on an explicit witness.**
