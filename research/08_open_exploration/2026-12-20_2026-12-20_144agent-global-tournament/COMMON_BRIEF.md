# Common brief — 144-agent Θ(C₇) tournament

**Read this file and the mandatory obstruction map before doing any work.**

- Mandatory exclusion map (Buckets 1–28): `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
- Campaign root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`
- Repository root: resolve it from the current working directory; it contains `lakefile.toml`, `ShannonC7/`, and `research/`.
- Round-1 start: **2026-12-20 17:43 EST**. Hard-sync target: **2026-12-20 21:43 EST**. Write artifacts continuously; do not save everything for the end.

## A. Hard global rules

### A.1 Mandatory exclusion list

Every agent must load the full `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28) before proposing anything. A machine-readable bucket list is in `checks/exclusion_buckets.json`; the map is authoritative.

**Auto-rejected closed buckets.** Re-proposing any of the following is rejected without a hearing:

1. any fixed-level Lasserre / Terwilliger SDP;
2. any ℓ₂ / Hilbert norm or Hilbert-space PSD relaxation;
3. any field / submodular / fractional Haemers rank;
4. any degree-2 RLT / Shor LP;
5. any scalar 3-tensor functor.

These are summaries of Buckets 1–28; read the map for the exact closures. A candidate must name the closed bucket(s) it most resembles and state, concretely, which closed assumption it breaks. The burden is on the candidate.

### A.2 Automated 60-second gate

No conjecture enters the shared candidate pool unless it passes the runnable verifier:

`python3 -B checks/verify_candidate.py --manifest <candidate>/manifest.json --json-out <candidate>/gate_result.json`

The gate must finish within 60 seconds, exit 0, and report `passed: true`. The candidate evaluator runs with `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, and a 60-second timeout.

**Species 2 — multiplicative functionals.** The evaluator must output finite values for `Kbar_2`, `Kbar_3`, `Kbar_4`, `P3`, `C4`, `P6`, `C9`, `Pet`, `C5`, `C7`, `Cbar7`, `C5_sq`, `C7_sq`, `C7_x_Cbar7` and pass all of:

- Gate 1: `φ(Kbar_m) >= m` for m = 2,3,4, and strong-product submultiplicativity
  `φ(C5_sq) <= φ(C5)^2`, `φ(C7_sq) <= φ(C7)^2`,
  `φ(C7_x_Cbar7) <= φ(C7)φ(Cbar7)`;
- Gate 2: `φ(C5) >= sqrt(5) = 2.23606797749979`;
- Gate 3: `φ(C7) < vartheta(C7) = 3.3176672073940954` and
  `φ(Cbar7) > 1 + sec(pi/7) = 2.109916264174742`.

**Strict-margin rule (gate v2).** A candidate must clear a strict Gate-3 threshold
by at least `1e-9`; a value that merely rounds to equality with vartheta is a
gate failure. This closes the `p2_w12` floating-point false positive found in
Round 1. Gate version is now `2026-12-20-v7`.

**Known-lower-bound validity rule (gate v3).** Gate 1 is not satisfied by an
arbitrary multiplicative formula: every upper-bound functional must dominate
certified independent-set witnesses. The verifier therefore also requires
`φ(C5^2) >= 5`, `φ(C7) >= 3.258840066218353` (Lean-certified Θ(C7) floor),
`φ(C7^2) >= 10`, and `φ(C7 ⊠ Cbar7) >= 7`. Gate v4 also checks tiny
independent-set anchors `φ(P3) >= 2`, `φ(C4) >= 2`, and `φ(P6) >= 3`. This closes
the `POD1F-W3-SHIFTRADIUS` false positive (`φ(C7)=3`) and two further invalid
families found in Pod 2 that passed Gates 1–3 by failing on P3/C4. Gate v5
adds the remaining minimal-poset anchors `φ(C9) >= 4` and `φ(Pet) >= 4`.

Gate v6 also (i) uses relative `1e-9` margins for both Gate-3 inequalities,
(ii) checks co-homomorphism monotonicity `φ(Cbar7) <= φ(C5) <= φ(C7)`,
(iii) requires the Species-1 margin to beat the exact rational `(3/7)^d` with
`1e-9` relative headroom, and (iv) requires the evaluator path to be relative
and stay inside the candidate directory. These close the residual strictness
and squeeze gaps recorded in `PRE_SYNC_FINDINGS.md`.

Gate v7 adds four verified small-graph co-homomorphisms:
`P3 <= Kbar_2`, `C4 <= Kbar_2`, `P6 <= Kbar_3`, `P6 <= C7`. These reject
candidates that are numerically multiplicative on the gate products but fail
Vrana monotonicity on the minimal poset (including both Round-1 provisional
tables).

The verifier also reports complement duality `φ(C7)φ(Cbar7) >= 7`; a failure there is a gate failure.

**Species 1 — d → ∞ obstructions.** The evaluator must output a named, higher-is-better certified margin for every required dimension d = 4,5,6,7. It must pass:

- tested at least through **d = 5, 6, 7**;
- the d = 5, 6, 7 margins must each **strictly beat the local-conditioning decay `(3/7)^d`**;
- a d = 4 value is also required so the scaling claim is explicit.

The numerical comparison is necessary, not sufficient. Pod 6 must still audit the definition of the margin, its derivation, and whether it is global in all `7^d` coordinates rather than an `O(1)`-vertex conditioning statement.

A passing gate result means **candidate for adversarial verification**, not proof. Never quote a Species 1 value as a Θ(C₇) bound.

### A.3 Environment lock and protected paths

- Always run local compute with `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`; use `python3 -B -W error`.
- Never touch wick's GPU. Remote CPU use, if needed: `ssh -o BatchMode=yes wick ...` with `CUDA_VISIBLE_DEVICES=""`.
- Never modify: `ShannonC7/`, `papers/`, `RESULTS.md`, any campaign marked `read-only` in `research/campaigns.json`, or historical stages 1–41. Do not rename/move campaign directories.
- Only the root agent commits or pushes. Teammates must not run `git commit`, `git push`, `git switch`, or `git restore`.
- Keep all new files inside this campaign's `runs/round1/` directory, except designated Pod 6 sync files specifically requested by the root.
- Do not edit `memory/WORKING_STATE.md`, `HANDOFF.md`, `PLAN.md`, or the master obstruction map. Send proposed edits to the root.
- Keep `scratch/` empty and do not leave compiled binaries or `__pycache__` behind.

## B. Evidence contract

Prose-only claims are discarded from the sync pool. Every substantive worker output is a directory under its pod containing:

- a machine-readable `submission.json` (agent, pod, subteam, claim, status, scripts, outputs, files, falsifier);
- one runnable `script.py` plus its exact captured output, or one compilable `.lean` file plus compile log;
- a short `README.md` stating what is proved, what is only numerical, and what was killed.

Status vocabulary: `proved (Lean)`, `proved (written proof)`, `computer-assisted (exact arithmetic)`, `numerical`, `refuted`, `conjecture`, `killed`.

A **candidate** directory also contains `manifest.json`, `evaluate.py`, captured `output.json`, and `gate_result.json` produced by the shared verifier. A candidate that fails the gate is retained as a kill record but does not enter the pool.

## C. Pods and isolation (Hours 0–4)

Round 1 is isolated divergence. Pods 1–4 must not read any other pod's outputs. Pod 5 and Pod 6 work from the map, the existing repository, and the shared harness; they do not read Pods 1–4 outputs until the root announces the hard-sync barrier. No cross-pod reading or copying in Round 1.

- **Pod 1 — Cross-Domain Transplant Engine.** Six sub-teams of four agents: additive combinatorics/Behrend-type sets, algebraic geometry/auxiliary polynomials, operator spaces/non-commutative Lp, statistical mechanics/cluster expansions, quantum information/non-signaling, spectral graph limits. Extract concrete global-in-d proof operations. Priority: inspect the claimed Nov 2026 VP ≠ VNP flat-vs-contracting spectral-point dichotomy; if a primary source is not verifiable, say so and work from any verifiable proof text. Test the analogue for Vrana's asymptotic spectrum on C₇ vs C̄₇. Do not pretend a preprint exists if it cannot be verified.
- **Pod 2 — Bare-Axiom Vrana Dual Corner Search (Species 2).** Work from the five axioms in the map, §5 Target (b), and the minimal poset `{K2, P6, C5, C7, Cbar7, C9, Pet}`. Search programmatically over non-standard composition rules satisfying `C(G) ⊗ C(H) ⊆ C(G ⊠ H)` while breaking E-vs-Ebar symmetry. Run the gate on every candidate.
- **Pod 3 — Global-in-d Optimal-Face Dichotomy (Species 1).** Attack `P_d(vartheta - ε)` with simultaneous constraints on all `7^d` coordinates, never O(1)-vertex conditioning. Combine exp111's Bohr-bias drop with a global quasi-random/flat-spectrum obstruction (entropy, global Lp/reverse hypercontractivity, additive energy + clique coupling). Verify scaling explicitly at d = 4,5,6,7 on the staged record codes M = 108, 367, 1109, 3670, 3686. Use the gate.
- **Pod 4 — High-d Extremal Witness & Counterexample Lab.** Push lower bounds and structural diagnostics on C₇^⊠d for d = 6,7,8. When Pods 1–3 claim no large independent set has property P, construct d = 4..7 independent sets that break P. In Round 1, work from existing repo record codes; do not read other pods' claims until sync.
- **Pod 5 — Lean 4 Formalizer & Lemma Library.** Read existing `ShannonC7/` definitions but never modify them. Create a scratch staging tree under `runs/round1/pod5_lean/staging/`, keep compile logs, and formalize only claims that survive the gate when sent by the root. Round-1 preparation may include a compiled staging build, an inventory of reusable definitions/theorems, and small standalone lemmas.
- **Pod 6 — Adversarial Red-Team, Gate Filter & 4-Hour Synthesizer.** Strictly adversarial. Round 1: stress-test the shared gate, write independent tests, check duplicate risk against Buckets 1–28, build the d=1..7 verification harness, and prepare kill scripts. At the sync signal, audit every submitted candidate. Produce `SYNC_01.md` at the campaign root containing only: (1) surviving candidates with exact scripts and numbers, (2) newly compiled Lean lemmas, (3) newly proved impossibility theorems for the map, (4) reallocation orders for dead sub-teams. Also write `SYNC_01.json` and `MASTER_OBSTRUCTION_MAP_APPEND_01.md`; the root integrates the map edit.

## D. Team-size discipline

- The six pods contain **24 agents each, 144 teammates total**, not counting the root.
- Pods 2–6 each have one lead who spawns exactly 23 workers. Workers must not spawn further agents.
- Pod 1 has six sub-team leads, each of whom spawns exactly three workers (4 agents per sub-team; 24 total). Pod 1 workers must not spawn further agents.
- Every worker gets a distinct assignment and writes only inside its own agent directory. Pod leads own their pod's aggregate report and candidate submissions.
- Stop research when the requested deliverable has a runnable artifact and report to the lead. Do not start extra subagents.

## E. What counts as progress

- A gate-passing candidate is only provisional.
- A nonconjecture must be proved or independently checked. Label every claim by the repository status vocabulary.
- Negative results are first-class: a precise kill of a new mechanism extends the obstruction map.
- Never hide a failed gate. Save the failure and the smallest falsifying witness.
- Do not claim the corridor moved unless an all-d certificate is produced and independently verified.
