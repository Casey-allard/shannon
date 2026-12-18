# Round 6 brief — the mechanism that decides Θ(C₇)

**Read first:** `blackboard/r6_mechanism_framing.md`, the framing this round executes.
All paths below are relative to `/home/callard/shannon/` unless marked otherwise.

## Goal

Decide which branch holds, or forge the mathematics that would decide it:
- **Branch A:** Θ(C₇) = ϑ(C₇).
- **Branch B:** Θ(C₇) < ϑ(C₇).

This round is **not** about improving lower bounds. Constructions and computations are allowed only as
evidence about which branch is true, or as calibration. A code that improves the rate by 0.01% is
worth nothing here. A theorem that explains why something must or cannot work is the product.

## Ground truth

| Quantity | Value | Source |
|---|---|---|
| Lean-certified bounds | 3.258840066 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074 | `ShannonC7/Main.lean` |
| Audited C23 lower bound | 3.2588407547 | — |
| ϑ(C̄₇) | 2.1099162642 = 7/ϑ(C₇), a root of x³ − 7x² + 7x + 7 | — |
| Haemers G₂₇ | Θ ≤ 7 < 9 = ϑ | — |
| Schläfli S₂₇ = Ḡ₂₇ | Θ = ϑ = 3; H_f ∈ [27/7, 4.5] | — |

## Mandatory history check, before any proposal

Each seat must:
- Run `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B scripts/archive_search.py "<terms>"` on its own
  phrasing *and* on the underlying primitives. Also use `--all` and `--lean` where relevant.
- Record its queries and what each hit says about which hidden assumption failed before.
- Read the files listed for its seat.

The user has corrected the lead twice for guessing instead of reading. Do not claim anything is "new"
or "unexplored" without citing the search that came back empty, or the closest prior hit and why it
differs.

Common reading for all seats:
- `docs/HANDOFF_CLAUDE_STEP19.md` §3–5 (the seal table and frontier)
- `docs/OPEN_PROBLEMS.md` §2
- `research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat1/BEAT1_T34_2_W323_SPECTRAL.md`
- `research/05_exact_theta_stages/stage37_first_principles_reset/STAGE37_REPORT.md` §3, §5
- `research/05_exact_theta_stages/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md` White Spaces 3 and 8

## Seats

### Seat B — complement-asymmetry theorist (Branch B)

- **Directory:** `research/06_socratic_steps/socratic_step19_blackboard/r6_branchB/`
- **Report:** `blackboard/r6_branchB.md`

Extra reading:
- `research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md` (literal 2 ∈ I₆(M_{G_min}), char ≠ 2)
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` §3
- `research/05_exact_theta_stages/stage39_residual_frontier/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S39.md` §1–2
- `research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md`

Tasks, in order:
1. **Anatomy of a working asymmetry.** Explain at mechanism level *why* the Haemers / fractional-Haemers
   point is asymmetric on (G₂₇, S₂₇): below ϑ on G₂₇, above ϑ on S₂₇. Identify the exact structural
   property of G₂₇ that a low-rank fitting matrix exploits and that S₂₇ lacks. Then identify which
   ingredient of that property is missing for C₇. Thm 34-T2.2 says no field or division-ring rank works,
   and the handoff seals tensor ranks.
2. **Necessary conditions.** State and prove necessary conditions on any F ∈ Δ(𝒢) with
   F(C₇) < ϑ(C₇). Examples:
   - which families are forced to be complement-symmetric on vertex-transitive graphs;
   - what F must do on C₅, C̄₇, C₇ ⊠ C̄₇, Kneser graphs and Paley graphs.
   Turn the framing's "complement-asymmetric in the Haemers direction" into precise
   theorem-level constraints.
3. **Candidate sources.** Propose non-linear-algebraic sources of asymmetry that escape every seal in
   handoff §3A. Name the seal each one escapes and why. For each candidate:
   - **Calibration (all four required):** F(C₅) ≥ √5; F(G₂₇) < 9 or at least a stated mechanism for it;
     ⊠-submultiplicative and sound (F ≥ α); and it says something about C₇ vs C̄₇.
   - **Outcome:** prove it, or kill it with the precise failed assumption.
4. **Red-team Seat A's** existence arguments as they appear on the board.

### Seat A — existence and limit-object theorist (Branch A)

- **Directory:** `research/06_socratic_steps/socratic_step19_blackboard/r6_branchA/`
- **Report:** `blackboard/r6_branchA.md`

Extra reading:
- `research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/GRAND_THEORY_BLUEPRINT.md` (Universe III anatomy)
- `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/STAGE36_REPORT.md`
- `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/01_STAGE36_QUORUM_BLUEPRINT.md` (stop list: umbrella
  rounding ≤ 3ⁿ; nibble/Gaussian fields ≤ 2.4715ⁿ)
- `ShannonC7/NonPerronBarrier.lean`
- `research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md`

Tasks, in order:
1. **Necessary structure of near-ϑ codes.** From complementary slackness with the optimal Lovász
   umbrella (and its tensor powers), derive what any family with α(C₇ⁿ)^{1/n} → ϑ must look like
   statistically. Reconcile this with the Stage 29 Branch-A "laws". Re-derive each one you use; do not
   just quote it.
2. **The G₂₇ test (decisive calibration).** Any mechanism that would prove "codes approach ϑ" must
   **fail on G₂₇**, because Θ(G₂₇) ≤ 7 < 9. It must **succeed on C₅**, which is exact at n = 2.
   - Find what distinguishes C₇ from G₂₇ for existence arguments: symmetry, umbrella geometry,
     eigenvalue structure, or something else.
   - If no candidate existence scheme can tell C₇ and G₂₇ apart, that is evidence for Branch B. Make
     that precise as a theorem if possible.
3. **Non-constructive routes.** Consider second-moment methods, entropy or type-class counting, and
   random structured ensembles: random linear codes over extensions, random lifts, umbrella-aligned
   measures. For each: either a theorem that it cannot exceed some rate below ϑ, or a viable scheme
   with the exact gap that remains. Check it against the Stage 36 caps first.
4. **Red-team Seat S's** relations and Seat B's necessary conditions.

### Seat S — spectrum geometry and relations (evidence on which branch holds)

- **Directory:** `research/06_socratic_steps/socratic_step19_blackboard/r6_spectrum/`
- **Report:** `blackboard/r6_spectrum.md`

Extra reading:
- Stage 34 Beat 1 §4 Pillar 34-T2A (the original ρ(C̄₇/C₅) squeeze)
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle17/critic/critic_packing.md` (Thm P17-1a, integer-floor closure)
- `ShannonC7/ComplementDuality.lean`

Tasks, in order:
1. **Preorder convention.** Confirm the repo's convention for G ≤ H (Zuiddam cohomomorphism) from the
   Lean files or Stage 34. Write an independent checker for every claimed relation.
2. **Run the never-executed squeeze.** Decide by exact CP-SAT or SAT, with independent verification of
   every witness:
   - C̄₇³ ≤ 2·C₅² ⊔ K₁
   - C̄₇⁴ ≤ 2·C₅³
   - nearby variants
   Report what each relation implies for the wedge 𝒲 in the (ln F(C₇), ln F(C̄₇)) plane. Remember a
   spectral point may have F(C₅) ∈ [√5, 5/2], not only √5. State results as constraints on the
   3D body 𝒦(C₅, C₇, C̄₇).
3. **Wider relations.** Search systematically for relations among C₅, C₇, C̄₇, G₂₇, S₂₇, and Kneser or
   Paley graphs whose capacity is known. Map the outer approximation of 𝒦 they give. Report how much
   of 𝒲 can be removed with relations up to the sizes you can decide. Report the trend: does each new
   relation shave less, which is consistent with Θ < ϑ, or do the cuts accumulate toward the vertical
   line, which points to Θ = ϑ?
4. **Prove the irrationality obstruction** stated in the framing §2/§4, or refute it: no *finite* set of
   relations can force F(C₇) ≥ ϑ(C₇) for every F. State the exact hypotheses; P17-1a is the model.
5. **Red-team Seat B's** candidates numerically: soundness, submultiplicativity, and the G0 and G1
   gates (`scripts/calibration_suite.py`).

## Shared board (cross-pollination is mandatory)

- **File:** `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_shared.md`
- Append only, under `flock`:
  `flock <file> -c 'cat >> <file> <<"EOF" ... EOF'`
- Entry format: `### [A|B|S] <title>`, status tags `[PROVED]`, `[VERIFIED]`, `[NUMERICAL]`,
  `[HEURISTIC]`, `[KILLED]`, and `for A: / for B: / for S:` lines that ask or hand something to
  another seat.
- Read the board at least every ~30 minutes, and before writing your report. Respond to every
  `for <you>:` line, either on the board or in the report.
- Post early: the history-check summary in the first ~20 minutes, then each result as it lands.

## Rules

- **Python:**
  `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B -W error <script>`
- **CPU budget:** S ≤ 14 cores, A ≤ 6, B ≤ 6.
- **Verification:** verify every numerical claim with a second, independent method.
  - Never trust a single SCS residual. Use CLARABEL/HiGHS/SymPy/CP-SAT, or exact arithmetic.
  - Every relation or code witness needs a standalone checker that shares no code with its builder.
- **Read-only:**
  - `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`
  - the nested `shannon/` clone
  - `research/stage1..41/`, `research/socratic_step12..18/`
  - other seats' directories
- **Hygiene:** delete compiled binaries and leave `scratch/` empty when done.
  No git commits.
- **Conduct:** no time caps or quit talk; work the problem fully. If you catch your own error, correct it
  on the board in one line.
- **Report:** a plain-language summary first, then theorems with full proofs and tags, a kill list with
  the precise failed assumptions, the history-check log, and files.
