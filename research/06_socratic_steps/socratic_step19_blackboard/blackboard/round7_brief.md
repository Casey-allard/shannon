# Round 7 brief — solve Θ(C₇) exactly, building on the Galois picture

## Read first, in this order

1. `/home/callard/shannon/CLAUDE.md`, the operating rules.
2. `blackboard/r7_SUMMARY.md`, a plain-language summary of where things stand.
3. `blackboard/r7_tight_fill.md`, all theorems and proofs (§0–18; §11 is the review). Read the sections
   listed for your seat at minimum.
4. `docs/BREAKTHROUGHS.md` §6, which files the discoveries.
5. `blackboard/round7_shared.md`, the shared board.

## The goal

Decide Θ(C₇) = ϑ(C₇) versus Θ(C₇) < ϑ(C₇).

Lower-bound engineering is out of scope. Do not try to improve codes or records. Constructions are allowed
only as evidence for, or calibration of, a mechanism.

## What we now know (all repo-cited)

- **No finite vertex-transitive certificate of Θ = ϑ exists.** R7, R8 and R8′ prove this; the reason is the
  positive Galois conjugate 1.2741 of ϑ(C₇).
- **A first-order tight certificate would prove Θ = ϑ** (Theorem BD, §15). R9–R12 exclude one in every class
  except products of two or more *non-Galois-proportional* gadgets on a right-hand side (§13–14).
- **Branch-B candidate:** the Galois-twisted Lovász F_c = ϑ^{1−c}(σϑ)^c (§15–16).
  - It is spectral for some c > 0 iff α(C₇^{⊠k}) ≤ ϑᵏ(1.2741/ϑ)^{ck} for all k.
  - It is consistent with every recorded relation for c ≤ 0.018694.
  - It cannot come from a PSD certificate (B2.5 plus the seals) or from Galois transfer of identities (codes
    are rational).
- **Odd cycles:** only C₃, C₅ and C₉ are Galois-silent. C₉ escapes C₇'s obstructions but needs
  two-dimensional compressions (§16–18).
- **Speculative dichotomy:** Θ(C_n) = ϑ(C_n) iff n ∈ {3, 5, 9}.

## Seats

### Seat Γ — a Galois mechanism for Branch B

Directory `research/06_socratic_steps/socratic_step19_blackboard/round7_galois/`; report `blackboard/round7_galois.md`.

Read: §15–16 of r7_tight_fill; `r6_branchB.md` (B1, B1′, B2.5); handoff §3A, the seal table.

Task: find a mechanism, *neither PSD nor an algebraic identity*, that could prove the Galois-shaped code
bound α(C₇^{⊠k}) ≤ ϑᵏ(r₂/ϑ)^{ck}, or prove that no mechanism of a stated broad type can.

Leads, each requiring a history check first:
- **Distance-class mixing.** The Galois group acts by x ↦ 2x on ℤ₇ and permutes the classes {±1} → {±2} → {±3}.
  The graphs Γ_a = Cay(ℤ₇, {±a}) are all isomorphic to C₇ but different on the same vertex set.
  - A code S of C₇^{⊠k} gives codes of the mixed products Γ_{a₁}⊠…⊠Γ_{a_k}, by coordinatewise multipliers.
  - Can joint constraints across this Galois orbit, using integrality (the G0 gate), give a bound shaped by
    the *second* eigenvalue 2cos(4π/7)?
- **Interpretation.** σϑ(C₇) = 1.2741 is the Hoffman ratio at the second eigenvalue. Is there a meaningful
  quantity that interpolates log-linearly between the λ_min and λ₂ ratios?

Calibration, all required:
- C₅ must stay ≥ √5 (C₅ is Galois-silent).
- The mechanism must say nothing new on C₉ (also silent).
- G₂₇ is the positive control.
- Run `scripts/calibration_suite.py` gates where applicable.

Deliverable: a candidate, proved or killed with the precise failed assumption, or a no-go theorem.

### Seat Δ — derivation obstructions for Branch A

Directory `research/06_socratic_steps/socratic_step19_blackboard/round7_derivation/`; report `blackboard/round7_derivation.md`.

Read: §7–15 of r7_tight_fill, especially R9–R12, N1, Theorem E and BD; Fritz arXiv:2112.05949, Thm 7.1 and
its derivations.

Task: decide whether a first-order tight certificate exists in the open door, i.e. a finite set of ϑ-tight
relations whose linearised constraints force D(C₇) ≥ 0 for *every* monotone ϑ-derivation. That would prove
Θ = ϑ. Or extend the Galois derivation past gadget pairs.

Concrete routes:
- **(i) Exactly computable gadgets.** Find small non-vertex-transitive graphs with exactly computable
  optimal ϑ-faces, with data in ℚ or ℚ(ϑ₇): small induced subgraphs of C₇⊠C₇, C₇⊠C̄₇, or C₇ blow-ups.
  Check whether they are Galois-proportional, and whether the Galois affinity is strictly supermultiplicative
  on pairs of them.
- **(ii) A finite derivation LP.** On a finite family of such graphs and their tight cohomomorphisms (small
  CP-SAT), test feasibility of a derivation with D(C₇) < 0.
- **(iii) Theory.** A σ-compatible canonical point of the optimal face, or an extension theorem in the
  boundary case of Fritz's Vergleichsstellensatz.

### Seat Ω — C₉ test, independent audit, red team

Directory `research/06_socratic_steps/socratic_step19_blackboard/round7_c9audit/`; report `blackboard/round7_c9audit.md`.

Tasks:
1. **Independent audit (priority).** Re-derive and *zero-shared-code verify* R7, R8, R8′ (including the
   odd-cycle classification), BD and R10. Use your own scripts; do not import the lead's `verify/v_r7_*.py`.
   Report each item as PASS, REPAIRED (state the precise repair) or FAIL.
2. **C₉.** Work in theory first.
   - Is there an obstruction to the two-dimensional compressions, for example via other spectral points
     (fractional Haemers, Li's O_p), or the negative-conjugate structure?
   - Or a structural ansatz for the 27-vertex complement-core piece of C₉^{⊠4} (§18)?
   - A probe is allowed only within the compute rules below.
3. **Red team.** Attack Seats Γ and Δ on the board.

## Compute (user's instruction, corrected mid-round)

- Computation (CPU or GPU) is a tool, with no arbitrary caps.
- It must serve a specific idea you are developing: to test, verify or realise it.
- Do not let runs replace thinking. No exploratory sweeps as the method, and no waiting on runs.
- No compute-request bureaucracy.
- Python: `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error <script>`.
- Read-only paths as in CLAUDE.md. Leave scratch empty. No git commits.

## History check

Before proposing anything, run `scripts/archive_search.py` on your phrasing and on the underlying
primitives. Log the queries and say what each relevant hit tells you. The user has repeatedly asked that we
check, never guess.

## Board protocol

- File: `blackboard/round7_shared.md`. Append-only, using flock.
- Entry heading: `### [Γ|Δ|Ω] title`, with status tags [PROVED], [VERIFIED], [NUMERICAL], [HEURISTIC],
  [KILLED] or [CONJECTURE], plus `for Γ: / for Δ: / for Ω:` lines.
- Read the board at least every ~30 minutes, and reply to every line addressed to you.
- Post your history-check summary early.

## Report format

1. A plain-language summary first.
2. Theorems with full proofs and tags.
3. A kill list, each item with its precise failed assumption.
4. The history log.
5. Files.
6. A compute log, with each run's purpose and duration.
