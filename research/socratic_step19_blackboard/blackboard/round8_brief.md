# Round 8 brief — invent the mechanism

## Why this round exists

We do not have a mechanism that can decide Θ(C₇) against ϑ(C₇). Rounds 6–7 and the lead's r8 work mapped
where one must act. This round is for **theory creativity**: propose mechanisms, prove what you can, kill
what fails, and say exactly why. A new idea with a precise statement is worth more than a polished
restatement of something known.

## Read first, in this order

1. `/home/callard/shannon/CLAUDE.md` — operating rules, including rule 5 (never work in a silo).
2. `blackboard/r7_SUMMARY.md` — plain-language summary of the Galois obstruction.
3. `blackboard/r8_coupling.md` — all of it (§0–7.7). This is the current frontier.
4. `blackboard/round7_galois.md` and `blackboard/round7_derivation.md` — Seat Γ and Seat Δ results.
5. `docs/HANDOFF_CLAUDE_STEP19.md` §3A — the seal table. Do not rediscover a sealed mechanism.
6. `blackboard/round8_shared.md` — the board.

## The goal

Decide Θ(C₇) = ϑ(C₇) versus Θ(C₇) < ϑ(C₇). No lower-bound engineering.

## What is established (cite these; do not re-derive)

- **Galois obstruction (R7, R8, R8′).** No finite vertex-transitive certificate of Θ = ϑ. The cause is the
  positive conjugate 1.2741 of ϑ(C₇). Among odd cycles only C₃, C₅, C₉ are Galois-silent.
- **Theorem BD.** A first-order certificate of ϑ-tight relations would prove Θ = ϑ.
- **Seat Δ.** Such a certificate needs two gadgets with positive Galois gap γ = J − J′ multiplied together
  on both sides of a relation.
- **Seat Γ.** The Galois-twisted bound F_c is exactly a spectral parity-balance inequality. No argument
  that looks at one Galois orbit at a time can prove it (explicit ghost).
- **r8 §1–2.** Both are the same object: the excess optimal face of a product (Stage 26: dimension
  7ⁿ − 5ⁿ − 2n). Its rational part is 3-body: one coordinate in each distance class (Lemma C1).
- **r8 §6.** Fourier-shell inequalities on codes cannot be multiplicative (dilution). Only a functional
  that is itself multiplicative can work.
- **r8 §6.2.** Lasserre-2 is Galois-blind: it imposes no rationality or integrality. Its limit L∞ is open
  in [3.2721, ϑ]. Conjecture Las-ϑ says L∞ = ϑ.
- **r8 §7.** The blow-up ghost gives only the product. Lifting fails. Conjecture M
  (ℓ_{n+1} ≥ ϑ·ℓ_n) fits all known values. At n = 3 the Las₂ optimum differs from real codes by moving
  Fourier mass from two-±3 frequencies to one-±3 frequencies and depleting single-axis pairs.

## The working thesis to attack or build on

If Las-ϑ is true, no constant-degree relaxation decides Θ(C₇), and a proof of Θ < ϑ must use
**integrality or rationality multiplicatively**. If Θ = ϑ, the proof is an asymptotic family, and by Seat Δ
its first-order shadow is a pair of positive-gap gadgets.

## Seats

Each seat owns one starting point. You are expected to leave it when the mathematics leads elsewhere.

### Seat α — arithmetic of codes
Directory `round8_arith/`; report `blackboard/round8_arith.md`.
A code's Fourier coefficients lie in ℤ[ζ₇]. Look for a **multiplicative** invariant built from that
arithmetic, not from sizes of coefficients (Liouville-scale bounds are dead, Γ-2).
Starting leads: congruences modulo the prime (1 − ζ₇) above 7; 7-adic or λ-adic valuations of the
spectrum; norms and traces as tensor-stable quantities; the three conjugate "energy identities" as one
identity over the cubic field. Ask what an asymptotic-spectrum point defined arithmetically would look
like, and whether C₅ and C₉ (silent) come out trivially.

### Seat β — gadget pairs
Directory `round8_pairs/`; report `blackboard/round8_pairs.md`.
Seat Δ left one door: products of two positive-gap gadgets. Either construct a pair whose product has a
Galois-twisted excess face, or prove J′ (or a repaired version) is a global monotone derivation.
Use Stage 26's face theorem and Lemma C1 as tools: they describe the excess face of C₇ powers exactly.

### Seat γ — parity and the Lasserre-2 limit
Directory `round8_parity/`; report `blackboard/round8_parity.md`.
Explain the n = 3 measurement (r8 §7.7) and Stage 38's Thm D1-1 as one phenomenon. Either find the
structure of a level-2 ghost that survives tensoring (proving Las-ϑ or Conjecture M), or find a
tensor-stable level-2 defect (refuting Las-ϑ, which proves Θ < ϑ). Parity of the number of ±3
coordinates is the lead from both Γ-3 and §7.7.

### Seat ω — outside mechanisms and red team
Directory `round8_outside/`; report `blackboard/round8_outside.md`.
Two jobs. (1) Bring mechanisms from problems that *were* solved by a new idea and test whether they
transfer: for example magic functions in sphere packing (the problem is also cube packing in the torus
(ℝ/3.5ℤ)ⁿ), Haemers' rank bound and why it beats ϑ, quantum and entanglement-assisted capacities,
Strassen's support functionals, the slice-rank method. The repo tried many of these: find what failed and
ask whether the Galois picture changes the verdict. (2) Red-team the other three seats on the board.

## How to work

- **Never in a silo.** Before proposing anything, search the repo
  (`PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<terms>"`)
  on your phrasing and on the underlying primitives. Log what each relevant hit tells you. Read the other
  seats' board posts and build on them or attack them.
- **Ideas first.** Computation is welcome when it tests or realises a specific idea you have stated.
  Do not run searches or sweeps as a substitute for an idea.
- **Calibrate.** Any mechanism must not over-kill C₅ (Θ = √5) and must be silent or consistent on C₉.
  G₂₇ (Haemers: Θ ≤ 7 < 9) is the positive control.
- **Be exact about status.** Tag every claim [PROVED], [VERIFIED], [NUMERICAL], [HEURISTIC],
  [CONJECTURE] or [KILLED]. For a kill, state the failed assumption.
- Python: `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B -W error <script>`.
- Read-only paths as in CLAUDE.md. Write only in your seat directory, your report, and the board.
  Leave the scratch directory empty. **No git commits, no branches.**

## Board protocol

- `blackboard/round8_shared.md`, append-only. Lock the board file itself:
  `flock blackboard/round8_shared.md -c "cat yourpost.md >> blackboard/round8_shared.md"`.
- Headings `### [α|β|γ|ω] title [tags]`, with `for α: / for β: / for γ: / for ω:` lines.
- Post your history check and first idea early. Read the board regularly and answer lines addressed to you.

## Report format

1. Plain-language summary: what you invented, what survived, what died.
2. Statements with proofs and tags.
3. Kill list with failed assumptions.
4. Cross-links: which repo results and which other seats' posts you used.
5. History log. 6. Files. 7. What you ran and why.
