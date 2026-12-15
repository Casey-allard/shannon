# Socratic Step 19 — Blackboard Brief (shared by every track and every theorist)

Goal: decide Θ(C₇). Ground truth:
- Lean: `3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) ≈ 3.3176672073940954`.
- Audited C23 code (d = 700): Θ(C₇) > 3.2588407547461085.
- Θ < ϑ and Θ = ϑ are both open.

Mandate from the user: **forge a genuinely new mechanism.** Re-running old attacks is not progress. Every idea must be prior-art checked first:

`PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<concepts>"` (flags `--code`, `--lean`, `--all`)

Search with your phrasing AND with the underlying primitives. A hit is diagnostic: ask which hidden assumption failed last time. It is not a ban.

Rules (from `CLAUDE.md` / `AGENTS.md`):
- No side quests, no quit talk, no arbitrary limits.
- Read-only: `ShannonC7/`, `paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, the nested `shannon/`, `research/stage1..41/`, `research/socratic_step12..18/`.
- Write ONLY under `research/socratic_step19_blackboard/`.
- CPU only: `CUDA_VISIBLE_DEVICES=""`.
- Run Python as `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch /home/callard/shannon/.venv/bin/python -B -W error`.
- Leave the scratch dir empty and delete any compiled binaries.
- Calibrate claims on the quartet (`scripts/calibration_suite.py`):
  - W32.3 window Φ(C̄₇) ∈ (2.109916, √5];
  - Gate G1 (must not over-kill C₅^{2m}, including keyed-flat C₅⁴);
  - G0 / A38-3 nulls;
  - Haemers G₂₇ positive control (Θ ≤ 7 < 9 = ϑ).
- Verify with zero shared code.

## Five-fold pattern (Steps 1–18): on the primal side, ϑ above C23 never became capacity

| Graph (5D vertex set in C₇⁵) | ϑ (rate ϑ^{1/5}) | Best integer power found |
|---|---|---|
| H₆ (baseR5 6-letter quotient) | 367.8178 (3.259317) | α_w(H₆^m) = 367, 134,753, 49,496,015, 18,184,225,401 → rate 3.257866, 3.258021, 3.258152, 3.258253 (stage36 S36_2 WP2.2) |
| G₁₁ (P₄ double port) | 368.68 (3.26084) | α_w(G₁₁²) = 134,714 OPT (stage20 Thm C2.1: ϑ splits port weight fractionally; integer codewords cannot) |
| G₁₅ | 368.04 | G₁₅² = 134,753 OPT; G₁₅³ = 49,496,015 (+0) (stage25 C8/C9) |
| G₄₄ | 368.24 (3.260068) | square ≤ 134,829 (CP-SAT bound) |
| **G₇₁₀** = 32K₁ ⊔ G₆₇₈ (baseR5 = I_tandon ∪ X_tandon, 367 each, overlap 32, plus 8 ports) | 368.4179 ≤ ϑ ≤ 368.7035 (≈3.2606) | α = 367; G₇₁₀² ≥ 134,753 seeded, 133,755 cold (Step 18) |
| G_bridge900 | 368.943 (3.261308) | square ≥ 134,753 seeded |

Thresholds to beat C23:
- 367.5485 per 5 dimensions;
- 367.5485² ≈ 135,092–135,093 for a square;
- d = 6 needs ≥ 1,198; the current record is **1,118** (stage25), not 1,109.

Structure of G₇₁₀:
- I' ∪ X' (670 vertices) is bipartite with a perfect matching (α = 335).
- The whole ϑ excess (+1.54) sits on 8 ports: 6 of type (1,1) and 2 of type (2,1).
- Every odd cycle through a port has length 5.
- An exact CP-SAT run (Step 19) finds **no** gain from packing induced C₅'s against singletons in G₇₁₀, G_bridge900 or g3frame (best = 367 singletons, 0 pentagons). This is consistent with the opus_lb local gadget seal.

**Never tried in 18 steps:** any upper bound on Θ(G) for these graphs other than ϑ itself, e.g. the Haemers bound Θ(G) ≤ minrk_F(G).

## Open avenues (state of the art)

**Primal**
- (P1) Unions of K ≥ 4 rotated Dual-Bohr frames, and higher powers m = 3, 4, over G₇₁₀ / G_bridge900.
  - The frame rotation is T = Y_{5,X}Y_{5,I}^{-1} (stage41 M2-3.1).
  - Two frames capture 680/710 of C23's 5D structure.
- (P2) Direct d = 6 search for ≥ 1,198. Every campaign so far collapses into 367-product basins.
- (P3) All-d aperiodic / probabilistic families.
- Fixed-block ceiling (stage36 T36-2.2(5)): any code built from a finite factor bank G₀ is capped at Θ_w(G₀)^{1/d₀}. NonPerronBarrier: no finite nonnegative integer transfer matrix reaches ϑ.

**Dual**
- (A) Char ≠ 2 lower bounds on H_f^C(C̄₇^{*n}).
  - OR-power duality: Θ(G) ≤ |V| / lim H_f^F(Ḡ^{*n})^{1/n}.
  - Char 2 goes the wrong way: Ψ^{F16} ≥ 3.348 > ϑ.
  - Obstructions: Thm A2 (border minrank = 2ⁿ) and no supermultiplicativity.
  - Only a 15-vertex "2 ∈ I₆" prototype exists (Step 16).
- (B) Exponential-degree or ≥ 5ⁿ-support void exclusion. It is boxed in by:
  - Thm 2C-1: fixed-degree void SOS ≡ vertex Las_k, and all-k Las_k is supermultiplicative;
  - Thm 17.2: Chebotarev |supp ĥ| ≥ 5ⁿ;
  - Thm 17.4: DOF/EQS → 0.
- Sealed (do not retry):
  - all ⊗-closed conic / SDP / copositive;
  - fixed-level Las_k;
  - all ⊠-sound rank / partition-rank / slice-rank, field-linear (≥ 3.5);
  - quantum / NPA single-party;
  - equivariant topology (≤ 2);
  - single lattices (Fubini sinc² damping);
  - local moves;
  - S3b / hetGao / substitution fuel-burn (ceiling 3.258714517 at infinite S3b depth);
  - catalytic automata (≤ 3.258530).

## Documents
- Master: `docs/HANDOFF_CLAUDE_STEP19.md`, `memory/WORKING_STATE.md`, `docs/OPEN_PROBLEMS.md`.
- Sealed-mechanism tables: `docs/RESEARCH_CHRONICLE.md` and `docs/archive/DEAD_ENDS_REGISTRY.md`. Read line ranges only.

## Step 19 tracks
- **H (Haemers):** minrank of G₆₇₈ / G₇₁₀ / G_bridge900 over small fields. If minrk = α, then Θ(G₇₁₀) = 367 exactly and the whole P1 line over that vertex set is a ϑ-artifact.
  - Reduction: fix the basis on I' (M_{I'I'} = Id). A rank-335 representation of the bipartite part is then a pair (P, Q) with P supported on B^T, Q on B, and PQ diagonal invertible.
  - Each port p needs u_p ∈ span{e_i : i ∈ N(p) ∩ I'} ∩ rowspan{P_x : x ∈ N(p) ∩ X'}, and likewise for v_p.
  - A permutation P gives exactly a clique cover, which is impossible (χ̄_f ≥ ϑ > 336.5). So any saving must come from non-permutation pattern-invertible blocks.
- **M (Multi-frame / higher power):** ϑ and α as functions of the number K of rotated frames; recover the unrecorded 3-frame ϑ values; m = 3 lifts.
- **Blackboard theorists:** write `blackboard/<lens>_round1.md`.
