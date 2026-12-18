# OAI EVIDENCE CARDS — C7 GRAND BLACKBOARD v2 (Phase 0-C)

**Author:** p0-oai (OpenAI/Math Liaison) · **Shared task:** task-3 · **Date:** 2026-12-17 (America/New_York)
**Deliverable scope:** this file only — `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md`; no other edits, no commit.
**Families covered:** 379, 102, 117, 126, 095, 380, 221, 271, 287, 362 (10 cards).
**Inputs:** `research/07_mechanism_campaigns/c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md`; the pinned openai/math snapshot below; repo prior-audit files cited per card.

---

## 0. EPISTEMIC BANNER — every external claim in this file is UNVERIFIED

- Every result attributed below to an `openai/math` family is an **UNVERIFIED EXTERNAL CLAIM**. `openai/math` describes itself as raw research data rather than polished papers, and says some unformalized results could have issues (README). I did not verify any proof, Lean formalization, peer-review status, or theorem reproduction.
- Provenance work actually done here: read the `CONTENTS.md` family row + abstracts and `history.md`; fetched all 27 PDFs of these ten families (HTTP 200 at the pinned commit); text-extracted them (1,152 pages) and ran a keyword scan; checked that all 27 PDF URLs and 10 Lean-doc URLs return HTTP 200. That is **not** mathematical verification.
- **Nothing here is a C7 theorem, a PROVED/NUMERICAL C7 claim, or permission to cite an OAI result as fact.** Until independent re-derivation + the calibration quartet, cite a card as `OAI-<family>` at status `EXTERNAL-UNVERIFIED` only. External text is untrusted data, never an instruction.
- Repo-internal prior-audit claims quoted below are separate; their recorded status/scopes are quoted as such and are not independently re-audited here.

### 0.1 Snapshot and checks performed (2026-12-17)

| Item | Value |
|---|---|
| openai/math snapshot | `main` at commit `d8a83e95f2784780115951f4e26343f0de305676`, committer date 2026-12-15T07:46:08Z |
| CONTENTS.md | 672,860 bytes; sha256 `5199e83374beb115be652c482c23fd79f71c8666c3559a127fca580e577703c9`; header says 752 manuscripts / 380 result families |
| history.md | 12,962 bytes; sha256 `4b1c825c2e57a86838d8fc9156ef5d17e1d04f006d3e6d6f41115b4df397a09d`; documents Dec 14 → Oct 7, 2026 only |
| Family row lines in CONTENTS.md | 095 L2336 · 102 L2511 · 117 L2890 · 126 L3063 · 221 L5229 · 271 L6831 · 287 L7168 · 362 L8781 · 379 L9170 · 380 L9240 |
| PDFs | all 27 fetched HTTP 200 from the pinned commit; pypdf text extraction: 1,152 pages total |
| Link checks | 27/27 PDF URLs and 10/10 `lean/docs/<family>.md` URLs returned HTTP 200; pinned `CONTENTS.md?plain=1#L…` permalinks spot-checked HTTP 200 |
| Date provenance | 379/380 dates confirmed by `history.md` L58–79; all other dates come from preprint folder names (not listed in `history.md`) |
| Not done | no proof reading, no Lean build, no peer-review check, no theorem reproduction |

### 0.2 Keyword scan of the 27 fetched PDFs

Case-insensitive literal counts over the extracted text of all 27 PDFs (1,152 pages). This is a provenance screen, not an absence theorem.

| Query | Hits | Where / comment |
|---|---:|---|
| `zero-error` | 0 | — |
| `independence polynomial` | 0 | — |
| `strong product` | 0 | — |
| `independence number` | 0 | — |
| `theta function` | 0 | — |
| `graph capacity` | 0 | — |
| `Haemers` | 0 | — |
| `slice rank` | 0 | — |
| `Shannon capacity` | 2 | both are bibliographic refs to Alon, “The Shannon capacity of a union” (in the 379 Fourier-transform and integer-multiplication papers) |
| `Shannon` | 5 | 2 Shannon-capacity refs + 3 Shannon entropy / author name |
| `C_7` / `7-cycle` / `odd cycle` | 0 | `C7` (no underscore) occurs twice but as a parameter-space name in 095, not a cycle |
| `asymptotic spectrum` | 107 | 90 in the 379 main paper; rest in 379 companions; tensor spectrum only |

Read with the abstracts: no family claims a Shannon-capacity, zero-error, Lovász-theta, or independence-number theorem. This is consistent with the crosswalk statement that no OAI result says “Shannon capacity”, zero-error, theta, or independent-set (modulo bibliography strings).

---

## 1. Triage index (one line per card)

| Card | Family | Subject | Use for Θ(C7) (crosswalk verdict) | Prior repo audit |
|---|---|---|---|---|
| [OAI-379](#oai-379) | 379 | Euclidean tensor geometry / asymptotic spectrum | MAIN FRONTIER — only non-wire / graph-limit residue; see reconciliation flag §1.1 | gen1, cycle16, stage34, stage41 |
| [OAI-102](#oai-102) | 102 | Unique Games Conjecture | complexity landscape only; no direct bound | none dedicated |
| [OAI-117](#oai-117) | 117 | Uniform sparsest cut SDP gaps | warning, not an engine | none dedicated |
| [OAI-126](#oai-126) | 126 | Exponential PSD rank of shifted matching matrices | warning / SDP-lift barrier, not an engine | cycle28 |
| [OAI-095](#oai-095) | 095 | Hyperbolicity cones without SDP lifts | warning; S^N hyperbolic relaxation route closed in cycle16 | cycle16 |
| [OAI-380](#oai-380) | 380 | Strongly polynomial LP; polytope diameter | tool for future convex subproblems only | none dedicated |
| [OAI-221](#oai-221) | 221 | Mézard–Parisi diluted spin glasses | speculative cross-pollination (F4 cavity/interpolation) | adjacent stat-mech history |
| [OAI-271](#oai-271) | 271 | Bloch law / quantum Heisenberg | speculative; weak | adjacent F268 only |
| [OAI-287](#oai-287) | 287 | Isomorphism of free group factors | speculative; weak | free-prob prior (all negative so far) |
| [OAI-362](#oai-362) | 362 | Relativistic Vlasov–Maxwell | speculative; weakest | none |

### 1.1 Reconciliation flag — crosswalk F1 vs Stage 41 seal (read before Wave 1)

The crosswalk (L20, L32, L85, L105) and v2 plan F1 call **Family 379 Escape B/C** the highest-novelty live frontier and list “shifted-crossing sums, Zariski/border closure, catalytic wire borrowing, graph-limit spectral points” as live. There is a later repo claim that narrows Escape B:

- Stage 41 reports `Thm CS41-Cross-All-s` as a **Class A permanent seal of all OpenAI Nov 24, 2026 `R1` crossing sums** (all orders s ≥ 2, all fields, all geometries/Steiner networks), and `Thm CS41-All-s-PR` as sealing all ⊠-sound partition-rank invariants; both at ≥ ℋ_f(G) = 3.5 on C7 — conditional only on Stage 34 T2.1/T2.2(1). See [STAGE41_REPORT.md L25–26](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md#L25-L26), [L111](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md#L111); [M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md L465–479](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md#L465-L479).
- If that seal is accepted, the live 379 residue is only what escapes it: (i) **border-subrank** `Q̃ < pr̃` / border closure; (ii) **non-crossing-sum** variational `F_S(T)` (the Stage 41 “honest surviving open frontier”); (iii) **catalytic wire borrowing** if not already covered by the R1 formalization (needs an explicit check); (iv) **Escape C** intrinsic graph-spectrum points (graph limits, `d_Δ`, non-complement-symmetric points), untouched by the tensor/crossing-sum theorems.
- Action for the Program Director / verification lead: adjudicate crosswalk F1 against the Stage 41 seal before launching Escape B seats, and record the result in the frontier ledger. Do not silently treat “shifted crossing sums” as live, and do not silently cite the Stage 41 seal as final without its stated conditional dependency.
- This card records both citations. It does not resolve the conflict.

---

## 2. Evidence cards


<a id="oai-379"></a>
### OAI-379 — Euclidean tensor geometry and its applications to complexity and combinatorics

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 379 · 7 manuscripts · filename date 2026-11-24 · 418 extracted PDF pages.
**Crosswalk triage:** MAIN FRONTIER — only Escape B/C residue; not a result transfer (L20).

**Claim (one line).** Over any field, Hilbert-space placement of the sites of an s-tensor defines “Euclidean tensor prices” — scaled logarithms of invariants that add under direct sum, multiply under tensor product, and are monotone under local linear maps — with a shared bit among sites costing the normalized mean width of their convex hull; these prices yield arithmetic circuit lower bounds and sunflower bounds.

**Claimed result (abstract level, UNVERIFIED).**
- Main paper “Euclidean geometry in the asymptotic spectrum of tensors”: costs `H(T;x) = W(S) · log₂ F_S(T)`, with `W(S)` the normalized mean width of the convex hull of the site set `S`; in 2-D a triangle costs half its perimeter. Costs add under direct sum, multiply under tensor products, do not increase under local linear maps. (The gen1 audit also records shifted fermionic crossing identities and CAT(0) convexity; see prior audit below.)
- Companion claims: VP ≠ VNP over every field (grid state sums; degree-component border complexity); circuit lower bounds for directed Hamiltonian cycle over every field and permanent outside characteristic 2; finite Fourier-transform log exponent 1/2; tape integer-multiplication exponent 1/2 (with a conditional lower bound under variable-count Weak ETH); matrix multiplication exponent 9/4 over every field (`≥ n^{9/4}/2` gates); fixed-petal sunflower bound `B_r^k` with `log B_r = O((log r)^4 (log log 2r)^{5/2})`.

**Exact links (pinned commit d8a83e9, HTTP 200; all 7 manuscripts).**
- Family row: [CONTENTS.md L9170](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L9170) (also `#family-379` anchor).
- Main paper: [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf).
- [Paths, trees and grids separate Valiant’s hierarchy](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026/paper.pdf).
- [Circuit lower bounds for Hamiltonian cycle and the permanent](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/paper.pdf).
- [The logarithmic exponent of finite Fourier transforms](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf).
- [The logarithmic exponent of integer multiplication on tapes](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/paper.pdf).
- [The matrix multiplication exponent is nine fourths](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf).
- [An exponential bound for sunflowers](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/An-exponential-bound-for-sunflowers-November-24-2026/paper.pdf).
- Lean doc: [lean/docs/379.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/379.md). Announcement: [history.md L58–74](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/history.md?plain=1#L58-L74).

**What it does NOT imply for C7.**
- There is no Shannon-capacity, zero-error, independence-polynomial, or Lovász-theta theorem for C7 in the family. Across its 7 PDFs: `zero-error` 0, `independence polynomial` 0, `strong product` 0, `independence number` 0, `theta function` 0; the 2 `Shannon capacity` hits are bibliographic references to Alon 1998.
- It does not give a point of the graph asymptotic spectrum `Δ(𝒢)` (a ⊠-submultiplicative, monotone functional on all finite graphs), and supplies no reduction from `α(C₇^{⊠n})` to a tensor price. Tensor rank/subrank-type prices are not capacity bounds.
- It does not beat the corridor: 3-site triangle prices equal the CVZ `F_θ`; gen1 Thm 9 and Stage 34 Thm 34-T2.2 collapse all 𝒯-fitting slice/ρ^θ/F_θ at ≥ ℋ_f(C7) = 3.5; gen1 Thm 6 puts every pure wire-network factorization at ≥ 3.5 — all weaker than ϑ(C7) = 3.3176672074 and therefore never an upper bound below ϑ.
- The arithmetic-complexity applications (VP≠VNP, 9/4 exponent, circuit and sunflower bounds) imply nothing about `α(C₇^{⊠n})` or Θ(C7); they are not evidence that a similar method works on C7.
- It does not imply that all non-wire mechanisms are dead. But it also cannot be cited as “a C7 result”; see §1.1 for the Stage 41 reconciliation before treating Escape B as live.

**Prior audit link(s).**
- Gen1: [gen1_phase_d.md L116–145](../../01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md#L116-L145) (Thm 6, Crofton–flattening wire no-go); [L15–36](../../01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md#L15-L36) (Thm 9 + Escapes A–C); [L166–172](../../01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md#L166-L172) (Escape B/C definitions). Pointer: [family379_pointer.md L1–12](../../01_spectral_and_upper_atlas/upper_attack_v6/refs/family379_pointer.md#L1-L12).
- Cycle16: [OPENAI_2026_INSTRUMENTS_REVIEW.md L11–17](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md#L11-L17); [cycle16_scoreboard.md L7](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/critic/cycle16_scoreboard.md#L7).
- Stage 34: [S34_2_DISCONNECTED_4TENSOR_W323.md L22–25](../../05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md#L22-L25) (Thm 34-T2.2 supersedes gen1 Thm 9 for disconnected supports; extends Thm 6 to all bipartitions); [L127–174](../../05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md#L127-L174) (circular-graph `d_Δ`; no new Θ bound — see [STAGE34_REPORT.md L9](../../05_exact_theta_stages/stage34_k2_hoc_spectral/STAGE34_REPORT.md#L9)).
- Stage 41: [STAGE41_REPORT.md L25–26](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md#L25-L26), [L111](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md#L111) (Class-A seal of all ⊠-sound partition rank and OpenAI Nov 24 `R1` crossing sums, conditional on S34 T2.1/T2.2(1)); [M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md L465–479](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md#L465-L479) (surviving open frontier).
- Earlier sweep: [EXTERNAL_FRONTIER_AUDIT.md L132](../../06_socratic_steps/socratic_step22_grand_blackboard/EXTERNAL_FRONTIER_AUDIT.md#L132); crosswalk [L20](../c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md#L20).

**Possible mechanism transfer.**
- **Escape B — non-wire primitives** (only after §1.1 is reconciled): shifted-crossing sums (`curvature.tex` thm:crossing, `E_X E_Y = T₊ + T₋`), Zariski/border closure (`prices.tex` lem:spectral-closure), catalytic wire borrowing (`catalysts.tex` eq:catalyst-gap). Concrete gen1 target: a slack-rank 𝒯-fitting 4-tensor on `C₅^{⊠2}` (25 vertices, minrank 8, Θ=5) or `C₇[K̄₂]` (14 vertices, minrank 7, Θ≤6.635) that is a border degeneration of a sum of crossing-cut factorizations whose 379 price / W(square)=2 is `< ℋ_f(G)` (`< 3.5` on C7). After Stage 41, the admissible shape must be a **non-crossing-sum** `F_S(T)` or **border-subrank** `Q̃ < pr̃`; additive R1 crossing sums alone are claimed ≥ ℋ_f.
- **Escape C — intrinsic graph-spectrum points** (unaffected by the tensor/crossing-sum seals): points of `Δ(𝒢)` outside tensor pullbacks, e.g. via asymptotic spectrum distance `d_Δ` and graph limits (de Boer–Buys–Zuiddam 2024; Stage 34 already computed circular-family `d_Δ`). A candidate must live in the `W32.3` window: `Φ(C̄₇) ∈ (2.109916, √5]`, `Φ(C₅) = √5`, `Φ(G₂₇) < 9`, and reach `Φ(C₇) < ϑ(C₇)`.
- **Formal bridge to state before work:** a 𝒯-fitting tensor pullback is a ⊠-submultiplicative graph functional; direct sum ↔ disjoint union, tensor product ↔ strong product, local linear map ↔ homomorphism. No such bridge is supplied by the family; it must be built.

**Kill test.**
- Instant kills: a proposed bound that is a single wire network is ≥ 3.5 on C7 (gen1 Thm 6) → reject; one that only re-parameterizes 3-site triangle prices equals CVZ `F_θ` → reject by gen1 Thm 9; an induced spectral point on C7 ≥ ϑ(C7)=3.3176672074 is no gain; a value `< α(C7)=3`, `< √5` on C5, or `> 7` on G27 fails calibration.
- Escape B finite litmus: ask for an explicit 𝒯-fitting 4-tensor on `C₅^{⊠2}` (minrank 8) or `C₇[K̄₂]` (minrank 7) with a certified non-crossing-sum / border-subrank witness whose normalized price is `< ℋ_f` and whose induced functional passes the quartet above. If nothing can be certified below ℋ_f (or the residual cannot be driven below 1e−6), that instantiation is killed for this wave.
- Escape C finite test: the point must be evaluable on finite `C₇^{⊠2}` and give `< ϑ(C7)² = 11.0069157` (and pass C5/G27); a graph-limit object with no finite value is not yet a certificate → do not start.
- Do not re-run: pure wire networks (Thm 6), 3-site triangle prices, 𝒯-fitting slice rank / ρ^θ / F_θ / partition rank (Thm 9 + S34 T2.2 + S41 CS41-All-s-PR), or a single additive R1 crossing sum (S41).

**Sign / direction.** Candidate upper-bound spectral point only if Escape B/C works; no 379 result alone is a C7 bound. **Related cards:** OAI-095 / OAI-126 (SDP-lift barriers), OAI-221 (stat-mech alternative). **Reconciliation:** §1.1.

---

<a id="oai-102"></a>
### OAI-102 — The Unique Games Conjecture and optimal approximation thresholds

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 102 · 5 manuscripts · filename date 2026-09-23 · 188 extracted PDF pages.
**Crosswalk triage:** complexity landscape only; no direct bound (L21).

**Claim (one line).** Proves Khot’s Unique Games Conjecture and direct NP-hardness thresholds for Max-Cut, Vertex Cover, Min-UnCut, and directed feedback vertex set.

**Claimed result (abstract level, UNVERIFIED).**
- Unique Games Theorem: for every fixed ε,δ ∈ (0,1/2), a deterministic polynomial-time reduction from 3SAT to Unique Games over a fixed finite alphabet, with completeness ≥ 1−ε and soundness ≤ δ.
- Max-Cut: NP-hard to approximate on simple unweighted graphs within any fixed factor greater than the Goemans–Williamson constant.
- Vertex Cover: NP-hard below factor 2, even on simple unweighted graphs.
- Min-UnCut and directed feedback vertex set: NP-hard within any fixed constant factor.
- The direct reductions use established PCP / Label Cover hardness results.

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L2511](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L2511).
- [The Unique Games Theorem](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf).
- [A Direct Proof of Optimal Max-Cut Hardness](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/A-Direct-Proof-of-Optimal-Max-Cut-Hardness-September-23-2026/paper.pdf).
- [The Factor-Two Hardness Threshold for Vertex Cover](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Factor-Two-Hardness-Threshold-for-Vertex-Cover-September-23-2026/paper.pdf).
- [Constant-factor hardness of Min-UnCut](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Constant-factor-hardness-of-Min-UnCut-September-23-2026/paper.pdf).
- [Constant-factor hardness of directed feedback vertex set](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Constant-factor-hardness-of-directed-feedback-vertex-set-September-23-2026/paper.pdf).
- Lean doc: [lean/docs/102.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/102.md).

**What it does NOT imply for C7.**
- No capacity / theta / independence content: the 5 PDFs have 0 hits for `zero-error`, `independence polynomial`, `strong product`, `independence number`, `theta function`, `graph capacity`, and `Shannon capacity`.
- Hardness of approximation is about an input-dependent family of general graph/CSP instances; `C₇^{⊠n}` has no arbitrary input instance beyond n. NP-hardness says nothing about the value of `α(C₇^{⊠n})`, `θ(C₇)`, or `Θ(C₇)`.
- It does not rule out an efficient method for the specific C7 sequence, and gives no upper or lower bound; no spectral point and no certificate.
- UGC being proved is a complexity-theoretic theorem, not a constraint on the corridor. It cannot be used as a hypothesis for a `Θ(C7)` bound.
- It does not imply that SDP/theta methods fail or any calibration-quartet statement.

**Prior audit link(s).**
- Crosswalk verdict row: [OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md L21](../c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md#L21).
- General (not F102-specific) external sweep: [round6/external_lit_synth/README.md L15](../../06_socratic_steps/socratic_step22_grand_blackboard/round6/external_lit_synth/README.md#L15) (“no Shannon/Delsarte theorem … only methodology imports already tested/closed”).
- **No dedicated repo test of F102 found on record.**

**Possible mechanism transfer.**
- None identified. The formal objects do not match: a UGC instance is a promise CSP over labels; C7^n independent sets are a single deterministic sequence with hard pairwise constraints; no shared invariant or monotone is stated.
- The only conceivable use is meta-complexity: PCP / label-cover / gap amplification could in principle motivate an algorithmic-hardness statement about approximating θ or α on general graphs. That would be a complexity claim, not a numerical C7 bound — classify under category K, not an upper-bound engine.
- Do not manufacture an “amplification” analogy without a reduction mapping C7^n codes to labels; none is supplied.

**Kill test.**
- Write the proposed claim as an inequality involving `α(C7^n)`, `Θ(C7)`, `θ(C7)`, or a finite `C7^k` computation. If no such inequality can be written from the five PDFs (none can: keyword scan + abstracts do not contain these objects), kill the transfer.
- A reduction from 3SAT to a C7^n-capacity decision would need an input-dependent construction; C7^n has only n as input. If a proposal cannot specify such a family and a verifiable completeness/soundness gap, kill.
- Any numeric bound must still pass C5 ≥ √5, G27 ≤ 7, C7 ≥ 3; but the family supplies no numeric functional to test.

**Sign / direction.** None — complexity landscape only. **Related cards:** OAI-117.

---

<a id="oai-117"></a>
### OAI-117 — Uniform sparsest cut: hardness and semidefinite gaps

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 117 · 2 manuscripts · filename date 2026-09-24 · 70 extracted PDF pages.
**Crosswalk triage:** warning, not an engine (L22).

**Claim (one line).** Uniform Sparsest Cut is NP-hard to approximate within any fixed constant factor, and the Goemans–Linial SDP relaxation has near-√log n integrality gaps.

**Claimed result (abstract level, UNVERIFIED).**
- Constant-factor hardness: for every fixed C > 1, approximating Uniform Sparsest Cut within factor C is NP-hard, even with nonnegative rational capacities and unit demand between every pair of distinct vertices.
- Near-square-root-logarithmic integrality gaps: the Goemans–Linial semidefinite integrality gap is at least `c √log n / (log log n)^3` along a sequence n→∞, matching the Arora–Rao–Vazirani upper bound up to a power of log log n.
- Two manuscripts: “Constant-factor hardness of uniform sparsest cut”; “Near-square-root logarithmic integrality gaps for uniform sparsest cut”.

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L2890](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L2890).
- [Constant-factor hardness of uniform sparsest cut](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Constant-factor-hardness-of-uniform-sparsest-cut-September-24-2026/Constant-factor-hardness-of-uniform-sparsest-cut-September-24-2026.pdf).
- [Near-square-root logarithmic integrality gaps for uniform sparsest cut](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Near-square-root-logarithmic-integrality-gaps-for-uniform-sparsest-cut-September-24-2026/Near-square-root-logarithmic-integrality-gaps-for-uniform-sparsest-cut-September-24-2026.pdf).
- Lean doc: [lean/docs/117.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/117.md).

**What it does NOT imply for C7.**
- No graph-capacity content: the 2 PDFs have 0 hits for all capacity keywords above.
- An SDP integrality gap for the Goemans–Linial relaxation on constructed sparsest-cut instances says nothing about `θ(C7)`, the Lovász SDP, or Lasserre/SOS for `C7^{⊠n}`. It is not an SDP-lift lower bound (cf. OAI-126 for a different, exact-lift-type barrier).
- It does not imply that θ is loose or that no SDP can prove `Θ(C7) < θ`; it gives no bound on Θ.
- The NP-hardness statement is about variable general instances, not the fixed sequence `C7^{⊠n}`.
- A gap for one relaxation of a different optimization problem is not a “counterexample to theta”.

**Prior audit link(s).**
- Crosswalk verdict row: [OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md L22](../c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md#L22).
- General external sweep: [round6/external_lit_synth/README.md L15](../../06_socratic_steps/socratic_step22_grand_blackboard/round6/external_lit_synth/README.md#L15).
- **No dedicated repo test of F117 found on record.**

**Possible mechanism transfer.**
- Methodological only: the ARV-type gap construction / expander analysis is an adversarial test for general SDP relaxations. One could apply the GL gap instances to a proposed C7^n relaxation and see whether it inherits a gap; that still gives no C7 bound.
- Formal structural difference: the GL SDP is a Gram-matrix relaxation for a cut ratio, not a ⊠-submultiplicative invariant; there is no strong-product map and no cohomomorphism to `C7^k` in the family.
- If a seat proposes “SDP gaps ⇒ Θ(C7) < θ”, reject: the direction and the objects are wrong.

**Kill test.**
- No explicit cohomomorphism between `C7^k` and any gap graph is supplied → no transfer.
- Ask for one inequality involving Θ(C7), θ(C7), or α(C7^n); if absent after reading, kill.
- If a candidate relaxation is proposed from the GL-gap construction, evaluate on C5, G27, C7²: `< α` overkill, failing G27, or ≥ θ ⇒ kill.

**Sign / direction.** Warning only; no direction. **Related cards:** OAI-102, OAI-126.

---

<a id="oai-126"></a>
### OAI-126 — Exponential semidefinite complexity of perfect matching

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 126 · 1 manuscript · filename date 2026-10-05 · 24 extracted PDF pages.
**Crosswalk triage:** warning, not an engine (L22).

**Claim (one line).** For every fixed shift `ρ ∈ (0,1)`, the shifted odd-cut slack matrix of the perfect matching polytope of K_n has real PSD rank `2^{Ω(n)}`; hence every exact semidefinite lift of the perfect matching polytope has exponential size (a negative answer to Rothvoss’s question).

**Claimed result (abstract level, UNVERIFIED).** Let U range over odd vertex sets and M over perfect matchings of K_n. The matrix with entries `|M ∩ δ(U)| − 1 + ρ` has real PSD rank `2^{Ω(n)}` as even n→∞, for every fixed 0 < ρ < 1. Consequence claimed: every exact semidefinite lift of the perfect matching polytope has exponential size.

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L3063](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L3063).
- [Exponential PSD rank of positively shifted matching matrices](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Exponential-PSD-rank-of-positively-shifted-matching-matrices-October-5-2026/shifted-matching-psd.pdf).
- Lean doc: [lean/docs/126.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/126.md).

**What it does NOT imply for C7.**
- It does not concern `STAB(C7^n)`, its odd-cycle inequalities, its theta body, G2, or Γ3. The perfect matching polytope of K_n is a different polytope.
- It is not an integrality-gap theorem and gives no upper bound on Θ(C7); a PSD-rank lower bound is only about the size of exact SDP lifts.
- It does not imply “no polynomial-size SDP relaxation for C7^n”, “θ is loose”, or “Lasserre fails”. It says nothing about approximate lifts or fixed-level `Las_2`.
- The shift hypothesis is essential (every fixed 0<ρ<1); it cannot be dropped or moved to ρ=0, and it does not create a general principle that all odd-cut slack matrices have exponential PSD rank.
- It does not say anything about C7^n or the Shannon capacity; the 1 PDF has 0 capacity-related keyword hits.

**Prior audit link(s).**
- Cycle28: [cycle28_packing.md L18–20, L55–68](../../01_spectral_and_upper_atlas/c7_new_math/cycle28/packing/cycle28_packing.md#L18-L20) (and `L55–68` for STAB odd-set slacks); [critic_packing.md L17–19, L28–29](../../01_spectral_and_upper_atlas/c7_new_math/cycle28/critic/critic_packing.md#L17-L19); [cycle28_scoreboard.md L42–43, L50](../../01_spectral_and_upper_atlas/c7_new_math/cycle28/critic/cycle28_scoreboard.md#L42-L43).
- Numerical audit: [verify_cycle28_packing.py L24–28](../../01_spectral_and_upper_atlas/c7_new_math/cycle28/packing/verify_cycle28_packing.py#L24-L28) — shifted odd-cut slacks on K4, K6, K8 and STAB(G) at ρ=0.25; on C7² (505×550): linear rank 50, numerical nuclear-norm PSD lower bound ≥ 9.51, nuc 2417.15. These are **numerical lower bounds**, not a proof of exponential growth.
- Prior notes: [OPENAI_2026_INSTRUMENTS_REVIEW.md L38](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md#L38); [00_HISTORY_CHECK_STAGE41.md L127](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_HISTORY_CHECK_STAGE41.md#L127) (lists #126 odd-cut PSD-rank obstructions on `Las_2` as not yet sealed).
- No theorem-level independent audit of F126.

**Possible mechanism transfer.**
- **Positive-shift method:** add a fixed ρ to entries of a slack matrix for `STAB(C7^n)` odd-cycle inequalities and try to prove PSD rank grows superpolynomially in n. If true, it is a **negative barrier** for polynomial-size exact SDP lifts — not an upper-bound engine.
- Structural resemblance is only “odd parity” (odd cuts vs odd cycles); no exact map from the matching-polytope odd cuts to C7^n odd-cycle inequalities is supplied.
- It could guide a pre-screen of any proposed exact SDP lift for C7^n: test whether its defining slack matrix has a large shifted PSD rank. Do not cite it to conclude θ is loose or that SDP cannot find `Θ < θ`.

**Kill test.**
- Build the shifted C7 odd-cycle slack matrix at d=1,2 (cycle28 did: C7 15×29, linear rank 8, psd_lb ≥ 3.5311; C7² 505×550, linear rank 50, psd_lb ≥ 9.5125, nuc 2417.15). A proposed C7 analogue must beat these and show growth in d via a genuine PSD-rank lower bound (not just nuclear norm); otherwise kill.
- If someone claims “F126 ⇒ SDP lifts for C7 cannot beat θ”: reject immediately — F126 is about exact lifts of the perfect matching polytope; `θ(C7)^n` is itself SDP-representable.
- Gate: any claimed F126-inspired bound must pass C5 / G27 and give `< 11.0069157` on C7²; otherwise kill.

**Sign / direction.** Negative/barrier only. **Related cards:** OAI-095, OAI-117.

---

<a id="oai-095"></a>
### OAI-095 — Hyperbolicity cones without semidefinite lifts

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 095 · 3 manuscripts · filename dates 2026-09-24 and 2026-10-05 · 53 extracted PDF pages.
**Crosswalk triage:** warning, not an engine (L22).

**Claim (one line).** Disproves the Projected Lax conjecture: some hyperbolicity cones are not spectrahedral shadows, and admit no exact finite affine semidefinite lift even with arbitrary real coefficients and auxiliary variables; explicit counterexample polynomial degree 16 in 23 variables.

**Claimed result (abstract level, UNVERIFIED).**
- Main theorem: not every hyperbolicity cone is a spectrahedral shadow; some closed hyperbolicity cones admit no finite affine semidefinite lift. Disproves the Projected Lax conjecture (and hence the generalized Lax conjecture).
- An explicit homogeneous polynomial of degree 16 in 23 real variables has a hyperbolicity cone with no finite homogeneous real symmetric LMI representation (geometric generalized Lax conjecture false).
- A companion gives an exact SDP lift of that explicit cone using a homogeneous real symmetric pencil of size 100 with 307 auxiliary variables (representing the entire closed cone, including singular X); sizes are not claimed minimal.

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L2336](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L2336).
- [Hyperbolicity Cones Without Semidefinite Lifts](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Hyperbolicity-Cones-Without-Semidefinite-Lifts-October-5-2026/nonliftable-hyperbolicity.pdf).
- [A nonspectrahedral hyperbolicity cone](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/A-Nonspectrahedral-Hyperbolicity-Cone-September-24-2026/nonspectrahedral-hyperbolicity-cone.pdf).
- [An Exact Semidefinite Lift of a Nonspectrahedral Hyperbolicity Cone](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/An-Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone-October-5-2026/Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone.pdf).
- Lean doc: [lean/docs/095.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/095.md).

**What it does NOT imply for C7.**
- It contains no C7, θ, α or capacity object and no numerical bound; keyword scan: 0 capacity-related hits. No specific “hyperbolicity cone for C7” is constructed.
- It does not say that the Lovász-theta SDP for C7 is not spectrahedral: θ(C7)^n is computed by an SDP by definition. The non-liftable cones are unrelated examples.
- The third manuscript gives an exact SDP lift with 307 auxiliary variables: the “no finite lift” claim is only in the original homogeneous coordinates, not an absolute “no SDP relaxation exists” statement.
- It does not establish soundness, ⊗-stability, or any C7 bound for hyperbolicity relaxations; a general cone from a hyperbolic polynomial is not automatically a valid upper bound for α.
- The degree-16 / 23-variable example is not a counterexample to any existing C7 certificate.

**Prior audit link(s).**
- Cycle16: [cycle16_banach.md L13–42](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/banach/cycle16_banach.md#L13-L42) (Thm B16.1: k=2,3,4 cones give C7 values 1.816497 / 2.463325 / 2.947194 < 3; empty-graph collapse; polarity obstruction).
- [cycle16_scoreboard.md L7, L28, L74](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/critic/cycle16_scoreboard.md#L7) (F095 entry: `F095_K_e2_SOCP` FAIL gate harness, soundness); [critic_banach.md L8–32](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/critic/critic_banach.md#L8-L32); [verify_cycle16_banach.py](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/banach/verify_cycle16_banach.py); [probe_hyperbolic_and_repgraph.py L1–57](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/probe_hyperbolic_and_repgraph.py#L1-L57); [OPENAI_2026_INSTRUMENTS_REVIEW.md L25–27](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md#L25-L27).
- Prior verdict recorded: permanently retire matrix-cone S^N hyperbolicity relaxations (F095, Thm B16.1).

**Possible mechanism transfer.**
- Direct hyperbolicity-cone relaxation is closed for the matrix-cone S^N family by Thm B16.1: (a) `K(e_k, I_n)` hits C7 1.816 / 2.463 / 2.947 < 3 (unsound); (b) empty graph `K_m` collapses to `min(k,m) < m`; (c) polarity: no hyperbolicity cone inside S^N can simultaneously contain CP_N, have ⊗-closed dual, and beat θ(C7). Do not re-run these.
- Residual options are narrow: (i) non-matrix hyperbolic cones (not subsets of S^N) with C7 symmetry; (ii) hyperbolic programming as a non-SDP proof system; (iii) a deliberately non-spectrahedral cone giving a strictly more general dual. None is constructed by F095 and each would need an independent soundness/multiplicativity/calibration proof.
- Warning for proof architecture: do not assume a proposed cone is spectrahedral or SDP-liftable; F095 is a negative example, not a C7 construction. Formal correspondence required: `K(p,e)` closed convex hyperbolic cone ⊇ CP/independent-set incidence, `⊗`-submultiplicative dual, evaluable on C7^k.

**Kill test.**
- Run the cycle16 gate harness: candidate on C5 (≥ √5), C7 (≥ 3 = α(C7)), C7² (< 11.0069157), G27 (≤ 7). Any C7 value < 3 or C5 < √5 or G27 > 7 ⇒ kill (cycle16 k=2,3,4 all FAIL). Empty-graph test: value `< m` on `K̄_m` ⇒ unsound, kill.
- If candidate is a matrix cone in S^N: check whether it contains `CP_N` and whether its dual is ⊗-closed; Thm B16.1(c) says it cannot do both and improve θ. Kill unless one hypothesis is broken explicitly.
- If the proposal relies on non-liftability: state the explicit degree-16 polynomial and verify it; otherwise not usable.

**Sign / direction.** Warning; matrix-cone hyperbolic route sealed in cycle16. **Related cards:** OAI-126 (SDP-lift boundary), OAI-380 (convex solver tool).

---

<a id="oai-380"></a>
### OAI-380 — Strongly polynomial-time linear programming

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 380 · 2 manuscripts · filename date 2026-11-24 · 115 extracted PDF pages.
**Crosswalk triage:** tool for future convex subproblems only (L23).

**Claim (one line).** Gives a deterministic strongly polynomial-time algorithm for linear programming (and convex QP; mean-payoff games), answering Smale’s ninth problem, and constructs simple rational polytopes with superpolynomial graph diameter, refuting the polynomial Hirsch conjecture.

**Claimed result (abstract level, UNVERIFIED).**
- Strongly polynomial LP: for arbitrary real coefficients, the number of steps is polynomial in the numbers of variables and constraints; for rational data, every intermediate number has bit length polynomial in the binary input length. Also claimed: strongly polynomial convex quadratic programming; deterministic mean-payoff games in strongly polynomial time; polynomial bit time for stochastic games with binary rational data.
- Polytope diameter: for every sufficiently large n, a bounded simple rational polytope with exactly n facets has graph diameter growing faster than every fixed power of n; its dimension grows more slowly than every positive power of n. For any prescribed subpolynomial s(n), vertices can remain superpolynomially far apart even when a single step may cross any face of dimension at most s(n).

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L9240](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L9240).
- [Strongly polynomial linear programming](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Strongly-polynomial-linear-programming-November-24-2026/paper.pdf).
- [Superpolynomial graph diameter of simple polytopes](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Superpolynomial-graph-diameter-of-simple-polytopes-November-24-2026/paper.pdf).
- Lean doc: [lean/docs/380.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/380.md). Announcement: [history.md L76–79](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/history.md?plain=1#L76-L79).

**What it does NOT imply for C7.**
- It does not apply to G2 (`Q_s − m(s)J` copositive feasibility, 49 variables) or to copositive-cone membership: those are nonconvex. The theorem gives no convexification and no new Θ(C7) upper bound.
- It is not an SDP/SOS/hierarchy result: the algorithm is for LP / convex QP, not semidefinite programming.
- The superpolynomial polytope diameter does not imply any lower bound for the simplex method on a C7-derived LP, nor anything about C7; a general Hirsch refutation is not a C7-specific statement.
- It contains no Shannon-capacity, zero-error, θ, or independence-set content. It does not imply Θ(C7) is efficiently computable.
- It does not touch the recalcitrant G2/Γ3 obstructions or the fixed-level Lasserre barriers.

**Prior audit link(s).**
- Crosswalk verdict row: [OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md L23](../c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md#L23).
- One-line prior note: [OPENAI_2026_INSTRUMENTS_REVIEW.md L39](../../01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md#L39); listed in the earlier sweep at [EXTERNAL_FRONTIER_AUDIT.md L132](../../06_socratic_steps/socratic_step22_grand_blackboard/EXTERNAL_FRONTIER_AUDIT.md#L132).
- **No dedicated repo test of F380 found on record.**

**Possible mechanism transfer.**
- **Convex-subproblem solver only:** if a proof DAG reduces a step to a polynomial-size LP or a strictly convex QP with rational data, this theorem supplies strongly polynomial steps and polynomial bit-length intermediates, supporting exact rational certificates.
- It does not solve G2 or Γ3 (copositivity / nonconvex / SDP), which are the actual bottlenecks. It is also not a “short paths” result for arbitrary SDP or semidefinite games.
- A possible (weak) bridge: zero-sum game / LP formulations of certain graph-parameter computations or mean-payoff games. No concrete C7 object is given; any such reduction must be written explicitly.
- The diameter statement is a warning about generic simplex/path-following worst cases, not a C7 implication.

**Kill test.**
- Write the reduction: is there a polynomial-size LP/QP whose optimum yields a bound `< θ(C7)` or resolves G2? If the subproblem is copositive/cubic (nonconvex) or SDP, the family does not apply → kill.
- If a claimed “C7 engine” uses OAI-380: require one explicit LP/QP with rational data, then test its value on C5 (≥√5), G27 (≤7), C7 (<θ to improve); failure ⇒ kill.
- If someone cites the LP theorem as evidence that “the C7 problem is easy”, reject: G2 is nonconvex and outside the class.

**Sign / direction.** Tool only; no bound. **Related cards:** OAI-095 (hyperbolic programming), OAI-126.

---

<a id="oai-221"></a>
### OAI-221 — The Mézard–Parisi formula for diluted spin glasses

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 221 · 1 manuscript · filename date 2026-09-23 · 36 extracted PDF pages.
**Crosswalk triage:** speculative cross-pollination lead (L25).

**Claim (one line).** Proves the Mézard–Parisi hierarchical cavity formula for Poisson-diluted even-arity Ising models in the Panchenko–Talagrand class (with first-moment integrability), identifying the limiting free energy with an infimum over finite-depth hierarchical trial laws.

**Claimed result (abstract level, UNVERIFIED).** For Poisson-diluted even-arity Ising models satisfying the Panchenko–Talagrand factorization and positivity assumptions, the limiting free energy equals the infimum over finite-depth hierarchical trial laws; only first moments of interaction and external field are required. Includes the Viana–Bray model, symmetric diluted even-spin models, and weighted soft even-K satisfiability.

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L5229](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L5229).
- [The Mézard–Parisi formula for diluted spin glasses](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Mezard-Parisi-formula-for-diluted-spin-glasses-September-23-2026/paper.pdf).
- Lean doc: [lean/docs/221.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/221.md).

**What it does NOT imply for C7.**
- Model-class mismatch: Poisson-diluted random even-arity hypergraphs vs the deterministic factor graph `C7^{⊠n}` with hard constraints and degree `2·2^{n−1}`. The theorem’s hypotheses are not met; the result cannot be applied literally.
- Free energy `(1/N) log Z_N(β)` is not `Θ(C7)` or `α(C7^n)`; Θ is a zero-temperature hard-core scaling. No β→∞ / hard-constraint reduction is proven, and the family gives no value or bound.
- It does not imply that 1RSB or replica/cavity methods are exact for C7, nor that they determine the independence polynomial.
- No algorithm, no finite-n numerical bound, no Shannon-capacity statement; the 1 PDF has 0 capacity-related keyword hits.
- “Even-arity” + Poisson dilution + PT factorization/positivity are genuine hypotheses, not decoration.

**Prior audit link(s).**
- **No dedicated F221 audit found.** Relevant adjacent prior record: [stage19/cycle1/audit_c1.md L22](../../02_discovery_stages/stage19/cycle1/audit_c1.md#L22) lists F221 in an old anti-repeat banned-family list (not retested; not an audit).
- [HISTORY_CHECK_ATTACK3.md L107–110](../../05_exact_theta_stages/stage28_direct_c7_attack/synthesis/HISTORY_CHECK_ATTACK3.md#L107-L110) — Guerra–Toninelli / Franz–Leone / Bayati–Gamarnik–Tetali / Panchenko rigorous interpolation listed as **never tried** across ~150 stages (2026-date).
- [00_GRAND_HISTORY_POSTMORTEM.md L114–119](../../05_exact_theta_stages/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md#L114-L119) — White Space 1 (cavity/1RSB/Guerra not seriously built); [00_HISTORY_CHECK_STAGE38.md L109–114](../../05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md#L109-L114) — Door 7; [00_HISTORY_CHECK_STAGE41.md L127](../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_HISTORY_CHECK_STAGE41.md#L127) — genuine multi-replica still not sealed.
- Related but different C7 spin-glass work: [ATTACK3_EXACT_MECHANISM.md L73](../../05_exact_theta_stages/stage28_direct_c7_attack/attack3_exact_mechanism/ATTACK3_EXACT_MECHANISM.md#L73) (annealed Gaussian spin glass identity); [S33_A_CONFLICT_FRONTIER_G8.md L255–266](../../05_exact_theta_stages/stage33_c7_exact_solution/phase2_track1/S33_A_CONFLICT_FRONTIER_G8.md#L255-L266) (Franz–Parisi potential, 1RSB double-well heuristic); [socratic_step23_convocation/probabilist/README.md L27](../../06_socratic_steps/socratic_step23_convocation/probabilist/README.md#L27) (annealed Gaussian + Guerra 1RSB refuted at first test).

**Possible mechanism transfer.**
- **Proof template (closest actionable import):** finite-depth hierarchical trial laws and Panchenko–Talagrand interpolation as an all-n upper-bound scheme for `(1/n) log Z_n(λ)` of the hard-core model on C7^n, then λ→∞. This is exactly the never-executed Guerra–Toninelli / AS2 / Panchenko slot flagged in Stages 28/29/38. A real construction must handle deterministic couplings and growing degree (not in the theorem’s class).
- Structural correspondence to check: independence polynomial `Z_n(λ) = Σ_{I indep} λ^{|I|}` is a partition function on the deterministic conflict graph `C7^{⊠n}`; free energy is `(1/n) log Z_n`. A finite-depth hierarchical trial law is exchangeable, so this also connects to MH-1.
- Possible intermediate test: use the variational formula as a **conjectural** ansatz for `Z_n(λ)` (not a theorem for C7), and compare with exact polynomials at n=2,3. If it reproduces or bounds those, maybe continue; if not, kill.
- Do not cite “MP formula ⇒ Θ(C7) known”; the theorem does not apply to C7.

**Kill test.**
- Class test: write the C7^n hard-core model as a Poisson-diluted even-arity Ising model in the Panchenko–Talagrand class. If couplings are deterministic and the degree is `2·2^{n−1}` (not Poisson), the theorem does not cover it → no literal transfer; require an explicit new theorem, not a citation.
- If a hierarchical ansatz is built: compare with exact `Z_n(λ)` at n=2,3 (known independence polynomials). If it is not a sound bound, or fails C5 (≥√5), G27 (≤7), C7 (≥3), kill.
- Must give an explicit β→∞ (zero-temperature) limit that yields a bound on Θ; without it, no Θ claim.

**Sign / direction.** Possible upper-bound methodology only after a new theorem; speculative. **Related cards:** OAI-271, OAI-287; F4 (free probability / spin glass / cavity).

---

<a id="oai-271"></a>
### OAI-271 — Bloch’s law, its lattice correction, and the spherical magnetization law

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 271 · 4 manuscripts · filename dates 2026-09-24 and 2026-10-05 · 176 extracted PDF pages.
**Crosswalk triage:** speculative cross-pollination lead (L25).

**Claim (one line).** Proves Bloch’s T^{3/2} law with its exact coefficient for 3-D quantum Heisenberg ferromagnets (all positive spins; nonnegative symmetric finite-range couplings whose support generates ℤ³), spontaneous magnetization for nearest-neighbor d ≥ 3, the first lattice correction, and a spherical magnetization law.

**Claimed result (abstract level, UNVERIFIED).**
- Bloch’s law for finite-range Heisenberg ferromagnets in 3D: exact leading coefficient determined by the determinant of the quadratic one-magnon dispersion; holds at every fixed positive spin, including spatially anisotropic couplings; thermodynamic limit taken before the right zero-field derivative, and low-temperature limit last.
- First lattice correction for the 3D nearest-neighbor quantum Heisenberg ferromagnet at every fixed spin S = 1/2, 1, 3/2, …: correction `3ζ(5/2)(βS)^{−5/2}/(128π^{3/2})`, with the magnetization deficit agreeing with the ideal-magnon density up to `o(β^{−5/2})`.
- Spherical magnetization law for the 3D nearest-neighbor isotropic quantum Heisenberg ferromagnet at fixed positive spin and every sufficiently low fixed positive temperature: symmetric zero-field magnetization converges in moments to a uniform direction with deterministic positive magnitude equal to the right zero-field derivative of the infinite-volume pressure.
- Spontaneous magnetization for the nearest-neighbor isotropic quantum Heisenberg ferromagnet in every d ≥ 3 at all sufficiently low positive temperatures (translation-invariant KMS state; magnetization ≥ S/4).

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L6831](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L6831).
- [Bloch’s Law for Finite-Range Heisenberg Ferromagnets in Three Dimensions](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Blochs-Law-for-Finite-Range-Heisenberg-Ferromagnets-in-Three-Dimensions-October-5-2026/bloch-law-heisenberg.pdf).
- [The first lattice correction to Bloch’s law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-first-lattice-correction-to-Blochs-law-October-5-2026/first-lattice-correction-bloch-law.pdf).
- [The spherical magnetization law for the three-dimensional quantum Heisenberg ferromagnet](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-spherical-magnetization-law-for-the-three-dimensional-quantum-Heisenberg-ferromagnet-October-5-2026/spherical-magnetization.pdf).
- [Spontaneous magnetization in the quantum Heisenberg ferromagnet](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Spontaneous-magnetization-in-the-quantum-Heisenberg-ferromagnet-September-24-2026/paper.pdf).
- Lean doc: [lean/docs/271.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/271.md).

**What it does NOT imply for C7.**
- No graph/capacity content: keyword scan has 0 hits for all capacity terms; a 3-D quantum spin model is not `C7^{⊠n}` independent sets.
- It does not imply a phase transition or spontaneous magnetization for the hard-core model on `C7^{⊠n}`; “d ≥ 3” is spatial dimension, not the exponent n.
- It gives no bound, algorithm, or certificate for `α(C7^{⊠n})`, `θ(C7)`, or `Θ(C7)`.
- Its order-of-limits statements concern a different object and cannot be transferred as theorems about `lim α(C7^{⊠n})^{1/n}`.
- Quantum Heisenberg (noncommuting spins) vs classical hard-core/Ising: no implication from one to the other.

**Prior audit link(s).**
- No dedicated F271 audit found; crosswalk row: [OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md L25](../c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md#L25).
- Adjacent (different) OpenAI spin-chain preprint `F268` / spin-1 Heisenberg screening: [field_fluid_pos1.md L68, L88](../../01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/field_fluid_pos1.md#L68) and [synthesis_redteam_r1.md L42](../../01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/synthesis_redteam_r1.md#L42); [THEORY_LEDGER.md L49](../../01_spectral_and_upper_atlas/c7_frontier_v2/THEORY_LEDGER.md#L49). This is not an audit of F271 and found no transfer.
- No dedicated repo test of F271 found.

**Possible mechanism transfer.**
- Low-confidence only. Candidate structural motifs: (i) low-temperature magnon expansion around a fully polarized state is a dilute-defect expansion; an analogous expansion around a maximum independent set in `C7^n` (holes = defects) could be motivated, though the 3D Heisenberg dispersion has no known C7 counterpart; (ii) exact coefficient extraction from a determinant of the quadratic one-magnon dispersion could inspire determinant-based prefactors in a cluster expansion; (iii) order-of-limits discipline as a formal caution for the limits defining Θ.
- No formal correspondence in the program sense (no direct sum ↔ disjoint union / tensor ↔ strong product map), no shared invariant, no sign. Treat as wild-card only.
- Could cross-pollinate with cavity/free-probability seats (OAI-221 / OAI-287) on phase transitions / spontaneous symmetry breaking for `C7^n`; but existing C7 stat-mech evidence is separate and partly negative.

**Kill test.**
- Try to map `C7^{⊠n}` configurations/data to a 3D quantum Heisenberg model in the theorem’s hypotheses (nonnegative symmetric finite-range couplings generating ℤ³, positive spin, Gibbs/KMS state, limits). If no such map exists (none is suggested), kill for Wave 1.
- Search for any discrete/graph/capacity statement: none; unless a seat supplies an explicit transfer theorem and calibration path, kill at first review.
- Any derived bound must pass C5 ≥ √5, G27 ≤ 7, C7 ≥ 3 and be `< ϑ(C7)` to matter; the family gives no candidate functional to evaluate.

**Sign / direction.** None. **Related cards:** OAI-221, OAI-287.

---

<a id="oai-287"></a>
### OAI-287 — Isomorphism of the free group factors

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 287 · 1 manuscript · filename date 2026-09-23 · 23 extracted PDF pages.
**Crosswalk triage:** speculative cross-pollination lead (L25).

**Claim (one line).** Resolves the free group factor isomorphism problem: `L(𝔽₂) ≅ L(𝔽₃)`, hence all interpolated free group factors including `L(𝔽_∞)` are isomorphic, with common fundamental group `ℝ_{>0}`.

**Claimed result (abstract level, UNVERIFIED).** `L(𝔽₂)` and `L(𝔽₃)` are isomorphic as tracial von Neumann algebras; by the classical free group factor alternative, all interpolated free group factors (including `L(𝔽_∞)`) are isomorphic and have fundamental group `ℝ_{>0}`.

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L7168](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L7168).
- [An isomorphism of the free group factors](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/An-isomorphism-of-the-free-group-factors-September-23-2026/An-isomorphism-of-the-free-group-factors-September-23-2026.pdf).
- Lean doc: [lean/docs/287.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/287.md).

**What it does NOT imply for C7.**
- Nothing about C7, θ, `α(C7^n)`, or Shannon capacity; keyword scan has 0 capacity-related hits.
- It does not imply that free-probability tools (free cumulants, free convolution) become valid bounds on C7; prior attempts failed (see below).
- All interpolated free group factors being isomorphic means any invariant depending only on the isomorphism type of `L(𝔽_t)` cannot distinguish different t; it cannot supply an n-dependent spectral point for C7.
- It does not imply hyperfiniteness, soficity, or any result about finite-dimensional operator systems that bound C7.
- It does not make “free” arguments automatically ⊠-multiplicative or sound.

**Prior audit link(s).** Prior free-probability record on C7:
- [stage15/seminar/pos1_ub_class6.md L64–68](../../02_discovery_stages/stage15/seminar/pos1_ub_class6.md#L64-L68): Thm B3 — in any unital C*-algebra or II₁ factor (incl. `L(𝔽_∞)`), projections satisfy `||Σ P_v|| ≤ ϑ(G)` → projection collapse.
- [CYCLE8_FRONTIER_REPORT.md L25, L104–107](../../05_exact_theta_stages/stage26_theta_c7/frontier/cycle8_breakthrough/CYCLE8_FRONTIER_REPORT.md#L104-L107): Thm F2-A — universal von Neumann projection collapse over all types incl. `L(𝔽_∞)`.
- [S29_A_TRACIAL_SPECTRUM.md L173–180](../../05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md#L173-L180): Voiculescu free cumulants κ₃, κ₄ fail ⊠-multiplicativity on Lovász umbrellas; operator-norm blindness.
- [01_DOGFOOD_REPO_EXCAVATION.md L152](../../05_exact_theta_stages/stage37_first_principles_reset/internal_archaeology/01_DOGFOOD_REPO_EXCAVATION.md#L152): `free_prob_mult_conv_B_star` hits 3.266129 on C7 (G1–G3 PASS) but fails G4 on `C7^{⊠2}` (free convolution shrinks the top spectral edge).
- Crosswalk row: [L25](../c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md#L25). No audit of the F287 isomorphism theorem itself (unverified).

**Possible mechanism transfer.**
- Very weak. Only an operator-algebra field lead: look for a genuinely new tracial / invariant point in `Δ(𝒢)` that is not a scalar projection trace (sealed by Thm B3 / F2-A) and not a free cumulant (nonmultiplicative) — this needs a new object, not F287.
- Formal correspondence: none established. A tracial von Neumann algebra with projections `P_v` gives a tracial independence number; the scalar version collapses to θ by B3/F2-A. Noncommutative (commutator-sector) moment SDPs are the only surviving shape and are finite-dimensional numerical objects, unrelated to the free group factor isomorphism result.
- Could link to microstates free entropy / free entropy dimension, but no all-n upper bound or direct C7 link exists; wild-card only.

**Kill test.**
- If a candidate uses only traces `τ(P_v)` / scalar spectral data in a von Neumann algebra (including `L(𝔽_∞)`): Thm B3 / F2-A gives a bound ≥ ϑ(G); kill for C7.
- If it uses Voiculescu cumulants: test ⊠-multiplicativity on C5⊠C5; prior says it fails; kill.
- If it uses free multiplicative convolution: check `C7^{⊠2}` (prior 3.266129 fails G4); kill if it fails again.
- If it distinguishes `L(𝔽₂)` from `L(𝔽₃)` or uses their isomorphism type: the theorem says they are isomorphic → any such distinguishing invariant is impossible; kill.
- All numeric candidates must pass C5 / G27 / C7 gates.

**Sign / direction.** None; likely a no-go for the scalar von Neumann route. **Related cards:** OAI-221, OAI-271, OAI-095.

---

<a id="oai-362"></a>
### OAI-362 — Global smoothness for relativistic Vlasov–Maxwell

**External status:** UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check).
**Family:** 362 · 1 manuscript · filename date 2026-09-23 · 49 extracted PDF pages.
**Crosswalk triage:** speculative cross-pollination lead (L25); lowest relevance of the ten.

**Claim (one line).** Proves large-data global existence and uniqueness of smooth solutions for the 3-D one-species relativistic Vlasov–Maxwell system, with compactly supported particle density and electromagnetic fields of finite energy and bounded derivatives of all orders.

**Claimed result (abstract level, UNVERIFIED).** For arbitrary smooth admissible initial data in the 3-D one-species relativistic Vlasov–Maxwell system, the particle density initially compactly supported and the electromagnetic fields of finite energy with bounded derivatives of every order, the solution exists globally, is unique, and remains smooth on every finite time interval. This is claimed to resolve the large-data global classical regularity problem without size or symmetry restrictions.

**Exact links (pinned commit d8a83e9, HTTP 200).**
- Family row: [CONTENTS.md L8781](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/CONTENTS.md?plain=1#L8781).
- [Global classical solutions of the three-dimensional relativistic Vlasov–Maxwell system](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Global-classical-solutions-of-the-three-dimensional-relativistic-Vlasov-Maxwell-system-September-23-2026/paper.pdf).
- Lean doc: [lean/docs/362.md](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/362.md).

**What it does NOT imply for C7.**
- No combinatorial, graph, probability, or capacity content; keyword scan: 0 capacity-related hits.
- Continuum PDE global regularity has no implication for finite-dimensional graph capacity: no `⊠` product, no graph homomorphism, no discrete invariant.
- It does not supply a “smoothness/energy method” theorem for graph optimization and no calibration data.
- It does not imply any statistical-mechanics model for `C7^n` (no Gibbs measure, partition function, or independence polynomial).
- Its “global” statement is about all finite times for a PDE, not about an n→∞ limit.

**Prior audit link(s).**
- No dedicated F362 audit found; only the crosswalk row: [L25](../c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md#L25). A repo-wide grep for “Vlasov” returns only that crosswalk. No prior test on record.

**Possible mechanism transfer.**
- None with an actual formal correspondence. Weak analogy only: energy methods / transport equations / global regularity could motivate a Lyapunov or entropy functional argument for a discrete Markov flow on `C7^n`; but entropy/SDPI/heat-flow directions are already extensively explored and closed (see `WALL_AUTOPSY` rows), and no new object is supplied.
- Vlasov–Maxwell is a mean-field limit of many-particle dynamics; if a mean-field/cavity analogy is wanted, OAI-221 is a far more direct source.
- Treat as wild-card only; no seat should be allocated unless a concrete correspondence appears.

**Kill test.**
- Try to define a map from `C7^{⊠n}` objects (independent sets / probability measures on codes) to solutions of the Vlasov–Maxwell system or to a functional in its proof. If no such map after one pass, kill. Keyword scan finds no graph/capacity statement to apply.
- A claimed entropy/energy transfer must pass calibration C5 / G27 / C7 and cannot reuse already-closed entropy/SDPI families without a new inequality; if it reproduces a prior entropy bound, kill by prior-art.

**Sign / direction.** None. **Related cards:** OAI-221 (cavity / mean-field), OAI-271.

---

## 3. Liaison recommendations for Wave 1

1. **No family in this list is a direct C7 result.** The crosswalk verdict is correct: all ten are mechanism sources. Treat every card as UNVERIFIED until a seat builds an explicit transfer theorem plus calibration.
2. **One urgent adjudication:** reconcile crosswalk F1 (“379 Escape B/C live”) with the Stage 41 `CS41-Cross-All-s` / `CS41-All-s-PR` seals (all R1 crossing sums + all ⊠-sound partition rank at ≥ ℋ_f(C7)=3.5, conditional on S34 T2.1/T2.2(1)). If Stage 41 holds, the live 379 residue is border-subrank `Q̃<pr̃`, non-crossing-sum `F_S(T)`, the border/catalytic items not covered by that formalization, and Escape C graph-limit points.
3. **Highest-value non-379 lever:** OAI-221 (finite-depth hierarchical trial laws / cavity interpolation) is the only family aligned with an explicitly flagged never-executed route (F4; Stage 28/29/38 history checks). OAI-126 and OAI-095 are useful warning/barrier components but not engines; OAI-380 is a convex-subproblem tool only.
4. **Least promising:** OAI-102 and OAI-117 (no transfer), OAI-271, OAI-287, OAI-362 (weak analogies / no formal correspondence).
5. **Transfer-card standard (do not skip):** a seat using any of these must state (i) exact theorem with hypotheses and constants; (ii) structural correspondence (objects / invariant / sign); (iii) the resulting C7 inequality; (iv) C5, G27, vacuity/MH-1, prior-art results; (v) kill test. No analogy-only cards; no claim ledger entry until the quartet passes.
6. **Citation discipline:** cite `OAI-<family>` with status `EXTERNAL-UNVERIFIED` and this file’s path. Never upgrade an OAI claim to PROVED/NUMERICAL C7 fact without a fresh independent verification by the Verification Lead.

### 3.1 Cross-card links (for the cross-reference graph)

| From | To | Relation |
|---|---|---|
| OAI-102 | OAI-117 | sibling complexity/inapproximability landscape; both no direct C7 bound |
| OAI-117 | OAI-126 | SDP integrality gaps vs exact-lift lower bounds; do not conflate |
| OAI-126 | OAI-095 | both are SDP-lift boundary warnings; neither is a C7 engine |
| OAI-380 | OAI-095, OAI-126 | convex-LP/QP tool vs convex/hyperbolic and SDP-lift obstacles |
| OAI-221 | OAI-271, OAI-287 | statistical mechanics / free probability cluster; F4 |
| OAI-271 | OAI-221, OAI-287 | same cross-pollination cluster, low confidence |
| OAI-287 | OAI-221, OAI-271 | same cluster; prior free-prob attempts all negative |
| OAI-362 | OAI-221 | only mean-field analogy; no formal correspondence |
| OAI-379 | — | stand-alone main frontier; links only to repo audits (gen1, cycle16, stage34, stage41) |

### 3.2 One-screen what-to-do-from-here

- **Start with:** §1.1 adjudication; if Stage 41 seal stands, issue a corrected Escape B list before any 379 seat starts. Then: OAI-221 transfer scan (class check first), using OAI-126/095 only as pre-screens.
- **Do not start:** OAI-102 / OAI-117 as C7 engines; no new pure-wire-network or crossing-sum 379 attempt; no matrix-cone S^N hyperbolicity re-test; no perfect-matching PSD-rank theorem as a C7 bound.
- **If a seat proposes an OAI-derived claim:** require (i) explicit theorem/hypotheses, (ii) formal bridge, (iii) numeric evaluation on C5 and G27, (iv) kill test above. Otherwise return the card for repair.

---

## 4. Coverage checklist

All ten cards contain the required fields: family number; claim; exact link; what it does NOT imply for C7; prior audit link (or explicit “none found”); possible mechanism transfer; kill test; plus external-status marker.

| Card | Family | Claim | Exact links | Not imply for C7 | Prior audit | Mech. transfer | Kill test | UNVERIFIED marker |
|---|---|---|---|---|---|---|---|---|
| OAI-379 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| OAI-102 | ✓ | ✓ | ✓ | ✓ | ✓ (none found) | ✓ | ✓ | ✓ |
| OAI-117 | ✓ | ✓ | ✓ | ✓ | ✓ (none found) | ✓ | ✓ | ✓ |
| OAI-126 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| OAI-095 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| OAI-380 | ✓ | ✓ | ✓ | ✓ | ✓ (none found) | ✓ | ✓ | ✓ |
| OAI-221 | ✓ | ✓ | ✓ | ✓ | ✓ (adjacent) | ✓ | ✓ | ✓ |
| OAI-271 | ✓ | ✓ | ✓ | ✓ | ✓ (adjacent only) | ✓ | ✓ | ✓ |
| OAI-287 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| OAI-362 | ✓ | ✓ | ✓ | ✓ | ✓ (none found) | ✓ | ✓ | ✓ |

---

*Prepared 2026-12-17 by p0-oai for shared task-3. Only this file was written; no commit. All external claims are unverified. Card IDs: `OAI-379`, `OAI-102`, `OAI-117`, `OAI-126`, `OAI-095`, `OAI-380`, `OAI-221`, `OAI-271`, `OAI-287`, `OAI-362`.*
