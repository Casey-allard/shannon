# W1-SPEC — SPECTRAL GRAPH THEORY AND MATRIX ANALYSIS — WAVE 1 SEAT MEMO

**Seat:** W1-SPEC · **Shared task:** task-8 · **Timeline task:** w1-spec · **Tree:** tree-bba8c42c2ad1a828
**Date:** 2026-12-17 · **Write scope:** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_SPEC.md only · **No commit**
**Status:** Wave-1 reconnaissance. No corridor move; no new all-n bound claimed. Conjectures are labelled CONJECTURE.

**Fixed corridor (never moved):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954.

| claim | frontier | status | one-line |
|---|---|---|---|
| **W1-SPEC-01** | F2 | CONJECTURE | inertia-constrained Schur-complement / low-rank-negative certificate for the 49-variable n=2 G2 copositive gate |
| **W1-SPEC-02** | F6 (AMENDMENT_1; LC) | CONJECTURE (identity PROVED) | bordered-pencil inertia form of the all-n LC budget; equivalent to LC |
| **W1-SPEC-03** | F1 (Face I) | REFUTED as candidate point; **Theorem A PROVED** | Schatten-p fitting family collapses to F_p=|V| for p≥1; no new spectral point |
| **W1-SPEC-TC-1** | F6 (LC) | CONJECTURE | bordered-pencil inertia (|T|,1,0) for every KKT minimiser, all n, s∈[u₁,.60] |
| **W1-SPEC-A** | — | PROVED (Theorem A) | Schatten-p fitting phase transition: F_p(G)=|V(G)| for every graph and every p≥1 |

**Bottom line for the lead.** The spectral/matrix catalog is an inventory, not a classification (W4/W19). After archive search I found (i) no new multiplicative matrix functional that survives calibration — the natural Schatten-p extension collapses for p≥1 by a short exact proof; (ii) two *proof-object* mechanisms that are new as matrix objects but equivalent in truth value to existing open targets (G2, LC), each with a finite kill test; (iii) one exact, self-contained no-go theorem (Theorem A) and one concrete finite theorem candidate (TC-1). No status is upgraded; no fixed-level SDP was run on this host (numpy only).

---

## 0. Reading receipt

### 0.1 Primary documents read (file lines)

- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:1-39 · AMENDMENT_1.md:1-27 · CROSSREF_PROTOCOL.md:1-235 · WAVE1_SEAT_BRIEFS.md:1-52,58-196 (seat row 93-98) · claim_ledger.seed.jsonl:1-38 · HISTORICAL_BASELINE_V2.md:1-381 (§0-§2, category blocks B, E, G, H, I, J) · memory/WORKING_STATE.md:1-60.
- research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:1-183 · BEST_BET.md:1-24 · C1_N2_CERTIFICATE.md:1-49 · G2_BRANCH_VALIDITY_2026-12-17.md:1-36.
- research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:1-45 · PHASE5_SYNTHESIS.md:1-33 · phase5/lc-proof/README.md:1-129.
- research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/LEAD_SUMMARY.md:1-27 · spectral_synth/README.md:1-160.
- research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_shared.md:20-109 · r6_branchB.md:300-387.
- research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/cycle29_banach.md:1-49 · cycle23/algebra/cycle23_algebra.md:80-137 · cycle15/packing/cycle15_packing.md:1-30.
- research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:160-201 · stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md:195-236 · stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:405-449 · stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md:115-176.
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md: targeted greps only (spectral/matrix/theta lines).

### 0.2 Archive-search receipt (queries and top hits)

Run on the rebuilt memory/ARCHIVE_INDEX.sqlite FTS5 index (92,406 chunks; read-only sqlite helper; exact query strings recorded; diagnostics only, not a ban). The production script scripts/archive_search.py hardcodes /home/callard/shannon and returned nothing/being-rebuilt on this macOS host; the Lead rebuilt the index. No repo file other than this memo was written by W1-SPEC.

| query string | top hits (path:line) | what it settled |
|---|---|---|
| inertia fitting matrix positive eigenvalues | stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md:206-215; socratic_step14_triad/track3_nonlinear_dual/strike3a_krein_schur_and_c7_inertia.py:1-23; operation_c7_crash/phase0/proof-architect2/README.md:28-37 | fixed-matrix inertia already done; not fitting-matrix optimisation |
| positive inertia fitting | c7_new_math/cycle29/banach/cycle29_banach.md:25-36; cycle23/algebra/cycle23_algebra.md:100-107; r6_shared.md:23-38 | π₊ already defined, G1/G3 FAIL — kills naive positive-inertia family |
| tensor inertia rate rank | r6_shared.md:23-38; r6_branchB.md:346-377 | signature not multiplicative; asymptotic inertia rate = rank |
| signature hybrid fitting | r6_shared.md:43-45; r6_branchB.md:188-222 | handle-sign dichotomy; all signed-orbit reps ≥ min(θ,minrk) |
| Schatten quasi-norm fitting matrix bound | c7_new_math/cycle15/packing/cycle15_packing.md:1-30; cycle15/coder/probe_subset_haemers_and_blowup.py:1-60 | Schatten-p fitting only 0<p≤1; F₁=|V| |
| graph-limit spectral points | upper_attack_v6/gen1/spectrum/gen1_phase_d.md:171-175; stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md:127-174 | Escape C unexplored; circular-graph d_Δ machinery exists |
| spectral gap uniform gap | c7_discovery_lab/WALL_AUTOPSY.md:98; phase5/lc-proof/README.md:49-52; operation_c7_crash/phase5/lc-proof/README.md | no uniform gap (λmax<1=.9886; λmin=.0025) |
| low-rank negative Schur complement | operation_c7_crash/phase5/... G2_BRANCH_VALIDITY.md:35; phase4/phase5 syntheses | natural Schur block eigmin −2.116 (not PSD) |
| positive semidefinite minimum rank orthogonal representation | c7_discovery_lab/seats/field-algebraic-geometry.md:78-103; cycle15... | PSD fitting ≡ complex Haemers (prior) |
| theta minimum spectral norm diagonal perturbation adjacency | socratic_step18_c7_head_to_head/track2_global_dual/TRACK2_REPORT.md:34-56; cycle23/coder/probe_terwilliger3pt_and_vrana_spectrum.py:513-556 | theta-dual forms collapse to θ |
| spectral consistency LP pinned values fractional clique cover | stage38_full_frontier_attack/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT.md:202-217; spectral_synth/README.md:101 | spectral-consistency LP over fraction graphs only reproduces lower bounds — closed |
| non-backtracking matrix Ihara zeta bound independent set | c7_new_math/cycle30/packing/cycle30_packing.md:22-23; cycle30/critic/critic_packing.md:24-26 | Ihara/Bartholdi zeta lane closed |
| Hadamard power hierarchy coherent configuration Delsarte | stage27...; cycle1/banach/cycle1_banach.md:67-77 | entrywise powers prior (Schur–Hadamard asymmetry) |
| asymptotic spectrum distance de Boer Buys Zuiddam | stage34...:127-174; cycle15/packing/cycle15_packing.md:31-49; socratic_step21_breakthrough/lit_scout/README.md:56-71 | d_Δ + circular graph tools; no new point |

### 0.3 Local compute actually run

- Host: macOS workspace; python3 with numpy 2.5.4 only (no scipy/sympy/cvxpy). CPU only, no GPU.
- Ran: `python3 -B /tmp/w1spec_probe.py` from the workspace root (script embedded in §6; output pasted there).
- Reproduced the n=1 LC table of research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:105-107 to 5 decimals and the spectral identity to 2e−16; verified the n=1 bordered-pencil inertia (4,1,0) at s=u₁,.56,.58,.60; verified F_p(C7)=7 for p=1,1.5,2,4.
- No repo file other than this memo was created or modified; no commit.

---

## 1. Seat-level screening arithmetic (the W32.3 gate for any candidate Φ)

Facts used: Θ_lo = 3.2588407547461085 (audited C23 checkpoint, C7-HIST-002), ϑ = 3.3176672073940954; θ(C̄₇)=7/θ=2.109916264174742; √5=2.23606797749979. If Φ∈Δ(𝒢) is multiplicative with Φ(C₅)=√5 and Φ(C₇)<θ then Φ(C̄₇)∈(7/Φ(C₇), √5] and Φ(C₇)Φ(C̄₇)≥7 (W32.3, C7-HIST-007; B05/B06). A G1-tight candidate must report the tuple (Φ(C₅),Φ(C₇),Φ(C̄₇),Φ(G₂₇)); G27 must be ≤7; a candidate that returns 9 there is blind.

| x = Φ(C₇) | y_min = 7/x | y_max (G1-tight, c=√5) | window width |
|---:|---:|---:|---:|
| 3.258840754746 (Θ_lo) | 2.148003087 | 2.236067977 | 0.088064891 |
| 3.270 | 2.140672783 | 2.236067977 | 0.095395195 |
| 3.300 | 2.121212121 | 2.236067977 | 0.114855856 |
| 3.310 | 2.114803625 | 2.236067977 | 0.121264352 |
| 3.317667207394 (θ) | 2.109916264 | 2.236067977 | 0.126151713 |

**No claim here enters the window.** The record already says every *named* known point has x≥θ (spectral_synth/README.md:41) and no mixture of known points enters the window (README.md:45). W19/W4 state that this is an inventory, not a classification (WALL_AUTOPSY.md:109,16). Any candidate produced by this seat is therefore screened against this table first.

**W32.3 consequences recorded from the Step-21 screen (quoted at their status).** If c=√5 (G1-tight), a window point needs the sign triple Δ(7/3)>0, Δ(5/2)=0, Δ(3)=0, Δ(7/2)<0 of g_φ(r)=φ(K̄_r). This is arithmetic, not a construction.

---

## 2. Mechanism cards (Evidence-Card form, CROSSREF_PROTOCOL §5)

### W1-SPEC-01 — Inertia-constrained Schur-complement certificate for the n=2 G2 copositive gate

- **Claim ID / frontier / categories:** W1-SPEC-01 · **F2** · B (spectral/matrix analysis) + E (convex/SOS/SDP). **Type:** certificate-design mechanism. **Status: CONJECTURE** (the existence of the rank-r certificate is not proved; G2 itself is open, C7-HIST-019-adjacent).
- **Shared formal structure imported from another field (SDP duality + numerical linear algebra / Schur complements; Sylvester inertia).** Exact 4-part correspondence, not analogy:
  - **OBJECT** → the 49×49 copositive slack `C_s = W_s^{⊗2} − m₂^{cand}(s) J₄₉`, W_s=I₇+sA(C₇), and the degree-8 Parrilo/SOS level-2 dual pseudo-moment `Y₂*(s)`.
  - **POSITIVITY SIGN** → cone membership: `C_s` copositive on ℝ⁴⁹₊ versus `C_s` in the level-2 SOS/DNN cone; the invariant is λ_min of the Schur complement / the inertia (n₊,n₋,n₀) of the augmented dual matrix. Success sign: dual value rises from .093122280 to m₂^{cand}(s)=.093257070 at s=.60.
  - **COMPLEXITY** → 49 variables; K2 dual .093122280 vs candidate .093257070, gap 1.35e−4 (PHASE4:14-18); added correction has rank r≤6; no SDP was run here.
  - **ARGUMENT SHAPE** → block Schur complement with an inertia-constrained low-rank negative/copotitive correction: if a PSD block is bordered by a low-rank indefinite copositive block, its Schur complement determines the sign; a pseudo-moment obstruction can be repaired only on a low-dimensional "negative" subspace without producing a measure.
- **Statement (quantifiers).** For every s∈[555/1000, 3/5] there exist r≤6, a symmetric 49×49 matrix E_s of rank ≤r, and an element S_s of the degree-8 Parrilo/SOS cone K2 such that `C_s = S_s + E_s` with E_s copositive on ℝ⁴⁹₊ and sign-constrained on its r-dimensional support; equivalently the dual of the augmented K2 + rank-r cone attains `m₂^{cand}(s)`. (r=0 is exactly K2; K2 fails, so r≥1 is required.) The statement is a CONJECTURE; the r-threshold is a parameter to be computed, not an assumption.
- **Invariant / sign.** gap(s) := m₂^{cand}(s) − K2*(s) ≥ 1.35e−4 at s=.60; target sign gap→0; certificate invariant = PSD order of the Schur complement (or inertia (n₊,n₋,n₀) of the augmented dual).
- **Why new after nearest prior.** Nearest priors: K2 stopped at dual .093122280 (PHASE4:16-18); the *natural* support/outside Schur complement of Q_SS was already tried and has eigmin −2.116 (not PSD, G2_BRANCH_VALIDITY:35); the corrected row convention of K2 is in PHASE4 §1 (a swap is a known trap); W1-CONIC-01 is the adjacent F2 claim. Not previously done: a rank-r inertia-constrained repair of the dual pseudo-moment / low-rank-negative copositive block. **Assumption broken:** "the only useful Schur split is the natural support/outside split, and any improvement must be a higher-degree SOS."
- **Falsifiable consequence.** For some s, every augmented rank-r (r≤6) dual stays below .093257070−1e−7, or an explicit primal p below the candidate is found. The existence claim predicts gap(0.60)>0 would shrink monotonically with r and vanish at an explicit small r.
- **Kill test.** (KT-SPEC-02 below) (i) compute Y₂*(.60) and its negative/zero eigenspace; if for every rank-≤6 spectral correction the optimized dual value ≤ .093122280+1e−7 → kill this certificate shape. (ii) any p∈Δ₄₉ with `pᵀW_{.60}^{⊗2}p < .093257070−1e−8` kills the recorded candidate branch (G2 fails). (iii) any p with value < .09319576 makes P1 unconditionally false at .60 (PHASE5:8). Cost: one 49×49 degree-8 SDP + rank-r solves, hours CPU (the K2 SCS runs were 741-836 s; PHASE4:18).
- **Path to Θ.** G2 ⇒ (C1_N2_CERTIFICATE:38) the exact n=2 C1 positivity on the recorded rational two-phase branch becomes unconditional; with all-n LC (C7-HIST-019, CONJECTURE) and the SP floor (open) → Θ<θ via (P3). **A finite gate only:** by itself it does not move the corridor.
- **Assumption ledger.**

| # | assumption | status / evidence | would break if |
|---|---|---|---|
| A1 | s∈[u₁,3/5], u₁=1/(2cos(π/7))≈.5549581321; W_s≻0 for s>u₁ | PROVED linear algebra | s out of window |
| A2 | recorded n=2 candidate branch is a KKT point and branch validity is exact on [.555,l]∪[h,.60], l=0.5635461759667167, h=0.5635461759667169 | PROVED/NUMERICAL (G2_BRANCH_VALIDITY:14-29); [u₁,.555] and transition bookkeeping residual | endpoint/transition statement false |
| A3 | m₂^{cand}(s) is the global minimum on the branch (this IS G2) | OPEN (CONJECTURE) | any primal p below candidate |
| A4 | K2 dual .093122280 is a valid dual-feasible bound (dual block eig −3.2e−13, λ_ineq≥−6.4e−22) | NUMERICAL (PHASE4:16) | dual feasibility error |
| A5 | an inertia-constrained rank-r Schur certificate exists for some r≤6 | CONJECTURE (this card) | kill test (i) |
| A6 | all-n LC (C7-HIST-019) and SP floor | CONJECTURE / OPEN | LC counterexample, SP failure |
| A7 | the exact n=2 C1 Sturm certificate is conditional on G2 | CONDITIONAL (C1_N2_CERTIFICATE:38) | G2 killed |

- **Historical backlinks (≥3; exact path:line + exact substring quote; target status as recorded).**
  1. research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:16 — "K2* ≤ .09312228" — NUMERICAL — extends (the bound to repair).
  2. research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:18 — "the K2 dual pseudo-moment is the exact obstruction (not a realizable measure)." — NUMERICAL — extends.
  3. research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:42 — "n=2 global optimality remains OPEN; K2 fails by 1.35e−4." — NUMERICAL — requires (open gate).
  4. research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:35 — "Q_SS Schur complement on outside has eigmin −2.116 → not PSD." — NUMERICAL — extends (the obstruction answered).
  5. research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38 — "global optimality of this n=2 branch is still open" — CONDITIONAL — requires.
  6. research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:17 — "K2 removes ~73% of the K1 gap and still stops short." — NUMERICAL — extends.
  7. research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:31 — "Exact reduced inequality still Φ_n=2⟨u,(K|_T)^{-1}u⟩−(Var−E)≥0 ⇔ LC" — PROVED — requires (target chain).
- **Cross-seat links (two-way accepted; CRO register).** CITE-CONIC-SPEC-01 → **W1-CONIC-01** (accepted); CITE-IT-SPEC-02 → **W1-IT-03** (accepted); CITE-TCS-SPEC-01 → **W1-TCS-02** (accepted). Three distinct seats.
- **Calibration quartet.** C5: N/A — a C7-specific finite n=2 KKT gate, not an all-n bound engine; no claim about Θ(C₅). G27: N/A — same. vac: N/A (not a multiplicative functional); the null is K2's own non-realizable pseudo-moment. prior: PASS (queries above; nearest priors quoted).
- **dup_check (author draft; independent reviewer PENDING — author cannot declare novelty).** queries: "low-rank negative Schur complement", "G2 global optimality n=2 recorded branch", "CS41-G27-Inertia", "signature hybrid fitting". hits: G2_BRANCH_VALIDITY:35 (natural Schur fails); PHASE4:16-18 (K2); socratic_step19_blackboard/r6_branchB.md:188-222 (signature hybrid). object_key: "49x49 copositive slack | SOS+DNN vs copositive | 49 var, level-2 K2 gap 1.35e-4 | Schur complement + inertia-constrained low-rank correction". nearest_prior: K2 (PHASE4), natural Schur (G2BV:35), W1-CONIC-01. verdict: author EXTENDS; reviewer = CRO-assigned.

---

### W1-SPEC-02 — Bordered-pencil inertia form of the all-n LC budget (electrical-network/Dirichlet reading)

- **Claim ID / frontier / categories:** W1-SPEC-02 · **F6 (AMENDMENT_1-restored LC; adjacent F4)** · B + D. **Type:** structural equivalence / proof object. **Status: CONJECTURE** (its truth value is LC, C7-HIST-019); the identity and the equivalence are PROVED.
- **Shared formal structure imported from another field (electrical network theory: Dirichlet principle, effective resistance, grounded Laplacian; Schur complements).**
  - **OBJECT** → the p-reversible response chain K (K_xy=p_y W_xy/m), the source u=h−E (h(x)=E_q[a|X=x]), the grounded space T={f∈ℝ^S: Σ p_x f_x=0}, and the bordered pencil `B_n(s)=[[K|_T, u],[uᵀ, (Var_q(a)−E_q[a])/2]]` of size |S|+1.
  - **POSITIVITY SIGN** → inertia count: B_n(s) has signature (|T|,1,0) ⇔ uᵀK_T⁻¹u ≥ (Var−E)/2 ⇔ Φ_n=2uᵀK_T⁻¹u−(Var−E) ≥ 0 ⇔ LC. The Schur complement's sign is −sgn(Φ_n).
  - **COMPLEXITY** → one (|S|+1)×(|S|+1) matrix per KKT branch: |S|=5 (n=1), 20/21 (n=2), 66 (n=3 33-code), etc.; no uniform spectral gap (λmax<1=.9886, λmin=.0025 at n=2,s=.60); c_j² supported on a few eigenvalues (.0391,.1454,.8671,1³ at .60).
  - **ARGUMENT SHAPE** → Dirichlet principle (minimise energy uᵀf−½fᵀKf), Loewner monotonicity of effective resistance, Schur complement identity; equivalent to proving a lower bound on an effective resistance.
- **Statement (quantifiers).** For every n≥1, every s∈[u₁,3/5], and every KKT minimiser p of m_n(s), with q, a, h, E, Var and K as in lc-proof §1: the symmetric matrix `B_n(s)` has inertia (|T|,1,0) on T=1^⊥ (equivalently its Schur complement c−uᵀK_T⁻¹u = −Φ_n/2 ≤0). **Equivalently** 2 Var_p(h)+E_q[a] ≥ Var_q(a) at every KKT point (L1, C7-HIST-019); no new inequality is claimed.
- **Invariant / sign.** The invariant is the inertia (n₊, n₋) of the bordered pencil (equivalently the sign of c−uᵀK_T⁻¹u). Since K_T ≻0, the pencil has exactly one negative eigenvalue at a KKT point (n=1 verified: inertia (4,1,0), λ_min −.111620, −.112771, −.117319, −.121832 at s=u₁,.56,.58,.60). If λ_min(B)=0 then Φ_n=0 (LC tight); if λ_min(B)>0 then Φ_n<0 (LC violation).
- **Why new after nearest prior.** Nearest priors: the exact spectral identity and the C_m hierarchy are PROVED in lc-proof:25-47; the scalar inequality L1/L1′ is C7-HIST-019. What is new is the *matrix object* B_n(s) and its inertia/effective-resistance reading; this is a proof-object proposal, not a new truth. **Assumption broken:** "the scalar identity plus the absence of a uniform gap leaves no matrix object to which Schur/Loewner/monotonicity theory can be applied." (The WALL_AUTOPSY SG row says no spectral gap exists; we do not claim one.)
- **Falsifiable consequence.** At every recorded KKT point the pencil should have inertia (|T|,1,0); the n=1 enumeration of all 127 supports gives the three local KKT branches at .56,.58,.60 with the tabulated λ_min. Any KKT point with λ_min(B)≤0 refutes LC.
- **Kill test.** (KT-SPEC-01 below) Run the self-contained n=1 script (§6). If the inertia is not (4,1,0), or the spectral-identity residual exceeds 1e−12, or the re-computed E, Var−E, Vh, Θ, C1, Φ differs from lc-proof:105-107 beyond 1e−3 → the bordered-pencil equivalence is wrong (kill W1-SPEC-02). Any verified KKT point with Φ_n≤0 kills the LC target C7-HIST-019. Cost: <1 s CPU.
- **Path to Θ.** LC for all n plus the SP entropy floor ⇒ Θ<θ by (P3) (PHASE5:15; BEST_BET:10-12). This card supplies only the proof object for the missing sign lemma; no corridor move.
- **Assumption ledger.**

| # | assumption | status / evidence | would break if |
|---|---|---|---|
| A1 | p is a KKT minimiser: (W p)_x=m on S, ≥m off S | PROVED by KKT | KKT point not minimiser |
| A2 | K is p-reversible, row sums 1 on S; K|_T ≻0 | PROVED (K reversible); NUMERICAL λmin(K_T)>0 (n=1: .01126 at .60; n=2: .0025) | zero eigenvalue |
| A3 | Φ_n=2⟨u,K⁻¹u⟩−(Var−E) | PROVED (lc-proof:25) | algebra error |
| A4 | LC ⇔ Φ_n≥0 for all n,s (C7-HIST-019) | CONJECTURE | counterexample |
| A5 | u∈T and c=(Var−E)/2; inertia identity c−uᵀK_T⁻¹u=−Φ_n/2 | PROVED Schur complement | algebra error |
| A6 | n=1 support enumeration is exhaustive (127 supports) | NUMERICAL, this memo §6 | missed support |
| A7 | all-n SP floor | OPEN | SP fails |
- **Historical backlinks (exact path:line + quote; status recorded).**
  1. research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:25 — "Φ_n=2⟨u,K^{-1}u⟩−(Var−E)" — PROVED — extends.
  2. research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:25 — "Θ_n=2Vh−(Var−E)" — PROVED — extends.
  3. research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:52 — "A spectral-gap bound cannot be used: the largest eigenvalue <1 is .9886, and λ_min=.0025." — NUMERICAL — extends.
  4. research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:52 — "the response ⟨u,K^{-1}u⟩=.6645 is dominated by ONE small eigenvalue (.0391)" — NUMERICAL — extends.
  5. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:123 — "The exact spectral identity does not give a sign." — PROVED/NUMERICAL — requires.
  6. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:98 — "But K has NO uniform gap (λmax<1=.9886 at .60; λmin=.0025)" — NUMERICAL — extends.
  7. research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:11 — "Spectral hierarchy: Φ_n = Θ_n + 2Σ_j c_j²(1/λ_j−1) ≥ C_m" — PROVED/NUMERICAL — extends.
  8. research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:12 — "There is no uniform spectral gap (λmax<1 = .9886); the Dirichlet form is the one route that does not ask for one." — CONJECTURE context — extends.
  9. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:98 — "LC spectral identity Φₙ=Θₙ+2Σcⱼ²(1/λⱼ−1) is [P]." — PROVED — extends.
  10. research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:31 — "Exact reduced inequality still Φ_n=2⟨u,(K|_T)^{-1}u⟩−(Var−E)≥0 ⇔ LC" — PROVED — extends.
- **Cross-seat links.** CITE-IT-SPEC-01 → **W1-IT-01** (accepted, W1-IT's reversible-response-chain card); CITE-STAT-SPEC-01 → **W1-STAT-01** (accepted; pressure-curvature thermodynamic second-law reading of the same LC budget); CITE-GAME-SPEC-02 → **W1-GAME-01** (accepted; potential-game/KKT duality for G2, CE/CCE LP duals collapse to −m at s=3/5). Three distinct seats accepted.
- **Calibration quartet.** C5: N/A — C7-specific all-n KKT inequality; no general bound. G27: N/A — same. vac: PASS — the product/uniform ansatz is NOT the n=1 minimiser at s=.60 (support (0,2,4,5,6), non-uniform); Φ₁=.305≠0, so the identity is not a tautology and a trivial witness fails the KKT hypothesis. prior: PASS.
- **dup_check (author draft; independent reviewer PENDING).** queries: "spectral gap uniform gap", "LC Phi_n Theta_n C1 Dirichlet", "spectral consistency LP pinned values fractional clique cover". hits: lc-proof:25,32; WALL_AUTOPSY:98,123; C7-HIST-019. object_key: "bordered response pencil B_n(s) | inertia (|T|,1,0) ⇔ Φ_n≥0 | O(|S|) matrix | Schur complement / Dirichlet principle". nearest_prior: lc-proof S1/S2 (scalar identity), C7-HIST-019. verdict: author EXTENDS (proof object only; truth value same as LC); reviewer = CRO-assigned.

---

### W1-SPEC-03 — Schatten-p fitting family: exact p≥1 collapse (Theorem A) and the failed new-point probe

- **Claim ID / frontier / categories:** W1-SPEC-03 · **F1 (Face I)** · B + C (matrix norms/rank functionals). **Type:** no-go + calibration. **Status:** **REFUTED as a candidate new multiplicative point; Theorem A is PROVED.**
- **Shared formal structure imported from another field (convex geometry of unitarily invariant norms: symmetric gauge functions, majorization, power means).**
  - **OBJECT** → fitting matrices M∈ℂ^{V×V}, M_xx=1, M_xy=0 for x≁y; their singular values σ_i(M); the Schatten quasi-norm functional F_p(G)=inf_M ‖M‖_{S_p}^p (Cycle 15's family).
  - **POSITIVITY SIGN** → lower bound ∑σ_i^p ≥ |V| for p≥1 (sign F_p−|V|≥0); no upper bound below θ is obtained.
  - **COMPLEXITY** → closed-form on 7×7 circulant / dense spectra; p=1 threshold; no SDP.
  - **ARGUMENT SHAPE** → principal-submatrix singular-value interlacing from an independent set (σ_k(M)≥1 ⇒ ∑σ^p≥α), trace identity Tr M=|V|, power-mean monotonicity; the p≥1 collapse is one line: (1/n)Σσ_i^p)^{1/p} ≥ (1/n)Σσ_i ≥ |Tr M|/n = 1.
- **Statement (quantifiers).**
  - **Theorem A (PROVED, submitted for independent verification).** For every finite graph G, every p≥1 and every field (ℂ allowed), with F_p(G)=inf{‖M‖_{S_p}^p : M_xx=1, M_xy=0 ∀x≁y}: **F_p(G)=|V(G)|**. Proof. For any fitting M, Tr M=|V|, so ‖M‖_*=∑σ_i≥|Tr M|=|V|. By the power-mean inequality for p≥1, (|V|⁻¹∑σ_i^p)^{1/p} ≥ |V|⁻¹∑σ_i ≥1, hence ‖M‖_{S_p}^p ≥ |V|. M=I_{|V|} is fitting and attains |V|. ∎
  - **Corollary (new-point probe killed).** For p≥1 the family gives only the trivial bound |V|; for 0<p<1 the record values are F_{.5}(C₇)=5.2428, F_{.1}(C₇)=4.2153, F_{.5}(C₅)=3.8287, F_{.5}(C̄₇)=4.4664 (Cycle 15 table, lines 21-23): all ≥θ(C₇) and none in the W32.3 window. Therefore the Schatten-p fitting family contains no new multiplicative matrix functional below θ.
  - **Remark (what was actually proposed as the new functional).** Extend Cycle 15's F_p from 0<p≤1 to all p≥1 and test whether any p gives F_p(C₇)<θ. The answer is no, by Theorem A; report the kill. (For p<1 the bound Θ(G)≤F_p(G) and the tabulated values are Cycle 15 NUMERICAL.)
- **Invariant / sign.** The sign invariant is F_p(G)−|V|≥0 (p≥1), with equality at M=I; the sharp phase transition is at p=1 (where F_1=|V| was already known, Cycle 15:14-15). For p<1 the record's minimisers have rank 4 on C₇ (p=.1,.25,.5,.75) and F_p values 4.2153, 4.5749, 5.2428, 6.0454, all >θ; p→0 tends to the complex minrank 4>θ.
- **Why new after nearest prior.** Nearest prior: Cycle 15 Theorem P15-1 defines F_p for 0<p≤1, proves soundness F_p≥α and ⊠-submultiplicativity, and the p=1 collapse F_1=|V| (cycle15:11-15). This card extends the collapse to **all p≥1** (new parameter range; not stated in the record) and closes the Schatten family as a source of spectral points. **Assumption broken:** the implicit restriction to p≤1 / "nonlinear quasi-norms are the only interesting branch" — Theorem A shows the p>1 branch is strictly trivial. This is a small extension, not a deep novelty; claimed only as PROVED.
- **Falsifiable consequence.** For p=1.5,2,4 the minimum over circulant fitting matrices I+aA(C₇) equals 7.000000 (computed, §6); any p>1 and any graph would give F_p=|V| exactly. A counterexample would be a fitting matrix with ‖M‖_{S_p}^p<|V| for some p>1 (impossible by the proof).
- **Kill test.** The theorem is the kill: if a numeric minimisation for p≥1 produced F_p<|V|, the power-mean step or the trace identity would be wrong (re-check Tr M=Σ M_xx=|V|). For the *candidate* spectral point, the kill is that F_p(C₇)≥θ for every p tested and proved ≥|V|=7 at p≥1. Cost: <1 s.
- **Path to Θ.** None directly: this card removes a candidate family and supplies the exact W32.3 window arithmetic that any future candidate must pass. It supports W19/W4 (the catalog is an inventory, not a classification) and the Escape C constraint (gen1_phase_d:172) without claiming a new point.
- **Assumption ledger.**

| # | assumption | status / evidence | would break if |
|---|---|---|---|
| A1 | fitting definition M_xx=1, M_xy=0 for x≁y (Cycle15:9) | PROVED definition | definition differs |
| A2 | F_p(G)=inf_M ‖M‖_{S_p}^p over complex matrices | PROVED definition | — |
| A3 | singular-value interlacing: σ_k(M)≥σ_k(M[I])=1 for k≤|I| | PROVED | interlacing false |
| A4 | power-mean monotonicity for p≥1 | PROVED | p<1 (not used) |
| A5 | F_p(G⊠H)≤F_p(G)F_p(H) via Kronecker (Cycle15:13) | PROVED | multiplicativity fails |
| A6 | Cycle 15 p<1 table values | NUMERICAL, cited as recorded | recompute error |
| A7 | W32.3 window adopted as the admissibility filter | PROVED baseline C7-HIST-007 | window hypothesis fails |
- **Historical backlinks (exact path:line + quote; status recorded).**
  1. research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:14 — "Exact $p = 1$ Collapse" — PROVED — extends.
  2. research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:12 — "for ALL $p > 0$" — PROVED — extends.
  3. research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:22 — "5.2428" — NUMERICAL — extends (C7 p=.5 value).
  4. research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:15 — "$\operatorname{Tr}(M) = |V|$" — PROVED — extends.
  5. research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:13 — "$\Theta(G) \le F_p(G)$ unconditionally" — PROVED — extends.
  6. research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:41 — "Every known point has x ≥ ϑ." — NUMERICAL — extends.
  7. research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:45 — "so no interpolation of known points enters the window." — PROVED — extends.
  8. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:109 — "Every spectral point f∈Δ(𝒢) has f(C₇)≥θ." — inventory — extends.
  9. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:16 — "A1 is explicitly only about *the known list*" — PROVED — extends.
  10. research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_shared.md:26 — "inertia n_±(M) is sound per letter but NOT ⊠-submultiplicative" — PROVED — extends.
  11. research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/cycle29_banach.md:28 — "Cauchy interlacing forces $\pi_+(G) \ge \alpha(G)$" — PROVED — extends.
  12. research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md:210 — "asymptotic inertia rate $= \mathbf{7.000}$" — PROVED — extends.
  13. research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:172 — "completely untouched by Theorems 1–9" — PROVED — extends (Escape C scope).
  14. research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/LEAD_SUMMARY.md:10 — "all members ≥ϑ, cannot enter the window" — PROVED — extends.
- **Cross-seat links (all accepted, distinct seats).** CITE-TENSOR-SPEC-01 → **W1-TENSOR-02**; CITE-TENSOR-SPEC-02 → **W1-TENSOR-01**; CITE-OPALG-SPEC-01 → **W1-OPALG-01**; CITE-GEOM-SPEC-03 → **W1-GEOM-03**; CITE-GEOM-SPEC-01 → **W1-GEOM-01**; CITE-SPEC-NUM-01 → **W1-NUM-02**; CITE-SPEC-REP-01 → **W1-REP-02**; CITE-WILD-SPEC-1 → **W1-WILD-03**; CITE-LOGIC-SPEC-01 → **W1-LOGIC-03**; CITE-GAME-SPEC-01 → **W1-GAME-02**. Eight distinct seats (TENSOR, OPALG, GEOM, NUM, REP, WILD, LOGIC, GAME).
- **Calibration quartet.** C5: **PASS** — F_p(C₅)=5≥√5 for p≥1 (Theorem A); F_{.5}(C₅)=3.8287≥√5 (Cycle 15); no Θ(C₅)<√5 claim. G27: **FAIL as a candidate bound** — F_p(G₂₇)=27≥9=ϑ(G₂₇) (Theorem A: F_p=|V|), so the family is blind to the genuine G27 gap; this is the recorded kill of the family as a new spectral point, not a soundness failure of Theorem A. vac: **PASS** — the trivial fitting matrix M=I attains; uniform/identity is exactly the null that the theorem exposes; non-vacuous signed statement (F_p−|V|=0). prior: **PASS**.
- **dup_check (author draft; independent reviewer PENDING).** queries: "Schatten quasi-norm fitting matrix bound", "inertia fitting matrix positive eigenvalues", "spectral gap uniform gap". hits: cycle15:7-25 (0<p≤1; p=1 collapse); cycle29:28; r6_shared:26; S30:210. object_key: "fitting-matrix Schatten-p family | F_p≥α, F_p submultiplicative | closed-form | interlacing + power mean". nearest_prior: Cycle 15 Theroem P15-1 (p≤1). verdict: author EXTENDS; reviewer = CRO-assigned.

---

## 3. Concrete theorem candidate

### W1-SPEC-TC-1 — Bordered-pencil inertia form of the all-n response–Dirichlet LC budget

**Status: CONJECTURE** (equivalent to C7-HIST-019; identity PROVED). **Quantifiers:** for all n≥1, all s∈[u₁,3/5], all KKT minimisers p of m_n(s) (W=W_s^{⊗n}, q(x,y)=p_x p_y W_xy/m, a=d_H, h(x)=E_q[a|X=x], E=E_q[a], Var=Var_q(a), u=h−E, K_xy=p_yW_xy/m, T=1^⊥⊂ℝ^S): let K_T be K restricted to T (p-orthonormal frame), c=(Var−E)/2. Then

`B_n(s) = [[K_T, u_T],[u_Tᵀ, c]] has inertia (|T|,1,0), i.e. its Schur complement c − u_TᵀK_T⁻¹u_T = −Φ_n/2 ≤ 0.`

**Hypotheses.** (H1) p is a KKT minimiser of m_n(s); (H2) K is p-reversible and K_T≻0; (H3) the exact identity Φ_n=2⟨u,K⁻¹u⟩−(Var−E) (PROVED, lc-proof:25); (H4) u∈T.

**Proof-obligation DAG.** (i) K_T≻0 on T (reversibility + spectral gap; PROVED in the tested range, numerical). (ii) Schur complement identity: for block [[A,b],[bᵀ,c]] with A≻0, inertia = inertia(A)+inertia(c−bᵀA⁻¹b); so the pencil has inertia (|T|,1,0) iff c−uᵀK_T⁻¹u<0. (iii) Compute c−uᵀK_T⁻¹u=(Var−E)/2−uᵀK⁻¹u=−Φ_n/2 by (H3). (iv) LC ⇔ Φ_n≥0. **Missing lemma:** the sign bound uᵀK_T⁻¹u ≥ (Var−E)/2 (equivalently the L1′/C_m hierarchy or the CS criterion 2Vh²≥(Var−E)Kuu of lc-proof:97). **Dependencies:** C7-HIST-019 (CONJECTURE), D04/D05, and the all-n SP floor (open). **What would settle it:** a proof of L1′ or any C_m≥0 for all n.

**Finite support already computed (NUMERICAL, this memo §6).** At n=1 all 127 supports were enumerated; the global KKT minimiser is non-uniform (support (0,2,4,5,6) at s=.60); inertia(B₁)=(4,1,0) at s=u₁,.56,.58,.60 with λ_min=−.111620,−.112771,−.117319,−.121832; the spectral-identity residual is ≤2.2e−16; the table reproduces lc-proof:105-107 to the printed digits.

**Second (proved) theorem submitted for independent verification — Theorem A** (same as W1-SPEC-03): for every finite graph and every p≥1, F_p(G)=|V(G)|. Proof in §2 W1-SPEC-03. It is exact, self-contained, and needs no dependency.

---

## 4. Pre-registered kill tests

### KT-SPEC-01 — n=1 bordered-pencil reproduction (kills W1-SPEC-02 iff it fails)

- **Exact command:** `python3 -B /tmp/w1spec_probe.py` (script in §6; run from the workspace root; numpy only; ~0.2 s).
- **Inputs:** C₇ adjacency, s∈{0.5549581321, 0.56, 0.58, 0.60}; all nonempty subsets S⊆{0..6} (127).
- **Expected output (computed here):** (i) min support sizes/values; (ii) E, Var−E, Vh, Θ, C1, Φ at s=.56,.58,.60 equal lc-proof:105-107: .56 → E .23379, Var−E −.05466, Vh .05355, Θ .16176, C1 .20045, Φ .27134; .58 → .23217, −.05390, .05511, .16413, .20586, .28770; .60 → .22996, −.05288, .05653, .16595, .21082, .30504; (iii) inertia(B)=(4,1,0), λ_min −.112771, −.117319, −.121832; (iv) identity residual ≤2.2e−16.
- **Pass threshold:** all quantities within 1e−4 of the record and inertia exactly (4,1,0) for all four s; identity residual <1e−12. **Fail threshold:** any mismatch beyond 1e−4, or inertia ≠(4,1,0), or identity residual >1e−12 → kills the bordered-pencil equivalence (W1-SPEC-02).
- **What else it kills:** a verified KKT point with λ_min(B)≤0 would kill LC (C7-HIST-019); none found.
- **Cost:** <1 s CPU; no solver.

### KT-SPEC-02 — G2 rank-r Schur certificate (kills W1-SPEC-01's shape iff it fails)

- **Exact test:** at s=.60 build the corrected K2 dual pseudo-moment Y₂* from the recorded rows (PHASE4 §1 row convention); compute its negative/zero eigenspace; solve the augmented dual with a rank-r correction E for r=1..6 and compare the optimal value with .093257070. **Pass:** some r≤6 reaches ≥.093257070−1e−8. **Fail/kill:** for all r≤6 the optimized value ≤.093122280+1e−7 → kill the rank-r Schur shape. **Independent kill of the branch:** any p∈Δ₄₉ with `pᵀW_{.60}^{⊗2}p < .093257070−1e−8` (and < .09319576 makes P1 unconditionally false, PHASE5:8).
- **Cost:** one 49×49 degree-8 SOS SDP plus ≤6 rank-r solves; reference K2 SCS cost 741-836 s (PHASE4:18), so hours CPU; no GPU; no arbitrary cap. Needed inputs are the corrected K2 row data (PHASE4 §1) and a PSD solver not installed on this host (CLARABEL/SCS unavailable here; the Verification Lead must rerun).

### KT-SPEC-03 — Schatten-p collapse (already run; kills W1-SPEC-03 as a candidate point)

- Same script §6 blocks 3: for C₇, min over a of ‖I+aA‖_{S_p}^p = 7.000000 for p=1,1.5,2,4. **Pass:** equals 7 to 1e−9. **Fail:** any value <7 would refute Theorem A's proof step. Cost <1 s.
- **Kill statement:** because F_p(C₇)≥|V|=7>θ=3.3177 for every p≥1, and Cycle 15's 0<p<1 values are 4.2153-7 (all >θ), the Schatten-p family cannot yield a new multiplicative point in the W32.3 window. Record the family as killed.

---

## 5. Small reproducible computation path (self-contained, numpy-only)

**Command:** `python3 -B /tmp/w1spec_probe.py` (the exact file used here; copy the block to that path and run from the workspace root). **Inputs:** none external (C₇ adjacency built in code; constants from C7-HIST-002/005). **Artifact:** this section and the stdout below. **Expected output (actual run):**

`@
W32.3 window: x, 7/x, sqrt5, width
  3.258840754746 2.148003087 2.236067977 0.088064891
  3.270000000000 2.140672783 2.236067977 0.095395195
  3.300000000000 2.121212121 2.236067977 0.114855856
  3.310000000000 2.114803625 2.236067977 0.121264352
theta(C7bar)=7/theta=2.109916264175
n=1 LC: s support m E Var-E Vh Theta C1 Phi inertia eigmin ident
  0.554958 (0, 1, 2, 4, 6) 0.30141661 0.23411 -0.05481 0.05314 0.16108 0.19901 0.26736 (4,1,0) -0.111620 -1.11e-16
  0.560000 (0, 2, 3, 4, 5) 0.30205506 0.23379 -0.05466 0.05355 0.16176 0.20045 0.27134 (4,1,0) -0.112771 -1.11e-16
  0.580000 (0, 2, 4, 5, 6) 0.30453521 0.23217 -0.05390 0.05511 0.16413 0.20586 0.28770 (4,1,0) -0.117319 -1.11e-16
  0.600000 (0, 2, 4, 5, 6) 0.30693069 0.22996 -0.05288 0.05653 0.16595 0.21082 0.30504 (4,1,0) -0.121832 -2.22e-16
C7 Schatten p=1.0: min over a of ||I+aA||_Sp^p = 7.000000 (|V|=7)
C7 Schatten p=1.5: min over a of ||I+aA||_Sp^p = 7.000000 (|V|=7)
C7 Schatten p=2.0: min over a of ||I+aA||_Sp^p = 7.000000 (|V|=7)
C7 Schatten p=4.0: min over a of ||I+aA||_Sp^p = 7.000000 (|V|=7)
`@

**Script (verbatim):**

`@python
import numpy as np, itertools, math

# ---------- 1. W32.3 window arithmetic (G1-tight c=sqrt5) ----------
th = 3.3176672073940954; lo = 3.2588407547461085; s5 = math.sqrt(5)
print('W32.3 window: x, 7/x, sqrt5, width')
for x in [lo, 3.27, 3.30, 3.31]:
    print('  %.12f %.9f %.9f %.9f' % (x, 7/x, s5, s5 - 7/x))
print('theta(C7bar)=7/theta=%.12f' % (7/th))

# ---------- 2. n=1 LC: exact support enumeration, bordered pencil ----------
n = 7
A = np.zeros((n, n))
for i in range(n):
    A[i, (i+1) % n] = A[i, (i-1) % n] = 1.0
def best_n1(s):
    W = np.eye(n) + s * A
    best = None
    for k in range(1, n+1):
        for S in itertools.combinations(range(n), k):
            Ws = W[np.ix_(S, S)]
            try:
                v = np.linalg.solve(Ws, np.ones(k))
            except np.linalg.LinAlgError:
                continue
            if v.sum() <= 0: continue
            pS = v / v.sum()
            if pS.min() < 1e-12: continue
            p = np.zeros(n); p[list(S)] = pS
            m = p @ W @ p
            if all((W @ p)[j] >= m - 1e-10 for j in range(n) if j not in S):
                if best is None or m < best[0]: best = (m, S, pS)
    return W, best
def stats(s):
    W, (m, S, p) = best_n1(s)
    S = list(S); Ws = W[np.ix_(S, S)]; As = A[np.ix_(S, S)]
    q = np.outer(p, p) * Ws / m
    h = (q * As).sum(1) / p
    E = p @ h; Vh = p @ (h*h) - E*E; Var = E - E*E
    r = As - h[:, None] - h[None, :] + E
    Vqr = (q * r * r).sum()
    K = Ws * p[None, :] / m
    u = h - E
    sp = np.sqrt(p); K2 = sp[:, None] * K / sp[None, :]
    assert np.abs(K2 - K2.T).max() < 1e-10
    yone = sp / np.linalg.norm(sp)
    Q = []
    for e in np.eye(len(S)):
        w = e - yone * (yone @ e)
        for qq in Q: w = w - qq * (qq @ w)
        if np.linalg.norm(w) > 1e-9: Q.append(w / np.linalg.norm(w))
    Q = np.array(Q).T
    KT = Q.T @ K2 @ Q; uy = Q.T @ (sp * u)
    c = (Var - E) / 2
    B = np.block([[KT, uy[:, None]], [uy[None, :], np.array([[c]])]])
    ev = np.linalg.eigvalsh(B)
    w, V = np.linalg.eigh(KT); cj = uy @ V
    uKinv = u @ (p * (np.linalg.pinv(K) @ u))
    Phi = 2 * uKinv - (Var - E); Theta = 2 * Vh - (Var - E); C1 = 2 * Vh + E - Vqr
    ident = Theta + 2 * np.sum(cj**2 * (1/w - 1)) - Phi
    return dict(m=m, S=tuple(S), E=E, VE=Var-E, Vh=Vh, Vqr=Vqr, Theta=Theta, C1=C1, Phi=Phi,
                ev=ev, ident=ident)
print('n=1 LC: s support m E Var-E Vh Theta C1 Phi inertia eigmin ident')
for s in [0.5549581321, 0.56, 0.58, 0.60]:
    d = stats(s); ev = d['ev']
    print('  %.6f %s %.8f %.5f %.5f %.5f %.5f %.5f %.5f (%d,%d,%d) %.6f %.2e' % (
          s, d['S'], d['m'], d['E'], d['VE'], d['Vh'], d['Theta'], d['C1'], d['Phi'],
          (ev > 1e-9).sum(), (ev < -1e-9).sum(), (np.abs(ev) <= 1e-9).sum(), ev.min(), d['ident']))

# ---------- 3. Schatten-p fitting sanity: F_p(G)=|V| for p>=1 ----------
lam = np.array([2*np.cos(2*np.pi*k/7) for k in range(7)])
for p in [1.0, 1.5, 2.0, 4.0]:
    vals = (np.abs(1 + np.linspace(-2, 2, 20001)[:, None] * lam[None, :]) ** p).sum(1)
    print('C7 Schatten p=%.1f: min over a of ||I+aA||_Sp^p = %.6f (|V|=7)' % (p, vals.min()))
`@

**Notes on the compute path.** (i) The script restricts the Schatten test to the real circulant ansatz I+aA; the *proof* of Theorem A is general and does not use the ansatz. (ii) The n=1 enumeration uses float solves; the 5-decimal match with the recorded table plus the 2e−16 identity residual is the check; a rational re-run by an independent verifier would upgrade it. (iii) Reproduce from a clean workspace: only numpy needed; no network; no repo file changes.

---

## 6. Historical backlink master index (all quotes verified against the file line)

- [01] research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:16 — quote: "K2* ≤ .09312228" — status: NUMERICAL — relation: extends
- [01] research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:18 — quote: "the K2 dual pseudo-moment is the exact obstruction (not a realizable measure)." — status: NUMERICAL — relation: extends
- [01] research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:42 — quote: "n=2 global optimality remains OPEN; K2 fails by 1.35e−4." — status: NUMERICAL — relation: requires
- [01] research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:35 — quote: "Q_SS Schur complement on outside has eigmin −2.116 → not PSD." — status: NUMERICAL — relation: extends
- [01] research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38 — quote: "global optimality of this n=2 branch is still open" — status: CONDITIONAL — relation: requires
- [01] research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:17 — quote: "K2 removes ~73% of the K1 gap and still stops short." — status: NUMERICAL — relation: extends
- [01] research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:31 — quote: "Exact reduced inequality still Φ_n=2⟨u,(K|_T)^{-1}u⟩−(Var−E)≥0 ⇔ LC" — status: PROVED — relation: requires
- [02] research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:25 — quote: "Φ_n=2⟨u,K^{-1}u⟩−(Var−E)" — status: PROVED — relation: extends
- [02] research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:25 — quote: "Θ_n=2Vh−(Var−E)" — status: PROVED — relation: extends
- [02] research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:52 — quote: "A spectral-gap bound cannot be used: the largest eigenvalue <1 is .9886, and λ_min=.0025." — status: NUMERICAL — relation: extends
- [02] research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:52 — quote: "the response ⟨u,K^{-1}u⟩=.6645 is dominated by ONE small eigenvalue (.0391)" — status: NUMERICAL — relation: extends
- [02] research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:123 — quote: "The exact spectral identity does not give a sign." — status: PROVED/NUMERICAL — relation: requires
- [02] research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:98 — quote: "But K has NO uniform gap (λmax<1=.9886 at .60; λmin=.0025)" — status: NUMERICAL — relation: extends
- [02] research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:11 — quote: "Spectral hierarchy: Φ_n = Θ_n + 2Σ_j c_j²(1/λ_j−1) ≥ C_m" — status: PROVED/NUMERICAL — relation: extends
- [02] research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:12 — quote: "There is no uniform spectral gap (λmax<1 = .9886); the Dirichlet form is the one route that does not ask for one." — status: CONJECTURE context — relation: extends
- [02] research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:98 — quote: "LC spectral identity Φₙ=Θₙ+2Σcⱼ²(1/λⱼ−1) is [P]." — status: PROVED — relation: extends
- [03] research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:14 — quote: "Exact $p = 1$ Collapse" — status: PROVED — relation: extends
- [03] research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:12 — quote: "for ALL $p > 0$" — status: PROVED — relation: extends
- [03] research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:22 — quote: "5.2428" — status: NUMERICAL — relation: extends
- [03] research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:15 — quote: "$\operatorname{Tr}(M) = |V|$" — status: PROVED — relation: extends
- [03] research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md:13 — quote: "$\Theta(G) \le F_p(G)$ unconditionally" — status: PROVED — relation: extends
- [03] research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:41 — quote: "Every known point has x ≥ ϑ." — status: NUMERICAL — relation: extends
- [03] research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:45 — quote: "so no interpolation of known points enters the window." — status: PROVED — relation: extends
- [03] research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:109 — quote: "Every spectral point f∈Δ(𝒢) has f(C₇)≥θ." — status: inventory — relation: extends
- [03] research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:16 — quote: "A1 is explicitly only about *the known list*" — status: PROVED — relation: extends
- [03] research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_shared.md:26 — quote: "inertia n_±(M) is sound per letter but NOT ⊠-submultiplicative" — status: PROVED — relation: extends
- [03] research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/cycle29_banach.md:28 — quote: "Cauchy interlacing forces $\pi_+(G) \ge \alpha(G)$" — status: PROVED — relation: extends
- [03] research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md:210 — quote: "asymptotic inertia rate $= \mathbf{7.000}$" — status: PROVED — relation: extends
- [03] research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:172 — quote: "completely untouched by Theorems 1–9" — status: PROVED — relation: extends
- [03] research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/LEAD_SUMMARY.md:10 — quote: "all members ≥ϑ, cannot enter the window" — status: PROVED — relation: extends

(All locators are relative to the repository root.)

---

## 7. Cross-seat links register (two-way, reply state recorded by message)

| cite_id | my claim | target claim | seat | relation | reply state |
|---|---|---|---|---|---|
| CITE-IT-SPEC-01 | W1-SPEC-02 | W1-IT-01 | W1-IT | extends | **accepted** (both ways; W1-IT message 1) |
| CITE-IT-SPEC-02 | W1-SPEC-01 | W1-IT-03 | W1-IT | requires | **accepted** (both ways; W1-IT message 2) |
| CITE-CONIC-SPEC-01 | W1-SPEC-01 | W1-CONIC-01 | W1-CONIC | extends | **accepted** (both ways) |
| CITE-TCS-SPEC-01 | W1-SPEC-01 | W1-TCS-02 | W1-TCS | requires | **accepted** (both ways) |
| CITE-TENSOR-SPEC-01 | W1-SPEC-03 | W1-TENSOR-02 | W1-TENSOR | calibrates | **accepted** (both ways) |
| CITE-TENSOR-SPEC-02 | W1-SPEC-03 | W1-TENSOR-01 | W1-TENSOR | calibrates | **accepted** (both ways) |
| CITE-OPALG-SPEC-01 | W1-SPEC-03 | W1-OPALG-01 | W1-OPALG | calibrates | **accepted** (both ways) |
| CITE-GEOM-SPEC-03 | W1-SPEC-03 | W1-GEOM-03 | W1-GEOM | calibrates | **accepted** (both ways) |
| CITE-GEOM-SPEC-01 | W1-SPEC-03 | W1-GEOM-01 | W1-GEOM | extends | **accepted** (both ways) |
| CITE-SPEC-NUM-01 | W1-SPEC-03 | W1-NUM-02 | W1-NUM | calibrates | **accepted** (both ways) |
| CITE-STAT-SPEC-01 | W1-SPEC-02 | W1-STAT-01 | W1-STAT | equivalent-to / extends | **accepted** (both ways; W1-STAT message) |
| CITE-SPEC-REP-01 | W1-SPEC-03 | W1-REP-02 | W1-REP | calibrates | **accepted** (both ways) |
| CITE-WILD-SPEC-1 | W1-SPEC-03 | W1-WILD-03 | W1-WILD | calibrates | **accepted** (both ways) |
| CITE-LOGIC-SPEC-01 | W1-SPEC-03 | W1-LOGIC-03 | W1-LOGIC | calibrates | **accepted** (both ways) |
| CITE-GAME-SPEC-01 | W1-SPEC-03 | W1-GAME-02 | W1-GAME | calibrates | **accepted** (both ways) |
| CITE-GAME-SPEC-02 | W1-SPEC-02 | W1-GAME-01 | W1-GAME | requires / extends | **accepted** (both ways) |

**Distinct-seat coverage.** W1-SPEC-01 has 3 accepted seats (CONIC, IT, TCS). W1-SPEC-03 has 8 accepted seats (TENSOR, OPALG, GEOM, NUM, REP, WILD, LOGIC, GAME). W1-SPEC-02 has 3 accepted seats (IT, STAT, GAME). All three cards meet the per-card ≥2 cross-seat minimum; **the lead's file-level requirement (≥2 cross-seat links) is met 16× (12 distinct seats overall). No link is pending.**

---

## 8. Calibration quartet summary

| claim | C5 | G27 | vac | prior |
|---|---|---|---|---|
| W1-SPEC-01 | N/A: C7-specific finite n=2 gate, not an all-n bound engine | N/A: same | N/A: not a multiplicative functional; the null is K2's non-realizable pseudo-moment | PASS: queries + 7 exact backlinks; nearest priors addressed |
| W1-SPEC-02 | N/A: C7-specific all-n KKT inequality, no general bound claimed | N/A: same | PASS: n=1 minimiser non-uniform (support (0,2,4,5,6)); Φ₁=.305≠0; trivial/product witness fails | PASS |
| W1-SPEC-03 | PASS: F_p(C₅)=5≥√5 for p≥1; F_{.5}(C₅)=3.8287≥√5; no Θ(C₅)<√5 claim | FAIL as candidate bound: F_p(G₂₇)=27≥9=ϑ; recorded kill of the family, not of Theorem A | PASS: M=I attains; signed equality F_p−|V|≥0 non-tautological | PASS |

---

## 9. Unresolved / next steps (no arbitrary limits)

1. **W1-SPEC-01 (G2):** only needs a PSD solver and the corrected K2 row data to run KT-SPEC-02. No solver on this macOS host; the Verification Lead (CLARABEL/SCS on wick) should farm it. If the rank-r shape fails for all r≤6, record the killed certificate shape and move to the Conic seat's alternatives.
2. **W1-SPEC-02 (LC):** the missing lemma is L1′ / any C_m≥0 for all n (lc-proof:96-99); the bordered pencil is the matrix object to attack with Loewner monotonicity or effective-resistance inequalities. Three distinct-seat links accepted (W1-IT-01, W1-STAT-01, W1-GAME-01).
3. **W1-SPEC-03 (catalog):** the Schatten family is closed for all p; the only documented live spectral avenue is Escape C (graph-limit spectral points, gen1_phase_d:171-175; W1-TENSOR-02) and the weighted-pentagon type-LP (S1, spectral_synth README §3 S1). No new multiplicative point survives calibration here.
4. **CRO note.** All quotes above were machine-verified as exact substrings of the named source line. Author dup-check verdicts are drafts; independent duplicate review and the CRO admission decision are still required. No self-verification or self-novelty is claimed. Nothing in this memo moves the corridor.

---

*End of W1-SPEC.md. Prepared under task-8 (w1-spec); no commit; write scope respected.*
