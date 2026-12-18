# WAVE 1 CROSS-POLLINATION — RANKED CHIMERA CARDS

**Seat:** W1-CHIMERA (delegated as `w1-chimera`) · **shared task:** task-21 · **timeline:** tree-bba8c42c2ad1a828 / w1-crosspoll · **date:** 2026-12-17
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_CHIMERAS.md` only; no other file edited; **no commit**.
**Inputs read:** all 14 `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_*.md` in full before drafting (COMB, CONIC, GAME, GEOM, IT, LOGIC, NUM, OPALG, REP, SPEC, STAT, TCS, TENSOR, WILD), plus CHARTER, AMENDMENT_1, CROSSREF_PROTOCOL, WAVE1_SEAT_BRIEFS, the Phase-0 plan/CROSSWALK extracts defining Chimera Cards, and the claim ledger seed.
**Truth anchor (unchanged):** `3.258840066218353 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; audited d=700 lower checkpoint `3.2588407547461085`. Both Theta<vartheta and Theta=vartheta are open.
**Hard rule used throughout:** no card below is an admitted claim. Statuses are copied at their recorded level; new statements are marked CONJECTURE / CONDITIONAL / NUMERICAL / derived-PROVED as appropriate. No self-verification or self-novelty is claimed. All anchors are **accepted two-way cross-seat links as recorded in both endpoint memos**. Pending, declined, and one-sided links are excluded.

---

## 0. BOTTOM LINE

This memo produces **12 ranked Chimera Cards**. Ranking is by expected leverage on the only recorded route to a strict corridor move (the best-bet chain G2 -> C1(2) unconditional -> all-n C1/LC -> SP -> Theta<vartheta) first, then by whether a card tests a live all-n frontier (F1/F3/F5/F6), then by cheap falsifiability. Novelty alone does not set rank.

| rank | id | one-line card | primary seats | path_to_theta status |
|---:|---|---|---|---|
| 1 | CH-01 | Hybrid active-face / inertia / interval certificate for the n=2 G2 gate | CONIC, SPEC, TCS, GAME | finite G2 gate only, then the best-bet chain |
| 2 | CH-02 | Double-symmetry Gamma3: sign-parity blocks x D7 wr S2 Wedderburn blocks | CONIC, REP, GEOM | G2 gate; sparse SDP may make K3 feasible |
| 3 | CH-03 | Thermodynamic–Dirichlet domination: C1 >= E_q[a]/n for n>=2 | IT, STAT, GAME, SPEC | all-n C1/LC route if true |
| 4 | CH-04 | Soundness-first circular spectral transfer: kill g_lambda before CEL | TENSOR, GAME, SPEC | could give Theta<vartheta if a sound lambda exists |
| 5 | CH-05 | Stable type-limit = three-point harmonic rate: beta3 = L3 | GEOM, REP, COMB | If beta3<theta then Theta<theta; otherwise closes the route |
| 6 | CH-06 | Rate-gated holographic MMI x 33-code orbit spectroscopy (new 1016-orbit result) | WILD, IT, COMB, STAT | mostly a kill: all maximal 33-codes have MMI<0 |
| 7 | CH-07 | Below-Haemers defect dichotomy: border-subrank x char-7 socle/Loewy | TENSOR, NUM, REP | finite W11 target; all-n char-7 rate missing |
| 8 | CH-08 | Quantitative boundary-degree barrier: Polya at G2 x Boolean NS restriction | TCS, LOGIC | no corridor move; exact proof-system theorem |
| 9 | CH-09 | Free-cumulant <-> pinning root-measure dictionary | OPALG, STAT, IT | no current corridor move; exact reformulation |
| 10 | CH-10 | The 3.5 ceiling common core: rank-Crofton x Schatten-p x volume | TENSOR, SPEC, WILD, OPALG | no direct move; closes/identifies local-certificate routes |
| 11 | CH-11 | K-flat arithmetic: Fourier-support defect x Hasse norms x Fekete | COMB, NUM, GEOM | speculative LP; Theta link not established |
| 12 | CH-12 | G2 no-go envelope: certificate classes already excluded at s=3/5 | GAME, TCS, CONIC, SPEC, LOGIC | no bound; force active-face methods |

**No corridor movement is claimed.** The only cards with a clearly written strict-route implication are CH-01/CH-02 (through G2), CH-03 (all-n C1), CH-04 (a new spectral point), CH-05 (type-limit) and CH-07/CH-11 conditionally; every implication has named open premises.

---

## 1. READ AUDIT, LINK AUDIT, AND METHOD

### 1.1 Inputs read (all 14 W1 files)

| file | seat | 3-card map (IDs) |
|---|---|---|
| W1_COMB.md | W1-COMB | 01 Q-Psi d=13 boundary; 02 4-point triangle LP; 03 weighted R0 defect / K-flat |
| W1_CONIC.md | W1-CONIC | 01 KKT face-Schur G2; 02 Gamma3 parity blocks; 03 type-symmetric story |
| W1_GAME.md | W1-GAME | 01 CE/CCE LP collapse for G2; 02 unsound theta interpolation; 03 replica-symmetric overlap |
| W1_GEOM.md | W1-GEOM | 01 3-point harmonic recoupling; 02 Brunn-Minkowski windows; 03 Fourier spherical LP |
| W1_IT.md | W1-IT | 01 response-Dirichlet C1; 02 nonlinear SDPI; 03 Lambda-Shearer defect |
| W1_LOGIC.md | W1-LOGIC | 01 Boolean NS degree barrier; 02 proof-obligation DAG; 03 2-point functor collapse |
| W1_NUM.md | W1-NUM | 01 Hasse-norm D_HN; 02 char-7 Frobenius-socle; 03 D_pc/L_pc |
| W1_OPALG.md | W1-OPALG | 01 theta-body domination; 02 tracial rigidity; 03 free-cumulant/Ursell transform |
| W1_REP.md | W1-REP | 01 Gamma3 Wedderburn blocks; 02 modular p=7 Loewy/Jordan; 03 type-limit SDP |
| W1_SPEC.md | W1-SPEC | 01 inertia Schur G2; 02 bordered-pencil LC; 03 Schatten-p collapse |
| W1_STAT.md | W1-STAT | 01 pressure curvature; 02 pinning free energy; 03 Newton/Lee-Yang no-go |
| W1_TCS.md | W1-TCS | 01 Polya boundary no-go; 02 interval KKT B&B; 03 odd-cycle closure |
| W1_TENSOR.md | W1-TENSOR | 01 crossing-wire SWAP rank-Crofton; 02 Escape C circular transfer; 03 border-subrank |
| W1_WILD.md | W1-WILD | 01 holographic MMI; 02 causal comparability; 03 geodesic volume ceiling |

### 1.2 Link audit

- Parsing all 14 files: **86 unique CITE-ID tokens; 80 appear in both endpoint memos** (mutual message-level acceptance; CRO has not yet recorded a crossref_graph.jsonl in this workspace, so no claim here asserts graph admission).
- Excluded as anchors: `CITE-GEOM-01` (STAT proposal, mirror pending), `CITE-REP-SPEC-02` (optional offered only on the SPEC side), `CITE-TENSOR-IT-01` (declined by IT), `CITE-WILD-GEOM-2`, `CITE-WILD-IT-2` (declined by GEOM/IT; WILD says so explicitly), and dangling token fragments.
- Declined links are recorded in the endpoint memos: W1-TCS declined any TENSOR link; W1-IT declined CITE-TENSOR-IT-01 and CITE-WILD-IT-2/3; W1-GEOM declined CITE-WILD-GEOM-2/3; these are not used here.
- Every card below lists the two-way accepted cite_id(s) that anchor it. When a three-seat fusion is advertised across two hops, both hops are named and both are accepted (e.g. CH-05 via COMB-02).

### 1.3 Ranking and evidence discipline

A card is admitted to this synthesis only if it has (i) at least one accepted anchor path, (ii) a named invariant and sign, (iii) a new statement with exact quantifiers or a clearly bounded finite scope, (iv) a cheapest kill test, and (v) an explicit path_to_theta or an explicit statement that there is none. Analogy-only candidates appear only in Section 3 (rejected). A small number of cheap synthesis-run tests are reported in the cards; these are labelled NUMERICAL and are not independent verifications.

---

## 2. RANKED CHIMERA CARDS

### RANK 1 — CH-01: Active-face x inertia x interval: a hybrid finite certificate for the G2 gate

**Seats / source cards:** W1-CONIC-01 (KKT face-Schur stratification), W1-SPEC-01 (rank-r inertia-constrained Schur certificate), W1-TCS-02 (rational KKT interval branch-and-bound), with W1-GAME-01 and W1-TCS-01 as exclusion controls. **Frontier:** F2. **Type:** certificate architecture / conditional finite theorem.

**Accepted-link anchors (two-way, reply_state accepted):**
- `CITE-CONIC-SPEC-01`: W1-CONIC-01 <-> W1-SPEC-01 (extends).
- `CITE-TCS-CONIC-02`: W1-TCS-02 <-> W1-CONIC-01 (extends).
- `CITE-TCS-SPEC-01`: W1-TCS-02 <-> W1-SPEC-01 (extends).
- `CITE-CONIC-GAME-01`: W1-CONIC-01 <-> W1-GAME-01 (extends).
- `CITE-TCS-GAME-01`: W1-TCS-02 <-> W1-GAME-01 (extends).
- `CITE-TCS-CONIC-01`: W1-TCS-01 <-> W1-CONIC-01 (extends; Polya boundary calibrates the same G2 form).

**Formal shared structure.**
- OBJECT: the 49-variable copositive slack `A_s = W_s^{⊗2} − m_cand(s) J_49` at `s∈[u1,3/5]`, its KKT support S (S21 on [u1,s*], S20 on [s*,3/5]), and the KKT semialgebraic cell `K_s = {(s,p): p∈Δ49, (W_s^{⊗2}p)_{S}=m_cand(s), (W_s^{⊗2}p)_{T}≥m_cand(s)}`.
- POSITIVITY SIGN: (a) `x_T^T Q_I x_T ≥ 0` on the feasible cone `R_I` for every nonempty face I⊆S (CONIC-01); (b) interval lower bound of `p^T W_s^{⊗2}p−m_cand(s)` / sign of LDL pivots and KKT slacks (TCS-02); (c) inertia of the augmented dual block / dual gap `m_cand(s)−K2^*(s)>0` (SPEC-01).
- COMPLEXITY: at most `2^{20}−1=1,048,575` faces of 29-variable quadratic tests; `≤6` low-rank correction directions; rational interval boxes in 49 probability variables + s.
- ARGUMENT SHAPE: exact active-set elimination by proper-principal PD blocks + Schur/Kron complement + Haynsworth inertia; interval branch tree; rank-r spectral correction; all produce a common three-valued leaf label.

**Transferred invariant.** For every certified leaf, the signed certificate vector is:
`inertia(x_T^T Q_I x_T on R_I), (on-support residual, off-support min slack, min tangent LDL pivot), (dual gap, sign of rank-r Schur complement)`.
The shared invariant is the **signed leaf partition** of the same KKT cell: a finite partition such that every cell gets an exact nonnegative/decisive sign from at least one of the three mechanisms.

**New statement (CH-01 candidate, CONDITIONAL).** For `s∈[u1,3/5]`, let `G2`: `W_s^{⊗2}−m_cand(s)J_49∈COP_49`, and suppose `H1: A_s p_s≥0, p_s^T A_s p_s=0; H2: A_{S,S}⪰0, ker A_{S,S}=span(p_s)` at the recorded branch. Then there is a finite rational partition `{B_j}` of the KKT cell `K_s` such that each box `B_j` carries a valid certificate of at least one of three types: (F) a face-Schur certificate as in TC-CONIC-1; (I) a rank-r inertia certificate `C_s=S_s+E_s` with `r≤6` and `S_s` in the degree-8 Parrilo/SOS cone; (N) an interval-Newton/KKT contraction leaf with strictly positive tangent LDL pivots. Conversely, any such full covering certificate proves G2 (no unproved numerical decision inside the tree). The exact s=3/5 leaf TCS-02 is the seed of such a tree; the CONDITIONAL content is that a finite covering exists.
**Quantifier warning:** this is not a new claim that all three mechanisms individually succeed; CONIC-01 already recorded that global copositivity of sampled `Q_I` fails (20 negative eigenvalues on 20 singleton + 8 random multi-active faces), and SPEC-01 is a CONJECTURE. The new content is the **disjunctive finite-certificate calculus** and its common invariant.

**Do-not-rebreak assumptions / known dead subroutes.**
- Do NOT assume the natural pseudoinverse Schur complement `A_{T,T}−A_{T,S}A_{S,S}^{+}A_{S,T}` is PSD: eigmin `−2.1157553`, 19 negative eigenvalues; A_s itself has 20 negative eigenvalues (min `−0.1785578`).
- Do NOT replace active-face conditions by global copositivity of each `Q_I` (sampled faces fail).
- Do NOT try the correlated-equilibrium/CCE LP as a G2 certificate: W1-GAME-01 PROVED it collapses to `−m=−0.09325707016762994` (CE=CCE=−m) and is vacuous for copositivity.
- Do NOT try Polya/Handelman nonnegative-coefficient certificates at m_cand: W1-TCS-01 PROVED no degree r works (boundary zero p*; degree-8 coefficient `−445050014976/1534511<0`).
- Do NOT assume symmetry averaging is lossless for the nonconvex QP (A31 is false for mixed-LM; only convex SDP averaging is safe).

**Kill test (pre-registered, cheapest first).**
- **KT-CH-01a (run by sources):** load the recorded S20 leaf at s=3/5: residual `0`, min off-support slack `51358/7672555`, min tangent LDL pivot `1651237276/5361238125` — all exact; any nonzero residual / nonpositive slack or pivot kills the TCS leaf and this card's seed.
- **KT-CH-01b:** use CONIC-01's probe plus 100 Dirichlet x_T samples: min `h(x_T)=0.0114468653>0` (seed 7), main seed-2 QP `0.011632499184` vs line-branch `0.631103371216` (gap `.619470872`). Any x_T with `h(x_T)<−1e−9` is a feasible point with negative copositivity value: kills G2 and CH-01.
- **KT-CH-01c (not run):** run the rank-r augmented dual for r=1..6 at s=3/5; if for all r≤6 the dual stays ≤ `.093122280+1e−7`, kill the SPEC-01 inertia branch (not G2 truth); if one reaches `.093257070−1e−8`, that branch is live. Cost: hours CPU, no GPU. Failure of all three branches on a common box kills the hybrid-certificate claim; a valid leaf closure would prove G2.
**What would prove the card:** a complete rational box covering tree (or a certified dual/primal pair for each leaf). No such tree has been built.

**path_to_theta.** G2 ⇒ the exact rational n=2 Sturm certificate `C1(2,s)>0` on the recorded branch becomes unconditional (`C1_N2_CERTIFICATE.md`; C7-HIST-018 is CONDITIONAL on G2). Then all-n C1 (C7-HIST-019 / W1-IT-01, CONJECTURE) + entropy floor SP + the proved (P3) implication give `Theta(C7) ≤ theta exp(−c(1−u1/s0)) < theta` (BEST_BET:10; PHASE5:15). **G2 alone is a finite side gate; it supplies no all-n bound.** CH-01 is ranked first because it is the only synthetic card whose full success would make an existing exact finite certificate unconditional and feed the best-bet chain.

**Why not analogy.** All three mechanisms operate on the identical 49x49 matrix / KKT cell; the transfer is an identity of sign objects, not a word match.

---

### RANK 2 — CH-02: Double-symmetry Gamma3: sign-parity blocks x D7 wr S2 Wedderburn blocks

**Seats / source cards:** W1-CONIC-02 (Gamma3 sign-parity block decomposition), W1-REP-01 (D7 wr S2 Wedderburn block table and orbit-count audit), with W1-GEOM-01 and W1-OPALG-01 as calibration. **Frontier:** F3 (adjacent F2). **Type:** exact structural reduction + sparse-subcone candidate.

**Accepted-link anchors:**
- `CITE-REP-CONIC-01`: W1-REP-01 <-> W1-CONIC-02 (extends).
- `CITE-GEOM-CONIC-01`: W1-GEOM-01 <-> W1-CONIC-02 (extends).
- `CITE-OPALG-CONIC-01`: W1-OPALG-01 <-> W1-CONIC-02 (calibrates).
- `CITE-GEOM-REP-01`: W1-GEOM-01 <-> W1-REP-01 (extends).
- `CITE-COMB-REP-02`: W1-COMB-03 <-> W1-REP-01 (calibrates).

**Formal shared structure.**
- OBJECT: the degree-5 homogeneous monomial module `V5 = Sym^5(R^{49})` (dim 2,869,685) and the Gamma3 SOS Gram cone for `P_M(x)=(Σ_i x_i²)^3 Σ_{a,b} M_{ab}x_a²x_b²`. CONIC-02 decomposes by the sign group `(Z2)^{49}`; REP-01 decomposes by `G=D7 wr S2` acting on the 49 variables of Z7².
- POSITIVITY SIGN: PSD Gram blocks. CONIC-02: `V5 = (parity 1)⊕(parity 3)⊕(parity 5)` with block sizes `49×1225`, `18424×49`, `1,906,884×1`; exact dimensions `2,869,685=60,025+902,776+1,906,884`. REP-01: 20 isotypic blocks with multiplicities `[7639,7358,7358,7090,29557,29008,29557,29008,29557,29008,14560,29557,29557,29557,29008,29008,29008,58565,58565,58565]` on the full module (max block 58,565) and 20 multiplicities with max block 38,916 on the squarefree module (dim 1,906,884). The squarefree module is exactly the parity-5 sector.
- COMPLEXITY: the two decompositions commute at the level of the full group `H=(Z2)^{49} ⋊ (D7 wr S2)` (sign flips form a normal subgroup); simultaneous block reduction is exact, not a further relaxation. Current totals: full m² = 21,008,955,902, squarefree m² = 9,276,400,710, parity-1 scalar PSD params 36,795,325, parity-3 22,569,400.
- ARGUMENT SHAPE: average over the finite group, apply Schur–Wedderburn to the commutant, then restrict to the parity-zero omitted sectors; every step is convex and lossless.

**Transferred invariant.** The **multiplicity vector of the simultaneous commutant**: `m^H_λ=⟨χ_{V5},χ_λ⟩_H` for irreps λ of `H=(Z2)^{49}⋊G`; equivalently the ranks of the PSD blocks after imposing both symmetry groups. Exact identities `Σ d_λ m_λ=dim V5` and `Σ m_λ²=#ordered pair-orbits` are the audit invariants. The new transfer is that REP-01's "squarefree" block table is CONIC-02's parity-5 diagonal sector; the uncomputed simultaneous blocks are the parity-1 and parity-3 sectors.

**New statement (CH-02, CONJECTURE with exact structural part).**
1. (Exact, proved by averaging) The cone of `H`-invariant Gamma3 Gram forms is linear-isomorphic to `Π_λ PSD_{m^H_λ}`; in particular `Γ3^H = Γ3^{H,parity1}×Γ3^{H,parity3}×Γ3^{H,parity5}`.
2. (Sparse candidate) `Γ3^{[1,5],H}` = set `G_T=0` in the parity-3 blocks with `H`-averaging, i.e. only the parity-1 blocks plus 1,906,884 parity-5 scalars retained. If `A_s=W_{3/5}^{⊗2}−(143104/1534511)J` lies in this cone, then G2 holds. The predicted benefit is that the 38,916 dense block of the squarefree sector (12.1 GB) and the 58,565 block (27.4 GB) are both strictly reduced; the parity-1 sector's 1225-dim blocks are jointly constrained by D7 wr S2 instead of appearing in 49 separate copies.
3. (Exact audit facts) The advertised F3 counts 181/2397, 9.2M, 2.08B are not produced by this degree-5 action; 5061 and 9.2764B are the squarefree degree-5 values. Any block reduction using the unverified numbers is non-admissible.
No value of the combined SDP is claimed.

**Do-not-rebreak assumptions.**
- The convex SDP averaging is valid; do NOT infer that nonconvex QP symmetry averaging is lossless (A31 is false there).
- Use the corrected orbit-count table (REP-01): 7639/5061 trivial multiplicities, 21,008,955,902 / 9,276,400,710 ordered pairs; not the stale 181/2397/9.2M/2.08B receipt.
- Parity-5-only subcone is already dead: 1,098,090 negative squarefree coefficients, min example `−1.9954242100577964`.
- Do not confuse CONIC-02's parity block count `2,869,685=60,025+902,776+1,906,884` with D7 wr S2 orbit counts; they are different decompositions of the same module, and their product is the asset.

**Kill test (KT-CH-02).**
- Step 1 (cheap exact): compute the full multiplicity vector of `H` by Burnside/character averaging of the monomial action; assert `Σ d_λm_λ=2,869,685` (and separately 1,906,884). Target: `m^H` must be consistent with the known CONIC-02 block dimensions and REP-01 restrictions. PASS = all dimension identities hold; FAIL = any inconsistency, killing the claimed simultaneous reduction.
- Step 2 (SDP, not run): build the sparse block SDP for `Γ3^{[1,5],H}` at s=3/5 and solve; if a certified feasible point exists, G2 holds; if a dual witness proves infeasibility, kill the sparse-subcone conjecture (not G2). If the optimum is θ²=11.006915699 or larger, kill the finite-n Gamma3 cut route.
- Cost estimate: character count minutes CPU; block SDP memory driven by the largest combined block (much smaller than 27.4 GB if the reduction works; must be measured); no arbitrary cap. Expected first number: the `m^H` multiplicity list and its dimension check.

**path_to_theta.** Same finite G2 chain as CH-01: Gamma3 membership ⇒ G2 ⇒ unconditional exact n=2 C1 positivity; all-n C1 + SP ⇒ Theta<theta via (P3). In addition, the same parity/symmetry block technology is the conic side of an all-n level-3 type-limit SDP: if the n-uniform level-3 type limit (F3) can be reduced to a finite block SDP with value β3<theta, then Theta≤β3<theta directly by AG-1. That all-n step is not supplied by this card.

**Why not analogy.** Both seats block-diagonalize the identical Gram matrix of the identical quartic-in-y polynomial by exact finite-group averaging; the transfer is an intersection of two commutants, not a metaphor.

---

### RANK 3 — CH-03: Thermodynamic–Dirichlet domination (TDD): one inequality implying C1 and pressure concavity

**Seats / source cards:** W1-IT-01 (C1 response–Dirichlet), W1-STAT-01 (pressure curvature g_n''), W1-GAME-03 (replica-symmetric overlap), W1-SPEC-02 (bordered pencil). **Frontier:** F6 (all-n LC/C1), F4. **Type:** all-n structural conjecture.

**Accepted-link anchors:**
- `CITE-IT-STAT-01`: W1-IT-01 <-> W1-STAT-01 (extends).
- `CITE-IT-SPEC-01`: W1-IT-01 <-> W1-SPEC-02 (extends).
- `CITE-STAT-SPEC-01`: W1-STAT-01 <-> W1-SPEC-02 (equivalent-to / extends; both accepted).
- `CITE-STAT-GAME-01`: W1-STAT-01 <-> W1-GAME-03 (calibrates).
- `CITE-GAME-SPEC-02`: W1-GAME-01 <-> W1-SPEC-02; `CITE-IT-GAME-01`: W1-IT-01 <-> W1-GAME-01 (calibrates).

**Formal shared structure.**
- OBJECT: the same KKT two-replica Gibbs pair `q(x,y)=p_x p_y W_s^{⊗n}(x,y)/m_n(s)` with both marginals p, `a(x,y)=#{i:x_i∼y_i}`, `h(x)=E_q[a|X=x]`, `E=E_q[a]`, `u=h−E`, `Vh=Var_p(h)`, `p`-reversible response chain `K_{xy}=p_y W_{xy}/m`, `r=a−h(X)−h(Y)+E`.
- POSITIVITY SIGN: `C1(n,s)=2Vh+E−Var_q(r)=Θ_n+2Γ(h)≥0` with `Γ(h)=⟨u,(I−K)u⟩_p`; `Φ_n=2⟨u,K_T^{-1}u⟩−(Var−E)≥0`; pressure curvature `g_n''(β)=E−Φ_n≤0`, `β=log(1/s)`; bordered pencil inertia `(|T|,1,0)` ⇔ `Φ_n>0` with Schur complement `−Φ_n/2`.
- COMPLEXITY: minimiser-specific quadratic forms on the KKT support (`|S|=20` at n=2, 66 at n=3 33-code); no uniform spectral gap (λ_max<1=.9886, λ_min=.0025 at n=2,s=.60); no SDP hierarchy required.
- ARGUMENT SHAPE: envelope theorem ⇒ second variation/fluctuation–dissipation; Dirichlet principle; Schur complement identity.

**Transferred invariant.** The two derived positive quantities
`Γ(h)=Vh−⟨u,Ku⟩` (Dirichlet form) and `D_res = Φ_n−C1 = 2Σ_j c_j²(1−λ_j)²/λ_j ≥ 0` (resolvent deficit),
together with the exact identity `C1=Φ_n−D_res` and `g_n''=E−C1−D_res`. The response chain's spectral weights `c_j²` at eigenvalues `λ_j` (values n=2: `.0391,.1454,.8671,1³`; n=3 effective rank 18.10, no small sector) are the bridge between IT-01's Dirichlet reading, STAT-01's curvature, and GAME-03's replica-symmetric pair law.

**New statement (CH-03: TDD conjecture, all-n with n=1 caveat).**
For every `n≥2`, every `s∈[u1,3/5]` and every KKT minimiser `p` of `m_n(s)`:
`C1(n,s;p) ≥ E_q[a]/n = Λ_n(s)`.
Equivalently, `2Vh+E−Var_q(r) ≥ E/n`, or `Φ_n(s)−D_res(n,s) ≥ E_q[a]/n`.
- It is stronger than both existing all-n conjectures (on n≥2): `C1≥0` follows, and since `Φ_n≥C1`, also `Φ_n≥E/n`, i.e. `g_n''≤0` (W1-STAT-01).
- **The n=1 vertex is a numerical counterexample to the unrestricted form:** at s=.56, `C1=0.20045<E/1=0.23379`; at s=.60, `C1=0.21082<E=0.22996` (W1-SPEC n=1 table). Hence the quantifier must be n≥2. This caveat is part of the statement, not an afterthought.
- Recorded evidence on n≥2: n=2,s=.60 `C1=0.260627141366`, `E/n=0.149904377`, margin `+0.110722764`; n=3 33-code `C1=0.230685610836`, `E/3=0.144458766`, margin `+0.086226845`. Only these two n≥2 KKT points are the currently recorded C1/E pairs; evidence is therefore thin and this is a candidate, not a result.

**Do-not-rebreak assumptions.**
- Never claim `C1≥E/n` at n=1; that version is FALSE (see above). Any proof attempt must break at n=1 for a reason (or handle n=1 separately).
- `P1` (product minimiser) is FALSE on (.5957,1]; do not assume it. Uniform distribution is not a KKT minimiser for s>u1.
- No uniform spectral gap; the Dirichlet form (not λ_min) is the only safe object. `Φ_n=Θ_n+2Σ c_j²(1/λ_j−1)` is an exact identity; do not remove the resolvent deficit.
- Do not reinterpret TDD as equivalent to LC: `C1≤Φ` gives only one direction; a proof of LC need not prove TDD (and n=1 shows they differ).

**Kill test (KT-CH-03).**
- Recompute from the recorded n=2 S20 KKT vector and the n=3 33-code vector: `C1−E/n=0.110722764` (n=2,s=.60) and `0.086226845` (n=3,s=.60). PASS = both positive and `|C1−Θ−2Γ|≤1e−10`. FAIL = any n≥2 certified KKT minimiser with `C1<E/n` kills TDD.
- Secondary kill: at n=1, s=.56/.60, confirm `C1<E/n`; if it did not fail there, the "restriction to n≥2" would be unnecessary and the card would be weaker structurally. Cost: <1 s CPU using the already recorded vectors/scripts. No new numeric run is claimed here beyond the quoted records.

**path_to_theta.** TDD on n≥2 ⇒ `C1≥0` for all large n (and n=1 can be checked separately) ⇒ `Θ_n≥0 ⇒ Φ_n≥0` ⇒ LC; with the SP entropy floor and (P3) ⇒ `Theta(C7) < theta`. TDD also yields `g_n''≤0`, so it is a common all-n proof target. Alternatively, even a proof of `C1≥0` alone (IT-01) suffices for LC; TDD is an explicit strengthened target whose failure would still leave LC alive.

**Why the pair is non-obvious.** IT-01 and STAT-01 both manipulate the same q, but the exact inequality linking C1 to E/n is not in either memo; the resolvent-deficit identity `Φ−C1=2Σ c_j²(1−λ_j)²/λ_j` (derived here from their recorded identities) is the formal bridge. GAME-03 supplies the replica-symmetric meaning of q; SPEC-02 supplies the bordered-pencil inertia sign.

---

### RANK 4 — CH-04: Soundness-first circular spectral transfer: kill g_lambda before CEL

**Seats / source cards:** W1-TENSOR-02 (Escape C circular-limit spectral transfer, TC-1, ansatz g_lambda), W1-GAME-02 (complement interpolation passes W32.3/G27/C5 but is unsound), W1-SPEC-03 (matrix-functional window/calibration), W1-GEOM-03 (geometric candidate calibration). **Frontier:** F1 / Face I. **Type:** conditional spectral-point candidate + soundness kill test.

**Accepted-link anchors:**
- `CITE-TENSOR-GAME-01`: W1-TENSOR-02 <-> W1-GAME-02 (calibrates).
- `CITE-TENSOR-SPEC-01`: W1-TENSOR-02 <-> W1-SPEC-03 (calibrates).
- `CITE-GAME-SPEC-01`: W1-GAME-02 <-> W1-SPEC-03 (calibrates).
- `CITE-GEOM-TENSOR-03`: W1-GEOM-03 <-> W1-TENSOR-02 (calibrates).
- Optional `CITE-GEOM-SPEC-01`: W1-GEOM-01 <-> W1-SPEC-03 (extends).

**Formal shared structure.**
- OBJECT: the compact metric semiring of finite graphs with `sqcup` and `boxtimes`, its circular subsemiring `R_circ` generated by `G_r=overline{K_{p/q}}` (`G_{5/2}=C5, G_{7/2}=C7, G_{7/3}=overline{C7}`), and spectral points `Φ∈Δ(G)`.
- POSITIVITY SIGN: the W32.3 triple-crossing signs `(Δ_φ(2),Δ_φ(7/3),Δ_φ(5/2),Δ_φ(3),Δ_φ(7/2))=(0,+,0,0,−)`, complement window `φ(overline{C7})∈(2.109916264,2.236067977]`; the *additional* soundness sign `Φ(G)≥α(G)` for all G is independent of the window (GAME-02's E4 counterexample proves windows+C5+G27+multiplicativity alone do not imply it).
- COMPLEXITY: `g_λ(G_r)=θ(G_r)+λh(r)` with the exact rational polynomial `h` of TENSOR-02; `h(7/2)=−3/32`, `h(7/3)=55/972`, `h(12/5)=102/3125`. Recorded circular grid: 44 rationals p/q∈[2,4], p≤23.
- ARGUMENT SHAPE: CEL (extension of positive multiplicative functional from R_circ to Δ(G)) + monotonicity; a sound spectral extension must dominate independence number on every finite graph, including circular graphs.

**Transferred invariant.** The **soundness slack** `σ_λ(r):=g_λ(G_r)−α(G_r)=θ(G_r)+λh(r)−⌊r⌋` on circular rationals where h<0 (i.e. r∈(13/4,4)), and the quantifier `λ≤inf_{r:h(r)<0}(θ(G_r)−⌊r⌋)/(-h(r))=:λ_sound`.
A previously unnoticed transfer: GAME-02's edgeless-graph counterexample does **not** kill `g_λ`, because `g_λ` is additive: `G_2=E_2`, `E_4=G_2⊔G_2`, `g_λ(E_4)=2g_λ(G_2)=2θ(E_2)=4=α(E_4)` (as `h(2)=0`). Thus E4 is *not* an admissible soundness kill for this particular ansatz; the correct kill must come from circular graphs or another semiring member. This sharpens GAME-02's lesson rather than misapplying it.

**New statement (CH-04 candidate, CONDITIONAL/CONJECTURE).**
Let `g_λ(G_r)=θ(G_r)+λ h(r)` as in TENSOR-02, with `h` extended by `h(r)=0` for r≥4 or r≤2 and `g_λ` extended by `⊔`-additivity and `⊠`-multiplicativity on `R_circ`. Then either:
1. (kill) there exist `r∈Q_{≥2}` and `λ>0` passing the recorded monotonicity/window checks with `g_λ(G_r)<⌊r⌋` (then `g_λ` is not sound and CEL cannot hold for this g; kill TC-1);
2. or there is a `λ>0` with `g_λ` monotone and sound on the recorded circular grid; then CEL plus this check would yield a genuine point `Φ∈Δ(G)` with `Φ(C7)=θ(C7)−(3/32)λ<θ(C7)`, hence `Theta(C7)≤Φ(C7)<θ(C7)`.
The **new testable prediction** is the finite list of soundness inequalities `θ(G_r)+λh(r)≥⌊r⌋` for r∈(13/4,4), coupled to the existing KT-T2 monotonicity/window inequalities. (Soundness on the subsemiring is necessary for a CEL extension to a spectral point; it is not sufficient for CEL.)

**Do-not-rebreak assumptions.**
- W32.3 + C5 + G27 + multiplicativity do NOT imply soundness (GAME-02; E4 for Φ_λ; for g_λ, E4 is instead sound as shown above — check linearity carefully).
- g_λ is not yet a spectral point: CEL is OPEN; monotonicity of g_λ on the recorded grid is untested (KT-T2 declared in TENSOR-02).
- `Φ(C7^2)<θ²=11.0069157` and `Φ(G27)≤7<9` are mandatory gates if an extension exists; do not admit a graph-limit object with no finite evaluator (OAI-379:128).
- Do not use the Kneser/C5 interpolation candidate Φ_λ=θ^{1−λ}θ̄^λ: GAME-02 shows it is non-sound (Φ(E4)<4) and not additive; it is a different object.

**Kill test (KT-CH-04).**
- **Cheap scalar:** `g_λ(C7)≥α(C7)=3` for all λ≤(θ−3)/(3/32)=3.38837 (not restrictive). For the nearest negative-h candidate rationals `r=15/4` (`α=3`, `h=−0.205078125`) and `r=18/5` (`α=3`, `h=−0.14784`), solve the 15- and 18-vertex theta SDPs for `G_r` and check `θ(G_r)−3 ≥ λ|h(r)|`. If any fails for a λ that passes KT-T2, kill the ansatz.
- **Window/monotonicity:** run KT-T2 for `λ∈{1e−4,1e−3,1e−2}` on the Stage-34 θ(G_r) grid; PASS if some λ satisfies all recorded inequalities, FAIL if none.
- **Finite evaluator:** `g_λ(C7^2)=(θ(C7)−3λ/32)^2` must be ≥10 and <11.0069157; any λ violating the first fails soundness at C7². Cost: scalar checks <1 s; SDPs minutes CPU (no solver on this host; declare not run).

**path_to_theta.** If some λ passes monotonicity, circular soundness, finite C7² gate, and CEL, then `Theta≤g_λ(C7)=θ−3λ/32<θ`: a true Face-I separation. If the soundness test kills all λ, the Escape-C residue narrows to CEL plus a different ansatz. If CEL is proved and monotonicity fails, the route dies.

**Why the transfer is real.** TENSOR-02 gives an explicit candidate with the right W32.3 signs, while GAME-02 gives a theorem that the window signs are not sufficient; combining them produces a new, exact necessary condition (soundness on circular graphs) and corrects the over-naive application of E4.

---

### RANK 5 — CH-05: Stable type-limit = three-point harmonic rate: beta3 = L3

**Seats / source cards:** W1-GEOM-01 (3-point moment SDP, rate L3, n=4 sizing), W1-REP-03 (Bn type algebra, type-limit SDP beta3), W1-COMB-02 (n=2 orbit-unsymmetric triangle LP), W1-COMB-03 (K-flat defect, calibration). **Frontier:** F3/F1. **Type:** structural equivalence conjecture.

**Accepted-link anchors:**
- `CITE-GEOM-COMB-01`: W1-GEOM-01 <-> W1-COMB-02 (extends).
- `CITE-COMB-REP-01`: W1-COMB-02 <-> W1-REP-03 (extends).
- `CITE-GEOM-REP-01`: W1-GEOM-01 <-> W1-REP-01 (extends; its type-algebra sibling is REP-03).
- `CITE-GEOM-SPEC-01`: W1-GEOM-01 <-> W1-SPEC-03 (extends).
- `CITE-GEOM-NUM-01`: W1-GEOM-01 <-> W1-NUM-03 (extends).

**Formal shared structure.**
- OBJECT: the Bn-symmetrised 3-point moment SDP on C7^n: index set `I_n={0}∪{x∈Z7^n: some coordinate distance≥2}` (|I_n| 41,317,2321 for n=2,3,4); its Bn-orbit formulation. GEOM-01's values `b_1=3, b_2=10.259447586, b_3=35.12750962`; REP-03's triple-type counts `n=1:172, n=2:14,878, n=3:862,924, n=4:37,752,925` (pair types 25,325,2925,20475).
- POSITIVITY SIGN: PSD 3-point moment block; the sector is an upper-bound relaxation, `b_n≥α(C7^n)`, and `lim b_n^{1/n}=L3≥Theta`. The n=2 pair-type LP must equal θ²=11.006915699; adding the 3-point PSD flag block may drop below that.
- COMPLEXITY: type orbits grow polynomially in n for fixed degree; n=2 triple block 14,878 indices (dense ~1.8 GB; use sparse). GEOM-01's B4 sizing is 31 vertex orbits / 9514 pair orbits; b4 thresholds 112.785 / 116.541 / 121.152.
- ARGUMENT SHAPE: supermultiplicativity (Thm 34-T1.3) + Fekete gives L3; type-algebra symmetrization (Bn averaging) relates finite-n moment SDPs to the stable type-limit SDP.

**Transferred invariant.** The **level-3 type moment / harmonic defect** dictionary: for each n, translation-invariant Bn-symmetric 3-point SDP = the span of Bn triple-orbit moment variables. The invariant is the ratio `ρ_n=b_n/θ^n` (GEOM: 0.93209, 0.96194 at n=2,3; n(1−ρ_n)=0.1358,0.1142) and its rate `L3`, compared with REP-03's type moments (diagonal mass + PSD triple-type block). The transfer claim is that the stable type-limit value `β3:=sup_{consistent families}` (or its n-uniform version) is exactly the Fekete root `L3=lim b_n^{1/n}`.

**New statement (CH-05, CONJECTURE).**
1. `β3 = L3 := lim_n b_n^{1/n}`, where `β3` is the REP-03 level-3 type-limit SDP value and `b_n` the GEOM-01 Bn-symmetric 3-point value; in particular `Theta(C7)≤β3=L3≤θ`.
2. The n=2 level-3 type SDP (325 pair types + 14,878 triple-type PSD block) must reproduce `b_2=10.259447586`, and its n=3 counterpart `b_3=35.12750962`; if so, level-3 type-limit and GEOM-01 are the same object in two coordinate systems.
3. Consequently either `L3<θ` (then Θ≤L3<θ and the corridor moves) or `L3=θ` (GEOM-01's conjectured theta-tightness; the 3-point route is asymptotically vacuous). Both are decisive outcomes.
Caveats: REP-03 itself marks the n=2 calibration "unrun" and states its missing lemma ML-TL (n-uniform validity of the type-limit bound). The equality in (1) is not proved; it is a new precise conjecture.

**Do-not-rebreak assumptions.**
- Do not assert b_n is multiplicative: `b_3/b_2^{3/2}=1.06896` (not 1). Only supermultiplicativity is proved.
- Do not confuse the finite SDP values with an all-n rate: Fekete needs supermultiplicativity (Thm 34-T1.3).
- COMB-02 already killed the orbit-unsymmetric 4-point triangle LP at n=2 (value θ², no cut); do not mix that level with the level-3 type SDP.
- The n=2 pair-type LP must be θ² before adding the triple block; any type-LP computation should check C5 (must give 5) and C7² (θ²).
- F3 provenance caveat (REP-01): 181/2397/9.2M/2.08B are unverified; only 5061 and 9.2764B match the squarefree degree-5 module. Do not use the stale numbers in the type-limit cost.

**Kill test (KT-CH-05).**
- Step 1 (cheap, exact): rebuild the B2 type orbit enumerator and verify counts 25/172, 325/14,878 and (for n=3) 2925/862,924. PASS = exact integers; FAIL = any mismatch kills the type model.
- Step 2 (LP/SDP, not run): n=2 pair-type LP with 325 pair types must give θ²=11.006915699; add the 14,878 triple-type PSD block, solve sparse; PASS = value 10.259447586±1e−6 (reproduces GEOM b2), FAIL = θ² (no three-point effect, killing the truncation as a relaxation) or a different value (killing the claimed equality). Same at n=3 if budget allows. C5: type-SDP must give 5 (C5 calibration).
- Cost estimate: counts seconds; sparse SDP CPU minutes–hours; dense block ~1.8 GB so use sparse; no arbitrary cap.

**path_to_theta.** If `β3<θ`, then `Theta≤β3<θ` (AG-1 type-limit theorem), a strict corridor move. If `β3=θ` but equals L3, the 3-point route is theta-tight forever; then the remaining escape is level-4 or a non-moment method. If `L3=θ` but `β3< L3`, the type-limit is strictly stronger—new sub-theta bound. The equality conjecture is the lever.

**Why non-obvious.** GEOM-01's harmonic recoupling (SO(8) irreps / B_n isotypic) and REP-03's Bn type algebra are two representation-theoretic descriptions of the same 3-point moment object; their invariants (ρ_n vs triple-type counts) have never been equated. We also note the n=3 supermultiplicativity is the only proved rate fact; the claimed equality is falsifiable by the first table.

---

### RANK 6 — CH-06: Rate-gated holographic MMI x 33-code orbit spectroscopy (new 1016-orbit kill)

**Seats / source cards:** W1-WILD-01 (holographic MMI on code entropy vectors; universal 01a REFUTED; high-rate 01b CONJECTURE), W1-COMB-03 (1016 Aut(C7³)-orbits of 33-codes; defect spectrum), W1-IT-03 (Lambda-Shearer defect), W1-STAT-01 (pressure/entropy). **Frontier:** F5/F2. **Type:** refutation / finite computation + rate-gated entropy-LP.

**Accepted-link anchors:**
- `CITE-WILD-IT-1`: W1-WILD-01 <-> W1-IT-03 (extends).
- `CITE-WILD-STAT-1`: W1-WILD-01 <-> W1-STAT-01 (extends).
- `CITE-WILD-COMB-1`: W1-WILD-01 <-> W1-COMB-03 (calibrates).
- `CITE-WILD-CONIC-2`: W1-WILD-01 <-> W1-CONIC-03 (calibrates).
- `CITE-COMB-NUM-01` / `CITE-COMB-REP-02` are the accepted orbit links used for the same 1016-orbit list.

**Formal shared structure.**
- OBJECT: uniform code entropy vector `h_C(S)=H(X_S)` for an independent set C⊂C7^n, and the 3-party interaction `MMI_C(A:B:C)=H(A)+H(B)+H(C)−H(AB)−H(AC)−H(BC)+H(ABC)` (natural logs).
- POSITIVITY SIGN: WILD-01a asserts MMI≥0 for all codes; W1-WILD's 28-code proves it false (MMI=−0.14926048144110515); WILD-01b restricts to codes of rate ≥ρ^n; WILD-01c adds holographic inequalities to the entropy LP with a dual certificate giving R_holo<θ.
- COMPLEXITY: for n=3 there are exactly 1016 Aut(C7³)-orbits of maximum 33-codes (`search/upper/c7_cube_33_orbits.txt`); for each orbit, MMI at partition (1,1,1) is an 8-entropy rational expression; evaluating all 1016 is <2 s CPU.
- ARGUMENT SHAPE: finite exact orbit enumeration (COMB-03) + interaction-information sign test (WILD-01) + entropy LP duality (IT-03).

**Transferred invariant.** The **rate–MMI profile** `(rate(C), MMI_C(1:1:1))` on the maximal code orbit table; equivalently the sign of `N−D` in the exact integer identity `28(MMI−log28)=log(N/D)` (from WILD-01's 28-code). The 1016-orbit list from COMB-03 is the missing statistical ensemble for WILD-01's high-rate conjecture. The new transfer is that the maximal 33-codes, not random 26–29 codes, are the correct test population for WILD-01b.

**New statement (CH-06) — first synthesis-run numerical result.**
Claim: **Every one of the 1016 Aut(C7³)-orbits of maximum independent 33-code in C7³ has `MMI_C(1:1:1)<0`.** This is stronger at n=3 than WILD-01's single 28-code kill: the absolute maximum-rate codes are all holographically non-MMI. It does not refute WILD-01b as quantified (which allows n≥n0 large), but it shows no positive high-rate MMI at the first full shell: any high-rate threshold `ρ` with `ρ³≤33` and n0≤3 is killed; in particular it removes the naive hope that increasing rate monotonically enforces MMI.
**Synthesis-run test (not an independent third-party verification):** decoding the 1016 row masks from `search/upper/c7_cube_33_orbits.txt` and computing `H(js)=log33−Σ_v v log v/33` for j subsets gives:
`orbits=1016, min MMI=−0.9683623677, max MMI=−0.1192969558, mean=−0.5384847293, negative=1016/1016.`
Command (pure Python, <2 s): read non-comment rows; masks are row[3:10] 49-bit; word for bit b in mask s is `(s,b//7,b%7)`; build the 33 points; compute H for [0],[1],[2],[0,1],[0,2],[1,2],[0,1,2]. Compare with WILD's 31-code `MMI=+0.7690686198` and 28-code `−0.14926`. This is a numerical, not exact-integer, report; all margins are >0.119 so double precision is not in doubt.
New theorem candidate (conditional on an entropy-LP construction): if a fixed finite family F of holographic inequalities holds for every code with rate >ρ and an entropy LP with F plus FI-4/Shannon constraints has all-n dual rate R<θ, then Theta≤R<θ (WILD-01c). This card supplies the orbit ensemble that any honest high-rate test must survive.

**Do-not-rebreak assumptions.**
- Universal MMI is FALSE (28-code, exact integer N<D; WILD-01a REFUTED). Do not revive it.
- Shannon/Zhang–Yeung/Ingleton/DFZ/Copy-Lemma entropy inequalities are θ-tight (no strictness); FI-4 is θ-strength only (W1-IT-03). Adding MMI to an entropy LP is only sound where the inequality is verified for the relevant code class.
- The 33-code MMI computation is over uniform laws; do not confuse it with the 66-support KKT p-law (W1-IT warns about this object distinction).
- WILD-01b has no threshold `ρ` or n0 yet; our n=3 result does not pick one and cannot by itself refute n0>3.
- The 28-code 50-random-code evidence is not a proof; do not turn empirical MMI negatives into an all-n theorem.

**Kill test (KT-CH-06).**
- Already-run cheapest: the 1016-orbit MMI test above; PASS/kill conditions: if any orbit had MMI≥0, WILD-01b would survive that shell; observed all negative. Any decoding/count discrepancy (not 33 words, not 0 conflicts) kills the numerical claim and also COMB-03's orbit audit.
- Next: at n=4, enumerate maximal 108-code orbits (COMB-03 recorded n=4 108-set); compute MMI for the single partition families. Any 108-code with MMI≥0 would be a high-rate counterexample to WILD-01b; all negative would continue the pattern. Cost: enumeration potentially heavy (CP-SAT/DP), no arbitrary cap.
- LP side: build the entropy LP with Shannon + FI-4 + candidate valid holographic inequalities; a dual certificate with R<θ is the only pass. Without a dual certificate, fail/kill the rate-cut claim (not the empirical MMI statement).

**path_to_theta.** Only conditional (WILD-01c): if a fixed holographic family holds for near-θ-rate codes and the entropy LP dual rate is R<θ, then Theta≤R<θ. The all-n validity of such an inequality is unproved and the maximal n=3 shell is negative; this card is currently a **demolition** of the high-rate MMI story, not a corridor mover. The value is that it prevents spending Wave-2 compute on a false high-rate premise.

**Why non-obvious.** WILD-01's test used a stochastic 28-code and random small codes; COMB-03's 1016-orbit Census is the natural complete ensemble for n=3 maximum rate; combining them required decoding the orbit masks and evaluating MMI across all 1016, which neither seat reported.

---

### RANK 7 — CH-07: Below-Haemers defect dichotomy: border-subrank x char-7 Frobenius-socle / Loewy

**Seats / source cards:** W1-TENSOR-03 (asymptotic subrank Q~, P3-star fitting), W1-NUM-02 (char-7 Frobenius-socle 48-dimensional fitting for M2), W1-REP-02 (modular p=7 Loewy/Jordan invariants; covariant no-go, non-covariant residual), W1-SPEC-03 (matrix-functional calibration). **Frontier:** F5/F9. **Type:** structural rank-defect dichotomy + finite F7 test.

**Accepted-link anchors:**
- `CITE-TENSOR-NUM-01`: W1-TENSOR-03 <-> W1-NUM-02 (calibrates).
- `CITE-REP-NUM-01`: W1-REP-02 <-> W1-NUM-02 (extends).
- `CITE-SPEC-REP-01`: W1-SPEC-03 <-> W1-REP-02 (calibrates).
- `CITE-TENSOR-CONIC-01`: W1-TENSOR-03 <-> W1-CONIC-03 (calibrates).
- `CITE-SPEC-NUM-01`: W1-SPEC-03 <-> W1-NUM-02 (calibrates).

**Formal shared structure.**
- OBJECT: rank/defect functionals below the Haemers floor: (a) `Q~(T)` = asymptotic subrank of T-fitting 3-tensors on the 63-support P3-star `C7` family, with regularized `Φ_T(G)=inf Q~`, `Ψ_T`; (b) `F7[Z7^2]≅F7[t1,t2]/(t1^7,t2^7)` local Frobenius algebra, Loewy layers (n=2 dims 1,2,3,4,5,6,7,6,5,4,3,2,1), adjacency Jordan blocks 4+3, box operators T_{a,i,j}; (c) 49-dim coordinate ring R=F7[x,y]/(x^7−x,y^7−y) with socle x^6y^6 and 48-dim socle-deleted space W.
- POSITIVITY SIGN: a rank deficiency below the tube floor: `d/s<12.245829` (M2, e.g. s=4,d=48 gives 12) or `Q~<θ=3.317667`; both are upper-bound directions. A nonzero non-adjacency defect kills any ansatz.
- COMPLEXITY: finite F7 linear algebra on 49/48-dimensional spaces (exact Gaussian elimination, no SDP); tensor P3 fitting has 63 support entries / 9 D7-circulant parameters; the infimum over all fitting tensors is nonlinear orbit closure.
- ARGUMENT SHAPE: local algebra radical filtration (Loewy) and apolar/Gorenstein pairing; asymptotic subrank is multiplicative under ⊗ and monotone under degeneration.

**Transferred invariant.** The **rank-defect witness**: `d/s` for a F7 fitting system (NUM-02), Loewy-symbol rank deficiencies `(r_k)` of the 49 box operators (REP-02 S3), and `Q~(T)` for the P3 fitting tensor (TENSOR-03). All are nonnegative integer deficits whose positivity is required for a sub-Haemers upper bound; zero deficit = no improvement. The common structural claim is that a sub-Haemers defect cannot arise in a translation-covariant sector: it must show up either in the non-covariant Loewy symbol rank or in a strictly sub-partition-rank border-subrank/star family.

**New statement (CH-07 candidate, CONJECTURE/CONDITIONAL).**
"Non-covariant defect dichotomy": For the char-7 M2 target, the existence of `A_x∈F7^{4×48}, B_x∈F7^{48×4}` with `A_xB_x=I4` and `A_xB_y=0` for all `y−x∉{0,±1}²` (NUM-02's Frobenius-socle fitting) is equivalent to a nonzero Loewy-symbol rank defect of the associated graded 49 box operators; in particular, if all Loewy symbols have the maximal char-0 tube rank, no M2 fitting (covariant or not) exists. Conversely, any valid non-covariant fitting must either produce such a deficit or a strictly sub-partition-rank border-subrank object (TENSOR-03's `Q~(T)<θ` on the P3-star family). A purely translation-covariant construction is provably capped at the tube value 12.25 (REP-02 S2).
No proof of the dichotomy's equivalence is claimed; it is the new formal target. The finite subclaims are exact: Loewy/Jordan data (REP-02) and the five-denominator target `d/s≤35966/2937` (NUM-02).

**Do-not-rebreak assumptions.**
- In char 7, all characters collapse (`x^7−1=(x−1)^7`); Fourier diagonalization is invalid. The covariant ansatz cannot beat the tube 12.25.
- `F7` fitting target is n=2 only; even M2 gives at best `H_f^{F7}(overline{C7}³)≥9.33651<9.39281` (D1 no-go), so it cannot by itself move Theta; an all-n char-7 rate is missing.
- `Q~` is not bounded below by cut-rank products; the Stage-41 partition-rank seal (conditional on S34 T2.1/T2.2(1)) applies to additive partition rank, not border subrank. Do not claim the seal kills `Q~`.
- The `T_G^{(k)}` clique-tensor `⟨4⟩` degeneration (S30-3C.1) covers only clique tensors, not the 63-support P3-star family; do not overgeneralize.
- SPEC-03's Theorem A: Schatten-p fitting family collapses to |V| for p≥1; do not use it as an independent new point.

**Kill test (KT-CH-07).**
- **Char-7 exact test (NUM-02 K2):** build the 49-dim evaluation/divided-power matrices over F7, delete the socle line (dim 48), and solve for A_x,B_x; verify `A_xB_x=I4` for all 49 x and `A_xB_y=0` on all 49×49 pairs with `y−x∉{0,±1}²`. PASS = exact identities; FAIL = any nonzero non-neighbor pairing or no solution. Cost finite F7 Gaussian elimination, <1 min CPU, no SDP.
- **Loewy test (REP-02):** recompute Loewy layer dims for n=2,3 and the Jordan type (blocks 4+3) in 0.02 s; compute the rank profile of the 49 box operators on an explicit non-covariant fitting family; PASS if a rank deficiency aligns with the required 1/2937 threshold; kill if all symbols are forced maximal for every module.
- **Border-subrank test (TENSOR-03 KT-T3):** build the D7-circulant P3-fitting 3-tensor (63 entries, 9 parameters), compute flattening ranks and attempt `⟨4⟩≤_deg T`; PASS = no degeneration and an explicit upper bound `Q~<3.317667`; kill if ⟨4⟩ degenerates for every P3 fitting tensor. Cost <1 min CPU declared; not run.

**path_to_theta.** The F7 M2 target can at best deliver a finite n=3 char-7 D1 bound (not Theta). To reach Theta one needs an all-n char-7 rank inequality with rate<θ (`Ψ_T` or `P_i^{7}`), or a P3-star border-subrank tensor with `Q~<θ` (then Theta≤Q~<θ by the subrank spectral-point inequality). Neither exists. Rank-mid because the finite computation is cheap and precise, but the all-n route is absent.

**Why non-obvious.** The two seats use different languages (modular local algebra vs algebraic geometry of orbit closures) but both measure a rank deficit below the same obstruction; REP-02's Loewy symbol rank is the natural invariant to test NUM-02's socle deletion. We retain the accepted link path and reject any claim that the Stage-41 partition-rank seal covers border subrank.

---

### RANK 8 — CH-08: Quantitative boundary-degree barrier: Polya at G2 x Boolean NS restriction

**Seats / source cards:** W1-TCS-01 (Polya/Handelman boundary no-go at exact G2), W1-LOGIC-01 (Boolean Nullstellensatz degree barrier) and W1-LOGIC-02 (proof architecture). **Frontier:** F5. **Type:** exact proof-complexity theorem extension (derived here; pending independent replay).

**Accepted-link anchors:**
- `CITE-LOGIC-TCS-01` / `CITE-TCS-LOGIC-01`: W1-LOGIC-01 <-> W1-TCS-01 (extends; parallel bounded-degree algebraic proof-system no-gos).
- `CITE-LOGIC-TCS-02` / `CITE-TCS-LOGIC-02`: W1-LOGIC-01 <-> W1-TCS-03 (calibrates).
- `CITE-TCS-CONIC-01`: W1-TCS-01 <-> W1-CONIC-01 (extends).

**Formal shared structure.**
- OBJECT: (TCS-01) the quadratic form `f(x)=x^TCx` with `C=W_{3/5}^{⊗2}−(143104/1534511)J49`, rational boundary zero `p^*` on S20; (LOGIC-01) the Boolean quotient `B_F=F[x_v]/(x_v²−x_v)` and degree-d Nullstellensatz certificates `1=Σ_{uv∈E}f_{uv}x_ux_v+f_0(Σx−k)`.
- POSITIVITY SIGN: (TCS-01) coefficient sign of `(Σ x)^r f`; (LOGIC-01) arbitrary-multiplier algebra with no positivity; both give lower bounds on certificate degree. The LOGIC dual moment `L_d(x_T)=C(k,|T|)/C(N,|T|)` and the TCS coefficient `q(α)=α^TCα−Σ_i C_{ii}α_i` are the two dual invariants.
- COMPLEXITY: certificate degree r; LOGIC degree d≥α+1 with α=3 for C7, α=10 for C7², α=33 for C7³; TCS degree arbitrary; rational arithmetic exact.
- ARGUMENT SHAPE: restrict the NS certificate to a maximum independent set ⇒ pure cardinality contradiction; evaluate coefficient formula at integer multiples k p* ⇒ negative coefficient for all large degrees.

**Transferred invariant.** The **degree-valuation** of a certificate at a boundary zero. TCS-01's `q(kp^*)=−kΣ_i C_{ii}p_i^*` is the boundary-zero analogue of the LOGIC duality functional; both force arbitrarily large degree. Combining them gives a quantitative lower bound, derived here:
- Let `C_δ=C+δJ` (target `m_cand−δ`; the strict form shifts the diagonal by δ). Let `D=` common denominator of p* (=6,138,044 in the recorded S20 data) and `S=Σ_i C_{ii}p_i^*=1391407/1534511`.
- For every integer k divisible by D and every r=k−2, the coefficient of `x^{kp^*}` in `(Σ x)^r(x^TC_δ x)` is
  `(r!/∏(kp_i)!),k[δ(k−1)−S]`.
  It is negative whenever `k<S/δ+1`.
- Consequence: any all-nonnegative-coefficient Polya/Handelman certificate for the strict shifted form at margin δ must have degree r≥k_max(δ)−2 where k_max is the largest multiple of D below S/δ+1. For example, at δ=1e−7, k=D=6,138,044 gives a negative coefficient at degree 6,138,042 and rules out every degree ≤6,138,042; the first threshold is δ<S/(D−1)=1.47725086e−7 for k=D to qualify.
At δ=0 this reduces to TCS-01's all-degree no-go. The derivation is elementary and independent of G2 truth; it is new in this synthesis and should be independently replayed.
Also note the LOGIC-01 result stands as a separate bound: for every fixed d, ν_d(C7^n)=∞ when α(C7^n)>d; degree-d Boolean NS is asymptotically vacuous.

**New statement (CH-08).** "Quantitative Polya degree lemma at the G2 boundary zero" as exactly spelled above; plus the joint statement that both bounded-degree Nullstellensatz and all-degree nonnegative-coefficient Polya/Handelman are separated from the strict-copositive regime: in NS the degree barrier grows with α(G), and in Polya the degree barrier grows like S/δ. Any proposed non-SDP proof system that is neither extension-variable NS, cutting-planes, nor positivity/ordered-field must break one of these boundary mechanisms.
No corridor bound is claimed.

**Do-not-rebreak assumptions.**
- Polya's theorem applies to strict copositive forms; the exact boundary zero p* blocks all degrees. Do not say "Polya theorem fails"; it is not applicable at δ=0.
- The quantitative coefficient sign is for the shifted form C_δ; do not silently replace it by C (δ=0). The factor k must be a multiple of D for α=kp* to be integral; rounding an arbitrary k p* needs a separate error term.
- The NS barrier is for squarefree Boolean-ring degree without positivity and without extension variables; it does not cover cutting planes (W1-TCS-03) or SOS/Lasserre (positivity is load-bearing). Char p≤|V| is outside the proof.
- Do not use W1-TCS-01 to kill G2; the theorem is independent of whether G2 is true.

**Kill test (KT-CH-08).**
- **Exact coefficient check:** recompute `m=143104/1534511`, `p^*`, `C_{ii}=1391407/1534511`, `D=6138044`, `S=1391407/1534511`; verify the formula on the recorded degree-8 witness `α` (q=−55189734/7672555, coefficient −445050014976/1534511) and on δ=1e−7,k=D: sign factor `−0.29293863<0`. PASS = all exact; FAIL = any sign/denominator mismatch, killing the derivation.
- **NS replay:** run W1-LOGIC §5 dual-feasibility table (C7 d=3 feasible, d=4 infeasible; C7² d=3,4,5 feasible); PASS = exact table. Cost <5 s CPU pure Python. Any dual-infeasible row at d≤α kills W1-LOGIC-01.
- **Limit of claim:** a valid all-negative-free degree r<Kmax at δ=1e−7 would kill; expected not.

**path_to_theta.** None directly. This is a clean proof-complexity no-go at the finite G2 boundary; it tells the team that a new proof system (not NS, not Polya, not cutting planes) is needed for G2. Its role is strategic/certificate hygiene, not an upper bound.

**Why not analogy.** The two fields share the exact mechanism "boundary zero forces degree"; the formula above is a new quantitative hybrid statement, not a metaphor.

---

### RANK 9 — CH-09: Free-cumulant <-> pinning root-measure dictionary

**Seats / source cards:** W1-OPALG-03 (free-cumulant/Ursell transform of independence polynomial), W1-STAT-02 (pinning/defect free energy), W1-STAT-03 (Newton/Lee-Yang no-go), W1-IT-02 (entropy-power adjacency). **Frontier:** F4. **Type:** exact formal dictionary + reformulated curvature conjecture.

**Accepted-link anchors:**
- `CITE-OPALG-STAT-01`: W1-OPALG-03 <-> W1-STAT-03 (calibrates; both accepted).
- `CITE-IT-OPALG-02`: W1-IT-02 <-> W1-OPALG-03 (calibrates).
- `CITE-IT-STAT-02`: W1-IT-02 <-> W1-STAT-01 (extends).
- W1-STAT-02 also records the seat-level accepted `CITE-OPALG-STAT-01` pair with W1-OPALG-03; W1-OPALG-03 explicitly lists W1-STAT-03/IT-02. (Use `CITE-OPALG-STAT-01` as the accepted non-author link shared by both seats.)

**Formal shared structure.**
- OBJECT: the exact independence polynomial `I_n(z)=Σ_k i_{n,k}z^k` of C7^n, its negative real roots `−r_j` (recorded n=1,2,3), and the two series generated from it:
  - OPALG-03: Ursell moments `p_m=−m[z^m]log I_n(−z)=Σ_j r_j^{−m}`, empirical root measure `ν_n=α_n^{−1}Σ_j δ_{1/r_j}`, free cumulants `κ_m(ν_n)` via noncrossing partitions;
  - STAT-02: `q_n(β)=∂_β log I_n(e^β)=E_{n,β}|I|`, `D_n(β)=log7^n−log q_n(β)`; convexity conjecture `D_n''≥0` ⇔ third cumulant of |I| ≤0.
- POSITIVITY SIGN: `D_n''≥0` (convexity) vs OPALG-03's refuted free-infinite-divisibility/κ≥0 hope (`κ4(ν_C5)=−25/16<0`); both are sign claims on transforms of the same coefficient sequence.
- COMPLEXITY: exact rational/integer arithmetic on 34 coefficients; `p_m` to m=7; `D_n''` from exact coefficients with h=1e−3; <1 s CPU.
- ARGUMENT SHAPE: formal power series `log I(−z)`, exponential formula/NC-partition Möbius inversion; analytic continuation in β.

**Transferred invariant / exact dictionary (derived here, PROVED algebraically for the convergence range).**
For `|e^β|<min_j r_j`,
`log I_n(e^β)=Σ_{m≥1}((−1)^{m+1}/m) p_m e^{mβ},`  `q_n(β)=Σ_{m≥1}(−1)^{m+1} p_m e^{mβ},`
and `D_n(β)=log7^n−log q_n(β)`. Hence
`D_n''(β)≥0 ⇔ q_n q_n''−(q_n')²≤0` (log-concavity of the alternating Ursell series `Q_n`).
So STAT-02's pinning convexity is an exact statement about the moment sequence p_m; the free cumulants κ_m(ν_n) are a noncrossing re-coordinatization of the same p_m. The `κ4(C5)<0` counterexample kills any attempt to prove `D_n''≥0` via free-infinite-divisibility / nonnegative free cumulants; any surviving proof must use the alternating sign structure (or a different transform).

**New statement (CH-09 candidate, equivalence/conjecture).**
Call "Ursell log-concavity": for every n and β in the convergence disc (or by analytic continuation), the series `Q_n(β)=Σ_{m≥1}(−1)^{m+1}p_m e^{mβ}` is log-concave. Then:
1. (exact equivalence) Ursell log-concavity ⇔ STAT-02's `D_n''(β)≥0` at all regular β.
2. (numerical evidence) Exact-coefficient checks at n=1,2,3 and β∈{0,.5,1,2,3,5} give `D_n''>0` (STAT-02 table), hence Q_n log-concave there.
3. (killed short proof) `κ4(ν_C5)=−25/16<0` and nonmultiplicativity `κ2(C5⊠C7)=−910≠280` refute FID/nonnegative-κ routes; no claim that `D_n''≥0` implies `κ_m≥0`.
The new content is the exact dictionary and the named log-concavity statement; no new bound on α or θ is claimed.

**Do-not-rebreak assumptions.**
- OPALG-03's positivity hope is REFUTED (κ4(C5)<0, κ2 not multiplicative); do not resurrect a "free cumulants nonnegative" route.
- The root measure is defined with equal weights 1/α; different weights give different cumulants. Recount the normalization discrepancy flagged by OPALG-03 (p3/p4=97/1133 exact vs the decimal pair 0.97, 0.924898 in WORKING_STATE:176).
- The series identity uses |e^β|<min r_j; the pinning formula at β→∞ needs analytic continuation / dominant-term argument, not termwise exponentiation. Do not interchange limits blindly.
- STAT-03 shows Newton/real-rootedness degree tests give lower bounds only, no upper bound on α; do not use roots for a degree bound.

**Kill test (KT-CH-09).**
- Compute the exact coefficient lists and verify `D_n''(β)>0` for n=1,2,3 at β=0,.5,1,2,3,5 (STAT-02 table: e.g. n=3 β=0 `D_3''/3=0.02575`; all positive). PASS = all positive; FAIL = any negative kills STAT-02 convexity conjecture.
- Verify the dictionary at small β: compare `Q_n(β)` from p_m with `q_n(β)=Σ k i_{n,k}e^{βk}/Σ i_{n,k}e^{βk}`; should match to floating precision inside the radius of convergence. Any mismatch kills the identity (unlikely).
- If testing a free-cumulant proof, compute κ4(C5) etc.; observed negative. Cost <1 s pure Python.

**path_to_theta.** None currently. Both pinning convexity and free cumulants are thermodynamic/root observables with no recorded link to an all-n upper bound below θ; the card's value is to prevent a wrong free-cumulant route and to rename STAT-02's conjecture in a way that can borrow analytic tools from OPALG. It could matter only if a non-perturbative theorem for D_n or Q_n yields Θ via Fekete/thermodynamic integration (no such link in the record).

**Why not analogy.** It is an exact formal power-series identity between two independently recorded transforms of the same coefficients, with a sign equivalence and a concrete kill (κ4(C5)<0). We reject the stronger "free cumulants are a new spectral point" claim as analogy-only.

---

### RANK 10 — CH-10: The 3.5 ceiling common core: rank–Crofton x Schatten-p x volume

**Seats / source cards:** W1-TENSOR-01 (crossing-wire SWAP rank–Crofton, H_f=3.5), W1-SPEC-03 (Schatten-p collapse F_p=|V|), W1-WILD-03 (geodesic/single-region volume ceiling (7/2)^n), W1-OPALG-01 (theta-body ceiling), W1-GEOM-02 (window doubling). **Frontier:** F1/F4. **Type:** calibration/no-go synthesis.

**Accepted-link anchors:**
- `CITE-TENSOR-SPEC-02`: W1-TENSOR-01 <-> W1-SPEC-03 (calibrates).
- `CITE-TENSOR-OPALG-01`: W1-TENSOR-01 <-> W1-OPALG-01 (calibrates).
- `CITE-WILD-SPEC-1`: W1-WILD-03 <-> W1-SPEC-03 (calibrates).
- `CITE-WILD-OPALG-1`: W1-WILD-03 <-> W1-OPALG-01 (calibrates).
- `CITE-WILD-GEOM-1`: W1-WILD-03 <-> W1-GEOM-02 (calibrates).
- `CITE-GEOM-COMB-03`: W1-GEOM-02 <-> W1-COMB-03 (extends).

**Formal shared structure.**
- OBJECT: three independent "local certificate" upper/lower bounds: (i) T-fitting tensor rank–Crofton `H_f(C7)=3.5` (SWAP gadget exact deficit `H^rk(X)−H^rk(I_X)=(√2−1)log_2((Q−1)/(2Q))<0`; `H^rk(E)=2log_2Q`); (ii) Schatten-p fitting `F_p(G)=|V(G)|` for all p≥1 (Theorem A); (iii) measurable regions `B_x` with equality volume b and multiplicity ≤2^n ⇒ `|C|≤(7/2)^n=3.5^n`.
- POSITIVITY SIGN: all three are upper-bound or lower-bound ceilings that are **at or above** θ; each attains a trivial local product value: `3.5>θ=3.317667`, `|V|≥θ(C7)`, `F_p(C7)=7`. The common sign is "cannot beat θ with a single-site/local-clique certificate."
- COMPLEXITY: exact local rank tables (Q=2..6), Schatten singular values, volume double count (Σ_x μ(B_x)=∫m≤2^n); all elementary.
- ARGUMENT SHAPE: local multiplicity 2 per coordinate (clique projection/rank cut) ⇒ product 7/2; no shared-correlation term.

**Transferred invariant.** The **local certificate ceiling** `3.5=7/2`: TENSOR-01's Crofton rank cost per wire cross-section, WILD-03's volume multiplicity `2^n`, and SPEC-03's trivial fitting matrix `I` all produce the same product `(7/2)^n` after optimizing the local parameter. More precisely, the equality cases are: cubes of side 2 (volume), Q→large rank-Crofton (per cut), and M=I (Schatten). The invariant is the per-coordinate factor 2, not a coincidence.
A transfer of the exact SWAP rank profile to the volume picture: the `2|2` adjacent cuts of a crossing-wire gadget give rank table (`Q^2,inom Q2,Q^2`) on H1 and (`Q^2,Q^2,1`) on H2, with total Crofton weight W=2; this is the rank analogue of the volume multiplicity bound. No new inequality below 3.5 is implied.

**New statement (CH-10, PROVED elementary unification).** Define a "single-site/local certificate class" to consist of (a) T-fitting networks whose price is a sum of per-site cut-rank contributions bounded by `2^{H}`, (b) fitting matrices with only singular-value/p-power information (Schatten p≥1), or (c) equal-volume measurable regions with clique multiplicity ≤2^n. Then for every certificate in the class the implied upper/lower bound on `α(C7^n)` is at least `(7/2)^n` (or `|V|` at |V| scale), hence **no member can prove `Θ(C7)<θ`**. To beat `(7/2)`, a certificate must couple at least three coordinates/sites (a genuine 3-point correlation term) or use a strictly sub-partition-rank invariant outside the local class. (This is a synthesis statement; the three component results are at recorded PROVED/NUMERICAL levels; no new numeric bound.)

**Do-not-rebreak assumptions.**
- The rank–Crofton identity `H^rk(X)<H^rk(I_X)` is about the *non-coherent* S5(b) SWAP gadget; it does not refute a coherent lower bound, nor does it construct a tensor spectral point.
- Schatten-p theorem is only for fitting matrices with `M_{xx}=1, M_{xy}=0` on nonedges; p<1 values are ≥θ but do not constitute a new point.
- Volume ceiling assumes equal volumes b and multiplicity ≤2^n; without the multiplicity condition the double count fails. It is θ-blind because 3.5>θ.
- GEOM-02's Brunn–Minkowski result and WILD-03's volume ceiling are no-go/calibration results; do not claim a new lower-bound construction from them.
- OPALG-01's theta-body domination is a CONJECTURE (missing L1); its ceiling is compatible with these 3.5 ceilings and does not prove them.

**Kill test (KT-CH-10).**
- Recompute the exact SWAP rank table for Q=2..6 and `H^rk` identities (TENSOR-01 Appendix A, <1 s, PASS all assertions; already run). Check `H^rk(X)<H^rk(I_X)` every Q.
- Recompute `F_p(C7)=7` for p=1,1.5,2,4 (SPEC-03 §6, <1 s); check Theorem A proof (trace + power mean) directly.
- Check `(7/2)/θ=1.05494387>1`; WILD-03 double count. Any counterexample to one of the three component identities kills the corresponding part; the unification itself is elementary, so no separate empirical kill.
- A genuine challenge: find a local certificate with factor <3.5 (would refute the claimed common ceiling, likely by breaking the multiplicity/isotropy hypotheses); none exists.

**path_to_theta.** No direct path: the card formalizes why the local certificate route is θ-blind and points to the only remaining ways (3-point correlations, sub-partition-rank invariants, or the F6 all-n C1). It is included to stop Wave-2 investment in rank-Crofton/Schatten/volume variants that cannot cross 3.5.

**Why non-obvious.** Three seats use unrelated vocabularies (tensor network rank–Crofton, Schatten unitarily invariant norms, GR volume packing) yet all obtain the same `7/2` ceiling from a per-coordinate clique multiplicity 2. The transfer is exact at the level of the factor 2 and the equality cases; no new theorem beyond the unified no-go.

---

### RANK 11 — CH-11: K-flat arithmetic: Fourier-support defect x Hasse norms x Fekete

**Seats / source cards:** W1-COMB-03 (weighted R0 defect, K-flat), W1-NUM-03 (D_pc/L_pc count-vector relaxation), W1-NUM-01 (Hasse-norm D_HN), W1-GEOM-02 (window doubling). **Frontier:** F5. **Type:** speculative relaxation/LP proposal (no precise theorem yet).

**Accepted-link anchors:**
- `CITE-COMB-NUM-01`: W1-COMB-03 <-> W1-NUM-03 (extends).
- `CITE-GEOM-NUM-02`: W1-NUM-01 <-> W1-GEOM-02 (extends).
- `CITE-GEOM-COMB-03`: W1-GEOM-02 <-> W1-COMB-03 (extends).
- `CITE-CONIC-NUM-01`: W1-CONIC-01 <-> W1-NUM-01 (extends).
- `CITE-GEOM-NUM-01`: W1-GEOM-01 <-> W1-NUM-03 (extends).

**Formal shared structure.**
- OBJECT: the cyclotomic Fourier values `α_ξ=|hat 1_S(ξ)|²` at `ξ∈Z7^n`, and the special support box `K_n={0,±1,±2}^n` (where the product eigenvalues `L(k)=∏λ_{k_i}>0`). COMB-03: `D(S)=Σ_{k∈K_nsetminus0}p(k)`, `δ=1−M/θ^n=Σ_{K_nsetminus0}L(k)p(k)`, `λ_2^nD≤δ≤λ_1λ_0^{n−1}D`; NUM-01: each α_ξ is a norm `N_{L/K}(z(ξ))` and satisfies Hasse local conditions at every place; NUM-03: count-vector relaxation `D_pc` and Fekete limit `L_pc`.
- POSITIVITY SIGN: `D(S)≥0` (a defect), Hasse symbol `(α_ξ,−7)_v=+1`, LP nonnegativity of a_d. All are necessary conditions for a code's Fourier profile.
- COMPLEXITY: K_n has 5^n frequencies; D_HN LP rank 5 at n=2; D_pc supermultiplicative; HN norm tower `D_pc≤D_HN≤θ^n`.
- ARGUMENT SHAPE: weighted identity + eigenvalue bound ⇒ defect; local-global norm constraint; Fekete supermultiplicativity.

**Transferred invariant.** The **K-flat defect D(S)** restricted to the support box, and the **norm class** of each `α_ξ`. Candidate new invariant: the K-box Hasse constraint: for a profile `α` of size M, require `Σ_{K_nsetminus0}L(k)α_ξ/(7^nM)=δ` etc. and require HN local symbols for every ξ∈K_nsetminus0. This is not known to contain code profiles at theta rate, and the needed link is missing.

**New statement (CH-11, exploratory; NOT claimed as a theorem).**
Define `D_HN^K(7,n)` as the maximum M for an HN profile (NUM-01) whose Fourier support lies in K_n (or with at most ε mass outside K_n), and let L_HN^K be its Fekete rate. Questions:
1. Is `D_pc^{K}(7,n)≤D_HN^K(7,n)≤θ^n` and is L_HN^K<θ? (If yes and any code near theta can be rounded to a K-box HN profile, Theta<θ; the rounding/transfer is the missing lemma.)
2. The counterweight: COMB-03 corrected FC-1/CJ-3: the rate-theta⇒K-flat implication is REFUTED as an inference from R0; `D(S)≤δ/λ_2^n` diverges for subexponential δ. Therefore an arithmetic K-box bound must supply a **rate-to-defect transfer** `D(S_n)≤g(δ_n)` with `Λ_n g(δ_n)=o(δ_n)`, which is OPEN even without HN.
3. A finite test: on the 1016 33-code orbits, D ranges [0.05022,0.07744] (all >0); no exact K-flat independent set at any n (D>0 theorem). Any candidate K-box relaxation should reproduce this separation rather than claim D=0.
Status: only a numbered research question; no new bound claimed.

**Do-not-rebreak assumptions.**
- COMB-03's correction: `D≤δ/λ_2^n` does NOT force K-flatness at theta rate; `λ_2=0.753<1`. The 1016-orbit D>0 spectrum is real and the R0 identity W=δ holds to 1e−15.
- Hasse norm is a thin infinite-index condition; no archived validation of the local-norm checker at n=2 (experimenter caveat), so an HN admissibility claim needs exact local symbol verification.
- D_pc is supermultiplicative, D_HN is supermultiplicative; D_pc is not submultiplicative. Do not infer L_pc<θ from a finite tooth.
- GEOM-02's BM/Kneser result already closes Euclidean small-doubling and finite-torsion window shapes to discrete Bohr sets; do not reopen cut-and-project as a new escape.

**Kill test (KT-CH-11).**
- Check the finite n=2 K-box LP: add `α_ξ=0` outside K_2 and HN local conditions to the rank-5 Delsarte polytope; solve exact/rational with local norm checker. PASS = a strict new cut (size≤10 or infeasible at M=11); FAIL = HN-admissible profile exists at M=11 or the K-box includes all LP feasible points. Cost: small LP + exact norm tests; the full rational search is non-trivial (NUM-01's open leaf).
- For the rate-to-defect transfer: attempt to extend COMB-03's 1016-orbit D distribution to d=4..7 witnesses and check if any sequence approaches D→0 while δ→0; W1-COMB already reports d4–d7 witnesses D=.066,.059,.038,.020 (D/δ=.61,.67,.23,.12) slowly decreasing; a theta-rate sequence with D→0 would kill KF, not the arithmetic relaxation.
- No claim is passed until a precise theorem is written; this card is deliberately lower-ranked and may be dropped.

**path_to_theta.** Only a conditional possibility: if `L_HN^K<θ` AND a rate-to-defect transfer from K-flat near-θ profiles exists, then Theta<θ. Neither is established; the K-flat inference is known false from R0, so this should not be sold as a ready route.

**Why non-obvious.** COMB-03's Fourier defect and NUM-01's Hasse norm are accepted-linked through different seats (COMB↔NUM-03 and GEOM↔NUM-01), but their intersection has not been written. We mark it as a low-confidence seed because the missing transfer is exactly the obstruction COMB-03 recorded.

---

### RANK 12 — CH-12: G2 no-go envelope: the certificate classes already excluded at s=3/5

**Seats / source cards:** W1-GAME-01 (CE/CCE LP collapse), W1-TCS-01 (Polya boundary), W1-CONIC-01 (single Schur failure / face-Schur), W1-SPEC-01 (single-Schur inertia), W1-LOGIC-01 (NS barrier), W1-TCS-03 (odd-cycle closure), W1-GAME-02 (interpolation unsound). **Frontier:** F2/F5. **Type:** synthesis/no-go envelope.

**Accepted-link anchors:**
- `CITE-CONIC-GAME-01`, `CITE-TCS-GAME-01`, `CITE-TCS-CONIC-01`, `CITE-LOGIC-TCS-01`, `CITE-LOGIC-TCS-02`, `CITE-GAME-SPEC-02`.
- (All are two-way accepted; see individual cards for endpoints.)

**Formal shared structure.** All objects are certificates for the same n=2 G2 matrix `A_s=W_s^{⊗2}−m_cand(s)J49` at s=3/5 (or its LP relaxations), and each fails a distinct positivity/convexity test:
- K2 SOS degree-8 dual gap `m_cand−K2^*=1.35e−4` (K2*=0.093122280 < 0.093257070);
- DNN 0.090851972, K1 0.092765171;
- single pseudoinverse Schur complement 19 negative eigenvalues (eigmin −2.1157553);
- CE and CCE LP optima both `−m=−0.09325707016762994` (proved collapse);
- Polya/Handelman nonnegative coefficient cone: no degree r (proved);
- odd-cycle closure: 49/3=16.333>θ²=11.006915; rank-1 Chvatal closure no engine (CG identification conditional on external theorem);
- Boolean NS degree barrier: fixed-degree NS vacuous (d≥α+1; independent of G2);
- geometric spherical LP on Fourier embedding unbounded (W1-GEOM-03): +∞.
**Transferred invariant:** the **strict gap value** of each certificate class at s=3/5, normalized as a sign pattern (all fail the same "reach m_cand" predicate). The new statement is an enumerative no-go envelope: any successful G2 proof must use either active-face nonconvex elimination (CONIC-01 / CH-01) or a proof system outside the listed classes (extension variables, cutting planes beyond rank1, nonlinear positivity). No single listed class is sufficient.
This is a synthesis of known results, not a new theorem; it is useful as a wall map to prevent Wave-2 re-investment.

**Do-not-rebreak assumptions.** Do not re-run K2, DNN, single Schur, Polya at exact threshold, CE/CCE LP, or rank-1 CG expecting G2; all have recorded kills. Do not treat CG identification as archive-PROVED (external Gerards–Schrijver conditional). Do not equate the probabilistic existence of an unspecified non-SOS proof system with a construction.

**Kill test (KT-CH-12).** Any new certificate not in the list: apply the six numerical values/gaps exactly; if it reaches m_cand at s=3/5 or returns a valid dual ≤m_cand, the envelope is beaten (a result, not a refutation). Already-run controls: CE LP returns −m, Schur 19 negatives, K2 gap, Polya degree-8 witness, triangle counts 196. Cost <5 s total for recheck of recorded values.

**path_to_theta.** None by itself; it directs the only remaining finite G2 route to CH-01. It also supports the overall conclusion: G2 is a genuine barrier that has resisted seven independent certificate classes; any claimed G2 proof must exhibit a new certificate type or a complete active-face tree.

---

## 3. REJECTED ANALOGY-ONLY PAIRS (recorded, not ranked)

The following pairs have accepted or plausible links but fail the Chimera test: no faithful object correspondence, no transferred invariant, or no falsifiable new statement. They are recorded so the team does not relabel them as chimeras.

| # | pair | why linked / tempting | rejection reason |
|---:|---|---|---|
| R1 | W1-WILD-02 causal-order comparability x W1-COMB-02 flag-algebra LP | accepted `CITE-WILD-COMB-2`; both finite structural obstructions to an antichain-width bound | no common object/invariant; one is a perfect-graph/transitivity obstruction, the other a 20-var LP value θ²; no transfer or new inequality. Analogy-only. |
| R2 | W1-WILD-03 volume ceiling x W1-GEOM-01 3-point recoupling | both "geometry", both upper-bound 3.5/3-point; accepted `CITE-WILD-GEOM-1` is with GEOM-02 | words "spherical/volume"; no shared sign formula or invariant; WILD-03's multiplicity 2^n has no 3-point recoupling content. Analogy-only. |
| R3 | W1-WILD-01 holographic MMI x W1-IT-03 FI-4 Shearer defect | accepted `CITE-WILD-IT-1` (extends) | both are entropy inequalities but WILD-01a is REFUTED; FI-4 is θ-strength; no new combined inequality or LP certificate. The real transfer is empirical via CH-06, not a spectral/entropy dual. |
| R4 | W1-TENSOR-03 border-subrank x W1-CONIC-03 type-symmetric story | accepted `CITE-TENSOR-CONIC-01` (calibrates) | both are "non-conic escapes" only; no same object/positivity sign; "escape" is a taxonomy label, not a mathematical invariant. |
| R5 | W1-STAT-03 Newton degree test x W1-OPALG-03 free cumulants | accepted `CITE-OPALG-STAT-01`; both use independence-polynomial coefficients/roots | no transformed inequality; Newton gives lower bounds only and free cumulants are a different transform. The useful exact dictionary is with pinning (CH-09), not with the Newton no-go. |
| R6 | W1-GEOM-02 window doubling x W1-NUM-01 Hasse norms | accepted `CITE-GEOM-NUM-02` (extends) | "arithmetic geometry" word overlap; Brunn–Minkowski/Kneser and Hilbert-symbol local norms share no invariant, no additive-combinatorial map. |
| R7 | W1-TCS-03 odd-cycle closure x W1-COMB-02 triangle LP | accepted `CITE-TCS-COMB-01` (extends) | two finite-n relaxations both above θ²; comparing their values is calibration, not a transferable mechanism. No common variable space or proof. |
| R8 | W1-GEOM-03 spherical LP unbounded x W1-TENSOR-02 Escape C g_lambda | accepted `CITE-GEOM-TENSOR-03` (calibrates) | both are F1 candidates, but one is a no-bound LP on Fourier embedding, the other is an abstract spectral-point ansatz; only shared calibration tests (W32.3), do not constitute a mechanism transfer. |
| R9 | W1-LOGIC-03 two-point functor collapse x W1-WILD-02 comparability | accepted `CITE-WILD-LOGIC-1` (extends) | both are no-go categorical/order statements; no invariant that is computed on both sides; "coherent configuration vs partial order" is vocabulary, not an exact equivalence. |
| R10 | W1-OPALG-01 tracial theta-body ceiling x W1-GAME-03 replica-symmetric overlap | accepted `CITE-OPALG-GAME-01` (calibrates) | both involve "stability/ceiling" at θ but different objects (tracial moment SDP vs KKT pair law); no shared formula or sign transfer. |
| R11 | GAME-02 E4 counterexample => kills TENSOR-02 g_lambda | tempting transfer of a soundness kill | FALSE naive transfer: g_lambda is additive, `g_λ(E4)=2g_λ(G_2)=4=α(E4)`. E4 does not kill g_lambda; the correct soundness test is on circular graphs (CH-04). Recorded as a corrected non-chimera. |
| R12 | W1-TENSOR-01 rank-Crofton x W1-WILD-03 volume only (without the SCHATTEN/Spec bridge) | both 3.5 ceiling | the equality 3.5 is not by itself a mechanism; only the three-way unification CH-10 with the per-site multiplicity invariant is retained. Without invariant, analogy-only. |
| R13 | W1-CONIC-01 face-Schur x W1-TCS-01 Polya boundary (as an equivalence) | both G2 proof obstacles; accepted `CITE-TCS-CONIC-01` | they are complementary, not equivalent: one reduces to extra face convexity, the other proves no coefficient positivity at the boundary. The valid transfer is quantitative (CH-08), not an identification. |

---

## 4. SYNTHESIS-RUN CHECKS AND EXACT VALUES

1. **1016-orbit MMI test (new, CH-06).** For all 1016 Aut(C7³)-orbit representatives of maximum 33-codes, uniform-code MMI at partition (1,1,1) is negative: min −0.9683623677, max −0.1192969558, mean −0.5384847293, 1016/1016 negative. Decoding follows COMB-03's convention: row[3:10] are seven 49-bit masks; bit b in mask s is word `(s,b//7,b%7)`. Code H(js)=log33−Σ_v v log v /33. Runtime <2 s pure Python. This is a NUMERICAL synthesis test (not an independently verified theorem); it complements W1-WILD's 28-code kill and its 31-code positive value.
2. **Polya quantitative constants (CH-08).** From TCS's exact S20 data: m=143104/1534511, C_ii=1391407/1534511 for all i, p* common denominator D=6,138,044, S=Σ C_ii p_i=1391407/1534511. At δ=1e−7, k=D=6,138,044, coefficient sign factor k[δ(k−1)−S]=−0.29293863<0; degree = k−2=6,138,042. First qualifying threshold δ<S/(D−1)=1.47725086e−7. Formula verified against TCS's degree-8 witness: q(α)=−55189734/7672555 and coefficient −445050014976/1534511.
3. **TDD margin values (CH-03).** From IT-01 recorded n=2/n=3 data: n=2 s=.60 C1=.260627141366, E/n=.149904377, margin .110722764; n=3 33-code C1=.230685610836, E/3=.144458766, margin .086226845. n=1 s=.56 C1=.20045 vs E=.23379, s=.60 .21082 vs .22996: n=1 counterexample establishes the n≥2 scope.
4. **All other numbers** are quoted from the source W1 memos at their recorded status (NUMERICAL/CONDITIONAL/PROVED); they are not re-verified here. The exact references in each card are the W1 card IDs and cite IDs.

---

## 5. WHAT THE RANKING RECOMMENDS FOR WAVE 2

- **Build CH-01 first** as a proof-engineering exercise: a complete rational face/inertia/interval tree for the 49-variable G2 gate is the only path with an existing exact finite leaf and the best-bet chain behind it. The kill is cheap and the audit is unambiguous.
- **Build CH-02 as the main computational bet on F3:** simultaneous parity x D7 wr S2 block reduction is the cleanest way to make Gamma3 sparse; it uses corrected REP-01 numbers and exact CONIC-02 partitions, and the kill test is a finite character count plus one block SDP.
- **Treat CH-03 as the highest-value all-n conjecture** (but note the n=1 caveat): a proof of `C1≥E/n` for n≥2 would settle both C1 and pressure concavity; a counterexample kills a clean strengthening without killing LC.
- **Run CH-04's soundness test before investing in CEL:** GAME-02's lesson is that window signs do not imply soundness; the correct circular-graph test is finite and can kill the ansatz. Do not repeat the invalid E4 transfer.
- **Kill CH-06's high-rate MMI assumption now:** the 1016-orbit result shows all maximal n=3 codes have negative MMI; if Wave 2 wants a holographic route it must justify a threshold at larger n or abandon MMI.
- **Leave CH-08/CH-09/CH-10/CH-11/CH-12 as calibration/no-go work**, not as core corridor bets. They are rigorous but their path_to_theta is empty or indirect; CH-08 is a clean exact theorem candidate and CH-10 is a useful wall map.

---

## 6. HONEST LIMITS / UNRESOLVED

- This is a cross-pollination synthesis, not a verified claim admitted by CRO. Every new statement beyond the source cards (CH-01 disjunctive certificate calculus, CH-02 double-symmetry block statement, CH-03 TDD, CH-04 soundness condition, CH-05 β3=L3, CH-07 dichotomy, CH-08 quantitative Polya lemma, CH-09 dictionary, CH-10 unification, CH-11 question) needs independent referee replay before any ledger entry.
- The link audit is based on the 14 memos' message-level accepted states; `crossref_graph.jsonl` was not present in the workspace at read time, so CRO still must record and confirm edges. No one-sided/pending cite was counted.
- CH-06's 1016-orbit MMI computation is a new NUMERICAL result; it has not been independently replicated or converted to exact integer inequality for all orbits. The sign is far from zero (max −0.1193), so floating-point ambiguity is negligible.
- The source W1 files contain several known provenance caveats (archive-index host issues; unverified F3 counts; the OPALG p3/p4 decimal discrepancy; TCS's external Gerards–Schrijver reliance). They are preserved; no card uses a forbidden/one-sided citation as an anchor.
- No corridor movement; the truth anchor is unchanged; no commit was made; only this file was written.
