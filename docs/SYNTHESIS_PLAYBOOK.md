# Synthesis Playbook — Open Seams & Cross-Angle Invention Protocol

**Updated** 2026-12-28
**Purpose:** Turn 101 obstruction records and 100+ archived campaigns into **new mathematics** rather than repeated rediscovery. Read [`docs/MATHEMATICAL_ATLAS.md`](MATHEMATICAL_ATLAS.md) for what is proved/closed, and run [`scripts/atlas_query.py`](../scripts/atlas_query.py) + [`scripts/archive_search.py`](../scripts/archive_search.py) before starting any computation.

---

## 1. The 4-Step Mandatory Invention Protocol

Before proposing a conjecture, writing a script, or spawning agents:

1. **Dual Lookup (0 context bloat):**
   ```bash
   python3 -B scripts/atlas_query.py --open-seams
   python3 -B scripts/atlas_query.py --search "<mathematical primitives>"
   python3 -B scripts/archive_search.py "<candidate name AND underlying primitives>"
   ```
   Check both your terminology *and* the underlying mathematical object (e.g., searching `"Galois unit"` AND `"algebraic norm"` AND `"Liouville"` catches `Thm S42`).
2. **State the Exact Assumption Broken:**
   Write one sentence before any code runs: *"This escapes Bucket(s) `[X, Y]` because it drops/breaks assumption `[A]`."* If no closed assumption is broken, **do not run it**.
3. **Run the Calibration Quartet (`scripts/calibration_suite.py`):**
   Verify `W32.3` ($\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$), `C_5` non-overkill (incl. nonlinear keyed-flat $C_5^4$), `G0`/`A38-3` ghost-and-null separation, and Haemers $G_{27}$ ($\le 7 < 9$).
4. **Verify Independently (Zero Shared Code):**
   Run standalone verifier scripts with `python3 -B -W error`, exact `Fraction` / dual-solver checks (`CLARABEL` + `HiGHS`/`SymPy`/CP-SAT), and label every claim honestly (`proved (Lean)`, `proved (written)`, `computer-assisted (exact)`, `numerical`, `refuted`, `conjecture`).

---

## 2. Five open questions and the S5 closeout

*(Machine-readable mirror: `python3 -B scripts/atlas_query.py --open-seams`)*

### `S1` — Sharpness via actual sets or an entropy floor above $u_1$

- [Move 100](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/README.md) is primary. [B97](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HISTORY.md) requires changing the window for exchangeable conditional pair draws. [B98](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SIGNS.md) excludes aggregate sign information alone. [B99](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G44.md) permits jumps of observed distances. [Interpolating certificates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ADAPTIVE.md) reaches 1% on all pairs. [B100](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TREE_LAWS.md) hides all eight divergences. Use [adaptive query fibers](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRANSCRIPT.md) on strict records. [Fixed site menus](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHUFFLED.md) can miss the gain. [B101](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FIBERS.md) requires global separation. Test [joint cut prices](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/JOINT.md) on [common candidates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/UNIFORM.md). [B96](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PLANTED.md) and [channel comparison](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PAYMENT.md) limit label matching. [B91](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SWITCH.md) excludes fixed width at positive cut density in any ordering. Use [selective erasure](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RECORD.md) on minimal partial codes. Minimize word count before incidences and length to split [assignment components](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/REASSEMBLY.md). [Private sites](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RECYCLE.md) can pass every separate test. Use [observer decoding](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OBSERVER.md) for partial words. [Independent branches](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BRANCHES.md) force mutual threes. [Translation](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHIFT.md) keeps the separators from a common start localized. [B93](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CLOSURE.md) handles unfiltered counts. [B94](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CEILING.md) limits identical redraws. [B95](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DETECT.md) defeats the raw comparison on controls. [Match blocks](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ADAPT.md) or use [conditional role divergence](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HIDDEN.md) to [predict a missing block](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BATCH.md). [Spectral estimates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PRESSURE.md) exclude product transport at theta rate, but translated covers can force high moments on a given cut. Use [two-sided certificates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FACTOR.md) at unrestricted width. [B92](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SPLIT.md) requires going beyond disjoint projections on a prescribed sublinear scale.
- [Move 99](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/README.md) remains available. [B90](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/ORDER.md) defeats a predetermined greedy order. Bound [average discrepancy](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/POSTERIOR.md) across intersecting lines on an actual code. Use the pentagon at its own critical noise.
- [Move 97](../research/08_open_exploration/2026-12-27_move97-localized-extraction/README.md) closes the cheap extraction target (B53). B54 rules out the proposed full-line margin on near-rate sequences. [B55](../research/08_open_exploration/2026-12-27_move97-localized-extraction/REPLACEMENT.md) excludes the two local replacement families as a sufficient repair. The optimizer-only case is open.
- [Move 96](../research/08_open_exploration/2026-12-27_move96-tilted-activity/README.md) proves a reduction to maximum weighted row sums on distinct words. At the M80 tuning, regularized tilted activity is exactly a multiple of the unconstrained energy exponent. It vanishes at the endpoint even for uniform laws.
- **Target.** Bound $(H(p)+\log m_n(s))/n$ below by one positive constant for every global minimizer, every $n$ and one fixed nondegenerate interval in $(u_1,1)$. See the [interval argument](../research/08_open_exploration/2026-12-18_c1-sp-stress-test/README.md).
- **Scope.** Endpoint positivity of entropy or $R_\varphi$ still requires transfer uniform in $n$. Random subsets defeat the old fixed-slack proxies, and [M86](../research/08_open_exploration/2026-12-26_move86-wiles-phi1-analytic-nogo-and-supercritical-log-supersaturation-c7n8/PROOF_NOTE_M86.md) supplies a mixture obstruction. A local KKT counterexample alone cannot refute a statement about global minima. The [board](RESEARCH_BOARD.md) derives the weaker positive-measure condition.

### `S2` — Asymptotic scaling of three-color tracial NPA-2
- **Open.** Continuous pseudo-moment feasibility at a single power would lower-bound the supremum of relaxed roots. The reported $505^{1/3}$ would exceed 7 and still fall below 9. The numerical thresholds, product closure and passage to a limit need separate proofs.
- **Starter artifacts:** [`2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift`](../research/08_open_exploration/2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/README.md) · [`exp206`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp206_rationalize_alphaq_c7sq_10.py) · [`exp211`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp211_rationalize_alphaq_c7cube_35.py).

### `S3` — Global Non-PSD / Non-Positive-Map / Non-Rank Vrana Spectral Point
- **Branch:** Upper ($\Theta(C_7) < \vartheta(C_7)$)
- **Exact statement:** Define a **globally valid** (all graphs $G$) $\boxtimes$-submultiplicative functional or convex-corner family $C(G)$ escaping **all three** structural locks simultaneously:
  - Bucket 16 (submodular dimension rank $\ge 3.5$),
  - Bucket 38 (no $CP_n \subseteq K_n \subseteq S_+^n$ or $S_+^n \subseteq K_n$ sandwich),
  - Bucket 39 (no finite positive-map family $\mathcal{PSD} + \sum (\mathrm{id}\otimes\Phi_j^*)(\mathcal{PSD})$).
- **Least falsifier:** `scripts/calibration_suite.py`, $P_6 \Leftrightarrow \overline{K_3} = 3$ (Bucket 37), and $H_8 \le C_7$ pinch `3.301694` (Bucket 43).
- **Starter artifacts:** [`curvature-asymmetry/README.md`](../research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md) · [`APPEND_02_AGY.md`](../research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md).

### `S4` — $\vartheta$-Tightness of the 49-Vertex Quotient Graph $Q_H$ & High-$d$ Lower Bounds
- **Branch:** Equality / Lower ($\Theta(C_7) = \vartheta(C_7)$)
- [Move 98](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/FIBERS.md) allows partial cosets. [B56](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/EXTRACTION.md) requires exponential trellis width in every order for a single parity to permit exponentially small relative independence. [B57](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/SECTORS.md) permits [fixed product bias](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/PRODUCT.md) across all lengths. Test [complement theta on actual supports](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/SUPPORT.md). Track absolute rate separately from the graph representation. Dense fibers already require near-full fractional Haemers rank in characteristic seven.
- **Exact statement:** $Q_H$ has $\vartheta(Q_H) = \vartheta(C_7)^3/7 \approx 5.216755$ and exact $\alpha(Q_H^2) = 21$. Determine whether $\Theta(Q_H) = \vartheta(Q_H)$ (which proves $\Theta(C_7) = \vartheta(C_7)$ one-way). Separately, verify or extend row-dependent substitutions beyond `d=700` (`3.2588407547461085`).
- **Least falsifier:** Any sub-$\vartheta(Q_H)$ multiplicative bound kills $\Theta(Q_H) = \vartheta(Q_H)$ **only** (it does **not** prove $\Theta(C_7) < \vartheta(C_7)$, because the implication is strictly one-way: $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$); conversely, $\alpha(Q_H^k)^{1/k} \to \vartheta(Q_H)$ settles $\Theta(C_7) = \vartheta(C_7)$ outright.
- **Starter artifacts:** [`PHASE9_SYNTHESIS.md`](../research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PHASE9_SYNTHESIS.md) · [`2026-12-21_144agent-lower-and-quantum-breakthrough`](../research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/README.md).

### `S5` — Coupled $\vartheta_3^{S_3}$ Asymptotics & Unrestricted $\alpha^*(C_7^{\boxtimes 2}), \alpha^*(C_7^{\boxtimes 3})$ — **CLOSED (2026-12-27)**
- **Branch:** Quantum / Moment Boundary — **both `(a)` and `(b)` closed**
- **Exact statement:**
  - **(a) [PROVED 2026-12-27]** Full two-sided $M_{\bar{0}}(\beta) \succ 0$ and all 8 Boolean 3-point inequalities proved for **all $d \ge 1$** on $C_7$ ($\beta_7 = 0.591009$) and $C_5$ ($\beta_5 = 0.723607$), establishing $\vartheta_3^{S_3}(C_7^{\boxtimes d}) \ge \beta_7\,\vartheta(C_7)^d$ and closing Bucket 44 without vertex deletion ([`2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof`](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md)).
  - **(b) [CERTIFIED 2026-12-27]** Unrestricted $\alpha^*(C_7^{\boxtimes 2}) = 10$ and $\alpha^*(C_7^{\boxtimes 3}) \le 35 < 36$ certified via exact rational rescaled degree-3 NPA-2 Farkas duals ([`C7^2`](../research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/README.md), [`C7^3`](../research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/README.md)).

### `S6` — Proportional-Rank Mixed Kernel (Track M) & Weighted $C_5$ (Track W)
- **Branch:** Upper (Non-Conic / Type-Adaptive)
- **Exact statement:**
  - **Track M:** For $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ ($k/d \to \theta$), is $\theta \mapsto \log \Theta_{\mathrm{mix}}(\theta)$ strictly concave below $\log\vartheta(C_7)$ for some $\theta \in (0,1)$?
  - **Track W.** [Step 19, D2](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/r3_dual_prover.md) gives $P^*=C_5[359,19,8,8,348]\le H_6[w]\le C_7^{\boxtimes5}$. Weighted equality on $P^*$ implies $\Theta(C_7)\ge 3.2589102$. An upper bound of 367.549380 on $H_6[w]$ implies a weighted gap on $P^*$. A gap on the smaller graph cannot by itself upper-bound the larger graph.
- **Starter artifacts:** [`PLAN.md`](../PLAN.md) · [`2026-12-18_trackw-smalltype-lp`](../research/08_open_exploration/2026-12-18_trackw-smalltype-lp/README.md) · [`2026-12-18_weighted-c5-type-adaptive`](../research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md).

---

## 3. Historical cross-angle suggestions

Check these historical suggestions against the latest campaign index before reuse. Move 9 already examined the quotient square.

| Cross-Angle Pair | Artifact A | Artifact B | Original question or qualification |
|---|---|---|---|
| **Quantum × `u1`-Face** (`S2 × S1`) | Exact-$\mathbb{Q}$ zero-$t$ duals of [`exp206`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp206_rationalize_alphaq_c7sq_10.py) & [`exp211`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp211_rationalize_alphaq_c7cube_35.py) (Bucket 49) | `u1`-face $\mathcal{P}_n = \Delta \cap \ker(A_n)$ (`B_0=0`) & `R_\varphi` (Bucket 45) | Extract the exact dual matrix $Z_a, Z_b, Y_j$ structure from `exp206`/`exp211` (all 35 / 406 3-color $t$-coeffs $= 0$!) and check whether restricting `exp206`/`exp211` to synchronous $B_0$-free distributions gives a **tracial collision bound stronger than $R_\varphi$**, or an algebraic $d$-inductive certificate. |
| **Track M × `u1`-Face** (`S6 × S1`) | $L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ mixed kernel | Exact hitting-plane crystals on $\mathcal{P}_n$ (`n=3, 6, 9, 12`) | $L_{u_1}$ *is* the `u1`-face kernel; evaluate $\Psi_{d,k}$ explicitly on mixed products of `C_7` and `u1`-face minimizers to test whether proportional $k/d$ avoids Bucket 27's fixed-$k$ collapse. |
| **Exact-$\mathbb{Q}$ `alpha_qc` × Quotient `Q_H`** (`S2 × S4`) | 3-color tracial NPA-2 (`exp206`/`exp211`) | 49-vertex $Q_H$ ($\alpha(Q_H^2) = 21$, $\vartheta(Q_H) = 5.216755$) | Check whether synchronous $\alpha_q(Q_H) < \vartheta(Q_H)$ or $\alpha_q(Q_H^2) = 21$ (vs $\vartheta^2 = 27.21$); also compare `Q_H` symmetry with `H_8` (`Bucket 43`) to constrain $\Theta(Q_H)$ from both sides. |
| **Exact-$\mathbb{Q}$ `alpha_qc` × Coupled $\vartheta_3^{S_3}$** (`S2 × S5`) | `exp206` ($d=2$, `k=11` refuted) + `exp211` ($d=3$, `k=36` refuted) | Bucket 44 `F_del` counterexamples (`Circ(45;{1,13})`, `Circ(47;{1,13})`) | Test whether the synchronous 3-color tracial NPA-2 bound **also** violates `F_del` on those exact two circulants — diagnosing whether Bucket 49 avoids uncoupled conditioning asymptotically. |
| **Track W × tracial bounds** | Weighted pentagon | B49 | A finite exclusion would need an asymptotic argument and a separate transfer to $H_6[w]$. |
| **Buckets 16+38+39 Escape Audit** (`S3`) | Universal Positive-Map Factorization (Bucket 39) & Sandwich Kill (Bucket 38) | Submodular Haemers floor (Bucket 16) | Reverse-engineer a **necessary axiom** of any object outside all three (infinite-dim / non-conic / non-submodular) and test minimal counter-models directly against $P_6=3$, $H_8=3.301694$, and `W32.3`. |

---

## 4. What NOT to Redo (Quick Anti-Loop Check)

Never launch a fresh run on any of these without explicitly stating a new broken assumption:
- `F_p` Haemers / `minrk` over any field, division ring, or $\mathrm{II}_1$ factor (Buckets 2, 16, 46).
- Any PSD / positive-map / sub-PSD / super-PSD / operator-space cone (Buckets 3, 4, 10, 13, 15, 29, 32, 33, 38, 39).
- Galois norms `N(xi)`, `S_3(d)` counts (`Lemma C1`), `A_2` unit-lattice (`Thm S42`), or `Q_d=0` box searches (Buckets 9, 22, 50).
- `R_full`, `R_J`, `R_2`, Gibbs-CE, SDPI, or linear `F_2` recurrence finite searches (Bucket 45).
- Linear $P_\lambda$ perturbations or clique-space `W`-matrix / `C_Schur` duals (Buckets 36, 37, 43, 47).
- Constant-level `k=O(1)` uncoupled Lasserre/Terwilliger SDPs or 2-point LP cuts (Buckets 20, 25, 26, 27, 41, 42).
- `max|F|^2/M^2 == 1` as a standalone $C_5^4$ rigidity/Wiles Frey target, magnetic circulant inertia (`5.8677`), naive Alon–Tarsi (`chi_f=3.5`), raw product-formula Galois bound (`2.6039^d`), single-mode $\Delta(\mathbb{Z}_7)$ threshold $\tau_7=0.692021$, and naive `g7`/`g8` ghost vanishing (Move 93).
- Chiral bispectrum `imag_frac > 0`, `|I - I| != |I + I|`, non-circulant Hermitian inertia on $C_7$ (`5.0688`), factored $\overline{T}_{\mathrm{Gal}}^{\otimes d}$, and naive `avg k_3 = O(1)` (Move 94: `2,180/2,330` switched $C_5^4$ 25-ISs are chiral with `max = 0.1436 > 5×C_7^4`!). **What still separates all $C_5^{2k}$ codes from $C_7^n$:** universal $v_1 \equiv 1$ & $v_2 \equiv 1$ (`S_{2col}`), low additive energy (`E/M^2=4.49` vs `21.43–258.06`), and `W_+` positive bias (`0.500→0.756`) / `N_tr` cubic norm sum (`202×` DC at $d=8$).
