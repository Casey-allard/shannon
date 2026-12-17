# Shannon $\Theta(C_7)$ — Living Working State

*This is the single compact working-memory anchor for `/home/callard/shannon`. Full 50-campaign / 4,145-file history (`.md`, `.lean`, `.tex`, `.py`, `.cpp`, `.cu`) lives at zero context cost in `memory/ARCHIVE_INDEX.sqlite` and is queried on demand via `scripts/archive_search.py`.*

---

## 1. Ground Truth & Calibration Compass

- **Target:** Exact asymptotic Shannon capacity $\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$.
- **Certified Corridor (UNCHANGED through Stage 41, commit `3fae8c6`):**
  - Pure-kernel Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, read-only): `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954`
  - Independently audited `d = 700` `C23` lower checkpoint (`500,650,591` pairs verified `0` conflicts): `3.2588407547461085 < Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1 + cos(pi/7))`
- **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**
- **Calibration Quartet (Diagnostic Compass — test new ideas here FIRST):**
  1. **`W32.3` Complement-Sacrifice Window:** Any multiplicative $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST place $\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5} \approx 2.236067978]$.
  2. **Gate `G1` ($C_5^{\boxtimes 2m}$ linear AND nonlinear keyed-flat):** Must NOT over-kill $C_5$ (`Theta(C_5) = sqrt(5)` is exact even on nonlinear keyed-flat $C_5^4$ codes).
  3. **Ghost `G0` & Null `A38-3`:** Upper bounds must separate exact zero-conflict `{0,1}` codes from positive-conflict flat random ghosts (`G0`); empirical code patterns must beat size-matched random-MIS nulls (`A38-3`).
  4. **Positive Control (`Haemers G_27`):** `Theta(G_27) <= 7 < 9 = vartheta(G_27)` (known gap; `alpha(G_27^n) <= (7^n + 5^n)/2`, Stage 41 `Thm CS41-G27-Inertia`).

---

## 2. Diagnostic Map of Prior Mechanisms (Which Hidden Assumption Must Break!)

*Diagnostic map ONLY — never a stop sign. Always query `scripts/archive_search.py "<terms>"` to inspect the exact prior stage before building on or mutating any family below.*

1. **Constant-Degree Positivity / SDP / Quantum-Sound Relaxations (`-> vartheta` or `>= 3.2721`):**
   - Covers $\otimes$-closed copositive cones, $\vartheta', \vartheta^+$, 3-pt SDP (`Stage 35 Thm 35-T1.1`), `Las_{1.5}`, `Las_2^+` & `Las_2^{signed}` (Stage 41 supermultiplicativity + Opus Cor `A41-4`: $L_\infty^+(C_7) \ge 3.2721 > \text{C23}$, $L_\infty^{\mathrm{signed}}(G_{27}) \ge 7.31 > 7$), `NPA_k`, Parrilo $\mathcal{K}_1/\mathcal{K}_2$, Whole-Cube/Wilson-loop, abelian & non-abelian $SU(2)$ phase erasure (`H4`, `CS41-SU2-Quaternionic`), and univariate fixed-matrix Chebyshev SOS (`CS41-Chebyshev-Barrier`: $\Omega(7^{n/2})$ degree).
   - *Hidden assumption to break:* Constant degree / quantum-sound convexity (a single qutrit achieves $\vartheta(C_7)$) or univariate single-matrix SOS.
2. **Linear Rank / Submodular Valuations / Partition-Rank / Tensor Cuts (`>= 3.5`):**
   - Covers Haemers, fractional Haemers, slice rank, all-$s$ $\boxtimes$-sound partition rank & OpenAI Nov 24 `R1` crossing sums at EVERY order $s \ge 2$ and EVERY characteristic (Stage 41 flagship `CS41-All-s-PR` / `CS41-Cross-All-s`), modular/submodular valuations (fields, Artinian rings, semifinite vN algebras, 2-quasitraces), all rank-1 contractive $\ell_p$ (`p=2` unique), all unitarily invariant oblique idempotents, Plücker/Klein-quadric, and $\mathcal{H}_f^{\mathbb{H}} \equiv \mathcal{H}_f^{\mathbb{C}}$.
   - *Hidden assumption to break:* Submodularity / Grassmann rank / tensor-network cut monotonicity.
3. **Fixed-$k$ / $o(n)$-Marginal / Local-Slice / Entropic / Single-Marginal Entanglement (`p_F = 0.9479^n -> 0`):**
   - Covers $N_+^{o(n)}$, fixed-$r$ torus / `OA`, `C_6` radius-2 immersion (`B11`), single-marginal $\mathcal{DNN}$ entanglement entropy (`B13`: `3.6394^n`), smeared-slice `H_k` LPs (snap to $\vartheta^n$ at $n \ge k+2$), polymatroids (`Shannon == ZY98 == Ingleton`), cube-smear `EPnI`, Vertex-Bethe/TRW/Guerra/`Viennot`, and `Box`-complex cohomology (`<= 2`).
   - *Hidden assumption to break:* Fixed-order / local projection that dilutes when brick volume fraction $p_F = (2\vartheta/7)^n = 0.9479^n \to 0$.
4. **Unsigned Fourier Magnitude / Inverse Theorems / Phase-Retrieval & Checkerboard Probes:**
   - Covers universal giant-mode/Bohr/skewed-box inverse theorems (`Stage 36 Thm 36-T3.1`, killed by keyed-flat $C_5^4$), Stage 16 Cycle 3 phase-retrieval / negative lobes (`lobeDef`) + $\{\pm 3\}+\{\pm 3\}=\{0,\pm 1\}$ cubic skewness (`Sub-Theorem C1'`) + brick-offset entropy (`H_box_def`), Stage 24 `K_3 - 1`, Stage 26 Cycles 7–9 pure `{0,±3}` checkerboard & $S \subseteq [n]$ signed splits, Stage 27 `R2-4` 3-gauge odd-wrap drowning, and Stage 41 `S41-3/4` leverage tautology.
   - *Hidden assumption to break:* Phase-blindness, fixed-$|\widehat{f}|$ ghost assumptions, or pure `{0,±3}` support restrictions.
5. **Periodic / Finite-State / 5D-Monoid / Local-Search Primals (`<= 3.2593` or Packing Glass):**
   - Covers `NonPerronBarrier.lean` (no finite nonnegative integer transfer matrix $= \vartheta_7$), `ContinuousTorusAndCatalytic.lean` / Floor-Snap `M3-3`, `baseR5`/`H_6` monoids (`<= 3.259317`), rigid `C_7^5/Z_7` shift quotients, standalone `(3,3,3)` / cold fiber local search.
   - *Hidden assumption to break:* Finite-state periodicity or blind local swaps inside amorphous packing glass.
6. **Linear-Code Subproblem ($\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$):**
   - `88.24%` of $\Delta_2$ proved (`S26-C13-1` + `Thm T4-BUT` + `Cor M4-AlignedDenseV`); remaining `11.76%` island (`s < 0.0993 r`) has sole live pivot: **all-$r$ Edmonds 3-block basis-minimization** + canonical `min-B_W` `S41-10` frontier (Stage 41 Audit B `th_219 -> 4,494 holes, F_6 <= 0.6946`).

---

## 3. Genuinely Unsealed Mathematical Territory (Post-Stage 41)

Only these structural mechanism shapes have NOT been sealed by any Stage 1–41 theorem:
1. **Non-complement-symmetric asymptotic-spectrum functional $\Phi \in \Delta(\mathcal{G})$ inside `W32.3`** ($\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$, $\Phi(C_5)=\sqrt{5}$, $\Phi(G_{27}) < 9$).
2. **Strictly sub-partition-rank border tensor invariant** ($\widetilde{Q} < \widetilde{\operatorname{pr}}$) outside Haemers's `3.5` floor.
3. **Genuinely non-univariate, growing-degree ($\deg = c n$) multivariate SOS or classical non-quantum Bell-type global obstruction** coupling all $n$ coordinates without diluting at $p_F = 0.9479^n \to 0$.
4. **Aperiodic / growing-dimension constructive packing family** escaping `NonPerronBarrier.lean` (testing $\Theta(C_7) = \vartheta(C_7)$ directly).

---

## 4. Current Active Thread

- **2026-12-15 — direction reset after Step 19 round 5 (user correction):**
  - Lower-bound engineering is closed as a direction. That covers H₆ and P* pentagon codes and zone codes.
  - The final verified H₆ record is 367.453427 per letter (2-zone 8+8, `r5_constructor/best_H6_2z_m8x8.txt`, lead verifier `verify/v_h6_zone_words.py`). It gives Θ(C₇) ≥ 3.258670, below C23.
  - Round 6 attacks the deciding mechanism instead. The framing is `research/socratic_step19_blackboard/blackboard/r6_mechanism_framing.md`:
    - Branch B: find the source of complement-asymmetry on (C₇, C̄₇), with Haemers on G₂₇ as the worked example.
    - Branch A: why Θ = ϑ needs a limit object (non-constructive existence, or emptying the Stage 34 wedge with infinitely many relations).
    - The ρ(C̄₇/C₅) cohomomorphism squeeze proposed in Stage 34 Beat 1 was apparently never executed.
- **2026-12-16 — r9–r14 and the partial review.** No mechanism found; the corridor is unchanged.
  - Closed: fixed-field arithmetic (Stage 36 T1.4 barrier); orbit-separable arithmetic; face-annihilating forms; three-channel idempotence; box-gluing / routing (Hypothesis AR reduces to Θ < ϑ or is false); parity amount and orientation (no separation at n = 2, 3).
  - New facts: Lemma P (C₅ α-ratios exceed √5 at every odd→even step); Γ* = D/a (single-copy routing captures the whole loss); unit-flat codes; orientation law; one-±3 convergence (Stage 40 M3-D1 = r8 §7.7 = Stage 38 D1-1).
  - Records: `docs/BREAKTHROUGHS.md` §7 (and §6 corrections: C₉ skeleton refuted, F_c "iff" scope, R8/R10 repairs, Galois-obstruction precedents), `docs/OPEN_PROBLEMS.md` §8, `research/socratic_step19_blackboard/review/REVIEW_MASTER.md`.
- **2026-12-15 — Round 8 (mechanism round) and r8.** No mechanism found.
  - Closed: arithmetic at the prime above 7; rank-type functionals (Galois-symmetric); eight outside mechanisms; conditioning and product/flat Lasserre-2 ghosts; Fourier-shell inequalities (dilution).
  - New object: gadget G₉ (ϑ = 1 + ϑ₇, lead-verified), on which J fails the product rule. Under hypothesis (H×), J′ is a monotone derivation and no first-order certificate of Θ = ϑ exists; the residual door is a product whose Lovász dual is not a product (Conjecture β-H).
  - Lasserre-2 limit still open in [3.2721, ϑ]; Las₂(C₇) = 3; the n = 2 optimum is the mixture of the 980 real 10-codes.
  - Full record: `research/socratic_step19_blackboard/blackboard/r8_coupling.md`.
- **2026-12-15 — Round 7 Seat Γ.**
  - The Galois-twisted bound cannot come from one-orbit (1-D shadow) constraints: the Γ-2 ghost has value ϑ² and passes every line.
  - The F_c bound equals a spectral parity balance.
  - A proof must couple ≥ 2 Galois orbits; the candidate tool is the idempotence Ŝ∗Ŝ = 7ᵏŜ.
- **2026-12-15 — Galois silence (`r7_tight_fill.md` §15–16).**
  - **Theorem BD:** Θ < ϑ ⇒ a monotone ϑ-derivation with D(C₇) < 0 exists.
  - **Galois-twisted Lovász F_c:** consistent with all repo relations for c ≤ 0.0187; no shortcut either way.
  - **Theorem R8′ + corollary:** the only Galois-silent odd cycles are C₃, C₅, C₉. C₇ is obstructed; C₉ is the lone open cycle not excluded from C₅-style finite certificates.
  - **Speculative dichotomy:** Θ(C_n) = ϑ(C_n) iff n ∈ {3, 5, 9}.
- **2026-12-15 — Theorems R9 (Galois entropy) and R10 (Galois affinity Φ_s) [PROVED]** (`r7_tight_fill.md` §10–12; reviewed end to end in §11).
  - **What they close, at all orders:** every finite certificate whose components have at most one gadget factor, with admissible gadgets.
  - **Remaining finite routes:** gadgets with no nonnegative Galois-conjugate point, gadget × gadget on a right-hand side, or no compatible real embedding.
- **2026-12-15 — Gadget / catalytic / extension chain (`r7_tight_fill.md` §6–9).** Everything finite reduces to one lemma.
  - **The lemma:** catalytic (zero-derivative) cancellation at ϑ. Equivalently, the Galois derivation extends to a monotone ϑ-derivation on all graphs.
  - **This is the boundary case of Fritz's Vergleichsstellensatz** (arXiv:2112.05949). It is open.
  - **Candidate tool:** the Galois entropy of the optimal ϑ-weighting. It needs a canonical point of the optimal face.
- **2026-12-15 — Theorem R8 (Galois curve) [PROVED]** (`r7_tight_fill.md` §5).
  - **Statement:** no finite ⊔-relation set over vertex-transitive graphs with a positive Galois embedding (ϑ₇ ↦ 1.274) certifies Θ(C₇) = ϑ(C₇). This covers C̄₇, C₅, G₂₇, Kneser, Paley and perfect graphs.
  - **Remaining finite route:** non-vertex-transitive gadgets such as ϑ-cores.
- **2026-12-15 — Theorem R7 [PROVED]** (`r7_tight_fill.md` §4; `verify/v_r7_no_certificate.py`).
  - **Statement:** every ϑ-tight true relation A⊠L ≤ A⊠R with L, R ∈ ℕ[C₇] and A vertex-transitive is trivial. So no finite ℕ[C₇] certificate of Θ(C₇) = ϑ(C₇) exists.
  - **Cause:** ϑ(C₇)'s second positive Galois conjugate 1.274 combined with the χ̄_f budget λ = 3.5/ϑ. C₅ (conjugate −√5) is unaffected.
  - **Correction:** "rank-completeness" restates Θ = ϑ; it is not a reduction.
  - **Next:** a two-variable version in ℕ[C₇, C̄₇].
- **2026-12-15 — Round 6 done** (`STEP19_BLACKBOARD_SYNTHESIS.md` §10; all key claims lead-checked). The corridor is unchanged.
  - **B1 / B1′:**
    - Haemers' asymmetry on G₂₇ is an eigenspace-sign duality (Picard form −(A−I)/6, rank 7).
    - It needs one non-adjacency class. C₇ has two, so its circulant fitting rank is 5 and its symmetric-algebra rank is 5ⁿ.
  - **B2.5:** every signature+handle functional is ≥ ϑ on C₇.
  - **A2.1 ghost theorem:** no existence argument built from ϑ-statistics separates C₇ from G₂₇.
  - **S6-3:** finite product-type relation sets are blind at the apex. The squeeze relations A1/A2 are false (S6-7/S6-8: M₁(n,C₅) = 7·3^{n−1}).
  - **Converged open question:** rank-completeness at C₇. Does every spectral point below ϑ(C₇) come from a sub-ϑ fitting system over a field? Yes would give Θ = ϑ via Thm 34-T2.2.
  - **Finite handles:**
    - is minrk_ℂ(C̄₇^{*3}) ≤ 9, and is minrk_ℂ(C̄₇^{*4}) ≤ 19? A yes kills the ℂ route;
    - ϑ-tight ⊔-relations built from ϑ-cores (the 42-vertex cores of C₇⊠C₇).

- **Status:** Stage 41 (`Rev 99`, commit `3fae8c6`) reconciled; zero-cap/zero-gate client harness live (`3030ff4`).
- **Active Socratic Discovery Thread (NEW — Post-Stage 41 First-Principles Invention):**
  - **Discovered & Proved (All-Field, Pure Linear Algebra — NOT in Stages 1–41):**
    1. **Oblique-Idempotent Capacity & Exact OR-Power Duality:** For every vertex-transitive $G$ and every field $\mathbb{F}$, defining $\mathcal{O}_{\mathrm{idem}}^{\mathbb{F}}(G) := \sup_{D} \frac{1}{D}\max\{\sum_{u \in V(G)} \operatorname{rk}(P_u) : P_u^2 = P_u \in \mathbb{F}^{D \times D},\; P_u P_v = P_v P_u = 0 \;\forall u \sim_G v\}$ gives exact duality $\mathcal{O}_{\mathrm{idem}}^{\mathbb{F}}(G) = |V(G)| / \mathcal{H}_f^{\mathbb{F}}(\overline{G})$, $\alpha(G) \le \mathcal{O}_{\mathrm{herm}}(G) \le \mathcal{O}_{\mathrm{idem}}^{\mathbb{F}}(G) \le \mathcal{H}_f^{\mathbb{F}}(G)$, product bound $\alpha(G \boxtimes H) \le \mathcal{O}_{\mathrm{idem}}^{\mathbb{F}}(G)\,\mathcal{H}_f^{\mathbb{F}}(H)$, and all-$n$ upper bound $\Theta(G) \le \Psi^{\mathbb{F}}(G) := |V(G)| / \lim_{n \to \infty} \mathcal{H}_f^{\mathbb{F}}(\overline{G}^{*n})^{1/n}$ (which passes positive control $\Psi^{\mathbb{F}}(G_{27}) \le 7 < 9$, hits exact $2$ on $C_5$, exact $5$ on $C_5^2$, exact $3$ on $C_7$, and $\le 10.5$ on $C_7^2$ (`3.2404^2 < 3.3177^2`)!).
    2. **Matrix-Fourier Rank-Inversion Theorem (Breaking the Polymatroid Wall):** Using matrix-level inversion of the $2 \times 2$ box operator $B$ on $\mathbb{Z}_q^2$, strictly beat the $K_2^{\boxtimes 2} \boxtimes C_q$ tube ceiling: $\mathcal{O}_{\mathrm{idem}}^{\mathbb{C}}(C_5^{\boxtimes 3}) \le 3725/299 = 12.4582 < 12.5$ ($\mathcal{H}_f^{\mathbb{C}}(C_5^{*3}) \ge 1495/149 = 10.0336 > 10$) and $\mathcal{O}_{\mathrm{idem}}^{\mathbb{C}}(C_7^{\boxtimes 3}) \le 35966/979 = 36.7375 < 36.75$ ($\mathcal{H}_f^{\mathbb{C}}(\overline{C_7}^{*3}) \ge 6853/734 = 9.3365 > 28/3$). Note: naive $B^{-1}$ inversion scales as $q^{-(n-1)}$ in $n$.
    3. **Exact Krein-Signature Odd-Cycle Theorem:** For strictly $J$-positive-definite $J$-orthogonal subspaces in $\mathbb{R}^{p,q}$, $\mathcal{O}_{\mathrm{Krein}}(C_{2k+1}; p, q) \le k p + (k-1) q$ (exact at $k=2$: explicit 5-vector $\mathbb{R}^{2,1}$ witness verified to `2.75e-16`), giving instant hand proofs of $\alpha(C_5 \boxtimes G_{27}) \le 13$ (exact!), $\alpha(C_7 \boxtimes G_{27}) \le 20 < 21$, $\alpha(C_5^2 \boxtimes G_{27}) \le 32 < 33$ (settling Stage 25's open `[30, 35]` target!), and $\alpha((C_5 \boxtimes G_{27})^{\boxtimes 2}) \le 215$ (`14.663^2 < 15.652^2 < 17.5^2`).
    4. **Indefinite Rank+Trace Law (Diagnostic Kill):** Proved $\alpha(G) \le \operatorname{rk}(M_0)/(1 - \max_v (M_1)_{vv})$ for $M = M_0 + M_1 - M_-$, AND proved in 5 lines that on $M^{\otimes n}$ any $d_- > 0$ triggers exponential Lorentz-boost explosion $(1 + 2 d_-)^n / 2$, explaining why naive hybrid trace+rank cannot interpolate $\vartheta$ and $\mathcal{H}_f$.
  - **Socratic Step 2 Findings (NEW — Verified Independently):**
    1. **Characteristic-2 Collapse of OR-Power Fractional Haemers $\mathcal{H}_f^{\mathbb{F}_{16}}(C_5^{*n})$ (Smashing $\vartheta$ AND Mergen 2026):**
       - Independently rediscovered & verified Gökhan Mergen's (Dec 2026) exact 11-frequency circulant fitting matrix of $C_5^{*3}$ over $\mathbb{F}_{16}$ (`rate = 2.22398 < sqrt(5) = 2.23607`), AND proved its exact support `A11` fails completely in char $\neq 2$ (`C, F_11, F_31, F_41, F_61`: full rank 11, `min_sval = 3.7462`).
       - **NEW Beyond Mergen:** Discovered an explicit **21-term** circulant fitting matrix of $C_5^{*4}$ over $\mathbb{F}_{16}$ (`21^{1/4} = 2.14070 < sqrt(5)`), cracked its exact $\mathbb{F}_4$-tensor mechanism (`G_1 = w^2 + w u + e_2`, `G_2 = w + w^2 u + e_2` collapse to 3-term polynomials on $S_2 = \{-1,0,1\}^2$ in char 2 — exhaustively proved `0` exist over $\mathbb{C}$!), and solved $m=3$ (`C_5^{*6}`) via exact CP-SAT to obtain an explicit **87-term** circulant fitting matrix of $C_5^{*6}$ over $\mathbb{F}_{16}$ (**`87^{1/6} = 2.105005`**, independently verified on ALL `729` points of $\{-1,0,1\}^6$!). Also found `12`-term $\mathbb{F}_8$ circulant on $\overline{C_7}^{*3}$ (`2.28943 < 7/3`).
       - **Diagnostic Kill on $\Psi^{\mathbb{F}_{16}}$:** $\mu^{\mathbb{F}_{16}}(C_5) \le 87^{1/6} = 2.105005 < \sqrt{5} \implies \Psi^{\mathbb{F}_{16}}(C_5) \ge 5 / 87^{1/6} = 2.37529 \gg \sqrt{5}$, sealing off char-2 oblique idempotents from matching $\vartheta(C_5)$.
    2. **Diagnostic Kill on Balanced Krein Signature $(p, p)$ Asymptotics:**
       - Polished exact 25-vector timelike witness for $C_5^{\boxtimes 2}$ in $\mathbb{R}^{4, 2}$ (`max_err = 1.32e-14`) AND 49-vector timelike witness for $C_7^{\boxtimes 2}$ in $\mathbb{R}^{4, 2}$ (`max_err = 1.09e-14`), proving $\mathcal{O}_{\mathrm{Krein}}(C_5^{\boxtimes 2}; p, p) = 6.25 p = (5/2)^2 p$ and $\mathcal{O}_{\mathrm{Krein}}(C_7^{\boxtimes 2}; p, p) = 12.25 p = (7/2)^2 p$. Thus as $q_n/p_n \to 1$, Krein signature saturates the naive $2^n$-clique ceiling (`17.5^n` on $C_5 \boxtimes G_{27}$, `3.5^n` on $C_7$).
    3. **Stark Char-0 ($\mathbb{C}$) Survival & Tracial $\Theta_{\mathrm{tr}}(C_7)$ Synthesis:**
       - Unlike char 2 (`11 / 21 / 87`), char $\neq 2$ circulants stopped at `15` on $C_5^{*3}$ and `25` on $C_5^{*4}$, our `G_1/G_2` 3-term collapse fails exhaustively over $\mathbb{C}$ (`0` triples; 4-term gives exact break-even `25`), and warm-started SVD-cascaded general complex L-BFGS on $C_5^{*3}$ converged cleanly at `r = 14, 13` (`max_err = 4.68e-5`, norm `16.1`) then hit a hard wall at `r = 12, 11, 10` (`>= 3.79e-2`, norm `41 -> 69 -> 97`).
       - Prior-art audit reconciled `gen19 Thm W27.2(b)` ($\xi_f^{\mathrm{obl}} \equiv \mathcal{H}_f^{\mathbb{C}}$) and `Stage 29 Track 29-A` ($\Theta_{\mathrm{tr}}(G) = |V(G)|/\lim \xi_f(\overline{G}^{*n})^{1/n}$, where $\xi_f \ge \vartheta$ ALWAYS and $\Theta_{\mathrm{tr}}(G_{27}) \le 7 < 9$, $\alpha_{\mathrm{tr}}(C_7^2) \le 10.067$, $\alpha_{\mathrm{tr}}(C_7^3) \le 35.2437$).
  - **Socratic Step 3 Findings (NEW — Verified Independently):**
    1. **FIRST Explicit Separation $\Theta(\overline{C_7}^{*6}) \le 87 < 88.2249 = \vartheta(\overline{C_7}^{*6})$ & Permanent Seal on $\Psi^{\mathbb{F}_{16}}(C_7)$:**
       - Using the exact graph homomorphism $\varphi : C_7 \to C_5$ (`(0,1,2,3,4,3,4)`), pulling back our verified 87-term $\mathbb{F}_{16}$ circulant of $C_5^{*6}$ along $\varphi^{\otimes 6} : C_7^{\boxtimes 6} \to C_5^{\boxtimes 6}$ produces an explicit, independently verified rank-`87` $\mathbb{F}_{16}$ fitting matrix (`117,649 x 87`) of $\overline{C_7}^{*6}$ (and of $\overline{C_{2k+1}}^{*6}$ for every $k \ge 2$!).
       - Proves $\Theta(\overline{C_7}^{*6}) \le \mathcal{H}_f^{\mathbb{F}_{16}}(\overline{C_7}^{*6}) \le \mathbf{87} < \mathbf{88.224929} = \vartheta(\overline{C_7}^{*6})$ (`rate 2.105005 < 2.109916`) AND seals $\Psi^{\mathbb{F}_{16}}(C_7) \ge 7 / 87^{1/6} = \mathbf{3.325407} > \mathbf{3.317667} = \vartheta(C_7)$!
       - Also proved the all-$n$, all-field monotonicity inequalities $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}^{*n}) \le \mathcal{H}_f^{\mathbb{F}}(C_5^{*n})$ and $\xi_f(\overline{C_7}^{*n}) \le \xi_f(C_5^{*n})$.
    2. **Clean Diagnostic Kills on Stage 33 `Thm 33-A2.2` (`p = 6` Crater + KLLM) & `KM(37)`:**
       - Exact calibration on $C_5, C_5^4$ (linear & keyed-flat), $C_6$, and real $C_7^{1..7}$ champions (`I_3, I_10, I_33, I_367, I_3674`) caught a fatal Branch-A loophole in Stage 33 `Thm 33-A2.2`: `m_2(x)` at $A_2 = 2.2470$ does NOT stay below white-noise `0.7758^n` (real $C_7^7$ `I_3674` ALREADY has `m2/WN = 2.1472`, and even spread non-junta weight-$n/2$ modes in $\{0,\pm 3\}^n$ give `m2 = 1.1709^n`), so Branch A (`m_2 >= 0.7797^n`) is trivially satisfied without any junta!
       - Also proved `KM(37)` (`E[G_2^{37}] >> mu^{74}`) is a trivial diagonal $z=0$ tautology firing on ANY set of density $\mu$ (including $C_5$ at $p = 15$), and verified $G_{27}$'s fitting rank is `7` over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{F}_{11}, \mathbb{C}$, while primal $b=1$ orthogonal representations of $G_{27}$ fail in $\mathbb{R}^4, \mathbb{C}^4, \mathbb{R}^5, \mathbb{C}^5$ and hit `6e-15` at $D = 6 = \chi(G_{27})$.
    3. **Exact Char-$\neq 2$ Inverse-Box Operator Identity (All-$n$):**
       - Proved for every odd $q$, every $n \ge 1$, and every char-$\neq 2$ oblique idempotent family $\{P_x\}$ on $C_q^{\boxtimes n}$: $2^n P_x = I_D - \sum_{y \in \mathbb{Z}_q^n} \sigma(x - y) W_y$ where $W_y = I_D - \sum_{\Delta \in \{0,1\}^n} P_{y+\Delta}$ and $\sigma(t) = \prod_{j=1}^n (-1)^{t_j} \in \{\pm 1\}$. Also confirmed via full literature audit (through Dec 2026 Yinan Li `arXiv:2612.15316`) that NO graph in 47 years has EVER been proved to satisfy $\Theta(G) < \min(\vartheta(G), \inf_{\mathbb{F}} \mathcal{H}_f^{\mathbb{F}}(G))$ — making `W10` ($\Theta(C_5 \boxtimes G_{27}) < 17.5 \Leftarrow \mu^{\mathbb{C}}(C_5) > 2$) the sharpest stepping-stone target right alongside $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$.
  - **Socratic Step 4 Findings (NEW — Verified Independently):**
    1. **Sharp Characteristic Hierarchy & Exhaustive Char-0 Rigidity Across 5 Independent Tests:**
       - **$C_5^{*3}$ circulant characteristic ladder:** char 2 ($\mathbb{F}_{16}$) = `11` (`A11` fails over $\mathbb{C}$ with `min_sval = 3.7462`); char 3 ($\mathbb{F}_{81}$) = `14` (`A14` fails over $\mathbb{C}$ with `min_sval = 2.5342`); char 11 ($\mathbb{F}_{11}$, 8,000 restarts) & char 31 ($\mathbb{F}_{31}$) = `15` (`= 3 * 5`); general non-circulant $\mathbb{C}$ hits hard wall at `r = 12` (`3.79e-2`) vs `r = 13` (`4.68e-5`).
       - **Exact $4 \times 4$ Clique-Determinant Theorem on $C_5^{*2}$:** For any $(\alpha, \beta)$ on $T(\alpha,\beta) = \alpha E_0 + \beta E_1 + E_2 + E_3 + E_4$, every $2 \times 2$ clique submatrix has exact determinant $\frac{1}{5}(\alpha + \beta + 3\alpha\beta)$ (verified to `2.2e-16` at the real zero-det point $\alpha = \frac{1+\sqrt{7/3}}{2}, \beta = \frac{1-\sqrt{7/3}}{2}$). In char 2, $3 \equiv 1 \pmod 2$ unlocks `G_1, G_2` (`21` on $C_5^{*4}$, `87` on $C_5^{*6}, \overline{C_7}^{*6}$); over $\mathbb{C}$, exhaustively `0` of $\binom{25}{3} = 2,300$ triples collapse to $f(u)$ on $S_2$, AND general non-circulant $25 \times 25$ rank-3 completion fails (`max_err = 1.43–1.85`) even on the exact zero-determinant hyperbola!
       - **$\overline{C_7}^{*2}$ warm-started complex blowups:** `b=2, r=10` (`5.0`) hits `8.6e-6`; `b=2, r=9` (`4.5`) hits `2.86e-2` (proved impossible `> 4.6667`); `b=4, r=19` (`4.75`) hits `0.327`; **`b=5, r=24` (`4.80`, only 2% below `49/10 = 4.90`!) hits `0.247`**!
       - **$B_n$-invariant real circulants on $C_5^{*n}$ (`n=4..20`):** Matroid-greedy exact optima drop below $3^n$ (`n=4: 65 < 81`, `n=5: 195 < 243`, `n=8: 4257`, rate `~2.84–2.86`) via 3-corner exponential-polynomial splitting (`1^w, c_1^w, c_2^w`), while $S_n$-invariant $q$-corner splitting hits the exact $w_1 = w_{-1}$ degree-$n/2$ barrier ($\ge 2^{n-1}$).
    2. **Higher-Rank Hermitian $\alpha_{\mathrm{tr}}(G_{27})$ Rigidity Probe:**
       - On Haemers $G_{27}$ (`alpha = 6`, `H_f = 7`, `vartheta = 9`), `b=2, D=9` (`val = 6.0000`) converged to `8.19e-16`, whereas BOTH `b=2, D=8` (`6.75`, real `0.239` / complex `0.225`) and `b=3, D=13` (`6.23`, real `0.223` / complex `0.186`) hit hard walls — strong evidence that $\alpha_{\mathrm{tr}}(G_{27}) = 6 = \alpha(G_{27})$ rigidly!
  - **Socratic Step 5 Findings (NEW — Verified Independently to `1e-15`):**
    1. **Exact $\pi$-adic Quadrature Theorem & Clean Kill on Leading-Order $\pi$-adic Reduction for $\overline{C_7}^{*n}$:**
       - For odd prime $p \in \{5, 7\}$, $\zeta = e^{2\pi i/p}$, $\pi = 1 - \zeta$, the exact quadratic identity $\zeta^{a_j x_j} = 1 + \alpha(a_j) x_j + \beta(a_j) x_j^2$ on $x_j \in \{-1, 0, 1\}$ proves every $\pi$-primitive char-0 circulant fitting matrix of $\overline{C_p}^{*n}$ has $v_\pi(M_0) \ge 2n$ and reduces mod $\pi$ to $\sum_{a \in A} \overline{c}_a a^e \equiv 0 \pmod p$ for all $e \in \{0,1,2\}^n$ with $\deg(e) < 2n$ (and $\not\equiv 0$ at $e = (2,\dots,2)$ when $v_\pi(M_0) = 2n$).
       - **Clean Kill on $\overline{C_7}^{*n}$:** The 7-point line $L_7 = \{(t, t, t) : t \in \mathbb{F}_7\}$ satisfies $\sum_{a \in L_7} a^e \equiv -\delta_{e,(2,2,2)} \pmod 7$ for all 27 exponents $e \in \{0,1,2\}^3$, so $L_7^m \subset \mathbb{F}_7^{3m}$ solves leading-order $\pi$-adic quadrature with weight **`7^m = 1.912931^n < 2^n < 2.109916^n`**! (Why $L_7$ fails to lift to char 0: $7 \sim \pi^6$ triggers order-$\pi^{2n}$ wrap-around at $x = (1,-1,0)$ where $f(1,-1,0) = 7 \neq 0$.) On $\mathbb{F}_5^2$, $L_5 = \{(t, 2t)\}$ (`|L_5| = 5`, `rate = sqrt(5)`) lifts to Shannon's exact char-0 circulant ($M_0 = 5, v_\pi = 4 = 2n$), while $\mathbb{F}_5^3$ quadrature jumps to `13` (`2.3513^3`), and $v_\pi(M_0) > 2n$ collapses to $d((W_{p,1}^{\otimes n})^\perp) = 4$.
    2. **Exact Operator-Valued Lovász Identity, $M^2 = \lambda M$ Equivalence, & `p_F -> 0` Dilution Kill on Perturbative $\alpha_{\mathrm{tr}}$:**
       - For Hermitian orthogonal projections $\{P_x\}$ of $G^{\boxtimes n}$ with $\sum_x P_x = \lambda I_D$, proved exact equivalence of $\alpha_{\mathrm{tr}}(G^{\boxtimes n}) = \lambda$ to the scaled-projection fitting equation $M \succeq 0, M_{xx} = I_b, M_{xy} = 0\text{ on }E(G^{\boxtimes n}), M^2 = \lambda M$ (verified to `0.00e+00` on $G_{27}$'s 72-IS `432x432` matrix with $b=16, D=72, \lambda=6$, and proved $\alpha_{\mathrm{tr}}(G_{27}) \le 7$ in 3 lines via $T = \sum_x (a_x b_x^*) \otimes P_x$, $T^2 = T$).
       - Proved exact operator-valued Lovász dual identity $\sum_x P_x = \frac{1}{7^n}\sum_{k \in \mathbb{Z}_7^n} \mu(k) \widehat{P}(k)^* \widehat{P}(k)$ (verified to `1.71e-15` on $C_7$'s non-commuting umbrella & `1.67e-15` balanced) and balanced slack identity $\lambda(1 - \lambda/\vartheta_7^n) I_D = \frac{1}{7^n}\sum_{k \neq 0}\mu(k) \widehat{P}(k)^* \widehat{P}(k)$, yielding a 4-line proof of $\alpha_{\mathrm{tr}}(C_7) < \vartheta(C_7)$, **while exposing its exact asymptotic kill:** at $\lambda_n = \vartheta_7^n e^{-\varepsilon n}$, $1 - \lambda_n/\vartheta_7^n \to 1$, hitting the `p_F -> 0` dilution wall.
    3. **Non-Hermitian Border-Rank Trap & $\overline{G_{27}}$ Calibration:**
       - Caught that unconstrained L-BFGS on oblique fitting matrices of $C_5[\overline{K_b}]$ drives loss toward `0` even at proved-impossible `(b=2, D=4)` (`loss = 2.08e-3`) via border-rank blowup of free non-edge entries (`max|M| = 2.05e+03`). Always log `max|M|` and `||U||` for non-Hermitian probes; compact Stiefel Hermitian probes cannot blow up.
       - Verified $\overline{G_{27}}$ (zeros on $E(G_{27})$): Lovász matrix `I + 0.5 A_bar` has eigs `[9 (x1), 3 (x6), 0 (x20)]` (rank 7); non-Hermitian `b=1` fitting hits `3.85e-27` at `r=6` (`\chi(G_{27}) = 6`), stalls at `r=5` (`1.67e-2`), `r=4` (`4.00`), `r=3` (`9.00`), while fractional $\xi_f(\overline{G_{27}}) = 4.5$ (`\alpha_{\mathrm{tr}}(G_{27}) = 6 < 7 < 9`).
  - **Socratic Step 6 Findings (NEW — Verified Independently on Actual $C_5^{2..4}, C_7^{2..7}, G_{27}$ Codes & Archive-Reconciled):**
    1. **Complete 4-Part Diagnostic Kill on Vector A (`Stage 27 Flagship #2` Non-Synchronized Domino Holonomy — Independently Confirming & Sharpening Stage 41 `Thm CS41-Domino-Audit`):**
       - **Zero-slack 5-line collapse:** Whenever an actual code has $d_n = 0$ ($Y_r = C_r \sqcup C_{r+1}$, zero dummies), every legal step $f_r$ flips domino sign on 100% of vertices, forcing $\lambda_{\min}(K_{\mathrm{sym}}) = -1, \Gamma_{\mathrm{spec}} = 0$ even under nonlinear high-degree branching (verified on `C_5^4 keyed-flat`: `B_r deg = 1.80`, `lam_min = -1.0000`, `Gamma = 0.0000`).
       - **Single-axis complement-universality kill (BOTH $C_7$ & $G_{27}$):** $H = \overline{C_7}$ achieves $d = 0, \Gamma = 0$ on $C_7 \boxtimes H$, and $H = \overline{G_{27}}$ achieves $d = 0$ on $G_{27} \boxtimes H$ (`27 / 3 = 9`), proving no abstract 1-axis holonomy theorem can even detect $G_{27}$'s gap.
       - **Multi-scale `m = 1, 2, 3, 4` refutation by real $C_7$ codes:** Real existing codes ALREADY beat the $\vartheta_7$ deficit threshold (`0.3647`) across 1, 2, AND 4 consecutive scales (`C_7^5 367w`: `d_4 = 0.2037`, `Sinkhorn Gamma_spec = 0.1450 << 0.3647`; `2-step` `d^{(2)} = 4.5152 < 4.9723 = 49 - 4\vartheta_7^2`; `4-step` `367/3 = 122.333 > 121.152 = \vartheta_7^4`, `avg d_{1..4} = 0.3479 < 0.3647`), while legal matching degree `B_r deg` grows as `~(3\vartheta_7/7)^n = 1.422^n` and actual layer free-space `|F(C_r)|` grows faster than $\alpha_n$ (`90.4 -> 334.9`, `~3.7^n`).
       - **Primal Basin Diagnosis:** Real `C_7^6 (1108)` (`ax 4: [37,177,185,101,260,23,325]`, `U_r` peaks `362, 361, 362`) and `C_7^7 (3674)` (`ax(0,1)` cells `[1..249]`, `U_rs` up to `365`) are literally trapped inside the **5D `367` product basin** (`367 x 3` and `367 x 10`), explaining the artificial `d_5 = 0.9619` cliff right after `d = 5`!
    2. **Archive Audit Closure of Vector B1 & B2 (Zero Stale Zombies):**
       - Verified Stage 41 `Thm CS41-Krein-All-k` & `Thm CS41-Opi4` ALREADY permanently seal ALL $k \ge 3$ Krein $J$-boosts (including balanced `(+,+,-,-)` $k=4$ on $|W_4\rangle$) and pure Hilbert $O_{\pi,4}$!
       - Verified `gen23` `Thms W2-12/13/15`, Stage 30 `Thm S30-3C.1`, and Stage 41 `Thm CS41-All-s-PR` ALREADY permanently seal ALL 9 known 3-tensor spectral functionals ($\zeta^\theta, F_\theta, \widetilde{\mathrm{rk}}_G, \widetilde{\mathrm{sr}}, \widetilde{\mathrm{gr}}, \dots$) and all-$s$ partition rank at $\ge 3.5$ on $C_7$ (leaving only unknown non-CVZ spectral points in $\Delta(\mathrm{Tensors}_3)$, open even for general tensors).
       - Verified 1-line coordinatewise flooring $\lfloor\cdot\rfloor : (\mathbb{R}/7\mathbb{Z})^d \to \mathbb{Z}_7^d$ proves $M_{\max}((\mathbb{R}/3.5\mathbb{Z})^d) \equiv \alpha(C_7^{\boxtimes d})$ for every $d$ (exact discrete equivalence).
  - **Socratic Step 7 Findings (NEW — First-Principles Coriolis / Hopf / Spin-$b$ Dirac Inertia, Verified Independently):**
    1. **Exact All-Graph Spin-$b$ Hermitian Inertia Duality Theorem (`[PROVED — 5 LINES]`):**
       - For EVERY graph $G$, EVERY spinor dimension $b \ge 1$, and EVERY complex Hermitian / Coriolis / magnetic-flux / Hopf-Dirac block matrix $M = M^* \in \mathbb{C}^{(b|V|) \times (b|V|)}$ with $M_{x,x} = I_b$ and $M_{x,y} = 0$ on non-edges of $G$, block-Hadamard pairing with any tracial projection matrix $N = U^* U$ (`N_{xx} = I_d, N_{xy} = 0` on edges, $\operatorname{rk}(N) = D$) gives $I_{bd|V|} = M \circ_{\mathrm{blk}} N \preceq M_+ \circ_{\mathrm{blk}} N \implies bd|V| \le n_+(M)\cdot D$, proving unconditionally:
         $$\alpha(G) \;\le\; \alpha_{\mathrm{tr}}(G) \;\le\; \operatorname{in}_f^{\mathbb{C}}(G) := \inf_{b \ge 1} \frac{n_+(M)}{b}.$$
    2. **Exact Chiral Circulant, Spin-2 Hopf/Dirac, & Coriolis-Hofstadter Benchmarks (`C_5^2, C_5^3, C_7^2`):**
       - **Scalar $b = 1$ circulant inertia (exact MILP):** `C_5^2` real & chiral = `5` (exact optimal `= alpha`), `C_5^3` real `18` -> chiral `16`; `C_7^2` real & chiral = **`12` PROVED OPTIMAL (`status=0, lb=12.00 > 11.0069 = vartheta_7^2`)**, with Farkas dual minimum PSD-circulant fitting support `min |supp(w)| = 7` (`chiral`, `49/7 = 7`) vs `4` (`real`).
       - **Spin-2 Hopf/Dirac zero-flux circulant ($\widehat{M}(k) = h_0(k) I_2 + \vec{h}(k)\cdot\vec{\sigma}$, strict-margin SOCP):** Strictly beats scalar `b=1` on `C_5^3` (**`15.0 < 16.0`**, 30 Dirac-cone momenta with $n_+ = 1/2$, `max||h|| = 11.41`), exact `5.0` on `C_5^2`, stalls at `14.0` on `C_7^2` (above scalar `12.0` and $\vartheta_7^2 = 11.0069$).
       - **Coriolis / Magnetic Hofstadter flux ($T_1 T_2 = e^{2\pi i p/q} T_2 T_1$, Landau-level blocks, exact full-matrix verified `diag_err = nonedge_err = 0.0`):** `b = 2` beats `b = 1` on `C_5^2` (`10.0 -> 7.5`, `3/10` Landau levels), locks at `14.0` (`2/7, 4/14, 6/21, 8/28`) across `b = 1..4` and fluxes `1/7, 2/7, 3/7` on `C_7^2`.
  - **Socratic Step 8 Findings (NEW — Invention Fork 1: Many-Body / Casimir / High-Fugacity Duality, Verified Independently):**
    1. **Exact Brick-Disjointness Feynman-Clock Contour Integral (`Formula A`):** Exact all-body contour integral for $I(C_7^{\boxtimes n}, z)$ via $7^n$ phases $u_y$; real radii collapse to fractional clique cover `3.5^n`, while uniform complex saddles $u_m \sim c z^{-2^{-n}} e^{2\pi i m/2^n}$ undergo odd-$q$ destructive interference $\sum_m e^{-2\pi i m q^n/2^n} = 0$, killing $z^{(q/2)^n}$ only down to integrality $z^{\lfloor(q/2)^n\rfloor}$, not to $\vartheta_7^n$.
    2. **Exact Lovász–Hubbard–Stratonovich Casimir Bound $Q_{\mathrm{Lov}}(G)$ & 5-Line Asymptotic Kill (`Formula B`, `[PROVED]`):** Decoupling $B = B_1^{\otimes n}$ yields valid binary-quadratic bound $\alpha(G) \le Q_{\mathrm{Lov}}(G) := \max_{\sigma \in \{0,1\}^V}(2\mathbf{1}^\top \sigma - \sigma^\top B \sigma) \le \vartheta(G)$ (`C_5^1 = 2`, `C_5^2 = 5`, `C_7^1 = 3`, `C_7^2 >= 10.384`, `G_27 >= 8`). **5-line asymptotic kill:** for EVERY vertex-transitive $G$ (including positive control $G_{27}$!), uniform random subsets of size $M = \frac{1}{2}\vartheta(G)^n$ achieve $\mathbb{E}[2|S| - \mathbf{1}_S^\top B \mathbf{1}_S] \approx \frac{1}{4}\vartheta(G)^n \implies \lim_{n \to \infty} Q_{\mathrm{Lov}}(G^{\boxtimes n})^{1/n} = \vartheta(G)$ (soft-core $B_1^{\otimes n}$ edge dilution $\beta_0^k \to 0$, unifying with `Thm F-UB0`'s subset-entropy wall).
    3. **Exact Hard-Core Independence-Polynomial Zero Spectra & Spectral Zeta $\zeta_G(s) = \sum_{j=1}^{\alpha(G)} \lambda_j^s$:** Verified 100% negative real-rootedness (`max|Im(z)| = 0.00e+00`) across `C_5, C_5^2, C_7, C_7^c, C_7 x C_7^c, C_7^2, G_27` (even non-claw-free `G_27` and `C_7^2`!). Ursell moments `p_1, p_2` are exact $\boxtimes$-multiplicative; `p_3/p_4` ratios match identically on `C_5^2` vs `C_7^2` (`0.97, 0.924898`) and first split at `p_5` (`0.8801` vs `0.8728`). Real-rootedness + finite Ursell moments give lower bounds on $p_0 = \alpha$ (Turán/Hankel), while upper-bounding $p_0$ is blocked by exponential decay of $\lambda_{\min} = 1/r_{\max}$ (`1.38 -> 0.0177` on `C_5^2`, `0.753 -> 0.0128` on `C_7^2`, `0.0012` on `C_7 x C_7^c`).
    4. **All-Order Fixed-Level `Las_k` Supermultiplicativity (`[PROVED — 3 LINES]`):** The OR-product lift $y_{G \boxtimes H}(S) := y_G(\pi_G S)\,y_H(\pi_H S)$ proves $\mathrm{Las}_k(G \boxtimes H) \ge \mathrm{Las}_k(G)\,\mathrm{Las}_k(H)$ for **every** fixed level $k \ge 1$ (both positive and signed), generalizing Stage 41's $k = 2$ supermultiplicativity.
    5. **Single-Set Lovász Wavefield $v_I(y)$ (`F-UB1` Channel Entropy, Local $P_3^{\boxtimes n}$ Hard-Core Capacity, & Cubic Galois Mahler Measure `L_0 + L_1 + L_2 >= 0`):**
       - Proved exact channel-entropy identity $\Phi_{\mathrm{cav}}(I) = C_{\mathrm{wt}}(G) - \frac{1}{n}H(X \mid Y)$, exact maximal-IS harmonic-mean identity $\frac{\vartheta(G)^n}{|I|} = \mathbb{E}_{\mu_I}[1/v_I(Y)]$, and exact pointwise cap $0 \le v_I(y) \le 1$ on $G_{27}^{\boxtimes n}$ (from $N(y) = 5 K_2$, $\alpha^*(G_{27}) = 9$).
       - Measured across `C_5^2 (5)`, `C_5^4 KF (25)`, `C_7^1..7 (3, 10, 33, 108, 367, 1118, 3674)`, `G_27^1..2`: on $C_7$, `Phi_KL` collapses (`0.0340 -> 0.0103 -> 0.0034 -> 0.00118 -> 0.00164`) and `Var_mu(ln v)/d` collapses (`0.0602 -> 0.0192 -> 0.0065 -> 0.0031`), while `Phi_cav` carries `93.5%–93.8%` of the gap simply because $v_I(y)$ flattens tightly around $|I|/\vartheta_7^n$.
       - Proved exact local $P_3^{\boxtimes n}$ clique-cover bound $\sum_{x \in I \cap N[y]} 2^{-\mathrm{wt}(x-y)} \le 1$; at critical Lovász shell $k_* = 0.526048 n$, local shell capacity $2^{k_*} = 1.4400^n$ exceeds the required $\beta_0^{-k_*} = 1.3631^n$ (`0.9467 < 0.9479`), so local hard-core shell packing does not obstruct $v_I \to 1$.
       - Verified exact cubic Galois Mahler-measure average $L_0 + L_1 + L_2 \ge 0$ (`min|N| = 1.0000` on all $C_7^d$, $-\infty$ on $C_5^{2m}$): $L_1 \approx +0.89..+0.91$ (`\ln 2.604 = +0.957`) and $L_2 \approx 0$ allow $L_0 \ge -0.9$ (`|v_0 - 1| \sim e^{-0.9 n}`), too loose to force an $O(1)$ deficit.
  - **Socratic Step 9 Findings (NEW — Invention Fork 2: Dual-Bohr / Bragg Towers & Wavefield-Flattening Primals, Verified Independently):**
    1. **Exact Dual-Bohr / Over-Dense Bragg Frame Unification Across $d = 2..6$:**
       - Extracted exact top-$d$ independent Fourier frames $Y_d$: $d=2$ (`10`, `det=10, r_min=2.100, S(Y)∩[-2,2]^2=0`); $d=3$ (`33`, `negacyc(3,-1,-1)`, `det=36, r_min=1.944, S∩[-2,2]^3=0/26`); $d=4$ (`108`, **non-negacyclic** `Y_4`, `det=109, r_min=1.9266, deg(<2)=8, S∩[-2,2]^4=4/80`, **`108/108 = 100%` in $[-2,2]^4$**!); $d=5$ (`367`, `negacyc(3,-1,-1,0,-1)`, `det=382, r_min=1.9791, deg(<2)=20, S∩[-2,2]^5=12/242`, **`364/367 = 99.2%` in $[-2,2]^5$**, radial-greedy ball in $Y_5$-space with zero search gives `328`!).
       - Proved $d=6$ (`1,118`) has **ZERO native 6D Dual-Bohr frame** (`5/6` rows of $Y_6$ have `0` in coord 0, `det=39, min_L1=1`), confirming it is strictly a 5D `Y_5` product artifact.
       - Mapped 7-slice helical transitions: `108` alternates translates `(0,2,0)` / `(-2,1,0)` (`56%–80%` overlap) + `-1` seam slip on `6->0`; `367` runs 4 steps of `(0,1,0,2)` (`59%–65%`), slips at `4->5`, and closes via two `(0,2,6,0)` steps.
    2. **Exact Covering-Radius Kill on Block-Triangular Sheared Bragg Towers (`[PROVED + EXACT NUMERIC]`):**
       - For $M = \begin{pmatrix}Y_A & 0 \\ B & Y_B\end{pmatrix}$, inter-fiber conflicts vanish (which would immediately yield $\Theta(C_7) \ge 382^{1/5} = 3.2841$!) iff $G_{Y_B}$ has covering radius $R_{\mathrm{cov}} \ge 2.000$ on $\mathbb{T}_7^d$.
       - Computed exact covering radii & shifted conflict floors across $Y_2..Y_5$: **`R_cov ≈ 1.36–1.42 << 2.000`** (`Y_2: 1.400, min_conf=1`; `Y_3` exact $72^3$ grid: **`1.3611, min_conf=4`** proving `deg(<2) >= 30` for ALL shears `[[Y_3,0],[B,Y_3]]`; `Y_4: 1.415, min_conf=5`; `Y_5: 1.408, min_conf=13`), explaining from first principles why Stage 25 Cycle 6's sheared `382^2 = 145,924` tower collapsed to `127,263 < 367^2` and why 6D SA (`5,985` cold + `180` block-seeded trials) capped at `r_min = 1.782` (cold) and `r_min = 1.9444, deg >= 32` (`Y_3 ⊕ Y_3`).
    3. **Exact A/B Falsification of Wavefield-Flattening ($E_{\mathrm{wave}}$), Pass-Band Projection ($K_{\mathrm{PB}}$), & Lovász Primal ($G_1$) Annealing (`Gate G1` Catch):**
       - Head-to-head SA A/B controls on `C_5^4 (opt=25)`, `C_7^4 (opt=108)`, and `C_7^5 (opt=367)` proved ALL THREE global Fourier potentials **underperform** plain SA even on $C_5^4$ (`21.00 -> 20.40 / 18.20 / 17.80`) and $C_7^4$ (`89.60 -> 88.20 / 81.80`), freezing into misaligned Bragg-frame spin-glass traps (`B_1^2(±2) = \beta_0^2 > 0` adds a repulsive barrier right on the optimal distance-2 packing shell).
  - **Socratic Step 10 Findings (NEW — Option 2: New Spectral Points $F^* \in \Delta(\mathcal{G})$ & Growing-Degree Fock-Space / Krein-SOS Duality, Verified Independently):**
    1. **Universal Krein-Bessel Handle Collapse (`Theorem 10.2 [PROVED — 5 LINES, ALL GRAPHS & ALL HANDLES]`):**
       - For EVERY graph $G$ (vertex-transitive or not) and EVERY rank-1 handle $\gamma \in \mathbb{C}^V$ (constant or non-constant), splitting a timelike handle inside an indefinite Krein space ($M = \gamma\gamma^\dagger + P - B$ fitting $G$ with $P, B \succeq 0$, $P_{gg} \le 1 - \delta$) gives sound bound $\alpha(G) \le 1/\delta$ (via Weyl interlacing $\operatorname{Tr}(P_{I,I}) \ge |I| - 1$) AND collapses identically to **$1/\delta \ge \vartheta(G)$** via Lovász complementary slackness $(Z^*\mathbf{1})_g = \vartheta Z^*_{gg}$, $Z^* \preceq \vartheta\operatorname{diag}(Z^*)$, and $X = D^{-1}(\vartheta\operatorname{diag}(Z^*) - Z^*)D^{-\dagger}$ (verified to `3.97e-12` across `C_5, C_7, G_27` and non-vertex-transitive `Asym7`). Rank-$r$ handles fail $\boxtimes$-submultiplicativity via $(-)\otimes(-)=(+)$ diagonal blowup $+(B_1)_{gg}(B_2)_{hh}$.
       - Paired with **`Proposition 10.3 [PROVED]`** (any continuous $\oplus$-additive, $\otimes$-multiplicative functional on singular values respecting weak log-majorization $\prec_{w\log}$ is uniquely $\|S\|_p^p$ for $p \ge 0$), this permanently seals the remaining single-matrix $(\text{Indefinite} \times \text{Handle / Weak-Log-Majorization})$ quadrant.
    2. **Exact Clique Stanley–Reisner Catalecticant Functor & Collapse (`Theorem 10.6 [PROVED + VERIFIED]`):**
       - Proved $G \mapsto K(G) := \mathbb{F}[x_v]/\langle x_u x_v : u \not\simeq_G v\rangle$ is an exact semiring functor into Segre-product graded algebras ($K(G_1 \boxtimes G_2)_d \cong K(G_1)_d \otimes K(G_2)_d$, $K(\overline{K_m})_d \cong \mathbb{F}^m$), yielding sound multiplicative degree-$2d$ catalecticant invariants $\vartheta_{\mathrm{SR}}^{(d)}(G), \mathcal{H}_{\mathrm{SR}}^{(d)}(G)$ — AND proved they collapse identically ($\vartheta_{\mathrm{SR}}^{(d)} \equiv \vartheta$, $\mathcal{H}_{\mathrm{SR}}^{(d)} \ge \operatorname{minrk}$, verified to `< 9e-9` on `C_5, C_7, C_7c`) because the pure-$x_v^d$ principal submatrix is already a degree-1 fitting matrix.
       - Also proved quartic SOS is NOT closed under Kronecker tensor powers at $n = 3$: $T = \mathrm{Sym}_{S_4}(e_0 e_0^\top \otimes e_1 e_1^\top)$ (`T(x)=x_0^2 x_1^2 >= 0`) gives $T^{\otimes 3}(Y,Y,Y,Y) = -1/9 < 0$ on $Y_{000}=Y_{011}=Y_{101}=1, Y_{110}=-1$; unsymmetrized clique-supported $N^2 \times N^2$ PSD $T \succeq \frac{1}{t} J_{N^2}$ is infeasible (`0 - 1/t < 0` on non-edges).
    3. **Exact Krein-Projection Rational-SOS Identity (`Theorems 10.4 & 10.5 [PROVED + VERIFIED TO 1e-15]`) — Exact Algebraic Explanation of `Las_2(G_{27}^3, G_{27}^4)` Haemers-Blindness:**
       - For ANY graph $G$ and symmetric fitting matrix $M = U_+ U_+^\top - U_- U_-^\top$ of signature $(p, q)$, modulo $I_G = \langle x_v^2 - x_v,\; x_u x_v (u \sim v)\rangle$, $A(x) = U^\top X U = \begin{pmatrix}B & C \\ C^\top & D\end{pmatrix}$ satisfies the degree-2 Krein-idempotent law $A \Lambda A = A$, and the **rational Schur projection** $R(x) := B(x) - C(x)(I_q + D(x))^{-1} C(x)^\top$ satisfies $R(x)^2 = R(x) = R(x)^\top$ and $\operatorname{Tr}(R(x)) = \sum_v x_v$ (`<= 2.1e-15` on `C_5, C_7, G_27`), giving exact rational-SOS inertia $p - \sum x_v = \operatorname{Tr}((I_p - R(x))^2) \ge 0$ and polynomial-approximation error $\operatorname{Tr}((I_p - B + C h(D) C^\top)^2) = (p - \sum x_v) + \operatorname{Tr}(D^2((I_q+D)h(D) - I_q)^2)$ (`Thm 10.5`, exact on `G_27, G_27^2, C_7`).
       - **Exact 3-Term Hand-Written Degree-4 SOS Proof of $\mathrm{Las}_2^{\mathrm{signed}}(G_{27}) \le 6$:** Since $q = 1$ and $d(x) = \frac{1}{3}\sum x_v$ on $G_{27}$, $9(6 - \sum x_v) = \operatorname{Tr}(((1+d)(I_6-B)+cc^\top)^2) + \frac{1}{9}\sum_v (x_v(\sum x - 6))^2 + \frac{4}{3}(\sum x - 6)^2 \pmod{I_{G_{27}}}$ (`max_err = 1.42e-14`).
       - **Exact Degree-4 Failure Mechanism (`Cov(d, t) < 0`):** On the abstract Krein-idempotent system $A \succeq 0, A \Lambda A = A$, `(p=1, q=1)` and `(p=1, q=2)` are exact at `k=2`, **whereas even `(p=2, q=1)` strictly cheats `p = 2` at `k = 2`** (dual-solver `SCS` + `CLARABEL`: `2.049557` at `tr<=5`, `2.174561` at `tr<=10`, `2.357` at `tr<=20`, `eq_res = 4.2e-14`) via rotational non-commutativity ($b_{12} \neq 0$) inducing $\operatorname{Cov}(d, t) = -0.119..-2.37 < 0$ while satisfying $\tilde{\mathbb{E}}[(1+d)^2(2-t)] = +2.30 > 0$, snapping back to `<= 2` at `k = 3` (`CLARABEL: 1.9984` at `tr<=5`). This explains why `Las_2` proves $\alpha(G_{27}) \le 6$ at $n=1$ (where $d = t/3$ blocks $\operatorname{Cov}(d, t) < 0$) yet breaks past Haemers's inertia bound at $n=3, 4$ ($q = 109, 888$).
    4. **Rosetta Stone $C_5 \boxtimes G_{27}$ (`< 17.5`) & Vrana–Zuiddam Cohomomorphism Geometry:**
       - Clarified via Vrana–Zuiddam (`2611.34664` §7.1 log-convexity) that points with $F(C_5) < 2.5 \wedge F(G_{27}) < 9$ ALREADY exist on the geometric-mean arc $F_\lambda(C_5 \boxtimes G_{27}) = (9\sqrt{5})^{1-\lambda} 17.5^\lambda \in [17.5, 20.125]$, so the true non-trivial hyperplane escaping $\operatorname{conv}\{\log\vartheta, \log\mathcal{H}_f, \log O_p\}$ is strictly **$F^*(C_5 \boxtimes G_{27}) < 17.5$** (consistent with $7\sqrt{5} = 15.6525$ and $F^*(\overline{G_{27}}) = 27/7$). Also checked the cubic $\vartheta(C_7)$ cohomomorphism $49 C_7 \le C_7^3 \sqcup 7 C_7^2 \sqcup 49 K_1$ (passes $\alpha$ at $N=1,2$: `147<=152`, `24010<=24043`; 1-line disproof at $N=1$ via $\boxtimes \overline{C_7}$: `343 > 336`).
  - **Socratic Step 11 Findings (NEW — Attack A: Non-Perturbative Char-0 `W10` & Hermitian $\Theta_{\mathrm{tr}}(C_7)$, Verified Independently):**
    1. **Exact Fourier-Dual Projection Equivalence of $\alpha_{\mathrm{tr}}$ (`Theorem 11.1 [PROVED — ALL CAYLEY GRAPHS]`):**
       - By translation covariance $\widetilde{P}_x = \bigoplus_{a \in A} P_{x+a}$, $\alpha_{\mathrm{tr}}(\mathrm{Cay}(A, E)) = \lambda$ holds iff there exist $b \ge 1$ and $|A|$ Hermitian orthogonal projections $\{Q(\xi)\}_{\xi \in \widehat{A}} \subset M_b(\mathbb{C})$ with $\frac{1}{|A|}\sum_\xi Q(\xi) = \frac{1}{\lambda} I_b$ and $\sum_\xi \chi_\xi(s) Q(\xi) = 0$ for all $s \in E$.
       - Yields a 5-line proof of strict $\alpha_{\mathrm{tr}}(C_7) < \vartheta(C_7)$ (`Q(0) Q(3) = \beta_0 Q(0) =>` commuting projections with $\beta_0 \notin \{0, 1\}$!) and a 1-line proof that $\alpha_{M_D(\mathbb{C})}(C_7^{\boxtimes n}) < \vartheta(C_7)^n$ strictly for EVERY $n \ge 1$ and EVERY finite $D \ge 1$ (cubic irrationality of $\vartheta_7^n$). Gate `G1` ($C_5^{\boxtimes 2}$) pinpoints why the $n=1$ proof stops at $n \ge 2$: $\widehat{Z}_n(\xi) = 0$ on all $7^n - 5^n$ frequencies having at least one $\pm 3$ coordinate (matching $C_5^{\boxtimes 2}$'s `{(1,2),(2,4),(3,1),(4,3)}`).
    2. **All-Field Tube-Peeling Lower Bound (`Theorem 11.2 [PROVED — 3 LINES]`):**
       - Averaging $K_2^{\boxtimes(n-1)} \boxtimes C_q$ tubes proves unconditionally for EVERY field $\mathbb{F}$ (including char 2!): $\mathcal{H}_f^{\mathbb{F}}(C_5^{*n}) \ge \frac{5}{4} \cdot 2^n$ (exact `5.0` at $n = 2$ for every field!) and $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}^{*n}) \ge \frac{7}{6} \cdot 2^n$. Char-2 ($\mathbb{F}_{16}$) hugs $\frac{5}{4} \cdot 2^n$ tightly (`5, 11, 21, 87` vs `5, 10, 20, 80`).
    3. **Exact $n = 2$ Char-2 vs. Char-0 Circulant Separation on $\overline{C_7}^{*2}$ (`Theorem 11.3 [EXHAUSTIVELY PROVED + EXACT Z[\zeta_7] NORM]`):**
       - Over $\mathbb{F}_8$ (char 2), exact meet-in-the-middle finds `0` 5-term and **`258` exact 6-term** circulants on $\overline{C_7}^{*2}$ (e.g., $A_6 = \{(0,0),(0,1),(1,0),(2,2),(5,5),(6,6)\}$), whereas over $\mathbb{C}$ (char 0) **exhaustively `0` of all 5- and 6-subsets work** (exact min complex circulant rank = **`7`**).
       - Exact $\mathbb{Z}[\zeta_7]$ $5\times 5$ obstruction determinant of $A_6$ is $14(\zeta^5 - \zeta^4 - \zeta^3 + \zeta^2)$ with exact field norm **`N(det) = 2^6 · 7^8`**, proving $p = 2$ is the unique unramified prime where $A_6$ collapses (via $2 c_1 = 0$ at $x = y = \pm 1$). Simultaneously exposed the **Circulant-vs-Non-Circulant Trap**: non-circulant $\operatorname{minrk}_{\mathbb{C}}(\overline{C_7}^{*2}) \le 5 < 7$ (via 5-coloring of $C_7^{\boxtimes 2}$), so circulant bounds alone do not bound $\mathcal{H}_f^{\mathbb{C}}$ or $\xi_f$.
    4. **$C_5^{*3}$ (`125`v) Rigidity & 1-Line OR-Product Non-Supermultiplicativity:**
       - Exact $B_3$-reduced `Tracial_NC(C_5^{\boxtimes 3}) = 11.00889354 < 11.180340 = \vartheta(C_5^{\boxtimes 3})` (`min_z = -9.54e-4`), proving $\xi_f(C_5^{*3}) \ge \mathbf{11.354456} > 5^{3/2}$. Compact unit-sphere Hermitian orthogonal reps of $C_5^{*3}$ hit `3.3e-14` (`max|dot| = 8.0e-8`) in $\mathbb{R}^{13}$ (`= \chi(C_5^{\boxtimes 3})`) and hit hard walls in BOTH $\mathbb{R}^{12}$ (`loss = 2.65, max|dot| = 0.41`) and $\mathbb{C}^{12}$ (`loss = 2.12, max|dot| = 0.30`); norm-regularized non-Hermitian real `M = UV^T` collapses completely at `r = 11` (`max_err = 1.000`).
       - Proved in 1 line that BOTH $\mathcal{H}_f^{\mathbb{C}}$ (`27 < 7 × 4.5 = 31.5`) and $\xi_f$ (`27 < 9 × 3.857 = 34.71`) fail OR-product supermultiplicativity on $G_{27} * \overline{G_{27}}$ (and $C_5 * C_5$: `5 < 6.25`), pinning down the exact structural missing link for Attack A: humanity currently has no general all-$n$ lower bound on unbounded non-circulant $\operatorname{minrk}_{\mathbb{C}}(G^{*n})$ (or $\xi_f(\overline{G}^{*n})$) strictly above $\max(\alpha(G^{*n}), \vartheta(G^{*n}))$.
  - **Socratic Step 12 Triad Findings (NEW — Parallel 3-Track Cross-Pollinating Triad, Independently Verified `0` Errors, `research/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md`):**
    1. **Unified Cross-Track Breakthrough — Exact Basis-Invariant Core-Sum & Two-Pole Edmonds Geometry (`Track A + B + C`):**
       - Proved exact Basis-Invariant Core-Sum Identity for EVERY edge-free linear code $H = \ker(P) \le \mathbb{F}_7^d$ ($V = H^\perp$): $|H| = \vartheta_7^d / (1 + \Sigma_{\mathrm{Core}}(V))$ (`u_1 = 0.801938, u_2 = 0.356896`; verified to `4.44e-15` on all 45 bases of `S41-11` and `1.95e-14` on 60 bases of `th_219`), giving the basis-free equivalence $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7) \iff \Sigma_{\mathrm{Core}}(H^\perp) \ge e^{cd} - 1$.
       - Across all 2-block cuts $S$ ($|S|=2r$) of a 3-block code $W$, $\Sigma_{\mathrm{Core}}(V_S) = F_0^r - 1$ is **identically constant**, while Rényi-2 energy $R_2(V_S) = \sum_{\xi \neq 0} w(\xi)^2$ obeys exact Parseval + 1-line Cauchy–Schwarz (`Theorem B5`): $|Z(S)|/7^r \le R_2(V_S)/(1 + R_2(V_S))$ (`Spearman(R2 vs |Z|) = +0.9488`, $p = 1.02 \times 10^{-30}$). Exposes the **U-shaped Two-Pole Collapse**: low-$R_2$ flat Dual-Bohr pole (`Y6_neg`: `|Z|=612, w3={}, R2=0.2992, F_6=0.4573, root=0.878`, toward which Edmonds drives `th_219: |Z| 12,950 -> 2,806, [1,1,2] 3 -> 0, R2 0.8747 -> 0.6232, F_6 0.8835 -> 0.6466`) vs. high-$R_2$ coloop/`Thm B1` pole (`R2=2.96, F_6=0.7282..0.7689`). Also verified $\lambda_2(Z) \approx 0.45|Z|$ peaks strictly on $Z_0$, proving why flat-pole bounds require $Z_0$-modulated duals.
    2. **Track A — `Theorem A1` ($C^*$ Kill), `Theorem A2` (Border-Minrank Collapse), & New Char-2 Record `365`:**
       - `Theorem A1 [PROVED + SYMPY]`: On $Z_0(C_7^2)$, balancedness forces $Q(3,0)=Q(3,\pm 1)=0$ ($\beta_0/u_1 = 0.6920 < 1$) and $Q(3,2)+Q(3,-2)=(1+\beta_0)\mathbf{1} = 1.555\mathbf{1}$, impossible in ANY unital $C^*$-algebra by Halmos's 2-projection theorem (passes `G1`); explicit Farkas dual kills $Z_0(C_7^3)$ (`min E^T w = +6.1986`); at $n=4$, `(1,1,1,3)` crosses $\beta_0/u_1^3 = 1.0760 > 1$ (`16` orbits survive), refuting `Z_0`-face pruning as an all-$n$ bound.
       - `Theorem A2 [PROVED + SYMPY]`: Explicit rank-2 real $5\times 5$ and $7\times 7$ families $M(\varepsilon) = U(\varepsilon)V(\varepsilon)^\top$ prove unconditionally for EVERY $k \ge 2, n \ge 1$ that $\underline{\operatorname{minrk}}_{\mathbb{R}}(\overline{C_{2k+1}}^{*n}) = \underline{\mathcal{H}}_f^{\mathbb{C}}(\overline{C_{2k+1}}^{*n}) = 2^n = \alpha$, permanently sealing border-rank / projective-closure approaches to `W10` (only affine pole-excluding Nullstellensatz or compact Hermitian $\xi_f$ survive).
       - New char-2 record: $\mathcal{H}_f^{\mathbb{F}_{16}}(C_5^{*8}) \le 365$ (`rate = 2.090675`, `0` violations across all `6,561` points, `c5_star8_f16_witness.json`), proving $\Theta(\overline{C_7}^{*8}) \le 365 < 392.755 = \vartheta(\overline{C_7}^{*8})$ and $\Psi^{\mathbb{F}_{16}}(C_7) \ge 3.348200$.
    3. **Track B — All-$r$ Edmonds Theorems (`B0–B4`), Genuine `DenseV` ($r=8..22$), & Canonical `min-B_W` Frontier:**
       - Proved `Thm B0` (subset-invariance, singular/coloop validity, convolution monotonicity), `Thm B1` (universal shortened-subcode factorisation), `Thm B2` (penalized `min-B_W` duality, verified `1.09e-10`), `Thm B3` (all-$t$ Cauchy–Davenport rigidity on $H_5^{\oplus t} + u\tilde{v}^\top$, `16,416` exhaustive), and `Thm B4` (operator-valued Bochner quotient lifting $|L|\alpha_{\mathrm{tr}}(\Gamma/L) \le \alpha_{\mathrm{tr}}(\Gamma)$, killing both Stage 40 Lovász-saturating 3D orbits at $\le 5.03481 < 5.21675$).
       - Exhaustive Edmonds collapses all 6 Stage 41 extremizers (`S41-11: 0.72822`, `th_219: 0.64658 [|Z|=2,806]`, `trkC2_187: 0.62146`, coloop `evo_452/trkB_225: 0.72822`); adversarial minimax MCMC (`r=4: 4.47419 = 0.73189 F_0^4`, `r=6: min|Z|=3,260, F_6=0.64667`) exhibits `n_sub42=0, wt3([1,1,3])=0` witnesses, **refuting** naive pivot-to-`BUT` proofs.
       - Certified first `A41-22`-compliant `DenseV` shears ($s/r < 0.0993$, `r=11, 12, 22`; at `r=8` 8D-FFT `5.76M`v, Edmonds cuts holes `3.3×–12.6×` to `0.7106 F_0^8`; at `r=11`, `2/40` random Edmonds bases expose coloops). Canonical `min-B_W` keeps `B_W/(7 F_0^r) = 1.055..1.060` constant while proving `LU_share` decays strictly as $(F_0/7)^r = 19.818^{-t}$. Nonlinear coset unions of worst linear extremizers fail (`alpha(G(M_Opus)) = 4` exact, `th_219 >= 8`).
    4. **Track C — `alpha(Z4_H150_152_4D) <= 28` (3-Line Zero-SDP Proof), `42/52` Orbits Closed `< 27`, & 6D Primal Barriers:**
       - 3-line arithmetic proof (`-I = g^2`, $\alpha_{-I}(C_7^3\setminus\{0\}) = 32$ exact CP-SAT): $8|S| \le 6(33)+32 = 230 \implies \alpha(\mathrm{Z4\_H150\_152\_4D}) \le \mathbf{28}$ (beating Schrijver `<= 29`, tightening `cls 150, 152 <= 395`). Greedy LP-killing + exact CP-SAT closed **`42/52` (`80.8%`)** orbits `< 27` (`10` orbits `k9..k0` left, `k9/k8` at `26/29` leaves closed; tabu hits `26` `148×`, `27` `0×`).
       - `1.53M` 6D HNF evals yielded continuous lattice `Y_1050` (`0` conflicts) and 6T C++ forge hit **`1,099`** (`> 33^2`, `<< 1,198`), diagnosing the **5D Domain-Wall Penalty**; Hajós shears lock at `3^d` (`Thm C-QC1`) and cubic Meyer sets cap at `1.9938`. Also proved pairwise Fourier commutator energy fires on nonlinear `C_5^4_keyed_flat` (`G1` catch).
  - **Socratic Step 13 Findings (NEW — Landmark $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ via Zero-`±3` Core-Only Duality & `K=2` Core-$L^1$ Theorem, Independently Verified `0` Errors, `research/socratic_step13_theta_lin/STEP13_REPORT.md`):**
    1. **Four New Unconditional All-$r$ Theorems (`Thms 13.1–13.4 [PROVED + VERIFIED TO < 1e-10]`):**
       - `Thm 13.1` (Core-Minimax & Positive-Part Duality): $\vartheta'_{\mathrm{Core}}(G_S) = 1 + 1/\min_{\mu \in \mathcal{P}(Z)} \max_{\mathrm{Core}}(-\widehat{\mu}) \le 1 + 1/(\min_\mu \mu^\top F_0 \mu)$, with 2-line bound $M^{-1} \ge ((F_0^r-1)^{-1} + \mathbb{E}_p[\widehat{\mu}_+])/\Pr_p(\widehat{\mu}<0)$ capturing `91.4%–98.4%` of true $M^{-1}$ (while diagnosing that bare $L^2$ `1 + 1/min_QP` loses exponential rate `rt: 0.982 -> 0.993`).
       - `Thm 13.2` (Exact $K=2$ Unconstrained Core-$L^1$ Duality & $K=1$ Positive-Part Duality): Capping Core duals at $0 \le y(\xi) \le 2w(\xi)$ (zero `±3` modes, zero blowup!) yields exact unconstrained primal $\vartheta'_{\mathrm{Core}, K=2}(G_S) = F_0^r - \min_{g \ge 0,\,g(0)=1,\,\mathrm{supp}(g)\subseteq\{0\}\cup Z(S)} \sum_{\mathrm{Core}} w(\xi)|\widehat{g}(\xi)|$ (and at $K=1$: $\sum_{\mathrm{Core}} w(\xi)\widehat{g}(\xi)_+$; passes `Gate G1` on $C_5$).
       - `Thm 13.3` (Core-Subtraction / Hole-Positive Duality): $q = w - y \in [0, w]$ maximizes $\sum_{\mathrm{Core}} q$ subject to $\sum_{\mathrm{Core}} q\chi_\xi(z) \ge 0\;\forall z \in Z(S)$, proving $K=1$ saturates $F_0^r$ iff $\exists \mu \in \mathcal{P}(Z)$ with $\widehat{\mu} < 0$ everywhere on `Core`.
       - `Thm 13.4` (Soft-Tile Tiling Obstruction from $K=2$): $\|(f_0 * g) - \widehat{g}(0)/F_0^r\|_\infty \le \frac{1}{F_0^r}\sum_{\mathrm{Core}} w(\xi)|\widehat{g}(\xi)|$.
    2. **Certified `r = 2..8` (`5.76M`-Vertex!) Zero-`±3` Scaling (`0.40%–0.47%` of Frequencies Suffice!):**
       - `r=4, 6` exact HiGHS: zero-`±3` $\vartheta'_{\mathrm{Core}}$ hits **`100.000%` exact equality** with full Schrijver on `S41-11 [2,6] (0.7282)`, `trkC2_187 [3,7,13] (0.6214 = \bar\vartheta^3/F_0^6)`, and `th_219 [0,3,10] (0.6466)`. `K=2` captures **`91%–100%`** of the gap on 17/17 tested matrices (`RandEF_r5`: `K2 = 0.494–0.531 [rt 0.869–0.881]`; `Y5_neg [3,-1,-1,0,-1]` stands out as an outlier `R2=0.754, K2=0.8942 [rt 0.9779]`; `Y6_neg`: `K1=0.7458 [0.9523], K2=0.5792 [0.9130]`).
       - `r=8` (`5.76M`v, zero-trust unitary 8D-FFT ADMM): `M_{H_5}^{\oplus 4}` hits `K1=0.6473 (rt 0.9471)` & `K2=0.5306 (rt 0.9238, 5-dig exact)`; `DenseV_MH5_Bbad_r8 [13,14]` (`n_sub42=0, wt3={}`) hits `K1=0.8634 (K_eff=1.22)` & `K2=0.7481 (rt 0.9644, K_eff=2.60)`; `DenseV_th219fam_r8 [0,10]` (`|Z|=101,444`) hits **`K2=0.8585 (rt 0.9811, K_eff=2.23)`** (beating Track B's full 5.76M-freq `0.9312`!); and `Y8_neg` (`|Z|=6,512`, `0.11%` holes) hits **`K1=0.5849 (rt 0.9352)`** & **`K2=0.5055 (rt 0.9183, LB 0.4258 / rt 0.8988)`**!
    3. **Sharp Analytic Moment Capture & Subspace Anatomy:**
       - At the `K=2` minimizer $g^*$, pure $L^2/L^4$ Hölder $L_2^{3/2}/L_4^{1/2}$ captures **`71.3%–81.4%`** of the exact $L^1$ gap (`L_4/L_2 = 2.53 = O(1)` on `Y6_neg`), showing $|\widehat{g}^*|$ stays $O(1)$ on `Core` rather than blowing up to $M$. Active holes of `th_219 [0,3,10]` & `trkC2_187` collapse to 4D subspaces (`W_act^perp` supported on `8/12` & `9/12` coords); all `r=6` benchmarks contain `28–221` zero-hole codim-2 Core subspaces (`enrichment 1.24×–2.15×`).
  - **Socratic Step 14 Triad Findings (NEW — Unparked All 3 Tracks in Parallel + Live Cross-Pollination, Independently Verified `0` Errors, `research/socratic_step14_triad/STEP14_TRIAD_SYNTHESIS.md`):**
    1. **Track 1 — `Theorem 14.1` (One-Sided Huber-$L^2$ Duality `[PROVED + VERIFIED r=2..8]`) & Two Anti-Mirage Kills:**
       - Refuted unconstrained `Thm 13.4` tiling ($\Delta_\infty(M_{H_5}^{\oplus t}) \le 0.1167 = O(1)$), adversarial $L^2/L^4$ (single-mode $L_4$ spiking, `rt: 0.945 -> 0.981` even with Bochner $\widehat{g} \ge 0$), $T_\rho$ noise damping, and bare subset-averaging `R_2 <= 0.92235^r + Thm B5` (`|Z| <= 6.4565^r >> F_0^r`).
       - **`Theorem 14.1` (`[PROVED]`):** With $C^1$ convex one-sided Huber $\phi(u) = u^2$ ($u \le 1$), $2u - 1$ ($u > 1$), $V_{L^2}^+(S) = \min_{y \ge 0\text{ on Core},\; 1+\sum y\chi \le 0\text{ on }Z} \sum y^2/w = (F_0^r - 1) - \min_{g \ge 0,\,g(0)=1} \sum_{\mathrm{Core}} w(\xi)\phi(\widehat{g}(\xi))$, giving pure-$L^2$ Schrijver bound $\vartheta'(G_S) \le 1 + \sqrt{(F_0^r - 1)V_{L^2}^+(S)}$. Exact tensor-multiplicative on $M_{H_5}^{\oplus t}$ (`1 + V_L2+ = 2.131706^t`, `rt_CS = 0.96360^r`), **zero subexponential drift from `r=2..8`** (`M_{H_5}^t, Y6_neg, Y8_neg`: `rt_CS = 0.9626 -> 0.9603`, `Dir rt = 0.9424 -> 0.9326`), and beats Step 13's `K=2` on `DenseV_th219fam_r8 [0,10]` (`0.8572 < 0.8585`). Dissected `A41-22` `DenseV` `r=11,12` coloop cuts (`14/500, 4/500, 5/500` — 100% caused by weight-4 dual words with $c_k^\top u_k = 0$).
    2. **Track 2 — `Z4_H150_152_4D` `47/52` (`90.4%`) Closed `< 27`, Exact `28.750` Inhomogeneous SDP/RLT Barrier, & High-$R_2$ 6D Falsification:**
       - Closed 5 more full $N/H$-orbits (`k9, k8, k7, k6, k5` all 100% `INFEASIBLE` for `>= 27` via HiGHS/SCIP, independently audited `0` errors), leaving ONLY **5 open orbits (`k4..k0`, `80` vertices)** cleanly checkpointed in `z4_scip_master_cert.json` (~`6–7` wall-hours at depth-2 splitting on 6T CPU).
       - Proved `28.75000 = 115/4` stays exact even for full $N/H$-block-diagonalized **inhomogeneous `Las_1` Moment SDP + Quadratic RLT + 760 Vertex-RLT + 400 Schrijver cuts**, AND after separating `69` sparse-subgraph cuts + `14` ultra-dense half-spaces (`|W|=283` holds `alpha=17..18`).
       - Decisively falsified high-$R_2$ 6D Dual-Bohr primals across 17 verified `[12, 6]` codes (`R2 in [0.2881, 3.2972]`, `Spearman(R2 vs MIS) = -0.43`, complementing Track 1's exhaustive `5,980` `r=6` + `13,201` `r=7` negacyclic/cyclic scan). All extreme `R2=1.13..3.30` codes stayed far below `th_219` (`K2 = 0.6078..0.7646`; `CLARABEL` `Thm 14.1`: `F3_neg` `CS_F = 0.7842, Dir_F = 0.6863`; `SA_Y5twin_balanced` `CS_F = 0.8314, Dir_F = 0.7294`; `SA_Y5twin_det1150_maxR2` `CS_F = 0.8933, Dir_F = 0.8234`).
    3. **Track 3 — Post-`Theorem A2` Invention: `Thm 14-3A.2` Krein–Schur Product Decomposition (`C_5 \boxtimes G_{27} <= 14`), Exact `Thm 10.5` Barrier, `$2 \in I_3$` Parity Prototype, & Non-Commuting `Thm 14.1` Lift:**
       - `Thm 14-3A.1` (`[PROVED]`): Exact Chebyshev `Thm 10.5` error $\delta_m(L) = 1/\sinh^2((2m+3)\operatorname{arcsinh}(1/\sqrt{L}))$ beats `CS41` on $G_{27}^2$ (`Las_6: 46.216 < 49`), yet requires `k = 23` on $G_{27}^3$ ($\Omega(n \cdot 3^n)$; $\Omega(n \cdot 5^{n/2})$ even with oracle IS cap $\|D_n\|_{\mathrm{op}} = (5^n-1)/2$).
       - `Thm 14-3A.2` (NEW Positive Invention `[PROVED + DUAL-SOLVER]`): Exact Krein–Schur Product Decomposition ($P_S Q_W = 0$), passing `Gate G1` (`C_5 \boxtimes C_5`: tight `4.4721 <= 4.4721`) and giving a new `5×5`-SDP proof of $\alpha(C_5 \boxtimes G_{27}) \le 14 < 15 < 15.6525 = 7\sqrt{5}$ (`13.89197 > 13.41641 = 6\sqrt{5}`).
       - `Thm 14-3A.3` (`[PROVED — 2 LINES]`): Every symmetric fitting matrix of $C_7$ has $p \ge 4$ or $(p=3, q \ge 2)$, forcing $p_2 \ge 13 > \vartheta_7^2$ at $n=2$.
       - `Thm 14-3B.1/2` (`[PROVED + SYMPY]`): Scalar compactness + PSD + ALL 2-point clique inequalities fail Positive Control $G_{27}$ (`\vartheta_{clq}(G_{27}) = 9.000`). Any affine char-0 Nullstellensatz beating `365^{n/8} = 2.090675^n` (`11` on $C_5^{*3}$) strictly requires an even-integer certificate $2^m \in I_r(M(X))$ (SymPy-certified `$2 \in I_3$` Fano prototype; rank deficit `11 - 8 = 3` on $C_5^{*3}$).
       - **Live Cross-Pollination Lift (`Thm 14-3C.1/2`):** Proved BOTH `Thm 13.2` (`K=2`) and Track 1's `Thm 14.1` (Huber-$L^2$) lift unconditionally to ALL non-commuting tracial projections on linear quotients ($\alpha_{\mathrm{tr}}(G_S) \le 1 + \sqrt{(F_0^r-1)V_{L^2}^+(S)}$, verified `CLARABEL = SCS = 1.131706` on $M_{H_5}$), while proving `Gate G1` (`C_5^4_keyed_flat: CoreSum = 0`) refutes operator-norm capping $Q(\xi) \preceq 2w(\xi) I_b$ and full-graph unconstrained `Thm 13.2`/`14.1` collapses to $\vartheta_7^n$ via $M_{\mathrm{Lov}}^{\otimes n}$.
  - **Socratic Step 15 Findings (NEW — Option 1 Deep Analytic Attack on `Theorem 14.1`, Options 2 & 3 Cleanly Shelved to Return, Independently Verified `0` Errors, `research/socratic_step15_thm14_1_proof/STEP15_REPORT.md`):**
    1. **Three New Exact All-$r$ Theorems (`Thms 15.1–15.3 [PROVED + VERIFIED]`):**
       - **`Thm 15.1` (Exact Scale-Free Huber-$L^2$ Identity & Implicit-$Z$ Equivalence):** Proved $V_{L^2}^+(S) = 1 / \min_{\mu \in \mathcal{P}(Z(S))} \sum_{\mathrm{Core}} w_S(\xi)(\widehat{\mu}(\xi)_-)^2$, $\alpha_{\mathrm{tr}}(G_S) \le \vartheta'(G_S) \le 1 + (L(S)-1)/\sqrt{E_{\mathrm{neg}}(S)}$, and $\operatorname{supp}(\mu) \subseteq Z(S) \iff (\mu \in \mathcal{P}(\mathbb{F}_7^r) \wedge \sum_{\mathrm{Core}} w_S \widehat{\mu} = -1)$ (independent `CLARABEL` gaps `1.7e-10..2.8e-9`; `Gate G1`: $E_{\mathrm{neg}}(C_5) = 1.000000000000$, single $C_7 = 1.0000000000$).
       - **`Thm 15.2` (Variable-$k$ Cut Duality & Near-Optimal $C_7^{\boxtimes k}$ Schrijver Primal Projection — `[Step 16 Precision Fix]`):** Generalized $2r$-column cuts to ANY cut size $m = n - k$: $\bar\vartheta^k \le \vartheta'(G_S) \le \bar\vartheta^k e^{\varepsilon n}$ and $\alpha_{\mathrm{tr}}(\overline{C_7^{\boxtimes k}}) \le \alpha_{\mathrm{tr}}(G_S)$ (Step 16 `Thm 16-B2` corrected the Step 15 lower-bound typo $\bar\vartheta^k \le \alpha_{\mathrm{tr}}(G_S)$, which fails at $k=1$ on both $C_5$ and $C_7$), proved $Z([n]) = \emptyset$ whenever $e^{\varepsilon n} < 2$, and proved $\nu_{I_k}(\eta) = \sum_{\xi_{I_k}=\eta} w_S(\xi)$ obeys $\sum_\eta \nu_{I_k}(\eta)\prod_{j=1}^k(1 + 2t_j\cos\frac{2\pi}{7}\eta_j) \equiv \bar\vartheta^k e^{\varepsilon n}$ (`err <= 1.1e-14`) with $\widehat{\nu_{I_k}}(a) = 7^r f_0^{(S)}(H_{I_k} a)$ an $e^{-\varepsilon n}$-near-optimal Schrijver primal of $C_7^{\boxtimes k}$ (shrinking $k=3 \to 2,1$ on `th_219` collapses holes `12,950 -> 68 -> 4`, activates `E_sgn = 2.72..4.24`, and drives `HubDir/L = 0.6335..0.6487` vs theoretical floor `0.6214`).
       - **`Thm 15.3` (Shifted-Block $R_2$ Contraction & Cauchy–Davenport Hole-Partition on `DenseV`):** For $M = M_{H_5}^{\oplus t} + u v^\top$ with $v_i \in \mathcal{B}_{\mathrm{bad}}$, ALL `24/24` nonzero shifts $\gamma v_i$ have $\sum w \equiv F_0^2$ and $\sum w^2 \le 0.91587218 < 1$ (forcing all 6 nonzero layers $\gamma \neq 0$ to decay as $\le 6 \cdot 0.915872^t \to 0$, so 100% of asymptotic $R_2 \sim \frac{1}{7} 1.5623^t$ lives on Layer $\gamma = 0$); across all 8 directions $v \in \mathbb{P}^1(\mathbb{F}_7)$, $|\Sigma_1(v)| \le 19$ (`17` with unique $z_0 \in \{0,\pm 1\}$ single `(0,0)` for `(1,3),(1,5)` vs `19` with 2 extra $z_0=\pm 1$ singles for `(1,4),(1,6)` — directly explaining the `3×` hole and `E_neg` split across `48` `r = 6` shears: `1.41` vs `1.15`).
    2. **Six Honest Anti-Mirage Kills & Raw `r = 8` (`5.76M`v) `DenseV` Benchmark:**
       - `Kill 15-1`: `E_sgn = 1.0000` whenever $|Z| \ge |\mathrm{Core}|$ ($\mu \ge 0$ mandatory).
       - `Kill 15-2`: Low-degree Core dual ansatzes (`1p-wt/rho`, `2p-prod`, 57-param `RadLP = 0.994`, 25-param `LinLP = 0.958`, 91-param `PQLP = 0.885`) fail at $r = 6$.
       - `Kill 15-3`: Un-Edmondsed 2-block matrices approach `E_neg -> 1` (`M_adv_r4 = 1.0516 [rt 1.0127]`, `th_219_ORIG = 1.0591 [rt 1.0096]`); raw `r = 8` (`5.76M`v) `DenseV` shears hit `E_neg <= 1.346..1.494` (`Dir_F_ub = 0.9009`, `|Z| = 63k..83k`, `R_2 = 0.60..0.62`).
       - `Kill 15-4/5/6`: Unweighted Bochner Core-cliques $\Gamma_{\mathrm{Core}} \cong \overline{C_7^{\boxtimes m}}[V_S]$ cap at $L(S)$; Layer-0-only `DenseV` duals fail whenever $u \in Z(M)$ (`3/5` `r = 6` shears) and pure block-separable kernels erase $U$ (`M4-3`); 1-block Cauchy–Davenport + Hausdorff–Young Hölder on $g_3$ bottoms out at `3.3177..4.540 > 2.4725 = F_0^2`.
  - **Socratic Step 16 Parallel Cross-Pollinating Triad Findings (NEW — All 3 Unparked Tracks Complete & Independently Verified `0` Errors, `research/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md`):**
    1. **Track 1 — Nonlinear/Tracial `Thm 15.2`, 5-Line $\alpha_{\mathrm{tr}}(\overline{C_7}) < \bar\vartheta_7$, 3D Core-Free Span Split, & `5.76M`v `DenseV` Dual (`Thms 16-B1/B2/B3, 16-A1`):**
       - **`Thm 16-B1` (`[PROVED + VERIFIED TO 1e-16]`):** Generalized `Thm 15.2` (Core-Sum identity, Gibbs law $\pi(\xi)$, $k$-variable polynomial identity, $C_q^{\boxtimes k}$ Schrijver primal projection $\nu_{I_k}$) to ALL arbitrary nonlinear independent sets AND ALL non-commuting tracial projection families $\{P_x\} \subset (\mathcal{M}, \tau)$ (verified on Gate `G1` keyed-flat $C_5^4$, $C_7^{1..5}$ `I_3..I_367`, and non-commuting $M_9(\mathbb{C})$ umbrellas).
       - **`Thm 16-B2` (`[PROVED + SYMPY]`):** 5-line proof of $\alpha_{\mathrm{tr}}(\overline{C_7}) < \bar\vartheta_7$ even in $\mathrm{II}_1$ factors ($Q(1) = (1 + 2\cos\tfrac{2\pi}{7})Q(2) \approx 2.2470\,Q(2)$, contradicting $\operatorname{spec}(Q) \subseteq \{0, 1\}$); corrected Step 15 `Thm 15.2` lower bound.
       - **`Thm 16-B3` (`[PROVED EXHAUSTIVELY]`):** Over $\mathbb{F}_5$, $u_1^{(5)} = \beta_0^{(5)}$ (1D saturates $\partial_1^+(j)$); over $\mathbb{F}_7$, exhaustive B&B (`1,484` nodes) proves $\max_{U\text{ 2D core-free}} \sum_{\xi \in U_3} w(\xi) = \mathbf{0.397359} < \mathbf{0.554958} = \beta_0$, forcing $\dim(\mathrm{span}(\partial_1^+(j))) \ge 3$ at every coordinate of any $\varepsilon = 0$ linear code.
       - **`DenseV` Duals & Kills (`Thm 16-A1`, `Kills 16-1A..1C`):** Block-specific per-layer product duals crush all 4 worst `r=6` shears (`0.785–0.940 F_0^6`) and certify the first `< F_0^8` dual on `5.76M`v `RawDenseV_#2` (`0.98416 F_0^8`, `176` params, `maxZ=-1.2e-15`); Edmonds 2-col $B_3$-swaps kill $u \in Z$ (`80%–95%`) and crash `CoreLP` to `0.508–0.593 F_0^6` (`max m_3 = 2 < 3` on `40/40` `r=6` shears). Honest kills: rank-1-per-layer product duals degrade to `rt_t -> 0.9996` on raw un-Edmondsed `r=8` (`Thm 16-A1`: `{u,2u,3u} ⊆ Z(M)` forces $\psi(0) \ge 7 S_0$); fixed $k=2$ Schrijver polytope gives `min Q_{33} | (P_0=1) = 0`.
    2. **Track 2 — EXACT `52/52` CLOSURE: $\alpha(\mathrm{Z4\_H150\_152\_4D}) = \mathbf{26}$ (3-Solver Certified `SCIP == HiGHS == CP-SAT`):**
       - Closed final `5/52` orbits (`k4..k0`, `5,929` leaves, `0` open leaves, `47.4m` wall on 16T; independently rebuilt & audited `0` errors in `verify_step16_track2.py`), closing **BOTH** highest-LP open Order-8 flip-axis $B_5$ classes (`cls 150` $Q_8$ & `cls 152` $\mathbb{Z}_8$) strictly below `C23 = 367` at **$|S| \le 363 < 367$**.
       - Non-SDP gap X-ray (`566`v, `21,007`e): $\vartheta = 30.1959$, $\vartheta' = 30.1370$, Geometric LP + `Las_1` + RLT + cuts `= 28.750000`, exact $\alpha = \mathbf{26}$ (`-13.9%` below $\vartheta$, `-9.6%` below geometric LP; `wit26` has `14.16%` $\mathbb{Z}_4$ Lovász spectral leakage and `97.72%` non-DC energy outside $\{0,\pm 3\}^4$).
    3. **Track 3 — Division-Free Parity Nullstellensatz $2 \in I_6(M_{G_{\min}})$, `DualNPA_2^{tr}` Beating `Primal Tracial_NC`, & Krein–Schur Calibration (`Thms 16-3A.1/2, 16-3B.1, 16-3C.1`):**
       - **`Thm 16-3A.2` (`[ZERO-TRUST SLP CERTIFIED]`):** 15-vertex vertex-minimal undirected $G_{\min}$ (`\operatorname{minrk}_{\mathbb{F}_2} = 6 < 7 \le \operatorname{minrk}_{\mathbb{F}}` for all $\operatorname{char} \neq 2$) certified by an explicit division-free **16,802-node $\mathbb{Z}[a, b]$ SLP** proving **literal $2 \in I_6(M_{G_{\min}}(a, b))$** (`40/40` symbolic $7\times 7$ minor lifts verified, `10/10` + `25/25` random $\mathbb{Z}^{54}$ $7\times 7$-det trials == `2`, 61-bit primes == `2`).
       - **`Thm 16-3A.1`:** Exact $\mathbb{Z}[\zeta_5]$ minor-norm GCD of Mergen `A11` is **`2^4 · 5^{18}`** ($p = 2$ unique unramified prime); $\operatorname{minrk}_{\mathbb{F}}(C_5^{*3}) \ge 10$ all fields; honest boundary: $\mathbb{F}_2$ `rk <= 10` (`d=2`) remains SAT on `44v, 52v, 68v` coupled subgraphs of $C_5^{*3}$, so `W10` parity NS requires Schur rank `d >= 3`.
       - **`Thm 16-3B.1` (`[DUAL-SOLVER + G1 KEYED-FLAT PASSED]`):** Full `DualNPA_2^{tr}` (length-4 dual words in $Q(\xi)^2=Q(\xi)$ with exact $\widehat{A}$-translation covariance) strictly beats `Anchored1.5` / Stage 29 `Primal Tracial_NC`: **`10.2106 < 10.3014`** on $C_7^2$ (`3.1954^2`) and **`4.1032 < 4.1280`** on $(\overline{C_7})^{\boxtimes 2}$ (`2.0256^2`); 10-irrep $B_3$-Wedderburn `Anchored1.5` hits `35.2437` on $C_7^3$ (`343`v) and `8.9815` (`2.07865^3`) on $(\overline{C_7})^{\boxtimes 3}$; passes Gate `G1` keyed-flat $C_5^4$ (`6.49e-14`).
       - **`Thm 16-3C.1` & Kills:** Verified $\alpha(C_5 \boxtimes G_{27}) \le 14$, $(C_5 \boxtimes G_{27})^{\boxtimes 2} \le 277.15 < 17.5^2$ (`q=12` channel dilution vs `245`/`215`); killed entrywise $G_W$ bounds (strictly inactive) and spin-2 complex Hermitian $C_7$ (`min sum(ev[3..7]^2) = 0.5057`).
  - **Socratic Step 17 Findings (NEW — Direct All-$n$ Attack on $\Theta_{\mathrm{tr}}(C_7) \stackrel{?}{<} \vartheta(C_7)$ via Fourier Projections $\{Q(\xi)\}$, Zero Side-Quests, `research/socratic_step17_theta_tr_c7/STEP17_REPORT.md`):**
    1. **Four New All-$n$ Theorems Directly on $C_7^{\boxtimes n}$ (`Thms 17.1–17.4 [PROVED + VERIFIED]`):**
       - **`Thm 17.1` (Exact All-$n$ Operator Core-Sum, $\varepsilon = 0$ Duality, & Random-Background Dilution):** Proved $\sum_{\mathrm{Core}_7^n} w(\xi) Q(\eta+\xi) = e^{\varepsilon n} I$ (`SymPy`: `1+2u_1+2u_2 == \vartheta_7`; err `<= 4.4e-16`), exact $\varepsilon = 0$ duality $\alpha_{\mathrm{tr}}(C_7^{\boxtimes n}) = \vartheta_7^n \iff \alpha_{\mathrm{tr}}((\overline{C_7})^{\boxtimes n}) = \bar\vartheta_7^n$, canonical unital CPTP channel $\mathcal{E}_\eta(X) = e^{-\varepsilon n}\sum_{\mathrm{Core}} w(\xi) Q(\eta+\xi) X Q(\eta+\xi)$, AND proved the exact algebraic form of `p_F -> 0` dilution: subtracting uncorrelated random projections ($c_{\mathrm{rand}} \equiv \gamma_n$) from `(P5)` leaves literally `-1` out of `e^{\varepsilon n}` (`mean normalized covariance = -e^{-\varepsilon n} -> 0`).
       - **`Thm 17.2` (Exact Chebotarev Support Floor — Permanent Seal on Subspace-Restricted `DualNPA`):** Proved in 4 lines that every nonzero $h$ supported on $\{-1,0,1\}^n \subset \mathbb{Z}_7^n$ satisfies $|\operatorname{supp}(\widehat{h})| \ge 5^n$ (1D Chebotarev `min_sval = 0.296105`; tight on $\mathrm{Core}_7^n$), permanently sealing ALL low-dimensional subspace/small-subset restrictions of $\{Q(\xi)\}$ (including Step 16's 3D `span(\partial_1^+(j))` suggestion for $n \ge 4$).
       - **`Thm 17.3` (Universal Projection-Sum Trace Inequality):** 3-line Gram-matrix proof (`G = V^*V = I + A`, $\operatorname{Tr}(A)=0$) that $\tau((S-I)_+^2) \le \frac{M-1}{M}\tau(S^2-S)$ for every sum $S = \sum_{j=1}^M Q_j$ of orthogonal projections (matching BFGS adversarial max `0.900000` at $M=10$).
       - **`Thm 17.4` (Exponential Grassmannian Overdetermination & Primal Verdict):** Proved $\mathrm{DOF}/\mathrm{EQS} = 2(\bar\vartheta_7/3)^n e^{\varepsilon n} = 2 \cdot 0.703305^n e^{\varepsilon n} \to 0$ for all $b \ge 1$. Smooth complex Hermitian Grassmannian L-BFGS (`probe1b` + 1,500-iter `probe4` polish) hits every classical code (`1e-13..1e-22`) and hits hard stationary padded-classical walls on every test above $\alpha$ — including first unsealed `C_7^2 (b=161, r=16)` (`1.271e-3`, higher than proved-impossible `10.50` `1.064e-3`), `(C_7^c)^2 (b=81, r=20)` (`2.5/81` exact), `C_7^3 (34,1 / 67,2)` (`1/2244`, `4.5228e-4` exact), and `(C_7^c)^3 (9,1 / 17,2 / 25,3)`.
    2. **Decisive Diagnostic Kill (`Kill 17-1`):** Dual-solver LP (`HIGHS == CLARABEL`, diff `<= 2.2e-10`, `probe3`) proves that even at exact $\varepsilon = 0$, mixed non-Core distributions dodge ALL maximal cliques of $H_n = (\overline{C_7})^{\boxtimes n}$ for every $n \ge 2$ (`n=1..5`: `1.1099 -> 0.9936 -> 0.8858 -> 0.7907 -> 0.7051`, `root = 0.9325`), permanently killing 2-point clique-packing obstructions on $\{Q(\xi)\}$.
  - **Socratic Step 18 Findings (NEW — Head-to-Head Dual-Front Attack Strictly on $C_7^{\boxtimes n}$, 100% Zero-Shared-Code Audited `8/8 PASS`, `research/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md`):**
    1. **Track 1 — Primal Asymptotic Front (`4/4 PASS` in `verify_step18_track1.py`):**
       - **Exact Continuous-Torus Lattice Theory (`Thms 1A-1, 1A-2, 1A-3 [PROVED — ALL-d]`):** Proved Exact $L_1$-Box Conflict Bijection (enabling exact Meet-in-the-Middle up to $d=13$), Universal 50% Cayley-Lattice Drop ($\deg(<2) > 0 \implies \alpha(G_{\mathrm{conf}}) \le M/2$), and Exact Shifted-Floor Deletion Bound ($\overline{d}_{\mathrm{floor}}(Y_d) = \sum_{x\in\Lambda\setminus\{0\},\|x\|_\infty<2}\prod_j \min(1, 2-|x_j|)$, certifying $\alpha(C_7^5) \ge 349.0600$ and verified `0`-conflict floored MIS `356` on $Y_5 = \mathrm{neg}(3,-1,-1,0,-1)$).
       - **Continuous-Torus Lattice Wall (`~3.21 << C23`) & Laurent Mahler-Measure Wall:** `0 / 2,744` two-sided Laurent polynomials with $M(P) \ge \mathrm{C23}$ survive wt $\le 3$ impulses (`max r_ub = 1.89979 < 2`, Jensen + Residue Theorem); cyclic/negacyclic zero-conflict lattices cap at $\sqrt{10} = 3.1623$ while over-dense lattices suffer `~1.80^d` conflict blowup (`d=6..13: 16 -> 1,534`); 12T SA discovered new verified `0`-conflict non-cyclic lattice records **`d=4: 105` (`3.201086`)**, **`d=6: 1,092` (`3.209005`, `> 33^2`, `+42` vs `Y_1050`)**, `d=7: 3,255`, `d=8: 11,025`, `d=9: 34,125` — saturating near `~3.21`.
       - **Rigid 7-Wrap Force-Chain Jamming & Single-Frame Cavity Perfection (`Thm 1B-1`):** `I_tandon(367)` (`[974,977,972,978,977]` contacts/axis) & `X_tandon(367)` (`[976]*5`) form directed $7m$-wrapping force chains on all `5/5` axes (`0` continuous Keller slack under $\|\varepsilon\|_\infty < 1/2$). Exhaustive `67,161`-pair scan of `I_tandon` (`avg_blk = 5.3062`, `blk1 = 375`): `max |F| = 4` (`0` induced $C_5$); even `721`-vertex 2-layer slabs (`2/7` of 5D torus) and $L_\infty \le 2$ balls stay near-perfect ($\vartheta(H_{\mathrm{free}}) \le k + 0.009$, $\alpha = k$ OPT).
       - **Refutation of `baseR5`'s `3.259317` Ceiling + Port Scarcity Census:** Zero-solver-trust primal-dual audit certifies **`368.417935 <= theta(G_710) <= 368.703547`** (Track 1 converged `368.540`, `rate >= 3.260379`, `theta^2 >= 135,731.77 > 135,092.55 = C23^{10}`), strictly refuting `H_6`'s `367.8178` ceiling (`G_bridge900` reaches `368.943`, `3.261308`). Yet the exact 16,807-vertex bridge census of $\mathbb{Z}_7^5 \setminus (I_{\mathrm{tandon}} \cup X_{\mathrm{tandon}})$ shows extreme port scarcity (`(1,1): 6` [100% in `P_8`], `(1,2): 0`, `(2,1): 2`, `(2,2): 15`), throttling finite $m=2$ squares (`H_atom/H_ref = 134,753 OPT`; 12T C++ DLS on `G_710^2`: `134,753` seeded / `133,755` cold).
    2. **Track 2 — Global Dual Invention Front (`4/4 PASS` in `verify_step18_track2.py`):**
       - **`Thm 2A-1` & `Thm 2A-2`:** Sealed PSD principal-minor / Gurvits / Schatten-$\theta$ (`\lambda_{\max}(M) \le \vartheta(\overline{G}) \implies \operatorname{Tr}(M^\theta) \ge \vartheta(G)`, fails `G_27` at `>= 9`), all diagonal-sign-invariant seminorms ($f(M) \ge f(I) = |V|$), $X_{I,I}=J$ (OR-product trap failing `Gate G1` on $C_5^2$), and SymPy-certified complex permanent (`per(M_2)=0` vs `2`) & $S_3$-immanant (`imm_{(2,1)}(M_3)=0` vs `3.4641`) non-submultiplicativity.
       - **`Thms 2B-1 & 2B-2`:** First Alon–Tarsi / CLP / $\mathbb{F}_7$ Hilbert-function audit in 41+ stages. Monomial bound `< \vartheta_7^n` needs $D < 0.7584 n$, whereas CLP $\rho_7(1/3) = 6.1562 \gg 3.5$, Alon–Füredi forces $\deg_{\mathbb{F}_7}(P) \ge 2n$, certified $C_7^{1..4}$ codes have near-generic Hilbert functions (`min_deg(P|_B=0) = 4, 9, 14`), and trig separating LPs need `dim = 7, 37, 123 >> |I|`. Proved exact Lovász Isometry $U_I^* U_I = I_{|I|}$ (`err <= 1.3e-15`).
       - **`Thm 2C-1` (Closes 12-Stage Misconception on Stage 29 `Open Lemma S29-MacroSOS`):** SymPy-certified $\Sigma_q B_q = 2 I_q, \Sigma_q \mathbf{1} = \mathbf{1}, \det(B_q) = 2$ proves an **exact degree-preserving affine isomorphism** $\operatorname{Span}_{\le k}\{I, P_x\} \equiv \operatorname{Span}_{\le k}\{I, F_y\} \equiv \operatorname{Span}_{\le k}\{I, W_y\} \equiv \operatorname{Span}_{\le k}\{I, S_x\}$, so EVERY fixed-degree $k$ SOS / `Tracial-NPA_k` in Void $\{W_y\}$ is IDENTICAL to vertex `Las_k` / `Tracial-NPA_k` and stays $\boxtimes$-supermultiplicative! `Void-Schrijver(C_7^n)` (both `>=` and exact covariant `==`) snaps identically to $\vartheta_7^4 = 121.1522$ at $n = 4$ (`3.1846 -> 10.7245 -> 36.3449 -> 121.1522`).
  - **Socratic Step 19 Findings (Blackboard team session; `research/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md`; zero-shared-code lead verifiers in `verify/`):**
    1. **ϑ(G_710) ∈ [368.510472, 368.511006]** [VERIFIED, `verify/v_theta_cert.py`]. ϑ(G_712) ∈ [368.88994, 368.89043]. α = 367 OPT on all G_710 relatives.
       - **Correction to Step 18:** its "primal" values 368.540 / 368.943 were SCS overshoots, above the certified upper bounds.
       - The ϑ-excess comes entirely from 8–10 frame-flip ports. These close at G_712. Whole frames add ≤ 0.9; there is no frame map.
       - Square 134,753 is OPT on the 27-atom quotient. Cube 49,496,015.
    2. **Thm H1 + Thm D1:** minrk_F(G_678) = 339 exactly, over every field.
       - Fractional Haemers equals χ̄_f on C_5[q] (it is max(α_w, |q|/2)), and on H_6 (371), R (339), G_678 (339) and G_710 (371).
       - Haemers-type bounds are dead on this whole route.
    3. **Letter route:** Θ(C_7)^5 ≥ Θ_w(H_6).
       - The PP upper bound holds. Exact PP and OSL-B are REFUTED (counterexamples).
       - Deficit-tolerant theorem: relative deficit ε < 0.3418% suffices to beat C23.
       - Every m ≤ 15 code is ≤ Z_m^{1/m} < 367.5494, so Stage 36's B1 retirement was a fixed-m artifact.
       - Best verified H_6 rate 367.4156, i.e. Θ(C_7) ≥ 3.2586036, below C23 (Track P marked skeletons). The top-relation obstruction makes core efficiency decay.
    4. **Thm D2 (pentagon sandwich), the KEY reduction:**
       - Θ_w(P*) ≤ Θ_w(H_6) ≤ 322 + Θ_w(Q), where P* = C_5[359,19,8,8,348].
       - ϑ_w(P*) = 367.58856 [VERIFIED, two solvers + exact rational]. Its 5th root is 3.2589102, above C23.
       - Exact α_w(P*^m) for m = 1, 2, 3: 367; 134,753; 49,475,407. That is 99.870% of ϑ at m = 3; C23 needs 99.9893%.
       - So the letter route and G_710/G_712 (via P_R = C_5[327,316,8,8,19]) are exactly the open question "is Θ = ϑ for a non-uniformly weighted C_5?".
       - Equivalently, by Vrana: is the fixed-type capacity C(C_5;p) equal to Marton's λ(C_5,p)?
       - The literature says this is OPEN (Tuncel et al. 2009; Charpenay–Le Treust–Roumy 2023/25), and no sub-ϑ bound is known for any weighted odd cycle.
    5. **Corner mechanism** (theorist): ϑ charges 3−2√2 per port at P_K = C_5[K,1,1,1,K] [VERIFIED limit]. The observed 0.1888/port on G_710 matches f_ϑ(45/16) = 0.18834.
       - Gains can appear only at m ≳ K. That explains all m ≤ 4 null results.
       - **CORNER conjecture:** κ < κ_ϑ = ln(4−2√2).
       - Any separating functional must be weight-adaptive, since spectral points are convex in C_5 weights.
       - New primal design target: near-uniform pentagon cores (zero PP deficit, Θ = ϑ).
    6. **Round 3–4 constructions** [VERIFIED, `verify/v_c5codes.py`, `verify/v_families.py`]:
       - α_w(P*^4) = 18,172,133,441 OPTIMAL (lead re-proved). P*^5 ≥ 6.674e12 (367.180).
       - 2-zone pattern codes: **α_w(P*^16) ≥ 1.0984934e41, rate 367.324453** (87,440 words, 0 clashes). P_R^16 rate 335.290787 (+32 → 367.2908). Both below Track P's 367.4156 and C23's 367.5494.
       - On P_K: the corner constant c ∈ [1.1128, 1.1716], where ϑ = 4 − 2√2. The strong form κ = 0 is refuted. k-zone codes = k-th strong power of a weighted pattern graph (self-similar recursion).
       - Short-cycle / hierarchical families are capped at ≤ 367.5164 [PROVED].
    7. **Upper side:** the Hu–Tamo–Shayevitz LP gives f* ≥ ϑ on every weighted pentagon for ϑ, minrk_F over every field, and their geometric means [PROVED]. No sub-ϑ bound is known on any weighted C_5.
    8. **Open:** 3-zone codes; a ϑ-type bound on the k-zone pattern graph uniform in k; a rigorous single-block ceiling; Track M frame jobs K = 6–8 still running (K = 5 certified: ϑ ≤ 368.42 < ϑ(G_710)).
  - **Core Structural Signal Across All 41 Stages + Steps 1–18 (Honest Razor-Thin Unsealed Frontier):**
    - **Dual Front (`< \vartheta_7`):** Almost every fixed-degree, submodular, bilinear/Schatten, permanent/immanant, diagonal-sign-invariant norm, low-degree adaptive $\mathbb{F}_7$/trig polynomial, $< 5^n$-support restriction, 2-pt clique, CPTP-entropy, AND fixed-degree Void-$W$ `MacroSOS` route is now cleanly sealed. Only (i) **char-$\neq 2$ affine pole-excluding bounds on $\mathcal{H}_f^{\mathbb{C}}(\overline{C_7}^{*n})$ / $\xi_f(\overline{C_7}^{*n})$ exploiting $\det(B_7)=2$**, and (ii) **exponential-degree ($k \sim 1.055^n$) / multi-party non-commutative global void-exclusion** remain unsealed.
    - **Primal Front (`> 3.2588407548` / `= \vartheta_7`):** Pure continuous lattices jam near `~3.21`, single-frame `I_5` cavities are rigidly locked into near-perfection by 5/5-axis 7-wrap force chains (`Thm 1B-1`), and 2-frame unions (`G_710 / G_bridge900`) genuinely lift $\vartheta^{1/5}$ to `3.2606..3.2613` yet stall on finite $m=2$ squares due to scarce inter-frame bridges (`6 + 2`). Breaking `C23` primally hinges on **higher-power ($m \ge 3$) or $K$-frame ($K \ge 4$) globally rotated Dual-Bohr unions** (or direct $d = 6$ non-lattice discrete search seeded from `Y_6 = 1,092` targeting `>= 1,198`).

## 2026-12-16 (end of session) — WHERE WE LEFT OFF
**Corridor unchanged:** 3.2588407547 ≤ Θ(C₇) ≤ ϑ = 3.3176672074. The session stopped by the user's decision: "not really getting anywhere".

**Read first next time:** `research/socratic_step19_blackboard/review/LEAD_READ_NOTES.md`. It has the full-history duplication table: most Step 19 "findings" restate upper_attack_v6, frontier_v2 or Stages 26–30. Also read `research/socratic_step20_theorists/00_BRIEF.md`, a one-page ledger of every closed route.

**Discoveries this session (with honest novelty status):**
1. **Linear capacity = weighted Davenport constant.**
   - Edge-free linear codes are exactly ±1-weighted zero-sum-free (equivalently dissociated, distinct-subset-sum) column sequences. So Θ_lin(C₇) = 7^{1−1/δ}, with δ = lim D_±(ℤ₇^r)/r.
   - Lovász + [5,3]₇ give D_±(ℤ₇^r) = ⌊5r/2⌋+1 exactly for r = 1, 2, 3, 4, 6, 8. D_±(ℤ₅^r) = 2r+1 for all r. r = 5 is the [13,8]₇ question.
   - The literature check (Marchan–Ordaz–Schmid, Adhikari–Grynkiewicz–Sun, dissociated sets, limited-magnitude codes) found no such link and no bound below r·log₂7. **These exact values look new to that field.** But gen25/26 already used the same computational form ("sidon_13_8").
   - Files: `blackboard/L1_linear_state.md`, `verify/v_lin_davenport.py`.
2. **Conjecture L:** α_lin(C₇ⁿ) = 7^{⌊3n/5⌋}, so Θ_lin = 7^{3/5} = 3.2141. Every Edmonds-minimised extremiser rounds to m₃ ≤ ⌊r/2⌋. Unproved.
3. **The per-step sumset-growth / Kneser route is dead.** Slow growth is not periodic. What remains is exponential doubling of dissociated Hilbert cubes, which is Stage 29 S29-B2-Main.
4. **The [13,8]₇ decision:**
   - G34 is an automorphism result, not an existence reduction.
   - gen26's exact DFS was audited as sound, but a random-branch timing puts the full run at ≥ 10 days on 30 threads. **Not run, by decision.**
   - A calibrated dual Core-Sum SA finds [10,6] and [12,7] exactly but gets only 0.21 against τ = 0.023 for [13,8]. The objective itself is Gen 9 G29's.
5. **Step 20 theorist sessions** (`research/socratic_step20_theorists/`, 4 seats, reasoning only, about 2.2M tokens):
   - The char-≠2 algebraic door is D3 (tracial) plus exceptional primes.
   - Void exclusion is Lasserre at the same degree.
   - Composition dichotomy: any assembled certificate either restates AR / Θ < ϑ or is a spectral point.
   - Every known spectral point has f(C₇) ≥ ϑ.
   - **Net:** a proof of Θ < ϑ needs either a new asymptotic-spectrum point below ϑ on C₇, or an n-uniform level-≥2 SDP analysis that beats the LP rate. Both are recognised hard open problems.
   - Branch A: Ψ-C's "Theorem A" is Step 19 R8, not new. The known necessary conditions for Θ = ϑ cannot conflict, because each lives inside a relaxation with limit ϑ. Only non-convex realizability conditions (Ψ-N's "marginal realizability") could separate.
6. **Where a construction's gap is lost:** ≥ 96% of the record's gap to ϑ is lost inside the 5-D intermediate's own ϑ, not in gluing (Ψ-C, from r12's identity).

**Left off at:** the open question Q-Ψ (`04_SYNTHESIS_BRANCH_A.md`). Does the symmetrised Delsarte LP with spectrum vanishing on types of weight ≤ τd keep value ϑ^d e^{−o(d)}? Not run. First check the Rao bound / Delsarte orthogonal-array duality and gen21 W2-1.

**Process lessons:**
- Repeated re-derivation of known results; check `LEAD_READ_NOTES.md` and `git log` before calling anything new.
- No long runs.
- Theorist sessions are reasoning only.

## 2026-12-16 (later) — lead's full read of the unread review slices
Read `upper_attack_v6` (log for generations 1–24 and the barriers index), `c7_frontier_v2` (theory map, 45-seal ledger, seminars 1–4, stages 3–6), Stages 28–30, the external sprints, the dead-ends registry, the chronicle, the Stage 26 theory map and the c7_new_math reports. Notes and a duplication table are in `research/socratic_step19_blackboard/review/LEAD_READ_NOTES.md`.

Result: most of Step 19 rounds 7–8 and r8–r14 restates earlier work.
- Galois obstruction: Seminars 1–2, W29.1, S42.
- F_c: W28.4.
- r13's 92%: discovery_v5 §4.1.
- r14's one-±3 concentration, sum-free law and parity balance: W20.2, W19.3, R29-1.
- r12 routing: Stage 26 anomaly §4.2.
- The owner's Hopf, E₈, spin, phase and φ ideas: cycle 37, spiralcore, Step 7, Wall 32, R30-1.

Genuinely new, and none of it moves Θ: C₃/C₉ Galois-silent, Lemma P/AR, the negative routing-kernel answer, and the r13/r14 nulls. BREAKTHROUGHS §7 and OPEN_PROBLEMS §8 corrected.



---

## 2026-12-16 (Step 21, evening) — massive closure & synthesis campaign

**Campaign:** `research/socratic_step21_breakthrough/` (7 seats + lead synthesis `STEP21_SYNTHESIS.md`; anchor `bb2c058`).

- **Q-Ψ: strength-blind for d=1..12 (closed at the LP level).** All 54 feasible cells of the D₇≀S_d-symmetrised Delsarte type-LP with OA-strength vanish on frequency types of weight ≤ T equal ϑ^d (max relative deviation 3.0e-13; dual bounds θ^d+8.6e-9). T_max(d)=0,1,1,2,3,3,4,4,5,6,6,7 (LP-only wall, strictly below Rao); d=11 T=7 and d=12 T=8 are exactly infeasible by rational Farkas certificates. C5 gate passes (d≤11). The literal "primal OA" strengthening is refuted (OA strength does not force difference-type counts to be uniform; its correct projection form has the same row space as the spectral rows). ⇒ no Delsarte-level MR lever; the growing-strength OA blueprint is LP-consistent.
- **char-7 D1 at n=3: negative.** Correct bracket is [9.33651, 10.3939]. The only char-7 effect is on non-optimal Z7^n circulants (their F7 rank *rises*). Next: test 7-integrality of Step 1's `O_idem(C7³) ≤ 35966/979` certificate.
- **α(U_lowe_K6): unresolved; evidence says 367.** ILS 5.75e9 iters, clique LP 377.55 (odd-cycle tight; 11 valid α≤367 cuts do not move it), no 368. CP-SAT (7 workers, 7200 s from 15:11 ET) still running; will write `multiframe_alpha/results/alpha_K6_cut.json` (~17:11 ET). K7/K8 not attempted.
- **Face II level-3 first data:** Las₃⁺(C7²)=10=α; sparse Las₃⁺(C7³)=34.194→34.118→34.110 (above full level-2 ≈34.0); C5² gate pass (5). G27 control impossible by brute force (G27² level-3 = 37,772,649 states); no n-uniform ansatz.
- **Construction synthesis:** keyed-coset OA census negative (d4 best 105<108; d5 sampled 343<367); high-T Q-ψ optimum is indecomposable; exact optima' low-weight Fourier mass collapses with d (OA-like: wt1 4.9e-2→1.4e-4, wt2 0.747→2.2e-3 for d=2..5).
- **Spectral synthesis:** admissibility filter; candidates S1 weighted-pentagon fixed-type gap (Θ_w(C5;p*)<ϑ_w), S2 tracial n=4 (Aitken 3.3126), S3 mixed Lovász–Motzkin Θ_mix(θ); new negative θ_α≥ϑ for all α.
- **Literature:** no new sub-ϑ claim; public lower record still 6.99e-9 below C23; new imports: honeycomb representation hierarchy, higher-order Delsarte dual, exact-size integrality/capacity cuts.

**Next:** S1 weighted-pentagon type-LP; nonlinear / exact-size strengthenings of Q-Ψ; S2 tracial n=4; Face-II G27 control; finish α(U_lowe_K6); char-7 7-integrality check. See `research/socratic_step21_breakthrough/STEP21_SYNTHESIS.md`.


---

## 2026-12-16 (late evening) — Step 22 planning: the Grand Blackboard dispatch

Plan and recon (no new theorem): `research/socratic_step22_grand_blackboard/` — `DISPATCH_PLAN.md` (roster of ~30 seats across six schools + command, ledger protocol, hypothesis-card template, scoring, wave schedule, seeded attack board), `EXTERNAL_FRONTIER_AUDIT.md` (late-2026 OpenAI/Anthropic scan: no new Θ(C₇) claim; top imports I1–I8), `PROBLEM_ANATOMY_PHYSICS.md` (equivalent formulations, phase-transition/order-parameter reading, physics-native H1–H7).

Step 21 follow-up snapshot: CP-SAT t=1 subproblem returned UNKNOWN after 900 s (sol_size 1905; `multiframe_alpha/results/cpsat_K6_t1.json`); main CP-SAT (7 workers, 7200 s from 15:11 ET) still running.

Goal unchanged: Θ(C₇). The first wave (8 seats) is specified in `DISPATCH_PLAN.md` §7 and is ready to launch.


---

## 2026-12-16 (evening; Step 22) — Grand Blackboard Rounds 1–5 (closure & cross-pollination)

Full record: `research/socratic_step22_grand_blackboard/` — `ROUND1_SYNTHESIS.md` … `ROUND5_SYNTHESIS.md`, `wave1/*/README.md` (+ ROUND2/3/4/5 notes), `HYPOTHESIS_LEDGER.md`, `KILL_LEDGER.md`, `ASSUMPTION_LEDGER.md`, `BLACKBOARD.md`. **Corridor unchanged. No new theorem decided Θ.**

**Closed/killed in this campaign:**
- H22-006 "pass-band leakage" is a Delsarte-LP consequence (P_pass(a*)=(θ/7)^d; six independent derivations) — withdrawn. OA strength does not raise the floor; BCK LP-tight gives θ^d exactly.
- Scalar moving-subspace bound at C7² is 18.048229 (corrected from 21.9758); E=std frame-profile m=1 is 39.817; random m≥2 fails; θ-ceiling numerically certified d=2 (138 LP vertices + DNN) and d=3 (20 types, 2-vertex DNN) — scalar-profile family cannot beat θ numerically; d=4 open; OA(1)-sharpened d2 ceiling still θ².
- 1RSB annealed–quenched gap exponential; real-space RG trivial; idempotence-CS and Tseng–Yu exact-size type-LP cuts valid but no drop; effective sum-product vacuous; Stepanov–Bombieri m=1 base 3.5; valuation-weighted Smith–Haemers non-multiplicative; adelic ledger per-matrix; additive-588 no lift; twisted C14 SDP closed; HA imports exhausted.
- **Tracial n=4:** SCS eps=1e-4 value 121.5245 INVALID (22/38 blocks negative; min eig −3.28e−4); tight SCS (eps 1e-5, PID 1343045) + CLARABEL (PID 1034847) still running, no valid value yet. B4 isotypic-basis reduction validated: n2 10.30137002, n3 35.24365523 (full-matrix check passed); n4 reduced 3,192 vars / 38 blocks / svec 20,072.
- **Mixed Lovász–Motzkin:** G27 control PASS; d6 convexity repaired (Ψ65=1217.583865); only endpoint Ψ66=1109 fails; sufficient gap (L_int)+(E′); falsifier affine ⇒ Θ=Θ_mix(1/2)²/θ ⇒ 3.278704 (any Θ_lo>3.2787 kills affineness).
- **char-7:** 7-integrality unresolved (certificate missing); char-free floor 28/3 recovered; missing lemma M2 = C7² FracHaemersRep d/s≤35966/2937 or O_idem(C7²)≤10276/979.
- **α(U_lowe_K6):** CP-SAT 7200 s FEASIBLE 367..377; all 304 single-removal LPs invisible; SAT portfolio unknown; unresolved.
- One-shot Haemers H(C7)=4; Tracial_NC(C7²)=10.30136962 (corrected). See KILL_LEDGER/HYPOTHESIS_LEDGER.

**Next:** read n4 result when it lands (verify feasibility first); then θ-ceiling d=4/exact; mixed-LM L_int; char-7 M2.


## 2026-12-16 (Round 6, while n=4 solvers run) — archive/external/cross-track synthesis

Full: `research/socratic_step22_grand_blackboard/ROUND6_SYNTHESIS.md`. Corridor unchanged; CLARABEL n=4 (PID 1034847, 2.5h) + tight SCS (PID 1343045) still running (no valid value).

- **CT-A [Proved+Num]:** DNN-θ ceiling for mixed-LM — Z=X^{⊗d}/θ^d dual-feasible, λ_DNN(M_{d,k})≤θ^{−d} ∀d,k; "one cone, three ceilings". DNN cannot certify LM gain.
- **Archive:** α(U_lowe_K6)≤370 (was 377; Track-M θ∈[370.2877,370.3533]); K7≤373, K8≤377. **ILas₂ door** executed: C7³ Las₂⁺ near-optimum violates integrality (371/406 moments in (0,1/343)); ILas₂(C7²)=10, ILas₂(C7³)≤34, C7⁴≤116. Tracial n4 gates max(108,TN2²=106.118,3TN3=105.731)≤TN4≤121.152193. θ-ceiling d4 via 35-type eigenmatrix; char7 n2 bracket [89/8,12.2458]; old mixed-LM bound.
- **W6-1 [Idea]:** Li 2612.15316 O(G), O_p(G) entanglement-assisted spectral point: Θ(C7)≤Θ*≤O(C7). O(C7)<θ open; cheap Hermitian fits fail (5.8/5.7/5.5); live target full indefinite-S SDP (7×7). Meiburg route refuted.
- **Ledger:** Tracial_NC supermultiplicative ⇒ L_NC≥3.278639; TN4 diagnostic only; A12 fails LM; A1 false in general after Li.

Next: ILas₂(C7³)∈{33,34}; Li O(C7) SDP; θ-ceiling d4; tracial n4 when it lands; α(U_lowe_K6) 367..370.


## 2026-12-16 (late night) — tracial n=4 solvers FINISHED (no valid value)

- **CLARABEL** (11380.9 s): status **NumericalError**, value 124.28621 (invalid); full check M eigmin −0.00643, L −0.00389. Not a result.
- **tight SCS** (3849.6 s, iter 9375): value **121.23492047**, but block min eig −7.188e−5 (block 19, L, λ=1, m=36), eqres 3.10e−8, min ρ₂ 5.86e−6, pobj −121.234920, dobj −121.234297, gap 6.23e−4, res_dual 0.0229 → **still slightly infeasible; NOT a valid bound**. Value is 0.068% **above** θ⁴=121.152193 (root 3.318233>θ).
- Open: whether Tracial_NC≤θ^n was ever proven or only observed (n≤3). If not theorem, a n=4 value above θ⁴ is possible and the tracial sequence may cross θ. Next: feasibility repair/repeat with better conditioning; verify θ⁴ premise.
- Files: `wave1/rep_tracial_quantum/r3_n4_result.json`, `r3_n4_fullcheck.json`, `r5_scs_tight_result.json` (commit 6ba99e9).


## 2026-12-16 (Round 7, tracial adjudication) — θ⁴ ceiling retracted; valid feasible point 121.130202

- **Both n=4 solver outputs are invalid**: CLARABEL NumericalError 124.286 (full check M eigmin −0.00643, L −0.00389); tight SCS 121.234920 (block mineig −7.188e−5, eqres 3.1e−8, min ρ₂ 5.86e−6, dual residual 0.043 un-certified). Neither is a bound.
- **Tracial_NC(C7^n) ≤ θ^n is NOT a theorem.** It was only observed at n=1,2,3 and asserted in code; the Round-5 sentence claiming it recorded in Stage29 is retracted. So TN4 > θ⁴ is a priori possible.
- **New valid feasible point:** L-BFGS penalty projection of the equality-projected SCS x → φ=5.2e−33, block mineig −7.05e−17, eq 0, min ρ₂ 5.55e−6, objective **121.130202** ⇒ **Tracial_NC(C7⁴) ≥ 121.130202**, a₄ ≥ 3.31751664 (θ=3.31766721; θ⁴−0.02199). The n≤3 extrapolation 118.8–119.1 is refuted: the sequence jumps to essentially θ.
- **TN4 vs θ⁴ is OPEN:** 121.130202 ≤ TN4 ≤ ?; SCS heuristic 121.234920 (+0.0827 above θ⁴), dual heuristic 121.234297; θ⁴=121.152193 lies inside. If TN4>θ⁴ then a₄>θ ⇒ L_NC=sup aₙ≥θ ⇒ the tracial route cannot prove Θ<θ. Data point that way (a₄≈θ).
- Repair attempts (convex combo with 108-code moment, cutting-plane LP, penalty continuation) failed; CLARABEL rescaling recommendations in ROUND7_TRAcial.md §5.
- Files: wave1/rep_tracial_quantum/ROUND7_TRAcial.md + r7_*.py/.log/.npy (commit follows).


## 2026-12-16 (Step 23) — Grand Convocation (8 fields): synthesis

Full: `research/socratic_step23_convocation/STEP23_SYNTHESIS.md` + seat READMEs. Corridor unchanged.

- **θ-ceiling d=4 certified [Num]**: 35-type LP=θ⁴; 2-vertex DNN (λ .9246/.0754; P eigmin −2.8e−12, residual 2.7e−12); 1500 Dirichlet q min 141.23. d=4 wall refuted.
- **Number theory: Integral Delsarte (IDel)** [Num]: integer autocorrelation N(d). D_int(7,2)=10=α (LP floor 11; |C|=11 integer-infeasible). ILas₂(C7ⁿ)≤D_int(7,n) [Proved]. D_int(7,3)∈{33,34} open. Only live arithmetic door = integrality gap; valuation/height spectral points refuted.
- **Tracial n=4:** raise 121.130202 → **121.14885761** (a₄=3.317644371; 99.9972% θ⁴; deficit 3.34e−3) via x0-homotopy; valid. TN4 vs θ⁴ open.
- **AG-1 θ-rank lemma [Proved]**: τ(C7ⁿ)≤T infinitely often ⇒ Θ=L_T; uniform θ-rank bound ⇒ Θ=θ; any Θ<θ proof forces τ(n)→∞. τ=(2,3,≥3,≥3). Flat extension n=1. **O(C7)≤4** valid witness (4-dim orth rep); conflict with Step-37 F-O (O_p locked 3.5) to resolve.
- **Proof architect:** (E′) proved by tensor ⇒ mixed-LM needs (L_int) alone; but affineness is identity not bound (need all-d UB); Θ_lo>3.278704 falsifier FALSE as stated; (L_int) d=7 cliff Ψ76≥4026.3 vs 3786.6; Li block trace-norm ansatz=7; ILas₂ diagnostic only; char7 n3 no rise.
- **Probabilist:** coupling-constant Λ_n=(ϑ/7)(2u₁−Q_n); Q₂=.70052055, Λ₂=.19403411; conjecture P1 block-product saturation; P2 s_c≥.60856.
- **Combinatorics:** Bragg/hyperplane condensation; 980 d2 optima: #max lines 1 vs 2 splits sumset-29 vs -31.
- **Conjecturer:** Branch B .65 vs A .35; θ .35, affine .05, unnamed alg .20, non-closed .40.
- **Next:** IDel/ILas₂(C7³) ∈{33,34}; θ-rank programme; Li O(C7) SDP; mixed-LM (L_int) d7; coupling-constant P1; exact θ-ceiling rational; char7 M2.


## 2026-12-16 late night — OPERATION C₇ CRASH Phase 0 (8 seats, new campaign)

Charter: research/operation_c7_crash/CHARTER.md; synthesis: PHASE0_SYNTHESIS.md; 8 seat READMEs in phase0/. Corridor unchanged.

- **ERRATA (red-team):** IDel→ILas₂ reduction invalid as stated (ΣN=M² not implied by level-2 PSD; correct ILas₂≤D_int^≥; D_int^≥(7,2)=10 still; n=3 undecided). τ(2)=3 unsupported (Las₃(C7²)∈[10,10.0051]; τ=(2,≥3,≥3,≥3)); L₂ claim conditional. O(C7)≤4 not new best: Stage37 F-O numeric O_p(C7)=3.50000 → no conflict, Li lead near-dead. (L_int) missing UB; P1 Q₂ only [.700521,.816417].
- **R-column (3-seat convergence):** identity θⁿ−M=θⁿQ(C), Q=(1/(7ⁿM))Σ_{k∉Z_n}L(k)|Ŝ(k)|²; θ-tight ⇒ support⊆Z_n. Out-of-Z_n mass .067→.020 (d2→7). Bias M=max|Ŝ|/|S|: 980 d2 optima .7115/.7406/.7741; random .547; C5²=1. Bias-Dichotomy conjecture; symmetry-broken bias-conditioned θ SDP next. Delsarte LP blind (peak .308).
- **Arithmetic:** D_pc phase-count Delsarte (n2 M11 trace-LP feasible; full count vector not; SAnn violation .002024); e2 integrality 624.30 noninteger; IDel₃ conjecture. LP-opt type point a2=x−1,a3=2x−x².
- **IT-GAP:** Δ_n(s) no decay; Δ≥c>0 ⇒ Θ<θ via coupling-constant. Topology: Lefschetz/homology invariants; H₃(Ind C7²)=3·1+5good+6bad (dim 267), homology not in degree 3 (β1–3=0, odd≥5). History: Shannon Thm1 full min=7/2; n=1 LP opt; Gauss-period composition. Science: bubble no exact match; C7bar α=2,4,8; Bragg.
- **Phase 1 candidates:** R-column tests (bias-conditioned SDP, n-uniform out-of-Z bound, flat-extension/3-point); IDel/D_pc n=3; IT-GAP proof; θ-rank; topology.


## 2026-12-16 ~22:05 — OPERATION C₇ CRASH Phase 1 (4 tests + corrections)

Synthesis: research/operation_c7_crash/PHASE1_SYNTHESIS.md. Corridor unchanged.
- **Bias separator:** θ-optimal face max diagonal bias 0.50054 vs 980 d2 optima .7115–.7741; bias-conditioned θ SDP at d2: BC_diag(1,3,.7115)=10.53544<θ² (max 10.68493), still >α₂=10; d3 bias-only no cut. Bias multiplicative ⇒ BDC only at rate→θ.
- **R0 ε-column retired:** identity-only LP optimum ε_min=O((θ/7)^n)→0 (actual 2.6–18.2× floor); full Delsarte LP ε=0. Flat-extension defect threshold-dependent, no separator. 3-pt counts/diff support already in level-2 (corr .99915).
- **Arithmetic:** D_pc(7,2)=10 proved (CP-SAT over 854 Galois triples; 11 infeasible 354 s). **D_int(7,3)∈{35,36} not {33,34}** (B3-sym f34,f35 exist; C=36 sym infeasible). e1 feasible at 11; binding = trace integrality + positivity N̂≥.018786. IDel3 real 3pt LP=36; integer N3 only. Tooth ≤1.
- **IT-GAP repaired:** Phase-0 implication false; P1 interval / P2 integrated / P3 log-concavity; entropy-energy is tautology; n4=p2⊗p2; Δ4=Δ2; missing log-concavity (numerical n≤4).
- Live: bias-conditioned stability; entropy-gap; D_pc(7,3)/θ-rank; topology; mixed-LM.


**Live background (2026-12-16 22:00):** PID 2043980 topologist probe5_betti.py (Ind C7² β5 boundary, 34 min); PID 2174574 p2_lift36.py (D_int(7,3)=36 MILP lift, 9 min). Logs snapshotted; future writes uncommitted until next checkpoint.


## 2026-12-16 ~22:28 — OPERATION C₇ CRASH Phase 2 (mechanism hunt)

Synthesis: research/operation_c7_crash/PHASE2_SYNTHESIS.md. Corridor unchanged.
- Corrections: bias M_all(C×D)=max(not product; M_prim multiplies); θ-face bias price smooth & d2-only (d3 θ-face .7435 > 33-code .7077; 33-code bias span [.546,.766]); D_pc supermult (L_pc∈[Θ,θ]); D_pc(7,3)∈{33..36}; θ cubic ⇒ α_n<θⁿ ∀n.
- **Closest to proof: IT-GAP/log-concavity.** n=2 exact rational KKT two-phase (support 21→20 at s*=.56354618; Sturm LC both), Δ₂ .224→.1815; new H₂ bound Δ≥η/n min .14164; conditional Θ≤3.30981. Missing: global n2 opt (DNN gap 2.4e−3), P1/LC all n, SP n≥5.
- bias phase diagram Θ=supδ Θδ; support-cond θ d2 10.441; no engine. θ-rank; D_pc; rigidity weak; topology no bound; Branch A open.
- One bet: IT-GAP via log-concavity (49-var n2 molecule + P1); then θ-rank/new spectral point.


## 2026-12-16 ~23:00 — OPERATION C₇ CRASH Phase 3 (M1 grade)

Synthesis: research/operation_c7_crash/PHASE3_SYNTHESIS.md. Corridor unchanged.
- **M1 not certified, not killed.** n=2 global opt: proved only s=u1 (W≽0); s>u1 W indefinite; DNN frozen θ⁻² all s; K1 fails; KKT diagonal shift fails; KKT-MILP gap 17%; K2 SOS built but corrected SCS still running. Face-uniqueness proved. Global search candidate best.
- **LC**: exact envelope-response identity (factor 2); sufficient Θ_n=2Var_p(h)−(Var−E)≥0; n=1 all graphs; n=2 conditional exact; no counterexamples; P1 n5 strict local min, n6 KKT; P1 second-order never refutable. Missing proof.
- **T6 negative** (d3 BC_diag .54596 → θ³; 5 blind orbits); support-conditional θ d2 10.441, d3 36.0807; support-cond Las₂ n2=10 exact; bias-cond Las₂ unresolved; bias dead.
- **θ-rank**: AG-1 Fekete sandwich; τ(2)=3 restored (Las₃ C7²∈[10,10.000025]); τ=(2,3,≥3,≥3); A41-1 margin ~6× but not closed; L2 ladder→θ; O(C7bar)≤3, Las₂(C7bar)=2; 7-adic no.
- **Red-team corrections**: conditional constants c=.14164→3.31011 (not 3.30981), etc.; DNN gap structural; u1 degeneracy; homology β6=125, β7=392.
- Next: finish K2; prove Φ_n/Θ_n/P1; θ-rank fallback.


## 2026-12-16 ~23:50 — OPERATION C₇ CRASH Phase 4 (K2 rescue, A41-1 closed, LC round 2)

Synthesis: research/operation_c7_crash/PHASE4_SYNTHESIS.md. Corridor unchanged.
- **K2 does NOT close n=2 gate.** After fixing swapped equality/inequality rows: K2 dual bound .093122280 at .60 vs candidate .093257070 (gap ≥1.35e−4); .58 1.07e−4; .56 3.61e−5. Chain DNN .09085 → K1 .09277 → K2 .093122 → cand .093257; K2 removes 73% K1 gap. Valid direction: K2*≤.0931223 (dual feasible); SCS primal infeasible. CLARABEL SolverError.
- **A41-1 CLOSED:** direct Fourier Cholesky 35 1161² blocks; L2≥3.27208497 unconditional; τ(3) not computable (15,444² block); τ=(2,3,≥3,≥3).
- LC round2: T-LC-5/7 positive; no counterexample; E[Var]≤E false (n5); CS target; P1 unproved.
- Audit: orientation pre-fix numbers K2′ only; weak-duality direction corrected; conditional constants corrected.
- Next: stop SOS ladder at K2; focus all-n LC/P1 proof + new mechanism/θ-rank.


## 2026-12-17 ~00:12 — OPERATION C₇ CRASH Phase 5: P1 FALSE; LC stands; finite reduction lost

Synthesis: research/operation_c7_crash/PHASE5_SYNTHESIS.md. Corridor unchanged.
- **P1 block saturation FALSE in [u1,.60]** (n=3 s=.60 strict KKT, support 66, value .02860464 < m1*m2=.02862346; boundary s_c=.5956882). Δ3(.60)=.13209 (old floor .1815 void). Caveat m2*≥.09319576 (K2 lb .09312228).
- **LC survives**: spectral hierarchy C_m (C1=δ≤2Var(h)); no counterexample; Θ/CS forms; n=5 .62 search none; LC not C7-specific.
- **ANOVA was false**; corrected identity; δ≤2Var(h)⇒CS⇒LC survives. n=1 transition at φ^-1=.61803; P1-value holds .62; conditional bound 3.30570.
- θ-rank: 65 isotypic blocks, max 15444²; τ3 still blocked. Mechanism MH-1 exchangeable local-limit consistency (needs E5 Λ def).
- After P1 death: LC proof (non-product minimisers), G2 (K2 gap 1.35e−4), SP all-n (new Δ3), θ-rank, new mechanism.

**Phase 5 erratum (red-team5 addendum, 00:20):** P1 is ALSO false at .62 via the n=3 33-code branch (.028978109 < block .029098808); the earlier "P1 value holds at .62 / LC may extend to 1/φ" was block-branch-only and is withdrawn. P1 fails on (.595688,1]. At .60 code-branch Φ₃=3.18, Θ₃=.097, CS=2.67; Δ₃(.60)=.132092 ⇒ P3 Θ≤3.31075 / interval 3.31040.


## 2026-12-17 — step-back reassessment
See docs/REASSESSMENT_2026-12-17.md (full review). Corridor unchanged; P1 false; LC unproved; no current secure route — new idea required.


## 2026-12-17 — C7 DISCOVERY LAB (five sprints; full report in research/c7_discovery_lab/)

**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C7) ≤ θ=3.3176672073940954. No proof of either branch. Full: `research/c7_discovery_lab/FINAL_REPORT.md`, `BEST_BET.md`, `TOURNAMENT.md`, `TEST_LOG.md`, `KILL_LOG.md`, `MECHANISM_CARDS.md`, `WALL_AUTOPSY.md`, `IDEAS.md`, `seats/`, `checks/`.

- Sprint 0: 56 raw fresh-eyes ideas (lead 20 + two seats 18 each); classification 44 old, 5 restatement, 7 new-weak; all new-weak screened. Wall autopsy: 6 unproved load-bearing holes H1–H6 and W1–W19 (convexity, fixed level, abelian, symmetry lossless, product, two-point, marginal realizability, spectral gap, finite state). Nine field scouts produced ~30 cards. Tournament (proof architect) pre-audit top5: FI-4 25, NT-1 24, FS-1 22, FP-2 22, AG-1 22; RT1/RT2 corrections: FI-4 Q→4 (24 tie), NT-1→22, AG-1→20, AG-2→20, FI-3→16.
- **T-01 [Proved] MH-1 EXCH-θ is VACUOUS:** q_k = uniform^{⊗k} ∈ P_k is exchangeable, consistent for every k (vertex-transitive averaging; r6_branchA:151–155/256). No finite-k consistency infeasibility can ever prove Θ<θ. Independent proofs: lead, field-probability, field-algebraic-geometry, field-information, red teams. This kills the only fresh finite test; G27 ghost theorem predicted it. (Wrong claim 'uniform∈S(H) every H' corrected to vertex-transitive only; P3 counterexample.)
- **T-02 [Num refuted] CSB** pointwise conditional self-bounding `Var(a|X)≤h+(h−E)²` fails at n=5 dir1 (-1.37, 136/1438), sparse500 (-1.86, 293/1168), n=3 33-code .60 (-.457,19/66), .62 (-.454,17/56). The exact averaged identity Θ_n=E+Var_p(h)−E_q Var_q(a|X) survives. Also CNA/conditional real-rooting false.
- **T-03 [Num pass, corrected] FI-4** fractional-cover block-Marton: first lead test wrongly used KKT-p marginals (margin +.04477). RT2 correct uniform 33-code margin +.03489785; 3 orbits pass; n=4 108-code with correct α=1/3 passes +.108763. FI-4 remains unproved and θ-strength only.
- **T-04 [Num pass] corrected FP-2:** g_n(β)=log m_n(e^{−β}) has g_n″=E_q[a]−Φ_n, so Φ_n≥E_q[a] (not E/n). Passes 10 Phase-5 rows; n=3 33-code .60 Φ=3.179799649,E=.433376298; .62 Φ=1.709597949,E=.364637491. **Best bet:** CJ-1 all-n response–Dirichlet `C₁=2Var_p(h)+E−Var_q(r)≥0` plus SP ⇒ (P3) Θ<θ. Next: exact n=2 Sturm/SOS certificate for C₁ (exact rational target fixed; SymPy attempt stopped with no sign result; T-08).
- **T-05 [partial] NT-1 Hasse-norm**: n=2 Delsarte LP face rank is 8, not the claimed 28; Galois-covariant HN linear relaxation feasible at M=11 (24 vars, eq rank 5); rational α infeasible; local norm filter unvalidated (split-prime bug), no admissible point. T-06 FS-1: recovered CS-4 Part C degree-2 cohomomorphisms roots 3.0/2.56 include corridor; 5712 sweep; k=3 3.09198; degree-3 candidate = Θ=θ; degree≤6 isolator must be divisible by mθ. T-07 FSθ weighted-theta Shearer numerical false (SCS; no CLARABEL); FI-4 natural proof route dead. AG-1 n=3 pair-type calibration θ³ exact.
- Top survivors after audit/deep dive: FP-2′/C1 (best bet), NT-1, FS-1, AG-1, FI-4. Next: C1 exact n=2; handle new missing lemma Λ-Shearer defect; 423-dim type-Lasserre block; NT-1 local test; no final decision. Corridor unchanged. **Loop continues.**


## 2026-12-17 ~01:30 — C7 DISCOVERY LAB follow-up: exact n=2 C1 certificate CLOSED (conditional on G2)

- **T-09 [Proved, computer-assisted, conditional]** On the recorded n=2 rational two-phase candidate branch, `C1(s)=P(s)/Q(s)` exactly: S21 deg54/54 on [5549/10000,5636/10000], S20 deg38/38 on [5635/10000,3/5]. Exact Sturm: 0 roots for P,Q on both intervals and positive endpoints after sign normalization; so C1>0 over [u1,.60]. Reconstructed via modular interpolation (minimal T=54 for S21, 38 for S20), CRT over 60/20 primes; exact sympy values checked at .56/.60 and 1469 mod-p points. File: research/c7_discovery_lab/C1_N2_CERTIFICATE.md; checks/c1_n2_certificate.json; TEST_LOG T-09.
- Caveats: conditional on G2 (n=2 branch global optimality still open) and not all-n; SP all-n remains open. No corridor movement. Next: close G2 and extend C1 all-n; SP; n=3 33-code C1 check exists numeric.
- Commit to push follows.

- **Independent verifier (2026-12-17):** `seats/c1-verifier.md` PASS; fixed c1_modular.solve_frac Fraction-int truncation (helper only; c1_frac now matches). G2/branch remain conditional. No corridor move.

## 2026-12-17 — Ten-square → Bell-digit quotient probe (negative finite result)

- Reconstructed the graphic: ten 2×2 K4 blocks, 40 cells, 9 holes; anchors in `research/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md`. CP-SAT: no assignment of the nine holes to classes makes the ten-block partition equitable (INFEASIBLE); WL from block+holes is discrete. Support quotient irregular (deg 4/5, top 4.447), weighted quotient top 25.999 (not 24=4Δ(LK5)). Literal ten-square→L(K5) quotient does not exist. Remaining doors: weighted/defect quotient, other max 10-code. No corridor movement. Checks in `research/c7_discovery_lab/checks/ten_square_{quotient_explore,quotient_spectrum,equitable_search}.py`.
- **Follow-up 2026-12-17: all max 10-code orbits fail the equitable completion.** DP enumerates exactly 980 maximum independent sets of C7² in 3 symmetry orbits (392,392,196); our displayed code is orbit0. CP-SAT equitable-hole completion is INFEASIBLE on all three reps. That closes the literal ten-code equitable-quotient route. Weighted/defect version remains. Weighted/defect follow-up: coarse P=D⁻¹W eigen not subset of full A/8 spectrum; W thresholds all irregular (not L(K5)); min total range defect =99/99/93 for the 3 orbits (CP-SAT). No exact lumping; defect budget SDP is next. See TEN_SQUARE_QUOTIENT_ATTEMPT section. Bubble-trellis probe: state-free interpretation is exactly J(6,2) (theta=3); degenerate chord-state lift rho1.801938; Stage17 trellis top remains3.214468. Need new state-splitting.
