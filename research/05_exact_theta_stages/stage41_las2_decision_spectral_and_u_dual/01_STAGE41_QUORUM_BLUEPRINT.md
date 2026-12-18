# Stage 41 Exact-Capacity Quorum — Locked Research Blueprint

**Author:** `theory-integrator` (Chair 4 — Living Theory Map & Historical Memory)  
**Locked After:** Phase 0 Beat 0A ([00_HISTORY_CHECK_STAGE41.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_HISTORY_CHECK_STAGE41.md), [00_ADVERSARIAL_DIRECTION_AUDIT_S41.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S41.md)) & Unified Beat-0B Verdicts (`#16`–`#23`, Claude Opus 5.5 High)  
**Charter:** [CHARTER_STAGE41.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/CHARTER_STAGE41.md)  
**Repository Baseline:** `main` at `eb0cd65` (Rev 97)

---

## §0. Certified Ground-Truth Corridor, Exact Thresholds, and Phase-0 Cuts

### 0.1 Exact Unchanged Corridor
$$3.258840066218353\;\text{[Lean 4: }\texttt{ShannonC7/Main.lean}\text{]} \;<\; 3.2588407547461085\;\text{[Audited }d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

### 0.2 Audited Constants & Corrections Locked Before Phase 1
* **Exact `C23` strict thresholds ($\lceil 3.2588407547461085^d \rceil$, [OPEN_PROBLEMS.md](file:///home/callard/shannon/docs/OPEN_PROBLEMS.md)):**
  - $d = 4$: `113` (impossible since $\alpha(C_7^4) \le 112$ — zero $d=4$ primals move the corridor!)
  - $d = 5$: **`368`** | $d = 6$: **`1,198`** | $d = 7$: **`3,904`** | $d = 8$: **`12,721`** *(corrected from charter's `12,722`!)* | $d = 9$: **`41,455`** | $d = 10$: **`135,093`**
* **Linear-capacity critical constants:** $u_1 = 0.554958132087371$, $\bar\vartheta = 2.109916264174743$, $F_0 = 7/\bar\vartheta^2 = 1.572416528431162$, $\rho_* = \ln F_0 / \ln \bar\vartheta = \mathbf{0.606193906097781}$ *(correcting Stage 39's minor typo `0.6063103647`)*, `F10` Lovász rank floor $1 - \log_7\vartheta_7 = \mathbf{0.383701303905390}$, `B40-3` aligned-dense-V exponent **$k - 1$** ($0.9577874^{k-1}$).
* **Permanent Erratum `A39-1`:** `gen20` is nonzero on mixed pairs (failed via `T1-1/T1-3` & `-1/3` eig at `(6,6)`).
* **Exact `G_{27}` `C1` Floor (`#20`):** $\alpha(G_{27}) = 6$ exact; for $n \ge 2$, NEVER assert $\alpha(G_{27}^{\boxtimes n}) = 6^n$ without proof — report honestly as $\alpha(G_{27}^{\boxtimes 2}) \in [36, 42]$, $\alpha(G_{27}^{\boxtimes 3}) \in [216, 343]$, and **$\alpha(G_{27}^{\boxtimes 4}) \in [1{,}296, 2{,}401]$** (`C1` floor $= 1{,}296$).

### 0.3 Explicit Phase-0 CUT List (Zero Phase-1 Compute Allowed on Retired Directions)
1. **CUT:** `|B_2| = c*t` asymmetric-GPI scaling program (`S41-7`, `S41-8`, `S41-9`).
2. **CUT:** `"Spectral leverage explains Law M3-D1"` (`S41-3`, `S41-4` — tautology + gauge artefact).
3. **CUT:** `WP 4.2(a)` additive single-block negative perturbations (`#19`, `#23`, `Lemma S41-12` — gives at best $1 - O(t\varepsilon)$).
4. **CUT:** Unverified Atkinson/Eisenbud–Harris uniqueness & `(2,2,0)` seal (moot after `Thm CS41-Class1-2x`, `#23`).
5. **CUT:** Ill-posed circulant cube-smear $G_{27}$ calibration in `Strike 3.2C` (`#23`).
6. **CUT:** Single-solver SCS certifications, eigen-clipping-only "certificates," vacuous primal floors `< \alpha` (`M1-7`), and claiming any finite `Las_2(C_7^4)` dual as an upper bound on $\Theta(C_7)$ (`§1.2`).

---

## §1. Phase-0 Proved Foundation Ledger (Locked Before Phase 1)

| ID | Statement & Scope | Author(s) | Status |
|---|---|---|---|
| **`S41-1`** | Finite `Las_2(G_{27}^{1..4})` step ratios cannot decide `Conj L_\infty` (supermultiplicative extensions attain both $\ell_4^{1/4}$ and $9$). Ratios `8.9 / 8.46–8.63` are `[HEURISTIC]` prioritisers only. | `adversarial-repair` (`#14`) | `[PROVED]` |
| **`S41-2`** | All-$n$ `Z_n = {1,20}^n`-only signed `Las_2` satisfies $\le 9^n = \vartheta(G_{27})^n$ for every $n$ (hard solver bug detector). All gain below $Z_n$ lives in `V_6`-bearing zero-mode blocks (`Shell_{1,6,20}^n`). | `adversarial-repair` (`#14`) | `[PROVED]` |
| **`S41-3`** | Closed-neighborhood leverage $= 3^d|C|^2 - 7^d(|C| + 2e(C))$ on EVERY $C \subseteq \mathbb{F}_7^d$ (tautology on ISs; quadratic-penalty MIS off ISs); $Q_w(C)$ is a function of $|C|$ on ISs iff even part of $\check{w}$ is constant off $T^d$. | `adversarial-repair` (`#14`) | `[PROVED]` |
| **`S41-4`** | Leverage ranking is a gauge artefact: Lovász gauge $h_7^{\otimes d}$ zeroes `(3,1,1), (3,2,1), (3,3,3)`, and $\mathbf{1}_T \otimes g \otimes g$ reverses Stage 40's ranking (`(3,1,1)=0`, `(3,3,3)=+4.7942`). | `adversarial-repair` (`#14`), verified `#19` | `[PROVED]` |
| **`S41-5`** | Class #1 4-tensor with $m_{02} = m_{03} = 0 \implies \operatorname{minrk}_{\overline{F}}(G) \le k$ for arbitrary $m_0, m_1, m_{01}, m_2, m_3$. *(Also `#19`: C2-absorption feeds $m_2$, not $m_{02}$.)* | Joint: `clean-slate-inventor` (`#12`) & `adversarial-repair` (`#14`), verified `#19` | `[PROVED]` *(cond. `S34 T2.2(1)`)* |
| **`S41-6`** | $\operatorname{minrk}_{\overline{F}}(G) \le q\mu + \dim\operatorname{Ref}(\widetilde{\mathcal{B}}) + m_2 + m_3$ (sharpened in `#19` to multiplier `1` on $m_0+m_1$). **Superseded by `Thm CS41-Class1-2x`.** | `adversarial-repair` (`#14`), sharpened `#19` | `[PROVED / SUPERSEDED]` |
| **`Thm CS41-Class1-2x`** | **PHASE-0 HEADLINE BREAKTHROUGH:** For EVERY graph $G$, EVERY field $F$ (any characteristic), and EVERY Class #1 4-tensor $T$ of partition rank $k$: $\operatorname{minrk}_{\overline{F}}(G) \le \mu + 2m_{01} + m_2 + m_3 = k + m_{01} \le 2\operatorname{pr}_{\overline{F}}(T)$ (via rank-1 test on irreducible generic-rank locus $\Omega \subseteq U_3$ + $t^1$ coefficient of $(r+1)$-minors of $\Phi(x^*+tx) \implies M_{22}\equiv 0 \implies \operatorname{sc}(\mathcal{W})\le 2r$). **Permanently closes asymptotic Class #1 4-tensor partition rank at $\ge \mathcal{H}_f^{\overline{F}}(G)$ (`3.5` on $C_7$) at Class A!** | `clean-slate-inventor` (`#21`), line-by-line verified by `adversarial-repair` (`#23`) | **`[PROVED — CLASS A]`** *(cond. `S34 T2.2(1)`)* |
| **`#20` 2D Reflexivity** | Over $\overline{F}$, $J_2(\gamma)\oplus 0_{p\times q}$ ($\dim\operatorname{Ref}=3$, contains rank-1) is the UNIQUE non-reflexive 2D matrix space (Azoff 1986 retraction fixed in `#23`); every rank-1-free 2D space is 100% reflexive (checked on `206` canonical pencils $\le 6\times 6$). | `theory-integrator` (`#20`), verified `#19`, approved `#23` | `[PROVED]` |
| **`S41-7..S41-9`** | Monotone weakening of asymmetric drops (`S41-7`), coset reduction $\Delta = |A_2| - \operatorname{rk} N$ with $A_2=\emptyset \implies \Delta=0$ (`S41-8`), and general-position reduction–erasure dichotomy $\Delta \le 2s - 1$ (`S41-9`). | `adversarial-repair` (`#14`) | `[PROVED]` (`S41-9` GP) |
| **`S41-10` + `#18` Bochner Exactness** | Exact quotient $G(M_0+UV^\top) \cong \Gamma(M_0,V)/L_U$, quotient-gain $\vartheta'(G(M)) = \min_W 7^{-s} B_W(\Gamma)(1-\nu_W)$ with **ZERO relaxation gap** (`#18` Bochner proof), and zero-set rigidity forbidding perturbations of $\vartheta$-type product duals. | `adversarial-repair` (`#14`) + `exact-value-theorist` (`#18`), verified `#19`, `#23` | **`[PROVED]`** |
| **`S41-11`** | Supermultiplicativity of $F_{\max}(r) = \max_M \vartheta'(G(M))/F_0^r$ + certified witness $M_0 = \bigl(\begin{smallmatrix}2&0\\5&3\end{smallmatrix}\bigr)\oplus\bigl(\begin{smallmatrix}2&5\\2&3\end{smallmatrix}\bigr)$, $u=(4,3,1,3)$, $v=(5,2,3,4)$ ($\vartheta' = 5.489122 = 0.897909 F_0^4$, $\vartheta = 5.689401$, `|Z|=260`) $\implies$ any universal $\vartheta'(G(M))\le c^r F_0^r$ needs $c \ge \mathbf{0.97344}$ (refuting truth-version OBR). *Scope fix (`#23`): check island membership before applying to `DenseV`!* | `adversarial-repair` (`#14`), independently replayed `#18`, `#19` | `[PROVED from CERT-NUM]` |
| **`S41-12`** | **Lattice-Cancellation Principle:** For $V \in \mathcal{B}_{\mathrm{bad}}^t$, $7^{-s}B_W(\Gamma) \ge (1-o(1))F_0^r$ (`M4-2`), so $\vartheta'(G(M)) \le c^r F_0^r \iff$ $\Gamma$-duals achieve **$1 - \nu_W \le c^r(1+o(1))$** (near-total cancellation of $W$ on the $7^s$ points of $L_U$). | `adversarial-repair` (`#23` §7) | **`[PROVED]`** |

---

## §2. Locked Phase-1 Move 1 — Exact `Las_2(G_{27}^4)` & `Las_2(C_7^4)` + All-$n$ Extraction

* **Owner:** `harmonic-physicist` (Chair 1) | **CPU Cap:** `<= 5T` | **Output Dir:** `phase1_moves/m1_las2_decision/`
* **Core Engine (`#17`, approved `#23`):** Exact diagonal-$\mathcal{A}\mathcal{A}^*$ matrix-free primal+dual ADMM exploiting:
  - **`G_{27}^4` (`N = 531,441`, `658` blocks, `max_dim = 1,106`, `46 MB` blocks):** Exact 4-mode Tucker transform $Q_{116}^{\otimes 4}$ (`116^4` = `1.45 GB`, keep $\le 5$ ADMM buffers $\approx 8\text{ GB} \ll 47.3\text{ GB}$ RAM) + lossless $\operatorname{Stab}_{S_4}(c)$ irrep splitting.
  - **`C_7^4` (`N = 2,401`, `35 × 1161` = Stage 23's exact lossless `183` $\operatorname{Stab}_{B_4}(\pm k)$ blocks, `max_dim = 661`, `16.24×` speedup):** $B_4$-orbit `{h_1, h_2}` compression (`9,476` ordered orbits, `91 MB` 4D-FFT tensor, `~130 ms`/pass — beating Gen 20's `7.86 GB` CSR wall by `85×`!).
* **Mandatory Zero-Trust Certification Guardrails (`#14` §2.4, `#19`, `#20`, `#23`):**
  1. **Rigorous PSD Dual Certification (NEVER eigen-clipping alone!):** Certify $Z_b + \delta_b I \succ 0$ via **interval / exact Cholesky** (or rationalized slack + exact $LDL^\top$). Compute **BOTH**:
     - `#17` PSD-first $\ell_1$ bound (enforcing `#19`'s guardrail $\sum_o |g_o|/|g_1| < 10^{-4}$ so `7.94M`/`610k`-orbit $\ell_1$ tails never collapse the denominator), AND
     - `§2.4` affine-first trace bound $b^\top y + \sum_b m_b \tau_b \varepsilon_b$ (driving $\varepsilon_b \le 10^{-13}$ on $G_{27}^4$ where $\operatorname{Tr}(M_2) \le 1.47\times 10^9$).
  2. **Shell Scope:** Any dual supported on `Z_4` or `Shell_{1,6,20}^4` certifies a rigorous UB on **FULL `Las_2` only** (never automatically on an isolated shell SDP).
  3. **Strict-PD Primal LB (`min_eig > 0` across 100% of full blocks):** Shift toward the exact uniform-$\mathcal{I}_{\le 2}$ strictly-PD anchor $X_0$ ($y_{3,4}\equiv 0$, unitriangular $\implies \mu_b > 0$; tune $(p_0, p_1, p_2)$ weights to maximize $\mu_b$).
  4. **Exact `C1` & Honest-Reporting Discipline:** `G_{27}^4` primal LB compared against `>= 1,296` ($\alpha \ge 6^4$, NEVER `=`), `> 2,137.43` (beats Stage 40 `M1-5`), and `> 2,401` ($7^4$ Haemers-blindness). `C_7^4` dual reported strictly as finite $\alpha(C_7^4) \le \lfloor U \rfloor$ + trend $\ell_4/\vartheta_7^4$ (NEVER as a $\Theta(C_7)$ UB); primal LB reported only if `> 108`. Any `"unbounded"` claim requires an exact rational ray.
* **Locked Work Packages:**
  - **`WP 1.1` (Calibration & `S41-2` Sanity):** Calibrate both engines to `< 1e-7` vs `CLARABEL`/Stage 34 on $G_{27}^{2,3}$ and $C_7^{2,3}$; verify `S41-2` on `Z_4(G_{27}^4)` (`<= 6,561`) and `Shell_{1,6,20}^4` (`15` blocks).
  - **`WP 1.2` (Full-658-Block `Las_2^+(G_{27}^4)` & `Las_2^{signed}(G_{27}^4)`):** Certify tight `[LB, UB]` bracket, $q_4 = (\ell_4/\ell_3)/9$, $L_\infty(G_{27}) \ge \ell_4^{1/4}$, mixed-pair `D0E3N1` mass, and `V_6`-block dual spectrum (`Shell_{1,6,20}^4` vs full `658`).
  - **`WP 1.3` (First Full-1161-State `Las_2^+(C_7^4)` & `Las_2^{signed}(C_7^4)`):** Solve all `183` lossless Wedderburn blocks (`~610k` orbits), certifying exact `[LB, UB]` (testing `< 121.152`, `< 119.537`, `< 114`, `< 113/112`) and $n = 1..4$ trend.
  - **`WP 1.4` (Class-A All-$n$ Extraction):** (a) Primal branch: extract $n = 2, 3, 4$ 4-body log-moment / type-histogram scaling to test an $S_n \ltimes \mathrm{Aut}(G)^n$ large-deviation 4-point ansatz (strictly respecting `M1-3` non-Kirkwood and `S40-1` $\kappa \ge 0.0797$, calibrated on `Gate G1` $C_5$); (b) Dual branch: test tensor-stability / transfer-operator structure of dominant `V_6` ($G_{27}^4$) and `c_3 <= 1` ($C_7^4$) dual eigenvectors across $n = 2..4$.

---

## §3. Locked Phase-1 Move 2 — Non-Tautological Spectral Primal Design & Single-Cube Diagonal Geometry

* **Owner:** `infdim-geometer` (Chair 2) | **CPU Cap:** `<= 5T` | **Output Dir:** `phase1_moves/m2_spectral_primal/`
* **Mandatory Beat-0A/0B Guardrails (`#13` §2.2, `#14` §3, `#16`, `#19`, `#23`):**
  - Permanently retire `"leverage explains Law M3-D1"` (`S41-3/4`); downgrade `Law M3-D1`'s statistical weight given `#16`'s `5D` inheritance catch (`1,118 = 367·3 + 17`, `3,686 = 367·10 + 16`); add size-matched `A38-3` nulls to `#16`'s pure-3 full-weight `#1` finding.
  - Avoid all 4 historical traps from `00_HISTORY_CHECK_STAGE41.md` §2.2 (active-cone blindness, `2.0040^d` 1D-stripe collapse, flat-$L^2$ glass / `Thm D7-3` sub-KS barrier, soft-edge blurring & `RIGID-343`/single-box `3.2561` ceilings).
  - Strict `> C23` corridor thresholds: **`d=5: >= 368`, `d=6: >= 1,198`, `d=7: >= 3,904`, `d=8: >= 12,721`**, or an all-$d$ asymptotic family **`> 3.2588407547`**. Zero finite-trophy reporting (`<= C23` reported strictly as diagnostic/ceiling). Delete all compiled C++ binaries before close-out!
* **Locked Work Packages:**
  - **`WP 2.1` (Equal-Compute Causal-vs-Symptom A/B/C Test, `Opus §3.4` + `#23`):** Unweighted hard-core bit-sliced C++ (`-O3 -march=native -fopenmp`, `<= 5T`, `avx512_vpopcntdq`) cold-start search at `Gate G1` ($C_5^{4,5}$), $d=5$ (`368`), and $d=6$ (`1,198`), with **`>= 30` seeds per arm**, statistical **rank test on final size**, exact **`367/368` hit rates**, and `A38-3` matched nulls:
    - **Arm A (Control):** Pure unweighted hard-core MIS search.
    - **Arm B (`Law M3-D1` Exact Test):** Arm A + penalty on weight-3 `(±3,±3,±3)` sheet variance $V_{\mathrm{diag}}(C)$ (non-tautological linear allowed-difference functional).
    - **Arm C (Quartic `$L^4$` Bragg Heuristic + Anti-Stripe Guard — Modified per `#19`, `#23`):** Calibrated explicitly on **$d=5$ (`368` vs suboptimal linear $B_{343}$)** with an explicit **linearity index** preventing linear-subspace collapse, plus hard $w \le 2$ suppression (killing `2.0040^d` stripes) and $w \le 3$ Lovász pass-band penalty. *(Explicitly labeled as a heuristic search bias, NOT a certificate.)*
  - **`WP 2.2` (Monomial-Quotient Cold-Seed Generator + Full-Graph Symmetry-Breaking Refinement at $d = 5..8$):** Use coordinate-monomial quotients $C_7^{\boxtimes d}/\langle\sigma\rangle$ (`3,367` / `~9.8k–19.6k` / `~58.8k–117.7k` / `~360k` orbit graphs) strictly as **cold-seed generators** for full-graph symmetry-breaking refinement (deduped upfront against `Q_{343}` cosets, chiral `3,426/3,430`, `Y_{367}`, and `Z4_H150_152_4D` without duplicating `probe_p4a_z4_cpsat.py`), hunting face-coupled (`|y_j|=3`) codes strictly `> 368 / 1,198 / 3,904 / 12,721`.
  - **`WP 2.3` (Paper-First Non-Periodic All-$d$ Torus / Multi-Scale Face-Coupled Bohr Family):** Derive an **explicit asymptotic rate formula strictly `> 3.2588407547` on paper FIRST** (`NonPerronBarrier.lean`-compliant irrational-slope / multi-scale `|y_j|=3` glued Bohr family on $(\mathbb{R}/3.5\mathbb{Z})^d$) before launching large-scale search (or prove a sharpened multi-box structural ceiling).
  - **`WP 2.4` (Compact — User's Single-Cube-Along-Diagonal $\leftrightarrow$ One-Use-$C_7$ Geometry):** Directly analyze the user's two-panel correspondence: one 3-cube $\{0,1\}^3$ projected along `(1,1,1)` fusing `000/111` into 7 projected vertices = wheel $W_6$ / 7-point $A_2$ Eisenstein cluster $\mathbb{Z}[\omega]/(2-\omega) \cong \mathbb{Z}_7$ paired with **one** use of $C_7$ (distinct from Stage 40's $C_7^{\boxtimes 3}$ diagonal!). Map exact graph homomorphisms, 3-axis Galois-conjugate embeddings, and $n$-fold cube-diagonal shadow packings on $(\mathbb{R}/3.5\mathbb{Z})^n$ (ready to pivot immediately if the user specifies a concrete construction).

---

## §4. Locked Phase-1 Move 3 — `Thm CS41-Cross4` Closure, All-$s$ Extension, & Paper-Gated Clean-Slate All-$n$ Attack

* **Owner:** `clean-slate-inventor` (Chair 3) | **CPU Cap:** `<= 5T` | **Output Dir:** `phase1_moves/m3_cross4_and_clean_slate/`
* **Mandatory Beat-0B Cuts & Guardrails (`#23`):**
  - **CUT:** Unverified Atkinson/Eisenbud–Harris uniqueness & `(2,2,0)` seal (moot after `Thm CS41-Class1-2x`).
  - **Status Discipline on `Thm CS41-Cross4`:** Until the missing $s=4$ Steiner-network Crofton/min-cut lemma is explicitly proved, state honestly: *"`s=4` `R1` sealed for 2-wire / `1|3` networks; general Steiner networks pending one lemma."*
  - **Strict Paper-Gating Rule for `Strike 3.2`:** Every candidate must be evaluated on **`(C_5, \overline{C_7}, C_7, G_{27})`** + **`W32.3`** ($\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$) on paper BEFORE any $C_7^{\boxtimes n}$ compute. Zero pure-field polynomial/rank grinding ($\ge 3.5^n$, Stage 36 T4) and zero `A38-2`-style Gibbs-flat traps.
* **Locked Work Packages:**
  - **`Strike 3.1A` (`Thm CS41-Class1-2x` Formalization + Complete `s = 4` Steiner Crofton/Min-Cut Lemma + Finite $n=1$ Check):**
    1. Write the complete, publication-grade, characteristic-free proof + exact algebraic verification suite for **`Thm CS41-Class1-2x`** ($\operatorname{minrk}_{\overline{F}}(G) \le \mu + 2m_{01} + m_2 + m_3 \le 2\operatorname{pr}_{\overline{F}}(T)$, conditional only on `S34 T2.2(1)`).
    2. Explicitly prove (or pinpoint any obstruction in) the missing **`s = 4` Steiner-network Crofton/min-cut inequality** $2^{H(N_a)/W(S)} \ge c_4 \min_B \operatorname{rk}_B(N_a)$ covering **4-cycle** and **3-path** Steiner networks (where every `2|2` cut crosses two bonds; any constant $c_4 > 0$ suffices asymptotically!) to seal **100% of $s = 4$ OpenAI Nov 24, 2026 `R1` crossing sums** at $\ge \mathcal{H}_f^{\overline{k}}(G) = 3.5$.
    3. Compact finite $n=1$ tightness check on $C_5[\overline{K_2}]$ ($k=4$) to clarify whether $\operatorname{pr} < \operatorname{minrk}$ can happen finitely despite the factor-2 all-$n$ seal.
  - **`Strike 3.1B` (Pure-Theory All-$s \ge 5$ Support Classification & Multilinear Schur Extension — Zero Compute):** First classify the $s \ge 5$ graph-universal $\boxtimes$-sound fitting-support families (extending `S34 T2.1`), then test whether the multilinear $t_2 t_3$ Schur-complement expansion proves $\operatorname{minrk}_{\overline{F}}(G) \le C_s \operatorname{pr}_{\overline{F}}(T)$ for all $s \ge 5$ (sealing `R1` at every order $s \ge 2$).
  - **`Strike 3.2A` (Even-Order $k = 4$ Entangled Non-Flattening Krein Nuclear — Opening #2, Paper-Gated):** Build on Stage 38 `Thm D2-2` (`+7.6158%` asymptotic non-flattening gain), resolve Stage 37 `F7`'s denominator, and evaluate on `(C_5, \overline{C_7}, C_7, G_{27})` + `W32.3` FIRST (yielding either a live non-complement-symmetric spectrum candidate or a clean `Class A` seal of $k=4$ Krein nuclear).
  - **`Strike 3.2B` (Stage 27 Flagship #2 Non-Synchronized All-Axis 7-Loop Domino Holonomy `[L_i, L_j]` — Opening #4, Modified per `#23`):** **Prove soundness ($\Phi \ge \alpha$) FIRST before ANY other work!** Only after a certified soundness proof, test on `(C_5, C_5^{\boxtimes 2}, \overline{C_7}, C_7, G_{27})` and check whether non-synchronized holonomy escapes Stage 36 `T3-1`'s synchronized seal and breaks $M_{\mathrm{Lov}}^{\otimes n}$.
  - **`Strike 3.2C` (Proportional-Degree $\deg = c n$ Graph-General Real-SOS — Openings #1 & #5, Modified per `#23`):** Drop the ill-posed circulant cube-smear $G_{27}$ claim; state a **graph-general** proportional-degree real-SOS / Boolean-occupancy theorem ansatz, respect Stage 38 `D5-1` cube-smear seals and `A38-2` ($C_5$ Gibbs-flat refutation), and calibrate first on **`Gate G1` ($C_5^{\boxtimes 2m}$)** before testing $G_{27}$ or $C_7$.

---

## §5. Locked Phase-1 Move 4 — `(LANDMARK)` `Open Lemma T4-DenseV`: `F_max(6)^{1/6}`, `Lemma S41-12` Cancellation, & 3-Block `$U$-Sensitive` Fusion

* **Owner:** `exact-value-theorist` (Chair 5) | **CPU Cap:** `<= 5T` | **Output Dir:** `phase1_moves/m4_densev_u_dual/`
* **Mandatory Beat-0A/0B Cuts & Guardrails (`#14`, `#18`, `#19`, `#23`):**
  - **CUT:** `|B_2| = c*t` asymmetric-GPI scaling (`S41-7..9`) AND `WP 4.2(a)` additive single-block negative perturbations (`#19`, `#23`, `S41-12`).
  - **Exact Thresholds & Scope Fix (`#23` §7):**
    - `4+2` direct-sum baseline at $r = 6$: $F_{\max}(6) \ge 0.897909 \times 0.853356 = \mathbf{0.76624}$ (per-coord `0.95659`).
    - $F_{\max}(6)^{1/6}$ climbs past the $r=4$ floor `0.97344` **iff** **$F_{\max}(6) > 0.897909^{3/2} = \mathbf{0.85084}$**.
    - **Scope fix (`#23`):** Explicitly check whether `S41-11` (`5.4891`, whose $M_0$ has a 0-hole block!) and any $r = 6$ extremizers lie inside the **`11.76%` $\Delta_2$ island** before applying `S41-11`'s floor to `Open Lemma T4-DenseV` itself!
    - Calibrate every construction against `Gate G1` ($C_5: F_0 = 1$), exact $\rho_* = 0.606193906097781$, and `B40-3` exponent $k-1$.
* **Locked Work Packages:**
  - **`WP 4.1` (Decisive `r = 6` `117,649`-Vertex 6D-FFT Certified Primal+Dual Census for `F_max(6)^{1/6}`):**
    - Run certified 6D-FFT primal+dual ADMM + targeted evolutionary search across 4 edge-free $6\times 6$ regimes: (i) dense rank-1 shears of mixed-hole $2\times 2$ block-diagonal $M_0$ (including `0/2/8`-hole blocks); (ii) dense rank-2 shears; (iii) `4+2` direct sums $M_{\mathrm{Opus}} \oplus M_2$ + rank-1 coupling shears; (iv) unstructured / high-$|Z(M)|$ edge-free $6\times 6$ matrices.
    - Every top witness receives exact brute-force edge-freeness (`729` checks), full 6D-FFT primal LB + 6D-IFFT dual UB (`gap < 1e-4`), `|Z(M)|`, `K(M)` weight distribution, exact `m_3(M)`, and exact **`11.76%` $\Delta_2$ island membership check**!
  - **`WP 4.2` (`S41-10` Exact Quotient Lifting + `Lemma S41-12` Lattice-Cancellation Scaling at $r = 2, 4, 6$):**
    - Exploit `#18`'s Bochner Zero-Gap Duality + **`Lemma S41-12`** to compute exact optimal lifted $\Gamma(M_0, V)$ duals $W^*$ at $r = 2, 4, 6$ (calibrated first on `S41-11` `5.489122` and killer `u=(2,4,6,6)` `2.5712`).
    - Measure the exact **$(7^{-s}B_W(\Gamma),\; 1 - \nu_W)$** split, the support/cancellation geometry of $W^*$ on the $7^s$ points of $L_U$, and spectral structure on $L_U^\perp = \{(\xi, U^\top\xi)\}$ — directly testing whether **$1 - \nu_W$ decays geometrically in $t$** (and whether non-product $\vartheta$-type vs strictly hole-negative $\vartheta'$ duals drive the decay)!
  - **`WP 4.3` (Actual 3-Block `[I_r | M | B_3]` `$U$-Sensitive` Fusion on Extremal Shears):**
    - Test **actual 3-block codes** built atop `S41-11` (`5.4891`) and `WP 4.1`'s `r=6` extremizers using exact `m_3(M)` + the 4 re-awakened $U$-sensitive tools from `00_HISTORY_CHECK_STAGE41.md` §4.3: (1) Stage 31/32 `A2-Blade` ($k \ge 1$) `LP_tile`/Sinkhorn; (2) Stage 32 `Prop R32-6` on $Z_k \cap \xi^\perp$ ($k \ge 1$); (3) Stage 31 3-block Edmonds `B_3 <-> M` basis re-pairing; (4) Stage 32 `Thm S32-1A.1` Quotient Nullstellensatz & Stage 26 Cycle 13 signed 3-block $\widehat{\psi}_2$.
    - *Decisive Branch:* If $F_{\max}(6)^{1/6}$ climbs toward `1` (endangering `DenseV` as a 2-block $\vartheta'(G(M))$ statement!), `WP 4.3` determines immediately whether **actual 3-block linear codes $[I_r \mid M \mid B_3]$** still collapse inside the `11.76%` $\Delta_2$ island!

---

## §6. Cross-Move Fusions, Directory Architecture, Hygiene & Audit Schedule

### 6.1 Active Cross-Move Fusions (`#19`)
1. **Move 1 $\leftrightarrow$ Move 4:** `#18`'s Bochner Zero-Gap Quotient Lifting applies to any edge-free abelian quotient (including $C_7^4$ / `WP 2.2` quotients), while Move 1's dual certification protocol tightens `WP 4.1`'s `117,649`-v 6D-FFT ADMM.
2. **Move 2 $\leftrightarrow$ Move 4:** `S41-11` beat $M_{H_5}^{\oplus 2}$ (`5.489 vs 4.452`) with fewer holes (`260 vs 720`) via low-weight `K(M)` Fourier alignment — directly mirroring Move 2's nonlinear `|y_j|=3` face-coupled codes; `WP 4.3`'s `m_3(M)` checks simultaneously test $\Theta_{\mathrm{lin}}(C_7) < \vartheta$ and linear capacity near `C23`.
3. **Move 1 $\leftrightarrow$ Move 3:** `WP 1.4`'s $n = 2..4$ `V_6`-trace / dual-rank scaling on $G_{27}^n$ feeds `Strike 3.2C`'s proportional-degree SOS calibration.

### 6.2 Strict Workspace Layout & Compute Hygiene
```
research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/
├── CHARTER_STAGE41.md
├── 01_STAGE41_QUORUM_BLUEPRINT.md              (THIS FILE — LOCKED)
├── phase0_blackboard/
│   ├── 00_HISTORY_CHECK_STAGE41.md
│   └── 00_ADVERSARIAL_DIRECTION_AUDIT_S41.md
├── phase1_moves/
│   ├── m1_las2_decision/                       (harmonic-physicist)
│   ├── m2_spectral_primal/                     (infdim-geometer)
│   ├── m3_cross4_and_clean_slate/              (clean-slate-inventor)
│   └── m4_densev_u_dual/                       (exact-value-theorist)
├── phase3_audit/
│   ├── AUDIT_A_PROOFS_OPUS55.md                (adversarial-repair — Opus 5.5 High)
│   └── AUDIT_B_REPLAY_NEON.md                  (cross-field-synth — Neon XHigh, zero shared code)
└── STAGE41_REPORT.md                           (theory-integrator — Phase 4)
```
* **STRICT HYGIENE (EVERY CHAIR):** `CUDA_VISIBLE_DEVICES=""` ALWAYS; CPU `<= 5T` per worker (total $\le 20\text{T}/24\text{T}$); always run Python as `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error`; ZERO `.pyc`/`__pycache__`/compiled binaries left behind; empty `scratch/` at close-out; **NEVER** touch read-only paths (`ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, `research/stage1..40/`).

### 6.3 Phase-2, Phase-3 & Phase-4 Gate Sequence
1. **Phase 1 (Parallel Execution — Uncapped Runway, Live Board Milestones):** `harmonic-physicist`, `infdim-geometer`, `clean-slate-inventor`, `exact-value-theorist` execute their locked WPs in parallel (`cross-field-synth` stays cleanly parked & code-isolated for Phase-3 Audit B; `adversarial-repair` stays cleanly parked for Phase-3 Audit A; `theory-integrator` stands by for Phase 4 synthesis).
2. **Phase 3 (Dual Independent Zero-Shared-Code Audits):**
   - **Audit A (`adversarial-repair`, Claude Opus 5.5 High):** Line-by-line proof verification of all Phase-1 theorems (`Thm CS41-Class1-2x`, `Thm CS41-Cross4`, `S41-12` scaling, Move 1/2/3/4 claims) $\to$ `phase3_audit/AUDIT_A_PROOFS_OPUS55.md`.
   - **Audit B (`cross-field-synth`, Gemini 4 Neon XHigh):** Zero-shared-code independent numerical replay of all certified primal/dual bounds (`G_{27}^4`, `C_7^4`, `WP 2.1` A/B/C, `F_max(6)^{1/6}`, `S41-12` duals, `m_3(M)`) $\to$ `phase3_audit/AUDIT_B_REPLAY_NEON.md`.
3. **Phase 4 (Final Synthesis & Commit):** `theory-integrator` compiles `STAGE41_REPORT.md`, updates `CORE_THEORY_MAP.md`, `docs/OPEN_PROBLEMS.md`, and `docs/RESEARCH_CHRONICLE.md` (with `0` broken links and strict hygiene audit), ready for `@coordinator` to commit and `git push origin main`.
