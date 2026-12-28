# Synthesis Playbook — Open Seams & Cross-Angle Invention Protocol

**Updated:** 2026-12-23  
**Purpose:** Turn 50 closed obstruction buckets and 100+ archived campaigns into **new mathematics** rather than repeated rediscovery. Read [`docs/MATHEMATICAL_ATLAS.md`](MATHEMATICAL_ATLAS.md) for what is proved/closed, and run [`scripts/atlas_query.py`](../scripts/atlas_query.py) + [`scripts/archive_search.py`](../scripts/archive_search.py) before starting any computation.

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

## 2. The 6 Genuine Unresolved Seams (`S1`–`S6`)

*(Machine-readable mirror: `python3 -B scripts/atlas_query.py --open-seams`)*

### `S1` — All-$n$ $u_1$-Face Entropy Gap / Surviving $R_\varphi$ Positivity
- **Branch:** Upper ($\Theta(C_7) < \vartheta(C_7)$)
- **Exact statement:** On $\mathcal{P}_n = \Delta \cap \ker(A_n) = \{p \ge 0,\;\sum p = 1,\;\hat p|_{B_0\setminus\{0\}} = 0\}$, prove **any one** of:
  1. $H(p) - n\ln\vartheta(C_7) \ge c n$ for some $c > 0$ and all $n \ge 1$;
  2. $R_\varphi(p) = \sum_{i=1}^n \mathbb{E}\varphi(C_i) - n\Lambda\ln(1/u_1) \ge c n$ (the **sole surviving positive relaxation** after `R_full, R_J, R_2` were refuted in Bucket 45);
  3. Stability floor $\Phi(\eta) > 0$ for some $\eta > 0$ (implies $\Theta \le \vartheta e^{-\eta}$).
- **Least falsifier:** Any valid $p \in \mathcal{P}_n$ with $R_\varphi(p) \le 0$ refutes (2) (though not (1)!); only an all-$n$ analytic proof closes (1)–(3).
- **Starter artifacts:** [`2026-12-18_c1-sp-stress-test`](../research/08_open_exploration/2026-12-18_c1-sp-stress-test/README.md) · [`2026-12-18_u1-renyi2-stability`](../research/08_open_exploration/2026-12-18_u1-renyi2-stability/README.md) · [`PROGRAM_CLOSEOUT.md`](../research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PROGRAM_CLOSEOUT.md).

### `S2` — Asymptotic Scaling of Exact-$\mathbb{Q}$ 3-Color Tracial NPA-2 ($\alpha_{qc}$) — **REFUTED ON $G_{27}$ (Move 95, 2026-12-27)**
- **Branch:** Upper ($\Theta(C_7) \le \Theta_{qc}(C_7) < \vartheta(C_7)$?) — **closed as sub-$\vartheta$ candidate**
- **Exact statement:** Move 95 proved supermultiplicativity $k^*(G\boxtimes H) \ge k^*(G)k^*(H)$ and refuted synchronous 3-color tracial NPA-2 asymptotically on $G_{27}$ (`k*(G_27^3) >= 505 → 7.963374 > 7 = Theta(G_27)`), with `k*(C_7^3) >= 35.24 → 3.278526 > C23`. Finite-$d$ exact-$\mathbb{Q}$ certificates ([`exp206`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp206_rationalize_alphaq_c7sq_10.py), [`exp211`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp211_rationalize_alphaq_c7cube_35.py)) remain valid.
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
  - **Track W:** Does any non-uniform full-support $P$ on $C_5$ satisfy $C(C_5, P) < \lambda(C_5, P)$? *(Erratum fixed 2026-12-23: Step 19 Thm D2 proves $P^* = C_5[359,19,8,8,348] \le H_6[w] \le C_7^{\boxtimes 5}$, so equality $C(C_5,p^*)=\lambda(C_5,p^*)$ implies the lower bound $\Theta(C_7)\ge 3.2589102 > \mathrm{C23}$, while strict inequality $C(C_5,p^*) < \lambda(C_5,p^*)$ seals $H_6$ and yields a non-$\vartheta$ Vrana spectral point on $C_5[q]$ — it does **not** directly imply $\Theta(C_7) < \vartheta(C_7)$; also $\vartheta(C_5^6[T_{P_6}])=45=\alpha$ already.)*
- **Starter artifacts:** [`PLAN.md`](../PLAN.md) · [`2026-12-18_trackw-smalltype-lp`](../research/08_open_exploration/2026-12-18_trackw-smalltype-lp/README.md) · [`2026-12-18_weighted-c5-type-adaptive`](../research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md).

---

## 3. Cross-Angle Synthesis Matrix (Untried Artifact Combinations)

These combine **existing verified artifacts from different domains** into concrete hypotheses that have **not** been tested yet:

| Cross-Angle Pair | Artifact A | Artifact B | Concrete Untried Hypothesis / Test |
|---|---|---|---|
| **Quantum × `u1`-Face** (`S2 × S1`) | Exact-$\mathbb{Q}$ zero-$t$ duals of [`exp206`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp206_rationalize_alphaq_c7sq_10.py) & [`exp211`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp211_rationalize_alphaq_c7cube_35.py) (Bucket 49) | `u1`-face $\mathcal{P}_n = \Delta \cap \ker(A_n)$ (`B_0=0`) & `R_\varphi` (Bucket 45) | Extract the exact dual matrix $Z_a, Z_b, Y_j$ structure from `exp206`/`exp211` (all 35 / 406 3-color $t$-coeffs $= 0$!) and check whether restricting `exp206`/`exp211` to synchronous $B_0$-free distributions gives a **tracial collision bound stronger than $R_\varphi$**, or an algebraic $d$-inductive certificate. |
| **Track M × `u1`-Face** (`S6 × S1`) | $L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ mixed kernel | Exact hitting-plane crystals on $\mathcal{P}_n$ (`n=3, 6, 9, 12`) | $L_{u_1}$ *is* the `u1`-face kernel; evaluate $\Psi_{d,k}$ explicitly on mixed products of `C_7` and `u1`-face minimizers to test whether proportional $k/d$ avoids Bucket 27's fixed-$k$ collapse. |
| **Exact-$\mathbb{Q}$ `alpha_qc` × Quotient `Q_H`** (`S2 × S4`) | 3-color tracial NPA-2 (`exp206`/`exp211`) | 49-vertex $Q_H$ ($\alpha(Q_H^2) = 21$, $\vartheta(Q_H) = 5.216755$) | Check whether synchronous $\alpha_q(Q_H) < \vartheta(Q_H)$ or $\alpha_q(Q_H^2) = 21$ (vs $\vartheta^2 = 27.21$); also compare `Q_H` symmetry with `H_8` (`Bucket 43`) to constrain $\Theta(Q_H)$ from both sides. |
| **Exact-$\mathbb{Q}$ `alpha_qc` × Coupled $\vartheta_3^{S_3}$** (`S2 × S5`) | `exp206` ($d=2$, `k=11` refuted) + `exp211` ($d=3$, `k=36` refuted) | Bucket 44 `F_del` counterexamples (`Circ(45;{1,13})`, `Circ(47;{1,13})`) | Test whether the synchronous 3-color tracial NPA-2 bound **also** violates `F_del` on those exact two circulants — diagnosing whether Bucket 49 avoids uncoupled conditioning asymptotically. |
| **Track W × Exact-$\mathbb{Q}$ Tracial** (`S6 × S2`) | Weighted $C_5$ fixed-type $P$ (non-uniform) | 3-color tracial NPA-2 (`Bucket 49`) | Test whether weighted/type-restricted synchronous 3-color tracial NPA-2 drops strictly below Marton's $\lambda(C_5, P)$ on any rational $P$ (which seals $H_6$ and gives a non-$\vartheta$ Vrana spectral point on $C_5[q]$, though not directly $\Theta(C_7)<\vartheta(C_7)$; note $T_{P_6}$ already has $\vartheta=\alpha=45$). |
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
