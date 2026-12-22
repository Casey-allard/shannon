# Chunk 1 Synthesis — Dual-Frontier First-Principles Program

**Verified by:** Team `Gamma-Verifier` (`chunk1/gamma_verifier/verify_chunk1.py`, Python 3.15 `-B -W error`, `CUDA_VISIBLE_DEVICES=""`)  
**Isolation:** Strictly self-contained under `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`. Zero edits to `campaigns.json`, `README.md`s, protected paths, or sibling campaigns.

---

## 1. Chunk 1 Scoreboard (All 4 Specialist Teams + Independent Verification)

| Team | Scope | Fresh Rerun / Audit | Key Verdict |
|---|---|---|---|
| **`Alpha-Audit`** (`alpha_audit/`) | Bucket 41 `w3+w5` float64 caveat; Bucket 44/27 coupled $\vartheta_3^{S_3}$ gap | **`rc=0`, `0` warn (`50.94 s`)** | **`PROVED` (2 new theorems):** exact $\mathbb{Q}(\rho)$ base feasibility closes Bucket 41 for all $d \ge 4$; explicit all-$d$ lift proves $\vartheta_3^{S_3,+}(C_7^{\boxtimes d}) \ge 0.5910090485 \cdot \vartheta(C_7)^d$ without vertex deletion. |
| **`Alpha-Anatomy`** (`alpha_anatomy/`) | Ruiz-certified `cl=True` $P_4(\vartheta)$ & $P_4(3.30)$; forensic anatomy of saturator $M^*$ vs. `M=108, 103`, `C_5^4` keyed-flat | **AST/compile + `npz` + receipts + `M=108` 0-conflict verified** | **`EXACT_NUMERICAL` + 3 candidate axioms:** extracted $M^*$ (`Phi_4=1.0`, `E_edge=0`), pinpointed 5 exact global $\{0,1\}$ Boolean violation families (`y3_100 = -0.071414` on 1 single $B_4$ orbit!), ran 39-cut test (`0.99999996`, rotating mass into `5,341` `clq3_pos` & `364,080` `t_ge_0`). |
| **`Beta-InverseCone`** (`beta_inverse_cone/`) | 15-graph $\mathcal{P}_{\min}$ polytope (`105/105` co-homs) + inverse PSD-incomparable cone generator $W \in \mathbb{S}^7 \setminus \mathcal{PSD}_7$ | **`rc=0`, `0` warn (`12.52 s`)** | **`EXACT_NUMERICAL` + `REFUTED`:** proved **`P_6 ≡ Hbar_8`** (pins $\phi(\overline{H_8})=3.0$), fixed `C_5 <= Petbar`, found **7.5× negativity asymmetry** (`W_p` `-0.0102` vs. `W_d` `-0.0763`), and proved **5-part `K_7 ⊗ K_7` obstruction** killing naive indefinite-generator cones. |
| **`Beta-Audit-NonMatrix`** (`beta_audit_nonmatrix/`) | Re-audit Buckets 30 (4-tensors), 32 (`SAGE-3`/AGE), 38 (`S_{+,k}` $k=2..7$), 43 (non-self-polar duals) | **`rc=0`, `0` warn (`19.78 s`)** | **Sealed 32 & 38; caught Bucket 30 `float64` BGOWW false-positive bug; mapped Bucket 43 live space:** exact `ExpCone` & $k=2..7$ closures; `K_2` quartic nullcone caught (`cap_ratio=8.6e-12`); non-self-polar pyramid cap window `r_7 ∈ (0.301417, 0.302875]` (`H_8` unshrunk) or `(0.301417, 0.306858]` (`H_8` bulged). |

---

## 2. Independent Zero-Shared-Code Spot-Checks (`Gamma-Verifier`)
- **`C_5 <= Petbar`:** verified `[0, 1, 7, 9, 6]`; `Petbar <= C_5` confirmed impossible.
- **`Alpha-Audit` all-$d$ lift constant:** $\beta_7 = (-2 - 2\rho + 3\rho^2)/7 = 0.591009048506$ verified; $g_1 \in [-1, 1]$ and $1 - \hat{s}_1 \in [-1, 1]$ independently confirmed on $C_5$ (`[0.5, 1.0]`, `[-0.382, 1.0]`) and $C_7$ (`[0.654, 1.0]`, `[-0.841, 1.0]`), and confirmed violated on $C_9$ (`-1.320 < -1`).
- **`Beta-Audit-NonMatrix` $K_2$ binary quartic nullcone witness:** $T_q = (x+\omega y)^3(x-\omega y)$ ($\omega = e^{i\pi/4}$) verified $T_{0000} = T_{1111} = +1$, $u^3 v$ orbit, exact $F_{1/4} = 1.75476535 < 2$.

---

## 3. Historical Re-Audit Verdict: What Closed Permanently vs. What Is Genuinely Live

### Permanently Sealed by Chunk 1 Proofs (Zero Remaining Caveats)
1. **Bucket 41 (`w3+w5` all-$d \ge 4$):** exact $\mathbb{Q}(\rho)$ RREF + 140-digit `Decimal` intervals verify strict feasibility across all 8 base polytopes (`d=4..7 × {b0, xp0}`).
2. **Bucket 44 / 27 (fixed-$k=3$ $\vartheta_3^{S_3,+}$):** explicit closed-form lift proves $\lim_{d\to\infty}\vartheta_3^{S_3,+}(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$ without vertex deletion. *(Explains `F_del` failure on `Circ(45;{1,13})` / `Circ(47;{1,13})` as $S_3$-orbit signed cancellation.)*
3. **Bucket 32 (`SAGE-3` / AGE / SONC):** exact `CLARABEL` `ExpCone` proves deg-2 `SAGE = SDD_+` (`C_5^2 = 17`), deg-3 Pólya-`SAGE = SAGE-3` (`C_7 = 19/5`, `C_5^2 = 193/17`), and asymmetric weights strictly worsen every graph.
4. **Bucket 38 (`S_{+,k}` / `FW_k^*` for all $k=2..7$):** exact collapse thresholds $k^* = 3$ ($C_5, \overline{C_7}$), $4$ ($P_6$), $5$ ($C_7$); `M_7(3)` locks `C_5 = 19/9` and `C_7 = 3.0` for all $k \ge 3$.
5. **Naive single/two-generator indefinite cones (`K_b`) & scalar-invariant clipping (`Bucket 43`):** killed by the 5-part `K_7 ⊗ K_7` obstruction (`COP_7 ⊗ COP_7 ⊄ COP_49`, sign-parity cancellation requiring mixed tensors $W_d \otimes \mathrm{CP}_m$) and by $C_5^2$ (`r(C_5)=0` vs. $r(C_5^2) = -\log(5/4) < 0$).

### Genuinely Live First-Principles Leads Entering Chunk 2

#### Program Alpha (Species 1)
1. **Exact forensic defects of $P_4(3.30)$ saturator $M^*$** (all satisfied by `M=108`, `M=103`, and `C_5^4` nonlinear keyed-flat to $\ge -1.4\times 10^{-14}$):
   - **`y3_100`:** $\mathbb{E}[y_0(1-y_u)(1-y_v)]/c = -0.071414$ on **one single $B_4$ axis orbit** (`u=(0,0,0,1), v=(0,0,0,5)` — 20× larger than `t_ge_0`!).
   - **`x0_y1my`:** $\mathbb{E}[x_0 y_u(1-y_v)]/c = -0.020178$ (8 orbits).
   - **`x0_1my1my`:** $\mathbb{E}[x_0(1-y_u)(1-y_v)]/c = -0.012191$ (**grows monotonically negative** across $d=1..4$: `-0.00017 → -0.00883 → -0.00969 → -0.01219`!).
   - **`clq3_pos`:** $-0.009443$ (`5,207` pairs across `34/35` orbits).
   - **`t_ge_0`:** $-0.003564$ (`305,352` negative ordered triples).
2. **Exact structural lesson from the 39-cut test:** Sparse surgical cuts (`39` rows) extinguished `y3_100` and `x0_y1my` cleanly, **but** mass rotated into `5,341` `clq3_pos` pairs (`-0.00384`), `364,080` `t_ge_0` triples (`-0.00329`), and `x0_1my1my` (`-0.00757`), leaving `max_Phi(3.30) = 0.99999996`. Therefore Chunk 2 **must** move from sparse cuts to **global (all-orbit) axioms** — Axiom A1 (single-axis length-7 fiber transfer on $(d-1)$-cube facets), Axiom A2 (full cube-variable $y$-field PSD/3-point Booleanity), and Axiom A3 (all-orbit `clq3_pos` / `t_ge_0` via dual-certified copositive/Schur relaxation), **plus** exact `d=5` `cl=True` Terwilliger across the $w(\chi)>2^d$ sign-flip.
3. **Bucket 44 residual:** prove $M_{\bar{0}} = M_1 - M_0 \succeq 0$ for all $d$ on the `s_d` lift (turning the `0.591009` theorem from `vartheta_3^{S_3,+}` to full `vartheta_3^{S_3}`) and test `k >= 4` / `P_d(3.30)` scaling.

#### Program Beta (Species 2)
1. **Live non-self-polar dual-corner space (Bucket 43):** with `P_6 ≡ Hbar_8 => phi(Hbar_8) = 3.0`, the exact surviving pyramid-cap window is **`r_7 ∈ (0.301417, 0.302875]`** (`H_8` unshrunk) or **`(0.301417, 0.306858]`** (`H_8` bulged).
2. **Exact mixed-tensor closure axiom (from `Beta-InverseCone`):** any valid $\otimes$-closed PSD-incomparable 2-leg matrix cone MUST satisfy **mixed-tensor closure** $K_m^* \otimes \mathrm{CP}_n \subseteq K_{mn}^*$ and $M_1 \otimes M_2 \in \mathrm{COP}_{mn}$ (e.g., constructing genuinely tensor-closed subcones of `COP`, or moving to non-matrix/hypergraph duals escaping quadratic `COP_{mn}` closure altogether).
3. **Narrow Bucket 30 numerical check:** exact/high-precision Hilbert–Mumford verification of whether *any* clique-supported non-cyclic complex 4-tensor on $C_7$ with $T_{iiii}=1$ (or rank-4 core) can enter the $\mathrm{SL}_n^4$ nullcone (fixing the `float64` BGOWW false-positive vulnerability caught by `Beta-Audit-NonMatrix`).

---

## 4. Proposed Chunk 2 Micro-Problems
- **Chunk A-2a (`Alpha-YField`):** Formulate and solve the **full all-orbit** `y`-field Boolean/Bonferroni relaxation (Axioms A1 + A2: single-axis length-7 fiber transfer + full cube-variable 3-point PSD/RLT) on `P_4(3.30)` and `C_5^4` nonlinear keyed-flat — does adding **all** $B_d$-invariant Axiom A1/A2/A3 blocks simultaneously break `P_4(3.30)` strictly below `1.0`?
- **Chunk A-2b (`Alpha-D5`):** Symmetry-reduced `d=5` `cl=True` 3-point Terwilliger SDP across the $w(\chi)>2^d$ sign-flip (tracking `min E_edge` and `x0_1my1my` monotonic growth at $d=5$), plus exact all-$d$ proof of $M_{\bar{0}} \succeq 0$ for the `s_d` lift.
- **Chunk B-2a (`Beta-MixedCOP`):** Invent & test explicit **mixed-tensor-closed** PSD-incomparable subcones of `COP` (obeying $K_m^* \otimes \mathrm{CP}_n \subseteq K_{mn}^*$) and non-self-polar dual pairs $(C(G), C(\overline{G}))$ targeting `r_7 > 0.301417` across the full Gate v9+ gauntlet (incl. `H_8 <= C_7`, `P_6 ≡ Hbar_8`, `C_5^2`, `Cbar_7 ⊔ K_1`).
- **Chunk B-2b (`Beta-4Tensor-HM`):** High-precision (`Decimal`/exact Hilbert–Mumford) audit of non-cyclic signed/complex clique-supported 4-tensors on $C_7$ (checking `cap_ratio` strictly, not `marg_err`).
