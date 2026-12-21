# Pod 2 (`pod2_vrana`) — Round 1 Lead Synthesis

**Lead:** `p2_lead`  
**Scope:** Complete audit of all 23 Pod 2 worker directories (`p2_w01`–`p2_w23`), executable Species-2 gate verification under `checks/verify_candidate.py` (current version `2026-12-20-v3`), independent falsification audit of the lone gate-passing candidate (`p2_w11`), strongest partial results, and proposed impossibility obstructions (**Buckets 29–35**) extending `MASTER_OBSTRUCTION_MAP_2026-12-20.md`.  
**Reproducible audit receipt:** [`p2_lead/script.py`](p2_lead/script.py) → [`p2_lead/output.json`](p2_lead/output.json) (run with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`).

---

## 1. Executive Summary

- **Completeness:** **23/23** worker directories (`p2_w01`–`p2_w23`) exist and contain complete base deliverables (`submission.json`, `script.py`, `output.json`, `README.md`), all with valid `SUBMISSION_TEMPLATE.json` keys and valid status vocabulary.
- **Status breakdown:** `killed`: **18**, `numerical`: **3** (`p2_w11`, `p2_w17`, `p2_w18`), `refuted`: **2** (`p2_w02`, `p2_w13`).
- **Executable gate coverage:** **21/23** workers produced `manifest.json`, `evaluate.py`, and `gate_result.json` (`15` on gate `v1`, `5` on `v2`, `1` on `v3`). The remaining `2` (`p2_w17`, `p2_w18`) are structural poset/pinch diagnostics rather than candidate functionals, accurately marked `is_candidate: false`, `gate_passed: false`.
- **Gate pass/fail under current `verify_candidate.py` (`2026-12-20-v3`, `STRICT_MARGIN = 1e-9`):**
  - **1 pass:** `p2_w11` (`p2_w11_sym_deg3_clique_tensor_a175`) — live v3 re-check in [`p2_lead/recheck_p2_w11_gate_v3.json`](p2_lead/recheck_p2_w11_gate_v3.json) (`passed: true`, `2.129s`, exit `0`). **Not a proof and NOT a Vrana dual corner** — see §3 for exact Axiom 3 failure, supermultiplicativity direction, Fourier modes, and shrinking `a_crit(d)`.
  - **1 v1 rounding false-positive flipped to fail:** `p2_w12` (`p2_w12_nonhermitian_hyperbolic_pencil`) showed `passed: true` on v1 purely from floating-point rounding (`C7` margin `8.88e-16`). Live v3 re-check in [`p2_lead/recheck_p2_w12_gate_v3.json`](p2_lead/recheck_p2_w12_gate_v3.json) exits `2` (`passed: false`, failed `gate3.C7_below_vartheta`). Matches `p2_w12`'s own honest `status: "killed"`, `is_candidate: false`, `gate_passed: false`.
  - **19 other gated workers fail** (both as recorded and under numeric v3 replay in `p2_lead/output.json`).
- **Closest prior-art bucket mentions across `p2_w01`–`p2_w23`:** `3` (17), `15` (10), `24` (10), `10` (9), `14` (9), `16` (9), `4` (7), `6` (7), `13` (7), `23` (4), `27` (2), `2` (1), `7` (1).
- **Note on legacy directory layout:** `runs/round1/pod2_vrana/` also contains an earlier hyphenated layout (`agents/p2-w01..p2-w23/`, `candidates/P2-W01-{BUDGETRAY,DIAGTWIST,GEOMEAN,MIXDIAG}`, `POD_REPORT.{md,json}`). That directory is **separate** from `p2_w01..p2_w23`. The two `passed: true` entries in `candidates/` (`P2-W01-BUDGETRAY`, `P2-W01-DIAGTWIST`) are hardcoded uniform-ray toy/control assignments, not spectral points (refuted by C3/P3 disjoint-union additivity and by non-associativity/non-Aut-invariance, respectively).

---

## 2. Full 23-Worker Audit Table (`p2_w01`–`p2_w23`)

Reference constants: $\sqrt{5} = 2.23606797749979$, $\vartheta(C_7) = 3.3176672073940954$, $\vartheta(\overline{C_7}) = 2.109916264174742$.

| Worker | Subteam / Mechanism | Status | `is_cand` | Gate Ver / Pass | `C7` | `Cbar7` | Exact Failed Gate Checks (recorded; v3 re-check noted) | Buckets |
|---|---|---|---:|---|---:|---:|---|---|
| `p2_w01` | `cb_schur_dual_corner` (non-Hermitian $\gamma_2^*$, asym $(P,Q)$) | `killed` | `false` | `v1` / `false` | `3.317667` | `2.109916` | `gate1.submult.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate2.C5` (tol), `gate3.C7_below_vartheta` | `[3,4]` |
| `p2_w02` | `haagerup_tensor_norm_dual_corner` (6 Haagerup corners H1–H6) | `refuted` | `true` | `v1` / `false` | `3.317667` | `2.109916` | `gate1.validity.{Kbar_3,Kbar_4}` (tol), `gate3.C7_below_vartheta` | `[3,10,13,15]` |
| `p2_w03` | `vrana_dual_corners` (Paulsen $2\times 2$ $\gamma_2$, $\mathrm{BP}(2,n)$, $\mathcal{C}_\rho$) | `killed` | `false` | `v1` / `false` | `3.317667` | `2.109916` | `gate3.C7_below_vartheta` | `[3,10,15]` |
| `p2_w04` | `vrana_dual_corners` ($M_k$-amplified Schur, $k=2,3$, PPT, `SWAP`) | `killed` | `false` | `v1` / `false` | `3.317670` | `2.109916` | `gate3.C7_below_vartheta` | `[3,14,16,23,24]` |
| `p2_w05` | `vrana_dual_corner` (signed asym 1D MPS OBC 3-tensor mode-2) | `killed` | `false` | `v1` / `false` | `5.000000` | `5.000000` | `gate3.C7_below_vartheta` | `[14,24,16]` |
| `p2_w06` | `ttn_dual_corner_signed_weights` (non-circulant `Clique3`, $r\ge 2$ TTN) | `killed` | `false` | `v1` / `false` | `4.000000` | `3.000000` | `gate3.C7_below_vartheta` | `[2,6,14,16,24]` |
| `p2_w07` | `vrana_dual_corners` (cyclic 4-tensor trace-zero, 4-walk MS) | `killed` | `false` | `v1` / `false` | `7.000000` | `7.000000` | `gate3.C7_below_vartheta` | `[14,24,6,13,23]` |
| `p2_w08` | `multi_stage_matrix_tensor` (7 families A–G, Kubo–Andō, $N_2$ $P_3$) | `killed` | `false` | `v1` / `false` | `3.317667` | `2.109916` | `gate1.submult.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate2.C5` (tol) | `[3,4,14,15,16,23,24]` |
| `p2_w09` | `ordered_degree3_gauge` (`K_cap`, `P12_bool`, `A2_zsum`, `B1`/`B2`) | `killed` | `false` | `v1` / `false` | `3.000000` | `2.000000` | `gate1.submult.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7` | `[6,23,27]` |
| `p2_w10` | `vrana_corner` (ordered bipartite deg-4, $H\le S_4$ lattice) | `killed` | `false` | `v1` / `false` | `3.317667` | `2.109916` | `gate1.validity.Kbar_2` (tol), `gate3.C7_below_vartheta` | `[3,6,10]` |
| **`p2_w11`** | **`weighted_homogeneous_polynomial_stability_corner` ($T_G(a=1.75)$)** | **`numerical`** | **`true`** | **`v2`→`v3` / `true`** | **`3.299832`** | **`2.474874`** | **NONE (live v3 pass in `2.129s`; see §3 audit warnings)** | **`[6,14,24]`** |
| `p2_w12` | `hyperbolic_matrix_pencil` (6 families, real-spec $\det(tI-M)$) | `killed` | `false` | `v1`→`v3` / **`false`** | `3.317667` | `2.109916` | v1 `true` (rounding `8.88e-16`); **v3 FAIL: `gate3.C7_below_vartheta`** | `[3,6,15,16]` |
| `p2_w13` | `vrana_dual_corner` (Vinberg $V_5, V_5^*, V(m,r), K_\alpha$) | `refuted` | `false` | `v1` / `false` | `2.000000` | `2.000000` | `gate1.validity.{Kbar_2,Kbar_3,Kbar_4}`, `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7` | `[24,10,3]` |
| `p2_w14` | `jordan_free_associative_algebra_handle_corner` (Theorems T1–T4, A–E) | `killed` | `false` | `v1` / `false` | `3.317667` | `2.109916` | `gate1.submult.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate2.C5` (tol), `gate3.C7_below_vartheta` | `[3,10,15,16]` |
| `p2_w15` | `triple_system_nonassociative` ($\mathbb{O}, \mathbb{O}_s, H_3(\mathbb{O})$, $\mathcal{M}^3$ ideals, chiral) | `killed` | `false` | `v1` / `false` | `5.000000` | `7.000000` | `gate1.submult.{C7_sq,C7_x_Cbar7}`, `gate3.C7_below_vartheta` | `[14,24,16,10]` |
| `p2_w16` | `conic_handle_corners` ($K_\alpha, K_{\exp}$, $\mathcal{DD}_\alpha$, `SAGE-3`) | `killed` | `false` | `v1` / `false` | `3.800000` | `2.333333` | `gate1.validity.Kbar_2` (tol), `gate1.submult.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate3.C7_below_vartheta` | `[3,6,10,15,24]` |
| `p2_w17` | `bare_axiom_poset_lp_sdp` (Core-7 & Ext-11 pair LP, `TH` pins) | `numerical` | `false` | none (diagnostic) | — | — | Not a functional candidate (audit of Target (b)) | `[3,10,14,16,24]` |
| `p2_w18` | `pyramid_cap_cross_graph_pinches` (all 61 max orbits across 7 graphs) | `numerical` | `false` | none (diagnostic) | — | — | Not a functional candidate (audit of Target (b)) | `[3,13,14,16]` |
| `p2_w19` | `bare_axiom_vrana_corners` ($P_\lambda$, F1–F7, `F5_polar_KL` $\kappa=5\mathrm{e}{-4}$) | `killed` | `false` | `v2` / `false` | `3.267242` | `2.142480` | `gate1.submult.C7_sq` (`10.807918 > 10.674872`) | `[3,4,13,15,27]` |
| `p2_w20` | `grothendieck_gamma2_factorization` ($\gamma_2$-gap, $(p,q)$-$\gamma_2^*$, $\gamma_2^{\mathrm{rc}}$) | `killed` | `false` | `v2` / `false` | `3.317667` | `2.109916` | `gate1.submult.{C5_sq,C7_sq,C7_x_Cbar7}` (tol), `gate3.C7_below_vartheta` | `[3,4]` |
| `p2_w21` | `banach_operator_dual_corner` (Pietsch $\pi_p : \ell_r \to \ell_p$, 4 families) | `killed` | `false` | `v2` / `false` | `7.000000` | `7.000000` | `gate3.C7_below_vartheta` | `[4,15,3,13]` |
| `p2_w22` | `banach_tensor_norms` ($d_2,g_2,\varepsilon,\pi,\gamma_2$, $\mathcal{N}_{p,q}$ square) | `killed` | `false` | `v3` / `false` | `3.317667` | `2.109916` | `gate1.validity.Kbar_4` (tol), `gate1.submult.C7_x_Cbar7` (tol), `gate3.{C7_below,Cbar7_above}_vartheta` | `[3,4,10,13,15]` |
| `p2_w23` | `vrana_corner_search` (5 Rényi/tilted-exp families; anti-S dual) | `killed` | `false` | `v2` / `false` | `3.235153` | `2.601167` | `gate1.submult.{C5_sq,C7_sq,C7_x_Cbar7}` | `[3,4,7,13,15]` |

---

## 3. Deep Audit of the Lone Gate-Passing Candidate (`p2_w11`)

`p2_w11` (`p2_w11_sym_deg3_clique_tensor_a175`) defines $T_G(a)$ with $T_{iii}=1$, $T_{iij}=T_{iji}=T_{jii}=a/3$ on edges of $G$ ($a=1.75$), and $\phi_3^{\min}(G;T) = (\min_{x\in\Delta_n} T[x^{\otimes 3}])^{-1/2}$, evaluated on $G\boxtimes H$ via $T_G \otimes T_H$.

- **Live gate `2026-12-20-v3` result** ([`p2_lead/recheck_p2_w11_gate_v3.json`](p2_lead/recheck_p2_w11_gate_v3.json), `2.129s`, exit `0`): `Kbar_2=2.0`, `Kbar_3=3.0`, `Kbar_4=4.0`, `C5=2.357022603955158`, `C5_sq=5.555555555555555`, `C7=3.299831645537222` (margin `+0.01783556185687374` below $\vartheta(C_7)$), `C7_sq=10.888888888888891`, `Cbar7=2.474873734152917` (margin `+0.3649574699781746` above $\vartheta(\overline{C_7})$), `C7_x_Cbar7=8.166666666666668`.
- **Independent lead findings (why Round 2 should treat `p2_w11` as a high-priority falsification target, NOT a Vrana dual corner or proof):**
  1. **Violates Vrana Axiom 3 (co-homomorphism monotonicity):** Verified in `p2_lead/script.py`:
     - $\overline{C_7} \le C_5$ (homomorphism $C_7 \to C_5$: `[0,1,2,3,4,0,1]`), yet $\phi_3^{\min}(\overline{C_7}) = 2.47487373 > 2.35702260 = \phi_3^{\min}(C_5)$ (excess **`+0.11785113`**; for uniform regular graphs, $\overline{C_7} \le C_5$ requires $a \ge 12$).
     - $\overline{C_9} \le \overline{C_7}$ (homomorphism $C_9 \to C_7$: `[0,1,0,1,2,3,4,5,6]`), yet $\phi_3^{\min}(\overline{C_9}) = 2.65395521 > 2.47487373 = \phi_3^{\min}(\overline{C_7})$ (excess **`+0.17908148`**).
     - (Note: $C_5 \le C_7$ holds via `[0,2,4,6,3]`, with $2.357023 \le 3.299832$.)
  2. **Supermultiplicative inequality direction:** For any $T_1, T_2 \ge 0$, $\min_z (T_1\otimes T_2)[z^{\otimes 3}] \le (\min_x T_1[x^{\otimes 3}])(\min_y T_2[y^{\otimes 3}])$, so $\phi_3^{\min}(T_1\otimes T_2) \ge \phi_3^{\min}(T_1)\phi_3^{\min}(T_2)$ (and $\phi_3^{\min}(G) \ge \alpha(G)$ always). Thus $3.299832$ upper-bounds $\Theta(C_7)$ **only if** uniform stays globally optimal on $T_7(1.75)^{\otimes d}$ for **all** $d \ge 1$.
  3. **Shrinking bifurcation threshold + negative Fourier cubic mode:** `p2_w11/bifurcation_d1_to_d6.json` measures $a_{\mathrm{crit}}(d)$ decreasing monotonically: `1.8608` ($d=1$) $\to$ `1.8027` ($d=2$) $\to$ `1.797` ($d=4$) $\to$ `1.782` ($d=5$), with `a=1.79` failing at $d=5$ (`+2.5813`, `nnz=638`) and `a=1.80` failing at $d=4,5,6$. In `p2_lead/output.json`, $\widehat{T}_7(2,2,3) = -0.57034586$ (even more negative than $\widehat{T}_7(3,3,1) = -0.37485592$), giving $|\widehat{T}(2,2,3)|/(\widehat{T}(2,5,0)\sqrt{\widehat{T}(3,4,0)}) = 1.364152 > 1$ and $|\widehat{T}(3,3,1)|/(\widehat{T}(3,4,0)\sqrt{\widehat{T}(1,6,0)}) = 3.058408 > 1$.
  4. **Graph-level `T_{G x H}` fails Gate 1**, verified directly: $C_5^{\boxtimes 2}$ gives $25/\sqrt{15} = 6.454972 > 5.555556 = C_5^2$; $C_7^{\boxtimes 2}$ gives $49/\sqrt{15} = 12.651746 > 10.888889 = C_7^2$.
  5. **Odd-cycle detachment onto $P_6 + \overline{K}_{k-3}$ (`k >= 4`):** On $C_{19}$, the uniform formula $19/\sqrt{4.5} = 8.956686 < 9 = \alpha(C_{19})$ fails, **but** the true $\phi_3^{\min}(C_{19}) = 9.266140 \ge 9$ remains valid because it detaches onto $P_6$ (`phi_3^{min}(P_6) = 3.26614026`, `nnz=6`) plus $k-3$ isolated vertices ($C_9$: `4.266140`, $C_{11}$: `5.266140`, $C_{19}$: `9.266140`, matching $\phi_3^{\min}(P_6)+(k-3)$ to $\le 1.2\times 10^{-13}$).

---

## 4. Strongest Partial Results Across Pod 2

1. **Breaking Bucket 14's symmetric-circulant rank-7 wall (even though Haemers blocks Gate 3):**
   - `p2_w06`: exact non-circulant signed real/complex `Clique3` rank **`(4,4,4)`** on $C_7$ and **`(3,3,3)`** on $C_5, \overline{C_7}$ (`rel_proj_error < 1e-12`), plus closed-form complex chiral `18/49`-Fourier-zero rank-`(6,6,6)` family; HOSVD quotient-space fix for Kempf–Ness.
   - `p2_w05`: signed-backtrack OBC 1D MPS 3-tensor drops $C_7$ mode-2 rank `7 -> 5` and $F_{(1/3,1/3,1/3)}$ `7.0 -> 6.257325` ($245^{1/3}$).
   - `p2_w08`: nilpotent `r=2` `P_3` 3-tensor hits exact fractional Haemers floor `7/2 = 3.5` on $C_7$ (`5/2 = 2.5` on $C_5$).
   - `p2_w15`: chiral `d = -1/(2 cos(2π/7))` drops $C_7$ mode-1 rank `7 -> 5`.
2. **Breaking Bucket 4/15's Hadamard tensor-submultiplicativity obstruction (`p2_w21`):** Pietsch absolutely $p$-summing norm $\pi_p : \ell_r \to \ell_p$ is tensor-submultiplicative for all $1 \le r \le \infty, 1 \le p < \infty$ including $r > p$ (`pi_1(H_2)=4`, `pi_1(H_2^{\otimes 2})=16`).
3. **Exact Target (b) bare-axiom poset & cross-graph pinch maps (`p2_w17`, `p2_w18`):**
   - `p2_w17`: Core-7 (20 edges, 44 extreme vertices) and Extended-11 (55 edges, 108 extreme vertices) pair-only bare-axiom LPs leave $\phi(C_7) \in [\sqrt{10}, 3.5]$ even when all $H \notin \{C_7, \overline{C_7}\}$ are pinned to $\vartheta(H)$; adding $C(C_5) \ge \operatorname{TH}(\overline{C_5})$ lifts $\min \phi(C_7)$ only to `3.196558`, whereas pinning $C(\overline{C_7}) = \operatorname{TH}(C_7)$ immediately pins $\phi(C_7) \ge 3.3176672303$ (`diff 2.29e-8`).
   - `p2_w18`: Exact enumeration of all 61 maximal realizable orbits across 7 cross-graphs $H$ against $\operatorname{TH}(\overline{H})$ finds **no** $H \ne \overline{C_7}$ reaches $\Theta_{\mathrm{LB}}(C_7) = 3.258840$ — new exact runner-up $\overline{\text{Pet}}$ at **$1+\sqrt{5} = 3.2360679775$** (closed-form dual matrix, `gap = 4.44e-16`), `Pet` capped at `3.223717` (killing unrealizable sum-13/14 pseudo-pinches), `C5` `3.196558`, `C7` `3.083872`, `C9` `3.046520`, $\overline{C_9}$ `3.0`. Proves minimal dual corner $P_{\overline{C_7}}(r_0) = \operatorname{QSTAB}(C_7) \cap \{\sum b_i \le 1/r_0\}$ (14-vertex frustum) and $D_7$/$\mathbb{Z}_7$ slice collapse to $[0,1/7]^4$ and $[0,1/7]^7$.
4. **Sharpest near-miss dual-corner witnesses:** `p2_w19` (`F5_polar_KL`, $\kappa=0.0005$) passes **9/10** checks (`C7=3.267242`, `Cbar7=2.142480`, `C7*Cbar7=7.0`, `6/6` poset co-homomorphisms), failing only `C7_sq` (`10.807918 > 10.674872`) via the exact polar-reciprocal law. `p2_w23` (anti-S tilted-exp dual) passes Validity, Gate 2, Gate 3, and Complement Duality (`C7=3.235153`, `Cbar7=2.601167`), failing all 3 Gate 1 submultiplicativity checks.

---

## 5. Proposed New Impossibility Obstructions (Buckets 29–35)

Each candidate bucket explicitly separates `proved (written proof)` / `computer-assisted (exact arithmetic)` / `numerical`:

- **Bucket 29 — Non-Hermitian CB / Paulsen $\gamma_2$ / $\mathcal{N}_{p,q}$ / $M_k$-Amplified Schur-Multiplier Collapse** (`p2_w01, p2_w02, p2_w03, p2_w04, p2_w08, p2_w20, p2_w22`):
  - *Proved:* Asymmetric $(P,Q)$ Schur-dilation (`P_ii Q_ii <= b_i^-2`) = $\operatorname{TH}(\overline{G})$ (`p2_w01`); Haagerup `H2b` = $\operatorname{TH}(\overline{G})$, `H2a` fails $\overline{K}_m$ for $m\ge 3$, `H4/H9` $\subseteq \operatorname{TH}(\overline{G})$ (`p2_w02`); Paulsen $2\times 2$ $\gamma_2$ (`P2`) and non-CP $\mathrm{BP}(2,n)$ (`P4`) = $\operatorname{TH}(\overline{G})$ on **all** graphs via $Y = \begin{pmatrix}D & B-D\\ B-D & D\end{pmatrix}$ (`p2_w03`); $M_k$-amplified Schur corners collapse to $\vartheta(G)$ for all $k\ge 1$ via unital state compression $\omega_x\otimes\mathrm{id}_n$ and bipolar projection $\operatorname{TH}(G)^\circ = \operatorname{TH}(\overline{G})$ (`p2_w04, p2_w08`); $\gamma_2$-gap $\phi_c(G)\equiv\vartheta(G)$ for all $G$ and $c\in[0,2)$ via Schur Product Theorem (`p2_w20`); entire $\mathcal{N}_{p,q}$ ($S_1$–$g_2$–$d_2$–$\gamma_2$) square = $\vartheta(G)$ on all VT graphs (`p2_w22`).
  - *Numerical:* Blockwise matrix squaring $B_{uv}^2, B_{uv}B_{uv}^*$ breaks PSDness (`-0.999792`, `-0.340218`, `p2_w04`); $\mathcal{N}_{p,q}^*$ and $\gamma_2^*(J+X)/n$ fail all 3 Gate 1 products (`C5_sq=7.725425, C7_sq=19.647475, C7_x_Cbar7=19.647475`, `p2_w01, p2_w08, p2_w22`).
- **Bucket 30 — Diagonal-Slice Haemers Floor for ALL Signed/Chiral/MPS Clique & $P_3$ $k$-Tensors & $\mathcal{M}^k$ Representation Collapse** (`p2_w05, p2_w06, p2_w07, p2_w08, p2_w09, p2_w15`):
  - *Proved:* Commuting-idempotent simultaneous diagonalization collapses every finite-bond-dim exact $\mathcal{M}^k = \{=,\sim,/\}^k$ representation to scalar $\{0,1\}$ functors (`p2_w06`). Prime-ideal classification of $\mathcal{M}^3$ shows only `2/14` proper $S_3$-symmetric ideals (`non_cliques`, `not_all_equal`) are Kronecker-closed (`p2_w15`). Diagonal slice $M_{ij}=T_{i,j,\dots,j}$ embeds an $n\times n$ (or $r$-block) Haemers matrix in every flattening and middle cut $F_{12|34}$, locking rank $\ge \mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5 > \vartheta(C_7)$ (`p2_w05..w09, p2_w15`). Cyclic 4-tensor 2-vs-2 nuclear norm $\ge n$ and Schatten-4 $\ge n$ (`p2_w07`).
  - *Numerical:* `31/31` valid cyclic 4-tensors (incl. trace-zero & $r=2,3$ MPS) stay $\mathrm{SL}_n(\mathbb{C})^4$-semistable at $F=n$ (`p2_w07`).
- **Bucket 31 — Ordered Degree-3 & Intermediate $S_4$-Subgroup Degree-4 Factorization Gauge Dichotomy** (`p2_w09, p2_w10`):
  - *Proved:* $\mathcal{C}_{\text{split-3}}$ fails $\otimes_{\mathrm{ord}}$; any $\otimes_{\mathrm{ord}}$-closed relaxation containing $\mathbf{1}_I^{\otimes 3}$ (`K_cap`, `P12_bool`) is supermultiplicative; free 3-partite SOS collapses to $\bar{\chi}_f$ (`p2_w09`). Complete $H \le S_4$ lattice dichotomy: bipartition-preserving $H\in\{\{e\},S_2\times S_2, B_2, \mathrm{cross}_{V_4}\}$ forces $c=0$ in `J4` and collapses to $\vartheta(G)$ in `D2`/handle; crossing `swap_23 = <(2,3)>` restores Bucket 6's Kronecker blow-up (`p2_w10`).
  - *Numerical:* `A2_zsum` breaks soundness (`+655.708` vs `-45.0` on $I_5\subset C_5^{\boxtimes 2}$, `p2_w09`); `swap_23` gives `C5_sq` `1.18e6`, `C5=2, C7=3, Cbar7=2` (`p2_w10`).
- **Bucket 32 — Non-Self-Dual Homogeneous Cones ($V_5, V(m,r)$), Power/Exp Cones ($K_\alpha, K_{\exp}$), Jordan-Free Associative & Octonionic Algebras** (`p2_w13, p2_w14, p2_w15, p2_w16`):
  - *Proved / Exact arithmetic:* Vinberg $(V_5, V_5^*)$ trace-normalized biorthogonal pairs satisfy $\|X-Y\|_F\le\sqrt{2\varepsilon}$, primal $V(1,n-1)$ caps at `2` on $\overline{K}_m$, $V(m,r)^*$ is unbounded, $(P_3+I)^{\boxtimes 2}$ contains induced $C_4$ (`p2_w13`). Idempotent-positive asymmetric traces collapse to Haemers trace on $M_r(\mathbb{R})$ (`T1`) and parabolic $P_{d_1,d_2}$ (`T2`), vanish/blow up on dual numbers (`T3`), and collapse to $\bar{\chi}_f$ on $M_r(\mathbb{R}_+)$ (`T4`) (`p2_w14`). Exact integer octonion witness $\frac{1}{2}U\overline{U}^T = I_4$ gives $\mathrm{minrk}_{\mathbb{O}}(\overline{K}_3)=\mathrm{minrk}_{\mathbb{O}}(\overline{K}_4)=2$ and breaks Bessel (`2>1`); $H_2(\mathbb{R})\otimes H_2(\mathbb{R})$ violates Jordan identity (`0.7184`) (`p2_w15`). $K_\alpha^{(d)}$ AM-GM rigidity; $\mathcal{DD}_\alpha \le 1+2H(\alpha)$; $\mathcal{DD}_\alpha^*$ fails $\overline{K}_m$ (`p2_w16`).
  - *Numerical:* Pure $K_{\exp}$ `SAGE-3` free-edge handle matches $1+\bar{d}-2e_G(\overline{N}(0))/(1+\bar{d})$ to `2.54e-6` (`C7=19/5=3.80`, fails Gate 1 on all 3 products, `p2_w16`).
- **Bucket 33 — Banach Ideal Norms ($\pi_p$, Sign-Flip Pinching) & Real-Spectrum Non-Hermitian Hyperbolic Fitting Lock** (`p2_w12, p2_w21, p2_w22`):
  - *Proved:* Sign-flip pinching $\alpha(I_n)\le\alpha(A)$ locks every $D_\sigma$-invariant direct fitting norm at $\ge n$ (`p2_w22`). $\pi_p$-based Haemers `Z` locks at $\ge n$; Lovász `M` self-space interpolation & $\pi_p$-composition duality lock at $\ge \vartheta(G)$; PSD + $\pi_p(X)\le 1$ is redundant on VT graphs (`p2_w21`). Non-Hermitian real-spectrum hyperbolic fitting $\det(tI-M)$ obeys $\lambda_{\max}(M)\le\sqrt{5}$ on $C_5$ via girth-5 odd power sums; accretive $M^{-1}$, oblique-idempotent pencils, Gurvits capacity (`GL`-invariant), and DAG pencils are all killed (`p2_w12`).
  - *Numerical:* Pure odd-power-sum relaxation matches $1+\sec(\pi/(2k+1))$ to $\le 2\times 10^{-14}$ on $C_7, C_9, C_{11}$ (`p2_w12`; general odd-$n$ proof open).
- **Bucket 34 — Asymmetric Entropic / Rényi / Tilted-Dual / Polar-Paired $P_\lambda$ Obstructions** (`p2_w19, p2_w23`):
  - *Proved:* Stiffness-exponent duality $\gamma_C(C_7)+\gamma_C(\overline{C_7})\ge 1$; exact polar-paired reciprocal law $(f(C_7^2)/f(C_7)^2)(f(\overline{C_7}^2)/f(\overline{C_7})^2)=1$; single-vertex-deletion $\ell_p$ face-stiffness `F2` locks to `7/2` (VP dual of Bucket 27); barycentric VP–TH–STAB fails $C_5^{\boxtimes 2}$ by $t\log_2(5/4)>0$ (`p2_w19`). Quantum Rényi spectrum $\min_M 2^{H_\alpha(M/n)}\ge\vartheta(G)$ for all $\alpha\in[0,\infty]$; uniform handle sign-symmetry collapse (`p2_w23`).
  - *Numerical:* Sharpest `F5_polar_KL` fails `C7_sq` (`10.8079 > 10.6749`, `p2_w19`); sharpest anti-S tilted-exp dual fails all 3 Gate 1 products (`p2_w23`).
- **Bucket 35 — Bare-Axiom Poset Non-Pinning, Cross-Graph Pinch Ceiling, & Finite-$d$ Tensor Motzkin–Straus Traps** (`p2_w07, p2_w11, p2_w17, p2_w18`):
  - *Proved / Exact:* Core-7/Ext-11 poset witnesses (`20`/`55` edges), exact $\overline{\text{Pet}}$ pinch $1+\sqrt{5}=3.236068$ (`gap=4.44e-16`), minimal $P_{\overline{C_7}}(r_0)=\operatorname{QSTAB}(C_7)\cap\{\sum b_i\le 1/r_0\}$, and $D_7$/$\mathbb{Z}_7$ slice collapse (`p2_w17, p2_w18`). 4-walk Motzkin–Straus `c=0.75` trap passes $d=1,2$ (`3.288105`) then fails at $d\ge 3$ on Fourier Hessian mode $(3,1^{d-1})$ (`-0.00012457`, `p2_w07`).
  - *Numerical / Open Falsifier:* `p2_w11` degree-3 clique tensor $T_G(a=1.75)$ passes `verify_candidate.py` v3 and $d=1..6$, yet violates Vrana Axiom 3 (`Cbar9 > Cbar7 > C5`), is supermultiplicative unless uniform wins for all $d$, and has shrinking $a_{\mathrm{crit}}(d): 1.8608 \to 1.8027 \to 1.797 \to 1.782$ (`d=1,2,4,5`).

---

## 6. Round-2 Priority Actions from Pod 2

1. **Directly falsify or prove `p2_w11` ($T_7(a=1.75)^{\otimes d}$):** Push continuation/global optimization past $d=6$ (and deeper $d=5,6$ searches with `M=367, 1109, 3670, 3686`) and exploit $\widehat{T}_7(2,2,3)=-0.570346$ / $\widehat{T}_7(3,3,1)=-0.374856$ to determine whether $a_{\mathrm{crit}}(d)$ crosses below $1.75$ (killing `p2_w11` cleanly) or approaches a limit strictly above $1.75$.
2. **Prove/refute the odd-cycle girth hyperbolic power-sum conjecture (`p2_w12`):** Show whether $u\in[-1,\infty)^{2k+1}$, $\sum u_i^{2m-1}=0$ ($1\le m\le k$) forces $u_{\max}\le \sec(\pi/(2k+1))$ for all $k\ge 3$.
3. **Target the exact remaining open dual-corner hinge (`p2_w17, p2_w18`):** Any genuine Vrana dual corner beating $\vartheta(C_7)$ must drop *below* $\operatorname{TH}(C_7)$ along the diagonal $\Delta$ of $C_7\boxtimes\overline{C_7}$ (breaking Bucket 29–34 collapses) while avoiding the polar-reciprocal `C7_sq` trap (`p2_w19`).
