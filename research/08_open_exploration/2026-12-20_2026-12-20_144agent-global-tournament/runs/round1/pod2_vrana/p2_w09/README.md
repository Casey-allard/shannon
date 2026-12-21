# `p2_w09` — Ordered Degree-3 Max-Over-Factorizations Gauge Corner

**Pod:** `pod2_vrana`  
**Verdict:** **`killed`** (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** Bucket 6 (Higher-Degree Polynomial & Tensor Cones), Bucket 23 (Schatten-$p$ quasi-norm on fitting matrices), Bucket 27 (Fixed-level Terwilliger / Lasserre-$k$ hierarchy).  
**Related prior art checked:** Stage 39 [`T2_SUPERMODULAR_NONPSD_SPECTRUM.md`](../../../../../../05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T2_SUPERMODULAR_NONPSD_SPECTRUM.md) §2.3 (clique-supported slice-PSD 3-tensor infeasibility).

---

## What Was Tested

To break Bucket 6's $S_3$-symmetrized slot-misalignment dichotomy, we replaced symmetrized degree-3 SOS ($\mathcal{K}_{3,\text{SOS}}$) with **ordered (non-$S_3$-symmetrized)** degree-3 tensor cones and max-over-factorizations gauges preserving closure under the ordered Kronecker product $(T \otimes_{\text{ord}} S)_{(i,a),(j,b),(k,c)} = T_{ijk} S_{abc}$.

All 7 natural branches were audited:

1. **`A1_strict_P12_3`:** Strict clique-supported $T - J_3 \in \mathcal{P}_{12;3}$ ($T_{\cdot,\cdot,k} \succeq 0\;\forall k$).
2. **`A2_zsum_P12_3`:** Zero-sum off-clique diagonal relaxation ($T_{iij} + T_{iji} + T_{jii} = 0$ on non-edges) in $\mathcal{P}_{12;3}$.
3. **`C1_Kcap` vs `C_split3`:** Dual pair where $\mathcal{C}_{\text{split-3}} = \mathcal{P}_{12;3} + \mathcal{P}_{13;2} + \mathcal{P}_{23;1} + \mathbb{R}_+^{V^3}$ and $\mathcal{K}_\cap = \mathcal{P}_{12;3} \cap \mathcal{P}_{13;2} \cap \mathcal{P}_{23;1} \cap \mathbb{R}_+^{V^3}$. Evaluated live on all 9 Species-2 keys via `evaluate.py` + `checks/verify_candidate.py`.
4. **`P12_bool`:** Single ordered slice $\mathcal{P}_{12;3} \cap \mathbb{R}_+^{V^3}$ with Boolean marginal consistency $Z_{iik} = Z_{iki} = Z_{kii}$ on all 9 Species-2 keys.
5. **`B1_op_I3`:** Max-over-3-mode flattening spectral norm $\max_\pi \|T_\pi\|_{\text{op}}^{2/3}$ on $\mathcal{I}_3(G)$-fitting tensors.
6. **`B2_nuc_C3`:** Max-over-3-mode flattening Schatten-$p$ norm $\max_\pi \|T_\pi\|_{S_p}^p$ on clique-supported $\mathcal{C}_3(G)$ tensors ($T_{iii}=1$).
7. **`Free_3partite_SOS`:** Non-commutative 3-variable SOS $\sum T_{ijk}(y^{(1)}_i y^{(2)}_j y^{(3)}_k)^2 \ge 0$.

---

## Gate Summary (`verify_candidate.py` on `C1_Kcap`, `gate_result.json`)

Runtime: `36.40s` (exit `0` on `evaluate.py`, zero warnings under `-W error`, exit `2` from verifier due to 6 failed mathematical checks).

| Key | `C1_Kcap` | `P12_bool` | `B2_nuc` | Gate Requirement |
|---|---|---|---|---|
| `Kbar_2` | `2.00000000` | `2.00000001` | `2.00000000` | `>= 2` |
| `Kbar_3` | `3.00000000` | `3.00000001` | `3.00000000` | `>= 3` |
| `Kbar_4` | `4.00000000` | `4.00000003` | `4.00000000` | `>= 4` |
| `C5` | `2.00000000` (FAIL) | `2.00000001` (FAIL) | `5.00000000` | `>= 2.23606798` |
| `C7` | `3.00000000` | `3.00000002` | `7.00000000` (FAIL) | `< 3.31766721` |
| `Cbar7` | `2.00000000` (FAIL) | `2.00000002` (FAIL) | `7.00000000` | `> 2.10991626` |
| `C5_sq` | `5.00000000` (FAIL `> 4`) | `5.00000011` (FAIL `> 4`) | `25.00000000` | `<= C5^2` |
| `C7_sq` | `10.26101581` (FAIL `> 9`) | `10.63327132` (FAIL `> 9`) | `49.00000000` | `<= C7^2` |
| `C7_x_Cbar7` | `7.00000002` (FAIL `> 6`) | `7.00000018` (FAIL `> 6`) | `49.00000000` | `<= C7 * Cbar7` |
| `C7 * Cbar7` | `6.00000001` (FAIL `< 7`) | `6.00000010` (FAIL `< 7`) | `49.00000000` | `>= 7` |

*(For comparison, Bucket 27 full 10-block Terwilliger $\vartheta_3(C_7^{\boxtimes 2}) = 10.259283$; `C1_Kcap` gives `10.26101581`.)*

---

## Status by Claim

- **Proved (written proof):**
  1. `A1_strict_P12_3` is infeasible on every non-complete graph (non-edge $(i, j)$ forces $(T - J_3)_{iij} = -1 < 0$ on the diagonal of slice $j$; matches Bucket 6 and Stage 39 §2.3).
  2. $\mathcal{C}_{\text{split-3}}$ is NOT closed under $\otimes_{\text{ord}}$: for $M = \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix} \succeq 0$, $R_{ijk} = M_{ij} e_{0,k} \in \mathcal{P}_{12;3}$ and $Q_{abc} = M_{ac} e_{0,b} \in \mathcal{P}_{13;2}$ give $\langle R \otimes_{\text{ord}} Q, x^{\otimes 3}\rangle = (x_{00}-x_{10})(x_{00}-x_{01})(x_{00}-x_{01}-x_{10}+x_{11}) = -2 < 0$ at $x = (0,1,1,0) \in \mathbb{R}_+^4$ (supported on an independent set of $\overline{K}_2^{\boxtimes 2}$).
  3. Any $\otimes_{\text{ord}}$-closed relaxation $\mathcal{R}_3(G) \supseteq \operatorname{cone}\{\mathbf{1}_I^{\otimes 3} : I \in \mathcal{I}(G)\}$ (including $\mathcal{K}_\cap$ and `P12_bool`) yields a **supermultiplicative** value $\phi(G \boxtimes H) \ge \phi(G)\phi(H)$, the opposite inequality of Gate 1 submultiplicativity.
  4. For every $p > 0$ and every $\mathcal{C}_3(G)$-supported 3-tensor $T$ with $T_{iii}=1$, singular-value interlacing onto the diagonal-pair submatrix $M_{ik} = T_{iik}$ gives $\|T_{(12;3)}\|_{S_p}^p \ge \|M\|_{S_p}^p \ge \operatorname{rank}(M) \ge \operatorname{minrk}_{\mathbb{R}}(G)$ (asymptotically $\ge \mathcal{H}_f^{\mathbb{R}}(G) = 3.5 > \vartheta(C_7)$, collapsing into Bucket 23); for $p = 1$, $\|T_\pi\|_{S_1} \ge \operatorname{Tr}(M) = n$.
  5. `Free_3partite_SOS` forces $T_{ijk} \ge 0$ entrywise (plug in $y^{(a)} = e_{i_a}$), collapsing to Bucket 1 ($\bar\chi_f(C_7) = 3.5$).
- **Numerical / computer-assisted (`CLARABEL`):**
  - `A2_zsum_P12_3` matches $\alpha(G)$ on `Kbar_2..4, C5, C7, Cbar7`, and its ordered Kronecker product $T_{C_5} \otimes_{\text{ord}} T_{C_5}$ evaluated on $I_5 = \{(u, 2u \bmod 5)\} \subset C_5^{\boxtimes 2}$ yields `+655.708291 >= 0` (diagonal `+45.000001`, pair cross-terms `+70.697393`, distinct triples `+540.010897`) despite $t^2 |I_5| - |I_5|^3 = -44.999999 < 0$ (excess `+700.708290`, exact soundness failure; recorded in `output.json`).
  - `C1_Kcap` and `P12_bool` values across all 9 Species-2 keys (`output.json`, `gate_result.json`); exact primal-dual match with `C_split3` on all 6 base graphs.
  - `B1_op_I3` base values (`C5=2.0825`, `C7=3.1802`, `Cbar7=2.0802`) and explicit feasibility failure on mixed edge/non-edge triple $((0,0),(1,2),(0,0)) \in \mathcal{I}_3(C_5^{\boxtimes 2})$ (recorded in `output.json`).
- **Killed:** All 7 ordered degree-3 factorization gauge branches tested here fail to produce a valid Vrana dual corner beating $\vartheta(C_7)$.

## Files

- `evaluate.py` — Vectorized `CLARABEL` evaluator for `C1_Kcap` on all 9 Species-2 keys (`-W error` clean, `36.40s`).
- `manifest.json` — Species-2 manifest with Bucket 6/23/27 attestation.
- `gate_result.json` — Exact output from `checks/verify_candidate.py` (`passed: false`, 6 mathematical gate failures).
- `script.py` — Full 7-branch verification suite and counterexample witnesses.
- `output.json` — Machine-readable receipt produced by `script.py`.
- `submission.json` — Standard tournament submission record (`status: "killed"`).
- `README.md` — This summary.
