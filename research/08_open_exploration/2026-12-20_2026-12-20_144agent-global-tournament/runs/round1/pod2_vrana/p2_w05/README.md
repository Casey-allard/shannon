# p2_w05 — Signed Asymmetric 1D MPS Tensor-Network Contraction Corner

**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest Buckets:** Bucket 14 (`exp106`), Bucket 24 (`exp125`), Bucket 16 (`exp107` / Bukh–Cox fractional Haemers floor)

## 1. Which Closed Assumptions Were Broken
- **Bucket 14 (`exp106`):** Replaced the symmetric single-parameter clique-only 3-tensor $T_G^{(3)}(c)$ ($T_{iii}=1$, $T_{i,i,i\pm 1}=c$, $0$ off-clique) with an asymmetric open-boundary (OBC) 1D MPS tensor $\mathcal{T}_G^{(3,\text{OBC})}(i,j,k) = \langle \ell | M_G(i,j) M_G(j,k) | r \rangle$ permitting distinct signed $(c_{01}, c_{10}, c_{\text{back}}, c_{\text{tri}}, c_{p3})$, $P_3$ support, oriented cycle edges, and non-commuting $D=2$ bond matrices $(A_0, A_1)$.
- **Bucket 24 (`exp125`):** Replaced fixed scalar $\{=,\sim,/\}$ 3-tensor functors (forced binary $\{0,1\}$ by idempotence) with the infimum over the Kronecker-closed family of $D$-bond signed MPS representations ($M_{G\boxtimes H} = M_G \otimes M_H$), permitting arbitrary signed real/complex edge weights.

This genuinely improves on Bucket 14's $7.000000$: on $C_7$, the signed-backtrack OBC 3-tensor drops mode-2 flattening rank from `7` to `5` and $F_{(1/3,1/3,1/3)}$ from `7.000000` to $245^{1/3} = 6.257325$ (and exact 2-step diagonal cancellation $\operatorname{Tr}(M_{C_7}^2)/2 = 0$ is achieved by $A_0 = I_2, A_1 = \frac{1}{\sqrt{2}}\begin{pmatrix}0 & -1 \\ 1 & 0\end{pmatrix}$).

## 2. What Is Proved (Written Proof, Verified Numerically)
1. **Validity on independent sets:** For any graph $G$, any bond dimension $D$, any $\ell, r \in \mathbb{F}^D$, and any $M_G : V \times V \to \mathbb{F}^{D\times D}$ with $M_G(i,j)=0$ on non-edges and $\mathcal{T}_G^{(L)}(i,\dots,i)=1$, every independent set $I$ yields $\mathcal{T}_G^{(L)}|_{I^L} = \langle |I| \rangle$.
2. **Exact Haemers Submatrix Floor (Kills All Flattening & Middle-Cut Ranks):**
   - For every mode $m \in \{1,\dots,L\}$ of $\mathcal{T}_G^{(L)}$ (OBC or PBC), restricting the complementary indices to $(j,\dots,j)$ yields an $n\times n$ matrix $H^{(m)}_{i,j}$ with $H^{(m)}_{i,i}=1$ and $H^{(m)}_{i,j}=0$ on non-edges ($i$ is adjacent to a $j$ in the 1D chain). Hence $\operatorname{rk}((\mathcal{T}_G^{(L)})_{(m)}) \ge \operatorname{minrk}_{\mathbb{F}}(G) \ge \mathcal{H}_f^{\mathbb{F}}(G)$.
   - For the 3-step OBC 4-tensor middle cut $F_{12|34}$, restricting to rows $(i,i)$ and columns $(k,k)$ yields $S_{i,k} = \mathcal{T}_G^{(4)}(i,i,k,k)$, which is also a Haemers matrix of $G$.
   - By Bukh–Cox multiplicativity of fractional Haemers rank (Bucket 16), $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 = 3.5 > \vartheta(C_7) = 3.3176672073940954$ in every characteristic.
3. **Distance-2 Copositivity Obstruction on $C_7$:** Every size-3 independent set of $C_7$ contains exactly 2 distance-2 pairs (7 sets checked exhaustively). For $B = t I + c A + d (A^2 - 2I)$, $1_I^T B 1_I = 3t + 4d \ge 9$ forces $t \ge 3 - \frac{4}{3}d$; the diagonal-cancelling $M_G^2$ gives $d = -0.5 < 0$, weakening the independent-set bound rather than strengthening it.

## 3. What Is Numerical Only
Support-projected Kempf–Ness iterations in `GL(r_1) x GL(r_2) x GL(r_3)` on $C_7$ show that the CVZ quantum functional $F_{(1/3,1/3,1/3)}(\mathcal{T}_G^{(3)})$ collapses to $(\operatorname{rk}_1 \operatorname{rk}_2 \operatorname{rk}_3)^{1/3}$ on every tested instance (this is numerical evidence, not a proof that no exceptional signed tensor exists with $F_\theta < \prod_m \operatorname{rk}_m^{\theta_m}$):
- 100 random signed circulant OBC 3-tensors on $C_7$: `max_gap = 0.0`, `min_F_kn = 7.000000`, `min_ranks = [7, 7, 7]`.
- 15 random non-circulant vertex-dependent $D=2$ signed MPS on $C_7$ (200 iters): `max_gap = 1.369e-12`, `max_dev = 2.942e-07`, `min_ranks = [7, 7, 7]`.
- Oriented reflection-breaking $C_7$ tensors: `c0pm=-0.5` gives `rk=[7,6,7]`, `F_kn=6.649400` (`gap=0.0`); `c00p=1, c00m=-1` and `mixed_signed` give `rk=[7,7,7]`, `F_kn=7.000000` (`gap=0.0`).
- 3-step OBC 4-tensor middle-cut $F_{12|34}$: `C5` rank `10` (diag `S` rank `5`), `C7` rank `14` (diag `S` rank `7`), `Cbar7` rank `14` (diag `S` rank `7`), all with `diag_submatrix_is_haemers = true`.

## 4. Vrana 7-Graph Table (Optimal Single-Parameter Signed-Backtrack OBC 3-Tensor)
| Graph | $n$ | $c_{\text{opt}}$ | Mode-2 rank | Mode ranks | $F_{(1/3,1/3,1/3)}$ |
|---|---|---|---|---|---|
| `K2` | 2 | `1.000000` | `1` | `[2, 1, 2]` | `1.587401` |
| `P6` | 6 | `0.554958` | `5` | `[6, 5, 6]` | `5.646216` |
| `C5` | 5 | `0.618034` | `3` | `[5, 3, 5]` | `4.217163` |
| `C7` | 7 | `0.554958` | `5` | `[7, 5, 7]` | `6.257325` |
| `Cbar7` | 7 | `0.445042` | `5` | `[7, 5, 7]` | `6.257325` |
| `C9` | 9 | `0.532089` | `7` | `[9, 7, 9]` | `8.276773` |
| `Pet` | 10 | `-1.000000` | `5` | `[10, 5, 10]` | `7.937005` |

## 5. What Was Killed & Gate Result
1. **$D=2$ diagonal-cancelling 2-step trace $\operatorname{Tr}(M_G^2)/2$:** Achieves exact diagonal `0.0` on $C_5, C_7, C_9$, but **invalid** ($\operatorname{Tr}(M_{C_5}^2)/2 = 0 < 2$, $\operatorname{Tr}(M_{C_7}^2)/2 = 0 < 3$, $\operatorname{Tr}(M_{\overline{C_7}}^2)/2 = -7 < 2$; complement product $0$).
2. **Signed asymmetric OBC 3-tensor mode-2 corner (`evaluate.py` + `verify_candidate.py`, runtime `0.786s`):**
   - `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0` — **PASS**
   - `C5_sq=9.0 <= 3*3`, `C7_sq=25.0 <= 5*5`, `C7_x_Cbar7=25.0 <= 5*5` — **PASS**
   - `C5=3.0 >= sqrt(5)` — **PASS**
   - `Cbar7=5.0 > 2.109916264174742` — **PASS**
   - `C7 * Cbar7 = 25.0 >= 7` — **PASS**
   - `gate3.C7_below_vartheta`: **`5.0 < 3.3176672073940958` — FAIL (`margin = -1.6823327926059042`)**

## 6. Files
- `script.py` — full analysis generating `output.json`
- `evaluate.py` — Species-2 evaluator for `verify_candidate.py`
- `manifest.json` — candidate manifest with Buckets 14/24/16 attestation
- `output.json` — structured numerical results
- `gate_result.json` — verbatim output of `checks/verify_candidate.py`
- `submission.json` — tournament submission record (`status: "killed"`)
