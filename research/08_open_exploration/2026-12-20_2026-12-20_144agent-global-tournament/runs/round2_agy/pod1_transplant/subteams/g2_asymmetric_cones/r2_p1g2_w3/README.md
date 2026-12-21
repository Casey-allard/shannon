# `r2_p1g2_w3` — Non-Hilbert Matrix-Ordering Cones Separating $E$ vs $\overline{E}$

**Pod / Subteam:** `pod1_transplant` / `g2_asymmetric_cones`  
**Verdict:** `refuted` (`is_candidate: false`, `gate_passed: false`)  
**Exclusions respected:** Buckets 1–37 + 3 Round-2 exclusions; explicitly avoided Bucket 29 (CB / Paulsen / Haagerup / Kosaki) and Bucket 32 (Vinberg / $V(m,r)$ / $K_{\exp}$ / octonions).  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py` writes `output.json` (zero warnings, dual-solver `CLARABEL` vs `SCS` max diff `2.147e-09`).

---

## 1. Proved (Written Proof)

### No-Go Theorem (Sub-PSD Cones vs `ComplementDuality`)
For any matrix cone family $\mathcal{K}_n \subseteq \mathcal{S}_+^n$ (equivalently dual cone $\mathcal{K}_n^* \supseteq \mathcal{S}_+^n$), the primal/dual Lovász-type functional satisfies $\phi_{\mathcal{K}}(G) \le \vartheta(G)$ for every graph $G$. Because $\vartheta(C_7)\,\vartheta(\overline{C_7}) = 7$ exactly,
$$\phi_{\mathcal{K}}(C_7) < \vartheta(C_7) \implies \phi_{\mathcal{K}}(C_7)\,\phi_{\mathcal{K}}(\overline{C_7}) < \vartheta(C_7)\,\vartheta(\overline{C_7}) = 7.$$
Hence **no** cone $\mathcal{K}_n \subseteq \mathcal{S}_+^n$ (or dual $\mathcal{K}_n^* \supseteq \mathcal{S}_+^n$) can pass Gate v8. Any eligible non-self-dual cone **must be incomparable with $\mathcal{S}_+^n$** (neither $\mathcal{K} \subseteq \mathcal{S}_+^n$ nor $\mathcal{S}_+^n \subseteq \mathcal{K}$).

### Exact Additional Algebraic Proofs
- **Complex-sector $\mathcal{CP}_\alpha^{\mathrm{RLT}}$ collapse:** Because $X_{\mathrm{th}}(G) \in \mathcal{DNN}_n$ on $C_5, C_7, \overline{C_7}$, setting $(R, T, W) = (X_{\mathrm{th}}, 0, 0)$ is feasible for every $\tau = \tan\alpha \ge 0$, forcing $\phi \ge \vartheta'(G) = \vartheta(G)$.
- **Dual Stieltjes cone:** $\mathcal{S}_{\mathrm{St}}^* = \mathcal{S}_+^n + \mathcal{N}_n = \mathcal{SPN}_n$ identically (reduces to Bucket 10 $\vartheta'$).
- **Factor-width $\mathcal{FW}_k$:** Every $k\times k$ PSD block satisfies $\langle J, B\rangle \le k\operatorname{Tr}(B)$, capping $\vartheta_{\mathcal{FW}_k}(G) \le k$ for all $G$ (and giving $\alpha(G)$ whenever $\alpha(G) \le k$).
- **Odd-walk copositive cut $M_7(3)$:** For every homomorphism $f : C_7 \to G$ with multiplicity vector $w_v = |f^{-1}(v)|$, $w^T X w \le 3\,w^T\operatorname{diag}(X)$ holds on all of $\mathcal{CP}_n$ with $X_{uv}=0$ on $E(G)$ (since $|f^{-1}(I)| \le \alpha(C_7)=3$).

---

## 2. Exact Closed Forms (Verified to Machine Precision in `output.json`)

1. **$S_{+,4}(C_7) = S_{+,4}+J(C_7) = 1 + \sqrt{5} = 3.2360679775$** (exact at $b=2$; `min_4x4_minor_eig = -7.702e-16`, `p4_minor_min_eig = +3.990e-16`, `k2_2k1_minor_min_eig = -3.214e-16`, `row_sum = 0.236068 > 0`, `full_7x7_min_eig = -0.367807`).
2. **$S_{+,3}+J(C_n) = 5 - n + \sqrt{2n^2 - 14n + 25}$** for odd $n \ge 5$ (tight on $P_3$ minor + $\mathbf{1}^T Z \mathbf{1} = 0$):
   - $C_5: \sqrt{5} = 2.236068$ (`min_3x3_eig = +4.36e-18`)
   - $C_7: 3.000000$ (`min_3x3_eig = -1.11e-16`)
   - $C_9: -4 + \sqrt{61} = 3.810250$ (`min_3x3_eig = -9.87e-16`)
   - $C_{11}: -6 + \sqrt{113} = 4.630146$ (`min_3x3_eig = -4.67e-27`)
   - $C_{13}: -8 + \sqrt{181} = 5.453624$ (`min_3x3_eig = -8.83e-16`)
3. **$S_{+,4}+J(C_9) = 9/\sqrt{5} = 4.0249223595$** (`min_4x4_minor_eig = -7.088e-16`, `row_sum = 0`).
4. **Primal $S_{+,3} \cap \mathcal{N}_n(G) = 1 + \overline{d}(G)/\sqrt{2}$** for every $\overline{d}$-regular graph containing an induced $P_3$ in $\overline{G}$ (verified across all 13 regular graphs in the 21-graph suite, e.g., $C_5, \overline{C_7}, \overline{C_9}: 1+\sqrt{2} = 2.414214$; $C_7: 1+2\sqrt{2} = 3.828427$; $C_9, \mathrm{Pet}: 1+3\sqrt{2} = 5.242641$; $\overline{\mathrm{Pet}}: 1+3/\sqrt{2} = 3.121320$; $C_{13}: 1+5\sqrt{2} = 8.071068$; $\mathrm{Paley}(17): 1+4\sqrt{2} = 6.656854$).

---

## 3. Numerical Results Across All 21 Graphs (`CLARABEL`, verified vs `SCS`)

| Graph | `S_{+,3}` | `S_{+,3}+J` | `S_{+,4}+J` | `S_{+,3}∩N∩M_7` | `Parrilo K_1` |
|---|---:|---:|---:|---:|---:|
| `K_2` | 1.000000 | 1.000000 | — | 1.000000 | 1.000000 |
| `Kbar_2` | 2.000000 | 2.000000 | — | 2.000000 | 2.000000 |
| `Kbar_3` | 3.000000 | 3.000000 | — | 3.000000 | 3.000000 |
| `Kbar_4` | 3.000000 | 4.000000 | 4.000000 | — | — |
| `P3` | 2.000000 | 2.000000 | — | 2.000000 | 2.000000 |
| `C4` | 2.000000 | 2.000000 | — | 2.000000 | 2.000000 |
| `P6` | 3.000000 | 3.000000 | 3.000000 | **3.427002** | 3.000000 |
| `C9` | 3.000000 | **3.810250** | **4.024922** | — | — |
| `Cbar9` | 2.064178 | 2.064178 | 2.064178 | — | — |
| `C13` | 3.000000 | **5.453624** | — | — | — |
| `Pet` | 3.000000 | **3.309943** | — | — | — |
| `Petbar` | 2.236068 | 2.236068 | — | — | — |
| `C5` | 2.236068 | 2.236068 | 2.236068 | **2.111111** | 2.000000 |
| `C7` | 3.000000 | 3.000000 | **3.236068** | 3.000000 | 3.000000 |
| `Cbar7` | 2.109916 | 2.109916 | 2.109916 | **2.250000** | 2.000000 |
| `C5_sq` | 3.000000 | **3.873685** | — | — | — |
| `C7_sq` | 3.000000 | **7.451613** | — | — | — |
| `C9_sq` | 3.000000 | **12.250695** | — | — | — |
| `C7_x_Cbar7` | 3.000000 | **4.610278** | — | — | — |
| `Cbar7_sqcup_K1` | 3.000000 | 3.000000 | 3.109916 | — | — |
| `Paley17` | 3.000000 | **3.000000** | — | — | — |

- `S_{+,5}(C_7) = 3.3176672073` (diff from $\vartheta(C_7)$: `-6.80e-11` — full collapse by $k=5$).
- `S_{+,4} ∩ N_n ∩ M_7(3)`: `C5 = 2.111111`, `C7 = 3.000000`, `Cbar7 = 2.236068` ($\sqrt{5}$).
- `S_{+,3} ∩ COP_{0,1}`: `Kbar_4 = 4.0`, `P6 = 3.0`, `C5 = 2.236068`, `C7 = 3.0`, `Cbar7 = 2.109916`.
- Dual-solver `CLARABEL` vs `SCS` max absolute difference across 6 circulants: `2.147e-09`.

---

## 4. Killed (Exact Failure Audit)

- **`S_{+,3}`:** **22 failures** (`C_7=3 < 3.258840`, `Kbar_4=3 < 4`, `C_7·Cbar_7=6.329749 < 7`, `C_9=3 < sqrt(18)`, `C_9_sq=3 < 18`, `C_13=3 < sqrt(39)`, `Pet=3 < 4`, `Paley(17)=3 < sqrt(17)`, `Cbar_7 ⊔ K_1`: `c·vartheta(C_7)=1.105889 > 1`, plus floating-point ties).
- **`S_{+,3}+J`:** **15 failures** (fixes `Kbar_4=4`, but fails `C_7=3 < 3.258840`, `C_5_sq=3.873685 < 5`, `C_7_sq=7.451613 < 10`, `C_7×Cbar_7=4.610278 < 7`, `C_9=3.810250 < sqrt(18)`, `C_9_sq=12.250695 < 18`, `C_13=5.453624 < sqrt(39)`, `Pet=3.309943 < 4`, `C_7·Cbar_7=6.329749 < 7`, `C_9·Cbar_9=7.865033 < 9`, `Pet·Petbar=7.401257 < 10`, `Cbar_7 ≤ vartheta(Cbar_7)`, `Paley(17)=3 < sqrt(17)`, `Cbar_7 ⊔ K_1`: `c·vartheta(C_7)=1.105889 > 1`).
- **`S_{+,4}+J`:** `C_7 = 1 + sqrt(5) = 3.236068 < 3.258840`, `C_9 = 9/sqrt(5) = 4.024922 < sqrt(18)`, `Cbar_7 = 2.109916 = vartheta(Cbar_7)`, `C_7·Cbar_7 = 6.827832 < 7`.
- **`S_{+,5}`:** Already collapses to $\vartheta(C_7) = 3.317667$ on $C_7$.
- **Primal incomparable `S_{+,k} ∩ N_n ∩ M_7(3)` ($k=3,4$):** Breaks the sub-PSD barrier (`C_7 = 3 < vartheta(C_7)`, `Cbar_7 = 2.25` / $\sqrt{5} > \vartheta(\overline{C_7})$), but fails `C_5 >= sqrt(5)` (`2.111111 = 19/9`), `P_6 <= 3` (`3.427002` at $k=3$), and `C_7·Cbar_7 >= 7` (`6.75` / `6.708204 < 7`).
- **`SPN_3 = COP_3` & Parrilo `K_n^{(1)}`:** Collapse to $\alpha$ (`2, 3, 2`) on `C_5, C_7, Cbar_7` (fail Gate 2).
- **`DNN(C_pair)` & `sector-CP_alpha^{RLT}`:** Collapse to $\vartheta$ on `C_5, C_7, Cbar_7`.
- **`S_{+,3}` on $G$-triangles only:** Collapses to `2.000000` on every graph with a non-edge.
- **`K_{Had, 1/2}`:** Uniform circulant strictly below $\alpha$ (`1.763932` on $C_5$, `2.540958` on $C_7$); general search hits $\alpha$ (`2, 3, 2`).
