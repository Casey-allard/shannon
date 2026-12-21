# `p1_qi_w2` — Sandwiched, Petz, and Belavkin–Staszewski Rényi Divergences over Asymmetric / Non-Self-Dual Cones

**Pod:** `pod1_transplant` / **Subteam:** `quantum_information`  
**Verdict:** `refuted` (`is_candidate = false`, `gate_passed = false`)  
**Closest Buckets:** **3** (Rényi-$\alpha \ge \vartheta$), **10** (non-self-dual matrix cones), plus **1** ($\bar{\chi}_f$ packing) and **24** (cone-Bessel).

## Summary

We transplanted all three quantum Rényi divergence families—**Petz** $D_\alpha^{\mathrm{Petz}}$, **Sandwiched** $\tilde{D}_\alpha$, and **Belavkin–Staszewski (geometric)** $\widehat{D}_\alpha$—from the self-dual $\mathcal{PSD}$ cone to genuinely asymmetric / non-self-dual cones:
1. $(\mathcal{DNN}, \mathcal{DNN}^*)$ where $\mathcal{DNN}^* = \mathcal{PSD} + \mathbb{R}_+$,
2. $(\mathcal{CP}, \mathcal{COP})$ via Parrilo's $\mathcal{K}^{(1)} \subset \mathcal{COP}$ (certified to strictly separate the Horn matrix $H_5$ from $\mathcal{K}^{(0)} = \mathcal{DNN}^*$),
3. $\mathcal{FW}_2^*$ (all $2\times 2$ principal minors $\ge 0$: strictly non-self-dual **and** Kronecker-closed), replacing $\mathcal{PSD}_{2d}$ in Watrous's fidelity SDP ($\tilde{D}_{1/2}$) and the Schur-complement SDP ($\widehat{D}_2$),
4. $\ell_p$ Lorentz cones $\mathcal{L}_{d,p}$ with dual order $\mathcal{L}_{d,q}$ ($p \in \{1.5, 2.0, 3.0\}$).

Across all 11 graphs (`Kbar_2`, `Kbar_3`, `Kbar_4`, `K_2`, `P_6`, `C5`, `C7`, `Cbar7`, `C5_sq`, `C7_sq`, `C7_x_Cbar7`), **no variant passes Gates 1–3 simultaneously**: breaking Bucket 3 and Bucket 10 pushes the value strictly below $\vartheta(G)$ at the cost of violating Gate 1 (validity or submultiplicativity), Gate 2 ($C_5 \ge \sqrt{5}$), and Gate 3 ($\overline{C_7} > 2.109916264174742$ and $C_7 \overline{C_7} \ge 7$).

## Key Table (`C5`, `C7`, `Cbar7`, Products, Gates)

| Family | Cone | `C5` | `C7` | `Cbar7` | `C5_sq` | `C7_sq` | `C7_x_Cbar7` | G1 | G2 | G3 (`C7` / `Cb7`) | Duality |
|---|---|---:|---:|---:|---:|---:|---:|:---:|:---:|:---:|:---:|
| `PSD_Sand0.5` ($=\vartheta$, B3 baseline) | $\mathcal{PSD}$ | `2.2361` | `3.3177` | `2.1099` | `5.000` | `11.007` | `7.000` | PASS | PASS | FAIL / FAIL | PASS |
| `PSD_BS_all` (fixed umbrella) | $\mathcal{PSD}$ | `2.9591` | `4.7886` | `2.9383` | `8.756` | `22.930` | `14.070` | PASS | PASS | FAIL / PASS | PASS |
| `Diag_DNN` ($=\bar{\chi}_f$, $\sigma=J/n$) | $\mathcal{DNN}$ | `2.5000` | `3.5000` | `2.3333` | `6.250` | `12.250` | `8.167` | PASS | PASS | FAIL / PASS | PASS |
| `Diag_PSD` ($\sigma=I/n$) | $\mathcal{PSD}$ | `2.5000` | `3.5000` | `2.3333` | `6.250` | `12.250` | `8.167` | PASS | PASS | FAIL / PASS | PASS |
| **`Diag_PSD` ($\sigma=J/n$)** | $\mathcal{PSD}$ | **`2.1425`** | **`3.2234`** | **`2.0587`** | $\ge 5.000^*$ | $\ge 10.000^*$ | $\ge 7.000^*$ | **FAIL** | **FAIL** | PASS / **FAIL** | **FAIL** (`6.636`) |
| **`Diag_DNN*` ($\sigma=J/n$)** | $\mathcal{DNN}^*$ | **`2.0000`** | **`3.0000`** | **`2.0000`** | $\ge 5.000^*$ | $\ge 10.000^*$ | $\ge 7.000^*$ | **FAIL** | **FAIL** | PASS / **FAIL** | **FAIL** (`6.000`) |
| **`Parrilo_K1_COP`** | $\mathcal{K}^{(1)} \subset \mathcal{COP}$ | **`2.0000`** | **`3.0000`** | **`2.0000`** | $\ge 5.000^*$ | $\ge 10.000^*$ | $\ge 7.000^*$ | **FAIL** | **FAIL** | PASS / **FAIL** | **FAIL** (`6.000`) |
| **`FW2*_Sand_1/2` (Watrous)** | $\mathcal{FW}_2^*$ | **`1.2361`** | **`1.2594`** | **`1.2571`** | `1.528` | `1.586` | `1.583` | **FAIL** (`Kbar_2=1.0`) | **FAIL** | PASS / **FAIL** | **FAIL** (`1.583`) |
| **`FW2*_BS_2` (Schur)** | $\mathcal{FW}_2^*$ | **`1.5101`** | **`1.6713`** | **`1.5067`** | `2.280` | `2.793` | `2.518` | **FAIL** (`Kbar_2=1.0`) | **FAIL** | PASS / **FAIL** | **FAIL** (`2.518`) |
| `FW2*_GlobalLovasz` | $\mathcal{FW}_2^*$ | `3.0000` | `5.0000` | `3.0000` | `9.000` | `25.000` | `15.000` | PASS | PASS | FAIL / PASS | PASS |

$^*$ Exact certified lower bound $\alpha(G) \le F(G)$, which already strictly proves Gate 1 submultiplicativity failure ($5 > 2.1425^2 = 4.590$, $7 > 3.2234 \cdot 2.0587 = 6.636$, $10 > 3^2 = 9$).

## What Is Proved vs. Numerical vs. Killed

### Proved (written proof)
1. **$\mathcal{DNN}$ diagonal-state collapse to $\bar{\chi}_f(G)$:** If $M_x \in \mathcal{DNN}_n$ and $I_n - \sum_{x \in I} M_x \in \mathcal{DNN}_n$ for every maximal independent set $I$, then for every $i \neq j$ both $(M_x)_{ij} \ge 0$ and $\sum_{x \in I} (M_x)_{ij} \le 0$ hold, forcing every off-diagonal entry of $M_x$ to vanish. Hence $\Theta_{\mathcal{DNN}}^{\mathbb{M}}(G) = \bar{\chi}_f(G)$ identically (`C7 = 3.5`, fails Gate 3).
2. **Maximally mixed reference state $\sigma = I_n/n$ collapse:** Since $\langle M_x, I_n/n \rangle = \operatorname{Tr}(M_x)/n$ depends only on the diagonal of $M_x$, all three cones ($\mathcal{PSD}, \mathcal{DNN}, \mathcal{DNN}^*$) collapse identically to $\bar{\chi}_f(G)$.
3. **$\mathcal{DNN}^* / \mathcal{COP}$ diagonal-state lower bound $\ge \alpha(G)$:** Since $e_x e_x^T \in \mathcal{CP}_n \subseteq \mathcal{DNN}_n$ and $J_n/n \in \mathcal{CP}_n \subseteq \mathcal{DNN}_n$, dual pairing with $I_n - \sum_{x \in I} M_x \in \mathcal{DNN}_n^* \subseteq \mathcal{COP}_n$ is always $\ge 0$, proving $\Theta_{\mathcal{DNN}^*}^{\mathbb{M}}(G) \ge \alpha(G)$ for all $G$. Any larger state family containing $\{e_x e_x^T\}$ can only lower the value further ($\le \alpha(G)$ on $C_5, C_7, \overline{C_7}$).
4. **$\mathcal{FW}_2^*$ Kronecker closure & non-self-duality:** If $A, B \in \mathcal{FW}_2^*$ ($|A_{ij}|^2 \le A_{ii} A_{jj}$, $|B_{kl}|^2 \le B_{kk} B_{ll}$), then $|(A\otimes B)_{(i,k),(j,l)}|^2 \le (A\otimes B)_{(i,k),(i,k)}(A\otimes B)_{(j,l),(j,l)}$, so $\mathcal{FW}_2^*$ is closed under $\otimes$. Strict non-self-duality ($\mathcal{FW}_2 \subsetneq \mathcal{PSD} \subsetneq \mathcal{FW}_2^*$) is witnessed by $W$ with $W_{ii}=1, W_{ij}=-0.8$ ($3\times 3$, all $2\times 2$ minors $= 0.36 > 0$, $\lambda_{\min}(W) = -0.6 < 0$).
5. **Exact closed-form reduction of $\mathcal{FW}_2^*$ conic $\tilde{D}_{1/2}$ and $\widehat{D}_2$:** For pure unit states $\rho_x = u_x u_x^T$ and diagonal $\sigma = \operatorname{diag}(q)$,
   - $\exp(\tilde{D}_{1/2}^{\mathcal{FW}_2^*}) = \big(\max_{q \in \Delta_d} \min_x \sum_i |u_{xi}| \sqrt{q_i}\big)^{-2}$,
   - $\exp(\widehat{D}_2^{\mathcal{FW}_2^*}) = \min_{q \in \Delta_d} \max_{x,j} (u_{xj}^2 / q_j)$ (using $\sum_i u_{xi}^2 = 1$).

### Numerical (`output.json`, runtime `9.07s`, zero warnings under `-W error`)
- **Bucket 3 reproduced:** `PSD_Sand0.5 = PSD_Petz0 = vartheta(G)` across all 11 graphs; `PSD_Petz0.5` (`2.8346, 4.3597, 2.7549`), `PSD_Sand1.5` (`2.9383, 4.6941, 2.9072`), and `PSD_Petz2 = PSD_SandInf = PSD_BS_all` (`2.9591, 4.7886, 2.9383`) lie strictly above $\vartheta$.
- **Horn $H_5$ separation verified:** $\min\{t : H_5 + tI \in \mathcal{K}^{(0)}\} = 0.23606798$ ($\sqrt{5}-2 = 0.23606798$) vs $\min\{t : H_5 + tI \in \mathcal{K}^{(1)}\} = 4.21\times 10^{-8}$.
- **Explicit product-POVM violations** ($\lambda_{\max}(\sum_{(x,y)\in I} M_x \otimes M_y) \le 1$ required):
  - `Diag_PSD`: `C5_sq` ($I_5$) = **`1.111330 > 1`**, `C7_x_Cbar7` ($I_7$) = **`1.065013 > 1`**.
  - `Diag_DNN*`: `C5_sq` ($I_5$) = **`1.249997` ($=5/4 > 1$)**, `C7_x_Cbar7` ($I_7$) = **`1.166664` ($=7/6 > 1$)**.
- **Full $2d\times 2d$ SDP cross-check of $\mathcal{FW}_2^*$ closed forms:** max discrepancy `4.42e-5` (`sand_half` on `Kbar_3`), `2.14e-8` (`bs_2` on `Kbar_2`), `< 4.2e-8` elsewhere.
- **Non-self-dual $\ell_p$ Lorentz cones ($p = 1.5, 3.0$):** fail Gate 1 validity on `Kbar_2` (`1.6300`, `1.7937 < 2`) and `Kbar_3` (`1.6577..2.0005 < 3`).

### Killed / Refuted
All 5 non-$\vartheta$ asymmetric/non-self-dual cone Rényi transplants are killed:
- `Diag_DNN` / `sigma=I/n`: collapse to $\bar{\chi}_f$ (Bucket 1; fails Gate 3).
- `Diag_PSD` ($\sigma=J/n$): breaks Bucket 3, killed by Gates 1, 2, 3, complement duality, and explicit product-POVM violations.
- `Diag_DNN*` ($\sigma=J/n$) & `Parrilo_K1_COP`: break Buckets 3 & 10, collapse to $\alpha(G)$ (`2, 3, 2`), killed by Gates 1, 2, 3, complement duality, and explicit product-POVM violations.
- `FW2*_Sand_1/2` & `FW2*_BS_2`: break Buckets 3 & 10 while remaining Kronecker-closed, killed by Gate 1 (`Kbar_2 = 1.0 < 2`) and Gate 2.
- `FW2*_GlobalLovasz`: weaker than $\vartheta$ (`C7 = 5.0`), fails Gate 3.
- `L_{d,p}` / `L_{d,q}` ($p \neq 2$): killed by Gate 1 on `Kbar_2` and `Kbar_3`.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
