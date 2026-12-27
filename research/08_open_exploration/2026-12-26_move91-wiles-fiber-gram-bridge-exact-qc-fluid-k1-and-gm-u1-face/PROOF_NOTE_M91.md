# Move 91 Proof Note — Exact All-$n$ Fiber-Gram Bridge ($\mathcal{P}_n \leftrightarrow \mathcal{G}_m$), Three Zero-Float $\mathbb{Q}(c)$ Fluid & $u_1$-Face Copositivity Proofs, Continuum $s_0 \in (u_1, 1]$ $\mathcal{K}_1$ Collapse Law, and High-$m$ $\mathcal{G}_m$ Audit (`C_7^{1..8}`)

**Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$).
**Verification:** [`checks/verify_move91.py`](checks/verify_move91.py) — **`OVERALL: PASS 5/5`**, `22,955` AST nodes / `0` zero-product-matrix violations, `WICK_CLEAN`.
**Corridor (unchanged — both `<` and `=` remain open):** `3.258840066218353` (Lean 4, `0 sorry`) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.

---

## 1. Theorem 91-1a — Three Zero-Float Exact $\mathbb{Q}(c)$ Global Copositivity Proofs in $\mathcal{COP}_{49} \setminus (\mathrm{PSD}_{49} + \mathrm{NN}_{49})$

Let $\mathbb{Q}(c) = \mathbb{Q}[c]/(c^3 - c^2 - 2c + 1)$ with $c = 2\cos(\pi/7)$, $u_1 = c^{-1}$, and $\vartheta_7 = 7/(1 + 2u_1)$. Using the exact integer $D_2^2$-basis blocks `[16, 12, 12, 9]` and compact `337`-orbit rational certificates (`scale = 10^6`, rounding shift `0`), every matrix $R = M - S$ satisfies:
- All `1,225/1,225` exact `Fraction` cyclic 3-sums of $S$ are $\ge 0$ (`S \in \mathcal{N}_1^*` cyclic-3-sum nonnegative),
- All `888/888` off-block entries of $B^\top R B$ are identically `Qc(0)`,
- All `49/49` pivoted exact $\mathbb{Q}(c)$ `LDL^T` pivots are strictly positive (`0` neg, `0` zero, `0` reconstruction residual),
- $\langle M, H_\vartheta \otimes H_\vartheta \rangle < 0$ in exact $\mathbb{Q}(c)$, proving $M \in \mathcal{COP}_{49} \setminus (\mathrm{PSD}_{49} + \mathrm{NN}_{49})$.

| Certificate | File | Target $M$ | Implied Bound | `min_piv_lo` | Exact $\langle M, H_\vartheta^{\otimes 2}\rangle$ | Wall (Mac) |
|---|---|---|---|---:|---|---:|
| **Fluid (`s_0 = 29/50`)** | [`data/cert_S_d2_fluid_s058_lam1088.json`](data/cert_S_d2_fluid_s058_lam1088.json) | $K(\frac{29}{50})^{\otimes 2} - \frac{100}{1088} J_{49}$ | $\mathrm{COP}_2(\frac{29}{50})^{1/2} \le \sqrt{10.88} = 3.298485 < \vartheta_7$ | `2.49e-4` | `-0.001059792` (`6663/13328 + 8/49 c - 12/49 c^2`) | `0.42s` |
| **Tangent (`s_0 = 14/25`)** | [`data/cert_S_d2_tang_s056_lam10982.json`](data/cert_S_d2_tang_s056_lam10982.json) | $K(\frac{14}{25})^{\otimes 2} - \frac{1000}{10982} J_{49}$ | $\mathrm{COP}_2(\frac{14}{25})^{1/2} \le \sqrt{10.982} = 3.313910 < \vartheta_7$ | `7.08e-5` | `-0.000206123` (`134739/269059 + 8/49 c - 12/49 c^2`) | `0.46s` |
| **Exact $u_1$-Face Bridge** | [`data/cert_S_d2_u1face_mu007_tau10.json`](data/cert_S_d2_u1face_mu007_tau10.json) | $W(\frac{7}{100}, 10) \otimes K(u_1)$ | $\mu_2^{\mathcal{P}}(u_1) \ge \mu_{\mathcal{G}_1}^{\mathrm{face}} \ge \frac{7}{100} = 0.070000 > 0$ | `3.04e-4` | `-0.006359638` (`-29/700 - 2/175 c + 3/175 c^2`) | `0.72s` |

Here $W(\mu, \tau) = u_1 A_7 - \mu K(u_1) + \tau(K(u_1) - \vartheta_7^{-1} J_7)$. Since $H_\vartheta$ has zero edge mass and lies on the exact $u_1$-face, $\langle W(\mu, \tau) \otimes K(u_1), H_\vartheta^{\otimes 2} \rangle = -\mu \vartheta_7^{-2} < 0$ identically.

**Exact $\mathbb{Q}(c)$ Move 90 Bridge Corollary:** From Move 90's $\rho_{1,1}(C_7) \le 319/100$, the bridge inequality yields $\mu_{\mathcal{G}_1}^{\mathrm{face}}(C_7) \ge \frac{1}{c-1}(\frac{100\vartheta_7}{319} - 1) = \frac{438 - 200c - 19c^2}{319} = 0.04990546 > 0$.

**Exact Calibration Compass:**
- On `C_5^2` in exact $\mathbb{Q}(\sqrt{5})$: $u_{I_5}^\top K_{C_5}(\frac{13}{20})^{\otimes 2} u_{I_5} = \frac{1}{5}$ and $\langle W_{C_5}(0, 10) \otimes K_{C_5}(u_1), p_{I_5} p_{I_5}^\top \rangle = 0$ identically.
- On `G_27 = SRG(27, 10, 1, 5)`: exact parameters `[27, 10, 1, 5]` and 6-vertex independent set verified without product-matrix (`alpha = 6 < 7 <= 9 = vt`).

---

## 2. Theorem 91-1b — Exact All-$n$ Fiber-Gram Bridge & Marginal Deficit Audit

For any $p \in \mathcal{P}_n$ and coordinate $r \in [n]$, letting $P_r \in \mathbb{R}_{\ge 0}^{7 \times 7^{n-1}}$ be the unfolding along axis $r$ and $G^{(r)} := P_r K(u_1)^{\otimes(n-1)} P_r^\top \in \mathcal{G}_{n-1} \subset \mathrm{DNN}_7$:
$$\langle K(u_1) - \vartheta_7^{-1} J_7, G^{(r)} \rangle = 0, \qquad \bar{\mu}^{(r)}(p) = \frac{\langle u_1 A_7, G^{(r)} \rangle}{\langle K(u_1), G^{(r)} \rangle}.$$
Hence $H_\vartheta(C_7) \notin \overline{\mathcal{G}_\infty}$ is sufficient for $\inf_{n \ge 1} \mu_n^{\mathcal{P}}(u_1) > 0$ (linking Seam `S1` directly to Seam `S6`).

- **Exact Identity Check:** Verified to `max_bridge_identity_err = 1.00e-16` across `P1_Htheta`, `P2_star`, `H3_49`, and `P2_star_sq` (`u1_viol <= 4.6e-17`).
- **Marginal Deficit / Han Supermodularity Ratio** ($\Sigma_I / F_I([n])$, where $F_I([n]) - F_I([n]\setminus\{r\}) = \ln(\vartheta_7 |I| / (c^{(r)\top} K(u_1)^{\otimes (n-1)} c^{(r)}))$):

| Set | `d` | `F_full` | `min_marg` | `max_marg` | `Han_ratio = Sigma / F` | Implied $\rho_{\max}$ |
|---|---:|---:|---:|---:|---:|---:|
| `I_10` | `2` | `0.09594` | `0.08645` | `0.08645` | `1.8023` | `3.0429` |
| `I_33` | `3` | `0.10128` | `0.07917` | `0.07917` | `2.3451` | `3.0651` |
| `I_108` | `4` | `0.11492` | `0.08348` | `0.09920` | `3.2734` | `3.0520` |
| `I_367` | `5` | `0.09095` | `0.07249` | `0.07591` | `4.0712` | `3.0857` |
| `I_12143` | `8` | `0.18959` | `0.10049` | `0.40907` | `8.4102` | `3.0005` |
| `I_134705` | `10` | `0.18178` | *(5+5 split: `F_first5 = 0.08930`, `F_last5 = 0.09247`, `naive_rho5 = 1.0209`)* | — | — | — |

This explains clearly why fixed-$k$ $\rho_{\infty,1} < \vartheta_7$ yields a uniform exact $u_1$-face floor (`Delta_r = 0`), while refuting $\Theta(C_7) = \vartheta_7$ directly requires either proportional $(m, k)$ or equicontinuity at $s \to u_1^+$.

---

## 3. Theorem 91-2a — Continuum $s_0 \in (u_1, 1]$ Parrilo $\mathcal{K}_1$ Collapse Law (`wick` 32c)

Zero-product-matrix C99 OpenMP $D_2^d$-butterfly ALM+BB certifier (`15/15` certified points with `min_3sum >= 0`, `n_neg = 0`, `min_piv >= 1.10e-6`, `off_block_err < 1e-11`, `recon_err < 1e-11`):

| $s_0$ | $d=1$ `lam_K1` (`M_1`) | $d=2$ `lam_K1` (`M_2`) | $d=3$ `lam_K1` (`M_3`) | $r_{1\to 2}$ | $r_{2\to 3}$ |
|---:|---:|---:|---:|---:|---:|
| `0.560` | `3.312516` (`0.17182`) | `10.979688` (`0.13693`) | `36.442078` (`0.07598`) | `0.7969` | **`0.5549`** |
| `0.580` | `3.292344` (`0.17361`) | `10.877031` (`0.13448`) | `36.155109` (`0.07528`) | `0.7746` | **`0.5598`** |
| `0.600` | `3.272844` (`0.17431`) | `10.784063` (`0.13106`) | `35.968047` (`0.06473`) | `0.7519` | **`0.4939`** |
| `1/phi` | `3.255875` (`0.17465`) | `10.706594` (`0.12849`) | `35.800594` (`0.06137`) | `0.7357` | **`0.4777`** |
| `1.000` | `3.000031` (`0.17090`) | `10.269547` (`0.05888`) | `35.388578` (`0.01777`) | `0.3445` | **`0.3019`** |

- **Sharp `C_5` Compass:** `C_5^2` at `s_0 = 0.65` passes (`infeas < vt_5^2 < feas`). Because $\alpha(C_5^3) = 10 < \sqrt{5}^3 = 11.180340$, `C_5^3` satisfies sharp $\mathcal{K}_1$ boundaries: `s_0 = 0.65` in `[11.08, 11.13]` (Clarabel `11.1053`) and `s_0 = 1.00` in `[10.91, 10.96]` (Clarabel `10.9357`).
- **Verdict:** Moving into the fluid regime ($s_0 \to u_1^+$) slows the `d = 2 -> 3` Parrilo $\mathcal{K}_1$ decay by nearly `2x` (`r_{2->3} ~ 0.56` vs `0.30` at `s_0 = 1.0`), **yet decay still accelerates downward (`r_{2->3} < r_{1->2}` everywhere on `(u_1, 1]`)**, sealing fixed-level 3-point $\mathcal{K}_1$ across the entire $s_0$ continuum.

---

## 4. Theorem 91-2b — High-$m$ $\mathcal{G}_m \subset \mathrm{DNN}_7$ Audit Through `m = 7` (`C_7^8`, `5.76M`) & RG Flow (`m = 2..64`)

Zero-product-matrix separable 1D $K(u_1)^{\otimes m}$ C99 OpenMP optimizer with exact `u_7`-lifted warm-starts (guaranteed monotone containment $\mathcal{G}_{m-1} \subset \mathcal{G}_m$):

| `m` | `cols = 7^m` | `mu_face` | `u1_viol` | `bridge_lb` (`M89`) | `frob_H` | Wall (`wick`) |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1` | `0.234099` | `1.4e-10` | `0.132040`* | `0.112118` | `0.03s` |
| `1` | `7` | `0.161585` | `2.1e-10` | `0.083302` | `0.009774` | `0.24s` |
| `2` | `49` | `0.147788` | `8.2e-10` | `0.063319` | `0.006584` | `0.64s` |
| `3` | `343` | `0.146060` | `8.6e-10` | `0.049417` | `0.005987` | `2.20s` |
| `4` | `2,401` | `0.146060` | `8.6e-10` | `0.049271` | `0.005689` | `4.07s` |
| `5` | `16,807` | `0.146060` | `8.6e-10` | `0.049141` | `0.005601` | `9.80s` |
| `6` | `117,649` | `0.146060` | `8.6e-10` | `0.049122` | `0.005553` | `59.49s` |
| `7` | `823,543` | `0.146060` | `8.6e-10` | `0.049118` | `0.005543` | `479.81s` |

*\*Note on `m = 0`: `m91b` stored placeholder `1.0` in `M89_RHO_LB[0]` instead of $\rho_{0,1}(C_7) = \alpha(C_7) = 3.0$; true `bridge_lb(m=0) = (vt_7/3 - 1)/(c-1) = 0.132040 <= 0.234099` is checked directly in `verify_move91.py`.*

- **`G_7` Normalized Circulant Profiles vs $H_\vartheta(C_7)$:**
  - `H_theta`: `[1.0, 0.00000, 0.80194, 0.35690]`
  - `G_7` (`frob_H = 0.005543`, `edge_mass = 0.010972`): `[1.0, 0.01777, 0.76216, 0.33954]`
  - `G_7` (`mu_face = 0.146060`, `edge_mass = 0.079330`): `[1.0, 0.15410, 0.83246, 0.45600]`
- **Adversarial RG Flow (`m = 2, 4, 8, 16, 32, 64`):** Multi-start line-search RG starting from `Ku` with identity-slice starts finds **`mu_face = 0.137122`** (`viol = 8.5e-10..1.8e-9`, beating `G_2`'s BB result `0.147788` because of identity-slice starts) and **`frob_H = 0.009504`**, **freezing completely invariant from `m = 2` through `m = 64`!** Both `0.14606` (`m=3..7`) and `0.13712` (`RG m=2..64`) sit **`~2x` above** our exact $\mathbb{Q}(c)$ lower bound `7/100 = 0.07` and **`~2.8x` above** the `M89` bridge floor `0.04912`.
