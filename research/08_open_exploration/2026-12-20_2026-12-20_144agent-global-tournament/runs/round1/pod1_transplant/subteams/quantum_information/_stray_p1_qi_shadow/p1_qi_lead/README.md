# `p1_qi_lead` — `quantum_information` Subteam Synthesis & Audit

**Pod:** `pod1_transplant` / **Subteam:** `quantum_information`  
**Workers synthesized:** `p1_qi_w1`, `p1_qi_w2`, `p1_qi_w3`  
**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false` — zero viable Species 1 or Species 2 candidates pass Gates 1–3; `checks/verify_candidate.py` was not invoked on any killed functional).  
**Reproduction:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
Writes [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/quantum_information/p1_qi_lead/output.json) in ~12.3 s (zero warnings, exit 0).

---

## 1. Executive Synthesis & Worker Schema Audit

All three workers (`p1_qi_w1`, `p1_qi_w2`, `p1_qi_w3`) submitted all four required files (`submission.json`, `script.py`, `output.json`, `README.md`), matching `SUBMISSION_TEMPLATE.json` with zero missing/extra keys, valid statuses (`refuted`, `refuted`, `killed`), and `is_candidate: false, gate_passed: false`.

Across ~27 distinct functional variants spanning non-signaling/Bell-local cones (`w1`), asymmetric/non-self-dual Rényi divergences (`w2`), and Werner–Holevo/magic/Wigner/swap-PT/DD resource monotones (`w3`), **every single variant** either collapses to $\bar{\chi}_f(G)$, $\vartheta(G)$, or $\ge \vartheta(C_7)$, or breaks Gate 1 (validity on $\overline{K}_m$ or strong-product submultiplicativity), Gate 2 ($C_5 \ge \sqrt{5}$), the certified Lean 4 lower bound ($\Theta(C_7) \ge 3.258840066218353$), and/or Complement Duality ($C_7 \overline{C_7} \ge 7$).

---

## 2. Lead Audit Catches (5 Discrepancies / Bugs Resolved)

1. **`p1_qi_w2` `Petz_0.5` & `Sand_1.5` convergence stall on $C_7$ (`numerical` + exact SDP):**
   $C_7$'s optimal Lovász umbrella lives in $\mathbb{R}^5$ with non-isotropic $\perp$-Gram eigenvalues (`0.107574 × 2`, `0.241717 × 2`). The 1-parameter handle-vs-$\perp$ ansatz is suboptimal (`4.697997` / `4.894912`), and `w2`'s single-start Nelder–Mead stalled in `output.json`.
   - **PSD `Petz_0.5(C7)`:** Exact convex SDP ($\max \min_x u_x^T M u_x$ s.t. $M \succeq 0, \|M\|_F^2 \le 1$, squared reciprocal) gives **`4.331798`** (`w2/README.md`: `4.3597`; `w2/output.json`: `4.452179`, off by `+0.120381`). Notably this matches `w3`'s `inv_purity_Xth(Cbar7) = 4.331798` and Bucket 26's $7/\lambda_{\max}(G^{\circ 2}) = 4.3318$ (`C5: 2.834576`, `Cbar7: 2.754867`).
   - **PSD `Sand_1.5(C7)`:** Multi-start Nelder–Mead gives **`4.694085`** (matching `w2/README.md`'s `4.6941`; `w2/output.json` stalled at `4.713537`, off by `+0.019452`). `C5` and `Cbar7` ($\mathbb{R}^3$, isotropic) agree across all sources to `< 2e-6`.
2. **`p1_qi_w2` `FW2*_GlobalLovasz` vs. `p1_qi_w3` `two_by_two_PSD_SOCP` product bug (`proved (written proof)` + exact SDP):**
   Both define the **exact same** optimization $\max\{\langle J, X\rangle : X \in \mathcal{Z}(G), \operatorname{Tr} X = 1, X_{ii} \ge 0, X_{ii}X_{jj} \ge X_{ij}^2\}$. `w2/script.py` line 672 erroneously multiplied single-graph optima to report `(C5_sq, C7_sq, C7_x_Cbar7) = (9, 25, 15)` as submultiplicative. Because $\mathcal{FW}_2^*$ is **primal** Kronecker-closed, the product witness is only a *lower* bound (supermultiplicativity). Independent SDP and explicit uniform $\mathcal{FW}_2^*$ witnesses $X = \frac{1}{n}(I + \overline{A})$ verify `w3`'s exact values **`(17.0, 41.0, 35.0)`** — Gate 1 submultiplicativity **fails**.
3. **`p1_qi_w3` `eval_dd_star_dual` missing edge constraints (`proved (written proof)` + exact HiGHS LP):**
   `w3/script.py` lines 534–538 enforced $(B_{ii}-1)+(B_{jj}-1) \pm 2(B_{ij}-1) \ge 0$ only on non-edges, reporting `1.0` on all 9 graphs. Including edges ($B_{ij}=0 \implies B_{ii}+B_{jj}\ge 4$) yields the **true** `DD_star_dual_LP`: **`1.0`** on edgeless $\overline{K}_m$ and **`2.0`** on every graph with an edge (`C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7`). Still killed by Gate 1 ($\overline{K}_m = 1 < m$), Gate 2 ($2 < \sqrt{5}$), soundness ($2 < 3.258840$), and duality ($4 < 7$).
4. **Closed `p1_qi_w3` Max-Rains proof gap on $C_7, \overline{C_7}$ (`proved (written proof)` + dual certificate):**
   For any entrywise-nonnegative optimal $X_{\mathrm{th}}$ with $\rho = \sum_{ij} X_{ij}|ii\rangle\langle jj|$, the dual witness $W = |\Phi_+\rangle\langle\Phi_+|$ ($\Phi_+ = \sum_i |ii\rangle$) satisfies $W \succeq 0$, $W^{T_B} = \mathrm{SWAP}$ ($\|W^{T_B}\|_\infty = 1$), and $\operatorname{Tr}(W\rho) = \langle J, X_{\mathrm{th}}\rangle = \vartheta(G)$, matching the primal choice $\tau = \rho$ to `<= 8.88e-16` on `C5, C7, Cbar7`. Thus $\exp(R_{\max}(\rho_{X_{\mathrm{th}}})) = \exp(\mathrm{LN}(\rho_{X_{\mathrm{th}}})) = \vartheta(G)$ exactly.
5. **`p1_qi_w1` `LOC^(0)` / `symcut` verification & note:**
   Verified exact rational odd-cycle witnesses in `Fraction` arithmetic (`C5 = 11/5`, `C7 = 29/9`, `C9 = 55/13`), `Cbar7 = 61/29`, `C5(k=2) = 29/13`, and `symcut` counterexamples (`H_2 = 2, H_4 = 8 > 4`, `M_5` $q_5 = 10$ vs. $q_{25} = 130 > 100$). Note that `w1`'s `LOC^(0)` product values are exact for `C5_sq = 5` and `C7_x_Cbar7 = 7` (via $\mathcal{LOC}^{(0)} \subset \mathcal{PSD}$) and a lower bound $\ge 10$ for `C7_sq` (not LP-solved). Also note `w2`'s $\mathcal{L}_{d,p}$ test embeds $u_x \in \mathbb{R}^d$ rather than rank-1 projectors, giving $1 + 1/\sqrt{2} = 1.7071 < 2$ on $\overline{K}_2$ even at $p=2$.

---

## 3. Bucket 2, 3, 10, 28 Duplication & Cross-Worker Matrix

| Bucket | Subteam Families (with cross-worker overlaps marked) | Status / Exact Obstruction |
|---|---|---|
| **1** (Packing) | `w1`: $\alpha_{\mathrm{NS}} = \bar{\chi}_f$; `w2`: `Diag_DNN`, $\sigma = I/n$ *(dup)* | Collapsed to `C7 = 3.5`, `C7*Cbar7 = 49/6` (fails Gate 3). |
| **2** ($GL$/Haemers/EA $O_p$) | `w1` separates classical-only from EA $O_p$; `w3` checks $G_{27}$ control (rank `7 < 9 = vartheta`) | Zero rank/field/`minrk` functionals proposed. |
| **3** (Hilbert/PSD/Rényi) | `w1`: `SEP/PPT`, `symcut_PSD=n`; `w2`: `Petz_0=Sand_0.5=vartheta`, `Petz_2=Sand_inf=BS_all`; `w3`: `STAB_p`, `Wigner+`, `STAB_p\DFT_p` | All collapse to $\vartheta$ (`C7=3.317667`, gap $\le 8.88\times 10^{-16}$ on `STAB\DFT`), $n$, or $\ge \vartheta$ (`4.788569` on `C7`). |
| **4 & 15** (Banach / asym. op. norm) | `w1`: `phi_symcut` ($\pm 1$ cut norm) | Breaks PSD, killed by Gate 2 (`C5=2, C7=3`), soundness, duality, and $\otimes$ (`H4=8>4`, `q25=130>100`). |
| **10** (Non-self-dual / $\vartheta'$) | `w1` & `w3` *(dup)*: MC-state PT norm; `w3` + lead: Max-Rains; `w1`: `LOC^(0)`; `w2`: `Diag_PSD`, `Diag_DNN*`, `Parrilo K^(1)`, `FW2*_Sand_1/2`, `FW2*_BS_2`; `w2` & `w3` *(dup, w2 bug)*: `FW2*_GlobalLovasz = 2x2-PSD`; `w3` *(lead fix)*: `DD_primal/dual`, true `DD*` | MC-PT & Max-Rains collapse to $\vartheta'=\vartheta$. Non-$\vartheta$ cones fail Gate 1 (`Kbar_2=1<2`, or supermultiplicative: `LOC^(0)` `C5^2=5>4.84`, `FW2*` `17,41,35`), Gate 2, soundness (`29/9`, `3.2234`, `3.0`, `2.0`), or duality. |
| **24** (Cone-Bessel) | `w2`: $\mathcal{L}_{d,p}/\mathcal{L}_{d,q}$ $D_{\max}$ | Fails `Kbar_2` validity (`1.6300, 1.7071, 1.7937 < 2`). |
| **26** (UOR deg-4 frame) | `w2` & `w3` *(lead-linked)*: `Petz_0.5(G) = inv_purity_Xth(Gbar)` | Exact optima `(2.834576, 4.331798, 2.754867)` match Bucket 26's $7/\lambda_{\max}(G^{\circ 2}) = 4.3318$. |
| **28** (Cat. Haemers / UPB) | `w1`: Pentagon UPB ($C_5^2$) & $C_7^2$ ($I_{10}$); `w3`: `WH_dual/primal`, `swap_PT`, `K_l1/linf`, `LN_2`, `asym_l1_coh` | $C_5^2$ confirms Pentagon UPB (`CCNR=1.097537>1`); $C_7^2$ is PPT with `CCNR=0.519270<1` (inconclusive). `WH_dual`/`asym_l1` fail `Kbar_m`; `WH_primal` supermultiplicative (`C7=19.54`); `K_l1/linf` refuted by $K_{10} \sqcup \overline{K}_2$ (`12/10=1.2<2`) & `C7=3.4026`; `LN_2(C7)=7` (`sqrt(Kbar_m)=sqrt(m)<m`). |

---

## 4. Unified Subteam Obstruction (What Remains Open)

Every quantum-information transplant tested by `p1_qi_w1..w3` hits the same structural wall:
- **Self-dual / PSD / stabilizer / maximally-correlated monotones** preserve dual $\otimes$-closure but lock $\phi(C_7)\phi(\overline{C_7}) = 7$ at $\vartheta(C_7) = 3.317667$ (or stay $\ge \vartheta(C_7)$).
- **Conic relaxations beating $\vartheta(C_7)$** ($\mathcal{LOC}^{(0)}$, `Diag_PSD`, `Diag_DNN*`, `Parrilo K^(1)`, `symcut`, `WH_dual`, `DD*`, `FW_2*` Rényi) either act on a *primal* $\otimes$-closed cone $\mathcal{C}_n \subsetneq \mathcal{PSD}_n$ (making $\max_{X \in \mathcal{C}_n}\langle J, X\rangle$ **supermultiplicative** rather than submultiplicative, failing Gate 1), relax PSD without dual $\otimes$-closure (`symcut`, `WH_primal`, `2x2-PSD`), or break $\overline{K}_m \ge m$ validity (`FW2*_Sand_1/2`, `FW2*_BS_2`, `WH_dual`, `DD`, `DD*`, `L_{d,p}`, `asym_l1_coh`, $\sqrt{\mathrm{LN}_2}$).
- **Verified constants retained for downstream pods:** exact `C7^2` 10-set `I10`, exact `C5^4` nonlinear keyed-flat 25-set (`verified = true`), `vartheta(G27) = 9.0000000924`, exact `STAB_p \ DFT_p` identity, exact Max-Rains dual witness $W = |\Phi_+\rangle\langle\Phi_+|$, exact `K10 ⊔ Kbar_2` refutation (`6/5`), and `LOC^(0)` odd-cycle formula $(4k^2-2k-1)/(4k-3)$.
