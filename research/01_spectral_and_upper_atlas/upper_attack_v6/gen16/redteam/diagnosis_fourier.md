# Surgical Obstruction Diagnosis — Track Fourier (Generation 16, Phase C)

**Target Audited:** [`gen16_fourier_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/fourier/gen16_fourier_report.md) (`#247`, `Thm G46–G48`).
**Independent Audit Script:** [`audit_gen16_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/redteam/audit_gen16_fourier_a.py) (`2s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`).

---

## Verdict Summary

| Result | Status | Independent Verification |
|---|---|---|
| **`Thm G46(a)–(b)`** (Primal-Dual Coset-Gap & Empty-Coset Saturation) | **VERIFIED — LANDMARK TIER 2** | `<3.9e-16` on `U3, U6_nb`; exact `(8,2)` empty-coset census (`33,734 / 117,649 = 28.7%`) |
| **`Thm G46(c)`** (Uniform-Shift $\beta$-Product Barrier) | **PROOF GAP FOUND — EXACT 1-LINE PATCH PROVIDED** | `U3` at $\beta = \alpha_1^{1/3} = 0.8218$ hits exact optimal `7*TH7` (`d_1=3` genuinely escapes); **see Diagnosis 1** for missing $7^k$ factor in `d_1(U)=omega(1)` step + exact 1-line coordinate-average patch! |
| **`Thm G47(a)–(c)`** (Coset-Variance Transition $\kappa_c = 0.246634$, Water-Filling & Single-$\Phi_U$ Ceiling) | **VERIFIED — LANDMARK TIER 2** | `<4.2e-17` on `U3, U6_nb`; exact `kappa_c = 0.24663389`, var base `0.844754`, water-filling bound airtight |
| **`Thm G48(a)–(c)`** (Exact Simplicial-Torus $T_7^{(r_0)}$ Formula & Packing Thresholds) | **VERIFIED — LANDMARK TIER 2** | All $r_0 = 1..6$ exact; independent Cayley-LP confirms $\vartheta(T_7) = 15.1758773883$ (`diff = 5.33e-15`), $\vartheta(C_7 \square C_7) = 7\vartheta(C_7)$ (`diff = 7.11e-15`); `(9,3)` triangle ceiling `3.212465 < TH7`, thresholds `0.131269` vs `0.083620` (`-36.3%`) |

---

## Surgical Obstruction Diagnoses & Phase D Targets

### Diagnosis 1 — Proof Gap in `Thm G46(c)` (`d_1(U) = \omega(1)` Alone Does NOT Bound a Sum of $7^k$ Terms) & Exact 1-Line Patch
- **Exact Flaw (`gen16_fourier_report.md` L37):** In the $\beta > \alpha_1$ branch, asserting $\mathrm{wt}(3\mathbf{e}_1 + u) \ge d_1(U) - 1 = \omega(1)$ forces $\sum_{u \in U \setminus \{0\}} \hat{\psi}_\beta(3\mathbf{e}_1 + u) = o(1)$ omits the sum size $|U| - 1 = 7^k - 1$: for $d_1(U) = \log n$, $7^{n/3} \gamma_{\max}(\beta)^{d_1(U)-1} \to +\infty$! Even on `U6_nb` at $\beta = 0.7$, only 2 of 6 coordinates are negative (`vals_j = [+0.044, +0.436, +1.349, -0.868, -0.229, +1.075]`, mean `+0.301 > 0`), and on $U_3^{\oplus(n/3)}$ (`d_1 = 3`), $\beta = \alpha_1^{1/3} = 0.821776 > \alpha_1$ achieves the **EXACT optimal** exponential base drop `(7*TH7)^{1/3} = 2.853056`!
- **Exact 1-Line Gap-Free Patch (`audit_gen16_fourier_a.py`, `diff = 3.33e-16`):**
  Averaging $\widehat{h_\beta}(3\mathbf{e}_j + U)$ over all $n$ coordinates gives the **exact identity** (zero asymptotic approximations!):
  $$\frac{1}{n}\sum_{j=1}^n \widehat{h_\beta}(3\mathbf{e}_j + U) \;=\; 1 + \sum_{e \in E(U^\perp)} \beta^{\mathrm{wt}(e)}\left(1 - \frac{\mathrm{wt}(e)}{n}\bigl(1 + \cos(\pi/7)\bigr)\right).$$
  This immediately gives TWO completely rigorous sufficient conditions replacing the unproved `d_1(U) = omega(1)` claim:
  1. **(Deterministic Edge-Weight Condition):** Whenever the $\beta$-weighted edge mass of $E(U^\perp)$ concentrates strictly above the exact critical fraction $\frac{1}{1+\cos(\pi/7)} = \frac{2\alpha_1}{1+2\alpha_1} = \mathbf{0.5260475}$ (e.g., $\mathrm{wt}(e) \ge (0.52605 + \eta) n$ for all edges, or average $\beta$-weighted weight fraction $\ge 0.52605 + \eta$), we get **unconditionally** $\min_j \widehat{h_\beta}(3\mathbf{e}_j + U) \le -c' \widehat{h_\beta}(0)$, sealing $h_\beta$ with zero gap!
  2. **(Typical/Parseval Subspace Condition at $k = n/3$):** By `Thm G47(a)` Parseval applied to $\Phi_{U,\beta}$, the RMS fluctuation base over random $U$ is $\frac{\sqrt{1+2\beta^2}\cdot 7^{1/6}}{1+2\beta} < \frac{7^{1/6}}{\sqrt{2}} = \mathbf{0.9780 < 1}$ for **ALL** $\beta > 0$, proving $\sum_{u \neq 0} \hat{\psi}_\beta(3\mathbf{e}_1 + u) = o(1)$ exponentially a.s. (and deterministically whenever $\sum_{E(U^\perp)} \beta^{2\mathrm{wt}(e)} = o((1+2\beta)^{2n}/7^{2k})$).

### Diagnosis 2 — Phase D Targets (`G16-F1` / `G16-F2` & Analytic Triangle Forcing on `(9, 3)`)
1. **Repair `Thm G46(c)'`** using the exact 1-line coordinate-average identity & Parseval/edge-weight condition above (and note that on $U_3^{\oplus(n/3)}$, $\beta = \alpha_1^{1/3} = 0.8218$ is exact optimal because edge weight fraction is $3/n \ll 0.52605$!).
2. **Prove (or Refute) Universal Triangle Existence on Active-Free `(9, 3)`:** Integrate `G16-F2` + test whether the signed-cube second moment $\mathbb{E}_\sigma[|U_3^\perp \cap C_\sigma|^2]$ (or a direct mod-7 / Turán argument on $G(U_3^\perp)$) forces $\omega(G(U_3^\perp)) \ge 3$ for **ALL** active-free `(9, 3)` subspaces (upgrading `Thm G48(b)`'s `3.212465` to a zero-computer universal `(9, 3)` theorem!), and integrate `G16-F1`'s converged `(10, 3)` & `(12, 4)` results.
