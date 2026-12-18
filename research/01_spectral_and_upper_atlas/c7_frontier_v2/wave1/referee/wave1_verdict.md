# Wave 1 Cross-Cutting Red-Team Audit & Hard Veto Verdict

**Auditor:** `@adversarial-referee`  
**Audit Artifacts:** [wave1_verdict.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/wave1_verdict.json), [referee_audit_kit.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/referee_audit_kit.py), [run_plane_audit.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/run_plane_audit.py)  
**Per-Plane Audit Logs:** [audit_plane1.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/audit_plane1.json), [audit_plane2.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/audit_plane2.json), [audit_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/audit_plane3.json), [audit_plane4.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/audit_plane4.json)

---

## 1. Executive Verdict Summary

- **Certified Baseline (Unchanged):**
  - $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`)
  - $2.036699207167477 \le \Theta(\overline{C_7}) \le 2.109916264$ (`ComplementLower.lean`)
  - $H_7$ ceiling: $3.258842722868$
- **Breakthrough Escalation:** **`NONE`** — zero Option 2 witnesses exceeded $3.258839180620259$, and zero `G3`-sound upper bounds broke $3.317667207395$. **`@exact-verifier-lean` remains parked.**
- **Standalone Compute Hygiene (`10/10` PASS):** Every script across Planes 1–4 was re-executed standalone under:
  ```bash
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>
  ```
  - **Exit `0`:** `10 / 10` scripts
  - **Python warnings (`-W error`):** `0`
  - **Bytecode pollution (`__pycache__` / `.pyc`):** `0` across all of `wave1/`
  - **Numerical reproducibility:** `11 / 11` JSON artifacts reproduced to `0.000e+00` on every mathematical/numerical value (Planes 2, 3, 4 had `0` diffs bitwise on all non-timing fields; Plane 1's `34 + 2` diffs were strictly OS memory telemetry `vm_hwm_mib` / `vm_peak_mib` / `peak_rss_mib` / `peak_vm_mib`).
- **Gate & Seal Compliance:** **Zero hard vetoes** (`0` Master Seal violations, `0` `Rule #1` violations, `0` unregularized finite-$d$ `G3` claims, `0` un-gated bare-$\vartheta$ Option 2 mirages). Two hypotheses (`P2-H1.v1`, `P4-H2.v1`) carry **mandatory terminology/precision corrections** for `THEORY_LEDGER.md`, and `P3-H1.v1` is **permanently retired** and recommended for the Master Seal List.

---

## 2. Master Wave 1 Audited Scorecard

| Hyp ID | Plane | Script (Standalone Re-Run) | Runtime | Exit / Warn | Math Repro | Verdict | Wave 2 Action |
|---|---|---|---:|:---:|:---:|---|---|
| **P1-H1.v1** | Plane 1 | [p1_h1_streaming_fft_linear_closure.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h1_streaming_fft_linear_closure.py) | `173.33s` | `0` / `0` | `0.000e+00` | **APPROVED** | Mutate (`n12_m3_3` mirror-prox + `G66(b)` on saturated pair) |
| **P1-H2.v1** | Plane 1 | [p1_h2_supercritical_hom_and_zgal.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h2_supercritical_hom_and_zgal.py) | `126.38s` | `0` / `0` | `0.000e+00` | **APPROVED** | Retire `(5,3)` aliasing; mutate `Z_Gal` root-LP cuts |
| **P2-H1.v1** | Plane 2 | [p2_h1_npa1ab_c7_3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h1_npa1ab_c7_3.py) | `221.18s` | `0` / `0` | `0.000e+00` | **APPROVED WITH LEDGER CORRECTION** | **RETIRE `NPA-(1+AB)`** (Add to Master Seal) |
| **P2-H2.v1** | Plane 2 | [p2_h2_las2_kne2_codesign.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h2_las2_kne2_codesign.py) | `94.28s` | `0` / `0` | `0.000e+00` | **APPROVED** | Add `P2-H2.1/2.2` to Master Seal; pivot off 1D product-$y_3$ |
| **P3-H1.v1** | Plane 3 | [p3_h1_theta_plus_pregate.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h1_theta_plus_pregate.py) | `14.65s` | `0` / `0` | `0.000e+00` | **APPROVED & RETIRED** | **PERMANENT RETIRE** (Add `Gamma_15/41` $\vartheta_+$ kill to Seal) |
| **P3-H2.v1** | Plane 3 | [p3_h2_multicoset_e8_mod256.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h2_multicoset_e8_mod256.py) | `30.81s` | `0` / `0` | `0.000e+00` | **APPROVED** | Pivot to zero-loss `circ7m` tori $(\mathbb{Z}/14\mathbb{Z})^d, (\mathbb{Z}/21\mathbb{Z})^d$ |
| **P3-H3.v1** | Plane 3 | [p3_h3_torus_wallcrossing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h3_torus_wallcrossing.py) | `131.57s` | `0` / `0` | `0.000e+00` | **APPROVED** | Mutate to multi-chamber Benders dual-cycle flows + lazy cutoffs |
| **P4-H1.v1** | Plane 4 | [p4_h1_psd_g78c.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h1_psd_g78c.py) | `23.43s` | `0` / `0` | `0.000e+00` | **APPROVED** | **RETIRE 3-pt PSD `G78(c)`** (Add `Thm P4-1a` to Master Seal) |
| **P4-H2.v1** | Plane 4 | [p4_h2_asymptotic_spectrum_prescreen.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h2_asymptotic_spectrum_prescreen.py) | `17.12s` | `0` / `0` | `0.000e+00` | **APPROVED WITH LEDGER CORRECTION** | Add `Thm P4-2a..2d` to Master Seal; pivot to tensor-rank spectrum |
| **P4-H3.v1** | Plane 4 | [p4_h3_kikuchi_softmodes.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_kikuchi_softmodes.py) | `55.77s` | `0` / `0` | `0.000e+00` | **APPROVED** | Mutate to multi-axis Kikuchi Hessian + `circ7m` Option 2 seeds |

---

## 3. Mandatory Ledger Corrections (For `@coordinator` Update of `THEORY_LEDGER.md`)

> [!IMPORTANT]
> The following two red-team corrections MUST be reflected verbatim when recording Wave 1 into `THEORY_LEDGER.md` so no false claims enter the permanent ledger.

### Correction 1 — `P2-H1.v1` (`alpha_{NPA,1+AB}` vs true `alpha_q`)
- **Finding:** [plane2/report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/report.md#L15) and lines 55–56 state `"alpha_q(C_7^3) = 35 > 33 = alpha"` and `"alpha_q(C_5^3) = 11 > 10 = alpha"`.
- **Why this is imprecise:** `NPA-(1+AB)` is an **outer SDP relaxation** (upper bound) on the quantum independence number $\alpha_q$. Feasibility at $k=35$ and dual-certified infeasibility at $k=36$ proves:
  $$\alpha_{\mathrm{NPA},1+AB}(C_7^3) = 35, \qquad 33 \le \alpha_q(C_7^3) \le 35, \qquad \alpha^*_{\mathrm{NPA},1+AB}(C_7^3) \in [35.243079, 35.245592]$$
  and similarly $10 \le \alpha_q(C_5^3) \le 11$ ($\alpha_{\mathrm{NPA},1+AB}(C_5^3) = 11$, $\alpha^*_{\mathrm{NPA},1+AB}(C_5^3) \in [11.0081, 11.0084]$). No explicit quantum strategy attaining $k=35$ or $k=11$ was constructed; true quantum advantage $\alpha_q > \alpha$ is **not** proved.
- **Required Ledger Entry:** Record $\alpha_{\mathrm{NPA},1+AB}(C_7^3) = 35$ and $33 \le \alpha_q(C_7^3) \le 35$ (not $\alpha_q = 35$). The core mathematical conclusion — `Thm P2-H1.2` proving $r\to\infty$ collapse to the commutative 3-point DC cone (`[35.242969, 35.243188]`, non-comm irreps `(2,2)/(2,1,1)` $\le 2\times 10^{-6}$) and retirement of `NPA-(1+AB)` — is 100% sound and unaffected.

### Correction 2 — `P4-H2.v1` (Three Precision Fixes on `Thm P4-2a`, `P4-2b`, `P4-2c`)
1. **`Thm P4-2b` (`H_27` Haemers weight):** Support-function subadditivity of weighted $\vartheta$ / $H_f^{\mathbb{F}}$ holds whenever $w(T) \ge \vartheta(T)$ (resp. $w(T) \ge H_f^{\mathbb{F}}(T)$). For the Schläfli/Haemers graph $H_{27}$, the Haemers-certified weight is $w(H_{27}) = 7 = \operatorname{minrk}_{\mathbb{F}_2}(H_{27})$, **not** $6 = \alpha(H_{27})$ (since $\Theta(H_{27}) = 6$ is open and $6 < 7 = H_f^{\mathbb{F}_2}(H_{27})$).
2. **`Thm P4-2c` (Analyticity hypothesis + stale JSON string):** Collapse of $h$ via $h(-1/n) = 1 \;\forall n \ge 1$ (Identity Theorem as $-1/n \to 0$) requires $h$ to be **analytic on an open neighborhood of $(-\infty, 0]$**, not merely continuous on $\mathbb{R}_{<0}$. Additionally, [p4_h2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h2_results.json) carries a stale hardcoded string in `family3_indep_roots.thm_p4_2c_summary` (`"whereas C5^2 has genuine complex roots"`) contradicting its own verified numerical output (`C5_sq` `max_imag_root = 0.0`, all 5 roots strictly real negative `[-56.443, -0.5487, -0.2862, -0.1429, -0.0789]`, accurately stated in [plane4/report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/report.md)).
3. **`Thm P4-2a` ($\ell_p$ umbrella scope):** Evaluated on the *fixed* Euclidean Lovász orthogonal representation $U$; therefore $p < 2$ tensorization failure (`1.13x`) is an exact counterexample to universal submultiplicativity of $\Lambda_p(U)$, while the $p > 2$ handle blowup holds for fixed Lovász $U$ (not arbitrary $\ell_p$ representations).

---

## 4. Per-Plane Independent Audit Findings & Surgical Notes

### Plane 1 (`@theorist-linear-hom`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/report.md)
- **`P1-H1.v1` — APPROVED (Tier II/III Major Structural Progress):**
  - Streaming `< 226 MiB` Radix-7 FFT (`VmHWM = 197.0 MiB`, `VmPeak = 1562.1 MiB < 2 GiB`) + zero-solver-trust KKT decider (`|d_r| \le d(0) = 1` via Bochner positivity verified airtight) resolves **all 5/5** Cycle 36 open codes (`seed=2026` exact):
    - **3/5 strictly contracted:** `RandAF_dense_n12_m3_1` (`3.31766466`, `gap = +2.55e-6`, `min_snd = +1.22e-4`), `RandAF_dense_n12_m3_3` (`3.3176672040`, `gap = +3.40e-9`, `min_snd = +3.09e-8 \gg \text{imag } 2.36\times 10^{-15}`), `RandAF_sparse_n14_m4_1` (`dim=10`, `3.31766612`, `gap = +1.09e-6`, `min_snd = +2.46e-4`).
    - **2/5 exact Lovász-saturated:** `RandAF_dense_n12_m3_2` (`PRIMAL_LB = 3.31766243`) and `RandAF_dense_n12_m3_4` (`PRIMAL_LB = 3.31766470`), **rigorously refuting** Cycle 36's uncertified LP mirages (`3.2796`, `3.2789`).
    - **New $\kappa \in [1/3, 0.3846]$ suite:** `11/11` closed (`|Z| = 0`, certified UB `3.018284`–`3.302014 < TH7`).
  - *Surgical Note:* `RandAF_dense_n12_m3_3` has genuine positive contraction `gap = +3.40e-9` (`> 6\times 10^5\times` float64 FFT noise on $\lambda_0 \approx 22.3$), but falls below the script's own `1e-7` `closed_below_th7` threshold (making stdout print `"2/5 contracted"` while `status == "STRICT_CONTRACTION"`). Record precisely as `3/5` strictly contracted (`2/5 > 1e-7`, `1/5` at `3.40e-9`) + `2/5` exact Lovász-saturated.
- **`P1-H2.v1` — APPROVED (Part A Tier III Obstruction; Part B Tier II-III Structural Separation):**
  - Part A proves `(5,3)` spectral ceiling $|U| \le \lfloor \vartheta_7^8 \rfloor = 14{,}677 / 16{,}807$ (`0.873267`) and single-box aliasing obstruction across `5/5` classes. *(Minor docstring typo at line 4 of [p1_h2_supercritical_hom_and_zgal.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h2_supercritical_hom_and_zgal.py#L4) writes `14,678`, whereas code, JSON, and `report.md` correctly compute `14,677`.)*
  - Part B proves the all-$k$ Galois-modulus theorem (`x^3 + 7x^2 - 49x + 49 = 0`, distinct moduli `[1.2741, 3.3177, 11.5918]`, $\max_{\mathrm{IS}} \text{ in } Z_{\mathrm{Gal}}(C_7^k) = 0$), passes `G1` exact `0.0000` on all 5 `C_5^{2,4,6}` linear/nonlinear codes, calibrates `C7^4_shift(105)` and `Rule #1` `I_2^{1,2,3}`, and proves the exact 2-line root-LP floor $\frac{1}{2}(\vartheta_7^k - |I|)$ behind the $40\times$ MILP integrality gap.

### Plane 2 (`@theorist-multicopy-sdp`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/report.md)
- **`P2-H1.v1` — APPROVED WITH LEDGER CORRECTION (Tier III Obstruction + Retirement of `NPA-(1+AB)`):**
  - Exact $B_3$ (`order 48`, `10` irreps, Peter–Weyl err `2.22e-16`) + analytical $r\to\infty$ blow-up compression certifies `NPA-(1+AB)` on $C_7^3$: $r=1,2,4,10 \mapsto 35, 70, 140, 352$; $r\to\infty$ DC bracket `[35.243079, 35.245592]` (`root = 3.278699 = 98.8254%` of $\vartheta_7$, gap shrinking `~2.85x/copy`). Fixed-$m$ `NPA-(1+AB)` is explicitly disclaimed as NOT `G3`-sound (`B26.2/B28.2`).
  - `Thm P2-H1.2` is airtight: non-comm irreps `(2,2)` and `(2,1,1)` carry $\le 2\times 10^{-6}$ dual trace, `triv == std` eliminates 4-pt terms, and $r\to\infty$ collapses identically to the commutative 3-pt DC cone (`[35.242969, 35.243188]`). Apply **Correction 1** above in `THEORY_LEDGER.md` and **retire `NPA-(1+AB)`**.
- **`P2-H2.v1` — APPROVED (2 New Tier III Barriers):**
  - `Thm P2-H2.1` (exact codim-2 $H_{12}$ trace-sum identity on hard-$k_{\mathrm{ne}}\ge 2$ $G_{d,2}$; $\mathrm{Las}_2^+(G_{3,2}(C_7)) \in [9.0, 9.1052] \ll 11.0069 = \vartheta^+$; $d=4$ phase transition unlocks `36` `wt=2` blocks) and `Thm P2-H2.2` (exact 3-line Cauchy–Schwarz barrier proving every 1D edge-masking product $y_3$ with $r_p\widehat{g}(0) \le 1$ obeys $r_7^3\widehat{g^2}(0)^2 \ge 1.088875 > 1$ on $C_7$, vs `0.969194 < 1` on $C_5$) are verified airtight.
  - Strict `S19-3` compliance verified (`2p\times 2p` real-block Hermitian lifting, true complex SVD, `max_proj_imag <= 1.17e-15`, brute-force Kronecker `err = 7.17e-15`; Regime C `wt=1` LMI margin `+0.1660` (`d=2`) $\to$ `-1.1636` (`d=3`) $\to$ `-3.5248` (`d=4`)).

### Plane 3 (`@geometer-e8-torus`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/report.md)
- **`P3-H1.v1` — APPROVED & PERMANENTLY RETIRED (Tier III Anti-Mirage Kill):**
  - **Independent Referee CLARABEL Cross-Check** via [referee_audit_kit.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/referee_audit_kit.py) (independent of Plane 3's SCS cutting-plane solve):
    - `Gamma_15`: $\vartheta = 368.430320$ (`3.260401413`), $\vartheta' = 368.240611$ (`3.260065580`), **$\vartheta_+ = 366.999952$ (`3.257865882`)**, exact MWIS $= 367.0$ (`3.257865967`), `max_tri_viol = 0.0`, `survives = False`.
    - `Gamma_fine_41`: $\vartheta = 368.433017$ (`3.260406186`), $\vartheta' = 368.274539$ (`3.260125651`), **$\vartheta_+ = 366.999937$ (`3.257865855`)**, exact MWIS $= 367.0$ (`3.257865967`), `max_tri_viol = 8.22e-8` (`6 rds`, `5947 cuts`), `survives = False`.
  - **Action:** Add `Gamma_15` / `Gamma_fine_41` single-copy $\vartheta_+$ collapse to the Master Seal List and permanently retire `P3-H1`.
- **`P3-H2.v1` — APPROVED (Tier II/III Partial Construction + Dyadic 4-Torsion Ceiling Obstruction):**
  - Sharp Mod-256 Quantizer Lemma (`73/74`, exhaustively verified `0` violations $\ge 74$, `2` violations at `73` over all $65{,}536$ pairs), Dyadic 4-Torsion Ceiling (`max |L_0| = 256` across 26 valid dyadic subgroups), zero-float `0`-edge non-lattice witnesses: `7,225` at $d=8$ (`rate = 3.036370` vs `12,127`, twisted fiber product $A_4 \times_{\mathrm{tri}} A_4$ of `85`-pt 4D code, `0` bad edges) and `2,125` at $d=7$ (`rate = 2.987700` vs `3,686`, `free = 33,614`).
  - *Surgical Note:* $A_4 \times_{\mathrm{tri}} A_4$ preserves the per-dimension rate of $A_4$ (`85^2 = 7,225`, `rate = 3.036370`, honestly reported); Wave 2 pivot to exact zero-loss `circ7m` tori $(\mathbb{Z}/14\mathbb{Z})^d, (\mathbb{Z}/21\mathbb{Z})^d$ is strongly endorsed.
- **`P3-H3.v1` — APPROVED (Tier II/III Partial Breakthrough on `R15-2` Escape; `N+1` Obstructed):**
  - Directly ingested Plane 4 `#7` handoff ([p4_h3_escape_vectors_for_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json)); proved **`Thm P3-3a`** (`crit_pairs = 0` $\implies$ exact full-torus `[-1.75, +1.75]` translation moduli on all `32`/`69`/`96` zero-mode fibers), completely annihilating ALL `>= 359` `R15-2` slice peaks (`d=6: 359 -> 340`, `d=7: 367 -> 339`, `d=8: 359 -> 332`, all zero-float `0`-edge verified via Lean `floor(2x) mod 7`), with exact $Q_0 = 0$ invariance (`Thm S30.1`).
  - Unconstrained `1,110`-particle Chamber LP at `d=6` gives $r^*_{\mathrm{GLOBAL}} = 7/8 = 0.875 < 1.0$.
  - *Wave 2 Hygiene Note:* `chamber_max_radius_lp` uses `cutoff = 1.45` with `max_disp = 0.60`. At $r^*_{\mathrm{GLOBAL}} = 7/8 < 1.0$ this is a rigorous upper bound on that chamber's radius, and any `r* >= 1.0` candidate undergoes full zero-cutoff exact `floor(2x) mod 7` verification; for Wave 2 Benders dual-cycle flows, add lazy pair-violation checks (`dist >= 1.45`) inside the LP loop.

### Plane 4 (`@theorist-spectrum-dual`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/report.md)
- **`P4-H1.v1` — APPROVED (Tier III Obstruction):**
  - **`Thm P4-1a` (Airtight):** Exact tensorization $M_{\mathrm{comp}}^{(G\boxtimes H)} = M_{\mathrm{comp}}^{(G)} \otimes Y_2^{(H)} + M_3^{(G)} \otimes M_{\mathrm{comp}}^{(H)} \succeq 0$ (`id_err <= 1.1e-16`), yielding $B_{\mathrm{3pt}}(C_7^{1,2,3}) = 3.0 \to 10.260453 \to 35.127508$ (`rate = 3.000 -> 3.203 -> 3.275`, `~2.7x` contraction/copy), independently corroborating Plane 2 `P2-H1.v1`. `G78(c)` and $\Psi_3^{(n-1)}$ explode inside 3-pt PSD (`2.08 -> 14.43 -> 95.86`).
  - *Numerical Dual-Scaling Note:* Structural row-0 degeneracy (`M_comp[0, :] == 0`) violates Slater's strict interior on $C_7^2$ and $C_7^3$ (Clarabel `optimal_inaccurate`, inflated `Q1_total_fourier_L2 = 7.65e13` on $C_7^2$). Primal objectives are verified accurate (`unreduced_crosscheck_err = 1.44e-6` on $C_7^2$), while `Q1_g78c_s3_channel_frac = 35.16%` on $C_7^2$ should be treated as qualitative only.
- **`P4-H2.v1` — APPROVED WITH LEDGER CORRECTION (Tier III Barriers):**
  - Zero banned frameworks; full `24-graph + 28-pair + W32.3/W32.5(a)` audit passes `lovasz_theta_baseline` and cleanly falsifies all non-fitting, non-$O(N)$ families (`frac_cohom_K_C5_cover` clears `W32` at $\sqrt{5}$ but violates `G2` on $C_5\boxtimes C_5$: $6.25 > 5.0$; `hashimoto_nonbacktracking` & `p15_motzkin_straus` fail `W32 + G1 + G2`). Apply **Correction 2** (3 precision fixes) in `THEORY_LEDGER.md`.
- **`P4-H3.v1` — APPROVED (Tier II Productive Option 2 Generator):**
  - Strictly Option 2 constructive generator (zero upper-bound claims), quantifies $3\times 3$ plaquette CVM lift (`3.50`) over `F229` Bethe (`1.75`), proves **`Thm P4-3a`** (`32`-cluster zero-mode law `32x3`, `32x10+367`, `32x33` across `d=6,7,8`), produces `12/12` `0`-edge Kikuchi pocket repacks, and delivered the exact cross-plane handoff (`#7`) consumed by Plane 3 (`#9`).

---

## 5. Recommended Master Seal Additions (Wave 1)

1. **`MS-W1-1` (`P3-H1.v1`):** `Gamma_15` and `Gamma_fine_41` single-copy weighted separation graphs collapse 100% under Level-1 $\vartheta_+$ (`367.0000` $\to$ `3.25786597 < Wave25`, verified by both SCS and independent CLARABEL). Permanently retire bare-$\vartheta$/$\vartheta'$ single-copy lifts on $C_7^5$ cores.
2. **`MS-W1-2` (`P2-H1.v1`):** `NPA-(1+AB)` on $C_7^m$ collapses in $r\to\infty$ to the purely commutative 3-pt DC cone (`[35.242969, 35.243188]`, non-comm irreps $\le 2\times 10^{-6}$) and approaches $\vartheta(C_7)$ at `~2.85x/copy`. Permanently retire `NPA-(1+AB)`.
3. **`MS-W1-3` (`P4-H1.v1`):** `Thm P4-1a` exact supermultiplicativity of the 3-point PSD cone forces $B_{\mathrm{3pt}}(C_7^m)^{1/m} \to \vartheta(C_7)$ while `G78(c)` / $\Psi_3^{(n-1)}$ explode (`2.08 -> 14.43 -> 95.86`). Retire 3-pt PSD `G78(c)` attacks.
4. **`MS-W1-4` (`P2-H2.v1`):** `Thm P2-H2.1` (codim-2 $H_{12}$ trace-sum identity on hard-$k_{\mathrm{ne}}\ge 2$ $G_{d,2}$) and `Thm P2-H2.2` (Cauchy–Schwarz 1D product-$y_3$ barrier $r_7^3\widehat{g^2}(0)^2 \ge 1.088875 > 1$ on $C_7$). Retire 1D product-$y_3$ edge-masking and single-block `wt=1` Kronecker `Las_2` co-design.
5. **`MS-W1-5` (`P1-H2.v1` Part A):** Single-box supercritical `(5,3)` aliasing is obstructed across `5/5` classes by $|U| \le \lfloor \vartheta_7^8 \rfloor = 14{,}677 / 16{,}807$.
6. **`MS-W1-6` (`P4-H2.v1`):** `Thm P4-2a..2d` seal fixed-Lovász $\ell_p$ umbrellas, fractional basis covers (`G2` failure), analytic independence-root potentials (collapse to $\alpha$), Hashimoto / $p$-Motzkin–Straus (`W32/G1/G2` failure), and signed finite $\mathrm{Hom}^\circ$ polynomials.
