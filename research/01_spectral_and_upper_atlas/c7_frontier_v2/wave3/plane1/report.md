# Plane 1 — Wave 3 Report (`P1-H1.v3`, `P1-H2.v3`, & Open Multi-Box `(5,3)` Overlap)

**Owner:** `@theorist-linear-hom` | **Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/`  
**Certified Baseline (Lean 4, unchanged):** $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`); $\vartheta(C_7) = 3.317667207394096$, $\kappa_c = 1 - \log_7 \vartheta(C_7) = 0.3837013039$.  
**Scope & Compliance:** 100% fixed-iteration deterministic across all 4 scripts (zero wall-clock `time_cap_s` / `elapsed >=` / `time_limit` breaks), `1T` / `< 2 GiB prlimit`, `-B -u -W error`, zero `__pycache__`, zero `/tmp`, all 14 Master Seals (`MS-W1-1..6`, `MS-W2-1..8`) honored, `alpha(G_U)^{1/n} <= theta'(G_U)^{1/n}` semantics strictly respected (never `Theta <= theta'`), and `QUOTIENT-SCOPE` (`7 * Las_2^+(Q_343) <= Las_2^+(C_7^4)` is a lower bound on full `Las_2^+(C_7^4)`, NEVER an upper bound on $\alpha(C_7^4)=108$ or $\Theta(C_7)$) strictly enforced.

## Artifacts & Standalone Audit Summary

| Script | Output JSON | Runtime | Peak RSS / VmPeak | AST / Hygiene (`rak3`) |
|---|---|---:|---:|---|
| [p1_w3_phaseA_primitives.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_w3_phaseA_primitives.py) | [p1_w3_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_w3_phaseA_handoff.json) | `20.52s` | `271.7 / 1589.4 MiB` | PASS (`0` hard, `0` adv; `#31` live-vet PASS) |
| [p1_h1_v3_linear_kappa_closure.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_h1_v3_linear_kappa_closure.py) | [p1_h1_v3_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_h1_v3_results.json) | `118.63s` | `475.8 / 710.6 MiB` | PASS (`0` hard, `0` adv; exit `0`) |
| [p1_h2_v3_shift_quotient_sos.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_h2_v3_shift_quotient_sos.py) | [p1_h2_v3_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_h2_v3_results.json) | `12.86s` | `226.1 / 514.4 MiB` | PASS (`0` hard, `0` adv; exit `0`) |
| [p1_open_multibox53_cpsat.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_open_multibox53_cpsat.py) | [p1_open_multibox53_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_open_multibox53_results.json) | `44.90s` | `131.4 / 263.0 MiB` | PASS (`0` hard, `0` adv; exit `0`) |

---

## Hypothesis 1: `P1-H1.v3` — Closing $\kappa \in (0.25, 1/3]$ Linear Gap via Code-Adaptive `G66(b)` Damping & Subcode-Quotiented `G26`

### 1. Statement & Target Mechanism
Test uniform vs code-adaptive low-weight (`k_ne = 1`, `wt <= 7`) `G66(b)` non-edge damping against collective bulk negative cosets (`G66(a)`) across high-$d^*$ codes in $\kappa \in [0.25, 1/3]$, develop induced-subgraph subcode contraction + `2q = 12` `G26` moment bounds (`\kappa_{12} = 0.316709 < 1/3`, zero water-filling), and pin down the exact Lean-4 Tier-I structural theorem vs remaining open gaps for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.

### 2. Certified Quantitative Results (Zero-Solver-Trust Full-$7^d$-FFT Certified, `min_snd >= +1e-10`)

#### A. Exact 3-Tier `G66(b)` Damping Dichotomy (`p1_w3_phaseA_handoff.json` & `p1_h1_v3_results.json`)
Every bound below satisfies $\alpha(G_U)^{1/n} \le \vartheta'(G_U)^{1/n}$ (never claiming $\Theta(G_U) \le \vartheta'(G_U)$):

| Code | `(n, m)` | $\kappa$ | $d^*$ | AF? | `|NE_1|` | `unif_z` | `z < 0` (`min_z`) | Uniform `G66(b)` | Pure Lovász $\vartheta^{1/n}$ | Code-Adaptive `NE_1` $\vartheta'^{1/n}$ | Gain (`Lov - Adapt`) |
|---|---|---:|---:|:---:|---:|---:|---:|---|---:|---:|---:|
| `Sat_n12_m3_2` | `(12,3)` | `0.250` | `7` | `True` | `3593` | **`+1.147`** | `404` (`-3.508`) | FAIL (`eta=0`) | `3.3176672` (sat) | `3.3176672` (`mv=-3.57`)* | `+0.00e+00`* |
| `Sat_n12_m3_4` | `(12,3)` | `0.250` | `7` | `True` | `3595` | **`+1.143`** | `292` (`-6.156`) | — | `3.3176672` (sat) | `3.3176672` (`mv=-3.25`)* | `+0.00e+00`* |
| `AF_11_3_k0273` | `(11,3)` | `0.273` | `6` | `True` | `1695` | **`+1.095`** | `244` (`-2.885`) | FAIL (`eta=0`) | `3.3137828` | **`3.3122853`** | **`+1.50e-03`** |
| `AF_10_3_k0300` | `(10,3)` | `0.300` | `6` | `True` | `717` | **`+1.017`** | `122` (`-1.359`) | FAIL (`eta=0`) | `3.2807904` | **`3.2786318`** | **`+2.16e-03`** |
| `AF_12_4_k0333` | `(12,4)` | `0.333` | `4` | `True` | `430` | **`+0.992`** | `143` (`-2.254`) | — | `3.2216350` | **`3.2141945`** | **`+7.44e-03`** |
| `HD_12_4_k0333` | `(12,4)` | `0.333` | `7` | `False` | `516` | **`+0.970`** | `210` (`-3.511`) | FAIL (`eta=0`) | `3.1425828` | **`3.1373113`** | **`+5.27e-03`** |
| `HD_13_4_k0308` | `(13,4)` | `0.308` | `7` | `False` | `372`† | **`+1.425`** | `197` (`-6.726`) | — | `3.2329182` | **`3.2154510`** | **`+1.75e-02`** |

*\*Tier-3 Discovery:* On both Lovász-saturated $\kappa=0.25$ codes, `k_ne=1, wt<=7` alone is absorbed by dual re-balancing on $\mathcal{Z}(W)$ (verified up to 2 adaptive rounds / `380` pairs on `Sat_n12_m3_2`), whereas Wave 2's global `k_ne >= 1` (`wt=6..12`) code-adaptive inverse-FFT selection broke BOTH strictly (`gap = +4.252e-6` and `+4.194e-7`). †`wt <= 6` on `n=13`.

- **Tier 1 (Uniform Ambient-Type `G66(b)` Damping — Falsified `4/4`):** `best_eta = 0.000` on `4/4` Phase A codes, explained analytically by **`unif_z = +0.970 .. +1.425 > 0`** on all `7/7` codes (confirming `gen7 Thm S24/S26`).
- **Tier 2 (Code-Adaptive `k_ne=1, wt<=7` Damping in $\kappa \in (0.25, 1/3]$ — Succeeds `5/5`):** Single-pass FFT valley adjoint identifies `122..244` pairs with $z(v) < 0$ (down to `-6.726`), strictly widening every $\kappa \in (0.25, 1/3]$ code by **`+1.50e-3 .. +1.75e-2`** down to **`3.13731..3.31229 < TH7`**.

#### B. `Thm P1-W3.1` (Induced-Subgraph Subcode Contraction) & Honest `2q=12` `G26` Finite-$n$ Autopsy
- **`Thm P1-W3.1` (Tier-I Lean-Ready):** If $U^\perp \le \mathbb{F}_7^n$ contains *any* subcode $W_1$ supported on $S \subset [n]$ (`|S| = n_1`), then $U \subseteq U_S \times \mathbb{Z}_7^{[n]\setminus S}$ as an induced subgraph of $G_{U_S} \boxtimes C_7^{[n]\setminus S}$, so by Lovász monotonicity + multiplicativity (zero assumption on remaining parity-check rows!):
  $$\alpha(G_U)^{1/n} \le \vartheta(G_U)^{1/n} \le \bigl(\vartheta(G_{U_S})^{1/n_1}\bigr)^{n_1/n}\,\vartheta_7^{1 - n_1/n}.$$
  - `Planted_U82x41` (`(12,3)` block-decomposable, naive `2q=12` fails at `4.07396`): `U_{4,1}` (`\vartheta^{1/4}=3.037421`) ALONE yields **`3.221491 << TH7`** (`gap = +0.09618`).
  - `Coupled_U72_in_12_3` (`(12,3)` **connected, non-block-decomposable**, naive `2q=12` fails at `4.06412`): `U_{7,2}` (`\vartheta^{1/7}=3.269230`) yields **`Thm P1-W3.1 UB = 3.289326 << TH7`** (`gap = +0.02834`), independently certified via ONE full-$7^9$-FFT sweep of the explicit lifted tensor-product kernel $d_{\mathrm{lift}}(e) = d_{U_{7,2}}^*(e_{0..6}) c_0^{\mathrm{wt}(e_{7..11})}$ (`3.289326`, zero solver trust).
- **Exact `2q=12` `G26` Finite-$n$ Scaling at $\kappa = 1/3$ (`n = 6, 9, 12`):**
  - Exact `W2-19` Hoffman clears $\vartheta_7$ at **all 3**: `n=6: 3.23113`, `n=9: 3.24675`, `n=12: 3.27442 < 3.31767`.
  - **Honest Autopsy:** Empirical `rho12_root` **grows** with $n$ (`0.840 -> 1.322 -> 1.863`), pushing per-coordinate factor `rho12_root^{1/n}` from `0.97134 -> 1.03155 -> 1.05321`, exceeding the asymptotic `2q=12` budget `TH7 / 3.25565 = 1.01905` (`2q=12_UB`: `3.313 -> 3.390 -> 3.456`). Thus uncentered finite-$n$ `2q=12` moments suffer non-Gaussian Cayley overlap growth, whereas exact `W2-19` Hoffman stays strictly below $\vartheta_7$.

### 3. Honest Failure / Autopsy & Lean-4 Tier-I Gap Blueprint
- **Tier-I Ready Now:** `R1` ($\kappa > \kappa_c = 0.383701$, volume) and `R2` (subcode-bearing codes via `Thm P1-W3.1`).
- **Remaining Open Gaps for Global $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:**
  - *Gap A:* Uniform proof of `W2-19` spectral gap $|\lambda_{\min}(A_U)| \le D^{1/2+o(1)}$ (or subcode-free `rho_{12} = exp(o(n))`) for connected subcode-free codes in $\kappa \in (0.203, 0.384]$.
  - *Gap B:* Uniform lower bound on the code-adaptive `G66(b)` gap (which requires `k_ne >= 2` / `wt >= 8` non-edges and is only `4e-7..4e-6` at `n=12`) on Lovász-saturated $\kappa \le 0.25$ active-free codes. *(Subtlety preserved cleanly: because $\Theta_{\mathrm{lin}}(C_7) = \sup_{n, U} \alpha(G_U)^{1/n}$, a uniform bound $\vartheta'(G_U)^{1/n} \le \vartheta_7 - \varepsilon$ over all $(n, U)$ rigorously bounds $\Theta_{\mathrm{lin}}(C_7)$ without falsely invoking `G3`-submultiplicativity of $\vartheta'$.)*

### 4. Proposed Wave 3 Seal & Wave 4 Mutation
- **Proposed Seal (`MS-W3-P1-UnifG66b`):** Permanently retire uniform ambient-type low-weight (`k_ne=1, wt<=7`) `G66(b)` bulk non-edge damping (`0/4` improve, `unif_z >= +0.970` across all `7/7` codes; `Thm S24/S26` confirmed).
- **Wave 4 Mutation (`P1-H1.v4`):** Lean-4 formalization of `Thm P1-W3.1` + `R1` volume bound (`Theta_lin` partial theorem), plus analytical attack on Gap A via **centered/trace-subtracted `W2-19` Cayley expander bounds** (bypassing uncentered `rho_{12}` finite-$n$ inflation) and **subcode-free $\kappa = 0.25$ `d^*`-scaling** of global `k_ne >= 2` `G66(b)` gaps (`n = 8, 12, 16`).

---

## Hypothesis 2: `P1-H2.v3` — Shift-Quotient $Q_{343} = C_7^{\boxtimes 4} / \langle(1,2,3,1)\rangle$ `Z_Gal` Quartic SOS & Coupled `Active A_4` Analysis

### 1. Statement & Target Mechanism
Construct the exact `343`-coset shift-quotient `Z_Gal` basis + quartic binary-idempotence SOS functional $Q_{\mathrm{idem}} = \frac{1}{|I|}\sum_x (g_Z(1-g_Z))^2 = Q_{\mathrm{idem},Z} + Q_{\mathrm{spill},A}^{(\mathrm{unw})}$ (calibrated to `G1 = 0` on $C_5^{\boxtimes 4}$ shift quotients), ingest Plane 2's `#36` `Las_2^+(Q_343)` handoff ([p2_w3_phaseA_shift_las2.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseA_shift_las2.json)), and resolve Plane 2's `4.84%` rank-1 `Q_idem` dual-trace capture wall by testing coupled `Z*Z` + `Z*A` (`b0_3pt`) active channels and full vs projected Clarabel `Las_2^+` SDPs.

### 2. Certified Quantitative Results (`p1_w3_phaseA_handoff.json` & `p1_h2_v3_results.json`)

#### A. Exact Shift-Quotient Geometry, `G1 = 0` Calibrations, & Plane 2 `Q_343` Cross-Audit
- **`Q_343^{(1)} = C_7^4 / <(1,2,3,1)>`:** `N=343`, `deg=80`, `K_ne=262` (`131` pairs), `|Stab_B4|=4` (`72` `y_2`-orbits, `100` `chi`-orbits, `|A|=88`, `|Z|=254`, `|Z_Gal|=108`), `S27(b)`-tight `theta = theta' = 17.307456 = TH7^4/7`. Order-8 backup `Q_343^{(2)} = C_7^4 / <(1,1,2,2)>` (`|Stab_B4|=8`, `45` `y_2`-orbits, `64` `chi`-orbits, also `S27(b)`-tight) directly enabled Plane 2's `#41` exact proof $\alpha(Q_{343}^{(2)}) = 14$.
- **Exact `G1 = 0` Shift Calibrations:** `C_5^4 / <(1,2,1,2)>` (`C5^4_lin25`) and `C_5^4 / <(0,0,1,2)>` (`C5^4_nonlin25`) hit `Q_idem = 1.52e-32` / `1.16e-32` and `Q_2ZA_A = Q_onI_def = 0.00e+00`.
- **Independent Cross-Audit of Plane 2's `72` `y_2*` Orbits on `Q_343^{(1)}` (`#36`):** Reconstructed 343-vertex `y_2*(x)` via exact 3D FFT: `dc_q = 14.98740 (7x = 104.912)`, `min_yhat = +0.03608 > 0`, Lovász conservation error `4.44e-15`, `EA_b1_q = 8.82926 (7x = 61.8048 = 7.611x fl_dc)`.
- **Complementary-Slackness Mechanism Exposed:** Plane 2's dual `Z*` concentrates **`87.16%`** of non-DC `AZ_4pt` on `n_2 in {0, 1}` (`44/343` chars), crushing primal spectral energy on `n_2 = 0` down to **`1.73%`** of `EA_b1` and forcing **`81.69%`** of `EA_b1` into high-`n_2` (`n_2 = 2, 3, 4`; `47.25%` in `n_2 = 3` alone) and `64.29%` into `wt_4 = 4`.
- **3-Channel Active Identity** ($\hat{f}_A = \widehat{g_Z^2} + 2\widehat{g_Z f_A} + \widehat{f_A^2}$ on `A`, error `< 1e-11`): On `C7^4_shift(105)`, `fA_L2 = 0.06308`, `Q_ZZ_A = 0.04412` (`70.0%`), `Q_2ZA_A = 0.00392`, `Q_AA_A = 0.00004`, `Q_onI_def = 0.00576`.

#### B. `Thm P1-W3.2` (Exact Clarabel High-Rank Parity Wall & Strict `Las_2^+` Quartic Floor Breaking on `C_7^2`)
Exact `B_2`-symmetric Clarabel SDPs on `C_5^2` (`G1 = 0`: all 6 rungs `= 5.000000`, all 4 fixed-`s=5` minima `= 0.000000`) and `C_7^2` (`N=49, 237` vars, `min_eig >= -4.1e-8`, `cp.OPTIMAL` zero warnings):

| Rung (`C_7^2` Subspace Projection of `M_core(chi)`) | Max `N * y_0` | Gap Below $\vartheta_7^2 = 11.006916$ | Share of Full `Las_2^+` Gap |
|---|---:|---:|---:|
| `R1_Las1` (`[e_0]`, 2-pt Lovász/Schrijver) | `11.006917` | `0.000000` | `0.0%` |
| `R2_Rank1_Qidem` (`[e_0, w_ZZ]`, rank-1 quartic SOS) | **`11.006916`** | **`0.000000`** | **`0.0%`** |
| `R3_Rank2_Coupled_ZZ_fZ` (`[e_0, w_ZZ, w_fZ]`, adding `Z*A` `b0_3pt`!) | **`11.006916`** | **`0.000000`** | **`0.0%`** |
| `R4_ActiveA_FullBlocks` (full `M(chi)` on `A` ONLY, `Las_1` on `Z_0`) | **`10.029338`** | **`+0.977578`** | **`97.9%`** |
| `R5_Z0_FullBlocks` (full `M(chi)` on `Z_0` ONLY, `Las_1` on `A`) | **`10.073135`** | **`+0.933781`** | **`93.5%`** |
| `R6_Full_Las2` (full `Las_2^+(C_7^2)`) | **`10.008583`** | **`+0.998333`** | **`100.0%`** |

- **Reverse Direction (Fixed `s = 10` on Full `Las_2^+(C_7^2)` — Unifying with Plane 2 `#41` `Thm P2-W3.3` on `Q_343`!):**
  - `min Q_idem = +0.061016` (`80.1%` of witness `0.076138`; Plane 2 `#41` on `Q_343^{(1)}`: `>= +0.037599`, `>= 61.0%`!)
  - `min Q_spill_A^(beta=1) = +0.031605` (`79.1%` of witness `0.039977`; Plane 2 `#41`: `>= +0.020039`, `>= 62.7%`!)
  - `min Q_onI_def = +0.007850` (`55.9%` of witness `0.014054`)
  - `min EA_b1 = 1.402966` (`2.787x` floor; Plane 2 `#41`: `>= 3.8084x` floor on `Q_343^{(1)}`!)

#### C. Honest `Rule #1` Tensor-Power Decay Screen (`I_2^{\boxtimes k}`, $k = 1, 2, 3$)
- `EA_b1 / floor` **grows** (`3.974x -> 4.541x -> 5.232x`), **HOWEVER** per-vertex uncompensated quartic/defect functionals **decay** monotonically as $k$ increases (`Q_idem`: `0.07614 -> 0.04611 -> 0.01732`; `Q_spill_b1`: `0.03998 -> 0.03176 -> 0.01381`; `Q_2ZA_A`: `0.02776 -> 0.00108 -> 0.00004`; `Q_onI_def`: `0.01405 -> 0.00306 -> 0.00043`) because $|A|/7^d = (5/7)^d \to 0$ drives $g_Z \to f$ in $L^2$.

### 3. Honest Failure / Autopsy
`R2` and `R3` prove decisively that **low-rank (`rank <= 3`) `G1 = 0` quartic SOS projections of `(f, g_Z)` cannot beat $\vartheta_7^2$ even on `C_7^2`** (`gap = 0.000000`), fully explaining Plane 2's `#36/#41` `4.84%–5.02%` trace-capture wall on `Q_343`. Breaking Lovász requires **high-rank** `Active A` (or `Z_0`) moment blocks (`97.9%` from `Active A` alone on `C_7^2`!). Furthermore, `Rule #1` shows raw `Q_idem` decays like $(5/7)^d$, so any scalable quartic functional must carry explicit $(7/5)^d$-type active-shell normalization AND stay coupled to high-rank `n_2 = 0, 1` `Active A` channels.

### 4. Proposed Wave 3 Seal & Wave 4 Mutation
- **Proposed Seal (`MS-W3-P1-LowRankQidem`):** Permanently retire standalone low-rank (`rank <= 3`) `Q_idem` / `(w_ZZ, w_fZ)` quartic SOS cuts as standalone $\vartheta$-breaking upper bounds (`0.000000` break even on `C_7^2`; `4.84%–5.02%` trace capture on `Q_343`; `Q_idem` decays under `Rule #1`).
- **Wave 4 Mutation (`P1-H2.v4`):** Couple directly with Plane 2's Wave 4 `B_4`-symmetric unrestricted `C_7^4` (`2,401` verts) `Las_2^+` via **full-rank `Active A_4` (`n_2 = 0, 1` shell ONLY)** block reduction — exploiting our `R4` (`97.9%`) + Plane 2's `87.2%` `AZ_4pt` discovery to slash `Las_2^+(C_7^4)` character blocks by `~8x` while checking whether `Active_A4(n_2 <= 1)` breaks $\vartheta_7^4 = 121.152$ on unrestricted $C_7^{\boxtimes 4}$!

---

## Preserved Open Path: Shift-Coupled Multi-Box `(5,3)` Overlap (`p1_open_multibox53_results.json`)

### 1. Statement & Target Mechanism
Strictly outside single-box `MS-W1-5` (`r=1` breached at `12.714 > TH7^2 = 11.006916`), test whether simultaneous $r$-projection averaged box kernels $W_r(x) = \frac{1}{r}\sum_{t=1}^r d_3(\pi_t(x))$ (`r=2, 5, 10` coordinate projections + complementary linear pair + 2-origin overlap $B(0) \cup B(v)$) suppress maximum integer independent-set local load below $\vartheta_7^2 = 11.006916$ (strictly scoped as a finite-5D $\alpha(C_7^5)$ diagnostic, never `G3`-sound on $\Theta(C_7)$; calibrated to `G1 = 5.000000` on `C_5^4` `r=6`).

### 2. Certified Quantitative Results (Exact Zero-Edge Verified in $C_7^5$, 1T OR-Tools CP-SAT)

| Multi-Box `(5,3)` Family | `|supp|` | Phase A Greedy+LS | Phase B 1T CP-SAT Integer IS Load (`|J|`) | Implied $\vartheta_7^3 \cdot \text{Val}$ vs $\vartheta_7^5 = 401.94$ | Breaches $\vartheta_7^2 = 11.006916$? |
|---|---:|---:|---:|---:|:---:|
| `r2_coord_comp` (`(0,1,2),(2,3,4)`) | `2,160` | `10.8370` | **`12.615324`** (`|J|=122`) | `460.68 > 401.94` | **YES (`+1.608`)** |
| `r5_coord_cyclic` (5 cyclic triples) | `3,780` | `10.5976` | **`11.692937`** (`|J|=153`) | `426.99 > 401.94` | **YES (`+0.686`)** |
| `r10_all_C53` (ALL 10 $\binom{5}{3}$ triples) | `5,940` | `10.6567` | **`11.566939`** (`|J|=199`) | `422.39 > 401.94` | **YES (`+0.560`)** |
| `two_origin_B0_U_B11120` ($B(0) \cup B(v)$) | `1,792` | `10.5449` | **`11.877124`** (`|J|=76`) | `433.72 > 401.94` | **YES (`+0.870`)** |
| `r2_linear_triv_ker` (non-coord, $K_1 \cap K_2=\{0\}$) | `2,492` | `52.1256` | **`52.1256`** (`|J|=160`, Phase A) | `1903.5 >> 401.94` | **YES (`+41.12`)** |

### 3. Honest Failure / Autopsy & Proposed Wave 3 Master Seal
- **Autopsy (Why Phase A Greedy Fooled, and How 2-Stage CP-SAT Settled It):** Phase A's greedy + 1-out LS stalled at `10.54–10.84 < 11.0069` because packing a dense `1`-bad-coord shell (`1,620` verts, `~10.00` load alone) simultaneously with a mutually compatible `2`-bad-coord shell (`+1.57` load) requires global combinatorial coordination. Exact 2-stage `1T` CP-SAT (`1`-bad-coord shell $\to$ `OPTIMAL` free `2`-bad-coord shell) constructively breached $\vartheta_7^2 = 11.006916$ across **`5/5` multi-box families** (zero-edge verified in `C_7^5`)! Moreover, analytically any 2-pt `Las_1` relaxation of $W_r$ is floored identically at $\vartheta_7^2$ by the ambient Lovász optimal $y_{\mathrm{cond}}^*$.
- **Proposed Wave 3 Master Seal (`MS-W3-P1-MultiBox53`):** Permanently retire **ALL** `(5,3)` averaged multi-box and 2-origin overlapping Lovász-projection local-load bounds (extending `MS-W1-5` from single-box to all linear/coordinate multi-box averages $W_r$ and overlapping boxes $B(0) \cup B(v)$).
