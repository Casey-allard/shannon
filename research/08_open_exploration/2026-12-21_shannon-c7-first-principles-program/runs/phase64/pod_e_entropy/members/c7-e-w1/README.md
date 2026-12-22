# c7-e-w1 — Phase 64: I_q, H−L, R2, R_phi and I_q/R_phi for known crystals n3–n24

| Field | Value |
| :--- | :--- |
| Member | `p64-w1` (assigned to slot `c7-e-w1`, replacing unavailable `c7-e-w1`; Pod E, lead `c7-pod-e`, Phase 64 task-251) |
| Target | Locate exact prior I_q definition and HminusL; compute I_q, H−L, R2, Rphi, target, Ea, RJ, Rfull and ratios I_q/Rphi, (H−L)/Rphi for all known n3–n24 crystals plus locatable n9 local variants; test trend/boundedness |
| Status | **Complete finite catalog: 32 crystal rows (24 brief/record/additive crystals + 8 n9 local/additional variants).** Exact trie evaluator recomputation matches phase54/phase63 saved values to 0.0 difference; direct joint-distribution check for n3/n6/n9/n12 confirms I_q=2H(p)−H(q). **I_q/Rphi range 17.705752–21.496772; maximum 21.496772365 tied at n12 D153 newest and n24 D153² (difference 1.0e−13); low outlier n9 best-R2 17.705752. No unbounded growth in n3–n24; best-per-n rises n3→n12 then plateaus ~21.23–21.50.** No dimension-free bound/TRMI theorem proved; no unconditional Theta claim; EOH out of scope |
| Corridor | unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954` |

Artifacts: [README.md](README.md), [submission.json](submission.json), `scripts/` (catalog_iq.py, verify_direct.py, make_table.py + copied trie21.py, phi_collision.py, entropy_lib.py), `outputs/` (catalog_iq.json, table_iq.json, table_iq.md, table_iq.csv, direct_joint_check.json, prior_comparison.json, catalog_run.log, direct_joint_run.log).

---

## 0. Outcome in one screen

1. **Exact prior I_q located and reconciled.** In `runs/phase60/pod_v_verify/c7-v-w1/shannon_calib/entropy.py` (`trmi_eoh_margins`, lines 247–283), `I_q = 2 H_p − H_q`, where `q(x,y)=p_x p_y W_s(x,y)/m_n(s)` is the joint law induced by a rational row distribution `p` and the strong-power channel `W_s^{\otimes n}`. The audit scripts state the equivalent form `I_q = E_q[a] ln u − ln m` (`audit_boundary_trmi_counterexample.py` line 80) and `I_q/n = Λ ln u_1 + ln θ` at `s=u_1` (`audit_weak_trmi_linear_K.py` lines 14/54). `entropy_lib.features` computes `Iq=(q*log(W/m)).sum()` and `HYX=H−Iq`. The Phase-56 synthesis uses the separate uniform-X quantity `I(X;Y)=n(ln7−h_row)=.889492161n`; both are reported below.
2. **Exact identity for uniform crystals** `p=uniform on K^\perp` (M=7^{n−r} states):
   `m=p^T W_u^{\otimes n}p=Z/M`, `Z=Σ_{d∈D}u^{|d|}`, `D=K^\perp∩{0,±1}^n`;
   `H(p)=(n−r)ln7`; the trie distribution `r(d)=u^{|d|}/Z` is the conditional increment law `P(Y−X=d|X)`, so `ΣEH=H(r)=H(Y|X)` and
   **`I_q = H(p) − H(r) = (n−r)ln7 − HminusL − target = n ln θ − target`**
   (the last equality uses `m=θ^{-n}`, verified for all rows to ≤1.4e−14).
   Also **`HminusL = ΣEH − target = ln Z = H(p) − n ln θ`**. All 32 catalog rows have rank `r=n/3`, hence `HminusL = n δ0` with `δ0=(2/3)ln7−ln θ=.098011545123484` exactly (numerically constant to 1e−15).
   Note the brief's parenthetical "H(X)=ΣEH (for uniform p_q=n ln7)" is not literally the trie quantity: ΣEH is the entropy of the trie increment/conditional law; numerically HminusL=ΣEH−target=H(p)−n lnθ. Example n9 C1: ΣEH=2.590563834, target=1.708459928, H(p)=6ln7=11.675460894, n lnθ=10.793356988, I_q=9.084897060.
3. **Ratios.** Prior `I_q/Rphi` ∈ **[17.705752, 21.496772]** over the 32 rows; max **21.496772365** tied at `n12_D153_newest` and `n24_D153sq_newest`. `(H−L)/Rphi` ∈ **[1.708075, 2.103672]**, max at the same two rows. Both ratios are positive and empirically plateau around **21.50** (I_q/Rphi) / **2.104** ((H−L)/Rphi) for n≥12; no unbounded trend in n3–n24. **Finite-catalog observation only; not a proof of dimension-free boundedness or of weak TRMI.**

---

## 1. Exact definitions and formulas

### 1.1 Prior I_q / TRMI definitions (sources located)

- `runs/phase60/pod_v_verify/c7-v-w1/shannon_calib/entropy.py` lines 215–225: `q_distribution(p,n,s)` gives `q(x,y)=p_x p_y W(x,y)/m_n(s)`; lines 247–283: `trmi_eoh_margins` computes `Hp=H(p)`, `Hq=H(q)`, **`Iq = 2*Hp - Hq`**, `Delta=(Hp+log m)/n`, `Lambda=E_q[a]/n`, and TRMI margin `G_trmi = Delta − Iq/(8n)`. (Interval-certified at rational `p,s`.)
- `runs/phase60/pod_v_verify/c7-v-w1/scripts/audit_boundary_trmi_counterexample.py` line 80: **`Iq = Eqa*ud.ln() - md.ln()`** = `E_q[a] ln u − ln m`.
- `runs/phase60/pod_v_verify/c7-v-w1/scripts/audit_weak_trmi_linear_K.py` lines 14, 54: **`Iq/n = Lambda ln u1 + ln theta`**; formulas recorded as `H_p=(n−k)ln7`, `m=theta^{-n}`, `Iq=E_q[a] ln u − ln m`.
- `runs/phase60/pod_v_verify/c7-v-w1/shannon_calib/entropy_lib.py` `features`: `Iq=(q*log(W/m)).sum()`, `Hq=-Σq log q`, `HYX=H−Iq`, plus `IXa` etc.
- `runs/phase63/pod_e_entropy/members/c7-e-w1/scripts/trie21.py` `trie_eval`: returns `Ea`, `target=Ea*ln(1/u)`, `HminusL=EH.sum()−target`, `R2=EL.sum()−target`, `R_phi=EP.sum()−target`, `R_J=sum(−ln EC)−target`, `R_full=−ln C_full−target`.
- `PHASE56_SYNTHESIS.md`: uniform-X mutual information `I(X;Y)=n(ln7−h_row)=.889492161n`; we record it as `I_q_full_uniform`.

### 1.2 Uniform-crystal reduction (derived and verified)

For `K` an r×n matrix over F7, take `p(x)=1/M` on `C=ker K`, `M=7^{n−r}`. Let
`D=C∩{0,±1}^n`, `W_d=u^{|d|}`, `Z=Σ_{d∈D}W_d`, `r(d)=W_d/Z`, `Ea=Σ|d|W_d/Z`.
Then:
- `m=p^T W_u^{\otimes n}p = (1/M^2)Σ_{x,y∈C}u^{a(x,y)} = Z/M` (for each `d∈D` there are M starting x).
- `H(p)=ln M=(n−r)ln7`.
- `q(x,y)=p_xp_yW(x,y)/m=W_d/(MZ)` with `y=x+d`, so `P(d|X)=W_d/Z=r(d)`; `H(Y|X)=H(r)=ln Z+Ea ln(1/u)=ln Z+target=HminusL+target`.
- `I_q=2H(p)−H(q)=H(p)−H(Y|X)=(n−r)ln7−HminusL−target`.
- `I_q=E_q[a]ln u−ln m=−target−ln(Z/M)=−target+(n−r)ln7−HminusL`.
- For all 32 crystals `m=θ^{-n}` (equivalently `ln Z=(n−r)ln7−n lnθ`), giving `I_q=n ln θ−target` and `HminusL=H(p)−n lnθ`. All are verified in `catalog_iq.json` fields `ln_m`, `ln_m_expected_minus_n_ln_theta`, `max_abs_consistency_dev`.

### 1.3 Ambiguity: two mutual informations

- **Prior `I_q` (primary column in tables):** `I_q(p)=2H(p)−H(q)=E_q[a]ln u−ln m` for the crystal's `p=uniform on K^\perp`. This is the quantity used in `entropy.py` and the weak-TRMI audits. For our crystals `I_q/n` is 1.0015–1.0492 (decreasing with n).
- **Uniform-X mutual information (secondary):** `I_q^{full unif}=n(\ln7−h_row)=.889492161n`, where `h_row=1.056417988` is the entropy of the normalised single-coordinate channel row `(1,u,u)/(1+2u)`. This is the `I(X;Y)` of Phase 56; it ignores the crystal support/rank reduction. Recorded as `I_q_full_uniform` and `I_q_full_uniform_over_Rphi` in `table_iq.json` (range of the latter: [15.501433, 19.091629]).

---

## 2. Catalog — brief/record/additive crystals

| name | n | r | D | Ea | target | HminusL | R2 | Rphi | RJ | Rfull | I_q | I_q/Rphi | (H-L)/Rphi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n3_line_L123 | 3 | 1 | 3 | 0.764247963 | 0.450037047 | 0.294034635 | 0.081251211 | 0.152490663 | 0.081251211 | 0.081251211 | 3.147748616 | 20.642238 | 1.928214 |
| n6_Rphimin | 6 | 2 | 11 | 1.770391558 | 1.042517386 | 0.588069271 | 0.171954790 | 0.296847404 | 0.145891019 | 0.048171111 | 6.153053940 | 20.728003 | 1.981049 |
| n6_R2min_orbit | 6 | 2 | 11 | 1.770391558 | 1.042517386 | 0.588069271 | 0.021955432 | 0.327422050 | 0.002677382 | 0.048171111 | 6.153053940 | 18.792424 | 1.796059 |
| n6_Kstar | 6 | 2 | 11 | 1.770391558 | 1.042517386 | 0.588069271 | 0.030747108 | 0.328194578 | -0.020398120 | 0.048171111 | 6.153053940 | 18.748189 | 1.791831 |
| n6_leadK | 6 | 2 | 13 | 2.012287189 | 1.184960678 | 0.588069271 | 0.190253473 | 0.328820051 | 0.105648767 | -0.065347001 | 6.010610648 | 18.279331 | 1.788423 |
| n9_C1_Rphimin | 9 | 3 | 41 | 2.901287858 | 1.708459928 | 0.882103906 | 0.261451488 | 0.429682791 | 0.202629573 | -0.047144443 | 9.084897060 | 21.143265 | 2.052919 |
| n12_D153_newest | 12 | 4 | 153 | 4.029036883 | 2.372549158 | 1.176138541 | 0.334066367 | 0.559088280 | 0.251794567 | -0.144404680 | 12.018593493 | 21.496772 | 2.103672 |
| n12_D153_phase60base | 12 | 4 | 153 | 4.034708078 | 2.375888712 | 1.176138541 | 0.343297149 | 0.565016543 | 0.257369187 | -0.147573450 | 12.015253939 | 21.265314 | 2.081600 |
| n12_D153_permIntermediate | 12 | 4 | 153 | 4.034708078 | 2.375888712 | 1.176138541 | 0.339274191 | 0.564248133 | 0.255703782 | -0.147573450 | 12.015253939 | 21.294273 | 2.084435 |
| n12_D141_old | 12 | 4 | 141 | 3.812281432 | 2.244909978 | 1.176138541 | 0.341589236 | 0.569253308 | 0.268343231 | -0.047301849 | 12.146232673 | 21.337131 | 2.066108 |
| n12_D171_R2neg | 12 | 4 | 171 | 4.128111493 | 2.430890491 | 1.176138541 | -0.091654325 | 0.631184167 | -0.154220326 | -0.200704187 | 11.960252160 | 18.948910 | 1.863384 |
| n12_D149_R2neg | 12 | 4 | 149 | 3.931516900 | 2.315123286 | 1.176138541 | -0.012314902 | 0.658238108 | -0.053207557 | -0.096185112 | 12.076019365 | 18.345974 | 1.786798 |
| n15_new_D153xline | 15 | 5 | 459 | 4.793284847 | 2.822586205 | 1.470173177 | 0.415317578 | 0.711578943 | 0.333045779 | -0.063153469 | 15.166342109 | 21.313647 | 2.066072 |
| n15_old_D141xline | 15 | 5 | 423 | 4.576529395 | 2.694947025 | 1.470173177 | 0.422840447 | 0.721743971 | 0.349594442 | 0.033949362 | 15.293981289 | 21.190314 | 2.036973 |
| n18_new_D153xK6min | 18 | 6 | 1683 | 5.799428441 | 3.415066544 | 1.764207812 | 0.506021157 | 0.855935685 | 0.397685587 | -0.096233569 | 18.171647433 | 21.230155 | 2.061145 |
| n18_old_n9C1sq | 18 | 6 | 1681 | 5.802575717 | 3.416919857 | 1.764207812 | 0.522902975 | 0.859365582 | 0.405259146 | -0.094288885 | 18.169794120 | 21.143265 | 2.052919 |
| n18_D141xK6min | 18 | 6 | 1551 | 5.582672989 | 3.287427364 | 1.764207812 | 0.513544026 | 0.866100713 | 0.414234250 | 0.000869262 | 18.299286613 | 21.128359 | 2.036955 |
| n21_new_D153xC1 | 21 | 7 | 6273 | 6.930324742 | 4.081009086 | 2.058242448 | 0.595517855 | 0.988771071 | 0.454424141 | -0.191549123 | 21.103490553 | 21.343151 | 2.081617 |
| n21_old_D141xC1 | 21 | 7 | 5781 | 6.713569290 | 3.953369906 | 2.058242448 | 0.603040723 | 0.998936099 | 0.470972804 | -0.094446292 | 21.231129733 | 21.253742 | 2.060435 |
| n21_old_n9C1sq_x_line | 21 | 7 | 5043 | 6.566823680 | 3.866956904 | 2.058242448 | 0.604154186 | 1.011856245 | 0.486510357 | -0.013037674 | 21.317542736 | 21.067758 | 2.034125 |
| n24_D153sq_newest | 24 | 8 | 23409 | 8.058073767 | 4.745098316 | 2.352277083 | 0.668132734 | 1.118176561 | 0.503589135 | -0.288809361 | 24.037186986 | 21.496772 | 2.103672 |
| n24_D153xlinexn9 | 24 | 8 | 18819 | 7.694572705 | 4.531046133 | 2.352277083 | 0.676769066 | 1.141261734 | 0.535675352 | -0.110297912 | 24.251239169 | 21.249498 | 2.061120 |
| n24_D153xK6min_sq | 24 | 8 | 18513 | 7.569819999 | 4.457583930 | 2.352277083 | 0.677975947 | 1.152783089 | 0.543576606 | -0.048062458 | 24.324701372 | 21.100849 | 2.040520 |
| n24_K6min_pow4 | 24 | 8 | 14641 | 7.081566230 | 4.170069543 | 2.352277083 | 0.687819160 | 1.187389617 | 0.583564078 | 0.192684444 | 24.612215759 | 20.728003 | 1.981049 |

## 3. Catalog — n9 local/additional variants (phase48/49 planes + prior local crystals/orders)

| name | n | r | D | Ea | target | HminusL | R2 | Rphi | RJ | Rfull | I_q | I_q/Rphi | (H-L)/Rphi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n9_bestR2_phase54 | 9 | 3 | 39 | 2.801243956 | 1.649547815 | 0.882103906 | 0.006290759 | 0.516431575 | -0.020822570 | 0.003175785 | 9.143809173 | 17.705752 | 1.708075 |
| n9_bestR2_orderperm464045 | 9 | 3 | 39 | 2.801243956 | 1.649547815 | 0.882103906 | 0.261294197 | 0.464045191 | 0.169364809 | 0.003175785 | 9.143809173 | 19.704566 | 1.900901 |
| n9_localRphi464076 | 9 | 3 | 39 | 2.870476484 | 1.690316262 | 0.882103906 | 0.136762120 | 0.464076115 | 0.086256899 | -0.029818900 | 9.103040726 | 19.615405 | 1.900774 |
| n9_localRphi444148 | 9 | 3 | 33 | 2.684101030 | 1.580566727 | 0.882103906 | 0.266929030 | 0.444148282 | 0.228655323 | 0.067908218 | 9.212790261 | 20.742600 | 1.986057 |
| n9_leadK_plus_L3 | 9 | 3 | 39 | 2.776535152 | 1.634997725 | 0.882103906 | 0.271504684 | 0.481310714 | 0.186899978 | 0.015904210 | 9.158359264 | 19.027956 | 1.832712 |
| n9_K6min_plus_L3 | 9 | 3 | 33 | 2.534639521 | 1.492554433 | 0.882103906 | 0.253206001 | 0.449338067 | 0.227142231 | 0.129422322 | 9.300802555 | 20.698897 | 1.963119 |
| n9_Kstar_plus_L3 | 9 | 3 | 33 | 2.534639521 | 1.492554433 | 0.882103906 | 0.111998319 | 0.480685241 | 0.060853091 | 0.129422322 | 9.300802555 | 19.349050 | 1.835097 |
| n9_L3_cubed | 9 | 3 | 27 | 2.292743889 | 1.350111141 | 0.882103906 | 0.243753633 | 0.457471989 | 0.243753633 | 0.243753633 | 9.443245847 | 20.642238 | 1.928214 |

Notes:
- Phase 48/49 outputs contain n9 planes **C1** (`Rphi=.429682791149`), **n9best** (`Rphi=.516431574789`) and **localRphi444** (`Rphi=.444148282113`). Phase 48/49 evaluate the 343-coset simplex at `u1` (C1: all 343 vertices translation-equivalent; `q=uniform` gives non-crystal Rphi 6.659396 and is excluded); no distinct s-parametrized n9 minimizer family was located in those outputs. We also include the other locatable n9 local/order crystals from Phase 30/31/48/54: `n9_bestR2_orderperm464045`, `n9_localRphi464076`, `n9_leadK_plus_L3`, `n9_K6min_plus_L3`, `n9_Kstar_plus_L3`, `n9_L3_cubed`.
- The Phase-48 w4 C2 rows are an equivalent representation of Phase-54 `K9best`: independent evaluation gave zero differences in Rphi/R2/target/Ea/HminusL (`equivalence_checks` in `catalog_iq.json`).
- `n9_K6min_plus_L3` is an additional direct-sum product (using the n6 Rphi-min `K6`); the prior Phase-31 label "K6+L3" actually used the lead-K rows (`Klead`), listed as `n9_leadK_plus_L3`.
- The Phase-59 full 117,649-shear n21 scan global minimum is at `s=0`, Rphi 1.011856245252, i.e. the product `n9C1^2 ⊕ line` already listed as `n21_old_n9C1sq_x_line` (no separate crystal row). No earlier n24 crystal beyond the four additive products in the table was located in phase54/earlier outputs.

---

## 4. Ratios, trend, boundedness, outliers

### 4.1 Extrema (32 rows)

| Quantity | Min (row) | Max (row) |
|---|---|---|
| `I_q/Rphi` | **17.705752** `n9_bestR2_phase54` (n=9) | **21.496772365** `n24_D153sq_newest` and `n12_D153_newest` (tie within 1.0e−13) |
| `(H−L)/Rphi` | **1.708075** `n9_bestR2_phase54` | **2.103672323** same two rows |
| `I_q^full_unif/Rphi` | **15.501433** `n9_bestR2_phase54` | **19.091628840** same two rows |

Top prior-`I_q/Rphi` rows: n12 D153 newest **21.496772**, n24 D153² **21.496772**, n21 new D153×C1 **21.343151**, n12 D141 old **21.337131**, n15 new D153×line **21.313647**, n12 D153 permutation **21.294273**, n12 D153 phase60 base **21.265314**, n21 old D141×C1 **21.253742**, n24 D153×line×n9 **21.249498**, n18 new **21.230155**.
Low ratio rows (larger Rphi, not worst-case for an upper bound): n9 best-R2 **17.705752**, n6 leadK **18.279331**, n12 D149 **18.345974**, n6 Kstar **18.748189**, n6 R2min **18.792424**.

### 4.2 Trend by n (best Rphi crystal = minimum Rphi per n)

| n | #rows | best Rphi | Rphi/n | I_q/n | best I_q/Rphi | best (H-L)/Rphi | max I_q/Rphi | min I_q/Rphi |
|---|---|---|---|---|---|---|---|---|
| 3 | 1 | 0.152490663 | 0.050830 | 1.049250 | 20.642238 | 1.928214 | 20.642238 | 20.642238 |
| 6 | 4 | 0.296847404 | 0.049475 | 1.025509 | 20.728003 | 1.981049 | 20.728003 | 18.279331 |
| 9 | 9 | 0.429682791 | 0.047743 | 1.009433 | 21.143265 | 2.052919 | 21.143265 | 17.705752 |
| 12 | 6 | 0.559088280 | 0.046591 | 1.001549 | 21.496772 | 2.103672 | 21.496772 | 18.345974 |
| 15 | 2 | 0.711578943 | 0.047439 | 1.011089 | 21.313647 | 2.066072 | 21.313647 | 21.190314 |
| 18 | 3 | 0.855935685 | 0.047552 | 1.009536 | 21.230155 | 2.061145 | 21.230155 | 21.128359 |
| 21 | 3 | 0.988771071 | 0.047084 | 1.004928 | 21.343151 | 2.081617 | 21.343151 | 21.067758 |
| 24 | 4 | 1.118176561 | 0.046591 | 1.001549 | 21.496772 | 2.103672 | 21.496772 | 20.728003 |

Observations:
- **No unbounded growth in n3–n24.** Best-per-n `I_q/Rphi` rises from 20.642238 (n3) to a maximum 21.496772 at n12 (a ~4.1% rise), then fluctuates in 21.23–21.50 through n24. The n24 record is exactly the square of n12 D153: `Rphi` and `I_q` both double (additivity), so its ratio equals n12's to 1e−13.
- **Both numerator and denominator are ~O(n).** For record crystals, `I_q/n` declines slowly from 1.049250 (n3) to 1.001549 (n12,n24), while `Rphi/n` lies in .04659–.05083 (n12/n24 lowest .046590690). Hence the ratio behaves empirically like a nearly constant ≈21.5 rather than diverging. All `H−L/n = δ0 = .098011545123484` exactly (rank=n/3 for every catalog row), so `(H−L)/Rphi = δ0/(Rphi/n)` has the same trend/outliers (range 1.708075–2.103672).
- **Order sensitivity:** the same n9 K9best crystal has Rphi .516432 at identity order (ratio 17.706) and .464045 at order perm [6,1,0,2,3,4,5,7,8] (ratio 19.705). Ratio is an order-dependent observable; the relevant worst case is the smallest Rphi order at each n.
- **Outliers:** the only distinct high outliers are the n12 D153 newest record and its square n24 D153² (tie 21.496772), about 0.7–1.3% above the n15–n21 plateau; n21 new (21.343151), n12 D141 old (21.337131), n15 new (21.313647) follow. Low outliers are n9 best-R2 (17.706) and n6 leadK (18.279). No ratio is zero/negative and no crystal has Rphi≤0; R2 is negative at D171 (−.091654) and D149 (−.012315) while Rphi stays positive; Rphi≤HminusL holds for all rows (minimum gap .141544 at n3).
- **Simple regressions (descriptive only):** best-per-n `ratio ≈ 20.684874 + 0.036250 n`; versus `ln n`: `20.174994 + 0.412203 ln n`; all 32 rows: `19.081533 + 0.099633 n`. These are dominated by the n3→n12 rise and do not establish a functional law or boundedness.

### 4.3 Conditional weak-TRMI bridge (no overclaim)

- Since `phi(C)≤H(next|prefix)` pointwise, `Rphi≤ΣEH−target=HminusL=nΔ` for every crystal (verified: all 32 rows).
- **If** one could prove a dimension-free constant `C` with `I_q ≤ C Rphi` for every window candidate/minimizer, then `HminusL ≥ Rphi ≥ I_q/C`, i.e. `Δ ≥ (1/C)(I_q/n) = weak TRMI(1/C)`. Using the catalog max `C=21.496772` would correspond to `β=1/C=0.0465186`.
- **This is not proved.** The catalog only supplies 32 finite uniform-on-code crystals; it does not bound all distributions/minimizers or all n. Positivity `Rphi>0` alone does not imply a uniform ratio bound unless a quantitative lower bound `Rphi ≥ I_q/C` (or at least `Rphi ≥ c n`) is proved; a hypothetical sequence with Rphi positive but `Rphi/n→0` would make I_q/Rphi unbounded. No Rphi≤0 was found; no weak-TRMI theorem, no unconditional Θ claim. The 21.5 plateau is finite-n empirical evidence, not a dimension-free proof.

---

## 5. Verification and reproduction

- `scripts/catalog_iq.py` (wall 6.05 s) recomputed all 32 rows with the exact `trie21.trie_eval` evaluator (`check_hit=True` for n≤21; n24 products reuse phase63 brute-hitting evidence). Rank over F7 and all consistency identities checked; max absolute consistency deviation **1.42e−14**; `outputs/catalog_run.log`.
- Exact match to prior saved outputs: `outputs/prior_comparison.json` — fields Ea/target/R2/Rphi/RJ/Rfull/HminusL versus Phase-63 w1 factors/products and Phase-54 phi_g_eval are **all exactly 0.0** difference; rounded brief hints agree within 1.35e−10.
- Independent direct joint check `scripts/verify_direct.py` → `outputs/direct_joint_check.json`: enumerates `C=ker K`, `D=C∩{0,±1}^n`, forms `q(x,y)=u^{|d|}/(MZ)` and sums `−q ln q` directly. For n3/n6 full pair sums give `I_q=2H(p)−H(q)` matching the formula to ≤3.8e−12 (floating accumulation); for n9 (M=117649) and n12 (M=5764801) the exact multiplicity-M reduction matches to ≤1.8e−15. Joint sum=1 and marginals uniform to ≤3.5e−18 in the full-pair cases.
- `scripts/make_table.py` writes `outputs/table_iq.json`, `.md`, `.csv`; `catalog_iq.json` retains full EC/EL/EH/Ephi level arrays, per-row consistency deviations, K matrices, provenance and summary.
- No pycache/network/installs/git; writes only this member directory.

## 6. Limits / handoff

- Finite catalog of 32 crystals n3–n24 (not exhaustive over subspaces/orders or all n; no global minimizer proof for Rphi; all values float64 from exact two-level φ evaluator).
- Exact formulas and numbers: `I_q = n lnθ − target = (n−r)ln7 − HminusL − target`; `HminusL=ln Z=H(p)−n lnθ`; `target=Ea ln(1/u)`.
- Max observed `I_q/Rphi` **21.496772365** tied at n12 D153 newest and n24 D153²; min **17.705752** at n9 best-R2; best-per-n trend plateaus near 21.5 after n12. No unbounded growth observed, but no dimension-free boundedness theorem; `I_q≤C Rphi` would imply weak TRMI(1/C) only if proved uniformly, with catalog `1/C≈.04652`; do not claim the TRMI theorem from finite evidence. Corridor unchanged; no unconditional Theta claim; EOH out of scope.
