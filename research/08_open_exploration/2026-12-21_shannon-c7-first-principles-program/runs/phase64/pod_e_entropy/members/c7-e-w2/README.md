# c7-e-w2 / p64-w2 — Phase 64: independent I_q, H−L, R2, R_phi and ratio I_q/R_phi at known R_phi crystals n3–n24

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`) |
| Phase | 64 (`task-251`, timeline `tree-6be26c8968d658d3`) |
| Target | Independently locate/define `I_q`, recompute `I_q, H−L, R2, R_phi` for known crystals n3–n24 and n6/n9 variants; test dimension-free boundedness of `I_q/R_phi`; adversarial small-`R_phi` and coset-`q` checks; assess implication `R_phi>0 + (I_q≤C R_phi) ⇒ weak TRMI` |
| Status | **COMPLETE normally** (all scripts run under pinned `python3 -B -W error`, CUDA hidden, wall ≤5 s + 3.5 s). 26 catalog entries independently re-evaluated; **all saved values reproduced** (max |Δ| `1.34e−10` at one n9 local point whose prior reports themselves differ at ~1e−10; all other entries ≤`1.22e−12`). Identities hold to `7.1e−15`. **I_q/R_phi ∈ [17.7058, 21.4968] across all 26 known crystals; no unboundedness/outlier observed; worst is newest n12 D153 (and n24 D153²), not small-R_phi n3/n9.** Finite evidence only; no all-n proof, no unconditional Θ claim; EOH out of scope. |
| Corridor | unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954` |

---

## 1. Exact definitions located in prior work

From `runs/phase60/pod_v_verify/c7-v-w1/shannon_calib/entropy.py`
(`trmi_eoh_margins`) and `runs/phase48/pod_v_verify/c7-v-w1/scripts/audit_weak_trmi_conditional.py`:

- `W_s(x,y)=s^{a(x,y)}` with `a(x,y)=# coordinates where x_i≠y_i` in C7 (0 for equal, s for ±1 adjacent);
- `p` a distribution on `Z_7^n`, `m=p^T W_s p`, `q(x,y)=p_x p_y W_s(x,y)/m`;
- `H_p=H(p)`, `H_q=H(q)`, **`I_q = 2 H_p − H_q`** (entropy.py `Iq = 2*Hp - Hq`);
- `Ea=E_q[a]`, `Λ=Ea/n`, `Δ=(H_p+ln m)/n`;
- **weak TRMI(β):** `n Δ_n(s;p) ≥ β I_q(s;p)` for all `n`, `s∈[u1,3/5]`, global minimizers (phase-7 synthesis / audit script). Entropy.py checks the β=1/8 margin `Δ − I_q/(8n)`;
- conditional theorem (phase-7 / audit script): if one uniform `β>0` satisfies this, then `Θ(C7) ≤ θ exp(−∫_{u1}^{3/5} x_β(s) ds/s) < θ`.

At `s=u1=1/(2cos(π/7))`, a hitting linear code `K≤F7^n` (every nonzero codeword has a coordinate in `{3,4}`) with `p` uniform on `H=K^⊥` is an exact global minimizer with `m=θ^{-n}`. Then:

- `q(x,x+d)=|H|^{-1} P_D(d)`, where `D={d∈{0,±1}^n: Kd≡0 (mod 7)}`, `P_D(d)=u1^{wt(d)}/Z`, `Z=Σ_{d∈D}u1^{wt(d)}`;
- `H_p=(n−rank)ln7`, `H_q=H_p+H(P_D)`, hence

  **`I_q = (n−rank) ln7 − H(P_D) = n ln θ − target`**,  `target = Ea ln(1/u1)`;

- `H−L := Σ E H(q_i) − target = H(P_D) − target = ln Z`; also `nΔ = H_p + ln m = ln Z = H−L` at u1;
- `R_phi = Σ E φ(C_i) − target`, `R2 = Σ E[−ln C_i] − target`, with `φ(C)` the minimum 7-symbol entropy given collision `C`;
- `R_phi ≤ H−L = nΔ` pointwise (`φ(C_i) ≤ H(q_i)`).

**Reconciliation of Phase-56 `.889492n`:** `I(X;Y)=n(ln7−h_row)=.889492n` is the rank-0/full-cube uniform case (`K=0`, `H=Z_7^n`); our formula gives `I_q/n = ln θ − target/n = .88949216` there. For the catalog crystals `rank=n/3`, so `I_q = n ln θ − target` and `I_q/n∈[.99669,1.04925]`.

---

## 2. Independent evaluator and verification

Member scripts (no prior repo module imported for the crystal evaluator):

- `scripts/iq_eval.py`: own rank, own MITM `D` construction (sort/search; n=24 uses 3^12 halves), own sequential trie evaluator, own `φ(C)` two-level enumeration; computes `I_q` both from `H(P_D)` and from `n ln θ − target`, and checks `ln Z = (n−rank)ln7−n ln θ` and `H−L=ln Z`.
- `scripts/00_extract_catalog.py`: extracts crystal bases/orders and saved rows from prior outputs (phase27/35/46/48/49/61/63) into `outputs/catalog_inputs.json` (read-only sources, provenance recorded).
- `scripts/01_iq_catalog.py`: evaluates all 26 entries; writes `outputs/iq_catalog.json` (full levels/EC), `outputs/iq_catalog.csv`.
- `scripts/02_coset_q_adversarial.py`: independent n=9 quotient/conditional-row evaluator for the 343-coset family `p_q(x)=q_{Kx}/|H|`; re-evaluates 1026 two-coset mixtures + 20 sparse k=3 `q` + vertices + dense Phase-48 w4 points (bounds). Writes `outputs/coset_q_adversarial.json`.
- `scripts/03_boundedness_analysis.py`: ratios/fits/adversarial/bridge summary → `outputs/boundedness_analysis.json`.

**Verification result:** all 26 entries have `rank_mod7(K)` equal to the expected rank; `D` and all saved `R2, R_phi, R_J, R_full, HminusL, Ea, target, Z` reproduce. Maximum absolute deviation `1.34e−10` occurs only at `n9_local_Rphi_444148` (prior reports differ at ~1e−10: phase35 w4 `.444148282237`, phase48 w4 `.444148282113`; ours `.444148282247465`, D=33); every other entry agrees to ≤`1.22e−12`. Max `ln Z`/`I_q` identity residual `7.1e−15`.

---

## 3. Catalog table (natural logs; values from our evaluator)

| crystal | n | rank | D | R2 | R_phi | H−L | I_q | I_q/R_phi | (H−L)/R_phi | R_phi/n |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n3_line_L123 | 3 | 1 | 3 | +0.081251 | +0.152491 | 0.294035 | 3.147749 | 20.6422 | 1.9282 | 0.05083 |
| n6_K6_lead | 6 | 2 | 13 | +0.190253 | +0.328820 | 0.588069 | 6.010611 | 18.2793 | 1.7884 | 0.05480 |
| n6_Kstar | 6 | 2 | 11 | +0.030747 | +0.328195 | 0.588069 | 6.153054 | 18.7482 | 1.7918 | 0.05470 |
| n6_R2min_orbit5 | 6 | 2 | 11 | +0.021955 | +0.327422 | 0.588069 | 6.153054 | 18.7924 | 1.7961 | 0.05457 |
| n6_K6_Rphimin | 6 | 2 | 11 | +0.171955 | +0.296847 | 0.588069 | 6.153054 | 20.7280 | 1.9810 | 0.04947 |
| n9_n9best_R2min | 9 | 3 | 39 | +0.006291 | +0.516432 | 0.882104 | 9.143809 | 17.7058 | 1.7081 | 0.05738 |
| n9_local_Rphi_464076 | 9 | 3 | 39 | +0.136762 | +0.464076 | 0.882104 | 9.103041 | 19.6154 | 1.9008 | 0.05156 |
| n9_local_Rphi_464045 | 9 | 3 | 39 | +0.261294 | +0.464045 | 0.882104 | 9.143809 | 19.7046 | 1.9009 | 0.05156 |
| n9_local_Rphi_444148 | 9 | 3 | 33 | +0.266929 | +0.444148 | 0.882104 | 9.212790 | 20.7426 | 1.9861 | 0.04935 |
| n9_C1_Rphimin | 9 | 3 | 41 | +0.261451 | +0.429683 | 0.882104 | 9.084897 | 21.1433 | 2.0529 | 0.04774 |
| n12_D149_R2neg | 12 | 4 | 149 | −0.012315 | +0.658238 | 1.176139 | 12.076019 | 18.3460 | 1.7868 | 0.05485 |
| n12_D171_R2neg | 12 | 4 | 171 | −0.091654 | +0.631184 | 1.176139 | 11.960252 | 18.9489 | 1.8634 | 0.05260 |
| n12_D153_base | 12 | 4 | 153 | +0.343297 | +0.565017 | 1.176139 | 12.015254 | 21.2653 | 2.0816 | 0.04708 |
| n12_D153_perm_564248 | 12 | 4 | 153 | +0.339274 | +0.564248 | 1.176139 | 12.015254 | 21.2943 | 2.0844 | 0.04702 |
| n12_D141_old | 12 | 4 | 141 | +0.341589 | +0.569253 | 1.176139 | 12.146233 | 21.3371 | 2.0661 | 0.04744 |
| **n12_D153_new** | **12** | **4** | **153** | **+0.334066** | **+0.559088** | **1.176139** | **12.018593** | **21.4968** | **2.1037** | **0.04659** |
| n15_K6minxC1 | 15 | 5 | 451 | +0.433406 | +0.726530 | 1.470173 | 15.237951 | 20.9736 | 2.0236 | 0.04844 |
| n15_new_D153xline | 15 | 5 | 459 | +0.415318 | +0.711579 | 1.470173 | 15.166342 | 21.3136 | 2.0661 | 0.04744 |
| n18_C1sq | 18 | 6 | 1681 | +0.522903 | +0.859366 | 1.764208 | 18.169794 | 21.1433 | 2.0529 | 0.04774 |
| n18_new_D153xK6min | 18 | 6 | 1683 | +0.506021 | +0.855936 | 1.764208 | 18.171647 | 21.2302 | 2.0611 | 0.04755 |
| n21_C1sqxline | 21 | 7 | 5043 | +0.604154 | +1.011856 | 2.058242 | 21.317543 | 21.0678 | 2.0341 | 0.04818 |
| n21_new_D153xC1 | 21 | 7 | 6273 | +0.595518 | +0.988771 | 2.058242 | 21.103491 | 21.3432 | 2.0816 | 0.04708 |
| n24_K6min4 | 24 | 8 | 14641 | +0.687819 | +1.187390 | 2.352277 | 24.612216 | 20.7280 | 1.9810 | 0.04947 |
| n24_D153xK6min2 | 24 | 8 | 18513 | +0.677976 | +1.152783 | 2.352277 | 24.324701 | 21.1008 | 2.0405 | 0.04803 |
| n24_D153xlinexC1 | 24 | 8 | 18819 | +0.676769 | +1.141262 | 2.352277 | 24.251239 | 21.2495 | 2.0611 | 0.04755 |
| **n24_D153sq** | **24** | **8** | **23409** | **+0.668133** | **+1.118177** | **2.352277** | **24.037187** | **21.4968** | **2.1037** | **0.04659** |

Notes: `H−L=ln Z` is additive under contiguous tensor products; `I_q` and `R_phi` are additive too, so a product's ratio is the `(I_q,R_phi)`-weighted average of factor ratios. `n12_D153_new` and `n24_D153sq` attain the maximum ratio `21.496772` (identical because `n24_D153sq=D153⊗D153`). `n24` alternatives have ratios `20.728–21.249`.

---

## 4. Dimension-free boundedness / adversarial tests

- **Range across 26 crystals n3–n24:** `I_q/R_phi ∈ [17.7057516, 21.4967724]` (min at `n9_n9best_R2min`, max at `n12_D153_new`/`n24_D153sq`). All 26 satisfy `I_q < 22 R_phi` (margin `0.5032`) and even `I_q < 21.5 R_phi` (margin `0.00323`).
- `I_q/n ∈ [0.996688, 1.049250]`; `R_phi/n ∈ [0.046591, 0.057381]`; `(H−L)/R_phi ∈ [1.7081, 2.1037]` (always ≥1 as proved).
- **Worst ratio by n:** n3 20.6422; n6 20.7280; n9 21.1433; n12 21.4968; n15 21.3136; n18 21.2302; n21 21.3432; n24 21.4968. The n24 worst minus n3 worst is only `+0.8545`; the sequence approaches ≈21.5 and is not monotonically growing. Linear fits are diagnostic only: `I_q/R_phi ≈ 19.106 + 0.0968 n` (slope positive due to pooling across non-systematic variant crystals; correlation 0.53), `R_phi ≈ 0.04063 + 0.045967 n`, `H−L ≈ 0.0980115 n` (exact slope, intercept 0), `I_q ≈ 0.02216 + 1.00964 n`.
- **Adversarial small-`R_phi` (≤0.56) vs large-`R_phi` (≥1.11):** small group (n3 `.15249`, n6 `.29685–.32882`, n9 `.42968–.51643`, n12 D153 `.55909`): max ratio `21.4968` (D153), min `17.7058`; large group (n24 `.1.11818–1.18739`): max ratio `21.4968` (D153²), min `20.7280`. Thus small positive `R_phi` values are **not** outliers for `I_q/R_phi`; the worst point has moderate `R_phi` `.559`/`1.118`.
- **Negative-R2 crystals** (n12 D171 `R2=−.091654`, D149 `R2=−.012315`) have `R_phi=.631184/.658238` and ratios `18.95/18.35`, below the max; they do not stress `I_q/R_phi`.
- **n9 coset-`q` adversarial family** (`p_q(x)=q_{Kx}/|H|`, `q∈Δ343`, `H(p_q)=6ln7+H(q)`, `I_q=H(p_q)−H(Y|X)`):
  - 1026 two-coset mixtures `q=(1−t)δ_0+tδ_g` at the C1 plane: exact re-eval matches Phase-48 w1 saved `R2,R_phi,R_J,R_full` to `2.19e−12`; exact `I_q/R_phi ∈ [5.4855, 8.8484]`, `R_phi ∈ [1.0140, 1.4839]`.
  - 20 sparse random 3-support `q`: exact `I_q/R_phi ∈ [2.3003, 5.5893]`, `R_phi ∈ [1.3964, 5.1371]`; `R_phi` matches saved to `4.45e−13`.
  - Dense Phase-48 w4 points (Dirichlet α=.1,.3,1,3; vertex perturbations ε=.02,.05,.2; uniform `q`) at C1/C2/C3: exact `H(q)` from reproduced RNG gives rigorous upper bound `I_q≤6ln7+H(q)`; max upper bound `19.0347` (C1 ε=.02, `R_phi=.624152`), all below the crystal max `21.4968`. Uniform `q`: bound `17.5129/6.6594=2.630`.
  - Vertices: δ0 reproduces crystal ratios `21.1433` (C1), `17.7058` (C2), `20.7426` (C3); Phase-48 w4 translation-equivalent vertices agree. (Under Phase-48 w1's internal minus-shift index convention, δ1 at C1 gives `R_phi=.868538`, ratio `8.960`; still below the δ0 crystal ratio.)
  - **All non-vertex `q` points have `I_q/R_phi` strictly below the crystal max.**

**Boundedness conclusion (empirical):** no violation of a dimension-free `I_q≤C R_phi` with `C≈21.5–22` was found among 26 crystals (all known n3–n24 records/variants) and 1026+20+21 coset-`q` points; the ratio is flat around 18–21.5 and does not diverge with n. This is finite evidence only, not a proof.

---

## 5. Can positivity of `R_phi` imply weak TRMI via `I_q≤C R_phi`?

**Proved for the u1 uniform-linear-code family (elementary):**

1. `p` uniform on `H=K^⊥` (hitting `K`) is an exact u1 minimizer with `m=θ^{-n}`;
2. `nΔ = H_p+ln m = (n−rank)ln7−n lnθ = ln Z = H−L = Σ E H(q_i)−target`;
3. `I_q = 2H_p−H_q = (n−rank)ln7−H(P_D) = n lnθ−target`;
4. `R_phi = ΣEφ(C_i)−target ≤ ΣEH(q_i)−target = H−L = nΔ`;
5. Therefore **if** `I_q ≤ C R_phi` holds for a crystal family with a dimension-free `C`, then
   `nΔ = H−L ≥ R_phi ≥ I_q/C`, i.e. **weak TRMI(β) holds with `β=1/C` on that family**.
   For `C=22`, `β=1/22=.04545`; the minimum observed `nΔ/I_q` on the catalog is `.09341` (n3) and `R_phi/I_q` minimum is `.04652` (D153), so `TRMI(1/22)` is consistent with every known crystal.
6. If such a `β`-uniform inequality held for **all** `s∈[u1,3/5]` and all global minimizers, the Phase-7 conditional theorem would give `Θ(C7) ≤ θ exp(−∫ x_β(s) ds/s) < θ`.

**Not proved / caveats (no overclaim):**

- `I_q ≤ C R_phi` with an all-n dimension-free `C` is **not proved**. Positivity `R_phi>0` alone does **not** imply it: it only gives `nΔ ≥ R_phi > 0`; if `R_phi/I_q→0` (e.g. `R_phi` positive but sublinear while `I_q∼n`), the implied `β_n` tends to 0 and no strict `Θ` improvement follows. One needs the quantitative lower bound `R_phi ≥ I_q/C` (essentially `R_phi ≥ c n` with `c≈1/C`, since `I_q/n≈1.0–1.05`).
- Even a proved `I_q≤C R_phi` on u1 linear-code crystals gives only the u1 endpoint inequality; the Phase-7 improvement requires the same `β` for all `s∈[u1,3/5]` and all global minimizers (including non-uniform/non-product ones). Our catalog is only the known u1 linear-code family plus n9 coset face points.
- There is no adversarial counterexample in the known catalog (max observed ratio `21.4968`), but a finite catalog cannot exclude a future crystal with much smaller positive `R_phi` at higher n (which would raise `I_q/R_phi`); `R_phi` positivity itself remains unproved uniformly.
- No unconditional `Θ(C7)` bound moved; corridor unchanged; EOH out of scope.

---

## 6. Artifacts

- `scripts/iq_eval.py`, `scripts/00_extract_catalog.py`, `scripts/01_iq_catalog.py`, `scripts/02_coset_q_adversarial.py`, `scripts/03_boundedness_analysis.py`
- `outputs/catalog_inputs.json` — extracted bases/saved rows with provenance
- `outputs/iq_catalog.json` / `outputs/iq_catalog.csv` — all 26 entries, levels, ratios, saved deltas
- `outputs/coset_q_adversarial.json` — n9 coset-`q` exact/bounded ratios
- `outputs/boundedness_analysis.json` — summaries, fits, adversarial groups, theory bridge, verdict
- `submission.json` — structured claims/calibration
