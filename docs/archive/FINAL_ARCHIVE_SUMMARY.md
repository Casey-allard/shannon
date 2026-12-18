# Final Local Research Archive Summary ($\Theta(C_7)$)

This document indexes all local research campaigns, Lean 4 prototypes, reports, audits, witnesses, and scripts archived to GitHub (`origin/main`) beyond commit `e7531a8` as the local workspace is wrapped up.

---

## Certified Lean 4 Ground Truth (`ShannonC7/`, Unchanged)
- **Asymptotic Shannon Capacity Corridor:**
  $$3.258840066218353 \le \Theta(C_7) \le 3.317667207395$$
  - Lower bound: `ShannonC7/Wave26Lower.lean` (`d = 340` blowup from 5D core `baseR5`).
  - Upper bound: `ShannonC7/LovaszC7.lean` ($\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$).
- **Certified Finite-Power Records (`d = 1..10, 18..20`):**
  `3, 10, 33, 108 (<= 114), 367, 1109, 3686, 12143, 39684, >= 134753, >= 1643048719, >= 5359696580, >= 18184849857`.

---

## Newly Archived Local Campaigns & Documents

| Path | Summary of Verified Findings & Contents |
| :--- | :--- |
| `HANDOFF_NEXT_WINDOW.md`, `RESEARCH_CHARTER.md` | Consolidated ground truth, closed-direction registry, and Lovász Fourier-Idempotence Defect charter. |
| `research/02_discovery_stages/stage23/cycle2/`, `research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean` | `242/242` Lean 4 theorems: unconditional ALL-$d \ge 4$ `THETA + SA_3 + CLQ + MET` collapse, 1-vertex Schrijver $(3/7)^d$ collapse, all-field fractional Haemers collapse, pure `Las_2(C_7^3)` non-submultiplicativity, and Cycle 2 audit. |
| `research/03_charter_probes/stage24_direct/`, `research/03_charter_probes/charter_p1..p4/` | `H_6` substitution ceiling (`<= 3.259317`), sliver-lattice ceilings, chiral pure-permutation quotients (`strike4_out.json`), 32T OpenMP `factor_wmis.cpp`, `Las_2(C_7^3) + SA_3/SA_4 + CLQ + OH7` (`~33.968` / certified `34.3718`), and unquotiented `d8_WLxW55555` (`12,111`). |
| `research/04_specialized_attacks/asymptotic_dual_attack/` | 12-graph `W32.3` verification harness, closure of non-equivariant cherry-3-tensors $F^\theta$ and Lovász-umbrella quantum marginal SDPs, and new strictly chiral $d=7$ multi-fiber witness (`3,430`, `witness_chiral_d7..d10.txt`). |
| `research/04_specialized_attacks/boolean_3wave_attack/` | Exact Hard-Core 3-Wave Annihilation Identity (`K_3 - 1`), exact $\mathbb{F}_7^\times$-linear 1-word Delsarte/MacWilliams LP collapse through `d = 25` (`0.999995 * vartheta^{25}`), and analytic $n_3/d$ upper bounds. |
| `research/04_specialized_attacks/linear_code_gateway/`, `research/04_specialized_attacks/linear_code_gateway_v2/` | C++17+AVX-512 Glynn Genus-2 MacWilliams LP scaling through `d = 7` (`G2_unc(7) = 3,291.72`, `G2_cpl(7) = 2,842.65`, zero `status_4`), unconditional Block-Kronecker No-Go theorem, spectral obstruction analysis, 16T AVX-512 SWAR & Weight-2 Non-Collision linear-code forge on `[13,8]_7, [18,11]_7, [23,14]_7`, and matroid indecomposability at rate `3/5` (`70/70`). |
| `research/04_specialized_attacks/saturn_geometry_c7/` | Divergence-free 4D Euler shear flow + 2-flank horseshoe packing (`105 -> 108` at $d=4$), odd-parity void-fluid percolation law & local odd-parity SDP collapse theorem at $d=4,5$, and 18 non-conic functionals audited across the 12-graph `W32.3` gate. |
| `research/04_specialized_attacks/gen25_linear_exact_attack/`, `research/04_specialized_attacks/gen26_saturation_and_branch3/` | Zero-solver-trust refutation of $R_{\mathrm{sat}}^* = 1/4$ and $w_0^{(4)} = 15$ via explicit primal saturation witnesses for `H_{15,4}^{priv_glue}(2,2), (3,3), (2,3)`, complete `r=4` multi-private ladder (`n = 12..15`, `0/61` saturate for $n \le 14$), Branch-3 `Thm W2-22` closure via blind dual-subcode peeling & coordinate-anisotropic duals, Zero-FFT Poisson-Gradient 3-tier active-free `d_dual = 6` hierarchy, and `[13,8]_7` 3-slab + arithmetic-diamond pruning DFS (`0 / 912,029+` extendable `[12,7]_7` codes). |

---

## Excluded Regenerable Caches
- The 14 binary `*.qgraph` cache files in `research/02_discovery_stages/stage23/cycle2/feeds/` (`~400 MB` total, including a `117 MB` file exceeding GitHub's `100 MB` per-file limit) are excluded via `.gitignore`. All corresponding `.meta.json` metadata files and generator scripts are archived in full.
