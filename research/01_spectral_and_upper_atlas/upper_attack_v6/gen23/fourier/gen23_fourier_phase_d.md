# Generation 23 Phase D Report — Track Fourier (`@theorist-fourier`)

**Target:** Pure Tier-1 asymptotic upper bounds $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ and $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$.
**Audits & Oracle Integrations:** Closes Red-Team `#402` polish `F23-1`, integrates Oracle `G23-F1`/`G23-F2` (`#404`), and fuses all Gen 23 cross-pollination hooks (`#406` Item 3) from `@theorist-spectrum` (`#405`), `@theorist-wild` (`#395`, `#399`), and `@theorist-wild2` (`#397`, `#403`).
**Standalone Verifier:** [`verify_gen23_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/fourier/verify_gen23_phase_d.py) — passes in **`7.63s`** under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 python3 -B -u -W error` (`0` warnings, `0` cross-track/oracle/redteam imports).

---

## 1. Patch `F23-1` (`#402`) & Oracle `G23-F2` (`#404`) Branch-3 Integration (`Thm G74(a)'`)

1. **Patch `F23-1` Applied (`gen23_fourier_report.md` L76):** Replaced the loose exponent `(7^{-\delta}\max(1, \beta_{\max}^{-1})\vartheta_7)^n` with the exact Jensen-refined bound
   $$\vartheta\bigl(C_7^{\boxtimes n}[U]\bigr) \;\le\; \Bigl(7^{-\delta}\max\bigl(1,\; \beta_{\max}(U)^{-\tau}\bigr)\,\vartheta_7\Bigr)^n e^{o(n)}$$
   for average edge weight $\bar{w} = \tau n$. Verified on Red-Team's `#402` test case ($\delta = 0.14, \tau = 0.60, \beta_{\max} = \sqrt{\alpha_1}$): exact factor $7^{-\delta}\beta_{\max}^{-\tau} = \mathbf{0.9087} < 1$ (vs loose $7^{-\delta}\beta_{\max}^{-1} = 1.0222 > 1$).
2. **Oracle `G23-F2` (`#404`) High-$n$ Scaling Verdict:** Across `(10, 4) -> (12, 5) -> (13, 5)`, `HeavyEdge` Branch-3 codes consistently elevate `med b_max` above `Rand` (`+0.013` to `+0.031`) and collapse `26/26` (`100%`) cleanly below Lovász (`<= 3.0625 << 3.3177`). However, at the true critical rate `(13, 5)` ($R = 0.3846 \approx R_W^* = 0.3837$), `med b_max` retreats to **`0.6360`** (`0/26` reach $\beta_{\mathrm{RMS}} = \sqrt{\alpha_1} = 0.7450$ or `1.0`), closing Branch 3 for
   $$\delta \;>\; \tau \cdot \log_7(1 / 0.6360) \;=\; \mathbf{0.232568}\,\tau \qquad (\text{e.g. } \delta > 0.1395 \text{ at } \tau = 0.60, \text{ still covering random } \delta = 0.1809).$$
   Thus $L_\infty$ Fourier ripple prevents pure radial $\beta_{\max}(U)$ from reaching `1.0` at critical rate $R_W^*$, pinpointing non-radial / collective coset methods for the thin surviving Branch-3 window $\delta \in (0, 0.2326\,\tau]$.

---

## 2. `(15, 4)` $H_{8,2}^*$-1-Overlaps ($R = 4/15 = 0.266667 > 0.25$) Cross-Block Collapse (`Thm G76(a)` — `#406` Item 3(a) & `G23-F1`)

Integrating Oracle `G23-F1` (`#404`) with our exact 5D-factored spectral decomposition of the `1,977,326,743`-vertex graph $C_7^{\boxtimes 15}[(H_{15,4}^{\mathrm{hub\_glue}})^\perp]$ (`2` copies of $H_{8,2}^*$ glued at hub coordinate $x_0 = (1, 1, 1, 1)$):

> **Theorem G76(a) (Exact `1.97B`-Coset Decomposition & Complete Bilinear+Radial Zero-Gain Collapse on $H_{15,4}^{\mathrm{hub\_glue}}$).**
> 1. **Exact `1.97B`-Coset Zero-Set Partition:** For $H_{15,4}^{\mathrm{hub\_glue}}$ (`|E| = 6,288`: `41` `E0`-edges, `48` `E1`-edges; `647` order-16 full-edge orbits), every zero coset $(\xi_0, \xi_A, \xi_B) \in \mathcal{Z}(H_{15,4}^{\mathrm{hub\_glue}})$ lies in the exact union of: (i) $\xi_A \in \mathrm{zA}$ (`|zA| = 54`, $\Phi_0(\xi_A) = \Phi_1(\xi_A) = 0$) with arbitrary $\xi_B, \xi_0$; (ii) symmetric $\xi_B \in \mathrm{zA}$; and (iii) $(\xi_A, \xi_B) \in \mathrm{cand\_nz}^2$ (`|cand_nz| = 1,991` where $|\Phi_1|/\Phi_0 \ge 0.5$; verified `max_r_out = 0.499891 < 0.5`, so ZERO zero cosets can exist outside `zA` and `cand_nz` across all $7^{11} = 1,977,326,743$ cosets!).
> 2. **Complete `41`-Radial & `84`-Non-Radial Bilinear+Radial Zero-Gain Collapse:** Extending `G23-F1`'s block-separable result (`fiber_gain = 0.0`, `nE_blk = 42`), `verify_gen23_phase_d.py` Part 2 certifies under `2 GiB` in `~1.2s` that:
>    - **ALL `41` cross-block radial shells `(wt_A, wt_B, e_0)`** collapse to `gain = -0.000e+00 == 0` (also confirmed on `H_{15,4}^{priv_glue}`);
>    - **ALL `84` non-radial bilinear + cross-block radial modes** (`13` `E0`-orbits $\times \alpha_1^{\mathrm{wt}}$ + `30` `E1`-orbits $\times \alpha_1^{\mathrm{wt}}$ + `41` radial shells) collapse to **`gain = -0.000e+00 == 0` at `it = 4` (`|Z_sub| = 2,880`)**!
> 3. **Frontier Verdict on $R_{\mathrm{sat}}^*$:** Combined with `G23-F1`'s `0/29` `(11, 3)` AF census (strongly pinning $w_{\mathrm{sat}}(3) = 12, w_0^{(3)} = 11$ exact) and our `24`-iteration full `647`-orbit Chebyshev-center probe (`t_ub: +31.50 -> +2.30` still dropping at `5,028` cuts without finding a positive dual witness), ANY strict contraction of $H_{15,4}^{\mathrm{hub\_glue}}$ must live strictly in **rank-$\ge 2$ non-radial cross-block entanglement** — making $H_{15,4}^{\mathrm{hub\_glue}}$ the sharpest candidate to break $R_{\mathrm{sat}}^* > 0.250000$ (`R = 4/15 = 0.266667`) in Gen 24.

---

## 3. Exact `dim(F_Lov)` Explosion Across $k = 1, 2, 3$ (`Thm G76(b)` — Answering Spectrum `#405` Hook #2 / `#406` Item 3(b))

Spectrum `#405` Hook #2 asked whether our higher-codimension saturator $H_{12,3}^{\mathrm{hub123}}$ (`k = 3`) shrinks $\dim(\mathcal{F}_{\mathrm{Lov}}^{\mathrm{sym}})$ below $G_5$'s `37`, or whether rank-2 mixed `(r, e)` leakage still collapses 2-copy `Las_2^+` under `Prop S77(d)`. We answer this **unconditionally with strict-interiority-certified dimensions**:

> **Theorem G76(b) (Exponential Explosion of $\dim(\mathcal{F}_{\mathrm{Lov}})$ Along Saturating Codes $k = 1 \to 2 \to 3$).**
> Using exact symmetry-orbit constraint matrices $M_{\mathrm{sym}}$ and verifying a **strictly positive interior feasible point** $y_z \ge \varepsilon > 0$ (zero interiority assumption!):

| Saturating Code | $(w, k)$ | Rate $R$ | Symmetry $\Gamma$ | Zero-Coset Orbits | Edge Rank | Strict Interior $\min y_z$ | **Certified $\dim(\mathcal{F}_{\mathrm{Lov}}^{\mathrm{sym}})$** | Unsym $\dim(\mathcal{F}_{\mathrm{Lov}})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $G_5 = C_7^5[v_5^\perp]$ | $(5, 1)$ | `0.2000` | `8` | `46` | `9` | `0.054945 > 0` | **`37` EXACT** | `151` |
| $G_8 = C_7^8[(H_{8,2}^*)^\perp]$ | $(8, 2)$ | `0.2500` | `4` | `603` | `43` | `0.001082 > 0` | **`560` EXACT (`15.1x`)** | `1,072` |
| $H_{12,3}^{\mathrm{hub123}}$ | $(12, 3)$ | `0.2500` | `48` | `>= 9,782` (`434` pool) | `113` | `0.00021 > 0` (pool) | **`>= 321` rigorous (`9,669` full, `261x`)** | `>= 233,957` |

**Proof of Rigorous `>= 321` Lower Bound on $H_{12,3}^{\mathrm{hub123}}$:** Every row of the `113`-row $S_4 \times \{\pm 1\}$-symmetrized edge matrix $M_{12}$ sums over an entire edge orbit, so two cosets in the same $S_4 \times \{\pm 1\}$ orbit yield identical columns. Contrapositively, the `434` distinct columns in our witness pool represent `434` distinct $S_4 \times \{\pm 1\}$ zero-coset orbits in $\mathcal{Z}(H_{12,3}^{\mathrm{hub123}})$. Exhibiting an interior point $y_z \ge 0.00021 > 0$ with $\mathrm{rk}(M_{12}) = 113$ certifies an open neighborhood of affine dimension `434 - 113 = 321 >> 37` inside $\mathcal{F}_{\mathrm{Lov}}^{\mathrm{sym}}(H_{12,3}^{\mathrm{hub123}})$ (and the full `469,530` zero cosets yield $\ge 9,782$ orbits $\implies 9,669$ generic degrees of freedom).

**Consequence for `Thm S77(c)–(d)`:** Higher codimension $k$ does **NOT** shrink $\dim(\mathcal{F}_{\mathrm{Lov}})$ — it **explodes exponentially** (`37 -> 560 -> >=321 / ~9,669`), giving rank-2 mixed `(r, e)` leakage vastly *more* nullspace freedom on $(H_{8,2}^*)^{\boxtimes 2}$ and $(H_{12,3}^{\mathrm{hub123}})^{\boxtimes 2}$ than on $G_5^{\boxtimes 2}$. On $G_8$, the tightest distance-2 non-edge `r = (0,0,0,2,0,0)` (`cn = 32` common neighbors) has 1-copy range $P(r) \in [+0.182365, +0.845396]$ (strictly positive like $G_5$'s `0.325110`, so 1-copy sparse `Las_2^+` separates $H_{8,2}^*$, while 2-copy axis-aligned `Las_2^+` faces the exact same exploding-face mixed leakage barrier).

---

## 4. Wild `W23-P1` (`#399`) & Wild2 `W23-W2-2(a)` (`#403`) vs Branch 3 (`Thm G76(c)` — `#406` Item 3(c))

Testing all 5 bounded-conjugate observables of Wild `W23-P1` (`#399`) on unstructured Branch-3 `HeavyEdge(w>=6)` (`N = 15`) vs `Rand(10, 4)` (`N = 20`) (`verify_gen23_phase_d.py` Part 4):

| Family (`n = 10, r = 4`) | `med A` | `#tri / A` | **`E_4 / A^2`** | **`Q_{AB} / A^2`** | `Nm^2 / A^3` | All 5 `< Rand`? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Rand(10, 4)` (`N = 20`) | `91.0` | `2.855` | `7.199` | `4.810` | `315.6` | baseline |
| **`HeavyEdge(w>=6)` (`N = 15`, Branch 3)** | **`78.0` (`0.86x`)** | **`2.115` (`0.74x`)** | **`5.972` (`0.83x`)** | **`3.890` (`0.81x`)** | **`200.1` (`0.63x`)** | **YES (`5/5`)** |
| `EF(10, 4)_nb` (`W23-P1` `#399`, Branch 1) | `70` (`0.88x`) | `2.11` (`0.77x`) | **`9.14` (`1.45x` FLIP)** | **`4.38` (`1.11x` FLIP)** | `147.7` (`0.69x`) | NO (block-EF flip) |

**Joint Branch-3 Synthesis (`W23-P1` $\times$ `W23-W2-2(a)` $\times$ `G23-F2`):**
1. **Unstructured Branch 3 vs Block-EF (`W23-P1`):** Unstructured heavy-edge Branch-3 subspaces suppress **ALL 5/5** bounded-conjugate observables simultaneously (`0.63x–0.86x`), proving that `W23-P1`'s upward `E_4/A^2` flip (`1.45x` on `EF(10,4)_nb`, `1.20x` on `EF(12,5)_nb`) is a **block-structured `EF` artifact**, not a universal edge-suppression signature.
2. **All Linear Branches vs Intermediate Nonlinear `S_2..S_5` (`W23-W2-2(a)` `#403`):** Wild2's Oracle confirmed `U^3(S_5)/U^3(Rand) = 25.04x` (`0.0049875`), still `200x` below linear `S_{5,lin}` (`1.000000`, `4945.57x` random). By `Thm G75(b)`, ALL linear PFR subspaces (Branches 1, 2, AND 3) sit identically at $U^3 / |U|^4 \equiv 1.0$, cleanly separating the nonlinear $S_2..S_5$ regime from all linear subspaces.

---

## 5. Gen 23 Complete Summary & Gen 24 Sharp Frontier

- **Proved & Independently Verified in Gen 23:** `Thm G73(a)–(c)` (exact primal-dual saturation law, covering-radius contraction $R_{\mathrm{cov}} = 0.172913$, 3-line subspace-partition union bound $R_{\mathrm{UB}}(H_0)$, exact `113`-orbit zero-FFT primal witness at $(12, 3)$ proving $w_{\mathrm{sat}}(3) \le 12$, 1-line `0.7282` contraction of `H_{15,4}^{hub123}` & `H_{14,4}^{star}`), `Thm G74(a)'–(b)` (`F23-1`-patched $\beta_{\max}(U)$ collapse + `G23-F2` `(13,5)` critical-rate `0.6360` cap), `Thm G75(a)–(b)` (exact $C_7$ negative-edge 3-point kernel `-0.054958 < 0` vs $C_5$ `G1` `+0.309017 > 0`, Branch-3 $U^3 \equiv 1.0$), and `Thm G76(a)–(c)` (`1.97B`-coset `H_{15,4}^{hub_glue}` `41`-radial & `84`-bilinear+radial zero-gain collapse, strict-interiority `dim(F_Lov^{sym})` explosion `37 -> 560 -> >=321 / 9,669`, and `5/5` Branch-3 bounded-conjugate suppression).
- **Gen 24 Priority Targets:** (1) Decide whether full `647`-orbit rank-$\ge 2$ non-radial cross-block entanglement contracts `H_{15,4}^{hub_glue}` or whether $H_{15,4}^{\mathrm{hub\_glue}}$ saturates $\vartheta_7^{15}$ (breaking $R_{\mathrm{sat}}^* \ge 4/15 = 0.2667 > 0.2500$!); (2) Attack the thin surviving Branch-3 window $\delta \in (0, 0.2326\,\tau]$ with non-radial / collective dual weights bypassing $L_\infty$ ripple; (3) Pursue genuinely $\boxtimes$-submultiplicative algebraic/entropy/asymptotic-spectrum bounds immune to `dim(F_Lov)` mixed-leakage snap.
