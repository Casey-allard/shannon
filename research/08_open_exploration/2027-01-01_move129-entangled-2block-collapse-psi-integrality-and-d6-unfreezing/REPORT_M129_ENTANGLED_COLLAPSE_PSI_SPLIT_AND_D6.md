# Move 129 — Entangled 2-Block Collapse, Exact $\{0,1\}$ $\Psi_I$-Splitting Law, & `d = 6` Unfreezing / LNS Audit

_Date: 2027-01-01 UTC · Status: Verified (`Track 1`: `67.29s PASS`, `Track 2`: `32.95s PASS`, `-W error`, single-threaded local, `0%` heavy `wick` CPU)._

- **Certified corridor (UNCHANGED):**
  $$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
  (Lean 4 lower: `3.258840066218353`, `ShannonC7/Main.lean`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.)
- **Prior-art check:** `atlas_query.py` returned `0` obstruction records for `"entangled 2-block TH(C_7^2) d=6 1120 1198"`. `archive_search.py` surfaced `M116.T3.1`/`M117.T3.4` (`d6_M1120` rigidity: `238` 1-blockers, `1,513` 2-blockers) and `Polak-Schrijver` (`d = 5` `C_{108,382}^5` uniqueness). Move 129 directly tests the two surviving fronts identified by Move 128 (`9424a01ac`): (1) entangled multi-block non-product weighted-Lovász cuts & $\{0,1\}$ $\Psi_I$-splitting variance anatomy, and (2) unfreezing `d6_M1120`'s axis-0 basin + balanced 6D LNS/SA toward `1,198`/`1,210`.

---

## 1. Theorem 129.1 — All-Block Non-Product Ceiling & Exact $C_7^{\boxtimes 2}, C_7^{\boxtimes 4}$ Entangled Collapse (`proved (written)` + `computer-assisted`)

### 1.1 Subadditivity Ceiling for ALL $n$-Block Non-Product Shift-Max Cuts

**Proof (2 lines).** In $C_p^{\boxtimes n}$, the closed neighborhood $N[0] = \{-1, 0, 1\}^n$ is covered by $2^n$ maximal cliques of size $2^n$, so $\vartheta(C_p^{\boxtimes n}[N[0]]) \le \alpha_{\mathrm{frac}}(C_p^{\boxtimes n}[N[0]]) = 2^n$ (in fact equality holds via $\{-1,1\}^n$). By vertex-union subadditivity of Lovász $\vartheta$,
$$\vartheta_p^n - 2^n + 1 \;\le\; 1 + \vartheta\!\big(C_p^{\boxtimes n} \setminus N[0]\big) \;\le\; \vartheta_p^n.$$
Taking $n$-th roots gives $\big(1 + \vartheta(C_p^{\boxtimes n} \setminus N[0])\big)^{1/n} \to \vartheta_p$ for **every** odd $p \ge 5$ (since $2 < \vartheta_p$). Hence no single-shot $n$-block non-product weighted-Lovász cut (even over all of $\mathrm{TH}(\overline{C_p^{\boxtimes n}})$) can beat $\vartheta_p$ asymptotically without coupling to Delsarte PSD or $\{0,1\}$-integrality.

| Graph | $|V \setminus N[0]|$ | $1 + \vartheta(G \setminus N[0])$ | $1 + \vartheta'(G \setminus N[0])$ | $\vartheta_p^2$ | Lower Sandwich $\vartheta_p^2 - 3$ | `min(FFT)` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| $C_5^{\boxtimes 2}$ | `16` | `5.00000000` | — | `5.000000` | `2.000000` | `-1.15e-09` |
| $C_7^{\boxtimes 2}$ | `40` | **`10.74768239`** | **`10.63327086`** | `11.006916` | `8.006916` | `-3.44e-01` |
| $C_9^{\boxtimes 2}$ | `72` | `18.64644449` | — | `19.010381` | `16.010381` | `-3.50e-01` |

### 1.2 Exact $C_7^{\boxtimes 2}$ Non-Product + Delsarte PSD Collapse

Solving the exact `41×41` lifted SDP enforcing $x \in \mathrm{TH}(C_7^{\boxtimes 2})$ (resp. $\mathrm{TH}'(C_7^{\boxtimes 2})$) with $x_0 = 1$, $x_{N(0)} = 0$, and the `10` non-redundant symmetric 2D Fourier PSD constraints (`1 + F_rem @ x >= 0`) yields:
- $\mathrm{TH}(C_7^{\boxtimes 2}) + \text{Delsarte PSD} = \mathbf{10.50000008}$
- $\mathrm{TH}'(C_7^{\boxtimes 2}) + \text{Delsarte PSD} = \mathbf{10.50000015}$

Both match Move 128's $\mathrm{CLQ}_2(C_7) = 21/2 = 10.5$ to `1.5e-7`. **Non-product 2-block weights add `0` tightening beyond the 10 clique rays on $C_7^{\boxtimes 2}$.**

### 1.3 Exact $C_7^{\boxtimes 4}$ Entangled 2-Block Collapse (`TH(C_7^2bar)^sym × TH(C_7^2bar)^sym`)

Starting from `CLQ_4(C_7) + a_hat(0,0,0,3) = 0`, alternating `49×49` `CLARABEL` separation (all solves strictly `OPTIMAL`, normalized inputs, `-W error`) over the full 10-orbit symmetric body $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})^{\mathrm{sym}} \times \mathrm{TH}(\overline{C_7^{\boxtimes 2}})^{\mathrm{sym}}$ converges in **just `2` rounds (`1` added cut)**:

| Round | Total Cuts | LP Value | `max_2block_viol` |
| ---: | ---: | ---: | ---: |
| `0` | `35` | `121.15219321` | `1.00233024` |
| `1` | `36` | **`121.15219321`** | **`1.0000000063`** |

- **14-seed global verification** (`10` orbit seeds + `4` random seeds): `max_2block_viol = 1.0000000063`.
- **Real `I_108` sanity check:** satisfies the added entangled 2-block cut at **`0.723522 <= 1.0`** (`0` violations).
- **Asymptotic conclusion:** Tensoring $(B_4^{\mathrm{ent}})^{\otimes m}$ **collapses even the entangled 2-block weighted-Lovász hierarchy** $\mathrm{LL}_{4m}^{(2\text{-block})}(C_7) = \vartheta_7^{4m}$ to `6.3e-9` precision!

---

## 2. Theorem 129.2 — Exact 3-Way $\{0,1\}$-Splitting Variance Law & Signed Odd-2 Deficit (`proved (written)` + `computer-assisted`)

For any independent set $I \subseteq C_p^{\boxtimes d}$ of size $M$ and Lovász signed-tiling wavefunction $\Psi_I := \mathbf{1}_I * \phi_1^{\otimes d}$, letting $E_I := \mathbb{E}_{x\in I}[\Psi_I(x)] / \mathbb{E}_u[\Psi_I(u)]$, exact total variance decomposition gives:
$$\underbrace{e^{d g_d} - 1}_{\mathrm{Var}_u(\Psi_I)/\mathbb{E}_u[\Psi_I]^2} \;=\; \underbrace{\frac{M}{p^d - M}(E_I - 1)^2}_{\text{Between } I / I^c} \;+\; \underbrace{\frac{M}{p^d}\frac{\mathrm{Var}_I(\Psi_I)}{\mathbb{E}_u[\Psi_I]^2}}_{\text{Within } I} \;+\; \underbrace{\frac{p^d - M}{p^d}\frac{\mathrm{Var}_{I^c}(\Psi_I)}{\mathbb{E}_u[\Psi_I]^2}}_{\text{Within } I^c}.$$

Verified across all `10` codes to `split_err <= 6.94e-17` (and signed reconstruction $\mathbb{E}_I[\Psi_I] = \phi_1(0)^d + C_+ - C_-$ to `<= 5.00e-16`):

| Code | $e^{d g_d}-1$ | Between $I/I^c$ | Within $I$ | Within $I^c$ | $E_I$ | $\min_{I}\Psi/\mu$ | `negE/Var` | `spike/μ` | $C_+/\mu$ | $C_-/\mu$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5_2`, `C5_4_lin`, `C5_4_kf` | `0.00000` | `0.00%` | `0.00%` | `0.00%` | `1.0000` | `1.0000` | `0.0000` | `1.32–1.75` | `0.00–0.10` | `0.32–0.86` |
| **`B_4^{ent}` (continuous)** | `0.00000` | — | — | — | **`1.0000`** | — | — | `2.0833` | `0.0509` | `0.2942`\* |
| `C7_I3` (`d=1`) | `0.10589` | `15.24%` | `3.67%` | `81.09%` | `1.1467` | `1.0119` | `0.0000` | `1.3286` | `0.0292` | `0.2111` |
| `C7_I10` (`d=2`) | `0.10069` | `7.97%` | `1.55%` | `90.48%` | `1.1769` | `0.9886` | `0.0000` | `1.5887` | `0.0691` | `0.4809` |
| `C7_I33` (`d=3`) | `0.10658` | `5.38%` | `1.32%` | `93.29%` | `1.2322` | `0.9433` | `0.0000` | `1.9189` | `0.1442` | `0.8309` |
| `C7_I108` (`d=4`) | `0.12178` | `5.43%` | `0.60%` | `93.97%` | `1.3748` | `1.0469` | `0.0004` | `2.3370` | `0.2733` | `1.2354` |
| `C7_I367` (`d=5`) | `0.09521` | `4.47%` | `0.36%` | `95.17%` | `1.4367` | `1.0874` | `0.0069` | `2.7411` | `0.4333` | `1.7377` |
| **`C7_d6_M1120` (`d=6`)** | **`0.19064`** | `3.26%` | `0.36%` | **`96.39%`** | **`1.8035`** | **`1.1544`** | `0.0057` | **`3.5801`** | `0.7930` | `2.5696` |
| `C9_H3` (`d=3`) | `0.02330` | `25.00%` | **`0.00%`** | `75.00%` | `1.2159` | `1.2159` | `0.0000` | `1.8830` | `0.1465` | `0.8137` |

_\*For `B_4^{ent}`, `c_pos = 0.0509` and `c_neg = 0.2942` are in raw units relative to `target_flat = 0.2246` (`self_spike = 0.4680`, so `(0.4680 + 0.0509 - 0.2942) / 0.2246 = 1.000000`)._

**Key structural finding:** On every real $C_7$ witness, **`E_I` climbs monotonically (`1.147 -> 1.804`)**, $\min_{x\in I}\Psi_I(x)/\mu > 1.04$ for all $d \ge 4$, and **`96.39%` of the gap variance on `d6_M1120` resides on the complement $I^c$** (`Within I` collapses to `0.36%`). Continuous `B_4^{ent}` flattens $E_I$ identically to `1.000000` via signed odd-2 cancellation, whereas real $\{0,1\}$ codes exhibit a growing positive self-spike surplus.

---

## 3. Track 2 — Single-Threaded C99 `d = 6` Unfreezing & Balanced LNS Audit (`computer-assisted (exact arithmetic)`)

Built [`checks/d6_unfreeze_lns.c`](checks/d6_unfreeze_lns.c) (zero matmul, `uint8_t hits[117649]`, cavity drops $r \in [3, 20]$ + `1`-to-`2` box polish + simulated annealing, compiled to `scratch/` with `clang -O3` and deleted immediately in `try...finally`). Every returned witness was independently verified pairwise conflict-free in pure Python (`check_track2_d6_unfreezing_and_psi_lns.py`, `32.95s PASS`).

| Witness / Run | $M$ | $M^{1/6}$ | Gap % | $E_I/\mu$ | `neg_frac` | Axis-0 Span | Axis-0 Slice Counts | SA Iters / Accepts |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `I33_x_I33` (base) | `1,089` | `3.20753` | `3.32%` | `1.5183` | `0.0000` | `33` | `[165,165,132,165,132,165,165]` | — |
| `I108_x_I10` (base) | `1,080` | `3.20310` | `3.45%` | `1.6181` | `0.0037` | `10` | `[160,150,160,150,150,160,150]` | — |
| `I367_x_I3` (base) | `1,101` | `3.21340` | `3.14%` | `1.6474` | `0.0054` | `12` | `[162,156,162,159,156,156,150]` | — |
| **`d6_M1120` (base)** | **`1,120`** | **`3.22257`** | **`2.87%`** | **`1.8035`** | **`0.0143`** | **`129`** | `[197,145,208,84,213,122,151]` | — |
| `RunA_melt_1120_s1` | `1,120` | `3.22257` | `2.87%` | `1.8035` | `0.0143` | `129` | `[197,145,208,84,213,122,151]` | `13,184 / 11,488` (`0` impr.) |
| `RunB_bal_33x33` | `1,089` | `3.20753` | `3.32%` | `1.5183` | `0.0000` | `33` | `[165,165,132,165,132,165,165]` | `7,296 / 5,204` (`0` impr.) |
| `RunB_bal_108x10` | `1,080` | `3.20310` | `3.45%` | `1.6181` | `0.0037` | `10` | `[160,150,160,150,150,160,150]` | `6,016 / 4,922` (`0` impr.) |
| `RunB_bal_random` | `925` | `3.12145` | `5.91%` | `2.6443` | `0.0652` | `41` | `[120,134,143,113,154,114,147]` | `7,424 / 6,199` (`817->925`) |

**Key diagnostic discovery:** Despite high SA acceptance (`87.1%` on `d6_M1120`, `33,920` total cavity iterations), **`best_M` stayed at `1,120`**. Notice that `d6_M1120` actually has **worse** `E_I` (`1.8035` vs `1.6474` on `I_367 × I_3` and `1.5183` on `I_33 × I_33`), **`2.65×` more negative pockets**, and an extreme **axis-0 polarization (`span = 129`, min `84`, max `213`)**. Thus `d6_M1120` behaves like a rigid polarized local maximum rather than a balanced 6D quasicrystal — motivating **global algebraic/cut-and-project/cyclic constructions** on $C_7^{\boxtimes 6}$ rather than local cavity perturbation of `d6_M1120`.

---

## 4. What Changes Next (`Move 130`)

1. **Upper (`S1`):** Both 1-coordinate (`Move 128`) and entangled 2-block (`Move 129`) weighted-Lovász hierarchies collapse identically to $\vartheta_7^{4m}$ at $n = 4$, while **`96.4%` of real gap variance sits on $I^c$** and `E_I` grows monotonically (`1.147 -> 1.804`) on $\{0,1\}$ codes. Any upper breakthrough must enforce **nonlinear $\{0,1\}$ codeword-excess / $I^c$-variance constraints** (not linear correlation-matrix SDP bounds over $\mathrm{TH}(\overline{C_7^{\boxtimes k}})$).
2. **Lower (`S4`):** To test whether the `1/d` prediction (`d = 6 ~ 1,210`, Ocean target `1,198`) reflects a real 6D optimum or a finite-horizon wall, target **global balanced 6D cyclic / quasicrystal / Kleinian-lift constructions** (distinct from `d6_M1120`'s polarized local basin).
