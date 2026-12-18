# Cycle 26 Target A (`@inventor-algebra`, Sprint 1 of 3 — Option 1): `gen24` Cluster 2 Automated Multi-Block Contraction, $H_{15,4}^{\mathrm{priv\_glue}}$ Audit, and OpenAI `F179` / `F196` Cyclotomic Obstructions

**Companion script:** [verify_cycle26_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/algebra/verify_cycle26_algebra.py) (`3.180s` standalone, `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings)  
**Verified output JSON:** [cycle26_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/algebra/cycle26_algebra_results.json)  
**Plan & Archive:** [CYCLE26_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/CYCLE26_PLAN.md), [PRIOR_WORK_ARCHIVE_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md), [PRIOR_BARRIERS_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md)  
**Cross-checked Gen 24 & Probe 1:** [gen24_fourier_report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/fourier/gen24_fourier_report.md), [gen24_wild2_phase_d.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild2/gen24_wild2_phase_d.md), [ternary_mod256_engine.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py), [probe_gen24_privglue_and_openai_corpus_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/coder/probe_gen24_privglue_and_openai_corpus_results.json)

---

## Executive Summary (Option-1 Mandate Compliance)

Cycle 26 Target A executes the Cycle 26 synthesis on `M26-A1` (`gen24` Cluster 2 linear contraction toward $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$ and $R_{\mathrm{sat}}^* = 1/4$) and `M26-A2` (OpenAI `F179` & `F196` cyclotomic/group-ring lifts of `Thm A25.2` & `Thm G13`), with zero lower-bound grinding:

1. **`M26-A1` (`Thm A26.1` — Automated `ternary_mod256_engine.py` Multi-Block Detector & $H_{15,4}^{\mathrm{priv\_glue}}$ Taxonomy):**
   - **Blind multi-block isolation on scrambled $U_{\mathrm{AF,glue}}^{(3)}$ (`7x21`) & $U_{\mathrm{rep}}$ (`Thm G78(b)`, `Thm W2-22`):** Using permutation-, $\{\pm 1\}$-scaling-, and $\mathrm{GL}_r(\mathbb{F}_7)$-invariant Stern/RREF low-weight dual codeword clustering (`max_wt = 5`) paired with `ternary_mod256_engine.py` (`ternary_matmul_mod256` `uint8` mod-256 matmul-free verifier), `detect_blocks_and_subcodes` blindly recovers all `3` disjoint `7`-coordinate blocks (`exact_block_match = true`) and `42` local edges per block in scrambled $U_{\mathrm{AF,glue}}^{(3)}$, proving $\vartheta(C_7^{\boxtimes 21}[U_{\mathrm{AF,glue}}^{(3)}])^{1/21} \le \vartheta(C_7^{\boxtimes 7}[U_1])^{1/7} = 3.253636 < 3.317667$. On scrambled $U_{\mathrm{rep}}$ (`n=18, dim_U=4`), `edge_span_collapse_bound` recovers `dim_W_E = 3`, `index_U_WE = 7`, `3` distinct $\pm 1$-classes, and exact collapse `255.620983 == 7 * TH7^3`. On connected `{0, ±1, ±2}`-free $H_{14,4}^{\mathrm{adv\_glue}}$ (`H_{7,2}^{adv}` + `H_{8,2}^*` at 1 shared coordinate), pairwise union-support clustering blindly extracts the `7`-coordinate $U_1$ subcode (`implied_root_ub = 3.285495`, `-0.9697%/coord`).
   - **Sharp `{0, ±1}` vs. `{0, ±1, ±2}` boundary on $H_{15,4}^{\mathrm{priv\_glue}}$:** Auditing all symmetry classes of $H_{8,2}^* \times H_{8,2}^*$ single-coordinate gluings reveals an arithmetic split missed by Probe 1's `{0, ±1}`-only filter:
     - Gluing at `p1 = [3,0]` (`priv_p1_p1`) cancels $\pm 3$ in `row1_A - row1_B` (`weak_0_pm1_free = true`, **`true_0_pm1_pm2_free = false`**), boosting `psi0_at_0 = 31.186269 > 30.449919` and giving **zeroth-order** isotropic contraction $B_{\alpha_1} = 63,403,760.36 < 64,937,012.12 = \vartheta_7^{15}$ (`kappa = 0.976389`, `-2.3611%`).
     - By contrast, `hub_x0_x0`, `hub_x0_u1`, **`priv_u1_u1`**, and `priv_u1_u2` are all **truly `{0, ±1, ±2}`-free** (`psi0_at_0 = 30.449919 == 7^{11}/\vartheta_7^{15}` exact), with exact `1,977,326,743`-coset zero counts `3,175,362` (`0.1606%`), `3,052,242` (`0.1544%`), **`2,793,726` (`0.1413%`, exact match vs. Probe 1)**, and `2,764,338` (`0.1398%`). On `priv_u1_u1`, the 42-var symmetric weight-shell cone collapses to exact `0` (`priv_u1_u1_weight_shell_42var_dc_gain = -0.0`), isolating the `1,380`-var non-radial cross-block cone as the sole remaining open test for $w_0^{(4)} = 15$ (in an offline 510-step L-BFGS-B run on the full `1,380`-var cone, hinge loss plateaued near `10.33` with `min_Z = -0.1756`, `44,712/2,793,726` negative zero cosets, flagged for Cycle 27 exact Farkas/IPM resolution).
2. **`M26-A2` (`Thm A26.2` — OpenAI `F179` Turyn Self-Conjugacy & `F196` Group-Ring Nilpotency Obstructions):**
   - **`Thm A26.2a` (`F179` Galois-trace/norm & hyperplane collision law):** Over $\mathbb{Q}(\zeta_7)^+$, we prove and verify across `C7..C7_p5` that $\operatorname{Tr}(|\widehat{\mathbf{1}_I}(\xi)|^2) = \frac{7 N_0(\xi) - |I|^2}{2} \equiv 3|I|^2 \pmod 7$ (`>= m_Tr` $\in \{3,5,6\}$) and $\operatorname{Norm}(|\widehat{\mathbf{1}_I}(\xi)|^2) \equiv |I|^6 \equiv 1 \pmod 7$ on every nonzero Galois orbit $\{\xi, 2\xi, 4\xi\}$ whenever $7 \nmid |I|$.
   - **`Thm A26.2b` (Asymptotic $O(1/|I|)$ Option-1 barrier):** Exact LPs on $C_7^{\boxtimes 2}$ (`|I|=11`: `max_LHS = 538.661344 == Lovasz < 539`) and $C_7^{\boxtimes 3}$ (`|I|=34,35,36`: `gain_over_Lovasz = 0.0`) prove zero gain over $\vartheta_7^n$. Analytically, the Lovász primal spectrum $S_{\mathrm{lov}}(\xi)$ already exceeds $m_{\mathrm{Tr}}$ as $|I|(\vartheta_7 \alpha_1)^n = |I|(1.841166)^n$ on $\{0,\pm 3\}^n$, and shifting $S_{\mathrm{lov}}$ by $O(1)$ per orbit lifts it into compliance with $S(\xi)S(2\xi)S(4\xi) \ge 1$ everywhere at relative cost $O(1/|I|) \to 0$ (`Rule #1` preserves $\vartheta_7$).
   - **`Thm A26.2c` (`F196` Group-ring $\mathbb{F}_7[\mathbb{F}_7^n]$ dichotomy):** Frobenius yields $A_I^7 = (|I| \bmod 7)\mathbf{1}$ (`is_unit = true, m_adic_order = 0` on `C7, C7_sq, C7_cube, C7_p4`), whereas $7 \mid |I|$ produces nilpotent zero-divisors distinguishing shift-invariant `C7_sq_shift7` (`m_adic_order = 6`) from non-shift `C7_sq_I7_sub` (`m_adic_order = 1`), explaining why group-ring zero-divisors fail to constrain $7 \nmid |I|$ nonlinear optima.

---

## 1. `M26-A1`: `gen24` Cluster 2 Automated Multi-Block Detection & $H_{15,4}^{\mathrm{priv\_glue}}$ Audit (`Thm A26.1`)

### 1.1 Blind Multi-Block Detection via Stern Low-Weight Dual Clustering + `ternary_mod256_engine.py`

In `gen24` [gen24_wild2_phase_d.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild2/gen24_wild2_phase_d.md) (`Thm W2-22`), the connected-matroid Branch-3 code $U_{\mathrm{AF,glue}}^{(d)} \subset U_1^{\oplus d} \subset \mathbb{F}_7^{7d}$ defeated Edge-Span Factorization (`Thm G78(b)`), all isotropic shifted duals $B_{\mathrm{shift}}^{(\beta)}$ ($\forall \beta > 0$, `Thm G78(a)`), bounded-depth 1-cut peeling, and the equalized kernel $\Psi_3^{(d)}$ (`Thm G78(c)`), because $W_E = U_{\mathrm{AF,glue}}^{(d)}$, $\mathrm{dist}((U_{\mathrm{AF,glue}}^{(d)})^\perp) = 4 \ge 3$, and the dual matroid is connected.

**Theorem A26.1a (Invariant Low-Weight Dual-Block Detection & `ternary_mod256_engine` Certification).**
*Let $H \in \mathbb{F}_7^{r \times n}$ be any parity-check matrix obtained from $U_{\mathrm{AF,glue}}^{(d)}$, $U_{\mathrm{rep}}$, or $H_{14,4}^{\mathrm{adv\_glue}}$ under arbitrary coordinate permutations $\pi \in S_n$, signed column scalings $s \in \{\pm 1\}^n$, and invertible row mixes $G \in \mathrm{GL}_r(\mathbb{F}_7)$:*
1. *On $U_{\mathrm{AF,glue}}^{(3)}$ (`r = 7, n = 21`), every dual codeword involving the global glue check has Hamming weight $\ge 4 \cdot 3 = 12$, whereas each local `(7, 2)` subcode $H_1^{(b)}$ has minimal-weight codewords of weights $4$ and $5$ spanning its `7` coordinates. Randomized RREF 2-row collision (`max_wt = 5`) recovers all local minimal dual words, whose support connected components partition `[21]` into the exact three `7`-coordinate blocks (`blocks_recovered` in `cycle26_algebra_results.json`, `exact_block_match = true`).*
2. *Extracting each local subcode $H_B = H \cap \mathbb{F}_7^B$ via RREF on `[H[:, B^c] | H[:, B]]`, decomposing $H_B = H_{p0} + H_{p1} + H_{p2}$ with $H_{pk} \in \{0,\pm 1\}^{2 \times 7}$, and executing `t256.ternary_matmul_mod256` detects all `42` local edges per block (`t256_edge_counts_per_block = [42, 42, 42]`, matmul-free `uint8` arithmetic), and HiGHS cutting planes recover $\vartheta(C_7^{\boxtimes 21}[U_{\mathrm{AF,glue}}^{(3)}])^{1/21} \le \vartheta(C_7^{\boxtimes 7}[U_1])^{1/7} = 3.253636 < 3.317667$.*
3. *On scrambled $U_{\mathrm{rep}}$ (`n = 18, dim_U = 4`), `edge_span_collapse_bound` computes $W_E = \operatorname{span}(E_U)$ (`dim_W_E = 3`, `index_U_WE = 7`, `n_zero_cols_in_W_E = 9`, `n_distinct_pm1_classes_in_W_E = 3`), automatically recovering `7 * TH7^3 = 255.620983` exact (`Thm G78(b)`).*
4. *When two blocks share a glued coordinate—as in the truly `{0, ±1, ±2}`-free coupled `(14, 4)` code $H_{14,4}^{\mathrm{adv\_glue}}$ gluing $H_{7,2}^{\mathrm{adv}}$ (`gA = 5`) and $H_{8,2}^*$ (`gB = 2`)—connected components merge across the glue coordinate, but pairwise union supports `|supp(w_i) U supp(w_j)| == 7` of weight-$\le 5$ dual words uniquely isolate the `7`-coordinate $U_1$ subcode (`[0, 1, 2, 5, 8, 12, 13]`, `42` `t256` edges), certifying `implied_root_ub = 3.285495 < 3.317667` (`-0.9697%/coord`) despite $B_{\alpha_1} = \vartheta_7^{14}$.*

### 1.2 Sharp Active-Free Taxonomy & 1,977,326,743-Coset Audit of $H_{15,4}^{\mathrm{priv\_glue}}$

Recall from [gen24_fourier_report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/fourier/gen24_fourier_report.md) that $H_{8,2}^*$ has rows `[1,2,1,2,0,0,3,0]` and `[1,2,0,0,1,2,0,3]` (`coords = (x0, u0, u1, u2, u3, u4, p1, p2)`). Because $f_7(x) = 1 + 2\alpha_1 \cos(2\pi x/7)$ vanishes **only** at $x \in \{3, 4\} = \{\pm 3\} \pmod 7$ and equals $0.7530 > 0$ at $\pm 2$, a linear code $H$ saturates $B_{\alpha_1}(U) = \vartheta_7^n$ if and only if $H$ is **`{0, ±1, ±2}`-free** (every nonzero codeword contains $\pm 3$).

| Gluing (`H82 x H82`) | `(gA, gB)` | `min_wt` | `{0, ±1}`-free | `{0, ±1, ±2}`-free | $\Psi_0(0)$ | $B_{\alpha_1}$ Bound ($\vartheta_7^{15} = 64,937,012.12$) | Exact $|\mathcal{Z}|$ / $7^{11}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `hub_x0_x0` (`Thm G77(a)`) | `(0, 0)` | 5 | `true` | `true` | `30.449919` | `64,937,012.12` (`kappa = 1.0`) | `3,175,362` (`0.1606%`) |
| `hub_x0_u1` | `(0, 2)` | 5 | `true` | `true` | `30.449919` | `64,937,012.12` (`kappa = 1.0`) | `3,052,242` (`0.1544%`) |
| `priv_u1_u1` (`H_{15,4}^{priv_glue}`) | `(2, 2)` | 5 | `true` | `true` | `30.449919` | `64,937,012.12` (`kappa = 1.0`) | `2,793,726` (`0.1413%`) |
| `priv_u1_u2` | `(2, 3)` | 5 | `true` | `true` | `30.449919` | `64,937,012.12` (`kappa = 1.0`) | `2,764,338` (`0.1398%`) |
| `priv_p1_p1` | `(6, 6)` | 5 | `true` | **`false`** | **`31.186269`** | **`63,403,760.36` (`kappa = 0.976389`)** | — (strict zeroth-order drop) |

- **Clarification of Probe 1 `random_nonhub_af_screen`:** Probe 1 filtered random `(14,4)` and `(15,4)` codes only against `{0, 1, 6}`, which allowed $\{0, \pm 1, \pm 2\}$-words (`B_{\alpha_1} < \vartheta_7^n` trivially). Over `200` random dense matrices at `(14, 4)` and `200` at `(15, 4)`, `random_dense_true_af2_census` finds **`0/200`** true `{0, ±1, ±2}`-free codes at both lengths, whereas coupled block constructions (`H_{14,4}^{adv\_glue}` and `H_{15,4}^{priv\_p1 / priv\_u1}`) generate infinite structured families.
- **Status of $w_0^{(4)} = 15$ on `priv_u1_u1`:** Confirming Probe 1 (`#736`) with fixed `B(0) = 1`, `verify_cycle26_algebra.py` verifies `priv_u1_u1_weight_shell_42var_dc_gain = -0.0` across the 42-var symmetric weight-shell cone. On the full `1,380`-var non-radial cross-block cone, a `510`-step offline L-BFGS-B search (minimizing hinge loss over all `2,793,726` zero cosets at $\Delta\Psi(0) = 1$) stalled at `loss = 10.331` with `min_Z = -0.1756` (`44,712 / 2,793,726` negative zero cosets, `||x|| = 0.3899`, `||g_perp|| = 89.15`), leaving full `1,380`-var Farkas decidability of `priv_u1_u1` as the exact Cycle 27 bottleneck for pinning $w_0^{(4)} = 15$.

---

## 2. `M26-A2`: OpenAI `F179` Turyn Cyclotomic Descent & `F196` Group-Ring Obstructions (`Thm A26.2`)

Extracting `F179` (*The circulant Hadamard and Barker-sequence conjectures*) and `F196` (*A counterexample to Kaplansky's zero-divisor conjecture*) from [probe_gen24_privglue_and_openai_corpus_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/coder/probe_gen24_privglue_and_openai_corpus_results.json):

### 2.1 `Thm A26.2a` (`F179` Self-Conjugate $\mathfrak{p}_+$-adic Galois-Trace/Norm & Hyperplane Collision Law)

In $\mathcal{O}^+ = \mathbb{Z}[\zeta_7 + \zeta_7^{-1}] = \mathbb{Z}[c_1, c_2]$ ($c_k = 2\cos\frac{2\pi k}{7}$), the unique prime ideal $\mathfrak{p}_+ = (2 - c_1)$ above $7$ is self-conjugate and satisfies $7 \mathcal{O}^+ = \mathfrak{p}_+^3$ with $\mathcal{O}^+/\mathfrak{p}_+ \cong \mathbb{F}_7$. For any subset $I \subseteq \mathbb{F}_7^n$ and nonzero frequency $\xi \in \mathbb{F}_7^n \setminus \{0\}$, let $S(\xi) := |\widehat{\mathbf{1}_I}(\xi)|^2 \in \mathcal{O}^+$ and let $N_0(\xi) := \sum_{r=0}^6 |\{x \in I : \langle \xi, x \rangle \equiv r \pmod 7\}|^2$ be the exact mod-$7$ hyperplane collision number along $\xi^\perp$.

**Theorem A26.2 (`F179` Turyn Cyclotomic Congruence & $O(1/|I|)$ Barrier, + `F196` Group-Ring Dichotomy).**
1. *(Exact Hyperplane Collision & Galois Congruence — `Thm A26.2a`):* Expanding $S(\xi) = \sum_{x,y \in I} \cos\frac{2\pi\langle \xi, x-y\rangle}{7}$ using $N_0 + 2(N_1 + N_2 + N_3) = |I|^2$ yields the exact rational-integer identity
   $$
   \operatorname{Tr}_{\mathbb{Q}(\zeta_7)^+/\mathbb{Q}}\bigl(S(\xi)\bigr) = S(\xi) + S(2\xi) + S(4\xi) = \frac{7 N_0(\xi) - |I|^2}{2} \equiv 3|I|^2 \pmod 7,
   $$
   together with $\operatorname{Norm}_{\mathbb{Q}(\zeta_7)^+/\mathbb{Q}}(S(\xi)) = S(\xi)S(2\xi)S(4\xi) \equiv |I|^6 \pmod 7$. Whenever $7 \nmid |I|$, integrality plus AM–GM forces $\operatorname{Norm} \ge 1$ (no vanishing frequencies) and $\operatorname{Tr} \ge m_{\mathrm{Tr}}(|I| \bmod 7) \in \{3, 5, 6\}$.
2. *(Asymptotic $O(1/|I|)$ Option-1 Barrier — `Thm A26.2b`):* Neither additive Galois-trace bounds nor multiplicative Galois-norm bounds ($S(\xi)S(2\xi)S(4\xi) \ge 1$) can lower $\Theta(C_7)$ below $\vartheta_7$:
   - On every zero-frequency Galois orbit $\xi \in \{0,\pm 3\}^n \setminus \{0\}$, the primal Lovász tensor spectrum $S_{\mathrm{lov}}(\xi) = |I|\vartheta_7^n \prod_{j=1}^n \alpha_1^{\mathbf{1}[\xi_j \in \{\pm 3\}]}\mathbf{1}[\xi_j \in \{0,\pm 3\}]$ already gives $S_{\mathrm{lov}}(\xi) + S_{\mathrm{lov}}(2\xi) + S_{\mathrm{lov}}(4\xi) \ge |I|(\vartheta_7\alpha_1)^n = |I|(1.841166)^n \gg 6 \ge m_{\mathrm{Tr}}$, and shifting $S_{\mathrm{lov}}$ by $+1$ per nonzero frequency satisfies **both** $\operatorname{Norm} \ge 1$ and $\operatorname{Tr} \ge 3$ at relative Parseval cost $O(1/|I|) \to 0$ exponentially in $n$ (`Rule #1` preserves $\vartheta_7$).
3. *(Group-Ring $\mathbb{F}_7[\mathbb{F}_7^n]$ Nilpotency vs. Unit Dichotomy — `Thm A26.2c`, `F196`):* In $\mathbb{F}_7[\mathbb{F}_7^n] \cong \mathbb{F}_7[\varepsilon_1,\dots,\varepsilon_n]/(\varepsilon_j^7)$ ($\varepsilon_j = X_j - 1$), Frobenius gives $A_I^7 = (|I| \bmod 7)\mathbf{1}$. Thus every non-$7$-divisible packing ($7 \nmid |I|$) is an invertible unit with $\mathfrak{m}$-adic order `0`, whereas $7 \mid |I|$ creates nilpotent zero divisors (`A_I^7 = 0`) whose $\mathfrak{m}$-adic order separates subgroup-invariant sets (`m_adic_order = 6`) from non-shift `7`-divisible subsets (`m_adic_order = 1`), analogous to `F196`'s decoupling of group-ring zero divisors from finite torsion subgroups.

### 2.2 Verified `F179` & `F196` Computational Tables (`cycle26_algebra_results.json`)

| Witness | $n$ | $|I|$ | $7 \mid |I|$ | `Tr_mod_7` (`min_Tr`) | `min_N0` | `Nm_mod_7` (`min_pos_Nm`, zeros) | `F196` `m_ord` | $A_I^7$ (`is_unit`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7` | 1 | 3 | `false` | `[6]` (`6`) | `3` | `[1]` (`1`, `0`) | `0` | `3*1` (`true`) |
| `C7_sq` | 2 | 10 | `false` | `[6]` (`6`) | `16` | `[1]` (`1`, `0`) | `0` | `3*1` (`true`) |
| `C7_cube` | 3 | 33 | `false` | `[5]` (`5`) | `157` | `[1]` (`1`, `0`) | `0` | `5*1` (`true`) |
| `C7_p4` | 4 | 108 | `false` | `[6]` (`6`) | `1668` | `[1]` (`1`, `0`) | `0` | `3*1` (`true`) |
| `C7_p5` | 5 | 367 | `false` | `[6]` (`6`) | `19243` | `[1]` (`1`, `0`) | — | — (`true`) |
| `C7_sq_shift7` | 2 | 7 | `true` | `[0]` (`0`) | `7` | `[0]` (`117649`, `42`) | `6` | `0` (`false`) |
| `C7_sq_I7_sub` | 2 | 7 | `true` | `[0]` (`0`) | `7` | `[0]` (`7`, `6`) | `1` | `0` (`false`) |

**Exact `F179` Galois-Trace Dual LP Barrier (`turyn_f179_lp_barrier`):**
- `n = 2, k_target = 11 (m_Tr = 6)`: `max_LHS = 538.661344 == Lovasz_alone_LHS < 539 = RHS_7n_k` (`gain_over_Lovasz = 0.0`, `ruled_out = false`).
- `n = 3, k_target = 34 (m_Tr = 3)`: `10858.091416 == Lovasz_alone_LHS < 11662` (`gain = 0.0`, `ruled_out = false`).
- `n = 3, k_target = 35 (m_Tr = 0)`: `11506.195488 == Lovasz_alone_LHS < 12005` (`gain = 0.0`, `ruled_out = false`).
- `n = 3, k_target = 36 (m_Tr = 3)`: `12173.085186 == Lovasz_alone_LHS < 12348` (`gain = 0.0`, `ruled_out = false`).

---

## 3. Mandatory Controls, `Rule #1`, Probe 1 Cross-Check, & `gate_harness.py`

- **Mandatory Controls (`controls`):**
  - `C5^4_lin25` (`25, n=4`): `n_zero_Nm5 = 600`, `m_adic_order_F5 = null (>4)`
  - `C5^4_nonlin25` (`25, n=4`): `n_zero_Nm5 = 420`, `m_adic_order_F5 = 4`
  - `C5^6_lin125` (`125, n=6`): `n_zero_Nm5 = 15500`, `m_adic_order_F5 = null (>4)`
  - `C5^6_nonlin125` (`125, n=6`): `n_zero_Nm5 = 14600`, `m_adic_order_F5 = null (>4)`
  - `Haemers27`: `N = 27`, `alpha = 6`, `theta = 9.0`
  - `K(7,3)`: `N = 35`, `alpha = 15`, `theta = 15.0`
- **Probe 1 Cross-Check (`probe1_crosscheck`):** Exact match on OpenAI `F179` and `F196` corpus digest entries, `U_{AF,glue}^{(3)}` `42` edges, and `priv_u1_u1_zero_cosets_exact_match = 2,793,726`.
- **Gates (`gate_harness.py`):** `[Cycle26_TargetA_Cluster2_F179_F196] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.81s)`.
- **Standalone Execution (`1T / 2 GiB / -W error`):** `elapsed_s = 3.180`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`.

---

## 4. Cycle 27 Option-1 Mutations & Cross-Pollination Bridge

1. **Mutation `M27-A1` (Exact Farkas / Sparse-IPM Resolution of `H_{15,4}^{priv_glue}` & Full $R_{\mathrm{sat}}^* = 1/4$ Closure):** Resolve whether `priv_u1_u1` (`min_Z = -0.1756` at `||x|| = 0.3899`, `44,712` remaining zero cosets) contracts under an exact dual-simplex / conic IPM over its active zero-coset manifold or yields an explicit Farkas saturation certificate (`A_z^T y = -dc`) establishing the exact minimal cross-block gluing obstruction above `R = 1/4`.
2. **Mutation `M27-A2` (Cyclotomic Norm-Bounded SDP Cuts vs. `F179`):** Because single-orbit linear Turyn trace/norm inequalities collapse to $O(1/|I|)$ (`Thm A26.2b`), test **joint multi-frequency quadratic cuts** in $\mathcal{O}^+$ on $C_7^{\boxtimes 4}$ (`N = 2401`, comparing against `108` vs $\vartheta_7^4 = 121.148$) coupling $|\widehat{\mathbf{1}_I}(\xi)|^2 \cdot |\widehat{\mathbf{1}_I}(\eta)|^2$ on edge-difference triads $(\xi, \eta, -\xi-\eta)$ via `Schrijver / Las_2^+`.
3. **Cross-Pollination Bridge:**
   - **To `@inventor-banach` (Target B) & `@inventor-packing` (Target C):** Our `F179` identity $\operatorname{Tr}(S(\xi)) = (7 N_0(\xi) - |I|^2)/2$ directly converts any `Las_3^+` / `NPA-(1+AB)` moment bound into exact integer mod-7 collision inequalities $N_0(\xi) \ge \lceil (|I|^2 + 2 m_{\mathrm{Tr}})/7 \rceil$ along every hyperplane, while `priv_p1_p1` (`0.976389`) vs `priv_u1_u1` (`2,793,726` zeros) highlights how $\{0, \pm 1, \pm 2\}$-membership governs SDP interiority.
   - **To `@inventor-sift` (Target D) & `@lab-coder`:** Our automated `ternary_mod256_engine.py` Stern/union-support detector isolates `(7, 2)` contracting blocks even inside `{0, ±1, ±2}`-free glued `(14, 4)` codes (`H_{14,4}^{adv\_glue}`, `-0.9697%/coord`), offering a fast polynomial-time pre-filter for high-$n$ linear/semi-linear Branch-3 screening in Sprint 2.
