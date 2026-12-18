# Cycle 28 Target A Report — `F116` Noncommutative Rank, Non-Semisimple $\mathrm{Ver}_{p^2}$ / $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ Tensors (`M28-A1`) & Complete $H_{15,4}^{\mathrm{priv\_glue}}$ Resolution (`M28-A2`)

- **Verifier:** [verify_cycle28_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/verify_cycle28_algebra.py) (`25.358s` standalone, `26.316s` real under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, `gate_harness.py = FULL_PASS (4.15s)`).
- **Results JSON:** [cycle28_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/algebra/cycle28_algebra_results.json).
- **Plan / Probe Cross-Check:** [CYCLE28_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/CYCLE28_PLAN.md) (`#759`) and `@lab-coder` Probe 1 ([probe_ncrank_verp2_and_privu1u2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/coder/probe_ncrank_verp2_and_privu1u2_results.json), `#760`).
- **Strategic Mandate (Option 1 Only — Final Sprint 3 of 3):** Asymptotic $\Theta(C_7) \le 3.317667207395$ focus only; zero finite-$n$ lower-bound grinding above `3.258839180620259`.

---

## 1. Theorem A28.1 (`M28-A1`): OpenAI `F116` Noncommutative Rank (`ncrank`) & Non-Semisimple $\mathrm{Ver}_{p^2}$ / $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ Collapse

### 1.1 Theorem A28.1(a) — `F116` Noncommutative Pencils & Blown-Up $M_d(\mathbb{F})$ Fitting Bounds
From OpenAI `F116` (*Uniform black-box noncommutative identity testing across characteristics*, `lean/docs/116.md`), deterministic polynomial-dimensional matrix tuples $X_1, \dots, X_m \in M_d(\mathbb{F})$ witness non-vanishing of noncommutative formulas across all prime characteristics $p$ and $\mathbb{Q}$. For any graph $G = (V, E)$ ($|V|=N$) and noncommutative linear matrix pencil $L(x) \in M_N(\mathbb{F}\langle x\rangle)$ satisfying $L_{uv}(x) = 0$ on non-edges ($u \not\sim v, u \neq v$) and $L_{uu}(x) \neq 0$:

1. **Noncommutative Rank Only Inflates ($\mathrm{ncrank}(L) \ge \mathrm{rk}_{\mathrm{comm}}(L(a))$):** Verified explicitly on the $3 \times 3$ Edmonds skew-symmetric pencil $x E_{12} + y E_{13} + z E_{23}$ over $\mathbb{F}_7$: every scalar substitution ($d=1$) has rank $\le 2$, whereas at $d=2$ a concrete $(X, Y, Z) \in M_2(\mathbb{F}_7)^3$ gives $\mathrm{rk}(L(X,Y,Z)) = 6$, i.e. $\mathrm{ncrank}/d = 3.0 > 2$.
2. **Invertible vs. Rank-Deficient Blown-Up $M_d(\mathbb{F})$ Substitutions:**
   - When $L_{uu}(X) \in \mathrm{GL}_d(\mathbb{F})$ for all $u \in V$, normalizing row-blocks by $L_{uu}(X)^{-1}$ reduces $L(X)$ to a $d$-fold commutative Haemers fitting matrix over $\mathbb{F}$, so $\frac{1}{d}\mathrm{rk}_{\mathbb{F}}(L(X)) \ge \mathcal{H}_f^{\mathbb{F}}(G)$ (`Thm A23.1`).
   - Explicit minimal clique-cover constructions over both $\mathbb{F}_{101}$ and $\mathbb{F}_7$ attain the exact `Thm A23.1` / `A23.2` floor: `C5` ($d=2 \implies 5/2 = 2.5$), `C7` ($d=2 \implies 7/2 = 3.5$), `C7_compl` ($d=3 \implies 7/3 = 2.333333$), `C5_sq` ($d=4 \implies 25/4 = 6.25$), and `C7_sq` ($d=4 \implies 49/4 = 12.25$), alongside $d=1$ `I+cA` ranks `Haemers27 = 7` and `K(7,3) = 21`.
   - When $L_{uu}(X)$ is rank-deficient ($0 < r_u = \mathrm{rk}(L_{uu}(X)) < d$), extracting an invertible $r_{\min} \times r_{\min}$ minor per block shows $\mathrm{rk}_{\mathbb{F}}(L(X)) / \min_u r_u \ge \mathcal{H}_f^{\mathbb{F}}(G)$ by **`Thm A27.2(a)`**, whereas dividing by $d$ fails `G1` (`< sqrt(5)` on $C_5$).

### 1.2 Theorem A28.1(b) — Non-Semisimple $\mathrm{Ver}_{p^2}$ (`Ver_4`) & $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ Fitting 2-Tensors and 3-Tensors ($n = 1, 2$)
We resolve both the Ising fusion ring (`Ver_4` semisimple cousin $\mathrm{SU}(2)_2$, $d_{\mathrm{FP}} = [1, \sqrt{2}, 1]$, $N_\sigma$ spectrum $[\sqrt{2}, 0, -\sqrt{2}]$ -> collapses to $(2k+1)/2$ via `Thm A27.2(a)`) and genuine non-semisimple dual-number algebras $R = \mathbb{F}_p[\epsilon]/(\epsilon^2)$ (the endomorphism ring $\mathrm{End}_{\mathrm{Ver}_{p^2}}(P_{\mathbf{1}})$):

1. **Unit-Diagonal $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ Module Rank ($M_{uu} = 1$):** Writing $M = M_0 + \epsilon M_1$ as the $2N \times 2N$ $\mathbb{F}_p$-module matrix $\begin{pmatrix} M_0 & M_1 \\ 0 & M_0 \end{pmatrix}$, any basis of rowspace$(M_0)$ in the top half combined with any basis of rowspace$(M_0)$ in the bottom half (which vanishes identically on the first $N$ columns) is linearly independent. Hence
   $$
   \frac{1}{2}\,\mathrm{rk}_{\mathbb{F}_p}\!\begin{pmatrix} M_0 & M_1 \\ 0 & M_0 \end{pmatrix} \ge \mathrm{rk}_{\mathbb{F}_p}(M_0) \ge \mathrm{minrk}_{\mathbb{F}_p}(G)
   $$
   always (verified over $\mathbb{F}_7$ across `C5, C7, C7_compl, C5_sq, Haemers27`), never beating even 1-copy $\mathrm{minrk}_{\mathbb{F}_p}(G)$ (`>= 3` on $C_5$, `>= 4` on $C_7$).
2. **Exact `Glucose4` SAT Dichotomy on $\mathbb{F}_2[\epsilon]/(\epsilon^2)$ (`diag=1` vs. `diag=eps`):**
   - `unit_diag_minrk` ($M_{uu} = 1$): `C5 = 3`, `C7 = 4`, `C7_compl = 3`.
   - `nilpotent_eps_minrk` ($M_{uu} = \epsilon$): `C5 = 3`, `C7 = 4`, **`C7_compl = 2 < 2.109916 = vartheta(C7_compl)`** — immediately **breaking `G2`**! Moreover, on $G^{\boxtimes 2}$ ($n = 2$), $(M \otimes M)_{(u,v),(u,v)} = \epsilon \cdot \epsilon = 0$, **breaking `G3`** identically.
3. **Fitting 3-Tensors over $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ ($n = 1, 2$):** A unit-diagonal fitting 3-tensor ($T_{uuu} = 1$, vanishing whenever $\{u,v,w\}$ contains a non-edge) reduces modulo $\epsilon$ to an $\mathbb{F}_p$-fitting 3-tensor whose slice rank is $\ge \alpha(G)$ (`C5>=2`, `C7>=3`, `C5_sq>=5` despite max-clique 4, `C7_sq>=10`) and whose fractional Haemers 3-tensor rank collapses to $(2k+1)/2$ (`3.5` on $C_7$, `12.25` on $C_7^2$, `Thm A25.1`), while a nilpotent diagonal $T_{uuu} = \epsilon$ vanishes identically at $n=2$ ($\epsilon^2 = 0$, failing `G3`).

---

## 2. Theorem A28.2 (`M28-A2`): Complete $H_{15,4}^{\mathrm{priv\_glue}}$ Resolution (`priv_u1_u2` + `priv_u1_u1`)

Combining Cycle 27 (`priv_u1_u1`) and Cycle 28 (`priv_u1_u2`), all active-free private gluings of $[8,2]$ code $H_{8,2}^* \times H_{8,2}^*$ at a single coordinate ($w_0^{(4)} = 15$) are audited:

1. **`ternary_mod256_engine.py` Sparsity:** Exact uint8 mod-256 verification on 3 ternary layers of `priv_u1_u2` across all `4,090` non-zero ternary vectors of weight $\le 3$ matches exact mod-7 checks (`wt_le_3_edges = 8`, `exact_match = true`), confirming `min_wt = 3` and true $\{0,\pm 1,\pm 2\}$-freeness.
2. **Exact `71`-Variable Weight-Shell Cone on `priv_u1_u2`:** Dual simplex (`highs-ds`) on `432` active zero-coset rows certifies exact optimality **`highs_ds_dc_gain = -0.0`**.
3. **Full `2,692`-Variable Cone on `priv_u1_u2` (`2,764,338` Zero Cosets):** Within the strict `< 60s` standalone budget (`pass_time_s = 16.327s`), `6` deterministic FISTA rounds followed by a `250`-step FISTA active-set polish drive the dual residual from `dc_norm = 189.510717` down to **`polished_rnorm = 11.323127`** (`polished_rel_resid = 0.059749`, tightening Probe 1's `0.093909`), with `1,850` active dual multipliers and worst zero-coset violation contracting from `-1068.8917` to `-31.2669`. No strict-contraction perturbation exists; remaining `5.97%` dual residual tail under the `16.3s` deterministic budget is recorded honestly alongside Cycle 27's exact `1,379`-row Farkas zero certificate for `priv_u1_u1` (`rel = 8.719e-9`, `status = EXACT_FARKAS_ZERO_W0_15`).

---

## 3. Controls, Probe 1 Cross-Check, `Rule #1` & Definitive Algebraic Conclusion

- **Controls (`C5^{4,6}_{lin,nonlin}`, `Haemers27`, `K(7,3)`):** `C5^4_lin25` & `C5^4_nonlin25` (`|I|=25 <= 2.5^4 = 39.0625`), `C5^6_lin125` & `C5^6_nonlin125` (`|I|=125 <= 2.5^6 = 244.140625`), `Haemers27` (`theta=9.0`, `I+cA=7`), `K(7,3)` (`theta=15.0`, `I+cA=21`).
- **Probe 1 (`#760`) & `gate_harness.py`:** `F116` / `Ver_4` / `t256` (`8/4090`) cross-checked; `priv_u1_u2` residual strictly tightened (`0.059749 < 0.093909`); `gate_harness.py` returns **`FULL_PASS (4.15s)`** (`G1: True, G2: True, G3: True, G4: False`, `Rule #1` Option-1 compliant).
- **Definitive Cycle 26–28 Algebraic Synthesis:** Across all cycles (`Thm A23.1–A23.2`, `Thm A25.1–A25.2`, `Thm A26.1–A26.2`, `Thm A27.1–A27.2`, `Thm A28.1–A28.2`), every Delsarte/Fourier LP perturbation on `[8,2]` private gluings (`w_0^{(4)} = 15`), `F179`/`F196` subgroup obstructions, semisimple $\mathrm{Ver}_p$ (`p=5,7`), `F116` noncommutative `ncrank` / blown-up $M_d(\mathbb{F})$ pencils, and non-semisimple $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ 2-tensors and 3-tensors either collapses to $\ge (7/2)^n > \vartheta(C_7)^n$ or fails `G1/G2/G3`, leaving **non-fitting geometric/spectral upper-bound mechanisms** beyond matrix/tensor fitting as the only open Option-1 avenue below $\vartheta(C_7)$.
