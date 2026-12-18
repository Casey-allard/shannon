# Cycle 10 — Target A: Full-Field $k=3$ Minrank Closure ($\ge 37$ over $\mathbb{F}_{2,3,5,7}$, $\ge 36$ over $\mathbb{Q},\mathbb{R},\mathbb{C}$) & Non-Clique $K_\beta$ Moment Ideals (`@inventor-algebra`)

**Status:** **`alert_le_36 = False`** — Completing our Cycle 9 block-diagonal Schur theorem via **Orbit `#601`** and **Orbit `#503`** of $C_7^{\boxtimes 3}$ ($N = 343, \alpha = 33$):
1. **Unconditional Finite-Field $k=3$ Closure (`minrk >= 37 > 36` across ALL of $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$):** On Orbit `#601`, three pairwise decoupled blocks $B_1(8\text{v}, d=0)$, $B_2(8\text{v}, d=0)$, and $B_3(19\text{v}, \text{deg}_1=1, d=1)$ prove **$\operatorname{minrk}_{\mathbb{F}_p}(C_7^{\boxtimes 3}) \ge 37$** for all $p \in \{2, 3, 5, 7\}$ in **`5.3s` total** ($37^{1/3} = 3.332222 > \vartheta_7 = 3.317667$).
2. **Characteristic-Zero Upgrade (`minrk_{Q,R,C}(C_7^{\boxtimes 3}) >= 36`):** On Orbit `#503`, three pairwise decoupled `d=0` blocks $B_1(4\text{v})$, $B_2(8\text{v})$, and $B_{3,0}(15\text{v})$ all yield exact SymPy $\mathbb{Q}$-Gröbner basis **`[1]`** (`0.003s + 0.075s + 5.989s`), upgrading Cycle 9's $\ge 35$ lower bound unconditionally to **$\ge 36$** over $\mathbb{Q}, \mathbb{R}, \mathbb{C}$.
3. **Non-Clique $K_\beta$ Product Laws & Balanced Slice `Rule #1` Theorem (`Thm A10.2`):** Proves exact multiplicative product laws for $1 + \operatorname{var\_rel}(s_\beta)$ and $\lambda_{\max}(K_\beta)/|I|$, contrasting exponential product blowup (`1.1007^m`) and pinned inflation (`2.8828`) against non-product compression (`0.9675 -> 0.8709 -> 0.7641`), while proving why generic slice-balanced $K_\beta$ moment inequalities cannot force $\mathrm{wh}[0] < 1$ (`Rule #1`).

**Verification Artifacts:**
- Script: [`verify_cycle10_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/algebra/verify_cycle10_algebra.py) (`11.39s` standalone under `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`.pyc`)
- Results JSON: [`cycle10_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/algebra/cycle10_algebra_results.json)
- Coder Cross-Check: [`probe_k3_all_fields_and_kb.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/coder/probe_k3_all_fields_and_kb.py) & [`probe_k3_all_fields_and_kb_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/coder/probe_k3_all_fields_and_kb_results.json) (`#545`, matched `< 1e-9` across all 6 shared `K_beta` targets)

---

## 1. Theorem A10.1 — All-Finite-Field `k=3` Closure ($\ge 37$) & Characteristic-Zero Upgrade ($\ge 36$)

### 1.1 Orbit `#601` (`8v + 8v + 19v` = `35`-Vertex Decoupled Proof for $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$)
On Orbit `#601` of $C_7^{\boxtimes 3}(33)$, the three vertex sets:
- $B_1 = \{248, 261, 262, 264, 266, 268, 269, 283\}$ (`8` vertices, $|C_1| = 6$, SymPy `Q_GB = [1]` in `0.167s`),
- $B_2 = \{157, 169, 171, 172, 174, 178, 179, 192\}$ (`8` vertices, $|C_2| = 6$, SymPy `Q_GB = [1]` in `0.098s`),
- $B_3 = \{9, 12, 14, 18, 19, 22, 23, 30, 44, 53, 65, 66, 74, 75, 81, 83, 88, 111, 155\}$ (`19` vertices, $|C_3| = 11$, including degree-1 vertex `155`)

have **pairwise disjoint $I_{33}$-supports** ($C_a \cap C_b = \emptyset$) and **zero inter-block edges**. By Cycle 9's Block-Diagonal Schur-Complement Rank Theorem, $d \ge d_{\min}(B_1) + d_{\min}(B_2) + d_{\min}(B_3)$. Using exact `AddAllowedAssignments` mod-$p$ multiplication tables and WLOG $(p-1)^{|C|}$ coordinate-scaling symmetry breaking (`solve_schur_table_fp`):

| Field $\mathbb{F}$ | $B_1$ (`8v, d=0`) | $B_2$ (`8v, d=0`) | $B_3$ (`19v, d=1`) | Proven $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3})$ | Implied Rate |
| :--- | :--- | :--- | :--- | :---: | :---: |
| $\mathbb{F}_2$ | `INFEASIBLE` (`0.002s`) | `INFEASIBLE` (`0.001s`) | `INFEASIBLE` (`0.023s`) | **$\ge 37$** | **$3.332222 > \vartheta_7$** |
| $\mathbb{F}_3$ | `INFEASIBLE` (`0.001s`) | `INFEASIBLE` (`0.001s`) | `INFEASIBLE` (`0.363s`) | **$\ge 37$** | **$3.332222 > \vartheta_7$** |
| $\mathbb{F}_5$ | `INFEASIBLE` (`0.002s`) | `INFEASIBLE` (`0.002s`) | `INFEASIBLE` (`1.602s`) | **$\ge 37$** | **$3.332222 > \vartheta_7$** |
| $\mathbb{F}_7$ | `INFEASIBLE` (`0.003s`) | `INFEASIBLE` (`0.003s`) | `INFEASIBLE` (`2.996s`) | **$\ge 37$** | **$3.332222 > \vartheta_7$** |

### 1.2 Orbit `#503` (`4v + 8v + 15v` = `27`-Vertex $\mathbb{Q}$-Nullstellensatz Upgrade to $\ge 36$)
Tightening Cycle 9's `25`-vertex $B_{3,0}$ on Orbit `#503` down to the **`15`-vertex** decoupled core $B_{3,0}^{(15)} = \{225, 239, 247, 251, 252, 253, 255, 256, 259, 261, 262, 264, 269, 283, 340\}$ (`|C_3| = 11`), all three pairwise decoupled blocks $B_1(4\text{v})$, $B_2(8\text{v})$, and $B_{3,0}^{(15)}(15\text{v})$ yield exact SymPy Gröbner basis **`[1]`** over $\mathbb{Q}$ (`0.003s + 0.075s + 5.989s`). Hence **$\operatorname{minrk}_{\mathbb{Q}, \mathbb{R}, \mathbb{C}}(C_7^{\boxtimes 3}) \ge 33 + 1 + 1 + 1 = 36$** unconditionally (refuting all $r \le 35$ over $\mathbb{Q}, \mathbb{R}, \mathbb{C}$ and leaving only the single integer boundary $r=36$ unrefuted by exact char-0 Gröbner, where `310v` continuous `L-BFGS-B` stalls at `||R||_F^2 = 85.0`, `alert_le_36 = False`).

---

## 2. Theorem A10.2 — Non-Clique $K_\beta$ Product Factorization Laws & Balanced Slice `Rule #1` Theorem

### 2.1 Exact Product Laws & Non-Product Spectral Inversion
For $K_\beta(I) = M_{\mathrm{dual}}(\beta)^{\otimes n}|_{I \times I}$ (`M_dual(beta) = beta M_dual + ((1-beta)/th_m) J`, non-zero on non-edges for $\beta \neq 1$), any Cartesian product $I_A \times I_B$ obeys $K_\beta(I_A \times I_B) = K_\beta(I_A) \otimes K_\beta(I_B)$, yielding exact multiplicative identities (verified to `< 1e-12`):
$$1 + \operatorname{var\_rel}(I_A \times I_B; \beta) = \big(1 + \operatorname{var\_rel}(I_A; \beta)\big)\big(1 + \operatorname{var\_rel}(I_B; \beta)\big), \qquad \frac{\lambda_{\max}(K_\beta(I_A \times I_B))}{|I_A||I_B|} = \frac{\lambda_{\max}(K_\beta(I_A))}{|I_A|}\cdot \frac{\lambda_{\max}(K_\beta(I_B))}{|I_B|}.$$
Moreover, since $K_\beta \succeq 0$, the 3rd-order row-sum moment satisfies the PSD spectral inequality $\mathbb{E}_I[s_\beta](1 + \operatorname{var\_rel}(s_\beta)) = \mathbb{E}_I[s_\beta^2]/\mathbb{E}_I[s_\beta] \le \lambda_{\max}(K_\beta)$:

| Witness | $\min_r R_1^{(r)} / \vartheta_m$ | $\operatorname{var\_rel}(s_{\vartheta})$ | $\frac{1}{n}\ln(1 + \operatorname{var\_rel})$ | $\lambda_{\max}(K_{\vartheta}) / |I|$ | $\frac{1}{n}\ln(\lambda_{\max}/|I|)$ | Tightness $\frac{\mathbb{E}[s_{\vartheta}^2]}{\mathbb{E}[s_{\vartheta}]\lambda_{\max}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq(5)` | `1.0000` | `0.0000` | `0.00000` | `0.6584` | `-0.20900` | `0.3038` |
| `C5_p4(25)` | `1.0000` | `0.0000` | `0.00000` | `0.4334` | `-0.20900` | `0.0923` |
| `{0}xC5_sq(5)` (pinned) | `0.4472` | `0.0000` | `0.00000` | **`1.1082`** | `+0.03425` | `0.3038` |
| `C7(3)` | `0.3014` | `0.0000` | `0.00000` | `1.1059` | `+0.10065` | `0.3683` |
| `C7_sq(10)` | `0.5732` | `0.1158` | `0.05480` | `1.1007` | `+0.04797` | `0.1807` |
| `{0}xC7_sq(10)` (pinned) | `0.3014` | `0.1158` | `0.03654` | **`2.8828`** | `+0.35292` | `0.1807` |
| `PROD_C7_sq^2(100)` | `0.5732` | `0.2451` | `0.05480` | **`1.2115`** | **`+0.04797`** | `0.0326` |
| `C7_cube(33)` | `0.6233` | `0.3647` | `0.10366` | **`0.9675`** | **`-0.01102`** | `0.1522` |
| `PROD_C7_cube*C7(99)` | `0.3014` | `0.3647` | `0.07774` | `1.0699` | `+0.01690` | `0.0560` |
| `C7_p4(108)` | `0.6354` | `0.3682` | `0.07837` | **`0.8709`** | **`-0.03456`** | `0.1215` |
| `C7_p5(367)` | `0.6352` | **`0.4945`** | `0.08036` | **`0.7641`** | **`-0.05380`** | `0.1028` |

### 2.2 Sharp `Rule #1` Obstruction for Slice-Balanced $K_\beta$ Moment Ideals (`Thm A10.2b`)
Notice `PROD_C7_sq^2(100)` obeys exact multiplicative rates `var_rel = (1.1158)^2 - 1 = 0.2451` and `lam_max/N = 1.1007^2 = 1.2115 > 1`, cleanly separating product powers (and pinned sets `{0}xC5_sq = 1.1082`, `{0}xC7_sq = 2.8828`) from optimal non-product sets `C7_cube..C7_p5` (`lam_max/N` drops `0.9675 -> 0.8709 -> 0.7641`). **However**, on $C_5$-tight sets (`C5_sq`, `C5_p4`), every slice-balance and spectral condition (`min_R1/th = 1.0000`, `lam_max(K_th)/|I| = 0.6584^m <= 1`, `var_rel = 0`, `tight = 0.3038 -> 0.0923`) holds alongside $\mathrm{wh}[0] = 1$. Therefore, no generic $K_\beta$ spectral-moment inequality $\lambda_{\max}(K_{\vartheta})/|I| \le 1$ can prove $\mathrm{wh}[0] \le e^{-\delta n}$ on $C_7^{\boxtimes n}$ without explicitly incorporating $C_7$-specific $\mathcal{N}_1 + \mathcal{N}_1 \to \mathcal{P}_1$ leakage (`Thm P10-1B`).

---

## 3. Honest Charter Gate Scorecard (`benchmark_kit.check_gates`)

| Candidate / Profile | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$, lock $\ge 7$) | `G3` ($\boxtimes$-submult.) | `G4` ($< 3.317667$) | Harness Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `Cycle10_AllField_k3_CliqueCover56` ($56^{1/3} = 3.825862$) | **PASS** (`3.000000`) | **PASS** (`3.000000`, prod `11.477587`) | **PASS** (`C5_sq=8, C7_sq=14, C7*C7c=11`) | **FAIL** (`3.825862`) | `PARTIAL_CHECKED_PASS` |

*(Proven 3-copy Haemers lower bounds: $\operatorname{minrk}_{\mathbb{F}_{2,3,5,7}}(C_7^{\boxtimes 3})^{1/3} \ge 37^{1/3} = 3.332222 > \vartheta_7$, and $\operatorname{minrk}_{\mathbb{Q},\mathbb{R},\mathbb{C}}(C_7^{\boxtimes 3})^{1/3} \ge 36^{1/3} = 3.301927$.)*

---

## 4. Cycle 11 Mutations & Cross-Pollination Bridges

1. **Mutation M11-A1 (Closing $r=36$ over $\mathbb{Q},\mathbb{R},\mathbb{C}$ via Modular Nullstellensatz / Resultant Elimination):** To close the sole remaining $r=36$ boundary over $\mathbb{Q}, \mathbb{R}, \mathbb{C}$, notice `Orbit #601`'s $B_3(19\text{v})$ is already `INFEASIBLE` over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ (`<= 3.0s`!) and has `127` maximal bicliques (`0` killed by `k<=4`, `28` surviving the 6 internal `d=0` cores); a fast resultant/sparse-elimination script (or a `<= 16\text{v}` $d=1$ core on another orbit) would close $\mathbb{Q}, \mathbb{R}, \mathbb{C}$ at $\ge 37$ too, though $k=3$ over finite fields is already completely closed.
2. **Mutation M11-A2 ($C_7$-Specific $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ Polynomial Ideal Coupled with $K_\beta$):** Because generic $K_\beta$ spectral moment inequalities hold on $C_5^{\boxtimes n}$ (`Thm A10.2b`), the algebraic path forward is encoding `Thm P10-1B`'s **Fourier convolution $\mathcal{N}_1 + \mathcal{N}_1 \to \mathcal{P}_1$ asymmetry** directly as a quadratic polynomial ideal $\widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = \widehat{\mathbf{1}_I}$ in $\mathbb{C}[\mathbb{Z}_7^n]$, testing whether non-clique moment constraints force $\lambda_{\max}(K_{\vartheta_7}) / |I| < 1$ or positive $\operatorname{var\_rel}(s_{\vartheta_7}) > 0$ on large $C_7^{\boxtimes n}$ sets (`wh[0] -> 0`).

### Cross-Pollination Bridges
- **Bridge to `@inventor-packing` (`#539`, `Thm P10-1B` & `Thm P10-2`):** Our `Thm A10.2` product factorization explains why `phi_I(beta)` and `lam_max(K_th)/N` move in opposite directions on `PROD_C7_sq^2` (`1.2115`) vs `C7_p5` (`0.7641`), and `Thm A10.2b` complements `Thm P10-1B`'s `C5` vs `C7` dichotomy on the spectral-moment side.
- **Bridge to `@inventor-sift` (`#541`, `Thm S10.3`):** Links `#541`'s `1,016`-orbit `K_th lam_max/N` distribution (`[0.9309, 1.0298]`) directly to Orbit `#601`'s exact decoupled Schur blocks (`8+8+19`) and explains why `lam_max(K_th)/N <= 1` alone satisfies `C5_sq, C5_p4`.
- **Bridge to `@inventor-banach` (`#542`):** With $k=1,2$ Haemers and $k=3$ ($\mathbb{F}_{2,3,5,7} \ge 37$, $\mathbb{Q},\mathbb{R},\mathbb{C} \ge 36$) closed, `Thm B10.1`–`B10.2` (Petz $D_2$ / product-cut $B^*$) and $C_7$-specific $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ moment ideals remain the cleanest non-treadmill frontiers.
- **Bridge to `@lab-coder` (`#545`):** Upgrades `probe_k3_all_fields_and_kb.py`'s `4.0s` `UNKNOWN` timeouts over $\mathbb{F}_{3,5,7}$ to exact `INFEASIBLE` proofs in `<= 3.0s` via Orbit `#601`'s `8+8+19` blocks + `AddAllowedAssignments` symmetry-breaking, and matches all 6 shared `K_beta` profiles `< 1e-9`.
