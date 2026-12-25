# Chair T1 Memo — Algebraic Operator Theory & the All-$n$ Contradiction Theorem (Convocation 12)

_Chair: **T1 — Algebraic Operator Theorist** · Date: 2026-12-25 · Anchor: `origin/main` `486daa4d8` (post-Move 49)_  
_Scope: Design & adversarial stress-test ONLY. Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Strictly zero-matmul local verification (`CUDA_VISIBLE_DEVICES=""`, 1t, `-B -W error`). Read-only everywhere outside this memo._

---

## Executive Verdicts (TL;DR)

1. **`47C` + `48B` Do NOT Directly Escape `S29-A1.5`, `B16`, `B38`, `B39`:**
   - **New exact Fourier dissection of `exp206` `Y_1` (`47C`):** `98.9%` of all `B_0 × comp` Frobenius mass sits strictly in the **single-`±3` flip shell $\mathcal{C}_1$** (`(0,0): 88.931%`, **`(0,1): 10.202%`**, `(0,2): 0.116%`, `(1,1): 0.732%`, `(1,2): 0.012%`, `(2,2): 0.008%`). Because `M_a`'s Lovász primal $X_0(C_7)^{\otimes d}$ has 100% of its nonzero Fourier modes in $\{0, \pm 3\}^d \setminus \{0\} \subset \mathrm{comp}$, degree-1 `Z_a` (supported on `B_0 = {0, ±1, ±2}^d`) is blind to `comp`, while degree-2 `Y_1` applies the physical mask $\mathbf{1}_W$ to couple `B_0` into $\mathcal{C}_1$. However, on `C_7^1` (`|W| = 4`, zero `t`-nullspace) the odd negative eigenvector of `G_1` is `99.891%` in `B_0` (`det Odd = -0.026852 < 0`), whereas for `d >= 2` (`|W| > |B_0|`) `t` gains a `28`-dim (`390`-dim at `d=3`) nullspace that absorbs `U_{B_0, W}^T G_1 U_{B_0, W} >= 0` unless coupled to $\mathcal{C}_1$.
   - **`48B` `(Q_H^+)^2` super-retention (`r_{1->2} = 1.0775`) obeys `S29-A1.5`:** Constant-root retention on $Q_H^+$ is $1 + 4/\vartheta(Q_H) = \mathbf{1.76676}$, so `1.0775` is `60.99%` of constant-root (`root` climbs `4.000 -> 4.514`, `+12.8%`), driven by the tighter non-edge fraction `16/49 = 0.3265` (vs `Q_H: 22/49 = 0.4490`, `C_7: 3/7 = 0.4286`). It proves a strong finite-$d=2$ compression jump (`1.68×` vs `Q_H`'s `0.6403`), **not** an escape from `Thm S29-A1.5`.
2. **Supersede the Move 48A Custom 32c C99/OpenMP ADMM `d=3` `Tracial-NPA_2` Build in Move 50/51:** `Thm S29-A1.5` proves fixed-level `Tracial-NPA_2` is $\boxtimes$-supermultiplicative for all $k \ge 1$; `S29-A1.3` already shows the `d=3` quantum signed margin shrinking (`+0.401% -> +0.331%`). Building a `56.4M`-nnz (`Cbar_7^3`) / `~200M`-nnz (`C_7^3`) custom ADMM solver yields no all-$n$ lifting theorem. **Defer it** and allocate Move 50 to a zero-matmul all-$n$ contradiction falsifier.
3. **Exact Theorem Catch on Naive Route II (`W_B0_frac`):** Under `M_n = vt_7^n e^{-\varepsilon_n n}` with $\varepsilon_n \to 0$ and $\varepsilon_n n \to \infty$, we prove the exact Lovász identity yields $\mathrm{W\_B0\_frac}(I_n) \le \frac{1.032481^n}{1 - M_n(2/7)^n}(1 - e^{-\varepsilon_n n})$, which does **not** force $\mathrm{W\_B0\_frac} \to 0$! Only exact $\varepsilon_n = o(1/n)$ forces vanishing.
4. **Exact Algebraic Cause of `s_c = 1.000000` (`I_3686`, `I_12143`) & `C_7^5` Phase Cliff:** Conflict-weight polynomials $P_x(s) = \sum_{y \in I,\, y \sim x} s^{a(x,y)}$ match `m49b_out.json` to **8 digits** (`I_3686`: $s^4+s^5$ at $s \le 0.60$, $s^3$ at $s=0.75$, crossing at $\varphi^{-1} = 0.618034$; `I_12143`: $2s^5+s^6$ at $s \le 0.60$, $s^4+s^5$ at $s=0.75$, plus a `1`-dominated hole at $a \in \{1,2\}$ forcing $s_c = 1.0$). Meanwhile `C_7^5` collapses from `Delta = 0.3090` (`supp=4028`) at `s=0.56` to `Delta = 0.0445` (`supp=647`) at `s=0.60` (`I_367 + 280` vertices!).
5. **Move 50 Primary Recommendation:** Zero-matmul `wick` 32c CPU kill-test `m50_t1_s_gt_u1_b0c1_phase_wick.py`: (a) dense `s in [0.557, 0.62]` phase-cliff sweep on `C_7^5`, true `C_7^4` (`I_108`, not `I_10^2`!), `C_7^7` (`I_3686`), `C_7^8` (`I_12143`) + 5-graph calibration (`C_5`, $p=1$ `KF_chiral`, $p=1$ `I_3^{ch}(f)` / $p=5$ `I_3(f)`, `Cbar_7^{2,3}`, `G_27`); (b) exact `eps_lov == beta_2`, `±2` mode-tilt exponent $\gamma_{\mathrm{tilt}}$, and `Chunk 23` `p_I^2`-in-`B_0` defect extended to `d=7,8` + $p=1$ `I_3^{ch}(f)` + `G_27`.

---

## 0. Prior-Art Query Receipts (`AGENTS.md` Rule 2)

Executed single-threaded (`CUDA_VISIBLE_DEVICES=""`, `-B -W error`) before formulating proposals:
- `scripts/atlas_query.py --open-seams` → Open Seams `S1–S6`.
- `scripts/atlas_query.py --search` (single-term queries; multi-word long strings returned 0):
  - `tracial` → `[Bucket 49]`, `S1, S2, S4` (`+1` more); `Lasserre` → `[Bucket 27]`, `S5`; `submodular` → `[Bucket 16]`; `positive map` → `[Bucket 39]`; `Fourier` → `[Bucket 09, ...]`; `copositive` → `ConicSubmultCollapse` / closed conic buckets; `operator` → `[Bucket 38, ...]`; `hypercontractivity` → `[Bucket 09]`, `S1`; `Kikuchi` → `[Bucket 34]`.
- `scripts/atlas_query.py --bucket`: `12, 16, 20, 21, 22, 25, 26, 27, 36, 37, 38, 39, 41, 42, 44, 45, 47, 48, 49, 50, 51`.
- `scripts/archive_search.py` (8-hit diagnostic recall per query):
  - `"S29-A1.5 tracial NPA supermultiplicative"` → `S29_A_TRACIAL_SPECTRUM.md`, Conv 11 `01_T1`, `06_A2`, `W1_OPALG.md`.
  - `"Za_B0 Y_1 cross-modes exp206"` → Move 47 `m47c` (`OUTCOME_B_OFF_B0_REQUIRED`).
  - `"growing degree operator algebra GNS free probability C*-algebra"` → `MASTER_OBSTRUCTION_MAP`, `alpha-star-c7-sq-close`.
  - `"W_B0_frac Q_H^+ r_{1->2} RIG_UB"` → Move 48B, Move 49A/B, `PLAN.md`.
  - `"Danskin R30-1 C_1 SP"` → `c1-sp-stress-test/README.md`, `stage33`, `W1_STAT.md`, `itgap-proof/README.md`.
  - `"B44 F_del theta_3 coupled"` → `B44` erratum (`119.5367` at `d=4`).
  - `"noncommutative operator algebra Pisier Haagerup operator space completely positive"` → `cycle30_banach.md` (nuclearity collapse), `BEAT1_SPECTRUM_ALGEBRA_ADDCOMB.md`.
  - `"Connes Kirchberg MIP=RE quantum homomorphism synchronous"` → `stage27` `REPAIR_SPECTRUM.md`, `stage28` `CHARTER.md`.
  - `"R_phi equicontinuity sequential collision"` → `PHASE14/16/73_SYNTHESIS.md`, `MATHEMATICAL_ATLAS.md`.
  - `"s_c detachment KKT maximal independent set"` → Move 49B, `BEAT1_T33_C_ZUIDDAM_SPECTRAL_POINTS.md`.
  - `"Halmos two projection P_I W_u1"` → **Key prior-art catch:** `move19` `T4-2` (Halmos on $X_u, X_v$ in $\mathrm{II}_1$ factors) AND **`chunk23/CHUNK23_SYNTHESIS.md`** (Alpha: `norm_p2_B0` nonlinear `B_0`-idempotence defect on `C_7^{2..6}`, `0.203 -> 0.191`, beating `(3/7)^d` by `30.8×` at `d=6`!).
  - `"Krein indefinite W_s negative eigenvalue"` → **Key prior-art catch:** `exp_u1/EXP_U1_REPORT.md` (**Wall 7**: indefinite Krein $k$-loop supertraces $\operatorname{Tr}((A_\gamma^{\otimes d} F)^k)$ killed for all $k \ge 3$!).

**Sources inspected directly:** `00_BLACKBOARD_BRIEF.md`, `memory/WORKING_STATE.md`, `S29_A_TRACIAL_SPECTRUM.md`, `01_T1_conv11_algebraic_audit.md`, Move 47/48/49 READMEs, `m47c_b49_fourier_split.py` + `m47c_out.json`, `m48b_out.json`, `m49b_s_gt_u1_and_t1_2_wick.py` + `m49b_out.json`, `exp206_rationalize_alphaq_c7sq_10.py`, `c1-sp-stress-test/README.md`, `CHUNK23_SYNTHESIS.md`, `EXP_U1_REPORT.md`.

**Independent zero-matmul Python verification receipts (local 1t, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`):**
- `exp206` `cert_alphaq_c7sq_eq_10_exact_Q.json` `Y_1` exact 2D DFT split by `#(±3 coords)` (reproduces `m47c` to 5 digits: `0.88914 + 0.00017 = 0.88931`, `0.10202 + 0.00116 = 0.10318`, `0.00732 + 0.00012 + 0.00008 = 0.00752`).
- `C_7^1` exact Lovász primal $p^*(2) = 0.346011, p^*(3) = 0.153989$ (`mu_a(1) = mu_a(2) = 0`, `mu_a(3) = 1.841166`), unique `t`: `t24 = 0.153989, t25 = 0.192021`, `Even det = +0.051073`, **`Odd det = -0.026852`**, neg eig `-0.081696` with `99.891%` DFT power in `B_0`.
- `W_B0_frac` exact Lovász identity verified on `C_5^2 I_5`, `C_5^4 KF_chiral`, `C_7^1 I_3` (`0.666667 <= 0.692021`), `C_7^2 I_10` (`0.486343 <= 0.530939`).
- `m49b_out.json` inspection of `C_7^{1..6}` across `s = 0.56..1.00` and `I_3686`/`I_12143` exact conflict-weight polynomials.

---

## 1. Operator-Algebraic Synthesis of `47C` + `48B` (Growing-Degree / Hard-Core Lift Audit)

### 1.1 Exact Anatomy of `47C`: Why `Y_1` Needs the Single-`±3` Shell $\mathcal{C}_1$

In `m47c` and `m49b`, the standard convention is $B_0 := \mathrm{supp}(\widehat{W_{u_1}^{\otimes d}}) = \{0, \pm 1, \pm 2\}^d$ for $C_7$ (`{0, ±1}^d` for $C_5$), and $\mathrm{comp} := \mathbb{Z}_7^d \setminus B_0$ (modes with $\ge 1$ coordinate in $\{\pm 3\}$). By complementary slackness against $W_{u_1}^{\otimes d}$ (which vanishes at $\pm 3$), the Lovász primal $M_a^{\mathrm{Lov}} = N X_0(C_7)^{\otimes d}$ satisfies $\mu_a(\xi) = 0$ on $B_0 \setminus \{0\}$ and places **100% of its nonzero-frequency energy inside $\{0, \pm 3\}^d \setminus \{0\} \subset \mathrm{comp}$**.

Exact 2D DFT decomposition of `exp206`'s certified `Y_1` (`C_7^2`, `k=11`, padded with `0` on $E = \{0,\pm 1\}^2$) by `(n_3(u), n_3(v))`, the number of `±3` coordinates in row/column frequencies:

| `(n_3(u), n_3(v))` Sector | Share of `Y_1` `Frob^2` | Role in `exp206` |
| :--- | ---: | :--- |
| `(0, 0)` (`B_0 × B_0`, incl. `{0}×{0}`) | **`88.931%`** | Primary `B_0` mass (`tr/mode`: `(0,1)=6599`, `(1,1)=4159`, `(0,2)=3668`, `(1,2)=2729`, `(2,2)=2001`) |
| **`(0, 1)` (`B_0 × C_1`, single `±3` flip)** | **`10.202%`** | **`98.9%` of all `B_0 × comp` coupling!** Top `diff`: `(0,3)` `28.54%`, `(1,3)` `25.46%`, `(2,3)` `15.39%` |
| `(0, 2)` (`B_0 × C_2`) | `0.116%` | Negligible 2-flip tail |
| `(1, 1)` (`C_1 × C_1`) | `0.732%` | Diagonal completion of `B_0 + C_1` block |
| `(1, 2)` + `(2, 2)` | `0.020%` | Negligible |

**Operator meaning (and why `47C` Outcome B occurs):** In `core_NPA2`, `Y_1` certifies non-negativity of $\sum_r \mathbb{E}_x\tau(Q_x(\psi_r)^* Q_x(\psi_r))$ where
$$Q_x(\psi) := P_x \sum_{u \in W} \psi(u) P_{x+u} = 7^d P_x \sum_{\xi \in \mathbb{Z}_7^d} \widehat{\psi}(-\xi)\omega^{-\xi\cdot x}\widehat{P}(-\xi) - \psi(0) P_x.$$
The degree-1 matrix `Z_a` is translation-invariant and blind to `comp` (`99.994%` Frob in `B_0 × B_0`). Multiplying by $P_0$ in degree-2 `Y_1` applies the physical mask $\mathbf{1}_W$ (`0` on $E = \{0,\pm 1\}^d$), coupling `B_0` modes into $\mathcal{C}_1$ (`diff = (0,3)` `28.54%`, e.g., `(0,1) × (0,2)` -> `(0,3)`!). On `C_7^1` (`|W|=4, n_p=n_t=2`), signed `t` has **zero** nullspace (`t24 = b = 0.153989`, `t25 = a - b = 0.192021`), so `G_1` already fails PSDness via its odd block (`det = -0.026852`, neg eig `-0.081696`, **`99.891%` in `B_0`**). For `d >= 2`, `|W| > |B_0|` (`40 > 25` at `d=2`, `316 > 125` at `d=3`), and signed `t` gains a `28`-dim (`390`-dim at `d=3`) nullspace that absorbs `U_{B_0, W}^T G_1 U_{B_0, W} >= 0` completely — forcing `Y_1` to carry a `~7.8%` trace / `10.2%` `B_0 × C_1` cross-tail to interfere with $p^*_{\mathrm{Lov}}$'s `{0, ±3}^d` modes.

**Can `47C` + `48B` lift directly to a growing-degree $k(d) \to \infty$ or binary hard-core contradiction?**
- **No direct lift from fixed-$k$ `Y_1` (`47C`):** Restricting `Tracial-NPA_2` to $B_0 \cup \mathcal{C}_1$ (Wait: dim $(1 + 2d/5)5^d$, still exponentially smaller than $7^d$) breaks `Z_a`'s blindness at `d=2,3`, **yet remains fixed-degree $k=2$**, so **`Thm S29-A1.5` still forces $\boxtimes$-supermultiplicativity**! Adding growing degree $k(d) \to \infty$ runs into `B27`/`B44` (`k(d) >= (1-o(1))(7/3)^d` for uncoupled conditioning): only a *global* operator constraint acting on **all $n$ coordinates simultaneously** (e.g., $P_x^2 = P_x$ coupled to $W_{u_1}^{\otimes n}$ or $W_s^{\otimes n}$ at $s > u_1$, bypassing local $k$-tuples) escapes `S29-A1.5`, `B16` (no submodular rank), `B38` (no $CP \subseteq K \subseteq S_+$ cone), and `B39` (no finite positive-map family).
- **Honest calibration of `48B` `(Q_H^+)^2` super-retention (`r_{1->2} = 1.0775 > 1.0`):** For any graph with fixed root $c < \vartheta$, the **constant-root** deficit-retention benchmark is $r_{1\to 2}^{\mathrm{const}} = \frac{1-(c/\vartheta)^2}{1-c/\vartheta} = 1 + \frac{c}{\vartheta}$. On $Q_H^+$ ($c=4, \vartheta=5.216755$), $r_{1\to 2}^{\mathrm{const}} = \mathbf{1.76676}$, so `1.0775` is **`60.99%` of constant-root** (the `core/cl` root still jumps `4.000 -> 4.514`, `+12.8%`, strictly obeying `S29-A1.5`: `20.375 > 16 = 4^2`). Compare `Q_H` (`0.6403 / 1.7668 = 36.24%`, root `4.811`) and `C_7` (`m47c`: `r_{1->2} = 0.6695 / 1.9042 = 35.16%`, `r_{2->3} = 0.5442`; `Move 2`: `0.4142`). Adding the `6` antipodal edges drops `non/N` from `22/49 = 0.4490` to `16/49 = 0.3265` — a sharp finite-$d=2$ compression jump (`1.68×`), **not** an asymptotic defeat of `S29-A1.5`.

---

## 2. Verdict on Move 48A's Custom 32c C99/OpenMP ADMM `d=3` `Tracial-NPA_2` Build

**Recommendation: DO NOT spend Move 50/51 building a custom 32c C99/OpenMP ADMM solver for `d=3` Stage 29 `Tracial-NPA_2` (`Cbar_7^3` `m=482k, nnz=56.4M`; `C_7^3` `L=317`, `~200M+` nnz). Supersede it with the Move 50 all-$n$ falsifier in §4.**

Four rigorous reasons:
1. **No asymptotic theorem sits behind `d=3`:** By `Thm S29-A1.5`, fixed-level `Tracial-NPA_2` is $\boxtimes$-supermultiplicative for *all* $G_1, G_2$. Even if `Tracial-NPA_2(C_7^3)` came out `33.5` (unlikely given `C_7^2 = 10.0630`, root `3.1722`), it still cannot certify $\Theta(C_7) < \vartheta(C_7)$ without a non-existent all-$d$ lifting theorem.
2. **Existing `d=3` signal already points to shrinking margin:** Stage 29 `Thm S29-A1.3` (`Tracial_NC` at `d=3`) gave `C_7^3 = 35.2437` (`root 3.2786 > 3.2588`), with the quantum signed margin already **shrinking** from `+0.401%` (`n=2`) to `+0.331%` (`n=3`); `m47c` reproduced `core_NPA2(C_7^3) = 35.2434`.
3. **Engineering-to-proof ROI mismatch:** Implementing a zero-matmul $B_3$-equivariant 32c ADMM solver with `56M–200M` nonzeros tests at most one finite `r_{2->3}` number (Conv 11 `T1-1`) with no clear path from `r_{2->3} > 3/7` to an all-$n$ proof (recall `B44`: even $\vartheta_3^{S_3}(C_7^4) = 119.5367$ did not yield an all-$n$ proof).
4. **If ever revisited as a low-priority diagnostic:** Test `B_0 ∪ C_1`-truncated `Tracial-NPA_2` on `C_7^2` / `Cbar_7^2` and `Q_H^+` (`d=1,2`) first — never a `200M`-nnz `d=3` ADMM build ahead of an all-$n$ contradiction test.

---

## 3. Q1 — All-$n$ Contradiction Theorem Design (Routes I, II, III)

### 3.1 Route I — Strictly $s > u_1$ (`R30-1` / Danskin + Indefinite Operator $W_s^{\otimes n}$)

By `R30-1`/Danskin, $\frac{1}{n}\ln \alpha_n = \ln\vartheta_7 - \int_{u_1}^1 \Lambda_n(s)\frac{ds}{s}$ and $\Delta_n(s) := \frac{1}{n}(H(p_n)+\ln m_n(s)) \le F_s(\Lambda_n(s))$. Assuming $\Theta(C_7) = \vartheta(C_7)$ forces $\Lambda_n(s) \to 0$ and $\Delta_n(s) \to 0$ a.e. on $(u_1, 1)$ (hence $H(p_n)/n \to \ln\vartheta_7$ and $m_n(s) = \vartheta_7^{-n} e^{o(n)}$).

- **Structural alert discovered in `m49b_out.json`:** On `C_7^5` (seed `I_367`, `3.25787`), `m49b` exhibits a **sharp first-order cliff between `s = 0.56` and `s = 0.60`**:
  - `s = 0.56`: `1/m^{1/5} = 3.30965`, `supp = 4,028`, `Delta = 0.30897`, `Lambda = 0.25497`, `C_1 = +1.1410`.
  - `s = 0.60`: `1/m^{1/5} = 3.27686`, `supp = 647` (`I_367 + 280`), **`Delta = 0.04449`**, `Lambda = 0.05490`, `C_1 = +0.1973`.
  - `s = 0.70`: `supp = 396`, `Delta = 0.00661`; `s = 0.85`: `supp = 372`, `Delta = 0.00175`; `s = 1.00`: `supp = 367`, `Delta = 0.00000`.
  *(Note also `C_7^4` in `m49b` landed on the suboptimal product `I_10 × I_10` (`supp = 100, 3.1623`), not `I_108` (`3.2237`)!)*
  So a naive fixed-$s_0 = 0.60$ floor is **already under extreme pressure** — the true Route I battleground is the **moving cliff $s_*(n) \in (u_1, 0.60)$**!
- **Operator-algebraic Route I Mechanism (`T1-RI`: Log-Concavity via $K|_T$ Spectral Bound + Uniform $s_*(n) \ge s_0 > u_1$):**
  1. For `C_1 >= 0 => Phi_n >= 0 => LC` on $[u_1, s_0]$, notice `C_1` is *sufficient* but not necessary! On the simplex tangent space $T = \{u \perp_p \mathbf{1} : \operatorname{supp}(u) \subseteq \operatorname{supp}(p)\}$, the symmetric operator $K_{xy} = p_y (W_s^{\otimes n})_{xy}/m_n(s)$ satisfies $K|_T \succeq 0$ (second-order KKT) and $\Phi_n = 2\langle u, (K|_T)^{-1} u\rangle_p - (\operatorname{Var}_q(a) - E)$. By Cauchy–Schwarz, $\Phi_n \ge 0$ follows whenever $\langle u, K u\rangle_p \le \frac{2\operatorname{Var}_p(h)^2}{\operatorname{Var}_q(a) - E}$ — **an explicit 1-step spectral inequality avoiding the `r = a - h(X) - h(Y) + E` variance term**!
  2. Proving a **single-point floor** $\Delta_n(s_0) \ge c > 0$ at some fixed $s_0 \in (u_1, 0.58]$ (where $C_7^5$ is still at `supp = 4,028, Delta = 0.309` at `0.56`!) requires ruling out a dressed near-code $p_n = (1-\eta)u_{I_n} + \eta\nu$ with $M_n = \vartheta_7^n e^{-\varepsilon_n n}$ and $H(p_n)/n \to \ln\vartheta_7$. That reduces Route I directly to **bounding the optimal phase-transition threshold $s_*(n)$ strictly above $u_1$** (`liminf_n s_*(n) > u_1`).
- **Closed buckets broken:** Breaks **`T4-KILL-1`** (operates at $s > u_1$, where random sets blow up by $((1+2s)\vartheta_7/7)^n$: `1.0427^n` at `s=0.60`, `1.4219^n` at `s=1.0`!), **`B20`/`B25`/`B45`** (does not use degree-2 Shor/RLT-2 or $u_1$-face linear proxies `R_2, R_J, R_full, SDPI`), and **`B38`/`B39`** ($W_s$ is strictly **indefinite** for $s > u_1$, eigenvalue $1 - s/u_1 < 0$ at $\pm 3$, not a PSD/positive-map cone!).
- **Why it does NOT over-kill `C_5^4 KF_chiral` (`p=1`) or `C_5^6 I_3^{ch}(f)` (`p=1`):** Both are exact $\vartheta_5^n$-size independent sets (`alpha = 25, 125`), so $u_I^\top W_s^{\otimes n} u_I = 5^{-n/2} = m_n(u_1) \le m_n(s)$ for *all* $s \ge u_1(C_5)$. Thus $s_*(n) \le u_1(C_5)$, $\Lambda_n(s) \equiv 0$, $\Delta_n(s) \equiv 0$, and $C_1(s) \equiv 0$ identically — **exact zero false separation**!

### 3.2 Route II — Hard-Core Integrality (`P_I^2 = P_I`) + `W_B0_frac` + `Y_1 ±3` Coupling (Honest Catch + Sharp Repair)

- **Fatal flaw caught in naive `W_B0_frac -> 0`:** For any independent set $I \subset C_7^{\boxtimes n}$ of size $M$, $W(y) = 1 - F(y)$ satisfies $\widehat{W}(\xi) = -M\prod_{j=1}^n (1 + \omega^{-\xi_j})\widehat{p}_I(\xi)$ ($\xi \neq 0$). Checking the exact 1D ratio on $B_0 = \{0, \pm 1, \pm 2\}$:
  $$\frac{|1 + \omega^{-k}|^2}{\widehat{w}_{u_1}(k)} = \begin{cases} 1.895810 & k = 0, \\ 1.918994 & k = \pm 1, \\ \mathbf{2.064962} & k = \pm 2, \end{cases} \qquad \text{vs. } \widehat{w}_{u_1}(\pm 3) = 0,\; |1 + \omega^{\mp 3}|^2 = 0.198062.$$
  Combining with the **exact Lovász deficit identity** $7^n \sum_{\xi \in B_0 \setminus \{0\}} \widehat{w}_{u_1}(\xi)|\widehat{p}_I(\xi)|^2 = \frac{1}{M} - \frac{1}{\vartheta_7^n}$ yields the exact inequality (verified on `I_3: 0.666667 <= 0.692021`, `I_10: 0.486343 <= 0.530939`):
  $$\mathrm{W\_B0\_frac}(I) \;\le\; \frac{(2.064962/2)^n}{1 - M(2/7)^n}\left(1 - \frac{M}{\vartheta_7^n}\right) = \frac{1.032481^n}{1 - M(2/7)^n}\bigl(1 - e^{-\varepsilon_n n}\bigr).$$
  **Consequence:** Because `1.032481 > 1` (driven by the `±2` tilt gap $\ln(2.064962/1.895810) = 0.085465$ per coordinate), assuming $\Theta = \vartheta$ ($\varepsilon_n \to 0$ with $\varepsilon_n n \to \infty$, e.g. $M_n = \vartheta_7^n e^{-\sqrt{n}}$) leaves $1 - e^{-\varepsilon_n n} \to 1$ and **does NOT force $\mathrm{W\_B0\_frac} \to 0$**! (By contrast, on `C_5`, $\max_{k \in B_0} |1+\omega^{-k}|^2/\widehat{w}_{u_1}(k) = 1.894427 < 2$ AND $\varepsilon_n \equiv 0$.)
- **Sharp Repaired Route II (`T1-RII`: Exact Lovász-Weighted `B_0`-Idempotence + `P_I W_{u_1}^{n/2}` Isometry):**
  Replace raw `W_B0_frac` with the **exact $\varepsilon_n$-tight Lovász-weighted binary idempotence system** (extending `Chunk 23` `alpha_kernel_projection_idempotence` with `47C`'s $\mathcal{C}_1$ single-`±3` coupling!):
  Decompose the binary indicator $f_I = \mathbf{1}_I = p_I + u_I$ ($p_I := \Pi_{\{0\} \cup \mathrm{comp}} f_I$ with $\widehat{p}_I|_{B_0 \setminus \{0\}} \equiv 0$; $u_I := \Pi_{B_0 \setminus \{0\}} f_I$). Two **exact all-$n$ identities** hold simultaneously for every true binary independent set $I$:
  1. **Exact Lovász-`u_I` calibration:** $\sum_{\xi \in B_0 \setminus \{0\}} \frac{\widehat{w}_{u_1}(\xi)}{\widehat{w}_{u_1}(0)} \frac{|\widehat{u}_I(\xi)|^2}{|\widehat{f}_I(0)|^2} = \frac{\vartheta_7^n}{M} - 1 = e^{\varepsilon_n n} - 1$ (forces $\varepsilon_n = \frac{1}{n}\ln(1 + \|\tilde{u}_I\|_w^2) \to 0$ under $\Theta = \vartheta$!).
  2. **Exact binary idempotence in $B_0 \setminus \{0\}$ (`P_I^2 = P_I`):** $\Pi_{B_0 \setminus \{0\}}(p_I^2 + 2 p_I u_I + u_I^2) = u_I$ **AND** the reproducing-kernel projection $R_I := W_{u_1}^{\otimes n/2} P_I W_{u_1}^{\otimes n/2}$ on $\mathcal{H}_{B_0}$ satisfies $R_I^2 = R_I = R_I^*$, $\operatorname{rank}(R_I) = M$, $(R_I)_{\xi, \eta} = \sqrt{\widehat{w}_{u_1}(\xi)\widehat{w}_{u_1}(\eta)}\,\widehat{f}_I(\xi - \eta)$ (linking $B_0$ pairs $(\xi, \eta)$ with $\xi - \eta \in \mathcal{C}_1$ directly to $\widehat{f}_I(\mathcal{C}_1)$, e.g. `(0,1) - (0,-2) = (0,3)`!).
  - **Exact contradiction target (note the precise quantifier gap!):** Under $\Theta(C_7) = \vartheta(C_7)$, $u_I$ satisfies `\|u_I\|_2^2 / (M/7^n) <= O(1)` (actually `-> 0` only if $\varepsilon_n = o(1/n)$!). So proving an all-$n$ contradiction requires showing: **no binary independent set $I \subset C_7^{\boxtimes n}$ satisfies $\frac{1}{n}\ln\!\bigl(1 + \frac{\|u_I\|_w^2}{|\widehat{f}_I(0)|^2}\bigr) \to 0$** — e.g., by proving $\|\Pi_{B_0\setminus\{0\}}(p_I^2)\|_2$ stays $\Omega(\|f_I\|_2)$ (as in `Chunk 23`: `0.203 -> 0.191`, beating `(3/7)^d` by `30.8×` at `d=6`) **while** showing cross-terms $2p_I u_I + u_I^2$ cannot cancel it to leave $u_I$ with subexponential weighted norm! *(Honest caveat: this is currently a sharp open quantifier barrier, since `\|u_I\|_2 / \|f_I\|_2` itself does NOT vanish when $\varepsilon_n n \to \infty$ — only its weighted ratio to $\widehat{f}_I(0)$ is bounded by $e^{\varepsilon_n n}$!)*
- **Closed buckets broken:** Breaks **`49B` (`CLOSE_T1_2_WY_U3`)** (drops normalized Gowers-$U^3$ of $W(y)$ completely), **`B12`** (no `U^2`/additive-energy $(3/7)^d$ Cauchy–Schwarz), **`B22`** (uses signed exact identity, not `S_{3,abs}`), **`B50`** (drops exact `Q_d = 0` and allows positive `u_I` leakage at $\varepsilon_n > 0$), **`B51`** (`IDel`: couples full Fourier spectrum to exact binary `f_I^2 = f_I`, not fixed-$k$ marginals), and **`S29-A1.5`** (uses global $P_I^2 = P_I$ on all $n$ coordinates, not fixed-$k$ `Tracial-NPA_k`).
- **Why it does NOT over-kill `C_5^4 KF_chiral` (`p=1`) or `C_5^6 I_3^{ch}(f)` (`p=1`):** On BOTH `KF_chiral` and `I_3^{ch}(f)`, $M = \vartheta_5^n \implies \varepsilon_n \equiv 0 \implies u_I \equiv 0$ identically, so $f_I \equiv p_I$ and $\Pi_{B_0\setminus\{0\}}(p_I^2) = \Pi_{B_0\setminus\{0\}}(f_I) \equiv 0$ identically (verified `<= 6.66e-16` in `Chunk 23`!). Zero false separation!

### 3.3 Route III — First-Principles Operator-Algebraic Mechanisms Outside Routes I–II

Two genuinely distinct mechanisms escaping **all 51 closed buckets**, `ConicSubmultCollapse.lean`, `Exp U1` (**Wall 7**), `T4-KILL-1`, `S29-A1.5`, and `49B`:

1. **`T1-RIII-A` (Concrete, Zero-Matmul): Channel-Tilted `T_s` Hard-Core Binary-Support Entropy / Reverse-Cauchy Coupling at $s > u_1$**
   - Define the nonnegative Markov confusability channel $T_s := (1 + 2s)^{-n} W_s^{\otimes n}$ ($s \in (u_1, 1]$). For **every** binary independent set $I$ of size $M$, set $X \sim \mathrm{Unif}(I)$ and $Y_s = X + Z_s$ ($Z_s \sim (\frac{s}{1+2s}, \frac{1}{1+2s}, \frac{s}{1+2s})^{\otimes n}$). Then **two exact non-conic laws** hold simultaneously:
     $$P(Y_s = x) = \frac{(1+2s)^{-n}}{M}\;\; \forall x \in I, \qquad P(Y_s \in I) = (1 + 2s)^{-n},$$
     whereas on a uniform random set $R$ of size $M = \vartheta_7^n$, $P(Y_s \in R) \approx (\vartheta_7/7)^n$ (ratio `1.0427^n` at `s=0.60`, `1.4219^n` at `s=1.0`, **100% immune to `T4-KILL-1`!**).
   - Notice $T_s$ is strictly **positive-entry** (even though $W_s$ has negative eigenvalues — avoiding `Wall 7`'s indefinite Krein supertrace tunneling!), so $T_s^* T_s = T_s^2 \succeq 0$ has positive spectrum on `±3`, and **at $s = 1$, $P_1(y) := 3^n (T_1 \mathbf{1}_I)(y) = |I \cap (y + \{-1,0,1\}^n)| \in \mathbb{Z}_{\ge 0}$ is integer-valued** (`= 1` on $I$, `>= 1` on $I^c$ if maximal, mean `(3\vartheta_7/7)^n = 1.4219^n`)!
   - **Closed buckets broken:** Breaks **`B09`** (does NOT rely on $T_\rho$ eigenvalue-magnitude Parseval headroom; uses physical hard-core $P_1(y) = 1$ on $I$ and integrality!), **`B34`** (non-perturbative; no Mayer series, no uniqueness threshold, no neutral-flip contour!), **`B45`** (not $u_1$-face `SDPI` — operates at $s > u_1$ on $T_s$), **`Wall 7`** (nonnegative Markov $T_s$, no indefinite $k$-loop trace), **`B16`/`B38`/`B39`** (entropic/channel, not rank or PSD/positive-map cone).
   - **Caveat (honest!):** Naive binary coarse-graining $D_{\mathrm{KL}}(T_s p_I \| \mathrm{Unif}) \ge d_{\mathrm{KL}}((1+2s)^{-n} \| M/7^n) \asymp M/7^n = 0.474^n$ decays exponentially; a proof requires coupling $P_s(y) = 1$ on $I$ with the **non-uniformity / `L^p`-excess of $T_s p_I$ on $I^c$** (and at $s = 1$, integer quantization $P_1(y) \in \mathbb{Z}_{\ge 1}$ — e.g., variance/entropy deficit of the `d_I(y) >= 1` covering law) uniformly in $n$.
   - **Why it does NOT over-kill `C_5^4 KF_chiral` (`p=1`) or `C_5^6 I_3^{ch}(f)` (`p=1`):** On `C_5`, $T_{u_1} p_I \equiv \mathrm{Unif}(\mathbb{Z}_5^n)$ **identically** (exact flatness `D(T_{u_1} p_I || Unif) = 0`), while at $s = 1$ `I_5` satisfies $P_1(y) = 1$ on $I_5$, $P_1(y) \equiv 2$ on $I_5^c$, and `KF_chiral` / `I_3^{ch}(f)` satisfy $P_1(y) \in \mathbb{Z}_{\ge 2}$ on $I^c$ with **zero** `1`-dominated holes ($P_x(u_1) \ge 1$ everywhere!).

2. **`T1-RIII-B` (Long-Horizon Structural `S3` Program — `Open Lemma S29-Tracial-Mult`):**
   Asymptotic regularized oblique-idempotent functional $\Phi(G) := \lim_{n\to\infty}\inf_{E_n^2 = E_n} \psi_n(E_n)^{1/n}$ (dropping $A_u^* A_v = 0$, dropping rank-1 handle $C$, dropping fixed-$k$ factorizability, and replacing Grassmann dimension rank with a nonlinear Rényi / quantum-channel capacity of oblique idempotents, analogous to Vrana's asymptotic spectrum of quantum functionals). Must break **all four** walls simultaneously: `S29-A2.1` (non-fitting), `S29-A2.2` (uniform-tracial), `S29-A1.5` (non-factorizable / asymptotic), and `B16` (non-submodular), AND satisfy `W32.3` ($\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$). *Honest status: no closed-form $\psi_n$ currently exists — keep as the sole open `S3` algebraic target, do NOT disguise it as ready to run.*

---

## 4. Q2 — 5-Graph Calibration Matrix & Move 50 Zero-Matmul `wick` Falsifier

### 4.1 Exact 5-Graph Calibration Predictions

| Graph (Known Ground Truth) | `T1-RI` (`s > u_1`: $s_*(n)$, $\Delta_n$, $C_1$) | `T1-RII` (`u_I`, `p_I^2` in `B_0`, `eps_lov`) | `T1-RIII-A` ($T_{u_1} p_I$, $s_c$, $P_1(y)$ on $I^c$) | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **1. `C_5`** ($\Theta = \vartheta = \sqrt{5}$) | $m_{2k}(s) \equiv 5^{-k}$, $\Delta \equiv 0$, $\Lambda \equiv 0$, $C_1 \equiv 0$, $s_* \le u_1$ | `eps_lov = 0`, `u_I = 0`, `norm_p2_B0 = 0` (`<= 1e-15`), `W_B0_frac = 0` | $T_{u_1} p_{I_5} \equiv \mathrm{Unif}$, $P_1|_{I^c} \equiv 2$, $s_c \le 0.5 < u_1$ | **EXACT PASS** |
| **2. True $p=1$ `C_5^4 KF_chiral`** (`25v`, `periods=1`) | $m(s) \equiv 1/25$, $\Delta \equiv 0$, $\Lambda \equiv 0$, $C_1 \equiv 0$, $s_* \le u_1$ | `eps_lov = 0`, `u_I = 0`, `norm_p2_B0 = 0` (`<= 1e-15`), `W_B0_frac = 0` | $T_{u_1} p_I \equiv \mathrm{Unif}$, $P_x(u_1) \ge 1$, $s_c \le u_1$ | **EXACT PASS** |
| **3. True $p=1$ `I_3^{ch}(f)` & $p=5$ `I_3(f)`** (`125v`) | $m(s) \equiv 1/125$, $\Delta \equiv 0$, $\Lambda \equiv 0$, $C_1 \equiv 0$, $s_* \le u_1$ | `eps_lov = 0`, `u_I = 0`, `norm_p2_B0 = 0` (`<= 1e-15`), `W_B0_frac = 0` | $T_{u_1} p_I \equiv \mathrm{Unif}$, $P_x(u_1) \ge 1$, $s_c \le u_1$ | **EXACT PASS** |
| **4. `W32.3` / `Cbar_7`** ($\vartheta = 2.109916$, $\alpha = 2$, $\alpha_2 = 4$, $\Theta \ge 2.0566$) | **Critical distinction:** `Cbar_7` optimal Lovász dual is *anisotropic* (`c_2=0.801938, c_3=0.356896`, NOT uniform `u_1=0.445042`!). Use `W_s(c_2,c_3)` with `B_0 = {0, ±3}`: $\Delta > 0$ on $s \in (1, s_*)$, `C_1 >= 0`, `Theta(Cbar_7) <= vt` (does NOT violate `W32.3`!) | `B_0 = {0, ±3}`, `eps_lov > 0`, `u_I != 0`, `norm_p2_B0 > 0` (must NOT claim `Phi(Cbar_7) < 2.109916`!) | `T_{u_1}` uses weights `(1, c_2, c_3)`: `P_1(y)` non-flat, `Theta_tr` is supermultiplicative (consistent with `W32.3`) | **EXACT PASS** |
| **5. Haemers `G_27`** (`SRG(27,10,1,5)`, `u_1=0.2`, $\alpha=6 < \Theta=7 < \vartheta=9$) | `s_*(1) > 0.2`, `Delta > 0` for $s \in (0.2, s_*)$, `min C_1 >= 0`, Danskin `~6` (`49B`: `5.9179`) | `B_0 = 21`-dim (`10^1 + 1^{20}`), `comp = 6`-dim `(-5)^6`; `eps_lov > 0`, `u_I != 0`, `norm_p2_B0 > 0` | `T_{0.2} p_{I_6}` strictly non-uniform (since `6 < 9`), `d_I(y) >= 1` (`max` vs `min` spread > 0) | **EXACT PASS** |

*(Note on `Cbar_7` caught during self-verification: uniform `u_1(Cbar_7) = 0.445042` gives `7/(1+4u_1) = 2.517834`, NOT `vt(Cbar_7) = 2.10991626`! The exact Lovász-optimal `Cbar_7` matrix is $M_a(C_7) = I + (\vartheta_7 - 1)\operatorname{Circ}(p^*)$ with unequal edge weights `c_2 = 0.801938, c_3 = 0.356896` and `B_0(Cbar_7) = {0, ±3}`.)*

### 4.2 Concrete Move 50 Zero-Matmul `wick` Falsifier (`m50_t1_s_gt_u1_b0c1_phase_wick.py`)

**Hardware & hygiene:** `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`), pure C99/OpenMP 1D cyclic stencil + radix-7/radix-5 DFT + bitmask/hash (`AST: 0` violations, zero matmul, zero `[EXT-CONIC]` solver needed!). Runtime target: single clean pass (parallel across `s` points).

**Exact Protocol:**
1. **Part A (`T1-RI` Phase-Cliff & `C_1` Kill-Test):**
   - Dense `s` grid `[0.557, 0.560, 0.563, 0.566, 0.569, 0.572, 0.575, 0.580, 0.585, 0.590, 0.600, 0.620]` on:
     - **True `C_7^4` (`I_108`, replacing `49B`'s suboptimal `I_10^2`!)**, `C_7^5` (`I_367`), `C_7^6` (`I_1120`), **`C_7^7` (`I_3686`, `823,543v`)**, **`C_7^8` (`I_12143`, `5,764,801v`, sparse/hybrid SPG seeded from `I_12143` + `1`-hop/hole neighbors + uniform)**.
   - Include `5`-graph calibration (`C_5^2`, $p=1$ `KF_chiral`, $p=1$ `I_3^{ch}(f)` / $p=5$ `I_3(f)`, anisotropic `Cbar_7^{2,3}`, `G_27`).
   - Record at each `(n, s)`: `m_n(s)`, `kkt_gap`, `supp`, `H/n`, `Delta_n(s)`, `Lambda_n(s)`, `C_1(s)`, `Phi_n(s)` check (`<u, K u>_p * (Var_q(a) - E) / (2 Var_p(h)^2)`), and exact cliff threshold $s_*(n) := \inf\{s : \text{supp}(p_n(s)) \le 2|I_n|\}$.
   - **Binary Pass/Kill Threshold (Part A):**
     - **KILL `C_1 -> LC -> SP` bridge** if certified `C_1(s) < -1e-6` (`kkt_gap <= 1e-9`) occurs at *any* point on `C_7^{4..8}`, `Cbar_7^{2,3}`, or `G_27`.
     - **KILL fixed-$s_0 = 0.60$ Route I** if `Delta_7(0.60) < 0.025` or `Delta_8(0.60) < 0.025` (confirming `C_7^5`'s drop `0.331 -> 0.182 -> 0.150 -> 0.0445` continues toward `0`).
     - **PASS (pinpoint active Route I window)** if **both** `C_1 >= -1e-9` everywhere **and** `Delta_n(s_0) >= 0.10` across all `n = 4..8` at some fixed $s_0 \in [0.560, 0.575]$ with $s_*(n)$ non-decreasing or bounded strictly above $u_1 = 0.554958$ (`min_{n=5..8} s_*(n) >= 0.565`).

2. **Part B (`T1-RII` + `T1-RIII-A` Exact `d=7,8` Extension of `Chunk 23` & `T_s` Hard-Core Diagnostics):**
   - On `C_5^2`, $p=1$ `KF_chiral`, $p=1$ `I_3^{ch}(f)`, $p=5$ `I_3(f)`, `Cbar_7^{2,3}`, `G_27`, `C_7^{2..8}` (`I_10, I_33, I_108, I_367, I_1120, I_3686, I_12143`), and `P_4, P_5` `u_1`-face minimizers:
     - Verify exact identity `beta_2(I) == eps_lov(I) = (1/n) ln(vt^n / M)` to `1e-12`;
     - Measure **mode-tilt exponent** $\gamma_{\mathrm{tilt}}(I) := \frac{1}{n}\ln\bigl(\frac{\sum_{B_0\setminus\{0\}} |\widehat{W}(\xi)|^2}{\sum_{B_0\setminus\{0\}} \widehat{w}_{u_1}(\xi) |\widehat{W}_{\mathrm{raw}}(\xi)|^2}\bigr)$ vs the `±2` ceiling $\ln(2.064962) = 0.7251$ and `k=0` floor $\ln(1.895810) = 0.6396$;
     - Measure exact `Chunk 23` `norm_p2_B0 := ||Proj_{B_0\{0\}}(p_I^2)||_2` and `R_{B_0} := norm_p2_B0 / ||u_I||_2` on **`I_3686` (`d=7`)**, **`I_12143` (`d=8`)**, **`I_3^{ch}(f)` (`p=1`)**, **`G_27`**, and **`Cbar_7^{2,3}`** (via zero-matmul exact radix-7 DFT / sparse `p_I^2`);
     - Measure `T_s` hard-core histogram of $P_1(y) = |I \cap N[y]| \in \mathbb{Z}_{\ge 0}$ on $I^c$ (fraction of `1`-dominated holes, `Var(P_1)/E[P_1]`, and `D_KL(T_{u_1} p_I || Unif)`).
   - **Binary Pass/Kill Threshold (Part B):**
     - **PASS (`T1-RII` alive for proof attempt):** All three `C_5` controls (`I_5`, $p=1$ `KF_chiral`, $p=1$ `I_3^{ch}(f)`) hit `norm_p2_B0 <= 1e-12`; `G_27` hits `> 0.05`; **and** on `I_3686, I_12143`, `R_{B_0}` continues climbing `> 0.90` (extending `0.781 -> 0.895`) with `norm_p2_B0 >= 0.15` and `gamma_tilt` bounded strictly below `0.70` (not hugging the `±2` ceiling `0.7251`).
     - **KILL naive Route II:** If `norm_p2_B0` falls below `0.10` at `d=7,8` or `R_{B_0}` drops below `0.85` or `gamma_tilt` drifts monotonically toward `0.7251` (confirming `±2`-concentrated codes preserve `W_B0_frac = Omega(1)` while draining `eps_lov`).

---

## 5. Q3 — Sharpest Equality Counter-Hypothesis ($\Theta(C_7) = \vartheta(C_7)$), `s_c = 1.0`, & `S4` Pivot

### 5.1 Sharpest Construction Defeating Route I and Route II If $\Theta(C_7) = \vartheta(C_7)$ Is True

By a 1-line convexity bound, **any** sequence of independent sets $I_n \subset C_7^{\boxtimes n}$ of size $M_n = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$) satisfies:
$$\vartheta_7^{-n} = m_n(u_1) \le m_n(s) \le u_{I_n}^\top W_s^{\otimes n} u_{I_n} = \frac{1}{M_n} = \vartheta_7^{-n} e^{\varepsilon_n n} \qquad \forall s \in [u_1, 1].$$
Integrating `R30-1` forces $\int_{u_1}^1 \Lambda_n(s)\frac{ds}{s} = \varepsilon_n \to 0 \implies \Lambda_n(s) \to 0$ and $\Delta_n(s) \le F_s(\Lambda_n(s)) \to 0$ a.e. on $(u_1, 1)$, **defeating Route I unconditionally** — with zero periodicity or symmetry needed!

**Sharpest concrete structural candidate for $I_n$:** A **non-periodic, nonlinearly keyed-flat / row-dependent substitution sequence** in $(\mathbb{R}/3.5\mathbb{Z})^n$ (generalizing `C_5^6 I_3^{ch}(f)`'s nonlinear fiber shifts and the `d=700` `C23` row-dependent substitution mechanism, **not** an $H$-fibered `Q_H` coset code!) with subexponential deficit $\varepsilon_n = \Theta(n^{-1/2})$ or $\Theta(\frac{\ln n}{n})$:
- **Defeats Route I:** Gives $m_n(s) \le \vartheta_7^{-n} e^{\varepsilon_n n}$ for all $s \in [u_1, 1]$ and drives $s_*(n) \to u_1^+$ (matching the dramatic drop already seen on `C_7^5` from `s=0.56` to `s=0.60`, where `I_367` only reaches `3.2579`!).
- **Defeats naive Route II (`W_B0_frac -> 0`):** Because $\varepsilon_n n \to \infty$, $1 - M_n/\vartheta_7^n \to 1$, so the exact Lovász identity permits `W_B0_frac(I_n)` to stay $\Omega(1)$ (e.g. `0.25–0.45`, matching `I_10..I_1120`!) indefinitely — especially if `I_n` puts its vanishing Lovász excess weight near $\{\pm 2\}$-rich modes (`|1+\omega^{-2}|^2/\widehat{w}_{u_1}(2) = 2.064962 > 2`).
- **Even defeats `T1-RII` (`Chunk 23`)** if `u_I` concentrates on $O(e^{\varepsilon_n n})$-scaled modes canceling $\Pi_{B_0\setminus\{0\}}(p_I^2)$ via cross-terms $2p_I u_I + u_I^2$, while leaving `||u_I||_2 / ||f_I||_2 = \Omega(1)` (since $\sum_{B_0\setminus\{0\}} \frac{\widehat{w}_{u_1}(\xi)}{\widehat{w}_{u_1}(0)} |\widehat{u}_I|^2 = |\widehat{f}_I(0)|^2 (e^{\varepsilon_n n} - 1)$ easily accommodates $\|u_I\|_2 \sim \|f_I\|_2$ whenever $\varepsilon_n \gg \frac{1}{n}$!).

### 5.2 Exact Algebraic Explanation of `s_c = 1.000000` on `I_3686` and `I_12143`

For any independent set $I \subset C_7^{\boxtimes n}$ of size $M$ and any uncovered vertex $x \notin I$, define the **conflict-weight polynomial** $P_x(s) := \sum_{y \in I,\, y \sim x} s^{a(x,y)} = M(W_s^{\otimes n} u_I)(x)$. The uniform distribution $u_I$ is KKT-optimal for $W_s^{\otimes n}$ iff $P_x(s) \ge 1$ for all $x \notin I$.

- **Exact `8`-digit match to `m49b_out.json`:**
  - **`I_3686` (`d=7`):** `min_Wu * M` equals **`s^4 + s^5`** at `s = 0.56` (`0.153418`), `s = 0.58` (`0.178801`), `s = 0.60` (`0.207360`), and equals **`s^3`** at `s = 0.75` (`0.421875`) — crossing exactly at $s = \varphi^{-1} = 0.618034$ (`s^4 + s^5 = s^3`)! That proves `I_3686` contains a **`1`-dominated uncovered vertex** (`d_I(x) = 1`, overlap `a = 3`), so $P_x(s) = s^3 < 1$ for all $s < 1$ and `s_c = 1.000000` identically.
  - **`I_12143` (`d=8`):** `min_Wu * M` equals **`2s^5 + s^6`** at `s = 0.56` (`0.140987`), `s = 0.60` (`0.202176`), and equals **`s^4 + s^5`** at `s = 0.75` (`0.553711`). Since $s_c = 1.000000$ while `0.75^3 = 0.421875 < 0.553711`, `I_12143` **must** contain a separate `1`-dominated uncovered vertex at overlap **$a \in \{1, 2\}$** (whose `P_x(s) = s^a` stays above `0.5537` at `s = 0.75` yet strictly below `1` for all `s < 1`)!
- **Why this does NOT block Route I's counter-hypothesis:** Exact tight codes on `C_5` (`I_5`, `KF_chiral`, `I_3^{ch}(f)`) satisfy $P_x(u_1) \ge 1$ everywhere (`s_c <= u_1`). Finite maximal `C_7` codes simply have stray `1`-dominated low-overlap holes (just like `I_367` at `s = 0.85`, where adding just `5` hole vertices shifts `supp: 367 -> 372` at cost `Delta = 0.00175, Lambda = 0.00213`). A sequence $I_n$ of size $\vartheta_7^n e^{-\varepsilon_n n}$ can have `s_c(I_n) = 1.0000` yet still crush $\Lambda_n(s) \to 0$ on $(u_1, 1)$ by placing $o(1)$ mass into those holes.

### 5.3 Concrete `S4` Pivot Away From $H$-Fibered `Q_H^+` Coset-Lifting

Move 49A cleanly killed `H`-fibered `Q_H^+` coset-lifting as an equality lead: $\alpha((Q_H^+)^2) \le 20 < 21 = \alpha(Q_H^2)$, `Q_H^+ × C_7^2` fell `48 -> 43` (`336 -> 301`), `Q_H^3` stalled at `84` (vs `21^{3/2} = 96.23`), and `loc_sadd_cond` declined monotonically `0.2763 -> 0.2452` on `I_3..I_8` (below uniform `6/22 = 0.2727` and random-MIS nulls `0.2621..0.2650`), meaning real strong `C_7` codes **actively avoid** `Q_H^+`'s added antipodal edges `S_add`!

**Pivot `S4` onto three concrete non-`H`-fibered targets (pure zero-matmul bitwise/torus methods):**
1. **Unconstrained Continuous Torus $(\mathbb{R}/3.5\mathbb{Z})^n$ Non-Periodic Packing (`d = 7..12`):** Drop the $H = \langle(1,2,3)\rangle$ quotient constraint completely! Real optimal `C_7` packings avoid `S_add` precisely because $H$-fibers restrict lattice directions. Attack continuous torus sphere/box packings with **non-periodic, row-dependent substitution / quasi-periodic cut-and-project** templates extending the `d=700` `C23` mechanism (`3.2588407547461085`) — focusing on the *asymptotic* construction rule, not isolated finite-power trophies.
2. **Alternative Non-`H` Quotients (`Q_H` Without `S_add` + Other `GL(2,7)` / `GL(3,7)` Subgroups):** Since `Q_H` (`26`-reg) beat `Q_H^+` (`32`-reg) strictly (`21` vs `<=20`, `48` vs `43`), test whether **non-`H`-invariant** sub-lattices or **index-49/343 subgroups avoiding `S_add`** yield `alpha^{1/d}` climbing past `3.258841` — remembering `47A`'s `GL(2,7)` isomorphism `Q_{H_0} ≅ Q_H` (do not duplicate `Q_{H_0}`!).
3. **Diagnostic `d=2,3` `S_add`-Free Subgraph Check (`49A` signal):** Test whether forbidding `S_add`-like local antipodal pairs in **free** `C_7^n` (`n = 5..8`) raises or lowers achievable `alpha`, directly clarifying whether `49A`'s `0.2763 -> 0.2452` drift is a genuine structural constraint on optimal `C_7^n` codes (usable on the upper side too!) or merely a packing-entropy artifact.

---

## 6. Hygiene & Constraints Verification
- Only `memos/01_T1_conv12_algebraic_contradiction.md` written; `ShannonC7/`, `papers/`, `RESULTS.md`, `docs/OBSTRUCTION_MATRIX.json`, and all prior campaigns untouched.
- Zero matmul across all verification checks; local macOS single-threaded (`CUDA_VISIBLE_DEVICES=""`, `-B -W error`); zero compiled artifacts or `scratch/` leftovers.
