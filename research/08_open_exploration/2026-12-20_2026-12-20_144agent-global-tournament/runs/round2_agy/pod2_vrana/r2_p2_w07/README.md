# `r2_p2_w07` — Product-Preserving Convex-Corner Closure Operator Search

**Pod:** `pod2_vrana`  
**Status:** `computer-assisted (exact arithmetic)` / structural closure analysis (`is_candidate: false`, `gate_passed: false`)  
**Environment:** Python 3.15 (`numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`)

## Problem & Method

Given an asymmetric seed corner on $C_7$,
$$K(r_0) = \operatorname{conv}(\operatorname{CLIQUE}(C_7) \cup \{r_0 \mathbf{1}_7\})^\downarrow, \qquad r_0 = \frac{1}{3.258840066218353} = 0.306857648636 > \frac{1}{\vartheta(C_7)} = 0.3014166092,$$
and a paired corner on $\overline{C_7}$ ($\operatorname{CLIQUE}(\overline{C_7})$, $K(r_0)^\circ$, $\operatorname{TH}(C_7)\cap K(r_0)^\circ$, or $r_1\mathbf{1}_7$ with $r_1 = 1/(7r_0) = 0.4655485772$), we run a Galois-connected iterative closure operator over the 16 base graphs of Gate v8 + $\overline{C_7}\sqcup K_1$ (covering all 19 Gate v8 keys + $\overline{C_7}\sqcup K_1$, plus `Paley(17)` diagnostics):

- **Inner expansion $C(G) = \operatorname{conv}(V_G)^\downarrow$:** automorphism orbit averaging, co-homomorphism pullback $f^*(b) \in C(G)$ for $f : G \le H$, disjoint-union extension on $\overline{C_7}\sqcup K_1$.
- **Outer shrinkage $D(G) = \{b \ge 0 : A_G b \le \mathbf{1}\}$:** initialized at $\operatorname{STAB}(G)^\circ$; tightened by co-homomorphism adjoint pushforward $(f_* a)^T b \le 1$, exact multiplicity pushforward $\langle \mu_f, b \rangle \le |V(G)| r_{\max}(G)$, and exact Kronecker anti-blocking cuts from `scipy.optimize.milp` maximum-weight independent sets on $G \boxtimes H$.
- **Background SDP checks:** `CLARABEL` (`tol=1e-9`, degeneracy-free induced-subgraph restriction on $\operatorname{supp}(\mu_f)$) computing exact $\vartheta(\overline{H}, \mu_f) = \max_{b \in \operatorname{TH}(\overline{H})} \langle \mathbf{1}, f^*(b)\rangle$.

Found **122** verified co-homomorphism edges across the 16 base graphs (`graph_lab.py`).

## Key Findings (Separated by Epistemic Status)

### 1. Exact / Computer-Assisted Minimal Contradiction (Background-`TH` Regime)
- **Exact 1-iteration contradiction (`S3`, `S4`, `S5`, `S6` in `closure_sweep.json`):** Whenever $\operatorname{TH}(C_7 + K_1)$ is seeded on $\overline{C_7} \sqcup K_1$, the boundary ray $\operatorname{TH}(C_7)\times\{0\} \subseteq \operatorname{TH}(C_7 + K_1)$ triggers an exact contradiction in **1 iteration**:
  - Via pullback along $f : \overline{C_7} \hookrightarrow \overline{C_7}\sqcup K_1$ (`f = [0,1,2,3,4,5,6]`, $\mu_f = [1,1,1,1,1,1,1,0]$): $\max \sum f^*(b) = \vartheta(C_7) = 3.3176672073 > 1/r_0 = 3.2588400662$.
  - Via the verified size-10 independent set $I_{10} = \{(i,i) : 0\le i\le 6\} \cup \{(0,7),(2,7),(4,7)\} \subset C_7 \boxtimes (\overline{C_7}\sqcup K_1)$:
    $$7 r_0 \cdot \frac{1}{\vartheta(\overline{C_7})} = r_0 \vartheta(C_7) = 1.018051558217 > 1 \quad (\text{excess} = +0.018051558217).$$
- **Boundary-ray isolation (`script.py`, verified exact independence of $I_{10}$):** The contradiction does **not** occur on the balanced uniform ray of $\overline{C_7}\sqcup K_1$:
  - Balanced $\operatorname{TH}(C_7 + K_1)$ ($r = 1/(1+\vartheta(\overline{C_7})) = 0.321552066054$): $I_{10}$ weight $= 0.986707109033 < 1$.
  - Balanced $K(r_0)^\circ + K_1$ ($r = 1/(1+7r_0) = 0.317661650360$): $I_{10}$ weight $= 0.974769070914 < 1$.
- **Exact control (`S3_bg_theta_polar` at $r_0 = 1/\vartheta(C_7) = 0.3014166092$):** converges to `FIXED_POINT` in **4 iterations** with zero contradiction.

### 2. Leak-Free Finite-Poset Fixed Points (Numerical / LP-Exact)
When $\overline{C_7}\sqcup K_1$ is **not** seeded with $\operatorname{TH}(C_7)\times\{0\}$ (using only disjoint-union extension $\operatorname{conv}((C(\overline{C_7})\times\{0\})\cup(\{0\}\times\{1\}))$), every bare and uniform-`TH` mode converges to a finite 20-graph fixed point without contradiction:

| Mode | Status | Iters | $C_7$ $\phi$-interval | $\overline{C_7}$ $\phi$-interval | Notable tightening |
|---|---:|---:|---|---|---|
| `M1_bare_clique` | `FIXED_POINT` | 3 | $[3.068576, 3.258840]$ | $[2.148004, 2.333333]$ | $C_7$ cut by $C_7^2$ ($\alpha=10$) |
| `M2_bare_polar` | `FIXED_POINT` | 3 | $[3.258840, 3.258840]$ | $[2.148004, 2.148004]$ | $C_9 \in [4.258840, 4.5]$, $\overline{C_9} \in [2, 2.113251]$ |
| `M3_bare_asym_unif` | `FIXED_POINT` | 3 | $[3.258840, 3.258840]$ | $[2.148004, 2.148004]$ | $C_9 \in [4.189937, 4.5]$ |
| `M4_bare_plus_C5_theta` | `FIXED_POINT` | 3 | $[3.258840, 3.258840]$ | $[2.148004, 2.148004]$ | $C_5 = \sqrt{5}$, $\overline{\mathrm{Pet}} \in [2.236068, 2.5]$ |
| `M5u_noleak_bg_unifonly_polar` | `FIXED_POINT` | $\le 6$ | $[3.258840, 3.258840]$ | $[2.148004, 2.148004]$ | $C_5=\sqrt{5}, C_9=4.360090, \overline{C_9}=2.064178, \mathrm{Pet}=4, \overline{\mathrm{Pet}}=2.5, C_{13}\le 6.404169$ |

*These finite fixed points are **not** global Vrana functionals*: no all-graph Kronecker-closed corner family is constructed, and any background admitting $\operatorname{TH}(C_7)\times\{0\}$ in $\overline{C_7}\sqcup K_1$ immediately kills $r_0 > 1/\vartheta(C_7)$.

*(Note: `M5_noleak_bg_polar` with non-uniform `TH_bg` rays was terminated after redundancy-LP growth on `C13` reached 1,771 cuts; its mathematical content was audited directly and exactly by `exact_audit.py` and `injective_pullback_check.py`.)*

### 3. Exact Pullback & Extreme-Point Kronecker Audits (`exact_audit.py`, `injective_pullback_check.py`, `script.py`)
- **Non-uniform pullback ceiling $\max_{f: \overline{C_7}\le H}\vartheta(\overline{H}, \mu_f)$** (limit $1/r_0 = 3.2588400662$):
  - `Cbar7 <= Cbar7_sq_K1`: **$3.3176672073 = \vartheta(C_7)$** (unique violation $> 1/r_0$, `mult=[1,1,1,1,1,1,1,0]`).
  - `Cbar7 <= Petbar`: **$3.2360679811 = 1 + \sqrt{5}$** (`sub=[0,7,3,4,9,8]`, closed walk `[0,7,3,4,9,0,8]`, `mult=[2,1,1,1,1,1]`).
  - `Cbar7 <= Paley17` (induced $C_5 +$ pendant in $\overline{\mathrm{Paley}(17)}$): **$3.2360679811 = 1 + \sqrt{5}$** (`sub=[0,10,13,8,14,12]`, `f=[0,10,13,8,14,0,12]`).
  - Pure 6-vertex $C_5 +$ pendant-leaf optimizer: $b = (1/\sqrt{5}, 1/\sqrt{5}, 1/\sqrt{5}, 1/\sqrt{5}, 1/\sqrt{5}, 1 - 1/\sqrt{5})$, giving $2/\sqrt{5} + 4/\sqrt{5} + (1 - 1/\sqrt{5}) = 1 + \sqrt{5}$ (CLARABEL verified to $+3.61\times 10^{-9}$).
  - `Cbar7 <= C5` and `Cbar7 <= C5_sq`: $3.1965575943$ (`mult=[2,1,1,2,1]`).
  - `Cbar7 <= Kbar_3, Kbar_4, P6, C7, C9, C13, Pet`: $\le 3.00000001$ among sampled maps.
- **Exhaustive extreme-point Kronecker audit** (`|ext(K(r_0))| = 8`, `|ext(K(r_0)^o)| = 15`, 3 unique orbit profiles):
  - $C_7\boxtimes C_7$, $\overline{C_7}\boxtimes\overline{C_7}$, $C_7\boxtimes\overline{C_7}$: max weight $= 1.0000000000$.
  - Against uniform $\operatorname{TH}(\overline{H})$ for $C_5, \mathrm{Pet}, \overline{\mathrm{Pet}}, C_9, \overline{C_9}, \mathrm{Paley}(17)$: all $\le 1.0000000022$ (`Cbar7 x Pet` tight at `1.0000000022` on $|I|=8$; `C7 x C5` $= 0.9606163865$; `C7 x Paley17` $= 0.7442391169$).
  - Only `C7 x Cbar7_sq_K1` exceeds 1: **`1.0180515582`** (`excess = +0.0180515582`).

### 4. Killed / Not Claimed
- Not a proof that $\Theta(C_7) < \vartheta(C_7)$ or that $\Theta(C_7) = \vartheta(C_7)$.
- Does not submit a Gate v8 candidate (finite-poset fixed points are explicitly rejected as global functionals).

## Files Written
- `graph_lab.py` — 20-graph library, Bron-Kerbosch MIS/MC, `CLARABEL` $\operatorname{TH}(\overline{G})$ SDP, exact co-homomorphism finder & verifier.
- `closure_engine.py` + `closure_sweep.json` — full Galois-connected closure engine, modes `S1`–`S6` + exact `r0 = 1/vartheta(C7)` control.
- `deep_closure.py` — leak-free modes `M1`–`M4`, `M5u` (stdout captured; `M5` cancelled after redundant `C13` cut growth).
- `exact_audit.py` + `exact_audit.json` — exact $\vartheta(\overline{H}, \mu_f)$ pullback audit and exhaustive extreme-point Kronecker audit.
- `injective_pullback_check.py` + `injective_pullback_check.json` — high-support/injective pullback check and fixed balanced-ray formula check on $\overline{C_7}\sqcup K_1$.
- `script.py` + `output.json` — consolidating verifier (including the exact $C_5+$pendant witness on `Petbar` and `Paley(17)`) and summary output.
- `submission.json`, `README.md`.
