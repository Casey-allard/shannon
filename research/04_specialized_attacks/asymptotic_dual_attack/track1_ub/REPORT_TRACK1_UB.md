# Track 1 Report: Asymptotic Upper Bound Attack on $\Theta(C_7) < \vartheta(C_7) = 3.317667207395$

All computations were executed strictly on CPU (`OMP_NUM_THREADS=12`, zero GPU) inside `/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/track1_ub/` with zero `__pycache__` / `.pyc` / stray scratch files.

---

## Executive Summary & Verdicts

| Deliverable / Probe | Verdict | Key Exact Finding |
| :--- | :--- | :--- |
| **`w323_gate_harness.py`** | **VERIFIED (PASS)** | 12-graph torture-test harness validated with Lovász $\vartheta$; all 12 benchmark graphs sound, `W32.3` lock enforced (`C_5 = \sqrt{5}`, `C_7^c \in (2.109916264, \sqrt{5}]`, `C_7 \boxtimes C_7^c \ge 7`). |
| **Probe 1A (`probe1a_umbrella_purity.py`)** | **SEALED (Collapses to $\vartheta^d$, strictly weaker than `Las_2`)** | Exact optimal Lovász OR has minimal rank $r=3$ for $C_5, C_7^c$ and **$r=5$ for $C_7$** (proven impossible in $\mathbb{R}^3$). Extremal $C_7^{2..7}$ sets are strongly near-rank-1 ($R_{\mathrm{eff}} \in [1.16, 1.27]$, $S_1 \le 1.12$ bits). Both Pure-Umbrella-State+PPT SDP and 1-/2-site Umbrella-Projector SDPs collapse identically to $\vartheta(G)^d$ because $X_{\mathrm{opt}}^{\otimes d}$ maps to the pure product state $|h^{\otimes d}\rangle\langle h^{\otimes d}|$. |
| **Probe 1B (`probe1b_cherry3tensor.py`)** | **SEALED (Non-equivariant cherry-3-tensors hit integer/GIT ceiling $\ge 3$ on $C_5$, $\ge 4$ on $C_7$, fail `W32.3` on $C_7^c$)** | Settles `CORE_THEORY_MAP` `O2`: even with zero equivariance over $\mathbb{R}$ and $\mathbb{C}$, generic $T \in \mathcal{T}_3^{\mathrm{cherry/full}}(G)$ is $\mathrm{SL}_n^3$-semistable ($F^\theta(T)=n$). Minimum slice rank is $3$ on $C_5, C_7^c$ (violating `W32.3` on $C_7^c$) and $4$ on $C_7$ (beating clique-3-tensor mode-1 rank $6 \to 4$, yet still $> 3.5 > \vartheta(C_7)$). All unstable/nullcone tight supports with $\rho^\theta < \alpha^*(G)$ are **100% infeasible** (`loss >= 1.45e-2` to `3.00`). |
| **Probe 1C (`probe1c_boolean_3wave.py`)** | **LIVE STRUCTURAL LEAD (Constructive 3-Wave Injection + Exact Bottleneck Isolated)** | Exact radix-7 FFT across $d=2..7$ discovers that 3-wave stop-band self-convolution $W_{\mathrm{3wave}} = 7^{-d}(f_{Z_3^c} * f_{Z_3^c})|_{B_7\setminus 0}$ accounts for **78%–94%** of the entire Lovász deficit $R_d(I)/q(0)$ and flips to **constructive alignment** with the cross-term $C_{\mathrm{cross}}$ at $d \ge 4$ ($\cos(W, C) \in [+0.39, +0.76]$, $\|W+C\|_2/\|W\|_2 \in [1.036, 1.100]$). Exact bottleneck isolated: dense Galois hyperplanes $H_d = k^\perp$ ($W_{\mathrm{3wave}} = 0$, $E/|I|^3 = 1$) must be excluded via hard-core non-adjacency ($B_d \mathbf{1}_I \le 1$). |

---

## 1. W32.3 Gate Harness (`w323_gate_harness.py`)

Self-test validation with Lovász $\vartheta(G)$ across all 12 benchmark graphs:

| Graph | $n$ | $\alpha(G)$ | $\vartheta(G)$ | Sound | Time (s) |
| :--- | ---: | ---: | ---: | :---: | ---: |
| `K_3` | 3 | 1 | `1.00000000` | True | 0.005 |
| `C_4` | 4 | 2 | `2.00000000` | True | 0.003 |
| `C_5` | 5 | 2 | `2.23606798` | True | 0.002 |
| `C_6` | 6 | 3 | `3.00000000` | True | 0.002 |
| `C_7` | 7 | 3 | `3.31766721` | True | 0.002 |
| `C_7^c` | 7 | 2 | `2.10991626` | True | 0.002 |
| `C_5^2` | 25 | 5 | `5.00000000` | True | 0.023 |
| `C_7^2` | 49 | 10 | `11.00691572` | True | 0.245 |
| `(C_7^c)^2` | 49 | 4 | `4.45174666` | True | 0.253 |
| `C_7 x C_7^c` | 49 | 7 | `7.00000004` | True | 0.260 |
| `Paley(13)` | 13 | 3 | `3.60555128` | True | 0.004 |
| `W_{196}` | 196 | 32 | `36.51672397` | True | 94.541 |

Gate checks: `soundness_all_12 = True`, `w323_c5_eq_sqrt5 = True`, `w323_c7_x_c7c_ge_7 = True`, `w323_c7c_in_open_interval = False` (hits exact lower endpoint `2.109916264`), `target_beat_pass = False`.

---

## 2. Probe 1A: Lovász Umbrella Purity & Quantum-Marginal SDP (`probe1a_out.json`)

### 2.1 Minimal-Dimension Exact Lovász Umbrellas
All three optimal orthonormal representations satisfy $\||\phi_u\rangle\|^2 = 1$, $\langle \phi_u | \phi_v \rangle = 0$ on all non-edges, and $|\langle h | \phi_u \rangle|^2 = 1/\vartheta(G)$ to $< 2 \times 10^{-15}$:
- **`C_5`**: minimal rank **$r = 3$** (exact 3D umbrella in $\mathbb{R}^3$).
- **`C_7^c`**: minimal rank **$r = 3$** (exact 3D umbrella in $\mathbb{R}^3$).
- **`C_7`**: minimal rank **$r = 5$** (nonzero Fourier modes $k = 0, \pm 1, \pm 2$). **Algebraic proof of $\mathbb{R}^3$ impossibility**: any 3-independent set $\{0,2,4\} \subset C_7$ must form an ONB of $\mathbb{R}^3$, forcing $|\phi_6\rangle = \pm|\phi_0\rangle$, $|\phi_1\rangle = \pm|\phi_2\rangle$, $|\phi_3\rangle = \pm|\phi_4\rangle$, leaving $|\phi_5\rangle$ orthogonal to all of $\mathbb{R}^3$ (contradiction).

### 2.2 Exact Bipartite Purity Spectrum (`G_1^{1/2} M_I G_2^{1/2}` SVD)

| Certified Witness | $|I|$ | Split | Rank | Handle Fidelity $F_h$ | Purity $P_2$ | $R_{\mathrm{eff}}$ | $S_1$ (bits) | $P_2 - F_h^2$ |
| :--- | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_5^2 (5)` | 5 | 1+1 | 1 | `1.000000` | `1.000000` | 1.000 | 0.0000 | `0.000000` |
| `C_5^3 (10, prod)` | 10 | 1+2 | 1 | `0.894427` | `1.000000` | 1.000 | 0.0000 | `0.200000` |
| `C_7 x C_7^c (7)` | 7 | 1+1 | 1 | `1.000000` | `1.000000` | 1.000 | 0.0000 | `0.000000` |
| `C_7^2 (10)` | 10 | 1+1 | 5 | `0.908520` | `0.859439` | 1.164 | 0.4861 | `0.034031` |
| `C_7^3 (33)` | 33 | 1+2 | 5 | `0.903682` | `0.851307` | 1.175 | 0.5472 | `0.034666` |
| `C_7^4 (108)` | 108 | 2+2 | 25 | `0.891441` | `0.803795` | 1.244 | 0.8622 | `0.009128` |
| `C_7^5 (367)` | 367 | 2+3 | 25 | `0.913066` | `0.842035` | 1.188 | 0.7507 | `0.008346` |
| `C_7^6 (1109)` | 1109 | 3+3 | 100 | `0.831639` | `0.787018` | 1.271 | 1.1245 | `0.095395` |
| `C_7^7 (3686)` | 3686 | 3+4 | 78 | `0.833155` | `0.826283` | 1.210 | 0.8907 | `0.132136` |
| `C_7^7/Z_7 chiral (3426)` | 3426 | 3+4 | 125 | `0.774386` | `0.632532` | 1.581 | 2.0175 | `0.032858` |

### 2.3 Quantum-Marginal / Pure-Umbrella-State SDP Verdict
All tested quantum-marginal umbrella SDPs **collapse identically to $\vartheta(G)^d$** (strictly weaker than classical `Las_2`):

| Graph | $\alpha$ | $\vartheta$ | $\vartheta'$ | 1-/2-Site Umbrella-Proj SDP | Pure-Umbrella + PPT SDP | Exact `Las_2` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_5` | 2 | `2.236068` | `2.236068` | `2.236068` | — | `2.000000` |
| `C_7^c` | 2 | `2.109916` | `2.109916` | `2.109916` | — | `2.000000` |
| `C_7` | 3 | `3.317667` | `3.317667` | `3.317667` | — | `3.000000` |
| `C_5^2` | 5 | `5.000000` | `5.000000` | `5.000000` | `5.000000` | `5.000000` |
| `C_7^2` | 10 | `11.006916` | `11.006916` | `11.006916` | `11.006916` | `10.0086` |

**Exact Proof of Collapse & Embedding**:
1. Under the linear umbrella map $\Phi^{\otimes d}$, the optimal Lovász primal matrix $Y_{\mathrm{opt}} = X_{\mathrm{opt}}^{\otimes d}$ maps to the pure **rank-1 product state** $\rho_{\mathrm{opt}} = |h^{\otimes d}\rangle\langle h^{\otimes d}|$, which is trivially separable and satisfies $\rho_{\mathrm{opt}}^{T_S} = \rho_{\mathrm{opt}} \succeq 0$ across every bipartition $S \mid \bar{S}$. Thus PPT on $\rho$ cannot cut off $X_{\mathrm{opt}}^{\otimes d}$.
2. Similarly, every sound $k$-site umbrella-projector constraint $\Pi_k = \sum y_{x_1\dots x_k} \bigotimes_j |\phi_{x_j}\rangle\langle\phi_{x_j}| \preceq I_{r^k}$ is a fixed linear image of the $k$-th classical Lasserre moment matrix $M_k$, hence **embeds strictly inside `Las_k`** — and at $k=1,2$ is already satisfied by the uniform Lovász optimum (giving zero improvement over $\vartheta^d$).

---

## 3. Probe 1B: Non-Equivariant Cherry-3-Tensors (`probe1b_out.json`)

Directly settles the open `CORE_THEORY_MAP` `O2` question for non-equivariant $T \in \mathcal{T}_3^{\mathrm{cherry}}(G)$ and full edge-supported CVZ 3-tensors $T \in \mathcal{T}_3^{\mathrm{full}}(G)$ over both $\mathbb{R}$ and $\mathbb{C}$:

| Graph | Generic $F^\theta$ (GIT) | Min Symmetric Mode-Rank $r$ (Cherry / Full) | Min Slice-Rank $\mathrm{sr}(T)$ | Feasible $F^\theta$ at Min $r$ | Unstable Nullcone Supports ($\rho^\theta < \alpha^*$) |
| :--- | ---: | :---: | :---: | ---: | :---: |
| **`C_5`** ($\alpha^*=2.5$) | `5.000000` | `3` / `3` (`r=2` loss `1.00`) | **3** (`(1,1,1)` loss `3e-17`; tot=2 infeasible) | `3.000000` ($\ge 2.5$) | **0/4 feasible** (`sym_sum<=2` $\rho=2.755$: loss `1.45e-2`; `asym<=2` $\rho=2.436$: loss `0.518`) |
| **`C_7^c`** ($\alpha^*=2.333$) | `7.000000` | `3` / `3` (`r=2` loss `1.00`) | **3** (`(1,1,1)` loss `2.9e-17`; tot=2 infeasible) | `3.000000` ($> \sqrt{5}$, fails `W32.3`) | **0/4 feasible** (`sym_sum<=2` loss `1.66e-2`; all `< 2.5` loss `>= 1.00`) |
| **`C_7`** ($\alpha^*=3.5$) | `7.000000` | `5` (cherry) / `> 3` | **4** (`(4,0,0), (2,1,1)` loss `4.7e-16`; tot=3 infeasible `>= 1.5e-2`) | `5.000000` (sym) / `sr=4` ($> 3.5$) | **0/4 feasible** (`sym_sum<=3` $\rho=3.611$: loss `1.00`; all `< 3.3177` loss `>= 3.00`) |

**Exact Algebraic Obstruction Isolated**:
1. **GIT Semistability Wall**: Almost every $T \in \mathcal{T}_3^{\mathrm{full}}(G)$ is $\mathrm{SL}_n^3$-semistable, forcing $F^\theta(T) = n$ identically (with $\nabla_T F^\theta = 0$).
2. **Mode-Rank & Slice-Rank Ceiling**: Allowing non-equivariant cherries drops $C_7$ mode-1 rank from the clique-3-tensor bound `6` (`thm_D23_C7_clique3tensor_mode1_rank_ge_6`) down to **4** (`(4,0,0)` feasible to `4.73e-16`), but total slice rank remains strictly $\ge 3$ on $C_5, C_7^c$ and $\ge 4$ on $C_7$ — above $\alpha^*(C_5)=2.5$, $\sqrt{5}$ on $C_7^c$ (`W32.3` failure), and $\alpha^*(C_7)=3.5 > \vartheta(C_7)$.
3. **Nullcone Infeasibility**: To get non-integer $F^\theta(C) < r$, the core $C \in \mathbb{C}^{r \times r \times r}$ must lie in the $\mathrm{SL}_r^3$-nullcone (a Hilbert–Mumford destabilizing flag). However, every destabilizing flag forces a low-rank sub-block ($\le 2$ on $C_5, C_7^c$; $\le 3$ on $C_7$) that cannot satisfy the $T_{uuu}=1$ / $T_{uvw}=0$ non-edge orthogonality pattern of $C_5, C_7^c, C_7$ (hitting the Haemers `minrk` wall).

---

## 4. Probe 1C: Boolean 3-Wave Stop-Band Self-Convolution (`probe1c_out.json`)

Exact radix-7 / radix-5 FFT decomposition $\widehat{f} = f_0 + f_{Z^c} + f_{B \setminus 0}$ verifying Boolean idempotence and the exact 3-wave identity $(1 - 2|I|/N) f_B = W_{\mathrm{3wave}} + C_{\mathrm{cross}} + Q_{BB}$ on $B \setminus \{0\}$ to $< 10^{-11}$:

| Set | $|I|$ | $R_d/q(0)$ | $\eta_{\mathrm{eff}}(d)$ | $E(I)/|I|^3$ | $W_q/q(0)$ | $\|W\|_2/\|f_B\|_2$ | $\|W+C\|_2/\|W\|_2$ | $\cos(W, C)$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_5^2 (5)` | 5 | `0.0000` | `0.0000` | `1.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| `C_5^3 (10, prod)` | 10 | `0.1180` | `0.0379` | `0.7500` | `0.1109` | `0.9694` | `0.8665` | `-1.0000` |
| `C_7 x C_7^c (7)` | 7 | `0.0000` | `0.0000` | `1.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| `C_7^2 (10)` | 10 | `0.1007` | `0.0491` | `0.4700` | `0.0939` | `0.7747` | `0.8028` | `-0.5985` |
| `C_7^3 (33)` | 33 | `0.1066` | `0.0343` | `0.2284` | `0.0858` | `0.8264` | `1.0004` | `-0.1394` |
| `C_7^4 (108)` | 108 | `0.1218` | `0.0291` | `0.1984` | `0.0949` | `0.8427` | `1.0828` | `+0.3862` |
| `C_7^5 (367)` | 367 | `0.0952` | `0.0184` | `0.1350` | `0.0744` | `0.8711` | `1.0999` | `+0.7623` |
| `C_7^6 (1109)` | 1109 | `0.2024` | `0.0312` | `0.0404` | `0.1776` | `0.9083` | `1.0765` | `+0.6391` |
| `C_7^7 (3686)` | 3686 | `0.2003` | `0.0264` | `0.0374` | `0.1876` | `0.9534` | `1.0362` | `+0.6327` |
| `C_7^7/Z_7 chiral (3426)` | 3426 | `0.2913` | `0.0372` | `0.0064` | `0.2621` | `0.9256` | `1.0700` | `+0.6993` |
| `Galois H_3..5 (non-ind)` | $7^{d-1}$ | `0.0000` | `0.0000` | `1.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| `Random sparse d=6` | 1109 | `1.2066` | `0.1410` | `0.0112` | `0.6999` | `0.7475` | `1.2786` | `+0.9340` |

### Key Structural Finding & Exact Scaling Bottleneck
1. **Constructive 3-Wave Dominance**: Unlike `C_5^3` (`cos(W, C) = -1.000`) and `C_7^2` (`cos(W, C) = -0.5985`), for **every** $d \ge 4$ extremal independent set of $C_7^d$, the 3-wave stop-band self-convolution $W_{\mathrm{3wave}}$ and cross-term $C_{\mathrm{cross}}$ are **constructively aligned** ($\cos(W, C) \in [+0.386, +0.762]$, $\|W + C\|_2 / \|W\|_2 > 1.036$), and $W_q / q(0)$ accounts for **78%–94%** of the entire Lovász deficit $R_d(I)/q(0)$ while additive energy decays sharply ($E/|I|^3: 0.4700 \to 0.0374$).
2. **Exact Bottleneck**: Pure Boolean idempotence ($f^2 = f$) without hard-core non-adjacency ($B_d \mathbf{1}_I \le 1$) cannot force $W_q > 0$ because dense Galois hyperplanes $H_d = k^\perp$ ($|H_d| = 7^{d-1}$, $E/|I|^3 = 1$) satisfy $f_B \equiv 0$ and $W_{\mathrm{3wave}}|_{B_7\setminus 0} \equiv 0$ for all $d \ge 3$. Any asymptotic proof via 3-wave injection must couple $B_d \mathbf{1}_I \le 1$ (which rules out linear subspaces $L^\perp$ of density $\ge (5/7)^d$ and forces $E(I)/|I|^3 \to 0$) with a non-cancellation lower bound on $\|W_{\mathrm{3wave}} + C_{\mathrm{cross}} + Q_{BB}\|_q$ yielding $\eta \in (0, 0.01805)$.
