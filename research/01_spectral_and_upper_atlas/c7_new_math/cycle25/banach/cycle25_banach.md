# Cycle 25 Target B Report (`@inventor-banach`): Quantum Independent Sets & Symmetry-Reduced NPA-$(1+AB)$ Hierarchy

**Deliverables:**
- Verification script: [`verify_cycle25_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/banach/verify_cycle25_banach.py) (`52.456s` standalone under `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Verified machine output: [`cycle25_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/banach/cycle25_banach_results.json)
- Cross-checked against `@lab-coder` Probe 1: [`probe_quantum_indep_and_weak_tensors_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/coder/probe_quantum_indep_and_weak_tensors_results.json)

---

## 1. Executive Summary (`Option 1` Findings)

1. **`M25-B1` (`Thm B25.1` — Quantum Independent Sets $\alpha_q(C_7^{\boxtimes 2})$ vs. $11$ & Exact $d=2$ Collapse):**
   - **Theorem B25.1(a) (Exact $d=2$ PVM Collapse):** For **every** graph $G$, $\alpha_q^{(2)}(G) = \alpha(G)$. Every 2-dimensional PVM homomorphism $K_k \xrightarrow{q} \overline{G}$ either assigns a rank-2 projector $I_2$ to some vertex $v$ (locking out $N[v]$ for all other colors $b \neq a$, yielding $\alpha(G) \ge 1 + \alpha(G - N[v]) \ge k$ by induction) or assigns an orthonormal pair of 1D subspaces $\{L_{a,0}, L_{a,1}\}$ of $\mathbb{C}^2$ to each color $a \in [k]$; any vertex conflict $v_{a,r} \simeq v_{b,s}$ forces $\{L_{a,0}, L_{a,1}\} = \{L_{b,0}, L_{b,1}\}$ and $L_{a,r} \neq L_{b,s}$, so selecting one slot from each projective ONB equivalence class yields a classical independent set of size $k$. This closes $\alpha_q^{(2)}(C_7^{\boxtimes 2}) = \alpha(C_7^{\boxtimes 2}) = 10 < 11$ analytically without SAT timeout, and matches exact CP-SAT on `C5(k=3)`, `C7(k=4)`, `C5_sq(k=6)`, and `Haemers27(k=7,8,9)` (all `INFEASIBLE` in `0.003–0.608s`).
   - **Theorem B25.1(b) ($d=3,4$ Search):** Both annealed soft-POVM $\to$ sharp PVM optimization (`pen_bin: 0.0 -> 1.0/2.0`) on `C5(3), C7(4), Haemers27(7,8,9)` and exact analytical-gradient (`jac=True`, `max_grad_err <= 4.33e-09`) optimization on `Haemers27(7, d=3)` (`loss = 2.671918`) and `C7_sq(11, d=3,4)` (`loss = 3.991852, 5.135069`) find **`NO_ZERO_FOUND`** across all targets, matching all 7 Probe 1 targets.

2. **`M25-B2` (`Thm B25.2` — $S_k$ & $\mathrm{Aut}(G)$-Symmetry-Reduced NPA-$(1+AB)$ Certification & $c_E(C_7)$ Audit):**
   - **Exact `NPA-1` Collapse (`Thm B25.2a`):** Under $S_k$ symmetry over color labels $a \in [k]$, synchronous `NPA-1` reduces identically to Schrijver $\vartheta'(G)$ (`C5=2.236068`, `C7=3.317667`, `C7_compl=2.109916`, `C5_sq=5.000000`, `Haemers27=9.000000`, `C7_sq=11.006916`, matching Probe 1 with `max_diff = 0.0`), leaving `NPA-1(C_7^{\boxtimes 2}) = 11.006916 > 11` unable to rule out $\alpha_q(C_7^{\boxtimes 2}) = 11$.
   - **Theorem B25.2(b) (`S_k x (D_7 wr S_2)` Certification of $\alpha_q(C_7^{\boxtimes 2}) = 10$):** Decomposing synchronous $k$-party `NPA-(1+AB)` into the 4 $S_k$ irreps $[k], [k-1,1], [k-2,2], [k-2,1,1]$ (cross-checked against full unreduced `NPA-(1+AB)` on `C5(2)` and `E3(3)` to `max_diff = 2.40e-08`) and further into $\mathbb{Z}_m^2$ Fourier modes + $D_4$ offset irreps $(A_1, A_2, B_1, B_2, E)$ on the DC `(0,0)` mode gives:
     - `C7_sq k=10`: `t_min = -1.402e-11` (`optimal`, `6.113s`, `dual_min_eig_Z = -6.34e-17`);
     - `C7_sq k=11`: **`t_min = +4.800390e-05 > 0`** (`optimal`, `6.165s`, `t_min_scaled = +2.352e-03`, verified PSD dual certificate `dual_min_eig_Z = -2.88e-17`, `sum Tr(Z) = 1.0`).
     Thus **`NPA-(1+AB)` strictly certifies $\alpha_q(C_7^{\boxtimes 2}) = \alpha(C_7^{\boxtimes 2}) = 10 < 11$**, separating $\alpha_q$ below $\vartheta(C_7^{\boxtimes 2}) = 11.006916$.
   - **Calibration on `Haemers27` ($\alpha = 6$, $\vartheta = 9$):** Using the order-18 subgroup $\mathbb{Z}_3^2 \times \mathbb{Z}_2 \le W(E_6)$ and $W(E_6)$-transitivity (`Y2 = 1/432`, `T3 = 1/4320`), `NPA-(1+AB)` yields `k=7 -> t_min = -2.668e-10` (feasible), `k=8 -> t_min = +3.782e-03` (`7.845s`), and `k=9 -> t_min = +1.019e-02` (`6.205s`), strictly certifying $\alpha_q(\text{Haemers27}) \le 7 < 9 = \vartheta(\text{Haemers27})$.
   - **`c_E(C_7)` vs. $\Theta(C_7)$ Gate Audit (`Thm B25.2c`):** Entanglement-assisted zero-error capacity satisfies $\Theta(G) \le \alpha_q(G^\infty) \le c_E(G) \le \vartheta(G)$ (Beigi 2010; Duan–Severini–Winter 2013): it satisfies `G1` ($c_E(C_5)=\sqrt{5}$), `G2` ($c_E(\overline{C_7}) \le 2.109916$), and `G3` ($\ge \Theta$), but fails `G4` as an upper-bound separator for $\Theta(C_7)$ unless paired with a strictly sub-$\vartheta$ tensor-power upper bound; meanwhile finite-$n$ `NPA-(1+AB)` is non-multiplicative (`C7 -> 3`, `C7_sq -> 10 < 3.317667^2`, `Haemers27 <= 7`), leaving $\Theta(C_7) \le 3.3176672074$ untouched (`Rule #1`).

---

## 2. `M25-B1` Quantum Independent Sets: Exact Proof & Numerical Search

### 2.1 Proof of Theorem B25.1 ($d=2$ Collapse)
Let $\{E_{a,v}\}_{v \in V(G)}$ ($a \in [k]$) be a $2$-dimensional PVM homomorphism $K_k \xrightarrow{q} \overline{G}$ on $\mathbb{C}^2$, so $\sum_{v \in V} E_{a,v} = I_2$ for each $a$ and $E_{a,u} E_{b,v} = 0$ whenever $a \neq b$ and $u \simeq v$ ($u = v$ or $uv \in E(G)$).
1. **Rank-2 branch:** If some $E_{a,v} = I_2$, then $E_{b,w} = 0$ for every $b \neq a$ and $w \in N[v]$, restricting $\{E_{b,w} : b \neq a, w \in V \setminus N[v]\}$ to a $2$-dim PVM $K_{k-1} \xrightarrow{q} \overline{G - N[v]}$. By induction on $k$, $\alpha(G - N[v]) \ge k - 1$, so adding $v$ gives $\alpha(G) \ge k$.
2. **All-rank-1 branch:** Otherwise every $a \in [k]$ splits $I_2 = |\psi_{a,0}\rangle\langle\psi_{a,0}| + |\psi_{a,1}\rangle\langle\psi_{a,1}|$ across an unordered projective ONB $\mathcal{B}_a = \{\mathbb{C}|\psi_{a,0}\rangle, \mathbb{C}|\psi_{a,1}\rangle\}$ placed on vertices $(v_{a,0}, v_{a,1})$. If $a \neq b$ and $v_{a,r} \simeq v_{b,s}$, orthogonality $|\psi_{a,r}\rangle \perp |\psi_{b,s}\rangle$ in $\mathbb{C}^2$ forces $\mathcal{B}_a = \mathcal{B}_b$ and distinct slots ($\mathbb{C}|\psi_{a,r}\rangle \neq \mathbb{C}|\psi_{b,s}\rangle$). Partition $[k]$ into equivalence classes sharing the same $\mathcal{B}$. Vertices from distinct classes have zero conflicts, and within each class $C$ sharing $\mathcal{B} = \{L_0, L_1\}$, picking the unique vertex of each $a \in C$ carrying $L_0$ yields $|C|$ pairwise non-adjacent, distinct vertices (since $v_{a,L_0} \simeq v_{b,L_0}$ would imply $L_0 \perp L_0$). Taking their union yields a classical independent set of size $\sum_C |C| = k$. $\square$

### 2.2 Experimental Table (`M25-B1`)
| Target | $k$ | `d=2` CP-SAT (`<= 2s`) | `d=3` Min Loss | `d=4` Min Loss | Result |
|---|---:|---|---:|---:|---|
| `C5` | 3 | `INFEASIBLE (0.003s)` | `3.0148` (snap) | `4.2249` (snap) | `NO_ZERO_FOUND` |
| `C7` | 4 | `INFEASIBLE (0.004s)` | `4.1181` (snap) | `5.5803` (snap) | `NO_ZERO_FOUND` |
| `C5_sq` | 6 | `INFEASIBLE (0.139s)` | — | — | `alpha_q^(2)=5` |
| `Haemers27` | 7 | `INFEASIBLE (0.390s)` | `14.5799` / `2.6719` (`jac=True`) | `28.4328` (snap) | `NO_ZERO_FOUND` |
| `Haemers27` | 8 | `INFEASIBLE (0.454s)` | `17.6790` (snap) | `33.0502` (snap) | `NO_ZERO_FOUND` |
| `Haemers27` | 9 | `INFEASIBLE (0.608s)` | `34.3048` (snap) | `47.0475` (snap) | `NO_ZERO_FOUND` |
| `C7_sq` | 10 | `OPTIMAL` classical $I_{10}$ | — | — | `alpha(C7_sq)=10` |
| `C7_sq` | 11 | **Closed by `Thm B25.1`** (`10 < 11`) | `3.991852` (`jac=True`, `err=2.73e-09`) | `5.135069` (`jac=True`, `err=4.33e-09`) | `NO_ZERO_FOUND` |

---

## 3. `M25-B2` Symmetry-Reduced `NPA-1`, `NPA-(1+AB)` & `c_E(C_7)` Audit

### 3.1 Exact $S_k \times \mathrm{Aut}(G)$ Block Reduction (`Thm B25.2`)
For a synchronous commuting-operator strategy ($A_{a,u}|\psi\rangle = B_{a,u}|\psi\rangle$, $[A,B]=0$, real-symmetrized moments) on $\{I\} \cup \{A_{a,u}\} \cup \{A_{a,u}B_{b,v} : a \neq b, (u,v)\in \overline{E}\}$:
- Under $S_k$, the $1 + k N + k(k-1) M_{\overline{E}}$ moment matrix $\Gamma_{1+AB}$ decomposes exactly into four isotypic blocks $[k], [k-1,1], [k-2,2], [k-2,1,1]$ driven by $(p_1, Y_2, T_3, Q_{\mathrm{swap}}, R_1, Q_4)$ with non-redundant completeness orthogonalization `Q_R = [U_m, U_p]`.
- On `C5(k=2)` and `E3(k=3)`, full unreduced vs. $S_k$-reduced `NPA-(1+AB)` match to **`2.40e-08`**.
- On $C_m^{\boxtimes 2}$, the DC `(0,0)` Fourier mode under $\mathbb{Z}_m^2$ further block-diagonalizes under $D_4$ (order $8$) on the $d_{\overline{E}}$ non-edge offsets into $A_1 \oplus A_2 \oplus B_1 \oplus B_2 \oplus E$ (max block $\le 20 \times 20$ for $m=7$, vs. $539 \times 539$ or $1960 \times 1960$ dense).
- On `Haemers27` ($\mathrm{srg}(27,10,1,5)$), $W(E_6)$ edge/non-edge/3-IS transitivity fixes $Y_2 = 1/432$ on $\overline{E}$ and $T_3 = 1/4320$ on 3-IS, while $\mathbb{Z}_3^2 \times \mathbb{Z}_2 \le W(E_6)$ splits the $432$ non-edges into 10 tiny character blocks (`2.70–7.84s`/solve).

| Graph | $\alpha$ | `NPA-1` ($\vartheta$) | `NPA-(1+AB)` Feasible $k$ (`t_min`) | `NPA-(1+AB)` Infeasible $k$ (`t_min > 0`) | Certified $\alpha_q$ UB |
|---|---:|---:|---|---|---|
| `C5` | 2 | `2.236068` | `k=2` (`+1.79e-09`) | `k=3` (`infeasible_triple`) | `2` |
| `C7` | 3 | `3.317667` | `k=3` (classical $\alpha(C_7)=3$) | `k=4` (`+2.186128e-01`, `3.585s`) | `3` |
| `C7_compl` | 2 | `2.109916` | `k=2` (`+1.00e-09`) | `k=3` (`infeasible_triple`) | `2` |
| `C5_sq` | 5 | `5.000000` | `k=5` (`+5.90e-12`, `0.08s`) | `k=6` (`+1.314609e-03`, `0.08s`) | `5` |
| `Haemers27` | 6 | `9.000000` | `k=7` (`-2.67e-10`, `2.70s`) | `k=8` (`+3.781920e-03`), `k=9` (`+1.019168e-02`) | **`<= 7 < 9`** |
| `C7_sq` | 10 | `11.006916` | `k=10` (`-1.40e-11`, `6.11s`) | **`k=11` (`+4.800390e-05`, `dual_min_eig=-2.88e-17`)** | **`10 < 11.006916`** |
| `K(7,3)` | 15 | `15.000000` | `alpha == vartheta == 15` | `—` | `15` |

### 3.2 `c_E(C_7)` vs. $\Theta(C_7)$, Controls & Gates (`G1–G4`, Alon 1998, `Rule #1`)
- **`c_E(C_7)` Audit:** Because $\Theta(G) \le \alpha_q(G^\infty) \le c_E(G) \le \vartheta(G)$ (Beigi 2010; DSW 2013), $c_E$ passes `G1` ($c_E(C_5)=\sqrt{5}$), `G2` ($c_E(\overline{C_7}) \le 2.109916$), and `G3`, but **fails `G4`** unless a sub-$\vartheta$ tensor-power upper bound on $c_E(C_7)$ is established. Conversely, `NPA-(1+AB)` certifies finite-$n$ $\alpha_q(C_7^{\boxtimes 2}) = 10 < \vartheta(C_7)^2$, which does not prove $\Theta(C_7) < \vartheta(C_7)$ (`Rule #1`: non-multiplicative finite-$n$ bound).
- **Mandatory Controls & Probe 1 Cross-Check:**
  - Probe 1 JSON cross-checked: `npa1_max_diff = 0.0` across `C5, C7, C7_compl, Haemers27, C7_sq`, and all 7 PVM search targets `NO_ZERO_FOUND`.
  - Controls verified: `Haemers27` (`alpha=6, vartheta=9`), `K(7,3)` (`N=35, alpha=15, theta=15.0, chi_bar=18`), `C5^4_lin25` (`25`), `C5^4_nonlin25` (`25`), `C5^6_lin125` (`125`), `C5^6_nonlin125` (`125`), and `gate_harness.py` anchor **`FULL_PASS`** (`1.827s`, Alon-1998 sound).

---

## 4. Cycle 26 `Option 1` Bridge & Mutations (Building on Unlocked Prior Archive)

Linking directly to [`PRIOR_WORK_ARCHIVE_INDEX.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md):
1. **`M26-B1` (Asymptotic `NPA-(1+AB)` / Non-Commutative `Las_3^+` Stabilization — bridging `gen24` Clusters 1 & 3):** In `gen24` Cluster 1 (`Thm W2-18`), single-party `NPA` collapsed to $\vartheta$, whereas here two-party synchronous `NPA-(1+AB)` strictly breaks `C7_sq` (`10 < 11.006916`) and `Haemers27` (`<= 7 < 9`), echoing `gen24` Cluster 3 (`Las_3^+(C_7^2) = 10`). Testing whether **entangled-ONB / completely-bounded operator-space stabilization** $M_{\mathrm{ON}}^{\mathrm{stab}}(f)$ (or $S_k \times D_7 \wr S_n$ `NPA-(1+AB)` on $C_7^{\boxtimes 3}$ vs. $34.189941$) yields a $\boxtimes$-submultiplicative tensor-power upper bound is the direct Cycle 26 Banach target (`@inventor-packing`, `@inventor-algebra`).
2. **`M26-B2` (`C5^{4,6}_lin` vs. `nonlin` & Branch-3 `W_E` Hard Core):** Extend `gen24` Cluster 2's $(15,4)$ contraction (`Thm G77/G78`) using non-Hilbert Banach cross-norms on the non-expander Branch-3 subspace $W_E = U$ ($\mathrm{dist}(U^\perp) \ge 3$) where `NPA-(1+AB)`-type pair/triple couplings live outside $1$-marginal $\operatorname{SEP}$ cones.
