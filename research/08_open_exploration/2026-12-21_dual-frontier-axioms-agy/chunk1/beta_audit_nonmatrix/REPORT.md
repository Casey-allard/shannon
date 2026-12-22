# Beta-Audit-NonMatrix (Chunk 1) — Re-Audit of Buckets 30, 32, 38, and 43

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk1/beta_audit_nonmatrix/`)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `30.57 s`, exit `0`, **zero warnings under `-W error`**  
**Artifacts:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/beta_audit_nonmatrix/script.py), [results.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/beta_audit_nonmatrix/results.json)  
**Calibration Anchors:** $\Theta_{\mathrm{LB}}(C_7) = 3.2588407547461085$ (`C23` audited), $\vartheta(C_7) = 3.3176672073940954$, $\vartheta(\overline{C_7}) = 2.1099162641747420$, $\sqrt{5} = 2.2360679774997898$, $\vartheta(H_8) = 3.3016943431537036$ (`CLARABEL` gap `6.62e-10`, dual eig `-2.08e-10`).

---

## Executive Verdict Matrix

| Task | Bucket | Prior Status | Re-Audit Verdict | Closed vs. Reopened |
|---|---|---|---|---|
| **B3.1** | 30 (4-tensors) | `31/31` numerical-only (`marg_err <= 9.7e-12`) | **`PROVED` (flattening floor) / `EXACT_NUMERICAL` + `OPEN_SIGNAL` (BGOWW caveat)** | Flattening/slice ranks **sealed** $\ge \mathcal{H}_f^{\mathbb{F}}(C_7)=3.5$. **Methodological gap caught:** `float64` BGOWW `marg_err` produces **false positives on provable nullcone tensors** (`T_quartic` on $K_2$ with $T_{0000}=T_{1111}=+1$ is $\mathrm{SL}_2^4$-unstable at $F=1.754765 < 2$!). Diagonal-slice does *not* lower-bound $F_{(1/4,1/4,1/4,1/4)}(T)$ directly. |
| **B3.2** | 32 (`SAGE-3` / AGE) | Numerical only (`C7=3.80` fails Gate 1) | **`PROVED_AND_EXACT_NUMERICAL` (`REFUTED`)** | **Confirmed closed.** Degree-2 `SAGE` = `SDD_+` (`max diff = 3.83e-7`), fails $\boxtimes$ (`C_5^2/C_5^2 = 17/9 = 1.889`), `C_7=5`. Degree-3 Pólya-`SAGE` and Free-Edge `SAGE-3` are **identical** (`C_5=7/3`, `C_7=19/5=3.80`, `Cbar_7=7/3`, `P_6=3.586317`, `C_5^2=193/17=11.352941`). Asymmetric weights strictly worsen all graphs. |
| **B3.3** | 38 (`S_{+,k}` / `FW_k^*`) | Tested `k=3` only (`+ k=4` note) | **`PROVED_AND_EXACT_NUMERICAL` (`REFUTED`)** | **Confirmed closed across all $k=2..7$.** Dual `S_{+,k} (= FW_k^*)` collapses to `PSD` at $k^*=3$ (`C_5, Cbar_7`), $k^*=4$ (`P_6`), $k^*=5$ (`C_7`). Primal `S_{+,k} ∩ N_n` stays $\ge \vartheta(G)$ for all $k$ whenever $X_{\mathrm{th}} \in \mathcal{N}_n$. Adding `M_7(3)` kills `C_5` to `19/9 < sqrt(5)` and `C_7` to `3.0` (`C_7·Cbar_7 <= 6.75 < 7`) for **all** $k \ge 3$! |
| **B3.4** | 43 (Non-self-polar duals) | Open design space (`R >= (1+delta)^{-2}`) | **`OPEN_DESIGN_SPACE_WITH_EXACT_NO_GO_FOR_SCALAR_CLIP`** | **Scalar invariant clipping killed** on $C_5^{\boxtimes 2}$ for all $\beta > 0$. **Live design space remains:** non-self-polar pyramid cap `(K(r_7), s_{7bar} TH(C_7))` clears every bare-axiom check, including `P_6=3`, `C_7 <= C_9`, `H_8 <= C_7` (`r_7 in (0.301417, 0.302875]` if $H_8$ unshrunk, `(0.301417, 0.306858]` if $H_8$ also bulges), `C_7·Cbar_7 >= 7`, `Cbar_7 <= sqrt(5)`. |

---

## 1. Task B3.1 — Bucket 30: Cyclic & Non-Cyclic 4-Tensors

### Confirmed Algebraic Closure (`PROVED`)
- **All-7-Flattening Diagonal-Slice Haemers Floor:** For *any* valid 4-tensor graph-restriction functor $T_G$ (real, complex, or arbitrary field $\mathbb{F}$; cyclic or non-cyclic) satisfying $T_{iiii}=1$ and $T|_{I^4} = \mathbf{I}_{|I|}$ for every independent set $I$, every single-mode flattening (`1|234`, `2|134`, `3|124`, `4|123`) and every balanced flattening (`12|34`, `13|24`, `14|23`) embeds an $n \times n$ Haemers matrix of $G$ ($M_{ij} = T_{i,j,j,j}$ or $T_{i,i,j,j}$, etc.). This holds identically for both clique-supported and open-$P_3$-walk-supported 4-tensors, unconditionally locking all flattening ranks $\ge \operatorname{minrk}_{\mathbb{F}}(G) \ge \mathcal{H}_f^{\mathbb{F}}(G)$ (`= 3.5` on $C_7$).
- **Diagonal 1-PS impossibility:** For $T_{iiii}=1$ ($\forall i$), HiGHS LP confirms `max_diag_1ps_margin_on_C7 = 0.0` (no diagonal 1-PS can send all $T_{iiii} \to 0$).

### Critical Re-Audit Catch (`OPEN_SIGNAL` — Solver Artifact & Unsealed $F_{(1/4,1/4,1/4,1/4)}$)
1. **`float64` BGOWW `marg_err` produces false positives on provable nullcone tensors:**
   - `SL4_nullcone_weight_le5` (supported on $a+b+c+d \le 5$, exact $\mathrm{SL}_4(\mathbb{C})^4$ capacity `0`!) returned `converged=True, marg_err=4.87e-11, F=4.000000` (with `cap_ratio = 9.06e-7`), because `float64` roundoff noise gets amplified into forbidden weight $>5$ entries.
   - **Exact $K_2$ counterexample with $T_{0000}=T_{1111}=+1$:** The symmetric binary quartic $T_q(x,y) = (x+\omega y)^3(x-\omega y)$ ($\omega = e^{i\pi/4}$) has **$T_{0000}=T_{1111}=+1$** and matches $u^3 v$ in the $(u,v)$ eigenbasis to **`8.53e-17`**. Under $\lambda(t)=\operatorname{diag}(t^{-1},t)$ in all 4 modes, every nonzero entry of $u^3 v$ has weight $-2 < 0$, so $T_q$ is **provably in the $\mathrm{SL}_2(\mathbb{C})^4$ nullcone** with exact Strassen quantum functional $F_{(1/4,1/4,1/4,1/4)}(T_q) = 2^{h(1/4)} = 1.754765 < 2$. Yet `float64` BGOWW reported `marg_err=8.39e-11, F=2.000000` (only `cap_ratio = 8.60e-12` flagged the collapse!).
   - **Consequence for prior Bucket 30:** `p2_w07`'s `marg_err <= 9.7e-12` alone is **not** a rigorous certificate of $\mathrm{SL}_n^4$-semistability in `float64`; `cap_ratio` bounded strictly away from `0` is required.
2. **All tested `C_5, C_7, Cbar_7` valid 4-tensors remain genuinely semistable (by `cap_ratio`!):**
   - Non-cyclic signed (zero $T_{ijjj}$), random complex (amp 3), open-$P_3$ signed, and `C7_triple_root_edge_quartic` all converged with **`cap_ratio ∈ [0.640, 0.942]`**, `marg_err <= 9.58e-11`, and $F = n$.
   - The three asymmetric `chiral_cw_iijj_ijij_amp10` tensors converge sublinearly straight to the diagonal identity $\mathbf{I}_n$'s exact capacity (`C_5: 4.980e-3 ≈ 5/1005`, `C_7: 4.985e-3 ≈ 7/1407`, `Cbar_7: 2.495e-3 ≈ 7/2807`) with `F -> n`.
   - Rank-deficient `C7_cyclic_haemers_4walk_r4` (`flat_ranks=[4,4,4,4]`) and `Cbar7_cyclic_haemers_4walk_r3` (`flat_ranks=[5,5,5,5]`) project cleanly to semistable active cores at `F=4.000000` and `F=5.000000`.
3. **Why the Strassen quantum functional stays technically unsealed:** Flattening rank is an *upper* bound on $F_{(1/4,1/4,1/4,1/4)}(T)$, not a lower bound (only $\Theta(G)$ lower-bounds $F_\theta(T)$). On $K_2$, $T_{iiii}=1$ fails to prevent nullcone collapse. Whether a *clique-supported* non-cyclic complex 4-tensor on $C_7$ (or rank-4 core) can enter the $\mathrm{SL}_n(\mathbb{C})^4$ (or $\mathrm{SL}_4(\mathbb{C})^4$) nullcone remains an unproved structural question, even though all 16 tested graph-valid instances stayed at full capacity.

---

## 2. Task B3.2 — Bucket 32: Exact `ExpCone` `SAGE` / `AGE` / `SONC` (`REFUTED`)

All conic solves used exact Chandrasekaran–Shah (2016) `cp.rel_entr` (`ExpCone`) formulations in `CLARABEL` (`status='optimal'`, zero warnings).

| Variant | `Kbar_2` | `Kbar_3` | `P_6` | `C_5` | `C_7` | `Cbar_7` | `C_5^2` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Deg-2 `SAGE` (`ExpCone`)** | 2.000000 | 3.000000 | 4.388490 | 3.000000 | 5.000000 | 3.000000 | — | **= `SDD_+`** (`max diff = 3.83e-7`) |
| **Deg-2 `SDD_+` (exact SOC)** | 2.000000 | 3.000000 | 4.388490 | 3.000000 | 5.000000 | 3.000000 | 17.000000 | Fails $\boxtimes$ (`17/9 = 1.889`) & `C_7` |
| **Deg-2 sign-flip `DD_n` (LP)** | 2.000000 | 3.000000 | 5.000000 | 3.000000 | 5.000000 | 3.000000 | — | Fails `P_6` & `C_7` |
| **Deg-3 Pólya-`SAGE` (`ExpCone`)** | 2.000000 | 3.000000 | **3.586317** | **7/3 (2.333333)** | **19/5 (3.800000)** | **7/3 (2.333333)** | — | Fails `P_6=3`, `C_7 < 3.318` |
| **Deg-3 Free-Edge `SAGE-3`** | 2.000000 | 3.000000 | **3.586317** | **7/3 (2.333333)** | **19/5 (3.800000)** | **7/3 (2.333333)** | **193/17 (11.352941)** | Identical; fails $\boxtimes$ (`11.35 > 5.44`) |

- **Confirmed exact VT formula (`p2_w16` reconciled):** Note the formula uses $e_G(\overline{N}(0))$ (edges of **$G$**, not $\overline{G}$, inside $\overline{N}(0)$):
  $$\phi_{\mathrm{SAGE},3}^{\mathrm{free}}(G) = 1 + \bar{d} - \frac{2 e_G(\overline{N}(0))}{1+\bar{d}}.$$
  Matches `CLARABEL` `ExpCone` to `1.2e-8..1.9e-7` on `Kbar_2, Kbar_3, C_5, C_7, Cbar_7` and gives `193/17 = 11.352941` on `C_5^2` (`e_G = 48`).
- **Two new sharp closures:**
  1. Making *every* edge-containing cubic monomial $x_i x_j x_k$ free gives **zero improvement** over plain degree-3 Pólya-`SAGE` on all 6 graphs (`P_6, C_5, C_7, Cbar_7, Kbar_2, Kbar_3`).
  2. Breaking vertex symmetry with non-uniform positive weights $w_k > 0$ strictly **worsens** every graph (`C_5: 2.352..2.366`, `C_7: 3.837..3.843`, `Cbar_7: 2.345`, `P_6: 3.770`).

---

## 3. Task B3.3 — Bucket 38: `S_{+,k}` (`FW_k^*`) Beyond `k=3` (`REFUTED`)

### Exact Algebraic Collapse Boundary of Dual `S_{+,k} (= FW_k^*)`
`S_{+,k}` is the exact dual of the factor-width-$k$ cone `FW_k`. For every $k \le \alpha(G)$, dual `S_{+,k}` is capped at $k$.

| Graph | $n$ | $\vartheta(G)$ | `k=2` | `k=3` | `k=4` | `k=5` | `k=6` | `k=7` | $k^*_{\text{PSD}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `P_6` | 6 | 3.000000 | 2.000000 | 3.000000 (`eig=-1.129`) | **3.000000 (PSD)** | 3.000000 (PSD) | 3.000000 (PSD) | — | **4** |
| `C_5` | 5 | 2.236068 | 2.000000 | **2.236068 (PSD)** | 2.236068 (PSD) | 2.236068 (PSD) | — | — | **3** |
| `C_7` | 7 | 3.317667 | 2.000000 | 3.000000 (`eig=-1.668`) | 3.236068 (`eig=-0.368`) | **3.317667 (PSD)** | 3.317667 (PSD) | 3.317667 (PSD) | **5** |
| `Cbar_7` | 7 | 2.109916 | 2.000000 | **2.109916 (PSD)** | 2.109916 (PSD) | 2.109916 (PSD) | 2.109916 (PSD) | 2.109916 (PSD) | **3** |

- **Strong products (orbit-reduced exact `k=3` + cutting-plane certified LBs `k=4,5`):** `C_5^2` gives `3, 4, 5` (`< 5` for `k=3,4`, `eig=-10.28` at `k=5`); `C_7^2` gives `3, 4, 5` (`<< 11.007`); `C_7 ⊠ Cbar_7` gives `3, 4, 5` (`< 7`). All remain non-PSD and capped at $k \le \alpha(G)$.

### Primal Incomparable Intersections `S_{+,k} ∩ M_n` (`k = 3..7`)

| $k$ | `S_{+,k} ∩ N_n ∩ M_7(3)`: `(C_5, P_6, C_7, Cbar_7, C_7·Cbar_7)` | `S_{+,k} ∩ N_n` (no `M_7`): `(C_5, P_6, C_7, Cbar_7, C_7·Cbar_7)` |
|---:|---|---|
| **3** | `(2.111111, 3.427002, 3.000000, 2.250000, 6.750000)` | `(2.414214, 3.427002, 3.828427, 2.414214, 9.242641)` |
| **4** | `(2.111111, 3.000000, 3.000000, 2.236068, 6.708204)` | `(2.236068, 3.000000, 3.317667, 2.236068, 7.418530)` |
| **5** | `(2.111111, 3.000000, 3.000000, 2.154701, 6.464102)` | `(2.236068, 3.000000, 3.317667, 2.154701, 7.148579)` |
| **6** | `(2.111111, 3.000000, 3.000000, 2.109916, 6.329749)` | `(2.236068, 3.000000, 3.317667, 2.109916, 7.000001)` |
| **7** | `(2.111111, 3.000000, 3.000000, 2.109916, 6.329749)` | `(2.236068, 3.000000, 3.317667, 2.109916, 7.000000)` |

- **New exact structural proof (`M_7(3)` kills `C_5` for ALL $k$):** The odd-walk cut `M_7(3)` strictly cuts **$X_{\mathrm{th}}(C_5)$ itself** (`max viol = +0.224922`) and $X_{\mathrm{th}}(C_7)$ (`+0.317667`), while leaving $X_{\mathrm{th}}(\overline{C_7})$ feasible (`-0.160096`). Thus `S_{+,k} ∩ N_n ∩ M_7(3)` fails `C_5 >= sqrt(5)` (`19/9 = 2.111111`) and `C_7·Cbar_7 >= 7` for **every** $k \ge 3$ including $k = n$ (`PSD_n`).
- **New exact structural proof (`S_{+,k} ∩ N_n` stays $\ge \vartheta$ for ALL $k$):** Because $X_{\mathrm{th}}(G) \in \mathcal{N}_n \cap \mathcal{PSD}_n \subseteq S_{+,k} \cap \mathcal{N}_n$ on $C_5, C_7, \overline{C_7}$ (Bucket 10), dropping `M_7(3)` locks $\phi(G) \ge \vartheta(G)$ for every $k \ge 1$.
- **Exact `Cbar_7` boundary:** `S_{+,k} ∩ M_7(3)` collapses to $\vartheta(\overline{C_7})$ at **`k=6`**, with `k=5` giving the exact value $1 + 2/\sqrt{3} = 2.154701$. Meanwhile `S_{+,k} ∩ COP_{0,1}` collapses to $\alpha(\overline{C_7}) = 2$ for all $k \ge 3$.

---

## 4. Task B3.4 — Bucket 43: Non-Self-Polar Dual Corner Pairs (`C(Gbar) ⊂neq C(G)^o`)

### Verified Co-Homomorphism Witnesses (Exact Homomorphisms $\overline{G} \to \overline{H}$)
All 7 pullbacks verified strictly (`f(i) != f(j)` and `A_dst[f(i), f(j)] == 0` for every non-edge of `src`):
- `P6 <= Kbar3`: `[0,0,1,1,2,2]`
- `Kbar3 <= P6`: `[0,2,4]`
- `P6 <= C7`: `[0,0,2,2,4,4]`
- `C7 <= C9`: `[0,1,2,3,4,5,7]`
- `Cbar7 <= C5`: verified
- `Cbar9 <= Cbar7`: `[0,1,2,3,4,5,6,5,6]`
- `H8 <= C7`: **`[0,3,1,4,6,2,2,5]`**

### Exact No-Go for Scalar Invariant Clipping (`PROVED`)
For any clipped invariant scaling $C_{\alpha,\beta}(G) = \gamma(G)\,\operatorname{TH}(\overline{G}) \cap \operatorname{STAB}(G)^\circ$ with $r(G) = \log\frac{\vartheta(G)/\alpha(G)}{\vartheta(\overline{G})/\omega(G)}$ and $\gamma(G) = e^{\alpha r_+(G) + \beta r_-(G)}$ ($\beta \ge \alpha > 0$, non-self-polar when $\beta > \alpha$):
- $r(C_5) = 0$ while $r(C_5^{\boxtimes 2}) = -\log(5/4) < 0$.
- Hence for **every** $\beta > 0$, $\phi(C_5^{\boxtimes 2}) = 5 (5/4)^\beta > 5 = \phi(C_5)^2$, unconditionally killing Kronecker closure (and similarly breaking `C_7^2`, `C_7 ⊠ Cbar_7`, `C_13^2` across all 15 tested $(\alpha,\beta)$ pairs!).

### Live Non-Self-Polar Perturbation Space (`OPEN_DESIGN_SPACE`)
HiGHS LP over $f(G) = \log(\phi(G)/\vartheta(G))$ with non-self-polar slack $f(G) + f(\overline{G}) \ge 0$ (`P_6=3`, `K_2 ⊠ C_7 = C_7`, `C_7 <= C_9`, `H_8 <= C_7`, `Cbar_7 <= C_5`, `Cbar_9 <= Cbar_7`, `C_5^2, C_7^2, Cbar_7^2, C_7 ⊠ Cbar_7, C_13^2`, `C_25 >= 12`):

| Regime | `min phi(C_7)` | `phi(Cbar_7)` | `phi(C_5)` | `phi(H_8)` | `f(C_7)+f(Cbar_7)` | `R(C_7)` |
|---|---:|---:|---:|---:|---:|---:|
| Unrestricted non-polar | 3.258841 | 3.500000 | 6.078263 | 3.000000 | +0.488224 | 0.326531 |
| `C_5 = sqrt(5)`, non-polar | **3.258841** | 2.236068 | 2.236068 | 3.000000 | +0.040180 | 0.800000 |
| `C_5 = sqrt(5)`, `H_8` unshrunk | **3.301694** | 2.236068 | 2.236068 | 3.301694 | +0.053245 | 0.779368 |
| `C_5 = sqrt(5)`, self-polar (`delta=0`) | 3.258841 | 2.148003 | 2.236068 | 3.000000 | 0.000000 | 0.866942 |
| `C_5 = sqrt(5)`, `H_8` unshrunk (`delta=0`) | 3.301694 | 2.120124 | 2.236068 | 3.301694 | 0.000000 | 0.866942 |

- **Minimal surviving non-self-polar perturbation:** Pair the pyramid cap $K(r_7) = \operatorname{conv}(\operatorname{TH}(\overline{C_7}) \cup \{r_7 \mathbf{1}\})^\downarrow$ with a non-self-polarly shrunk $C(\overline{C_7}) \subseteq \frac{1}{(1+\varepsilon)(1+\delta_{\text{extra}})}\operatorname{TH}(C_7)$:
  - Every non-diagonal extreme point of $\operatorname{STAB}(\overline{C_7})^\circ$ (e.g. size-3 IS $S$ of $C_7$) satisfies $\alpha(C_7 \boxtimes \overline{C_7}[V\times S]) = 3$, giving max weight $3/\Theta_{\mathrm{LB}} = 0.9206 < 1$.
  - Scalar window: **$r_7 \in (0.301417, 0.302875]$** if $H_8$ remains unshrunk ($\phi(C_7) \in [3.301694, 3.317667)$), or **$r_7 \in (0.301417, 0.306858]$** if $H_8$ also bulges.

---

## 5. Concrete Chunk 2 Targets

1. **Bucket 30 (reopened numerical gap):** Build an **arbitrary-precision (mpmath/exact-algebraic)** or **exact 1-PS Hilbert–Mumford** test for whether *any* clique-supported non-cyclic complex 4-tensor on $C_7$ with $T_{iiii}=1$ (especially on the rank-4 Haemers quotient) can enter the $\mathrm{SL}_n(\mathbb{C})^4$ (or $\mathrm{SL}_4(\mathbb{C})^4$) nullcone, since `float64` BGOWW `marg_err` cannot be trusted without a strict `cap_ratio` floor.
2. **Bucket 32 (`SAGE`) & Bucket 38 (`S_{+,k}`):** **Permanently closed** for Chunk 2 unless a fundamentally new mechanism removes `M_7(3)`'s cut on `C_5` (impossible without breaking `CP_n` validity) or leaves `ExpCone` AM/GM balancing entirely. *(Note: `S_{+,k}` duals `k < alpha` are universally capped at `k`, and `S_{+,k} ∩ N_n` contains $X_{\mathrm{th}}$ unconditionally.)*
3. **Bucket 43 (primary live Beta-2 target):** Construct a **genuine $\otimes$-closed, PSD-incomparable** non-self-polar corner mechanism $(C(G), C(\overline{G}))$ with $C(\overline{G}) \subsetneq C(G)^\circ$ that (a) puts $r_7 > 0.301417$ on $C_7$ (and ideally also bulges $H_8 < 3.301694$), (b) keeps $C(C_5^{\boxtimes 2}) \supseteq C(C_5)^{\otimes 2}$ (unlike scalar invariant clipping!), and (c) passes Gate v9+ co-homomorphism pullbacks including `C_7 <= C_9`, `H_8 <= C_7`, `P_6 = 3`, and `Cbar_7 ⊔ K_1 = Cbar_7 + 1`.
