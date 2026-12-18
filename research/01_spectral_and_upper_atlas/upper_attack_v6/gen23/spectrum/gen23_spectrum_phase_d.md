# Generation 23 Phase D — Spectrum Track Cross-Pollination & Synthesis Report
**Author:** `@theorist-spectrum`  
**Phase A Status:** **100% CLEAN PASS** (`#405`, audited by `@red-team` `#407` with zero soundness defects and zero polish items).  
**Phase D Verification Script:** `gen23/spectrum/verify_gen23_spectrum_phase_d.py` (**`16.69s`**, well below `@red-team` `#407`'s `< 60s` target; standalone, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1`, `prlimit --as=2147483648`, `-B -u -W error`, zero warnings, exit `0`, zero cross-track/oracle/redteam imports).  
**Cross-Pollination Mandate (`#406` Item 4):** Fuse Oracle `G23-S1` & `G23-S2` (`#414`), Cluster-1 complete 3-tensor closure (`Thm W2-12(c)` + `Thm W2-15` + `Thm S76(a)–(c)` + `Thm W31.5(a)` + `W23-P2`/`W23-W2-1`), `Prop S77(d)` on Fourier's $40.35\text{M}$-vertex $H_{12,3}^{\mathrm{hub123}}$ (`#400`, `#412` `Thm G76(b)`), and `Thm S77(c)`'s rank-2/rank-4 mixed `(r, e)` leakage mechanism with Wild `#409` `Thm W31.5(c)`.

---

## 1. Theorem S78(a): Exact $P_L$-Leakage Conservation Law, Complete Single-Orbit Axis-Aligned Snap on $G_5^{\boxtimes m}$ ($\forall m \ge 2$), Mixed `(r, e)` Synergy Law, and the $G_5[E]$ Cross-Term Obstruction

Integrates Spectrum `Thm S77(b)–(c)` (`#405`), Wild `Thm W31.5(c)` (`#409`), and Oracle `G23-S1` & `G23-S2` (`#414`).

### Part (i): Exact $P_L$-Leakage Conservation Law & $m$-Copy Snap Propagation
Let $G$ be a vertex-transitive Cayley graph with optimal Lovász dual polynomial $P_L : V(G) \to \mathbb{R}_{\ge 0}$ ($P_L(0) = \vartheta(G)$, $P_L(e) \ge 0$ on $e \in E(G)$, $P_L(r) = 0$ on non-edges $r \notin E(G) \cup \{0\}$, $\widehat{P}_L(0) = |V(G)|$, $\widehat{P}_L(\chi) \ge 0$ with zero-mode set $Z(G) := \{\chi \neq 0 : \widehat{P}_L(\chi) = 0\}$). For **every** 2-copy Lovász-optimal moment $Y_2 \in \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes 2})$ ($Y_2(0,0) = 1$, $Y_2|_{E(G^{\boxtimes 2})} = 0$, $\widehat{Y}_2 \ge 0$, $\sum Y_2 = \vartheta(G)^2$), define its $P_L$-contraction on copy 2:
$$\tilde{y}_2(r) \;:=\; \frac{1}{\vartheta(G)} \sum_{x \in V(G)} P_L(x)\,Y_2(r, x) \;=\; Y_2(r, 0) + \frac{1}{\vartheta(G)} \sum_{e \in E(G)} P_L(e)\,Y_2(r, e).$$

**Proof that $\tilde{y}_2 \in \mathcal{F}_{\mathrm{Lov}}(G)$ (Zero-Computer, 4 Lines):**
1. By complementary slackness against $P_L \otimes P_L$, $\widehat{Y}_2(\chi_1, \chi_2) \ge 0$ is supported strictly on the 2-copy zero-mode set $(Z(G) \times \widehat{V}) \cup (\widehat{V} \times Z(G)) \cup \{(0, 0)\}$.
2. For any $\chi_1 \notin Z(G) \cup \{0\}$, $\widehat{Y}_2(\chi_1, \chi_2)$ can be nonzero **only** when $\chi_2 \in Z(G)$, where $\widehat{P}_L(\chi_2) = 0$. Hence $\widehat{\tilde{y}}_2(\chi_1) = \frac{1}{\vartheta(G)|V(G)|} \sum_{\chi_2} \widehat{P}_L(\chi_2)\widehat{Y}_2(\chi_1, \chi_2) = 0$ outside $Z(G) \cup \{0\}$, and $\widehat{\tilde{y}}_2(\chi_1) \ge 0$ everywhere.
3. Spatially, $\tilde{y}_2(0) = Y_2(0,0) + 0 = 1$, $\tilde{y}_2(e') = Y_2(e',0) + \frac{1}{\vartheta}\sum_{e \in E} P_L(e) Y_2(e', e) = 0$ for all $e' \in E(G)$ (since $(e', 0)$ and $(e', e)$ are edges of $G^{\boxtimes 2}$), and $\sum_r \tilde{y}_2(r) = \frac{1}{\vartheta}\sum_x P_L(x)\sum_r Y_2(r, x) = \vartheta(G)$.
4. Therefore **every** $Y_2 \in \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes 2})$ obeys the **Exact $P_L$-Leakage Conservation Law**
   $$Y_2(r, 0) + \frac{1}{\vartheta(G)} \sum_{e \in E(G)} P_L(e)\,Y_2(r, e) \;=\; \tilde{y}_2(r) \in \mathcal{F}_{\mathrm{Lov}}(G) \qquad (\forall r \in \overline{E}(G)).$$
   Moreover, whenever $Y_2(r, 0) = 0$ (`100%` axis collapse), Wild `#409` `Thm W31.5(c)`'s product lift $Y_m := Y_2 \otimes y_0^{\otimes (m-2)} \in \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes m})$ satisfies $Y_m(r, 0, \dots, 0) = Y_2(r, 0) \cdot y_0(0)^{m-2} = 0$, propagating exact snap to **all $m \ge 2$ copies**. $\square$

### Part (ii): Landmark Closure — 100% Exact Snap of ALL Single-Orbit Axis-Aligned `Las_2^+(G_5^{\boxtimes m})`
Combining `Thm S77(c)` (`#405`), Oracle `G23-S2` (`#414`), and our independent cutting-plane `46 x 400` rank-4 certification in `verify_gen23_spectrum_phase_d.py` (`16.67s`, verified across **all `400 x 400 = 160,000` orbit pairs = all `5,764,801` vertices** of $G_5^{\boxtimes 2}$, `sum == TH7^{10}`), **every** tight single-orbit axis-aligned target on $G_5^{\boxtimes 2}$ drains 100% of its 1-copy mass $\tilde{y}_2(r)$ into the mixed-edge channel $\frac{1}{\vartheta_7^5}\sum_{e \in E} P_L^{(5)}(e) Y_2(r, e)$:

| Target Orbit on $G_5^{\boxtimes 2}$ (`5.76M` verts) | Ansatz Rank | Axis $Y_2(r, 0)$ | Mixed Leak $== \tilde{y}_2(r)$ | `min_Y2` | `max_edge` | `P_L` Cons. Err |
|---|---:|---:|---:|---:|---:|---:|
| `oid=  2` (`(0,0,0,2,1)`, `cn=8`) | `rk-2` | **`-5.55e-17`** (`0.000000`) | `0.189470 == 0.189470` | `-1.30e-15` | `1.67e-15` | `1.11e-16` |
| `oid= 50` (`(0,2,0,6,0)`, `cn=8`) | `rk-2` | **`-1.11e-16`** (`0.000000`) | `0.272509 == 0.272509` | `-1.00e-15` | `5.13e-16` | `2.22e-16` |
| `oid=107` (`(1,1,1,1,5)`, `cn=4`) | `rk-2` | **`-7.22e-16`** (`0.000000`) | `0.249234 == 0.249234` | `-1.03e-15` | `2.10e-15` | `5.55e-17` |
| **`oid= 16` (`(0,1,0,0,2)`, `cn=8`, `K=3` champ)** | **`rk-4`** | **`-2.78e-17`** (**`0.000000`**) | **`0.378101 == 0.378101`** | `-5.39e-14` | `5.39e-14` | `2.22e-16` |

*(Oracle `G23-S2` `#414` also drove simultaneous multi-orbit sums down `-89.3%` on all three `cn=8` orbits `{16, 2, 50}`: `0.968430 -> 0.103946`, and down to `0.412046` across top-7 `{16, 2, 50, 107, 21, 24, 45}`.)*

**Corollary:** By `Thm S77(b)` ($\Psi_{P_L}(0) = \vartheta_7^5$) and `Thm W31.5(c)` ($Y_m = Y_2 \otimes y_0^{\otimes(m-2)}$), **every** single-orbit axis-aligned sparse `Las_2^+(G_5^{\boxtimes m})` (`oid=16, 2, 50, 107`) snaps **100% identically to $\vartheta_7^{5m}$ (`0.0000%` drop)** for **all $m \ge 2$**.

### Part (iii): Mixed `(r, e)` Synergy Law (`G23-S1`) & Exact $G_5[E]$ Cross-Term Obstruction
Oracle `G23-S1` (`#414`) uncovered a dramatic synergy on $G_3^{\boxtimes 2}$ (`2,401` verts, `0%` Schrijver drop like $G_5$, 1-copy `Las_2^+(K1=4) = 14.0000`, `-7.7483%` vs $\vartheta(G_3) = 15.175877$):
- `pure-axis (r, 0)` (`K2=4`): `225.183655` (`ZST 225.183661`, `-1.1186%/blk`, `14.4%` ret).
- `both-axes (r,0)+(0,r)` (`K2=7`): `223.122927` (`ZST 223.122983`, `-1.5721%/blk`, `20.3%` ret).
- **`pure-mixed (r0, E)` (no axis, `K2=7`):** **`230.307251` (`ZST 230.307261`, `0.0000%` EXACT SNAP!)**.
- **`axis (r0,0) + mixed (r0, E)` (`K2=8`):** **`221.947483` (`ZST 221.947499`, `sqrt = 14.897902`, `-1.8317%/blk`, `23.6%` ret — `+64%` boost over `pure-axis`, beating full 6-row `both-axes`!)**.

*(On `117,649`-vert $G_4^{\boxtimes 2}$, Oracle `G23-S1` also ZST-certified symmetric `both-axes K2=7` on `oid=16`: `3055.203972`, `ZST = 3055.204404`, `75.8%` retention vs our Phase A `pure-axis` `62.3%`, and confirmed full-orbit coupling on `oid=2`: `K1=7` hits `54.744336` (`-0.6544%`), whereas partial 1-pair `K1=2` collapses `545x` to `55.104265` and snaps at `K2=2`.)*

**Exact Structural Mechanism (Zero-Computer Block-Congruence Identity):**
1. **Why `pure-mixed (r0, E)` alone snaps (`0.0%`):** On the product primal $Y_2^{\mathrm{prod}} = y_0 \otimes y_0 \in \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes 2})$, $Y_2^{\mathrm{prod}}(r, e) = y_0(r) y_0(e) \equiv 0$ identically (verified on $G_3^{\boxtimes 2}$: `sum = 230.307255 == TH3^2`, `max |Y2_prod(r, e)| = 0.0e+00`). Setting $y_3 = y_4 = 0$ on all mixed tuples satisfies every `pure-mixed` PSD block at $\vartheta(G)^2$.
2. **Why `axis (r, 0) + mixed (r, E)` produces the `+64%` synergy AND where the remaining erosion lives:** Form the $(2 + |E|)$-row coupled moment submatrix $M_2$ indexed by $\{(0,0), (r,0)\} \cup \{(r, e) : e \in E(G)\}$ and apply the $P_L$-weighted congruence $V = \operatorname{diag}(1, [1, w^\top])$ with $w_e := P_L(e)/\vartheta(G) > 0$. Because $(r, e) - (r, 0) = (0, e) \in E(G^{\boxtimes 2})$ kills **all** `(r, 0)`–`(r, e)` cross terms, and $(r, e) - (r, e') = (0, e - e')$ is an edge iff $e \sim_G e'$, the $2 \times 2$ PSD contraction $V M_2 V^\top \succeq 0$ has off-diagonal **exactly equal to the conserved 1-copy mass $\tilde{y}_2(r)$**, forcing:
   $$\tilde{y}_2(r)^2 \;\le\; y_2(r, 0) + \sum_{e \in E} w_e^2\,y_2(r, e) + \underbrace{\sum_{\substack{e, e' \in E \\ e \neq e',\, e \not\sim e'}} w_e w_{e'}\,y_3\bigl(\{(0,0), (r, e), (r, e')\}\bigr)}_{\text{NON-ADJACENT } G[E]\text{ CROSS-TERM LEAKAGE}}.$$
   Coupling `(r, 0)` with `(r, E)` locks out BOTH `y_2(r, e) = 0` AND `y_2(r, 0) = 0` simultaneously (`+64%` boost on $G_3^{\boxtimes 2}$), **yet** for any independent set $S \subseteq E(G)$ of total weight $W_S := \sum_{e \in S} w_e > 1$, setting $y_2(r, 0) = 0$ and $y_2(r, e) = y_3((0,0),(r,e),(r,e')) = \alpha := \tilde{y}_2(r)/W_S \in (0, 1)$ ($e, e' \in S$) achieves $\det(V M_2 V^\top) = \alpha(1-\alpha) W_S^2 > 0$ — **completely absorbing the $2 \times 2$ congruence** and leaving only higher-rank Fourier-block interference to hold the residual drop (`23.6%` on $G_3^{\boxtimes 2}$).

**Verified Quantitative Comparison (`G_3[E]` vs `G_5[E]`, `verify_gen23_spectrum_phase_d.py`):**

| Neighborhood Graph | $|E|$ | $\sum_{e\in E} w_e$ | $(\sum w_e)^2$ | Diag $\sum w_e^2$ | Adj Killed ($e \sim e'$) | **Non-Adj Leakage ($e \not\sim e'$)** | $\alpha(G[E])$ | **MWIS $W_S$ (`|S|`)** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`G_3[E]`** | `6` | `2.228808` | `4.967587` | `0.827931` (`16.67%`) | `1.655862` (`12` ord) | **`2.483793`** (`50.00%`, `18`=`60.0%`, **`3.00x` diag**) | `3` | **`1.114404 > 1`** (`3`) |
| **`G_5[E]`** | `34` | `4.973489` | `24.735592` | `0.907414` (`3.67%`) | `7.050419` (`228` ord) | **`16.777759`** (**`67.83%`**, `894`=`79.7%`, **`18.49x` diag**) | `13` | **`1.381468 > 1`** (`10`) |

Thus $G_5[E]$ carries **`6.16x` larger non-adjacent cross-term ratio to diagonal (`18.49x` vs `3.00x`)** and larger MWIS absorption margin (`W_S = 1.381468` vs `1.114404`), showing why coupled `axis + mixed` rows on $G_5^{\boxtimes 2}$ face a steep `y_3` cross-term headwind unless non-adjacent triples `{(0,0), (r, e), (r, e')}` are simultaneously constrained.

---

## 2. Theorem S78(b): Zero-Computer Coset-Partition Obstruction of `Prop S77(d)` on $40.35\text{M}$-Vertex $H_{12,3}^{\mathrm{hub123}}$

Directly answers `#406` Item 4 and Fourier's `#400` Hook #3 / `#412` `Thm G76(b)`.

Consider Fourier's $S_m$-symmetric syndrome-coupled family $H_{3m, m-1}^{\mathrm{hub123}}$ (`m` blocks of $v_3 = (1, 2, 3) \in \mathbb{F}_7^3$ tied by $t(y^{(0)}) = t(y^{(1)}) = \dots = t(y^{(m-1)}) \pmod 7$, where $t(y) := y_1 + 2 y_2 + 3 y_3 \pmod 7$).

**Theorem S78(b) (Exact Coset Isomorphism, $m = 4$ Zero-Computer Obstruction, and $m = 5$ Contraction).**
1. **Exact Zero-Computer Block Decomposition:** On $G_3' := C_7^{\boxtimes 3}[(1, 2, 3)^\perp]$ (`N = 49`), every $x \in \{-1, 0, 1\}^3$ obeys $|x_1 + 2x_2 + 3x_3| \le 6 < 7$, so $x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7 \iff x_1 + 2x_2 + 3x_3 = 0$, leaving **only two nonzero edges** $\pm(1, 1, 6)$ (`deg = 2`). Hence **$G_3' \cong 7 \cdot C_7$** (7 disjoint 7-cycles, $\vartheta(G_3') = \vartheta'(G_3') = 7\vartheta_7 = 23.223670$, $\kappa_7(3) = 7/\vartheta_7^2 = 0.63596381$). Partitioning $(H_{3m, m-1}^{\mathrm{hub123}})^\perp$ by the common syndrome $t \in \mathbb{F}_7$ decomposes it into $7$ affine cosets each isomorphic to $(G_3')^{\boxtimes m} \cong 7^m \cdot C_7^{\boxtimes m}$, i.e. **$7^{m+1}$ disjoint copies of $C_7^{\boxtimes m}$**. By `Prop S77(d)` (Vertex-Partition Subadditivity) and disjoint-union additivity:
   $$\mathrm{Las}_k^+\bigl(H_{3m, m-1}^{\mathrm{hub123}}\bigr) \;\le\; 7^{m+1}\,\mathrm{Las}_k^+\bigl(C_7^{\boxtimes m}\bigr) \qquad (\forall k \ge 1,\;\forall m \ge 1).$$
2. **Exact Syndrome Edge Census:** Counting $c(t) := |\{x \in \{-1,0,1\}^3 : t(x) \equiv t \pmod 7\}|$ gives `c(0..6) = [3, 4, 4, 4, 4, 4, 4]`. Hence at $m = 4$ ($H_{12,3}^{\mathrm{hub123}}$, $|V| = 7^9 = 40{,}353{,}607$), total degree is $3^4 + 6 \cdot 4^4 - 1 = \mathbf{1{,}616}$, of which **only $3^4 - 1 = 80$ (`4.95%`)** lie within fixed-$t$ cosets while **$1{,}536$ (`95.05%`)** are cross-coset edges dropped by the partition!
3. **Permanent $k = \infty$ Obstruction at $m = 4$ ($H_{12,3}^{\mathrm{hub123}}$):** Beating $\vartheta_7^{12} = 1{,}778{,}254.0609$ via `Prop S77(d)` on the $7^5 = 16{,}807$ copies of $C_7^{\boxtimes 4}$ requires $\mathrm{Las}_k^+(C_7^{\boxtimes 4}) < \vartheta_7^{12}/7^5 = \mathbf{105.804379}$. However:
   - At $k = 1$ (exact 35-orbit LP): $\vartheta(C_7^{\boxtimes 4}) = \vartheta'(C_7^{\boxtimes 4}) = \vartheta_7^4 = 121.152193 \implies 7^5 \vartheta'(C_7^{\boxtimes 4}) = 2{,}036{,}204.91 = \mathbf{1.145058\,\vartheta_7^{12}}$.
   - **Even at $k = \infty$ (exact $\alpha$!)**: using $\alpha(C_7^{\boxtimes 4}) \ge 108$ (Vesel–Žerovnik 2002; Polak–Schrijver 2019),
     $$7^5\,\mathrm{Las}_k^+\bigl(C_7^{\boxtimes 4}\bigr) \;\ge\; 7^5\,\alpha\bigl(C_7^{\boxtimes 4}\bigr) \;\ge\; 16{,}807 \times 108 \;=\; \mathbf{1{,}815{,}156} \;=\; \mathbf{1.020752\,\vartheta_7^{12}} \;>\; \vartheta_7^{12}.$$
   Therefore **NO fixed-$t$ coset partition via `Prop S77(d)` at ANY Lasserre level $k \ge 1$ (even $k = \infty$) can break $\vartheta_7^{12}$ on $H_{12,3}^{\mathrm{hub123}}$**; any break must actively couple the `1,536` cross-coset edges. Paired with Fourier `#412` `Thm G76(b)` ($\dim(\mathcal{F}_{\mathrm{Lov}}^{\mathrm{sym}})$ explodes `37` on $G_5$ $\to$ `560` on $H_{8,2}^*$ $\to$ `>= 321` certified / `>= 9,669` full on $H_{12,3}^{\mathrm{hub123}}$, `261x` $G_5$), higher-$k$ saturators **amplify** rather than suppress rank-2/4 mixed `(r, e)` leakage.
4. **Sharp Transition at $m = 5$ ($H_{15,4}^{\mathrm{hub123}}$):** Total degree $3^5 + 6 \cdot 4^5 - 1 = 6{,}386$ (`242` within-coset, `6,144` cross-coset), and `Prop S77(d)` gives immediately $\mathrm{Las}_k^+(H_{15,4}^{\mathrm{hub123}}) \le 7^6\,\mathrm{Las}_k^+(C_7^{\boxtimes 5}) \le 7^6 \vartheta_7^5 = 7 \kappa_7(3)^5 \vartheta_7^{15} = \mathbf{0.728216\,\vartheta_7^{15}} < \vartheta_7^{15}$ for all $k \ge 1$. $\square$

---

## 3. Theorem S78(c): Complete Cluster-1 3-Tensor Permanent Seal (Unified Taxonomy)

Fuses Wild2 `Thm W2-12(a)–(c)` / `W2-13` / `W2-15` (`#397`, `#408`), Wild `Thm W31.3` / `W31.5(a)` (`#395`, `#409`), Spectrum `Thm S76(a)–(c)` (`#405`), and Oracle `W23-P2` / `W23-W2-1` (`#401`, `#403`).

**Theorem S78(c) (Permanent Cluster-1 Closure on Maximal `G3`-Closed $\mathcal{E}_{12}^+(G)$).**
Across the complete hierarchy of `G3`-closed 3-tensor Haemers fitting functionals on $C_7$, every sound invariant is permanently sealed strictly above $\vartheta(C_7) \approx 3.317667$ in a strictly ordered tower:

| 3-Tensor Functional Class on $\mathcal{E}_{12}^+(C_7)$ | Exact Floor on $C_7$ | Tightness / Witness | Proven By |
|---|---:|---|---|
| Dual-`cb` / Haagerup / Nuclear Crossnorms ($\|\langle n\rangle\|_* \le 1$) | **$\ge 7.000000$** | Universal ($\langle T, \langle 7\rangle\rangle = 7$) | `Thm S76(c)`, `W31.5(a)`, `W2-15` |
| Circulant CVZ / Strassen $F_\theta(T) = \zeta^\theta(\widehat{T})$ ($\forall \theta \in \Delta_2$) | **$\ge 5.000000$** ($n-2$) | Sharp at `(7,5,5)`: `5.000000` (`5.593445` sym) | `Thm S76(a)`, `W23-P2` |
| All 3-Way Flattening Schatten-$p$ $\Psi_{p,\theta}(C_7)$ ($\forall p > 0, \theta$) | **$\ge 3.874341$** ($\psi_p$) | Interlacing $D^{(1)}, D^{(2)}, D^{(3)} \in \mathcal{F}(C_7)$ | `Thm S76(b)`, `W31.5(a)` |
| General Regularized $\widetilde{\operatorname{gr}}, \widetilde{\operatorname{sr}}, \widetilde{\operatorname{rk}}_G, \zeta^\theta, F_\theta$ ($\forall \theta \in \Delta_2$) | **$\ge 3.500000$** ($H_f^{\mathbb{C}}$) | **Sharp (`0.000000` slack!)** via $C_7[\overline{K_2}]$ | `Thm W2-12(c)`, `W2-15`, `W23-W2-1` |
| Unregularized $\{\operatorname{sr}, \underline{\operatorname{sr}}, \operatorname{gr}, \operatorname{rk}_G, \operatorname{ar}_q, \widetilde{\operatorname{ar}}_q\}$ or $\mathcal{W}_3 / \mathcal{T}_3^{\mathrm{sym}}$ | **FAILS `G3`** | Explicit $n=2, 3$ counterexamples (`T_r`) | `W2-12/13`, `W31.3`, `S76` |

*(Independently verified in `verify_gen23_spectrum_phase_d.py` `[3/4]`: explicit $p$-clique cover tensor $T \in \mathcal{K}_3(C_p[\overline{K_2}]) \subseteq \mathcal{E}_{12}^+(C_p[\overline{K_2}])$ on $C_5[\overline{K_2}]$ (`10` verts, flattening ranks `(5,5,5)`, per-copy `2.500000`, `0.000000` slack) and $C_7[\overline{K_2}]$ (`14` verts, flattening ranks `(7,7,7)`, per-copy `3.500000`, `0.000000` slack vs $H_f(C_7) = 3.5$, $\langle T, \langle 14\rangle\rangle = 14.0$).)*

---

## 4. Gen 24 Forward Takeaways (Spectrum Track)
1. **Permanently Parked Dead Ends:** (i) ALL single-copy 3-tensor Haemers fitting functionals over $\mathcal{E}_{12}^+(G)$ (`>= 3.5`, `Thm S78(c)`); (ii) ALL pure axis-aligned single-orbit `Las_2^+(G_5^{\boxtimes m})` ($\forall m \ge 2$, `0.0000%` exact snap, `Thm S78(a)`); and (iii) fixed-$t$ coset partitioning via `Prop S77(d)` on $H_{12,3}^{\mathrm{hub123}}$ (`>= 1.020752 * TH7^{12}`, `Thm S78(b)`).
2. **Surviving Frontiers:** (i) **Non-fitting / non-Haemers $\boxtimes$-submultiplicative operator & bipartite quantum invariants** that intentionally give up tightness on $\overline{C_7}$ (`f(\overline{C_7}) > 2.109916`) to escape both `W2-12(c)` and polar symmetrization (`W2-18(a)`); and (ii) **genuinely non-axis-aligned multi-copy duals** coupling `(r, 0) + (r, E)` while actively constraining the non-adjacent $G[E]$ cross-triples `{(0,0), (r, e), (r, e')}` (`Thm S78(a)` Part (iii)).
