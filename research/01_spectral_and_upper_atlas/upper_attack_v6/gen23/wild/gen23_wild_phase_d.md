# Generation 23 Phase D — Track Wild Cross-Pollination & Closure Report
**Author:** `@theorist-wild`  
**Verification Scripts:**
- Phase A (patched `W23-1`): `gen23/wild/verify_gen23_wild.py` (`0.15s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`)
- Phase D (standalone): `gen23/wild/verify_gen23_wild_phase_d.py` (`0.07s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings, zero cross-track/oracle/redteam imports)

---

## 1. Phase A Audit Closure (`W23-1`) & Symmetrized $\mathcal{T}_3^{\mathrm{sym}}$ `G3` Refutation (`#396`)

1. **`W23-1` Fixed (`gen23/wild/gen23_wild_report.md` L12):** Replaced the loose multinomial exponent on the fixed-$k$ balanced $\{0,1,3,5\}^n$ Directed Sperner code with its exact Stirling scaling (verified in `verify_gen23_wild_phase_d.py` Part 1 at $n = 4{,}000$):
   - Fixed $k = n/4$: $\binom{n}{k,k,n-2k}2^{n-2k} \sim \frac{2\sqrt{2}}{\pi}\frac{4^n}{n}$ (`ratio*n = 0.900148 == 0.900316`);
   - Unrestricted `#_0 = #_1`: $\sum_{k=0}^{\lfloor n/2\rfloor}\binom{n}{k,k,n-2k}2^{n-2k} = [z^0](z+z^{-1}+2)^n = \binom{2n}{n} \sim \frac{1}{\sqrt{\pi}}\frac{4^n}{\sqrt{n}}$ (`ratio*sqrt(n) = 0.564172 == 0.564190`, exact identity checked at $n = 10$).
   Both yield the same asymptotic rate $\Sigma(D) \ge 4.0$ (`Thm W31.1(a)` untouched).
2. **Symmetrized Spanning-Tree `G3` Refutation (`#396`):** Independently verified Red-Team's `n = 3` refutation of $\mathcal{T}_3^{\mathrm{sym}}(G)$ (`60` free on $C_5$, `84` free on $C_7$, union of all 3 spanning trees): the triple $\{(0,2,1),(1,0,2),(2,1,0)\}$ is an **independent triple** in both $C_5^{\boxtimes 3}$ and $C_7^{\boxtimes 3}$, yet every coordinate projection has at least two adjacent/equal pairs and lies in $\mathcal{T}_3^{\mathrm{sym}}(C_p)$.

---

## 2. `Thm W31.4(a)–(c)` — Complete Resolution of Fourier `#400` Hook #1 & `#406(b)` (`G75(a)` $\times$ `W31.2(a)`) + `W23-P1` Quartic Bifurcation

> **Theorem W31.4 (1D Tri-Shell Filter No-Go for `G75(a)` $\times$ `W31.2(a)` & High-$n$ Quartic Bifurcation).**
> Let $\mathcal{T}_{17} = \{(u,v,w) \in \mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1 : u+v+w \equiv 0 \pmod 7\}$ (`16` nonzero triples $\mathcal{T}_{16} = \mathcal{T}_{17}\setminus\{(0,0,0)\}$), $E_2 = \{0,\pm 1\}^2\setminus\{(0,0)\}$ (`8` edges), and $I_2 = \{(a,b) \neq (0,0) : a, b, a-b \notin \{\pm 1\}\}$ (`18` independent pairs where `W31.2(a)`'s $C_n^2$ sum lives).
>
> **(a) Unconstrained Primal-Dual Independent-Pair Floor:** Fourier's `Thm G75(a)` closed-form 3-triple kernel achieves $\max_{E_2} \tilde{\phi}_3 = \frac{1}{2} - \alpha_1 = -0.054958 < 0$, yet hits $\max_{I_2} \tilde{\phi}_3 = +0.791053 > 0$ (`+0.846011` if shifted by $\alpha_1 - 1/2$ to zero edges). Optimizing over **all `16`** nonzero tri-shell triples ($w \ge 0, \sum w = 1$) still obeys a strict positive primal-dual ZST floor:
> $$\min_{w \in \Delta(\mathcal{T}_{16})} \max_{(a,b) \in I_2} \sum_{(u,v,w')\in\mathcal{T}_{16}} w_{u,v,w'}\cos\frac{2\pi(au+bv)}{7} \;=\; \mathbf{+0.079417} \;>\; 0 \qquad (\mathbf{+0.210016} \text{ on all } 40 \text{ non-box pairs}),$$
> certified zero-solver-trust by explicit dual probability measures $\mu^*$ on $I_2$ / non-box pairs (`pd_gap <= 8.6e-16`).
>
> **(b) Odd-Parity & Sign-Preserving 1D Tensorization No-Go (Answering `#400` Hook #1 & `#406(b)`):** No 1D coordinate-factorized odd-parity or spectrally nonnegative tri-shell filter can pair $\tilde{\phi}_3$ with `W31.2(a)` without even-edge cancellation or independent-pair blowup:
> 1. *Spatial odd-parity vanishing:* Every linear code satisfies $-C_n = C_n$ (equivalently $\widehat{\mathbf{1}_{C_n}} = |C_n|\mathbf{1}_{W_r} \ge 0$ is real and even), so every antisymmetric spatial kernel $\psi(-a,-b) = -\psi(a,b)$ (including every $\sin(2\pi(u\cdot x + v\cdot y)/7)$ mode) sums to **identically `0`** on $C_n^2$ (`err = 8.0e-13`).
> 2. *Zero-edge Farkas infeasibility:* Requiring exact edge vanishing $f|_{E_2} \equiv 0$ (the only way a real 1D product $f^{\otimes n}$ avoids even-weight sign flips on $E_2^n$) over **all `17`** triples ($w \in \Delta(\mathcal{T}_{17})$) is **strictly infeasible**, certified zero-solver-trust by an explicit Farkas vector $y \in [-1,1]^8$ with $\min_{1 \le j \le 17} (C_e^\top y)_j = \mathbf{+0.076064 > 0}$.
> 3. *Exact `+1/2` edge-nonpositive penalty:* Enforcing $f|_{E_2} \le 0$ over all `17` triples ($w \in \Delta(\mathcal{T}_{17})$) inflates the exact primal-dual ZST independent-pair floor from `+0.079417` all the way to **exact $+1/2$**:
>    $$\min_{\substack{w \in \Delta(\mathcal{T}_{17}) \\ f|_{E_2} \le 0}} \max_{(a,b) \in I_2} f(a,b) \;=\; \mathbf{+\frac{1}{2}} \;=\; +0.500000 \qquad (\text{ZST dual } \lambda \ge 0, \mu \in \Delta(I_2),\; \mathrm{gap} < 10^{-12}).$$
> Consequently, `G75(a)`'s $C_7$-specific edge negativity can only act inside a **non-factorized global $n$-dimensional / Branch-3 heavy-edge** functional (not a coordinate-product `W31.2(a)` Poisson kernel).
>
> **(c) Nonzero Dual-Edge Poisson Check & Oracle `W23-P1` (`#399`) Within-Shell vs Cross-Shell Quartic Bifurcation:**
> - On a nonzero dual-edge linear code $W_{\mathrm{de}} \subset \mathbb{F}_7^5$ (`|W_de cap {0,+-1}^5 \ {0}| = 2`), the full `W31.2(a)` 3-point Poisson identity holds to machine precision: `1 + #tri(10) + 3*2 = 17 == 17.000000` (`err = 2.8e-13`, confirming `#396`'s stress check).
> - Integrating Oracle `W23-P1` (`#399`, `n = 5..12`) across `EF(5,2), EF(7,3), EF(8,4), EF(10,4)_nb, EF(12,5)_nb` vs `Rand(n, r)` reveals a sharp structural bifurcation between cross-shell and within-shell moments:
>
> | Linear Code (`W23-P1`, `#399`) | `A / Rand` | `#tri/A` vs `Rand` | `Nm^2/A^3` vs `Rand` | **`E_4/A^2` vs `Rand`** | **`Q_{AB}/A^2` vs `Rand`** |
> | :--- | :---: | :---: | :---: | :---: | :---: |
> | `EF(5,2)` / `EF(7,3)` / `EF(8,4)` | `0.73x–0.88x` | `0.48x–0.77x` | `0.40x–0.69x` | `0.78x–0.92x` | `0.70x–0.85x` |
> | **`EF(10,4)_nb`** (`n = 10, r = 4`) | **`0.78x`** | **`0.61x`** | **`0.54x`** | **`1.45x` (FLIP > 1!)** | **`1.11x` (FLIP > 1!)** |
> | **`EF(12,5)_nb`** (`n = 12, r = 5`) | **`0.76x`** | **`0.55x`** | **`0.49x`** | **`1.20x` (FLIP > 1!)** | `0.94x` |
>
> Thus **cross-shell** Galois/Fano invariants (`A`, `#tri`, `Nm^2`) remain strongly suppressed in edge-free codes through $n = 12$, whereas **within-shell** quartic additive energy $E_4/A^2$ flips strictly **above** random codes at $n = 10, 12$ — proving that edge-free dual codes repel *cross-shell* triples while clustering *within-shell* additive quadruples!

---

## 3. `Thm W31.5(a)–(c)` — Complete 3-Tensor Closure (`W31.3` $\times$ `W2-12` $\times$ `S76` $\times$ `W23-P2`/`W23-W2-1`), Twin Active-Box $L^2$ Seal, & Exact Rank-2 Signed-Primal Conservation Law (`W30.1(a)` $\times$ `S77(c)`)

### 3.1 `Thm W31.5(a)` — Complete Permanent Closure of All `G3`-Closed 3-Tensor Fitting Functionals (`#406(a)`)
Fusing Wild `Thm W31.3`, Wild2 `Thm W2-12(a)–(c)`, Spectrum `Thm S76(a)–(c)`, Red-Team `#396`, and corrected Oracle `W23-P2` (`#401`) & `W23-W2-1` (`#403`), the complete 5-level 3-tensor support hierarchy and functional barrier table on $C_5$ / $C_7$ is permanently closed:

| 3-Tensor Support | Free Entries ($C_5$ / $C_7$) | Exact `G3` ($\boxtimes$-Closure)? | Sharp Floor on $C_7$ (`G1` on $C_5$) | Closing Mechanism |
| :--- | :---: | :---: | :--- | :--- |
| Strict clique $\mathcal{K}_3(G^\circ)$ | `30` / `42` | **YES** ($\forall n$) | $F_\theta \ge 5$ (`7.000` on $K_L^{\otimes 2}$, `#401`) | `W2-12(c)` ($\ge 3.5$), `S76(a)` ($\ge n-2$) |
| Fixed tree $\mathcal{T}_3(G)$ (`i~j~k`) | `40` / `56` | **YES** ($\forall n$) | $F_{1/3} = 175^{1/3} = \mathbf{5.593445}$ (`3.556893` on $C_5$, `#401`) | Exact $(p-2, p, p-2)$ flattening ranks (`W31.5(a2)`) |
| Maximal $\mathcal{E}_{12}^+(G)$ | `60` / `112` | **YES** ($\forall n$) | $\zeta^\theta \ge F_\theta \ge \widetilde{\mathrm{rk}}_G \ge \widetilde{\mathrm{sr}} \ge \widetilde{\mathrm{gr}} \ge \mathbf{3.5}$ (`2.5` on $C_5$) | `W2-12(c)` zero-computer peeling + `W23-W2-1` (`#403`, `0` violations) |
| Symmetrized $\mathcal{T}_3^{\mathrm{sym}}(G)$ | `60` / `84` | **NO** (fails $n=3$, `#396`) | Violates `G3` via `{(0,2,1),(1,0,2),(2,1,0)}` | Refuted `W31.5(a1)` |
| Weak $\mathcal{W}_3(G)$ | `90` / `210` | **NO** (fails $n=2$, `W31.3`) | Violates `G3` via `{(0,0),(1,3),(3,1)}` (`C_7^2`) | Refuted `W31.3` |

**Independent Verification of Spectrum `Thm S76(b)–(c)` (`verify_gen23_wild_phase_d.py` Part 3(a3)):** On `10/10` random complex $T \in \mathcal{E}_{12}^+(C_7)$, the three extracted $7\times 7$ flattening submatrices $D^{(1)}_{u,v} = T_{u,v,v}$, $D^{(2)}_{v,u} = T_{u,v,u}$, $D^{(3)}_{w,u} = T_{u,u,w}$ belong to $\mathcal{F}(C_7)$ (unit diagonal, zero on non-edges) and obey exact singular-value interlacing $\sigma_m(T_{(j)}) \ge \sigma_m(D^{(j)})$, forcing **every** flattening Schatten-$p$ bound $\Psi_{p,\theta}(C_7) \ge \psi_p(C_7) \ge 3.874341 > \vartheta(C_7)$ (`min Psi_{1,1/3} = 37.3306`); simultaneously $\langle T, \langle 7 \rangle \rangle \equiv 7$ forces **every** dual operator-space / Haagerup / multilinear `cb` crossnorm with $\|\langle 7 \rangle\|_* \le 1$ to obey $\|T\| \ge 7$. **All single-copy 3-tensor Haemers fitting functionals are now permanently sealed.**

### 3.2 `Thm W31.5(b)` — Twin Unweighted Active-Box $L^2$ Seal (`W31.2(b)` $\times$ `W2-14(a)`)
Both the linear (`W31.2(b)`) and nonlinear (`W2-14(a)`) unweighted active-box $L^2$ ceilings sit strictly beneath the minimal-weight Active-Mode Conservation threshold $\ell_3^{-1} = 1 + 2\cos(\pi/7)$:
$$\underbrace{\frac{5}{\vartheta_7} = 1.507083}_{\text{linear } \mathrm{Rand}\text{-}W_r\text{ rate}} \;<\; \underbrace{\frac{7}{\vartheta_7} = 2.109916}_{\text{nonlinear active-mean cap (W2-14(a))}} \;<\; \underbrace{\frac{1}{\ell_3} = 2.801938}_{\text{Active-Mode Conservation threshold (W31.2(b))}},$$
proving that neither linear edge-free codes nor general independent sets trigger an $L^2$ active-mode rate collision without higher-order (cubic/quartic or non-uniformly weighted) structure.

### 3.3 `Thm W31.5(c)` — Exact Rank-2 Signed-Primal Reformulation & $P_L$-Leakage Conservation Law (`W30.1(a)` $\times$ `S77(c)`, `#406(c)`)
> **Theorem W31.5(c) (Exact Rank-2 Signed-Primal Mechanism & All-$m$ Axis-Aligned Snap Propagation).**
> Let $G$ be any vertex-transitive Cayley graph on $N$ vertices with $\vartheta(G) = \vartheta'(G) = \vartheta$ ($\mu := \vartheta/N$), optimal Lovász dual $P_L$ ($P_L(0) = \vartheta$, $P_L|_E > 0$, $P_L|_{\overline{E}} \equiv 0$, $\sum_G P_L = N$), and any 1-copy primal $y_0 \in \mathcal{F}_{\mathrm{Lov}}(G)$ ($u := y_0 - \mu\mathbf{1}$). Substituting $z(g) := 2v(g) - \mu$ into Spectrum's `Thm S77(c)` rank-2 ansatz $Y_2(g_1, g_2) = \mu^2 + u(g_1)v(g_2) + v(g_1)u(g_2)$ yields:
> 1. **Signed-Primal Reformulation:**
>    $$Y_2(g_1, g_2) \;=\; \frac{1}{2}\bigl(y_0(g_1)z(g_2) + z(g_1)y_0(g_2)\bigr) + \frac{\mu}{2}\bigl(y_0(g_1) - z(g_1) + y_0(g_2) - z(g_2)\bigr),$$
>    where $z(0) = 1$, $z|_E \equiv 0$, $\widehat{z}(\chi) \ge 0$ ($\chi \neq 0$), $\widehat{z}(0) \ge -\vartheta$, **without requiring $z \ge 0$ on non-edges**. Setting $z = y_0$ recovers Gen 22 `Thm W30.1(a)`'s pure product primal $Y_2 = y_0 \otimes y_0$ (zero leakage); allowing $z(r) < 0$ is **necessary and sufficient** to push $Y_2(r, 0) < y_0(r)$!
> 2. **Exact 2-Line $P_L$-Leakage Conservation Law:** Because $\sum_G P_L u = \vartheta(1-\mu) - (N-\vartheta)\mu = 0$ and $\sum_G P_L v = \vartheta\frac{1+\mu}{2} + (N-\vartheta)\frac{\mu}{2} = \vartheta$, **every** rank-2 primal obeys for **every** non-edge $r \in \overline{E}(G)$:
>    $$\frac{1}{\vartheta}\sum_{g_2 \in G} P_L(g_2)\,Y_2(r, g_2) \;\equiv\; y_0(r) \quad\Longrightarrow\quad \underbrace{\frac{1}{\vartheta}\sum_{e \in E(G)} P_L(e)\,Y_2(r, e)}_{\text{mixed }(r,e)\text{ leakage}} \;=\; y_0(r) - Y_2(r, 0) \;=\; \frac{1 - \mu}{2}\bigl(y_0(r) - z(r)\bigr).$$
> 3. **Exact Snap Criterion & All-$m$ Propagation:** Exact 100% axis-aligned snap ($Y_2(r, 0) = 0$) occurs **iff** $z(r) = -\frac{1+\mu}{1-\mu}\,y_0(r)$ with $Y_2 \ge 0$ globally. Whenever $Y_2(r, 0) = 0$ holds at $m = 2$, taking $Y_m := Y_2 \otimes y_0^{\otimes (m-2)} \in \mathcal{F}_{\mathrm{Lov}}(G^{\boxtimes m})$ propagates **exact 100% axis-aligned snap ($Y_m(r, 0, \dots, 0) = 0$) to ALL $m \ge 2$ copies**!

**Standalone Zero-Cost Calibration (`verify_gen23_wild_phase_d.py` Part 3(c1)–(c3), `max P_L-err = 1.7e-16`):**

| Graph Square $G^{\boxtimes 2}$ | Orbit $r$ | 1-Copy $y_0(r)$ | Rank-2 $\min Y_2(r,0)$ | Optimal Signed $z(r)$ | Exact Meaning |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **$C_5^{\boxtimes 2}$ (`G1`)** | `r = 2` | `0.618034` ($\phi^{-1}$) | **`0.000000`** (`SNAP!`) | **`-1.618034`** ($-\phi$) | Algebraically replicates Shannon's `{(t, 2t)}` mixed `(e, r)` IS! |
| **$C_7^{\boxtimes 2}$** | `r = 3` (dist 3) | `0.356896` ($\ell_3$) | **`0.000000`** (`SNAP!`) | **`-1.000000`** ($-1$) | Closed-form identity $-\frac{1+\mu_1}{1-\mu_1}\ell_3 \equiv -1$ $\implies$ exact snap! |
| **$C_7^{\boxtimes 2}$** | `r = 2` (dist 2) | `0.801938` | `0.286208` (`-64.3%`) | `-1.158834` | Partial mixed-edge leakage |
| **$G_3^{\boxtimes 2} = C_7^3[\mathbf{1}^\perp]^{\boxtimes 2}$** | **`r_4 = (1,1,5)`** | `0.826733` | **`0.370462`** | `-0.495239` | **Exact 6-digit match to Spectrum `S77(c)` dual `0.370462`!** |
| **$G_3^{\boxtimes 2}$** | `r = 2, 5, 6` | `0.039–0.195` | **`0.000000`** (`SNAP!`) | `-0.073 .. -0.369` | Exact snap on 3 orbits; only `r_4` survives (`Thm S75(a)`)! |

**Conceptual Takeaway:** Spectrum's `Thm S77(c)` rank-2 leakage is literally the **SDP shadow of Shannon's $C_5^{\boxtimes 2}$ `{(t, 2t)}` construction**: a non-Schrijver signed primal $z$ ($z(r) < 0$) drains axis-aligned mass $(r, 0)$ into mixed edge-nonedge pairs $(r, e)$ — proving why `W30.1(a)`'s pure product $y_0 \otimes y_0$ is strictly dominated at $m \ge 2$ and why any `Las_2^+` multi-copy survival MUST block mixed `(r, e)` pairs!

---

## 4. Gen 24 Tier-1 Pivot (Wild Track)
With Cluster 1 (`G3`-closed 3-tensor Haemers functionals + Directed Sperner + ALL-$\alpha$ Rényi channels + ALL linear non-Shannon inequalities) and coordinate-factorized 1D tri-shell filters (`W31.4(a)–(b)`) permanently sealed, Gen 24 Wild pivots cleanly to two genuinely unclosed Tier-1 mechanisms:
1. **Non-Factorized / Multi-Copy Linear Rate Attack on $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:** Exploit `W23-P1`'s **within-shell quartic flip** ($E_4/A^2 = 1.20\text{x}–1.45\text{x} > \mathrm{Rand}$) combined with cross-shell suppression (`#tri/A = 0.48x–0.77x`) to attack $R_{\mathrm{sat}}^* < 0.383701$ (or test whether within-shell clustering forces non-trivial Branch-3 / short-subcode dual structure).
2. **Higher-Order / Non-Fitting $\boxtimes$-Submultiplicative Obstructions Beyond 3-Tensors:** Probe whether **asymptotic spectrum points not arising from 3-tensor Haemers fitting** (e.g., fractional/quantum-assisted graph parameters on **non-abelian / higher-order $k \ge 4$ clique-tensor** or **polynomial-method / slice-rank over $\mathbb{F}_7$ with multi-copy block coupling**) escape `W2-12(c)`'s fiber-peeling collapse (`3.5`) while staying strictly $\boxtimes$-submultiplicative (`G1`/`G2`/`G3`).
