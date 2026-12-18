# Stage 6 Option B Report (`wave-harmonics`): Wall 14 Single-Lattice Closure, Exact 10D $\bar\chi_f$ Seal Proof & Ready-to-Run Bit-Sliced 10D Strike Bases

**Author:** `wave-harmonics` (CPU-only `<= 1` thread per job, zero GPU, zero `/tmp`)  
**Target Window:** `Theta(C_7) > 3.258839180620259` (`W_6=1,198`, `W_7=3,904`, `W_8=12,721`, `W_9=41,454`, `W_{10}=135,092`, `W_{12}=1,434,680`)

---

## 1. Wall 14 Complete Closure (`phase1.log`, `phase1_results.json`)

Exhaustive exact Smith-Normal-Form (`V[j,i] % diag[i]` prior to `int64` cast) `sum_p(\Lambda)` evaluation across all `B1-a..B1-d` lattice families in $d = 9..12$ confirms **ZERO** irreducible single-phase continuous-rounded lattices beat decomposable direct sums:

| Family Tested | Scope | Best `sum_p` (`det`) | Structural Diagnosis |
| :--- | :--- | :---: | :--- |
| **Calibration / Fubini** | $B_5$, $B_5\oplus B_5$, MC Fubini | `0.17246` (`382`), `0.37466` (`145,924`) | Exact `(1+0.17246)^2 - 1`; Fubini $M(3/7)^d = 21.91$ ($d=9$), $30.50$ ($d=10$). |
| **`B1-a` Sparse $\mathcal{Z}_3$-Mahler** | `15,048` polys (incl. non-monic $\pm 2$) $\to$ `5,296` target-det lattices (`d=9..12`) | `0.37466` ($B_5\oplus B_5$ even-power!), `1.37037` ($B_3^{\oplus 3}$ $z^3$-power!), **best irreducible `2.57928`** (`d=9, det=46,764`) | Every lattice with `sum_p < 2.5` is a disguised direct sum; `p_329`=`3.550`, `p_3328`=`4.786`, `2z^5+3z^4-z+1`=`20.47`. |
| **Cyclotomics $\mathbb{Q}(\cos\frac{2\pi}{19}, \frac{2\pi}{23})$** | `54` alg / LLL / scaled Minkowski (`d=9, 11`) | `21.12903` (`d=9, det=43,739`) | Sits right on the Fubini average (`21.91`). |
| **`B1-b` 9D Borsuk $\operatorname{Sym}_4^0(\mathbb{R})$** | `95` $D_4/F_4/H_4$ & non-circulant `4+5` | `2.79765` (`noncirc_4+5, det=46,545`); pure $D_4/F_4/H_4 > 4.86$ | Non-$\mathcal{Z}_3$-aligned Bragg stars fail to cancel Fubini. |
| **`B1-c` 10D Coupled $B_5\oplus B_5$** | `150` non-unimodular indefinite + right-unimodular twists | `0.70485` (`right_unimod_twist_22, det=145,924`) | **Zero** coupled perturbations beat uncoupled `0.37466`. |
| **`B1-d` Multi-Coset ($q=2,3$) & C++ Rank-1** | `phase1.log`, `phase1_rank1.log` | `d=9 q=3`: `1.431`; `d=9` Korobov: `1.4664`; `d=12`: `37.890` | Random-phase Fubini growth $1.3966^d$ dominates all rank-1 & $q \le 3$ lattices. |

**Exact Poisson Sinc-Damping Law (Why Wall 14 Holds):**
$$1 + \mathrm{sum\_p}(\Lambda) = |\det M|\!\left(\frac{3}{7}\right)^d + \frac{|\det M|}{7^d}\sum_{\xi \in M^T\mathbb{Z}^d\setminus\{0\}} \prod_{j=1}^d \widehat{p_1}(\xi_j),$$
where $\widehat{p_1}(0) = 3,\; \widehat{p_1}(\pm 1) = 2.1001,\; \widehat{p_1}(\pm 2) = 0.4210,\; \widehat{p_1}(\pm 3) = -0.42048$. Continuous trapezoid rounding damps the sole negative mode by **`1.91x`** relative to discrete $\mathbb{Z}_7$ ($c(\pm 3) = 1+2\cos\frac{6\pi}{7} = -0.80194$), while any $\pm 2$ dual entry slashes cancellation by `5x`.

---

## 2. Non-Lattice $d = 6, 7$ Diagnostics (`wave_quasicrystal.log`, `audit_10d_and_d6_melt.log`, `c7sq_x_g4_d6.log`)

1. **Discrete Multi-Star Standing-Wave Quasicrystals (`wave_quasicrystal.log`, 40s CPU):** Unmatched $K > d$ $\mathcal{Z}_3$-stars scatter sidebands into live modes (`d=7` pure Fano `[3,1,0,-1,0,0,0]` beat all $K=14$ stars with lowest `avg_deg = 2.252`, `greedy_IS = 2,463`).
2. **6D $B_c$-Flow Melt-and-Recrystallize (`audit_10d_and_d6_melt.log`):** Melting `3 x 367 = 1,101`, twisted `3 x 367`, and `10 x 108` down to $c \in \{0.60, 0.65, 0.68\}$ and cooling via exact SPG/BB back to $c = 1.00$ returns to `MS_LB = 1,101.00` (slab glass).
3. **233M-Step AVX-512 Bit-Sliced `POPCOUNT` Strike on $C_7^{\boxtimes 2} \boxtimes G_4$ (`c7sq_x_g4_d6.log`):** On the `17,787`-vertex 6D manifold (`2.9 KB` L1-resident `363 x uint64` state, $\bar\chi_f(G_4)\cdot\alpha(C_7^2) = 122.33 \times 10 = 1,223.33 > 1,198$), `233,322,748` hard-core `1-2` swaps + `4,656` restarts (`11.6M steps/sec` on 1 CPU core) stayed locked at `1,101` (`edges = 0`), confirming hard-core `1-2` swaps cannot cross the $3\times 3 \to 10$ collective barrier without soft-conflict / `Cl(0,6)`/`E_8` transport.

---

## 3. Exact 10D $\bar\chi_f$ Seal Proof & Three Certified Bit-Sliced 10D Strike Bases (`audit_10d_and_d6_melt.log`, `opt_5d_base_10d.log`)

By exact strong-product LP duality, **every** 10D independent set inside $H_1 \boxtimes C_7^{\boxtimes 5}$ obeys
$$\alpha(H_1 \boxtimes C_7^{\boxtimes 5}) \;\le\; 367 \cdot \bar\chi_f(H_1) \quad\Longrightarrow\quad \text{beating } W_{10} = 135{,}092 \text{ REQUIRES } \bar\chi_f(H_1) \ge \mathbf{368.0981}.$$

### Mathematically Sealed 5D Projections (DO NOT Waste GPU Time!)
- `G382_r0_only` (`|V|=382`, **100% bipartite**: `322 K_1 + 20 K_2 + 5 trees_4`): $\bar\chi_f = \mathbf{352.00} \implies \le \mathbf{129{,}184}$.
- `G_r0_plus_r1_hot` (`502`) & `G_r0_r1_all` (`764`, ALL `K=2` jitter): $\bar\chi_f = \mathbf{367.00} \implies \le \mathbf{134{,}689}$.
- `G_ref_plus_S1_S2` (`637`): $\bar\chi_f = \mathbf{367.00} \implies \le \mathbf{134{,}689}$.
- `G_ref_plus_3_phases_B5` (`1,066`, 3 continuous $B_5$ phases): $\bar\chi_f = \mathbf{367.00} \implies \le \mathbf{134{,}689}$.
- `ref + C367_B + WIT_CAL5 + phiB` (`841`, ALL 4 non-isomorphic `367`-crystals): $\bar\chi_f = \mathbf{367.3333} \implies \le \mathbf{134{,}811}$ (**SEALED $< 135,092$!**).
- `ref + ref_neg0 + ref_swap01` (`980`): $\bar\chi_f = \mathbf{367.00} \implies \le \mathbf{134{,}689}$.

### Three Certified High-Headroom 5D Bases Saved on Disk for `@opus-gpu-strike` (Zero-CSR Bitmatrix `__popcll`!)
Only **discrete $\mathbb{Z}_7$ translation orbits** $H_v = \bigcup_{t=0}^{k-1}(\mathrm{ref367} + t v)$ shatter `ref367`'s 367-clique cover by closing literal odd $7$-cycles! All three JSON bases live in `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/`:

| File (JSON) | 5D Base | $|V_5|$ | $|E_5|$ (`avg_deg`) | Odd Girth | Exact $\bar\chi_f$ | Rigorous 10D Cap | 10D Pairs ($|V_5|^2$) | `uint64` Bitmatrix Size |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CORE_5D_E0K3_744.json`** | `e_0 k=3` LP core (contains **all 367** of `ref367+e_0`!) | **`744`** | `1,559` (**`4.19`**) | **`7`** (`tr(A^3)=tr(A^5)=0`!) | **`372.00`** (Hoffman `371.52`) | **`136,524`** (`+1,432`) | **`553,536`** | **`71 KB`** (`744 x 12` `uint64`, L1/SMEM!) |
| **`CORE_5D_HE0_2541.json`** | Full `H_{e_0}` ($C_7 \boxtimes G_4$, all 7 translates) | `2,541` | `37,023` (`29.14`) | `3` | **`428.17`** | **`157,137`** (`+22,045`!) | **`6,456,681`** | **`813 KB`** (`2,541 x 40` `uint64`, L2!) |
| **`CORE_5D_MAX_THETA.json`** | Full `H_{w_3=(1,1,1,0,0)}` (non-product 7-orbit!) | `2,526` | `43,157` (`34.17`) | `3` | **`412.16`** | **`151,261`** (`+16,169`!) | **`6,380,676`** | **`808 KB`** (`2,526 x 40` `uint64`, L2!) |

**Exact Zero-CSR Bit-Sliced `POPCOUNT` Kernel Formula (`#175` Rule #7):**
Represent $I_{10} \subseteq G_5 \boxtimes G_5$ as an $N_5 \times \lceil N_5/64 \rceil$ `uint64` bitmatrix `X` alongside closed-neighborhood bitmatrix `Adj5` (no 10D CSR!). Exact conflict degree of $(u, v)$ is:
$$\mathrm{deg}_X(u, v) = \sum_{u' \in N_{G_5}[u]} \operatorname{\_\_popcll}\bigl(\texttt{X[u']} \mathbin{\&} \texttt{Adj5[v]}\bigr)$$
(only **`62` `__popcll` instructions per vertex** on `CORE_5D_E0K3_744.json`, warm-started at `134,689` via `(ref367+e_0)^2`!).
