# `p1_ag_w3` — Valuation, Newton-Polytope, and Monomial-Degeneration Functors

**Pod:** `pod1_transplant` / **Subteam:** `algebraic_geometry`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Runtime:** `5.86s` via `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`

## 1. Summary Table (All 3 Species 2 Gates Checked)

Constants: $\sqrt{5} = 2.23606797749979$, $\vartheta(C_7) = 3.317667207394096$, $\vartheta(\overline{C_7}) = 2.109916264174742$.

| Functor | $\overline{K_2}$ | $\overline{K_3}$ | $\overline{K_4}$ | $K_2$ | $P_6$ | $C_5$ | $C_7$ | $\overline{C_7}$ | $C_5^{\boxtimes 2}$ | $C_7^{\boxtimes 2}$ | $C_7\boxtimes\overline{C_7}$ | Gates | Exact Kill / Collapse |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---|
| `rk_TS` (Bucket 28 UB) | 2 | 3 | **3** | 1 | 3 | 3 | 3 | 3 | 4 | 5 | 5 | FAIL | **Gate 1 validity:** $\overline{K_4}\le 3 < 4$ ($O(\log m)$) |
| `minrk_strict` ($=\bar\chi$) | 2 | 3 | 4 | 1 | 3 | 3 | **4** | 3 | 8 | $\le 16$ | $\le 12$ | FAIL | **Gate 3:** $C_7=4$ ($\bar\chi_f=3.5$, Bucket 1) |
| `minrk_tdet` (Gondran–Minoux) | 2 | 3 | 4 | 1 | 3 | 3 | **4** | 3 | $\le 8$ | $\le 16$ | $\le 12$ | FAIL | **Gate 3:** $C_7=4$ exact (unconditional) |
| `minrk_Kap` (Kapranov / valued $\mathbb{K}$) | 2 | 3 | 4 | 1 | 3 | 3 | **4** | 3 | $\ge 5$ | $\ge 13$ | $\ge 9$ | FAIL | **Gate 3:** $C_7=4$ ($\mathcal{H}_f^{\mathbb{K}}=3.5$, Buckets 2/16) |
| `F_MV` (`F23-C1`, BKK mixed vol) | 2 | 3 | 4 | 2 | 6 | 4 | **6** | 6 | **20** | **40** | **42** | FAIL | **Gate 1 submult** ($20>16,40>36,42>36$) & **Gate 3** ($C_7=6$) |
| `F_vol_root` ($(N!\operatorname{Vol}\operatorname{STAB})^{1/N}$) | **1.414** | **1.817** | **2.213** | 1 | 1.984 | 1.644 | 2.151 | 1.626 | — | — | — | FAIL | **Gate 1 validity:** $(m!)^{1/m}<m$ for all $m\ge 2$ |
| `F_MV_QSTAB` ($\bar\chi_f\chi_f$) | 2 | 3 | 4 | 2 | 6 | 6.25 | **8.167** | 8.167 | 39.06 | 66.69 | 66.69 | FAIL | **Gate 3:** $C_7=49/6=8.1667$ (Bucket 1) |
| $\operatorname{AT}(\overline{G})$ (`Newt(f_Gbar)`) | 2 | 3 | 4 | 1 | 3 | 3 | **4** | 3 | $\le 8$ | $\le 16$ | $\le 12$ | FAIL | **Gate 3:** $\operatorname{AT}(\overline{C_7})\ge\bar\chi(C_7)=4$ |
| Clique3 monomial-degen LB ($\mathbb{K}^*$) | 2 | 3 | 4 | 1 | 3 | 3 | **4** | 3 | 9 | 16 | 12 | FAIL | **Gate 3:** $\langle 4\rangle\le_{\mathrm{deg}} T_{C_7}^{(3)}$ for all nonzero coeffs (Bucket 14) |
| $P_3$ Lovász $T_{ijk}=M_{ij}M_{jk}$ ($F_{1/3}$ LB) | 2 | 3 | 4 | 1 | 3.638 | 3.014 | **4.369** | 2.846 | 9.087 | 19.09 | 12.44 | FAIL | **Gate 3:** $C_7$ LB $=4.3692$ (rk $\ge 4$; Bucket 2 orbit sup $5.5934$) |
| Krull dim $R/I(G)$ ($=\alpha$) | 2 | 3 | 4 | 1 | 3 | **2** | 3 | 2 | **5** | **10** | **7** | FAIL | **Gate 1 submult** & **Gate 2** ($C_5=2<\sqrt{5}$) |

Note on `C5_sq` clique cover: since $\omega(C_5^{\boxtimes 2})=4$, $\bar\chi(C_5^{\boxtimes 2})\ge\lceil 25/4\rceil=7$; exact MRV backtracking in `script.py` finds $\bar\chi(C_5^{\boxtimes 2})=8$.

## 2. What Is Proved vs. Numerical vs. Killed

### Proved (exact algebraic / combinatorial proofs verified in `script.py`)
1. **Asymptotic Bucket 28 kill (`rk_TS`, `rk_S`, complex phase hyperfield $\mathbb{P}$):** Any $m \le 2^{r-1}$ distinct sign vectors in $\{+1,-1\}^r$ with first coordinate $+1$ satisfy $U U^T \ni I_m$ (diagonal all $+1$, every off-diagonal multiset contains both $+1$ and $-1$). Hence $\operatorname{rk}_{\mathbb{TS}}(I_m) \le \lceil\log_2 m\rceil + 1$ for all $m \ge 2$ (`I_4` achieved symmetrically by the even-parity tetrahedron in $\{\pm 1\}^3$, pulling back along a 4-clique cover to $\operatorname{minrk}_{\mathbb{TS}}(C_7) \le 3$).
2. **Breaking Bucket 28 via strict valuation (`minrk_strict`):** Forbidding equal-valuation cancellation forces disjoint supports across non-edges, proving $\operatorname{minrk}_{\mathrm{strict}}(G) = \bar\chi(G)$ exactly ($\bar\chi(C_7)=4$, fractional limit $\bar\chi_f(C_7)=7/2$, Bucket 1).
3. **Breaking Bucket 28 via tropical determinant (`minrk_tdet`):** Every fitting matrix $M$ of $C_7$ (even asymmetric) has $\operatorname{rk}_{\mathrm{tdet}}(M) \ge 4$: if $M_{1,2}\ne 0$ and $M_{3,4}\ne 0$, the $4\times 4$ submatrix $M[[0,1,3,5],[0,2,4,5]]$ is lower triangular with nonzero diagonal; if $M_{1,2}=0$ (resp. $M_{3,4}=0$), the principal submatrix on $\{1,2,4,6\}$ (resp. $\{3,4,6,1\}$) is triangular with nonzero diagonal. Same proof yields $\operatorname{minrk}_{\mathrm{tdet}}(C_5)=3$, $\operatorname{minrk}_{\mathrm{tdet}}(\overline{K_m})=m$.
4. **Breaking Bucket 28 via Kapranov rank (`minrk_Kap`):** Over any valued field $\mathbb{K}$ ($\mathbb{C}\{\!\{t\}\!\}, \mathbb{Q}_p$), $\operatorname{rk}_{\mathbb{K}}(I_m)=m$, but $\operatorname{minrk}_{\mathbb{K}}(G)$ is a field Haemers rank, collapsing into Buckets 2 & 16 ($\mathcal{H}_f^{\mathbb{K}}(C_7)=7/2$).
5. **Bucket 24 relation-monoid idempotence:** All 15 valid 3-vertex patterns over $\{=, \sim, /\}$ are idempotent ($p^2 = p$) under strong-product composition, forcing every scalar multiplicative functor $\mathcal{R}_3 \to (\mathbb{C}, \cdot)$ into $\{0, 1\}$.
6. **Non-0-1 clique-3 monomial-degeneration invariance:** The `S30-3C.1` certificates $\langle 4\rangle \le_{\mathrm{deg}} T_{C_7}^{(3)}$, $\langle 3\rangle \le_{\mathrm{deg}} T_{C_5}^{(3)}$, $\langle 3\rangle \le_{\mathrm{deg}} T_{\overline{C_7}}^{(3)}$, and their tensor-product certificates ($\langle 9\rangle$ on $C_5^{\boxtimes 2}$, $\langle 16\rangle$ on $C_7^{\boxtimes 2}$, $\langle 12\rangle$ on $C_7\boxtimes\overline{C_7}$) hold for **all** nonzero complex/Puiseux coefficients on the clique support (verified numerically at $\varepsilon = 10^{-4}$ with random complex entries: `diag_max_err = 0.0`, `offdiag_max_err = 1.91e-4`).
7. **Exact distinction between clique-3 and $P_3$ supports:** The `S30-3C.1` exponents fail when extended directly to the larger $P_3$ support (`C_5`: 2 bad triples, `min_exp=-1`; `C_7`: 2 bad triples, `min_exp=-2`; `Cbar_7`: 1 bad triple, `min_exp=-1`).
8. **Initial-ideal triviality & clique-ring counts:** Edge ideal $I(G)$ is already monomial, so $\operatorname{in}_w(I(G)) = I(G)$ for every term order $w$. Multiplicity $\deg(R/I(\overline{K_m}))=1<m$ fails Gate 1 validity; Krull dimension equals $\alpha(G)$ (fails Gate 1 submultiplicativity & Gate 2); clique-ring dimension $|\mathcal{K}(G)|$ fails Gate 1 submultiplicativity ($C_5: 11$, $C_5^{\boxtimes 2}: 251 > 11^2 = 121$; also $I_{C_5}(1)=11$, $I_{C_5^{\boxtimes 2}}(1)=1411$).

### Numerical / Computer-Assisted Verification
- **Refutation of `F23-C1` (`F_MV(G) = N! * MV(STAB(G), STAB(Gbar), Delta_N^{N-2})`):** By BKK + Bézout on a generic affine 2-plane, $F_{\mathrm{MV}}(G) = \alpha(G)\omega(G)$ whenever no vertex belongs to all max independent sets and all max cliques (and top binary forms share no common root on $\mathbb{P}^1$, no root on $x_i = 0$). Verified numerically via generic 2-plane Sylvester resultant for all $N\le 7$ (`Kbar_2..4, K_2, P_6, C_5, C_7, Cbar_7`) and via direct `scipy.spatial.ConvexHull` Minkowski-sum polarization for all $N\le 4$ (`Kbar_2: 2.0`, `Kbar_3: 3.0000000000000044`, `Kbar_4: 4.00000000000054`, `K_2: 2.0`).
- **Exact `ConvexHull` normalized volumes $N!\operatorname{Vol}(\operatorname{STAB}(G))$:** `Kbar_2: 2`, `Kbar_3: 6`, `Kbar_4: 24`, `K_2: 1`, `C_5: 12`, `P_6: 61`, `C_7: 213`, `Cbar_7: 30` (within `1e-12`).
- **Signed non-0-1 $P_3$ Lovász tensor $T_{ijk}=M_{ij}M_{jk}$:** Flattening ranks on $C_7$ are `[5, 7, 5]` (forced $\ge 4$ by the Haemers diagonal slice) and single-point moment-polytope entropy LB is `F_{1/3} >= 4.369178` (Bucket 2 reports orbit supremum `5.5934`). Signed clique-3 sweep on $C_7$ (`T_{iii}=1, T_{i,i,i\pm 1}=c`) gives `F_{1/3} LB`: `c=-1.0 -> 6.857123`, `c=-0.5 -> 6.676827`, `c=0.5 -> 4.567714`, `c=1.0 -> 4.871223`.
- **$\overline{C_7}$ `minrk_tdet` check:** Found explicit $3\times 3$ LT witness `R=[0,2,1], C=[0,6,1]`, and checked via exhaustive single-edge deletion that every $\overline{C_7}-e$ retains a $3\times 3$ unique-matching submatrix (500 random symmetric edge-subset trials found no `rk_tdet <= 2` matrix).

### Killed
All 11 tested functors fail Species 2 Gate 1 or Gate 3. No valid Species 2 candidate emerged (`is_candidate: false`, `gate_passed: false`).
