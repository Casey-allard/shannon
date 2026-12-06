# Stage 1 Opening Position Paper — E5: Multi-Letter `H_705`+ Catalysis & Constructive Prime-`d >= 7` Non-Lattice Codes Beyond `3.2588400662`

**Theorist:** E5 (Algebraic Coding Theory, Finite-Ring Arithmetic & Bit-Sliced Combinatorial Architecture)  
**Target Door:** **Door `LB`** (Certified independent realization in $C_7^{\boxtimes d}$ exceeding Wave 26: $c_* := 3.258840066218353$, `ShannonC7/Wave26Lower.lean`)  
**Ground Truth Corridor:** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} < 3.317667207395$; complement $2.036699207167477 \le \Theta(C_7^c) \le 1+\sec(\pi/7) \approx 2.109916264$; $\Theta(C_7 \boxtimes C_7^c) = 7$.

---

## 1. Direct-Hit Relevance Gate & Quantitative Size Thresholds

**One-Sentence Direct-Hit Gate:** Every integer $M_d \ge \lceil c_*^d \rceil$ for an explicitly verified independent set in $C_7^{\boxtimes d}$ (or a finite `Realisation` whose `Subst`/`Code` tower lifts above $c_*$) immediately raises the certified Fekete lower bound $M_d^{1/d} \le \Theta(C_7)$ strictly past `Wave26Lower.lean` (`3.258840066218353`).

### Exact Arithmetic Thresholds Needed to Beat `Wave26` ($c_* = 3.258840066218353$)
Using $c_*^2 = 10.620038577$, $c_*^3 = 34.60900721$, $c_*^5 = 367.548992$, and $\vartheta(C_7)^d$ (`3.3176672074^d`) as ceiling:

| Dimension $d$ | Current Record $\alpha_{\mathrm{cert}}(C_7^d)$ | Exact $c_*^d$ | Minimum Beat Target $\lceil c_*^d \rceil$ | Lovász Ceiling $\vartheta(C_7)^d$ | Prompt Example / `367^{d/5}` Base Anchor |
|---:|---:|---:|---:|---:|---|
| **6** (`2·3`) | `1,109` (`Pow6Lower.lean`) | `1,197.7834` | **`1,198`** | `1,333.51` | `367^{6/5} = 1,195.64` |
| **7** (prime) | `3,686` (`M2`) | `3,903.3845` | **`3,904`** | `4,424.15` | Prompt `3,905` gives `3.25903`; **`3,896`** beats `367^{7/5}=3,895.23` as `hetGao` inner core |
| **8** (`2^3`) | `12,127` (`12,119` Lean) | `12,720.5058` | **`12,721`** | `14,677.86` | `367^{8/5} = 12,690.12` |
| **10** (`2·5`) | `134,753` (`Pow20Lower.lean`) | `135,092.261` | **`135,093`** | `161,557.90` | `m=63` `H_705` `q=2` CP-SAT ceiling `ub = 135,080 < 135,093` |
| **11** (prime) | — | `440,244.076` | **`440,245`** | `535,995.3` | Prompt `445,812` gives `3.26256`; `367^{11/5} = 438,798.5` |
| **13** (prime) | — | `4,675,409.07` | **`4,675,410`** | `5,899,655` | Prompt `4,734,043` gives `3.26196`; `367^{13/5} = 4,657,264.8` |

*(Precision note: `3,904`, `440,245`, and `4,675,410` already strictly exceed $c_*^d$; the prompt's `3,905`, `445,812`, `4,734,043` clear $c_*$ with additional margin.)*

---

## 2. Exact Diagnosis of the Two Stage 10 Empirical Mysteries (`M3` & `M2`)

### 2.1 Why Iterated `S3b` Decays Monotonically While `W26`'s One-Shot `R170_w26 -> C2_s3b` Gained `+0.00001328` (`M3`)

Inspecting the exact rule table `T3bList` (`ShannonC7/LayeredSubstLower.lean`, lines 551–561) and `w_hetGao` (lines 1021–1037) yields an **exact dynamical-systems theorem** explaining all 6 rows of `m3_ultrahigh_d_scaling.json`:

1. **Theorem (Catalytic Extinction Attractor of `S3b`):** Under the arity-$3$ substitution `S3b` on `Letter = {B, N, A, D, O, H, V}`:
   - Restricted to `{B, A, D}` ($N=H=V=O=0$), `S3b` acts diagonally as $B' = B^3$, $A' = A B^2$, $D' = D B^2$.
   - Across the complementary catalytic sector `{O, H, V, N}`:
     - $O' = 0$ identically in 1 step (`T3bList .O = []`).
     - $H' = H(3N^2 + V^2)$ and $V' = V(3N^2 + V^2)$ are **homogeneous degree $3$** in `{N, H, V}` (forced because `T3bList .B` places `H, V, A, D` in all three coordinates—specifically `VAB, HND, HDD, AHD, DVN`—blocking any $B^2 H$ or $B^2 V$ monomial via `sep(B,H)=sep(B,V)=true`).
     - $N'$ has **zero** $\{B, A, D\}$-only terms and **zero** $B^2 N$-type linear-$N$ terms (`T3bList .N` contains only 3 terms linear in $H, V$—`BVD, ADH, DDH`—and 7 terms quadratic/cubic in $\{N, H, V\}$).
   - Setting $\epsilon_N := N/B$ and $\epsilon_H := H/B$ (with $H=V$), iteration satisfies:
     $$\epsilon_H^{(k+1)} \sim 3\big(\epsilon_N^{(k)}\big)^2 \epsilon_H^{(k)}, \qquad \epsilon_N^{(k+1)} = O\big(\epsilon_H^{(k)} + (\epsilon_N^{(k)})^2\big),$$
     driving $\epsilon_N^{(k)} \to 0$ and $\epsilon_H^{(k)} \to 0$ **doubly exponentially** ($N$: $9.42\% \to 3.45\% \to 3.49\times 10^{-3} \to 4.46\times 10^{-5} \to 6.31\times 10^{-9} \to 1.47\times 10^{-16}$; $H=V$: $2.79\% \to 3.26\times 10^{-3} \to 4.62\times 10^{-5} \to 6.59\times 10^{-9} \to 1.54\times 10^{-16} \to 7.14\times 10^{-32}$).
2. **Exact Arithmetic of `W26` vs. `Iter S3b`:**
   - Inside `Wave26Lower.lean`, every linear `hetGao(..., baseR5)` chain (`R40_w26`, `R55_w26`, `R75_w26`) is governed by the lower-triangular `s2aProd(..., baseR5)` matrix whose `{N, A+D}` Perron eigenvalue is **$322 + 45 = 367$** (`3.2578659668^5`). Hence `R40_w26`, `R55_w26`, `R75_w26` retain huge macroscopic catalytic reserves ($N \approx 21.4\text{--}24.3\%$, $A+D \approx 21.9\text{--}25.9\%$, $O=H=V \approx 3.67\text{--}4.04\%$) while `B` remains slightly below $367^{d/5}$.
   - Applying `S3b` **once** (`R170_w26 = S3b(R40_w26, R75_w26, R55_w26)`) lifts `B_{170}` to $1.56709\times 10^{87} = 0.9919 \times 367^{34}$ while leaving $N=9.422\%$ and $H+V=5.589\%$.
   - Firing `C2_s3b` (`[(B,B), (N,V), (A,H), (D,V), (H,D), (V,N), (V,A)]`) **immediately** at $d=170 \to 340$ multiplies $B_{170}^2$ by $1 + \frac{2 p_N p_H + 2(p_A+p_D)p_H}{p_B^2} = 1.12524$, yielding `m340Card_w26` $= 1.12524 \times 0.9919^2 \times 367^{68} = \mathbf{1.10708 \times 367^{68}}$ ($\frac{\ln 1.10708}{340} = 2.9918\times 10^{-4}$ over $\ln(367^{1/5})$, i.e., `3.258840066218353`).
   - By contrast, applying `S3b` **again** (`lvl=1`, $d=170 \to 510$) boosts $B_{510}$ by $1.1837 \cdot B_{170}^3 = 1.1552 \times 367^{102}$, which **loses per dimension** because $\frac{\ln 1.1837}{510} = 3.307\times 10^{-4} < \frac{\ln 1.12524}{340} = 3.471\times 10^{-4}$ while extinguishing `H, V` to $0.326\%$ (`C2_s3b` at $d=1020$ recovers only $1.013$). Every subsequent `S3b` step dilutes the one-shot `R170` surplus by $3^{-k}$, converging monotonically down to the `{B, A, D}` limit `3.2588267895417995` (`-0.00001328` below `W26`).
3. **Blackboard Self-Correction on Existing Combinators (`K4a` & `hetGao` Self-Sustainment):**
   - **Why `K4a` (`C4aList`, $q=4$) cannot beat `C2_s3b` when $H=V$:** Exact word-by-word enumeration of all 49 words of `C4aList` (`LayeredSubstLower.lean`, lines 566–575) shows `1` word $B^4$, `6` words $B**B$, `6` words $*BB*$, and `36` zero-$B$ words each containing **exactly two** $\{H,V\}$ factors and two $\{N,A,D\}$ factors (`4 N^2, 4 A^2, 4 D^2, 8 NA, 8 ND, 8 AD` when $H=V$). Hence on $H=V$, `K4a` evaluates to $(B^2 + 2H(N+A+D))^2 \equiv (\mathrm{C2\_s3b})^2$ **identically**!
   - **Self-Sustainment Criterion for `hetGao`:** In `hetGao(R_L, R_R)` with $H=V$, $H'/B' \approx \frac{H_L N_R + N_L H_R}{B_L B_R + \dots}$. Thus **$N/B > 1/2$ is necessary and sufficient** to prevent exponential $H/B$ decay! (`baseR5` has $N/B = 0.897$, `R40_w26` has $0.567$, `R55_w26` has $0.514$—all self-sustaining! `R170_w26` has $N/B = 0.203 < 1/2$, which decays!)
   - **Exact Equivalence `hetGao(R170, R170.sigma).{B ∪ H} = C2_s3b(R170)`:** By `w_hetGao`, $B' + H' = B^2 + 2H(A+D) + 2HN = \mathrm{m340Card\_w26}$ while simultaneously keeping live `N', A', D', V'` ports at $d=340$!

### 2.2 Exact Arithmetic Origin of `M2`'s Mod-256 Crystal Fingerprints & `d=6` Fragility Jump

1. **Exact Proof of `xor_pop_sum_mod256 = 120, 228, 44, 164` (`M2`):** In `probe_m2_holonomy_and_blocking.py` (lines 255–260), $s_{\mathrm{pos}}(u) \in \{0,\dots,31\}$ packs the 5 coordinate positivity bits $\mathbf{1}_{\mathrm{bal}(u_j) > 0}$. Summing Hamming weights across all $M^2$ pairs ($M=367$) reduces bit-by-bit across coordinates $j=0..4$ with $p_j = \mathrm{pos\_pop}[j]$:
   $$\sum_{u,v \in I} \mathrm{popcount}\big(s_{\mathrm{pos}}(u) \oplus s_{\mathrm{pos}}(v)\big) = \sum_{j=0}^{4} 2 p_j (367 - p_j) \pmod{256}.$$
   Evaluating $2 p (367 - p) \bmod 256$ gives `40` ($p=156$), `148` ($p=157$), `96` ($p=159$), `28` ($p=161$):
   - `C7_d5_367` (`[157,156,157,157,157]`): $4\cdot 148 + 40 = 632 \equiv \mathbf{120} \pmod{256}$.
   - `X_tandon` (`[157,157,157,157,157]`): $5\cdot 148 = 740 \equiv \mathbf{228} \pmod{256}$.
   - `C367_B` (`[161,156,159,156,159]`): $28 + 2\cdot 40 + 2\cdot 96 = 300 \equiv \mathbf{44} \pmod{256}$.
   - `WIT_CAL5` (`[159,156,156,157,159]`): $2\cdot 96 + 2\cdot 40 + 148 = 420 \equiv \mathbf{164} \pmod{256}$.
   All four crystals exhibit balanced $\frac{3}{7}\cdot 367 \approx 157.3$ half-space occupancy and uniform $\{\pm 1, \pm 2, \pm 3\}$ shells (`~520` per nonzero shell), differing strictly by $\pm 1\dots\pm 4$ phason boundary shifts on $B_5(\phi)$.
2. **Why `d=6` (`1,109`) Jumps `10x` in `b_1` (`0.00532`) & Acquires `32` Axial `(2,2,3)` Triples:** By `Pow6Lower.lean` line 8, `best_d6_1109` is a **Wall-13 anisotropic 3-slab freeze (`3 × 367 + 8 = 1,109`)** placing three 5D `367`-crystals at $x_0 \in \{0, 2, 4\}$ plus 8 residual points. Across the $6 \cdot 7^5 = 100,842$ coordinate lines, the `32` 3-point axial lines of gap `(2,2,3)` satisfy $32 / 100,842 = \mathbf{0.0003173}$ (exact match to `M2` `line_fracs["3"]`!), while the empty/near-empty slabs $x_0 \in \{1, 3, 5, 6\}$ create single-hit domain walls jumping `b_1` `10x` from `0.00043..0.00091` ($d=5$) to `0.00532` ($d=6$).

---

## 3. Proposed Lower-Bound Architectures (Both Sub-Tracks)

### Sub-Track 1: Multi-Letter `H_705`+ Catalysis Beyond `S3b` / `C2_s3b`

We avoid the closed `H_705` `q=2,3` limits (`135,080 < 135,093`, `49,456,244 < 49,496,279`) and non-`H_705` 5D 2-port ceiling (`3.257911`, Wall 22) via three mechanisms:

#### Mechanism S1-A: `sep19` / `sep_m`-Lifted $q \in \{4, 5, 6\}$ Outer Codes on Pre-`S3b` `hetGao` Factors (`O`-Revival)
- **Key Observation:** In `Wave26Lower.lean`, `R40_w26`, `R75_w26`, `R55_w26` together have total letter-weight product:
  $$W_{40} W_{75} W_{55} = (7.1385\times 10^{20})(6.2907\times 10^{38})(3.4195\times 10^{28}) \approx \mathbf{10.37 \times 367^{34}},$$
  with **`O = H = V = 3.67%..4.04%`** (`11.0%..12.2%` combined) and **`A != D`** chirality ($A/D = 1.368$ in `R40_w26` vs $0.730$ in `R55_w26`). Passing through `S3b` destroys `O -> 0` and compresses through 7 letters, so `C2_s3b ∘ S3b` captures only **$1.030\%$** of $(W_{40} W_{75} W_{55})^2$ ($1.10708 \times 367^{68}$).
- **Construction:** By `hetGao_P_O_eq` (`LayeredSubstLower.lean` line 1039), the `.O, .H, .V` subsets of `R40_w26, R55_w26, R75_w26` are identical to those of `s2aProd` chains `R40_p, R55_p, R75_p`, so the `19`-letter (`HA, HB, HC, VA, VB, VC, X001..X202`, `Pow20Lower.lean`) and `32`-letter (`sep_het`, `Pow15to19Lower.lean`) refinements of `baseR5` lift cleanly to `R40_w26, R55_w26, R75_w26` while preserving `O` split into separation sub-ports. Solving a non-factorized $q=4, 5, 6$ weighted `Code` MIP/CP-SAT on `(R40, R75, R55, ...)` over `sep19`/`sep_m` (without factoring through `S3b`) needs $> 1.030\%$ of $\prod W$ (only a `+0.001%` relative gain over `1.10708 × 367^{68}` at $q=6, d=340$).

#### Mechanism S1-B: Two-Sided `hetGao` Self-Sustaining Amplifier ($N/B > 1/2$) + Asymmetric Terminal Extraction
- **Construction:** In `Wave26Lower.lean`, `J_d` upgrades stopped at $d=45$ (`J45_p_w26`), and `R40, R55` used `baseR5` / `R10A` as right factor `R_R`. Upgrade BOTH `J_d` (via `sep19` / `C_3`–`C_4` codes at $d \in \{50, 60, 75\}$) and `R_R` (using two-sided `hetGao(R_L, R_R)` where both factors have $N/B > 1/2$ so `H, V, O` do NOT exponentially decay!), pushing `B_d / 367^{d/5}` and `N, H, V` reserves higher prior to a single terminal `S3b -> C2_s3b` harvest (never iterating `S3b`).

#### Mechanism S1-C: Prime-$d_0 \in \{7, 11, 13\}$ Non-`H_705` Inner `Realisation` Feeding `hetGao -> S3b -> C2_s3b`
- Because the `Wave26` catalytic ladder adds $+0.0009741$ above its $367^{1/5} = 3.25786597$ inner base rate, **any** 7D 7-letter realization $R_7$ built from Sub-Track 2 with $B_7 + H_7 \ge \mathbf{3,896}$ (`3.25796^7`, 8 vertices easier than standalone `3,904`) and matched $(N, A, D, H, V, O)$ ports lifts above $3.2588400662$ under `hetGao + S3b + C2_s3b`.

---

### Sub-Track 2: Prime-Dimension ($d \in \{7, 11, 13\}$) Non-Lattice Algebraic Codes Native to Bit-Sliced `XOR + POPCOUNT mod Z/256Z`

#### Preliminary Blackboard Pruning of Naive Prime-$d$ Ideas (Self-Falsification)
Before proposing the surviving prime-$d$ architectures, we explicitly **kill** four tempting traps on the blackboard:
1. **Linear $\mathbb{F}_7$-subspaces & linear RS/Goppa codes:** Killed by `LinearPrimeCayley.lean` (`minrk_F >= 3.5^d`, `alpha_lin <= 343` at $d=7$, `<= 7^5 = 16,807` at $d=11$, `<= 7^6 = 117,649` at $d=13$).
2. **Coset unions of one linear subgroup $C_0 + S$ (`Q_d = C_7^d / C_0`):** For $d=7, \dim C_0 = 3$ (`|C_0|=343`, `2,401` cosets), $p_{\mathrm{safe}}(Q_7) \ge 1 - 2186/2400 = 0.0892$ gives random-graph clique number $\approx 6.4 < 12$ (`3,904 / 343 = 11.38`), and any $C_0 + S$ is a `Wall 5` translation quotient losing `3/7` phason relaxation. Similarly, switching between *distinct* 3D subspaces $C_1, C_2$ with $\dim(C_1+C_2) \ge 5$ covers $\ge 16,807$ differences ($\sim 45$ ternary conflict vectors), guaranteeing cross-coset collisions.
3. **Single-coset dual-orthogonal subspace $H^* x = 0$ at $d=7$ (`16,807` vertices):** Even for our exact dual-annihilating $2 \times 7$ matrix $H^*$ below (`|E_5^*| \approx 44.6`), the single-coset Hoffman bound is $\sim 3,770 < 3,904$ because $23.2\%$ occupancy inside one 5D subspace over-crowds vertices. Likewise, small-block product fibrations (`4+3 <= 3,738 < 3,904`, `5+2 <= 4,019` needing `97.1%`, `134,753 * 3 = 404,259 << 440,245` at $d=11$, `134,753 * 33 = 4.45M < 4.68M` at $d=13$) fail or saturate too high.
4. **Pure multiplicative subgroup $H_{4733} \le \mathbb{F}_{7^7}^\times$ (`7^7 - 1 = 6 * 29 * 4,733`):** Weil pseudo-randomness leaves $\approx \frac{1}{2} \cdot 4733 \cdot 2186 \cdot \frac{4733}{823542} \approx 29,730$ edges (avg degree $12.6$), capping $\alpha \lesssim 2,300 < 3,904$.

#### Architecture P2-A: **Galois–Legendre Chirped Non-Linear Variety (`GLC_d`) at Prime $d \in \{7, 11, 13\}$**
Identify $\mathbb{Z}_7^d \cong \mathbb{F}_{7^d}$ via a self-dual normal basis (guaranteed to exist since $7$ and $d \in \{7,11,13\}$ are odd; Frobenius $x \mapsto x^7$ acts as coordinate rotation). Note that $7$ is a **primitive root** modulo both $11$ ($\mathrm{ord}_{11}(7)=10$) and $13$ ($\mathrm{ord}_{13}(7)=12$), and $7^7+1 = 8 \times 113 \times 911$, $7^7-1 = 6 \times 29 \times 4733$, avoiding composite $d=6=2\cdot 3$ subfield splitting (`Wall 13`).

1. **Exact Dual-Annihilating Parity Operator $H^*$:** Construct $H^* \in \mathbb{F}_7^{r \times d}$ so that **every** nonzero vector $u \in \mathrm{row}(H^*) \setminus \{0\}$ contains **all three** residue classes $\{\pm 1, \pm 2, \pm 3\}$.
   - *Explicit $d=7, r=2$ Witness (verified across all 8 projective rays of $\mathbb{P}^1(\mathbb{F}_7)$):*
     $$H^* = \begin{pmatrix} 1 & 1 & 2 & 2 & 3 & 3 & 1 \\ 0 & 1 & 0 & 2 & 1 & 3 & 4 \end{pmatrix} \pmod 7.$$
     Every $y \in \mathbb{F}_7^2 \setminus \{0\}$ yields $H^{*T} y$ hitting $\{\pm 1\}, \{\pm 2\}, \{\pm 3\}$, forcing **exact annihilation of BOTH Lovász primal and dual spectra**:
     $$\widehat{X_{C_7}^{\otimes 7}}(H^{*T} y) = \widehat{Z_{C_7}^{\otimes 7}}(H^{*T} y) = 0 \quad \forall\, y \neq (0,0).$$
2. **Transverse Non-Linear Cubic Gauss–Legendre + Bilinear Coupling (Escaping Single-Coset Crowding & `Wall 2/5`):**
   Over $\mathbb{F}_7$, the cubing map $\chi_3(z) := z^3 \bmod 7 = \left(\frac{z}{7}\right) \in \{-1, 0, +1\}$ is **simultaneously** a balanced-ternary bit AND the exact Gauss-sum harmonic $\frac{2}{\sqrt{7}}(\sin\frac{2\pi z}{7} + \sin\frac{4\pi z}{7} - \sin\frac{6\pi z}{7})$, giving native anti-correlation on the Hoffman-negative $\pm 3$ band. Instead of $H^* x = 0$, define the **full-space transverse variety**:
   $$\mathcal{V}_d(c, \alpha, \beta) := \Big\{ x \in \mathbb{F}_{7^d} :\ H^* x \equiv \big(\phi_1(x), \dots, \phi_r(x)\big) \pmod 7 \Big\},$$
   where $\phi_m(x) = \sum_{j=0}^{d-1} c_{m,j} x_j^3 + \mathrm{Tr}(\alpha_m x^{1+7^m}) + \beta_m \pmod 7$.
   - Because $\phi$ is cubic/quadratic non-linear, $\mathcal{V}_d$ spreads across **all $7^r$ cosets** (e.g., at $d=7, r=2$: $16,807$ points spread at $\sim 343$/coset across 49 cosets; at $d=11, r=4$: $7^7 = 823,543$ points fitting in `720 KB` L2 cache; at $d=13, r=5$: $7^8 = 5,764,801$ points fitting in `5 MB` L2 cache!), breaking `LinearPrimeCayley.lean` ($\deg \ge 2,3$) and `Wall 5` (zero translation period).
3. **Native Bit-Sliced Hardware Mapping (RTX 4090 `10–14 TOPS`):**
   - **Conflict-Check Bit-Trick (`uint64_t` / `uint128`):** Encode each $x \in \mathbb{Z}_7^d$ as $\mathrm{pt}(x) \in \{0,1\}^{7d}$ (bit $7j + x_j = 1$) and $\mathrm{nbr}(y) \in \{0,1\}^{7d}$ (bits $7j + (y_j \pm 1 \bmod 7), 7j + y_j$). For $d=7$ ($7d=49 \le 64$ bits, single `uint64_t`) and $d=11,13$ ($7d = 77, 91 \le 128$ bits, two `uint64_t`s):
     $$x \sim_{C_7^{\boxtimes d}} y \iff \mathrm{popcount}\big(\mathrm{pt}(x)\ \&\ \mathrm{nbr}(y)\big) = d.$$
   - **Balanced-Ternary Harmonic Scoring:** Encode $\mathcal{V}_d$ via ternary `(pos_bits, neg_bits)` planes for $\chi_3(x_j)$ and $\pm 3$-chirp templates, running 64-way `XOR + POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$ (`__popcll((tp & mp) | (tn & mn)) - __popcll((tp & mn) | (tn & mp))`) to extract maximum conflict-free independent sets $I_d \subset \mathcal{V}_d$.

#### Architecture P2-B: **Discrete Multi-Generator Odd-Parity Pisot Quasicrystal (`MAQ_d`) Escaping $\mathcal{W}_{7,1}$ & `Wall 10/14`**
- **Escape from $\mathcal{W}_{7,1}$ (`Wall 22`):** In `Wall 22`, $\mathcal{W}_{7,1}$ collapsed because even-parity $\prod_{i=0}^6 \epsilon_i = +1$ gave $\lambda^7 - 1 \equiv (\lambda - 1)^7 \pmod 7$, forcing $\ker(\sum A^r) = \mathrm{im}(I - A)$ (7-point fixed line). Flipping to **odd sign parity** $\prod_{i=0}^{d-1} \epsilon_i = -1$ yields characteristic polynomial $\lambda^d + 1$: at $d=7$, $\lambda^7 + 1 \equiv (\lambda + 1)^7 \pmod 7 \implies \det(I - A) = 2 \not\equiv 0 \pmod 7$, eliminating the 7-point fixed line (`A^7 = -I`, order 14 with unique origin fixed point).
- **Escape from `Wall 10/14` (`1.91x sinc^2` Damping):** Replace continuous `floor(7z)` single-lattice quantization with a **purely discrete multi-generator cut** driven by two incommensurate Pisot-field weights ($\mathbb{Q}(\cos\pi/7)$) coupled directly to the discrete $\pm 3$ Plancherel kernel $\widehat{K_3}(\xi) = \prod_j (1 + 2\cos(2\pi \xi_j / 7))$ (negative on all odd-$n_3(\xi)$ modes) without `circ7m 2`'s `4/7` parity loss (`Wall 22`).

---

## 4. Wall 1–22 Compliance, `C_5 / C_7^c / C_7` Calibration & Stage 3 Kill-Switches

### Wall & Lean Audit Summary
- **Walls 1, 6, 7, 15, 19–21 (UB Cones/Moments):** Inapplicable to constructive `LB` witnesses; `H^*` satisfies exact Fourier orthogonality on primal/dual SDP cones without relying on conic relaxations.
- **Walls 2, 15 (`LinearPrimeCayley.lean`, `MinrankLower.lean`):** Escaped via non-linear degree-$2,3$ switching $\phi(x)$ (`GLC_d`) and multi-letter `sep19`/`hetGao` combinators.
- **Walls 5, 22 (`W_{7,1}`, `TCAP_6`, `KQC_{6,K}`, `Cl(0,6) (3+3)`, `Vec16`, Non-`H_705` 5D):** Escaped by avoiding translation-quotient cosets, keeping full $\mathbb{F}_7^d$ transversality (`GLC_d`), using odd-parity $\prod \epsilon_i = -1$, avoiding $\mathbb{Z}_{14}$ (`4/7` penalty), evaluating `Vec16` only on fixed parenthesized trees, and leaving 5D `H_705` / non-`H_705` 2-port cores for either `d >= 40` `sep19` pre-`S3b` combinations or prime-$d \ge 7$ bases.
- **Walls 10, 12, 13, 14, 16, 17, 18:** Escaped by targeting prime $d \in \{7, 11, 13\}$ (avoiding $d=6=2\cdot 3$), abandoning rank-1 Korobov & continuous `floor(7z)` (`sinc^2`), and never iterating `S3b` (`m=63` `q=2,3` on `baseR5` is closed).

### Sharp Falsifiable Kill-Switches & Diagnostic Benchmarks (`C_5`, `C_7^c`, `C_7`, `p^*`)
1. **$C_5$ & $C_7 \boxtimes C_7^c = 7$ Soundness Guard (`ContinuousTorusAndCatalytic.lean`):**
   - Applying `GLC_d` or `hetGao`/`sep19` extractors on $C_5^d$ must reproduce $\le 5^{d/2}$ ($d$ even) and $\le \alpha(C_5^d)$, and any claimed $C_7^d$ independent set must pass zero-float integer pairwise edge checking with $|I_d|^{1/d} \le 3.317667207395 \le 7 / \Theta(C_7^c)$.
2. **$C_7^c$ Non-Linearity Benchmark (`LinearPrimeCayley.lean` `c7_compl_linear_strict_gap`):**
   - Run `GLC_d` (`d = 5, 7`) on $C_7^c$ (`degBar = 2`, $\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3} = 1.91293 < 2.036699 \le \Theta(C_7^c)$, `alpha_lin((C_7^c)^5) <= 7`).
   - **Kill-Switch (`C_7^c`):** Prune `GLC_d` immediately if at $d=5$ on $C_7^c$ it fails to break $\alpha_{\mathrm{lin}} = 7$ and recover $\ge 32$ (vs `ComplementLower.lean`'s `35`), proving the cubic Legendre switching fails to escape linear bottlenecks.
3. **`p^*` Discrete Idempotence Check (`M1`):**
   - Neither Sub-Track 1 nor Sub-Track 2 rounds continuous `p^*` (`def/M` blowup `0.212 -> 0.521` in `M1`); `GLC_d` & `MAQ_d` live natively in `{0, 1}`. Check Plancherel energy concentration on odd-$n_3(\xi)$ modes vs `d_S_A_frac`.
4. **Stage 3 Primary Kill-Switches (`Door LB`):**
   - **Kill-Switch S1-A:** Prune pre-`S3b` `sep19` outer codes if CPU LP relaxation on `(R40_w26, R75_w26, R55_w26)` yields `< 1.031%` of $\prod W$ (or `<= 1.10708 × 367^{68}` at $q=6$).
   - **Kill-Switch S1-B:** Prune two-sided `hetGao` if upgraded `J_d` (`d <= 75`) + `R_R` fails to yield a terminal `S3b -> C2_s3b` rate $> 3.258840066218353$.
   - **Kill-Switch P2-A/B ($d=7$):** Prune `GLC_7` / `MAQ_7` if `|\mathcal{V}_7|` with zero-edge pruning stalls $\le 3,686$ (and fails `< 3,896` for `S1-C` catalytic lift) after CPU LP + `5e9` bit-sliced GPU moves.
   - **Kill-Switch P2-A/B ($d=11, 13$):** Prune `GLC_{11}/GLC_{13}` if `|\mathcal{V}_d|` yields expected edge density $> 2 \times$ random or GPU bit-sliced extraction plateaus below `440,245` ($d=11$) / `4,675,410` ($d=13$).

---

## 5. Cross-Disciplinary Hooks for Stage 2 Seminar (`E1–E4`)

- **To E1 (Zero-$T$ Pirogov–Sinai Contours):** Our exact `M2` diagnosis shows `d=6` (`1,109`) is a literal `3 × 367 + 8` domain-wall crystal with `32` `(2,2,3)` axial lines and `10x` `b1` boundary fragility (`0.00532`), while `Iter S3b` is an RG flow to the `{B, A, D}` zero-$T$ fixed point (`3.2588267895`). Can E1's contour expansion bound the maximum `b_1` surface energy / `N, H, V` boundary catalysis from above?
- **To E2 (Gauge Idempotence & Spectral Leakage):** Our matrix $H^*$ kills all nonzero $\widehat{Z_{C_7}^{\otimes 7}}(H^{*T} y)$ and $\widehat{X_{C_7}^{\otimes 7}}(H^{*T} y)$ modes simultaneously, and $\chi_3(z) = z^3 \bmod 7$ locks onto the $-\sin(6\pi z/7)$ band. Does E2's $\{0,1\}$ $(\sigma, S)$ idempotence leakage (`A`-cone spill `25%` in `M1`) forbid high-density `GLC_d` packings above `3.26^d`?
- **To E3 (Cubic Pisot Rauzy Tile $\mathcal{R}_7$):** Our exact mod-256 identity $\sum 2 p_j (367 - p_j) \pmod{256}$ explains all four `367`-crystal polymorphs as $\pm 1\dots\pm 4$ phason boundary fluctuations around `3/7` half-space occupancy on $B_5(\phi)$, and explains why discrete `GLC_d`/`MAQ_d` avoids `1.91x sinc^2` damping by ditching `floor(7z)`.
- **To E4 (`[GAP-UB2]` & Linear-vs-Nonlinear Contextuality):** E5's `C_7^c` non-linear diagnostic (`Theta_lin(C_7^c) = 7^{1/3} < 2.0367`) and `K4a = C2_s3b^2` collapse (`H=V`) show how non-linear switching beats linear/tensor-factorized bounds—directly paralleling `[GAP-UB2]`'s escape from linear-rank (`>= 3.5`) and conic (`= vartheta`) bounds.
