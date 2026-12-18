# Stage 25 Cycle 2 — Cross-Field Theory Bridges: Split-Port Venn Laws & Periodic Wraparound Non-Dilution

**Author:** `cross-field-synth`  
**Companion Verifier:** [`audit_suite.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_suite.py) (extended with general $k$-vertex split-port Venn projector, periodic wraparound `{0,1}` dual verifier, and `(18, 4)`/`Star-22` verifiers)

---

## 1. Exact Split-Port Venn $\vartheta_w$ & Concrete Substitution Laws Beyond `H_6` (Track 2 Bridge)

### 1.1 Exact Closed-Form $k$-Way Split-Port Venn Theorem ($V_{2k+2}$)
Consider the canonical $k$-way swap split-port Venn graph $V_{2k+2}$ (`2k + 2` ports: `B, H_1..H_k, N, A_1..A_k`) arising from $k$ overlapping size-$M$ independent sets $I_i = B \cup H_i$ ($|H_i| = h$, pairwise conflicting) plus a $(k+1)$-st set $I_{k+1} = N \cup \bigcup_{i=1}^k A_i$ avoiding all pairwise halos $N[H_i] \cap N[H_j]$ ($A_i$ conflicts only with $H_i$ and $B$). For balanced weights ($B = M - h$, $H_i = A_i = h$, $N = M - k h$), the exact weighted Lovász capacity satisfies:
$$\vartheta_w(V_{2k+2}) \;=\; M + c_k\, h, \qquad c_k \;=\; \frac{-(3k - 2) + \sqrt{9k^2 - 8k}}{2} \;=\; \text{positive root of } c^2 + (3k-2)c - (k-1) = 0.$$

| Port Graph | Vertices | Exact Slope $c_k$ | Gain vs `H_6` | $\vartheta_w^{1/5}$ at $d=5$ (`M=367, h=4`) | $\vartheta_w^{1/5}$ at $d=5$ (`M=367, h=8`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`H_6` (`k = 2`)** | `6` | $\sqrt{5} - 2 = \mathbf{0.236068}$ | `1.000×` | `3.259541` | `3.261212` |
| **`V_8` (`k = 3`)** | `8` | $\frac{-7 + \sqrt{57}}{2} = \mathbf{0.274917}$ | **`1.165×`** | `3.259816` | `3.261761` |
| **`V_{10}` (`k = 4`)** | `10` | $-5 + 2\sqrt{7} = \mathbf{0.291503}$ | **`1.235×`** | `3.259934` | `3.261996` |
| **`V_{12}` (`k = 5`)** | `12` | $\frac{-13 + \sqrt{185}}{2} = \mathbf{0.300735}$ | **`1.274×`** | `3.259999` | `3.262126` |
| $k \to \infty$ limit | $\infty$ | **$1/3 = 0.333333$** | `1.412×` | `3.260229` | `3.262583` |
| **Full 3-bit `V_{11}`** (with $C_{ij}$) | `11` | `0.1861..0.2123` | `0.79..0.90×` | *(Weaker: $C_{ij}$ conflicts with two $H$'s!)* | — |
| **Johnson $L(K_5) \oplus B$** | `11` | **`0.500000`** (`B=M-2h`, $10\times h$) | **`2.118×`** | `3.261408` | `3.264935` |

### 1.2 Crucial Concrete-Realizability Law (`s2a` Finite-Power Projection vs $\vartheta_w$)
Because $\vartheta_w(H)$ is an *upper* bound on $\Theta_w(H)$, piercing $\vartheta_w^{1/5} > 3.259317$ does **not** automatically break `Theta(C_7) > 3.2588400662` unless a concrete finite-power substitution lifts it. Using the exact pure-kernel-verified `s2a` (`R10A`) quadratic endomorphism on `H_6`:
$$B' = B^2 + 2(HA + VD),\quad N' = N^2 + (A+D)^2,\quad A' = 2DN,\quad D' = 2AN,\quad H' = 2VN,\quad V' = 2HN,$$
and its newly verified 8-vertex generalization `s2a_V8` (`B' = B^2 + 2(H_1A_2 + H_2A_3 + H_3A_1)`, `N' = N^2 + (A_1+A_2+A_3)^2`, `H'_i = 2 H_i N`, `A'_i = 2 A_i N`), exact big-int DP up to $d = 340$ ($k = 68$) establishes three decisive engineering laws for Cycle 2:

1. **Exact `H_6^{\boxtimes 2}` Law:** For ANY valid `H_6` with $B + H = B + V = N + A + D = M$, $\alpha_w(H_6^{\boxtimes 2}) = M^2 + h^2$ (independent of $a, d$), whereas `s2a` amplifies port weight as $H' = 2 h N$, so **keeping $N = M - a - d$ large (low excess $a - h, d - h$)** drives exponential asymptotic separation!
2. **Exact Record-Break Thresholds at $d = 5$ (Pure `s2a` Alone — Even Before `HetGao`/`Vec4`!):**
   - **`M = 367` balanced `H_6` (`B=367-h, N=367-2h, A=D=H=V=h`):**
     - `h = 4`: `th = 3.25954`, `s2a(d<=340) = 3.258805` (just shy of `3.258840`, needs `HetGao`/`Vec4`).
     - **`h = 6`**: `th = 3.26038`, **`s2a(d<=340) = 3.259333` — CRUSHES BOTH `3.258840` AND `baseR5`'s ENTIRE `3.259317` CEILING!**
     - **`h = 8`**: `th = 3.26121`, **`s2a(d<=340) = 3.259826`**!
     - **`h = 9`**: `th = 3.26163`, **`s2a(d<=340) = 3.260072` — CONCRETELY PIERCES `3.260`!**
   - **`M = 366` balanced `H_6` (1 vertex BELOW `367`!):** **`h >= 12`** gives **`s2a(d<=340) = 3.259043 > 3.258840`**!
   - **Trap to Avoid (`N`-starvation):** Allowing $N + A + D < 367$ (e.g., `357, 315, 20, 25, 10, 10`) crashes `s2a` to `3.25777` because $2N$ stops amplifying!
3. **Why Disjoint Swaps Beat Clique-Swaps ($V_8$) at $k=2$:**
   - Although $V_8$ has $+16.5\%$ higher $\vartheta_w$ slope than $H_6$, in `s2a_V8` its $N = M - 3h$ shrinks faster while $B' + H'_1 = M^2 + h^2$ stays identical at $k=2$ (`s2a_V8` gives `3.25899` at `h=6`, `3.25937` at `h=8`, still beating `3.258840` at `h >= 6`!).
   - By contrast, **two DISJOINT (non-conflicting) swap pockets** $(H_1, V_1)$ and $(H_2, V_2)$ on the same base $B$ merge directly into a single `H_6` with $h = h_1 + h_2$, giving **superlinear quadratic synergy** $M^2 + (h_1+h_2)^2 = M^2 + h_1^2 + 2h_1 h_2 + h_2^2$!
   - Similarly, on Johnson $L(K_5) \oplus B$ (`11`v), exact CP-SAT certifies $\alpha(L(K_5)^{\boxtimes 2}) = 5$ (not $6$, since $\alpha(L(K_5)^2) = 5 < 6.25 = \vartheta^2$), giving $(M - 2h)^2 + 4h(M - 2h) + 5h^2 = M^2 + h^2$ at $k = 2$ — so high-$k$ `H_6` balanced swaps with large $h$ and high $N$ remain the cleanest path to a concrete finite-power record break!

---

## 2. Periodic Wraparound Sub-Torus Non-Dilution Analysis & Chiral Coupling (Track 1 Bridge)

### 2.1 Generalized Occupancy Law for Periodic Wraparound Stripes $S_{r, L} = C_7^{\boxtimes r} \boxtimes P_L^{\boxtimes (d-r)}$
Track 1's Theorem 2 showed non-wrapping boxes $P_L^d$ ($L \le 6$) dilute as $(L\vartheta / (7\lceil L/2\rceil))^d \le 0.947905^d \to 0$ (`P_3^d`: `0.7109^d`). Wrapping $r$ axes periodically around $C_7$ yields:
$$\frac{\mathbb{E}[|I \cap (C_7^{\boxtimes r} \boxtimes P_L^{\boxtimes (d-r)})|]}{\alpha(C_7^{\boxtimes r} \boxtimes P_L^{\boxtimes (d-r)})} \;=\; \frac{\vartheta(C_7)^r}{\alpha(C_7^{\boxtimes r})} \cdot \left(\frac{L\,\vartheta(C_7)}{7\,\lceil L/2 \rceil}\right)^{d - r}.$$

| Patch Geometry | $d=4$ Verts / $\alpha$ | $d=4$ Ratio | $d=5$ Verts / $\alpha$ | $d=5$ Ratio | Key Advantage / Caveat |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `P_3^d` (Cycle 1 baseline) | `81v / 16` | `0.25545` | `243v / 32` | `0.18161` | Severely diluted at $d=5$ (`0.7109^d`) |
| **`C_7^1 ⊠ K_2^{d-1}`** ($L=2$) | **`56v / 3`** | **`0.94190`** | **`112v / 3`** | **`0.89283`** | **4.9× denser & half the verts of `P_3^5`; exact $\alpha=3$ QUBO is trivial; observes 1-axis Lee-dist `3`!** |
| **`C_7^2 ⊠ K_2^{d-2}`** ($L=2$) | `196v / 10` | **`0.98900`** | **`392v / 10`** | **`0.93748`** | **5.2× denser than `P_3^5`; observes ALL Lee-dist `2, 3` along any 2 axes!** |
| `C_7^3 ⊠ K_2^{d-3}` ($L=2$) | `686v / 33` | `1.04894 (>1)` | `1,372v / 33` | **`0.99429`** | Within `0.57%` of overpacking at $d=5$! |
| `C_7^1 ⊠ P_3^{d-1}` ($L=3$) | `189v / 24` | `0.39737` | `567v / 48` | `0.28250` | Only `1.56×` denser than `P_3^d` ($P_3$ hurts by $(3/4)^{d-r}$ vs $K_2$!) |
| `C_7^2 ⊠ P_4^{d-2}` ($L=4$) | `784v / 40` | `0.98900` | `3,136v / 80` | `0.93748` | Same high density as $K_2$, also observes dist `2,3` on non-wrap axes |

### 2.2 Three Sharp Strategic Takeaways for Track 1B Cycle 2
1. **Why $L = 2$ ($K_2$) Crushes $L = 3$ ($P_3$) on Non-Wrapping Axes:** Every $K_2$ axis multiplies occupancy by $2\vartheta/7 = 0.9479$ instead of $3\vartheta/14 = 0.7109$ (`+33.3%` per axis!), while cutting patch size by $2/3$ per axis! Averaging `C_7^r ⊠ K_2^{d-r}` over all $\binom{d}{r}$ axis choices (a **Hybrid Periodic-Stripe + Local-Patch `FCLP`** combining `C_7^1 ⊠ K_2^4` + `C_7^2 ⊠ K_2^3` + `P_3^5`) observes Lee-distance-3 differences of weight $\le 2$ (unlocking $W(\delta) > 0$ on distance-3!) and lifts $d = 5$ occupancy from `0.182` to **`0.893–0.937`**!
2. **Honest Asymptotic Boundary (Preventing a Finite-$d$ Mirage):** Any fixed-$r$ stripe $C_7^r \boxtimes P_L^{d-r}$ STILL decays as $0.9479^{d-r} \to 0$ as $d \to \infty$! Escaping dilution asymptotically requires either: (a) growing wraparound dimension $r = \Omega(d)$ (e.g., global quotient / recursive fiber-capacity coupling), (b) coupling **3-point / cubic QUBO terms** ($x_i x_j x_k$) to the **chiral 3-wave bispectrum** (targeting Track 2's observed **`75%–88%` `wt >= 3` active energy** and **`22%–46.8%` intrinsic active-cone sine helicity**, which symmetric $B_d$ pair weights erase!), OR (c) a genuinely non-conic multiplicative `W32.3` invariant (Vector 1A).
3. **Why Subgroup Slices $x + U$ Don't Bypass Dilution Alone:** On a codimension-$r$ subgroup $U = \ker(H)$ (like `H_cyc (15, 4)`), $\alpha(\mathrm{Cay}(U, E_U)) \approx \vartheta^d$ is $7^r\times$ larger than the average nonlinear slice $|I|/7^r$. Thus subgroup Cayley contractions (`Vector 1C`) transfer to nonlinear sets specifically on the **high-additive-energy / small-doubling branch** (Track 1's BSG + $\mathbb{F}_7$-PFR dichotomy), while Track 2's verified chiral bundles (`K = 91..134`) explicitly stress-test the **pseudorandom wraparound branch**.
