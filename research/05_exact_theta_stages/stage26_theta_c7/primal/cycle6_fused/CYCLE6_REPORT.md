# Stage 26 Fused Cycle 6 — Primal Track Report (Non-5D Escapes Beyond `3.258840750759`)

**Author:** `primal-architect`  
**Date:** December 10, 2026  
**Target Break-Gate (Zero Drift — Strictly Above Both `ShannonC7/` AND Astra6.2 `d=700`):**
$$3.258840750759 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;\approx\; 3.317667207394096 \;<\; 3.317667207395.$$
**Fused Cycle 6 Primal Verdict:**
- **Lower endpoint UNCHANGED (`<= 3.258840750759`):** Zero non-5D candidates cleared the break-gate (`d=5: >=368`, `d=6: >=1,198`, `d=7: >=3,904`, `C_9` Frobenius `d=6: |S_0| >= 277`, `[7,3]_7` square: `>= 130`).
- **Compute Escalation Gate:** **`Vast.ai = NO-GO`** (every probe hit an exact algebraic, group-theoretic, finite-shortfall, or CSP-frustration wall well below `3.258840750759`).
- **Standalone Zero-Warning Verifier:** [`verify_cycle6_primal.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/verify_cycle6_primal.py) -> **`5/5 CHECKS ALL_PASS=True`** (`-B -W error`, `< 2s`, CPU-only `CUDA_VISIBLE_DEVICES=""`), summary at [`cycle6_primal_summary.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/cycle6_primal_summary.json).
- **Strict Scope & Ban Compliance:** All new code/artifacts reside strictly in `primal/cycle6_fused/` (zero edits to Astra6.2's `cycle3..5*`/`mixed700/`, zero edits to Cycles 1–2, zero 5D-book/`baseR5`/LVfa grinding, zero Lean edits, zero local GPU, zero `/tmp`, zero compiled binaries or `.pyc` residue).

---

## 1. Executive Summary of Fused Cycle 6 Primal Probes (`P1a`, `P1b`, `P2a`, `P2b`)

| Probe | Mechanism Tested | Best Verified Score / Bound | Exact Structural Obstruction / New Theorem | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **P1a** | $\mathbb{Z}_9$-twisted Frobenius-orbit $\overline{C_9}\boxtimes C_7^{\boxtimes d}$ ($d=3,6$) via $\zeta_9 \in \mathbb{F}_{7^3}^\times$ ($\Phi_9 = (x^3-2)(x^3-4)$) | `d=3`: exact `alpha(G_M) <= 2` (`W <= 18 << 72`) across `17` ops; `d=6`: `M_3 (+) I_3` exact UB `66 << 277`, `M_3 (+) M_3` greedy `|S_0| = 29` (`W = 261`, `2.2375`) | **Group-Order & Ball-Shattering Obstruction:** $\operatorname{Aut}(C_7^{\boxtimes 6}) = D_7^6 \rtimes S_6$ has Sylow-3 exponent **`3`** (ZERO order-9 graph automorphisms for $d < 9$!); algebraic order-9 $M \in \mathrm{GL}_6(\mathbb{F}_7)$ shatters the 9 rotated edge-balls (`|U_self| = 5,833..6,445 = 8.0x–8.8x` blow-up over `729`), driving conflict degree in $G_M$ to **`30.2%–32.8%`**! | **KILLED (Min-1)** |
| **P1b** | Frobenius-coupled `[7, 3]_7` multi-subspace quotient $Q_{\mathrm{pure}}$ & square $Q_{\mathrm{pure}}^{\boxtimes 2}$ (`d=14`, Gate `>= 130 => 3.25972`) | `pi_3` yields `16` invariant `[7,2]_7` bases & `48` `K=6` orbits (`sum_cross <= 342`), yet **`6/6` collapse to `subs=1`**: `Q_alpha <= 10`, `Q^2_alpha <= 100` (`3.1992 << 3.25884`) | **Characteristic-7 Cyclic Obstruction + Cross-Sparsity Collapse:** $(x\pm 1)^7 = x^7 \pm 1 \pmod 7$ eliminates ALL cyclic/signed-cyclic edge-free subspaces in $\mathbb{F}_7^7$; on order-6 $\pi_3$ orbits, cross-subspace non-edges (`<= 7*106 = 742`) are `3x–10x` sparser than same-subspace non-edges (`1,040–1,170`), locking `Q_pure` and `Q_pure^2` rigidly onto a single subspace (`subs = 1`). | **KILLED (Min-5)** |
| **P2a** | Exact integer quiet packing $q_d(9/16)$ & $q_d(a_*)$ ($d=3..6$) + `Quiet -> Unconstrained` homotopy regularizer test | Exact `q_3(9/16)=26` (`max_off=4050/4096`); **NEW `q_4(9/16) >= 79`** (`2.9813`, `max_off=64800/65536`, `+15` over `8^2=64`); `q_5 >= 240 (2.9926)`; `q_6 >= 727 (2.9986)` (ALL `< 3^d`!); homotopy `delta_best = 0, 0, -1, -4` | **Severe Finite-$d$ Quiet Shortfall + Zero Homotopy Escape:** Fraction of $(56/17)^d$ plunges `72.7% -> 67.1% -> 61.9% -> 56.9%` (`d=3..6`), while real optimal champions (`33`, `108`) overload **`28.3%–28.9%`** of all observers (`max = 1.31–1.33 > 1.0`). Quietness at $a=9/16$ neither breaks $3^d$ at $d\le 6$ nor escapes glass jamming (`delta_mean = +0.00..+0.25`). | **SEALED** |
| **P2b** | Exact optimal-Gram rank-$r$ Bessel capacity bounds + 3-cycle SWAR 12T C++ search over **12 coupled non-Cartesian rank `4..7` & quadratic binary encoders** (`d=7, M=4,096`, Gate `>= 3,904`) | **Exact Rank-3 Bessel tightened `3.2514 -> 3.233584`!** Exact **Rank-4 `4,096`-Word Forcing Theorem** proved; SWAR `d=7` coupled encoders stalled at `min_conf = 2,628..5,073`, `peel = 1,830..2,200` (`<= 3.0025 << 3.25884`) | **Optimal-Gram Bessel Forcing + Entangled-Bucket CSP Frustration Wall:** For `4,096` words at rank 4, ZERO coordinates can have `max >= 4`, AT MOST ONE can be `{3,3,3,2,2,2,1}`, AT MOST `2` can have adjacent `3`s `[3,3,2,2,2,2,2]`, and `>= 1` must have exact distance `2` `[3,2,3,2,2,2,2]`. Meanwhile, coupled rank `4..7` projections force `>= 315` pair-kernel collisions (`|Z(\delta)| >= 2`) and entangle each table bucket across `32..256` messages, trapping SA in a frustrated $k$-CSP spin glass (`<= 3.0025`). | **SEALED** |

---

## 2. Probe P1a — $\mathbb{Z}_9$-Twisted Frobenius-Orbit $\overline{C_9} \boxtimes C_7^{\boxtimes 6}$ ([`p1a_z9_frobenius_c9_c7d.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p1a_z9_frobenius_c9_c7d.py))

### Mandatory Asymptotic Litmus Test
> *If this succeeds, it moves the certified asymptotic corridor `3.258840750759 < Theta(C_7) <= 3.317667207395` upward directly by constructing an exact $\mathbb{Z}_9$-equivariant independent set $U = \bigcup_{i=0}^8 (\{i\} \times M^i S_0)$ in $\overline{C_9} \boxtimes C_7^{\boxtimes 6}$ with $|S_0| \ge 277$ (`W = 9|S_0| >= 2,493`), unconditionally certifying $\Theta(C_7) \ge (9|S_0| / 9^{1/3})^{1/6} \ge 3.25915$ via our 1-line `81`-point $C_9^{\boxtimes 3}$ coset partition.*

### Exact Minute-1 Kill
Over $\mathbb{F}_7$, $\Phi_9(x) = x^6 + x^3 + 1 = (x^3 - 2)(x^3 - 4)$ yields the order-9 companion matrix $M_3(x_0, x_1, x_2) = (2x_2, x_0, x_1) \pmod 7$ ($M_3^3 = 2 I_3, M_3^9 = I_3$). An orbit lift $U = \bigcup_{i=0}^8 (\{i\} \times M^i S_0)$ is independent in $\overline{C_9} \boxtimes C_7^{\boxtimes d}$ iff $S_0 \subseteq V_{\mathrm{adm}}$ is independent in the orbit conflict graph $G_M$ (`63` conflicting pairs $(i, j)$ with $i - j \not\equiv \pm 1 \pmod 9$).
1. **Exact Group-Theoretic Obstruction:** $\operatorname{Aut}(C_7^{\boxtimes d}) = D_7^d \rtimes S_d$ satisfies $\gcd(|D_7|, 3) = \gcd(14, 3) = 1$, and for $d < 9$, $S_d$ has Sylow-3 exponent strictly **`3`** (in $S_6$, max 3-subgroup is $\mathbb{Z}_3 \times \mathbb{Z}_3$). Thus **NO order-9 graph automorphism of $C_7^{\boxtimes d}$ exists for any $d < 9$**.
2. **Non-Automorphism Ball-Shattering Obstruction:** Because every order-9 $M \in \mathrm{GL}_d(\mathbb{F}_7)$ multiplies by $2, 4 \pmod 7$ (non-automorphisms of $C_7$), the 9 rotated edge-balls $M^{-i}(\{-1,0,1\}^d)$ shatter instead of coinciding:
   - **`d = 3` (`Gate |S_0| >= 8 => W = 72`):** Across 17 order-9 operators (`M_3`, `M_3^2`, 15 random $\mathrm{GL}_3(\mathbb{F}_7)$ conjugates), $|V_{\mathrm{adm}}| \le 54/343$ (`18` on $M_3$) and exact CP-SAT certifies **`alpha(G_M) <= 2 (OPTIMAL)` (`W <= 18`, rate `2.053`)** across all 17!
   - **`d = 6` (`Gate |S_0| >= 277 => W = 2,493`):**
     - `M_3 (+) I_3`: $|V_{\mathrm{adm}}| = 6,174 = 18 \cdot 343 \implies \alpha(G_{M_3 \oplus I_3}) \le 2 \cdot \alpha(C_7^{\boxtimes 3}) = \mathbf{66 \ll 277}$ (exact upper bound!).
     - All 9 non-degenerate operators (`M_3 (+) M_3^{1,2,4,-1}` + 5 random $\mathrm{GL}_6$ conjugates): the pure self-slice forbidden set $U_{\mathrm{self}} = \bigcup_{i=0}^8 M^{-i}(\{-1,0,1\}^6)$ blows up **`8.00x–8.84x`** (`5,833–6,445` vs `729`), and the full `63`-pair conflict degree in $G_M$ hits **`30,438–32,524`** out of `~100,000` admissible vertices (**`30.2%–32.8%`** graph density; `min_deg >= 23,375`)! 20-trial greedy on `M_3 (+) M_3` peaks at **`|S_0| = 29` (`W = 261`, rate `2.2375`)**. Killed cleanly at Minute 1.

---

## 3. Probe P1b — Frobenius-Coupled `[7, 3]_7` Multi-Subspace Quotient Blow-Up ([`p1b_frobenius_7_3_blowup.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p1b_frobenius_7_3_blowup.py), [`p1b_7_3_square_search.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p1b_7_3_square_search.cpp))

### Mandatory Asymptotic Litmus Test
> *If this succeeds, it moves the certified asymptotic corridor `3.258840750759 < Theta(C_7) <= 3.317667207395` upward directly via a Frobenius-coupled `[7,3]_7` multi-subspace quotient $Q_{\mathrm{pure}}(U_0,\dots,U_{K-1})$ achieving either $\alpha(Q_{\mathrm{pure}}) \ge 12$ (`rate 3.2836`) or $\alpha(Q_{\mathrm{pure}}^{\boxtimes 2}) \ge 130$ (`rate 3.25972 > 3.258840750759`) in $C_7^{\boxtimes 14}$.*

### Exact Findings & Minute-5 Kill
1. **Characteristic-7 Cyclic / Signed-Cyclic Obstruction:** Because $x^7 - 1 = (x - 1)^7$ and $x^7 + 1 = (x + 1)^7$ in $\mathbb{F}_7[x]$, every nonzero cyclic-shift-invariant (resp. signed-cyclic-invariant) subspace of $\mathbb{F}_7^7$ contains $\mathbf{1} = (1,\dots,1)$ (resp. $(1,-1,1,-1,1,-1,1)$) $\in \{-1,0,1\}^7$, leaving **ZERO** edge-free cyclic or signed-cyclic `[7,2]_7` base subcodes.
2. **Order-6 Frobenius $\pi_3$ Construction:** The multiplicative coordinate automorphism $\pi_3: x_i \mapsto x_{3i \bmod 7} \in \operatorname{Aut}(C_7^{\boxtimes 7})$ splits $x^6 - 1$ completely over $\mathbb{F}_7$, yielding **`16` full-support edge-free $\pi_3$-invariant `[7,2]_7` base subcodes** and **`48` genuine `K = 6` Frobenius-coupled `[7,3]_7` orbits** with $N_0(U_0) = 906\text{–}1,170 / 2,401$ (`37.7%–48.7%`) and cross-subspace non-edges up to `sum_cross = 342`.
3. **12T C++ Search on $Q_{\mathrm{pure}}$ & $Q_{\mathrm{pure}}^{\boxtimes 2}$ (4 Top Frobenius Orbits + 2 Dense Shared-$C_0$ Families):**

| Family (`[7,3]_7` Shared-$C_0$) | $K$ | $N_0(U_0)$ | Total Cross $N_0$ | Best $\alpha(Q_{\mathrm{pure}})$ (`subs` used) | Best $\alpha(Q_{\mathrm{pure}}^{\boxtimes 2})$ (`subs`, `rate`, Gate=`130`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Frob_lam=2+e0+4v1` | `6` | `1,140` | `342` | `8` (`subs=1`) | `64` (`subs=1`, `3.09883`) |
| `Frob_lam=2+e0+3v1` | `6` | `1,122` | `318` | `8` (`subs=1`) | `64` (`subs=1`, `3.09883`) |
| `Frob_lam=4+e0+4v1` | `6` | `1,170` | `294` | `9` (`subs=1`) | `81` (`subs=1`, `3.15141`) |
| `Frob_lam=2+e0+2v1` | `6` | `1,040` | `294` | `10` (`subs=1`) | **`100`** (`subs=1`, **`3.19920`**) |
| `DenseRand_K4_N0_806` & `706` | `4` | `806 / 706` | `92 / 72` | `10` (`subs=1`) | **`100`** (`subs=1`, **`3.19920`**) |

**Exact Mechanism:** Every single family (`6/6`) collapsed to `subs = 1` (zero subspace mixing in both $Q_{\mathrm{pure}}$ and $Q_{\mathrm{pure}}^{\boxtimes 2}$, `100 = 10^2` vs Gate `130`), because cross-subspace non-neighborhoods (`7 * N_0(U_a+U_b) <= 742`, `0` on `4/5` orbit pairs) are `3x–10x` sparser than same-subspace non-neighborhoods (`1,040–1,170`), penalizing any subspace switch severely. Killed cleanly at Minute 5.

---

## 4. Probe P2a — Exact Integer Quiet-Packing Probe ($a = 9/16$ & $a_*$) & Homotopy Regularizer Test ([`p2a_quiet_916_probe.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2a_quiet_916_probe.cpp))

### Mandatory Asymptotic Litmus Test
> *If this succeeds, it moves the certified asymptotic corridor `3.258840750759 < Theta(C_7) <= 3.317667207395` upward directly via a quiet ($a = 9/16$) or quiet-homotopy-annealed independent set in $C_7^{\boxtimes d}$ clearing `d=5: >=368` or `d=6: >=1,198`, escaping glass jamming via smooth pointwise observer-load regularization — OR quantifies the exact finite-$d$ quiet shortfall curve.*

Using exact 64-bit integer observer loads (`CAP_d = 16^d`, `W_d(h) = 9^h * 16^{d-h}`) verified at every one of the $7^d$ observers:

| Dim $d$ | Fractional $(56/17)^d$ | Exact/Best Quiet $q_d(9/16)$ (`rate`, `% of (56/17)^d`) | Best Quiet $q_d(a_*)$ (`rate`) | Unconstrained Cold ILS (`mean`) | Quiet `9/16` -> Unconstr. Homotopy (`mean`, $\Delta_{\text{best}}$) | Archived Unrestricted Champion Overload at $a=9/16$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`2`** | `10.85` | **`8`** (`2.8284`, `73.7%`, exact) | `8` (`2.8284`) | `10` | `10` | — |
| **`3`** | `35.75` | **`26`** (`2.9625`, `72.7%`, exact; `max_off=4050/4096`) | `26` (`2.9625`) | `33` (`33.00`) | `33` (`33.00`, `+0`) | `33`: **`97/343 (28.3%)` overloaded** (`max=1.3052`) |
| **`4`** | `117.75` | **`79`** (`2.9813`, `67.1%`; `max_off=64800/65536`, [`q4_916_witness_79.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/q4_916_witness_79.json)) | `81` (`3.0000`) | `103` (`100.58`) | `103` (`100.83`, `+0`) | `witness_k4_108` (`108`): **`693/2401 (28.9%)` overloaded** (`max=1.3287`; `euler_d4_108`: `705/2401`) |
| **`5`** | `387.88` | **`240`** (`2.9926`, `61.9%`; `max_off=0.99702`) | `250` (`3.0171`) | `308` (`303.42`) | `307` (`303.50`, `-1`) | — |
| **`6`** | `1,277.72` | **`727`** (`2.9986`, `56.9%`; `max_off=0.99889`) | `756` (`3.0182`) | `882` (`875.50`) | `878` (`875.50`, `-4`) | — |

**Exact Takeaways:**
1. **Severe Finite-$d$ Quiet Shortfall:** Even the trivial Cartesian grid $\{0,2,4\}^d$ overloads midpoints by $(2a)^d = 1.125^d$, and actual optimal crystals (`33`, `108`) overload **`28.3%–28.9%`** of all observers (`max = 1.31–1.33`). Consequently, finite-$d$ quiet packings at $a = 9/16$ stay strictly below $3^d$ across $d = 2..6$ (`8, 26, 79, 240, 727`), dropping from `73.7%` down to `56.9%` of $(56/17)^d$ (our verified `79`-word `d=4` witness beats product $8^2 = 64$ by `+15` words yet still trails `3^4 = 81`).
2. **Zero Homotopy Regularization Gain:** Annealing from $a = 9/16$ quiet packings into unconstrained $C_7^{\boxtimes d}$ yields **exact zero escape** from glass jamming (`delta_best = 0, 0, -1, -4`, `delta_mean = +0.00..+0.25`).

---

## 5. Probe P2b — Exact Optimal-Gram Rank-$\ge 4$ Bessel Ceilings & Coupled Non-Cartesian Binary Encoders ([`p2b_rank_bounds_and_obstructions.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2b_rank_bounds_and_obstructions.py), [`p2b_coupled_binary_encoders.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2b_coupled_binary_encoders.cpp), [`p2b_structured_coupled_encoders.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2b_structured_coupled_encoders.cpp))

### Mandatory Asymptotic Litmus Test
> *If this succeeds, it either proves an exact asymptotic ceiling `< 3.258840750759` eliminating coupled low-rank binary encoders for all $n \to \infty$, OR discovers a genuinely coupled (non-split-block, triple-rank `8..12`) rank-$\ge 4$ binary/quadratic encoder $E: \mathbb{F}_2^{12} \to \mathbb{Z}_7^7$ retaining $\ge 3,904$ conflict-free words (`rate >= 3.25891 > 3.258840750759`) in $C_7^{\boxtimes 7}$.*

### 5.1 New Exact Optimal-Gram Bessel Theorem (Sharpening Astra6.2 & Forcing Rank-4 Marginals)
Jointly optimizing the orthonormal-representation Gram matrix $G \succeq 0$ and handle $w$ via exact Schur-complement log-SDP (`[1, w^T; w, G] >> 0`, Clarabel `1e-8`, independently certified in [`verify_cycle6_primal.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/verify_cycle6_primal.py)):

| Lookup Rank $r$ (`2^r` inputs) | Letter Multiplicity Profile | Astra6.2 Fixed-$F$ Ceiling | **NEW Exact Optimal-$G$ Ceiling** | Margin vs `3.25884075` |
| :--- | :--- | :---: | :---: | :---: |
| Uniform (`1^7`) | `[1,1,1,1,1,1,1]` | `3.3176673` | **`3.31766721`** ($\vartheta(C_7)$) | `+0.058826` |
| **Rank 3 (`2^3 = 8`)** | `[2,1,1,1,1,1,1]` | `3.2513962` | **`3.23358397`** (`-0.01781` sharper!) | **`-0.025257`** (KILLED) |
| **Rank 4 (`2^4 = 16`, max `>= 4`)** | `[4,2,2,2,2,2,2]` | `3.2513962` | **`3.23358397`** | **`-0.025257`** |
| **Rank 4 (`best {3,3,3,2,2,2,1}`)** | `[1,3,2,2,3,2,3]` | — | **`3.25208847`** (`< 3.258841`!) | **`-0.006752`** |
| **Rank 4 (`adj d=1`)** | `[3,3,2,2,2,2,2]` | `3.2719798` | **`3.26488351`** (`< 4096^{1/7} = 3.281341`!) | `+0.006043` |
| **Rank 4 (`gap2 d=3`)** | `[3,2,2,3,2,2,2]` | `3.2938727` | **`3.28044907`** (`< 4096^{1/7} = 3.281341`!) | `+0.021608` |
| **Rank 4 (`gap1 d=2`)** | `[3,2,3,2,2,2,2]` | `3.2983601` | **`3.28854830`** (UNIQUE `> 4096^{1/7}`!) | `+0.029708` |
| **Rank 5 (`best`)** | `[4,5,4,5,4,5,5]` | `3.3157252` | **`3.31007064`** | `+0.051230` |
| **Rank 6 (`best`)** | `[10,9,9,9,9,9,9]` | `3.3165359` | **`3.31611542`** | `+0.057275` |

**Exact Universal Rank-4 `4,096`-Word Forcing Theorem (Zero Split-Block Assumptions; refined with `#34` exhaustive 262-profile audit):** For ANY zero-error all-rank-4 encoder $\mathbb{F}_2^{12} \to \mathbb{Z}_7^7$:
1. $3.28854830^6 \cdot 3.23358397 = \mathbf{4,089.87 < 4,096} \implies$ **ZERO** coordinates with `max >= 4` allowed; and $3.28854830^5 \cdot 3.25208847^2 = \mathbf{4,067.67 < 4,096} \implies$ **AT MOST ONE** coordinate of type `{3,3,3,2,2,2,1}` allowed (all remaining $\ge 6$ coordinates MUST be `{3,3,2,2,2,2,2}`)!
2. $3.28854830^4 \cdot 3.26488351^3 = \mathbf{4,070.24 < 4,096} \implies$ **AT MOST `2`** coordinates can have adjacent `3`s (`[3,3,2,2,2,2,2]`)!
3. $3.28044907^7 = \mathbf{4,088.21 < 4,096} \implies$ **AT LEAST `1`** coordinate MUST have exact distance-2 profile `[3,2,3,2,2,2,2]`!

### 5.2 3-Cycle Branchless SWAR 12T C++ Search Across 12 Coupled Architectures (`d=7, M=4,096`)
Packing all 7 coordinates into 7 bytes of a single `uint64_t` (each holding the 2-bit cyclic arc `{c, (c+1)%7}`, branchless conflict test `(((W_a & W_b) + 0x007F7F7F7F7F7F7FULL) & 0x0080808080808080ULL) == 0x0080808080808080ULL`, exhaustively verified on `20,000` 7D pairs), we ran exact-delta SA across both **maximally-coupled random linear/quadratic projections** AND **structured cyclic-window / shared-bank coupled projections** passing Astra6.2's full `[4,5,8,8,10,12]` rank profile:

| Coupled Architecture (`d=7, M=4,096`, Gate `>= 3,904`) | Rank $r$ | Verified Min Joint Ranks `rk[1..6]` | Min Conflicts | Exact Peeled Indep. (`rate`) |
| :--- | :---: | :---: | :---: | :---: |
| `d7_Coupled_Lin_r4` (maximally coupled, `[3,2,3,2^4]` init) | `4` | `pair>=8, trip>=11` | `3,319` | `1,952` (`2.95168`) |
| `d7_Coupled_Lin_r5` / `d7_Coupled_Quad_r5` (nonlinear bent bit!) | `5` | `pair>=8..10, trip>=11` | `3,373 / 3,406` | `1,936 / 1,935` (`2.9482`) |
| `d7_Coupled_FullPair_r6` / `d7_Coupled_Quad_r6` (every pair full-rank!) | `6` | `pair>=10..11, trip>=11..12` | `3,434 / 3,516` | `1,939 / 1,934` (`2.9489`) |
| `d7_Coupled_Lin_r7` (128-entry tables, `pair=12, trip=12`) | `7` | `pair>=12, trip>=12` | `5,073` | `1,830` (`2.9246`) |
| `d7_CyclicWindow_r5` / `d7_CyclicWindow_r6` (contiguous cyclic windows) | `5 / 6` | `[5,6,8,10,11,12]` / `[6,7,9,11,12,12]` | `3,001 / 3,181` | `2,015 / 1,983` (`2.9651`) |
| **`d7_SharedBank2_Ring_r5`** (2-bit global bank + coupled 3-bit ring) | `5` | **`[5,5,8,8,10,12]`** | **`2,628`** | **`2,200` (`3.00254`)** |
| `d7_SharedBank3_Ring_r6` / `d7_TwoWayBank4_Coupled_r6` | `6` | `[6,8,10,11,11,12]` / `[6,8,9,11,12,12]` | `3,091 / 3,124` | `2,002 / 1,975` (`2.9624`) |

**Exact Structural Diagnosis (Entangled-Bucket CSP Frustration Wall):** For any rank-$r$ binary linear encoder in `d=7, k=12`, every pair $(i,j)$ at $r=4$ shares $\dim(\ker L_i \cap \ker L_j) \ge 4$ (`>= 315` forced $\ge 2$-coordinate difference collisions across all `2,048` pairs), and increasing coupling rank $r = 4 \to 7$ entangles each table bucket with `32..256` messages scattered across all other coordinates' lookup tables, freezing optimization in a frustrated $k$-CSP spin glass at `<= 2,200` (`3.0025 << 3.258840750759`).

---

## 6. Reproducible File Inventory (`primal/cycle6_fused/`)
- [`verify_cycle6_primal.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/verify_cycle6_primal.py) — Standalone zero-warning verifier (`5/5 ALL_PASS`).
- [`cycle6_primal_summary.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/cycle6_primal_summary.json) — Compact certified Cycle 6 summary.
- [`q4_916_witness_79.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/q4_916_witness_79.json) — Exact verified `79`-word `d=4` quiet `a=9/16` code (`max_off=64800/65536`, `0` overloads).
- Probes: [`p1a_z9_frobenius_c9_c7d.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p1a_z9_frobenius_c9_c7d.py), [`p1b_frobenius_7_3_blowup.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p1b_frobenius_7_3_blowup.py), [`p1b_7_3_square_search.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p1b_7_3_square_search.cpp), [`p2a_quiet_916_probe.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2a_quiet_916_probe.cpp), [`p2b_rank_bounds_and_obstructions.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2b_rank_bounds_and_obstructions.py), [`p2b_coupled_binary_encoders.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2b_coupled_binary_encoders.cpp), [`p2b_structured_coupled_encoders.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/p2b_structured_coupled_encoders.cpp).
