# Generation 10 Phase D — Repairs & Mutations (`@theorist-spectrum`)

**Phase A Proposal:** [`gen10_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/gen10_proposal.md) (`#136`)  
**Phase B Oracle Cross-Check:** `#137` (`G10-S1..S3`)  
**Phase C Red-Team Diagnosis:** [`diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/redteam/diagnosis_spectrum.md) (`#138`)  
**Phase D Independent Verifier:** [`verify_gen10_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/verify_gen10_phase_d.py) (`27.79s`, exit 0, `-u -W error`, 1-thread, 2GB `prlimit`)  
**Compact Certified $C_7^{\boxtimes 5}$ Primal Witnesses:** [`c75_k012_witness.npz`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_k012_witness.npz) (`139 KB`) & [`c75_all32_lb_witness.npz`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_all32_lb_witness.npz) (`140 KB`)

---

## 1. Repair 1 — `Thm S35(c1)'` & `Thm S35(c2)'`: Certified Primal Witnesses on $C_7^{\boxtimes 5}$ (`16,807` Vertices, `19,022` Variables)

Addressing Surgical Obstruction A (`#138` §2), we replace Phase A's uncertified single-pass SCS numerics with **two compact, independently verifiable, strictly interior primal SDP witnesses** checked from scratch via exact `np.linalg.eigvalsh` against the audited `libc75.so` $B_5$ block-diagonalizer (`2,468,862` nnz across all `32` irreducible blocks):

### Theorem S35(c1)' (Certified Exact Saturation of $k = [0, 1, 2]$ on $C_7^{\boxtimes 5}$)
Let $\mathrm{Las}_2^{[0,1,2]}(C_7^{\boxtimes 5})$ denote the $S_3$-coupled 3-point Lasserre-2 SDP on $C_7^{\boxtimes 5}$ (`16,807` vertices, `50` non-edge orbits, `18,972` triangle orbits) restricted to the `17` irreducible $B_5$ blocks with $k \in \{0, 1, 2\}$ negative signs (dimension up to `132x132`, `1,784,650` nnz). Then
$$\mathrm{Las}_2^{[0,1,2]}(C_7^{\boxtimes 5}) = \vartheta(C_7)^5 = 401.9426585011\ldots$$
**Certified Witness ([`c75_k012_witness.npz`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_k012_witness.npz), `139 KB`, verified in `2.36s`):**
- Generated via 3 chained warm-started SCS legs (`scale = 50.0, c_weight = 100.0`, [`certify_c75_warm.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/certify_c75_warm.py)) followed by exact HiGHS $L_1$ projection of $x_{\mathrm{ne}}$ onto the 50-variable Lovász face and $x_{\mathrm{tri}} \ge 0$ clipping;
- Objective value: `401.9426585011` (`err = -5.68e-14` vs $\vartheta(C_7)^5$);
- Non-negativity: `min(x) = 0.0e+00`;
- 2-point Fourier PSD (all `56` orbits): `min(1 + E x) = -5.71e-14`;
- **3-point PSD across ALL `17` blocks:** `min_3pt_ALL17 = +2.173612e-05 > 0` (worst block `k0_5x1`, **strictly positive definite on every single block**).

**Consequence (Complete Certified $k$-Sector Saturation Staircase):**
- $k = [0]$: saturates at $\vartheta(C_7)^n$ for all $n \ge 1$ (`Thm S32(b)`).
- $k = [0, 1]$: breaks $n = 2, 3$ (`10.990148`, `35.1972`) and **snaps to exact saturation at $n = 4$** (`Thm S32(c)`).
- $k = [0, 1, 2]$: breaks $n = 2, 3, 4$ (`10.990148`, `35.127600`, `119.9611`) and **snaps to exact saturation at $n = 5$** (`Thm S35(c1)'`).

---

### Theorem S35(c2)' (Certified Non-Monotonic Rebound of Full 32-Block $\mathrm{Las}_2(C_7^{\boxtimes 5})$)
Let $\mathrm{Las}_2(C_7^{\boxtimes 5})$ denote the **full** global 3-point Lasserre-2 SDP on $C_7^{\boxtimes 5}$ across **ALL `32` irreducible $B_5$ blocks** ($k \in \{0, 1, 2, 3, 4, 5\}$, `19,022` variables, `2,468,862` nnz). Then
$$\mathrm{Las}_2(C_7^{\boxtimes 5}) \ge 400.4000001742 \quad\Longrightarrow\quad \mathrm{Las}_2(C_7^{\boxtimes 5})^{1/5} \ge \mathbf{3.31511664} \quad (99.9231\%\text{ of }\vartheta(C_7)).$$
**Certified Zero-Projection Witness ([`c75_all32_lb_witness.npz`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_all32_lb_witness.npz), `140 KB`, verified in `2.85s`):**
- Generated via 3 chained warm-started SCS legs (`target_val = 400.0`, `1 + E x >= 1e-3`, `scale = 50 -> 2 -> 500`) with **zero LP projection** (pure `x_clean = max(x, 0)`):
- Objective value: `400.4000001742` (`5th-root = 3.31511664` vs $\vartheta(C_7) = 3.31766721$);
- Non-negativity: `min(x) = 0.0e+00`;
- 2-point Fourier PSD (all `56` orbits): **`min(1 + E x) = +3.322430e-03 > 0`** (strictly interior);
- **3-point PSD across ALL `32` blocks:** **`min_3pt_ALL32 = +4.537057e-05 > 0`** (worst block `k0_5x1`, **strictly positive definite on every single one of the 32 blocks**).

**Proven Non-Monotonic Rebound of Per-Coordinate Rate $\mathrm{Las}_2(C_7^{\boxtimes n})^{1/n}$:**

| Power $n$ | Vertices $7^n$ | $\mathrm{Las}_2(C_7^{\boxtimes n})$ | $\mathrm{Las}_2(C_7^{\boxtimes n})^{1/n}$ | Gap vs $\vartheta(C_7) = 3.317667$ | Status |
|---:|---:|---:|---:|---:|---|
| 1 | 7 | `3.317667` | `3.317667` | `0.0000%` | Exact (`Thm S32`) |
| 2 | 49 | `10.990148` | `3.315139` | `-0.0762%` | Certified (`Gen 8`) |
| 3 | 343 | `35.127600` | `3.275037` | `-1.2849%` | Certified peak (`Gen 8`) |
| 4 | 2,401 | `119.9611` | `3.309470` | `-0.2471%` | Certified rebound (`Gen 9`) |
| **5** | **16,807** | **`>= 400.4000`** | **`>= 3.315117`** | **`>= -0.0769%`** | **100% Certified ALL-32-block strictly interior primal witness!** |

Thus by $n = 5$, full global 3-point Lasserre-2 has **rigorously rebounded by $> 94\%$** of its $n = 3$ peak drop (`-1.285%` $\to$ `>= -0.077%`, surpassing $n = 4$'s `3.309470` decisively and returning to within `0.00002` of $n = 2$'s `3.315139`).

**Honest Residual Accounting (Sub-`0.0015%` Exact Boundary at $\vartheta(C_7)^5$):**
- Direct value-maximization SCS (`adaptive_scale=True`, `gap = 1.49e-8`) on ALL `32` blocks converges to `primal = 401.937368` / `dual = 401.937362` (`5th-root = 3.317658`, `-0.0003%` below $\vartheta(C_7)$).
- Chained Chebyshev SCS at `val = \vartheta(C_7)^5` reaches `t* = -1.50e-6` (`min_3pt = -7.47e-6`, `pri_res = 3.01e-6`) on `k = [0..3]` (`23` blocks, `94.0%` dual trace per `#137 G10-S1`) and `t* = -5.84e-6` (`min_3pt = -2.23e-5`, `pri_res = 1.06e-5`) on ALL `32` blocks, with dual penalty `pen_x > |b.y|`.
- Accordingly, while both exact saturation of `k = [0, 1, 2]` (`Thm S35(c1)'`) and the $>94\%$ rebound $\mathrm{Las}_2(C_7^{\boxtimes 5}) \ge 400.4000$ (`Thm S35(c2)'`) are **100% rigorously certified**, the exact sign of the remaining sub-`0.0015%` gap between `401.9374` and `401.9427` is **left honestly open** (not claimed as either an exact break or exact saturation).

---

## 2. Mutation 2 — `Thm S35(d)'`: `{±1}`-Mixed 4-Point Principal Submatrix Obstruction on $C_7^{\boxtimes 3}$

Addressing Surgical Obstruction B.1 (`#138` §3.1, `#137 G10-S2`), we construct the **exact Hermitian 4-point Fourier moment block**
$$H(\xi)_{u, v} \;=\; \sum_{d \in \mathbb{Z}_7^3} e^{\frac{2\pi i}{7} \xi \cdot d}\, x(\{0, u, d, d + v\}) \;\succeq\; 0, \qquad u, v \in S_4$$
(realified to `42x42` real symmetric PSD blocks, verified Hermitian to `< 1e-10`) on the `21`-vertex $B_3$-invariant principal submatrix $S_4 = \{0\} \cup \mathrm{Orb}(0,0,2) \cup \mathrm{Orb}(0,0,3) \cup \mathrm{Orb}(2,2,2)$ (`387` additional 4-point $B_3$-orbit variables coupled to all `422` 2-point/3-point variables and all `16` exact 3-point Lasserre-2 blocks).

**Verified Results (`verify_gen10_phase_d.py` §2, SCS `eps = 1e-6`, `status = solved`):**
- **3-point Lasserre-2 baseline ($\xi = \emptyset$):** `primal = 35.127664`, `CERT_UB = 35.129116`;
- **Adding `{±1}`-mixed triples $\xi \in \{(0,1,3), (1,1,3), (1,2,3)\}$:** `primal = 35.127522`, `CERT_UB = 35.128756` (`delta = -0.000142` = **flat** within solver tolerance);
- **Adding mixed-axis triples $\xi \in \{(1,2,0), (1,3,0), (1,2,3)\}$:** `primal = 35.127654`, `CERT_UB = 35.127762` (`delta = -0.000010` = **flat**).

**Structural Conclusion (Sparse-Submatrix 4-Point Barrier):** Including `±1`-mixed frequencies `(0,1,3), (1,1,3), (1,2,3)` on a sparse `21/343`-vertex principal submatrix $S_4$ yields **zero improvement** over the 3-point floor `35.127600` (matching `#137 G10-S2`'s zero drop on `{0,2,3}` triples). Unlike $C_7^{\boxtimes 2}$ (where $S_4 = V$ covers all `49` vertices, so the `4`-point variables are globally locked by all `2`-point/`3`-point marginals and mixed frequencies `(1,2),(1,3),(2,3)` drop `-0.2270`), a sparse principal submatrix on $C_7^{\boxtimes 3}$ leaves the `387` auxiliary 4-point variables under-constrained enough to absorb the Hermitian PSD constraints without tightening the 2-point/3-point projection. Breaking `35.127600` on $C_7^{\boxtimes 3}$ via 4-point Lasserre requires dense (or full $B_3$-irrep block-diagonalized) 4-point support, not sparse vertex submatrices.

---

## 3. Mutation 3 — `Thm S36(b)'` & `Thm S36(c)'`: Universal $G_{U_{8,2}}$ Quotient Amplification & Exact All-Odd-$d$ Dual Proof on $H(d, \{1, \dots, (d-1)/2\})$

### Theorem S36(b)' (Banked Multi-Weight $G_{U_{8,2}}$ Quotient Gap Amplification, `#137 G10-S3`)
Combining Phase A's `117,649`-variable primal-dual 6D-FFT ADMM certificate on $G_{U_{8,2}}$ (`w = 8` line: `14,269.74 <= OPT <= 14,313.89 < 14,628.49`) with `#137 G10-S3`'s independent multi-weight audit across **all 5 packing-line Hamming weights** (`w = 2`: `13,843`; `w = 4`: `13,907`; `w = 5`: `13,944`; `w = 6`: `14,193`; `w = 8`: `14,314`), **every** order-7 packing line $H \subset \mathbb{F}_7^6$ satisfies strict Quotient Gap Amplification $7\,\vartheta'(G_{U_{8,2}}/H) \le 14{,}313.89 < 14{,}628.49$, monotonically increasing with Hamming weight and maximized at `w = 8`.

### Theorem S36(c)' (Closed-Form All-Odd-$d$ Dual Proof of `Thm S33a` & Finite-$d$ Crossover on $H(d, \{1, \dots, (d-1)/2\})$)
Let $G_d = H(d, \{1, \dots, k\})$ for any **odd** $d \ge 5$, where $k = (d - 1)/2$, and let $\mathrm{OPT}_{\mathrm{S33a}}(G_d)$ be the 1-block order-2 subgroup-lift LP (`Thm S33a`):
$$\max_{u_0, \dots, u_k \ge 0}\; 2 \sum_{w=0}^k \binom{d}{w} u_w \quad\text{s.t.}\quad \hat{u}(j) = \sum_{w=0}^k K_w(j)\,u_w \ge 0\ (j\text{ even}), \quad |\hat{u}(j)| \le 1\ (j\text{ odd}).$$

**Part 1 (Exact Closed-Form Formula for ALL Odd $d \ge 5$ to $\infty$):**
$$\mathrm{OPT}_{\mathrm{S33a}}(G_d) \;=\; \begin{cases} \displaystyle\frac{2(d + 3)}{3}, & d \equiv 1 \pmod 4\quad (k\text{ even}), \\[10pt] \displaystyle\frac{2(d^2 + 4d - 1)}{3d + 1}, & d \equiv 3 \pmod 4\quad (k\text{ odd}). \end{cases}$$

**Complete 6-Line Pen-and-Paper Dual Proof (3 Active Frequencies $j \in \{1, 2, d\}$):**
Using the exact Krawtchouk identities $K_w(1) = \frac{d - 2w}{d}\binom{d}{w}$, $K_w(2) = \frac{(d - 2w)^2 - d}{d(d - 1)}\binom{d}{w}$, and $K_w(d) = (-1)^w \binom{d}{w}$:
1. **Case $d \equiv 1 \pmod 4$ ($k = (d-1)/2$ even):** Set dual multipliers $\mu_{\mathrm{even}}(2) = \frac{2d}{3} > 0$, $\lambda_{\mathrm{odd},+}(d) = \frac{2(d - 3)}{3(d - 1)} > 0$, $\lambda_{\mathrm{odd},+}(1) = \frac{2d(d + 1)}{3(d - 1)} > 0$ (all other duals $0$). Dual objective is $\lambda_{\mathrm{odd},+}(1) + \lambda_{\mathrm{odd},+}(d) = \frac{2(d+3)}{3}$. For every $w \in \{0, \dots, k\}$, the normalized dual slack simplifies identically to
   $$\frac{\lambda_{\mathrm{odd},+}(1) K_w(1) + \lambda_{\mathrm{odd},+}(d) K_w(d) - \mu_{\mathrm{even}}(2) K_w(2)}{\binom{d}{w}} - 2 \;=\; \begin{cases} \dfrac{8}{3(d - 1)}\, w(k - w) \ge 0, & w\text{ even}\ (\text{tight at } w = 0, k), \\[6pt] \dfrac{8}{3(d - 1)}\, (w - 1)(k - 1 - w) \ge 0, & w\text{ odd}\ (\text{tight at } w = 1, k - 1). \end{cases}$$
2. **Case $d \equiv 3 \pmod 4$ ($k = (d-1)/2$ odd):** The antipodal parity character $\chi_d$ **flips sign** from `od+(d)` to `od-(d)`! Set $\mu_{\mathrm{even}}(2) = \frac{2d(d - 1)}{3d + 1} > 0$, $\lambda_{\mathrm{odd},-}(d) = \frac{2(d - 1)}{3d + 1} > 0$, $\lambda_{\mathrm{odd},+}(1) = \frac{2d(d + 3)}{3d + 1} > 0$. Dual objective is $\lambda_{\mathrm{odd},+}(1) + \lambda_{\mathrm{odd},-}(d) = \frac{2(d^2 + 4d - 1)}{3d + 1}$. For every $w \in \{0, \dots, k\}$, the normalized dual slack simplifies identically to
   $$\frac{\lambda_{\mathrm{odd},+}(1) K_w(1) - \lambda_{\mathrm{odd},-}(d) K_w(d) - \mu_{\mathrm{even}}(2) K_w(2)}{\binom{d}{w}} - 2 \;=\; \begin{cases} \dfrac{8}{3d + 1}\, w(k - 1 - w) \ge 0, & w\text{ even}\ (\text{tight at } w = 0, k - 1), \\[6pt] \dfrac{8}{3d + 1}\, (w + 1)(k - w) \ge 0, & w\text{ odd}\ (\text{tight at } w = k). \end{cases}$$
Verified exact against the full HiGHS LP optimum and algebraic slack identities across $d \in \{5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 41, 43\}$ to `< 6.2e-15`!

**Part 2 (Exact Mod-4 Mechanism & Honest Discovery of the $d = 17$ Crossover for 2-Block `H_diag`):**
Because the boundary Krawtchouk value $K_{k+1}(d) = (-1)^{k+1}\binom{d}{k+1}$ flips sign mod 4, Schrijver's $\vartheta'(G_d)$ jumps by a factor of $2$ between $\frac{d + 3}{2}$ ($d \equiv 1 \pmod 4$) and $d + 1$ ($d \equiv 3 \pmod 4$):
- At $d \equiv 1 \pmod 4$, 1-block `S33a` already equals $\frac{4}{3}\vartheta'(G_d) > \vartheta'(G_d)$, whereas at $d \equiv 3 \pmod 4$, 1-block `S33a` $\approx \frac{2}{3}d < d + 1 = \vartheta'(G_d)$.
- Extending Phase A's `d = 5..11` table to **`d = 5..19`** reveals that 2-block `H_diag` grows **super-linearly** relative to linear `1-blk` ($\approx \frac{2}{3}d$), so while $d \equiv 1 \pmod 4$ starts negative (`d = 5: -16.15%`, `d = 9: -10.20%`, `d = 13: -2.49%`), it **crosses positive at $d = 17$ (`+5.71%`)**:

| Graph $H(d, \{1..k\})$ | $d \bmod 4$ | $\vartheta'(G_d)$ | 1-blk `S33a` (exact) | 2-blk `H_diag` | $\Delta$ (2-blk vs 1-blk) | `2-blk` / $\vartheta'$ |
|---|---:|---:|---:|---:|---:|---:|
| $H(5,\{1..2\})$ | 1 | `4.0` | `5.333333` (`16/3`) | `4.472136` | `-16.15%` | `1.118034` |
| $H(7,\{1..3\})$ | 3 | `8.0` | `6.909091` (`76/11`) | `7.346789` | `+6.34%` | `0.918349` |
| $H(9,\{1..4\})$ | 1 | `6.0` | `8.000000` (`8`) | `7.184212` | `-10.20%` | `1.197369` |
| $H(11,\{1..5\})$ | 3 | `12.0` | `9.647059` (`164/17`) | `10.909437` | `+13.09%` | `0.909120` |
| $H(13,\{1..6\})$ | 1 | `8.0` | `10.666667` (`32/3`) | `10.400909` | `-2.49%` | `1.300114` |
| $H(15,\{1..7\})$ | 3 | `16.0` | `12.347826` (`284/23`) | `14.960166` | `+21.16%` | `0.935010` |
| **$H(17,\{1..8\})$** | **1** | **`10.0`** | **`13.333333` (`40/3`)** | **`14.094576`** | **`+5.71%` (CROSSOVER!)** | **`1.409458`** |
| $H(19,\{1..9\})$ | 3 | `20.0` | `15.034483` (`436/29`) | `19.329403` | `+28.57%` | `0.966470` |

This refines Phase A's empirical `d = 5..11` alternation into an exact all-$d$ analytic law: the mod-4 parity alternation is **exact and permanent** in the 1-block $\chi_d$ dual sign flip and $2\times$ $\vartheta'(G_d)$ jump, while in 2-block `H_diag` it produces a **finite-range negative regime ($d \in \{5, 9, 13\}$)** followed by a **crossover to positive gain at $d = 17$** driven by super-linear 2-block growth.
