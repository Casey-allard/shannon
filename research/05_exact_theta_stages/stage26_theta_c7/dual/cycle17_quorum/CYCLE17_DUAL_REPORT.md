# Stage 26 Cycle 17 — Dual Track Certification Report (`Option 17-C`: `Thm S26-C17-1` through `Thm S26-C17-3`)

**Author:** `dual-theorist`  
**Status:** `ALL_CERTIFIED = True` (`50`-digit `mpmath.iv(50)`) & `ALL_PASS = True` (`65`-digit standalone zero-LP verifier, `0` `scipy` imports, strict `-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `Vast.ai = NO-GO`, `0` compute spent on `K17-1`/`K17-2` or bare `U-B2b`)  
**Corridor Target:** Prove exact unrestricted asymptotic Shannon capacity $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672073940954$ (certified Lean 4 corridor: `3.258840066218353 <= Theta(C_7) <= 3.317667207395`).

## Reproducible Artifacts (`dual/cycle17_quorum/`)
- Master 50-digit `mpmath.iv(50)` certifier (`3.427s`, `-B -W error`): [certify_cycle17_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle17_quorum/certify_cycle17_dual.py)
- Certified machine-readable output (`ALL_CERTIFIED = True`, includes explicit sparse primal + dual Schrijver LP certificates for all 7 `d = 4` bosses): [cycle17_dual_cert_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle17_quorum/cycle17_dual_cert_out.json)
- Standalone 65-digit zero-LP, zero-shared-code verifier (`0.542s`, `ALL_PASS = True`, `0` `scipy` imports): [verify_cycle17_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle17_quorum/verify_cycle17_dual.py)
- Cross-verified Primal inputs (read-only): [forge17b_minsumset_fq3_and_gl4_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17b_minsumset_fq3_and_gl4_bosses.json), [forge17a_option17b_tensor_stable_xray.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17a_option17b_tensor_stable_xray.json)

---

## Executive Summary & Permanent `#104` Regression Gate

- **Permanent `#104` 4-Pair Soundness Law & $M_3$ Star-Shear Regression (`mpmath.iv(50)` + `65`-digit check):**
  - Enforced `VALID_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}`.
  - On $M_3 = \begin{pmatrix}1&0&0\\1&1&0\\1&0&1\end{pmatrix}$:
    $$F(M_3, q_5) = F(M_3^{-1}, q_5) = F(M_3^T, q_{\mathrm{dual}}) = F(M_3^{-T}, q_{\mathrm{dual}}) = 0.8262262806853978\dots \neq 0.8147046884172542\dots = F(M_3^T, q_5)$$
    (four-view agreement `< 1e-45`, invalid-pair gap `> 0.0115`).
- **Cumulative Strict 4-Pair Kills (`Thm S26-C17-2`):** Replayed all **15/15** Primal `forge17b` bosses (`5` brand-new deduplicated irreducible `d = 4, 5, 6` matrices) plus **2** brand-new Dual `GL_4(F_7)` matrices (**7** deduplicated new matrices total), advancing Stage 26's deduplicated cumulative strict 4-pair kill total from `134` to **`141/141`** (`139/139` Primal-only + `2` Dual `GL_4`).
- **New All-Time `GL_4(F_7)` Schrijver Record (`Thm S26-C17-2`):** Found irreducible `C17_Dual_GL4_MaxThPrime_d4` achieving **`theta'(G_M) = 5.40465268 = 1.524726^4`** (`-3.033%` per dimension below `F_0 = 1.57241653`, `-11.59%` below `F_0^4 = 6.11322529`), beating Primal's `5.216755` and Cycle 14's `5.355504`, while **LP-free `Blade 16-A`** independently proves `m_3(M) <= 2` sharp (`238 -> 16 -> 0`), and all `7/7` `d = 4` Schrijver primal + dual LP certificates verify LP-free in `verify_cycle17_dual.py`.
- **Algebraic Discoveries (`Thm S26-C17-1` & `Thm S26-C17-3`):**
  - Exact rational Parseval duality for $F_{q_3}(M)$: $B_{\mathrm{dual}}(M) = (81/133)^d F_{q_3}(M^{-T}) \le 1$ with rational 5-point triangle-kernel measure $w_{\mathrm{dual}} = [9,4,1,0,0,1,4]/19$, $\gamma_{\mathrm{scale}}(w_{\mathrm{dual}}) = \gamma_{\mathrm{scale}}(w_{\mathrm{Fourier}}) = 13/19$ identically!
  - Exact `C_5^2` $I_5$ tensor-invariant energy: $\Phi_{q_3}(I_5) = \frac{\sqrt{85}}{9}$ ($\Phi_{q_3}(I_5)^2 = \frac{85}{81}$ exact!).
  - Exact unit cubic minimal polynomial for the purely real $\mathbb{Q}(\cos(2\pi/7))$ `{0,1}`-cube Galois 3-AP multipliers $\mu_3(k) = (1+\omega^{-k})^2(1+\omega^{2k}) = 2 + 4\cos(2\pi k/7) + 2\cos(4\pi k/7)$: **$x^3 - 3x^2 - 4x - 1 = 0$** (algebraic units of norm $+1$!).

---

## Theorem S26-C17-1 — Exact $F_{q_3}(M)$ Sumset–Energy Dichotomy, `K_4(q_3)` Audit, `rho_crit(1..8)` Ladder, & Honest Regime III Anatomy

### 1. Exact Sumset–Energy Bilinear Identity & Rational Duality (`mpmath.iv(50)`)
Let $B_1 = \{-1,0,1\} \subset \mathbb{F}_7$, $q_3(\xi) = \left(\frac{1 + 2\cos(2\pi \xi/7)}{3}\right)^2$, and $c_M(a) = |\{(u,v) \in B_1^d \times B_1^d : u + vM = a\}|$ supported on $S_M = B_1^d + B_1^d M = \mathbb{F}_7^d \setminus Z(M)$. Then:
$$F_{q_3}(M) := \sum_{\xi \in \mathbb{F}_7^d} \prod_{j=1}^d q_3(\xi_j) \prod_{j=1}^d q_3((M\xi)_j) = \frac{7^d}{9^{2d}} \sum_{a \in S_M} c_M(a)^2 \ge \frac{7^d}{|S_M|},$$
giving the unconditional Cauchy–Schwarz hole-density ceiling $\rho_0(M) = |Z(M)|/7^d \le 1 - 1/F_{q_3}(M)$.

In 1D (`iv(50)` exact to `< 1e-47`):
- $\sum_{\xi=0}^6 q_3(\xi) = \frac{7}{3}$, $F_{q_3}(I_1) = \sum_{\xi=0}^6 q_3(\xi)^2 = \frac{133}{81} \approx 1.6419753086$, $F_{q_3}(2 I_1) = \frac{91}{81} \approx 1.1234567901$.
- Setting $g(u) = c_{B_1}(u)/\sqrt{19}$ with $c_{B_1} = [3,2,1,0,0,1,2]$ gives the exact rational probability measure $w_{\mathrm{dual}} = g^2 = \frac{1}{19}[9,4,1,0,0,1,4]$, whose unitary DFT is $\tilde{g}(\xi) = \frac{9}{\sqrt{133}} q_3(\xi)$ ($w_{\mathrm{Fourier}} = \tilde{g}^2 = \frac{81}{133} q_3^2$). By Parseval:
  $$B_{\mathrm{dual}}(M) := \sum_{u \in \mathbb{F}_7^d} g^{\otimes d}(u)\, g^{\otimes d}(u M) = \left(\frac{81}{133}\right)^d F_{q_3}(M^{-T}) \le 1.$$

### 2. `Thm S26-C13-1` Lemmas 1–3 Contraction Audit (`iv(50)`) & Honest Gap Disclosure
All three normalized $q_3$ measures satisfy `Thm S26-C13-1` Lemmas 1–3 unconditionally across 100% of $\mathrm{GL}_d(\mathbb{F}_7)$:

| Measure | $K_4$ | $H_2^{\mathrm{lb}} = \ln(7/K_4)$ | $H_1$ | Gap $H_2^{\mathrm{lb}} - H_1$ | $c_*$ (`best beta`) | $\gamma_{\mathrm{scale}}$ (`argmax c,b`) | $c_{\mathrm{univ}}^{(8r)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $w_{\mathrm{dual}} = [9,4,1,0,0,1,4]/19$ | `1.530782` | `1.520132` | `1.319946` | **`+0.200186`** | `0.025877` (`0.398`) | **`13/19 = 0.684211`** (`2, 0`) | `2.874e-4` |
| $w_{\mathrm{Fourier}} = \frac{81}{133} q_3^2$ | `2.168822` | `1.171726` | `0.981519` | **`+0.190207`** | `0.019122` (`0.398`) | **`13/19 = 0.684211`** (`2, 0`) | `2.124e-4` |
| $w_{L^1} = \frac{3}{7} q_3$ | `1.419753` | `1.595427` | `1.385858` | **`+0.209569`** | `0.020316` (`0.398`) | `0.818841` (`2, 1`) | `1.240e-4` |

- **Honest Mathematical Scope:** `Thm S26-C13-1` strictly contracts $B_{\mathrm{dual}}(M) \le e^{-c_{\mathrm{univ}} d}$, pushing $F_{q_3}(M)$ strictly below the trivial $(133/81)^d$ ceiling to `(1.641503)^d`. Because $133/81 > 1$, single-step `C13-1` contraction alone **does NOT** push $F_{q_3}(M)$ below `1.000^d` — consistent with the fact that `EF53^{\oplus d/2}` achieves $F_{q_3} = (9653/6561)^{d/2} = 1.212959^d \in (1, 1.641503)^d$.
- **Exact Random $\mathrm{GL}_r(\mathbb{F}_7)$ First Moment:** Averaging uniformly over $\mathrm{GL}_r(\mathbb{F}_7)$ yields the exact identity $\mathbb{E}_{M \in \mathrm{GL}_r}[F_{q_3}(M) - 1] = \frac{((7/3)^r - 1)^2}{7^r - 1} < (7/9)^r$ (certified for $r = 2, 3, 4, 5, 6, 10$ in `iv(50)`).

### 3. Exact `rho_crit(k = 1..8)` Cubing-Threshold Ladder (`iv(50)`)
With exact $m_3/d = \frac{2R(\vartheta)-1}{1-R(\vartheta)} = 0.6061939119\dots$ at $\vartheta(C_7)$, the $k$-step cubing hole-density threshold $\rho_{\mathrm{crit}}(k)^d$ satisfies:

| $k$ | $(2k+3)^{m_3/d}$ | Unrestricted $\rho_{\mathrm{unres}}(k)$ ($3^k$) | $> 7/9$? | Symmetric-Cube $\rho_{\mathrm{sym}}(k)$ ($\frac{3^{k+1}-1}{2}$) | $> 7/9$? |
|---:|---:|---:|:---:|---:|:---:|
| 1 | `2.652492` | `0.378302` | False | `0.482368` (`4`) | False |
| 2 | `3.252853` | `0.595967` | False | `0.698851` (`13`) | False |
| **3** | **`3.788501`** | **`0.787453`** | **True** | **`0.851043`** (`40`) | **True** |
| 4 | `4.279964` | `0.902874` | True | `0.933890` (`121`) | True |
| 5 | `4.738699` | `0.959207` | True | `0.972579` (`364`) | True |
| 6 | `5.171847` | `0.983701` | True | `0.989099` (`1093`) | True |
| 7 | `5.584152` | `0.993687` | True | `0.995786` (`3280`) | True |
| 8 | `5.979005` | `0.997606` | True | `0.998403` (`9841`) | True |

*Honest note:* For every fixed $k$, $\rho_{\mathrm{crit}}(k)^d$ is an **exponentially decaying** hole-density ceiling ($\rho_{\mathrm{crit}}(k) < 1$), NOT a constant-density ceiling.

### 4. Honest Explicit Regime III Witness (`1 + 7^{-o(d)} <= F_{q_3} <= 7^{o(d)}`) & Kronecker Resolution
**Regime III is genuinely non-empty:** for `EF53` ($d=2$, $|S| = 41$, $\sum c^2 = 197$, exact rational $F_{q_3}(\mathrm{EF53}) = 9653/6561 = 1.4712696235\dots = 1.212959^2$), the explicit family
$$M_d = \mathrm{EF53}^{\oplus t} \oplus M_{\mathrm{dense}}^{(d - 2t)}, \qquad t = \lfloor \sqrt{d} \rfloor,$$
has $F_{q_3}(\mathrm{EF53}^{\oplus t}) = 1.471270^{\lfloor\sqrt{d}\rfloor} = 7^{o(d)}$ (`d=9`: `3.1848` = `1.1374^9`; `d=25`: `6.8938` = `1.0803^{25}`; `d=100`: `47.5251` = `1.0394^{100}`), while driving the sumset fraction $|S_{M_d}|/7^d \le (41/49)^{\lfloor\sqrt{d}\rfloor} \to 0$ (`0.5858 -> 0.4101 -> 0.1682 -> 0`). Therefore, global $F_{q_3}(M) = 7^{o(d)}$ alone cannot exclude sublinear-block Regime III mixtures. **Resolution:** Kronecker multiplicativity of Schrijver $\vartheta'(G_M)$ peels off every low-dimensional block — every `EF53` block pays only $\sqrt{\vartheta(\overline{C_7})} = 1.45255508 < 1.57241653 = F_0$ (`-7.623%`), and Cycle 15 `Thm S26-C15-2` unconditionally seals ALL $\mathrm{GL}_{\le 3}(\mathbb{F}_7)$ blocks at $\le 1.498574 < F_0$, reducing Regime III to irreducible high-dimensional blocks!

---

## Theorem S26-C17-2 — `GL_4(F_7)` Schrijver Frontier (`5.404653 < 6.113225`) & Complete Raw Replay of All 17 Cycle 17 Bosses (`141/141` Cumulative Kills)

Exact 50-digit `GL_4(F_7)` target ceiling: $F_0^4 = (\vartheta(C_7)^2/7)^4 = 6.113225288818155\dots$ ($F_0 = 1.5724165284\dots$).

| Matrix (`name`) | $d$ | New? | Irred? | $\|S_M\|$ ($\|S\|^{1/d}$) | $\|Z(M)\|$ | $F_{q_3}(M)$ | Exact 4-Pair $F < 1$ | $\beta(Z)$ | $T_3/\mathrm{DC}$ | Schrijver $\vartheta'(G_M)$ (LP-free cert) | `Blade 16-A` (`max\|Z_u\|, max\|Z_uv\|`) |
|---|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|---|---|
| **`C17_Dual_GL4_MaxThPrime_d4`** | 4 | **Yes** | **Yes** | 2,163 (`6.8197`) | 238 | `1.466981` | `0.382749` | `0.6123` | `1.2812` | **`5.40465268` (`1.524726^4`, `-3.033%`, `47` cuts)** | **`16, 0` (`m_3 <= 2`)** |
| **`C17_Dual_GL3minS229_oplus_2`** | 4 | **Yes** | No | **1,603 (`6.3275`)** | 798 | `2.071599` | `0.546209` | `0.8057` | `1.4822` | **`3.31766721` (`1.349610^4`, `-14.170%`, `2` cuts)** | **`0, 0` (`m_3 <= 1`)** |
| `EF53_Block_d2` | 2 | No | Yes | 41 (`6.4031`) | 8 | `1.471270` | `0.710303` | `0.9010` | `1.5312` | — | `0, 0` (`m_3 <= 1`) |
| `EF53_BlockDiag_d4` | 4 | No | No | 1,681 (`6.4031`) | 720 | `2.164634` | `0.504530` | `0.4104` | `1.1003` | `4.45174664` (`1.452555^4`, `-7.623%`, `4` cuts) | `392, 0` (`m_3 <= 2`) |
| `C14_Crown_Irred_d4` | 4 | No | Yes | 2,183 (`6.8354`) | 218 | `1.474789` | `0.375167` | `0.7485` | `1.6209` | `4.45174664` (`1.452555^4`, `-7.623%`, `27` cuts) | `4, 0` (`m_3 <= 2`) |
| `C15_SA_d4_REC` | 4 | No | Yes | 2,241 (`6.8803`) | 160 | `1.291619` | `0.369502` | `0.7102` | `1.5358` | `5.21675475` (`1.511298^4`, `-3.887%`, `30` cuts) | `6, 0` (`m_3 <= 2`) |
| **`C17_Irred_MaxZ_d4`** | 4 | **Yes** | **Yes** | 1,967 (`6.6596`) | 434 | `1.757019` | `0.390951` | `0.7212` | `1.3749` | `4.80241463` (`1.480352^4`, `-5.855%`, `40` cuts) | **`16, 0` (`m_3 <= 2`)** |
| **`C17_Irred_RegimeIII_d4`** | 4 | **Yes** | **Yes** | 2,049 (`6.7280`) | 352 | `1.452925` | `0.387760` | `0.6871` | `1.3192` | `5.17839646` (`1.508512^4`, `-4.064%`, `51` cuts) | **`18, 0` (`m_3 <= 2`)** |
| `C15_d5_SkewCirc_REC` | 5 | No | Yes | 16,157 (`6.9450`) | 650 | `1.282429` | `0.265360` | `0.4065` | `0.9553` | — | `maxZu = 10` |
| `C14_IrredShear_d5_n12` | 5 | No | Yes | 15,697 (`6.9050`) | 1,110 | `1.521144` | `0.292246` | `0.7513` | `1.4696` | — | `maxZu = 20` |
| **`C17_Irred_MaxZ_d5`** | 5 | **Yes** | **Yes** | 14,497 (`6.7960`) | 2,310 | `1.621135` | `0.274947` | `0.6824` | `1.3143` | — | `maxZu = 710` |
| **`C17_Irred_RegimeIII_d5`** | 5 | **Yes** | **Yes** | 15,817 (`6.9155`) | 990 | `1.321434` | `0.266774` | `0.5770` | `1.3537` | — | `maxZu = 86` |
| `EF53_BlockDiag_d6` | 6 | No | No | 68,921 (`6.4031`) | 48,728 | `3.184761` | `0.358369` | `0.2487` | `1.0334` | — | — |
| `EF53_Rank1Chain_d6` | 6 | No | Yes | 85,481 (`6.6371`) | 32,168 | `2.505357` | `0.282492` | `0.6033` | `1.1593` | — | — |
| `C14_ShearCoupled_d6` | 6 | No | Yes | 87,813 (`6.6669`) | 29,836 | `1.914976` | `0.245862` | `0.6822` | `1.2383` | — | — |
| `C15_d6_SkewCirc_REC` | 6 | No | Yes | 105,273 (`6.8715`) | 12,376 | `1.422215` | `0.199261` | `0.2564` | `1.0808` | — | — |
| **`C17_Irred_MaxZ_d6`** | 6 | **Yes** | **Yes** | 115,343 (`6.9769`) | 2,306 | `1.239521` | `0.174176` | `0.7464` | `1.7437` | — | **`maxZu = 6`** |

Key takeaways:
1. **New All-Time `GL_4(F_7)` Record (`C17_Dual_GL4_MaxThPrime_d4`):** $M = \begin{pmatrix}1&2&6&0\\2&0&0&1\\4&2&4&2\\2&5&6&1\end{pmatrix}$ achieves $\vartheta'(G_M) = 5.40465268 = 1.524726^4$ (`-3.033%` below $F_0$), verified LP-free from its 47-cut dual certificate (`max f_on_Z < 1e-5`, primal PSD `min_fft >= -1e-8`). Even here, `Blade 16-A` proves `m_3 <= 2 < 4 * 0.606194 = 2.4248` LP-free (`238 -> 16 -> 0`)!
2. **Reducible Minimum-Sumset Discovery (`C17_Dual_GL3minS229_oplus_2`):** `GL3_minS_229 \oplus [2]` achieves $|S_M| = 1,603 < 1,681 = \mathrm{EF53}^2$ (`6.3275^4 < 6.4031^4`) yet collapses to exact $\vartheta'(G_M) = \vartheta(C_7) = 3.31766721$ (certified by just **2** dual cuts!) with `m_3 <= 1` (`max|Z_u| = 0`), confirming `EF53^2` is NOT even the global minimum sumset among reducible `GL_4` matrices while `theta'(G_M)` remains strictly suppressed!
3. **Deduplicated Cumulative 4-Pair Kills:** All `17/17` matrices match `forge17b` to `< 1e-10` on `|S|`, `|Z|`, `F_{q_3}`, `beta`, `T_3/DC`, and `theta'`, with `7` brand-new deduplicated matrices (`5` Primal `forge17b` + `2` Dual `GL_4`) verified against all `187` unique Cycle 1–16 matrices $\implies$ **`141/141` cumulative Stage 26 strict 4-pair kills** (`139/139` Primal-only).

---

## Theorem S26-C17-3 — `K17-1` & `K17-2` `iv(50)` Seals + Tensor-Invariant `17-B2` Nonlinear Cross-Lift

1. **`K17-1` Seal (3-Line Tensor-Power Blowup + `F9-Qw` Mirror-Atom, `iv(50)`):**
   - For ANY non-constant nonnegative profile $Y \ge 0$ with $\mathbb{E}[Y] = 1$, $r_2 = \mathbb{E}[Y^2] > 1$ and strict Jensen gives $r_6 = \mathbb{E}[Y^6] > r_2^3$; hence on tensor powers $C_0^{\boxtimes k}$, $m_2(C_0^{\boxtimes k}) = r_2^k - 1 \to \infty$ and $m_6 / (15 m_2^3) \sim \frac{1}{15} (r_6/r_2^3)^k \to \infty$ exponentially.
   - Certified on `EF[5,3]_7` (`d=5`, `|C|=343`, $H = \begin{pmatrix}1&0&1&1&1\\0&1&2&1&4\end{pmatrix}$):
     - Lovász kernel $Y_{\mathrm{Lov}}$: $r_2 = 1.005654632647\dots > 1$, $r_6 / r_2^3 = 1.067947415482\dots > 1$.
     - Ternary-ball kernel $Y_{B_1}$: $r_2 = 1.071296719673\dots > 1$, $r_6 / r_2^3 = 1.898597390575\dots > 1$.
   - Certified `F9-Qw` Mirror-Atom ($Y = 1 + \cos\theta \in [0, 2]$): exact $m_2 = 1/2$, $m_6 = 5/16$, $m_6/(15 m_2^3) = 1/6$ exact!
   - *(Note: Primal `#277` simultaneously sealed 1-point Subcube-Kraft $P_x(1/2) < 7/8$ via greedy binary $\beta$-expansion in base $2\cos(\pi/7)$ achieving $0 < 1 - P_x(t_1) < t_1^n$, confirming bare 1-point `U-B2b` remains closed.)*
2. **`K17-2` Seal (Circulant 3-Tensor CVZ Diagonal Balancing, `iv(50)`):**
   - By $\mathbb{Z}_7$ cyclic translation invariance, EVERY $\mathbb{Z}_7$-circulant 3-tensor has uniform coordinate degrees across all 3 legs (`T_ind3`: support `133`, leg degree `19`; `T_adj3`: support `147`, leg degree `21`; `T_clq3`: support `49`, leg degree `7`; all flattening rank `7`), so the uniform distribution on $\mathrm{supp}(T)$ has uniform marginals $(1/7, \dots, 1/7)$, forcing CVZ diagonal-balanced functional $F_{(1/3,1/3,1/3)}(T) = \exp(\ln 7) = 7$ identically!
3. **`Option 17-B2` Tensor-Invariant Nonlinear Cross-Lift (`iv(50)`):**
   - **`EF[5,3]_7` (`d=5`, `|C|=343`):** $\Phi_{q_3}(\mathrm{EF}[5,3]_7) = 1.013869258490\dots$ (exact spatial == 49-dual-word Parseval `< 1e-45`), $\Phi_{\mathrm{Lov}}(\mathrm{EF}[5,3]_7) = 1.001128377184\dots$ — matching Primal `forge17a` to `> 12` digits!
   - **$C_5$ Exact Tensor-Invariance Controls (`I_5` vs `I_5 \boxtimes I_5`):**
     $$\Phi_{q_3}(I_5)^2 = 1 + 4\cdot\frac{\phi^2}{9}\cdot\frac{\phi^{-2}}{9} = \frac{85}{81} \implies \Phi_{q_3}(I_5) = \Phi_{q_3}(I_5 \boxtimes I_5) = \frac{\sqrt{85}}{9} = 1.024393828588\dots, \qquad \Phi_{\mathrm{Lov}}(I_5) = \Phi_{\mathrm{Lov}}(I_5 \boxtimes I_5) = 1 \text{ exact!}$$
   - **Purely Real $\mathbb{Q}(\cos(2\pi/7))$ `{0,1}`-Cube Galois 3-AP Multipliers:**
     $$\mu_3(k) = (1 + \omega^{-k})^2(1 + \omega^{2k}) = 2 + 4\cos\!\left(\frac{2\pi k}{7}\right) + 2\cos\!\left(\frac{4\pi k}{7}\right) \in \mathbb{R} \quad (\text{imag} < 10^{-47}),$$
     taking exact values `[8.0, +4.048917339522, -0.692021471630, -0.356895867892]` (Parseval sum $= 14$ exact), where $\{\mu_3(1), \mu_3(2), \mu_3(3)\}$ are **algebraic units of norm $+1$** satisfying the exact minimal cubic:
     $$x^3 - 3x^2 - 4x - 1 = 0 \qquad (\text{verified to } < 10^{-58} \text{ in 65-digit arithmetic}).$$
