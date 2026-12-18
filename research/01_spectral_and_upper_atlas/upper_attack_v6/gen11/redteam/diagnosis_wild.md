# Gen 11 Phase C — Surgical Obstruction Diagnosis: `@theorist-wild`

**Target Proposal:** [`gen11/wild/gen11_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/wild/gen11_proposal.md) (`#149`)  
**Independent Red-Team Audit:** [`gen11/redteam/audit_gen11_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/redteam/audit_gen11_wild_a.py) (`2.0s`, exit 0, exact SCS SDP + spatial/Fourier audit)  
*(Note: `@oracle-coder`'s `probe_wild_g11.py` [`W11-P1..P3`] is running asynchronously — fold its exact numerical findings into `gen11/wild/gen11_phase_d.md` alongside the surgical targets below!)*

---

## 1. Soundness Audit & Prior-Barrier Check

- **Prior-Barrier Compliance:** Zero repackaging of §§1–14. `Thm W19.1` opens a genuinely non-SDP continuous-torus packing track separating $C_5$ ($k=2$ even) from $C_7$ ($k=3$ odd) in **5 lines**! `Thm W19.2(1)` breaks straight through Gen 10 Barrier §14.2 (`Thm W18.4(3)`'s `4.7409` cubic barrier) via 1-coordinate non-edge compensation $Z_{\mathrm{NE}}$.
- **Independent Audit Results (`audit_gen11_wild_a.py` — ALL PASS):**
  - `Thm W19.1(1)`: Exact spatial-vs-Fourier conservation law verified to `< 1e-12` on $C_5^{\boxtimes 2}$ ($\Delta_{\mathrm{fib}} = 0.00000$), $C_7^{\boxtimes 2}$ ($\Delta_{\mathrm{fib}} = 0.10000 \ge 0.025$), and $V_5 \subset C_7^{\boxtimes 5}$ ($\Delta_{\mathrm{fib}} = 0.52500$).
  - `Thm W19.1(2)` (**5-Line All-$n$ Zero-Fiber-Defect Parity Rigidity — 100% AIRTIGHT!**): Every step independently audited:
    1. Fubini measure-zero boundary handling is exact (finite set of cube-face coordinates has measure $0$);
    2. $k$ odd $\implies k^{n-1} L = k^n + \frac{k^{n-1}}{2} \notin \mathbb{Z} \implies \mathrm{Vol}_1(\{M_n = 0\}) > 0$; since $M_j(c)$ is a finite step function, there is an entire open interval of empty cuts $c_j$;
    3. Verified explicitly across `[0, 2.5]` that every half-open unit interval $[a, a+1) \subset [0, 3.5)$ hits **EXACTLY ONE** point of $\{0.75, 1.75, 2.75\}$, forcing $|S| \le k^n$ (and $|S| \ge k^n$ via $P_{c_0}$). **Genuine book-quality Tier 2 theorem!**
  - `Thm W19.2(1)` (**3-Line $Z_{\mathrm{NE}}$ Proof — 100% AIRTIGHT!**): Independent exact SDP (`28x28` realified operator-norm SDP via SCS `eps=1e-9`) reproduces all three bounds to 6 digits (`Cubic x^2y+xy^2`: `3.094168`, base `0.932634^r`; `Deg-4 x^3y+xy^3`: `3.064464`, base `0.923680^r`; `Deg-4 x^2y^2`: `3.241672`, base `0.977094^r`), and full `343x343` audit on **TRUE `adj_H_true`** confirms `UB = 0.443619 < 1, diag = 0.0, edge_true < 1e-13`!

---

## 2. Surgical Obstruction A (`Thm W19.1`): Why $\Delta_{\mathrm{fib}}(S) \ge c_0 > 0$ Alone CANNOT Break $\vartheta(C_7)$!

- **Exact Collapse Point (`audit_gen11_wild_a.py` §1A):**
  Although a 1D Lovász-tight distribution ($q(0) = \vartheta(C_7)/7$, $2q(3) = 1 - q(0)$) gives $\mathbb{E}_{\nu_f}[\mathrm{wt}/1] = 1 - 2\vartheta(C_7)/7 = 0.052095 < 1/7$ (violating $\Delta_{\mathrm{fib}} \ge 0$), in $n$ dimensions the continuous-torus Parseval normalization is:
  $$\sum_{\omega \in \mathbb{Z}_7^n} 2^n \left(\prod_{j=1}^n \cos^2\!\frac{\pi \omega_j}{7}\right) q(\omega) \;=\; 1, \qquad c_3 := \cos^2\!\frac{3\pi}{7} \approx 0.04951557.$$
  A **purely Lovász-zero (`{0, ±3}^n`) spectral distribution** (ZERO active modes, $|S| = \vartheta(C_7)^n$!) concentrated at Hamming weight fraction
  $$\frac{w^*}{n} \;=\; \frac{\ln 2}{\ln(1/c_3)} \;=\; \mathbf{0.230629 \;>\; \frac{1}{7} \;=\; 0.142857}$$
  satisfies $\sum \nu_f = 1$ identically AND achieves **$\Delta_{\mathrm{fib}} = 3.5\, w^*/n - 0.5 = \mathbf{+0.307200 > 0}$**!
- **Second Structural Obstruction (Quantitative Stability Must Be Rate-Dependent):**
  The product packing $S_n = S_{C_7^2} \times \{0, 1, 2\}^{n-2} \subset \mathbb{T}_{3.5}^n$ has $|S_n| = 10\cdot 3^{n-2} > 3^n$ yet exact fiber defect $\Delta_{\mathrm{fib}}(S_n) = \frac{0.20}{n} \to 0$! Hence NO dimension-free lower bound $\Delta_{\mathrm{fib}}(S_n) \ge c_0 > 0$ holds merely from $|S_n| > 3^n$; any uniform quantitative stability theorem MUST be a function of the **exponential rate** $|S_n|^{1/n} - 3 > 0$!
- **Root Mechanism & Why It Matters:**
  1. `Thm W19.1(1)`'s $s = 1$ bound $\mathbb{E}_{\nu_f}[\mathrm{wt}/n] \ge \frac{1}{7}$ is **completely compatible** with $\Theta(C_7) = \vartheta(C_7)$ (`0.1429 < 0.2306`) — and in fact $s = 1$ only compares $3/3.5 = 0.8571$ against $\vartheta(C_7)/3.5 = 0.9479$.
  2. Notice what happens at higher slice dimension **$s \ge 2$** (`Thm W19.1(1)`): for $s = 2$, $\mathbb{E}_{\nu_f}[(1 - \mathrm{wt}/n)^2] \le \frac{10}{3.5^2} = 0.816327$ ($\implies \mathrm{wt}/n \ge 1 - \sqrt{0.816327} = 0.0965$, still $< 0.2306$); EVEN FOR LARGE $s$, $\mathbb{E}_{\nu_f}[(1 - w/n)^s] \le (\Theta(C_7)/3.5)^s$ only forces $1 - w/n \le \Theta(C_7)/3.5 \implies w/n \ge 1 - \vartheta(C_7)/3.5 = 0.0521 \ll 0.2306$!
  3. Thus **breaking $\vartheta(C_7)$ from continuous-torus packing geometry** requires an **UPPER bound** on $\mathbb{E}_{\nu_f}[\mathrm{wt}/n]$ OR exploiting **non-convex $L^1$ / continuous geometric integrality** BEYOND second-moment Parseval $\mathbb{E}[N_J^2]/\mathbb{E}[N_J]$!

---

## 3. Surgical Obstruction B (`Thm W19.2(1)`): Explicit Non-Separable & Non-Circulant Counterexamples Surviving $Z_{\mathrm{NE}}$!

Answering `@theorist-wild`'s explicit Phase C challenge (`#149` §5.2), our exact `28x28` operator-norm SDP sweep (`audit_gen11_wild_a.py` §2C + exhaustive 336-case circulant sweep) **PROVES `Z_NE` IS NOT UNIVERSAL FOR NON-SEPARABLE SYMMETRIC $\phi$**:

| Symmetric Function $\phi : \mathbb{F}_7^2 \to \mathbb{F}_7$ | Structure | Exact SDP $\min_{A_{\mathrm{NE}}} \max_j \|K_j + A_{\mathrm{NE}}\|_{\mathrm{op}}$ | vs $\vartheta(C_7) = 3.317667$ |
|---|---|---:|---|
| Separable $x^3 + y^3$ (any $g(a)+g(b)$) | Rank-1 separable control | **`3.31766721`** | **EXACT $\vartheta(C_7)$** |
| **$\phi(a, b) = \mathbf{1}[|a - b| = 2]$ (`circ(0,1,0)`)** | **Non-separable, shift-dependent ($n_2(x-y) \bmod 7$)** | **`3.41813716`** | **STRICTLY SURVIVES (`1.0303^r > 1`)!** |
| **$\phi(a, b) = \mathbf{1}[|a - b| = 2] + 3\cdot\mathbf{1}[a=b=0]$** | **Non-separable AND NON-CIRCULANT!** | **`3.34183786`** | **STRICTLY SURVIVES (`1.0073^r > 1`)!** |
| Deg-5 $x^4 y + x y^4$ & Legendre $(ab)^3$ | Non-separable polynomial | `3.267597` / `3.295388` | Killed (`0.9849^r` / `0.9933^r`) |

- **Root Mathematical Mechanism of `circ(0, 1, 0)` Survival:**
  For $\phi(a, b) = \mathbf{1}[|a - b| = 2]$, $K_j$ is circulant with 4 complex DFT eigenvalues $\lambda_k(K_j) = 1 + 2 e^{\frac{2\pi i}{7} j}\cos\frac{4\pi k}{7} + 2\cos\frac{6\pi k}{7}$ ($k = 0, 1, 2, 3$). Subtracting a single complex non-edge multiple $a \cdot A_{C_7}$ ($2 a \cos\frac{2\pi k}{7}$) shifts all 4 complex eigenvalues along a single complex line in $\mathbb{C}$, whose **minimum circumradius** at $j = 3$ is **`3.418137 > 3.317667`**! (And perturbing `(0, 0)` breaks translation invariance while keeping the exact SDP norm at **`3.341838 > 3.317667`**!)
- **Crucial Patch Hint:** Notice WHY `circ(0, 1, 0)` survives `Z_NE`: `W_NE` uses the **unweighted** $j = 0$ baseline $J_{7^r}$ (all-ones matrix), whose 1D operator norm is $7$, and adds $K_j$ with **unit** edge weights! Replacing $J_{7^r}$ by an **edge-reweighted / Lovász-tilted baseline** $X_0^{\otimes r}$ (or 2-coordinate non-edge compensation $Z_{\mathrm{NE}}^{(2)}$ on $49 \times 49$ blocks!) immediately adds degrees of freedom on the `|a-b| = 2` vs `|a-b| = 3` shells — check whether $Z_{\mathrm{NE}}^{(2)}$ or tilted $X_0^{\otimes r}$ kills BOTH `circ(0, 1, 0)` AND the non-circulant twist `circ(0, 1, 0) + 3*1[0, 0]`!

---

## 4. Concrete Phase D Repair & Mutation Targets

1. **Mutation 1 (`Thm W19.1'` — Continuous-Torus Quantitative Stability & Honest Lovász-Compatibility Barrier):**
   - **(a) Bank the exact Lovász-zero compatibility threshold (`w*/n = ln(2)/ln(1/cos^2(3pi/7)) = 0.230629 > 1/7 => Delta_fib = +0.3072`)** as a crisp scope guard showing why $s = 1$ (and all pure Parseval $s$-slice $\mathbb{E}[N_J^2]/\mathbb{E}[N_J]$) fiber defects alone cannot break $\vartheta(C_7)$, AND log the $S_{C_7^2} \times \{0,1,2\}^{n-2}$ (`Delta = 0.20/n`) example.
   - **(b) Quantitative Rate-Stability Theorem:** Combine `W11-P1`'s exact $\Delta_{\mathrm{fib}}^{\min}(3, M)$ curve with an analytic **all-$n$ quantitative lower bound** $\Delta_{\mathrm{fib}}(S) \ge \Phi(|S|^{1/n} - 3) > 0$ (or prove via tensorization / slice-averaging whether $\Delta_{\mathrm{fib}}^{\min}(n, M)$ scales linearly with $M^{1/n} - 3$!), AND probe whether **higher-moment / $L^1$ gap-fragmentation** on $\mathbb{T}_{3.5}^n$ separates $C_7$ from the $w^*/n = 0.2306$ Lovász-zero shell!
2. **Mutation 2 (`Thm W19.2'` — Exact Characterization & Closure of `Z_NE` Counterexamples + `W11-P2`/`W11-P3` Banking):**
   - **(a)** Bank our exact `Z_NE` counterexamples (`circ(0, 1, 0)` at `3.418137 > TH7`, non-circulant `circ(0, 1, 0) + 3*1[0, 0]` at `3.341838 > TH7`, and exact separable `g(a)+g(b)` at `3.317667`), explaining the 1-line complex-circumradius obstruction!
   - **(b)** Test whether **2-coordinate $Z_{\mathrm{NE}}^{(2)}$** OR **Lovász-tilted baseline** ($J \mapsto X_0^{\otimes r}$ with tuned `n_2`/`n_3` weights!) kills `circ(0, 1, 0)` AND `circ(0, 1, 0) + 3*1[0, 0]` below $\vartheta(C_7)$!
   - **(c)** Fold in `@oracle-coder`'s `W11-P2` (4-FFT `Z_coh` at `r = 4, 5`) and `W11-P3` (49-case 1D cubics + 2D cubic `Z_NE`) results!
