# p1_sl_w1 — Flat vs Contracting Dichotomy on Vrana $\Delta(\mathcal{G}, \le)$

- **Pod:** `pod1_transplant` / **Subteam:** `spectral_limits`
- **Status:** `computer-assisted (exact arithmetic)` + `proved (written proof)` + `numerical` (not a candidate: `is_candidate = false`, `gate_passed = false`)
- **Files:** [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json), `README.md`
- **Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -u -W error script.py` (33 s, exit 0, zero warnings)

## 1. Closed-Bucket Attestation (Buckets 1–28)

- **Closest buckets:** Bucket 1 (`Volume / Nonnegative Packing` — $\bar\chi_f$), Bucket 3 (`Hilbert-Space / PSD / Orthogonal Rep` — $\vartheta$, Petz–Rényi), Bucket 4 (`Banach-Space / Operator-Norm Extensions`), Bucket 10 (`Non-Self-Dual Matrix Cones`), Bucket 13 (`Schatten-p Pinching & l_p-Bessel`), Bucket 16 (`Fractional / Non-Commutative Haemers H_f^F`).
- **Result:** No new spectral point below $\vartheta(C_7)$ was constructed. Every concrete non-Hilbert interpolation curve tested here is either killed by Gate 1/2, killed by complement duality ($C_7 \cdot \overline{C_7} < 7$ or $D(P_\lambda) < 0$), killed by Vrana `(P3)` normalization, or remains $\ge \vartheta(C_7)$. The exact 10-row subspace-rank certificate for $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}) = 7/3$ sharpens and explicitly certifies Bucket 16.

## 2. Exact Vrana Co-Homomorphism Poset (`proved (computer-assisted, exact witness maps)`)

Under Vrana's co-order $G \le H \iff \exists$ graph homomorphism $\varphi : \overline{G} \to \overline{H}$ on $\{K_2, P_6, C_5, C_7, \overline{C_7}, C_9, \mathrm{Pet}\}$ (all 42 ordered pairs solved by exact backtracking; zero equivalence pairs):

- **Exact Hasse covers:** $K_2 < \overline{C_7} < C_5 < P_6 < C_7$, and $C_7 < C_9$, $C_7 < \mathrm{Pet}$ (with $C_9$ and $\mathrm{Pet}$ **incomparable**). The complement anchor $\overline{P_6}$ satisfies $K_2 < \overline{P_6} < \overline{C_7}$.

| Graph | $n$ | $\alpha$ | $\omega$ | $\vartheta$ | $\bar\chi_f$ | $\mathcal{H}_f^{\mathbb{F}}$ (exact / A21.2 LB) |
|---|---:|---:|---:|---:|---:|---:|
| $K_2$ | 2 | 1 | 2 | 1.000000 | 1.000000 | 1.0000 (exact) |
| $\overline{C_7}$ | 7 | 2 | 3 | 2.109916 | $7/3$ | $7/3$ (exact; 10-row cert below) |
| $C_5$ | 5 | 2 | 2 | $\sqrt{5}$ | 2.500000 | 2.5000 (exact, A21.2) |
| $P_6$ | 6 | 3 | 2 | 3.000000 | 3.000000 | 3.0000 (exact) |
| $C_7$ | 7 | 3 | 2 | 3.317667 | 3.500000 | 3.5000 (exact, A21.2) |
| $C_9$ | 9 | 4 | 2 | 4.360090 | 4.500000 | 4.5000 (exact, A21.2) |
| $\mathrm{Pet}$ | 10 | 4 | 2 | 4.000000 | 5.000000 | $\ge 4.0000$ (A21.2; $\Theta = 4$, $\mathrm{rk}_{\mathbb{R}}(I-A)=5$) |

Notice $C_9$ and $\mathrm{Pet}$ flip order between $\vartheta$ ($\mathrm{Pet}=4 < 4.360=C_9$) and $\bar\chi_f$ ($\mathrm{Pet}=5 > 4.5=C_9$).

## 3. Exact $P_6 \to u_7$ Curves, Directional Derivatives & Polymatroid Proofs

Along $P_\lambda = (1-\lambda) u_{\{0..5\}} + \lambda \delta_6$ ($\lambda \in [0,1]$, with $P_0 = u_{P_6}$ and $P_{1/7} = u_7$):

- **Fractional clique cover $\bar\chi_f$ (`proved (written + LP-verified)`):**
  - On $C_7$ for $\lambda \in [0, 1/4]$: $F_{\bar\chi_f}(C_7, P_\lambda) = (1-\lambda)\log_2 3 - \lambda + h(\lambda)$ (exact, $a_6^* = 2\lambda$).
  - On $\overline{C_7}$ for $\lambda \in [0, 1/5]$: $F_{\bar\chi_f}(\overline{C_7}, P_\lambda) = 1 - \lambda\log_2 6 + h(\lambda)$ (exact, $a_6^* = 3\lambda$, hitting the edge facet $a_0 + a_6 = 1$ at $\lambda = 1/5$; breaks cleanly at $\lambda = 0.3$ where LP gives `1.134511` vs `1.105802`).
  - Exact complement-splitting defect on $[0, 1/5]$: $D_{\bar\chi_f}(P_\lambda) = h(\lambda) - \lambda\log_2 6$ (equals $0$ at $\lambda=0$ and $\log_2(7/6) = 0.222392$ at $\lambda=1/7$).
- **Fractional Haemers $\mathcal{H}_f^{\mathbb{F}}$ (`proved (exact 10-row rational certificate)`):**
  - Submodular polymatroid + block-diagonal superadditivity + Thm A21.2 LP locks $\min r(V) = 7/2$ on $C_7$ and $\min r(V) = 7/3$ on $\overline{C_7}$.
  - Verified exact 10-row dual certificate on $\overline{C_7}$ (3 instances of Thm A21.2 at $(0,2),(0,5),(3,5)$, 3 submodularity rows, 4 monotonicity rows) yields $-6\,r(V) \le -14 \implies \mathcal{H}_f^{\mathbb{F}}(\overline{C_7}) \ge 7/3$ over every field, skew field, and $\mathrm{II}_1$ factor (matching $\bar\chi_f(\overline{C_7}) = 7/3$ identically).
- **Lovász $\vartheta$ (`numerical`, CLARABEL SDP, Marton split exact to $<10^{-5}$):**
  - At $\lambda = 1/7$: $dF/d\lambda = 0$ (envelope theorem and finite difference agree to $\sim 10^{-6}$); second derivatives $F_\vartheta''(C_7, 1/7) = -7.7360$ (`65.66%` of $H'' = -11.7820$) and $F_\vartheta''(\overline{C_7}, 1/7) = -4.0487$ (`34.36%` of $H''$).
  - As $\lambda \to 0^+$ ($\lambda \in [10^{-5}, 10^{-3}]$): both $C_7$ and $\overline{C_7}$ exhibit the exact $\frac{1}{2}\lambda\log_2(1/\lambda)$ singularity ($a_6^* \sim c\,\lambda^{1/2}$):
    - $C_7$: $a_6^*/\sqrt{\lambda} \to 1/\sqrt{6} \approx 0.408248$ (`0.4113` at $\lambda=10^{-5}$); 2-term fit `c_log = 0.5238`, `c_lin = +0.0882`, `resid = 1.08e-6`.
    - $\overline{C_7}$: $a_6^*/\sqrt{\lambda} \to \sqrt{6} \approx 2.449490$ (`2.4229` at $\lambda=10^{-5}$); 2-term fit `c_log = 0.4765`, `c_lin = -1.2337`, `resid = 1.07e-6`.
    - Their product satisfies $a_6^*(C_7) a_6^*(\overline{C_7}) / \lambda \to 1$ (`0.9966` at $\lambda = 10^{-5}$), matching Marton splitting $h(\lambda) = \lambda\log_2(1/\lambda) + O(\lambda)$.
- **Petz–Rényi / Lovász umbrella continuum (`numerical`, fixed optimal umbrella $M_{\mathrm{lov}}$):**
  - On $C_7$ at $u_7$: $S_1 = 2.203915$ ($4.6073$), $S_2 = 2.114966$ ($4.3318$), $S_4 = 2.008558$ ($4.0238$), $S_\infty = 1.730169$ ($3.317667$).
  - On $\overline{C_7}$ at $u_7$: $S_1 = 1.524089$ ($2.8761$), $S_2 = 1.461983$ ($2.7549$), $S_4 = 1.352714$ ($2.5539$), $S_\infty = 1.077186$ ($2.109916$).
  - On $C_5$ at $u_5$: $S_1 = 1.544732$ ($2.9175$), $S_2 = 1.503133$ ($2.8346$), $S_4 = 1.424826$ ($2.6848$), $S_\infty = 1.160964$ ($\sqrt{5}$).

*(Note: in `output.json`, `L-BFGS-B` stopped slightly shy of `M_lov` at the PSD barrier, so `umbrella_fixed_*` gives the tighter verified upper bound matching `cycle8` Theorem B8.2.)*

## 4. Tangent Cone, Boundary Faces & Flat-vs-Contracting Dichotomy

In the 8-coordinate projected Vrana cone (`K_2, P_6, Pbar_6, C_5, C_7, Cbar_7, C_9, Pet`) with universal pins `K_2=0, P_6=log2 3, Pbar_6=1`:

- **At $\vartheta$:** active faces are `comp_C7_Cbar7`, `comp_C5_self`, `lb_Pet_alpha4`. Tangent cone forces any beating direction $d[F(C_7)] < 0$ to obey:
  $$d[F(\overline{C_7})] \ge -d[F(C_7)] > 0,\qquad d[F(C_5)] \ge 0,\qquad d[F(\mathrm{Pet})] \ge 0.$$
- **At $\bar\chi_f$ (and $\mathcal{H}_f^{\mathbb{F}}$):** active faces are the 5 upper bounds `ub_*_cbf`; both jumps equal $\log_2(7/6) = 0.222392$ (defect $D = 0.222392$).
- **Normalized concavity fraction** $\kappa_\phi(G, \lambda) := \frac{F_\phi(G, P_\lambda) - (1-\lambda)F_\phi(G, u_S)}{h(\lambda)} \in [0, 1]$ satisfies $\kappa_\phi(C_7, 1/7) + \kappa_\phi(\overline{C_7}, 1/7) = 1 + D_\phi(u_7)/h(1/7) \ge 1$:
  - $\vartheta$: `j = +0.145207` ($\kappa = 0.628100$), `jbar = +0.077186` ($\kappa = 0.371900$), sum $= 1.000000$.
  - $\bar\chi_f$: `j = +0.222392` ($\kappa = 0.758554$), `jbar = +0.222392` ($\kappa = 0.617317$), sum $= 1.375871$.
  - **Flat vs contracting dichotomy:** Any beating point $\phi(C_7) < \vartheta(C_7)$ must be **strictly flatter** than $\vartheta$ in entropy on $C_7$ ($j < +0.145207$, $\kappa < 0.628100$, i.e., corner $C_\phi(C_7) \supsetneq \mathrm{TH}(\overline{C_7})$ expands) and **strictly contracting** in corner geometry on $\overline{C_7}$ ($C_\phi(\overline{C_7}) \subsetneq \mathrm{TH}(C_7)$, $\bar j > +0.077186$, $\kappa > 0.371900$). At $3.25884$, `jbar = +0.102996` is a **forced lower bound** (not an upper bound), confirming the `theory_audit.md` correction to map §4.

## 5. Concrete Non-Hilbert Interpolation Curves (`killed` / `numerical`)

1. **Vrana log-convex mixture & negative extrapolation** ($F_t = (1-t)F_\vartheta + t F_{\bar\chi_f}$): for $t \ge 0$, valid spectral point with $C_7 \ge \vartheta(C_7)$; for every $t < 0$, killed by both Gate 2 ($C_5 < \sqrt{5}$) and complement duality ($C_7 \cdot \overline{C_7} < 7$).
2. **Differential asymmetric extrapolation** ($t_{C_7} < 0, t_{\overline{C_7}} > 0$ tuned so $C_7 \cdot \overline{C_7} = 7$ at $u_7$): immediately **killed** by Vrana Prop. 4.2 complement splitting at $\lambda = 0.05$ (`D = -0.000052` at $t_7=-0.05$ down to `-0.000346` at $t_7=-0.33$).
3. **Elementwise $p$-mean corner interpolation** ($p \in \{-1, 0, 0.5, 1, 2\}$ between $\mathrm{TH}(\overline{G})$ and $\mathrm{VP}(G)^\circ$): every tested $(p, t>0)$ violates Gate 2 ($C_5 < \sqrt{5}$), $C_5^{\boxtimes 2}$ $I_5$-mass ($>1$, e.g. `1.0436`–`1.0500` at $t=0.2$), and $C_7 \boxtimes \overline{C_7}$ diagonal $I_7$-mass (`1.0303`–`1.0335`).
4. **Non-Shannon Rényi-$\alpha$ entropy on $\mathrm{TH}(\overline{G})$** ($\alpha \in \{0.5, 0.75, 1.0, 1.5, 2.0\}$): leaves uniform values unchanged at $\vartheta$ and breaks Vrana `(P3)` on $\overline{K_2}$ at $p=0.2$ for every $\alpha \ne 1$ (`+0.0807` at $\alpha=0.5$ to `-0.4000` at $\alpha=2.0$).
5. **Linear-in-$h(\lambda)$ matched-curvature ansatz:** differs from true $F_\vartheta(G, P_\lambda)$ by up to `0.012752` bits on both $C_7$ and $\overline{C_7}$ because $F_\vartheta$ carries the $\frac{1}{2}\lambda\log_2(1/\lambda)$ singularity rather than $1\cdot\lambda\log_2(1/\lambda)$.
6. **Crossed $(t, s)$ anti-blocking corner homotopy** ($C_t(C_7)$ expanding, $C_s(\overline{C_7})$ contracting, pinned to $C_7 \cdot \overline{C_7} = 7$): scalar/low-power $I_m$ masses stay $\le 1$ down to `3.25884` (`C7sq_I10 = 0.94162`, `Cbar7sq_I4 = 0.86694`), demonstrating only that scalar projection leaves the window open — no all-power `(C2)`-compatible family exists yet.
