# `r2_p1g3_lead` — Synthesis of Pod 1 `g3_growing_level_algebra` (`r2_p1g3_w1..w5`)

**Pod:** `pod1_transplant` / **Subteam:** `g3_growing_level_algebra`  
**Verdict:** `is_candidate: false`, `gate_passed: false` (no Gate v8 Species 1/2 candidate produced by any worker or lead; certified $\Theta(C_7)$ corridor unchanged at `[3.258840066218353, 3.3176672073940954]`).  
**Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py` (`31.11 s`, writes `output.json`, zero warnings).

---

## 1. Core Synthesis: Growing-Level Feasibility vs. Bucket 27's Fixed-$k$ Kill

Bucket 27 (`MASTER_OBSTRUCTION_MAP_2026-12-20.md` §2 line 46, §6 E1) claimed that vertex-transitivity + $\vartheta(\overline{N}(0)) \ge (1 - (3/7)^d)\vartheta(C_7)^d$ (`8.985237, 33.642745, 117.065010` at $d=2,3,4$) implies $\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d \ge 1 - O(k(3/7)^d) \to 1$ for every fixed $k$. Our five workers plus independent lead certification **sharply split** what is proved, what is killed, and what remains an open proof gap:

1. **What IS rigorously proved (pure uncoupled vertex conditioning):**
   - For any vertex-transitive $G$ ($n = |V|, m = |N[v]|$) and any $S \in \mathcal{I}(G)$ of size $k - 1$, `w5` Theorem 1 proves the exact two-sided sandwich:
     $$F_{\mathrm{cond}}(G, k) := (k - 1) + \vartheta(G)\max\!\left(0,\; 1 - (k-1)\frac{m}{n}\right) \le |S| + \vartheta(G - N[S]) \le \vartheta(G).$$
   - On $C_7^{\boxtimes d}$, `w5` Theorem 2 proves beating $F_{\mathrm{del}}(d, k) = \vartheta^d(1 - (k-1)(3/7)^d)$ or $F_{\mathrm{cond}}(d, k)$ at *any* constant rate $\vartheta(C_7) - \varepsilon$ forces **$k(d) \ge (1 - o(1))(7/3)^d$** (sharp leading constant $1$; random $S$ forces $\Omega(d(7/3)^d)$). Every sub-threshold schedule ($O(1)$, $\lceil c\ln d\rceil$, $d$, $\mathrm{poly}(d)$, $2^d$, $\lfloor 2.3^d\rfloor$) gives $F_{\mathrm{del}}(d, k(d))^{1/d} \to \vartheta(C_7)$.

2. **What Bucket 27's deletion argument does NOT prove (coupled $\vartheta_3^{S_3}$ & $\vartheta_k$):**
   - **Direction-of-inequality gap (`w1`, `w5`):** On vertex-transitive graphs, $1 + \vartheta(G - N[0])$ is an **upper** bound on coupled $S_3$-symmetric Terwilliger $\vartheta_3^{S_3}(G)$ (from $t^2 \le n x_0 \sum_v x_{0v}/x_0 \implies t \le 1 + \vartheta(\overline{N}(0))$), not a lower bound. At $d=3$ on $C_7^{\boxtimes 3}$, `w1` computes $1 + \vartheta(\overline{N}(0)) = 36.473454$ (`0.998800 * vartheta^3`), whereas Bucket 27's coupled $\vartheta_3(C_7^{\boxtimes 3}) = 35.127881$ beats it by `1.345573` strictly via global PSD coupling.
   - **Shifted floor $F_{\mathrm{cond}}$ refuted (`w5`, re-verified by lead):** Violated by coupled $\vartheta_3^{S_3}$ on `8/11` tested circulants (`Circ(13;{1,5})` `-0.029206`, `Circ(17;{1,5})` `-0.039096`, `Circ(19;{1,7})` `-0.025507`, `Circ(23;{1,7})` `-0.461149`, `Circ(25;{1,7})` `-0.569140`, `Circ(39;{1,10})` `-0.963366`, `Circ(45;{1,13})` `-1.017690`, `Circ(47;{1,13})` `-1.031239`).
   - **Unshifted floor $F_{\mathrm{del}} = (1 - m/n)\vartheta(G)$ ALSO refuted (`r2_p1g3_lead`, NEW):** `w5` saw no $F_{\mathrm{del}}$ violation across its 9 graphs (`min margin +0.430860`). Extending to `Circ(45;{1,13})` and `Circ(47;{1,13})` breaks even $F_{\mathrm{del}}$ — certified by **both** (a) Cholesky-shifted DFT dual weak-duality upper bounds (`|p_k| <= x_0`, `|q_t| <= x_0`, `x_0 <= theta_ub/n`, `dual_status='optimal'`, residual penalty `<= 1.24e-8`) and (b) independent zero-DFT full-matrix `CLARABEL` (`status='optimal'`):
     - **`Circ(45;{1,13})`** ($n=45, m=5$): $\vartheta \in [21.43245690, 21.43245715]$, $F_{\mathrm{del}} \ge 19.05107280$, $\vartheta_3^{S_3} \le 19.03338302$ (`pen = 1.24e-8`, zero-DFT `19.03338384 [optimal]`), **`gap_Fdel = -0.017690`** (forcing $\alpha \le 19 < F_{\mathrm{del}}$ as well!). Pure conditioning `1 + theta(G - N[0]) = 20.315078` remains `+0.264006` above $F_{\mathrm{cond}}$.
     - **`Circ(47;{1,13})`** ($n=47, m=5$): $\vartheta \in [22.43710292, 22.43710325]$, $F_{\mathrm{del}} \ge 20.05017708$, $\vartheta_3^{S_3} \le 20.01893771$ (`pen = 1.12e-8`, zero-DFT `20.01893812 [optimal]`), **`gap_Fdel = -0.031239`** (forcing $\alpha \le 20 < F_{\mathrm{del}}$ as well!). Pure conditioning `1 + theta(G - N[0]) = 21.298464` remains `+0.248287` above $F_{\mathrm{cond}}$.
   - **Implication:** Bucket 27's asymptotic fixed-$k$ kill for *coupled* $\vartheta_k(C_7^{\boxtimes d})$ cannot be deduced from single-set vertex deletion alone; proving it requires an explicit feasible $S_k$-symmetric pseudo-moment lift on $C_7^{\boxtimes d}$ (still open).

---

## 2. Subteam Results Matrix (`r2_p1g3_w1..w5`)

| Worker | Growing-Level / Algebraic Regime | Computational Feasibility | Key Verified Result | Status |
|---|---|---|---|---|
| `w1` | Slow-growing $k(d) = \lceil c\ln d\rceil$ full Terwilliger / Lasserre ($d=2..12$) | **Infeasible** (double-exp trap) | Symmetry collapses to $|H_d(S)|=1$ at $k \ge 3+\lceil\log_7(2d+1)\rceil$ ($s=2$ for $d=2..3$, $s=3$ for $d=4..12$). $\Gamma_d$-reduced Lasserre trivial block explodes above $c^*=1/\ln 7 = 0.513898$ (RMS $c^*_{\mathrm{rms}}=0.256949$; e.g. $d=8, c=1, r=3$: $\log_{10} m_{\mathrm{triv}} \ge 5.7282$, re-verified). Float64 moment scale $\vartheta(\overline{C_7})^{rd}$ hits `1e16` at $rd=49.34$. Deletion fraction $k(d)(3/7)^d \to 0$. | `numerical` |
| `w2` | $k(d) = \Theta(d)$ $D_{14}^d \rtimes S_d$-equivariant orbit Gram (`M2`) & deg $2\lceil d/2\rceil$ autocorr (`M3`) ($d=2..5$) | **Feasible** (`poly(d)`, no $7^d$ matrix) | Both kill $C_7^{2,3}$ yet **collapse to $\vartheta(C_7)^d$ at $d=4,5$** (`M3`: `optimal` at $\vartheta^4=121.15219, 121$ and $\vartheta^5=401.94266, 401$). Rank-1 + Bernoulli variance passes all $C_5^{2..5}$ and $C_7^5$ (`k_minmax=0.88742`, `Ksh=1.00000`). **Audit note:** `w2/README.md` cites `33/33 optimal` (the `benchmark` `receipt_summary` block); recursive count of all receipt dicts in `w2/output.json` is `41 optimal, 9 optimal_inaccurate, 5 infeasible, 1 NumericalError` (`C_7^5 M2(B_0=0)` hit `NumericalError`). | `killed` |
| `w3` | Non-rank Schur-ring / Hecke / Burnside / Galois / Wielandt / immanant algebra ($d=1..5$) | **Feasible** (exact $\mathbb{Q}(\rho)$ / $\binom{d+3}{3}$ classes) | **Exact $d=2$ finite theorem (re-verified by lead in memory):** zero-float `Fraction` $\mathbb{Q}(\rho)$ Schur-ring integrality ($n_0=11, n_{\text{edge}}=0, n_k\in\mathbb{Z}_{\ge 0}, \sum n_k=121, Q^{(2)}n\ge 0$, no rank/SDP/parity) has **`0/6216`** boxes at $M=11$ (`246` at $M=10$, contains real 10-set), proving $\alpha(C_7^{\boxtimes 2})\le 10$. **Killed for $d\ge 3$:** $d=3, M=36$ feasible in $2\mathbb{Z}_{\ge 0}$ (`min_S = +0.139991`); Chebyshev $r_{\ell_1}$ at $\lfloor 3.30^d\rfloor$ hits `2.1293` ($d=5$) and `8.6207` ($d=6$). Hecke/Galois/Burnside/Wielandt/immanants all collapse. | `computer-assisted (exact arithmetic)` (for $d=2$); `killed` (for $d\ge 3$) |
| `w4` | Growing polynomial degree $D$ (up to $D=d$ Hamming / $D=3d$ Lee) 2-point duals on $P_d(\rho)$ ($d=1..9$) | **Feasible** ($\binom{d+3}{3}$ classes, $\mathbb{Z}[\rho]$) | Joint $(x,y,g,h)$ + 1D/2D/3D subcube-$\alpha$ (`3,10,33`) cuts kill $d=1..3$ yet stay **strictly interior feasible at $\vartheta(C_7)^d$ for $d=4..7$** (`min max_{w\neq 0} b_w(r^*)`: `0.951311 -> 0.785318` for $d=4..7$, `0.697465` at $d=9$, tracking $(2\vartheta/7)^d = 0.947905^d$). Obstruction is **2-point order**, not degree $D$. | `killed` |
| `w5` | Exact vertex-transitive deletion floor & Bucket 27 sharpening | Analytic + `CLARABEL` | Proved Thm 1 (two-sided sandwich) and Thm 2 ($k(d) \ge (1-o(1))(7/3)^d$ sharp constant $1$; random $S$: $\Omega(d(7/3)^d)$). Confirmed §6 E1 (`8.985237, 33.642745, 117.065010`) and §6 E3 floors. Refuted $F_{\mathrm{cond}}$ on 5/9 circulants (extended to 8/11 + $F_{\mathrm{del}}$ on 2/11 by lead). | `proved (written proof)` (Thms 1–2); `numerical` (Thm 3) |

---

## 3. Dual-Certified Circulant Summary (`output.json`)

| Graph | $n, m$ | $\vartheta(G)$ (`[lb, ub]`) | $\vartheta_3^{S_3}$ primal | $\vartheta_3^{S_3}$ dual UB (`pen`) | $F_{\mathrm{del}}$ LB | `t3_ub - F_del` | `t3_ub - F_cond` | `1+th(G-N[0]) - F_cond` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5` | `5, 3` | `2.236068` | `2.000000` | `2.000000` (`6.52e-12`) | `0.894427` | `+1.105573` | `+0.105573` | `+0.105573` |
| `C7` | `7, 3` | `3.317667` | `3.000000` | `3.000000` (`1.31e-10`) | `1.895810` | `+1.104190` | `+0.104190` | `+0.104190` |
| `C9` | `9, 3` | `4.360090` | `4.000000` | `4.000000` (`1.84e-10`) | `2.906726` | `+1.093274` | `+0.093274` | `+0.093274` |
| `Circ(13;{1,5})` | `13, 5` | `5.181737` | `4.159555` | `4.159555` (`1.74e-10`) | `3.188761` | `+0.970794` | **`-0.029206`** | `+0.279083` |
| `Circ(17;{1,5})` | `17, 5` | `7.203934` | `6.046034` | `6.046034` (`6.49e-11`) | `5.085130` | `+0.960904` | **`-0.039096`** | `+0.341293` |
| `Circ(19;{1,7})` | `19, 5` | `8.184285` | `7.005019` | `7.005019` (`7.27e-10`) | `6.030526` | `+0.974493` | **`-0.025507`** | `+0.343885` |
| `Circ(23;{1,7})` | `23, 5` | `9.957945` | `8.332026` | `8.332026` (`9.79e-10`) | `7.793174` | `+0.538851` | **`-0.461149`** | `+0.267872` |
| `Circ(25;{1,7})` | `25, 5` | `11.224145` | `9.410177`\* | `9.410176` (`2.19e-09`) | `8.979316` | `+0.430860` | **`-0.569140`** | `+0.278636` |
| `Circ(39;{1,10})` | `39, 5` | `17.308344` | `15.125963`\* | `15.125960` (`6.62e-10`) | `15.089326` | `+0.036634` | **`-0.963366`** | `+0.314976` |
| `Circ(45;{1,13})` | `45, 5` | `21.432457` | `19.033409`\* | `19.033383` (`1.24e-08`) | `19.051073` | **`-0.017690`** | **`-1.017690`** | `+0.264006` |
| `Circ(47;{1,13})` | `47, 5` | `22.437103` | `20.018965`\* | `20.018938` (`1.12e-08`) | `20.050177` | **`-0.031239`** | **`-1.031239`** | `+0.248287` |

*\*DFT primal returned `optimal_inaccurate`; rigorous upper bounds rely strictly on the `dual_status='optimal'` Cholesky-shifted weak-duality certificate (`t3_ub`), independently confirmed on `Circ(45;{1,13})` (`19.033384 [optimal]`) and `Circ(47;{1,13})` (`20.018938 [optimal]`) by zero-DFT full-matrix `CLARABEL` (`diff <= 8.2e-7`).*

---

## 4. Strict Status Separation & Remaining Open Target

- **Proved (written proof):** `w5` Theorems 1–2 (pure conditioning sandwich and sharp $k(d)=(1-o(1))(7/3)^d$ threshold); `w1` symmetry-collapse threshold $s_{\text{sb}} = 1+\lceil\log_7(2d+1)\rceil$ and trivial-block threshold $c^*=1/\ln 7$; `w2` rank-1+Bernoulli rounding condition; `w3` twisted Hecke collapse; `w4` LP-duality domination of degree-$D$ 2-point Lee duals.
- **Computer-assisted (exact arithmetic):** `w3`'s zero-float $\mathbb{Q}(\rho)$ proof of $\alpha(C_7^{\boxtimes 2})\le 10$ (`0/6216` boxes at $M=11$, re-verified by lead); `w1` & `w4` exact $\mathbb{Z}[\rho]$ constants and identities.
- **Numerical:** Cholesky + weak-duality certified `CLARABEL` refutations of `F_cond` (`8/11`) and `F_del` (`2/11`) + zero-DFT full-matrix cross-checks (`Circ45, Circ47`); `w1` $d=3$ `H_3`-sym `Nbar(0)`; `w2` `M0..M3`; `w3` `d=3 M=36` MILP & Chebyshev radii; `w4` `d=4..9` joint+subcube feasibility.
- **Killed:** Slow-growing $k(d)=\lceil c\ln d\rceil$ conditioning/Lasserre (`w1`), $D_{14}^d \rtimes S_d$-equivariant orbit/autocorrelation $\Theta(d)$ moments (`w2`), growing-degree 2-point Lee duals (`w4`), and Schur-ring integrality for $d\ge 3$ (`w3`).
- **Open (NOT closed by `g3`):** (1) Globally coupled, **non-trivial $H_d$-isotypic** $\ge 3$-point blocks at $d \ge 4$ (beyond orbit sums and 2-point Lee duals); (2) whether fixed-$k$ coupled $\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d \to 1$ holds via an explicit feasible $S_k$-symmetric pseudo-moment lift (since vertex deletion fails for coupled $\vartheta_3^{S_3}$).
- **Gate v8:** Not run (0 eligible Species 1/2 candidates across `w1..w5` and lead).

## Files Written
- `script.py` — lead verification & cross-audit script (DFT Cholesky weak-duality certificates, zero-DFT cross-checks, in-memory `w3` re-verification, `w1..w5` audit).
- `output.json` — structured verification results and exact receipts.
- `submission.json` — Round-2 tournament submission record.
- `README.md` — this synthesis report.
