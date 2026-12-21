# `p2_w16` — Power-Cone ($K_\alpha$) & Exponential-Cone ($K_{\exp}$) Dual Handle Corner

**Pod:** `pod2_vrana`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** Buckets 3, 6, 10, 15, 24

We tested six distinct convex-conic handle constructions built from the asymmetric 3D power cone
$$K_\alpha = \{(x_1, x_2, z) \in \mathbb{R}_+^2 \times \mathbb{R} : x_1^\alpha x_2^{1-\alpha} \ge |z|\} \quad (\alpha \ne 1/2)$$
and the non-self-dual, non-self-isomorphic 3D exponential cone
$$K_{\exp} = \operatorname{cl}\{(x, y, z) \in \mathbb{R}^3 : y > 0,\; y e^{x/y} \le z\}$$
specifically to break $\ell_2$/PSD self-duality (Buckets 3 & 10) without collapsing into $\ell_p$ operator norms (Buckets 4 & 15), $\mathcal{L}_{3,p}$ cone-Bessel (Bucket 24), or degree-3 SOS (Bucket 6).

All computations ran with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` using `cvxpy 1.9.4` + `CLARABEL` (`script.py` in `28.19s`; `verify_candidate.py` in `12.49s`).

---

## Summary Table of All 6 Tested Constructions

| Family | Cone | Key Result | Status | Failure Mode |
|---|---|---|---|---|
| **1. 3D $K_\alpha$ biorthogonal handle** | $K_\alpha \times K_\alpha^*$ ($\alpha \in [0.1, 0.9]$) | $\max_{\overline{K}_2} \langle P_I c, c^* \rangle = 2.6245$ ($\alpha=0.1$) to $5.5125$ ($\alpha=0.5$); $(I-P_I)e_1 \notin K_\alpha$ | `killed` | Violates Bessel $\le 1$ on $\overline{K}_2$; $K_\alpha$ is irreducible (no 2D split faces); $\dim 3 < 4$ blocks $\overline{K}_4$. |
| **2. 3D $K_{\exp}$ biorthogonal handle** | $K_{\exp} \times K_{\exp}^*$ | $\max_{\overline{K}_2} \langle P_I c, c^* \rangle = 4075.17$ on $[-2.5, 2.5]^2$; $(I-P_I)c \notin K_{\exp}$ | `killed` | Violates Bessel $\le 1$ on $\overline{K}_2$; $K_{\exp}$ is irreducible and non-self-isomorphic. |
| **3. Asymmetric matrix cones $\mathcal{DD}_\alpha, (\mathcal{DD}_\alpha)^*, \mathcal{P}_\alpha$** | $K_{0.25}$ | $\mathcal{DD}_{0.25}$: $2.139754$ for all $\alpha(G)\ge 2$; $\mathcal{DD}_{0.25}^*$: $\overline{K}_2=1.877383, \overline{K}_3=2.754765, \overline{K}_4=3.632148$; $\mathcal{P}_{0.25} = 1+\bar{d}$ ($C_7=5$, $C_5^2=17$, $C_7^2=41$) | `killed` | Fails Gate 1 validity ($\mathcal{DD}_\alpha$ caps at $1+2H(\alpha)$; $\mathcal{DD}_\alpha^*$ drops below $m$ on $\overline{K}_m$); $\mathcal{P}_\alpha$ collapses to $1+\bar{d}$. |
| **4. Directed $\ell_p$ kernel ($K_{1/p}$ handle)** | $K_{1/p}$ ($p \in [1.5, 4.0]$) | Exact conjugate duality $\mu_p(A)=\mu_q(A)$ ($C_5: \mu_{1.5}=\mu_{3.0}=-1.642988$ vs $\mu_2=-1.618034$; $C_7: \mu_{1.5}=\mu_{3.0}=-1.817240$ vs $\mu_2=-1.801938$); $\phi_p$ strictly minimized at $p=2$ | `killed` | Both $p<2$ (interior $r$) and $p>2$ ($r=r_{\max}$) give strictly larger $\phi_p(G)$ than $p=2$ (Hoffman/Lovász). |
| **5. Pure $K_{\exp}$ SAGE-3 handles (MS & free-edge)** | $\operatorname{ExpCone}$ ($K_{\exp}$) | Exact $\mathbb{Z}_{n_1}\times\mathbb{Z}_{n_2}$ solve matches $\phi_{\mathrm{SAGE},3}^{\mathrm{free}}(G) = 1+\bar{d}-\frac{2 e_G(\overline{N}(0))}{1+\bar{d}}$ on all 9 graphs (max diff `2.54e-6`): $\overline{K}_m=m$, $C_5=\overline{C_7}=7/3$, $C_7=19/5$, $C_5^2=193/17$, $C_7^2=1393/41$, $C_7\boxtimes\overline{C_7}=841/35$ | `killed` | Passes Gate 2 ($7/3\ge\sqrt{5}$) and complement duality ($8.867\ge 7$), but **fails Gate 3** ($C_7=3.80>\vartheta(C_7)$) and **fails Gate 1 submultiplicativity** on $C_5^2$, $C_7^2$, and $C_7\boxtimes\overline{C_7}$. |
| **6. $K_\alpha^{(d)}$ rigidity & Hölder interpolation** | $K_\alpha^{(d)}$ / $K_\alpha$ | Written proofs (in `output.json`) | `proved (written proof)` | Weighted AM-GM locks every connected component of $\overline{G}$ to a single ratio & direction; Hölder interpolation of valid corners stays $\ge \min(\phi_1,\phi_2)$, and using $\operatorname{QSTAB}$ breaks $\boxtimes$ on $C_5^2$ ($5>4$). |

---

## Exact `SAGE-3` (`K_exp`) Free-Edge Results vs. Closed Form

| Graph | $\bar{d}$ | $e_G(\overline{N}(0))$ | Exact Rational | `CLARABEL` `ExpCone` | Abs Diff | Gate Check |
|---|---:|---:|---:|---:|---:|---|
| $\overline{K}_2$ | 1 | 0 | `2` | `1.99999999` | `6.50e-09` | mathematically valid (`6.5e-9` solver tol) |
| $\overline{K}_3$ | 2 | 0 | `3` | `3.00000003` | `2.52e-08` | PASS |
| $\overline{K}_4$ | 3 | 0 | `4` | `4.00000001` | `5.40e-09` | PASS |
| $C_5$ | 2 | 1 | `7/3` | `2.33333336` | `2.33e-08` | PASS Gate 2 ($\ge\sqrt{5}$) |
| $C_7$ | 4 | 3 | `19/5` | `3.80000009` | `8.73e-08` | **FAIL Gate 3** ($3.80 > 3.317667$) |
| $\overline{C_7}$ | 2 | 1 | `7/3` | `2.33333334` | `1.11e-08` | PASS ($>2.109916$) |
| $C_5^{\boxtimes 2}$ | 16 | 48 | `193/17` | `11.35294224` | `1.07e-06` | **FAIL Gate 1** ($> 49/9 = 5.4444$) |
| $C_7^{\boxtimes 2}$ | 40 | 144 | `1393/41` | `33.97561230` | `2.54e-06` | **FAIL Gate 1** ($> 361/25 = 14.44$) |
| $C_7 \boxtimes \overline{C_7}$ | 34 | 192 | `841/35` | `24.02857358` | `2.15e-06` | **FAIL Gate 1** ($> 133/15 = 8.8667$) |

*(Motzkin–Straus `SAGE-3` gives $C_5 = \overline{C_7} = 2.3351426$, $C_7 = 3.8000000$, and $C_5^{\boxtimes 2} = 11.3529416$ — identical blow-up.)*

---

## Honest Distinction: Proved vs. Numerical vs. Killed

- **Proved (written proof):**
  1. $K_\alpha^{(d)}$ biorthogonality rigidity via weighted AM-GM (any non-edge forces $a_i/b_i = q_j/p_j$, $z_i \parallel w_j$, and curved-boundary membership).
  2. Hölder-conjugate duality $\mu_p(A) = \mu_q(A)$ ($1/p + 1/q = 1$) for symmetric adjacency matrices $A$ via $w_i = \operatorname{sgn}(z_i)|z_i|^{p-1}$.
  3. Hölder interpolation between two valid anti-blocking corners cannot beat $\min(\phi_1, \phi_2)$ on vertex-transitive graphs; substituting $\operatorname{QSTAB}$ requires knowing $\alpha(G)$ and violates submultiplicativity on $C_5^{\boxtimes 2}$.
  4. $\mathcal{DD}_\alpha$ primal maximum equals $1 + 2H(\alpha)$ for every graph with $\alpha(G) \ge 2$ (where $H(\alpha) = \alpha^\alpha (1-\alpha)^{1-\alpha}$), and symmetric $(\mathcal{DD}_\alpha)^*$ imposes $|X_{ij}| \le \frac{1}{2H(\alpha)} X_{ii}^\alpha X_{jj}^{1-\alpha}$, giving $\overline{K}_m \le 1 + \frac{m-1}{2H(\alpha)} < m$ for all $\alpha \ne 1/2$.
- **Computer-assisted / numerical:**
  - `CLARABEL` exact conic solves for Families 3 and 5 (note `verify_candidate.py` flagged `gate1.validity.Kbar_2` only due to `CLARABEL`'s `6.5e-9` residual vs. the gate's `1e-12` tolerance; mathematically $\phi_{\mathrm{SAGE},3}^{\mathrm{free}}(\overline{K}_2) = 2$ identically).
  - Non-convex multi-start scans for Family 4 (interior $r$ for $p \in \{1.5, 1.75\}$) and Bessel sum maximization for Families 1 & 2.
  - Closed-form identity $\phi_{\mathrm{SAGE},3}^{\mathrm{free}}(G) = 1 + \bar{d} - \frac{2 e_G(\overline{N}(0))}{1+\bar{d}}$ verified numerically to $\le 2.54 \times 10^{-6}$ on all 9 tested vertex-transitive graphs (not proved for arbitrary non-VT graphs).
- **Killed:** All six tested asymmetric $K_\alpha$ / $K_{\exp}$ handle constructions.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w16/script.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py \
  --manifest research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w16/manifest.json \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w16/gate_result.json
```
