# `r2_p1g4_w3` — Hyperbolic Power-Sum Relation to $\Theta(C_7)$ / Gate 1

**Pod:** `pod1_transplant` · **Subteam:** `g4_hyperbolic_and_torus`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest Buckets:** **3, 6, 33, 37** (direct follow-up to Bucket 33's `p2_w12` Family 5 odd-power-sum conjecture)

---

## Verdict

**Even if** the odd-power-sum conjecture
$$u_{\max}^{\mathrm{odd}}(2k+1, k) := \sup\Bigl\{ \max_i u_i : u \in [-1,\infty)^{2k+1},\ \sum_{i=1}^{2k+1} u_i^{2m-1} = 0\ (m=1,\dots,k) \Bigr\} \le \sec\!\left(\frac{\pi}{2k+1}\right)$$
holds for **all** $k \ge 3$, it does **not** yield a valid strong-product submultiplicative functional beating $\vartheta(C_7)$ on `C_7^2`, `C_9^2`, `C_7 x Cbar_7`, or `Cbar_7 sqcup K_1`, and instead **collapses identically** to $1 + \sec(\pi/(2k+1)) = \vartheta(\overline{C_{2k+1}})$ on odd cycles while failing validity or submultiplicativity on all four target graphs. Because it is provably non-viable, no Gate v8 candidate manifest was submitted.

---

## 1. Proved / Exact Results (`proved (written proof)`)

1. **Exact collapse on odd cycles $C_{2k+1}$:**  
   For every $k \ge 2$, the Lovász circulant $M_{\mathrm{Lov}}(C_{2k+1}) = I + \frac{1}{2\cos(\pi/(2k+1))} A_{C_{2k+1}}$ belongs to $\mathcal{M}_{\mathrm{RS}}(C_{2k+1}) := \{M \in \mathbb{C}^{n\times n} : M_{vv}=1,\ M_{uv}=0\text{ on }\overline{E},\ \operatorname{spec}(M)\subset\mathbb{R}_{\ge 0}\}$ and attains $\lambda_{\max}(M_{\mathrm{Lov}}) = 1 + \sec(\pi/(2k+1)) = \vartheta(\overline{C_{2k+1}})$. Assuming $u_{\max}^{\mathrm{odd}}(2k+1,k) \le \sec(\pi/(2k+1))$, we get the exact equality
   $$\Lambda_{\mathrm{RS}}(C_{2k+1}) = 1 + \sec\!\left(\frac{\pi}{2k+1}\right) = \vartheta(\overline{C_{2k+1}}), \qquad \psi_{\mathrm{RS}}(C_{2k+1}) := \frac{2k+1}{\Lambda_{\mathrm{RS}}(C_{2k+1})} = \vartheta(C_{2k+1}).$$
   Hence the conjecture has **zero** margin over Lovász $\vartheta$.

2. **Exact $k=1$ collapse of $\Lambda_{\mathrm{odd}}$ and $\phi_{\mathrm{odd}}$ on all triangle-containing graphs:**  
   Every graph containing a triangle has odd girth $3$ ($k=1$), leaving only $\sum_{i=1}^n u_i = 0$ with $u_i \ge -1$, uniquely maximized by $u = (-1,\dots,-1, n-1)$:
   $$u_{\max}^{\mathrm{odd}}(n,1) = n - 1, \qquad \Lambda_{\mathrm{odd}}(G) = n, \qquad \phi_{\mathrm{odd}}(G) = \frac{n}{\Lambda_{\mathrm{odd}}(G)} = 1.$$
   This hits all four assignment graphs (plus `Cbar_7` and `C_5^2`):
   - **Validity failures of $\phi_{\mathrm{odd}}$:** `Cbar_7` (`1 < 2`), `Cbar_7 sqcup K_1` (`1 < 3`), `C_5^2` (`1 < 5`), `C_7^2` (`1 < 10`), `C_9^2` (`1 < 18`), `C_7 x Cbar_7` (`1 < 7`).
   - **Submultiplicativity failures of $\Lambda_{\mathrm{odd}}$:** `C_7^2` (`49 > 2.109916^2 = 4.451747`, excess `+44.548253`), `C_9^2` (`81 > 2.064178^2 = 4.260830`, excess `+76.739170`), `C_7 x Cbar_7` (`49 > 2.109916 * 7 = 14.769414`, excess `+34.230586`), `C_5^2` (`25 > 5.0`, excess `+20.0`).

3. **Unbounded growth of $u_{\max}^{\mathrm{odd}}(n, 3)$ for fixed odd girth $7$ ($n > 7$):**  
   Using $1$ copy of $s > 1$, $m_1$ copies of $a \in (0,1)$, $m_2$ copies of $b \in (-1,0)$, and $r$ copies of $-1$, the polynomials $P(u)=u(u^2-1)^2$ and $Q(u)=u^3(u^2-1)$ yield a positive $2\times 2$ linear system with determinant $a^2 - b^2 > 0$, proving $u_{\max}^{\mathrm{odd}}(n, 3) = \Theta(n^{1/5}) \to \infty$ as $n \to \infty$. Thus $u_{\max}^{\mathrm{odd}} \le \sec(\pi/7)$ fails even for triangle-free graphs of odd girth $7$ as soon as $n \ge 8$.

4. **Exact validity kills of full matrix-realizable $\psi_{\mathrm{RS}}(G) = |V(G)|/\Lambda_{\mathrm{RS}}(G)$:**  
   Since every PSD matrix fitting $G$ belongs to $\mathcal{M}_{\mathrm{RS}}(G)$, $\Lambda_{\mathrm{RS}}(G) \ge \max(\omega(G), \Lambda_{\mathrm{PSD}}(G))$ and $\Lambda_{\mathrm{RS}}(G \boxtimes H) \ge \Lambda_{\mathrm{RS}}(G)\Lambda_{\mathrm{RS}}(H)$ (via $M_G \otimes M_H$). However:
   - **`Cbar_7 sqcup K_1` ($n=8, \alpha=3$):** Every $M \in \mathcal{M}_{\mathrm{RS}}(\overline{C_7}\sqcup K_1)$ is block-diagonal $M_1 \oplus [1]$, so $\Lambda_{\mathrm{RS}} \ge \Lambda_{\mathrm{RS}}(\overline{C_7}) \ge \vartheta(C_7) = 3.3176672069$, forcing $\psi_{\mathrm{RS}}(\overline{C_7}\sqcup K_1) \le 8/\vartheta(C_7) = 2.4113328737 < 3 = \alpha$ (deficit `0.588667`).
   - **`P_3` ($n=3, \alpha=2$):** $M = I_3 + \frac{1}{\sqrt{2}} A_{P_3} \in \mathcal{M}_{\mathrm{RS}}(P_3)$ has $\operatorname{spec}(M) = \{0, 1, 2\}$, forcing $\psi_{\mathrm{RS}}(P_3) \le 3/2 = 1.5 < 2 = \alpha$.

5. **Exact validity kill of dual formulation $\beta_{\mathrm{RS}}(G) = \inf_{B \in \mathcal{B}_{\mathrm{RS}}(G)} \lambda_{\max}(B)$:**  
   On `P_3`, $B = \bigl(\begin{smallmatrix} 1 & -1/\sqrt{8} & 1 \\ 1/\sqrt{8} & 1 & 1/\sqrt{8} \\ 1 & -1/\sqrt{8} & 1 \end{smallmatrix}\bigr)$ satisfies $B_{vv}=1$, $B_{02}=B_{20}=1$, has exact real nonnegative spectrum $\{0, 3/2, 3/2\}$, and $\lambda_{\max}(B) = 1.5 < 2 = \alpha(P_3)$.

6. **Non-vanishing odd traces on strong products:**  
   Already on the symmetric Lovász product matrices $M_{\mathrm{Lov}}(G_1) \otimes M_{\mathrm{Lov}}(G_2)$, $\operatorname{Tr}((M-I)^3)$ is strictly positive: `87.538819` (`C_5^2`), `111.544509` (`C_7^2`), `471.226290` (`C_7 x Cbar_7`), `155.823520` (`C_9^2`). Thus the odd-power-sum constraint provides no bound on $\Lambda_{\mathrm{RS}}$ for any strong product.

---

## 2. Numerical Results (`numerical`, Python 3.15 `-B -W error`, `CLARABEL`)

- **16 exact Lovász SDP anchors** solved via `CLARABEL` (`status='optimal'`, worst `min_dual_eig = 2.917e-11`, worst `max_eq_residual = 4.447e-8`, worst `duality_gap = 4.647e-8`).
- **Odd-cycle power-sum collapse (`u_max - sec(pi/n)`):** `C_5`: `+6.66e-16`; `C_7`: `+9.10e-15`; `C_9`: `+2.22e-15`; `C_11`: `0.0`.
- **Fixed odd-girth $7$ ($k=3$) growth for $n > 7$:**
  | $n$ (example) | $u_{\max}^{\mathrm{odd}}(n,3)$ | Exceeds $\sec(\pi/7) = 1.109916$? |
  |---:|---:|:---:|
  | 7 (`C_7`) | `1.109916264175` | no (`+9.1e-15`) |
  | 8 (`C_7 sqcup K_1`) | `1.112611790970` | **yes** (`+0.002696`) |
  | 9 | `1.156125340238` | **yes** (`+0.046209`) |
  | 12 | `1.187423929100` | **yes** (`+0.077508`) |
  | 14 (`C_7 sqcup C_7`) | `1.188566851915` | **yes** (`+0.078651`) |
  | 21 | `1.272738092632` | **yes** (`+0.162822`) |
  Explicit $\Theta(n^{1/5})$ witnesses (solved with `scipy.optimize.root`, max residual $\le 9.1\times 10^{-13}$): `s=1.999535` at `n=1144` (`s/n^{1/5}=0.4889`), `s=3.000079` at `n=10459` (`0.4712`), `s=3.999774` at `n=46758` (`0.4657`). Similarly, `C_9 sqcup K_1` (`n=10, k=4`) hits `1.0650604644 > sec(pi/9) = 1.0641777725`.
- **Non-normal $\mathcal{M}_{\mathrm{RS}}$ excess search:** Across `P_3, C_5, C_7, Cbar_7, Cbar_7 sqcup K_1`, structured perturbations of `C_5^2, C_7^2, C_9^2, C_7 x Cbar_7`, and small triangle graphs (`diamond, paw, C_4, P_4, house`), no feasible $M \in \mathcal{M}_{\mathrm{RS}}(G)$ exceeded $\max(\omega(G), \Lambda_{\mathrm{PSD}}(G))$. *(Note: on non-vertex-transitive `paw`, `1^T M 1` maximization gave `2.894412`, while the `M_RS` search hit `2.995063 < 3.0 = omega(paw)` attained by PSD $J_{K_3} \oplus [1]$.)*

---

## 3. Killed

- Pure odd-girth power-sum functionals $\Lambda_{\mathrm{odd}}$ and $\phi_{\mathrm{odd}} = |V|/\Lambda_{\mathrm{odd}}$.
- Full real-spectrum hyperbolic fitting functionals $\psi_{\mathrm{RS}} = |V|/\Lambda_{\mathrm{RS}}$ and dual $\beta_{\mathrm{RS}}$.
- Any route attempting to deduce $\Theta(C_7) < \vartheta(C_7)$ from $u_{\max}^{\mathrm{odd}}(2k+1,k) \le \sec(\pi/(2k+1))$.

## Files
- `script.py` — self-contained audit script (`runtime_seconds = 31.4355` under Python 3.15 `-B -W error`)
- `output.json` — full JSON output including all 16 `CLARABEL` SDP receipts, collapse tables, unbounded witnesses, and non-normal search records
- `submission.json` — tournament submission record
- `README.md` — this summary
