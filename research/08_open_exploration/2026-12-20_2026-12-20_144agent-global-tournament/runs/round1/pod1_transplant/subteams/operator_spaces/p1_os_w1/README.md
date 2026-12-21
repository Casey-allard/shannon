# `p1_os_w1` — Haagerup Tensor Norm & Asymmetric Row/Column Operator Spaces (`R, C, R+C, R ∩ C`)

**Verdict:** `killed` (`is_candidate = false`, `gate_passed = false`).  
**Closest Buckets:** Buckets **3** (Hilbert PSD / $\ell_2$), **4** (Banach $\ell_p$ / Ando), **13** (Schatten-$p$ pinching), **15** (asymmetric $\ell_p \to \ell_q$ / biorthogonal Lovász), **23** (non-convex Schatten-$p$ quasi-norm).  
**Closed assumptions explicitly broken:** Replaced Hermitian PSD $\ell_2$ and commutative Banach $\ell_p$ with (i) asymmetric non-commuting operator spaces $R_n, C_n, R_n + C_n, R_n \cap C_n$ and their Haagerup tensor products $\otimes_h$, (ii) non-Hermitian real/complex masked matrices $M = J_n + X$ ($X|_{E^c}=0$), (iii) $k=2$ matrix-valued block amplifications $J_n \otimes A + X$ ($X \in \mathcal{S}_G \otimes M_2$, including a non-normal Jordan block), (iv) non-symmetric $\mathbb{Z}_n$-circulant orientations, and (v) non-commutative DSW Haagerup witnesses $W \in \mathcal{S}_{\overline{G}} \otimes M_n$.

---

## Files & Reproducibility
- [script.py](script.py) — standalone evaluator (runs in `20.27s`, exit `0`, zero warnings under `-W error`)
- [output.json](output.json) — full captured numerical output across `{K_2, Kbar_2, Kbar_3, Kbar_4, P_6, C_5, C_7, Cbar_7, C5_sq, C7_sq, C7_x_Cbar7}`
- [submission.json](submission.json) — tournament metadata

Reproduce:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/operator_spaces/p1_os_w1/script.py
```

---

## What Is Proved (Written Proof, Verified Numerically)

1. **Scalar-Level Collapse of $(R_n, C_n, R_n+C_n, R_n\cap C_n)$ and Their Haagerup Products (`F1`):**
   - At matrix level $k=1$, $\|x\|_{R_n} = \|x\|_{C_n} = \|x\|_{R_n+C_n} = \|x\|_{R_n\cap C_n} = \|x\|_2$ (`max_diff = 0.0` in `output.json`).
   - For $M = \sum_{k=1}^r a_k \otimes b_k = AB \in \mathbb{C}^n \otimes \mathbb{C}^n$: row-of-vectors norm $\|(a_k)\|_{M_{1,r}(E)}$ equals $\|A\|_F$ for $E \in \{R_n, R_n\cap C_n\}$ and $\|A\|_{\mathrm{op}}$ for $E \in \{C_n, R_n+C_n\}$; column-of-vectors norm $\|(b_k)^T\|_{M_{r,1}(F)}$ equals $\|B\|_F$ for $F \in \{C_n, R_n\cap C_n\}$ and $\|B\|_{\mathrm{op}}$ for $F \in \{R_n, R_n+C_n\}$. Hence all 8 pairings collapse to Schatten norms:
     $$R_n \otimes_h C_n = (R_n\cap C_n)\otimes_h (R_n\cap C_n) = S_1,\qquad C_n \otimes_h R_n = (R_n+C_n)\otimes_h (R_n+C_n) = S_\infty,$$
     $$R_n\otimes_h R_n = C_n\otimes_h C_n = (R_n\cap C_n)\otimes_h (R_n+C_n) = (R_n+C_n)\otimes_h (R_n\cap C_n) = S_2.$$
   - All $\mathrm{cb}(E,F)$ map norms likewise collapse: $\mathrm{cb}(R,R)=\mathrm{cb}(C,C)=\mathrm{cb}(R\cap C, R+C) = S_\infty$ and $\mathrm{cb}(R,C)=\mathrm{cb}(C,R)=\mathrm{cb}(R+C, R\cap C) = S_2$ (verified on $n=4$: $\|\mathrm{id}_4\|_{\mathrm{cb}(R_4,C_4)} = \sqrt{4} = 2.0$).

2. **Exact Lower Bound on $R_n \otimes_h C_n = S_1$ and Monotonicity of Interpolated $S_p$ (`F1`–`F2`):**
   - Since $\|I_n\|_{\mathrm{op}} = 1$, $\|J_n + X\|_{S_1} \ge \langle I_n, J_n + X\rangle = \operatorname{Tr}(J_n+X) = n$ for every $X|_{E^c}=0$ (exact equality $S_1(G) = |V(G)|$ achieved on all tested graphs; the `2.1e-5` excess on `C7_sq` in `output.json` is solely from the `eps2=1e-10` Huber smoothing in the $n=49$ solver).
   - For all $p \in [1, \infty]$, monotonicity of Schatten norms gives $\vartheta(G) \le \phi_{S_\infty}(G) \le \phi_{S_p}(G) \le \phi_{S_1}(G) = n$ (verified numerically for $p \in \{1.5, 2, 3, 4, \infty\}$).

3. **Block-Matrix ($k \ge 2$) Slice-Map Collapse Theorem (`F4`):**
   - For any $k \ge 1$, any nonzero $A \in M_k(\mathbb{C})$, and any dual witness $B \in M_k(\mathbb{C})$ with $\|B\|_{S_{p'}}=1$, $\langle B, A\rangle = \|A\|_{S_p}$, the slice map $\Phi_B(Y\otimes Z) = \langle B, Z\rangle Y$ is contractive $S_p \to S_p$, maps $J_n\otimes A \mapsto \|A\|_{S_p} J_n$, and preserves $\mathcal{S}_G$. Thus $\min_{X\in \mathcal{S}_G\otimes M_k} \|J_n\otimes A + X\|_{S_p}/\|A\|_{S_p} = \min_{\tilde X\in\mathcal{S}_G} \|J_n + \tilde X\|_{S_p}$ identically.

4. **Asymmetric $\mathbb{Z}_n$-Circulant Symmetrization (`F5`):**
   - For $M(a,b) = J_n + aS + bS^{-1}$, swapping $(a,b)\mapsto (\bar b, \bar a)$ permutes singular values ($k \mapsto -k$), so by convexity symmetrizing to $\frac{a+\bar b}{2}$ never increases $\|M\|_{S_p}$ for any $p\in[1,\infty]$.

5. **DSW Haagerup Norm Collapse (`F6`):**
   - For $W = \sum_{(i,j)\notin E(G)} (r_i c_j)^{-1/2} E_{ij}\otimes E_{ij} \in \mathcal{S}_{\overline{G}}\otimes M_n$ ($r_i = c_i = \deg_{\overline{G}}(i)+1$), setting $A_{ij} = r_i^{-1/2}E_{ij}$ and $B_{ij} = c_j^{-1/2}E_{ij}$ gives $\|\sum A_{ij}A_{ij}^*\|_{\mathrm{op}} = \|\sum B_{ij}^* B_{ij}\|_{\mathrm{op}} = 1.0$, hence $\|W\|_{M_n\otimes_h M_n} \le 1$, while $\langle \Phi_n, W\rangle = n$ on every regular graph (`P_6`: `5.983282`). Even restricting to $W\succeq 0$ and entrywise $W\ge 0$, rescaling the optimal primal Lovász matrix $B^*$ by $n/\vartheta(G)$ gives row/column sums $1$ and $\langle \Phi_n, W\rangle = n$.

6. **Explicit Counterexample to Non-Convex $\|M\|_{S_1}^2 / \|M\|_{S_2}^2$ (`F8`):**
   - On $K_{1,3}$ ($\alpha = 3$): symmetric fitting matrix with $c=1000$ gives `2.002309 < 3`; PSD unit-diagonal fitting matrix with $c = 1/\sqrt{3}$ gives eigenvalues `(2, 1, 1, 0)` and ratio `16/6 = 2.666667 < 3` (and `P_3` PSD unit-diagonal gives `1.8 < 2`).

---

## Numerical Gate Table (All 8 Families Killed)

| Family | `Kbar_2..4` | `C_5` | `C_7` | `Cbar_7` | `C5_sq` | `C7_sq` | `C7_x_Cbar7` | Gate Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Lovász $\vartheta$ (ref) | `2, 3, 4` | `2.236068` | `3.317667` | `2.109916` | `5.000000` | `11.006916` | `7.000000` | G3 fails ($\vartheta(C_7)$) |
| `F1`: $C_n\otimes_h R_n = S_\infty$ (real asym) | `2, 3, 4` | `2.236068` | `3.317667` | `2.109916` | **`7.725425`** | **`19.647475`** | **`19.647478`** | **KILLED** — G1 $\boxtimes$ fails (`+2.73`, `+8.64`, `+12.65`) & G3 fails |
| `F1`: $R_n\otimes_h C_n = S_1$ (exact `= n`) | `2, 3, 4` | `5.000000` | `7.000000` | `7.000000` | `25.000000` | `49.000021`\* | `49.000027`\* | **KILLED** — trivial `= n` (G3 fails) |
| `F1`: $R_n\otimes_h R_n = S_2$ (`sqrt(\|E^c\|+n)`) | `2, 3, 4` | `3.872983` | `5.916080` | `4.582576` | **`20.615528`** | **`44.821870`** | **`41.412558`** | **KILLED** — G1 $\boxtimes$ fails & G3 fails |
| `F2`: $S_{p=4.0}$ / $S_{p=3.0}$ / $S_{p=1.5}$ | `2, 3, 4` | `2.923 / 3.208 / 4.571` | `4.412 / 4.890 / 6.744` | `3.145 / 3.586 / 5.675` | — | — | — | **KILLED** — strictly $\ge \vartheta$ (G3 fails) |
| `F3`: $\gamma_2$ Schur cb / $h^*_{\mathrm{diag}}/n$ | `1` / `2,3,4` | `1.0` / `2.236068` | `1.0` / `3.317667` | `1.0` / `2.109916` | — | — | — | **KILLED** — $\gamma_2$ fails G1; $h^*_{\mathrm{diag}}/n$ equals $\vartheta$ |
| `F6`: DSW $\|W\|_{M_n\otimes_h M_n}\le 1$ | `2, 3, 4` | `5.000000` | `7.000000` | `7.000000` | `25.000000` | `49.000000` | `49.000000` | **KILLED** — collapses to `n` (G3 fails) |
| `F7a`: $(R+C)$-split sq (`P_6=4.360249`) | `2, 3, 4` | `3.000000` | `5.000001` | `3.000001` | **`17.000000`** | **`41.000000`** | **`35.000000`** | **KILLED** — G1 $\boxtimes$ fails (`+8`, `+16`, `+20`) & G3 fails |
| `F7b`: $(R\cap C)$ row/col sq (`P_6=5.0`) | `2, 3, 4` | `3.000000` | `5.000000` | `3.000000` | **`17.000000`** | **`41.000000`** | **`35.000000`** | **KILLED** — G1 $\boxtimes$ fails (`+8`, `+16`, `+20`) & G3 fails |

\*Huber smoothing (`eps2=1e-10`) residual on exact `n=49`.  
*Note on solver precision:* On `C_5` and `Cbar_7`, `F1_C_xh_R_S_inf_real_sym` returned `2.2360679719` (`-5.6e-9` from `sqrt(5)`) and `2.1099162648` (`+6e-10` from `1+sec(pi/7)`); mathematically `S_inf == vartheta` on `K_2, Kbar_m, P_6, C_5, C_7, Cbar_7` (verified via primal Lovász certificates `||B*||_1 = 1.0`).  
*Exact mechanism of `S_inf` failure on products:* On `C5_sq`, `C7_sq`, and `C7_x_Cbar7`, the optimal Lovász dual `J + X*` has `|lambda_min| > lambda_max` (`-10.451` vs `5.0`, `-28.288` vs `11.007`, `-32.295` vs `7.0`), and the optimal `S_inf` balances both at the exact midpoint `(|lambda_min| + lambda_max)/2` (`7.725425`, `19.647475`, `19.647475`).

---

## What Remains Only Numerical
- `F5` complex random-sample symmetrization check (50 trials per `(n, p)`), though the underlying convexity/reversal proof holds unconditionally.
- `F1` complex `S_inf` was run on `n <= 7` (`K_2..Cbar_7`), matching real `S_inf` with `asym_fro = 0.0`.
- `F4` `k=2` slice-map verification was run on `n <= 7` with `I_2` and `Jordan_2` anchors (`diff <= 2.3e-8`).
- `F7a` `R+C` split matches `F7b` `R cap C` on vertex-transitive graphs (strictly smaller on non-vertex-transitive `P_6`: `4.360249 < 5.0`).
