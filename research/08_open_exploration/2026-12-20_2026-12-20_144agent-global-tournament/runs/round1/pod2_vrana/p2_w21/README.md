# p2_w21 — Absolutely $p$-Summing ($\pi_p$) Banach-Operator Dual Corner

**Pod:** `pod2_vrana`  
**Status:** `killed` (all four $\pi_p$ families provably killed or redundant; exact theorems + verified computations)  
**Candidate / Gate:** `is_candidate: false`, `gate_passed: false` (honest Gate 3 failure: `C7 = 7.0 >= 3.3176672073940954`)  
**Closest closed buckets:** Buckets **4**, **15** (primary, explicitly broken), plus **3**, **13**

---

## 1. Explicitly Breaking Buckets 4 & 15

Buckets 4 and 15 closed $\|A\|_{p \to q}$ ($p > q$) on fitting matrices because it violates tensor submultiplicativity:
- $\|H_2\|_{\infty \to 1} = 2$ vs. $\|H_2^{\otimes 2}\|_{\infty \to 1} = 8 > 4$ (ratio `2.0`).

By contrast, for **all** $1 \le r \le \infty$ and **all** $1 \le p < \infty$ (including $r > p$), the absolutely $p$-summing norm satisfies:
$$\pi_p(T_1 \otimes T_2 : \ell_r^{n_1 n_2} \to \ell_p^{n_1 n_2}) \le \pi_p(T_1 : \ell_r^{n_1} \to \ell_p^{n_1})\,\pi_p(T_2 : \ell_r^{n_2} \to \ell_p^{n_2}).$$
**Proof (Pietsch domination + Fubini):** Given probability measures $\mu_1$ on $B_{\ell_{r'}^{n_1}}$ and $\mu_2$ on $B_{\ell_{r'}^{n_2}}$, applying $\pi_p(T_2)$ in the second index and $\pi_p(T_1)$ in the first yields $\|(T_1 \otimes T_2) z\|_p^p \le C_1^p C_2^p \iint |\langle a \otimes b, z \rangle|^p\,d\mu_1(a)\,d\mu_2(b)$, and $\|a \otimes b\|_{r'} = \|a\|_{r'}\|b\|_{r'} \le 1$, so $\mu_1 \otimes \mu_2$ is supported on $B_{\ell_{r'}^{n_1 n_2}}$. $\square$

Verified on the Bucket 4 Hadamard witness: $\pi_1(H_2 : \ell_\infty^2 \to \ell_1^2) = 4.0$ and $\pi_1(H_2^{\otimes 2} : \ell_\infty^4 \to \ell_1^4) = 16.0 = 4.0^2$ (ratio `1.0`).

Also verified explicitly: Haemers-fitting matrices ($Z_{ii}=1, Z_{ij}=0$ on non-edges) are Kronecker-closed, whereas Lovász $J$-on-non-edges matrices ($M_{ii}=1, M_{ij}=1$ on non-edges) are **not** Kronecker-closed: in $C_5^{\boxtimes 2}$, the non-adjacent pair $((0,0),(1,2))$ gives $(M_{C_5} \otimes M_{C_5})_{(0,0),(1,2)} = (\sqrt{5}-3)/2 = -0.381966 \ne 1$.

---

## 2. Summary of What Is Proved, What Is Only Numerical, and What Was Killed

### Family 1 — Haemers-fitting $Z$ under $\pi_p(Z : \ell_r^n \to \ell_p^n)^{\beta(r,p)}$ (`proved (written proof)` + exact $p=2$ SDP)
- **Universal Diagonal Kill Theorem:** With canonical exponent $\beta(r,p) = \max(p, r')$ (so $\phi(\overline{K}_m) = m$ and submultiplicativity holds for all $1 \le p < \infty, 1 < r \le \infty$), plugging the canonical basis $(x_k) = (e_k)$ into $\pi_p$ yields, for **any** (even asymmetric/complex) matrix $Z$ with $Z_{ii} = 1$:
  $$\pi_p(Z : \ell_r^n \to \ell_p^n)^{\beta(r,p)} \ge \left(\frac{1}{n}\sum_{i,j=1}^n |Z_{ij}|^p\right)^{\beta(r,p)/p} n \ge n,$$
  with equality at $Z = I_n$ (`K2=2, Kbar_2=2, Kbar_3=3, Kbar_4=4, P6=6, C5=5, C7=7, Cbar7=7`).
- At $r = 1$, $\pi_p(I_m : \ell_1^m \to \ell_p^m) = 1$ for all $p \ge 2$ (Khintchine/Jensen), failing Gate 1 validity.
- Verified at $p=2$ via CLARABEL SDP (`output.json`, `section3_family1_haemers_pi_p`): `pi2_linf_to_l2_sq = n` and `pi2_l1_to_l2_sq = 1.0` on all 8 graphs.

### Family 2 — Lovász-fitting $M$ under $\pi_p(M : \ell_r^n \to \ell_p^n)$ (`proved (written proof)` + numerical)
- **Self-space Interpolation Theorem ($r = p$):** For any arc-transitive graph $G$ (`K2, C5, C7, Cbar7`), any 1-symmetric Banach space $X$ (in particular $\ell_p^n$ for all $1 \le p \le \infty$), any operator ideal norm $\alpha \ge \|\cdot\|_{\mathrm{op}}$ ($\pi_p, \nu_p, i_p, \gamma_p$), and any (even asymmetric/complex) Lovász-fitting $M$:
  $$\alpha(M : X \to X) \ge \|\overline{M}\|_{X \to X} \ge \|\overline{M}\|_{2 \to 2} \ge \lambda_{\max}(\overline{M}) \ge \vartheta(G)$$
  via $\operatorname{Aut}(G)$-averaging, duality, and complex interpolation $[X, X^*]_{1/2} = \ell_2^n$. (On $\overline{C_7}$, reflection $r(x)=u+v-x \pmod 7$ swaps every ordered edge.)
- **Numerical confirmation** for $\|M\|_{p \to p}$ (full 2-parameter orbit optimization on $\overline{C_7}$, `section4_family2_lovasz_pi_p`):
  | $p$ | `K2` | `P6` | `C5` | `C7` | `Cbar7` | `C7 * Cbar7` |
  |---:|---:|---:|---:|---:|---:|---:|
  | 1.0 | 1.000000 | 5.000000 | 3.000000 | 5.000000 | 3.000000 | 15.000000 |
  | 1.25 | 1.000000 | 4.338201 | 2.595308 | 4.114454 | 2.631559 | 10.827429 |
  | 1.5 | 1.000000 | 3.566624 | 2.372758 | 3.647731 | 2.380858 | 8.684729 |
  | **2.0** | **1.000000** | **3.000000** | **2.236068** | **3.317667** | **2.109916** | **7.000000** |
  | 2.5 | 1.000000 | 3.394108 | 2.290672 | 3.466445 | 2.258581 | 7.829247 |
  | 3.0 | 1.000000 | 3.566624 | 2.372758 | 3.647731 | 2.380858 | 8.684729 |
  | 4.0 | 1.000000 | 4.218217 | 2.504038 | 3.923570 | 2.536552 | 9.952341 |
  | 6.0 | 1.000000 | 4.240401 | 2.663564 | 4.252409 | 2.695232 | 11.461229 |
  | $\infty$ | 1.000000 | 5.000000 | 3.000000 | 5.000000 | 3.000000 | 15.000000 |
- **Single-vector kill ($r = 1$, all $1 \le p < \infty$):** Testing $x = e_i$ gives $\pi_p(M : \ell_1^n \to \ell_p^n)^p \ge 1 + \Delta(\overline{G})$. Exact $p=2$ SDP: `K2=1, Kbar_2=2, Kbar_3=3, Kbar_4=4, P6=5, C5=3, C7=5, Cbar7=3`.
- **Rescaled $r = \infty, p = 2$ ($\pi_2(M : \ell_\infty^n \to \ell_2^n)^2 / n$):** Gives `K2=1, Kbar_2=4, P6=9, C5=5, C7=11.006916, Cbar7=4.451747` (i.e. $\vartheta^2$ on vertex-transitive graphs), but **fails Gate 1 validity** on non-vertex-transitive $\overline{K}_2 \sqcup K_2$ ($n=4, \alpha=3$): exact SDP yields $\sqrt{\pi_2^2/4} = 2.969562 < 3$.
- **$r = \infty, p = 1$ ($\alpha = 1/2$):** $\pi_1(M : \ell_\infty^n \to \ell_1^n)^{1/2} = (\sum |M_{ij}|)^{1/2} \ge \sqrt{n + 2|\overline{E}|}$ (`C5 >= 3.8730`, `C7 >= 5.9161`, `Cbar7 >= 4.5826`).

### Family 3 — $\pi_p$-Composition Dual Corner $\Theta_{\pi_p}^{\mathrm{comp}}(G)$ (`proved (written proof)` + numerical)
- Defined as $\max \{ \langle J, V^T U \rangle : (V^T U)_E = 0,\; \pi_p(U : \ell_{p'}^n \to \ell_p^k) \le 1,\; \pi_{p'}(V : \ell_p^n \to \ell_{p'}^k) \le 1 \}$.
- **Exact Duality Collapse:** For every matrix $M$ and every $1 < p < \infty$, the dual norm $\|M\|^*$ equals $\|M\|_{p \to p}$ identically (rank-1 $k=1$ gives $\|M\|^* \ge \|M\|_{p \to p}$; $\pi_p(U) \ge \|U\|_{\mathrm{entry}\,\ell_p}$ plus Hölder gives $\|M\|^* \le \|M\|_{p \to p}$). Hence $\Theta_{\pi_p}^{\mathrm{comp}}(G) = \min_{M \text{ Lovász-fitting}} \|M\|_{p \to p} \ge \vartheta(G)$ on every arc-transitive graph.
- Numerical check of `W_lov` entrywise norms $\|W\|_{\ell_p} \|W\|_{\ell_{p'}}$ confirms values strictly $> 1$ for $p \ne 2$ (`1.009838` on `C7` at $p=1.5, 3.0$; `1.023047` at $p=4.0$).

### Family 4 — PSD + $\pi_p(X : \ell_p^n \to \ell_p^n) \le 1$ Primal Corner (`proved (written proof)` for vertex-transitive $G$ + numerical)
- On every vertex-transitive graph $G$, Hölder on the rows of $X_{\mathrm{Lov}} \ge 0$ gives $\pi_p(X_{\mathrm{Lov}} : \ell_p^n \to \ell_p^n) \le (\sum_i \|t_i\|_{p'}^p)^{1/p} \le (\vartheta(G)/n)^{1/p'} \le 1$ for all $1 \le p < \infty$ (at $p=1$, the exact row-$\ell_\infty$ trace sum equals `1.0` on `K2, C5, C7, Cbar7`).
- Verified numerically on `K2, P6, C5, C7, Cbar7` across all 10 values $p \in [1.01, 10.0]$: every `ub_row <= 1.0` (e.g., on `C7`: `0.980918` at $p=1.01$, `0.602490` at $p=2.0$, `0.550959` at $p=3.0$, `0.494586` at $p=10.0$). Note: on non-vertex-transitive `P6`, the naive $\sum_i \|t_i\|_\infty$ bound is `1.003890` at $p=1$ (because $X_{ij}$ can slightly exceed $X_{ii}$), while all $p \ge 1.01$ row bounds remain strictly $< 1$ (`0.989608` at $p=1.01$, `0.644710` at $p=3.0$).
- Hence adding $\pi_p(X : \ell_p^n \to \ell_p^n) \le 1$ to Lovász's SDP is redundant and leaves $\vartheta(G)$ unchanged.

---

## 3. Gate Result (`verify_candidate.py`)

Ran `checks/verify_candidate.py --manifest manifest.json --json-out gate_result.json` on the exact Kronecker-submultiplicative functional $\phi_{\pi_3}^{\mathrm{H}}(G) = |V(G)|$:
- Gate 1 validity (`Kbar_2=2, Kbar_3=3, Kbar_4=4`): **PASS**
- Gate 1 submultiplicativity (`C5_sq=25 <= 25`, `C7_sq=49 <= 49`, `C7_x_Cbar7=49 <= 49`): **PASS**
- Gate 2 (`C5=5 >= sqrt(5)`): **PASS**
- Complement duality (`C7 * Cbar7 = 49 >= 7`): **PASS**
- Gate 3 (`Cbar7=7 > 2.109916`): **PASS**
- Gate 3 (`C7=7 < 3.317667`): **FAIL** (`margin = -3.682333`)

## Files
- `script.py` — complete verification script (runtime ~34s, zero warnings under `-W error`)
- `output.json` — full structured JSON output from `script.py`
- `evaluate.py`, `manifest.json`, `gate_result.json` — Species 2 gate artifacts from `checks/verify_candidate.py`
- `submission.json` — tournament submission record
- `README.md` — this summary
