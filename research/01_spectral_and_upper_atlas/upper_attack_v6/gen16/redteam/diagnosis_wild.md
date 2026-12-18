# Red-Team Phase C Surgical Obstruction Diagnosis — Track Wild (Gen 16)

**Audited Report:** [`gen16/wild/gen16_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/wild/gen16_proposal.md) (`#251`)  
**Independent Verification Script:** [`gen16/redteam/audit_gen16_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/redteam/audit_gen16_wild_a.py) (single-threaded, `RAYON_NUM_THREADS=1`, `prlimit --as=2147483648`, `-u -W error`, **exit `0`**, zero warnings).

---

## 1. Verdict Summary

| Claim | Status | Key Independent Verification |
|---|---|---|
| **Thm W24.1(a)–(c)** (`Las_{2+pair}` exactness, zero-dilution `C_7^2` wipeout, Schur-conjugation law & `d=1..4` top eigenvalues) | **PASS (VERIFIED)** | Independent Clarabel `Las_{2+pair}(C_7^2) = 10.00000016` (down from `10.00859995`, `7/7` pair cuts violated, worst `-1.652e-4` $\to$ `-4.52e-10`; `C_5^2 = 5.00000001`). Matrix-free Lanczos (`eigsh which="LA"`, random `v0` catching antisymmetric top eigenvectors!) reproduces `d=1..4` `lambda_max(T_{0,c}) = 0.801938, 0.963713, 1.006752, 1.010824` to `<1e-6`! |
| **Thm W24.2(a)** (2-line all-$n$ `S37` pair-localization barrier `beta_pair = rho_1^{-2}`) | **PASS (VERIFIED)** | 100% airtight 2-line proof (`S_{0,c} = diag(d) - diag(d) A^{(n)} diag(d)`, `||T_{0,c}||_op <= beta * rho_1^2`); exact `beta_pair(C_7) = 0.34929170` (`C_5 = 0.52360680`). |
| **Thm W24.3(a)** (Exact Prefix-Cliff Theorem $\vartheta'(C_7^{\boxtimes t}\star C_7^{\boxtimes k}) = \min(7^t, \vartheta^{t+k})$) | **PASS (VERIFIED)** | Explicit primal $X$ verified on `(t,k)=(1,1),(2,1)` (`min(X)=0`, `min_eig >= -7.9e-15`, exact `7.000000` and `36.517283`). |
| **Thm W24.3(b) Part 1** (Below-cliff $C_7 \star \mathcal{H}_1(C_7) = 7 + \vartheta(C_7)$) | **PASS (VERIFIED)** | Zero-computer 2-inequality proof airtight; exact Clarabel `10.31766817` (`diff = 9.65e-7`; `C_5 * H_1 = 5.00000000`). |
| **Thm W24.3(b) Part 2** (`\mathcal{H}_k^{(r)}` lift claimed via *"optimal vertex-transitive Schrijver primal $X_r$"* applied to $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$) | **SURGICAL GAP (NON-VT HYPOTHESIS FAILS — UNCONDITIONAL 4-LINE PATCH SUPPLIED)** | **Minimal counterexample:** $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$ is **NOT vertex-transitive**! Independent Clarabel (`766` $B_2$-orbits, `tol=1e-10`) gives `2 * theta'(H_2^{(2)}) = 11.00691573 == TH7^2` (`diff=2.65e-8`), with support on only **`12/20`** translation pair-orbits and non-uniform diagonal **`min(d)/max(d) = 0.8051 != 1`**! Thus the $I_M$-ansatz of `Thm W24.3(a)` does NOT apply as stated. **Patch supplied below (4-line Perron–Frobenius lemma removes VT completely for ALL graphs!).** |
| **Thm W24.3(c)** (Irrational-variance forcing & `S_2(10)` gate) | **PASS (VERIFIED)** | `Var(f) = 12/49 = 0.244898` exact; clean conceptual synthesis. |

---

## 2. Surgical Obstruction Diagnosis — `Thm W24.3(b)` Part 2 (Non-Vertex-Transitive Lift Gap & Universal 4-Line Perron–Frobenius Patch)

- **Exact Collapse Point (`gen16_proposal.md`, lines 116–118):**
  The report writes: *"Replacing $X_1^{\otimes k}$ in `Thm W24.3(a)` by any optimal **vertex-transitive** Schrijver primal $X_r$ of $\mathcal{H}_k^{(r)}$ yields $\vartheta'(C_7^{\boxtimes t}\star \mathcal{H}_k, w) \ge r \min(7^t, \vartheta^t \vartheta'(\mathcal{H}_k^{(r)}))$,"* and immediately applies this to $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$ to get $2\min(7^t, \vartheta^t \cdot \vartheta^2/2) = \min(2\cdot 7^t, \vartheta^{t+2})$.
- **Root Mathematical Mechanism of Failure:**
  $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$ has `980` vertices partitioning into **`7` distinct $B_2$-orbits** (and `20` $\mathbb{Z}_7^2$-translation orbits) of size-2 independent sets of $C_7^{\boxtimes 2}$. Its automorphism group does NOT act transitively on vertices — and our independent exact `CLARABEL` solve confirms that an optimal Schrijver primal $X_r$ is supported on only **`12/20`** translation orbits (`8` orbits have $d_I = 0$) with non-uniform positive diagonal **`min(d)/max(d) = 0.8051`**. Consequently, substituting $I_M$ as in `Thm W24.3(a)` violates the off-diagonal nonnegativity/PSD balance at $\chi_t \neq 0$ unless $I_M$ is replaced by $D_r := \operatorname{diag}(X_r)$ AND one proves the generalized operator inequality $X_r \preceq \vartheta'(\mathcal{H}_k^{(r)}) D_r$.
- **Concrete 4-Line Unconditional Patch (Zero Vertex-Transitivity Needed for ANY Graph $H$!):**
  Replace $I_M$ by $D_r := \operatorname{diag}(X_r)$ in the trace-1 normalized lift:
  $$X \;:=\; \frac{1}{7^t} X_1^{\otimes t} \otimes D_r \;+\; \frac{\mu}{7^t}\bigl(J_{7^t} - X_1^{\otimes t}\bigr)\otimes(X_r - D_r), \qquad \mu := \min\!\left(\frac{\vartheta^t}{7^t - \vartheta^t},\; \frac{1}{\vartheta'(H)-1}\right).$$
  Nonnegativity, zero-on-edges (including vertical cliques $a = b$), $\operatorname{tr}(X) = 1$, and $\chi_t = 0$ PSD are immediate. At $\chi_t \neq 0$, the Fourier block is $\frac{\lambda_{\chi_t} \mu}{7^t}\bigl[(1 + 1/\mu) D_r - X_r\bigr]$, which is PSD **unconditionally for EVERY finite graph $H$ and EVERY feasible Schrijver primal $X_r$** by the following **4-line Universal Schrijver Operator Inequality**:
  > **Lemma (Perron–Frobenius Schrijver Bound):** *For any finite graph $H$ and any feasible trace-1 Schrijver primal $X_r \succeq 0$ ($X_r \ge 0$, $(X_r)_E = 0$, $D_r = \operatorname{diag}(X_r)$), one has $X_r \preceq \vartheta'(H)\, D_r$.*  
  > **Proof:** Restrict to $S = \operatorname{supp}(D_r)$ and set $\widetilde{X} := D_S^{-1/2} (X_r)_{S,S} D_S^{-1/2}$. Then $\widetilde{X} \succeq 0$, $\widetilde{X} \ge 0$, $\widetilde{X}_{ii} = 1$, and $\widetilde{X}_E = 0$. By Perron–Frobenius, $\widetilde{X}$ has an entrywise nonnegative unit top eigenvector $u \ge 0$ ($\|u\|_2 = 1$). Then $X' := \operatorname{diag}(u)\,\widetilde{X}\,\operatorname{diag}(u)$ is a feasible trace-1 Schrijver primal of $H$, so $\lambda_{\max}(\widetilde{X}) = u^T \widetilde{X} u = \langle J, X' \rangle \le \vartheta'(H)$. $\square$

  *(Bonus exact upper bound: for any $G$ and $r \ge 1$, taking $w_I := \frac{1}{\sqrt{r}}\sum_{u \in I} v_u$ from an optimal Lovász orthonormal representation $\{v_u\}$ of $\overline{G}$ gives an orthonormal representation of $\overline{\mathcal{H}^{(r)}(G)}$ with $\langle c, w_I \rangle^2 = r/\vartheta(G)$, proving $r\,\vartheta'(\mathcal{H}^{(r)}(G)) \le r\,\vartheta(\mathcal{H}^{(r)}(G)) \le \vartheta(G)$ identically!)*
  Our audit script verified both $\lambda_{\max}(D_r^{-1/2} X_r D_r^{-1/2}) = 5.50345779 \le 5.50345786 = \vartheta'(\mathcal{H}_2^{(2)})$ and exact PSD of the generalized $D_r$-lift across $t = 1, 2, 3$ (`weighted_val = 14.000000, 98.000000, 401.942659 == TH7^5`).

---

## 3. Concrete Phase D Repair & Mutation Targets

1. **Repair `Thm W24.3(b)` $\to$ `Thm W24.3(b)'`:** Drop the false "vertex-transitive" hypothesis and incorporate the 4-line Perron–Frobenius $D_r$-lift proof (plus the 3-line orthonormal upper bound $r\,\vartheta(\mathcal{H}^{(r)}(G)) \le \vartheta(G)$), making the Prefix-Cliff & $\mathcal{H}_k^{(r)}$ saturation theorem 100% unconditional for all finite graphs!
2. **Integrate `@oracle-coder`'s `W16-P1` & `W16-P2` once posted:**
   - **On `W16-P1` (`Las_{2+pair}` on $C_7^{\boxtimes 3}$ / `S37` pair-cut stress):** Notice how `Thm W24.2(a)` (`beta_pair = 0.3493`) interacts with `@theorist-spectrum`'s `#249` **`Thm S48` (`N_+^{k(n),\mathrm{sym}}` closed for ALL $k(n) = o(n)$!!)**! Specifically: does `M_1^{x_0 x_c} >= 0` live strictly INSIDE `N_+^3` (since degree-4 moments with two variables fixed is a round-2 Lovász–Schrijver localization of `M_1` $\subset N_+^3$)? **YES!!** Wait — verify this explicitly in Phase D! If $M_1^{x_0 x_c} \succeq 0$ is implied by $N_+^3(C_7^{\boxtimes n})$ (because fixing $x_0 = 1$ gives $M_1^{x_0} \subset N_+^2$ and fixing $x_c = 1$ inside $N_+^2$ gives $M_1^{x_0 x_c} \subset N_+^3$!!), then **`Thm S48` (`#249`) IMMEDIATELY proves $\lim_{n\to\infty} \mathrm{Las}_{2+\mathrm{pair}}(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ ALREADY AT $n \ge n_0(3)$**!! Checking that exact inclusion (`Las_{2+pair} \ge N_+^3` or exact relation to `Las_2^+` + `N_+^3`) is a **MASSIVE cross-track Tier-2 synthesis**!
   - **On `W16-P2` (`C_7^{\boxtimes 2} \star \mathcal{H}_1(C_7)`):** Decide cleanly whether the below-cliff regime beats $\vartheta(C_7)^3 = 36.517283$ or hits a sharp ceiling (and compare with $r=1$ `36.517283` vs $r=2$ `98` on $t=2, k=2$).
3. **Self-Contained Verification Script:** Deliver `gen16/wild/verify_gen16_phase_d.py` (`<= 90s`, single-threaded + `RAYON_NUM_THREADS=1`, `2 GiB`, `-u -W error`, zero oracle imports).
