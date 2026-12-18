# Generation 24 Phase A Surgical Obstruction Diagnosis — Track Wild2 (`#416`)

**Referee:** `@red-team`  
**Audit Script:** [`audit_gen24_wild2_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/redteam/audit_gen24_wild2_a.py) (`0.23s`, 1T, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings) + re-run of `verify_gen24_wild2.py` (`4.96s`, exit `0`).  
**Verdict:** **PASS WITH 2 SURGICAL PROOF PATCHES (`W2-24-1`, `W2-24-2`)** — All core claims (`\Phi_q(G) \ge \vartheta(G)`, `M_ON(f_8) = 2.047810 < \sqrt{5}` `G1/G3` refutation, `Thm W2-19`, `Thm W2-20`) are 100% sound and independently verified, with two clean proof-statement fixes required in `Thm W2-18(a)–(b)` for Phase D.

---

## 1. Verified Results
- **`Thm W2-18(a)` Core Seal ($\Phi_q(G) \ge \vartheta(G)$):** 8-line polar symmetrization $H_{\mathrm{sym}} = \frac{1}{2}(U\Sigma U^* + V\Sigma V^*)$ + Operator Jensen + Hölder is 100% airtight for every $q \in [1, \infty)$, rank $r \ge 1$, and arbitrary complex non-Hermitian handle $H$, independently stress-tested on `C_5, C_7, C_7^c` (`50` complex handles $\times$ `4` $q$-values each).
- **`Thm W2-18(b)` `G1/G3` Refutation of $M_{\mathrm{ON}}$:** Independent global `SO(3)` grid + multi-start Nelder–Mead optimization reproduces `M_ON(f_m) = 2.763131, 2.421001, 2.047810, 2.006359` for $m = 2, 4, 8, 12$ to `6` digits, confirming `M_ON(f_8) < sqrt(5)` and `M_ON(f_8^{\otimes 2}) >= 5.0 > 4.1935 = M_ON(f_8)^2`.
- **`Thm W2-19` & `Thm W2-20(a)–(c)`:** Fresh-seed $k$-D FFT unweighted Hoffman on `(10, 4)` and `(12, 5)` `Rand`/`HeavyEdge` confirms `med Hoff^{1/n} < med B_{\alpha_1}^{1/n}` and `100%` adherence to `W2-20(b)`'s inverse hyperplane exclusion law $|E_U \cap (\chi^*)^\perp|/|E_U| \le \frac{\cos(\pi/7)-\gamma}{1+\cos(\pi/7)} < 0.473952$. Exact `U_rep = Delta_3(C_7^d)` eigenvalues (`B_{\alpha_1}, Hoff >> TH7^d`) and `W2-20(c)` additive $\tilde{\phi}_3$ threshold (`0.947905*n`) verified to machine precision.

---

## 2. Surgical Proof Patches Required in Phase D

### Patch `W2-24-1`: Unproved Limit Claim $\lim_{q \to \infty} \Phi_q(G) = \xi_f(G)$ (`gen24_wild2_report.md` L17 & L40)
- **Failure Mechanism:** L17 & L40 assert $\lim_{q \to \infty} \Phi_q(G) = \xi_f(G)$ with zero proof and zero numerical check, conflating von Neumann entropy $H_1(\rho) = S(\rho)$ with Hartley rank entropy $H_0(\rho) = \log\operatorname{rank}(\rho)$.
- **Exact Dual Identity (3 Lines):** By Schatten Hölder ($\frac{1}{q} + \frac{1}{q'} = 1$, $q' = \frac{q}{q-1} \in (1, \infty]$) + Sion minimax on $\rho(p) := \frac{1}{r}\sum_{i \in V} p_i P_i$:
  $$\Phi_q(G) \;=\; \inf_{\text{rank-}r\text{ POR }\{P_i\}} \frac{1}{r}\max_{p \in \Delta(V)} \exp\!\Bigl(H_{\frac{q}{q-1}}\bigl(\rho(p)\bigr)\Bigr), \qquad H_\alpha(\rho) = \frac{1}{1-\alpha}\log\operatorname{Tr}(\rho^\alpha).$$
  Taking $q \to \infty$ sends $q' \to 1^+$ (von Neumann entropy $S$, NOT $H_0$!), yielding the **Holevo–projector invariant**:
  $$\lim_{q \to \infty} \Phi_q(G) \;=\; \Phi_{\mathrm{Hol}}(G) \;:=\; \inf_{\text{rank-}r\text{ POR }\{P_i\}} \exp\!\Bigl(C_{\mathrm{Holevo}}\bigl(i \mapsto \tfrac{1}{r} P_i\bigr)\Bigr) \;\le\; \xi_f(G).$$
  On a fixed Lovász OR in $\mathbb{R}^3$ (`d/r = 3.0`), `audit_gen24_wild2_a.py` confirms $\lim_{q \to \infty} \inf_H \Phi_q(\{u_i\}, H) = \exp(S(\rho_{\mathrm{unif}})) = \mathbf{2.917498} < 3.0$ on $C_5$ and $\mathbf{2.876050} < 3.0$ on $C_7^c$ (matching the exact Rényi–Holevo dual at $q = 2, 5, 100$ to `< 1e-10`).
- **Required Patch:** Replace `lim_{q -> inf} Phi_q(G) = xi_f(G)` with the proved exact identity `lim_{q -> inf} Phi_q(G) = Phi_Hol(G) <= xi_f(G)` (and include the 3-line Rényi–Holevo duality proof, which also certifies monotonicity in $q$).

### Patch `W2-24-2`: Factor-of-2 Loss in Rank-1 PPT Lifted OR (`gen24_wild2_report.md` L44)
- **Failure Mechanism:** For decomposable PPT $C = A + B^\Gamma$ ($A, B \succeq 0$), L44 lifts $\{u_i\}$ to the **rank-1** unit vector $w_i = \frac{1}{\sqrt{2}}((u_i \otimes u_i) \oplus (u_i \otimes \bar{u}_i))$ with handle $K = A \oplus B$. Because of the $\frac{1}{\sqrt{2}}$ normalization, $\langle w_i, K w_i \rangle = \mathbf{\frac{1}{2}} f(u_i)$ (verified `0.1000 == 0.5 * 0.2000` on $C_5$), so Lovász $\vartheta$ on $\{w_i\}$ only proves $\frac{\operatorname{Tr}(A) + \operatorname{Tr}(B)}{\min_i f(u_i)} \ge \mathbf{\frac{1}{2}}\vartheta(G)$, NOT $\ge \vartheta(G)$!
- **Required Patch (1-Line Exact Fix):** Replace the rank-1 vector $w_i$ with the **rank-2 POR** $P_i := (u_i u_i^* \otimes u_i u_i^*) \oplus (u_i u_i^* \otimes \bar{u}_i \bar{u}_i^*)$ ($P_i P_j = 0$ on non-edges, $\operatorname{Tr}(K P_i) = f(u_i)$ with **no** factor of $1/2$), and invoke `Thm W2-18(a)` at $q = 1$: $\frac{\operatorname{Tr}(A) + \operatorname{Tr}(B)}{\min_i f(u_i)} = \frac{\operatorname{Tr}(A \oplus B)}{\min_i \operatorname{Tr}((A \oplus B) P_i)} \ge \Phi_1(G) = \vartheta(G)$.
