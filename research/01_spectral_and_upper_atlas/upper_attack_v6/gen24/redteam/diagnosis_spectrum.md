# Generation 24 Phase A Surgical Obstruction Diagnosis — Track Spectrum (`#427`)

**Referee:** `@red-team`  
**Audit Script:** [`audit_gen24_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/redteam/audit_gen24_spectrum_a.py) (`26.34s`, 1T, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings) + full re-run of `verify_gen24_spectrum.py` (`48.59s`, exit `0`).  
**Verdict:** **PASS WITH 1 SURGICAL SOUNDNESS CORRECTION (`S24-1`)** — `Thm S79(a)–(c)`, `Thm S80(a)` (landmark 4-line universal separable-marginal umbrella seal!), `Thm S80(b)`, and the exact closed-form formulas in `Thm S80(c)` are **100% verified and airtight**; however, the claim in `Thm S80(c)` that $\tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(S_G)$ is **$\boxtimes$-submultiplicative (`G3`-sound)** is **FALSE** and explicitly refuted via both exact SDP and closed form.

---

## 1. Verified Results
- **`Thm S79(a)–(b)` VERIFIED:** Exact 2-line `wt <= k` snap propagation to all $m \ge m_0$ via $Y_m = Y_{m_0} \otimes y_0^{\otimes(m-m_0)}$ is 100% airtight (kills all $\sum_{j=0}^k \binom{m-1}{j}|E|^j$ channels without symmetrization). Independent global primal LPs on $G_3^{\boxtimes m}$ (`m = 2..6`, up to `13,841,287,201` vertices) match Table `S79(b)` to 5–6 digits: `m=2`: `0.370462`; `m=3`: `0.141445 | 0.490981`; `m=4`: `0.027009 | 0.185010 | 0.548783`; `m=5`: `0.000000 (SNAP!) | 0.060982 | 0.230817 | 0.581293`; `m=6`: `0.000000 | 0.000000 (EXACT wt<=1 SNAP!)`.
- **`Thm S79(c)` VERIFIED:** Independent `35 x 35` Clarabel SDP confirms $\vartheta'(G_5[E], w_5) = 1.381468 = W_S$ (`0.000000` gap) and strict Schur-complement PSD margin `t = +0.051646 > 0` on uniform `oid=16` leakage.
- **`Thm S80(a)` VERIFIED (LANDMARK):** 4-line zero-computer proof of $M_{\mathcal{C}}(f) \ge \vartheta(G)$ for **every** degree-$2m$ nonnegative polynomial $f \ge 0$ (SOS or non-SOS!) and **every** cone $\mathcal{C}_m(d) \supseteq \operatorname{SEP}_m(d)$ is 100% airtight (lifted OR $w_i = u_i \otimes (H^{1/2} u_i / \sqrt{u_i^\top H u_i})$ + SDP strong duality + $X_m^* = \sum_i w_i^*(u_i u_i^\top)^{\otimes m}$). Independently verified on $C_5$ (`<f_8, X_8*> = 2.236068 == sqrt(5) > M_ON = 2.0478`) and $C_7$ (non-SOS Choi–Lam `Q_CL + x_4^2||x||^2` gives `4.569222 >= TH7`).
- **`Thm S80(b)` VERIFIED:** Reconciles `W32.1(c)` & `#424` `W24-1`; 3-line zero-computer proof of $\alpha_{qc}(C_5) = \alpha_{qc}(C_7^c) = 2$ is airtight *(tiny wording polish in L78: write $A_{1,u}B_{3,w}|\psi\rangle = 0 \implies \langle\psi|A_{1,u}B_{3,w} = 0$ rather than operator-zero $A_{1,u}B_{3,w}=0$, since winning only forces vanishing on $|\psi\rangle$)*.
- **`Thm S80(c)` Closed Forms VERIFIED:** `PPT_tight(S_G) == |V(G)|` (3-line proof airtight) and `PPT_dual(S_G) == d_bar + max(1, -lmin(A_G))` on every Abelian Cayley graph independently verified via Clarabel SDPs on `K_2, Kbar_2, K_3, C_4, C_5, C_7, C_7^c` (`err < 1e-6`), and classical-channel Choi invariance $J_{\mathcal{N}_G}^\Gamma = J_{\mathcal{N}_G}$ locks diagonal-pinched Choi SDPs at $\bar{\chi}_f(G) = 3.5$.

---

## 2. Surgical Soundness Correction Required in Phase D

### Catch `S24-1`: $\tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(S_G)$ FAILS Gate `G3` ($\boxtimes$-Submultiplicativity) (`gen24_spectrum_report.md` L81 & L84 & `#427`)
- **Claim Refuted:** L81 & L84 assert that $\tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(S_G) := \min\{\|\operatorname{Tr}_B(T)\|_{\mathrm{op}} : T \succeq 0,\; (T - \Phi_n)^\Gamma \succeq 0,\; T \in S_G \otimes M_B\}$ is *"100% $\boxtimes$-submultiplicative (`G3`-sound!)"*.
- **Minimal Counterexamples (`audit_gen24_spectrum_a.py` — BOTH exact Clarabel SDP & closed-form formula):**
  - **4-Vertex Minimal Counterexample ($K_2 \boxtimes \overline{K_2} = K_2 \sqcup K_2$, exact SDP):**
    $$\tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(K_2) = 1.000000, \quad \tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(\overline{K_2}) = 2.000000, \quad \text{yet} \quad \tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}(K_2 \boxtimes \overline{K_2}) = \mathbf{3.000000} \;>\; 1 \times 2 = \mathbf{2.000000}!$$
  - **Cycle Squares (Abelian Cayley exact closed form):**
    - $C_4^{\boxtimes 2}$: `11.000000 > 9.000000` (`1.222x`);
    - $C_5^{\boxtimes 2}$: `18.854102 > 13.090170` (`1.440x`);
    - $C_7^{\boxtimes 2}$: `43.405813 > 33.662481` (`1.289x`).
- **Root Mathematical Mechanism:** Unlike $T \succeq \Phi_n$ (which is $\otimes$-closed because $\Phi_n \succeq 0$ gives $T_1 \otimes T_2 - \Phi_{n_1} \otimes \Phi_{n_2} = (T_1 - \Phi_{n_1}) \otimes T_2 + \Phi_{n_1} \otimes (T_2 - \Phi_{n_2}) \succeq 0$), the partial-transpose constraint $(T - \Phi_n)^\Gamma \succeq 0$ is **NOT $\otimes$-closed** because
  $$(T_1 \otimes T_2 - \Phi_{n_1} \otimes \Phi_{n_2})^\Gamma \;=\; (T_1 - \Phi_{n_1})^\Gamma \otimes T_2^\Gamma + \underbrace{\Phi_{n_1}^\Gamma}_{=\,\mathrm{SWAP}_{n_1} \not\succeq 0} \otimes (T_2 - \Phi_{n_2})^\Gamma,$$
  where $\mathrm{SWAP}_{n_1}$ has eigenvalue `-1` on the antisymmetric subspace (and $T_2^\Gamma$ is not constrained to be $\succeq 0$)!
- **Required Patch (`S24-1`) & Oracle Impact (`G24-S2(a)`):**
  1. Remove the `G3`-soundness / $\boxtimes$-submultiplicativity claim for $\tilde{\vartheta}_{\mathrm{PPT\text{-}dual}}$ in `Thm S80(c)` (retaining its valid 1-copy soundness $\ge \alpha(G)$ and its exact Abelian Cayley closed form $\overline{d}(G) + \max(1, -\lambda_{\min}(A_G))$ — and contrasting it against `PPT_tight`, which IS `G3`-sound because it requires BOTH $T \succeq \Phi_n$ AND $T^\Gamma \succeq 0$, collapsing to $|V(G)|$!).
  2. Flag in Phase D that any `G24-S2(a)` operator-system SDP relying on $(T - \Phi_n)^\Gamma \succeq 0$ faces the exact same $\mathrm{SWAP}_n \not\succeq 0$ `G3` failure unless it enforces $T \succeq \Phi_n$ (or an explicitly $\otimes$-closed cone).
