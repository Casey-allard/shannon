# Generation 24 Phase A Surgical Obstruction Diagnosis — Track Wild (`#419`)

**Referee:** `@red-team`  
**Audit Script:** [`audit_gen24_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/redteam/audit_gen24_wild_a.py) (`0.01s`, 1T, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings) + re-run of `verify_gen24_wild.py` (`0.06s`, exit `0`).  
**Verdict:** **PASS WITH 1 SURGICAL SOUNDNESS CORRECTION (`W24-1`)** — Pillars 2 (`Thm W32.2(a)–(c)`), 3 (`Thm W32.3(a)–(c)`), and `Thm W32.1(a)–(b)` are 100% airtight and verified (with `W32.2(a)` & `W32.2(c)` standing out as publication-grade zero-computer seals); `Thm W32.1(c)` contains one false claim on non-tracial `NPA_k^{nontr}(C_5)` that must be patched in Phase D.

---

## 1. Verified Results
- **`Thm W32.1(a)–(b)` VERIFIED:** Non-tracial projector-frame pinching $\Psi_q^{\mathrm{pinch}}(G) = \vartheta(G)$ ($\forall q \ge 1$, Araki–Lieb–Thirring + spectral purification; $0 < q < 1$ fails soundness), quaternionic $\mathbb{H}^d \hookrightarrow \mathbb{R}^{4d}$ rank-4 projector collapse $\vartheta_{\mathbb{H}} \equiv \vartheta$, $M_r(\mathbb{C})$-fitting $\ge H_f^{\mathbb{C}}(G) = 3.5$, dual Grothendieck $\gamma_2^* \ge |V(G)|$.
- **`Thm W32.2(a)–(c)` VERIFIED (LANDMARK):**
  - 2-line Maximal $\otimes$-Closed Copositive Cone Theorem ($\mathcal{K} \subseteq \mathrm{PSD}$ via $z = (x_+, x_-)^\top$, $z^\top(P_2 \otimes A)z = x^\top A x$) verified on $C_7$ (`-0.801938 == lam_min`).
  - Uncalibrated $\gamma$-cone floor AND unconditional $A^{\otimes(2k+1)}$ elimination of $|\lambda_{\min}(A)| > \lambda_{\max}(A)$ (via even-parity $z_m = \frac{1}{2}((v_++v_-)^{\otimes(2k+1)} + (v_+-v_-)^{\otimes(2k+1)}) \ge 0$) independently verified airtight.
  - Zero-computer 2-copy copositive-square barrier on $C_7$: $D_7 \times D_7$ independent-factor averaging cleanly preserves $\bar{A} \otimes \bar{A} \in \mathcal{COP}_{49}$; exact $X_{\mathrm{Gal}} = X_0 P_2$ coefficients `(-20.671011, +28.793619)` covering `c in (a1, 1.272861)` and exact $X_{S_{10}}$ polynomial `10 - (32+52c)/t + 100/t^2 < 0` covering `c >= 0.67` verified to `< 1e-11` (`max min(X_Gal, X_S10) < 0` on full grid). *(Tiny notation note: specify $(P_2)_{i, 2i \bmod 7} = 1$, i.e. $P_2 e_{2i} = e_i$, so $P_2 \bar{A} P_2^\top$ maps DFT mode $1 \leftrightarrow 4 \equiv -3$.)*
- **`Thm W32.3(a)–(c)` VERIFIED:** Circular asymptotic-spectrum curve $g_\phi(p/q) = \phi(\overline{K_{p/q}})$ is well-defined ($m$-scaling invariant) and monotone, exact identifications $\overline{K_{7/3}} \cong C_7^c, \overline{K_{5/2}} = C_5, \overline{K_{7/2}} = C_7$, exact Lovász benchmarks (`g(12/5)=2.143594`, `g(8/3)=4(2-sqrt(2))`, cusp `2.6612 < 3 < 3.0079`), and `(0, +, 0, 0, -)` triple-crossing obstruction $\phi(C_7^c) \in (2.109916, \sqrt{5}]$.

---

## 2. Surgical Soundness Catch Required in Phase D

### Catch `W24-1`: False Collapse Claim on Non-Tracial `NPA_k^{nontr}(C_5)` (`gen24_wild_report.md` L28 & `#419`)
- **Claim Refuted:** L28 states: *"Simultaneously, because $\alpha^*(C_5) = 2 < \sqrt{5}$, single-copy $k \ge 2$ non-tracial `NPA_k^{nontr}(C_5)` collapses to `2 < sqrt(5)` (`G1` fail) — proving `NPA_2^{tr}`'s `C_5 = 2` collapse was never a trace artifact!"*
- **Explicit Counterexample (`audit_gen24_wild_a.py`):** Dropping the trace axiom $\tau(AB) = \tau(BA)$ from Gen 22's single-party projector-sum hierarchy $\mathrm{NPA}_k^{\mathrm{tr}}(G) = \sup_\tau \tau(\sum_{v \in V} X_v)$ ($X_v^2 = X_v = X_v^*$, $X_v X_w = 0$ on edges) yields $\mathrm{NPA}_k^{\mathrm{nontr}}(G) = \sup_\varphi \varphi(\sum_{v \in V} X_v)$. Taking the 3D Lovász umbrella of $C_5^c = C_5$ ($X_i = u_i u_i^T$, $X_i X_{i+1} = 0$) and the **pure non-tracial vector state** $\varphi(A) = \langle c, A c \rangle$ yields a 100% feasible moment matrix $M_k(\varphi) \succeq 0$ at **EVERY** level $k \ge 1$ (explicit `16x16` $M_2(\varphi)$ verified `min_eig = -8.01e-16 >= 0`) with objective
  $$\varphi\!\left(\sum_{i=0}^4 X_i\right) \;=\; \mathbf{\sqrt{5} \;=\; 2.236068 \;>\; 2} \qquad \bigl(|\varphi(X_0 X_2 X_0) - \varphi(X_2 X_0)| = 0.1056 > 0\bigr).$$
- **Root Mathematical Mechanism:**
  1. By Cabello–Severini–Winter (2014) (Exclusivity Principle), the **non-tracial** single-party hierarchy satisfies **$\mathrm{NPA}_k^{\mathrm{nontr}}(G) = \mathrm{NPA}_\infty^{\mathrm{nontr}}(G) = \vartheta(G)$ identically for ALL $k \ge 1$ and ALL graphs $G$** (it passes `G1`, is $\boxtimes$-multiplicative, and is permanently sealed at $= \vartheta(G)$, NOT collapsed to `2`).
  2. Therefore, Gen 22's `NPA_2^{tr}(C_5) = 2 < sqrt(5)` collapse **WAS** genuinely caused by the trace axiom (which excludes pure non-commuting vector states $\langle c, \cdot c \rangle$).
  3. Meanwhile, the **2-player synchronous** independence game (whose integer value is $\alpha^*(C_5) = \lfloor \vartheta(C_5) \rfloor = 2$) is automatically **tracial** by Paulsen–Severini–Stahlke–Todorov–Winter (2016)!
- **Required Patch (`W24-1`):** Replace L28's false `C_5 = 2` claim on `NPA_k^{nontr}` with the exact two-part seal: (i) single-party **non-tracial** $\mathrm{NPA}_k^{\mathrm{nontr}}(G) \equiv \vartheta(G)$ ($\forall k \ge 1$, passes `G1`, sealed at $= \vartheta$); (ii) **2-player synchronous** bipartite games force tracial states (Paulsen et al. 2016), explaining why both `NPA_2^{tr}` and $\alpha^*(C_5) = 2$ break `G1`. Add an explicit numerical check of $M_2(\varphi) \succeq 0$ achieving $\sqrt{5}$ on $C_5$ in Phase D.
