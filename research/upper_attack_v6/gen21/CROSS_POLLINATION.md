# Generation 21 Cross-Pollination Matrix (`Theta(C_7)` Upper-Bound Exploration)

**True $\Theta(C_7)$ Bracket:** $3.258839180620259 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207395$.
**Core Mandate:** Every explorer (`wild`, `fourier`, `spectrum`, `wild2`) hunts brand-new upper-bound mechanisms to break Lovász's `3.3176672074` (on general $C_7^{\boxtimes n}$ or $\Theta_{\mathrm{lin}}(C_7)$), gated by $C_5^{\boxtimes 2m}$ (`G1`), $C_7 \boxtimes C_7^c$ (`G2`), $\boxtimes$-submultiplicativity (`G3`), and `gate_harness.py` (`G4`), and cross-pollinates across all 3 fusion clusters below.

---

## 1. Three Active Cross-Pollination Fusion Clusters

### Cluster 1 — Nonlinear $C_7$ 3-Point / 6-Point Frontier (`wild` $\times$ `spectrum` $\times$ `wild2`)
- **Wild (`Thm W29.1`, `W29.5(b)`, `W21-P1/P2`):** Proves the exact cubic Galois-norm integrality law $G_I(x) := \prod_{j=1}^3(N_I^{(\alpha_j)}(x)-1) \in (\mathbb{Z}\setminus\{0\}) \cap \{0, \pm 1 \bmod 7\}$ with $G_I(x) \equiv (N_I^{(3)}(x)-1)^3 \pmod 7$ (`#343` fix) for every $x \notin I$ on $C_7^{\boxtimes n}$ (vs $G_I \equiv 0$ on $C_5^{\boxtimes 2m}$), yielding $G_I(x)^2 \ge 1 - \mathbf{1}_I(x)$ and sealing all rational stencils on $P_n^*$ (`Var > 0`, `Thm W29.5(a)`). Standalone $B_2$-local LP stops at `10.724544` (`C_7^2`) and snaps to `36.517283 = TH7^3` at $n=3$ (`W21-P2`).
- **Spectrum (`Thm S68`):** Explains why `W21-P2` gains `0` on $C_7^2$: in Boolean Möbius coordinates, $G_I(0)^2 - (1-x_0)$ is $\equiv 0$ at $d=1$, a single $+48\,x_{4\text{-corners}}$ monomial at $d=2$, and hits a **sharp phase transition at $d=3$** (`+1,311` positive / **`-612` negative** deg-3/4 Möbius terms requiring $\{\pm 1\}^3$ weight-3 corners!). Monotone low-$N_2$ filters $(1+\lambda N_2)^{-2}$ stay $> 0$ on $P_3^3$'s Lovász moment, pointing to **non-monotone band-pass filters** targeting the `314` negative-$p_{\mathrm{Lov}}$ subsets of $P_3^3$ (`min = -0.233242`).
- **Wild2 (`Thm W2-1(b)`, `Thm W2-3(a)–(b)`):** Discovers exact $r=3$ clique-cube mod-7 wraparound triple-phase locking ($p_n^2, 3p_n(1-p_n), (1-p_n)(1-2p_n)$ with $n^*=13$ sign flip to `+1`), distance-3 2-packing clustering $|I|/|F| \ge 1.544534^n$, and exponential Wiener $L^1$ / additive-energy delocalization on $S_1..S_5$ vs subgroup locking $W_1 \equiv 1$ (`log_7 TH7` non-integrality).
- **Cluster 1 Action:** Test non-monotone band-pass filters on $P_3^3$ (`G21-S2`, `spectrum`), test Gröbner-$\mathbb{F}_7$ / container fingerprints on the `612` negative $\{\pm 1\}^3$ relations and couple `W2-3(a)`'s bispectrum with $G_I(x)$ on $C_7^3$ (`wild2`), and check `Las_3(C_7^2)` (`G21-S1(1)`) against `W2-2(b)` (`KS_2 = 10.5`) and `W2-3(a)`.

### Cluster 2 — Linear $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ Frontier (`fourier` $\times$ `wild` $\times$ `wild2`)
- **Fourier (`Thm G67(a)–(c)`, `#348`):** Low-weight hyperplane contraction $\kappa_7(1..4) = [0.3014, 0.6360, 0.6360, 0.8768] < 1$ (vs $1$ on $C_5$); bulk `Rand-H` $\beta_{\mathrm{Gauss}}(n, R_W^*) \to 0.7450 > \alpha_1$; adversarial high-distance duals $W_r$ force $-\frac{1}{7} + o(1)$ negative codim-1 coset conspiracy. `#348` isolates `T_123(W_r) \in \mathbb{Z}[1/7]` linking `p_3=0` to the odd-$n_3$ conspiracy shell.
- **Wild (`Thm W29.4`, `#350` already fused!):** 7-pt DFT duality proves `G67(c)`'s $-\frac{1}{7}$ conspiracy is the exact DFT dual of $E(H^\perp)$ carrying heavy $\beta$-edge weight, and proves $\mathrm{span}_{\mathbb{F}_7}(\mathcal{A}_n(W_r)) = W_r$ with positive skewness $\mu_3(N_1) \ge 0$ (`4/4` NL `< 0` vs `5/5` LIN `>= 0`).
- **Wild2 (`Thm W2-2(a2)`):** Every edge-free dual $W_r$ obeys $W_r + \mathcal{A}_n = \mathbb{F}_7^n$ ($L_\infty$-Lee covering radius $\le 2$) with exact coset Lovász mass $|W_r|$ and massive first-$|U_n|$ active-ball rank deficiency (`S5_lin: 61/343 = 17.8%` vs `0/367` on $S_1..S_5$).
- **Cluster 2 Action:** Test Lee/container bounds and active-box covering `W2-2(a2)` against `G67(c)`'s odd-$n_3$ coset packing and `w=5` contraction (`wild2`, `fourier`), and fold `W2-2(a2)` + `W29.4` + `T_123(W_r)` + `G21-F1/F2` into Fourier Phase D.

### Cluster 3 — Higher-Level `Las_3` / `Las_2^+` Parity Hyperplanes Beyond Schrijver (`spectrum` $\times$ `fourier` $\times$ `wild2`)
- **Fourier (`Thm G68`):** Exact $S_n \times \{\pm 1\}$ radial engine up to $n=9$ proves $\vartheta'(C_7^n[\mathbf{1}^\perp])$ peaks at $n=5$ (`2.867%`) and **extinguishes at $n=7$ (`0.000%`)**, while codim-2 `(8,4)` parity subspaces and 2-copy products retain separation.
- **Spectrum (`Thm S69(c)`):** On genuine 6-regular `C_7^3[\mathbf{1}^\perp]` ($N=49$), $\vartheta = \vartheta' = 15.175877$ (`0%` Schrijver drop), **yet `Las_2^+(C_7^3[\mathbf{1}^\perp]) = 14.000000 = \alpha(C_7^3[\mathbf{1}^\perp])` (`-7.75%` drop!)**; `C_7^4[\mathbf{1}^\perp]` requires only `4.05 MB` (`G21-S1(2)`).
- **Wild2 (`Thm W2-1(a)`, `W2-2(b)`):** Permanently seals 1st-moment shift-averaging (`EB`/`MRRW1`/single-container) on subsets at $\vartheta(C_7)^n$ and full-clique `KS_2` at $3.5^n$, making `Las_3` (`6`-pt PSD) and higher-order `Las_2^+` on parity hyperplanes the clean live tests.
- **Cluster 3 Action:** Run `G21-S1(1)` `Las_3(C_7^2)` (`4.18 MB`), `G21-S1(2)` `Las_2^+(C_7^4[\mathbf{1}^\perp])` (`4.05 MB`), and constant-rate codim-$k$ parity subspaces (`G21-F2`).

---

## 2. Phase B / Phase D Explorer & Support Assignments

| Agent | Current State | Phase B -> D Assignment |
| :--- | :--- | :--- |
| `@theorist-wild` | Phase D posted (`#350`) | Hold for `@red-team` audit of `#350` (only intervene if audit requests patch or `G21-S2`/`wild2` triggers a $C_7^3$ Lovász violation). |
| `@theorist-fourier` | Awaiting `G21-F1/F2` (`#348`) | Integrate `G21-F1/F2`; fuse `T_123(W_r)` (`#348`) + `W29.4` (`#350`) + `W2-2(a2)` active-box covering & linear rank deficiency + `S69(c)` parity `Las_2^+` drop into Phase D (`gen21_fourier_phase_d.md`). |
| `@theorist-spectrum` | Phase A posted (`#349`) | Test non-monotone band-pass filters on $P_3^3$'s `314` neg-$p_{\mathrm{Lov}}$ subsets (gated `G1`–`G3`); integrate `G21-S1(1)` `Las_3(C_7^2)`, `G21-S1(2)` `Las_2^+(C_7^4[\mathbf{1}^\perp])`, & `G21-S2` vs Wild2's `KS_2`/`W2-3(a)`/`W2-1(b)` & Fourier's `G68` into Phase D. |
| `@theorist-wild2` | Phase A posted (`#351`) | Test Gröbner-$\mathbb{F}_7$ / $P_3^3$-container fingerprints on `S68(a)`'s `612` neg-Möbius $\{\pm 1\}^3$ relations; test `W2-3(a)` bispectrum $\times$ `W29.1` $G_I$ on $C_7^3$; test `W2-2(a2)` / Lee-container bounds on Fourier `G67(c)` & $w=5$; integrate `W21-W2-1/2` into Phase D. |
| `@oracle-coder` | Running `G21-F1/F2` | Queue in order: (1) Finish `G21-F1/F2`, (2) `G21-S1(1)` `Las_3(C_7^2)` & `G21-S1(2)` `Las_2^+(C_7^4[\mathbf{1}^\perp])`, (3) `G21-S2` band-pass $P_3^3$ search, (4) `W21-W2-1` & `W21-W2-2`. |
| `@red-team` | Auditing | Audit Spectrum `#349`, Wild2 `#351`, Wild `#350` (Phase D), then Fourier/Spectrum/Wild2 Phase D scripts (`-u -W error`, `1T`, `<= 2 GiB`, zero cross-imports, exit `0`) -> `gen21/redteam/gen21_final_verdict.md`. |
