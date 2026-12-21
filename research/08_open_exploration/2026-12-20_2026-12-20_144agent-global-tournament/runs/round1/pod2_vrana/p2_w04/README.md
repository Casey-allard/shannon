# `p2_w04` — $M_k$-Amplified Schur-Product Gauge Corner ($k=2,3$)

**Pod:** `pod2_vrana` | **Status:** `killed` | **Candidate:** `false` | **Gate:** `FAILED` (`gate3.C7_below_vartheta`)

## Verdict Summary

Replacing scalar edge weights with non-commuting $k \times k$ matrices ($k=2,3$) in completely-bounded / Schur-multiplier dual corners formally breaks the scalar-functor assumption of Buckets 14/24 and avoids submodular Haemers rank (Bucket 16), **but collapses unconditionally into Bucket 3 (Lovász $\vartheta$)**, fails Gate 1, locks at $n$ or $\mathcal{H}_f(G) = 3.5$, or loses PSDness under blockwise squaring.

## What Is Proved (Written Proofs)

1. **Unital State-Compression Collapse (`Family 1a, 1b, 2-full, 3`):** For any $k \ge 1$, any graph $G$, and any block matrix $M \in M_n(M_k(\mathbb{C}))$ with $M_{uu} = I_k$ and $M_{uv} = I_k$ on non-edges, applying any pure state $\omega_x(A) = x^* A x$ ($\|x\|_2 = 1$) gives a scalar matrix $m_{uv} = x^* M_{uv} x$ with $m_{uu} = m_{uv} = 1$ on non-edges. Since $\omega_x \otimes \mathrm{id}_n$ is completely positive and contractive, Hermitian symmetrization $\frac{m+m^*}{2}$ yields:
   - $\min \lambda_{\max}(M) = \vartheta(G)$ (Hermitian $M$),
   - $\min \{t : \begin{pmatrix} D_1 & M \\ M^* & D_2 \end{pmatrix} \succeq 0,\, D_r = \bigoplus_u B_{r,u},\, B_{r,u} \preceq t I_k\} = \vartheta(G)$ (and likewise for $\frac{1}{k}\operatorname{Tr}(B_{r,u}) \le t$),
   - adding $-t I \preceq M^{\Gamma_2} \preceq t I$ (PPT) or fixing non-edge blocks to $\mathrm{SWAP}_2$ ($k=4$, restricting to $\operatorname{Sym}^2$) preserves the lower bound $\ge \vartheta(G)$.
2. **Traceless Non-Commuting Edge Lock (`Family 2-traceless`):** If $\operatorname{Tr}(M_{uv}) = 0$ on all edges while $M_{uu} = M_{uv} = I_k$ on non-edges, then the normalized partial trace is $\frac{1}{k}\operatorname{Tr}_2(M) = J_n$, forcing $\lambda_{\max}(M) \ge n$.
3. **Bipolar $\operatorname{TH}(\overline{G})$ Projection for Non-Scalar $B_u \in M_k^+$ (`Family 7`):** For any $k \ge 1$, any $B_u \in M_k^+$ with $M \in S_G^{(k)}$ obeying $\|D_B^{1/2} M D_B^{1/2}\|_{\mathrm{op}} \le 1$, and any scalar $b^{(2)} \in \operatorname{TH}(G) = C_{\mathrm{Lov}}(\overline{G})$ (certified by $\|D_{b^{(2)}}^{1/2} M^{(2)} D_{b^{(2)}}^{1/2}\|_{\mathrm{op}} \le 1$), tensoring on $G \boxtimes \overline{G}$ and restricting to the diagonal independent set $\Delta = \{(u,u)\}$ yields $\sum_{u \in V} b^{(2)}_u B_u \preceq I_k$. Taking $\frac{1}{k}\operatorname{Tr}(\cdot)$ gives $\sum_u b^{(2)}_u \frac{\operatorname{Tr}(B_u)}{k} \le 1$ for all $b^{(2)} \in \operatorname{TH}(G)$, hence $(\operatorname{Tr}(B_u)/k)_{u \in V} \in \operatorname{TH}(G)^\circ = \operatorname{TH}(\overline{G})$ identically. On vertex-transitive $G$ with uniform $\operatorname{Tr}(B_u)/k = c$, this forces $1/c \ge \vartheta(G)$.

## Numerical Verification (`script.py` → `output.json`, zero warnings under `-W error`)

| Family | Variant | `Kbar_2` | `C5` | `C7` | `Cbar7` | Outcome |
|---|---|---|---|---|---|---|
| Baseline | Lovász $\vartheta$ | `1.9999998` | `2.2360682` | `3.3176675` | `2.1099166` | Reference (Bucket 3) |
| **1a** | $M_2$ Hermitian Lovász-Schur | `2.0000004` | `2.2360725` | `3.3176701` | `2.1099164` | Collapses to $\vartheta$; `comm <= 5.7e-30`, `state_excess = 0` |
| **1a** | $M_3$ Hermitian Lovász-Schur | `2.0000010` | `2.2360681` | `3.3176748` | `2.1099164` | Collapses to $\vartheta$; `comm <= 8.2e-30`, `state_excess = 0` |
| **1b** | $M_2$ non-Hermitian `diag-cb` (`op`) | `2.0000002` | `2.2360697` | `3.3176891` | `2.1099174` | Collapses to $\vartheta$ |
| **1b** | $M_2$ non-Hermitian `diag-cb` (`trace`) | `2.0000020` | `2.2360681` | `3.3176678` | `2.1099260` | Collapses to $\vartheta$ |
| **2** | Pauli ($k=2$) / Weyl ($k=3$), traceless only | — | `5.0000005` / `5.0000012` | `7.0000022` / `7.0000015` | `7.0000005` / `7.0000011` | Locked at $n$ |
| **2** | Pauli ($k=2$) / Weyl ($k=3$), full with $I_k$ | — | `2.2360680` / `2.2360680` | `3.3176676` / `3.3176673` | `2.1099164` / `2.1099164` | Collapses to $\vartheta$ |
| **3** | $M_2$ PPT-constrained / $M_4$ `SWAP` non-edge | `2.0000012` / `2.0000002` | `2.2360681` / `2.2360680` | `3.3176675` / `3.3176672` | `2.1099163` / `2.1099164` | Collapses to $\vartheta$ |
| **4** | True Paulsen cb Schur $\gamma_2^{(2)}$ | `1.0000000` | `1.0000018` | `1.0000021` | `1.0000034` | **Gate 1 FAIL** ($\overline{K}_m = 1 < m$) |
| **5** | Haemers block-fitting (`op` / `nuc/k`) | `1.0000001` / `2.0000` | `1.0000021` / `5.0000` | `1.0000000` / `7.0000` | `1.0000000` / `7.0000` | **Gate 1 FAIL** (`op=1`), trivial (`nuc/k=n`) |
| **6** | Pure matrix anti-blocking / rank-1 Schur cert ($k=2$) | `2.000` / `4.000` | `2.000` / `2.763932` | `3.000` / `3.682333` | `2.000` / `2.445042` | Pure fails Gate 2; rank-1 $= n - \vartheta > \vartheta$ |
| **7** | Non-scalar $B_u \in M_k^+$ ($k=2,3$) trials | — | best `2.236068` (scalar) | best `3.317667` (scalar) | best `2.109918` (scalar) | All non-scalar trials strictly worse than $\vartheta$ |

- **Blockwise matrix-square PSD failure (`check_block_hadamard.py` → `block_hadamard_output.json`):** For $M \in M_3(M_2(\mathbb{C}))^+$, neither $(M_{uv}^2)$ nor $(M_{uv} M_{uv}^*)$ preserves PSDness (rank 2: `B^2` min eig `-0.999792`; rank 3: `BB^*` min eig `-0.340218`; strictly positive definite rank 6 source `min_eig = +0.018191` yields `B^2` min eig `-0.098865`, and source `+0.010739` yields `BB^*` min eig `-0.014605`).

## Executable Gate (`verify_candidate.py` → `gate_result.json`)

- Command runtime: `33.480s` (`exit_code = 0`, zero warnings).
- Result: `passed: false`, `VERIFY_EXIT=2`.
- Failed check: `gate3.C7_below_vartheta` (`3.317670138853897 >= 3.3176672073940958`, margin `-2.93e-6`).
- Numerical note: `gate3.Cbar7_above_vartheta` shows `margin = +1.02e-7` strictly due to `CLARABEL` solver tolerance (`1e-6`) around the exact value $\vartheta(\overline{C_7}) = 2.1099162641747422$, not a real separation.
- Note on `evaluate.py`: solves the exact $M_2$-amplified SDP on `Kbar_2..4, C5, C7, Cbar7` and uses the proved-equal Lovász primal SDP on the 25-/49-vertex products (`C5_sq, C7_sq, C7_x_Cbar7`) to stay under 60s.

## Files

- `script.py` / `output.json` — Families 1–8 benchmark
- `check_block_hadamard.py` / `block_hadamard_output.json` — rank 2, 3, 4, 6 PSD counterexamples for $B_{uv}^2$ and $B_{uv} B_{uv}^*$
- `evaluate.py` / `manifest.json` / `gate_result.json` — 60s executable gate
- `submission.json` / `README.md` — structured summary and report

## Prior Art Consulted

- `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/critic/critic_banach.md` (`cb_schur_complex`, `diag-cb`, dual Haagerup)
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/critic/critic_banach.md` (tripartite Haagerup / $\mathrm{OH}_d$ / Tri-PPT collapse)
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28)
