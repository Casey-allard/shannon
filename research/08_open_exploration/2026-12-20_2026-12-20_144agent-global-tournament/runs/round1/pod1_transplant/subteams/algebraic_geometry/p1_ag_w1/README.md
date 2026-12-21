# p1_ag_w1 — Flat-vs-Contracting Spectral-Point Dichotomy on $\Delta(\mathcal{G}, \le)$

**Pod:** `pod1_transplant` | **Subteam:** `algebraic_geometry` | **Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)

## 1. Primary-Source Honesty Audit (Nov 2026 `VP != VNP` Dichotomy)

- **Verdict:** **No verbatim primary text** (PDF, LaTeX source, or Lean `Statement.lean`) of the claimed November 2026 `VP != VNP` flat-vs-contracting spectral-point dichotomy was available to audit directly in this session.
- Web searches (`search_web`) returned secondary summaries citing `anthropics/formal-math` (`vp-vnp/`), `openai/math` (*"Euclidean geometry in the asymptotic spectrum of tensors"*), `alphaxiv.org`, and `hexagonmath.org`, describing a two-branch argument ("flat" Euclidean-configuration branch vs. "contracting" branch) and noting that **human mathematical review of `Statement.lean` semantic alignment remains pending**.
- In the repository, [family379_pointer.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/refs/family379_pointer.md) points to an external read-only cache (`/mnt/nvme2tb/shannon_exact_attack/refs/family379_tex/`) outside the permitted workspace.
- **No theorem statements, lemma numbers, or citations from the unverified Nov 2026 text are fabricated here.** All definitions and tests below rest solely on verifiable classical primary sources:
  - V. Strassen (1988), *"The asymptotic spectrum of tensors"*, *J. Reine Angew. Math.* **384**, 102–152, `doi:10.1515/crll.1988.384.102`.
  - P. Vrana (2019/2021), *"Probabilistic refinement of the asymptotic spectrum of graphs"*, `arXiv:1903.01857`, *Combinatorica* (2021).
  - A. Wigderson & J. Zuiddam (2023), *"Asymptotic spectra: theory, applications and extensions"* (IAS / *Bull. AMS* survey).

## 2. Computational Formulation & Results (`script.py` → `output.json`)

Run command (zero warnings, exit 0, `15.86s` compute):
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

For each graph $G \in \{K_2, P_6, C_5, C_7, \overline{C_7}, C_9, \mathrm{Pet}\}$ (with proper induced subgraph $H$ having $\alpha(H) = \alpha(G)$), `script.py` measures:
- **Complement-product excess:** $\delta_{\mathrm{comp}}(\phi; G) = \log_2 \phi(G) + \log_2 \phi(\overline{G}) - \log_2 |V(G)| \ge 0$.
- **Vrana flatness ratio:** $\kappa_{\mathrm{flat}}(\phi; G) = \frac{\log_2 \phi(G) - \log_2 \alpha(H)}{\log_2(|V(G)|/|V(H)|)}$.

| Graph | $n$ | $\alpha$ | $\bar{\chi}_f$ | $\vartheta$ (SDP) | Pair-Poly LP (`nocap`/`capW`) | $\delta_{\mathrm{comp}}(\vartheta)$ | $\kappa_{\mathrm{flat}}(\vartheta)$ | `Clique3` $F_{1/3}$ | `P3` $F_{1/3}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $K_2$ | 2 | 1 | 1.0000 | 1.0000 | 1.0000 / 1.0000 | 0.0000 | 0.0000 | 1.0000 | 1.0000 |
| $P_6$ | 6 | 3 | 3.0000 | 3.0000 | 3.0000 / 3.0000 | 0.0000 | 0.0000 | 6.0000 | 6.0000 |
| $C_5$ | 5 | 2 | 2.5000 | 2.2361 | 2.5000 / 2.5000 | 0.0000 | 0.5000 | 5.0000 | 5.0000 |
| $C_7$ | 7 | 3 | 3.5000 | 3.3177 | 3.5000 / 3.5000 | 0.0000 | 0.6529 | 7.0000 | 7.0000 |
| $\overline{C_7}$ | 7 | 2 | 2.3333 | 2.1099 | 2.3333 / 2.3333 | 0.0000 | 0.3471 | 7.0000 | 7.0000 |
| $C_9$ | 9 | 4 | 4.5000 | 4.3601 | — | 0.0000 | 0.7318 | 9.0000 | 7.6117 |
| $\mathrm{Pet}$ | 10 | 4 | 5.0000 | 4.0000 | — | 0.0000 | 0.0000 | 10.0000 | 10.0000 |

*(Note: $\vartheta' = \vartheta = \vartheta^+$ to $\le 10^{-10}$ on all 7 graphs. On $C_9$, $I + A_{C_9}$ has eigenvalue $1 + 2\cos(2\pi/3) = 0$ with multiplicity 2, giving `P3` flattening ranks `(7, 9, 7)` and exact $F_{1/3} = 7^{2/3}\cdot 9^{1/3} = 7.611663 > 4.5 > 4.3601$.)*

## 3. What Is Proved / Verified vs. Numerical vs. Killed

### Verified (`exact` / `computer-assisted`)
- **Buckets 2 & 16 (`H_f^F` lock):** Pair-polymatroid LP reproduces `K_2=1.0`, `P_6=3.0`, `C_5=2.5`, `C_7=3.5`, `Cbar_7=7/3 = 2.3333333333333335` (even without `capW`). Explicit `{0,1}` realizations over $\mathbb{R}, \mathbb{F}_2, \mathbb{F}_3$ verify `C5[Kbar_2] -> 2.5`, `C7[Kbar_2] -> 3.5`, `C9[Kbar_2] -> 4.5`, and `Cbar7[Kbar_3] -> 7/3`. On $\mathrm{Pet}=K(5,2)$, `I + A_Pet` ($\mathbb{F}_2$) and `I - A_Pet` ($\mathbb{F}_3, \mathbb{R}$) have rank 5, bounding $4 \le \mathcal{H}_f^{\mathbb{F}}(\mathrm{Pet}) \le 5$.
- **Bucket 24 (scalar 3-tensor strong-product functors):** Both `Clique3` `(h2,h2,h2)` and `P3` `(h2,h2,h3)` pass exact Kronecker multiplicativity on $C_5 \boxtimes K_2$. Sinkhorn whitening hits uniform marginals at $F_{1/3} = n$ on $P_6, C_5, C_7, \overline{C_7}, \mathrm{Pet}$, $F_{1/3} = 1$ on $K_2$ (rank-1 flattening), and $F_{1/3} = 7^{2/3}\cdot 9^{1/3} = 7.611663$ on $C_9$ (`P3`). None beats $\vartheta(C_7)$.
- **Co-homomorphism web (`14` verified maps, edge-by-edge):** Includes $\overline{C_7} \le C_5 \le C_7 \le C_9$, $\overline{C_9} \le \overline{C_7}$, $\overline{C_9} \le C_5$, $P_6 \le C_7 \le \mathrm{Pet}$, and $\overline{C_7} \le \mathrm{Pet}$ (with `C_9 <= C_7`, `Cbar_7 <= Cbar_9`, `Pet <= C_9` refuted within 80,000 backtracking nodes).
- **Vrana (2019) $h_\alpha$ contrast:** Between $\vartheta$ and $\mathcal{H}_f^{\mathbb{F}_2}$ (verified $\operatorname{rk}_{\mathbb{F}_2}(I+A_{G_{27}})=7$), on balanced disjoint union $G_{27} \sqcup 11\cdot C_7$, $h_{0.5} = 45.421011 < \min(\vartheta, \mathcal{H}_f^{\mathbb{F}_2}) = 45.494339$, whereas on vertex-transitive $C_7$, $h_{0.5}(C_7) = 3.407614 > \vartheta(C_7)$.

### Numerical / Dichotomy Squeeze
- At $\vartheta$, $\kappa_{\mathrm{flat}}(\vartheta; C_7) + \kappa_{\mathrm{flat}}(\vartheta; \overline{C_7}) = 0.652930 + 0.347070 = 1.000000$.
- Any hypothetical **contracting** spectral point $\phi \in \Delta(\mathcal{G}, \le)$ with $\mu := \phi(C_7)/\vartheta(C_7) \in [\mu_{\min}, 1)$ (where $\mu_{\min} = 3.258840066218353 / 3.3176672073940954 = 0.982269$) must satisfy $\phi(\overline{C_7})/\vartheta(\overline{C_7}) \ge 1/\mu$, shifting $\kappa_{\mathrm{flat}}(\phi; C_7) < 0.652930$ (down to $0.536871$) and $\kappa_{\mathrm{flat}}(\phi; \overline{C_7}) > 0.347070$ (up to $\ge 0.463129$).

### Killed
- `Bucket2_16_Haemers_Hf`, `Bucket3_Lovasz_vartheta`, `Bucket24_Clique3_F_1_3`, and `Flat_mix_vartheta_chif_t0.05`: pass Gates 1, 2, and complement duality, **fail Gate 3** (`C_7 >= 3.3176672073940954`).
- `Naive_contracting_power_gamma_1.01` ($\vartheta^{1/1.01}$): **fails Gates 1, 2, 3, and complement duality** (`Kbar_2 = 1.986321 < 2`).
