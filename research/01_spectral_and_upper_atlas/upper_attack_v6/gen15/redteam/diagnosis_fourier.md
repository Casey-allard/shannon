# Surgical Obstruction Diagnosis — Track Fourier (Generation 15, Phase C)

**Target Audited:** [`gen15_fourier_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/fourier/gen15_fourier_report.md) (`#228`, `Thm G42–G45`) + Oracle `G15-F1`/`G15-F2` (`#230`, `#232`).
**Independent Audit Script:** [`audit_gen15_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/redteam/audit_gen15_fourier_a.py) (`-u -W error`, 1 thread, `2 GiB`, exit `0`).

---

## Verdict Summary

| Result | Status | Independent Verification |
|---|---|---|
| **`Thm G42(a)`** (Subspace-Only Barrier `0.062488`) | **VERIFIED — TIER 2 BANKABLE** | Exact `0.062488`; `n=7, r=3` gives `1+|A|=5`, `8` dual edges; exhaustive `(3,2)` confirms `min(1+|A|)=15 > 5^{1.5}` |
| **`Thm G42(b)`** (Grassmannian + Induced-Subgraph Lovász) | **VERIFIED WITH 2 SURGICAL UPGRADES** | Grassmannian, `U3` exact `7*theta(C_7)=23.223670`, first-moment `<2.2e-16`, `C_5^2` gate exact; **see Diagnosis 1 & 2** |
| **`Thm G43(a)–(c)`** ($F'(\alpha_1)=0$ & Complex-Phase) | **VERIFIED — TIER 2 BANKABLE** | `<3.6e-15` on `D4, V5, V5_x2`; exact `0.0` on `C_5^2`; trig identity `0.00e+00`; **pin exact `G43(b)` constant** |
| **`Thm G44(a)`** (1-Overlap & `c_1 <= 2r` Column Floor) | **VERIFIED — TIER 2 BANKABLE** | Exhaustive `16/16` pairs + exhaustive `c_1 <= 2r` sharpness (`2` cols ok, `3` always forces weight-2 edge) |
| **`Thm G45`** (Complete Disproof of Universal $T_2^{\mathrm{Fano}} < 1$) | **VERIFIED — LANDMARK TIER 2 SEAL** | `V_3` exact `2.460027`, exhaustive MDS `(4,2)` exact `192/488` (`max=1.002955`), `V_5+V_3` mult diff `4.44e-16`, `V_5^30+V_3 = 1.017235` (+ Oracle `18/98` indecomposable `d_1>=4` `(8,4)` up to `1.166710`!) |

---

## Surgical Obstruction Diagnoses & Phase D Targets

### Diagnosis 1 — Closing the `"40/40 Sampled -> ALL (6, 2)"` Gap in `Thm G42(b)(3)` (2-Line Zero-Computer Proof + Exact Asymptotic Obstruction)
- **Gap Found:** `gen15_fourier_report.md` L31 verifies $\vartheta(G(U_2^\perp)) \le 7^3\vartheta(C_7) = 1137.959852$ on `40/40` sampled `(6,2)` active-free blocks (and Oracle `#232` on `182/182`), then claims it kills **ALL** $n_0=6, k_0=2$ block-direct-sum active-free subspaces.
- **2-Line Zero-Computer Patch (Proves ALL $(n_0, k_0)$ with $k_0 < R_W^* n_0$):**
  Since $k_0 \le \lfloor n_0/3 \rfloor < R_W^* n_0$, $|U_{k_0}^\perp| = 7^{n_0 - k_0} > \vartheta(C_7)^{n_0}$, so $G(U_{k_0}^\perp)$ MUST contain at least one antipodal edge pair $\pm e \in U_{k_0}^\perp \cap \{0,\pm 1\}^{n_0}\setminus\{0\}$. Its spanning subgraph $H_1 := \mathrm{Cay}(U_{k_0}^\perp, \{\pm e\}) \cong \overline{K_{7^{n_0-k_0-1}}} \boxtimes C_7 \subseteq G(U_{k_0}^\perp)$ immediately yields:
  $$\vartheta\bigl(G(U_{k_0}^\perp)\bigr) \;\le\; \vartheta(H_1) \;=\; 7^{\,n_0 - k_0 - 1}\,\vartheta(C_7).$$
  At $(n_0, k_0) = (6, 2)$, this equals **EXACTLY** $7^3\vartheta(C_7) = 1137.959852 \implies \vartheta^{1/6} \le 3.231130 < \vartheta(C_7)$ for **EVERY** $(6, 2)$ subspace without exception!
- **Root Obstruction Exposed:** The 1-edge spanning-subgraph bound beats $\vartheta(C_7)^{n_0}$ at $(6, 2)$ ONLY because $1/6$ beats $7^{2/3}/\vartheta(C_7) = 1.102976$. For $n_0 \ge 9, k_0 = n_0/3$, $(7^{n_0-k_0-1}\vartheta(C_7))^{1/n_0} \to 7^{2/3} = 3.6593 > \vartheta(C_7)$ — and at $(7, 2)$ ($k/n = 0.286$), Oracle `#232` already sees $\vartheta^{1/7} = 3.313716$ (just `-0.00395` below $\vartheta(C_7)$!).

### Diagnosis 2 — Exact Poisson-Summed Lovász-Dual Coset Criterion for Non-Block $\vartheta(G(U^\perp))$ Drops (Phase D Mutation Weapon)
- **Root Mechanism:** Restricting the product Lovász dual $g^{\otimes n}$ ($g(0)=1, g(\pm 1)=\alpha_1$) to $U^\perp$ gives a feasible Cayley-dual certificate $h := g^{\otimes n}|_{U^\perp}$ with Fourier transform $\hat{h}(\xi + U) = \frac{Z_1^n}{7^k}\sum_{u \in U}\hat{\psi}_1(\xi + u) \ge 0$ on $\mathbb{F}_7^n/U$.
  - Because $U$ is active-free, $\hat{h}(0) = Z_1^n / 7^k$, so the unshifted restriction recovers $|U^\perp|/\hat{h}(0) = \vartheta(C_7)^n$ with **ZERO drop**!
  - Shifting $h(0) \mapsto 1 - \frac{Z_1^n}{7^k}\delta(U)$, where $\delta(U) := \min_{\xi \in \mathbb{F}_7^n/U}\sum_{u \in U}\hat{\psi}_1(\xi + u)$, preserves $\widehat{\tilde{h}} \ge 0$ and yields the exact universal bound:
    $$\vartheta\bigl(G(U^\perp)\bigr) \;\le\; \vartheta(C_7)^n \cdot \frac{1 - \frac{Z_1^n}{7^k}\delta(U)}{1 - \delta(U)}, \qquad \frac{Z_1^n}{7^k} \ge 1.102976^n > 1.$$
  - Thus **strict coset covering** ($\delta(U) > 0$, i.e., every coset $\xi + U$ intersects $\{0, \pm 1, \pm 2\}^n$) IMMEDIATELY forces $\vartheta(G(U^\perp)) < \vartheta(C_7)^n$ (verified: `min_coset_hits >= 1` on `U3` by 1-line union bound $2+2+2=6<7$, and on `10/10` tested `(6,2)` active-free subspaces!).
- **Phase D Target:** (1) Incorporate the 2-line 1-edge proof of `(6,2)` + the Poisson-summed coset-covering criterion into `Thm G42(b)'`; (2) check whether non-block active-free subspaces $U$ at rate $k/n \in [0.2721, 1/3]$ can have empty cosets ($\delta(U) = 0$) or whether an asymptotic exponential drop $\vartheta(G(U^\perp))^{1/n} \le \vartheta(C_7) - \varepsilon$ holds (or fails!) via `delta(U)` / multi-edge packing; (3) note the exact 1-line proof of $r \ge k_{\mathrm{af}}+1$ in `Thm G42(b)(1)` and explicit constant $\alpha_1(1 - \frac{|c_2|}{c_0}c(W_r)) = \alpha_1(1 - 0.623490\, c(W_r))$ in `Thm G43(b)`, and integrate Oracle `#232` (`G15-F1`) & `#230` (`G15-F2` indecomposable `d_1 >= 4` `(8,4)` `18/98` up to `1.166710`) into `Thm G45'`.
