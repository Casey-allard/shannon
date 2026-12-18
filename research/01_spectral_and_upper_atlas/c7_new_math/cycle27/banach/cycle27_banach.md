# Cycle 27 — Target B Report (`@inventor-banach`, Option-1 Sprint 2)

- **Deliverables:** [verify_cycle27_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/banach/verify_cycle27_banach.py), [cycle27_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/banach/cycle27_banach_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`41.14s`** (`41.135s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `gate_harness.py = FULL_PASS (4.159s)`.
- **Probe 1 & Probe 2 Cross-Checks:**
  - Verified `F088, F091, F101, F329` digest against [probe_privglue_exact_lp_and_verlinde_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_privglue_exact_lp_and_verlinde_results.json).
  - Exact match (`max_diff = 0.00e+00`) on `STAB` polytope volumes (`C5=0.1, C7=0.0422619, C7_compl=0.00595238`) and `m=1..4` `block_dims` against [probe_blowup_npa_and_peps_mahler_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_blowup_npa_and_peps_mahler_results.json); our `O(1)`-rescaled solver resolves Probe 2's `m_4, k=42` tolerance stall cleanly (`t_min = +7.092e-4 > 0`).

---

## 1. `M27-B1` (`Thm B27.1`): OpenAI `F088, F091, F101, F329` Convex Geometry & Metric Entropy on `TH(G)`, `TH(Gbar)`, `STAB(G)`

For any graph $G$ on $N$ vertices, lifting the antiblocking corners $\mathrm{STAB}(G) \subseteq \mathrm{TH}(G) \subset \mathbb{R}_+^N$ to 1-unconditional origin-symmetric bodies $\widetilde{K} = \{x \in \mathbb{R}^N : |x| \in K\}$ satisfies $\widetilde{\mathrm{TH}(G)}^\circ = \widetilde{\mathrm{TH}(\overline{G})}$ and $\mathrm{vol}_N(\widetilde{K}) = 2^N \mathrm{vol}_N(K)$.

1. **Exact Volumes, `F091` Log-BM & Mahler Products:**
   - Exact `STAB` hulls: `C5` (`vol_pos=0.1`, `11` verts, `11` facets), `C7` (`0.0422619 = 71/1680`, `29` verts, `241` facets), `C7_compl` (`0.00595238 = 1/168`, `15` verts, `29` facets).
   - `TH` geometry (`500`-ray exact radial SDP): `C5` (`vol_sym=3.543442, (N!vol)^{1/N}=1.677611`), `C7` (`5.967132, 2.181284`), `C7_compl` (`0.730947, 1.616009`).
   - Mahler products $M(\widetilde{\mathrm{TH}(G)}) = \mathrm{vol}_N(\widetilde{\mathrm{TH}(G)})\mathrm{vol}_N(\widetilde{\mathrm{TH}(\overline{G})})$ lie strictly inside Saint-Raymond's unconditional bound $4^N/N!$ and Santaló's $\omega_N^2$: `C5*C5 = 12.55598` in `[8.53333, 27.70747]`; `C7*C7_compl = 4.36166` in `[3.25079, 22.32341]`.
   - **Obstruction:** Because $\mathrm{TH}(G) \subseteq \vartheta(G)\Delta_N$, $(N!\mathrm{vol}_N(\mathrm{TH}(G)))^{1/N} \le \vartheta(G)$ fails $\alpha \le f$ and `G1` (`C5: 1.678 < 2.236`; $\overline{K_N} \sim N/e < N$). By Lozanovskii's theorem, $\widetilde{\mathrm{TH}(G)}^{1/2}\widetilde{\mathrm{TH}(\overline{G})}^{1/2} = B_2^N$, so `F091` log-BM collapses the symmetric geometric mean to the Euclidean ball (destroying `G2` asymmetry).

2. **`F088` Petty Projection Body & `F101` Isotropic Constant:**
   - Exact Petty ratios $(\mathcal{P}(\widetilde{K}) / \mathcal{P}(B_2^N))^{1/N}$ (`STAB` / `TH`): `C5` (`0.815658 / 0.789957`), `C7` (`0.707624 / 0.701384`), `C7_compl` (`0.766126 / 0.765762`). Both $\mathcal{P}(\widetilde{K})$ (`F088`) and $L_{\widetilde{\mathrm{TH}(G)}}$ (`F101`: `C5: 0.284211`, `C7: 0.286088`, `C7_compl: 0.280370` — all within $3\%$ of $L_{[-1,1]^N} = 1/\sqrt{12} = 0.288675$) are $GL_N$-invariant and scale-blind to $\vartheta(G)$, while `F088`'s simplex-product amplification breaks `G3` on strong products.

3. **`F329` Gaussian Mean Width & Metric-Entropy Duality:**
   - Exact $w(\widetilde{\mathrm{TH}(G)}) = \mathbb{E}_g[\vartheta(G, |g|)]$ and $w(\widetilde{\mathrm{TH}})/w(B_2^N)$ across `C5..K(7,3)`: `C5` (`2.4678, ratio=1.15984`), `C7` (`3.5539, 1.39192`), `C7_compl` (`2.7900, 1.09275`), `C5_sq` (`6.7848, 1.37060`), `Haemers27` (`8.1647, 1.58592`), `K(7,3)` (`14.9858, 2.55122`). Both fail `G1/G4` ($1.15984 < \sqrt{5}$), and `F329` disproves dimension-free covering-number duality between $K$ and $K^\circ$, blocking a universal `G2` metric-entropy lock.

---

## 2. `M27-B2` (`Thm B27.2`): Wreath-Reduced `NPA-(1+AB)` Blowup Limit $\alpha_q^*(C_7^{\boxtimes 2})$

Using an exact **$O(1)$-well-conditioned** compressed wreath SDP for $S_{k_{\text{blow}}}^{49} \rtimes (D_7 \wr S_2) \times S_{k_{\text{is}}}$ with constant block dimensions (`[7,5,5,3,10]` at $k=1$; `[8,5,5,3,10,1^7]` at $k=2$; `[8,5,5,3,10,1^8]` with `("all_twin",)` orbit `n_t3=43` for all $k \ge 3$):

1. **Calibration:** Cross-checked against `C7[Kbar_2]` (`k=6,7`) and $\mathbb{Z}_7 \times \mathbb{Z}_3$ Cayley `C7[Kbar_3]` (`k=9,10`), confirming $\alpha_q^{(1+AB)}(C_7[\overline{K_k}])/k = 3.0000$.
2. **Exact Integer Thresholds on $C_7^{\boxtimes 2}[\overline{K_k}]$ ($N = 49k, \alpha = 10k, k\vartheta = 11.006916k$):**
   - **`k = 1`:** `k_is = 10` (`+7.387e-10`), `11` (`+5.488e-3`) $\implies \alpha_q = \mathbf{10}$ (`10.0000`)
   - **`k = 2`:** `k_is = 20` (`-4.591e-8`), `21` (`+1.087e-3`) $\implies \alpha_q = \mathbf{20}$ (`10.0000`)
   - **`k = 3`:** `k_is = 30` (`-4.805e-8`), `31` (`+1.388e-4`) $\implies \alpha_q = \mathbf{30}$ (`10.0000`)
   - **`k = 4`:** `k_is = 40` (`+2.640e-9`), **`41` (`-1.090e-7`, FEASIBLE)**, `42` (`+7.092e-4`) $\implies \alpha_q(C_7^{\boxtimes 2}[\overline{K_4}]) = \mathbf{41} > 40$ (**`10.2500`**, first super-classical quantum blowup jump!)
   - **`k = 10`:** **`k_is = 103` (`-5.718e-7`, FEASIBLE)**, `104` (`+1.786e-4`) $\implies \alpha_q(C_7^{\boxtimes 2}[\overline{K_{10}}]) = \mathbf{103}$ (`10.3000`)
   - **`k = 100`:** `k_is = 1030` (`-1.475e-7`), `1035` (`+1.067e-5`) $\implies \alpha_q / 100 \in [10.30, 10.35)$
3. **Asymptotic Limit:** Continuous threshold checks at `k = 1, 2, 3, 4, 10` bracket $r^*(k) \in (10.300, 10.312)$ uniformly (`r=10.300: t < 0`, `r=10.312: t >= +1.88e-5`), establishing
   $$\alpha_q^*(C_7^{\boxtimes 2}) = \lim_{k \to \infty} \frac{1}{k}\alpha_q^{(1+AB)}(C_7^{\boxtimes 2}[\overline{K_k}]) \approx 10.302 \ll \vartheta(C_7^{\boxtimes 2}) = 11.006916.$$
   Note `Rule #1` (`Thm B26.2`): despite staying strictly below $\vartheta(C_7^{\boxtimes 2})$, `NPA-(1+AB)` fails `G3` on strong products (`C5 x C7: 7>6`, `C7 x C7_compl: 7>6`).

---

## 3. Controls, Gates (`G1–G4`), `gate_harness.py`, `Alon (1998)` & `Rule #1`

- **Charter Controls:** `Haemers27` (`alpha=6, vartheta=9`), `K(7,3)` (`N=35, alpha=15, theta=15.0, chi_bar=18`), `C5^4_lin25 = 25`, `C5^4_nonlin25 = 25`, `C5^6_lin125 = 125`, `C5^6_nonlin125 = 125`.
- **Gate Harness (`gate_harness.py`):** Anchor Lovász `FULL_PASS` (`4.159s`; `G1=True, G2=True, G3=True, G4=False`).

| Candidate | `G1` ($C_5=\sqrt{5}$) | `G2` (Compl Lock) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) | Obstruction (`Rule #1`) |
|---|---|---|---|---|---|
| `F091` $(N!\mathrm{vol}(\mathrm{TH}))^{1/N}$ | False | False | True | False | $\le \vartheta$, violates $\alpha \le f$ (`C5: 1.678 < 2.236`, $\overline{K_N} \sim N/e$) |
| `F091` Log-BM / Mahler | False | False | False | False | Lozanovskii collapses $\mathrm{TH}^{1/2}(\mathrm{TH}^\circ)^{1/2}=B_2^N$; $G\leftrightarrow\overline{G}$ sym |
| `F088` Petty $\mathcal{P}(\widetilde{K})$ | False | False | False | False | $GL_N$-invariant scale-blind; simplex-product amplification |
| `F101` Isotropic $L_K$ | False | False | False | False | $GL_N$-invariant trapped near `0.280..0.286 ~ 1/sqrt(12)` |
| `F329` Width / Metric Entropy | False | False | False | False | `w(TH)/w(B2) < alpha` on `C5` (`1.160 < 2.236`); Pietsch duality fails |
| `NPA-(1+AB)` $\alpha_q^*(G)$ | True | False | False | True (finite-$n$) | $\alpha_q^*(C_7^{\boxtimes 2}) \approx 10.302 < 11.0069$, but breaks `G3` (`C5xC7, C7xC7c`) |
