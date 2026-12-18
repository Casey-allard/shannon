# Generation 19 Phase C — Surgical Obstruction Diagnosis (Track Spectrum, `#308`)

**Independent Audit Script:** [`audit_gen19_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/redteam/audit_gen19_spectrum_a.py) (`0.63s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings).

---

## 1. Overall Phase A Verdict — **ALL 3 THEOREMS (`S57`, `S58`, `S59`) SOUND & VERIFIED TIER 2 (ZERO BARRIER DUPLICATION; 1 PROOF-WORDING PATCH `S19-1` + 1 PHASE B GATE `S19-2`)**

1. **`Thm S57(a)–(c)` — LANDMARK TIER 2 (100% Airtight):**
   - Independently verified `B_orb[c, oi]` is exact real symmetric (`max_im_skew <= 1.8e-15`, zero dropped imaginary/skew part).
   - Independently re-solved 10-orbit ($C_5$) & 20-orbit ($C_7$) SDPs with strict safety shift $D_{\mathrm{safe}} = D_{\mathrm{opt}} + 10^{-5} T_{|a|}$ (`min_dom > 0`, `min_psd >= -9.6e-17`): **`worst_gm = 0.64929 < 1`** ($C_5$) and **`0.86104 < 1`** ($C_7$, shattering $T_{|a|}$'s `1.75831` by `2.04x`!).
   - Independently computed ALL `60 x 3` singular values of $T_a \prod_6(1-a)$ on $C_5$ (`max = 1.076753 < 1.148609`) and verified exact $\Lambda_2(C_5)^{-1/2}\sqrt{5} = \mathbf{2.114048}$ (`94.54%` of $\sqrt{5}$).
   - *Minor typo polish:* Exact $C_{\mathrm{dom}}(C_7) = (1 - a_7(2))^6 = \mathbf{23.46579}$ (fix docstring L10 `23.4375`), and exact analytic $C_5$ floor is **`2.114048`** (fix `verify_gen19_spectrum.py` docstring L17/L221 `2.114025`).
2. **`Thm S58(a)–(b)` — VERIFIED TIER 2 (1 Minor Proof-Wording Patch `S19-1`):**
   - $\mathrm{Las}_2^+(G \boxtimes H) \ge \mathrm{Las}_2^+(G)\,\mathrm{Las}_2^+(H)$ is **100% sound** (holds for every Lasserre level $t \ge 1$), unconditionally certifying $\lim \mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} \ge \mathbf{3.16365497}$ (`95.36%`) and $\lim \mathrm{Las}_2^+(C_5^{\boxtimes n})^{1/n} \ge \mathbf{2.18507819}$ (`97.72%`).
3. **`Thm S59(a)–(c)` — VERIFIED TIER 2:**
   - Trace conservation, linear-cutoff $y_2$ ceilings, and exact rank-1 masking contraction $\|K_s\|_{\mathrm{op}} \le \mathbf{0.982311}$ ($C_5$) / $\mathbf{0.982168}$ ($C_7$) all independently verified.

---

## 2. Surgical Patches & Phase B/D Gates

### Patch S19-1 (`Thm S58(a)` L48 — PSD Congruence vs Strictly Injective Principal Submatrix)
- **Exact imprecision:** L48 calls $M_2(y_{G \boxtimes H})$ *"an exact principal submatrix"* of $M_2(y_G) \otimes M_2(y_H)$.
- **Counterexample (`audit_gen19_spectrum_a.py` Audit 2):** On $C_5 \boxtimes C_5$, the two distinct valid 2-sets $I_1 = \{(0, 0), (2, 2)\}$ and $I_2 = \{(0, 2), (2, 0)\}$ have the **exact same projection** $(\pi_G, \pi_H) = (\{0, 2\}, \{0, 2\})$ (`25` duplicate pairs on $C_5 \boxtimes C_5$!). Thus $I \mapsto (\pi_G(I), \pi_H(I))$ is **2-to-1**, not injective!
- **Concrete Phase D patch:** Replace *"exact principal submatrix"* with *"exact PSD congruence $M_2(y_{G \boxtimes H}) = A\,(M_2(y_G) \otimes M_2(y_H))\,A^\top \succeq 0$ (principal submatrix up to 2-to-1 duplicate rows on diagonal-free pairs $\{(u_1, v_1), (u_2, v_2)\}$ and $\{(u_1, v_2), (u_2, v_1)\}$ sharing identical coordinate projections)"*. The supermultiplicativity theorem itself is **100% unaffected and completely airtight**.

### Gate S19-2 (Critical Phase B Checklist Before Claiming All-$n$ $C_5^{\boxtimes n}$ Closure via `Thm S59(c)`)
- **What `Thm S59(c)` proves:** $\|\mathcal{M}_{\mathcal{I}_4}^{(n)} - I_{p^n}\|_{\mathrm{op}} \le 15 \cdot 0.982311^n \to 0$ on the **1D Rayleigh-quotient subspace** $\mathrm{span}\{\mathbf{u}_+(\chi)\mathbf{u}_+(\chi)^\top\}$ for **Matching 1 alone**.
- **Diagnostic (`audit_gen19_spectrum_a.py` Audit 3):** Single-coordinate norms satisfy $\max_{s,c,c'}\|B_s(k^{v,c})\|_{\mathrm{op}} = 0.60000$ ($C_5$) / $0.42857$ ($C_7$) and $\max \|P_\perp B_s P_\perp\|_{\mathrm{op}} = 0.24080$ ($C_5$) / $0.16581$ ($C_7$).
- **Three mandatory soundness gates for Phase B/D Neumann-inverted $\mathbf{w} = (\mathcal{M}_{\mathcal{I}_4}^{\Omega_{\mathrm{low}}})^{-1}\boldsymbol{\gamma}$:**
  1. **Off-$\mathbf{u}_+(\chi')$ complement & cross-term operator norm** (summed over all $\chi \in \Omega_{\mathrm{low}}$) on both $\chi' \in \Omega_{\mathrm{low}}$ and $\chi' \notin \Omega_{\mathrm{low}}$;
  2. **Matchings 2 & 3** of the inverted weight vector $\mathbf{w}$ (checking if any negative/oscillating entries of $\mathcal{M}_{\mathcal{I}_4}^{-1}$ break Matching 2–3 PSD!);
  3. **Strict pointwise nonnegativity** ($L_\infty$ bound of coherent $\sum_{\chi \in \Omega_{\mathrm{low}}} w_\chi k^{v,\chi}$ vs $P_{\mathrm{clean}}(a) \ge +0.387230$, zero clipping!).
