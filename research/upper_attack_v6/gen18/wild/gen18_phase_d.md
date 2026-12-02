# Generation 18 Phase D — Track Wild (Repairs `W-1`–`W-3`, Phase B `Thm W26.3`, & Oracle Integration)

**Standalone Verifier:** [`verify_gen18_phase_d.py`](file:///home/callard/shannon/research/upper_attack_v6/gen18/wild/verify_gen18_phase_d.py) (**`0.72s`**, single-threaded, `2 GiB`, `-u -W error`, **exit `0`**, zero warnings, zero oracle imports).  
**Integrated Audits:** [`gen18/redteam/diagnosis_wild.md`](file:///home/callard/shannon/research/upper_attack_v6/gen18/redteam/diagnosis_wild.md) (`#290`) and [`gen18/oracle/probe_wild_g18_results.json`](file:///home/callard/shannon/research/upper_attack_v6/gen18/oracle/probe_wild_g18_results.json) (`#289`).

---

## 1. Surgical Repairs of `Thm W26.2(b)'` & `Thm W26.2(c)'` (`W-1` & `W-2`)

### Repair W-1 — Exact Split of `Thm W26.2(c)'` (Eliminating the Sublinear-Weight $E_{\mathrm{box}}(q^*) = O(\frac{\log n}{n})$ Blowup)
As diagnosed in `#290`, our Phase A unqualified `Thm W26.2(c)` L73 is falsified when $E_{\mathrm{box}}(q^*) = O(\frac{\log n}{n})$ because $k = \lceil R_W^* / E_{\mathrm{box}}(q^*) \rceil = \Omega(n/\log n)$ amplifies the $O(\log n)$ pigeonhole loss to $\Omega(n)$, breaking $|S_{\mathrm{box}}|^k \ge |W_r|$:
- **CE A ($U_n = \{0\} \times U'_{n-1}$, $n=100$, $q^* = (99,0,0,1)$, $|S_{\mathrm{box}}| = 2$, $k = 57$):** true $\frac{1}{n}\log_7 E_{2k}(S_{\mathrm{box}}) = 0.39273 < 0.47457$ (`old term 1`, violated by `+0.08184`), while unconditional term 2 gives `0.29391 <= 0.39273`.
- **CE B ($U_n = \mathrm{EF}(5,2) \oplus U'_{n-5}$, zero dummy coords, $n=100$, $q^* = (96,3,0,1)$, $|S_{\mathrm{box}}| = 4$, $k = 35$):** $\frac{1}{n}\log_7(|S_{\mathrm{box}}|^k) = 0.24935 \ll 0.38370 = R_W^*$.

**Repaired Theorem W26.2(c)' (100% Airtight Dichotomy):**
For **every** near-Lovász linear edge-free code $U_n = W_r^\perp$ on $C_7^{\boxtimes n}$ ($R_W \to R_W^* = 0.3837013$) and its mandatory odd-$n_3$ box-cancellation subset $S_{\mathrm{box}} = W_r(q^*) \subseteq W_r^{\mathrm{odd}}$ (`Thm W26.2(a)`), combining our exact Polynomial-Bochner identity with Fourier's 4-line balanced Jensen inequality (`Thm G53(a)`, `#281`) proves:
1. **Unconditionally (zero dual-distance hypothesis, every fixed $k \ge 1$):**
   $$E_{2k}(S_{\mathrm{box}}) \;\ge\; 7^{n(\Delta_k^{\mathrm{box}}(q^*) - o(1))}\,\frac{|S_{\mathrm{box}}|^{2k}}{|W_r|}, \qquad \Delta_k^{\mathrm{box}}(q^*) := R_W^* - \min_{c \in \{1,2,3\}} E_{\mathrm{fixed}}(q^*; c, 2k) \;>\; 0.$$
   In particular, at **$k = 1$** ($E_2(S_{\mathrm{box}}) \equiv |S_{\mathrm{box}}|$, zero pigeonhole amplification!), every $W_r$ obeys unconditionally $|S_{\mathrm{box}}| \le 7^{n \min_c E_{\mathrm{fixed}}(q^*; c, 2) + o(n)}$ (used directly in `Thm W26.3(a)` below).
2. **Linear-Weight / Non-Degenerate Regime ($E_{\mathrm{box}}(q^*) \ge \varepsilon_0 > 0$, automatically implied by linear dual distance $d(W_r) \ge \delta n$, since $E_{\mathrm{box}}(q) = \sum_{i=1}^3 q_i \log_7(3/|b_i|) \ge \delta \log_7(3/|b_1|) = \mathbf{0.148530\,\delta} > 0$):** Here $k = \lceil R_W^* / E_{\mathrm{box}}(q^*) \rceil = O(1)$ is **constant in $n$**, so $k \cdot c\log_7 n = o(n)$, $|S_{\mathrm{box}}|^k \ge 7^{(R_W^* - o(1)) n}$, and **BOTH** floors are shattered simultaneously:
   $$E_{2k}(S_{\mathrm{box}}) \;\ge\; 7^{n(\Delta_k^{\mathrm{box}}(q^*) - o(1))}\max\!\Bigl(|S_{\mathrm{box}}|^k,\; \frac{|S_{\mathrm{box}}|^{2k}}{|W_r|}\Bigr).$$
   *(Complementary case $E_{\mathrm{box}}(q^*) = o(1)$ immediately forces a sublinear-weight odd-$n_3$ dual codeword $d(W_r) = o(n)$, as witnessed by `CE A` and `CE B`.)*

### Repair W-2 — Exact Sum-1 Dual Certificate (`Thm W26.2(b)'`) & 100% Exact Fixed-Type `n = 60` Sweep
1. **Hardcoded Sum-1 4-Vertex Dual Certificate (`Thm W26.2(b)'`):** With exact sum-1 weights $\alpha_1 = 0.52340050$, $\alpha_2 = 0.28820958$, $\alpha_3 = 0.18838992$ ($\sum \alpha_c = 1.00000000$) and $\lambda = 1.28785397$, direct evaluation at all 4 vertices $e_0..e_3$ of $\Delta_3$ certifies **zero-solver-trust** $\max_{c\in\{1,2,3\}}|\rho_c(q)| \ge \mathbf{0.12906891}$ (`>= 0.12906878`) for all $q \in \Delta_3$ with $E_{\mathrm{box}}(q) \le R_W^*$ (exact $E_{\mathrm{box}}(q_{\mathrm{unif}}) = \mathbf{0.483921} > R_W^*$).
2. **Exact Fixed-Type Without-Replacement Sweep (Replacing Non-Conservative I.I.D.):** As caught in `W-2`, the i.i.d. formula overestimates the true fixed-type gap by up to `+0.041272` (`n=25, qc=(14,0,3,8), k=1`: fixed `+0.094373` vs i.i.d. `+0.135645`). Running the **100% exact fixed-type $\min_c$ Polynomial-Bochner sweep** across **ALL `15,476` odd-$n_3$ integer types at `n = 60`** confirms **`0 / 15,476` survivors** with certified collision-honest global minimum **`+0.000340`** at `qc = (11, 24, 8, 17)`, `c = 3`, `k = 2 (m = 4)`, `E_fixed = 0.383361` — matching Oracle `W18-P1(a)` (`#289`) to all 6 digits (`13.2x` stronger than `Thm G53(b)`'s `+0.00002578`)!

---

## 2. Phase B Results — `Thm W26.3(a)–(c)`: Unconditional $k = 1$ Trapping, $T_n(q)$ Young–Beckner Hard Ceiling, & Real-Code Galois Explanation

### Theorem W26.3(a) (Exact Fixed-Type Unconditional $k = 1$ Trapping of $S_{\mathrm{box}}$ — ZERO Branch (i)/Branch (ii)!)
Applying `Thm W26.2(c)'(1)` at fixed $k = 1$ ($E_2(S_{\mathrm{box}}) \equiv |S_{\mathrm{box}}|$) forces $E_{\mathrm{box}}(q^*) \le \min_{c \in \{1,2,3\}} E_{\mathrm{fixed}}(q^*; c, 2) + o(1)$ **unconditionally** (zero distance hypothesis, zero additive-energy hypothesis!). Across all `15,476` odd-$n_3$ integer types at `n = 60` (exact fixed-type without replacement!):
- **`7,202 / 15,476` (`46.54%`)** of all feasible odd-$n_3$ types in $\Delta_3$ are **unconditionally eliminated at $k = 1$** (note: non-conservative i.i.d. overestimated this as `63.61%`).
- **`100%` of the full-support face $p_0 = 0$ is unconditionally eliminated (`0` survivors!)**.
- Every surviving box-cancellation type $q^*$ is trapped inside the exact corner $\mathcal{I}_{\mathrm{box}}$:
  $$p_0 \ge 0.0500, \qquad p_2 \le 0.2500, \qquad p_3 \le 0.4000, \qquad \mathbf{p_0 + p_1 \ge 0.5833}.$$

### Theorem W26.3(b) ($T_n(q)$-Only Young–Beckner `99.54%` Hard Ceiling & Box-Bochner 1D Product Optimality)
1. **Exact Twin of `#284` Obstruction F-2 on $S_{\mathrm{box}}$:** Because $|T_n(q)| = 7^{n H_7^{\mathrm{sym}}(q)}$ and $E_{2k}(T_n(q)) \ge |T_n(q)|^{2k}/7^n$, **no** $T_n(q)$-only type-weighted Young–Beckner bound ($\forall k \ge 1, \forall$ type weights) can beat $E_{\mathrm{box}}(q)/H_7^{\mathrm{sym}}(q) > R_W^*$. Sweeping the exact `n = 60` $k = 1$ surviving island $\mathcal{I}_{\mathrm{box}}$ (`8,274` types) shows this ratio breaks `1.0` ONLY on an extreme `p_2 = 0, p_3 \approx 0.40` corner (`38 / 8,274` extra kills, `max ratio = 1.0717`), while hitting a **hard ceiling across `99.54%` (`8,236 / 8,274`)** of $\mathcal{I}_{\mathrm{box}}$ (down to `0.2712`). Closing $\mathcal{I}_{\mathrm{box}}$ therefore requires coupling $S_{\mathrm{box}}$ to $W_r$'s global linear subspace structure (e.g. `Thm G54(b)` / `Thm G55` $\sigma_2$-conservation), not $T_n(q)$-only additive energy.
2. **Box-Bochner 1D Product Optimality ($d = 1, 2, 3$):** Solving the exact $B_d$-invariant box-supported Bochner-PSD kernel LP ($\max \sum_{x \in \{-1,0,1\}^d} c(x)\rho^{2|x|}$ s.t. $c(0)=1, c \ge 0, \widehat{c} \ge 0$) at $d = 1, 2, 3$ confirms the 1D Lovász product kernel $c_w = (2\cos\frac{\pi}{7})^{-w}$ is **uniquely optimal** (`ratio == 1.00000000`).

### Theorem W26.3(c) (First-Principles Galois Explanation of `6/6` Real High-Rate EF Codes & Route B `W-3` Permanent Parking)
- **Oracle `W18-P1(b)` Synthesis (`#289`):** All **`6/6`** real high-rate edge-free codes (`EF(5,2)`, `EF(7,3)`, `EF(8,4)`, `EF(10,4)_block`, `EF(10,4)_nonblk`, `EF(12,5)_nonblk`) place **`100%`** of their dominant $S_{\mathrm{box}}$ right on the **`p_2 = 0` face with `n_3 = 1`** (`[1,3,0,1]`, `[3,3,0,1]`, `[2,5,0,1]`, `[6,3,0,1]`, `[7,4,0,1]`). Under Galois multiplication $v \mapsto 2v$, `p_2 = 0` maps to `p_3' = 0` (active!) and large `p_1` maps to large `p_2'` — **explaining from first principles** why real high-rate codes place their dominant active Lovász duals $2 S_{\mathrm{box}} \subset W_r \cap \mathcal{A}_n$ inside Fourier's `p_2 \gg p_1` off-Lovász wedge (`[1,1,3], [6,1,3]`)! Across all `18/18` code/moment tests, balanced Jensen holds (`4.29x..187.1x`), and **`0/6` $C_7$ codes ever hit $C_5^{\boxtimes 2m}$'s `E_nz == 0` total anti-concentration** (`E_nz/E_Tp` grows to `5.07x–5.38x` on non-block codes alongside `Br(i) = 600x..4202x`).
- **Route B Permanent Parking (`W-3` + `W18-P2` `#289`):** Alongside `Thm W26.1(a)–(b)` and `Cor W26.1(c)` (100% verified in `#290` across all `96/96` ordered Cayley spanning trees on `[4]` and `H_27` rank-7 lift in `W18-P2`), we permanently park weakly-fitting $\mathcal{W}_3$ (fails `G3` via `(0,1,3)x(0,3,1) -> IS {(0,0),(1,3),(3,1)}` in both $C_5^{\boxtimes 2}$ and $C_7^{\boxtimes 2}$, and `0` bounded-norm `||T||_F <= 20` tensors beat `minrk = 4` on $C_7$ in `W18-P2`) and fractional $\alpha_2$-hypergraph covers (fails `G1` on $C_5$: `2.0 < sqrt(5)`).
