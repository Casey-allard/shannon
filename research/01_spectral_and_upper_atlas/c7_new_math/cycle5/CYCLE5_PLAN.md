# Cycle 5 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Strategic Focus: `M1` & `M2` Only

Cycle 4 narrowed the entire search to **two concrete, non-treadmill mechanisms**, sharpened by the **3-Color-Mixed Galois Nullspace $\mathcal{M}_3$** insight:

### Mechanism `M1` — Breaking $Y_{\mathrm{opt}}^{(n)}$ via $\mathcal{M}_3$, Boolean–Galois Coupling, and Quadratic Parseval / 2-Point Integrality
For any independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ and $W(\mathbf{k}) = |\widehat{\mathbf{1}_I}(\mathbf{k})|^2 \in \mathcal{O}_K^+$, Lovász's dual eigenvalues $\lambda_{\mathbf{k}}(M_{\mathrm{opt}}^{\otimes n})$ vanish iff $c_3(\mathbf{k}) \ge 1$. Under $\mathrm{Gal}(K/\mathbb{Q}) = \{\mathrm{id}, \sigma_2, \sigma_3\}$, the shell counts $(c_0, c_1, c_2, c_3)$ permute cyclically $(c_1, c_2, c_3) \mapsto (c_3, c_1, c_2) \mapsto (c_2, c_3, c_1)$, so the **Galois-closed zero-penalty Lovász nullspace** is strictly the **3-color-mixed set**:
$$\mathcal{M}_3 = \bigl\{\mathbf{k} \in \mathbb{Z}_7^n : c_1(\mathbf{k}) \ge 1,\; c_2(\mathbf{k}) \ge 1,\; c_3(\mathbf{k}) \ge 1\bigr\}.$$
- On $C_5^2(5)$, the analogous $\mathcal{M}_2 = \{c_1 \ge 1, c_2 \ge 1\}$ supports 100% of non-DC mass AND the symmetric multilinear edge-zero LP on $\mathcal{M}_2$ stays bounded by $5 = \vartheta(C_5)^2$ because $r_1 r_2 = -1/4 < 0$ aligns with $r_1 + r_2 = -1/2 < 0$.
- On $C_7^3$, $r_1 r_2 r_3 = +1/8 > 0$ has the **OPPOSITE** sign, so $P(x_1, x_2, x_3) = 2e_1 + 8e_3$ satisfies $P|_{\mathcal{M}_3} = 0$, $P_{\mathrm{vert}}(\mathbf{0}) = 0$, and $P(1,1,1) = 14 > 0$ — **forcing every independent set $I \subset C_7^{\boxtimes 3}$ to spill mass outside $\mathcal{M}_3$!**
- Notice also: for every $\mathbf{k} \in S_3 = \{0,\pm 3\}^n \setminus \{\mathbf{0}\}$, its Galois conjugates $2\mathbf{k} \in \{0,\pm 1\}^n$ and $3\mathbf{k} \in \{0,\pm 2\}^n$ lie strictly inside the positive Lovász-penalty shell, and whenever $W(\mathbf{k}) \neq 0$, $\prod_{j=1}^3 W(j\mathbf{k}) \in \mathbb{Z}_{\ge 1}$ (`Thm P4-2B`). Meanwhile, $Y_{\mathrm{opt}}^{(n)}$ violates both Boolean–Galois invariance and rank-1 quadratic Parseval $\operatorname{Tr}(Y^2) = |I|^2 \approx 11.007^n \gg 3.995^n = \operatorname{Tr}((Y_{\mathrm{opt}}^{(n)})^2)$.

### Mechanism `M2` — Sound Multi-Box $K$-Covering `GL_n` Bohr Conditioning + 0-Supported $\otimes$-Closed Non-PSD Cones
- Upgrade Cycle 4's falsified 1-box `GL_n` Bohr (broken on `Orbit #91`) to **sound $K$-box / multi-cell `GL_n` Bohr coverings** across all `1,016` `Aut(C7^3)` orbits and higher powers, conditioning $p_I(\mathbf{k})$ (`Thm P4-1A`) inside Bohr cells $B(\Gamma_r, w)$ and testing additive-energy / Gowers $U^2$ coupling with $\mathcal{M}_3$.
- Construct and gate-test **0-supported $\otimes$-closed non-PSD vertex-basis cones $\mathcal{M}(G)$** (with exact $\otimes$-closure on $G \boxtimes H$) and/or **Lovász-weighted multivariate $P_G(x)$**.

---

## 2. Mandatory Pitfalls & Closed Dead Ends (Do NOT Repeat)

1. **`G1` Trap on $7 \nmid |I|$:** Dropping 1 vertex forces $W(\mathbf{k})W(2\mathbf{k})W(3\mathbf{k}) \ge 1$ everywhere, which ONLY forces an $O(1)$ additive drop ($\Delta \ge 1$, exact on $C_5^{2m}$ with $|I'| = 5^m - 1$) — NOT an exponential base drop. Never confuse an $O(1)$ drop with a base reduction.
2. **Circulant vs Non-Circulant $\operatorname{Tr}(Y^2)$:** Unaveraged rank-1 $Y = \mathbf{1}_I \mathbf{1}_I^\top$ has $\operatorname{Tr}(Y^2) = |I|^2 \approx 11.007^n \gg 3.995^n = \operatorname{Tr}((Y_{\mathrm{opt}}^{(n)})^2)$, whereas circulant-averaged $Y_{\mathrm{sym}}$ has $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = E(I)/7^n$ (which CAN be $< 3.995^n$). Keep this distinction exact.
3. **Closed Cycle 4 Dead Ends (Zero Credit if Retried):**
   - Raw-size / pair-union $(|I_a|, |U_a|)$ 7-slice recursions (`3.5` wall).
   - Homogenized $\widetilde{P}_G^{(d)}$ Lorentzianity or unweighted hard-core partition function $F_{\mathrm{HC}}(G; \lambda)$.
   - $\mathcal{Z}_{\mathrm{asym}}(G)$ operator norms (`theta_{l_1.5}`) or `min rho(Z_asym)`.
   - Naive single-cell `GL_n` wide-Bohr universality (`Orbit #91`) or 1-vertex $P_x(c_1) \neq 1$ LPs (`1.000627` collapse).
   - Barrier/no-go cataloging on known textbook relaxations (`CHARTER.md` anti-treadmill rule).

---

## 3. Agent Deliverables

1. **`@lab-coder`** (`cycle5/coder/`):
   - `probe_m3_galois_spectrum.py`
   - `probe_kbox_and_mcone.py`
2. **`@inventor-packing`** (`cycle5/packing/`):
   - `cycle5_packing.md` & `verify_cycle5_packing.py` (`M1` lead: Galois-coupled $\mathcal{M}_3$ + non-$\mathcal{M}_3$ tradeoff inside $\mathbf{W}_{\mathbf{m}} \succeq 0$, general-$n$ multilinear edge-zero polynomials, telescoping $\Phi$ recursion)
3. **`@inventor-algebra`** (`cycle5/algebra/`):
   - `cycle5_algebra.md` & `verify_cycle5_algebra.py` (`M1` lead: non-circulant rank-1 Frobenius / 2-point integrality + $\mathbb{Q}(\zeta_7)$ Galois coupling, general-$n$ $\mathcal{M}_3$ polynomial ideal / $(0,1,1,n-2)$ asymptotic analysis)
4. **`@inventor-sift`** (`cycle5/sift/`):
   - `cycle5_sift.md` & `verify_cycle5_sift.py` (`M2` lead: sound $K$-box `GL_n` Bohr covering on all `1,016` `C7^3` orbits + `C7^2, C7^4, C7^5, C5^2`, conditioned $p_I(\mathbf{k})$, additive-energy / $U^2$ coupling with $\mathcal{M}_3$; `< 60s` under `2 GiB`)
5. **`@inventor-banach`** (`cycle5/banach/`):
   - `cycle5_banach.md` & `verify_cycle5_banach.py` (`M1/M2` bridge: normalized slice correlation rescaled by `(w_1(0)w_2(0)/7)^{n-1}`, Galois-coupled Hölder/Banach inequality on $(W(\mathbf{k}), W(2\mathbf{k}), W(3\mathbf{k}))$, and 0-supported $\otimes$-closed non-PSD $\mathcal{M}(G)$ cones / weighted $P_G(x)$)
6. **`@gate-critic`** (`cycle5/critic/`):
   - Independent execution (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero leftover `__pycache__`/`_tmp_*`)
   - `critic_{algebra,banach,packing,sift}.md` and `cycle5_scoreboard.md` tagging `@coordinator`.
