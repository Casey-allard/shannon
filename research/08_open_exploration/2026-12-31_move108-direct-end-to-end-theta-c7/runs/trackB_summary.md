# Move 108 Track B Summary — Direct All-$n$ Contradiction on Actual $\{0,1\}$ Sets

- **Report:** [`phase1_moves/TRACKB_ACTUAL_SET_CONTRADICTION.md`](../phase1_moves/TRACKB_ACTUAL_SET_CONTRADICTION.md)
- **Standalone Verifier:** [`checks/check_trackB_actual_set.py`](../checks/check_trackB_actual_set.py) (`PASS`, `python3 -B -W error`, zero warnings)
- **Verified Data:** [`data/trackB_actual_set.json`](../data/trackB_actual_set.json)
- **Corridor Status:** Unchanged ($3.258858884021 < \Theta(C_7) \le 3.3176672073940954$).

## Headline Outcomes (`proved` / `refuted` / `open`)

1. **New `[PROVED]` All-$n$ Theorems on Actual $f_n = \mathbf{1}_{I_n}$:**
   - **Cube-Face Adjacent-Slice Packing:** $v_a^{(1/2)}(u) + v_{a+1}^{(1/2)}(u) \le 1$ pointwise and $\mathbb{E}_{\mu_S}[n_0/n] \le 6/7 = 0.857143$, strictly refuting Lovász's 2-point fake $\mu^*$ ($0.947905$) by $+0.09076$ per coordinate while tight at $4/5$ on $C_5^{2m}$ and `C_5` `RADIUS` trees.
   - **Exact $C_7$ Spectral-vs-Corner Conservation Law:** $\vartheta_7 \eta + \sum_{r\ge 2}((2u_1)^r - 2u_1)\bar{q}(r) \ge 0.09783468$ for every $I_n \subseteq C_7^{\boxtimes n}$ (verified `0.3177..0.4920` on `I_3..I_367`), vanishing identically to $0$ on $C_5^{2m}$ and `C_5` `RADIUS` trees.
   - **Universal Cosine-Sum & $\nu_{u_1}$ Bounds:** $\mu_f(|\frac{1}{n}\sum_j \cos\frac{2\pi k_j}{7}| \ge t) \le 2 e^{-t^2 n/4}$; $\mathbb{E}_{\nu_{u_1}}[n_0/n] \ge 0.301417$, $\mathbb{E}_{\nu_{u_1}}[n_2/n] \le 0.526050$.
   - **Sharpened `B2-B` & Unweighted HN Filtration:** $\vartheta_7^3+7\vartheta_7^2-49\vartheta_7+49=0$ yields $H(X_A) \ge \ln(\alpha_n/\alpha_{n-d}) + (1 - \alpha_d\alpha_{n-d}/\alpha_n)\ln 2$ for every $n$ (extended to S1 minimizers, zero on $C_5$ $k=2$ blocks); unweighted HN peeling forces top block size $m \to \infty$.

2. **Rigorously `[REFUTED / OBSTRUCTION]` Shortcuts (via Calibration & 2-Round Cross-Family Duels):**
   - **2-Point Fake `(1-t)g* + t \delta_0` ($t=0.17$)** survives all 2-point identities, orbit bounds ($g \le 2/3, 1/3$), hypercontractivity, and Cube-Face/Conservation laws; **$C_5^{2m}$ closed form $\psi_s = (s+s^2)^{k(x)} \ge 1$** refutes generic $L^p$/log-Sobolev plateau-hole bounds.
   - **Asymptotic `B2-A` Hole Forcing on $I_{\mathrm{sep}}$** is refuted by explicit $d=2$ ($s > 0.5652$) and $d=5$ ($s \ge u_1$) split-corner hypercube independent sets (all 7 slices $\Phi_a \ge 1.02235 > 1$; Opus `Lemma K` fails slice $\pm 3$ at `0.6728 < 1`).
   - **Fixed-$\eta$ HN Peeling (`Lemma F`: $m < 1 + \ln\vartheta_7/\eta$)**, $\ln 2$-capped `B2-B` telescoping, $a_d = \lfloor \vartheta_7^d/2 \rfloor$ size-only arguments, `K_{2^r+1}`-free clique lifting, Rosenfeld/Hales fiber walls, and `POSTERIOR.md` $E_{1/313}$ KL/$\mathrm{PD}(\alpha)$ floors (`1.31e-5` / `1.5e-4 < 0.000205`) are all cleanly diagnosed and refuted.

3. **Surviving Frontier:** Global double-counting of the `0.09783468` Conservation Law tax (extensive $r \ge 2$ corner amplification vs. $\eta \ge 0.029489$ multi-coordinate S1 relaxation, linked to Track C's HOC degree `> 1.39665^n`) and non-product $\ge 3$-point $\{0,1\}$-realizability of `(1-t)g* + t \delta_0`.
