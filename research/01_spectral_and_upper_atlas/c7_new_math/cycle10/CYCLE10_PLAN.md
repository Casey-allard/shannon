# Cycle 10 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context & Closed Branches

Cycle 9 (`4/4` APPROVED, [`cycle9_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/critic/cycle9_scoreboard.md)) proved $\operatorname{minrk}_{\mathbb{F}_2, \mathbb{F}_3}(C_7^{\boxtimes 3}) \ge 37 > 36$ (`3.3322 > th7`, closing `Omega_odd(6,F2)^2`), closed `0/3,025` abelian Cayley/circulant/`PG(2,q)` targets and $k=1,2$ cohomomorphisms (`Thm S9.1`), proved the exact `Rule #1` bound showing low-weight `wh` exclusion alone cannot bound $\Psi_{\mathrm{exp}}(\beta<1)$ without bounding `wh[0] = |I|/\vartheta_7^n` (`Thm S9.2`, `P9-1B`), closed $k=2,3$ CKLMS and $\mathrm{VP}_2^\circ$ substitution (`Thm P9-2`, `B9.2`), and isolated the non-uniform ray cutoff `lam <= 0.371` for 2-copy Vrana corners (`Thm B9.1`).

**Permanently Closed (Zero Credit if Retried):** All branches above plus Cycle 4–8 closures, `310v` continuous ALS on `C7^3`, and any claim failing `Rule #1` (`wh[0] = |I|/\vartheta_7^n <= e^{-\delta n}` or global $\otimes_{\min}$ submultiplicativity required for `G4`).

---

## 2. Cycle 10 Four Sharp Targets

### Target A (`algebra` + `lab-coder`): Full-Field $k=3$ Minrank Closure (`>= 37` over $\mathbb{F}_5, \mathbb{F}_7, \mathbb{Q}$) & Balanced $K_\beta$ Moment Ideals
- **(a) Quick $k=3$ Polish (`< 15s`, zero `310v` continuous ALS):** Upgrade $\operatorname{minrk}_{\mathbb{F}_5, \mathbb{F}_7}(C_7^{\boxtimes 3}) \ge 36$ and $\operatorname{minrk}_{\mathbb{Q},\mathbb{R},\mathbb{C}}(C_7^{\boxtimes 3}) \ge 35$ cleanly to **$\ge 37$** (`37^{1/3} = 3.332222 > \vartheta_7`) via decoupled $d=1$ Schur blocks across Orbits `#503/#528/#535`, completing an unconditional all-field $k=3$ minrank closure.
- **(b) Non-Clique $K_\beta = M_{\mathrm{dual}}(\beta)^{\otimes n}|_{I\times I}$ & Balanced Slice Moment Ideals:** Check `K_\beta` on Cartesian products `C7_sq^2(100)` (`var_rel(s_th)` multiplicative growth vs `lambda_max(K_th)/|I|`) and test whether slice-balanced ($\lambda_{\max}(K_{\vartheta})/|I| \le 1$, rejecting pinned `{0}xC5_sq`) polynomial moment ideals yield a genuine `wh[0]` bound `< \vartheta_7^n` or uncover a sharp structural theorem.

### Target B (`banach`): Product-Cut Maximal Asymmetric 2-Copy Vrana Corner $B^*(C_7^{\boxtimes 2})$ & Handle-Corrected $\sigma_I$
- Directly solve for the **largest $\operatorname{Aut}(C_7^2)$-invariant convex corner $B^*(C_7^{\boxtimes 2}) \subseteq \mathrm{VP}(C_7^{\boxtimes 2})^\circ$** compatible with `C7_p4(108)`, `C7_p5(367)`, `C7_sq * C7_compl_sq(49)`, AND tensor-power stability (`B* otimes B* <= VP(C7^4)^o`), testing whether `exp(H_{B^*}(u_{49}))` stays `< 11.006916` or collapses cleanly to $\vartheta_7^2$!
- Test handle-corrected $\sigma_I$ / Petz–Rényi divergences coupled with $K_\beta$.

### Target C (`packing`): Direct `wh[0] = |I|/\vartheta_7^n` Bounds via Balanced Slice Uniformity ($R_1^{(j)} \ge \vartheta_7 - \eta$) & Handle-Projected $\sigma_I$
- Attack `wh[0]` directly on balanced near-Lovász sets ($R_1^{(j)}(I) \ge \vartheta_7 - \eta$ on $(1-\delta)n$ coordinates, strictly excluding pinned `{0}xC5_p4`): test whether Boolean $\mathbf{1}_I^2 = \mathbf{1}_I$ (`Thm P6-1B`, $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$, $\mathcal{Q}_n$) forces an extensive base drop `< 3.317667`.
- Evaluate handle-corrected Rényi/Petz divergences of $\sigma_I$ across `C5_sq, C5_p4` (`G1`) and `C7_sq..C7_p5` vs product controls.

### Target D (`sift`): Non-Abelian / $GQ(s,t)$ / Frobenius Cohomomorphisms & Coordinate-Imbalance `wh[0]` Bounds
- Search **non-abelian & non-Cayley targets** ($F_{21} = \mathbb{Z}_7 \rtimes \mathbb{Z}_3$, $S_4, A_4, D_m$, $GQ(2,2), GQ(2,4)$, Hoffman–Singleton, Schläfli-complement/blowups, Borsuk-type graphs) for $C_7 \le_{\mathrm{cohom}} H$ and $C_7^{\boxtimes 2} \le_{\mathrm{cohom}} H[\overline{K_b}]$ where $\operatorname{minrk}_{\mathbb{F}}(H) < \vartheta(H)$.
- Couple coordinate-level Lovász slice imbalance $\delta_r(I) = 1 - R_1^{(r)}(I)/\vartheta_7$ directly to `wh[0]` bounds (`Rule #1` strictly enforced).

---

## 3. Verification Standard
Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
