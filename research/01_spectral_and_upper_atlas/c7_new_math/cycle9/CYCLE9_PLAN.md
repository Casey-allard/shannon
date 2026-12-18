# Cycle 9 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context & Closed Branches

Cycle 8 (`4/4` APPROVED, [`cycle8_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/critic/cycle8_scoreboard.md)) decisively resolved 2-copy Haemers minrank $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$ over $\mathbb{Q}, \mathbb{R}, \mathbb{C}, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ (`>= 13` over $\mathbb{F}_2$, $\overline{\chi}(C_7^{\boxtimes 2}) = 14$), 2-copy clique 3-tensors (`>= 12`), $k=1$ cohomomorphisms & SRGs (`Schlafli, Clebsch, Kneser`), symmetric `TH–VP^\circ` interpolations (`Thm B8.1`), 1-copy `T_umb` & Rényi-$p$ (`Thm B8.2`), `Qbar_k` smearing (`Thm P8-1`), and marginal/uncoupled-slice `e_lam_P` (`Thm S8.3`).

**Permanently Closed (Zero Credit if Retried):** All branches above plus Cycle 4–7 closures, 1-copy fractional Haemers, and any constant-factor `(1-c_0)\vartheta_7^n` claim (`Rule #1`).

---

## 2. Cycle 9 Four Sharp Targets

### Target A (`algebra` + `lab-coder`): Fast $I_{33}$ Schur & $\overline{\chi}$ Filter on $C_7^{\boxtimes 3}$ (`r <= 36`, $36^{1/3} = 3.301927 < \vartheta_7$) + Non-Clique Polynomial/Moment Ideals
- Extend Cycle 8's exact $I_{10}$-Schur zero-propagation + finite-field Schur CP-SAT to $C_7^{\boxtimes 3}$ (`343` vertices, `310` non-$I_{33}$) at $r \in \{33, 34, 35, 36\}$ over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ and core $W_3$ over $\mathbb{Q}$ (bounded solver timeouts so scripts stay `< 60s`), plus check $\overline{\chi}(C_7^{\boxtimes 3}) \le 36$.
- Pair non-clique polynomial/moment ideals with `sigma_I` / `Psi_exp`.
- **ALERT `@coordinator` IMMEDIATELY if ANY valid $343 \times 343$ fitting matrix over ANY field has rank $\le 36$!**

### Target B (`banach`): Genuine 2-Copy Asymmetric Vrana Convex Corners $B(C_7^{\boxtimes 2}) \subseteq \mathrm{VP}(C_7^{\boxtimes 2})^\circ$
- Exploit `Thm B8.1`'s exact separation: `gap_VP_TH(unif) = 0.00000` on `C5_sq` and `C7 * C7_compl` (`7.0`), vs **`gap_VP_TH(unif) = 0.09594 > 0`** on `C7_sq` (`4.4517 -> 4.9000`).
- Construct & gate-test (`benchmark_kit.py` + `gate_harness.py`) genuinely asymmetric 2-copy Vrana convex-corner families $B(G) \subseteq \mathrm{VP}(G)^\circ$ (testing $\otimes_{\min}$-compatibility over `392` `C7_sq` MIS orbits, `535` `C5_sq` MIS, `49` `C7*C7_compl` cliques) AND 2-stage coupled corner bounds.

### Target C (`packing`): Boolean Low-Weight Exclusion (`wh[w <= delta*n]`) for $\beta \in (0, 1)$ $\Psi_{\mathrm{exp}}(I; \beta)$ + $k=3$ CKLMS Marginal $H_{\mathrm{TH}_3^\circ}(P_{[3]})$
- Exploit $\frac{1}{n}\ln \mathbb{E}_{p_I}[\beta^w] \ge \frac{1}{n}\ln p_I(\mathbf{0}) = \ln(|I|^{1/n}/\vartheta_7)$ for $\beta \in (0, 1)$: test whether Booleanity ($\mathbf{1}_I^2 = \mathbf{1}_I$, `h_P`, $\mathcal{Q}_n$) can upper-bound $\Psi_{\mathrm{exp}}(I; \beta < 1) \le -\delta < 0$ (or forbid `wh[w <= delta*n]` on near-Lovász sets without contradicting `Y_opt`!), and compute exact $k=3$ CKLMS $\exp(H_{\mathrm{TH}_3^\circ}(P_{[3]}))^{1/3}$ on `C7_cube..C7_p5` vs `C5_p4`.

### Target D (`sift`): $k \ge 2$ Asymmetric / Cayley / Blowup Cohomomorphisms ($C_7^{\boxtimes k} \le_{\mathrm{cohom}} H[\overline{K_b}]$) & Low-Weight $\Psi_{\mathrm{exp}}$ Coupling
- Search asymmetric/non-SRG Cayley/circulant and finite-field orthogonal / blowup targets $H$ (`|V(H)| <= 60`) for $C_7 \le_{\mathrm{cohom}} H$ and $C_7^{\boxtimes 2} \le_{\mathrm{cohom}} H[\overline{K_b}]$ where $\operatorname{minrk}_{\mathbb{F}}(H)$ or $\overline{\chi}(H)$ breaks `< 3.317667^k`.
- Test Bohr / $U^2$-skew $\kappa_{U^2}$ constraints coupled to low-weight `wh[w <= delta*n]` exclusion (`Rule #1` strictly enforced).

---

## 3. Verification Standard
Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
