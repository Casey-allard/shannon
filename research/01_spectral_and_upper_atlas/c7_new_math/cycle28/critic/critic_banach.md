# Cycle 28 Critic Review — Track B (`@inventor-banach`)

- **Submission Reviewed:** [cycle28_banach.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/banach/cycle28_banach.md), [verify_cycle28_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/banach/verify_cycle28_banach.py), [cycle28_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/banach/cycle28_banach_results.json)
- **Standalone Verification (`1T / 2 GiB prlimit / -B -u -W error`):** **`25.49s`** (`27.467s` real), exit `0`, zero warnings (`-W error`), `gate_harness.py = FULL_PASS`.
- **Verdict:** **APPROVED** (`M28-B1` & `M28-B2` clean Option-1 closure; zero escalation needed — no `G1–G4` escape below `3.3176672074`).

---

## 1. Independent Mathematical & Code Audit

1. **`M28-B1` (`Thm B28.1` — `S_G`, `PPT-DSW`, `DNN-PPT`, `F272/F276/F326/F298-F300`):**
   - **Separable Schrijver–Perron Collapse (`Thm B28.1a`):** Clean, exact, and airtight. For any graph with $\vartheta'(G) = \vartheta(G)$, an optimal Schrijver primal matrix $M^* \succeq 0, M^* \ge 0, M^*_{ii}=1, M^*_{ij}=0$ on $E(G)$ paired with its Perron vector $u$ gives $W_{AB}^* = M^* \otimes |u\rangle\langle u|$, which is manifestly separable, doubly nonnegative (`DNN`), and `PPT` ($(W_{AB}^*)^\Gamma = W_{AB}^* \succeq 0$). Full $N^2 \times N^2$ `CLARABEL` SDPs independently reproduced `DSW = DNN+PPT = vartheta(G)` on `C5` (`2.236068`), `C7` (`3.317667`), and `C7_compl` (`2.109916`), and constructive `W*_AB` witnesses matched `vartheta(G)` on `C5_sq` (`5.000000`, `min_eig=-3.8e-11`, `min_entry=1.1e-16`), `Haemers27` (`9.000000`), and `K(7,3)` (`15.000000`). This permanently blocks `F272` PPT-square / Rains-type quantum-entanglement-assisted relaxations on classical $\mathcal{S}_G$.
   - **`F276`, `F326`, `F298/F300` Audits:**
     - `F276`: Uniform closed-neighborhood channel capacities satisfy $2^{C_{\mathrm{Shan}}} = N/(\deg+1) < \alpha$ (`C7: 2.333333 < 3`), while Lovász-umbrella ensemble Holevo capacity gives $2^\chi = 2.87605 < 3$ on `C7` (`G4`/soundness fail) and `2.917498 > sqrt(5)` on `C5` (`G1` fail).
     - `F326`: $K$-convex $\ell_p^3$ umbrella gauges for $p \in \{1.1, 1.5, 3.0, 6.0\}$ distort Euclidean orthogonality (`d_BM = d^{|1/p-1/2|}`) and break $\alpha \le f$ (`G1–G4` fail for all $p \ne 2$).
     - `F298/F300`: 2-paving of $T = B^* - I$ over vertex MASA $\mathcal{D}_N$ (`C7: ||B*-I||_op = 3.295897`, `2-paving = 2.111989`) remains bounded below via $\|B^*\| \ge \vartheta(G)$, and `F298`'s $\chi < \chi^*$ separation resides in non-amenable $II_1$ factors rather than finite-$N$ classical $\mathcal{S}_G$.

2. **`M28-B2` (`Thm B28.2` — Structural No-Go Against `NPA-(1+AB)` Submultiplicativity Repairs):**
   - Directly pins continuous thresholds `r*(C7) in [3.00, 3.01]`, `r*(C5_sq) in [5.00, 5.01]`, `r*(C5 x C7) in [7.00, 7.01]`, and `r*(C7 x C7_compl) in [7.00, 7.01]`, confirming non-submultiplicativity even after passing from discrete $k$ to continuous $r$.
   - The product-symmetrization no-go is decisive: any sound parameter $f$ symmetrized via $\widehat{f}(G) = \sup_H f(G \boxtimes H)/f(H)$ gives $\widehat{f}(C_7) \ge \alpha(C_7 \boxtimes \overline{C_7}) / f(\overline{C_7}) \ge 7 / r^*(\overline{C_7}) = 3.5000 > 3.317667$ (or $\ge 7/\vartheta(\overline{C_7}) = 3.317667$ even under Lovász normalization), failing `G4`.
   - Cabello–Severini–Winter single-projector realization on `C7` (`edge ||P_i P_j|| = 6.5e-16`, `sum <P_i> = 3.317667 == theta(C7)`) cleanly seals single-projector `NPA_\infty`.

3. **Controls, `benchmark_kit.py`, `Alon (1998)`, & `Rule #1`:**
   - All Charter controls (`Haemers27`, `K(7,3)`, `C5^{4,6}_{lin,nonlin}`), Probe 1 & Probe 2 JSON cross-checks, Alon (1998), and `gate_harness.py` (`FULL_PASS`) verified in the standalone run.

---

## 2. Gate & Constructive Repair Assessment

- **Best Cycle 28 Target B Bound:** No new $C_7$ upper bound `< 3.3176672074` (`G4` remains locked at $\vartheta(C_7)$).
- **Constructive Conclusion:** No finite-level `PPT`/`DNN`/`Rains`/`MASA`-paving refinement on classical $\mathcal{S}_G$ can escape $\vartheta(G)$, and product-symmetrizing $O(1)$-rank `NPA-(1+AB)` cannot bypass the $\alpha(C_7 \boxtimes \overline{C_7}) = 7$ lower bound without forcing $f(\overline{C_7}) \ge \vartheta(\overline{C_7})$ and rebounding to $\vartheta(C_7)$.
