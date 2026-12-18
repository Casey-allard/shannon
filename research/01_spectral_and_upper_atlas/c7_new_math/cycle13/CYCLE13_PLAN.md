# Cycle 13 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context & Mandatory Cycle 13 Controls

Cycle 12 (`4/4` APPROVED, [`cycle12_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle12/critic/cycle12_scoreboard.md)) proved:
- `Thm A12.1`: Standalone shift-invariant `M_3(u,v)` triple-Fourier PSD SDPs collapse to Schrijver/SA failing `G1, G2, G3` (`C5=2.0, C7=3.0, C7*C7c=6.0 < 7`).
- `Thm S12.3`: **`C5^4_lin25` & `C5^6_lin125`** achieve `wh[0] == 1.0`, `lam2_L = 24.6738 > C7_p5 (21.438)`, `lam2_Lw = 2.1115 > C7_p5 (1.389)`, and a `3.11x` Petz $D_2^{\mathrm{sig}}$ slope drop (`+0.01972`), while keeping **`W_{c,3} == 0`, `k2_share == 1.0`, `||h_P||^2/|I| == 0`, `leak_P == 0`, `E[w]/n == 0`**.
- `Thm B12.1–B12.2`: Closed-form `M_sig = m/(m-2)*(I - Pi_{P_1})`, `25x` depletion of `d_adj = 0` contacts, `Tr(W2 W3) == 0`, and purity obstruction `ln(Tr K_0.5^2)/n > 0`.
- `Thm P12-1–P12-2`: Exact `(A2 - A3)` Fourier law (`S_{N(c1)} ~ 0.489` locks `k2_sh ~ 2/3`) and `c2_P/n > 0.6496` tail sign flip (`delta_12^* = 0.6496`).

**Mandatory Cycle 13 Rules & Controls:**
1. **`C5^4_lin25` & `C5^6_lin125` Check:** Every candidate bound MUST be checked on `C5^4_lin25` and `C5^6_lin125` (`wh[0] == 1.0`). Zero credit for any inequality violated or saturated above `C7_p5` by `C5^6_lin125`!
2. **`Chebyshev O(1/n) Trap` Warning:** Proving `E_{p_I}[w] >= c_1 n` + `Var_{p_I}(w) <= C n` ONLY yields `Pr[w <= (c_1/2)n] <= 4C/(c_1^2 n) = O(1/n)` (even `wh[0] = 1 - 1/n, wh[n] = 1/n` gives `E[w]=1, Var=n-1`!), which is STILL `|I|^{1/n} -> th7`. Any genuine `G4` bound MUST control **exponential tails / $\mathbb{E}_{p_I}[\beta^w] \le e^{-cn}$** (or a $\boxtimes$-submultiplicative invariant strictly beating `3.317667`).

**Permanently Closed (Zero Credit if Retried):** Standalone shift-invariant `M_3(u,v)` triple-Fourier PSD SDPs, standalone $W_c$ Cheeger/`lam2(L_c)`/`d_adj`/raw `dD2_sig` bounds, raw `Tr(K_beta^2)` purity bounds, unweighted `||h_P||^2/|I|` without `c_2 <= 0.6496 n`, universal 1st/2nd-moment `L_contact` LPs without exponential tail / Chernoff tightening, and all Cycle 1–11 closures.

---

## 2. Cycle 13 Razor-Sharp Targets

1. **Target A (`algebra` + `lab-coder` — $\mathcal{P} = \mathcal{P}_{\ge 1} \sqcup \mathcal{P}_{< 1}$ Split & Chernoff / Higher-Cumulant Audit):**
   - Split $\mathcal{P}$ into $\mathcal{P}_{\ge 1} = \{\xi \in \mathcal{P} : \Lambda(\xi) \ge 1\}$ (`c_2 <= 0.6496 n` tail!) vs $\mathcal{P}_{< 1}$, measure exact `e_{lam,P>=1}/|I|` vs `e_{lam,P<1}/|I|` and `leak_{P>=1}` vs `leak_{P<1}` across `C7^2..C7^5` + `C7_sq^2` + `1,016` orbits, and test whether `MGF / Chernoff` (`E[beta^w]`) + `W_{c,3}` forces exponential mass into $\mathcal{P}_{\ge 1}$ or exposes a structural counterexample.
2. **Target B (`banach` — `M_sig` + Strictly Dist-3 $W_{c,3}$ Trace Bounds & $u_I$-Projected $K_\beta$):**
   - Pair `M_sig` (`+0.0890` Dist-3, `-0.2494` Dist-2) strictly with **$W_{c,3}$-only** operators (`== 0` on `C5^4_lin25` & `C5^6_lin125`) and $u_I$-projected $K_\beta$ bounds (retiring raw `Tr(K_\beta^2)`), gated via `benchmark_kit.py` + `gate_harness.py`.
3. **Target C (`packing` — Dist-3 $W_{c,3}$ Sector (`S_{N(c1)}`) Coupled to $\mathcal{P}_{\ge 1}$ (`c_2 <= 0.6496 n`)):**
   - Isolate $W_{c,3}$ (`== 0` on `C5^6_lin125`) and `S_{N(c1)} ~ 0.489` (`Thm P12-1`) and test directly whether Dist-3 contacts force non-zero `leak_P` inside $\mathcal{P}_{\ge 1}$ (`wh[0] <= e^{-cn}` under `Rule #1`).
4. **Target D (`sift` — $W_{c,3}$ Expander Architecture & `C5^6_lin125`-Calibrated Tail Coupling):**
   - Map the **Dist-3 contact subgraph $G_{c,3}$** (`W_{c,3}`, `deg_3/n`, `lam2(L_{c,3})`, component structure) across `C5^4_lin25, C5^6_lin125` (`== 0`), `C7_sq..C7_p5`, `1,016` orbits, `20` greedy sets, and `C7^3/C7^4` perturbations, testing what couples `d_adj` dispersion to $W_{c,3}$ and $\mathbb{E}_{p_I}[\beta^w]$ (`Rule #1`).

---

## 3. Verification Standard
Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
