# Convocation 10 — Shared Blackboard Brief: FLT Proof-by-Contradiction ("Frey Object") Design Board

_Date: 2026-12-24 · Repo: `Casey-allard/shannon` · Anchor: `origin/main` `95aa81a9f` (post-Move 40)_

## 1. Certified Ground-Truth Corridor (Both Branches Open)

$$\Theta(C_7) := \lim_{n\to\infty}\alpha(C_7^{\boxtimes n})^{1/n} \in \big[3.258840066218353,\; 3.3176672073940954\big]$$

- **Lean 4 lower bound:** `3.258840066218353` (`ShannonC7/Main.lean`, `0 sorry`, read-only)
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085` (Cycle24A `3.2588407547489267`; ext `3.258840854198368...`, not re-audited)
- **Lovász theta upper bound:** $\vartheta(C_7) = 3.3176672073940954$ (`vt(Cbar_7) = 2.109916264437976...`, `F_0 = 1.5724165...`, `u_1 = 0.554958132`, log-gap `0.0178903522`)
- **Exact small powers:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 10:>=134,753`
- **Calibration Quartet (every new bound/contradiction MUST pass):**
  1. `C_5`: $\Theta(C_5) = \vartheta(C_5) = \sqrt{5} = 2.236068$ (`I_5` linear optimal at `d=2`) — **MUST NOT be contradicted!**
  2. `C_5^4` nonlinear keyed-flat (`KF`): exact optimal `alpha=25`, flat support, zero linear subgroup — kills any periodicity/linear-code assumption!
  3. `W32.3` (`C_7` vs `Cbar_7` product/duality) and `H_8 <= H_9 <= H_12b <= H_12 <= C_7` (`3.301694, 3.313539, 3.314088, 3.314723`).
  4. Haemers `G_27` (`vartheta(G_27) = 9`, `minrk_{F_2} = 7`, `alpha(G_27) = 6`, `Theta(G_27) = 7` via `minrk` in `G_27` — check exact definition in `move26_graphs.json` & `scripts/calibration_suite.py`!).

## 2. Prior-Art Summary (51 Closed Buckets + Moves 25–40)

Before proposing ANY mechanism, every chair MUST query:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "<primitives>"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "<concepts>"`

**Key closed families (do NOT duplicate without stating the exact broken assumption):**
- **B16:** Submodular/Haemers rank bounds fail to beat `3.5` on `C_7` (note `rk2/rk3` on `C_7` give `6..7`).
- **B20–B22, B25–B26, B41–B42, B45:** Finite $u_1$-face relaxations (`R_2, R_J, R_full`, Gibbs-CE, SDPI, degree-2 LP, fixed-$k$ Sherali-Adams) sealed.
- **B27:** Classical Lasserre/Terwilliger conditioning collapses at fixed $k$.
- **B38 / B39:** Any cone $CP \subseteq K \subseteq S_+$ or $S_+ \subseteq K$, and any finite positive-map cone family, factors as $c \cdot \vartheta$.
- **B43:** $H_8 \le C_7$ co-homomorphism pinch (`3.301694`), expanded by Move 25B to `H_8 <= H_9 <= H_12b <= H_12 <= C_7`.
- **B44:** Coupled $\vartheta_3^{S_3}$ `F_del` fails on 2/11 circulants (`d=4: 119.5367`).
- **B48 / B49:** `Q_H` (`49v`, `vt=5.216755`, `alpha(Q_H^2)=21`, one-way: $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$); synchronous 3-color tracial NPA-2 gives `alpha_qc(C_7^2)=10`, `alpha_qc(C_7^3)<=35`, **but** Move 2 proved `r_{2->3}=0.4142 < 3/7` (all `t`-coeffs = 0).
- **B51:** `IDel` unconditionally collapsed; `RLT-3 + off_0=0` (Move 31) survives as a structural seam.

**Key verified findings from Moves 25–40 (especially FLT anchors):**
- **Move 25 (`56/56 PASS`, FLT Dir 1 & Dir 2):**
  - Dir 1 (`Theta = vt => contradiction`): `||p||_2^2 <= 7^{-2n/3}` has **`0` violations across `16/16` tests** (`full_C7^3` saturates `1.0000x` at `H_3`, `49v` shift-stationary with `h_3 = 0` and block gap `H/3 - ln vt = 0.098012`; `C_5` violates at `n=2,4`: `1.71x, 2.92x`!).
  - Dir 2 (`Theta < vt => contradiction`): 14-graph Vrana rigidity LP (`79` edges) + 11 new `H <= C_7` pinch graphs beating `H_8`: `P37_12 = 3.308519`, **`H_9 = 3.313539 (vt_bar = 3.0 exact, vertex-critical)`**, `H_12b = 3.314088`, `H_12 = 3.314723`.
- **Move 26 (`50/50 PASS`):** `H_9` matches `C_7` exactly on `alpha=3, alpha^2=10, alpha^3=33, minrk_{F_p}=4 (p=2,3,5,7)`, **yet** has strict Schrijver gap (`vt'=3.308519 < vt=3.313539`, super-mult `sqrt(vt'(H_9^2))=3.308651`). `B_2..B_15` Rényi-2 plateaus near `H_2/n ≈ 1.435` (vs `(2/3) ln 7 = 1.297273`), `P_5^stat` gives `0.6827x`, `full C_7^4` saturates at `H_3 ⊗ p_1` (`0.8448x`).
- **Move 31 (`35/35 PASS`):** `RLT-3 + off_0=0` survives; `R_U3` killed by `C_5^4` KF.
- **Move 37 (`43/43 PASS`):** Proved **`Thm T1-1*-NoGo`** (single-graph `R* = vt` for `H_9, H_12, C_7`).
- **Move 38 (`53/53 PASS`):** `TH(C_5bar)` `n_strict_below=0`, `min_exp_h=1.225841 > lambda=1.213518`; `C_5^5[(1^5)]`: `alpha=25 exact, vt'=29.002 < vt=30`; `C_5^7[(3,1,1,1,1)]`: `vt'=63 < vt=67.2`; `T4_R2MIN_Bstar_r8` locks `C_7*=0.853356`; `anti_1111 = [0.9863, 0.9882]`.
- **Move 39 (`26/26 PASS`):** `Cay(S_q)` shift-isolation proves `C_5^5[(1^5)]`'s `3.33%` Schrijver gap comes strictly from the 2 cyclic shifts (`full: alpha=25, vt'=29.005`; `noshift: alpha=27, vt'=30.001`); `C_5^5^2 >= 632 > 625`; `H_9^2` `Delta_2` indefinite (`[-2.54, 2.86]`, `E0_F2_O0=0`), **`odd-F_1`-only = `3.30869938`** (`99.0%` of full gap); `K2` Radon cones: `I_1109`'s `93.24%` spike is unique; on all 5 record sets `I_367..I_134705`, `C100 < 0.0011` and `C101/C111` dominate (`0.454/0.425/0.210`).
- **Move 40 (`34/34 PASS`, `95aa81a9f`):** `Track M (8,4)` with `lean_I367` reaches `13,421.9925` (`b=1`, `+2.58%`) / `13,401.8457` (`b=100`, `+2.43%`) vs `108*vt^4=13,084.44` (Fekete `max_viol=0`); `C_7^2 x Q_H >= 48 (lift 336)`, `C_7^3 x Q_H >= 145 (lift 1,015)`, `M_0` Karp max-plus cycle mean `= 2.000000` (`m0_perron=15.3685` is SFT counting, NOT capacity); `C_7^7[(1^7)]` all-orbit `ub=630.0 (nz_eb=0/254; coarse lr=8/sqrt(it))`; **`H_9^3` `odd-F_1`-only = `3.30886855` vs full `3.30882064` (`99.0%` of full gap, `optimal_inaccurate`)**.

## 3. The FLT / Frey-Object Mandate (Direct User Order)

**NO** incremental finite-power lower-bound trophy hunts (`C_7^9`, `C_7^10`, `Q_H^4`), **NO** re-running closed PSD/LP relaxations, **NO** hand-waving. Design an **explicit proof-by-contradiction ("Wiles / Ribet / Frey object") architecture**:

- **Branch A (Assume $\Theta(C_7) = \vartheta(C_7) \implies$ Frey Object $\mathcal{F}_A \implies$ Contradiction):**
  1. **Existence Lemma:** Derive the exact asymptotic/stationary/algebraic/combinatorial Frey object $\mathcal{F}_A$ forced by a sequence $I_n \subseteq V(C_7^{\boxtimes n})$ with $|I_n|^{1/n} \to \vartheta(C_7)$.
  2. **Forced Rigidity Properties:** Enumerate exact identities/vanishings/symmetries forced on $\mathcal{F}_A$ (e.g., $\mu_\infty \in \mathcal{P}_k^{\mathrm{stat}}$, $\hat\mu|_{B_0 \setminus \{0\}} = 0$, $H_0/n, H_1/n, H_2/n \to \ln \vartheta_7$, `RLT-3 + off_0 = 0`, `C100/C101/C111` Radon cones, `Track M` $\beta=1$ vs $\infty$, `B_n` plateau).
  3. **Target Contradiction / Level-Lowering Theorem:** Propose a concrete Ribet-style descent or incompatibility theorem that kills $\mathcal{F}_A$ — and **explicitly prove** why the `C_5` analogue (uniform $I_5$ / nonlinear keyed-flat $C_5^4$) **does NOT die** under it!
- **Branch B (Assume $\Theta(C_7) < \vartheta(C_7) \implies$ Frey Spectral Point $\Phi \in \Delta(\mathcal{G}) \implies$ Contradiction):**
  1. **Existence Lemma:** By Strassen–Vrana duality, $\Theta(C_7) < \vartheta(C_7)$ forces a universal asymptotic-spectrum point $\Phi \in \Delta(\mathcal{G})$ (multiplicative, additive, monotone under co-homomorphism, $\Phi(\overline{K}_m) = m$) with $\Phi(C_7) < \vartheta(C_7)$ and therefore $\Phi(\overline{C}_7) \ge 7/\Phi(C_7) > \vartheta(\overline{C}_7)$.
  2. **Pinning & Level-Lowering:** Pin $\Phi$ simultaneously with `H_8 <= H_9 <= H_12b <= H_12 <= C_7`, `Q_H` (one-way), `C_5[P*] <= H_6[w] <= C_7^5`, `Cay(S_q)` shift-driven Schrijver gap, `H_9^k` `odd-F_1`-only (`99.0%` gap at `k=2,3`), and `W32.3`.
  3. **Target Contradiction / Rigidity Test:** Identify an exact finite/asymptotic test that either forces a contradiction with $\Phi \in \Delta(\mathcal{G})$ OR constructs a candidate non-PSD/non-positive-map/non-rank $\Phi$ escaping `B16 + B38 + B39`!

## 4. Mandatory Compute & Engineering Laws

- **STRICT ZERO-MATMUL COMPUTE LAW:** Every proposed script, probe, and verifier MUST be strictly zero-matmul (`uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + Rader-7 butterflies — **NO** `@`, `matmul`, `dot`, `vdot`, `inner`, `outer`, `einsum`, `tensordot`, `kron`, `svd`, `eig`, `eigh`, `eigvals`, `eigvalsh`, `dgemm`/`sgemm`/`cblas_`/`lapack`!). Must pass AST verification (`0` violations).
- **Hardware Split:** Heavy runs on `wick` CPU (32 cores, `CUDA_VISIBLE_DEVICES=""`, C99/OpenMP `.so` compiled in `/home/callard/shannon/moveXX_work/`, wiped afterward). Local macOS checks single-threaded (`OMP_NUM_THREADS=1`, `-B -W error`, `N <= 500`, zero multiprocessing, zero `sympy`/`ortools`).
- **Protected Read-Only Paths:** Never modify `ShannonC7/`, `papers/`, `RESULTS.md`, or read-only campaigns.
- **No Quit Talk, No Defensiveness, No Arbitrary Limits:** Be brutally honest about flaws and open gaps; every conjecture must include a **falsifiable kill-test** that can be run in **Moves 41–43**!
