# OPERATION C₇ CRASH — Phase 3 · seat `m1-sp5` (task-57)

**Seat:** m1-sp5 · 2026-12-16 · anchor origin/main `9bdadb2` · wick, CPU only, no commits.
**Task-57:** n=5 single-point SP — evaluate Δ₅(s) at s∈{u₁,.56,.58,.60}; verify the product p₁⊗p₂⊗p₂ (P1: (Δ₁+4Δ₂)/5); global-ish local search; lower-bound attempt; P1 at n=5 beyond KKT (Hessian).
**Objects:** W_s=I+sA(C₇); m_n(s)=min_{p∈Δ(ℤ₇ⁿ)} pᵀW_s^{⊗n}p; Δ_n(s)=(H(p*)+ln m_n(s))/n at a minimiser p*; u₁=1/(2cos π/7)=.5549581321; θ=7cos(π/7)/(1+cos(π/7))=3.3176672074. Tags [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. Bottom line

1. **[Numerical] Δ₅=(Δ₁+4Δ₂)/5 at the product p₅=p₁⊗p₂⊗p₂, all four s, to 1e−16** (table §1); m₅=m₁m₂² to 4e−16; p₄=p₂⊗p₂ and p₃=p₁⊗p₂ re-verified (≤1.1e−12). **No other minimiser found.**
2. **[Numerical] P1 at n=5 passes KKT + Hessian.** KKT on-support residual ≤2.3e−15; dual slack >0 at .56/.58/.60 (strict complementarity). Dense spectrum of the support-tangent Hessian P·W_S·P (k=2205/2000) has smallest *positive* eigenvalue **1.6748e−3 (u₁), 1.4502e−3 (.56), 7.4117e−4 (.58), 2.7040e−4 (.60)**; the only zero mode is the constant vector (kernel of P). So p₅ is a **strict** local minimum at all four s (§2).
3. **[Proved] At u₁ the product is a global minimiser**: m_n(u₁)=θ^{−n} for all n via the PSD split W_{u₁}=θ^{−1}J+M, M≽0 (§3). The u₁ row is exact. (At s>u₁ the split cannot extend: λ_min(W_s)=1−1.801938s<0.)
4. **[Numerical] Global-ish search (12 starts/s, 4 s; plus 100k-step pilots, u₁-face continuation, basin hopping) finds nothing below m₅.** Random starts do NOT find p₅: they converge to strictly higher plateaux: .56 +5.8e−6…+8.0e−6; .58 +2.7e−5…+3.2e−5; .60 +4.6e−5…+5.4e−5. Product basin is narrow (σ=.05,.2 perturbations return; interpolation to the .60 plateau has barrier +2.2e−4).
5. **[Negative] No rigorous global lower bound** for s=.56/.58/.60. Obstructions measured: PSD split dies (λ_min(W_s)<0); the |p̂|≤1 Fourier/spectral bound is vacuous (−.0106/−.0651/−.1241); n=2 DNN already fails by t*=2.4e−3; n=5 (16807²) DNN/SOS not attempted. Details §4.
6. **No corridor move.** P1 at n=5 remains [Numerical] (strict local min + search), not [Proved]. SP candidates: Δ₅(.60)=.211334 (H₂ bound .165577); at .56 Δ₅=.238303.

## 1. Δ₅(s) at the product — the SP numbers

p₅=p₁⊗p₂⊗p₂ from `phase1/itgap-proof/minimizers_grid.npz` (p₁: 5-support; p₂: 21-support for s<s*=.563546176, 20-support after). All rows: `H(p₅)` via −Σp ln p; m₅ by tensor matvec.

| s | m₁ | m₂ | m₅=m₁m₂² | Δ₁ | Δ₂ | **Δ₅** | (Δ₁+4Δ₂)/5 | supp | KKT res | dual slack | λ_min^tan |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| u₁ .554958 | .30141661 | .09085197 | .0024879171 | .32837590 | .22400524 | .24487937 | .24487937 | 2205 | 2.3e−17 | −1.6e−17 ≈0 | 1.6748e−3 |
| .56 | .30205506 | .09116300 | .0025102866 | .32881203 | .21567555 | .23830285 | .23830285 | 2205 | 2.2e−15 | 1.046e−5 | 1.4502e−3 |
| .58 | .30453521 | .09226539 | .0025924784 | .33006416 | .19734044 | .22388519 | .22388519 | 2000 | 1.2e−15 | 9.20e−5 | 7.4117e−4 |
| .60 | .30693069 | .09325707 | .0026693398 | .33053080 | .18153518 | .21133430 | .21133430 | 2000 | 2.2e−15 | 1.916e−4 | 2.7040e−4 |

Support counts 2205=5·21² (u₁,.56), 2000=5·20² (.58,.60) exactly the product supports; p₅ outside the product support ≤1.4e−18. Δ₅ direct (H(p₅)+ln m₅)/5 equals (Δ₁+4Δ₂)/5 to |diff|≤6e−17. Δ₁,Δ₂ agree with phase 1 tables to all printed digits.

H₂ / η side numbers (η₅=1−‖p₅‖²/m₅; phase-1 bound Δ≥−(1/n)ln(1−η)≥η/n):

| s | ‖p₅‖² | η₅ | −(1/5)ln(1−η₅) | η₅/5 | H₅ |
|---:|---:|---:|---:|---:|---:|
| u₁ | 9.2129e−4 | .629694 | .198685 | .125939 | 7.220706 |
| .56 | 9.6149e−4 | .616979 | .191933 | .123396 | 7.178873 |
| .58 | 1.0649e−3 | .589249 | .177954 | .117850 | 7.074567 |
| .60 | 1.1664e−3 | .563028 | .165577 | .112606 | 6.982596 |

So the n=5 H₂ lower bound on Δ₅ is .165577 at .60 (better than the n≤4 min .14164); the actual product Δ₅ is .211334.

## 2. P1 at n=5 beyond KKT: Hessian / second-order

- **KKT** (all s): Wp₅−m₅ = 0 on S to ≤2.3e−15. At .56/.58/.60 the minimum dual slack over the complement is 1.05e−5 / 9.20e−5 / 1.92e−4 >0 (strict complementarity). At u₁ the slack is 0 on **all** 14602 zeros (14602+2205=16807; W_{u₁} is PSD so the minimiser face is large) — the u₁ case is handled by the global proof §3, not by local analysis.
- **Hessian.** H = W_s^{⊗5} restricted to S is the Kronecker product W_{S1}⊗(W²)_{S2}⊗(W²)_{S2} (S=S₁×S₂×S₂, |S₁|=5, |S₂|=21/20). On the tangent space of the face, directions d have 1ᵀd=0, and the second variation is 2 dᵀHd = 2 dᵀ(PHP)d with P=I−11ᵀ/k. Dense `eigh` of PHP (k=2205 or 2000): exactly one zero eigenvalue — the constant vector 1 (kernel of P, not a tangent direction) — and all other eigenvalues positive: smallest positive 1.6748e−3, 1.4502e−3, 7.4117e−4, 2.7040e−4 (table); next ones e.g. .56: 1.6676e−3 (×2), 1.9177e−3, 2.1296e−3 (×4); .60: 2.7389e−4 (×4), 2.7741e−4 (×4), 3.4429e−4 (×2). λ_max(PHP)=14.54,14.82,15.82,17.03. (Beware: the unsymmetric P·W_S is not a valid Hessian operator — it returns spurious negative eigenvalues; only P W_S P is symmetric.)
- **Consequence [Proved on the face].** At .56/.58/.60 strict complementarity holds ⇒ the critical cone is exactly the support tangent space, and dᵀHd≥λ_min^tan‖d‖²>0 for all sum-zero d: the second-order sufficient condition holds, so p₅ is a **strict local minimiser**. Quantitatively: for p on the face support S, pᵀW^{⊗5}p = m₅ + dᵀHd ≥ m₅ + λ_min^tan‖p−p₅‖² (d=p−p₅, 1ᵀd=0).
- Trend: λ_min^tan falls ≈×2 per +.02 in s (1.67e−3→2.70e−4). No sign change up to .60; consistent with the P1 break at .62 (phase 1).

## 3. [Proved] The u₁ endpoint: m_n(u₁)=θ^{−n} for all n (PSD split)

At s=u₁: W_{u₁} has eigenvalues 2.109916 (1), 1.692021 (2), .753020 (2), 0 (2). Let c=θ^{−1}=.3014166092. Then W−cJ ≽ 0 with eigenvalues [0,0,0,.753020,.753020,1.692021,1.692021] (nullspace span{1, cos 6πx/7, sin 6πx/7}). Write W=cJ+M, M≽0, M1=0. For every p∈Δ(ℤ₇ⁿ):

  pᵀW^{⊗n}p = cⁿ + Σ_{k=0}^{n−1} cᵏ Σ_{|T|=k} p_{Tᶜ}ᵀ M^{⊗(n−k)} p_{Tᶜ}  ≥ cⁿ,   (p_B = marginal on coordinates B)

because P₀^{⊗k}⊗M^{⊗m}=J^{⊗k}/7ᵏ⊗M^{⊗m} and pᵀ(J^{⊗k}⊗M^{⊗m})p = 7^{−k} p_BᵀM^{⊗m}p_B ≥0 (M≽0). Equality at uniform ⇒ m_n(u₁)=θ^{−n}. For n=5: m₅(u₁)=.0024879171 (achieved by p₅ and by uniform; the minimiser face is huge — all 12 PG starts (supports 2205..16807) recover m₅).

**Why this cannot extend past u₁.** λ_min(W_s)=1+2s cos(6π/7)=1−1.801938s = −.00909 (.56), −.04512 (.58), −.08116 (.60); the negative eigenspace is ⊥1, so W_s−cJ is never PSD for any c. The PSD-split certificate is a u₁-only coincidence.

## 4. Global-ish search: no non-product minimiser found

Projected gradient p←Proj_Δ(p−η·2Wp), η=1/(2(1+2s)⁵) (=1/(2λ_max)), exact simplex projection via sort; 12 starts/s, 20000 steps each (`sp5_multistart.py/.json/.log`), starts: uniform, p₅, p₅·(1+σξ) σ=.05,.2, 4×Dirichlet(1), 2×Dirichlet(.2), sparse uniform on 500 and 3000 states. Result: every final value ≥m₅ (all diffs ≥−2e−16).

| s | product & perturbations | uniform | 8 random/sparse starts (diff to m₅) |
|---:|---:|---:|---|
| u₁ | 0 (all 12 starts hit m₅) | 0 | 0: supports 11036..16807 (minimiser face) |
| .56 | ≤2.0e−11 | +3.77e−5 | +5.76e−6 … +8.02e−6 (supp 2585–2634) |
| .58 | ≤7.1e−11 | +2.05e−4 | +2.70e−5 … +3.23e−5 (supp 1644–1989) |
| .60 | ≤1.8e−10 | +3.97e−4 | +4.65e−5 … +5.44e−5 (supp 1300–1610) |

Long runs and extra probes (all at .60 unless noted; `sp5_pilot2.py`, `sp5_extra2.py`, `sp5_diag_soft.py`):
- 100k PG steps: Dirichlet(1) → .0027158973 (+4.66e−5, supp≈1438); sparse500 → .0027192834 (+4.99e−5, supp≈1168). Values were still drifting at 1e−9 level after 100k.
- **u₁-face continuation:** 5 random products of random n=1 u₁-minimisers q∈span{1,cos 6πx/7,sin 6πx/7} (qᵀW_{u₁}q=1/θ exactly), value at .60 .002978–.003033; PG → all → .00272397 (+5.46e−5).
- **Basin hopping** from the .60 plateau (σ=.1,.3): returns to .0027158/.0027157 (dir1) or .0027193/.0027190 (sparse500) — no lower basin.
- **Barrier check:** p(t)=(1−t)p₅+t·(dir1 plateau) is convex: +3.94e−5 (t=.05), peak +2.19e−4 (t=.5), then down to +4.66e−5 — no low detour.
- Softest Hessian modes (eig 2.70e−4) at .60 are localised on the smallest p₅ entries (step range ±3.7e−6); quadratic increase only — no nearby descent.

**Caveat (honest).** The .60 random-start plateaux did not polish to a certified KKT point: solving the support KKT on S={p>1e−13} gives on-support residual 1e−15 but min dual slack −7.1e−7 (dir1, k=1438) / −2.4e−6 (sparse500, k=1168): the true active set is larger (tiny positive entries). So these are *approximate* local minima; only the comparison value>m₅ is asserted. All 12 starts/s at 20k steps plus the 100k pilots and continuation runs: ~60 PG runs, none below m₅. **No non-product minimiser found — a major negative would have been one.**

## 5. Lower-bound attempts (all failed to give a global certificate)

(a) [Proved] u₁ exact (§3). (b) PSD split impossible for s>u₁ (§3). (c) **Fourier/spectral bound:** pᵀW^{⊗5}p = 7^{−5}Σ_ξ λ_ξ|p̂(ξ)|², λ_ξ=∏_i(1+2s cos 2πξ_i/7). With |p̂(ξ)|≤1: (1/7⁵)(λ₀⁵+Σ_{λ_ξ<0}λ_ξ) = −.010566 (.56), −.065076 (.58), −.124146 (.60) — vacuous; negative eigenspace sum −220.4/−1140.8/−2138.1 vs λ₀⁵=51.54. (d) **DNN:** phase 2 already gives n=2 DNN optimum t*=2.405e−3 (2.6% relative gap), so PSD+nonneg (level-1 SOS) cannot even certify n=2; an n=5 DNN SDP (16807² matrix; G-invariant ansatz = 56 pair-type orbit params) was not attempted. (e) Local [Proved on the face] xᵀWx ≥ m₅+λ_min^tan‖x−p₅‖² for x on the same support face (§2) — not global. (f) Branch-and-bound in 16807 dims, support enumeration and K1/copositive are untried here (K1 is the m1-global-cert seat's lane).

**Verdict.** n=5 is confirmed as a **strict local** product minimiser at all four s (KKT residual ~1e−15; PWP Hessian strictly PD; strict complementarity at .56/.58/.60) and the u₁ value is exact. Global optimality at .56/.58/.60 — hence P1 at n=5, hence the n=5 SP — remains [Numerical], with no counterexample from ~60 multistart runs and no lower-bound certificate obtained. If P1 is granted, Δ₅=(Δ₁+4Δ₂)/5 is exact at these s and the SP at .60 is .211334 (H₂ floor .165577).

## 6. Files (this dir; all on wick; CPU only; no commits)

- `sp5_core.py`→`sp5_table.json`: Δ₅ table, m₅=m₁m₂², KKT, support, H; `sp5_extra.py`: η₅/H₂, u₁ PSD eig, Fourier bound.
- `sp5_hessian_dense.py`→`sp5_hessian_dense.json`: dense PWP spectra (k=2205/2000, Kronecker S=S₁×S₂×S₂); `sp5_zeromode.py`: zero-mode check (it is the constant vector); `sp5_diag_soft.py`: soft modes + interpolation barrier.
- `sp5_multistart.py`→`.json/.log`: 12-start/s search; `sp5_pilot.py`, `sp5_pilot2.py`: 20k/100k pilots; `sp5_extra2.py`: u₁-face continuation + basin hopping; `sp5_polish2.py` + `sp5_polish2_readback.py`: support-KKT polish (negative slack, caveat above); `sp5_locmin_*.npy`: .60 plateau points.
- `sp5_bench.py`, `sp5_agg.py`: timings/aggregation (matvec .063 ms, projection .109 ms; 20k PG ≈ 4 s).

Repro: `cd research/operation_c7_crash/phase3/m1-sp5 && CUDA_VISIBLE_DEVICES= PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch /home/callard/shannon/.venv/bin/python -B -W error sp5_core.py` (then hessian_dense, multistart).

**Honest negatives:** no non-product minimiser found; no global lower bound proved at .56/.58/.60; the .60 random-start plateaux are not certified KKT points (negative slack after truncation); no DNN/SOS certificate attempted at n=5.
