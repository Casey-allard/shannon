# $\Theta(C_7)$ Core Theory Map (Compact Working Brain)

## 1. Exact Target & Ground Truth
- **Certified Lean 4 Window:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`, with `Theta(C_7 ⊠ C_7^c) = 7`.
- **Benchmarks:** `alpha(C_7^d) = 3, 10, 33, 108` (`108 <= alpha(C_7^4) <= 112` C++ / `<= 114` Lean); Lean `d=5..8`: `367, 1109, 3686, 12127`; exact `alpha_{open-2}(T_7^d) = alpha(C_7^{⊠ d})` (`∀ d>=1`).
- **Necessity Lock (`W32.3`):** Sound multiplicative UB beating `3.3176672074` MUST preserve `Theta(C_5)=sqrt(5)` AND place `Phi(C_7^c) in (2.109916264, sqrt(5)]`.

## 2. The 13 Deep Structural Walls (Do Not Re-Test Twins)
- **Wall 1 (Convex/Conic/Entanglement Collapse):** `⊠`-closed conic relaxations (`Las_r^+`, `SEP`/`DPS-inf`/`PPT`/`CCNR`, `NPA`, `O(N)`, shifted PSD, Clifford) leak or collapse to `vartheta(C_7)`.
- **Wall 2 (Field-Linear/Rank/Wire Collapse):** `minrk_F`, `xi_C/H`, 3-tensor Haemers/partition rank, Crofton wire/tripod/leaf, `r`-way sunflowers collapse to `vartheta(C_7)` or `chi_bar_f=3.5`.
- **Wall 3 (Zerosumfree Collapse):** Nonnegative/tropical/Boolean semirings without signed/complex cancellation collapse to `chi_bar` or `chi_bar_f`.
- **Wall 4 (Local-Cavity & Viscous-Flow Jamming):** Local moves (`K<=64`) freeze at `delta=0`; dissipative `L_inf` descent jams at `(1,4) => 0.8750`.
- **Wall 5 (Symmetric Quotient & 1D-Gadget Ceiling):** Fixed-point orbifolds, translation quotients, linear CRT subgroups, and `O+C_5`/1D gadgets stall below `3.258839`.
- **Wall 6 (Positive-Gram Exponential-Flatness):** Pruned Bernoulli clouds + Gershgorin force `lim F_d^{(inf)}/d = ln vartheta` and `lim F_d^{(2)}/d = ln vartheta_2` (`4.3318`) for sub-exp `lambda`.
- **Wall 7 (Indefinite `k`-Loop Simplex Instability):** Smooth Krein `Tr((A_gamma^{⊗ d} F)^k)` (`k>=3`) on continuous `Delta` fails via 7-mode 3-waves or Muirhead Hessian instability.
- **Wall 8 (Farkas–Karp Quantized Holonomy Rigidity):** Conservative flows saturate `r_k = 1 - 1/(14k+8)` (`0.8750..0.9800`; `8/8` `ref367` holes at `49/50`) at `Theta(N)` surgeries.
- **Wall 9 (Co-Graph Efficiency Inversion):** `LB-T1` kills balanced `AC-6/8/10`; surviving co-graphs (`K2`, `G_v^(4)`, `K5`, `K6`) demand `91.8%–95.85%` of `vartheta` (`> ref367` `91.31%`), locking at `108`/`105`/`146`.
- **Wall 10 (Single-Lattice Isotropy):** Parseval pins `||v_0||_2 ~ 2.111` (`LB-W2`), dropping irreducible `d=6` Bragg stars below `1.85` (`B_6^* -> 1.3933`) and capping `K=2` SAT at `<= 1,091 << 1,198`.
- **Wall 11 (Rate-Scale, Flavor-Scaling & Super-PSD Lock):** Sub-exp-`p` Grassmann/DPP sums on `UB-1` are entropy-swamped unless `p >> d(1.3057)^d` (`F-UB0`); all `⊗`-closed convex super-PSD/`095` cones collapse to `vartheta(C_7)` (`UB-AC3`); Shannon equivocation `(1/d)ln(vartheta^d/|I|) = (1/d)D_KL + (0.309771 - (1/d)H(X|Y))` (`UB-SR1`) kills single-vertex Kraft (`0.3646>0.3098`), `O(1)` fluctuations, mod-7 `(3/7)^d`, and Galois norm-averaging (100% UB banked for now).

- **Wall 12 ($d=5$ Shadow-Quantum, Shared-$S_1$ & $\mathbb{Z}_2$-Gauge Seal):** `baseR5` beats $e^{-20.87}$ uniquely via `S_1(I_W)=S_1(X)` (`|Stab|=40`); $d=5$ cavities hit `>=106` v/port & `5.31`-covering (`cav2<=2`; 3-set/3-replica CP-SAT `INFEASIBLE`; $q=3$ binary rounding $D_2\in[39,53]\gg b$); $\Gamma_{\text{5comp}}$ ($\vartheta'=368.215$ SDP artifact) loses under bulk conservation (`<=3.25861`); all `367`-crystals (`|S1|=7..15`) lie on $B_5(\phi)$ (`5.27B` GPU ops keep `alpha(C_7^5)=367`).
- **Wall 13 ($d=6..8$ Korobov Singularity & Superfluid Ceiling):** $B_5$'s `7^5+1=44*382` resonance (`sum_p=0.1725`) has no $d\in\{6,7,8\}$ 1-/2-coset twin (`sum_p=1.014..2.139`, $\rho_\infty\le 1.584$, Track 2 pruned `2.05s`); `7.6B+` RTX 4090 `XOR+POPCOUNT`+$E_8$/Icosian GPU ops (`14.15 TOPS`) beat Wall 10 (`1,102>1,091`) but jam at `~3*367` slabs (`1,102/3,670/12,111 << 1,198/3,904/12,721`).

- **Wall 14 (Fubini $M(3/7)^d$ & Sinc-Damping):** Random-shift $\mathbb{E}[\sum p_1]=M(3/7)^d$ (`1.397^d`; `21.9` at `d=9`); sinc$^2$ damps $\widehat{p_1}(\pm 3)$ `1.91x`, closing `15k` Mahler, LLL cyclotomics, 9D Borsuk, `d=9,12` (`sum_p>=1.466`).
- **Wall 15 (Real-Matrix, `minrk>=3.5^d`, `D2` & `B3`):** No $\otimes$-closed $\mathcal{K}\subseteq\mathrm{COP}$ beats $\vartheta$ (`Thm 1`); Bukh–Cox closes `minrk_F(C7^d)>=3.5^d` (`∀d,F`; `C7^2>=12`, `F2=14`, `9*W^⊗4`); `D2` `WH-3` vacuous (`86.8%` `MeanDef`); `B3(1..3)=3, 10.26, 35.13` collapses `2.8x/dim` to $\vartheta$.
- **Wall 16 (10D Hole-$\vartheta$, `E0K3` & BPZ):** `27.3M`-ep `282.5M` ILS & `20B`-move BPZ lock at `134,753` (`baseR5` local opt); `ref367` holes (`k<=107`) $\vartheta(H)=\alpha(H)$; `E0K3` $\vartheta=367$; `|K|<=4` & shifted `B_5` `<=134,811`.

## 3. Stage 7 North Star (3 Surviving Doors)
- **UB-1:** Exploit 2nd Pisot root $t_2=2.247$ (`v_I^{(0)}(y)!=1 ∀y∉I`, `86.8%` `MeanDef`) + atomic $\eta\le\varepsilon$ or non-conic `D_d ∩ CP_conv = ∅` ($\inf_d\delta_d>0$?).
- **UB-2:** Nonlinear non-matrix $\Phi\in\Delta(\mathcal{G})$ (`Phi(C5)=sqrt(5)`, `Phi(C7)<vartheta`) bypassing $\mathrm{COP}$ & `minrk`.
- **LB:** Joint 3-phase `B_5(φ,φ',ψ)` (`A!=D, N>=323`), refined alphabets (`>368`), or `HE0`/`MAX_THETA` (`XOR+POPCOUNT` `>=135,092`).

## 4. Refs & Rules
- **OpenAI Math (`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`):** `Euclidean-geometry-*`, `nine-dimensional-Borsuk-*`, `shifted-matching-psd`, `087` Mahler/Gromov, `351` Ricci. **SpiralCore (RO):** `/home/callard/uor-codex/d32-role-src.dO1nHH/docs/geometry/spiralcore.md`, `/home/callard/.cargo/git/checkouts/spiralcore-210f6dd6d9e582b4/4ea98b9/references/`.
- **Rules:** RO: `ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, `THEORY_LEDGER.md`. Zero `/tmp`. Active: `c7_frontier_v2/{seminar1..4,stage3..6}/`. **Compute:** bit-sliced `(pos,neg)` `XOR+POPCOUNT` mod `Z/256Z` + `E_8`/Icosian/`Cl(0,6)` (`c7_gpu_e8_master.cu`). Lean for breakthroughs only.
